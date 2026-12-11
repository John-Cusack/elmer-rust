//! `ComputeChange` (SolverBasics.F90:3571): relaxation, the norm of the new
//! iterate, the change measure (`RELC`) and the convergence flags, for the
//! nonlinear (`NS`) and steady-state/coupled (`SS`) levels.
//!
//! Not ported yet (they return [`SolverError::Unsupported`] when asked
//! for): a weight variable for
//! `Set Average Solution`, and parallel residual measures. The convergence
//! monitor file is not written.

use elmer_core::{Communicator, CsrMatrix, Logger, ParamMap, Params, NO_DOF};

use crate::error::SolverError;
use crate::fortran_fmt::{g, i2s};
use crate::norm::{compute_norm, compute_norm_consistent, select_norm_entries, NormSpec};
use crate::variable::Variable;

const CALLER: &str = "ComputeChange";

/// Everything `ComputeChange` reads or writes besides the variable list.
pub struct ChangeEnv<'a> {
    /// The solver section.
    pub params: &'a ParamMap,
    /// The `Simulation` section (`Global Abort Not Converged`, slices).
    pub simulation: &'a ParamMap,
    /// `true` for the steady-state (coupled) level, `false` for nonlinear.
    pub steady: bool,
    /// Current `coupled iter` (steady) or `nonlin iter` (nonlinear) value,
    /// read before any advance.
    pub iter_no: i32,
    /// Entries to consider; `None` means all values.
    pub nsize: Option<usize>,
    pub matrix: Option<&'a CsrMatrix<f64>>,
    pub rhs: Option<&'a [f64]>,
    /// Mesh node count (nodal norm).
    pub n_nodes: usize,
    /// This rank's node ownership in a partitioned run, for `Nonlinear
    /// System Consistent Norm` ([`crate::Simulation::set_node_owned`]);
    /// `None` counts every dof.
    pub node_owned: Option<&'a [bool]>,
    /// Row ownership given directly for this solver (a DG solver's dofs are
    /// owned by their element's partition, not by a node); used in place of
    /// `node_owned` when present.
    pub row_owned: Option<&'a [bool]>,
    /// The dofs held at a limit of `Apply Limiter`, which the steady-state
    /// relaxation leaves alone.
    pub limit_active: Option<Vec<bool>>,
    pub log: &'a dyn Logger,
    pub comm: &'a dyn Communicator,
}

/// Solver-level state `ComputeChange` updates (`Solver % NewtonActive`,
/// `Solver % AitkenRelax`).
#[derive(Clone, Debug, PartialEq)]
pub struct SolverState {
    pub newton_active: bool,
    pub aitken_relax: f64,
}

impl Default for SolverState {
    fn default() -> Self {
        Self {
            newton_active: false,
            aitken_relax: 1.0,
        }
    }
}

/// What one call computed.
#[derive(Clone, Debug, PartialEq)]
pub struct ChangeReport {
    pub norm: f64,
    pub change: f64,
    /// The `NS`/`SS` line as Elmer prints it (Info level 3).
    pub message: String,
    /// The section asked to skip this level's change computation.
    pub skipped: bool,
    /// `x - x0` when `Calculate Derivative` (steady) or `Nonlinear
    /// Calculate Derivative` asks for the sensitivity (SolverBasics.F90:4198).
    pub derivative: Option<Vec<f64>>,
}

/// Elmer `NumericalError`: fatal unless `Global Abort Not Converged = False`.
pub fn numerical_error(
    simulation: &ParamMap,
    caller: &str,
    msg: &str,
    is_fatal: Option<bool>,
    log: &dyn Logger,
) -> Result<(), SolverError> {
    let fatal = is_fatal.unwrap_or_else(|| simulation.logical("global abort not converged").unwrap_or(true));
    let msg = format!("Numerical Error: {msg}");
    if fatal {
        Err(SolverError::numerical(caller, msg))
    } else {
        log.warn(caller, &msg);
        Ok(())
    }
}

/// Whether each of the first `n` matrix rows is owned here, given node
/// ownership `owned`: a row belongs to the node whose `Perm` points at it
/// (`NeighbourList(row) % Neighbours(1) == MyPE`).
fn node_rows(dofs: usize, perm: Option<&[u32]>, owned: &[bool], n: usize) -> Vec<bool> {
    let dofs = dofs.max(1);
    let mut row_owned = vec![true; n];
    match perm {
        Some(perm) => {
            for (node, &p) in perm.iter().enumerate().filter(|(_, &p)| p != NO_DOF) {
                let o = owned.get(node).copied().unwrap_or(true);
                for k in 0..dofs {
                    if let Some(r) = row_owned.get_mut(p as usize * dofs + k) {
                        *r = o;
                    }
                }
            }
        }
        None => {
            for (j, r) in row_owned.iter_mut().enumerate() {
                *r = owned.get(j / dofs).copied().unwrap_or(true);
            }
        }
    }
    row_owned
}

/// Whether each entry the consistent norm sees is owned here: entry `j` is
/// matrix row `RowOf(j)`, the row itself or, after the `Norm Permutation`
/// compaction, the `Perm` value it came from (SolverBasics.F90:3262-3290).
fn consistent_rows(spec: &NormSpec, perm: Option<&[u32]>, rows: Vec<bool>) -> Vec<bool> {
    match (spec.perm_start, perm) {
        (Some(start), Some(perm)) => perm[start - 1..]
            .iter()
            .filter(|&&p| p != NO_DOF)
            .map(|&p| rows.get(p as usize).copied().unwrap_or(true))
            .collect(),
        _ => rows,
    }
}

/// The row ownership of a partitioned run: `rows` given directly for the
/// solver, else by its nodes; `None` in a serial run or without either.
fn owned_rows_of(
    dofs: usize,
    perm: Option<&[u32]>,
    rows: Option<&[bool]>,
    nodes: Option<&[bool]>,
    n: usize,
    comm: &dyn Communicator,
) -> Option<Vec<bool>> {
    if comm.size() <= 1 {
        return None;
    }
    match (rows, nodes) {
        (Some(rows), _) => Some(rows.to_vec()),
        (None, Some(nodes)) => Some(node_rows(dofs, perm, nodes, n)),
        (None, None) => None,
    }
}

/// `ComputeNorm(Solver, n, x)` (SolverBasics.F90:3164) of the solver
/// variable `var` outside a `ComputeChange`, the consistent norm of a
/// partitioned run included.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solver_norm(
    p: &ParamMap,
    var: &Variable,
    n: usize,
    n_nodes: usize,
    row_owned: Option<&[bool]>,
    node_owned: Option<&[bool]>,
    comm: &dyn Communicator,
    log: &dyn Logger,
) -> f64 {
    let spec = NormSpec::from_params(p, var.dofs);
    let perm = var.perm.as_deref();
    let (vals, m) = select_norm_entries(&spec, &var.values, n, perm, n_nodes, log);
    let rows = if spec.consistent { owned_rows_of(var.dofs, perm, row_owned, node_owned, n, comm) } else { None };
    match rows.map(|r| consistent_rows(&spec, perm, r)) {
        Some(owned) => compute_norm_consistent(&spec, &vals, m, &|j| owned.get(j).copied().unwrap_or(true), comm),
        None => compute_norm(&spec, &vals, m, comm),
    }
}

/// One `ComputeChange` call on `var`. The caller advances `nonlin iter`
/// (unless `Skip Advance Nonlinear iter`) and sets `var.conv.nonlin_iter`,
/// as the Fortran does before reaching this point; see
/// [`crate::Simulation::compute_change`].
pub fn compute_change(env: &ChangeEnv<'_>, var: &mut Variable, st: &mut SolverState) -> Result<ChangeReport, SolverError> {
    let p = env.params;
    let skipped = || ChangeReport {
        derivative: None,
        norm: 0.0,
        change: 0.0,
        message: String::new(),
        skipped: true,
    };

    let (measure, absolute, mut relaxation, mut relax, aitken, relax_before, relative_p, skip_constraints, nodal_norm);
    // No residual mode for steady state analysis.
    let mut residual = false;
    let iter_no = env.iter_no;
    if env.steady {
        if p.logical("skip compute steady state change") == Some(true) {
            env.log.info(CALLER, "Skipping the computation of steady state change", 15);
            return Ok(skipped());
        }
        measure = p.string("steady state convergence measure").unwrap_or("norm").to_string();
        absolute = p
            .logical("steady state convergence absolute")
            .or_else(|| p.logical("use absolute norm for convergence"))
            .unwrap_or(false);
        relaxation = p.real("steady state relaxation factor").unwrap_or(1.0);
        relax = (relaxation - 1.0).abs() > f64::EPSILON;
        aitken = p.logical("steady state aitken relaxation") == Some(true);
        if aitken {
            relax = true;
        }
        if relax {
            if let Some(after) = p.integer("steady state relaxation after") {
                if after >= iter_no {
                    relax = false;
                }
            }
        }
        nodal_norm = p.logical("steady state nodal norm") == Some(true);
        relax_before = if relax {
            p.logical("steady state relaxation before").unwrap_or(true)
        } else {
            true
        };
        relative_p = false;
        skip_constraints = false;
    } else {
        if !st.newton_active {
            if let Some(i) = p.integer("nonlinear system newton after iterations") {
                if i <= iter_no {
                    st.newton_active = true;
                }
            }
        }
        if p.logical("skip compute nonlinear change") == Some(true) {
            env.log.info(CALLER, "Skipping the computation of nonlinear change", 15);
            return Ok(skipped());
        }
        residual = p.logical("linear system residual mode") == Some(true);
        measure = p.string("nonlinear system convergence measure").unwrap_or("norm").to_string();
        absolute = p
            .logical("nonlinear system convergence absolute")
            .or_else(|| p.logical("use absolute norm for convergence"))
            .unwrap_or(false);
        relaxation = p.real("nonlinear system relaxation factor").unwrap_or(1.0);
        relax = (relaxation - 1.0).abs() > f64::EPSILON;
        aitken = p.logical("nonlinear system aitken relaxation") == Some(true);
        if aitken {
            relax = true;
        }
        let mut rp = false;
        if relax {
            if let Some(after) = p.integer("nonlinear system relaxation after") {
                if after >= var.conv.nonlin_iter {
                    relax = false;
                }
            }
            rp = p.logical("relative pressure relaxation") == Some(true);
            if rp {
                env.log.info(CALLER, "Using relative pressure relaxation", 10);
            }
        }
        relative_p = rp;
        skip_constraints = p.logical("nonlinear system convergence without constraints") == Some(true);
        nodal_norm = p.logical("nonlinear system nodal norm") == Some(true);
        relax_before = if relax {
            p.logical("nonlinear system relaxation before").unwrap_or(true)
        } else {
            true
        };
    }
    let mut n = env.nsize.unwrap_or(var.values.len());
    if skip_constraints {
        if let Some(a) = env.matrix {
            n = n.min(a.nrows);
        }
    }
    if nodal_norm {
        if let Some(perm) = var.perm.as_deref() {
            let nn = env.n_nodes.min(perm.len());
            let i = perm[..nn]
                .iter()
                .map(|&s| if s == elmer_core::NO_DOF { 0 } else { s as usize + 1 })
                .max()
                .unwrap_or(0);
            n = n.min(i * var.dofs);
        }
    }

    // x0: the steady or nonlinear previous iterate; without one the Fortran
    // points x0 at x itself, which the elementwise formulas below honour.
    let mut x0: Option<Vec<f64>> = if env.steady {
        var.steady_values.clone()
    } else {
        var.nonlin_values.clone()
    };

    if aitken {
        // `MIN(A % NumberOfRows, SIZE(dx))`: the matrix has a row per dof.
        let rows = env.matrix.map_or(var.values.len(), |a| a.nrows);
        // ParallelOwnedPerm: the sums run over the dofs this rank owns.
        let owned = if env.comm.size() > 1 {
            match (env.row_owned, env.node_owned) {
                (Some(r), _) => Some(r.to_vec()),
                (_, Some(o)) => Some(node_rows(var.dofs, var.perm.as_deref(), o, n)),
                _ => return Err(SolverError::Unsupported("Aitken Relaxation in parallel without the dofs' owners".into())),
            }
        } else {
            None
        };
        let x0v = x0.clone().unwrap_or_else(|| var.values.clone());
        let mut dx = match var.delta_values.take() {
            Some(d) if d.len() == n => d,
            _ => vec![0.0; n],
        };
        aitken_relaxation(p, iter_no, &mut relaxation, st.aitken_relax, rows, owned.as_deref(), &var.values, &x0v, &dx, var.dofs, env.log, env.comm);
        st.aitken_relax = relaxation;
        for i in 0..n {
            dx[i] = var.values[i] - x0v[i];
        }
        var.delta_values = Some(dx);
    }

    if !skip_constraints {
        if let Some(v0) = &x0 {
            if v0.len() != var.values.len() {
                env.log.info(
                    CALLER,
                    &format!(
                        "WARNING: Possible mismatch in length of vectors ({} vs. {})!",
                        i2s(var.values.len() as i64),
                        i2s(v0.len() as i64)
                    ),
                    10,
                );
                if n > v0.len() {
                    let mut y = v0.clone();
                    y.extend_from_slice(&var.values[v0.len()..n]);
                    x0 = Some(y);
                }
            }
        }
    }

    let dofs = var.dofs;
    let mut poffset = 0.0;
    if relative_p {
        let x = &var.values;
        let x0r = x0.as_deref().unwrap_or(x);
        let s1 = seq_sum((dofs - 1..n).step_by(dofs).map(|i| x[i]));
        let s0 = seq_sum((dofs - 1..n).step_by(dofs).map(|i| x0r[i]));
        let dpsum = reduce_sum(env.comm, s1 - s0);
        let nsum = reduce_sum(env.comm, n as f64 / dofs as f64);
        poffset = (1.0 - relaxation) * dpsum / nsum;
    }

    // `LimitRelax` (SolverBasics.F90:3673, 3888-3900): a dof at its limit
    // is not relaxed on the steady level.
    let limit_mask = env.limit_active.as_deref().filter(|_| env.steady);
    let relax_now = |x: &mut [f64], x0: Option<&[f64]>| {
        for i in 0..n {
            if limit_mask.is_some_and(|m| m.get(i) == Some(&true)) {
                continue;
            }
            let a = x0.map_or(x[i], |v| v[i]);
            x[i] = (1.0 - relaxation) * a + relaxation * x[i];
        }
        if relative_p {
            for i in (dofs - 1..n).step_by(dofs) {
                x[i] += poffset;
            }
        }
    };
    if residual {
        // The solve gave the update dx of A dx = b - A x0 (SolveSystem).
        let v0 = x0
            .as_deref()
            .ok_or_else(|| SolverError::fatal(CALLER, "residual mode needs the previous iterate"))?;
        let r = if relax && relax_before { relaxation } else { 1.0 };
        for i in 0..n {
            var.values[i] = v0[i] + r * var.values[i];
        }
    } else if relax && relax_before {
        relax_now(&mut var.values, x0.as_deref());
    }

    let prev_norm = if env.steady { var.conv.prev_norm } else { var.conv.norm };

    let spec = NormSpec::from_params(p, dofs);
    let owned_rows = if spec.consistent {
        owned_rows_of(dofs, var.perm.as_deref(), env.row_owned, env.node_owned, n, env.comm)
            .map(|rows| consistent_rows(&spec, var.perm.as_deref(), rows))
    } else {
        None
    };
    let norm_of = |x: &[f64], n: usize| {
        let (vals, m) = select_norm_entries(&spec, x, n, var.perm.as_deref(), env.n_nodes, env.log);
        match &owned_rows {
            Some(owned) => compute_norm_consistent(&spec, &vals, m, &|j| owned.get(j).copied().unwrap_or(true), env.comm),
            None => compute_norm(&spec, &vals, m, env.comm),
        }
    };
    let norm = norm_of(&var.values, n);
    var.conv.norm = norm;

    if norm.is_nan() {
        env.log.info(
            CALLER,
            &format!("Norm and previous norm: {}{} size: {}", g(norm, 15, 8), g(prev_norm, 15, 8), n),
            3,
        );
        numerical_error(env.simulation, CALLER, "Norm of solution appears to be NaN", None, env.log)?;
    }

    let max_norm = if env.steady {
        p.real("steady state max norm")
    } else {
        p.real("nonlinear system max norm")
    };
    if let Some(mx) = max_norm {
        if norm > mx {
            env.log.info(
                CALLER,
                &format!("Computed norm and given max norm: {}{}", g(norm, 15, 8), g(mx, 15, 8)),
                4,
            );
            numerical_error(env.simulation, CALLER, "Norm of solution exceeded given bounds", None, env.log)?;
        }
    }

    let x0_or_x = |i: usize, x: &[f64]| x0.as_ref().map_or(x[i], |v| v[i]);
    let mut change = 0.0;
    match measure.as_str() {
        "residual" => {
            if env.comm.size() > 1 {
                return Err(SolverError::Unsupported("parallel residual convergence measure".into()));
            }
            let a = env
                .matrix
                .ok_or_else(|| SolverError::fatal(CALLER, "residual measure needs the system matrix"))?;
            let b = env
                .rhs
                .ok_or_else(|| SolverError::fatal(CALLER, "residual measure needs the system rhs"))?;
            let x0v: Vec<f64> = (0..var.values.len()).map(|i| x0_or_x(i, &var.values)).collect();
            let mut r = vec![0.0; a.nrows.max(n)];
            // MatrixVectorMultiply (SolverBasics.F90:3944) of the solver's
            // matrix, whose `ndeg` is the dofs of its variable.
            crate::matvec::crs_matrix_vector_multiply(a, var.dofs, &x0v, &mut r[..a.nrows]);
            for i in 0..n {
                r[i] -= b[i];
            }
            // r is ALLOCATE(r(n)): component strides end at n.
            change = norm_of(&r[..n], n);
            let bnorm = norm_of(b, n);
            if !absolute && bnorm > 0.0 {
                change /= bnorm;
            }
        }
        "linear system residual" => {
            if env.comm.size() > 1 {
                return Err(SolverError::Unsupported("parallel residual convergence measure".into()));
            }
            let a = env
                .matrix
                .ok_or_else(|| SolverError::fatal(CALLER, "residual measure needs the system matrix"))?;
            let b = env
                .rhs
                .ok_or_else(|| SolverError::fatal(CALLER, "residual measure needs the system rhs"))?;
            let mut r = vec![0.0; a.nrows.max(n)];
            // MatrixVectorMultiply (SolverBasics.F90:3995), as above.
            crate::matvec::crs_matrix_vector_multiply(a, var.dofs, &var.values, &mut r[..a.nrows]);
            for i in 0..n {
                r[i] -= b[i];
            }
            change = dot(&r[..n], &r[..n]).sqrt();
            if !absolute {
                let bnorm = dot(&b[..n], &b[..n]).sqrt();
                if bnorm > 0.0 {
                    change /= bnorm;
                }
            }
        }
        "solution" => {
            let r: Vec<f64> = (0..n).map(|i| var.values[i] - x0_or_x(i, &var.values)).collect();
            change = norm_of(&r, n);
            if !absolute && norm + prev_norm > 0.0 {
                change = change * 2.0 / (norm + prev_norm);
            }
        }
        "norm" => {
            change = (norm - prev_norm).abs();
            if !absolute && norm + prev_norm > 0.0 {
                change = change * 2.0 / (norm + prev_norm);
            }
        }
        other => env.log.warn(CALLER, &format!("Unknown convergence measure: {other}")),
    }

    if env.simulation.integer("number of slices").unwrap_or(0) > 1 {
        env.log.info(CALLER, "Communicating maximum norm in single mesh operation", 10);
        // Over `ParEnv`: each rank of a `Single Mesh` job solves its own
        // slice, and all stop at the same iteration.
        change = reduce_max(env.comm.single_mesh_job().unwrap_or(env.comm), change);
    }

    if env.steady {
        let prev_change = var.conv.steady_change;
        var.conv.steady_change = change;
        if let Some(tol) = p.real("steady state convergence tolerance") {
            var.conv.steady_converged = i32::from(change <= tol);
        }
        if let Some(tol) = p.real("steady state divergence limit") {
            if change > tol && iter_no > 1 && change > prev_change {
                env.log.info(CALLER, "Steady state iteration diverged over tolerance", 5);
                var.conv.steady_converged = 2;
            }
        }
        if let Some(tol) = p.real("steady state exit condition") {
            if tol > 0.0 {
                env.log.info(CALLER, "Nonlinear iteration condition enforced by exit condition", 6);
                var.conv.steady_converged = 3;
            }
        }
    } else {
        let prev_change = var.conv.nonlin_change;
        var.conv.nonlin_change = change;
        var.conv.nonlin_converged = 0;
        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(0);
        if let Some(tol) = p.real("nonlinear system convergence tolerance") {
            if change <= tol {
                var.conv.nonlin_converged = 1;
            } else if iter_no >= max_iter {
                if p.logical("nonlinear system abort not converged") == Some(true) {
                    return Err(SolverError::fatal(CALLER, "Nonlinear iteration did not converge to tolerance"));
                }
                env.log.info(CALLER, "Nonlinear iteration did not converge to tolerance", 6);
            }
        }
        if let Some(tol) = p.real("nonlinear system divergence limit") {
            if change > tol && ((iter_no > 1 && change > prev_change) || iter_no >= max_iter) {
                if p.logical("nonlinear system abort diverged") == Some(true) {
                    return Err(SolverError::fatal(CALLER, "Nonlinear iteration diverged over limit"));
                }
                env.log.info(CALLER, "Nonlinear iteration diverged over limit", 6);
                var.conv.nonlin_converged = 2;
            }
        }
        if let Some(tol) = p.real("nonlinear system exit condition") {
            if tol > 0.0 {
                env.log.info(CALLER, "Nonlinear iteration condition enforced by exit condition", 6);
                var.conv.nonlin_converged = 3;
            }
        }
        if var.conv.nonlin_converged > 1 {
            if let Some(min_iter) = p.integer("nonlinear system min iterations") {
                if iter_no < min_iter {
                    env.log.info(CALLER, "Enforcing continuation of iteration", 6);
                    var.conv.nonlin_converged = 0;
                }
            }
        }
        if !st.newton_active {
            if let Some(tol) = p.real("nonlinear system newton after tolerance") {
                if change < tol {
                    st.newton_active = true;
                }
            }
        }
    }

    if relax && !relax_before {
        relax_now(&mut var.values, x0.as_deref());
        var.conv.norm = norm_of(&var.values, n);
    }

    let name = p.string("equation").map(str::to_string).unwrap_or_else(|| var.name.clone());
    let message = format!(
        "{} (ITER={}) (NRM,RELC): ({}{} ) :: {}",
        if env.steady { "SS" } else { "NS" },
        i2s(iter_no as i64),
        g(norm, 15, 8),
        g(change, 15, 8),
        name.trim_end()
    );
    env.log.info(CALLER, &message, 3);

    let set_avg = if env.steady {
        p.logical("nonlinear system set average solution")
    } else {
        p.logical("linear system set average solution")
    };
    if set_avg == Some(true) {
        if env.comm.size() > 1 {
            return Err(SolverError::fatal(CALLER, "Setting average value not implemented in parallel!"));
        }
        if p.string("average solution weight variable").is_some() {
            return Err(SolverError::Unsupported("Average Solution Weight Variable".into()));
        }
        let x = &mut var.values;
        let ctarget = p.real("average solution value").unwrap_or(0.0) - seq_sum(x.iter().copied()) / x.len() as f64;
        for v in x.iter_mut() {
            *v += ctarget;
        }
    }

    let want_derivative = if env.steady {
        p.logical("calculate derivative")
    } else {
        p.logical("nonlinear calculate derivative")
    };
    let derivative = (want_derivative == Some(true)).then(|| {
        let x = &var.values;
        (0..x.len()).map(|i| x[i] - x0.as_ref().and_then(|v| v.get(i)).map_or(x[i], |v| *v)).collect()
    });

    Ok(ChangeReport {
        norm,
        change,
        message,
        skipped: false,
        derivative,
    })
}

/// `CalculateAitkenRelaxation` (contained in ComputeChange) over the first
/// `rows` dofs, in parallel those with `owned`, its sums reduced over the
/// ranks (SolverBasics.F90:4313-4327).
#[allow(clippy::too_many_arguments)]
fn aitken_relaxation(
    p: &ParamMap,
    iter: i32,
    r: &mut f64,
    r0: f64,
    rows: usize,
    owned: Option<&[bool]>,
    x0: &[f64],
    x1: &[f64],
    dx: &[f64],
    dofs: usize,
    log: &dyn Logger,
    comm: &dyn Communicator,
) {
    if iter <= 1 {
        return;
    }
    let citer = p.integer("aitken relaxation factor after iterations").unwrap_or(0).max(1);
    let k = if dofs > 1 {
        p.integer("aitken relaxation component").unwrap_or(0)
    } else {
        0
    };
    let n = rows.min(dx.len()).min(x0.len()).min(x1.len());
    let (mut aa, mut dd) = (0.0f64, 0.0f64);
    for i in 0..n {
        if k > 0 && (i % dofs) as i32 + 1 != k {
            continue;
        }
        if owned.is_some_and(|o| !o.get(i).copied().unwrap_or(true)) {
            continue;
        }
        let ds = x0[i] - x1[i] - dx[i];
        aa += dx[i] * ds;
        dd += ds * ds;
    }
    aa = reduce_sum(comm, aa);
    dd = reduce_sum(comm, dd);
    if dd < f64::MIN_POSITIVE {
        log.info(
            "CalculateAitkenRelaxation",
            "Vanishing denominator, keeping the previous relaxation factor",
            8,
        );
        return;
    }
    let mut r1 = -r0 * aa / dd;
    log.info(
        "CalculateAitkenRelaxation",
        &format!("Aitken relaxation factor suggested: {}", crate::fortran_fmt::es(r1, 12, 3)),
        10,
    );
    if iter > citer {
        if let Some(s) = p.real("aitken relaxation factor relaxation") {
            r1 = s * r1 + (1.0 - s) * r0;
        }
        if let Some(s) = p.real("aitken relaxation factor minimum") {
            r1 = s.max(r1);
        }
        if let Some(s) = p.real("aitken relaxation factor maximum") {
            r1 = s.min(r1);
        }
        if let Some(s) = p.real("aitken relaxation factor increase") {
            if r1.abs() > s * r0.abs() {
                r1 = (s * r0).abs().copysign(r1);
            }
        }
        if let Some(s) = p.real("aitken relaxation factor decrease") {
            if r1.abs() < s * r0.abs() {
                r1 = (s * r0).abs().copysign(r1);
            }
        }
        log.info(
            "CalculateAitkenRelaxation",
            &format!("Aitken relaxation factor regulated: {}", crate::fortran_fmt::es(r1, 12, 3)),
            5,
        );
        *r = r1;
    }
}

fn seq_sum(it: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for v in it {
        s += v;
    }
    s
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    seq_sum(a.iter().zip(b).map(|(x, y)| x * y))
}

fn reduce_sum(comm: &dyn Communicator, v: f64) -> f64 {
    let mut b = [v];
    comm.sum_f64(&mut b);
    b[0]
}

fn reduce_max(comm: &dyn Communicator, v: f64) -> f64 {
    let mut b = [v];
    comm.max_f64(&mut b);
    b[0]
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{FieldKind, NullLogger, SerialComm, Value};

    /// Two ranks holding the same numbers.
    struct Twin;
    impl Communicator for Twin {
        fn rank(&self) -> usize {
            0
        }
        fn size(&self) -> usize {
            2
        }
        fn sum_f64(&self, buf: &mut [f64]) {
            buf.iter_mut().for_each(|b| *b *= 2.0);
        }
        fn max_f64(&self, _: &mut [f64]) {}
        fn barrier(&self) {}
    }

    fn steady<'a>(p: &'a ParamMap, simulation: &'a ParamMap, comm: &'a dyn Communicator) -> ChangeEnv<'a> {
        ChangeEnv {
            params: p,
            simulation,
            steady: true,
            iter_no: 2,
            nsize: None,
            matrix: None,
            rhs: None,
            n_nodes: 3,
            node_owned: None,
            row_owned: None,
            limit_active: None,
            log: &NullLogger,
            comm,
        }
    }

    /// `LimitRelax`: the steady-state relaxation leaves a dof at its limit
    /// where the limiter put it.
    #[test]
    fn steady_relaxation_skips_the_dofs_at_a_limit() {
        let (mut p, sim) = (ParamMap::new(), ParamMap::new());
        p.insert("Steady State Relaxation Factor", Value::real(0.5));
        let run = |limit_active: Option<Vec<bool>>| {
            let mut v = Variable::new("x", FieldKind::Nodal, 1, None, vec![2.0, 4.0, 6.0]);
            v.steady_values = Some(vec![0.0; 3]);
            let env = ChangeEnv { limit_active, ..steady(&p, &sim, &SerialComm) };
            compute_change(&env, &mut v, &mut SolverState::default()).unwrap();
            v.values
        };
        assert_eq!(run(None), vec![1.0, 2.0, 3.0]);
        assert_eq!(run(Some(vec![false, true, false])), vec![1.0, 4.0, 3.0]);
    }

    /// The Aitken sums run over the owned dofs of every rank: a dof another
    /// rank owns does not change the factor, and without the owners a
    /// parallel run is refused.
    #[test]
    fn aitken_relaxation_sums_the_owned_dofs() {
        let (mut p, sim) = (ParamMap::new(), ParamMap::new());
        p.insert("Steady State Aitken Relaxation", Value::Logical(true));
        let run = |x: [f64; 3], owned: Option<&[bool]>, comm: &dyn Communicator| {
            let mut v = Variable::new("x", FieldKind::Nodal, 1, None, x.to_vec());
            v.steady_values = Some(vec![1.0; 3]);
            v.delta_values = Some(vec![1.0, 2.0, 3.0]);
            let mut st = SolverState::default();
            let env = ChangeEnv { iter_no: 2, node_owned: owned, ..steady(&p, &sim, comm) };
            compute_change(&env, &mut v, &mut st).map(|_| st.aitken_relax)
        };
        let mut two = [1.5, 1.25, 0.0];
        let owned = [true, true, false];
        let a = run(two, Some(&owned), &Twin).unwrap();
        two[2] = 7.0;
        assert_eq!(run(two, Some(&owned), &Twin).unwrap(), a);
        // dx = (1, 2), ds = x - x0 - dx = (-0.5, -1.75): -(dx.ds)/(ds.ds).
        assert!((a - 4.0 / 3.3125).abs() < 1e-14, "{a}");
        assert!(run(two, None, &Twin).is_err());
    }

    /// The ranks of a `Single Mesh` job with slices compare the largest
    /// change (SolverBasics.F90:4088-4093), so they stop together.
    #[test]
    fn slices_share_the_largest_change() {
        struct Job;
        impl Communicator for Job {
            fn rank(&self) -> usize {
                0
            }
            fn size(&self) -> usize {
                2
            }
            fn sum_f64(&self, _: &mut [f64]) {}
            fn max_f64(&self, buf: &mut [f64]) {
                buf.iter_mut().for_each(|b| *b = b.max(0.75));
            }
            fn barrier(&self) {}
        }
        struct Slice;
        impl Communicator for Slice {
            fn rank(&self) -> usize {
                0
            }
            fn size(&self) -> usize {
                1
            }
            fn sum_f64(&self, _: &mut [f64]) {}
            fn max_f64(&self, _: &mut [f64]) {}
            fn barrier(&self) {}
            fn single_mesh_job(&self) -> Option<&dyn Communicator> {
                Some(&Job)
            }
        }
        let (p, mut sim) = (ParamMap::new(), ParamMap::new());
        let run = |sim: &ParamMap| {
            let mut v = Variable::new("x", FieldKind::Nodal, 1, None, vec![1.0; 3]);
            v.conv.prev_norm = 1.0;
            compute_change(&steady(&p, sim, &Slice), &mut v, &mut SolverState::default()).unwrap().change
        };
        assert_eq!(run(&sim), 0.0);
        sim.insert("Number Of Slices", Value::Integer(vec![2]));
        assert_eq!(run(&sim), 0.75);
    }

    /// Rows follow the node whose `Perm` points at them; after the `Norm
    /// Permutation` compaction, entry `j` is the row `Perm` gave it.
    #[test]
    fn consistent_rows_follow_the_perm() {
        let perm = [2, 0, NO_DOF, 1];
        let owned = [true, false, false, true];
        assert_eq!(node_rows(1, Some(&perm), &owned, 3), vec![false, true, true]);
        assert_eq!(node_rows(2, Some(&perm), &owned, 6), vec![false, false, true, true, true, true]);
        assert_eq!(node_rows(2, None, &owned, 4), vec![true, true, false, false]);
        let compacted = NormSpec { perm_start: Some(2), ..NormSpec::l2(1) };
        let rows = node_rows(1, Some(&perm), &owned, 3);
        assert_eq!(consistent_rows(&compacted, Some(&perm), rows.clone()), vec![false, true]);
        assert_eq!(consistent_rows(&NormSpec::l2(1), Some(&perm), rows.clone()), rows);
        // Rows given directly (an edge element solver) are compacted too.
        assert_eq!(consistent_rows(&compacted, Some(&perm), vec![true, false, false]), vec![true, false]);
    }
}
