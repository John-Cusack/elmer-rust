//! The `elmer-solver` backends of a partitioned run.
//!
//! * [`ParAssembly`]: `elmer-solver`'s default assembly, plus
//!   `EnforceDirichletConditions`' parallel branch: Dirichlet rows are
//!   communicated to every rank holding a copy (`CommunicateDirichletBCs`)
//!   and scaled by the diagonal summed over ranks.
//! * [`linear_registry`]: the HUTI methods as distributed solves
//!   (`elmer_dist::dist_solve`: split matrix, block-local preconditioner,
//!   parallel diagonal scaling).
//! * [`prepare_slot`]: the per-solver keywords that route `elmer-solver`'s
//!   serial steps to the parallel ones.

use elmer_core::{
    normalize_key, CsrMatrix, ElemId, IterativeSolver, LinalgError, LinearOperator, LocalSystem, MeshView, ParamMap,
    Params, Preconditioner, SolveStats, SolveStatus, Value,
};
use elmer_dist::{dist_solve_kept, rhs_round_trip, scaling_round_trip, DistCsr, DistError, DistPrecond, DistSolveOptions, DofLayout, Exchange};
use elmer_itermethods::IterMethodsConfig;
use elmer_sparse::Ilu;
use elmer_solver::{AssemblyBackend, ElmerAssembly, LinearSolverRegistry, Perm, SolverError};

use crate::context::RankContext;

/// Where [`prepare_slot`] keeps the section's own `Linear System Scaling`
/// once it has switched `elmer-solver`'s serial scaling off.
pub const SCALING_KEY: &str = "mpi run: linear system scaling";

/// The HUTI methods `elmer_dist::dist_solve` runs (IterSolve's names).
pub const PARALLEL_METHODS: [&str; 6] = ["bicgstab", "bicgstab2", "tfqmr", "cgs", "cg", "gmres"];

/// The IterativeMethods.F90 Krylov methods (`elmer-itermethods`), run on
/// the same split matrix: their inner products already reduce through the
/// communicator.
pub const ITERMETHODS: [&str; 3] = ["bicgstabl", "gcr", "idrs"];

/// The section's linear solver method, IterSolve's default `bicgstab` when
/// absent.
pub fn method_of(p: &ParamMap) -> String {
    p.string("linear system iterative method").map_or_else(|| "bicgstab".into(), normalize_key)
}

/// Preconditioner, scaling and HUTI settings of a parallel solve. For the
/// [`ITERMETHODS`] the HUTI part is read as for CG, which shares the
/// tolerance, iteration and abort keywords; only the preconditioner, the
/// scaling and the abort flag are used.
pub fn dist_options(p: &ParamMap) -> Result<DistSolveOptions, SolverError> {
    let mut opts = if ITERMETHODS.contains(&method_of(p).as_str()) {
        let mut q = p.clone();
        q.insert("Linear System Iterative Method", Value::Str("cg".into()));
        DistSolveOptions::from_params(&q)?
    } else {
        DistSolveOptions::from_params(p)?
    };
    opts.scaling = scaling_of(p) && p.string("linear system scaling method").is_none_or(|m| normalize_key(m) == "diagonal");
    Ok(opts)
}

pub(crate) fn dist_err(e: DistError) -> SolverError {
    match e {
        DistError::Linalg(l) => SolverError::Linalg(l),
        other => SolverError::fatal("ParallelIter", other.to_string()),
    }
}

fn no_context() -> SolverError {
    SolverError::NotWired("parallel backend used outside a partitioned run".into())
}

/// Switches a solver section to the parallel path: `Linear System
/// Scaling` is moved to [`SCALING_KEY`] and set false, so `elmer-solver`
/// does not scale with the unsummed local diagonal; the distributed solve
/// scales with the summed one, as `ScaleLinearSystem` does in parallel.
/// (`Nonlinear System Consistent Norm` needs nothing here: the run gives
/// `elmer-solver` the node ownership, [`elmer_solver::Simulation::set_node_owned`].)
pub fn prepare_slot(params: &mut ParamMap) {
    let scaling = params.logical("linear system scaling").unwrap_or(true);
    params.insert(SCALING_KEY, Value::Logical(scaling));
    params.insert("Linear System Scaling", Value::Logical(false));
}

/// The section's `Linear System Scaling` as it was before [`prepare_slot`].
pub(crate) fn scaling_of(params: &ParamMap) -> bool {
    params.logical(SCALING_KEY).or_else(|| params.logical("linear system scaling")).unwrap_or(true)
}

/// [`ElmerAssembly`] with the parallel Dirichlet conditions. Every matrix it
/// creates is recorded in the [`RankContext`] with its dof layout.
pub struct ParAssembly;

impl AssemblyBackend for ParAssembly {
    fn build_perm(&self, mesh: &dyn MeshView, active: &[ElemId], optimize_bandwidth: bool) -> Perm {
        ElmerAssembly.build_perm(mesh, active, optimize_bandwidth)
    }

    fn build_perm_for(&self, mesh: &dyn MeshView, active: &[ElemId], params: &ParamMap) -> Result<Perm, SolverError> {
        ElmerAssembly.build_perm_for(mesh, active, params)
    }

    fn build_perm_coupled(
        &self,
        mesh: &dyn MeshView,
        active: &[ElemId],
        params: &ParamMap,
        extra: &[(u32, Vec<u32>)],
    ) -> Result<Option<Perm>, SolverError> {
        ElmerAssembly.build_perm_coupled(mesh, active, params, extra)
    }

    fn create_matrix(&self, mesh: &dyn MeshView, active: &[ElemId], perm: &Perm, dofs: usize) -> CsrMatrix<f64> {
        let a = ElmerAssembly.create_matrix(mesh, active, perm, dofs);
        if let Some(ctx) = RankContext::current() {
            ctx.register(&perm.perm, dofs, &a);
        }
        a
    }

    fn pattern_changed(&self, perm: &Perm, dofs: usize, a: &CsrMatrix<f64>) {
        if let Some(ctx) = RankContext::current() {
            ctx.register(&perm.perm, dofs, a);
        }
    }

    fn register_other(&self, perm: &Perm, dofs: usize, a: &CsrMatrix<f64>) {
        if let Some(ctx) = RankContext::current() {
            if !ctx.is_registered(a) {
                ctx.register(&perm.perm, dofs, a);
            }
        }
    }

    fn add_local(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], slots: &[u32], local: &LocalSystem) {
        ElmerAssembly.add_local(a, rhs, slots, local);
    }

    fn apply_dirichlet(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], fixed: &[(u32, f64)], params: &ParamMap) {
        if let Err(e) = self.try_apply_dirichlet(a, rhs, fixed, params) {
            panic!("apply_dirichlet: {e}");
        }
    }

    /// `EnforceDirichletConditions` (BoundaryConditionUtils.F90:3269) in
    /// parallel. Collective.
    fn try_apply_dirichlet(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(no_context)?;
        let layout = ctx.layout_of(a).map_err(dist_err)?;
        let ex = &*ctx.ex;
        let n = a.nrows;

        // CommunicateDirichletBCs (BoundaryConditionUtils.F90:3182): a
        // shared dof constrained on any rank is constrained on all its
        // holders. A holder that constrains it keeps its own value; the
        // others take the value of the lowest-rank holder that does (the
        // first one received). NaN marks an unconstrained copy.
        let mut value = vec![f64::NAN; n];
        for &(row, v) in fixed {
            let r = row as usize;
            if r >= n {
                return Err(SolverError::Linalg(LinalgError::Dim(format!("Dirichlet row {r} >= {n}"))));
            }
            // A repeated row keeps its last value, as in the serial path.
            value[r] = v;
        }
        layout.reduce_shared(ex, &mut value, |h, me| {
            match h.iter().find(|&&(r, _)| r == me) {
                Some(&(_, v)) if !v.is_nan() => v,
                _ => h.iter().find(|&&(r, v)| r != me && !v.is_nan()).map_or(f64::NAN, |&(_, v)| v),
            }
        });
        let all: Vec<(u32, f64)> = (0..n).filter(|&r| !value[r].is_nan()).map(|r| (r as u32, value[r])).collect();
        // For the mass rows of an eigen system (CRS_ZeroRow /
        // CRS_SetSymmDirichlet zero them for every constrained copy).
        ctx.set_dirichlet_rows(a, all.iter().map(|&(r, _)| r).collect());
        let mut total = [all.iter().filter(|&&(r, _)| layout.owned_pos()[r as usize] != elmer_core::NO_DOF).count() as f64];
        ex.sum_f64(&mut total);
        if total[0] == 0.0 {
            return Ok(());
        }

        let scaled = params.logical("linear system dirichlet scaling").unwrap_or_else(|| scaling_of(params));
        let method = params.string("linear system scaling method").map(normalize_key).unwrap_or_else(|| "diagonal".into());
        let diag_scaled = scaled
            && match method.as_str() {
                "diagonal" => true,
                "none" => false,
                m => return Err(SolverError::Unsupported(format!("Linear System Scaling Method = {m} in parallel"))),
            };
        // ScaleLinearSystem(ApplyScaling=.FALSE.) before any row changes.
        let s = if diag_scaled { Some(summed_diagonal_scaling(ex, &layout, a)) } else { None };

        let mode = elmer_assembly::DirichletMode {
            symmetric: params.logical("linear system symmetric").unwrap_or(false),
            scaling: elmer_assembly::DirichletScaling::None,
        };
        elmer_assembly::apply_dirichlet(a, rhs, &all, mode)?;
        if let Some(d) = s {
            // The rows are now e_k with rhs v_k; scale them by 1/d_k^2.
            for &(row, _) in &all {
                let k = row as usize;
                let mut dk = d[k];
                if dk.abs() <= f64::MIN_POSITIVE {
                    dk = 1.0;
                }
                let s = 1.0 / (dk * dk);
                for v in &mut a.values[a.row_ptr[k]..a.row_ptr[k + 1]] {
                    *v *= s;
                }
                rhs[k] *= s;
            }
        }
        Ok(())
    }
}

/// `ScaleLinearSystem` diagonal factors `1/sqrt|a_ii|` from the diagonal
/// summed over the ranks holding the dof (`ParallelSumVector`), with the
/// absolute row sum, summed likewise, standing in for a zero diagonal
/// (MatrixScaling.F90:122-200). Collective.
pub(crate) fn summed_diagonal_scaling(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Vec<f64> {
    let tiny = f64::MIN_POSITIVE;
    let diag_of = |i: usize| {
        (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i).map_or(0.0, |k| a.values[k])
    };
    let n = a.nrows;
    let mut d: Vec<f64> = (0..n).map(diag_of).collect();
    layout.sum_shared(ex, &mut d);
    let mut zero = [if d.iter().any(|v| v.abs() <= tiny) { 1.0 } else { 0.0 }];
    ex.max_f64(&mut zero);
    if zero[0] > 0.0 {
        for (i, di) in d.iter_mut().enumerate() {
            *di = if di.abs() <= tiny {
                a.values[a.row_ptr[i]..a.row_ptr[i + 1]].iter().fold(0.0, |s, v| s + v.abs())
            } else {
                diag_of(i)
            };
        }
        layout.sum_shared(ex, &mut d);
    }
    d.iter().map(|&di| if di.abs() > tiny { 1.0 / di.abs().sqrt() } else { 1.0 }).collect()
}

/// The linear solvers of a partitioned run: [`PARALLEL_METHODS`] and
/// [`ITERMETHODS`] as distributed solves. Direct and stationary methods
/// (Jacobi, Richardson, SGS) are not registered, so selecting them is an error (the run refuses them
/// up front).
pub fn linear_registry() -> LinearSolverRegistry {
    let mut r = LinearSolverRegistry::new();
    for m in PARALLEL_METHODS.into_iter().chain(ITERMETHODS) {
        r.register_iterative_with_matrix(m, dist_iterative);
        r.register_iterative(m, needs_matrix);
    }
    // The preconditioner is built per rank inside the distributed solve;
    // these entries only keep the registry from warning about the name.
    r.register_precond("diagonal", unused_precond);
    r.register_precond("ilut", unused_precond);
    r.register_precond("ilu", unused_precond);
    for k in 0..=9 {
        r.register_precond(&format!("ilu{k}"), unused_precond);
    }
    r.set_complex_parallel(crate::complex::complex_solve);
    r
}

fn needs_matrix(p: &ParamMap) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Err(SolverError::NotWired(format!(
        "parallel iterative method {} (built from the assembled matrix)",
        p.string("linear system iterative method").unwrap_or("")
    )))
}

fn unused_precond(_: &ParamMap, _: &CsrMatrix<f64>) -> Result<Box<dyn Preconditioner<f64> + Send>, SolverError> {
    Ok(Box::new(elmer_core::IdentityPrecond))
}

fn dist_iterative(p: &ParamMap, a: &CsrMatrix<f64>) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Ok(Box::new(DistIterative::new(p, a)?))
}

impl DistIterative {
    fn new(p: &ParamMap, a: &CsrMatrix<f64>) -> Result<Self, SolverError> {
        let opts = dist_options(p)?;
        let itermethod = if ITERMETHODS.contains(&method_of(p).as_str()) {
            Some(IterMethodsConfig::from_params(p)?)
        } else {
            None
        };
        // IterSolve.F90:1108: `No Precondition Recompute` (and friends) keep
        // the matrix's preconditioner from its earlier solve.
        let reuse = elmer_solver::linsys::precond_reuse(p);
        let collection = p.logical(elmer_solver::linsys::COLLECTION_KEY) == Some(true);
        Ok(DistIterative { opts, itermethod, a: a.clone(), reuse, collection, diag: None })
    }

    /// The `A % ndeg` the split inside matrix inherits (SParIterSolver.F90:857,
    /// SolveCore.F90:1630): the variable's dofs, as in the serial product
    /// (`BlockEnv::ndeg`), but none for a collection matrix.
    fn ndeg(&self, ctx: &RankContext) -> usize {
        if self.collection {
            0
        } else {
            ctx.dofs_of(&self.a)
        }
    }
}

/// The diagonal scaling a solve applied and its rhs scaling.
type Scaling = (Vec<f64>, f64);

/// One distributed solve of the matrix it was built from: HUTI through
/// `elmer_dist::dist_solve_kept`, or an IterativeMethods.F90 method.
struct DistIterative {
    opts: DistSolveOptions,
    itermethod: Option<IterMethodsConfig>,
    a: CsrMatrix<f64>,
    /// Solve with the preconditioner kept from the matrix's earlier solve.
    reuse: bool,
    /// The matrix is a collection matrix, which has no `ndeg`.
    collection: bool,
    /// The diagonal and rhs scaling the HUTI solve applied, for
    /// [`after_solve`](IterativeSolver::after_solve).
    diag: Option<Scaling>,
}

fn to_linalg(e: DistError) -> LinalgError {
    match e {
        DistError::Linalg(l) => l,
        other => LinalgError::Unsupported(other.to_string()),
    }
}

impl IterativeSolver<f64> for DistIterative {
    fn solve(
        &mut self,
        _a: &dyn LinearOperator<f64>,
        _m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        _comm: &dyn elmer_core::Communicator,
    ) -> Result<SolveStats, LinalgError> {
        let ctx = RankContext::current()
            .ok_or_else(|| LinalgError::Unsupported("parallel solve outside a partitioned run".into()))?;
        let layout = ctx.layout_of(&self.a).map_err(to_linalg)?;
        let mut opts = self.opts.clone();
        opts.ndeg = self.ndeg(&ctx);
        let mut kept = ctx.take_kept(&self.a);
        let r = match &self.itermethod {
            None => dist_solve_kept(&*ctx.ex, &layout, &self.a, b, x, &opts, None, &mut kept, self.reuse).map_err(to_linalg),
            Some(cfg) => itermethod_solve(&*ctx.ex, &layout, &self.a, b, x, &opts, cfg, &mut kept, self.reuse),
        };
        ctx.put_kept(&self.a, kept);
        let (stats, diag) = r?;
        self.diag = diag;
        // IterSolve.F90:1652-1659.
        if self.opts.huti.abort_not_converged && matches!(stats.status, SolveStatus::MaxIterations | SolveStatus::Diverged) {
            return Err(LinalgError::Breakdown {
                method: "IterSolve",
                detail: format!("failed convergence tolerances after {} iterations", stats.iterations),
            });
        }
        Ok(stats)
    }

    /// `ScaleLinearSystem` scales the system in place and
    /// `BackScaleLinearSystem` restores it by division: the system's own
    /// matrix and rhs take that round trip (its later solves, the constraint
    /// modes say, and `CalculateLoads` see them).
    fn after_solve(&mut self, a: &mut CsrMatrix<f64>, b: &mut [f64]) {
        if let Some((d, rhs_scaling)) = self.diag.take() {
            if d.len() == a.nrows {
                scaling_round_trip(a, &d);
            }
            if d.len() == b.len() {
                rhs_round_trip(b, &d, rhs_scaling);
            }
        }
    }
}

/// `dist_solve` with an IterativeMethods.F90 method in place of HUTI: the
/// zero-rhs shortcut, `ScaleLinearSystem` with the summed diagonal and rhs
/// scaling, the split matrix and block-local preconditioner, the method on
/// owned dofs, then back-scaling and the ghost update. The preconditioner is
/// kept in `kept`, and with `reuse` taken from it, as in
/// [`dist_solve_kept`] (IterSolve.F90:1108-1118 does not look at the
/// method). Returns the scaling applied with the statistics. Collective.
#[allow(clippy::too_many_arguments)]
pub(crate) fn itermethod_solve(
    ex: &dyn Exchange,
    layout: &DofLayout,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &DistSolveOptions,
    cfg: &IterMethodsConfig,
    kept: &mut elmer_dist::KeptPrecond,
    reuse: bool,
) -> Result<(SolveStats, Option<Scaling>), LinalgError> {
    let n = layout.n_local();
    if b.len() != n || x.len() != n || a.nrows != n {
        return Err(LinalgError::Dim(format!("rhs {}, x {}, matrix {} for {n} local dofs", b.len(), x.len(), a.nrows)));
    }
    // SolveCore.F90:1514-1520: the norm of the unsummed local pieces.
    let mut bb = [b.iter().map(|v| v * v).sum::<f64>()];
    ex.sum_f64(&mut bb);
    if bb[0].sqrt() <= f64::MIN_POSITIVE {
        x.fill(0.0);
        return Ok((SolveStats { iterations: 0, residual: 0.0, status: SolveStatus::Converged }, None));
    }

    let mut a = a.clone();
    let mut b = b.to_vec();
    let (d, rhs_scaling) = if opts.scaling {
        let d = summed_diagonal_scaling(ex, layout, &a);
        for i in 0..n {
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                a.values[k] *= d[i] * d[a.col_idx[k] as usize];
            }
        }
        for (bi, di) in b.iter_mut().zip(&d) {
            *bi *= di;
        }
        let summed = layout.sum_to_owned(ex, &b);
        let mut s = [summed.iter().map(|v| v * v).sum::<f64>()];
        ex.sum_f64(&mut s);
        let bnorm = s[0].sqrt();
        let rhs_scaling = if bnorm < f64::MIN_POSITIVE.sqrt() {
            1.0
        } else {
            b.iter_mut().for_each(|bi| *bi /= bnorm);
            bnorm
        };
        for (xi, di) in x.iter_mut().zip(&d) {
            *xi /= di * rhs_scaling;
        }
        (d, rhs_scaling)
    } else {
        (vec![1.0; n], 1.0)
    };

    let m = DistCsr::from_local(ex, layout, &a).map_err(to_linalg)?.with_ndeg(opts.ndeg);
    let b_own = layout.sum_to_owned(ex, &b);
    let mut x_own = layout.gather_owned(x);
    if !(reuse && kept.is_some()) {
        let prec: Box<dyn Preconditioner<f64>> = match &opts.precond {
            DistPrecond::None => Box::new(elmer_core::IdentityPrecond),
            DistPrecond::Diagonal => Box::new(Ilu::diagonal(m.inside())),
            DistPrecond::Ilu(k) => Box::new(agreed(ex, Ilu::ilu_n(m.inside(), *k))?),
            DistPrecond::Ilut(tol) => Box::new(agreed(ex, Ilu::ilut(m.inside(), *tol))?),
        };
        *kept = Some(prec);
    }
    let prec = kept.as_deref().expect("set above");
    let mut solver = cfg.build_real(m.inside())?;
    let comm: &dyn elmer_core::Communicator = ex;
    let stats = solver.solve(&m.operator(ex), prec, &b_own, &mut x_own, comm)?;
    layout.owned_to_local(ex, &x_own, x);
    for (xi, di) in x.iter_mut().zip(&d) {
        // BackScaleLinearSystem: x * Diag * RhsScaling, left to right.
        *xi = *xi * di * rhs_scaling;
    }
    Ok((stats, opts.scaling.then_some((d, rhs_scaling))))
}

/// A rank-local factorisation result that every rank agrees on.
fn agreed<T>(ex: &dyn Exchange, local: Result<T, LinalgError>) -> Result<T, LinalgError> {
    let mut flag = [if local.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut flag);
    match local {
        Err(e) => Err(e),
        Ok(_) if flag[0] != 0.0 => Err(LinalgError::Unsupported("preconditioner failed on another rank".into())),
        Ok(v) => Ok(v),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prepare_slot_moves_scaling() {
        let mut p = ParamMap::new();
        p.insert("Nonlinear System Consistent Norm", Value::Logical(true));
        prepare_slot(&mut p);
        assert_eq!(p.logical("linear system scaling"), Some(false));
        assert!(scaling_of(&p));
        assert_eq!(p.get("norm permutation"), None);

        let mut q = ParamMap::new();
        q.insert("Linear System Scaling", Value::Logical(false));
        prepare_slot(&mut q);
        assert!(!scaling_of(&q));
    }

    /// A rank without constraint rows has a collection matrix of its base
    /// matrix's pattern: the solve's own flag, not the registered dofs,
    /// says which of the two is being solved.
    #[test]
    fn a_collection_matrix_has_no_ndeg() {
        let a = CsrMatrix { nrows: 3, ncols: 3, row_ptr: vec![0, 1, 2, 3], col_idx: vec![0, 1, 2], values: vec![1.0; 3], diag: None };
        let (ctx, _g) = RankContext::install(Box::new(crate::context::tests::TwoRanks { other: 0.0 }), vec![1], vec![0]);
        ctx.register(&[0], 3, &a);
        let mut p = ParamMap::new();
        assert_eq!(DistIterative::new(&p, &a).expect("base").ndeg(&ctx), 3);
        p.insert(elmer_solver::linsys::COLLECTION_KEY, Value::Logical(true));
        assert_eq!(DistIterative::new(&p, &a).expect("collection").ndeg(&ctx), 0);
    }

    /// Counts its applications.
    struct Counted(std::sync::Arc<std::sync::atomic::AtomicUsize>);

    impl Preconditioner<f64> for Counted {
        fn apply(&self, r: &[f64], z: &mut [f64]) {
            self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            z.copy_from_slice(r);
        }
    }

    /// The IterativeMethods.F90 methods, as HUTI's: the scaling comes back
    /// for the round trip on the system, and a kept preconditioner is used
    /// only with `reuse`.
    #[test]
    fn gcr_returns_its_scaling_and_reuses_a_kept_preconditioner() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let a = CsrMatrix {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 4],
            col_idx: vec![0, 1, 0, 1],
            values: vec![4.0, 1.0, 1.0, 16.0],
            diag: Some(vec![0, 3]),
        };
        let mut p = ParamMap::new();
        p.insert("Linear System Solver", Value::Str("iterative".into()));
        p.insert("Linear System Iterative Method", Value::Str("gcr".into()));
        p.insert("Linear System Preconditioning", Value::Str("ilu0".into()));
        p.insert("Linear System Max Iterations", Value::Integer(vec![20]));
        p.insert("Linear System Convergence Tolerance", Value::Real { rows: 1, cols: 1, data: vec![1e-12] });
        elmer_dist::ThreadComm::run(1, |ex| {
            let layout = DofLayout::new(ex, vec![1, 2], vec![0, 0]).expect("layout");
            let opts = dist_options(&p).expect("options");
            let cfg = IterMethodsConfig::from_params(&p).expect("gcr");
            let b = [5.0, 17.0];
            let applied = std::sync::Arc::new(AtomicUsize::new(0));
            let mut kept: elmer_dist::KeptPrecond = Some(Box::new(Counted(applied.clone())));
            for (reuse, used) in [(true, true), (false, false)] {
                applied.store(0, Ordering::Relaxed);
                let mut x = [0.0; 2];
                let (_, scaling) = itermethod_solve(ex, &layout, &a, &b, &mut x, &opts, &cfg, &mut kept, reuse).expect("solved");
                assert!(x.iter().all(|x| (x - 1.0).abs() < 1e-10), "{x:?}");
                assert_eq!(scaling.expect("scaled").0, vec![0.5, 0.25]);
                assert_eq!(applied.load(Ordering::Relaxed) > 0, used);
            }
        });
    }
}
