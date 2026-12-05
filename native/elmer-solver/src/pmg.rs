//! p-multigrid (`MG Method = p` / `MG PElement = True`): `PMGSolve` and
//! `PMGSweep` (Multigrid.F90:901-1470) as the preconditioner of a Krylov
//! method (`Linear System Preconditioning = Multigrid`, `MultigridPrec`).
//!
//! Each dof has the degree of its basis function (`ElementBasisDegree`
//! over the active elements); level `l` below the top keeps the dofs of
//! degree up to `MG P at Level(l)` (default `l`), in their order, with the
//! submatrix of the top matrix on them (the coarse values copied, not
//! projected). A sweep smooths (`MGSmooth`), injects the residual into the
//! next level down, solves there from zero, adds the correction back by
//! injection and smooths again. The lowest level is a direct solve,
//! factored once for the preconditioner (`mglowest: Linear System
//! Refactorize` only for a new system).
//!
//! As with the algebraic preconditioner, the cycle logs nothing (the
//! preconditioner has no logger); pmultg's and SD_pmultg's `MG Residual`
//! lines were checked against the golden output while porting.
//!
//! Refused: `Edge Basis`, `MG Lowest Linear Solver` other than direct, ILU
//! or ILUT `MG Preconditioning` (the BiCGStab smoother's), `Linear System
//! Solver = Multigrid` with p levels, and parallel runs.

use std::sync::Mutex;

use elmer_core::{CsrMatrix, DirectSolver, ElemId, LinearOperator, Logger, MeshView, ParamMap, Params, NO_DOF};

use crate::error::SolverError;
use crate::multigrid::{e_fmt, Hierarchy, MgOptions};
use crate::sim::Simulation;

const CALLER: &str = "PMGSolve";

/// `Degree(1:n)` of `PMGSolve` (Multigrid.F90:1123-1146) for the solver of
/// slot `ix`: each matrix row's basis degree, 0 where no active element
/// touches it.
pub(crate) fn degrees(sim: &Simulation, ix: usize, mesh: &dyn MeshView, nrows: usize) -> Result<Vec<u32>, SolverError> {
    let slot = &sim.slots[ix];
    let p = &slot.params;
    if p.logical("edge basis") == Some(true) {
        return Err(SolverError::Unsupported("p-multigrid with Edge Basis".into()));
    }
    let id = slot.variable.ok_or_else(|| SolverError::fatal("MultiGridSolve", "solver has no variable"))?;
    let dofs = sim.vars.by_id(id).dofs.max(1);
    let sd = slot
        .dofs
        .as_ref()
        .ok_or_else(|| SolverError::Unsupported("p-multigrid without p elements".into()))?;
    let mut degree = vec![0u32; nrows];
    let mut slots = Vec::new();
    for e in (0..mesh.n_bulk() as u32).map(ElemId) {
        let active = sim.model.body_of_tag(mesh.element(e).tag).is_some_and(|b| sim.model.solver_active_on_body(slot.id, b));
        if !active {
            continue;
        }
        sd.element_slots(e, &mut slots);
        let deg = sd.element_basis_degree(e).map_err(|m| SolverError::Unsupported(format!("p-multigrid: {m}")))?;
        for (&s, &d) in slots.iter().zip(&deg) {
            if s == NO_DOF {
                continue;
            }
            for k in 0..dofs {
                degree[dofs * s as usize + k] = d;
            }
        }
    }
    Ok(degree)
}

/// The p-multigrid preconditioner: the levels' matrices (coarsest first),
/// each level's map from top rows to its own (`Matrix % Eperm`), and the
/// factored lowest level.
pub(crate) struct PmgPrecond {
    h: Hierarchy,
    eperm: Vec<Vec<u32>>,
    lowest: Mutex<Box<dyn DirectSolver<f64> + Send>>,
    opts: MgOptions,
}

/// The p-multigrid preconditioner of the top matrix `a`, the lowest level
/// factored with `direct`.
pub(crate) fn preconditioner(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    degree: &[u32],
    direct: Box<dyn DirectSolver<f64> + Send>,
) -> Result<Box<dyn elmer_core::Preconditioner<f64> + Send>, SolverError> {
    Ok(Box::new(build(p, a, degree, direct)?))
}

/// [`PmgPrecond`] for the top matrix `a`.
fn build(p: &ParamMap, a: &CsrMatrix<f64>, degree: &[u32], mut direct: Box<dyn DirectSolver<f64> + Send>) -> Result<PmgPrecond, SolverError> {
    let total = p
        .integer("mg levels")
        .or_else(|| p.integer("multigrid levels"))
        .map_or(1, |k| k.max(1) as usize);
    if p.get("mg lowest linear solver").is_some_and(|v| !matches!(v, elmer_core::Value::Str(s) if elmer_core::normalize_key(s) == "direct"))
        || p.logical("mg lowest linear solver iterative") == Some(true)
    {
        return Err(SolverError::Unsupported("p-multigrid with an MG Lowest Linear Solver other than direct".into()));
    }
    let prec = p
        .string("mg preconditioning")
        .or_else(|| p.string("linear system preconditioning"))
        .map(elmer_core::normalize_key)
        .unwrap_or_default();
    if prec.starts_with("ilu") {
        return Err(SolverError::Unsupported(format!("p-multigrid with MG Preconditioning = {prec}")));
    }
    let n = a.nrows;
    if degree.len() != n {
        return Err(SolverError::fatal(CALLER, format!("{} degrees for {n} rows", degree.len())));
    }
    // `MG P at Level`, default 1, 2, ..., Level-1.
    let pat: Vec<u32> = match p.get("mg p at level") {
        Some(elmer_core::Value::Integer(v)) => v.iter().map(|&k| k.max(0) as u32).collect(),
        _ => (1..total as u32).collect(),
    };
    if pat.len() + 1 < total {
        return Err(SolverError::fatal(CALLER, format!("MG P at Level has {} entries for MG Levels = {total}", pat.len())));
    }
    // Levels 1..total-1 from the top's rows; the top is the identity.
    let mut eperm = Vec::with_capacity(total);
    let mut mats = Vec::with_capacity(total);
    for l in 1..total {
        let mut ep = vec![NO_DOF; n];
        let mut j = 0u32;
        for (i, &d) in degree.iter().enumerate() {
            if d <= pat[l - 1] {
                ep[i] = j;
                j += 1;
            }
        }
        let mut m = CsrMatrix { nrows: j as usize, ncols: j as usize, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            if ep[i] == NO_DOF {
                continue;
            }
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                let c = ep[a.col_idx[k] as usize];
                if c != NO_DOF {
                    m.col_idx.push(c);
                    m.values.push(a.values[k]);
                }
            }
            m.row_ptr.push(m.values.len());
        }
        eperm.push(ep);
        mats.push(m);
    }
    eperm.push((0..n as u32).collect());
    mats.push(a.clone());
    direct.factor(&mats[0])?;
    let ints = |k: &str| match p.get(k) {
        Some(elmer_core::Value::Integer(v)) => Some(v.iter().map(|&i| i.max(0) as usize).collect::<Vec<_>>()),
        _ => None,
    };
    let multigrid = p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "multigrid");
    let smoother = p
        .string("mg smoother")
        .or_else(|| p.string("linear system iterative method"))
        .map(elmer_core::normalize_key)
        .unwrap_or_else(|| "sgs".into());
    if !["jacobi", "sgs", "bsgs"].contains(&smoother.as_str()) {
        return Err(SolverError::Unsupported(format!("p-multigrid smoother {smoother}")));
    }
    let opts = MgOptions {
        max_iter: p
            .integer("mg max iterations")
            .or_else(|| if multigrid { p.integer("linear system max iterations") } else { Some(1) })
            .unwrap_or(1)
            .max(0) as usize,
        tolerance: p
            .real("mg convergence tolerance")
            .or_else(|| p.real("linear system convergence tolerance"))
            .unwrap_or(0.0),
        level_max_iter: p.integer("mg level max iterations").map_or(1, |k| k.max(0) as usize),
        level_tolerance: p.real("mg level convergence tolerance").unwrap_or(f64::MAX),
        sweeps: vec![1],
        pre: ints("mg pre smoothing iterations").unwrap_or_else(|| vec![1]),
        post: ints("mg post smoothing iterations").unwrap_or_else(|| vec![1]),
        smoother,
    };
    let h = Hierarchy::new(mats.into_iter().map(|m| (m, None)).collect(), None)?;
    Ok(PmgPrecond { h, eperm, lowest: Mutex::new(direct), opts })
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

impl PmgPrecond {
    fn total(&self) -> usize {
        self.h.levels.len()
    }

    /// `PMGSolve` at `level` (1 = lowest).
    fn solve(&self, level: usize, x: &mut [f64], b: &[f64], log: &dyn Logger) -> Result<(), SolverError> {
        let a = &self.h.levels[level - 1].a;
        let n = a.nrows;
        if level <= 1 {
            log.info(CALLER, "Starting lowest linear solver using: direct", 10);
            let mut y = b[..n].to_vec();
            self.lowest.lock().unwrap_or_else(std::sync::PoisonError::into_inner).solve_in_place(&mut y)?;
            x[..n].copy_from_slice(&y);
            return Ok(());
        }
        let mut r = vec![0.0; n];
        a.apply(x, &mut r);
        for (ri, bi) in r.iter_mut().zip(b) {
            *ri = bi - *ri;
        }
        let mut rhs_norm = norm(&b[..n]);
        if rhs_norm < f64::MIN_POSITIVE.sqrt() {
            log.info(CALLER, "Right-hand side is almost zero, not normalizing by it", 8);
            rhs_norm = 1.0;
        }
        let top = level == self.total();
        let (max_iter, tol) = if top {
            (self.opts.max_iter, self.opts.tolerance)
        } else {
            (self.opts.level_max_iter, self.opts.level_tolerance)
        };
        let n2 = self.h.levels[level - 2].a.nrows;
        let mut r2 = vec![0.0; n2];
        let mut x2 = vec![0.0; n2];
        for iter in 1..=max_iter {
            let rnorm = self.sweep(level, x, b, &mut r, &mut r2, &mut x2, log)?;
            log.info(
                CALLER,
                &format!(
                    "MG Residual at level: {level} iter: {iter} is:{}{}{}",
                    e_fmt(rnorm / rhs_norm, 20, 12, 3),
                    e_fmt(rnorm, 20, 12, 3),
                    e_fmt(rhs_norm, 20, 12, 3)
                ),
                5,
            );
            if rnorm.is_nan() || rnorm > 1.0e50 {
                return Err(SolverError::fatal(CALLER, "We seem to have diverged"));
            }
            let done = if top { rnorm / rhs_norm < tol } else { rnorm < tol };
            if done {
                break;
            }
        }
        Ok(())
    }

    /// `PMGSweep`: pre-smooth, inject the residual into the level below,
    /// solve there, add the correction back, post-smooth.
    #[allow(clippy::too_many_arguments)]
    fn sweep(
        &self,
        level: usize,
        x: &mut [f64],
        b: &[f64],
        r: &mut [f64],
        r2: &mut [f64],
        x2: &mut [f64],
        log: &dyn Logger,
    ) -> Result<f64, SolverError> {
        self.h.smooth(level, x, b, r, &self.opts, true)?;
        let (here, below) = (&self.eperm[level - 1], &self.eperm[level - 2]);
        for (&k, &j) in here.iter().zip(below) {
            if j != NO_DOF {
                r2[j as usize] = r[k as usize];
            }
        }
        self.solve(level - 1, x2, r2, log)?;
        for (&k, &j) in here.iter().zip(below) {
            if j != NO_DOF {
                x[k as usize] += x2[j as usize];
            }
        }
        self.h.smooth(level, x, b, r, &self.opts, false)
    }
}

impl elmer_core::Preconditioner<f64> for PmgPrecond {
    /// `MultigridPrec`: the cycle from the initial guess `z = r`.
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        z.copy_from_slice(r);
        if let Err(e) = self.solve(self.total(), z, r, &elmer_core::NullLogger) {
            panic!("MultigridPrec: {e}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 1D Laplacian on `n` nodes.
    fn laplace(n: usize) -> CsrMatrix<f64> {
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            for (j, v) in [(i.wrapping_sub(1), -1.0), (i, 2.0), (i + 1, -1.0)] {
                if j < n {
                    a.col_idx.push(j as u32);
                    a.values.push(v);
                }
            }
            a.row_ptr.push(a.values.len());
        }
        a
    }

    fn params(levels: i32, pat: Option<Vec<i32>>) -> ParamMap {
        let mut p = ParamMap::new();
        p.insert("mg levels", elmer_core::Value::Integer(vec![levels]));
        if let Some(v) = pat {
            p.insert("mg p at level", elmer_core::Value::Integer(v));
        }
        p
    }

    #[test]
    fn levels_keep_the_low_degree_rows_in_order() {
        let a = laplace(4);
        let pmg = build(&params(2, None), &a, &[1, 2, 1, 2], Box::new(elmer_direct::FaerLu::<f64>::new())).expect("pmg");
        assert_eq!(pmg.eperm[0], vec![0, NO_DOF, 1, NO_DOF]);
        // Rows and columns 0 and 2 of the Laplacian: only the diagonals.
        assert_eq!(pmg.h.levels[0].a.values, vec![2.0, 2.0]);
        assert_eq!(pmg.eperm[1], vec![0, 1, 2, 3]);
    }

    #[test]
    fn the_cycle_reduces_the_residual() {
        let a = laplace(7);
        let degree = [1, 3, 2, 4, 1, 2, 4];
        let pmg = build(&params(3, Some(vec![1, 2, 4])), &a, &degree, Box::new(elmer_direct::FaerLu::<f64>::new())).expect("pmg");
        let b = [1.0; 7];
        let mut x = vec![0.0; 7];
        pmg.solve(3, &mut x, &b, &elmer_core::NullLogger).expect("solve");
        let mut r = vec![0.0; 7];
        a.apply(&x, &mut r);
        let res: f64 = r.iter().zip(&b).map(|(ri, bi)| (bi - ri) * (bi - ri)).sum::<f64>().sqrt();
        assert!(res < norm(&b), "{res}");
    }
}
