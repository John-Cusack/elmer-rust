//! `Linear System Solver = feti` (`FetiSolver`, Feti.F90:2943) as
//! `SolveLinearSystem` runs it (SolveCore.F90:1540, 1685, 1718):
//! `ScaleLinearSystem` with the summed diagonal, `elmer-dist`'s
//! [`feti_solve`] on the unsummed local matrix, then
//! `BackScaleLinearSystem`.

use elmer_core::{
    normalize_key, CsrMatrix, IterativeSolver, LinalgError, LinearOperator, ParamMap, Params, Preconditioner, SolveStats,
};
use elmer_dist::{feti_solve, rhs_round_trip, scale_diagonal, scaling_round_trip, FetiOptions, FetiSystem};
use elmer_solver::{Model, SolverError};

use crate::backend::{scaling_of, to_linalg};
use crate::context::RankContext;

/// What a FETI solver section asks for that is not ported, refused before
/// the mesh is read.
pub fn check(model: &Model, id: usize, p: &ParamMap, np: usize) -> Result<(), SolverError> {
    if np <= 1 {
        // CheckLinearSolverOptions (MainUtils.F90:185).
        return Err(SolverError::fatal("CheckLinearSolverOptions", "Feti not usable in serial!"));
    }
    let refuse = |m: &str| Err(SolverError::Unsupported(format!("Solver {id}: Linear System Solver = feti with {m}")));
    FetiOptions::from_params(p)?;
    scaled(p)?;
    if p.string("element").is_some() || model.equations.iter().any(|e| e.string("element").is_some()) {
        return refuse("an Element definition");
    }
    for k in [
        "linear system complex",
        "discontinuous galerkin",
        "eigen analysis",
        "harmonic analysis",
        "constraint modes analysis",
        "apply mortar bcs",
        "apply contact bcs",
        "apply conforming bcs",
        "apply limiter",
    ] {
        if p.logical(k) == Some(true) {
            return refuse(k);
        }
    }
    Ok(())
}

/// Whether `ScaleLinearSystem` scales the section's system, by its diagonal
/// (MatrixScaling.F90:84-108).
fn scaled(p: &ParamMap) -> Result<bool, SolverError> {
    if !scaling_of(p) || p.logical("linear system skip scaling") == Some(true) {
        return Ok(false);
    }
    if p.logical("linear system row equilibration") == Some(true) {
        return Err(SolverError::Unsupported("Linear System Row Equilibration with feti".into()));
    }
    match p.string("linear system scaling method").map(normalize_key).as_deref() {
        None | Some("diagonal") => Ok(true),
        Some("none") => Ok(false),
        Some(m) => Err(SolverError::Unsupported(format!("Linear System Scaling Method = {m} with feti"))),
    }
}

/// The registry's factory.
pub(crate) fn solver(p: &ParamMap, a: &CsrMatrix<f64>, _ndeg: usize) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Ok(Box::new(Feti { opts: FetiOptions::from_params(p)?, scaling: scaled(p)?, params: p.clone(), a: a.clone(), diag: None }))
}

struct Feti {
    opts: FetiOptions,
    scaling: bool,
    /// For the direct solver of the local systems.
    params: ParamMap,
    a: CsrMatrix<f64>,
    /// The scaling applied, for [`after_solve`](IterativeSolver::after_solve).
    diag: Option<(Vec<f64>, f64)>,
}

impl IterativeSolver<f64> for Feti {
    fn solve(
        &mut self,
        _a: &dyn LinearOperator<f64>,
        _m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        _comm: &dyn elmer_core::Communicator,
    ) -> Result<SolveStats, LinalgError> {
        let ctx = RankContext::current().ok_or_else(|| LinalgError::Unsupported("feti outside a partitioned run".into()))?;
        let layout = ctx.layout_of(&self.a).map_err(to_linalg)?;
        if ctx.dofs_of(&self.a) != 1 {
            return Err(LinalgError::Unsupported("Linear System Solver = feti with more than one dof per node".into()));
        }
        let n = layout.n_local();
        let mut constrained = vec![false; n];
        for r in ctx.dirichlet_rows(&self.a) {
            constrained[r as usize] = true;
        }
        let conditions = ctx.feti_conditions(&self.a);
        let (mut a, mut b) = (self.a.clone(), b.to_vec());
        if self.scaling {
            self.diag = Some(scale_diagonal(&*ctx.ex, &layout, &mut a, &mut b, x));
        }
        let mut direct = elmer_solver::linsys::direct_solver(&self.params).map_err(|e| LinalgError::Unsupported(e.to_string()))?;
        let sys = FetiSystem {
            a: &a,
            b: &b,
            diag: self.diag.as_ref().map(|(d, _)| &d[..]),
            constrained: &constrained,
            conditions: &conditions,
        };
        let stats = feti_solve(&*ctx.ex, &layout, &sys, &self.opts, &mut *direct, x)?;
        if let Some((d, rhs_scaling)) = &self.diag {
            for (xi, di) in x.iter_mut().zip(d) {
                *xi = *xi * di * rhs_scaling;
            }
        }
        Ok(stats)
    }

    /// The round trip of the system through the scaling, as after any other
    /// partitioned solve.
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
