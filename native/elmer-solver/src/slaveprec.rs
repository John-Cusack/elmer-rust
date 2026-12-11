// SPDX-License-Identifier: LGPL-2.1-or-later
//! The auxiliary-space preconditioner (`Linear System Preconditioning =
//! auxiliary space solver`, IterSolve's `SlavePrec`, VankaCreate.F90:
//! 1099-1325, and `SlavePrecComplex`, :1327-1499): the solvers of the
//! master's `Prec Solvers` run as slaves inside each preconditioning step,
//! on the residual the master exports under `Preconditioning Residual` and
//! returning the correction under `Preconditioning Update`, followed by
//! `MGSmooth` (Smoothers.F90:51) on the master's own system.
//!
//! [`solve`] is SolveLinearSystem's serial iterative solve with it: the
//! system scaled as `ScaleLinearSystem` does, the Krylov method (GCR,
//! through [`elmer_core::PreconditionerMut`]) on it, and the back-scaling.
//! Each step ([`SlavePrec`], the same for both) writes the residual into
//! the `Preconditioning Residual` field (back-scaled,
//! `ScaleLinearSystemVectors`), runs the `j`th `Prec Solvers` slave
//! (`DefaultSlaveSolvers(..., SlaveInd = j)`), reads its correction from
//! `Preconditioning Update` (scaled again), sums the slaves' corrections
//! with the residual updated by the real product of the scaled system
//! (`MatrixVectorMultiply`), and smooths (`MGSmooth`) after each slave
//! (`Additive Smoother`) or once at the end. The master solver is any:
//! the residual and update fields are what it exports under those names.
//!
//! The smoothing step is that of a serial run at the level the
//! preconditioner passes (`Level = 1` without `Additive Smoother`, the
//! slave index with it): `MultiGridTotal` is zero for a solver without a
//! multigrid, so `InvLevel = Level`.
//!
//! Refused: parallel runs, preconditioner reuse, `MG Smoother Normalize
//! Guess`, masked smoothing, smoothers other than `wjacobi` (real) and
//! `csgs` / `icsgs` (complex), a variable longer than its system, and the
//! DefaultSolve options of [`refuse_with`].

use elmer_core::{Communicator, CsrMatrix, Logger, MeshView, ParamMap, Params, Value};
use num_complex::Complex64 as C;

use crate::error::SolverError;
use crate::sim::Simulation;

/// `Linear System Preconditioning = auxiliary space solver` or `slave`
/// (IterSolve.F90:1095, `PRECOND_Slave`) of an iterative solve.
pub(crate) fn wanted(p: &ParamMap) -> bool {
    let iterative = p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "iterative");
    let prec = p.string("linear system preconditioning").map(elmer_core::normalize_key);
    iterative && matches!(prec.as_deref(), Some("auxiliary space solver") | Some("slave"))
}

/// The DefaultSolve options the auxiliary-space path does not combine with.
pub(crate) fn refuse_with(eliminate: bool, acceleration: bool, nt: bool, prec_values: bool, residual_mode: bool) -> Result<(), SolverError> {
    for (on, what) in [
        (eliminate, "Before Linsolve = EliminateDirichlet"),
        (acceleration, "Nonlinear System Acceleration"),
        (nt, "a normal-tangential system"),
        (prec_values, "a preconditioning matrix"),
        (residual_mode, "Linear System Residual Mode"),
    ] {
        if on {
            return Err(SolverError::Unsupported(format!("the auxiliary space preconditioner with {what}")));
        }
    }
    Ok(())
}

/// SolveLinearSystem (SolveCore.F90:1254-1268, 1541, 1715) of the slot
/// `master`'s complex system `a x = b` with the auxiliary space
/// preconditioner, serial: `ScaleLinearSystem`, the complex Krylov method
/// on the scaled system with [`SlavePrecComplex`] as its preconditioner,
/// `BackScaleLinearSystem`. The system and the solution are out of the slot
/// and its variable meanwhile. Returns whether the solve ran (as
/// `solve_linear` does).
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    sim: &mut Simulation,
    master: usize,
    p: &ParamMap,
    a: &mut CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    nullify: bool,
    mesh: &dyn MeshView,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    let complex = p.logical("linear system complex") == Some(true) && p.logical("linear system skip complex") != Some(true);
    if comm.size() > 1 {
        return Err(SolverError::Unsupported("the auxiliary space preconditioner in parallel".into()));
    }
    if crate::linsys::precond_reuse(p) {
        return Err(SolverError::Unsupported("the auxiliary space preconditioner with preconditioner reuse".into()));
    }
    if p.logical("linear system block crs") == Some(false) {
        return Err(SolverError::Unsupported("the auxiliary space preconditioner without Linear System Block CRS".into()));
    }
    if !complex {
        return solve_real(sim, master, p, a, b, x, nullify, mesh, log, comm);
    }
    crate::linsys::complex_backward_error(p)?;
    log.info("SolveLinearSystem", "Assuming complex valued linear system", 6);
    let scale = scaled(p)?;
    let mut ac = crate::linsys::to_complex(a)?;
    let mut bc = crate::linsys::pair_up(b);
    let mut xc = crate::linsys::pair_up(x);
    let scaling = if scale {
        Some(elmer_sparse::scale_system(&mut ac, Some(&mut bc[..]), Some(&mut xc[..]), &scale_options(p, b)?))
    } else {
        None
    };
    if nullify {
        xc.iter_mut().for_each(|v| *v = C::new(0.0, 0.0));
    }
    let r = {
        let ar = crate::linsys::to_interleaved(&ac);
        let mut prec = SlavePrec::new(sim, master, Some(&ac), &ar, scaling.as_ref(), mesh, log, comm)?;
        let mut solver = crate::linsys::complex_method(p, log)?;
        let op = crate::matvec::ElmerComplexMatvec::new(&ac);
        match solver.solve_mut(&op, &mut prec, &bc, &mut xc, comm) {
            Ok(s) => Ok(s.status),
            Err(e) => Err(prec.err.take().unwrap_or(SolverError::Linalg(e))),
        }
    };
    if let Some(rs) = scaling {
        rs.unscale(&mut ac, Some(&mut bc[..]), Some(&mut xc[..]));
    }
    for (k, z) in xc.iter().enumerate() {
        x[2 * k] = z.re;
        x[2 * k + 1] = z.im;
    }
    crate::lin_status::lin_converged(&r?, p, &sim.model.simulation, log, comm)
}

/// The real half of [`solve`]: the section's Krylov method on the scaled
/// system with `SlavePrec` as its preconditioner.
#[allow(clippy::too_many_arguments)]
fn solve_real(
    sim: &mut Simulation,
    master: usize,
    p: &ParamMap,
    a: &mut CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    nullify: bool,
    mesh: &dyn MeshView,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    let scale = scaled(p)?;
    let mut b = b.to_vec();
    let scaling = if scale {
        let opts = scale_options(p, &b)?;
        Some(elmer_sparse::scale_system(a, Some(&mut b[..]), Some(&mut *x), &opts))
    } else {
        None
    };
    if nullify {
        x.iter_mut().for_each(|v| *v = 0.0);
    }
    let r = (|| {
        // The registry's method of the section, its preconditioner aside.
        let mut q = p.clone();
        q.insert("Linear System Preconditioning", Value::Str("none".into()));
        let crate::backend::LinearSolverChoice::Iterative { mut solver, .. } = sim.backends.linear.select_for(&q, a, log)? else {
            return Err(SolverError::fatal("SlavePrec", "the linear solver is not iterative"));
        };
        if p.logical("linear system skip mask") == Some(true) {
            // `MaskedDotProd` and `MaskedNorm` (IterSolve.F90:1447-1451).
            let mask = sim.slots[master].skip_mask.clone().filter(|m| m.len() == a.nrows);
            let mask = mask.ok_or_else(|| SolverError::Unsupported("'Linear System Skip Mask' of a solver without a mask".into()))?;
            if p.string("linear system iterative method").map(elmer_core::normalize_key).as_deref() != Some("gcr") {
                return Err(SolverError::Unsupported("'Linear System Skip Mask' with an iterative method other than GCR".into()));
            }
            let cfg = elmer_itermethods::IterMethodsConfig::from_params(p).map_err(SolverError::Linalg)?;
            solver = Box::new(elmer_itermethods::Gcr::<f64>::new(&cfg).with_mask(mask));
        }
        let dofs = sim.slots[master].variable.map_or(1, |v| sim.vars.by_id(v).dofs);
        let mut prec = SlavePrec::new(sim, master, None, a, scaling.as_ref(), mesh, log, comm)?;
        let op = crate::matvec::ElmerMatvec::new(a, dofs);
        match solver.solve_mut(&op, &mut prec, &b, x, comm) {
            Ok(s) => Ok(s.status),
            Err(e) => Err(prec.err.take().unwrap_or(SolverError::Linalg(e))),
        }
    })();
    if let Some(rs) = scaling {
        rs.unscale(a, Some(&mut b[..]), Some(x));
    }
    crate::lin_status::lin_converged(&r?, p, &sim.model.simulation, log, comm)
}

/// Whether the system is scaled: SlavePrec's `ScaleRHS` and
/// SolveLinearSystem's own scaling, which must agree (with the first and
/// without the second, ScaleLinearSystemVectors has no scaling method,
/// fatal in Elmer).
fn scaled(p: &ParamMap) -> Result<bool, SolverError> {
    let scale_rhs = p.logical("linear system scaling").unwrap_or(true);
    if scale_rhs && p.logical("linear system skip scaling") == Some(true) {
        return Err(SolverError::fatal("ScaleLinearSystemVectors", "Unknown method for back-scaling"));
    }
    Ok(scale_rhs)
}

fn scale_options(p: &ParamMap, b: &[f64]) -> Result<elmer_sparse::ScaleOptions, SolverError> {
    let bnorm = b.iter().fold(0.0, |s, v| s + v * v).sqrt();
    let method = if p.logical("linear system row equilibration") == Some(true) {
        elmer_sparse::ScalingMethod::RowEquilibration
    } else {
        elmer_sparse::ScalingMethod::from_keyword(p.string("linear system scaling method").unwrap_or("diagonal"))?
    };
    Ok(elmer_sparse::ScaleOptions { method, apply: true, rhs_scaling: bnorm != 0.0 })
}

/// `ScaleLinearSystemVectors(Amat, b, n, x, BackScaling)` (MatrixScaling.F90)
/// on real or interleaved vectors, the factors those of the real or complex
/// rows: entry `i` takes factor `i / w`, `w` the vector's entries per row.
fn scale_vectors(scaling: Option<&elmer_sparse::RowScaling>, b: &mut [f64], x: Option<&mut [f64]>, back: bool) -> Result<(), SolverError> {
    use elmer_sparse::ScalingMethod as M;
    let rs = scaling.ok_or_else(|| SolverError::fatal("ScaleLinearSystemVectors", "Unknown method for scaling"))?;

    let d = rs.diag();
    let w = (b.len() / d.len().max(1)).max(1);
    let (rhs, ave) = (rs.rhs_scaling(), rs.ave_scaling());
    match (rs.method(), back) {
        (M::Diagonal, true) => {
            for (i, v) in b.iter_mut().enumerate() {
                *v = *v / d[i / w] * rhs;
            }
            if let Some(x) = x {
                for (i, v) in x.iter_mut().enumerate() {
                    *v = *v * d[i / w] * rhs;
                }
            }
        }
        (M::Diagonal, false) => {
            for (i, v) in b.iter_mut().enumerate() {
                *v = d[i / w] * *v / rhs;
            }
            if let Some(x) = x {
                for (i, v) in x.iter_mut().enumerate() {
                    *v /= d[i / w] * rhs;
                }
            }
        }
        (M::RowEquilibration, true) => {
            for (i, v) in b.iter_mut().enumerate() {
                *v /= d[i / w];
            }
        }
        (M::RowEquilibration, false) => {
            for (i, v) in b.iter_mut().enumerate() {
                *v *= d[i / w];
            }
        }
        (M::Constant, true) => {
            for v in b.iter_mut() {
                *v *= rhs;
            }
            if let Some(x) = x {
                for v in x.iter_mut() {
                    *v *= rhs / ave;
                }
            }
        }
        (M::Constant, false) => {
            for v in b.iter_mut() {
                *v /= rhs;
            }
            if let Some(x) = x {
                for v in x.iter_mut() {
                    *v = ave * *v / rhs;
                }
            }
        }
        (M::None, _) => return Err(SolverError::fatal("ScaleLinearSystemVectors", "Unknown method for scaling")),
    }
    Ok(())
}

/// `SlavePrec(u, v, ipar)` (VankaCreate.F90:1099-1325) and
/// `SlavePrecComplex` (:1327-1499): the preconditioner of the master slot's
/// system, run between the Krylov steps with the whole simulation at hand.
pub(crate) struct SlavePrec<'a> {
    sim: &'a mut Simulation,
    master: usize,
    /// `Amat`, the scaled system the Krylov method iterates on, in its
    /// complex form (for the smoother of a complex system) and its real one
    /// (for `MatrixVectorMultiply`), interleaved if complex.
    ac: Option<&'a CsrMatrix<C>>,
    ar: &'a CsrMatrix<f64>,
    /// `ScaleRHS`: present when the system is scaled.
    scaling: Option<&'a elmer_sparse::RowScaling>,
    additive: bool,
    res: crate::VarId,
    upd: crate::VarId,
    mesh: &'a dyn MeshView,
    log: &'a dyn Logger,
    comm: &'a dyn Communicator,
    /// The error of a failed step, handed back by [`solve`].
    pub(crate) err: Option<SolverError>,
}

impl<'a> SlavePrec<'a> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        sim: &'a mut Simulation,
        master: usize,
        ac: Option<&'a CsrMatrix<C>>,
        ar: &'a CsrMatrix<f64>,
        scaling: Option<&'a elmer_sparse::RowScaling>,
        mesh: &'a dyn MeshView,
        log: &'a dyn Logger,
        comm: &'a dyn Communicator,
    ) -> Result<Self, SolverError> {
        let p = &sim.slots[master].params;
        if !matches!(p.get("prec solvers"), Some(Value::Integer(v)) if !v.is_empty()) {
            return Err(SolverError::Unsupported("the auxiliary space preconditioner without Prec Solvers".into()));
        }
        let additive = p.logical("additive smoother") == Some(true);
        // The keywords MGSmooth reads, checked before the first step.
        Smooth::from_params(p, 1, ac.is_some())?;
        let var = sim.slots[master].variable.ok_or_else(|| SolverError::fatal("SlavePrec", "the solver has no variable"))?;
        // `SIZE(Solver % Variable % Values)`: the variable's values are out
        // for the solve, so its size is the system's (a variable longer
        // than its system is refused here).
        let (dofs, n) = (sim.vars.by_id(var).dofs, ar.nrows);
        let field = |key: &str, what: &str| -> Result<crate::VarId, SolverError> {
            let name = p.string(key).ok_or_else(|| SolverError::fatal("ListGetString", format!("Requested property: [{key}], not found")))?;
            let id = sim.vars.id(name).ok_or_else(|| SolverError::fatal("VariableGet", format!("Could not find variable: {name}")))?;
            let v = sim.vars.by_id(id);
            if v.dofs != dofs {
                return Err(SolverError::fatal("SlavePrec", format!("{what} should have the same count of DOFs as primary variable!")));
            }
            if v.values.len() != n {
                return Err(SolverError::fatal("SlavePrec", format!("{what} should have same size as primary variable!")));
            }
            Ok(id)
        };
        let res = field("preconditioning residual", "Residual")?;
        let upd = field("preconditioning update", "Update")?;
        Ok(SlavePrec { sim, master, ac, ar, scaling, additive, res, upd, mesh, log, comm, err: None })
    }

    /// `TailoredSmooth(dx, res, Level)`, with the slot's mask for `Linear
    /// System Skip Mask`.
    fn smooth(&self, dx: &mut [f64], res: &[f64], level: usize) -> Result<(), SolverError> {
        let s = Smooth::from_params(&self.sim.slots[self.master].params, level, self.ac.is_some())?;
        match self.ac {
            Some(ac) => s.apply(ac, dx, res, self.log),
            None => {
                let mask = self.sim.slots[self.master].skip_mask.as_deref().filter(|_| s.masked);
                s.apply_real(self.ar, dx, res, mask, self.log);
                Ok(())
            }
        }
    }

    /// One preconditioning step `u = M^-1 v` (VankaCreate.F90:1148-1266,
    /// 1352-1465), on interleaved vectors if complex.
    fn step(&mut self, v: &[f64], u: &mut [f64]) -> Result<(), SolverError> {
        let n = v.len();
        let mut res = v.to_vec();
        let mut dx = vec![0.0; n];
        let mut z: Option<Vec<f64>> = None;
        let mut r = vec![0.0; n];
        let key = "Prec Solvers";
        for slave_ind in 1..=10 {
            if slave_ind > 1 {
                // The residual left by the corrections so far: v - Amat z.
                let zz = z.as_deref().ok_or_else(|| SolverError::fatal("SlavePrec", "no cumulative correction"))?;
                r.iter_mut().for_each(|x| *x = 0.0);
                // MatrixVectorMultiply (VankaCreate.F90:1404) of the
                // solver's real matrix, `ndeg` the variable's dofs.
                let dofs = self.sim.slots[self.master].variable.map_or(1, |v| self.sim.vars.by_id(v).dofs);
                crate::matvec::crs_matrix_vector_multiply(self.ar, dofs, zz, &mut r);
                res.copy_from_slice(v);
                for (a, b) in res.iter_mut().zip(&r) {
                    *a -= b;
                }
            }
            if self.scaling.is_some() {
                scale_vectors(self.scaling, &mut res, None, true)?;
            }
            dx.iter_mut().for_each(|x| *x = 0.0);
            // The slaves read the residual and write the update by name.
            self.sim.vars.by_id_mut(self.res).values.copy_from_slice(&res);
            self.sim.vars.by_id_mut(self.upd).values.copy_from_slice(&dx);
            let cnt = self.sim.run_slave_solvers_at(self.master, key, Some(slave_ind), self.mesh, self.log, self.comm)?;
            res.copy_from_slice(&self.sim.vars.by_id(self.res).values);
            dx.copy_from_slice(&self.sim.vars.by_id(self.upd).values);
            if self.scaling.is_some() {
                scale_vectors(self.scaling, &mut res, Some(&mut dx), false)?;
            }
            if self.additive {
                self.smooth(&mut dx, &res, slave_ind)?;
            }
            if cnt == 1 {
                break;
            }
            match z.as_mut() {
                None => z = Some(dx.clone()),
                Some(zz) => {
                    for (a, b) in zz.iter_mut().zip(&dx) {
                        *a += b;
                    }
                }
            }
            if slave_ind == cnt {
                if let Some(zz) = z.as_deref() {
                    dx.copy_from_slice(zz);
                }
                res.copy_from_slice(v);
                break;
            }
        }
        if !self.additive {
            self.smooth(&mut dx, &res, 1)?;
        }
        // The variables keep what Elmer's do at the end of the step.
        self.sim.vars.by_id_mut(self.res).values.copy_from_slice(&res);
        self.sim.vars.by_id_mut(self.upd).values.copy_from_slice(&dx);
        u.copy_from_slice(&dx);
        Ok(())
    }

    /// Keeps a failed step's error for [`solve`].
    fn keep(&mut self, e: SolverError, method: &'static str) -> elmer_core::LinalgError {
        let detail = e.to_string();
        self.err = Some(e);
        elmer_core::LinalgError::Breakdown { method, detail }
    }
}

impl elmer_core::PreconditionerMut<C> for SlavePrec<'_> {
    fn apply_mut(&mut self, r: &[C], z: &mut [C]) -> Result<(), elmer_core::LinalgError> {
        let v: Vec<f64> = r.iter().flat_map(|c| [c.re, c.im]).collect();
        let mut u = vec![0.0; v.len()];
        self.step(&v, &mut u).map_err(|e| self.keep(e, "SlavePrecComplex"))?;
        for (c, p) in z.iter_mut().zip(u.as_chunks::<2>().0) {
            *c = C::new(p[0], p[1]);
        }
        Ok(())
    }
}

impl elmer_core::PreconditionerMut<f64> for SlavePrec<'_> {
    fn apply_mut(&mut self, r: &[f64], z: &mut [f64]) -> Result<(), elmer_core::LinalgError> {
        self.step(r, z).map_err(|e| self.keep(e, "SlavePrec"))
    }
}

/// `MGSmooth`'s keywords for a post-smoothing step (`PreSmooth` and
/// `LowestSmooth` absent) at `InvLevel = level`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Smooth {
    /// `MG Smoother`, else `Linear System Iterative Method`.
    smoother: String,
    /// `MG Post Smoothing Iterations(MIN(InvLevel, SIZE))`, 1 by default.
    rounds: i32,
    /// `MG Smoother Relaxation Factor(MIN(InvLevel, SIZE), 1)`, 1 by default.
    omega: f64,
    /// `Linear System Skip Mask`.
    masked: bool,
}

impl Smooth {
    /// Smoothers.F90:142-224 for a serial run of a real or `complex` system.
    pub(crate) fn from_params(p: &ParamMap, level: usize, complex: bool) -> Result<Self, SolverError> {
        let inv_level = level.max(1);
        let rounds = match p.get("mg post smoothing iterations") {
            Some(Value::Integer(v)) if !v.is_empty() => v[inv_level.min(v.len()) - 1],
            _ => 1,
        };
        // Smoothers.F90:177-195: the 'MG Smoother', else the iterative
        // method; with neither MGSmooth picks 'sgs' or 'bsgs', real
        // smoothers, not ported here.
        let smoother = p
            .string("mg smoother")
            .or_else(|| p.string("linear system iterative method"))
            .map(elmer_core::normalize_key)
            .ok_or_else(|| SolverError::Unsupported("MGSmooth's default smoother (sgs or bsgs)".into()))?;
        let omega = match p.get("mg smoother relaxation factor") {
            None => 1.0,
            Some(Value::Real { data, rows, cols: 1 }) if *rows > 0 => data[inv_level.min(*rows) - 1],
            Some(_) => return Err(SolverError::Unsupported("an MG Smoother Relaxation Factor that is not a column".into())),
        };
        let ported: &[&str] = if complex { &["csgs", "icsgs"] } else { &["wjacobi"] };
        if rounds > 0 && !ported.contains(&smoother.as_str()) {
            // Smoothers.F90:438: an unknown name is fatal; the other known
            // smoothers are not ported on this path.
            return Err(SolverError::Unsupported(format!("MG Smoother = {smoother} in the auxiliary space preconditioner")));
        }
        for k in ["mg smoother reduction tol", "mg smoother normalize guess"] {
            if p.get(k).is_some() {
                return Err(SolverError::Unsupported(format!("'{k}' in the auxiliary space preconditioner")));
            }
        }
        // TailoredSmooth's mask (`Amat % SkipMask`).
        let masked = p.logical("linear system skip mask") == Some(true);
        if masked && complex {
            return Err(SolverError::Unsupported("'Linear System Skip Mask' in the auxiliary space preconditioner of a complex system".into()));
        }
        Ok(Smooth { smoother, rounds, omega, masked })
    }

    /// `MGSmooth` with 'wjacobi', `SmoothedJacobi` (Smoothers.F90:597) with
    /// `InvDiag` (:113-117), zero on the rows of `mask` (:263-278): `rounds`
    /// sweeps `x = x + w (b - A x) InvDiag`.
    pub(crate) fn apply_real(&self, a: &CsrMatrix<f64>, x: &mut [f64], b: &[f64], mask: Option<&[bool]>, log: &dyn elmer_core::Logger) {
        if self.rounds <= 0 {
            log.info("MGSmooth", "Zero smoothing rounds given, doing nothing.", 4);
            return;
        }
        log.info("MGSmooth", &format!("Applying post-smoother: {}", self.smoother), 10);
        let mut inv_diag: Vec<f64> = (0..a.nrows)
            .map(|i| {
                let d = (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i).map_or(0.0, |k| a.values[k]);
                if d != 0.0 { 1.0 / d } else { 0.0 }
            })
            .collect();
        for (d, _) in inv_diag.iter_mut().zip(mask.unwrap_or(&[])).filter(|(_, &s)| s) {
            *d = 0.0;
        }
        let mut r = vec![0.0; x.len()];
        for _ in 0..self.rounds {
            elmer_sparse::spmv(a, x, &mut r);
            for j in 0..x.len() {
                r[j] = b[j] - r[j];
                x[j] += self.omega * r[j] * inv_diag[j];
            }
        }
        log.info("MGSmooth", "Smoothing finished", 12);
    }

    /// `MGSmooth(Solver, A, Mesh, x, b, r, Level, DOFs)` of a serial run:
    /// `ComplexSGS` (Smoothers.F90:1145) for 'csgs', which in a serial run
    /// is `InternalComplexSGS` (Smoothers.F90:915) row for row, on the
    /// complex form `ac` of the interleaved matrix and the interleaved
    /// vectors `x`, `b`. The closing residual `b - A x` (Smoothers.F90:
    /// 431-438) only feeds the returned norm, which SlavePrecComplex reads
    /// for `MG Smoother Normalize Guess` alone (refused), so it is not formed.
    pub(crate) fn apply(&self, ac: &CsrMatrix<C>, x: &mut [f64], b: &[f64], log: &dyn elmer_core::Logger) -> Result<(), SolverError> {
        if self.rounds <= 0 {
            log.info("MGSmooth", "Zero smoothing rounds given, doing nothing.", 4);
            return Ok(());
        }
        log.info("MGSmooth", &format!("Applying post-smoother: {}", self.smoother), 10);
        let mut r = vec![0.0; x.len()];
        crate::pmg::internal_complex_sgs(ac, x, b, &mut r, self.omega, self.rounds as usize)?;
        log.info("MGSmooth", "Smoothing finished", 12);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(kv: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::default();
        for (k, v) in kv {
            p.insert(k, v.clone());
        }
        p
    }

    /// Row equilibration: back-scaling divides each (re, im) pair by its
    /// complex row's factor, scaling multiplies, the update untouched.
    #[test]
    fn row_equilibrated_vectors_scale_by_their_complex_row() {
        let mut a = CsrMatrix {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 1, 2],
            col_idx: vec![0, 1],
            values: vec![C::new(3.0, 4.0), C::new(0.5, 0.0)],
            diag: Some(vec![0, 1]),
        };
        let opts = elmer_sparse::ScaleOptions { method: elmer_sparse::ScalingMethod::RowEquilibration, apply: true, rhs_scaling: true };
        let rs = elmer_sparse::scale_system(&mut a, None, None, &opts);
        let d = rs.diag().to_vec();
        let mut b = vec![1.0, 2.0, 3.0, 4.0];
        let mut x = vec![5.0, 6.0, 7.0, 8.0];
        scale_vectors(Some(&rs), &mut b, Some(&mut x), true).unwrap();
        assert_eq!(b, vec![1.0 / d[0], 2.0 / d[0], 3.0 / d[1], 4.0 / d[1]]);
        scale_vectors(Some(&rs), &mut b, Some(&mut x), false).unwrap();
        assert_eq!(b[2], d[1] * (3.0 / d[1]));
        assert_eq!(x, vec![5.0, 6.0, 7.0, 8.0]);
        assert!(scale_vectors(None, &mut b, None, true).is_err());
    }

    #[test]
    fn the_smoother_keywords_are_read_at_the_level() {
        let p = params(&[
            ("MG Smoother", Value::Str("csgs".into())),
            ("MG Post Smoothing Iterations", Value::Integer(vec![3, 5])),
            ("MG Smoother Relaxation Factor", Value::Real { data: vec![1.0, 0.5], rows: 2, cols: 1 }),
        ]);
        let s = Smooth::from_params(&p, 1, true).unwrap();
        assert_eq!((s.rounds, s.omega), (3, 1.0));
        let s = Smooth::from_params(&p, 7, true).unwrap();
        assert_eq!((s.rounds, s.omega), (5, 0.5));
        let q = params(&[("MG Smoother", Value::Str("cjacobi".into()))]);
        assert!(Smooth::from_params(&q, 1, true).is_err());
        assert!(Smooth::from_params(&ParamMap::default(), 1, true).is_err());
    }

    #[test]
    fn csgs_sweeps_forward_then_backward() {
        // [[2, 1], [1i, 4]] x = b: one forward sweep then one backward one
        // from zero, by hand.
        let ac = CsrMatrix {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 4],
            col_idx: vec![0, 1, 0, 1],
            values: vec![C::new(2.0, 0.0), C::new(1.0, 0.0), C::new(0.0, 1.0), C::new(4.0, 0.0)],
            diag: Some(vec![0, 3]),
        };
        let b = [C::new(1.0, 0.0), C::new(0.0, 2.0)];
        let mut x = [C::new(0.0, 0.0); 2];
        let sweep = |x: &mut [C; 2], i: usize| {
            let s: C = (ac.row_ptr[i]..ac.row_ptr[i + 1]).map(|k| x[ac.col_idx[k] as usize] * ac.values[k]).sum();
            let d = ac.values[ac.diag.as_ref().unwrap()[i]];
            x[i] += (b[i] - s) / d;
        };
        for i in [0, 1, 1, 0] {
            sweep(&mut x, i);
        }
        let s = Smooth { smoother: "csgs".into(), rounds: 1, omega: 1.0, masked: false };
        let mut xr = vec![0.0; 4];
        let br: Vec<f64> = b.iter().flat_map(|c| [c.re, c.im]).collect();
        s.apply(&ac, &mut xr, &br, &elmer_core::NullLogger).unwrap();
        for k in 0..2 {
            assert!((xr[2 * k] - x[k].re).abs() < 1e-15 && (xr[2 * k + 1] - x[k].im).abs() < 1e-15);
        }
    }

    /// Two damped Jacobi sweeps on a 2x2 system, by hand; a zero diagonal
    /// row is left alone, and a real system's vectors scale row by row.
    #[test]
    fn real_smoothing_is_damped_jacobi() {
        let p = params(&[
            ("MG Smoother", Value::Str("wjacobi".into())),
            ("MG Post Smoothing Iterations", Value::Integer(vec![2])),
            ("MG Smoother Relaxation Factor", Value::Real { data: vec![0.5], rows: 1, cols: 1 }),
        ]);
        assert!(Smooth::from_params(&p, 1, true).is_err());
        let s = Smooth::from_params(&p, 1, false).unwrap();
        let mut a = CsrMatrix {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 4],
            col_idx: vec![0, 1, 0, 1],
            values: vec![2.0, 1.0, 1.0, 4.0],
            diag: Some(vec![0, 3]),
        };
        let mut x = vec![0.0, 0.0];
        s.apply_real(&a, &mut x, &[2.0, 8.0], None, &elmer_core::NullLogger);
        // Sweep 1: (0.5, 1); sweep 2: r = (0, 3.5).
        assert_eq!(x, vec![0.5, 1.0 + 0.5 * 3.5 * 0.25]);
        a.values[3] = 0.0;
        let mut x = vec![0.0, 3.0];
        s.apply_real(&a, &mut x, &[2.0, 8.0], None, &elmer_core::NullLogger);
        assert_eq!(x[1], 3.0);
        a.values = vec![4.0, 0.0, 0.0, 16.0];
        let opts = elmer_sparse::ScaleOptions { method: elmer_sparse::ScalingMethod::Diagonal, apply: true, rhs_scaling: false };
        let rs = elmer_sparse::scale_system(&mut a, None, None, &opts);
        let mut b = vec![1.0, 1.0];
        scale_vectors(Some(&rs), &mut b, None, true).unwrap();
        assert_eq!(b, vec![1.0 / rs.diag()[0], 1.0 / rs.diag()[1]]);
    }
}
