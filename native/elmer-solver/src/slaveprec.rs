// SPDX-License-Identifier: LGPL-2.1-or-later
//! The auxiliary-space preconditioner of a complex system
//! (`Linear System Preconditioning = auxiliary space solver`, IterSolve's
//! `SlavePrecComplex`, VankaCreate.F90:1327-1499): the solvers of the
//! master's `Prec Solvers` run as slaves inside each preconditioning step,
//! on the residual the master exports under `Preconditioning Residual` and
//! returning the correction under `Preconditioning Update`, followed by
//! `MGSmooth` (Smoothers.F90:51) on the master's own system.
//!
//! This module holds the smoothing step of a serial run, at the level the
//! preconditioner passes (`Level = 1` without `Additive Smoother`, the
//! slave index with it): `MultiGridTotal` is zero for a solver without a
//! multigrid, so `InvLevel = Level`.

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

/// SolveLinearSystem of the slot `master`'s system `a x = b` with the
/// auxiliary space preconditioner. The system and the solution are out of
/// the slot and its variable meanwhile.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    _sim: &mut Simulation,
    _master: usize,
    _p: &ParamMap,
    _a: &mut CsrMatrix<f64>,
    _b: &[f64],
    _x: &mut [f64],
    _nullify: bool,
    _mesh: &dyn MeshView,
    _log: &dyn Logger,
    _comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    // Wired to SlavePrecComplex in the following commit.
    Err(SolverError::NotWired("preconditioner auxiliary space solver".into()))
}

// Wired into SlavePrecComplex in a following commit.
#[allow(dead_code)]
/// `MGSmooth`'s keywords for a post-smoothing step (`PreSmooth` and
/// `LowestSmooth` absent) at `InvLevel = level`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ComplexSmooth {
    /// `MG Smoother`, else `Linear System Iterative Method`.
    smoother: String,
    /// `MG Post Smoothing Iterations(MIN(InvLevel, SIZE))`, 1 by default.
    rounds: i32,
    /// `MG Smoother Relaxation Factor(MIN(InvLevel, SIZE), 1)`, 1 by default.
    omega: f64,
}

#[allow(dead_code)]
impl ComplexSmooth {
    /// Smoothers.F90:142-224 for a serial run of a complex system.
    pub(crate) fn from_params(p: &ParamMap, level: usize) -> Result<Self, SolverError> {
        let inv_level = level.max(1);
        let rounds = match p.get("mg post smoothing iterations") {
            Some(Value::Integer(v)) if !v.is_empty() => v[inv_level.min(v.len()) - 1],
            _ => 1,
        };
        // Smoothers.F90:177-195: the 'MG Smoother', else the iterative
        // method; with neither MGSmooth picks 'sgs' or 'bsgs', real
        // smoothers of the interleaved system, not ported here.
        let smoother = p
            .string("mg smoother")
            .or_else(|| p.string("linear system iterative method"))
            .map(elmer_core::normalize_key)
            .ok_or_else(|| SolverError::Unsupported("MGSmooth's default real smoother of a complex system".into()))?;
        let omega = match p.get("mg smoother relaxation factor") {
            None => 1.0,
            Some(Value::Real { data, rows, cols: 1 }) if *rows > 0 => data[inv_level.min(*rows) - 1],
            Some(_) => return Err(SolverError::Unsupported("an MG Smoother Relaxation Factor that is not a column".into())),
        };
        if rounds > 0 && !["csgs", "icsgs"].contains(&smoother.as_str()) {
            // Smoothers.F90:438: an unknown name is fatal; the known real
            // smoothers and 'cjacobi' are not ported on this path.
            return Err(SolverError::Unsupported(format!("MG Smoother = {smoother} in the auxiliary space preconditioner")));
        }
        for k in ["mg smoother reduction tol", "mg smoother normalize guess"] {
            if p.get(k).is_some() {
                return Err(SolverError::Unsupported(format!("'{k}' in the auxiliary space preconditioner")));
            }
        }
        Ok(ComplexSmooth { smoother, rounds, omega })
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

    #[test]
    fn the_smoother_keywords_are_read_at_the_level() {
        let p = params(&[
            ("MG Smoother", Value::Str("csgs".into())),
            ("MG Post Smoothing Iterations", Value::Integer(vec![3, 5])),
            ("MG Smoother Relaxation Factor", Value::Real { data: vec![1.0, 0.5], rows: 2, cols: 1 }),
        ]);
        let s = ComplexSmooth::from_params(&p, 1).unwrap();
        assert_eq!((s.rounds, s.omega), (3, 1.0));
        let s = ComplexSmooth::from_params(&p, 7).unwrap();
        assert_eq!((s.rounds, s.omega), (5, 0.5));
        let q = params(&[("MG Smoother", Value::Str("cjacobi".into()))]);
        assert!(ComplexSmooth::from_params(&q, 1).is_err());
        assert!(ComplexSmooth::from_params(&ParamMap::default(), 1).is_err());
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
        let s = ComplexSmooth { smoother: "csgs".into(), rounds: 1, omega: 1.0 };
        let mut xr = vec![0.0; 4];
        let br: Vec<f64> = b.iter().flat_map(|c| [c.re, c.im]).collect();
        s.apply(&ac, &mut xr, &br, &elmer_core::NullLogger).unwrap();
        for k in 0..2 {
            assert!((xr[2 * k] - x[k].re).abs() < 1e-15 && (xr[2 * k + 1] - x[k].im).abs() < 1e-15);
        }
    }
}
