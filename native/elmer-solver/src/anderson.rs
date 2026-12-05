//! `NonlinearAcceleration` (SolveCore.F90:61): Anderson acceleration of a
//! solver's nonlinear iteration, `Nonlinear System Acceleration = True`.
//!
//! Before the linear solve the residual `A x - b` of the current iterate
//! and the iterate itself go to the front of a history of `Nonlinear
//! System Acceleration Interval` vectors. With `Nonlinear System
//! Acceleration Relaxation` the solution after the solve is mixed with the
//! history (`AndersonMinimize`); without it, every `Interval` iterations the
//! history's combination replaces the solve. The Fortran keeps the history
//! in SAVEd variables, for one solver only.
//!
//! Not ported (refused by the caller): `Nonlinear System Acceleration
//! Scaled`, `Linear System Acceleration Interval` (`AndersonGuess`) and a
//! partitioned run (`ParallelDot`, `ParallelMatrixVector`).

use std::collections::VecDeque;

use elmer_core::{CsrMatrix, Params};

use crate::error::SolverError;

/// The SAVEd state of `NonlinearAcceleration`.
#[derive(Debug, Clone)]
pub(crate) struct Anderson {
    /// `AndersonInterval` (= `AndersonVecs`, no linear interval).
    interval: usize,
    /// `AndersonRelax`, when `DoRelax`.
    relax: Option<f64>,
    keep_basis: bool,
    /// `Nonlinear System Acceleration First Iteration`, when given.
    first: Option<i32>,
    iters_cnt: usize,
    vecs_cnt: usize,
    /// `AndersonBasis(1..)`: (iterate, residual), newest first; always
    /// `interval` long (zeros before they are filled).
    basis: VecDeque<(Vec<f64>, Vec<f64>)>,
    /// `Alphas`: kept across calls, as the Fortran's SAVEd array.
    alphas: Vec<f64>,
}

impl Anderson {
    /// The first visit: `Allocating structures for solution history`.
    pub(crate) fn new(p: &dyn Params, n: usize) -> Result<Self, SolverError> {
        let interval = p.integer("nonlinear system acceleration interval").unwrap_or(0);
        let lin = p.integer("linear system acceleration interval").unwrap_or(0);
        if lin != 0 {
            return Err(SolverError::Unsupported("Linear System Acceleration Interval (AndersonGuess)".into()));
        }
        if interval <= 0 {
            return Err(SolverError::fatal("NonlinearAcceleration", "Both acceleration intervals are zero!"));
        }
        let interval = interval as usize;
        Ok(Self {
            interval,
            relax: p.real("nonlinear system acceleration relaxation"),
            keep_basis: p.logical("nonlinear system acceleration keep vectors") == Some(true),
            first: p.integer("nonlinear system acceleration first iteration"),
            iters_cnt: 0,
            vecs_cnt: 0,
            basis: (0..interval).map(|_| (vec![0.0; n], vec![0.0; n])).collect(),
            alphas: vec![0.0; interval],
        })
    }

    /// `PreSolve`: returns `NoSolve`, whether `x` already holds the
    /// accelerated iterate and the linear solve is to be skipped.
    /// `matvec` is `MatrixVectorMultiply( A, x, TmpVec )`.
    pub(crate) fn pre_solve(
        &mut self,
        iter: i64,
        x: &mut [f64],
        b: &[f64],
        matvec: impl Fn(&[f64], &mut [f64]),
    ) -> Result<bool, SolverError> {
        let n = x.len();
        if self.basis[0].0.len() != n || b.len() != n {
            return Err(SolverError::Unsupported("NonlinearAcceleration: the system size changed".into()));
        }
        if iter == 1 {
            self.iters_cnt = 0;
            if !self.keep_basis {
                self.vecs_cnt = 0;
            }
        }
        self.iters_cnt += 1;
        self.vecs_cnt += 1;
        let mut tmp = vec![0.0; n];
        matvec(x, &mut tmp);
        for (t, bi) in tmp.iter_mut().zip(b) {
            *t -= bi;
        }
        // AndersonTmp = Basis(last); shift; Basis(1) = AndersonTmp.
        let mut front = self.basis.pop_back().expect("interval > 0");
        front.0.copy_from_slice(x);
        front.1 = tmp;
        self.basis.push_front(front);
        if self.relax.is_none() && self.vecs_cnt >= self.interval && self.iters_cnt >= self.interval {
            self.minimize(x);
            self.iters_cnt = 0;
            return Ok(true);
        }
        Ok(false)
    }

    /// The post-solution step: with `DoRelax`, `AndersonMinimize`.
    pub(crate) fn post_solve(&mut self, x: &mut [f64]) {
        if self.relax.is_some() {
            self.minimize(x);
        }
    }

    /// `AndersonMinimize`.
    fn minimize(&mut self, x: &mut [f64]) {
        let m = self.iters_cnt.min(self.interval);
        // ListGetInteger's 0 when absent with DoRelax, else the interval.
        let min_n = match (self.first, self.relax) {
            (Some(f), _) => f as i64,
            (None, Some(_)) => 0,
            (None, None) => self.interval as i64,
        };
        if (m as i64) < min_n {
            return;
        }
        // `AndersonRelax` is 0 when the keyword is absent (ListGetCReal).
        let relax = self.relax.unwrap_or(0.0);
        if m == 1 {
            let prev = &self.basis[0].0;
            for (xi, pi) in x.iter_mut().zip(prev) {
                *xi = relax * *xi + (1.0 - relax) * pi;
            }
            return;
        }
        self.alphas[0] = 1.0;
        let mut tmp = self.basis[0].1.clone();
        for k in 1..m {
            let r = &self.basis[k].1;
            // MyDot: DOT_PRODUCT, a sum from the first term.
            let rr = r.iter().fold(0.0, |s, v| s + v * v);
            let rb = r.iter().zip(&tmp).fold(0.0, |s, (v, t)| s + v * t);
            let a = -rb / rr;
            self.alphas[k] = a;
            for (t, v) in tmp.iter_mut().zip(r) {
                *t += a * v;
            }
        }
        let sum = self.alphas[..m].iter().fold(0.0, |s, a| s + a);
        for a in self.alphas.iter_mut() {
            *a /= sum;
        }
        if self.relax.is_some() {
            for a in self.alphas.iter_mut() {
                *a *= 1.0 - relax;
            }
            for xi in x.iter_mut() {
                *xi *= relax;
            }
            for k in 0..m {
                let (it, a) = (&self.basis[k].0, self.alphas[k]);
                for (xi, v) in x.iter_mut().zip(it) {
                    *xi += a * v;
                }
            }
        } else {
            let a0 = self.alphas[0];
            for (xi, v) in x.iter_mut().zip(&self.basis[0].0) {
                *xi = a0 * v;
            }
            for k in 1..m {
                let (it, a) = (&self.basis[k].0, self.alphas[k]);
                for (xi, v) in x.iter_mut().zip(it) {
                    *xi += a * v;
                }
            }
        }
    }
}

/// `MatrixVectorMultiply( A, x, v )` of a serial run.
pub(crate) fn matvec(a: &CsrMatrix<f64>, ndeg: usize) -> impl Fn(&[f64], &mut [f64]) + '_ {
    move |u, v| crate::matvec::crs_matrix_vector_multiply(a, ndeg, u, v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ParamMap, Value};

    fn params(relax: Option<f64>) -> ParamMap {
        let mut p = ParamMap::default();
        p.insert("Nonlinear System Acceleration Interval", Value::Integer(vec![2]));
        if let Some(r) = relax {
            p.insert("Nonlinear System Acceleration Relaxation", Value::Real { rows: 1, cols: 1, data: vec![r] });
        }
        p
    }

    /// With the relaxation: the first iteration mixes the solve with the
    /// previous iterate; the second combines the two residuals.
    #[test]
    fn relaxed_history_mixes_the_iterates() {
        let mut acc = Anderson::new(&params(Some(0.7)), 2).unwrap();
        let ident = |u: &[f64], v: &mut [f64]| v.copy_from_slice(u);
        let b = [1.0, 2.0];
        let mut x = [0.5, 0.5];
        assert!(!acc.pre_solve(1, &mut x, &b, ident).unwrap());
        x = [1.0, 2.0];
        acc.post_solve(&mut x);
        // m = 1: 0.7 x + 0.3 x_prev.
        assert_eq!(x, [0.7 * 1.0 + (1.0 - 0.7) * 0.5, 0.7 * 2.0 + (1.0 - 0.7) * 0.5]);
        let x1 = x;
        assert!(!acc.pre_solve(2, &mut x, &b, ident).unwrap());
        x = [1.0, 2.0];
        acc.post_solve(&mut x);
        // Residuals r1 = x1 - b (newest), r2 = x0 - b.
        let r1 = [x1[0] - 1.0, x1[1] - 2.0];
        let r2 = [0.5 - 1.0, 0.5 - 2.0];
        let rr = r2[0] * r2[0] + r2[1] * r2[1];
        let rb = r2[0] * r1[0] + r2[1] * r1[1];
        let a2 = -rb / rr;
        let s = 1.0 + a2;
        let (a1, a2) = ((1.0 / s) * (1.0 - 0.7), (a2 / s) * (1.0 - 0.7));
        let want = [0.7 * 1.0 + a1 * x1[0] + a2 * 0.5, 0.7 * 2.0 + a1 * x1[1] + a2 * 0.5];
        assert_eq!(x, want);
    }

    /// Without it: every `Interval` iterations the combination replaces
    /// the solve.
    #[test]
    fn unrelaxed_history_skips_the_solve() {
        let mut acc = Anderson::new(&params(None), 1).unwrap();
        let ident = |u: &[f64], v: &mut [f64]| v.copy_from_slice(u);
        let mut x = [3.0];
        assert!(!acc.pre_solve(1, &mut x, &[1.0], ident).unwrap());
        x = [2.0];
        assert!(acc.pre_solve(2, &mut x, &[1.0], ident).unwrap());
        // r1 = 1, r2 = 2: alpha2 = -1/2, sum 1/2: x = 2 * 2 - 1 * 3.
        assert_eq!(x, [1.0]);
    }
}
