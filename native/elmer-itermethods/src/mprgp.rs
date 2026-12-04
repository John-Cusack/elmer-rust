//! MPRGP, the modified proportioning and reduced gradient projection method
//! for a symmetric system with one bound on every unknown
//! (`itermethod_mprgp` and `MPRGP`, IterativeMethods.F90:1946-2450).
//!
//! The bound `c` is the solver variable's `LowerLimit` when it has one, else
//! its `UpperLimit` (`PopulateLimiterValues`), scaled as the system is; the
//! caller supplies it. The loop runs while `||gp|| > Linear System
//! Convergence Tolerance` (an absolute bound on the projected gradient)
//! and at most `Linear System Max Iterations` times. As in the Fortran the
//! preconditioner overwrites the gradient (`pcondrsubr( g, z )`), which
//! only an identity preconditioner leaves alone.

use crate::config::IterMethodsConfig;
use crate::finish;
use crate::ops::{dot, nrm2};
use elmer_core::{Communicator, IterativeSolver, LinalgError, LinearOperator, Preconditioner, SolveStats};

/// The bound-constrained solver of one solve.
#[derive(Clone, Debug)]
pub struct Mprgp {
    epsr: f64,
    maxit: usize,
    gamma: f64,
    tol_factor: f64,
    adapt: bool,
    /// The bound, `c`.
    c: Vec<f64>,
    /// `bs`: 1 for a lower bound, -1 for an upper one.
    bs: f64,
}

impl Mprgp {
    /// `c` is an upper bound when `upper`, else a lower one.
    pub fn new(cfg: &IterMethodsConfig, c: Vec<f64>, upper: bool) -> Self {
        Mprgp {
            epsr: cfg.tolerance,
            maxit: cfg.max_iterations,
            gamma: cfg.mprgp_gamma,
            tol_factor: cfg.mprgp_tol_factor,
            adapt: cfg.mprgp_adapt,
            c,
            bs: if upper { -1.0 } else { 1.0 },
        }
    }
}

/// The gradient's parts after `x` or `g` moved: the free set `J`, the free
/// gradient `gf`, the chopped gradient `gc`, the reduced free gradient `gr`
/// and the projected gradient `gp = gf + gc`.
struct Parts {
    j: Vec<bool>,
    gf: Vec<f64>,
    gc: Vec<f64>,
    gr: Vec<f64>,
    gp: Vec<f64>,
}

impl Mprgp {
    fn free(&self, x: &[f64], j: &mut [bool]) {
        const TOL: f64 = 1.0e-12;
        for i in 0..x.len() {
            j[i] = if self.bs == 1.0 { x[i] > self.c[i] + TOL } else { x[i] < self.c[i] - TOL };
        }
    }

    fn split(&self, x: &[f64], g: &[f64], lal: f64, s: &mut Parts) {
        for i in 0..x.len() {
            s.gf[i] = if s.j[i] { g[i] } else { 0.0 };
            s.gc[i] = if s.j[i] {
                0.0
            } else if self.bs == 1.0 {
                g[i].min(0.0)
            } else {
                g[i].max(0.0)
            };
            s.gr[i] = if !s.j[i] {
                0.0
            } else if self.bs == 1.0 {
                (lal * (x[i] - self.c[i])).min(s.gf[i])
            } else {
                (lal * (x[i] - self.c[i])).max(s.gf[i])
            };
            s.gp[i] = s.gf[i] + s.gc[i];
        }
    }

    /// `z = g; CALL pcondrsubr( g, z ); WHERE (.NOT. J) z = 0`.
    fn precondition(m: &dyn Preconditioner<f64>, g: &mut [f64], z: &mut [f64], j: &[bool]) {
        z.copy_from_slice(g);
        m.apply(z, g);
        for i in 0..z.len() {
            if !j[i] {
                z[i] = 0.0;
            }
        }
    }

    /// `estimate_matrix_norm( n, 10, lAl )`: ten power iterations from the
    /// constant vector.
    fn estimate_matrix_norm(a: &dyn LinearOperator<f64>, n: usize, comm: &dyn Communicator) -> f64 {
        let mut v = vec![1.0 / n as f64; n];
        let mut w = vec![0.0; n];
        for _ in 0..10 {
            a.apply(&v, &mut w);
            let normv = nrm2(comm, &w);
            if normv <= 0.0 {
                break;
            }
            for i in 0..n {
                v[i] = w[i] / normv;
            }
        }
        a.apply(&v, &mut w);
        nrm2(comm, &w)
    }
}

impl IterativeSolver<f64> for Mprgp {
    fn solve(
        &mut self,
        a: &dyn LinearOperator<f64>,
        m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        comm: &dyn Communicator,
    ) -> Result<SolveStats, LinalgError> {
        if comm.size() > 1 {
            return Err(LinalgError::Unsupported("MPRGP in parallel".into()));
        }
        let n = b.len();
        if x.len() != n || self.c.len() < n {
            return Err(LinalgError::Dim("MPRGP: the bound and the system differ in size".into()));
        }
        let bs = self.bs;
        let c = self.c.clone();
        let eps_local = f64::EPSILON;
        let mut g = vec![0.0; n];
        a.apply(x, &mut g);
        for i in 0..n {
            g[i] -= b[i];
        }
        let mut s = Parts { j: vec![false; n], gf: vec![0.0; n], gc: vec![0.0; n], gr: vec![0.0; n], gp: vec![0.0; n] };
        self.free(x, &mut s.j);
        let mut lal = Self::estimate_matrix_norm(a, n, comm);
        if lal <= 0.0 {
            lal = 1.0;
        }
        let mut alpha = 1.0 / lal;
        self.split(x, &g, lal, &mut s);
        let mut z = vec![0.0; n];
        Self::precondition(m, &mut g, &mut z, &s.j);
        let mut p = z.clone();
        let mut ap = vec![0.0; n];
        let mut yy = vec![0.0; n];
        let mut agr = vec![0.0; n];
        let mut iters = 0usize;
        let mut converged = false;
        let mut halted: Option<String> = None;
        while nrm2(comm, &s.gp) > self.epsr && iters < self.maxit {
            iters += 1;
            if dot(comm, &s.gc, &s.gc) <= self.gamma * self.gamma * dot(comm, &s.gr, &s.gf) {
                a.apply(&p, &mut ap);
                let rtp = dot(comm, &z, &g);
                let pap = dot(comm, &p, &ap);
                if pap.abs() < eps_local {
                    if nrm2(comm, &s.gp) < self.tol_factor * self.epsr {
                        converged = true;
                        break;
                    }
                    halted = Some("p'*A*p nearly zero, stopping".into());
                    break;
                }
                let acg = rtp / pap;
                for i in 0..n {
                    yy[i] = x[i] - acg * p[i];
                }
                let n_beyond = (0..n).filter(|&i| bs * yy[i] < bs * c[i]).count();
                if n_beyond == 0 {
                    x.copy_from_slice(&yy);
                    for i in 0..n {
                        g[i] -= acg * ap[i];
                    }
                    self.free(x, &mut s.j);
                    Self::precondition(m, &mut g, &mut z, &s.j);
                    let beta = dot(comm, &z, &ap) / pap;
                    for i in 0..n {
                        p[i] = z[i] - beta * p[i];
                    }
                    self.split(x, &g, lal, &mut s);
                } else {
                    // MINVAL( (x-c)/p, p_mask ): HUGE over an empty mask.
                    let mut a_f = f64::MAX;
                    for i in 0..n {
                        if bs * p[i] > 0.0 && s.j[i] {
                            a_f = a_f.min((x[i] - c[i]) / p[i]);
                        }
                    }
                    if a_f < 0.0 {
                        a_f = 0.0;
                    }
                    for i in 0..n {
                        let v = x[i] - a_f * p[i];
                        x[i] = if bs == 1.0 { v.max(c[i]) } else { v.min(c[i]) };
                    }
                    self.free(x, &mut s.j);
                    for i in 0..n {
                        g[i] -= a_f * ap[i];
                    }
                    if self.adapt {
                        a.apply(&s.gr, &mut agr);
                        let grg = dot(comm, &s.gr, &g);
                        let gragr = dot(comm, &s.gr, &agr);
                        if gragr.abs() < eps_local {
                            alpha = 1.0 / lal;
                        } else {
                            alpha = grg / gragr;
                            if alpha <= 0.0 || alpha > 1.0 / lal {
                                alpha = 1.0 / lal;
                            }
                        }
                    }
                    for i in 0..n {
                        if s.j[i] {
                            let v = x[i] - alpha * g[i];
                            x[i] = if bs == 1.0 { v.max(c[i]) } else { v.min(c[i]) };
                        }
                    }
                    a.apply(x, &mut g);
                    for i in 0..n {
                        g[i] -= b[i];
                    }
                    Self::precondition(m, &mut g, &mut z, &s.j);
                    p.copy_from_slice(&z);
                    self.split(x, &g, lal, &mut s);
                }
            } else {
                a.apply(&s.gc, &mut ap);
                let pap = dot(comm, &s.gc, &ap);
                if pap.abs() < eps_local {
                    if nrm2(comm, &s.gp) < self.tol_factor * self.epsr {
                        converged = true;
                        break;
                    }
                    halted = Some("denominator gc*A*gc in proportioning step nearly zero, stopping".into());
                    break;
                }
                let acg = dot(comm, &s.gc, &g) / pap;
                for i in 0..n {
                    let v = x[i] - acg * s.gc[i];
                    x[i] = if bs == 1.0 { v.max(c[i]) } else { v.min(c[i]) };
                }
                self.free(x, &mut s.j);
                for i in 0..n {
                    g[i] -= acg * ap[i];
                }
                Self::precondition(m, &mut g, &mut z, &s.j);
                p.copy_from_slice(&z);
                self.split(x, &g, lal, &mut s);
            }
        }
        if let Some(why) = halted {
            // CALL Fatal in the Fortran.
            return Err(LinalgError::Breakdown { method: "itermethod_mprgp", detail: why });
        }
        let final_norm_gp = nrm2(comm, &s.gp);
        if !converged {
            converged = final_norm_gp <= self.epsr;
        }
        Ok(finish(iters, final_norm_gp, converged, false, None))
    }
}
