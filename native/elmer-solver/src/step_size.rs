//! `CheckStepSize` (SolverBasics.F90:5712): the line search of a nonlinear
//! iteration (`Nonlinear System Linesearch = True`). After each assembly
//! with the new iterate `x` the cost of `A(x) x - b(x)` is compared with
//! the one of the last accepted iterate `x0`. A step that does not lower it
//! enough is rejected and `x = x0 + alpha (x1 - x0)` is tried instead, with
//! a smaller extent `alpha` each time.
//!
//! `Nonlinear System Linesearch Search Mode = 1` (the default, the
//! Armijo-Goldstein criterion with successive relaxation) is ported, with
//! the four cost modes. The bisection modes 2 and 3, `Nonlinear System
//! Linesearch Filename` and parallel runs are refused.
//! `Nonlinear System Linesearch Newton` only writes the caller's
//! `FirstIter`, which `CoupledSolver` passes as the expression
//! `iter == 1` (MainUtils.F90:3895), so it changes nothing there.

use elmer_core::{CsrMatrix, Logger, ParamMap, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::{es, g};
use crate::matvec::crs_matrix_vector_multiply;
use crate::norm::{compute_norm, select_norm_entries, NormSpec};
use crate::solver::SolverCtx;

const CALLER: &str = "CheckStepSize";

/// The keywords `CheckStepSize` reads at the first iteration.
#[derive(Clone, Debug)]
struct Settings {
    /// `Nonlinear System Linesearch Cost Mode`, 1 to 4: the residual norm,
    /// `x.(Ax - 2b)/2`, `x.(Ax - b)`, the sum of the residual of one dof.
    cost_mode: usize,
    orthogonal: bool,
    nonlin_tol: f64,
    lin_tol: f64,
    residual_measure: bool,
    max_tests: usize,
    /// `Nonlinear System Linesearch Limit`.
    limit: f64,
    /// `Nonlinear System Linesearch Factor`.
    factor: f64,
    /// `Nonlinear System Linesearch Force Index`, 1-based.
    force_dof: usize,
}

impl Settings {
    fn read(p: &ParamMap, dofs: usize, log: &dyn Logger) -> Result<Self, SolverError> {
        if let Some(mode) = p.integer("nonlinear system linesearch search mode").filter(|&m| m != 1) {
            return Err(SolverError::Unsupported(format!("Nonlinear System Linesearch Search Mode = {mode}")));
        }
        if p.get("nonlinear system linesearch filename").is_some() {
            return Err(SolverError::Unsupported("Nonlinear System Linesearch Filename".into()));
        }
        let cost_mode = p.integer("nonlinear system linesearch cost mode").unwrap_or(1);
        if !(1..=4).contains(&cost_mode) {
            return Err(SolverError::fatal(CALLER, format!("Unknown CostMode: {cost_mode}")));
        }
        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(0);
        if max_iter <= 2 {
            log.warn(CALLER, &format!("For linesearch to work the nonlin iterations should be larger: {max_iter}"));
        }
        let force_dof = p.integer("nonlinear system linesearch force index").map_or(dofs, |k| k.max(0) as usize);
        if !(1..=dofs).contains(&force_dof) {
            return Err(SolverError::fatal(CALLER, format!("Linesearch Force Index {force_dof} of {dofs} dofs")));
        }
        Ok(Self {
            cost_mode: cost_mode as usize,
            orthogonal: p.logical("nonlinear system linesearch orthogonal") == Some(true),
            nonlin_tol: p.real("nonlinear system convergence tolerance").unwrap_or(0.0),
            lin_tol: p.real("linear system convergence tolerance").unwrap_or(0.0),
            residual_measure: p.string("nonlinear system convergence measure") == Some("residual"),
            max_tests: p.integer("nonlinear system linesearch iterations").unwrap_or(10).max(0) as usize,
            limit: p.real("nonlinear system linesearch limit").unwrap_or(0.5),
            factor: p.real("nonlinear system linesearch factor").unwrap_or(0.5),
            force_dof,
        })
    }
}

/// What one call decided.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Step {
    /// The first iterate: its cost is the reference, go on and solve.
    Reference,
    /// `x` holds a new candidate: assemble again.
    Reduced,
    /// `costs` are the ones the messages name: `Cost0` (already the
    /// accepted step's when the criterion accepted it), `Cost1`, `Cost`.
    Accepted { norm: f64, change: f64, trials: usize, costs: [f64; 3] },
}

/// The state `CheckStepSize` keeps between its calls (its `SAVE`d
/// variables), for one nonlinear iteration.
#[derive(Clone, Debug)]
pub(crate) struct StepSize {
    set: Settings,
    dofs: usize,
    /// The last accepted iterate.
    x0: Vec<f64>,
    /// The search direction.
    x1: Vec<f64>,
    alpha: f64,
    tests: usize,
    cost0: [f64; 4],
    cost1: [f64; 4],
    norm: f64,
}

impl StepSize {
    fn new(set: Settings, dofs: usize) -> Self {
        Self {
            set,
            dofs,
            x0: Vec::new(),
            x1: Vec::new(),
            alpha: 1.0,
            tests: 0,
            cost0: [0.0; 4],
            cost1: [0.0; 4],
            norm: 0.0,
        }
    }

    /// One call after an assembly: `a x = b` is the system of the iterate
    /// `x`, `norm_of` is `ComputeNorm`.
    fn check(
        &mut self,
        first: bool,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
        norm_of: &dyn Fn(&[f64]) -> f64,
        log: &dyn Logger,
    ) -> Result<Step, SolverError> {
        let n = x.len();
        let mut r = vec![0.0; n];
        crs_matrix_vector_multiply(a, self.dofs, x, &mut r);
        for (ri, bi) in r.iter_mut().zip(b) {
            *ri -= bi;
        }
        let residual = norm_of(&r);
        let mut cost = [residual, 0.0, 0.0, 0.0];
        for i in 0..n {
            cost[1] += 0.5 * x[i] * (r[i] - b[i]);
            cost[2] += x[i] * r[i];
        }
        for ri in r.iter().skip(self.set.force_dof - 1).step_by(self.dofs) {
            cost[3] += ri;
        }
        let text: String = cost.iter().map(|&c| es(c, 15, 7)).collect();
        log.info(CALLER, &format!("Cost: {text}"), 8);
        let mode = self.set.cost_mode - 1;

        if first {
            self.tests = 0;
            self.x0 = x.to_vec();
            self.cost0 = cost;
            return Ok(Step::Reference);
        }

        self.tests += 1;
        let mut reduce = None;
        if self.tests == 1 {
            self.alpha = 1.0;
            self.cost1 = cost;
            self.x1 = x.to_vec();
            let x0norm = norm_of(&self.x0);
            if self.set.orthogonal {
                // "The direction 'x0' has already been exhausted so remove
                // that from 'x1'".
                if x0norm > f64::EPSILON {
                    let dot: f64 = self.x1.iter().zip(&self.x0).map(|(p, q)| p * q).sum();
                    let c = dot / (x0norm * x0norm);
                    for (p, q) in self.x1.iter_mut().zip(&self.x0) {
                        *p -= c * q;
                    }
                }
            } else {
                for (p, q) in self.x1.iter_mut().zip(&self.x0) {
                    *p -= q;
                }
                // The two solutions are so close that no better one is
                // worth finding.
                if norm_of(&self.x1) < self.set.lin_tol * x0norm {
                    reduce = Some(false);
                }
            }
        }
        // ArmijoGoldsteinSearch.
        let reduce = reduce.unwrap_or_else(|| {
            let reduce = cost[mode] > (1.0 - self.set.limit * self.alpha) * self.cost0[mode];
            if reduce {
                self.alpha *= self.set.factor;
            } else {
                self.cost0 = cost;
            }
            reduce
        });
        if reduce && self.tests >= self.set.max_tests {
            return Err(SolverError::fatal(CALLER, "Maximum number of linesearch steps taken without success!"));
        }
        for i in 0..n {
            x[i] = self.x0[i] + self.alpha * self.x1[i];
        }
        let verdict = if reduce { "rejected, trying new extent" } else { "accepted with extent" };
        log.info(CALLER, &format!("Step {} {verdict}: {}", self.tests, g(self.alpha, 15, 6)), 6);
        if reduce {
            return Ok(Step::Reduced);
        }
        let prev = self.norm;
        self.norm = norm_of(x);
        let change = if self.set.residual_measure {
            let bnorm = norm_of(b);
            if bnorm > 0.0 { residual / bnorm } else { 0.0 }
        } else {
            let d = (self.norm - prev).abs();
            if self.norm + prev > 0.0 { d * 2.0 / (self.norm + prev) } else { d }
        };
        let trials = self.tests;
        self.tests = 0;
        self.x0 = x.to_vec();
        let costs = [self.cost0[mode], self.cost1[mode], cost[mode]];
        Ok(Step::Accepted { norm: self.norm, change, trials, costs })
    }
}

/// `CheckStepSize( Solver, FirstIter )` on the assembled system of the
/// solver's own variable: `true` when the step was reduced and the system
/// has to be assembled again. `state` is kept by the caller from the first
/// iteration on. An accepted step sets the variable's norm, nonlinear change
/// and convergence flag; `ComputeChange` is switched off by `Skip Compute
/// Nonlinear Change` from the first call on, as in the Fortran.
pub(crate) fn check_step_size(
    ctx: &mut SolverCtx<'_>,
    state: &mut Option<StepSize>,
    first: bool,
) -> Result<bool, SolverError> {
    if ctx.comm.size() > 1 {
        return Err(SolverError::Unsupported("Nonlinear System Linesearch in a parallel run".into()));
    }
    let (log, n_nodes) = (ctx.log, ctx.mesh.n_nodes());
    let sim = &mut *ctx.sim;
    let slot = &mut sim.slots[ctx.slot];
    let id = slot.variable.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
    let var = sim.vars.by_id_mut(id);
    if first {
        log.info(CALLER, "Initializing step-size search", 6);
        *state = Some(StepSize::new(Settings::read(&slot.params, var.dofs, log)?, var.dofs));
        var.conv.nonlin_converged = 0;
        var.conv.nonlin_change = 1.0;
        slot.params.insert("Skip Compute Nonlinear Change", Value::Logical(true));
    }
    let search = state.as_mut().ok_or_else(|| SolverError::fatal(CALLER, "no reference step"))?;
    let sys = slot.system.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no assembled system"))?;
    let spec = NormSpec::from_params(&slot.params, var.dofs);
    let perm = var.perm.clone();
    let norm_of = |v: &[f64]| {
        let (vals, m) = select_norm_entries(&spec, v, v.len(), perm.as_deref(), n_nodes, log);
        compute_norm(&spec, &vals, m, ctx.comm)
    };
    let step = search.check(first, &sys.matrix, &sys.rhs, &mut var.values, &norm_of, log)?;
    let Step::Accepted { norm, change, trials, costs } = step else {
        return Ok(step == Step::Reduced);
    };
    var.conv.nonlin_change = change;
    var.conv.norm = norm;
    if change < search.set.nonlin_tol {
        var.conv.nonlin_converged = 1;
    }
    let name = slot.params.string("equation").map_or_else(|| var.name.clone(), str::to_string);
    let iter = sim.vars.scalar("nonlin iter").map_or(0, |v| v.round() as i64);
    log.info(
        CALLER,
        &format!("NS (ITER={iter}) (NRM,RELC): ({}{} ) :: {}", g(norm, 15, 8), g(change, 15, 8), name.trim_end()),
        3,
    );
    log.info(CALLER, &format!("Step accepted after {trials} trials: {}", g(search.alpha, 15, 6)), 5);
    for (label, c) in ["Previous cost:", "Initial cost: ", "Final cost:   "].iter().zip(costs) {
        log.info(CALLER, &format!("{label}{}", g(c, 15, 6)), 6);
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::NullLogger;

    /// `1 x = b(x)`.
    fn one() -> CsrMatrix<f64> {
        CsrMatrix { nrows: 1, ncols: 1, row_ptr: vec![0, 1], col_idx: vec![0], values: vec![1.0], diag: Some(vec![0]) }
    }

    fn search(p: &ParamMap) -> StepSize {
        StepSize::new(Settings::read(p, 1, &NullLogger).unwrap(), 1)
    }

    /// `x = 1 - 3x` by fixed point steps diverges (slope -3); with the line
    /// search every accepted residual is below the criterion's bound and
    /// the iterates reach the root 1/4.
    #[test]
    fn a_diverging_fixed_point_iteration_converges() {
        let mut p = ParamMap::default();
        p.insert("Nonlinear System Max Iterations", Value::Integer(vec![100]));
        p.insert("Nonlinear System Linesearch Iterations", Value::Integer(vec![30]));
        let mut s = search(&p);
        let (a, norm) = (one(), |v: &[f64]| v[0].abs());
        let b = |x: f64| 1.0 - 3.0 * x;
        let mut x = [0.0];
        assert_eq!(s.check(true, &a, &[b(x[0])], &mut x, &norm, &NullLogger).unwrap(), Step::Reference);
        // The full step to x = 1 has the residual 3 of the previous 1, the
        // half step 1 again, the quarter step 0.
        x[0] = b(x[0]);
        assert_eq!(s.check(false, &a, &[b(x[0])], &mut x, &norm, &NullLogger).unwrap(), Step::Reduced);
        assert_eq!((x[0], s.alpha), (0.5, 0.5));
        assert_eq!(s.check(false, &a, &[b(x[0])], &mut x, &norm, &NullLogger).unwrap(), Step::Reduced);
        assert_eq!(x[0], 0.25);
        let got = s.check(false, &a, &[b(x[0])], &mut x, &norm, &NullLogger).unwrap();
        assert_eq!(got, Step::Accepted { norm: 0.25, change: 2.0, trials: 3, costs: [0.0, 3.0, 0.0] });
        assert_eq!((x[0], s.x0[0], s.tests), (0.25, 0.25, 0));
    }

    /// A step shorter than the linear tolerance is accepted whatever its
    /// cost; a search out of trials is fatal.
    #[test]
    fn short_steps_and_exhausted_trials() {
        let mut p = ParamMap::default();
        p.insert("Nonlinear System Max Iterations", Value::Integer(vec![100]));
        p.insert("Linear System Convergence Tolerance", Value::real(1.0e-8));
        p.insert("Nonlinear System Linesearch Iterations", Value::Integer(vec![1]));
        let mut s = search(&p);
        let (a, norm) = (one(), |v: &[f64]| v[0].abs());
        let mut x = [1.0];
        s.check(true, &a, &[0.5], &mut x, &norm, &NullLogger).unwrap();
        x[0] = 1.0 + 1.0e-10;
        let got = s.check(false, &a, &[0.0], &mut x, &norm, &NullLogger).unwrap();
        assert!(matches!(got, Step::Accepted { trials: 1, .. }), "{got:?}");
        x[0] = 2.0;
        let err = s.check(false, &a, &[0.0], &mut x, &norm, &NullLogger).unwrap_err();
        assert_eq!(err.to_string(), "CheckStepSize: Maximum number of linesearch steps taken without success!");
    }

    #[test]
    fn the_bisection_searches_and_the_step_file_are_refused() {
        for (k, v) in [
            ("Nonlinear System Linesearch Search Mode", Value::Integer(vec![2])),
            ("Nonlinear System Linesearch Filename", Value::Str("steps.dat".into())),
        ] {
            let mut p = ParamMap::default();
            p.insert(k, v);
            assert!(matches!(Settings::read(&p, 1, &NullLogger), Err(SolverError::Unsupported(_))), "{k}");
        }
    }
}
