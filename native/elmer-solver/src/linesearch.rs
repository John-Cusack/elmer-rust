// SPDX-License-Identifier: LGPL-2.1-or-later
//! The line search of a nonlinear iteration: `CheckStepSize`
//! (SolverBasics.F90:5712-6383) and the entry the solver modules call,
//! `DefaultLinesearch` (DefUtils.F90:4695-4763).
//!
//! After each assembly (with its Dirichlet conditions) the residual of the
//! candidate step is compared with that of the last accepted one. A
//! rejected step moves the solution back towards the last accepted iterate
//! and the caller assembles again without solving.
//!
//! The step history file (`Nonlinear System Linesearch Filename`) is not
//! written. `Nonlinear System Linesearch Newton` only sets the caller's
//! local `FirstIter` after its last use, so it has no effect. Partitioned
//! runs are refused: of the costs only the residual norm is reduced over
//! the partitions there.

use elmer_core::{ParamMap, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::{es, g};
use crate::norm::{compute_norm, select_norm_entries, NormSpec};
use crate::solver::SolverCtx;

const CALLER: &str = "CheckStepSize";

/// What the caller does after [`SolverCtx::default_linesearch`].
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum LineSearch {
    /// `ReduceStep`: assemble again at the shortened step, without a solve
    /// (`GOTO 100`).
    Rejected,
    /// `Converged`: leave the nonlinear loop without a solve.
    Converged,
    /// Solve for the next step.
    Solve,
}

/// One cost with its place on the search line and its residual.
type Points = [f64; 3];

/// The step control of `CheckStepSize`: its `SAVE`d scalars and those of
/// the two bisections.
#[derive(Clone, Debug, Default, PartialEq)]
struct Search {
    /// `Nonlinear System Linesearch Cost Mode`, 1-based.
    cost_mode: usize,
    search_mode: i32,
    ortho: bool,
    /// `Linesearch Limit`.
    myy: f64,
    /// `Linesearch Factor`.
    relaxation: f64,
    line_tol: f64,
    max_tests: i32,
    tests: i32,
    alpha: f64,
    cost: [f64; 4],
    cost0: [f64; 4],
    cost1: [f64; 4],
    residual: f64,
    residual0: f64,
    /// `BisectMinimumSearch`'s `step, p, c, r`.
    min: (f64, Points, Points, Points),
    /// `BisectZeroSearch`'s `p, c`.
    zero: (Points, Points),
}

/// `SAVE`d state of `CheckStepSize` and `DefaultLinesearch`, one for the
/// process whichever solver calls.
#[derive(Clone, Debug, Default)]
pub(crate) struct LineSearchState {
    /// `previter` of `DefaultLinesearch`.
    prev_iter: i32,
    search: Search,
    x0: Vec<f64>,
    x1: Vec<f64>,
    nonlin_tol: f64,
    lin_tol: f64,
    /// `Nonlinear System Linesearch Force Index`, 1-based.
    force_dof: usize,
    residual_measure: bool,
    norm: f64,
}

impl Search {
    /// Whether the candidate at `alpha` is rejected; `alpha` becomes the
    /// next candidate, or the chosen extent when it is accepted.
    fn reduce(&mut self, warn: &mut dyn FnMut(&str, &str)) -> Result<bool, SolverError> {
        match self.search_mode {
            1 => Ok(self.armijo_goldstein()),
            2 => Ok(self.bisect_minimum(warn)),
            3 => self.bisect_zero(warn),
            m => Err(SolverError::fatal(CALLER, format!("Unknown SearchMode: {m}"))),
        }
    }

    /// `ArmijoGoldsteinSearch` (SolverBasics.F90:6107).
    fn armijo_goldstein(&mut self) -> bool {
        let m = self.cost_mode - 1;
        // A NaN cost compares false, which accepts the step as Elmer does.
        let reduce = self.cost[m] > (1.0 - self.myy * self.alpha) * self.cost0[m];
        if reduce {
            self.alpha *= self.relaxation;
        } else {
            self.cost0 = self.cost;
            self.residual0 = self.residual;
        }
        reduce
    }

    /// `BisectMinimumSearch` (SolverBasics.F90:6129).
    fn bisect_minimum(&mut self, warn: &mut dyn FnMut(&str, &str)) -> bool {
        const EPS: f64 = f64::EPSILON;
        let m = self.cost_mode - 1;
        let (step, p, c, r) = &mut self.min;
        if self.tests == 1 {
            (p[0], c[0], r[0]) = (0.0, self.cost0[m], self.residual0);
            (p[1], c[1], r[1]) = (1.0, self.cost[m], self.residual);
            *step = 0.25;
            self.alpha = 0.5;
            return true;
        }
        (p[2], c[2], r[2]) = (self.alpha, self.cost[m], self.residual);
        for k in 0..2 {
            for i in k + 1..3 {
                if p[i] < p[k] {
                    p.swap(i, k);
                    c.swap(i, k);
                    r.swap(i, k);
                }
            }
        }
        let min = |v: &Points| v.iter().copied().fold(f64::INFINITY, f64::min);
        let max = |v: &Points| v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // MINLOC: the first smallest.
        let least = |v: &Points| (1..3).fold(0, |i, k| if v[k] < v[i] { k } else { i });

        if max(p) - min(p) < self.line_tol
            || max(c) - min(c) < self.line_tol * min(&c.map(f64::abs))
            || self.residual < self.line_tol * self.residual0
        {
            let i = least(c);
            self.alpha = p[i];
            self.residual0 = r[i];
            self.cost0[m] = c[i];
            return false;
        }

        let mut reduce = true;
        if (c[1] - c[0]) * (c[2] - c[1]) > 0.0 {
            // Monotonic line segment.
            if c[2] < c[0] {
                self.alpha = p[2] + step.copysign(p[2] - p[0]);
                (p[0], c[0], r[0]) = (p[2], c[2], r[2]);
            } else {
                self.alpha = p[0] + step.copysign(p[0] - p[2]);
            }
        } else if c[1] < c[0] || c[1] < c[2] {
            if c[2] < c[0] {
                (p[0], c[0], r[0]) = (p[2], c[2], r[2]);
            }
            *step = (p[1] - p[0]) / 2.0;
            self.alpha = p[0] + step.copysign(p[1] - p[0]);
        } else {
            let i = if min(c) < self.cost0[m] {
                warn("BisectSearch", "Bisection method improved but faced local maximum");
                least(c)
            } else {
                if min(r) < self.residual0 {
                    warn("BisectSearch", "Bisection method improved but faced local maximum");
                } else {
                    warn("BisectSearch", "Bisection method cannot handle local maxima");
                }
                least(r)
            };
            self.alpha = p[i];
            self.cost0[m] = c[i];
            self.residual0 = r[i];
            reduce = false;
        }

        // The extent stays in [0,1] unless the direction is orthogonalized.
        if !self.ortho {
            if self.alpha < -EPS {
                if p[0] < EPS {
                    *step = (p[1] - p[0]) / 2.0;
                    self.alpha = p[0] + *step;
                } else {
                    self.alpha = 0.0;
                }
            } else if self.alpha > 1.0 + EPS {
                if p[2] > 1.0 - EPS {
                    *step = (p[2] - p[1]) / 2.0;
                    self.alpha = p[1] + *step;
                } else {
                    self.alpha = 1.0;
                }
            }
        }
        reduce
    }

    /// `BisectZeroSearch` (SolverBasics.F90:6307).
    fn bisect_zero(&mut self, warn: &mut dyn FnMut(&str, &str)) -> Result<bool, SolverError> {
        let m = self.cost_mode - 1;
        let (p, c) = &mut self.zero;
        if self.tests == 1 {
            (p[0], c[0]) = (0.0, self.cost0[m]);
            (p[1], c[1]) = (1.0, self.cost1[m]);
            if self.cost0[m] * self.cost1[m] > 0.0 {
                warn("CostSearch", "Lumped forces should have different sign!");
            }
            self.alpha = 0.5;
            return Ok(true);
        }
        (p[2], c[2]) = (self.alpha, self.cost[m]);
        for k in 0..2 {
            for i in k + 1..3 {
                if p[i] < p[k] {
                    p.swap(i, k);
                    c.swap(i, k);
                }
            }
        }
        if p[2] - p[0] < self.line_tol {
            return Ok(false);
        }
        if c[0] * c[1] < 0.0 {
            self.alpha = (p[0] + p[1]) / 2.0;
        } else if c[1] * c[2] < 0.0 {
            self.alpha = (p[1] + p[2]) / 2.0;
            (p[0], c[0]) = (p[2], c[2]);
        } else {
            return Err(SolverError::fatal("ForceSearch", "Lumped forces should have different sign!"));
        }
        Ok(true)
    }
}

fn sum(it: impl Iterator<Item = f64>) -> f64 {
    it.fold(0.0, |s, v| s + v)
}

/// Whether the section asks for a line search at all, for solvers that
/// refuse it: the logical itself or a `Condition` that may turn it on.
pub fn linesearch_requested(p: &ParamMap) -> bool {
    p.logical("nonlinear system linesearch") == Some(true) || p.get("nonlinear system linesearch condition").is_some()
}

impl SolverCtx<'_> {
    /// `DefaultLinesearch( Converged )`, called between the Dirichlet
    /// conditions and the solve. [`LineSearch::Solve`] unless the section
    /// asks for a line search.
    pub fn default_linesearch(&mut self) -> Result<LineSearch, SolverError> {
        if let Some(c) = self.creal(self.params(), "nonlinear system linesearch condition")? {
            self.params_mut().insert("Nonlinear System Linesearch", Value::Logical(c > 0.0));
        }
        if self.params().logical("nonlinear system linesearch") != Some(true) {
            return Ok(LineSearch::Solve);
        }
        let iter = self.scalar("nonlin iter").map_or(0, |v| v.round() as i32);
        let max_iter = self.params().integer("nonlinear system max iterations").unwrap_or(0);
        let first = iter == 1 && iter != self.sim.linesearch.prev_iter;
        let last = iter == max_iter;
        self.sim.linesearch.prev_iter = iter;

        if self.check_step_size(first)? {
            return Ok(LineSearch::Rejected);
        }
        if last {
            self.info(
                "DefaultLinesearch",
                "Maximum number of nonlinear iterations reached, giving up after linesearch",
                6,
            );
        }
        let converged = self.convergence().is_some_and(|c| c.nonlin_converged == 1);
        Ok(if converged || last { LineSearch::Converged } else { LineSearch::Solve })
    }

    /// `CheckStepSize(Solver, FirstIter)`: true when the step is rejected
    /// (`ReduceStep`); the solver variable then holds the next candidate.
    pub(crate) fn check_step_size(&mut self, first: bool) -> Result<bool, SolverError> {
        if self.comm.size() > 1 {
            return Err(SolverError::Unsupported("Nonlinear System Linesearch on several partitions".into()));
        }
        let mut st = std::mem::take(&mut self.sim.linesearch);
        let reduce = self.check_step_size_with(&mut st, first);
        self.sim.linesearch = st;
        reduce
    }

    fn check_step_size_with(&mut self, st: &mut LineSearchState, first: bool) -> Result<bool, SolverError> {
        let id = self.sim.slots[self.slot]
            .variable
            .ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
        let dofs = self.sim.vars.by_id(id).dofs;
        if first {
            self.info(CALLER, "Initializing step-size search", 6);
            self.start_search(st, dofs)?;
            let conv = &mut self.sim.vars.by_id_mut(id).conv;
            conv.nonlin_converged = 0;
            conv.nonlin_change = 1.0;
            // The change is computed here, not after the solve.
            self.params_mut().insert("Skip Compute Nonlinear Change", Value::Logical(true));
        }

        let var = self.sim.vars.by_id(id);
        let n = var.values.len();
        if !first && st.x0.len() != n {
            return Err(SolverError::fatal(CALLER, "the search was started for another system"));
        }
        let spec = NormSpec::from_params(self.params(), dofs);
        let (n_nodes, log, comm) = (self.mesh.n_nodes(), self.log, self.comm);
        let perm = var.perm.clone();
        let norm_of = |x: &[f64]| {
            let (vals, m) = select_norm_entries(&spec, x, x.len(), perm.as_deref(), n_nodes, log);
            compute_norm(&spec, &vals, m, comm)
        };
        let mut x = var.values.clone();
        let sys = self.sim.slots[self.slot]
            .system
            .as_ref()
            .ok_or_else(|| SolverError::fatal(CALLER, "the solver has no matrix"))?;
        if sys.matrix.nrows != n || sys.rhs.len() < n {
            return Err(SolverError::fatal(CALLER, "the matrix and the solution differ in size"));
        }
        let b = &sys.rhs[..n];
        let mut r = vec![0.0; n];
        crate::matvec::crs_matrix_vector_multiply(&sys.matrix, dofs, &x, &mut r);
        for (r, b) in r.iter_mut().zip(b) {
            *r -= b;
        }
        let s = &mut st.search;
        s.residual = norm_of(&r);
        s.cost = [
            s.residual,
            sum((0..n).map(|i| 0.5 * x[i] * (r[i] - b[i]))),
            sum((0..n).map(|i| x[i] * r[i])),
            sum(r.iter().skip(st.force_dof - 1).step_by(dofs).copied()),
        ];
        let costs: String = s.cost.iter().map(|&c| es(c, 15, 7)).collect();
        self.info(CALLER, &format!("Cost: {costs}"), 8);

        if first {
            s.tests = 0;
            s.cost0 = s.cost;
            s.residual0 = s.residual;
            st.x0 = x;
            return Ok(false);
        }

        s.tests += 1;
        let mut close = false;
        if s.tests == 1 {
            st.x1.clone_from(&x);
            s.alpha = 1.0;
            s.cost1 = s.cost;
            let x0norm = norm_of(&st.x0);
            if s.ortho {
                if x0norm > f64::EPSILON {
                    let coeff = sum(st.x1.iter().zip(&st.x0).map(|(a, b)| a * b)) / (x0norm * x0norm);
                    for (x1, x0) in st.x1.iter_mut().zip(&st.x0) {
                        *x1 -= coeff * x0;
                    }
                }
            } else {
                for (x1, x0) in st.x1.iter_mut().zip(&st.x0) {
                    *x1 -= x0;
                }
                // So close that there is no point in a better solution.
                close = norm_of(&st.x1) < st.lin_tol * x0norm;
            }
        }
        let reduce = !close && s.reduce(&mut |caller, msg| log.warn(caller, msg))?;
        if reduce && s.tests >= s.max_tests {
            return Err(SolverError::fatal(CALLER, "Maximum number of linesearch steps taken without success!"));
        }
        for (x, (x0, x1)) in x.iter_mut().zip(st.x0.iter().zip(&st.x1)) {
            *x = x0 + s.alpha * x1;
        }
        let (tests, extent) = (s.tests, g(s.alpha, 15, 6));
        if reduce {
            self.info(CALLER, &format!("Step {tests} rejected, trying new extent: {extent}"), 6);
            self.set_search_values(id, x);
            return Ok(true);
        }

        self.info(CALLER, &format!("Step {tests} accepted with extent: {extent}"), 6);
        let prev_norm = st.norm;
        st.norm = norm_of(&x);
        let mut change;
        if st.residual_measure {
            let bnorm = norm_of(b);
            // Elmer leaves the change undefined for a zero right-hand side.
            change = if bnorm > 0.0 { s.residual / bnorm } else { s.residual };
        } else {
            change = (st.norm - prev_norm).abs();
            if st.norm + prev_norm > 0.0 {
                change = change * 2.0 / (st.norm + prev_norm);
            }
        }
        let conv = &mut self.sim.vars.by_id_mut(id).conv;
        conv.nonlin_change = change;
        conv.norm = st.norm;
        if change < st.nonlin_tol {
            conv.nonlin_converged = 1;
        }
        let iter = self.scalar("nonlin iter").map_or(0, |v| v.round() as i32);
        let name = match self.params().string("equation") {
            Some(e) => e.to_string(),
            None => self.sim.vars.by_id(id).name.clone(),
        };
        let (norm, change) = (g(st.norm, 15, 8), g(change, 15, 8));
        self.info(CALLER, &format!("NS (ITER={iter}) (NRM,RELC): ({norm}{change} ) :: {name}"), 3);
        self.info(CALLER, &format!("Step accepted after {tests} trials: {extent}"), 5);
        let m = s.cost_mode - 1;
        for (what, c) in [("Previous cost:", s.cost0[m]), ("Initial cost: ", s.cost1[m]), ("Final cost:   ", s.cost[m])] {
            self.info(CALLER, &format!("{what}{}", g(c, 15, 6)), 6);
        }
        s.tests = 0;
        st.x0.clone_from(&x);
        self.set_search_values(id, x);
        Ok(false)
    }

    /// The parameters `CheckStepSize` reads at the first iteration.
    fn start_search(&self, st: &mut LineSearchState, dofs: usize) -> Result<(), SolverError> {
        let p = self.params();
        let key = |k: &str| format!("nonlinear system linesearch {k}");
        let real = |k: &str| self.creal(p, k);
        let cost_mode = p.integer(&key("cost mode")).unwrap_or(1);
        if !(1..=4).contains(&cost_mode) {
            return Err(SolverError::fatal(CALLER, format!("Unknown CostMode: {cost_mode}")));
        }
        let s = &mut st.search;
        s.cost_mode = cost_mode as usize;
        s.search_mode = p.integer(&key("search mode")).unwrap_or(1);
        s.ortho = p.logical(&key("orthogonal")) == Some(true);
        s.max_tests = p.integer(&key("iterations")).unwrap_or(10);
        s.myy = real(&key("limit"))?.unwrap_or(0.5);
        s.relaxation = real(&key("factor"))?.unwrap_or(0.5);
        s.line_tol = real(&key("tolerance"))?.unwrap_or(0.0);
        let force_dof = p.integer(&key("force index")).unwrap_or(dofs as i32);
        if force_dof < 1 {
            return Err(SolverError::fatal(CALLER, format!("Linesearch Force Index {force_dof} is not a component")));
        }
        st.force_dof = force_dof as usize;
        st.nonlin_tol = real("nonlinear system convergence tolerance")?.unwrap_or(0.0);
        st.lin_tol = real("linear system convergence tolerance")?.unwrap_or(0.0);
        st.residual_measure = p.string("nonlinear system convergence measure") == Some("residual");
        st.norm = 0.0;
        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(0);
        if max_iter <= 2 {
            self.log.warn(CALLER, &format!("For linesearch to work the nonlin iterations should be larger: {max_iter}"));
        }
        if p.get(&key("filename")).is_some() {
            self.log.warn(CALLER, "Nonlinear System Linesearch Filename: the step information is not written");
        }
        Ok(())
    }

    fn set_search_values(&mut self, id: crate::variable::VarId, x: Vec<f64>) {
        let v = self.sim.vars.by_id_mut(id);
        v.values = x;
        v.values_changed = true;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn search(mode: i32, cost0: f64) -> Search {
        Search {
            cost_mode: 1,
            search_mode: mode,
            myy: 0.5,
            relaxation: 0.5,
            line_tol: 0.1,
            alpha: 1.0,
            cost0: [cost0, 0.0, 0.0, 0.0],
            residual0: cost0,
            ..Search::default()
        }
    }

    /// Tries the candidate at the current extent with the cost `f` there.
    fn trial(s: &mut Search, f: impl Fn(f64) -> f64) -> bool {
        s.tests += 1;
        let c = f(s.alpha);
        s.cost = [c, 0.0, 0.0, 0.0];
        s.residual = c.abs();
        if s.tests == 1 {
            s.cost1 = s.cost;
        }
        s.reduce(&mut |_, m| panic!("{m}")).unwrap()
    }

    #[test]
    fn armijo_goldstein_halves_the_step_until_the_cost_drops() {
        // Limits (1 - alpha/2) * 4: 2 at 1, 3 at 1/2, 3.5 at 1/4.
        let mut s = search(1, 4.0);
        assert!(trial(&mut s, |_| 10.0));
        assert_eq!(s.alpha, 0.5);
        assert!(trial(&mut s, |_| 3.25));
        assert_eq!(s.alpha, 0.25);
        // The limit itself is accepted.
        assert!(!trial(&mut s, |_| 3.5));
        assert_eq!((s.alpha, s.cost0[0]), (0.25, 3.5));
    }

    #[test]
    fn bisection_finds_the_smallest_cost() {
        // f = (a - 1/4)^2 + 1: f(0) = 1.0625, f(1) = 1.5625, f(1/2) = 1.0625.
        let f = |a: f64| (a - 0.25) * (a - 0.25) + 1.0;
        let mut s = search(2, f(0.0));
        assert!(trial(&mut s, f));
        assert_eq!(s.alpha, 0.5);
        // c = 1.0625, 1.0625, 1.5625 on 0, 1/2, 1: a minimum below 1/2.
        assert!(trial(&mut s, f));
        assert_eq!(s.alpha, 0.25);
        // c = 1.0625, 1, 1.0625 on 0, 1/4, 1/2: max - min = 0.0625 is below
        // 0.1 times the least cost, so the search ends at the least.
        assert!(!trial(&mut s, f));
        assert_eq!((s.alpha, s.cost0[0]), (0.25, 1.0));
    }

    #[test]
    fn bisection_finds_the_sign_change() {
        // f = a - 0.7: the bracket is [1/2, 1], [1/2, 3/4], [5/8, 3/4],
        // [11/16, 3/4], the last narrower than the tolerance.
        let f = |a: f64| a - 0.7;
        let mut s = search(3, f(0.0));
        let mut seen = Vec::new();
        while trial(&mut s, f) {
            seen.push(s.alpha);
            assert!(seen.len() < 10);
        }
        assert_eq!(seen, [0.5, 0.75, 0.625, 0.6875, 0.71875]);
        assert_eq!(s.alpha, 0.71875);
    }
}
