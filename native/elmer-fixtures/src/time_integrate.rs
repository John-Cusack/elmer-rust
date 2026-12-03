//! `1sttime` and `2ndtime`: `TimeIntegrate.f90` and `Source.f90`.
//!
//! `TimeIntTest` assembles a one-node system with `MASS = 1`, `STIFF = 0`
//! and the body force `Source` as its force, through `Default1stOrderTime`
//! (1sttime) or `Default2ndOrderTime` with `DAMP = 0` (2ndtime, whose
//! `TimeIntTest_Init` sets `Time Derivative Order = 2`).
//!
//! `Source` (`Variable Potential`) keeps `SAVE`d state: a case number and
//! the last whole time it switched at. The first call past each unit of time
//! checks the integral of the case just finished (`CALL Fatal` when it is
//! off), restarts the field (`P % Values = c`, `P % PrevValues(:,:) = c`,
//! queued with [`crate::ModelView::assign`] for `TimeIntTest` to apply) and
//! moves on: a constant, then the time within the unit, then a cosine
//! (1sttime) or the field itself (2ndtime), then zero. Its `Model % Solver %
//! Matrix % Force = 0` is left out: `Force(:,1)` is only stored by
//! `Default1stOrderTimeGlobal`, never read by these schemes. A failed check
//! panics with the Fortran's message, as the other fixtures' `Fatal`s do.

use std::sync::{Arc, Mutex, PoisonError};

use elmer_core::{ElemId, LocalSystem, ParamMap, Value};
use elmer_expr::NodeFn;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::ModelView;

/// Which of the two cases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    /// `1sttime`: `Default1stOrderTime`.
    First,
    /// `2ndtime`: `Default2ndOrderTime`.
    Second,
}

/// `Source.f90`'s `FUNCTION Source(Model, n, f)`.
pub struct Source {
    model: Arc<dyn ModelView>,
    order: Order,
    /// `(Case, OldTime)`, `SAVE`d: `Case = 1`, `OldTime = 0`.
    state: Mutex<(i32, f64)>,
}

impl Source {
    pub fn new(model: Arc<dyn ModelView>, order: Order) -> Self {
        Self { model, order, state: Mutex::new((1, 0.0)) }
    }

    fn potential(&self, node: u32) -> f64 {
        self.model
            .value("potential", node)
            .unwrap_or_else(|| panic!("Source: node {} has no Potential value", node + 1))
    }

    /// `h` for node `node` (0-based) and the argument `f` (its Potential).
    pub fn eval(&self, node: u32, f: f64) -> f64 {
        let mut st = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        let (case, old_time) = &mut *st;
        let mut time = self.model.time();
        if time > *old_time + 1.0 + 1.0e-8 {
            *old_time = time.floor();
            // s = P % Values(P % Perm(1)).
            let s = self.potential(0);
            // (the check fails, its message, the restart value)
            let (bad, msg, restart) = match (self.order, *case) {
                (Order::First, 1) => ((f - 1.0).abs() > 1.0e-10, "Not able to integrate straight line ?", Some(0.0)),
                (Order::First, 2) => ((s - 0.5).abs() > 1.0e-6, "Not able to integrate parabola ?", Some(0.0)),
                (Order::First, 3) => ((s - 1.0f64.sin()).abs() > 1.0e-3, "Not able to integrate sine?", None),
                (Order::Second, 1) => ((f - 0.5).abs() > 1.0e-3, "Not able to integrate parabola?", Some(0.0)),
                (Order::Second, 2) => ((s - 1.0 / 6.0).abs() > 1.0e-3, "Not able 3rd deg polynomial ?", Some(1.0)),
                (Order::Second, 3) => ((s - 1.0f64.exp()).abs() > 1.0e-3, "Not able to integrate sine?", None),
                _ => (false, "", None),
            };
            if bad {
                fatal(msg);
            }
            if let Some(c) = restart {
                self.model.assign("potential", c);
            }
            *case += 1;
        }
        time -= time.floor();
        if time.abs() < 1.0e-8 {
            time = 1.0;
        }
        match (*case, self.order) {
            (1, _) => 1.0,
            (2, _) => time,
            (3, Order::First) => time.cos(),
            // g = P % Values(P % Perm(n)).
            (3, Order::Second) => self.potential(node),
            (4, _) => 0.0,
            (c, _) => panic!("Source: case {c} is past 4 and the Fortran leaves h unset"),
        }
    }

    /// Adapter for the registry: the argument is the node's Potential.
    pub fn into_fn(self) -> NodeFn {
        Arc::new(move |node, deps| {
            let f = deps.first().copied().unwrap_or_else(|| panic!("Source: needs the Potential value as its argument"));
            self.eval(node, f)
        })
    }
}

/// `CALL Fatal('Source', msg)`.
fn fatal(msg: &str) -> ! {
    panic!("Source: {msg}")
}

/// `TimeIntegrate.f90`'s `SUBROUTINE TimeIntTest`.
pub struct TimeIntTest {
    order: Order,
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for 1sttime.
pub fn first_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TimeIntTest { order: Order::First }))
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for 2ndtime.
pub fn second_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TimeIntTest { order: Order::Second }))
}

/// 2ndtime's `TimeIntTest_Init`: `Time Derivative Order = 2`.
pub fn init_second(params: &mut ParamMap) {
    params.insert("Time Derivative Order", Value::Integer(vec![2]));
}

impl Solver for TimeIntTest {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.default_initialize()?;
        // GetActiveElement(1): STIFF, MASS and LOAD are 1x1.
        let e: ElemId = ctx
            .active_elements()
            .next()
            .ok_or_else(|| SolverError::fatal("TimeIntTest", "no active element"))?;
        let n = ctx.mesh.element(e).nodes.len();
        if n != 1 {
            return Err(SolverError::fatal("TimeIntTest", format!("Load(1:n) with n = {n} overflows LOAD(1)")));
        }
        let mut load = 0.0;
        if let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force) {
            if let Some(v) = ctx.real_at_nodes(bf, "source", e)? {
                load = v[0];
            }
        }
        // What Source wrote to the field during the fetch.
        ctx.apply_assignments()?;
        let mut local = LocalSystem { n: 1, stiff: vec![0.0], mass: Some(vec![1.0]), damp: None, force: vec![load] };
        match self.order {
            Order::First => ctx.default_first_order_time(&mut local, e, dt)?,
            Order::Second => {
                local.damp = Some(vec![0.0]);
                ctx.default_second_order_time(&mut local, e, dt)?
            }
        }
        ctx.default_update(&local, e)?;
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        ctx.default_solve()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_expr::FieldLookup;

    /// One node: `Time`, its Potential and the writes asked for.
    #[derive(Default)]
    struct One(Mutex<(f64, f64, Vec<f64>)>);

    impl FieldLookup for One {
        fn value(&self, var: &str, node: u32) -> Option<f64> {
            (var == "potential" && node == 0).then(|| self.0.lock().unwrap().1)
        }
        fn coord(&self, _node: u32) -> [f64; 3] {
            [0.0; 3]
        }
        fn time(&self) -> f64 {
            self.0.lock().unwrap().0
        }
    }

    impl ModelView for One {
        fn n_nodes(&self) -> usize {
            1
        }
        fn assign(&self, var: &str, value: f64) {
            assert_eq!(var, "potential");
            self.0.lock().unwrap().2.push(value);
        }
    }

    fn at(m: &One, time: f64, p: f64) {
        let mut s = m.0.lock().unwrap();
        (s.0, s.1) = (time, p);
    }

    #[test]
    fn first_order_source_checks_restarts_and_switches_once_per_unit() {
        let m = Arc::new(One::default());
        let src = Source::new(m.clone(), Order::First);
        at(&m, 0.5, 0.5);
        assert_eq!(src.eval(0, 0.5), 1.0);
        // t = 1 is still case 1 (the switch needs t > OldTime + 1 + 1e-8).
        at(&m, 1.0, 1.0);
        assert_eq!(src.eval(0, 1.0), 1.0);
        at(&m, 1.001, 1.0);
        let h = src.eval(0, 1.0);
        assert!((h - 0.001).abs() < 1e-12, "{h}");
        assert_eq!(m.0.lock().unwrap().2, [0.0]);
        // A second call in the same step does not switch again.
        assert!((src.eval(0, 0.0) - 0.001).abs() < 1e-12);
        at(&m, 2.0, 0.5);
        assert_eq!(src.eval(0, 0.5), 1.0, "a whole time counts as 1");
        at(&m, 2.001, 0.5);
        assert_eq!(src.eval(0, 0.5), (2.001f64 - 2.0).cos());
        at(&m, 3.001, 1.0f64.sin());
        assert_eq!(src.eval(0, 0.0), 0.0);
        assert_eq!(m.0.lock().unwrap().2, [0.0, 0.0]);
    }

    #[test]
    fn second_order_source_restarts_at_one_and_follows_the_field() {
        let m = Arc::new(One::default());
        let src = Source::new(m.clone(), Order::Second);
        at(&m, 1.001, 0.5);
        src.eval(0, 0.5);
        at(&m, 2.001, 1.0 / 6.0);
        src.eval(0, 0.0);
        assert_eq!(m.0.lock().unwrap().2, [0.0, 1.0]);
        at(&m, 2.5, 1.7);
        assert_eq!(src.eval(0, 1.7), 1.7, "case 3: h = g, the node's Potential");
    }

    #[test]
    #[should_panic(expected = "Not able to integrate straight line ?")]
    fn first_order_source_stops_on_a_wrong_line() {
        let m = Arc::new(One::default());
        let src = Source::new(m.clone(), Order::First);
        at(&m, 1.001, 0.9);
        src.eval(0, 0.9);
    }
}
