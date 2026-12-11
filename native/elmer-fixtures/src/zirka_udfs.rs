//! `Zirka`: `udfs.F90`, the boundary potential `a = x * a_mult` of
//! `A = Variable Coordinate 1, Time; Real Procedure "udfs" "a"`. Its
//! siblings `m`, `jplus` and `jminus` are unused by the case and not
//! ported.
//!
//! `a` reads `a_mult` with `ListGetCReal(ListGetSolverParams(), 'a_mult',
//! Found)`: from the section of `Model % Solver`, the solver running, and
//! zero when that section has none. In the case only the
//! `MagnetoDynamics2D` section has it (a linear table of `time`); the
//! initial Dirichlet values of `SetInitialConditions` are evaluated while
//! `Model % Solver` is the last solver `AddSolvers` set up, which has none,
//! so they are zero.

use std::sync::Arc;

use elmer_core::{DependentKind, MeshView, ParamMap, Params, Value};
use elmer_expr::Udf;
use elmer_solver::Simulation;

use crate::ModelView;

/// `a_mult` of one solver section.
#[derive(Clone, Debug, PartialEq)]
pub enum AMult {
    /// The section has none: `Found` is false.
    Missing,
    Constant(f64),
    /// A linear table of `time`.
    Table { x: Vec<f64>, y: Vec<f64> },
}

impl AMult {
    /// `ListGetCReal(Params, 'a_mult', Found)` at time `t`.
    pub fn at(&self, t: f64) -> Option<f64> {
        match self {
            AMult::Missing => None,
            AMult::Constant(c) => Some(*c),
            AMult::Table { x, y } => Some(elmer_expr::curve::interpolate_curve(x, y, t, None)),
        }
    }

    /// The `a_mult` of `section`; `Err` for a form this port does not
    /// evaluate (a cubic table, another dependency, an expression).
    pub fn of(section: &ParamMap) -> Result<AMult, String> {
        let unsupported = || "udfs: a_mult other than a constant or a linear table of time".to_string();
        match section.get("a_mult") {
            None => Ok(AMult::Missing),
            Some(Value::Real { rows: 1, cols: 1, data }) => Ok(AMult::Constant(data[0])),
            Some(Value::Dependent(d)) => match &d.kind {
                DependentKind::Table { x, y, cubic: false, monotone: false }
                    if d.rows <= 1
                        && d.cols <= 1
                        && d.variables.len() == 1
                        && elmer_core::normalize_key(&d.variables[0]) == "time" =>
                {
                    Ok(AMult::Table { x: x.clone(), y: y.clone() })
                }
                _ => Err(unsupported()),
            },
            Some(_) => Err(unsupported()),
        }
    }
}

/// `FUNCTION a(Model, n, X)`: `X(1) * a_mult`, `X = (Coordinate 1, Time)`;
/// zero where `Model % Solver`'s section has no `a_mult`. The table is
/// evaluated at `X(2)`, the `time` `ListGetCReal` would read.
pub fn a(sim: &Simulation, _mesh: &dyn MeshView, model: Arc<dyn ModelView>) -> Udf {
    let per_solver: Vec<Result<AMult, String>> = sim.model.solvers.iter().map(AMult::of).collect();
    Udf::Node(Arc::new(move |_, x| {
        let am = match model.current_solver().and_then(|s| per_solver.get(s - 1)) {
            None => return 0.0,
            Some(Ok(am)) => am,
            Some(Err(e)) => panic!("{e}"),
        };
        am.at(x[1]).map_or(0.0, |m| x[0] * m)
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mult_interpolates_the_time_table() {
        let am = AMult::Table { x: vec![1.0, 2.0, 3.0], y: vec![0.0, 0.6, -0.6] };
        assert_eq!(am.at(2.0), Some(0.6));
        assert!(am.at(2.5).unwrap().abs() < 1e-15);
        assert_eq!(AMult::Missing.at(1.0), None);
        assert_eq!(AMult::of(&ParamMap::new()), Ok(AMult::Missing));
    }
}
