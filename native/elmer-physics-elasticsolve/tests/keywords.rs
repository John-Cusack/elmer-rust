//! Keywords of `ElasticSolver` on the fixture cases: the expected values are
//! worked from the Fortran's formulas, not from a run.

mod support;

use elmer_core::Value;
use elmer_physics_elasticsolve::NormalSide;
use elmer_solver::Model;
use support::{run_sif, Run};

fn real(x: f64) -> Value {
    Value::Real { rows: 1, cols: 1, data: vec![x] }
}

/// The bimetal strip at its reference temperature, so that only what `edit`
/// adds loads it.
fn cold_strip(edit: impl FnOnce(&mut Model)) -> Result<Run, elmer_solver::SolverError> {
    run_sif("elasticthermalbimetal", "case.sif", |m| {
        m.initial_conditions[0].insert("Temperature", real(300.0));
        edit(m);
    })
}

/// A boundary condition on boundary 3, the interface of body 1 (below, the
/// left parent) and body 2 (above).
fn on_interface(m: &mut Model, keys: &[(&str, Value)]) {
    let mut bc = elmer_core::ParamMap::default();
    bc.insert("Target Boundaries", Value::Integer(vec![3]));
    for (k, v) in keys {
        bc.insert(k, v.clone());
    }
    m.boundary_conditions.push(bc);
}

/// `CheckNormalDirection` (ElementGeometry.F90:455-565): the normal between two
/// bodies points into the one of the lower number, or into the `Normal Target
/// Body`.
#[test]
fn normal_traction_on_an_interface_acts_towards_the_lower_body() {
    let uy = |target: Option<i32>| -> f64 {
        let run = cold_strip(|m| {
            let mut keys = vec![("Normal Force", real(1.0e3))];
            if let Some(b) = target {
                keys.push(("Normal Target Body", Value::Integer(vec![b])));
            }
            on_interface(m, &keys);
        })
        .unwrap();
        run.values("displacement").chunks(2).map(|u| u[1]).sum()
    };
    let default = uy(None);
    assert!(default < 0.0, "{default:e}");
    assert!((uy(Some(1)) - default).abs() < 1e-9 * default.abs());
    assert!((uy(Some(2)) + default).abs() < 1e-9 * default.abs());
}

#[test]
fn the_side_of_the_normal() {
    let no = [false; 2];
    // Two bodies: away from the higher number.
    assert_eq!(NormalSide::parent(Some(1), Some(2), 0, no), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(2), Some(1), 0, no), Some((0, false)));
    // The target body: away from the other one; one parent alone, into it.
    assert_eq!(NormalSide::parent(Some(1), Some(2), 2, no), Some((0, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(2), 1, no), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(2), None, 2, no), Some((0, true)));
    assert_eq!(NormalSide::parent(None, Some(2), 1, no), Some((1, false)));
    // One body: away from the active side, else as it comes.
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, [true, false]), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, [false, true]), Some((0, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, no), None);
}
