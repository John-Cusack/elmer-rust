//! `<name> Condition` of a Dirichlet boundary condition (SetElementValues,
//! BoundaryConditionUtils.F90:1734-1752): the nodes where it is negative
//! are left free, the others are fixed as without it. HeatSolver, steady,
//! on the 1dtests mesh with `T = 1` at x = 0 and `T = 3` at x = pi.

mod support;

use std::path::Path;

use elmer_core::{SerialComm, Value};
use elmer_solver::{Model, Simulation, SolverRegistry};
use support::poisson::heat;
use support::{i, r, s, sec, Capture};

fn model(condition: Option<f64>) -> Model {
    let mut right = sec(&[("Target Boundaries", i(&[2])), ("Temperature", r(3.0))]);
    if let Some(c) = condition {
        right.insert("Temperature Condition", Value::real(c));
    }
    Model {
        simulation: sec(&[
            ("Coordinate System", s("cartesian 1d")),
            ("Simulation Type", s("steady state")),
            ("Steady State Max Iterations", i(&[1])),
        ]),
        solvers: vec![sec(&[
            ("Equation", s("heat equation")),
            ("Variable", s("Temperature")),
            ("Procedure", s("\"HeatSolve\" \"HeatSolver\"")),
            ("Linear System Solver", s("direct")),
            ("Nonlinear System Max Iterations", i(&[1])),
        ])],
        equations: vec![sec(&[("Active Solvers", i(&[1]))])],
        bodies: vec![sec(&[("Equation", i(&[1]))])],
        boundary_conditions: vec![sec(&[("Target Boundaries", i(&[1])), ("Temperature", r(1.0))]), right],
        ..Model::default()
    }
}

/// The temperature at x = 0, x = pi/2 and x = pi.
fn solve(condition: Option<f64>) -> [f64; 3] {
    let mesh = support::mesh::FileMesh::read(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/1d"), 1);
    let mut reg = SolverRegistry::new();
    reg.register("HeatSolve", "HeatSolver", heat);
    let mut sim = Simulation::new(model(condition));
    let log = Capture::default();
    sim.setup(&mesh, &reg, &log, &SerialComm).unwrap();
    sim.run(&mesh, &log, &SerialComm).unwrap();
    let t = sim.vars.get("temperature").unwrap();
    let at = |n: u32| t.values[t.slot(n).unwrap()];
    [at(0), at(30), at(60)]
}

#[test]
fn a_negative_condition_leaves_the_node_free() {
    let plain = solve(None);
    assert!((plain[1] - 2.0).abs() < 1e-9 && (plain[2] - 3.0).abs() < 1e-12, "{plain:?}");
    // Zero or positive: fixed as without the condition.
    assert_eq!(solve(Some(0.0)), plain);
    assert_eq!(solve(Some(1.0)), plain);
    // Negative: the end is free (insulated), so T = 1 throughout.
    let free = solve(Some(-1.0));
    for x in free {
        assert!((x - 1.0).abs() < 1e-9, "{free:?}");
    }
}
