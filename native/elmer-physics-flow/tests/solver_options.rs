//! What `FlowSolver` refuses instead of approximating, and FlowSolve's
//! keyword defaults that change the run.

mod support;

use elmer_core::{ParamMap, Value};
use elmer_solver::SolverError;
use support::cases::{data, flow_solver, ints, logical, model, nodal, real, run, sec, st, steady};
use support::mesh::TestMesh;

fn stokes(extra: &[(&str, Value)], material: ParamMap, bc: Vec<(&str, Value)>) -> Result<elmer_solver::Simulation, SolverError> {
    let mesh = TestMesh::read(&data("stokes_channel"), 2);
    let mut v = vec![("Flow Model", st("Stokes")), ("Stabilize", logical(true))];
    v.extend(extra.iter().cloned());
    let mut walls = vec![("Target Boundaries", ints(&[1, 3])), ("Velocity 1", real(0.0)), ("Velocity 2", real(0.0))];
    walls.extend(bc);
    run(model(steady(), flow_solver(2, &v), material, None, vec![sec(&walls)]), &mesh)
}

fn water() -> ParamMap {
    sec(&[("Density", real(1.0)), ("Viscosity", real(1.0))])
}

fn assert_unsupported(r: Result<elmer_solver::Simulation, SolverError>, what: &str) {
    match r {
        Err(SolverError::Unsupported(m)) => assert!(m.to_lowercase().contains(what), "{m}"),
        Err(e) => panic!("expected Unsupported({what}), got {e}"),
        Ok(_) => panic!("expected Unsupported({what}), got a run"),
    }
}

#[test]
fn refuses_unported_options() {
    let it = ("Nonlinear System Max Iterations", ints(&[1]));
    assert_unsupported(
        stokes(&[it.clone(), ("Stabilization Method", st("VMS"))], water(), vec![]),
        "vms",
    );
    let mut gas = water();
    gas.insert("Compressibility Model", st("Perfect Gas"));
    assert_unsupported(stokes(std::slice::from_ref(&it), gas, vec![]), "compressibility");
    assert_unsupported(
        stokes(std::slice::from_ref(&it), water(), vec![("VMS Wall", Value::Logical(true))]),
        "vms wall",
    );
    let mut nn = water();
    nn.insert("Viscosity Model", st("carreau"));
    assert_unsupported(stokes(&[it], nn, vec![]), "viscosity model");
}

/// `Nonlinear System Max Iterations` is read without a default, so FlowSolve
/// without it runs no iteration at all: the field keeps its start value
/// (1e-6 for `Equation = Navier-Stokes`, boundary values where Dirichlet
/// conditions initialize it).
#[test]
fn absent_max_iterations_runs_nothing() {
    let sim = stokes(&[], water(), vec![]).unwrap();
    let mesh = TestMesh::read(&data("stokes_channel"), 2);
    for (k, v) in nodal(&sim, mesh.coords.len()).iter().enumerate() {
        let on_wall = mesh.coords[k][1] == 0.0 || mesh.coords[k][1] == 1.0;
        let u = if on_wall { 0.0 } else { 1.0e-6 };
        assert_eq!(v, &vec![u, u, 1.0e-6], "node {}", k + 1);
    }
}

/// FlowSolve.F90:1404-1407: the boundary terms are integrated in time as the
/// bulk is. A viscous plug in a channel of length 2 braked by `Slip
/// Coefficient 1 = s` on its two ends keeps a uniform `U` with `rho L U' =
/// -2 s U`, so a step of `Newmark Beta = b` multiplies it by `(1 - (1 - b)
/// a) / (1 + b a)`, `a = 2 s dt / (rho L)`. The first step is implicit
/// whatever `b` (InitializeTimestep).
#[test]
fn boundary_terms_follow_the_timestepping_method() {
    let mesh = TestMesh::read(&data("stokes_channel"), 2);
    let x: Vec<f64> = mesh.coords.iter().map(|c| c[0]).collect();
    let length = x.iter().cloned().fold(f64::MIN, f64::max) - x.iter().cloned().fold(f64::MAX, f64::min);
    let (s, dt) = (0.7, 0.5);
    for beta in [1.0, 0.5] {
        let simulation = sec(&[
            ("Coordinate System", st("Cartesian")),
            ("Simulation Type", st("Transient")),
            ("Timestepping Method", st("Newmark")),
            ("Newmark Beta", real(beta)),
            ("Timestep Sizes", real(dt)),
            ("Timestep Intervals", ints(&[2])),
        ]);
        let solver = flow_solver(
            2,
            &[
                ("Flow Model", st("No Convection")),
                ("Stabilize", logical(true)),
                ("Nonlinear System Max Iterations", ints(&[1])),
            ],
        );
        let bcs = vec![
            sec(&[("Target Boundaries", ints(&[1, 3])), ("Velocity 2", real(0.0))]),
            sec(&[("Target Boundaries", ints(&[2, 4])), ("Slip Coefficient 1", real(s))]),
        ];
        let stiff = sec(&[("Density", real(1.0)), ("Viscosity", real(1.0e5))]);
        let mut m = model(simulation, solver, stiff, None, bcs);
        m.initial_conditions = vec![sec(&[("Velocity 1", real(1.0)), ("Velocity 2", real(0.0)), ("Pressure", real(0.0))])];
        m.bodies[0].insert("Initial Condition", ints(&[1]));
        let sim = run(m, &mesh).unwrap();
        let a = 2.0 * s * dt / length;
        let want = 1.0 / (1.0 + a) * (1.0 - (1.0 - beta) * a) / (1.0 + beta * a);
        for v in nodal(&sim, mesh.coords.len()) {
            assert!((v[0] - want).abs() < 1e-4, "beta {beta}: {} against {want}", v[0]);
        }
    }
}

/// `Constant-Viscosity Start` (FlowSolve.F90:352-356, 1466-1468): the first
/// iteration of the run takes the constant `Viscosity`, the later ones the
/// `Viscosity Model`, as a `Newtonian Viscosity Condition` positive in the
/// first iteration only.
#[test]
fn constant_viscosity_start_covers_the_first_iteration() {
    let mut power = water();
    power.insert("Viscosity Model", st("power law"));
    power.insert("Viscosity Exponent", real(0.6));
    power.insert("Critical Shear Rate", real(1e-3));
    let mesh = TestMesh::read(&data("stokes_channel"), 2);
    let solve = |iterations: i32, extra: Option<(&str, Value)>, material: ParamMap| {
        let mut v = vec![
            ("Flow Model", st("Stokes")),
            ("Stabilize", logical(true)),
            ("Nonlinear System Max Iterations", ints(&[iterations])),
        ];
        v.extend(extra);
        let walls = sec(&[("Target Boundaries", ints(&[1, 3])), ("Velocity 1", real(0.0)), ("Velocity 2", real(0.0))]);
        let inflow = sec(&[("Target Boundaries", ints(&[4])), ("External Pressure", real(-1.0)), ("Velocity 2", real(0.0))]);
        let sim = run(model(steady(), flow_solver(2, &v), material, None, vec![walls, inflow]), &mesh).unwrap();
        nodal(&sim, mesh.coords.len())
    };
    let start = || Some(("Constant-Viscosity Start", logical(true)));
    let newtonian = || Some(("Newtonian Viscosity Condition", real(1.0)));
    assert_eq!(solve(1, start(), power.clone()), solve(1, None, water()));
    let second = solve(2, start(), power.clone());
    assert_ne!(second, solve(2, newtonian(), power.clone()));
    assert_ne!(second, solve(2, None, power));
}
