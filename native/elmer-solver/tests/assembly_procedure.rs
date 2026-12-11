//! `Assembly Solver = True` with a `Bulk Assembly Procedure`, checked
//! against the pristine ElmerSolver (26.2-devel, Rev 9f6af2f85) run of
//! `fem/tests/CoupledPoisson1`: mesh from `ElmerGrid 1 2 angle`
//! (`tests/data/angle/`), the run's messages in
//! `tests/data/coupled_poisson1_stdout.txt`. The `PoissonAssembly.f90` kernel
//! is `elmer-fixtures`' port; basis and quadrature are the test stand-ins.

mod support;

use std::path::Path;
use std::sync::Arc;

use elmer_core::{Dependent, DependentKind, SerialComm, Value};
use elmer_solver::{Model, Simulation, SolverRegistry};
use support::fixtures::Bulk;
use support::{i, r, s, sec, split_change, Capture};

const STDOUT: &str = include_str!("data/coupled_poisson1_stdout.txt");

fn model() -> Model {
    let solver = sec(&[
        ("Assembly Solver", Value::Logical(true)),
        ("Equation", s("poisson")),
        ("Variable", s("TempA")),
        ("Steady State Convergence Tolerance", r(1.0e-5)),
        ("Nonlinear System Relaxation Factor", r(1.0)),
        ("Nonlinear System Max Iterations", i(&[100])),
        ("Nonlinear System Max Stepsize Tests", i(&[30])),
        ("Nonlinear System Convergence Tolerance", r(1.0e-6)),
        ("Linear System Solver", s("iterative")),
        ("Linear System Iterative Method", s("bicgstab")),
        ("Linear System Convergence Tolerance", r(1.0e-8)),
        ("Linear System Max Iterations", i(&[500])),
        ("Linear System Preconditioning", s("ilu1")),
        ("Bulk Assembly Procedure", Value::File("\"./PoissonAssembly\" \"BulkAssembly\"".into())),
        ("Reference Norm", r(0.77824031e-01)),
    ]);
    let body = sec(&[("Equation", i(&[1])), ("Material", i(&[1]))]);
    Model {
        simulation: sec(&[
            ("Coordinate System", s("cartesian")),
            ("Simulation Type", s("steady state")),
            ("Steady State Max Iterations", i(&[1])),
            ("Steady State Min Iterations", i(&[1])),
            ("Output Intervals", i(&[1])),
        ]),
        solvers: vec![solver],
        equations: vec![sec(&[("Active Solvers", i(&[1]))])],
        bodies: vec![body.clone(), body],
        materials: vec![sec(&[("Conductivity", r(1.0)), ("Reaction", r(0.0)), ("Source", r(1.0))])],
        boundary_conditions: vec![sec(&[("Target Boundaries", i(&[1, 2])), ("TempA", r(0.0))])],
        ..Model::default()
    }
}

#[test]
fn coupled_poisson1_matches_elmer() {
    let mesh = support::mesh::FileMesh::read(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle"), 2);
    let mut reg = SolverRegistry::new();
    reg.register_assembly("PoissonAssembly", "BulkAssembly", Arc::new(|_| Ok(Box::new(Bulk::default()))));
    let mut sim = Simulation::new(model());
    let log = Capture::default();
    sim.setup(&mesh, &reg, &log, &SerialComm).unwrap();
    sim.run(&mesh, &log, &SerialComm).unwrap();
    assert_eq!((sim.reference.test_count, sim.reference.pass_count), (1, 1));

    let prefixes = ["CoupledSolver", "BlockSystemAssembly", "PoissonBulkAssembly", "ComputeChange"];
    let got = log.lines(&prefixes);
    let want: Vec<&str> = STDOUT.lines().filter(|l| prefixes.iter().any(|p| l.starts_with(p))).collect();
    assert_eq!(got.len(), want.len(), "{got:#?}");
    for (g, w) in got.iter().zip(&want) {
        if !w.starts_with("ComputeChange") {
            assert_eq!(g, w);
            continue;
        }
        let (gh, gn, gr, gt) = split_change(g);
        let (wh, wn, wr, wt) = split_change(w);
        assert_eq!((gh, gn, gt), (wh, wn, wt));
        // The second iterate's change is BiCGStab round-off (7e-11).
        let tol = if wr < 1e-6 { 1e-8 } else { 1e-7 * wr };
        assert!((gr - wr).abs() <= tol, "{g}\n{w}");
    }
}

/// `CoupledPoisson2`: the source `1 - 20 TempA` taken explicitly makes the
/// plain iteration diverge; the line search (`CheckStepSize`) converges to
/// the case's reference norm.
#[test]
fn coupled_poisson2_line_search() {
    let mesh = support::mesh::FileMesh::read(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle"), 2);
    let mut reg = SolverRegistry::new();
    reg.register_assembly("PoissonAssembly", "BulkAssembly", Arc::new(|_| Ok(Box::new(Bulk::default()))));
    let mut m = model();
    m.materials[0].insert(
        "Source",
        Value::Dependent(Dependent {
            variables: vec!["tempa".into()],
            kind: DependentKind::Table { x: vec![-1.0, 1.0], y: vec![21.0, -19.0], cubic: false, monotone: false },
            rows: 1,
            cols: 1,
        }),
    );
    let p = &mut m.solvers[0];
    p.insert("Reference Norm", r(0.26405675e-01));
    p.insert("Nonlinear System Linesearch", Value::Logical(true));
    p.insert("Nonlinear System Linesearch Iterations", i(&[30]));
    p.insert("Nonlinear System Linesearch Factor", r(0.5));
    p.insert("Nonlinear System Linesearch Limit", r(0.5));
    let mut sim = Simulation::new(m);
    let log = Capture::default();
    sim.setup(&mesh, &reg, &log, &SerialComm).unwrap();
    sim.run(&mesh, &log, &SerialComm).unwrap();
    assert_eq!((sim.reference.test_count, sim.reference.pass_count), (1, 1));
    let steps = log.lines(&["CheckStepSize: Step "]);
    assert!(steps.iter().any(|l| l.contains("rejected, trying new extent:    0.500000")), "{steps:#?}");
}

#[test]
fn missing_and_unregistered_routines_are_fatal() {
    let mut m = model();
    m.solvers[0].0.remove("bulk assembly procedure");
    let mesh = support::mesh::FileMesh::read(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle"), 2);
    let log = Capture::default();
    let err = Simulation::new(m).setup(&mesh, &SolverRegistry::new(), &log, &SerialComm).unwrap_err();
    assert_eq!(err.to_string(), "BlockSystemAssembly: Bulk Assembly Procedure not given!");
    let err = Simulation::new(model()).setup(&mesh, &SolverRegistry::new(), &log, &SerialComm).unwrap_err();
    assert_eq!(
        err.to_string(),
        "BlockSystemAssembly: Assembly routine not found: ./PoissonAssembly BulkAssembly"
    );
    let mut m = model();
    m.solvers[0].insert("Block Solver", Value::Logical(true));
    m.solvers[0].insert("Assembly Solver", Value::Logical(false));
    // A Block Solver counts its blocks from `Variable 1..n`; none here.
    let err = Simulation::new(m).setup(&mesh, &SolverRegistry::new(), &log, &SerialComm).unwrap_err();
    assert_eq!(err.to_string(), "BlockSolver: No variables, nothing to do!");
}

/// `fem/tests/CoupledPoisson2`: the same case with the source `1 - 20 TempA`
/// and the line search. The explicit source diverges without it. The norm is
/// the case's reference norm.
#[test]
fn coupled_poisson2_converges_with_the_line_search() {
    let mut m = model();
    let solver = &mut m.solvers[0];
    solver.insert("Nonlinear System Linesearch", Value::Logical(true));
    solver.insert("Nonlinear System Linesearch Iterations", i(&[30]));
    solver.insert("Nonlinear System Linesearch Factor", r(0.5));
    solver.insert("Nonlinear System Linesearch Limit", r(0.5));
    solver.insert("Reference Norm", r(0.26405675e-01));
    // `Variable TempA; Real MATC "1.0-20*tx"` as a straight line.
    let line = Dependent {
        variables: vec!["tempa".into()],
        kind: DependentKind::Table { x: vec![0.0, 1.0], y: vec![1.0, -19.0], cubic: false, monotone: false },
        rows: 1,
        cols: 1,
    };
    m.materials[0].insert("Source", Value::Dependent(line));
    let mesh = support::mesh::FileMesh::read(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle"), 2);
    let mut reg = SolverRegistry::new();
    reg.register_assembly("PoissonAssembly", "BulkAssembly", Arc::new(|_| Ok(Box::new(Bulk::default()))));
    let mut sim = Simulation::new(m);
    let log = Capture::default();
    sim.setup(&mesh, &reg, &log, &SerialComm).unwrap();
    sim.run(&mesh, &log, &SerialComm).unwrap();
    assert_eq!((sim.reference.test_count, sim.reference.pass_count), (1, 1));
    let lines = log.lines(&["CheckStepSize"]);
    assert!(lines.iter().any(|l| l.contains("rejected, trying new extent:")), "{lines:#?}");
    assert!(log.lines(&["ComputeChange: NS"]).is_empty());
    let id = sim.slots[0].variable.unwrap();
    assert_eq!(sim.vars.by_id(id).conv.nonlin_converged, 1);
}
