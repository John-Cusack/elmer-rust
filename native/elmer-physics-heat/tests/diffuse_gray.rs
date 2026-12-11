//! `Radiation = Diffuse Gray` end to end: `fem/tests/radiation`, an
//! axisymmetric cavity whose inner walls radiate to each other, against the
//! `Reference Norm` of the pristine test (245.276478, tolerance 1e-4). The
//! view factors, their normalisation and the Gebhart factors are computed in
//! process; `elmer-viewfactors` compares them with the `ViewFactors` program.

mod support;

use elmer_core::{Dependent, DependentKind, Value};
use elmer_solver::Model;
use support::backends::SimMesh;
use support::cases::{bicgstab_ilu0, data, heat_solver, ints, norm, run, sec, st};
use support::meshio::read_elmer_mesh;

fn model() -> Model {
    let mut solver = bicgstab_ilu0();
    solver.extend([
        ("Stabilize", Value::Logical(true)),
        ("Nonlinear System Newton After Iterations", ints(&[1])),
        ("Nonlinear System Newton After Tolerance", Value::real(1e-4)),
        ("Nonlinear System Max Iterations", ints(&[50])),
        ("Nonlinear System Consistent Norm", Value::Logical(true)),
        ("Nonlinear System Convergence Tolerance", Value::real(1e-8)),
        ("Nonlinear System Relaxation Factor", Value::real(0.7)),
    ]);
    let inner = sec(&[
        ("Target Boundaries", ints(&[1])),
        ("Heat Flux BC", Value::Logical(true)),
        ("Radiation", st("Diffuse Gray")),
        ("Radiation Target Body", ints(&[-1])),
        ("Emissivity", Value::real(0.6)),
    ]);
    Model {
        simulation: sec(&[
            ("Coordinate System", st("Axi Symmetric")),
            ("Simulation Type", st("steady state")),
            ("Steady State Max Iterations", ints(&[1])),
            ("Output Intervals", ints(&[0])),
        ]),
        constants: sec(&[("Stefan Boltzmann", Value::real(5.67e-8))]),
        solvers: vec![heat_solver("Temperature", &solver)],
        equations: vec![sec(&[("Active Solvers", ints(&[1]))])],
        bodies: vec![
            sec(&[
                ("Target Bodies", ints(&[1])),
                ("Equation", ints(&[1])),
                ("Body Force", ints(&[1])),
                ("Material", ints(&[1])),
                ("Initial Condition", ints(&[1])),
            ]),
            sec(&[
                ("Target Bodies", ints(&[2])),
                ("Equation", ints(&[1])),
                ("Material", ints(&[2])),
                ("Initial Condition", ints(&[1])),
            ]),
        ],
        initial_conditions: vec![sec(&[("Temperature", Value::real(250.0))])],
        body_forces: vec![sec(&[("Heat Source", Value::real(10000.0))])],
        materials: vec![
            sec(&[
                ("Density", Value::real(1.0)),
                ("Heat Conductivity", Value::real(10.0)),
                ("Heat Capacity", Value::real(1.0)),
            ]),
            sec(&[
                ("Density", Value::real(1.0)),
                ("Heat Conductivity", Value::real(1.0)),
                ("Heat Capacity", Value::real(1.0)),
            ]),
        ],
        boundary_conditions: vec![
            inner,
            sec(&[
                ("Target Boundaries", ints(&[2])),
                ("Heat Flux BC", Value::Logical(true)),
                ("Radiation", st("Diffuse Gray")),
                ("Radiation Target Body", ints(&[-1])),
                ("Emissivity", Value::real(0.1)),
            ]),
            sec(&[
                ("Target Boundaries", ints(&[3])),
                ("Temperature", Value::real(100.0)),
            ]),
        ],
        ..Model::default()
    }
}

#[test]
fn axisymmetric_cavity_matches_elmer() {
    let mesh = SimMesh::new(read_elmer_mesh(&data("radiation"), 2));
    let sim = run(model(), &mesh).unwrap();
    let got = norm(&sim, "temperature");
    assert!(
        (got - 245.276478).abs() <= 1e-4 * 245.276478,
        "norm {got} vs 245.276478"
    );
}

/// The same cavity read as Cartesian 2D: the view factors of `view3d`
/// (`elmer-viewfactors` compares them with the `ViewFactors` program); the
/// heat flows out through the walls at 100, so the cavity ends up warmer.
#[test]
fn cartesian_cavity_runs() {
    let mesh = SimMesh::new(read_elmer_mesh(&data("radiation"), 2));
    let mut m = model();
    m.simulation.insert("Coordinate System", st("Cartesian 2D"));
    let sim = run(m, &mesh).unwrap();
    let got = norm(&sim, "temperature");
    assert!(got.is_finite() && got > 100.0, "norm {got}");
}

/// The method keywords: lines have no closed form or clipping, so they
/// change nothing in 2D, an unknown shadowing stops the run, and the shadow
/// meshes from disk are refused.
#[test]
fn view_factor_method_keywords() {
    let mesh = SimMesh::new(read_elmer_mesh(&data("radiation"), 2));
    let with = |key: &str, v: Value| {
        let mut m = model();
        m.simulation.insert("Coordinate System", st("Cartesian 2D"));
        if !key.is_empty() {
            m.solvers[0].insert(key, v);
        }
        run(m, &mesh).map(|s| norm(&s, "temperature")).map_err(|e| e.to_string())
    };
    let base = with("", st("")).unwrap();
    assert_eq!(with("Viewfactor Closed Form Integration", Value::Logical(true)).unwrap(), base);
    assert_eq!(with("Viewfactor Shadowing", st("clipping")).unwrap(), base);
    let err = with("Viewfactor Shadowing", st("magic")).unwrap_err();
    assert!(err.contains("Unknown \"Viewfactor Shadowing\": magic"), "{err}");
    let err = with("Viewfactor Volume Shadow Mesh", st("coarse")).unwrap_err();
    assert!(err.contains("Shadow Mesh"), "{err}");
}

/// An emissivity that is no plain constant (RadiationFactors.F90:1140-1230):
/// the first Gebhart factors take `Initial Emissivity`, else the solver's
/// `Constant Emissivity`, else 0.5, and stay unless `Update Gebhart Factors`
/// computes them again at the true one. The tables here are flat, so the true
/// emissivities are the constant case's.
#[test]
fn variable_emissivity_in_the_gebhart_factors() {
    let mesh = SimMesh::new(read_elmer_mesh(&data("radiation"), 2));
    let table = |e: f64| {
        Value::Dependent(Dependent {
            variables: vec!["Temperature".into()],
            kind: DependentKind::Table { x: vec![0.0, 1000.0], y: vec![e, e], cubic: false, monotone: false },
            rows: 1,
            cols: 1,
        })
    };
    let with = |initial: Option<[f64; 2]>, solver: &[(&str, Value)]| {
        let mut m = model();
        for (i, e) in [(0, 0.6), (1, 0.1)] {
            m.boundary_conditions[i].insert("Emissivity", table(e));
            if let Some(init) = initial {
                m.boundary_conditions[i].insert("Initial Emissivity", Value::real(init[i]));
            }
        }
        for (k, v) in solver {
            m.solvers[0].insert(k, v.clone());
        }
        norm(&run(m, &mesh).unwrap(), "temperature")
    };
    let want = norm(&run(model(), &mesh).unwrap(), "temperature");
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-10 * y;
    assert!(same(with(Some([0.6, 0.1]), &[]), want));
    assert!(same(with(None, &[("Update Gebhart Factors", Value::Logical(true))]), want));
    assert!(same(with(None, &[("Update Gebhardt Factors", Value::Logical(true))]), want));
    // The first factors are at the true emissivity also with a limit of 0.
    assert!(same(
        with(
            None,
            &[
                ("Update Gebhart Factors", Value::Logical(true)),
                ("Gebhart Factors Fixed After Iterations", Value::Integer(vec![0])),
            ]
        ),
        want
    ));
    let half = with(Some([0.5, 0.5]), &[]);
    assert!(!same(half, want), "{half} {want}");
    assert!(same(with(None, &[]), half));
    assert!(same(
        with(None, &[("Constant Emissivity", Value::real(0.3))]),
        with(Some([0.3, 0.3]), &[])
    ));
}

/// The factor keywords that would change the result stop the run, at the
/// value that does.
#[test]
fn factor_keywords_not_ported_are_refused() {
    let mesh = SimMesh::new(read_elmer_mesh(&data("radiation"), 2));
    let with = |keys: &[(&str, Value)]| {
        let mut m = model();
        for (k, v) in keys {
            m.solvers[0].insert(k, v.clone());
        }
        run(m, &mesh).map(|s| norm(&s, "temperature")).map_err(|e| e.to_string())
    };
    let (yes, no) = (Value::Logical(true), Value::Logical(false));
    let base = with(&[]).unwrap();
    for key in ["Update View Factors", "Update Radiator Factors", "Save Gebhardt Factors", "Gebhardt Factors Solver Iterative"] {
        assert!(with(&[(key, yes.clone())]).is_err(), "{key}");
        assert_eq!(with(&[(key, no.clone())]).unwrap(), base, "{key}");
    }
    let err = with(&[("Implicit Gebhardt Factor Fraction", Value::real(0.5))]).unwrap_err();
    assert!(err.contains("Implicit Gebhart Factor Fraction"), "{err}");
    assert!(with(&[("radiation: Linear System Solver", st("iterative"))]).is_err());
    // The flag decides before the namespace's solver does.
    let direct = [("radiation: Linear System Solver", st("iterative")), ("Gebhart Factors Solver Iterative", no)];
    assert_eq!(with(&direct).unwrap(), base);
}
