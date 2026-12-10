//! Steady `WhitneyAVSolver` against the pristine ElmerSolver reference
//! norms of the quick tests copied under `tests/data` (see the README there).

use std::path::PathBuf;
use std::sync::Mutex;

use elmer_physics_magneto::{solve_steady, Case};

/// The `.sif` `INCLUDE` paths resolve against the working directory, as
/// ElmerSolver runs in the case directory; tests change it one at a time.
static CWD: Mutex<()> = Mutex::new(());

fn load(case: &str, sif: &str) -> Case {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(case);
    let _guard = CWD.lock().unwrap_or_else(|e| e.into_inner());
    std::env::set_current_dir(&dir).unwrap();
    Case::load(&dir.join(sif)).unwrap()
}

/// `CompareToReferenceSolution`'s default relative tolerance.
const REL_TOL: f64 = 1e-5;

#[test]
fn mgdyn_airgap_solver1_norm() {
    let case = load("mgdyn_airgap", "airgap.sif");
    let sol = solve_steady(&case, 1).unwrap();
    // The pristine run prints Norm = 7.08538973E-05; the test's stored
    // reference is 7.08538965E-05.
    let reference = 7.08538965e-05;
    let rel = (sol.norm - reference).abs() / reference;
    eprintln!(
        "mgdyn_airgap: {} nodal + {} edge DOFs, norm {:.9e}, rel err {rel:.3e}",
        sol.n_nodal, sol.n_edges, sol.norm
    );
    assert!(rel < REL_TOL, "norm {} vs {reference}", sol.norm);
}

#[test]
fn unported_options_are_refused() {
    use elmer_core::Value;
    use elmer_physics_magneto::MagnetoError;
    for (key, value) in [
        ("Use Piola Transform", Value::Logical(true)),
        ("Use Lagrange Gauge", Value::Logical(true)),
        ("Linear System Solver", Value::Str("Direct".into())),
        ("Single Node Projection BC", Value::Logical(true)),
    ] {
        let mut case = load("mgdyn_airgap", "airgap.sif");
        let sp = case.solvers[0].as_mut().unwrap();
        sp.insert("Fix Input Current Density", Value::Logical(key == "Single Node Projection BC"));
        sp.insert(key, value);
        match solve_steady(&case, 1) {
            Err(MagnetoError::Unsupported(_)) => {}
            Err(e) => panic!("{key}: unexpected error {e}"),
            Ok(_) => panic!("{key}: accepted"),
        }
    }
}

#[test]
fn mgdyn_airgap_harmonic_solver1_converged_norm() {
    // The case's 1e-6 linear tolerance stops BiCGStab(l) inside a stretch
    // where the residual history reacts to rounding: a 1e-15 relative
    // perturbation of the matrix changes it from iteration 15 on. The norm
    // at that tolerance (pristine 2.42423001E-03, here 2.4242639e-3) then
    // depends on the last bits of the assembly. Converged to 1e-10 both
    // runs take 45 iterations with the same history up to iteration 14,
    // and the pristine run prints Norm = 2.42424125E-03.
    let mut case = load("mgdyn_airgap_harmonic", "airgap.sif");
    case.solvers[0]
        .as_mut()
        .unwrap()
        .insert("Linear System Convergence Tolerance", elmer_core::Value::real(1e-10));
    let sol = elmer_physics_magneto::solve_harmonic(&case, 1).unwrap();
    let reference = 2.42424125e-03;
    let rel = (sol.norm - reference).abs() / reference;
    eprintln!(
        "mgdyn_airgap_harmonic: {} nodal + {} edge complex DOFs, omega {}, {} iterations to {:.3e}, norm {:.9e}, rel err {rel:.3e}",
        sol.n_nodal, sol.n_edges, sol.omega, sol.stats.iterations, sol.stats.residual, sol.norm
    );
    assert_eq!(sol.stats.iterations, 45);
    assert!(rel < REL_TOL, "norm {} vs {reference}", sol.norm);
}

#[test]
fn unported_harmonic_options_are_refused() {
    use elmer_core::Value;
    use elmer_physics_magneto::MagnetoError;
    for (key, value) in [
        ("Linear System Solver", Value::Str("Direct".into())),
        ("Use Piola Transform", Value::Logical(true)),
        ("Variable", Value::Str("P".into())),
    ] {
        let mut case = load("mgdyn_airgap_harmonic", "airgap.sif");
        case.solvers[0].as_mut().unwrap().insert(key, value);
        match elmer_physics_magneto::solve_harmonic(&case, 1) {
            Err(MagnetoError::Unsupported(_) | MagnetoError::Input(_)) => {}
            Err(e) => panic!("{key}: unexpected error {e}"),
            Ok(_) => panic!("{key}: accepted"),
        }
    }
    let mut case = load("mgdyn_airgap_harmonic", "airgap.sif");
    case.materials[2].as_mut().unwrap().insert("Electric Conductivity im", Value::real(1.0));
    assert!(matches!(
        elmer_physics_magneto::solve_harmonic(&case, 1),
        Err(MagnetoError::Unsupported(_))
    ));
}

#[test]
fn mgdyn_airgap_solver2_calcfields_norm() {
    use elmer_physics_magneto::{calc_fields, calcfields::target_solver, Potential};
    let case = load("mgdyn_airgap", "airgap.sif");
    let (pot_id, harmonic) = target_solver(&case, case.solver(2).unwrap()).unwrap();
    assert_eq!((pot_id, harmonic), (1, false));
    let av = solve_steady(&case, pot_id).unwrap();
    let pot = Potential {
        edges: &av.edges,
        n_nodal: av.n_nodal,
        dofs: 1,
        values: &av.values,
    };
    let res = calc_fields(&case, 2, &pot).unwrap();
    let names: Vec<_> = res.fields.iter().map(|f| f.name).collect();
    assert_eq!(names, ["magnetic flux density", "magnetic field strength"]);
    // Pristine: Solver 2 Norm = 3.06334699E+03 (RefNorm 3.06334400E+03), the
    // norm of the last component solved, Magnetic Field Strength 3.
    let reference = 3.06334699e3;
    let rel = (res.norm - reference).abs() / reference;
    eprintln!(
        "mgdyn_airgap CalcFields: {} nodes, B norms {:?}, H norms {:?}, norm {:.9e}, rel err {rel:.3e}",
        res.n, res.fields[0].norms, res.fields[1].norms, res.norm
    );
    assert!(rel < REL_TOL, "norm {} vs {reference}", res.norm);
}

#[test]
fn mgdyn_thinsheet_harmonic_solver1_norm() {
    // fem/tests/mgdyn_thinsheet_harmonic: the airgap_harmonic case with a
    // thin conducting sheet (LocalMatrixThinSheet) on the air-gap boundary
    // instead of the air-gap BC; same mesh, so its sif sits next to it.
    let case = load("mgdyn_airgap_harmonic", "thinsheet.sif");
    let sol = elmer_physics_magneto::solve_harmonic(&case, 1).unwrap();
    // Stored reference (the case's 1e-6 tolerance).
    let reference = 1.22780252e-03;
    let rel = (sol.norm - reference).abs() / reference;
    eprintln!(
        "mgdyn_thinsheet_harmonic: {} iterations to {:.3e}, norm {:.9e}, rel err {rel:.3e}",
        sol.stats.iterations, sol.stats.residual, sol.norm
    );
    assert!(rel < REL_TOL, "norm {} vs {reference}", sol.norm);

    // Converged to 1e-10 the pristine run prints Norm = 1.22780291E-03.
    let mut case = case;
    case.solvers[0]
        .as_mut()
        .unwrap()
        .insert("Linear System Convergence Tolerance", elmer_core::Value::real(1e-10));
    let tight = elmer_physics_magneto::solve_harmonic(&case, 1).unwrap();
    let reference = 1.22780291e-03;
    assert!((tight.norm - reference).abs() / reference < REL_TOL, "converged norm {}", tight.norm);
}

/// `LocalMatrixBC`'s matrices are swapped in its call (WhitneyAVSolver.F90
/// :1130 and :2691): in a steady state the transfer coefficients do nothing,
/// and the perfect conductor's `1d5 <A, eta>` is stiffness, as `Outflow BC`'s
/// `<A, eta> / Wave speed`.
#[test]
fn steady_edge_mass_boundary_terms() {
    use elmer_core::Value;
    let norm = |kv: &[(&str, Value)]| {
        let mut case = load("mgdyn_airgap", "airgap.sif");
        // `Flux`, the boundary without a condition of its own.
        let bc = case.bcs[3].as_mut().unwrap();
        for (k, v) in kv {
            bc.insert(k, v.clone());
        }
        solve_steady(&case, 1).unwrap().norm
    };
    let plain = norm(&[]);
    let transfer = norm(&[
        ("Magnetic Transfer Coefficient", Value::real(1.0e6)),
        ("Electric Transfer Coefficient", Value::real(1.0e6)),
    ]);
    assert_eq!(plain, transfer);
    let pec = norm(&[("Perfect Electric Conductor", Value::Logical(true))]);
    let outflow = norm(&[("Outflow BC", Value::Logical(true)), ("Wave speed", Value::real(1.0e-5))]);
    assert!((pec - plain).abs() > 1e-3 * plain, "{pec} {plain}");
    assert!((pec - outflow).abs() < 1e-8 * pec, "{pec} {outflow}");
}
