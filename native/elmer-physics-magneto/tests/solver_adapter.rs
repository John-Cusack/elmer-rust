//! `WhitneyAVSolver` and `WhitneyAVHarmonicSolver` through `elmer-solver`'s
//! `Simulation`, registered under the `.sif` procedure names, on the raw
//! mesh database (tags mapped by the model, as `elmer-run` passes them).

use std::path::PathBuf;
use std::sync::Mutex;

use elmer_core::{NullLogger, ParamMap, SerialComm, Value};
use elmer_solver::{Model, Simulation, SolverRegistry};

static CWD: Mutex<()> = Mutex::new(());

fn numbered(v: &[elmer_sif::model::Section]) -> Vec<ParamMap> {
    let n = v.iter().map(|s| s.id as usize).max().unwrap_or(0);
    let mut out = vec![ParamMap::new(); n];
    for s in v.iter().filter(|s| s.id >= 1) {
        out[s.id as usize - 1] = ParamMap::from(s);
    }
    out
}

/// Runs the first `keep` solvers of `case/sif` (the others dropped) and
/// returns the last kept solver's variable norm, that variable's value
/// count and the reference tally.
fn run_n(case: &str, sif: &str, keep: usize, tweak: impl Fn(&mut Model)) -> (f64, usize, usize) {
    let (_, sim) = simulate(case, sif, keep, tweak);
    let id = sim.slot(keep).unwrap().variable.unwrap();
    let var = sim.vars.by_id(id);
    (var.conv.norm, var.values.len(), sim.reference.pass_count)
}

/// Runs the first `keep` solvers of `case/sif`: the mesh and the simulation
/// after the run.
fn simulate(case: &str, sif: &str, keep: usize, tweak: impl Fn(&mut Model)) -> (elmer_mesh::Mesh, Simulation) {
    try_simulate(case, sif, keep, tweak).unwrap()
}

fn try_simulate(
    case: &str,
    sif: &str,
    keep: usize,
    tweak: impl Fn(&mut Model),
) -> Result<(elmer_mesh::Mesh, Simulation), elmer_solver::SolverError> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(case);
    let parsed = {
        let _guard = CWD.lock().unwrap_or_else(|e| e.into_inner());
        std::env::set_current_dir(&dir).unwrap();
        let path = dir.join(sif);
        let mut parsed = elmer_sif::parse_file(path.to_str().unwrap()).unwrap();
        elmer_sif::complete(&mut parsed.sif, path.to_str().unwrap()).unwrap();
        parsed
    };
    let m = &parsed.sif.runs[0];
    let mut solvers = numbered(&m.solvers);
    solvers.truncate(keep);
    let mut model = Model {
        header: ParamMap::new(),
        simulation: m.simulation.as_ref().map(ParamMap::from).unwrap_or_default(),
        constants: m.constants.as_ref().map(ParamMap::from).unwrap_or_default(),
        solvers,
        equations: numbered(&m.equations),
        bodies: numbered(&m.bodies),
        materials: numbered(&m.materials),
        body_forces: numbered(&m.body_forces),
        initial_conditions: numbered(&m.ics),
        boundary_conditions: numbered(&m.bcs),
        components: Vec::new(),
        distributed: Vec::new(),
        rpar: Vec::new(),
    };
    tweak(&mut model);
    let (db, name) = m.header.mesh_db.clone().unwrap();
    let mesh = elmer_mesh::load(dir.join(db).join(name).to_str().unwrap()).unwrap();
    let mut registry = SolverRegistry::new();
    elmer_physics_magneto::register(&mut registry);
    let mut sim = Simulation::new(model);
    sim.setup(&mesh, &registry, &NullLogger, &SerialComm)?;
    sim.run(&mesh, &NullLogger, &SerialComm)?;
    Ok((mesh, sim))
}

fn run(case: &str, sif: &str, tweak: impl Fn(&mut Model)) -> (f64, usize, usize) {
    run_n(case, sif, 1, tweak)
}

#[test]
fn steady_solver_through_the_simulation() {
    let (norm, n, passed) = run("mgdyn_airgap", "airgap.sif", |_| {});
    // 265 nodes + 1202 edges; norm over the edges only (Norm Permutation).
    assert_eq!(n, 265 + 1202);
    let reference = 7.08538965e-05;
    assert!((norm - reference).abs() / reference < 1e-5, "norm {norm}");
    assert_eq!(passed, 1, "CompareToReferenceSolution for Solver 1");
}

#[test]
fn harmonic_solver_through_the_simulation() {
    // elmer-solver's variable spec parser takes one-word component names
    // only, so `P[P re:1 P im:1]` becomes `P[Pre:1 Pim:1]` with the
    // condition keywords renamed to match.
    let (norm, n, _) = run("mgdyn_airgap_harmonic", "airgap.sif", |m| {
        let s = &mut m.solvers[0];
        s.insert("Linear System Convergence Tolerance", Value::real(1e-10));
        s.insert("Variable", Value::Str("P[Pre:1 Pim:1]".into()));
        for sec in m.boundary_conditions.iter_mut().chain(m.initial_conditions.iter_mut()) {
            let renamed = sec
                .0
                .iter()
                .map(|(k, v)| {
                    let k = match (k.strip_prefix("p re"), k.strip_prefix("p im")) {
                        (Some(rest), _) => format!("pre{rest}"),
                        (_, Some(rest)) => format!("pim{rest}"),
                        _ => k.clone(),
                    };
                    (k, v.clone())
                })
                .collect();
            sec.0 = renamed;
        }
    });
    assert_eq!(n, 2 * (265 + 1202));
    // The pristine run at the same tolerance (tests/data/README.md).
    let reference = 2.42424125e-03;
    assert!((norm - reference).abs() / reference < 1e-5, "norm {norm}");
}

#[test]
fn calc_fields_through_the_simulation() {
    // The section edits of MagnetoDynamicsCalcFields_Init0/_Init, as
    // elmer-run makes them.
    let (norm, n, passed) = run_n("mgdyn_airgap", "airgap.sif", 2, |m| {
        elmer_physics_magneto::calcfields2d::init_section(m, 1, 3);
    });
    // hr_dummy over the 265 nodes holds Magnetic Field Strength 3.
    assert_eq!(n, 265);
    let reference = 3.06334400e3;
    assert!((norm - reference).abs() / reference < 1e-5, "norm {norm}");
    assert_eq!(passed, 2, "CompareToReferenceSolution for Solvers 1 and 2");
}

#[test]
fn mgdyn2d_harmonic_induction_heating3() {
    // fem/tests/InductionHeating3, Solver 1 (MagnetoDynamics2DHarmonic,
    // axisymmetric). The section's `Variable = Potential[Potential Re:1
    // Potential Im:1]` is the solver's default, which `init` creates; it is
    // dropped here because elmer-solver's variable-spec parser takes
    // one-word component names only.
    let (norm, n, passed) = run("InductionHeating3", "crucible.sif", |m| {
        m.solvers[0].0.remove("variable");
    });
    assert_eq!(n, 2 * 5194);
    // Pristine: Solver 1 Norm = 8.88220240E-06 (RefNorm 0.88822024E-05).
    let reference = 8.88220240e-06;
    eprintln!("InductionHeating3: norm {norm:.9e}, rel err {:.3e}", (norm - reference).abs() / reference);
    assert!((norm - reference).abs() / reference < 1e-5, "norm {norm}");
    assert_eq!(passed, 1, "CompareToReferenceSolution for Solver 1");
}

#[test]
fn mgdyn2d_harmonic_induction_heating4_surface_current() {
    // fem/tests/InductionHeating4: InductionHeating3 with the coil current
    // given as `Surface Current` on the coil boundaries (LocalMatrixBC)
    // instead of a body current density. `Variable` dropped as above.
    let (norm, n, passed) = run("InductionHeating4", "crucible.sif", |m| {
        m.solvers[0].0.remove("variable");
    });
    assert!(n > 0);
    // Pristine: Solver 1 Norm = 8.85766857E-06 (RefNorm 8.85766857E-06).
    let reference = 8.85766857e-06;
    eprintln!("InductionHeating4: norm {norm:.9e}, rel err {:.3e}", (norm - reference).abs() / reference);
    assert!((norm - reference).abs() / reference < 1e-5, "norm {norm}");
    assert_eq!(passed, 1, "CompareToReferenceSolution for Solver 1");
}

/// `mgdyn_airgap` without its air gap, and with the fields `calc` of
/// CalcFields.
fn airgap_fields(m: &mut Model, calc: &[&str]) {
    for bc in &mut m.boundary_conditions {
        bc.0.remove("air gap length");
        bc.0.remove("air gap relative permeability");
    }
    for k in calc {
        m.solvers[1].insert(k, Value::Logical(true));
    }
    elmer_physics_magneto::calcfields2d::init_section(m, 1, 3);
}

/// `SUM(x . NF)` over the nodes: `SUM_k x_k(l) dN_k/dx_m = delta_lm` makes
/// it `INT 2 H.B - 3 w = 2 coenergy - energy`, whatever the mesh.
fn assert_virial(mesh: &elmer_mesh::Mesh, sim: &Simulation) {
    use elmer_core::{MeshView, Params};
    let nf = sim.vars.get("nodal force").unwrap();
    let mut virial = 0.0;
    for n in 0..mesh.n_nodes() as u32 {
        let x = mesh.coord(n);
        let s = nf.slot(n).unwrap();
        virial += (0..3).map(|c| x[c] * nf.values[3 * s + c]).sum::<f64>();
    }
    let res = |k: &str| sim.model.simulation.real(k).unwrap();
    let (w, co) = (res("res: magnetic field energy"), res("res: magnetic coenergy"));
    let want = 2.0 * co - w;
    assert!((virial - want).abs() < 1e-8 * want.abs(), "virial {virial}, 2 coenergy - energy {want}");
}

#[test]
fn nodal_forces_take_the_energy_of_the_hb_curve() {
    // CalcFields.F90:1700-1714, 1811: `w_dens` is the curve's integral.
    let (mesh, sim) = simulate("mgdyn_airgap", "airgap.sif", 2, |m| {
        airgap_fields(m, &["Calculate Nodal Forces", "Separate Magnetic Energy"]);
        for mt in &mut m.materials {
            mt.0.remove("relative permeability");
            let data = vec![0.0, 0.0, 1e-4, 10.0, 1e-3, 1000.0, 1.0, 5e6, 10.0, 1e8];
            mt.insert("H-B Curve", Value::Real { rows: 5, cols: 2, data });
        }
        m.solvers[0].insert("Nonlinear System Max Iterations", Value::Integer(vec![1]));
    });
    assert_virial(&mesh, &sim);
}

/// The error of a run of `mgdyn_airgap` with CalcFields after `tweak`.
fn airgap_error(tweak: impl Fn(&mut Model)) -> String {
    let run = try_simulate("mgdyn_airgap", "airgap.sif", 2, |m| {
        tweak(m);
        airgap_fields(m, &[]);
    });
    match run {
        Ok(_) => panic!("the run was not refused"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn a_component_beyond_the_list_is_an_error() {
    let err = airgap_error(|m| {
        m.components = vec![ParamMap::new()];
        m.bodies[0].insert("Component", Value::Integer(vec![3]));
        m.solvers[1].insert("Calculate Flux Linkage", Value::Logical(true));
    });
    assert!(err.contains("Component = 3"), "{err}");
}

#[test]
fn a_precomputed_electric_potential_is_refused() {
    let err = airgap_error(|m| {
        m.solvers[1].insert("Precomputed Electric Potential", Value::Str("phi".into()));
    });
    assert!(err.to_lowercase().contains("precomputed electric potential"), "{err}");
}

/// A Component with a coil adds terms to the steady DoSolve that the own
/// assembly lacks (WhitneyAVSolver.F90:897-916); one without is inert.
#[test]
fn steady_coil_component_is_refused() {
    let with = |coil: bool| {
        try_simulate("mgdyn_airgap", "airgap.sif", 1, |m| {
            let mut c = ParamMap::new();
            c.insert("Name", Value::Str("cable".into()));
            if coil {
                c.insert("Coil Type", Value::Str("massive".into()));
            }
            m.components = vec![c];
        })
    };
    assert!(with(false).is_ok());
    let e = with(true).map(|_| ()).unwrap_err();
    assert!(e.to_string().contains("Coil Type"), "{e}");
}

/// The boundary keywords only `WhitneyAVSolver` reads change nothing in the
/// harmonic one, and the keywords of DefaultSolve that its own solve lacks
/// are refused.
#[test]
fn harmonic_keywords_unread_or_refused() {
    let run = |tweak: &dyn Fn(&mut Model)| {
        try_simulate("mgdyn_airgap_harmonic", "airgap.sif", 1, |m| {
            // One-word component names, as in the test above.
            m.solvers[0].insert("Variable", Value::Str("P[Pre:1 Pim:1]".into()));
            for sec in m.boundary_conditions.iter_mut().chain(m.initial_conditions.iter_mut()) {
                sec.0 = sec.0.iter().map(|(k, v)| (k.replace("p re", "pre").replace("p im", "pim"), v.clone())).collect();
            }
            tweak(m);
        })
        .map(|(_, sim)| sim.vars.by_id(sim.slot(1).unwrap().variable.unwrap()).conv.norm)
    };
    let plain = run(&|_| {}).unwrap();
    let unread = run(&|m| {
        let bc = &mut m.boundary_conditions[0];
        bc.insert("Perfect Electric Conductor", Value::Logical(true));
        bc.insert("Outflow BC", Value::Logical(true));
        bc.insert("Thin Line Crossection Area", Value::real(1.0));
    });
    assert_eq!(unread.unwrap(), plain);
    for k in ["Calculate Loads", "Linear System Skip Complex", "Linear System Solver Disabled"] {
        let e = run(&|m| drop(m.solvers[0].insert(k, Value::Logical(true)))).unwrap_err();
        assert!(e.to_string().contains(&elmer_core::normalize_key(k)), "{k}: {e}");
    }
    let e = run(&|m| {
        m.solvers[0].insert("Linear System Refactorize", Value::Logical(false));
        m.solvers[0].insert("Nonlinear System Max Iterations", Value::Integer(vec![2]));
    });
    assert!(e.unwrap_err().to_string().contains("preconditioner kept"));
}
