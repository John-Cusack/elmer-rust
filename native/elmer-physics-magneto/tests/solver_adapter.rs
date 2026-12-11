//! `WhitneyAVSolver` and `WhitneyAVHarmonicSolver` through `elmer-solver`'s
//! `Simulation`, registered under the `.sif` procedure names, on the raw
//! mesh database (tags mapped by the model, as `elmer-run` passes them).

use std::path::PathBuf;
use std::sync::Mutex;

use elmer_core::{NullLogger, ParamMap, Params, SerialComm, Value};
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

/// See [`harmonic_solver_through_the_simulation`].
fn one_word_components(m: &mut Model) {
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
}

#[test]
fn harmonic_solver_through_the_simulation() {
    // elmer-solver's variable spec parser takes one-word component names
    // only, so `P[P re:1 P im:1]` becomes `P[Pre:1 Pim:1]` with the
    // condition keywords renamed to match.
    let (norm, n, _) = run("mgdyn_airgap_harmonic", "airgap.sif", one_word_components);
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
    use elmer_core::MeshView;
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

#[test]
fn a_thin_sheet_reports_its_current_power() {
    // CalcFields.F90:3073-3176, linear in the sheet's thickness.
    let power = |thickness: f64| {
        let (_, sim) = simulate("mgdyn_airgap_harmonic", "airgap.sif", 2, |m| {
            one_word_components(m);
            airgap_fields(m, &[]);
            // Read by the potential solver too: only CalcFields' part here.
            let bc = &mut m.boundary_conditions[2];
            bc.insert("Thin Sheet Thickness", Value::real(thickness));
            bc.insert("Thin Sheet Electric Conductivity", Value::real(0.0));
            let bc = &mut m.boundary_conditions[3];
            bc.insert("Thin Sheet Thickness", Value::real(thickness));
            bc.insert("Thin Sheet Electric Conductivity", Value::real(1e3));
        });
        sim.model.simulation.real("res: thin sheet current power").unwrap()
    };
    let p = power(1e-9);
    let q = power(2e-9);
    assert!(p > 0.0, "{p}");
    assert!((q / p - 2.0).abs() < 1e-3, "{p} {q}");
}

/// `InductionHeating3` with CalcFields and a skin layer on its boundary.
fn layer_model(m: &mut Model) {
    // Without the Dirichlet values the linear solve diverges, which ends a run
    // by default (IterSolve.F90:1640-1665).
    m.simulation.insert("Global Abort Not Converged", Value::Logical(false));
    m.solvers[0].0.remove("variable");
    m.solvers[1].insert("Skip Elemental Fields", Value::Logical(true));
    m.boundary_conditions[0].0.clear();
    m.boundary_conditions[0].insert("Target Boundaries", Value::Integer(vec![1]));
    m.boundary_conditions[0].insert("Layer Electric Conductivity", Value::real(1e6));
    elmer_physics_magneto::calcfields2d::init_section(m, 1, 2);
}

#[test]
fn a_2d_layer_heats_the_nodal_joule_field() {
    // CalcFields.F90:2390, 2408-2413: the projected field's integral holds
    // the bulk's power and the layer's.
    use elmer_core::MeshView;
    let (mesh, sim) = simulate("InductionHeating3", "crucible.sif", 2, layer_model);
    let jh = sim.vars.get("joule heating").unwrap();
    let mut total = 0.0;
    for e in 0..mesh.n_bulk() {
        let el = mesh.element(elmer_core::ElemId(e as u32));
        let x: Vec<[f64; 3]> = el.nodes.iter().map(|&n| mesh.coord(n)).collect();
        let f: Vec<f64> = el.nodes.iter().map(|&n| jh.values[jh.slot(n).unwrap()]).collect();
        let rule = elmer_fe::quadrature::gauss_points(el.etype, None).unwrap();
        for t in 0..rule.len() {
            let def = elmer_fe::element_type(el.etype.0).unwrap();
            let (mut status, mut be) = Default::default();
            elmer_fe::info::element_info(def, &x, [rule.u[t], rule.v[t], rule.w[t]], 2, &mut status, &mut be).unwrap();
            let at = |v: &dyn Fn(usize) -> f64| be.basis.iter().enumerate().map(|(k, b)| b * v(k)).sum::<f64>();
            total += rule.s[t] * be.det_j * at(&|k| x[k][0]) * at(&|k| f[k]);
        }
    }
    let res = |k: &str| sim.model.simulation.real(k).unwrap();
    let (bulk, layer) = (res("res: eddy current power"), res("res: surface current power"));
    assert!(layer > 1e-6 * bulk, "{layer} {bulk}");
    assert!((total - bulk - layer).abs() < 1e-3 * layer, "{total} {bulk} {layer}");
}

#[test]
fn a_2d_layer_with_a_component_is_refused() {
    let run = try_simulate("InductionHeating3", "crucible.sif", 2, |m| {
        layer_model(m);
        m.boundary_conditions[0].insert("Component", Value::Integer(vec![1]));
    });
    let err = run.err().expect("not refused").to_string();
    assert!(err.contains("Layer Electric Conductivity"), "{err}");
}

/// `InductionHeating3` with every material changed by `tweak`: CalcFields'
/// nodal `Relative Permeability` (real and imaginary parts) and the energy.
fn relative_permeability(tweak: impl Fn(&mut ParamMap)) -> (Vec<f64>, f64) {
    let (_, sim) = simulate("InductionHeating3", "crucible.sif", 2, |m| {
        m.solvers[0].0.remove("variable");
        m.solvers[1].insert("Skip Elemental Fields", Value::Logical(true));
        m.solvers[1].insert("Calculate Relative Permeability", Value::Logical(true));
        m.materials.iter_mut().for_each(&tweak);
        elmer_physics_magneto::calcfields2d::init_section(m, 1, 2);
    });
    let energy = sim.model.simulation.real("res: electromagnetic field energy").unwrap();
    (sim.vars.get("relative permeability").unwrap().values.to_vec(), energy)
}

#[test]
fn a_permeability_table_is_taken_at_the_nodes() {
    // GetReluctivity's GetReal (Utils.F90:212): a table that is constant
    // gives the constant's fields.
    let (mu, w) = relative_permeability(|mt| drop(mt.insert("Relative Permeability", Value::real(2.0))));
    let table = Value::Dependent(elmer_core::Dependent {
        variables: vec!["coordinate 1".into()],
        kind: elmer_core::DependentKind::Table { x: vec![-1.0, 1.0], y: vec![2.0, 2.0], cubic: false, monotone: false },
        rows: 1,
        cols: 1,
    });
    let (mu_t, w_t) = relative_permeability(|mt| drop(mt.insert("Relative Permeability", table.clone())));
    assert!(mu.chunks(2).all(|m| (m[0] - 2.0).abs() < 1e-6 && m[1].abs() < 1e-6));
    assert!(mu_t.iter().zip(&mu).all(|(a, b)| (a - b).abs() < 1e-6));
    assert!((w_t - w).abs() < 1e-9 * w, "{w_t} {w}");
}

#[test]
fn an_imaginary_reluctivity_alone_has_no_real_part() {
    // GetReluctivityTensorC (Utils.F90:296): `Reluctivity im` found, the
    // permeability is not read. 1/(i nu mu0) is imaginary.
    let nu = 1.0 / (4.0e-7 * std::f64::consts::PI);
    let (_, sim) = simulate("mgdyn_airgap_harmonic", "airgap.sif", 2, |m| {
        one_word_components(m);
        m.materials.iter_mut().for_each(|mt| drop(mt.insert("Reluctivity im", Value::real(nu))));
        airgap_fields(m, &["Calculate Relative Permeability"]);
    });
    let mu = &sim.vars.get("relative permeability").unwrap().values;
    assert!(mu.chunks(2).all(|m| m[0].abs() < 1e-5 && (m[1] + 1.0).abs() < 1e-5), "{:?}", &mu[..4]);
}

#[test]
fn an_imaginary_magnetization_enters_the_field_strength() {
    // CalcFields.F90:1895-1900: H_im = ... - AIMAG(MG_ip).
    let field = |mag: Option<&str>| {
        let (_, sim) = simulate("InductionHeating3", "crucible.sif", 2, |m| {
            m.solvers[0].0.remove("variable");
            m.solvers[1].insert("Skip Elemental Fields", Value::Logical(true));
            m.solvers[1].insert("Calculate Magnetic Field Strength", Value::Logical(true));
            if let Some(k) = mag {
                m.materials.iter_mut().for_each(|mt| drop(mt.insert(k, Value::real(1e4))));
            }
            elmer_physics_magneto::calcfields2d::init_section(m, 1, 2);
        });
        sim.vars.get("magnetic field strength").unwrap().values.to_vec()
    };
    let h = field(None);
    let h3 = field(Some("Magnetization im 3"));
    // Component 3 of the imaginary part is the sixth: the magnetization
    // along z does not change the potential.
    assert!(h3.iter().zip(&h).enumerate().all(|(i, (a, b))| (a - b + if i % 6 == 5 { 1e4 } else { 0.0 }).abs() < 1e-2));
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
