//! Simulation-section time control without a Fortran capture: `Timestep
//! Ratios`, `Rotor Angle`, `Real Time Max`, the `time:` namespaces of
//! `Additive Namespaces`, and `Adaptive Timestepping` of a solver with a
//! mesh of its own. Expected values are written out from ElmerSolver.F90's
//! formulas, or are those of an equivalent run.

mod support;

use std::cell::RefCell;
use std::path::Path;
use std::sync::Arc;

use elmer_core::{Dependent, DependentKind, ParamMap, Params, SerialComm, Value};
use elmer_solver::{Model, Simulation, Solver, SolverCtx, SolverError, SolverRegistry};
use support::mesh::FileMesh;
use support::poisson::heat;
use support::{i, r, s, sec, sif_model, Capture};

thread_local! {
    /// Per visit: time, step size, `Probe` of the solver section, and the
    /// globals `rotor angle` and `rotor velo`.
    static VISITS: RefCell<Vec<[f64; 5]>> = const { RefCell::new(Vec::new()) };
}

struct Recorder;

fn recorder(_: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(Recorder))
}

impl Solver for Recorder {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, _transient: bool) -> Result<(), SolverError> {
        let g = |k: &str| ctx.sim.vars.scalar(k).unwrap_or(f64::NAN);
        let v = [g("time"), dt, ctx.params().real("probe").unwrap_or(0.0), g("rotor angle"), g("rotor velo")];
        VISITS.with_borrow_mut(|l| l.push(v));
        Ok(())
    }
}

fn data() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// Runs a transient case of the recording solver alone.
fn visits(simulation: &[(&str, Value)], solver: &[(&str, Value)]) -> Vec<[f64; 5]> {
    let mesh = FileMesh::read(&data().join("1d"), 1);
    let mut sim_sec = sec(&[("Simulation Type", s("transient"))]);
    for (k, v) in simulation {
        sim_sec.insert(k, v.clone());
    }
    let mut sol = sec(&[("Equation", s("rec")), ("Procedure", s("\"Rec\" \"Recorder\""))]);
    for (k, v) in solver {
        sol.insert(k, v.clone());
    }
    let model = Model { simulation: sim_sec, solvers: vec![sol], ..Model::default() };
    let mut reg = SolverRegistry::new();
    reg.register("Rec", "Recorder", recorder);
    let log = Capture::default();
    let mut sim = Simulation::new(model);
    VISITS.with_borrow_mut(Vec::clear);
    sim.setup(&mesh, &reg, &log, &SerialComm).unwrap();
    sim.run(&mesh, &log, &SerialComm).unwrap();
    VISITS.with_borrow_mut(std::mem::take)
}

/// GeometricTimesteps (ElmerSolver.F90:978-1010): ten steps of 0.1 with
/// ratio 4 become `n = nint(ln 4 / ln q)` steps growing by `q = 1 + 3/10`
/// over the same interval.
#[test]
fn timestep_ratios_redistribute_the_interval() {
    let v = visits(&[("Timestep Intervals", i(&[10])), ("Timestep Sizes", r(0.1)), ("Timestep Ratios", r(4.0))], &[]);
    let q = 1.3f64;
    let n = (4.0f64.ln() / q.ln()).round() as usize;
    assert_eq!((v.len(), n), (5, 5));
    assert!((v[0][1] - (1.0 - q) / (1.0 - q.powi(5))).abs() < 1e-14);
    for w in v.windows(2) {
        assert!((w[1][1] / w[0][1] - q).abs() < 1e-12);
    }
    assert!((v[4][0] - 1.0).abs() < 1e-12);
}

/// `Rotor Angle` (ElmerSolver.F90:3077-3090): the keyword at the new time,
/// and its change over the step.
#[test]
fn rotor_angle_globals() {
    let angle = Value::Dependent(Dependent {
        variables: vec!["time".into()],
        kind: DependentKind::Table { x: vec![0.0, 1.0, 2.0], y: vec![0.0, 10.0, 40.0], cubic: false, monotone: false },
        rows: 1,
        cols: 1,
    });
    let v = visits(&[("Timestep Intervals", i(&[2])), ("Timestep Sizes", r(1.0)), ("Rotor Angle", angle)], &[]);
    assert_eq!(v.iter().map(|v| (v[3], v[4])).collect::<Vec<_>>(), vec![(10.0, 10.0), (40.0, 30.0)]);
}

/// `Real Time Max` (ElmerSolver.F90:3467): the run ends after the step that
/// exceeds it.
#[test]
fn real_time_max_ends_the_run() {
    let five = [("Timestep Intervals", i(&[5])), ("Timestep Sizes", r(1.0))];
    assert_eq!(visits(&five, &[]).len(), 5);
    let mut limited = five.to_vec();
    limited.push(("Real Time Max", r(0.0)));
    assert_eq!(visits(&limited, &[]).len(), 1);
    limited[2].1 = r(1.0e6);
    assert_eq!(visits(&limited, &[]).len(), 5);
}

/// `time <n>:` before `time:` before the plain keyword, in the Simulation
/// and the solver sections, with `Additive Namespaces` only.
#[test]
fn time_namespaces() {
    let solver = [("Probe", r(1.0)), ("time: Probe", r(2.0)), ("time 2: Probe", r(3.0))];
    let mut simulation = vec![
        ("Timestep Intervals", i(&[3])),
        ("Timestep Size", r(1.0)),
        ("time 3: Timestep Size", r(0.5)),
        ("Additive Namespaces", Value::Logical(true)),
    ];
    let v = visits(&simulation, &solver);
    assert_eq!(v.iter().map(|v| (v[1], v[2])).collect::<Vec<_>>(), vec![(1.0, 2.0), (1.0, 3.0), (0.5, 2.0)]);
    simulation.pop();
    let v = visits(&simulation, &solver);
    assert_eq!(v.iter().map(|v| (v[1], v[2])).collect::<Vec<_>>(), vec![(1.0, 1.0); 3]);
}

/// `Start Time` sets the clock of a run without a `Restart File`
/// (ElmerSolver.F90:2669-2691).
#[test]
fn start_time_sets_the_clock() {
    let mesh = FileMesh::read(&data().join("1d"), 1);
    let here = Path::new(".");
    for (simulation, t) in [(sec(&[("Start Time", r(2.5))]), 2.5), (sec(&[]), 0.0)] {
        let mut sim = Simulation::new(Model { simulation, ..Model::default() });
        elmer_solver::restart(&mut sim, &mesh, here, here, &Capture::default()).unwrap();
        assert_eq!(sim.vars.scalar("time"), Some(t));
    }
}

/// The adaptive scheme stores and restores each solver's variable in the
/// list of its own mesh: the same substeps as when that mesh is the run's.
#[test]
fn adaptive_timestepping_on_a_solver_mesh() {
    let own = Arc::new(FileMesh::read(&data().join("1d"), 1));
    let run = |on_solver_mesh: bool| {
        let mut model = sif_model(&data().join("timestep/adapt.sif"));
        let first = FileMesh::read(&data().join("1d"), 1);
        let mut reg = SolverRegistry::new();
        reg.register("HeatSolve", "HeatSolver", heat);
        if on_solver_mesh {
            model.solvers[0].insert("Mesh", s("own"));
        }
        let log = Capture::default();
        let mut sim = Simulation::new(model);
        if on_solver_mesh {
            sim.add_solver_mesh("own", own.clone());
        }
        sim.setup(&first, &reg, &log, &SerialComm).unwrap();
        sim.run(&first, &log, &SerialComm).unwrap();
        log.lines(&["ComputeChange", "ExecSimulation: Adaptive("])
    };
    let want = run(false);
    assert!(want.len() > 100);
    assert_eq!(run(true), want);
}
