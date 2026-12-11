//! `Exec Solver = When Created` (ElmerSolver.F90:1602-1655): the solver runs
//! once while the solvers are set up, before any other is, with a zero step
//! and steady, and never again.

mod support;

use std::cell::RefCell;
use std::path::Path;
use std::rc::Rc;

use elmer_core::{ParamMap, Params, SerialComm, Value};
use elmer_solver::{Simulation, Solver, SolverCtx, SolverError, SolverRegistry};
use support::{sif_model, Capture};

thread_local! {
    static CALLS: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
}

struct Probe;

fn probe(_: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(Probe))
}

fn note(s: String) {
    CALLS.with_borrow_mut(|c| c.push(s));
}

impl Solver for Probe {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        note(format!("init {}", ctx.params().string("equation").unwrap_or("")));
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let name = ctx.params().string("equation").unwrap_or("").to_string();
        note(format!("solve {name} {dt} {transient}"));
        Ok(())
    }
}

#[test]
fn runs_once_before_the_others_are_set_up() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mesh = support::mesh::FileMesh::read(&data.join("namespace"), 2);
    let mut model = sif_model(&data.join("scanning/case.sif"));
    let section = |eq: &str, created: bool| {
        let mut p = ParamMap::new();
        p.insert("Equation", Value::Str(eq.into()));
        p.insert("Procedure", Value::Str("Probe Probe".into()));
        if created {
            p.insert("Exec Solver", Value::Str("When Created".into()));
        }
        p
    };
    model.solvers = vec![section("first", false), section("mapper", true)];
    let mut reg = SolverRegistry::new();
    reg.register("Probe", "Probe", probe);
    let out = Capture::default();
    let mut sim = Simulation::new(model);
    sim.set_matc(Rc::new(support::SifMatc));
    sim.setup(&mesh, &reg, &out, &SerialComm).unwrap();
    assert_eq!(CALLS.with_borrow(|c| c.clone()), ["init mapper", "solve mapper 0 false", "init first"]);
    assert_eq!(sim.slots.iter().map(|s| s.id).collect::<Vec<_>>(), [1, 2]);
    sim.run(&mesh, &out, &SerialComm).unwrap();
    let ran = CALLS.with_borrow(|c| c.clone());
    assert!(ran.len() > 3 && ran[3..].iter().all(|x| x.starts_with("solve first")), "{ran:?}");
}
