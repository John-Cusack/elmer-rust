//! The `Run Control` section: ElmerSolver's control loop
//! (ElmerSolver.F90:360-382, 640-735) and `ControlParameters` with the
//! optimization methods it reaches (OptimizationUtils.F90:409-574, 737-1410).
//!
//! The simulation runs `Run Control Iterations` times. Each later run starts
//! with `ControlParameters`, which picks the next parameter set and puts it
//! into the MATC array `rpar` (`SetRealParametersMATC`); then the input file
//! is read again (`ReloadInputFile(RewindFile=.TRUE.)`, so `$rpar(i)` takes
//! the new values) and the time and iteration counters start over
//! (`InitializeIntervals`). The fields, the solvers and the `Output File`
//! carry on from the previous run. After each run `ControlParameters`
//! evaluates the `Cost Function`, registers the best parameters so far
//! (`Parameter Best File`) and appends to the `Parameter History File`.
//!
//! Re-reading the file is done by parsing it again and handing the keywords
//! whose values changed to `Simulation::reload`, as a later `RUN` block is.
//!
//! Ported: no parameters (a plain repetition, `run` = 1, 2, ...), and the
//! `secant` and `simplex` methods. `Constraint Modes Analysis` makes the
//! runs the constraint modes of the solvers that ask for it (the loop in
//! `crate::case`, the modes in `elmer_solver`). Refused: the tabulated parameters
//! (`SetTabulatedParameters`), the other methods (random, scanning, genetic,
//! bisect, the external hybrd/newuoa/bobyqa), `Optimal Restart` /
//! `Parameter Restart File`, `-rpar` keyword coefficients, `Reset Adaptive
//! Mesh`, `Reset Initial Conditions`, the mesh
//! resets of `ControlResetMesh`, and `Control Procedure`.

use std::io::Write;

use elmer_core::{Logger, ParamMap, Params, Value};
use elmer_solver::{Model, SolverError};

const CALLER: &str = "ControlParameters";
const OPT: &str = "SetOptimizationParameters";

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("Run Control: {}", what.into()))
}

/// Re-reads the input file: the model of its first block.
pub type Reparse = Box<dyn Fn() -> Result<Model, String>>;

/// `ListGetCReal` of a cost keyword (`Cost Function`, `Cost Target`) in a
/// section, evaluated by the simulation.
pub type CostEval<'a> = dyn FnMut(&ParamMap, &str) -> Result<Option<f64>, SolverError> + 'a;

/// The `Run Control` section and the state `ControlParameters` keeps.
pub struct RunControl {
    pub params: ParamMap,
    reparse: Option<Reparse>,
    /// The model as last read, to find what a new reading changes.
    last: Option<Model>,
    /// `NoParam`.
    no_param: usize,
    /// `Param`, `BestParam` and `Cost` (SAVEd in ControlParameters).
    param: Vec<f64>,
    best_param: Vec<f64>,
    cost: f64,
    got_cost: bool,
    /// RegisterCurrentOptimum's `MinCost` and `NoBetter`.
    min_cost: f64,
    no_better: i32,
    opt: Option<Optimizer>,
}

/// Keywords of the section that ask for what is not ported.
const REFUSED_KEYS: [&str; 6] = [
    "optimal restart",
    "parameter restart file",
    "reset adaptive mesh",
    "reset initial conditions",
    "reset mesh",
    "mesh name",
];

impl RunControl {
    /// The section as read before the model (`LoadInputFile(ControlOnly)`).
    pub fn new(params: ParamMap) -> Result<Self, SolverError> {
        for k in REFUSED_KEYS {
            if params.get(k).is_some() {
                return Err(unsupported(format!("'{k}'")));
            }
        }
        if params.0.keys().any(|k| k.starts_with("reset mesh") || k.starts_with("mesh name")) {
            return Err(unsupported("ControlResetMesh"));
        }
        let no_param = match params.integer("parameter count").or_else(|| params.integer("number of parameters")) {
            Some(n) if n < 0 => return Err(SolverError::fatal(CALLER, "a negative Parameter Count")),
            Some(n) => n as usize,
            None => 0,
        };
        Ok(RunControl {
            params,
            reparse: None,
            last: None,
            no_param,
            param: vec![0.0; no_param],
            best_param: vec![0.0; no_param],
            cost: f64::MAX,
            got_cost: false,
            min_cost: f64::MAX,
            no_better: 0,
            opt: None,
        })
    }

    /// How the input file is read again, and its first reading.
    pub fn set_reparse(&mut self, reparse: Reparse, first: Model) {
        self.reparse = Some(reparse);
        self.last = Some(first);
    }

    /// `Run Control Iterations` (1 without it).
    pub fn iterations(&self) -> i32 {
        self.params.integer("run control iterations").unwrap_or(1)
    }

    /// Whether there are parameters (`NoParam > 0`).
    pub fn has_params(&self) -> bool {
        self.no_param > 0
    }

    /// `ControlParameters(Params, piter, GotParams, FinishEarly)`: the
    /// parameters of run `piter`, into MATC's `rpar`. Returns `FinishEarly`.
    pub fn parameters(&mut self, piter: i32, log: &dyn Logger) -> Result<bool, SolverError> {
        if self.no_param == 0 {
            log.info(CALLER, "No parameters to set in \"Run Control\" loop!", 4);
            return Ok(false);
        }
        log.info(CALLER, "-----------------------------------------", 5);
        log.info(CALLER, "Setting sweeping parameters for simulation", 4);
        let no_values = self.params.integer("run control iterations").unwrap_or(0);
        let do_optim = self.params.get("optimization method").is_some();
        let optimal_finish = self.params.logical("optimal finish") == Some(true);
        let mut finish_early = false;
        if optimal_finish && piter == no_values {
            log.info(CALLER, "Performing the last step with the best so far", 4);
            self.param = self.best_param.clone();
        } else if do_optim {
            // `GetSavedOptimum` at piter 1 needs `Optimal Restart` (refused).
            let opt = match self.opt.take() {
                Some(o) => o,
                None => Optimizer::new(&self.params, self.no_param, log)?,
            };
            let mut opt = opt;
            finish_early = opt.set(&self.params, piter, &mut self.param, &mut self.cost, log)?;
            self.opt = Some(opt);
        } else {
            return Err(unsupported("tabulated parameters (SetTabulatedParameters)"));
        }
        set_real_parameters_matc(&self.param)?;
        log.info(CALLER, "-----------------------------------------", 5);
        Ok(finish_early)
    }

    /// `ControlParameters(..., SetCoeffs=.TRUE.)`: the `-rpar` keyword
    /// coefficients (`SetRealParametersKeywordCoeff`).
    pub fn set_coeffs(&mut self, model: &Model, log: &dyn Logger) -> Result<(), SolverError> {
        if self.no_param == 0 {
            log.info(CALLER, "No parameters to set in \"Run Control\" loop!", 4);
            return Ok(());
        }
        if !model.rpar.is_empty() {
            return Err(unsupported("-rpar keyword coefficients (SetRealParametersKeywordCoeff)"));
        }
        log.info(CALLER, "Set 0 coefficients with parameter tags!", 12);
        Ok(())
    }

    /// `ControlParameters(..., PostSimulation=.TRUE.)`: the cost function,
    /// the best parameters so far and the history. `cost` evaluates a
    /// keyword of the section in the finished run (`ListGetCReal`).
    pub fn post(
        &mut self,
        piter: i32,
        cost: &mut CostEval<'_>,
        log: &dyn Logger,
    ) -> Result<(), SolverError> {
        if self.no_param == 0 {
            log.info(CALLER, "No parameters to set in \"Run Control\" loop!", 4);
            return Ok(());
        }
        log.info(CALLER, "-----------------------------------------", 5);
        log.info(CALLER, "Setting sweeping parameters for simulation", 4);
        // GetCostFunction (OptimizationUtils.F90:61-100).
        let got = match cost(&self.params, "cost function")? {
            Some(c) => Some(c),
            None => {
                if self.params.get("cost function name").is_some() {
                    return Err(unsupported("Cost Function Name"));
                }
                None
            }
        };
        self.got_cost = got.is_some();
        if let Some(mut c) = got {
            if let Some(t) = const_real(&self.params, "cost function target")? {
                c -= t;
            }
            if self.params.logical("cost function absolute") == Some(true) {
                c = c.abs();
            } else if self.params.logical("cost function maximize") == Some(true) {
                c = -c;
            }
            log.info("GetCostFunction", &format!("Cost function: {}", es15_6e3(c)), 5);
            self.cost = c;
            self.register_current_optimum(piter, log)?;
        }
        self.save_parameter_history(piter)
    }

    /// `RegisterCurrentOptimum` (OptimizationUtils.F90:515-539).
    fn register_current_optimum(&mut self, piter: i32, log: &dyn Logger) -> Result<(), SolverError> {
        if self.cost.abs() > self.min_cost.abs() {
            return Ok(());
        }
        self.min_cost = self.cost;
        self.best_param = self.param.clone();
        self.no_better += 1;
        log.info(CALLER, &format!("Found New Minimum Cost:{}", es15_6e3(self.min_cost)), 4);
        // SaveCurrentOptimum (OptimizationUtils.F90:151-179).
        let Some(name) = self.params.string("parameter best file").map(file_name) else { return Ok(()) };
        log.info("SaveCurrentOptimum", "Saving current optimum for later use!", 6);
        let mut s = String::new();
        s.push_str(&t20(&self.no_param.to_string(), "! Number of parameters"));
        s.push_str(&list_reals(&self.best_param));
        s.push_str(&t20(&elmer_solver::fortran_fmt::es(self.cost, 12, 6), "! Cost"));
        s.push_str(&t20(&piter.to_string(), "! Iterations"));
        s.push_str(&t20(&self.no_better.to_string(), "! Improvements"));
        std::fs::write(&name, s).map_err(|e| SolverError::fatal("SaveCurrentOptimum", format!("{name}: {e}")))
    }

    /// `SaveParameterHistory` (OptimizationUtils.F90:545-572).
    fn save_parameter_history(&self, piter: i32) -> Result<(), SolverError> {
        let Some(name) = self.params.string("parameter history file").map(file_name) else { return Ok(()) };
        let append = self.params.logical("parameter history append") == Some(true);
        let mut line = list_int(piter);
        if self.got_cost {
            line.push_str(&list_f64(self.cost));
        }
        for &p in &self.param {
            line.push_str(&list_f64(p));
        }
        line.push('\n');
        let file = if piter == 1 && !append {
            std::fs::File::create(&name)
        } else {
            std::fs::OpenOptions::new().create(true).append(true).open(&name)
        };
        file.and_then(|mut f| f.write_all(line.as_bytes()))
            .map_err(|e| SolverError::fatal("SaveParameterHistory", format!("{name}: {e}")))
    }

    /// `ReloadInputFile(RewindFile=.TRUE.)`: the keywords whose values the
    /// new reading changes (an empty model when none does). New or removed
    /// sections and keywords are refused (the same file is read again).
    pub fn reload(&mut self) -> Result<Model, SolverError> {
        let (Some(reparse), Some(last)) = (&self.reparse, &self.last) else {
            return Ok(Model::default());
        };
        let new = reparse().map_err(|e| SolverError::fatal("ReloadInputFile", e))?;
        let block = changed(last, &new)?;
        self.last = Some(new);
        Ok(block)
    }
}

/// A `File` keyword's name (its quotes are kept off by the parser).
fn file_name(s: &str) -> String {
    s.trim().trim_matches('"').to_string()
}

/// `ListGetConstReal`: a constant real keyword.
fn const_real(p: &ParamMap, key: &str) -> Result<Option<f64>, SolverError> {
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { data, .. }) if !data.is_empty() => Ok(Some(data[0])),
        Some(Value::Integer(v)) if !v.is_empty() => Ok(Some(f64::from(v[0]))),
        Some(_) => Err(unsupported(format!("'{key}' that is not a constant real"))),
    }
}

/// `SetRealParametersMATC` (ModelDescription.F90:6620-6638):
/// `rpar(i-1) = Param(i)`, written list-directed (17 significant digits,
/// so MATC reads the same double).
fn set_real_parameters_matc(param: &[f64]) -> Result<(), SolverError> {
    for (i, p) in param.iter().enumerate() {
        let cmd = format!("rpar({i})={}", list_f64(*p).trim());
        elmer_sif::matc::matc_eval(&cmd).map_err(|e| SolverError::fatal("SetRealParametersMATC", format!("{cmd}: {e}")))?;
    }
    Ok(())
}

/// What `new` changes against `old`, section by section.
fn changed(old: &Model, new: &Model) -> Result<Model, SolverError> {
    fn one(old: &ParamMap, new: &ParamMap, what: &str) -> Result<ParamMap, SolverError> {
        let mut out = ParamMap::new();
        for (k, v) in &new.0 {
            match old.0.get(k) {
                Some(o) if o == v => {}
                Some(_) => {
                    out.0.insert(k.clone(), v.clone());
                }
                None => return Err(unsupported(format!("{what} gains '{k}' on reading the file again"))),
            }
        }
        if let Some(k) = old.0.keys().find(|k| !new.0.contains_key(*k)) {
            return Err(unsupported(format!("{what} loses '{k}' on reading the file again")));
        }
        Ok(out)
    }
    fn many(old: &[ParamMap], new: &[ParamMap], what: &str) -> Result<Vec<ParamMap>, SolverError> {
        if old.len() != new.len() {
            return Err(unsupported(format!("the number of {what} sections changes on reading the file again")));
        }
        let mut v: Vec<ParamMap> = Vec::new();
        for (i, (a, b)) in old.iter().zip(new).enumerate() {
            v.push(one(a, b, &format!("{what} {}", i + 1))?);
        }
        // Trailing unchanged sections need not be merged.
        while v.last().is_some_and(|p| p.0.is_empty()) {
            v.pop();
        }
        Ok(v)
    }
    if one(&old.header, &new.header, "Header")?.0.keys().next().is_some() {
        return Err(unsupported("a Header that changes on reading the file again"));
    }
    if many(&old.components, &new.components, "Component")?.iter().any(|p| !p.0.is_empty()) {
        return Err(unsupported("a Component that changes on reading the file again"));
    }
    if old.distributed != new.distributed || old.rpar != new.rpar {
        return Err(unsupported("-distribute / -rpar keywords that change on reading the file again"));
    }
    Ok(Model {
        simulation: one(&old.simulation, &new.simulation, "Simulation")?,
        constants: one(&old.constants, &new.constants, "Constants")?,
        solvers: many(&old.solvers, &new.solvers, "Solver")?,
        equations: many(&old.equations, &new.equations, "Equation")?,
        bodies: many(&old.bodies, &new.bodies, "Body")?,
        materials: many(&old.materials, &new.materials, "Material")?,
        body_forces: many(&old.body_forces, &new.body_forces, "Body Force")?,
        initial_conditions: many(&old.initial_conditions, &new.initial_conditions, "Initial Condition")?,
        boundary_conditions: many(&old.boundary_conditions, &new.boundary_conditions, "Boundary Condition")?,
        ..Model::default()
    })
}

/// Whether `block` changes nothing.
pub fn is_unchanged(block: &Model) -> bool {
    let empty = |v: &[ParamMap]| v.iter().all(|p| p.0.is_empty());
    block.simulation.0.is_empty()
        && block.constants.0.is_empty()
        && empty(&block.solvers)
        && empty(&block.equations)
        && empty(&block.bodies)
        && empty(&block.materials)
        && empty(&block.body_forces)
        && empty(&block.initial_conditions)
        && empty(&block.boundary_conditions)
}

/// The optimization method's state (`SetOptimizationParameters`' SAVEs).
struct Optimizer {
    method: Method,
    min_param: Vec<f64>,
    max_param: Vec<f64>,
    d_param: Vec<f64>,
    init_param: Vec<f64>,
    fixed: Vec<bool>,
    no_free: usize,
    opt_tol: f64,
}

enum Method {
    Secant(Secant),
    Simplex(Box<Simplex>),
}

impl Optimizer {
    /// The first visit of `SetOptimizationParameters` (:770-834).
    fn new(p: &ParamMap, no_param: usize, log: &dyn Logger) -> Result<Self, SolverError> {
        log.info(OPT, "Initializing solver for optimization", 4);
        let opt_tol = const_real(p, "optimization tolerance")?.unwrap_or(0.0);
        let mut min_param = vec![-f64::MAX; no_param];
        let mut max_param = vec![f64::MAX; no_param];
        let mut d_param = vec![0.0; no_param];
        let mut init_param = vec![0.0; no_param];
        let mut fixed = vec![false; no_param];
        for i in 0..no_param {
            let name = format!("parameter {}", i + 1);
            fixed[i] = p.logical(&format!("fixed {name}")) == Some(true);
            let init = const_real(p, &format!("initial {name}"))?;
            if let Some(x) = init {
                init_param[i] = x;
            }
            if !fixed[i] {
                let minv = const_real(p, &format!("min {name}"))?;
                let maxv = const_real(p, &format!("max {name}"))?;
                if let Some(m) = minv {
                    min_param[i] = m;
                }
                if let Some(m) = maxv {
                    max_param[i] = m;
                }
                if init.is_none() {
                    match (minv, maxv) {
                        (Some(a), Some(b)) => init_param[i] = 0.5 * (a + b),
                        (Some(a), None) => init_param[i] = a,
                        (None, Some(b)) => init_param[i] = b,
                        (None, None) => {}
                    }
                }
            }
            d_param[i] = const_real(p, &format!("scale {name}"))?.unwrap_or(1.0);
        }
        let no_free = fixed.iter().filter(|f| !**f).count();
        if no_free == 0 {
            return Err(unsupported("all parameters fixed (no optimization)"));
        }
        if p.logical("internal history") == Some(true) {
            return Err(unsupported("Internal History"));
        }
        let name = p.string("optimization method").unwrap_or("").trim().trim_matches('"').to_lowercase();
        let method = match name.as_str() {
            "secant" => Method::Secant(Secant::default()),
            "simplex" => Method::Simplex(Box::default()),
            m => return Err(unsupported(format!("Optimization Method = {m}"))),
        };
        Ok(Optimizer { method, min_param, max_param, d_param, init_param, fixed, no_free, opt_tol })
    }

    /// `SetOptimizationParameters` (:836-891) after the first visit's setup.
    fn set(&mut self, p: &ParamMap, piter: i32, param: &mut [f64], cost: &mut f64, log: &dyn Logger) -> Result<bool, SolverError> {
        if piter == 1 {
            param.copy_from_slice(&self.init_param);
        }
        let name = match self.method {
            Method::Secant(_) => "secant",
            Method::Simplex(_) => "simplex",
        };
        log.info(OPT, &format!("Manipulating {} parameters using {name}", self.no_free), 4);
        match &mut self.method {
            Method::Secant(s) => {
                if self.no_free != 1 {
                    return Err(SolverError::fatal(OPT, "Secant search implemented only for one parameter"));
                }
                s.step(p, param, *cost, &self.fixed, &self.min_param, &self.max_param, self.opt_tol, log)?;
            }
            Method::Simplex(s) => s.step(p, param, cost, &self.min_param, &self.max_param, &self.d_param, log)?,
        }
        Ok(false)
    }
}

/// `SecantSearch`' SAVEs (OptimizationUtils.F90:1124-1171).
#[derive(Default)]
struct Secant {
    j: usize,
    no: i32,
    step: f64,
    maxstep: f64,
    relax: f64,
    x0: f64,
    x1: f64,
    x2: f64,
    f0: f64,
    f1: f64,
}

impl Secant {
    #[allow(clippy::too_many_arguments)]
    fn step(
        &mut self,
        p: &ParamMap,
        param: &mut [f64],
        cost: f64,
        fixed: &[bool],
        min_param: &[f64],
        max_param: &[f64],
        opt_tol: f64,
        log: &dyn Logger,
    ) -> Result<(), SolverError> {
        if self.no == 0 {
            self.j = fixed.iter().position(|f| !f).unwrap_or(fixed.len().saturating_sub(1));
            log.info(OPT, &format!("Applying secant search to parameter {}", self.j + 1), 7);
        }
        let j = self.j;
        self.no += 1;
        if self.no == 1 {
            // `maxstep` is 0 without `Max StepSize` (ListGetConstReal's default).
            self.maxstep = const_real(p, "max stepsize")?.unwrap_or(0.0);
            self.step = match const_real(p, "initial stepsize")? {
                Some(s) => s,
                None => 1.0e-3 * (max_param[j] - min_param[j]),
            };
            self.relax = const_real(p, "stepsize relaxation factor")?.unwrap_or(1.0);
        }
        self.x0 = self.x1;
        self.x1 = self.x2;
        self.f0 = self.f1;
        self.f1 = cost;
        if self.no <= 2 {
            self.x2 = param[j] + f64::from(self.no - 1) * self.step;
        } else if self.f1.abs() < opt_tol {
            log.info(OPT, "Secent search tolerance reached, doing nothing", 4);
            self.x2 = self.x1;
        } else {
            let mut dx = self.relax * self.f1 * (self.x1 - self.x0) / (self.f1 - self.f0);
            if dx.abs() > self.maxstep {
                dx = self.maxstep.copysign(dx);
            }
            self.x2 = self.x1 - dx;
        }
        param[j] = self.x2;
        Ok(())
    }
}

/// `SimplexOptimize`' SAVEs (OptimizationUtils.F90:1178-1407).
struct Simplex {
    no: i32,
    nomax: i32,
    mode: i32,
    submode: usize,
    eig: Vec<Vec<f64>>,
    ls: Vec<f64>,
    xall: Vec<Vec<f64>>,
    f: Vec<f64>,
    x0: Vec<f64>,
    xr: Vec<f64>,
    xc: Vec<f64>,
    il: usize,
    ih: usize,
    is: usize,
    fl: f64,
    fh: f64,
    fs: f64,
    fr: f64,
    ratio: f64,
    maxratio: f64,
    allocated: bool,
}

impl Default for Simplex {
    fn default() -> Self {
        Simplex {
            no: 0,
            nomax: 0,
            mode: 0,
            submode: 0,
            eig: Vec::new(),
            ls: Vec::new(),
            xall: Vec::new(),
            f: Vec::new(),
            x0: Vec::new(),
            xr: Vec::new(),
            xc: Vec::new(),
            il: 0,
            ih: 0,
            is: 0,
            fl: 0.0,
            fh: 0.0,
            fs: 0.0,
            fr: 0.0,
            ratio: 0.0,
            maxratio: 0.0,
            allocated: false,
        }
    }
}

impl Simplex {
    /// The best, worst and second worst points (`skip_il`: the second worst
    /// also skips the best, as before a step) and the centroid without the
    /// worst.
    fn extremes(&mut self, skip_il: bool) {
        let n1 = self.f.len();
        let nx = n1 - 1;
        self.fl = f64::MAX;
        self.fh = -f64::MAX;
        self.fs = -f64::MAX;
        for i in 0..n1 {
            if self.f[i] < self.fl {
                self.il = i;
                self.fl = self.f[i];
            }
            if self.f[i] > self.fh {
                self.ih = i;
                self.fh = self.f[i];
            }
        }
        for i in 0..n1 {
            if i == self.ih || (skip_il && i == self.il) {
                continue;
            }
            if self.f[i] > self.fs {
                self.is = i;
                self.fs = self.f[i];
            }
        }
        let mut xc = vec![0.0; nx];
        for i in 0..n1 {
            if i == self.ih {
                continue;
            }
            for (c, x) in xc.iter_mut().zip(&self.xall[i]) {
                *c += x;
            }
        }
        self.xc = xc.into_iter().map(|c| c / nx as f64).collect();
    }

    #[allow(clippy::too_many_arguments)]
    fn step(
        &mut self,
        p: &ParamMap,
        x: &mut [f64],
        cost: &mut f64,
        minx: &[f64],
        maxx: &[f64],
        diffx: &[f64],
        log: &dyn Logger,
    ) -> Result<(), SolverError> {
        let nx = x.len();
        let (alpha, beta, gamma, delta) = (1.0, 0.5, 2.0, 0.5);
        self.no += 1;
        if !self.allocated {
            let lambda = const_real(p, "simplex relative length scale")?.unwrap_or(0.01);
            self.ls = (0..nx)
                .map(|i| {
                    if diffx[i].abs() > f64::MIN_POSITIVE {
                        lambda * diffx[i]
                    } else if maxx[i] - x[i] > x[i] - minx[i] {
                        lambda * (maxx[i] - x[i])
                    } else {
                        lambda * (minx[i] - x[i])
                    }
                })
                .collect();
            self.eig = (0..nx).map(|i| (0..nx).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect();
            self.xall = vec![vec![0.0; nx]; nx + 1];
            self.f = vec![0.0; nx + 1];
            self.x0 = vec![0.0; nx];
            self.xr = vec![0.0; nx];
            self.xc = vec![0.0; nx];
            self.nomax = p.integer("simplex restart interval").unwrap_or(0);
            self.maxratio = const_real(p, "simplex restart convergence ratio")?.unwrap_or(1.0);
            self.allocated = true;
        }
        if self.nomax > 0 && self.no > self.nomax && self.ratio > self.maxratio {
            log.info(OPT, "Making a restart in simplex", 4);
            self.ratio = 0.0;
            // `ls = 0.1 * ls`: a default-real constant times a double.
            let c = f64::from(0.1f32);
            self.ls.iter_mut().for_each(|l| *l *= c);
            self.no = 1;
        }
        let no = self.no as usize;
        // Memorize the 1st simplex.
        if no > 1 && no <= nx + 2 {
            self.xall[no - 2] = x.to_vec();
            self.f[no - 2] = *cost;
        }
        // Create the 1st simplex.
        if no <= nx + 1 {
            if no == 1 {
                self.x0 = x.to_vec();
            } else {
                for (k, xk) in x.iter_mut().enumerate() {
                    *xk = self.x0[k] + self.ls[no - 2] * self.eig[no - 2][k];
                }
            }
            return Ok(());
        }
        if self.mode <= 1 {
            self.extremes(true);
        }
        let mut found = false;
        match self.mode {
            0 => self.mode = 1,
            1 => {
                self.fr = *cost;
                self.xr = x.to_vec();
                if self.fr <= self.fs && self.fr >= self.fl {
                    found = true;
                } else if self.fr < self.fl {
                    self.mode = 2;
                } else if self.fr > self.fs {
                    self.mode = 3;
                    self.submode = if self.fr < self.fh { 1 } else { 2 };
                }
            }
            2 => {
                let fe = *cost;
                if fe >= self.fr {
                    x.copy_from_slice(&self.xr);
                    *cost = self.fr;
                }
                found = true;
            }
            3 => {
                if (self.submode == 1 && *cost < self.fr) || (self.submode == 2 && *cost < self.fh) {
                    found = true;
                } else {
                    self.mode = 4;
                    self.submode = 0;
                }
            }
            4 => {
                log.warn(OPT, "Srink mode not ok yet!");
                if self.submode == nx {
                    self.mode = 1;
                    self.submode = 0;
                }
            }
            _ => {}
        }
        if found {
            self.xall[self.ih] = x.to_vec();
            self.ratio = *cost / self.f[self.ih];
            self.f[self.ih] = *cost;
            self.mode = 1;
            self.submode = 0;
            self.extremes(false);
        }
        let ih = self.ih;
        match self.mode {
            1 => {
                for k in 0..nx {
                    x[k] = self.xc[k] + alpha * (self.xc[k] - self.xall[ih][k]);
                }
            }
            2 => {
                for k in 0..nx {
                    x[k] = self.xc[k] + gamma * (self.xc[k] - self.xall[ih][k]);
                }
            }
            3 => {
                for k in 0..nx {
                    x[k] = if self.submode == 1 {
                        self.xc[k] + beta * (self.xr[k] - self.xc[k])
                    } else {
                        self.xc[k] + beta * (self.xall[ih][k] - self.xc[k])
                    };
                }
            }
            4 => {
                self.submode += 1;
                // 1-based `i = submode; IF (submode >= il) i = i + 1`.
                let mut i = self.submode;
                if self.submode > self.il {
                    i += 1;
                }
                let i0 = i - 1;
                let il = self.il;
                for k in 0..nx {
                    x[k] = self.xall[il][k] + delta * (self.xall[i0][k] - self.xall[il][k]);
                }
                self.xall[i0] = x.to_vec();
            }
            _ => {}
        }
        Ok(())
    }
}

/// `ES15.6E3` (GetCostFunction's message).
fn es15_6e3(x: f64) -> String {
    let s = format!("{:.6e}", x.abs());
    let (m, e) = s.split_once('e').expect("exponent");
    let e: i32 = e.parse().expect("integer exponent");
    let body = format!("{}{m}E{}{:03}", if x.is_sign_negative() { "-" } else { "" }, if e < 0 { '-' } else { '+' }, e.abs());
    format!("{body:>15}")
}

/// `'(I0,T20,A)'` / `'(ES12.6,T20,A)'`: the item, then the text from column 20.
fn t20(item: &str, text: &str) -> String {
    format!("{item:<19}{text}\n")
}

/// A list-directed `WRITE(u,*) x(1:n)` of doubles: one record.
fn list_reals(x: &[f64]) -> String {
    let mut s: String = x.iter().map(|&v| list_f64(v)).collect();
    s.push('\n');
    s
}

/// gfortran list-directed `INTEGER(4)` item (elmer-sparse's `list_int`).
fn list_int(i: i32) -> String {
    format!(" {i:>11}")
}

/// gfortran list-directed `REAL(8)` item, with its leading separator blank
/// (elmer-sparse's `list_f64`).
fn list_f64(x: f64) -> String {
    if x.is_nan() {
        return format!(" {:>25}", "NaN");
    }
    if x.is_infinite() {
        return format!(" {:>25}", if x < 0.0 { "-Infinity" } else { "Infinity" });
    }
    let neg = x.is_sign_negative();
    let mag = x.abs();
    let body = if mag == 0.0 {
        Some("0.0000000000000000".to_string())
    } else {
        let sci = format!("{:.16e}", mag);
        let e: i32 = sci[sci.find('e').expect("exponent") + 1..].parse().expect("integer exponent");
        if (-1..17).contains(&e) {
            let dec = if e >= 0 { (16 - e) as usize } else { 17 };
            let mut s = format!("{:.*}", dec, mag);
            if dec == 0 {
                s.push('.');
            }
            Some(s)
        } else {
            None
        }
    };
    match body {
        Some(b) => {
            let v = if neg { format!("-{b}") } else { b };
            format!(" {v:>20}     ")
        }
        None => {
            let sci = format!("{:.16e}", mag);
            let (m, e) = sci.split_once('e').expect("exponent");
            let e: i32 = e.parse().expect("integer exponent");
            let v = format!("{}{m}E{}{:03}", if neg { "-" } else { "" }, if e < 0 { '-' } else { '+' }, e.abs());
            format!(" {v:>25}")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn section(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    fn real(x: f64) -> Value {
        Value::Real { rows: 1, cols: 1, data: vec![x] }
    }

    /// SecantSearch: the initial value, one step, then the secant of the
    /// last two costs, relaxed and limited to `Max Stepsize`.
    #[test]
    fn secant_steps() {
        let p = section(&[
            ("initial stepsize", real(0.5)),
            ("max stepsize", real(10.0)),
            ("stepsize relaxation factor", real(1.0)),
        ]);
        let mut s = Secant::default();
        let log = elmer_core::NullLogger;
        let mut x = [2.0];
        // cost(x) = x - 3: the root after one secant step.
        let mut cost = f64::MAX;
        s.step(&p, &mut x, cost, &[false], &[-f64::MAX], &[f64::MAX], 0.0, &log).unwrap();
        assert_eq!(x[0], 2.0);
        cost = x[0] - 3.0;
        s.step(&p, &mut x, cost, &[false], &[-f64::MAX], &[f64::MAX], 0.0, &log).unwrap();
        assert_eq!(x[0], 2.5);
        cost = x[0] - 3.0;
        s.step(&p, &mut x, cost, &[false], &[-f64::MAX], &[f64::MAX], 0.0, &log).unwrap();
        assert_eq!(x[0], 3.0);
    }

    /// SimplexOptimize: the first `nx + 1` visits lay out the initial
    /// simplex along the unit vectors, then the worst point is reflected.
    #[test]
    fn simplex_initial_simplex_and_reflection() {
        let p = section(&[("simplex relative length scale", real(1.0))]);
        let log = elmer_core::NullLogger;
        let mut s = Simplex::default();
        let f = |x: &[f64]| (x[0] - 1.0).powi(2) + (x[1] - 2.0).powi(2);
        let (minx, maxx, dx) = ([-f64::MAX; 2], [f64::MAX; 2], [1.0; 2]);
        let mut x = [0.0, 0.0];
        let mut cost = f64::MAX;
        s.step(&p, &mut x, &mut cost, &minx, &maxx, &dx, &log).unwrap();
        assert_eq!(x, [0.0, 0.0]);
        cost = f(&x);
        s.step(&p, &mut x, &mut cost, &minx, &maxx, &dx, &log).unwrap();
        assert_eq!(x, [1.0, 0.0]);
        cost = f(&x);
        s.step(&p, &mut x, &mut cost, &minx, &maxx, &dx, &log).unwrap();
        assert_eq!(x, [0.0, 1.0]);
        cost = f(&x);
        // Costs 5, 4, 2: the worst (0,0) reflected through (0.5, 0.5).
        s.step(&p, &mut x, &mut cost, &minx, &maxx, &dx, &log).unwrap();
        assert_eq!(x, [1.0, 1.0]);
    }

    /// The re-read model hands over only the keywords whose values changed.
    #[test]
    fn reload_keeps_only_changes() {
        let a = Model {
            body_forces: vec![section(&[("heat source", real(1.0)), ("x", real(2.0))]), section(&[("y", real(3.0))])],
            ..Model::default()
        };
        let mut b = a.clone();
        b.body_forces[0].insert("heat source", real(5.0));
        let d = changed(&a, &b).unwrap();
        assert_eq!(d.body_forces.len(), 1);
        assert_eq!(d.body_forces[0].0.len(), 1);
        assert!(!is_unchanged(&d));
        assert!(is_unchanged(&changed(&a, &a).unwrap()));
        b.body_forces[1].insert("z", real(0.0));
        assert!(changed(&a, &b).is_err());
    }

    /// `(I0,T20,A)` and the list-directed history items.
    #[test]
    fn file_formats() {
        assert_eq!(t20("1", "! Number of parameters"), "1                  ! Number of parameters\n");
        assert_eq!(list_int(3), "           3");
        assert_eq!(list_f64(0.1), "  0.10000000000000001     ");
        assert_eq!(list_f64(-3.676_946_990_914_931E-2), "  -3.6769469909149310E-002");
    }
}
