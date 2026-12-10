//! `FindOptimum` (fem/src/modules/FindOptimum.F90), the secant method: the
//! solver's (global) variable holds the parameters; each visit after the
//! first reads the cost (`Cost Function` of the Simulation, else of the
//! section, else the Simulation constant named by `Cost Function Name`),
//! less `Cost Function Target`, made absolute or negated on request, keeps
//! the best parameters and sets the global `Found Better` to 1 on an
//! improvement (-1 otherwise), and moves the one free parameter:
//! first to its start value, then by `Step Size`, then by the relaxed
//! secant step `relax * f1 (x1 - x0) / (f1 - f0)` limited to `Max Step
//! Size` (nothing once `|f1| < Optimization Tolerance`). With `Optimal
//! Finish` the last visit restores the best parameters.
//!
//! `Optimal Restart` starts from the parameters of `Guess File` (default
//! `best.dat`) and skips the method on that first visit (`GuessOptimum`);
//! `Best File` gets the parameters, cost, improvement count and visit on
//! each improvement, `History File` each evaluation.
//!
//! `simplex` is `SimplexOptimize`, Nelder-Mead from the initial simplex
//! `x0 + ls(i) e_i` (`ls` from `Simplex Relative Length Scale` and `Scale
//! Parameter i`, or the distance to the bound).
//!
//! Refused: methods other than `secant` and `simplex`, and `Internal
//! History`.

use std::path::PathBuf;

use elmer_core::{ParamMap, Params};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, Variable};

const CALLER: &str = "FindOptimum";
const PROCEDURE: (&str, &str) = ("FindOptimum", "FindOptimum");

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |p| {
        check(p)?;
        Ok(Box::new(FindOptimum::default()))
    });
}

fn check(p: &ParamMap) -> Result<(), SolverError> {
    let method = p.string("optimization method").map(elmer_core::normalize_key);
    if !matches!(method.as_deref(), Some("secant") | Some("simplex")) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: Optimization Method {} (only secant and simplex are ported)",
            method.as_deref().unwrap_or("(none)")
        )));
    }
    if p.logical("internal history") == Some(true) {
        return Err(SolverError::Unsupported(format!("{CALLER}: internal history")));
    }
    Ok(())
}

/// Whether `params` is a FindOptimum section.
pub(crate) fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(lib, entry)| lib.eq_ignore_ascii_case(PROCEDURE.0) && entry.eq_ignore_ascii_case(PROCEDURE.1))
}

/// The section's solver writing its files under `case_dir`.
pub(crate) fn with_case_dir(case_dir: PathBuf) -> FindOptimum {
    FindOptimum { case_dir, ..FindOptimum::default() }
}

/// `ES15.6E3`: `ES15.6` with a three-digit exponent.
fn es_e3(x: f64) -> String {
    es_w_e3(x, 15, 6)
}

/// `ESw.dE3`: `ESw.d` with a three-digit exponent.
fn es_w_e3(x: f64, w: usize, d: usize) -> String {
    let s = elmer_solver::fortran_fmt::es(x, w, d);
    match s.rfind(['+', '-']) {
        Some(i) if s.len() - i == 3 && s.starts_with(' ') => format!("{}{}0{}", &s[1..i], &s[i..=i], &s[i + 1..]),
        _ => s,
    }
}

/// `SimplexOptimize`'s SAVEd state (`mode` 0 undecided, 1 reflection, 2
/// expansion, 3 contraction, 4 shrinkage).
#[derive(Default)]
struct Simplex {
    no: usize,
    allocated: bool,
    eig: Vec<Vec<f64>>,
    ls: Vec<f64>,
    xall: Vec<Vec<f64>>,
    f: Vec<f64>,
    x0: Vec<f64>,
    xr: Vec<f64>,
    xc: Vec<f64>,
    mode: u8,
    submode: usize,
    ih: usize,
    il: usize,
    is: usize,
    fr: f64,
    fs: f64,
    fe: f64,
    fh: f64,
    fl: f64,
    nomax: i64,
    ratio: f64,
    maxratio: f64,
}

// Index loops mirror the Fortran's.
#[allow(clippy::needless_range_loop)]
impl Simplex {
    /// The best, worst and second worst points (`il`, `ih`, `is`, 1-based
    /// as SAVEd), then `xc`, the mean of all but the worst. `skip_best`:
    /// the second worst is sought among the points other than the worst
    /// and the best (the first search of FindOptimum.F90:701-731) or other
    /// than the worst only (:797-826).
    fn rank(&mut self, nx: usize, skip_best: bool) {
        self.fl = f64::MAX;
        self.fh = -f64::MAX;
        self.fs = -f64::MAX;
        for i in 1..=nx + 1 {
            if self.f[i - 1] < self.fl {
                self.il = i;
                self.fl = self.f[i - 1];
            }
            if self.f[i - 1] > self.fh {
                self.ih = i;
                self.fh = self.f[i - 1];
            }
        }
        for i in 1..=nx + 1 {
            if i == self.ih || (skip_best && i == self.il) {
                continue;
            }
            if self.f[i - 1] > self.fs {
                self.is = i;
                self.fs = self.f[i - 1];
            }
        }
        self.xc = vec![0.0; nx];
        for i in 1..=nx + 1 {
            if i == self.ih {
                continue;
            }
            for k in 0..nx {
                self.xc[k] += self.xall[i - 1][k];
            }
        }
        for k in 0..nx {
            self.xc[k] /= nx as f64;
        }
    }

    /// `SimplexOptimize(nx, x, cost, minx, maxx, diffx)` (FindOptimum.F90:
    /// 623-853).
    #[allow(clippy::too_many_arguments)]
    fn step(&mut self, x: &mut [f64], cost: &mut f64, minx: &[f64], maxx: &[f64], diffx: &[f64], p: &ParamMap, ctx: &SolverCtx<'_>) {
        const ALPHA: f64 = 1.0;
        const BETA: f64 = 0.5;
        const GAMMA: f64 = 2.0;
        const DELTA: f64 = 0.5;
        let nx = x.len();
        self.no += 1;
        if !self.allocated {
            let lambda = p.real("simplex relative length scale").unwrap_or(0.01);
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
            self.nomax = p.integer("simplex restart interval").map_or(0, i64::from);
            self.maxratio = p.real("simplex restart convergence ratio").unwrap_or(1.0);
            self.allocated = true;
        }
        if self.nomax > 0 && self.no as i64 > self.nomax && self.ratio > self.maxratio {
            ctx.info(CALLER, "Making a restart in simplex", 4);
            self.ratio = 0.0;
            for l in &mut self.ls {
                *l *= 0.1;
            }
            self.no = 1;
        }
        // Memorize the first simplex.
        let no = self.no;
        if no > 1 && no <= nx + 2 {
            self.xall[no - 2].copy_from_slice(x);
            self.f[no - 2] = *cost;
        }
        // Create the first simplex.
        if no <= nx + 1 {
            if no == 1 {
                self.x0.copy_from_slice(x);
            } else {
                for k in 0..nx {
                    x[k] = self.x0[k] + self.ls[no - 2] * self.eig[no - 2][k];
                }
            }
            return;
        }
        if self.mode <= 1 {
            self.rank(nx, true);
        }
        let mut found = false;
        match self.mode {
            0 => self.mode = 1,
            1 => {
                self.fr = *cost;
                self.xr.copy_from_slice(x);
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
                self.fe = *cost;
                if self.fe >= self.fr {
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
                ctx.warn(CALLER, "Srink mode not ok yet!");
                if self.submode == nx {
                    self.mode = 1;
                    self.submode = 0;
                }
            }
            _ => {}
        }
        if found {
            let ih = self.ih;
            self.xall[ih - 1].copy_from_slice(x);
            self.ratio = *cost / self.f[ih - 1];
            self.f[ih - 1] = *cost;
            self.mode = 1;
            self.submode = 0;
            self.rank(nx, false);
        }
        let ih = self.ih;
        match self.mode {
            1 => {
                for k in 0..nx {
                    x[k] = self.xc[k] + ALPHA * (self.xc[k] - self.xall[ih - 1][k]);
                }
            }
            2 => {
                for k in 0..nx {
                    x[k] = self.xc[k] + GAMMA * (self.xc[k] - self.xall[ih - 1][k]);
                }
            }
            3 => {
                for k in 0..nx {
                    x[k] = if self.submode == 1 {
                        self.xc[k] + BETA * (self.xr[k] - self.xc[k])
                    } else {
                        self.xc[k] + BETA * (self.xall[ih - 1][k] - self.xc[k])
                    };
                }
            }
            4 => {
                self.submode += 1;
                let mut i = self.submode;
                if self.submode >= self.il {
                    i += 1;
                }
                for k in 0..nx {
                    x[k] = self.xall[self.il - 1][k] + DELTA * (self.xall[i - 1][k] - self.xall[self.il - 1][k]);
                }
                self.xall[i - 1].copy_from_slice(x);
            }
            _ => {}
        }
    }
}

#[derive(Default)]
pub(crate) struct FindOptimum {
    case_dir: PathBuf,
    /// `Optimization Method` is `simplex`.
    simplex_method: bool,
    simplex: Simplex,
    /// `dParam`: `Scale Parameter i`, default 1.
    scale: Vec<f64>,
    /// `NoImprovements`.
    improvements: usize,
    /// `OptimizationsDone`.
    done: usize,
    fixed: Vec<bool>,
    min_param: Vec<f64>,
    max_param: Vec<f64>,
    best: Vec<f64>,
    min_cost: f64,
    optimal_finish: bool,
    no_values: i64,
    opt_tol: f64,
    /// SecantSearch's SAVEd state.
    secant_no: usize,
    step: f64,
    maxstep: f64,
    relax: f64,
    x: [f64; 3],
    f: [f64; 2],
}

/// `GuessOptimum`: the parameter count, then one value per record
/// (list-directed `READ`); `None` when the file does not exist.
fn read_guess(path: &std::path::Path) -> Result<Option<Vec<f64>>, SolverError> {
    let Ok(text) = std::fs::read_to_string(path) else { return Ok(None) };
    let bad = || SolverError::fatal(CALLER, format!("cannot read the guess file {}", path.display()));
    let mut records = text.lines().filter_map(|l| l.split([' ', ',', '\t']).find(|t| !t.is_empty()));
    let n: usize = records.next().and_then(|t| t.parse().ok()).ok_or_else(bad)?;
    (0..n)
        .map(|_| records.next().and_then(|t| t.replace(['d', 'D'], "E").parse::<f64>().ok()).ok_or_else(bad))
        .collect::<Result<Vec<_>, _>>()
        .map(Some)
}

/// The `Best File` record (FindOptimum.F90:230-241).
fn best_file_text(param: &[f64], cost: f64, improvements: usize, done: usize) -> String {
    let mut out = format!("{}\n", param.len());
    for &x in param {
        out.push_str(&es_w_e3(x, 17, 8));
        out.push('\n');
    }
    out.push_str(&es_w_e3(cost, 17, 8));
    out.push('\n');
    out.push_str(&format!("{improvements}\n{done}\n"));
    out
}

impl FindOptimum {
    fn secant(&mut self, param: &mut [f64], cost: f64, p: &ParamMap) -> Result<(), SolverError> {
        let free: Vec<usize> = (0..param.len()).filter(|&i| !self.fixed[i]).collect();
        if free.len() != 1 {
            return Err(SolverError::fatal(CALLER, "Secant search implemented only for one parameter"));
        }
        let j = free[0];
        self.secant_no += 1;
        let no = self.secant_no;
        if no == 1 {
            self.maxstep = p.real("max step size").unwrap_or(0.0);
            self.step = p.real("step size").unwrap_or(1.0e-3 * (self.max_param[j] - self.min_param[j]));
            self.relax = p.real("relaxation factor").unwrap_or(1.0);
        }
        let [_, x1, x2] = self.x;
        self.x = [x1, x2, 0.0];
        self.f = [self.f[1], cost];
        let [x0, x1, _] = self.x;
        let [f0, f1] = self.f;
        let x2 = if no <= 2 {
            param[j] + (no - 1) as f64 * self.step
        } else if f1.abs() < self.opt_tol {
            x1
        } else {
            let mut dx = self.relax * f1 * (x1 - x0) / (f1 - f0);
            if dx.abs() > self.maxstep {
                dx = self.maxstep.copysign(dx);
            }
            x1 - dx
        };
        self.x[2] = x2;
        param[j] = x2;
        Ok(())
    }
}

impl Solver for FindOptimum {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        let mut param: Vec<f64> = ctx.primary_mut().ok_or_else(|| SolverError::fatal(CALLER, "There are no parameters to optimize!"))?.values.to_vec();
        let n = param.len();
        if n == 0 {
            return Err(SolverError::fatal(CALLER, "There are no parameters to optimize!"));
        }
        let mut cost = 0.0;
        let mut finish = false;
        if self.done == 0 {
            ctx.warn(CALLER, "The solver will soon be removed!");
            if ctx.sim.vars.get("found better").is_none() {
                ctx.sim.vars.add(Variable::global("found better", -1.0))?;
            }
            self.optimal_finish = p.logical("optimal finish") == Some(true);
            self.no_values = ctx.simulation_params().integer("timestep intervals").map_or(0, i64::from);
            self.opt_tol = p.real("optimization tolerance").unwrap_or(0.0);
            self.min_param = vec![-f64::MAX; n];
            self.max_param = vec![f64::MAX; n];
            self.best = vec![0.0; n];
            self.fixed = vec![false; n];
            self.scale = vec![1.0; n];
            self.min_cost = f64::MAX;
            self.simplex_method = p.string("optimization method").map(elmer_core::normalize_key).as_deref() == Some("simplex");
            for i in 0..n {
                let k = i + 1;
                if let Some(d) = p.real(&format!("scale parameter {k}")) {
                    self.scale[i] = d;
                }
                self.fixed[i] = p.logical(&format!("fixed parameter {k}")) == Some(true);
                let init = p.real(&format!("initial parameter {k}"));
                param[i] = init.unwrap_or(0.0);
                if !self.fixed[i] {
                    let minv = p.real(&format!("min parameter {k}"));
                    let maxv = p.real(&format!("max parameter {k}"));
                    if let Some(v) = minv {
                        self.min_param[i] = v;
                    }
                    if let Some(v) = maxv {
                        self.max_param[i] = v;
                    }
                    if init.is_none() {
                        match (minv, maxv) {
                            (Some(a), Some(b)) => param[i] = 0.5 * (a + b),
                            (Some(a), None) => param[i] = a,
                            (None, Some(b)) => param[i] = b,
                            (None, None) => {}
                        }
                    }
                }
            }
            if self.fixed.iter().all(|&f| f) {
                ctx.warn(CALLER, "All parameters are fixed, no optimization!");
                ctx.primary_mut().expect("checked above").values.copy_from_slice(&param);
                return Ok(());
            }
            if p.logical("optimal restart") == Some(true) {
                let file = p.string("guess file").unwrap_or("best.dat").to_string();
                match read_guess(&self.case_dir.join(&file))? {
                    Some(g) => {
                        let m = g.len().min(n);
                        param[..m].copy_from_slice(&g[..m]);
                    }
                    None => ctx.warn(CALLER, &format!("Previous optimum was not found in: {file}")),
                }
                ctx.primary_mut().expect("checked above").values.copy_from_slice(&param);
                self.done += 1;
                return Ok(());
            }
        } else {
            ctx.sim.vars.set_scalar("found better", -1.0);
            let sim = ctx.simulation_params().clone();
            cost = match ctx.creal(&sim, "cost function")? {
                Some(c) => c,
                None => match ctx.creal(&p, "cost function")? {
                    Some(c) => c,
                    None => {
                        let name = p
                            .string("cost function name")
                            .ok_or_else(|| SolverError::fatal(CALLER, "Give Cost Function or its name"))?;
                        sim.real(name).ok_or_else(|| SolverError::fatal(CALLER, "Cost with the given name was not found"))?
                    }
                },
            };
            if let Some(t) = p.real("cost function target") {
                cost -= t;
            }
            if p.logical("cost function absolute") == Some(true) {
                cost = cost.abs();
            } else if p.logical("cost function maximize") == Some(true) {
                cost = -cost;
            }
            if cost < self.min_cost {
                ctx.sim.vars.set_scalar("found better", 1.0);
                self.min_cost = cost;
                self.best.copy_from_slice(&param);
                self.improvements += 1;
                ctx.info(CALLER, &format!("Found New Minimum Cost:{}", es_e3(self.min_cost)), 4);
                // FindOptimum.F90:230-242: `Best File`, rewritten.
                if let Some(name) = p.string("best file") {
                    let path = self.case_dir.join(name);
                    std::fs::write(&path, best_file_text(&param, cost, self.improvements, self.done))
                        .map_err(|e| SolverError::fatal(CALLER, format!("cannot write {}: {e}", path.display())))?;
                }
            }
            // FindOptimum.F90:252-266: `History File`, new at the first
            // evaluation, appended to after it.
            if let Some(name) = p.string("history file") {
                let mut line = format!("{:>8}{}", self.done, es_w_e3(cost, 17, 8));
                for v in &param {
                    line.push_str(&es_w_e3(*v, 17, 8));
                }
                line.push_str(" \n");
                let path = self.case_dir.join(name);
                let r = if self.done == 1 {
                    std::fs::write(&path, line)
                } else {
                    use std::io::Write as _;
                    std::fs::OpenOptions::new().append(true).create(true).open(&path).and_then(|mut f| f.write_all(line.as_bytes()))
                };
                r.map_err(|e| SolverError::fatal(CALLER, format!("{}: {e}", path.display())))?;
            }
            if self.optimal_finish && self.done as i64 == self.no_values - 1 {
                ctx.info(CALLER, "Peforming the last step with the best so far", 4);
                param.copy_from_slice(&self.best);
                finish = true;
            }
        }
        if !finish {
            if self.simplex_method {
                let (minp, maxp, scale) = (self.min_param.clone(), self.max_param.clone(), self.scale.clone());
                self.simplex.step(&mut param, &mut cost, &minp, &maxp, &scale, &p, ctx);
            } else {
                self.secant(&mut param, cost, &p)?;
            }
        }
        ctx.primary_mut().expect("checked above").values.copy_from_slice(&param);
        self.done += 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn secant_steps() {
        let mut o = FindOptimum { fixed: vec![false], min_param: vec![-f64::MAX], max_param: vec![f64::MAX], ..Default::default() };
        let mut p = ParamMap::new();
        let r = |v: f64| elmer_core::Value::Real { rows: 1, cols: 1, data: vec![v] };
        p.insert("Step Size", r(0.1));
        p.insert("Max Step Size", r(1.0));
        p.insert("Relaxation Factor", r(0.5));
        let mut x = [0.0];
        // Start, then one step, then secant on f(x) = x - 0.5.
        o.secant(&mut x, 99.0, &p).unwrap();
        assert_eq!(x, [0.0]);
        o.secant(&mut x, -0.5, &p).unwrap();
        assert_eq!(x, [0.1]);
        o.secant(&mut x, 0.1 - 0.5, &p).unwrap();
        // x1 = 0.1, x0 = 0, f1 = -0.4, f0 = -0.5: dx = 0.5 * -0.4 * 0.1 / 0.1.
        assert!((x[0] - (0.1 + 0.2)).abs() < 1e-12);
        assert!(check(&p).is_err());
        p.insert("Optimization Method", elmer_core::Value::Str("simplex".into()));
        assert!(check(&p).is_ok());
        p.insert("History File", elmer_core::Value::Str("h.dat".into()));
        assert!(check(&p).is_ok());
        p.insert("Internal History", elmer_core::Value::Logical(true));
        assert!(check(&p).is_err());
        assert_eq!(best_file_text(&[-0.103274494, 1.0], 2.5, 1, 3), "2\n -1.03274494E-001\n  1.00000000E+000\n  2.50000000E+000\n1\n3\n");
        assert_eq!(es_e3(8.316270e-4), "  8.316270E-004");
        assert_eq!(es_e3(-3.042330e-4), " -3.042330E-004");
    }
}
