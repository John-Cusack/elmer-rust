//! `FilterTimeSeries` (`fem/src/modules/FilterTimeSeries.F90`): running
//! time averages of fields, optionally weighted (`Time Filter`), windowed
//! (`Start | Stop Time | Timestep | Cycle`), decaying (`Decay Timesteps`),
//! squared, absolute or vector length (`Operator`), or the coefficients of
//! a sine or cosine series (`Sine | Cosine Series`, `Frequency`). Each
//! filter `i` keeps its result in the variable `<filter> <Variable i>`,
//! made on the first visit on the field's permutation.
//!
//! Refused: `Start Real Time` and `Real Time Max Fraction` (the wall clock),
//! `Reset Interval` (it zeroes a field pointer the Fortran has nullified),
//! an operator other than none, square, abs or length, `abs` under `First
//! Order` (it blends a previous value it never sets), and a filter whose
//! field would be empty.

use elmer_core::{ParamMap, Params};
use elmer_solver::{Solver, SolverCtx, SolverError, Variable};

const CALLER: &str = "FilterTimeSeries";
/// `Procedure = "FilterTimeSeries" "FilterTimeSeries"`.
pub const FILTER_TIME_SERIES: (&str, &str) = ("FilterTimeSeries", "FilterTimeSeries");

/// The SAVEd state (FilterTimeSeries.F90, `SAVE SubroutineVisited,
/// TimesVisited, CumWeight`).
pub struct FilterTimeSeries {
    times_visited: i32,
    cum_weight: [f64; 99],
}

impl Default for FilterTimeSeries {
    fn default() -> Self {
        Self { times_visited: 0, cum_weight: [0.0; 99] }
    }
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`FilterTimeSeries`].
pub fn filter_time_series_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(FilterTimeSeries::default()))
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("FilterTimeSeries: {what}"))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Operator {
    None,
    Square,
    Abs,
    Length,
}

/// The weights of one update (FilterTimeSeries.F90, after `CumWeight(NoVar)
/// = Relax * CumWeight(NoVar)`): `cold` the old mean's, `cnew` the new
/// value's.
#[derive(Clone, Copy, Debug)]
pub struct Update {
    pub cold: f64,
    pub cnew: f64,
    /// `2 PI freq (time - t0)` of a series.
    pub fcoeff: f64,
    pub nsine: usize,
    pub ncosine: usize,
    pub ratio: f64,
    pub end_ratio: bool,
}

/// The update loop of FilterTimeSeries.F90 over `mean` (`MeanField`):
/// `inst` is `InstField` with `inst_dofs` per node, `prev` its
/// `PrevValues(:,1)` under `First Order`.
pub fn update_mean(mean: &mut [f64], inst: &[f64], prev: Option<&[f64]>, inst_dofs: usize, op: Operator, u: &Update) {
    let nseries = u.nsine.max(u.ncosine);
    let loop_size = mean.len().checked_div(nseries).unwrap_or(mean.len());
    for i in 0..loop_size {
        let (mut val, prevval) = match op {
            Operator::Square => (inst[i].powi(2), prev.map(|p| p[i].powi(2))),
            // `CASE('abs')` sets no previous value (refused with one).
            Operator::Abs => (inst[i].abs(), None),
            Operator::Length => {
                let len = |f: &[f64]| (0..inst_dofs).fold(0.0, |a, k| a + f[inst_dofs * i + k].powf(2.0)).sqrt();
                (len(inst), prev.map(len))
            }
            Operator::None => (inst[i], prev.map(|p| p[i])),
        };
        if let Some(prevval) = prevval {
            val = if u.end_ratio {
                (u.ratio * val + (2.0 - u.ratio) * prevval) / 2.0
            } else {
                (u.ratio * prevval + (2.0 - u.ratio) * val) / 2.0
            };
        }
        if nseries == 0 {
            mean[i] = u.cold * mean[i] + u.cnew * val;
        } else if u.nsine > 0 {
            for j in 1..=u.nsine {
                let k = u.nsine * i + j - 1;
                mean[k] = u.cold * mean[k] + u.cnew * (j as f64 * u.fcoeff).sin() * val;
            }
        } else {
            for j in 1..=u.ncosine {
                let k = u.ncosine * i + j - 1;
                mean[k] = u.cold * mean[k] + u.cnew * (j as f64 * u.fcoeff).cos() * val;
            }
        }
    }
}

/// `GetCReal` / `GetInteger` of the solver section: the value, or zero and
/// not found.
fn creal(ctx: &SolverCtx<'_>, p: &ParamMap, key: &str) -> Result<Option<f64>, SolverError> {
    ctx.creal(p, key)
}

impl Solver for FilterTimeSeries {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dtime: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-----------------------------------------", 4);
        ctx.info(CALLER, "Filtering variables over time", 4);
        ctx.info(CALLER, "-----------------------------------------", 4);
        let p = ctx.params().clone();
        for key in ["start real time", "real time max fraction"] {
            if p.get(key).is_some() {
                return Err(unsupported(&format!("'{key}' (the wall clock)")));
            }
        }
        self.times_visited += 1;
        let time = ctx.scalar("time").unwrap_or(0.0);
        let mut old_var: Option<String> = None;
        for no in 1..=99usize {
            let name = |base: &str| format!("{base} {no}");
            let mut got_stuff = false;
            let mut end_ratio = false;
            let var_name = match p.string(&name("variable")) {
                Some(v) => {
                    if ctx.sim.vars.resolve(v).is_none() {
                        ctx.warn("SaveData", &format!("The desired variable {v} does not exist!"));
                        continue;
                    }
                    old_var = Some(v.to_string());
                    got_stuff = true;
                    v.to_string()
                }
                None => match &old_var {
                    Some(v) => v.clone(),
                    None => break,
                },
            };
            let op = match p.string(&name("operator")) {
                Some(o) => {
                    got_stuff = true;
                    match elmer_core::normalize_key(o).as_str() {
                        "none" => Operator::None,
                        "square" => Operator::Square,
                        "abs" => Operator::Abs,
                        "length" => Operator::Length,
                        other => return Err(unsupported(&format!("Operator '{other}'"))),
                    }
                }
                None => Operator::None,
            };
            if op == Operator::Abs && p.logical("first order") == Some(true) {
                return Err(unsupported("Operator abs with First Order"));
            }
            let mut dt = dtime;
            let mut ratio = 1.0;
            let mut t0 = creal(ctx, &p, &name("start time"))?;
            if let Some(t) = t0 {
                if time < t {
                    ratio = 0.0;
                } else if time - dt < t {
                    ratio = (time - t) / dt;
                }
                got_stuff = true;
            }
            if let Some(t1) = creal(ctx, &p, &name("stop time"))? {
                if time - dt > t1 {
                    ratio = 0.0;
                } else if time > t1 {
                    ratio = (t1 + dt - time) / dt;
                    end_ratio = true;
                }
                got_stuff = true;
            }
            if let Some(n0) = p.integer(&name("start timestep")) {
                if self.times_visited < n0 {
                    ratio = 0.0;
                }
                dt = 1.0;
                got_stuff = true;
            }
            if let Some(n1) = p.integer(&name("stop timestep")) {
                if self.times_visited > n1 {
                    ratio = 0.0;
                }
                dt = 1.0;
                got_stuff = true;
            }
            if p.get(&name("reset interval")).is_some() {
                return Err(unsupported("Reset Interval"));
            }
            // `Decay Time` sets Relax, which the next line sets back to one.
            if creal(ctx, &p, &name("decay time"))?.is_some() {
                got_stuff = true;
            }
            let mut relax = 1.0;
            if let Some(n0) = p.integer(&name("decay timesteps")) {
                relax = (-1.0 / n0 as f64).exp();
                dt = 1.0;
                got_stuff = true;
            }
            let mut phase = 1.0;
            if let Some(st) = creal(ctx, &p, &name("time filter"))? {
                phase = st;
                got_stuff = true;
            }
            let nsine = p.integer(&name("sine series")).unwrap_or(0).max(0) as usize;
            let ncosine = p.integer(&name("cosine series")).unwrap_or(0).max(0) as usize;
            let nseries = nsine.max(ncosine);
            got_stuff = got_stuff || nseries > 0;
            if !got_stuff {
                break;
            }
            let mut freq = 0.0;
            if nseries > 0 {
                freq = creal(ctx, &p, &name("frequency"))?
                    .ok_or_else(|| SolverError::fatal(CALLER, "Fourier series requires frequency"))?;
                // `t0 = GetCReal(...)`: zero when the cycle is not given.
                let c0 = creal(ctx, &p, &name("start cycle"))?;
                t0 = Some(c0.map_or(0.0, |c| 1.0 / c));
                if let Some(c) = c0 {
                    let t = 1.0 / c;
                    if time < t {
                        ratio = 0.0;
                    } else if time - dt < t {
                        ratio = (time - t) / dt;
                    }
                }
                if let Some(c) = creal(ctx, &p, &name("stop cycle"))? {
                    let t1 = 1.0 / c;
                    if time - dt > t1 {
                        ratio = 0.0;
                    } else if time > t1 {
                        ratio = (t1 + dt - time) / dt;
                        end_ratio = true;
                    }
                }
            }
            let t0 = t0.unwrap_or(0.0);

            // InstField, Var % Dofs and Var % Perm: a component is its own
            // one-dof variable on its parent's permutation.
            let (inst, inst_dofs, perm, kind, prev) = {
                let handle = ctx.sim.vars.resolve(&var_name).expect("resolved above");
                let (parent, offset, stride, dofs) = match handle {
                    elmer_solver::variable::VarHandle::Primary(id) => (id, 0, 1, ctx.sim.vars.by_id(id).dofs),
                    elmer_solver::variable::VarHandle::Component { parent, component } => {
                        (parent, component, ctx.sim.vars.by_id(parent).dofs, 1)
                    }
                };
                let v = ctx.sim.vars.by_id(parent);
                let pick = |f: &[f64]| f.iter().skip(offset).step_by(stride).copied().collect::<Vec<f64>>();
                let prev = (p.logical("first order") == Some(true)).then(|| v.prev_values.first().map(|c| pick(c))).flatten();
                (pick(&v.values), dofs, v.perm.clone(), v.kind, prev)
            };
            let filter_name = if nsine > 0 {
                "Sine".to_string()
            } else if ncosine > 0 {
                "Cosine".to_string()
            } else {
                name("Filter")
            };
            let mean_name = format!("{filter_name} {var_name}");
            if ctx.sim.vars.resolve(&mean_name).is_none() {
                let mean_dofs = match op {
                    Operator::None | Operator::Square | Operator::Abs => {
                        if inst_dofs > 1 && nseries > 0 {
                            return Err(SolverError::fatal(CALLER, "Sine and Cosine series are implemented for scalars only!"));
                        }
                        inst_dofs
                    }
                    Operator::Length => 1,
                };
                let mean_dofs = if nseries > 0 { nseries } else { mean_dofs };
                // nsize = SIZE(InstField) * ( MeanDofs / InstDofs ).
                let nsize = inst.len() * (mean_dofs / inst_dofs);
                if nsize == 0 {
                    return Err(unsupported("a filter whose field is empty (MeanDofs / InstDofs = 0)"));
                }
                let var = Variable::new(&mean_name, kind, mean_dofs, perm.clone(), vec![0.0; nsize]);
                // The components are added for a series only; with a Perm.
                let comps: Vec<String> = if perm.is_some() && mean_dofs > 1 {
                    (1..=nseries).map(|j| format!("{mean_name} {j}")).collect()
                } else {
                    Vec::new()
                };
                ctx.sim.vars.add_with_components(var, &comps)?;
            }
            let weight = dt * ratio;
            self.cum_weight[no - 1] *= relax;
            if weight.abs() < f64::MIN_POSITIVE {
                continue;
            }
            let cum = self.cum_weight[no - 1];
            let cold = cum / (cum + weight);
            let (cnew, fcoeff) = if nseries > 0 {
                (2.0 * weight / (cum + weight), 2.0 * std::f64::consts::PI * freq * (time - t0))
            } else {
                (phase * weight / (cum + weight), 0.0)
            };
            let u = Update { cold, cnew, fcoeff, nsine, ncosine, ratio, end_ratio };
            let mut mean = {
                let m = ctx.sim.vars.strided(&mean_name).expect("added above");
                m.iter().collect::<Vec<f64>>()
            };
            update_mean(&mut mean, &inst, prev.as_deref(), inst_dofs, op, &u);
            let mut m = ctx.sim.vars.strided_mut(&mean_name).expect("added above");
            for (i, &x) in mean.iter().enumerate() {
                m.set(i, x);
            }
            self.cum_weight[no - 1] = cum + weight;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn upd(nsine: usize, ncosine: usize) -> Update {
        Update { cold: 0.5, cnew: 1.0, fcoeff: 0.3, nsine, ncosine, ratio: 1.0, end_ratio: false }
    }

    #[test]
    fn plain_mean_and_operators() {
        let mut m = vec![2.0, 4.0];
        update_mean(&mut m, &[-1.0, 3.0], None, 1, Operator::None, &upd(0, 0));
        assert_eq!(m, vec![0.0, 5.0]);
        let mut m = vec![0.0, 0.0];
        update_mean(&mut m, &[-1.0, 3.0], None, 1, Operator::Square, &upd(0, 0));
        assert_eq!(m, vec![1.0, 9.0]);
        let mut m = vec![0.0];
        update_mean(&mut m, &[3.0, 4.0], None, 2, Operator::Length, &upd(0, 0));
        assert_eq!(m, vec![5.0]);
    }

    #[test]
    fn series_coefficients() {
        let mut m = vec![0.0; 4];
        update_mean(&mut m, &[2.0, 1.0], None, 1, Operator::None, &upd(0, 2));
        assert_eq!(m, vec![2.0 * 0.3f64.cos(), 2.0 * 0.6f64.cos(), 0.3f64.cos(), 0.6f64.cos()]);
        let mut m = vec![0.0; 2];
        update_mean(&mut m, &[2.0, 1.0], None, 1, Operator::None, &upd(1, 0));
        assert_eq!(m, vec![2.0 * 0.3f64.sin(), 0.3f64.sin()]);
    }

    #[test]
    fn first_order_blends_the_previous_value() {
        let mut u = upd(0, 0);
        u.cold = 0.0;
        u.ratio = 0.5;
        let mut m = vec![0.0];
        update_mean(&mut m, &[4.0], Some(&[2.0]), 1, Operator::None, &u);
        // (ratio prev + (2 - ratio) val) / 2.
        assert_eq!(m, vec![(0.5 * 2.0 + 1.5 * 4.0) / 2.0]);
        u.end_ratio = true;
        let mut m = vec![0.0];
        update_mean(&mut m, &[4.0], Some(&[2.0]), 1, Operator::None, &u);
        assert_eq!(m, vec![(0.5 * 4.0 + 1.5 * 2.0) / 2.0]);
    }
}
