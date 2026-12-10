//! `ParticleFallingBlock/CalculateFraction.F90`: `CalculateFraction`, the
//! fraction `Particle Weight B / Particle Weight` at each node (`-1` where
//! the total weight is below `EPSILON`), with the extremes, ratios and sums
//! printed (`PRINT *`). The fields are read with `VariableGet(
//! Solver % Mesh % Variables, ... )` and indexed as stored, as the Fortran
//! does (CalculateFraction.F90:24-50).

use elmer_core::ParamMap;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::udf::list_real;

const CALLER: &str = "CalculateFraction";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(CalculateFraction))
}

struct CalculateFraction;

/// `SUM( x )`.
fn sum(x: &[f64]) -> f64 {
    let mut s = 0.0;
    for v in x {
        s += v;
    }
    s
}

impl Solver for CalculateFraction {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let get = |name: &str| {
            ctx.variable(name)
                .map(|v| v.values.to_vec())
                .ok_or_else(|| SolverError::fatal(CALLER, format!("no variable '{name}'")))
        };
        let tot = get("particle weight")?;
        let b = get("particle weight b")?;
        let minw = tot.iter().copied().fold(f64::INFINITY, f64::min);
        let maxw = tot.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let sum_tot = sum(&tot);
        let sum_b = sum(&b);
        println!(" Calculate Fraction");
        println!(" Min and max weight:{}{}", list_real(minw), list_real(maxw));
        if minw > f64::EPSILON {
            println!(" Ratio of max and min w:{}", list_real(maxw / minw));
        }
        println!(" Ratio of b and tot w:{}", list_real(sum_b / sum_tot));

        let mut zerocount = 0usize;
        let sid = ctx.solver_id();
        let id = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.id == sid)
            .and_then(|s| s.variable)
            .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        let sum_f = {
            let v = ctx.sim.vars.by_id_mut(id);
            v.values_changed = true;
            if v.values.len() != tot.len() || b.len() != tot.len() {
                return Err(SolverError::fatal(CALLER, "fields of different sizes"));
            }
            for i in 0..tot.len() {
                if tot[i] < f64::EPSILON {
                    v.values[i] = -1.0;
                    zerocount += 1;
                } else {
                    v.values[i] = b[i] / tot[i];
                }
            }
            sum(&v.values)
        };
        println!(" Sum of fraction:{}", list_real(sum_f));
        println!(" Undetermined nodes:{zerocount:>12}");
        Ok(())
    }
}
