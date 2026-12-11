//! `TransientCost` (`fem/src/TransientCost.F90`): the time integral of the
//! weighted misfit between the target field at `Data Coordinates` and the
//! measured `Data i` (functions of time), kept in the solver's global
//! variable and its norm. `Derivative Data Weights` is only warned about,
//! as in the Fortran.

use elmer_core::{normalize_key, ElemId, ParamMap, Params, Value};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::shape::Shape;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::scalars::closest_element_in_mesh;

const CALLER: &str = "TransientCost";
/// `Procedure = "TransientCost" "TransientCost"`.
pub const TRANSIENT_COST: (&str, &str) = ("TransientCost", "TransientCost");

/// `TransientCost_init` (TransientCost.F90:38-56): `Variable = -nooutput
/// -global <Equation>_var` (`CostFunction_var` without an `Equation`)
/// unless given.
pub fn transient_cost_init(p: &mut ParamMap) {
    if p.get("variable").is_none() {
        let name = p.string("equation").unwrap_or("CostFunction").trim().to_string();
        p.insert("Variable", Value::Str(format!("-nooutput -global {name}_var")));
    }
}

/// One data point: its element and basis there, and its accumulated cost.
struct ControlPoint {
    at: Option<(Vec<u32>, Vec<f64>)>,
    cost: f64,
}

/// The settings read on the first visit (`Visited`).
struct Setup {
    points: Vec<ControlPoint>,
    weights: Option<Vec<f64>>,
    t0: f64,
    t1: f64,
    norm_type: i32,
    target: String,
}

#[derive(Default)]
pub struct TransientCost {
    setup: Option<Setup>,
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`TransientCost`].
pub fn transient_cost_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TransientCost::default()))
}

/// A `Real` array keyword as `(rows, cols, row-major data)`.
fn real_array(p: &ParamMap, key: &str) -> Option<(usize, usize, Vec<f64>)> {
    match p.get(key) {
        Some(Value::Real { rows, cols, data }) => Some((*rows, *cols, data.clone())),
        _ => None,
    }
}

impl TransientCost {
    /// TransientCost.F90:111-187: the data points, their elements
    /// (`ClosestElementInMesh`) and the basis at the local coordinates of
    /// `PointInElement( GlobalEps = 1, LocalEps = 0.1 )`.
    fn setup(ctx: &mut SolverCtx<'_>) -> Result<Setup, SolverError> {
        let p = ctx.params().clone();
        let (npoints, ndims, coords) = real_array(&p, "data coordinates")
            .ok_or_else(|| SolverError::fatal(CALLER, "Solver expects > Data Coordinates < "))?;
        ctx.info(CALLER, &format!("Number of data points: {npoints}"), 4);
        ctx.info(CALLER, &format!("Dimension of data points: {ndims}"), 4);
        // DataWeights(Point,1).
        let weights = real_array(&p, "data weights").map(|(rows, cols, d)| (0..rows).map(|i| d[i * cols]).collect());
        if p.get("derivative data weights").is_some() {
            ctx.warn(CALLER, ">Derivative Data Weights< not dealt with yet!");
        }
        let t0 = p.real("start time").unwrap_or(0.0);
        let t1 = p.real("stop time").unwrap_or(f64::MAX);
        let norm_type = p.integer("norm type").unwrap_or(2);
        let target = match p.string("target variable") {
            Some(s) => s.to_string(),
            None => {
                ctx.info(CALLER, ">Target Variable< defaulted to: Temperature", 4);
                "Temperature".to_string()
            }
        };
        let var = ctx
            .sim
            .vars
            .get(&normalize_key(&target))
            .ok_or_else(|| SolverError::fatal(CALLER, format!("Variable not present: {target}")))?;
        if var.dofs > 1 {
            return Err(SolverError::fatal(CALLER, format!("Currently implemented only for scalar variables: {target}")));
        }
        ctx.info(CALLER, "Searching for elements containing data points", 8);
        let mut points = Vec::with_capacity(npoints);
        for i in 0..npoints {
            let mut c = [0.0; 3];
            for (d, cd) in c.iter_mut().enumerate().take(ndims.min(3)) {
                *cd = coords[i * ndims + d];
            }
            let at = match closest_element_in_mesh(ctx, c)? {
                Some(e) => Some(Self::basis_at(ctx, e, c)?),
                None => None,
            };
            points.push(ControlPoint { at, cost: 0.0 });
        }
        ctx.params_mut().insert("res: transient cost", Value::real(0.0));
        Ok(Setup { points, weights, t0, t1, norm_type, target })
    }

    fn basis_at(ctx: &SolverCtx<'_>, e: ElemId, c: [f64; 3]) -> Result<(Vec<u32>, Vec<f64>), SolverError> {
        let el = ctx.mesh.element(e);
        let shape = Shape::get(el.etype.0)
            .ok_or_else(|| SolverError::Unsupported(format!("TransientCost: data points in element type {}", el.etype.0)))?;
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
        let tol = PointTol { global: Some(1.0), local: Some(0.1), ..PointTol::default() };
        let probe = point_in_element(shape, &xyz, c, tol, false, ctx.mesh.dim());
        let mut basis = vec![0.0; xyz.len()];
        shape.basis(probe.uvw, &mut basis);
        Ok((el.nodes.to_vec(), basis))
    }
}

impl Solver for TransientCost {
    /// TransientCost.F90:104-253: within `[Start Time, Stop Time]` each
    /// point adds `dt |d - u|` (`Norm Type = 1`) or `dt (d - u)^2` (2),
    /// times its weight; the sum over the points (and partitions) is the
    /// variable's value and norm and the solver's `res: transient cost`.
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "------------------------------------------------------", 4);
        ctx.info(CALLER, "Computing cost function for transient measurement data", 4);
        if self.setup.is_none() {
            self.setup = Some(Self::setup(ctx)?);
        }
        let s = self.setup.as_mut().expect("set above");
        let time = ctx.scalar("time").unwrap_or(0.0);
        if time < s.t0 {
            ctx.info(CALLER, "Integration not started yet, exiting", 6);
            return Ok(());
        }
        if time > s.t1 {
            ctx.info(CALLER, "Integration finished already, exiting", 6);
            return Ok(());
        }
        let p = ctx.params().clone();
        for (k, cp) in s.points.iter_mut().enumerate() {
            let Some((nodes, basis)) = &cp.at else { continue };
            let key = format!("data {}", k + 1);
            let ref_val = ctx
                .creal(&p, &key)?
                .ok_or_else(|| SolverError::fatal(CALLER, format!("Measurement data not found: Data {}", k + 1)))?;
            let var = ctx.sim.vars.get(&normalize_key(&s.target)).ok_or_else(|| SolverError::NoVariable(s.target.clone()))?;
            let mut sim_val = 0.0;
            for (b, &n) in basis.iter().zip(nodes) {
                let slot = var
                    .slot(n)
                    .ok_or_else(|| SolverError::fatal(CALLER, "Cannot evaluate field with zero permutation"))?;
                sim_val += b * var.values[slot];
            }
            let mut d_cost = match s.norm_type {
                1 => dt * (ref_val - sim_val).abs(),
                2 => dt * (ref_val - sim_val).powi(2),
                k => return Err(SolverError::fatal(CALLER, format!("Invalid norm type: {k}"))),
            };
            if let Some(w) = &s.weights {
                d_cost *= w[k];
            }
            cp.cost += d_cost;
        }
        let mut tot = 0.0;
        for cp in &s.points {
            tot += cp.cost;
        }
        let mut red = [tot];
        ctx.comm.sum_f64(&mut red);
        let tot = red[0];
        if let Some(name) = ctx.variable_name().map(str::to_string) {
            if let Some(v) = ctx.sim.vars.get_mut(&name) {
                v.values.iter_mut().for_each(|x| *x = tot);
                v.conv.norm = tot;
                v.values_changed = true;
            }
        }
        ctx.params_mut().insert("res: transient cost", Value::real(tot));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn init_names_the_global_after_the_equation() {
        let mut p = ParamMap::default();
        p.insert("Equation", Value::Str("TransientCost".into()));
        transient_cost_init(&mut p);
        assert_eq!(p.string("variable"), Some("-nooutput -global TransientCost_var"));
        let mut q = ParamMap::default();
        transient_cost_init(&mut q);
        assert_eq!(q.string("variable"), Some("-nooutput -global CostFunction_var"));
        let mut r = ParamMap::default();
        r.insert("Variable", Value::Str("cost".into()));
        transient_cost_init(&mut r);
        assert_eq!(r.string("variable"), Some("cost"));
    }
}
