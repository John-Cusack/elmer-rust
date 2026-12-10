// SPDX-License-Identifier: LGPL-2.1-or-later
//! `CompressibilityScale` (fem/src/modules/ArtificialCompressibility.F90:
//! 48-449): the scaling of the fluid's `Artificial Compressibility` with
//! which the compressed fluid yields to the mean surface pressure as much
//! as the structure does.
//!
//! The volume and the volume times the compressibility are integrated over
//! the fluid elements, the normal displacement and the pressure over the
//! boundary elements that both the flow solution and the displacement
//! cover. The scaling goes to the Simulation section as `Artificial
//! Compressibility Scaling`, which FlowSolve multiplies its material
//! compressibility by, with the `res:` scalars.
//!
//! Refused: a flow variable of one component (`PressureMode`, the film and
//! Reynolds solvers) and partitioned runs (the Fortran's sums are local).

use elmer_core::{BasisEval, ElemId, ElementBasis, Params, Value, NO_DOF};
use elmer_fe::{CoordinateKind, CoordinateSystem, LagrangeBasis};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, Variable};

const CALLER: &str = "CompressibilityScale";

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register("ArtificialCompressibility", CALLER, |_| Ok(Box::new(CompressibilityScale::default())));
}

/// The `SAVE`d locals.
struct CompressibilityScale {
    timestep_visited: usize,
    prev_timestep: Option<i32>,
    init_volume: f64,
    minimum_side_volume: f64,
}

impl Default for CompressibilityScale {
    fn default() -> Self {
        Self { timestep_visited: 0, prev_timestep: None, init_volume: 0.0, minimum_side_volume: 1.0e10 }
    }
}

/// The integrals over the fluid and over the shared boundary.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Sums {
    total_volume: f64,
    total_volume_compress: f64,
    side_volume: f64,
    side_pressure: f64,
    side_area: f64,
}

/// `CompressSuggest`, `CompressScale` and `dVolume` (:236-242).
fn suggest(s: &Sums, init_volume: f64, transition_volume: f64, relax: f64) -> (f64, f64, f64) {
    let d_volume = if s.side_volume / s.total_volume > transition_volume {
        s.total_volume - init_volume
    } else {
        s.side_volume
    };
    let suggest = (d_volume / s.total_volume) / (s.side_pressure * s.side_area);
    (suggest, suggest * s.total_volume / (s.total_volume_compress * relax), d_volume)
}

/// The 0-based slots of `nodes` in `var`, `None` when one has none.
fn slots(var: &Variable, nodes: &[u32]) -> Option<Vec<usize>> {
    nodes
        .iter()
        .map(|&k| match &var.perm {
            Some(p) => p.get(k as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
            None => Some(k as usize),
        })
        .collect()
}

fn fatal(m: impl std::fmt::Display) -> SolverError {
    SolverError::fatal(CALLER, m.to_string())
}

impl CompressibilityScale {
    fn integrate(&self, ctx: &SolverCtx<'_>, fvar: &Variable, dvar: &Variable) -> Result<Sums, SolverError> {
        let csys = ctx.simulation_params().string("coordinate system");
        let cs = CoordinateSystem::from_keyword(csys, ctx.mesh.dim())
            .ok_or_else(|| SolverError::fatal("SetCoordinateSystem", "Unknown Coordinate System"))?;
        let metric = |xyz: &[[f64; 3]], b: &[f64]| {
            if cs.kind == CoordinateKind::Cartesian {
                return 1.0;
            }
            let c: [f64; 3] = std::array::from_fn(|i| xyz.iter().zip(b).map(|(x, b)| x[i] * b).sum());
            cs.sqrt_metric(c[0], c[1], c[2])
        };
        let weighted = ctx.params().logical("weight by displacement") == Some(true);
        let basis = LagrangeBasis::new(cs.dim);
        let mut ev = BasisEval::default();
        let mut sums = Sums::default();
        let coords = |nodes: &[u32]| -> Vec<[f64; 3]> { nodes.iter().map(|&k| ctx.mesh.coord(k)).collect() };

        let nb = ctx.mesh.n_bulk();
        let mut material = None;
        for e in (0..nb).map(|t| ElemId(t as u32)) {
            let el = ctx.mesh.element(e);
            if slots(fvar, el.nodes).is_none() {
                continue;
            }
            // ElemPres0 below reads the material this loop leaves behind.
            material = ctx.body_params(e).and_then(|b| b.material);
            let Some(mat) = material else {
                return Err(fatal(format!("element {} has no material", e.0)));
            };
            let Some(comp) = ctx.real_at_nodes(mat, "artificial compressibility", e)? else { continue };
            let xyz = coords(el.nodes);
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(fatal)?;
            for t in 0..rule.len() {
                basis.eval(el.etype, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut ev).map_err(fatal)?;
                let b = &ev.basis[..xyz.len()];
                let s = rule.s[t] * ev.det_j * metric(&xyz, b);
                let c: f64 = b.iter().zip(&comp).map(|(b, c)| b * c).sum();
                sums.total_volume += s;
                sums.total_volume_compress += s * c;
            }
        }

        for e in (nb..nb + ctx.mesh.n_boundary()).map(|t| ElemId(t as u32)) {
            let el = ctx.mesh.element(e);
            if el.etype.0 == 101 {
                continue;
            }
            let (Some(ds), Some(fs)) = (slots(dvar, el.nodes), slots(fvar, el.nodes)) else { continue };
            if ctx.sim.model.bc_of_tag(el.tag).is_none() {
                continue;
            }
            let xyz = coords(el.nodes);
            let pressure: Vec<f64> = fs.iter().map(|&k| fvar.values[fvar.dofs * k + fvar.dofs - 1]).collect();
            let pres0 = match material {
                Some(m) => ctx.real_at_nodes(m, "equilibrium pressure", e)?,
                None => None,
            };
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(fatal)?;
            for t in 0..rule.len() {
                let uvw = [rule.u[t], rule.v[t], rule.w[t]];
                basis.eval(el.etype, &xyz, uvw, &mut ev).map_err(fatal)?;
                let b = &ev.basis[..xyz.len()];
                let mut s = ev.det_j * rule.s[t] * metric(&xyz, b);
                let normal = elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [uvw[0], uvw[1]])?;
                let mut dn = 0.0;
                for (i, ni) in normal.iter().enumerate().take(cs.dim.min(dvar.dofs)) {
                    dn += b.iter().zip(&ds).map(|(b, &k)| b * dvar.values[dvar.dofs * k + i]).sum::<f64>() * ni;
                }
                let p0: f64 = pres0.as_ref().map_or(0.0, |p| b.iter().zip(p).map(|(b, p)| b * p).sum());
                let p: f64 = b.iter().zip(&pressure).map(|(b, p)| b * p).sum();
                if weighted {
                    s *= dn.abs();
                }
                sums.side_volume += s * dn.abs();
                sums.side_pressure += s * (p - p0).abs();
                sums.side_area += s;
            }
        }
        Ok(sums)
    }
}

impl Solver for CompressibilityScale {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Scaling compressibility for optimal FSI convergence", 5);
        if ctx.comm.size() > 1 {
            return Err(SolverError::Unsupported(format!("{CALLER}: partitioned runs")));
        }
        // GetTimestep().
        let timestep = ctx.sim.vars.scalar("timestep").map_or(0, |t| t.round() as i32);
        if self.prev_timestep != Some(timestep) {
            self.timestep_visited = 0;
            self.prev_timestep = Some(timestep);
        }
        let params = ctx.params().clone();

        // The variable of the first `Navier-Stokes` equation, else `Flow
        // Variable Name`.
        let flow = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.params.string("equation").is_some_and(|q| elmer_core::normalize_key(q) == "navier-stokes"))
            .and_then(|s| s.variable)
            .map(|id| ctx.sim.vars.by_id(id).clone());
        let flow = match flow {
            Some(v) => Some(v),
            None => params.string("flow variable name").and_then(|n| ctx.sim.vars.get(n)).cloned(),
        };
        let fvar = flow.ok_or_else(|| fatal("Please give valid \"Flow Variable Name\"!"))?;
        if fvar.dofs == 1 {
            return Err(SolverError::Unsupported(format!("{CALLER}: a fluid solver for just the pressure (PressureMode)")));
        }
        let name = params.string("displacement variable name").unwrap_or("displacement");
        let dvar = ctx
            .sim
            .vars
            .get(name)
            .cloned()
            .ok_or_else(|| fatal("Please give valid \"Displacement Variable Name\"!"))?;

        let sums = self.integrate(ctx, &fvar, &dvar)?;

        // The initial volume from the first volume.
        if sums.side_volume.abs() < self.minimum_side_volume {
            self.minimum_side_volume = sums.side_volume.abs();
            self.init_volume = sums.total_volume - sums.side_volume;
        }
        let scaling = "Artificial Compressibility Scaling";
        let sim = ctx.simulation_params().clone();
        let scale_old = ctx.creal(&sim, "artificial compressibility scaling")?.unwrap_or(1.0);
        let relax = ctx.creal(&params, "nonlinear system relaxation factor")?.unwrap_or(1.0);
        let transition = ctx.creal(&params, "artificial compressibility critical volume")?.unwrap_or(0.01);
        let (compress_suggest, scale, d_volume) = suggest(&sums, self.init_volume, transition, relax);

        let own = ctx.solver_id();
        if let Some(id) = ctx.sim.slots.iter().find(|s| s.id == own).and_then(|s| s.variable) {
            ctx.sim.vars.by_id_mut(id).conv.norm = if self.timestep_visited == 0 { scale * 2.0 } else { scale };
        }
        self.timestep_visited += 1;

        let volume_change = d_volume / self.init_volume;
        let mean_pressure = sums.side_pressure / sums.side_area;
        let model = &mut ctx.sim.model.simulation;
        if params.logical("artificial compressibility scale") != Some(false) {
            model.insert(scaling, Value::real(scale));
        }
        elmer_solver::results::add_result(model, "res: Relative Volume Change", volume_change);
        elmer_solver::results::add_result(model, "res: Mean Pressure on Surface", mean_pressure);
        elmer_solver::results::add_result(model, "res: Suggested Compressibility", compress_suggest);
        for (what, x) in [
            ("Relative Volume Change", volume_change),
            ("Mean Pressure on Surface", mean_pressure),
            ("Suggested Compressibility", compress_suggest),
            ("Compressibility Scaling Factor", scale / scale_old),
        ] {
            ctx.info(CALLER, &format!("{what:<24.24}{:>15}", format!("{x:.4e}")), 5);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scaling_matches_the_structure_yield() {
        // A volume 2 of compressibility 0.5 under a force 4 on an area 1
        // whose wall moved by 0.01: compressed by c * p * V = 0.01.
        let s = Sums {
            total_volume: 2.0,
            total_volume_compress: 1.0,
            side_volume: 0.01,
            side_pressure: 4.0,
            side_area: 1.0,
        };
        let (c, k, dv) = suggest(&s, 1.9, 0.01, 1.0);
        assert_eq!(dv, 0.01);
        assert!((c - 0.01 / 2.0 / 4.0).abs() < 1e-18);
        assert!((k * s.total_volume_compress - c * s.total_volume).abs() < 1e-18);
        // Past the critical volume the change of the whole volume counts.
        let (_, _, dv) = suggest(&s, 1.9, 0.001, 1.0);
        assert!((dv - 0.1).abs() < 1e-15);
    }
}
