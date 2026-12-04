// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! `LevelSetIntegrate` (LevelSetIntegrate.F90): the area (volume) inside
//! the zero level, the length (area) of the interface and the centre of the
//! inside, integrated with the smoothed Heaviside and delta functions of
//! bandwidth `Levelset Bandwidth` (`HeavisideIntegrate`), added as `res:`
//! results; with `Conserve Volume` the level set is shifted to restore the
//! initial volume. Its own scalar variable (`LevelSetIntegrate_init`'s
//! `LevelsetIntegVar`) gets the norm of the centre.

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, ParamMap, Params, Quadrature};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_solver::fortran_fmt::es;
use elmer_solver::results::add_result;
use elmer_solver::{Solver, SolverCtx, SolverError};

use super::{cartesian_dim, dot, element_geometry, slot_of, AEPS};

const CALLER: &str = "LevelSetIntegrate";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LevelSetIntegrate::default()))
}

/// The `SAVE`d state.
#[derive(Default)]
pub struct LevelSetIntegrate {
    visited: bool,
    init_volume: f64,
}

/// The running sums of `HeavisideIntegrate`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Integrals {
    pub volume: f64,
    pub area: f64,
    pub moment: [f64; 3],
}

/// `HeavisideIntegrate( Surf, Element, n, Nodes, Alpha, Volume, Area,
/// Moment )` in Cartesian coordinates: adds the element's contributions.
#[allow(clippy::too_many_arguments)]
pub fn heaviside_integrate(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    dim: usize,
    surf: &[f64],
    alpha: f64,
    sums: &mut Integrals,
) -> Result<(), String> {
    let n = xyz.len();
    let nx: Vec<f64> = xyz.iter().map(|c| c[0]).collect();
    let ny: Vec<f64> = xyz.iter().map(|c| c[1]).collect();
    let nz: Vec<f64> = xyz.iter().map(|c| c[2]).collect();
    let mut grad = [0.0f64; 3];
    let mut ev = BasisEval::default();
    for qp in quad.gauss_points(etype, None) {
        basis.eval(etype, xyz, qp.uvw, &mut ev)?;
        let b = &ev.basis[..n];
        let db = &ev.dbasis_dx[..n];
        let s = ev.det_j * qp.weight;
        let x = dot(&nx, b);
        let y = dot(&ny, b);
        let z = if dim == 3 { dot(&nz, b) } else { 0.0 };
        let val = dot(b, surf);
        let heavi = if val < -alpha {
            0.0
        } else if val > alpha {
            1.0
        } else {
            let heavi = (1.0 + ((val / alpha) * (std::f64::consts::PI / 2.0)).sin()) / 2.0;
            let delta = (1.0 + ((val / alpha) * std::f64::consts::PI).cos()) / (2.0 * alpha);
            for (i, g) in grad.iter_mut().enumerate().take(dim) {
                let mut t = 0.0;
                for k in 0..n {
                    t += db[k][i] * surf[k];
                }
                *g = t;
            }
            let grad_abs = dot(&grad[..dim], &grad[..dim]).sqrt();
            sums.area += s * delta * grad_abs;
            heavi
        };
        sums.volume += s * heavi;
        sums.moment[0] += s * heavi * x;
        sums.moment[1] += s * heavi * y;
        if dim == 3 {
            sums.moment[2] += s * heavi * z;
        }
    }
    Ok(())
}

impl Solver for LevelSetIntegrate {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        let name = p
            .string("level set variable")
            .map(elmer_core::normalize_key)
            .unwrap_or_else(|| "surface".into());
        let Some(v) = ctx.sim.vars.get(&name) else {
            // The Fortran warns and goes on with an unassociated pointer.
            ctx.warn(CALLER, "Surface variable does not exist");
            return Ok(());
        };
        let surface = v.values.clone();
        let surf_perm: Option<Vec<u32>> = v.perm.as_deref().map(<[u32]>::to_vec);
        let dim = cartesian_dim(ctx, CALLER)?;
        if ctx.comm.size() > 1 {
            return Err(SolverError::Unsupported(format!("{CALLER}: partitioned runs (ParallelReduction of the sums)")));
        }

        let alpha = match ctx.creal(ctx.simulation_params(), "levelset bandwidth")? {
            Some(a) => a,
            None => ctx.creal(&p, "levelset bandwidth")?.unwrap_or(0.0),
        };
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Integrating over levelset function", 4);
        ctx.info(CALLER, "-------------------------------------", 4);

        let basis = LagrangeBasis::new(dim);
        let quad = ElmerQuadrature;
        let mut sums = Integrals::default();
        for t in 0..ctx.mesh.n_bulk() {
            let e = ElemId(t as u32);
            let (etype, nodes, xyz) = element_geometry(ctx, e);
            let slots: Option<Vec<usize>> = nodes.iter().map(|&n| slot_of(surf_perm.as_deref(), n)).collect();
            let Some(slots) = slots else { continue };
            ctx.set_current_element(e);
            let surf: Vec<f64> = slots.iter().map(|&s| surface[s]).collect();
            heaviside_integrate(&basis, &quad, etype, &xyz, dim, &surf, alpha, &mut sums)
                .map_err(|m| SolverError::fatal("ElementInfo", m))?;
        }
        let Integrals { volume, area, mut moment } = sums;
        if volume > 0.0 {
            for m in moment.iter_mut() {
                *m /= volume;
            }
        }

        let msg = |label: &str, x: f64| format!("{label}{}", es(x, 12, 3));
        let sim = &mut ctx.sim.model.simulation;
        let mut infos = Vec::new();
        if dim == 3 {
            infos.push(msg("Center 3", moment[2]));
            infos.push(msg("Inside Volume", volume));
            infos.push(msg("Interface Area", area));
            add_result(sim, "res: LevelSet Center 3", moment[2]);
            add_result(sim, "res: LevelSet Volume", volume);
            add_result(sim, "res: LevelSet Area", area);
        } else {
            infos.push(msg("Inside Area", volume));
            infos.push(msg("Interface length", area));
            add_result(sim, "res: LevelSet Area", volume);
            add_result(sim, "res: LevelSet Length", area);
        }
        infos.push(msg("Center 2", moment[1]));
        infos.push(msg("Center 1", moment[0]));
        add_result(sim, "res: LevelSet Center 2", moment[1]);
        add_result(sim, "res: LevelSet Center 1", moment[0]);
        for m in &infos {
            ctx.info(CALLER, m, 4);
        }

        if p.logical("conserve volume") == Some(true) {
            if !self.visited {
                self.init_volume = ctx.creal(&p, "initial volume")?.unwrap_or(volume);
            }
            let relax = ctx.creal(&p, "conserve volume relaxation")?.unwrap_or(1.0);
            let ds = if area <= 0.0 { 0.0 } else { relax * (self.init_volume - volume) / area };
            if ds.abs() > AEPS {
                let v = ctx.sim.vars.get_mut(&name).ok_or_else(|| SolverError::NoVariable(name.clone()))?;
                for x in v.values.iter_mut() {
                    *x += ds;
                }
                v.values_changed = true;
            }
            ctx.info(CALLER, &msg("Levelset correction", ds), 4);
            add_result(&mut ctx.sim.model.simulation, "res: Levelset Correction", ds);
        }
        self.visited = true;

        let own = ctx.variable_name().map(str::to_string);
        if let Some(v) = own.and_then(|n| ctx.sim.vars.get_mut(&n)) {
            if v.values.len() == 1 {
                let norm = dot(&moment, &moment).sqrt();
                v.conv.norm = norm;
                v.values[0] = norm;
                v.values_changed = true;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Far from the interface the Heaviside is a step: a unit square fully
    /// inside has volume 1 and centre (1/2, 1/2), one outside adds nothing.
    #[test]
    fn inside_and_outside() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let basis = LagrangeBasis::new(2);
        let mut sums = Integrals::default();
        heaviside_integrate(&basis, &ElmerQuadrature, ElementType(404), &xyz, 2, &[1.0; 4], 0.1, &mut sums).unwrap();
        heaviside_integrate(&basis, &ElmerQuadrature, ElementType(404), &xyz, 2, &[-1.0; 4], 0.1, &mut sums).unwrap();
        assert!((sums.volume - 1.0).abs() < 1e-15);
        assert!((sums.moment[0] - 0.5).abs() < 1e-15 && (sums.moment[1] - 0.5).abs() < 1e-15);
        assert_eq!(sums.area, 0.0);
    }

    /// On the interface `phi = x - 1/2` with the band `1/2` every Gauss
    /// point (`x = 1/2 +- 1/(2 sqrt 3)`) is inside the band: the length is
    /// the delta function there, `1 + cos(pi / sqrt 3)`.
    #[test]
    fn interface_length() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let basis = LagrangeBasis::new(2);
        let mut sums = Integrals::default();
        heaviside_integrate(&basis, &ElmerQuadrature, ElementType(404), &xyz, 2, &[-0.5, 0.5, 0.5, -0.5], 0.5, &mut sums)
            .unwrap();
        assert!((sums.volume - 0.5).abs() < 1e-14);
        assert!((sums.area - (1.0 + (std::f64::consts::PI / 3f64.sqrt()).cos())).abs() < 1e-14);
    }
}
