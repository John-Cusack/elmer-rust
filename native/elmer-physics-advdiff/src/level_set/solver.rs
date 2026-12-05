// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! `LevelSetSolver` (LevelSetSolver.F90): the level-set function advected
//! by `Levelset Velocity i` (Material) with the normal speed `Levelset
//! Flux` (Body Force),
//!
//! `dphi/dt + (v + FL grad(phi)/|grad(phi)|) . grad(phi) = 0`,
//!
//! stabilized with the SUPG parameter `Tau` of the time step, `hK` and the
//! velocity, and integrated in time by `Default1stOrderTime`. Afterwards
//! `res: LevelSet Max Change` is the largest change over the time step.
//! `Stabilize = False` (the residual-free bubbles with `Condensate`) is
//! refused.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, ParamMap, Params, Quadrature};
use elmer_fe::{stab_param, ElmerQuadrature, LagrangeBasis};
use elmer_solver::fortran_fmt::es;
use elmer_solver::results::add_result;
use elmer_solver::{Solver, SolverCtx, SolverError};

use super::{cartesian_dim, dot, element_geometry, values_at, AEPS};

const CALLER: &str = "LevelSetSolver";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LevelSetSolver))
}

pub struct LevelSetSolver;

/// What `LocalMatrix` integrates over one element: the level-set values,
/// the flux and the velocity components at its nodes.
pub struct LevelSetNodal<'a> {
    pub surf: &'a [f64],
    pub flux: &'a [f64],
    /// `NodalVelo(i, 1:n)`; the third is read only when `dim > 2`.
    pub velo: [&'a [f64]; 3],
}

/// `LocalMatrix( MassMatrix, StiffMatrix, ForceVector, Surf, Flux,
/// NodalVelo, Stabilize=.TRUE., Element, n, Nodes )`: the stabilized mass
/// and stiffness of one element at the default Gauss points, in `local`
/// (`mass` set). `hk` is `Element % hK`, `dt` the time step of `Tau`.
#[allow(clippy::too_many_arguments)]
pub fn level_set_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    dim: usize,
    nodal: &LevelSetNodal<'_>,
    hk: f64,
    dt: f64,
    local: &mut LocalSystem,
) -> Result<(), String> {
    let n = xyz.len();
    *local = LocalSystem::zeros(n);
    let mut mass = vec![0.0; n * n];
    let mut grad = [0.0f64; 3];
    let mut su = vec![0.0; n];
    let mut sw = vec![0.0; n];
    let mut ev = BasisEval::default();
    for qp in quad.gauss_points(etype, None) {
        basis.eval(etype, xyz, qp.uvw, &mut ev)?;
        let b = &ev.basis[..n];
        let db = &ev.dbasis_dx[..n];
        let s = ev.det_j * qp.weight;

        let fl = dot(nodal.flux, b);
        for (i, g) in grad.iter_mut().enumerate().take(dim) {
            let mut x = 0.0;
            for k in 0..n {
                x += db[k][i] * nodal.surf[k];
            }
            *g = x;
        }
        let mut g2 = 0.0;
        for g in &grad[..dim] {
            g2 += g * g;
        }
        let grad_abs = g2.sqrt();
        if grad_abs > 10.0 * AEPS {
            for g in grad.iter_mut() {
                *g /= grad_abs;
            }
        }

        // Velocity from previous iteration at the integration point.
        let mut velo = [0.0f64; 3];
        velo[0] = dot(nodal.velo[0], b);
        velo[1] = dot(nodal.velo[1], b);
        if dim > 2 {
            velo[2] = dot(nodal.velo[2], b);
        }

        // Stabilization parameter Tau.
        let mut v2 = 0.0;
        for v in &velo[..dim] {
            v2 += v * v;
        }
        let vnorm = v2.sqrt() + fl;
        let pe = 1.0;
        let tau = if vnorm != 0.0 {
            let t = hk * pe / (2.0 * vnorm);
            let r = 2.0 / dt;
            1.0 / (r * r + 1.0 / (t * t)).sqrt()
        } else {
            dt / 2.0
        };

        // Residual and stabilization vectors.
        for p in 0..n {
            su[p] = 0.0;
            for i in 0..dim {
                su[p] += db[p][i] * (velo[i] + fl * grad[i]);
            }
            sw[p] = 0.0;
            for i in 0..dim {
                sw[p] += db[p][i] * (velo[i] + fl * grad[i]);
            }
        }

        for p in 0..n {
            for q in 0..n {
                let mut m = b[q] * b[p];
                let mut a = 0.0;
                // The diffusion term.
                for i in 0..dim {
                    a += fl * grad[i] * db[q][i] * b[p];
                }
                // The convection term.
                for i in 0..dim {
                    a += velo[i] * db[q][i] * b[p];
                }
                // The stabilization.
                a += tau * su[q] * sw[p];
                m += tau * b[q] * sw[p];
                local.stiff[p * n + q] += s * a;
                mass[p * n + q] += s * m;
            }
        }

        // The right-hand side (no source).
        let force = 0.0;
        for p in 0..n {
            let load = b[p] + tau * sw[p];
            local.force[p] += s * force * load;
        }
    }
    local.mass = Some(mass);
    Ok(())
}

impl Solver for LevelSetSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Solving for the levelset function", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let dim = cartesian_dim(ctx, CALLER)?;
        match ctx.primary() {
            Some(v) if !v.values.is_empty() => {}
            _ => return Ok(()),
        }
        let p = ctx.params().clone();
        if p.logical("stabilize") != Some(true) {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: Stabilize = False (the residual-free bubbles and Condensate are not ported)"
            )));
        }
        let nonlinear_iter = p.integer("nonlinear system max iterations").unwrap_or(1);
        let long_edge = ctx.simulation_params().logical("stabilization use longest element edge") == Some(true);
        let basis = LagrangeBasis::new(dim);
        let quad = ElmerQuadrature;
        let elems: Vec<_> = ctx.active_elements().collect();

        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Updating the levelset function", 4);
        ctx.info(CALLER, "-------------------------------------", 4);

        let mut local = LocalSystem::zeros(0);
        for iter in 1..=nonlinear_iter {
            ctx.default_initialize()?;
            for &e in &elems {
                let (etype, nodes, xyz) = element_geometry(ctx, e);
                let n = nodes.len();
                ctx.set_current_element(e);
                let surf = {
                    let v = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
                    values_at(v.values, v.perm, &nodes, CALLER, v.name)?
                };
                let (velo, flux) = {
                    let bp = ctx
                        .body_params(e)
                        .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0 + 1)))?;
                    let mat = bp
                        .material
                        .ok_or_else(|| SolverError::fatal(CALLER, format!("body {} has no material", bp.body_id)))?;
                    let get = |k: &str| -> Result<Vec<f64>, SolverError> {
                        Ok(ctx.real_at_nodes(mat, k, e)?.unwrap_or_else(|| vec![0.0; n]))
                    };
                    let v1 = get("levelset velocity 1")?;
                    let v2 = get("levelset velocity 2")?;
                    let v3 = if dim == 3 { get("levelset velocity 3")? } else { vec![0.0; n] };
                    let flux = match bp.body_force {
                        Some(bf) => ctx.real_at_nodes(bf, "levelset flux", e)?.unwrap_or_else(|| vec![0.0; n]),
                        None => vec![0.0; n],
                    };
                    ([v1, v2, v3], flux)
                };
                let (_, hk) = match ctx.sim.stab_source(e) { Some(s) => stab_param(s.etype, &s.xyz, s.cdim, long_edge), None => stab_param(etype, &xyz, ctx.mesh.dim(), long_edge) }.map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let nodal = LevelSetNodal { surf: &surf, flux: &flux, velo: [&velo[0], &velo[1], &velo[2]] };
                level_set_local(&basis, &quad, etype, &xyz, dim, &nodal, hk, dt, &mut local)
                    .map_err(|m| SolverError::fatal("ElementInfo", m))?;
                if transient {
                    ctx.default_first_order_time(&mut local, e, dt)?;
                }
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            // DefaultFinishAssembly.
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.info(CALLER, "Assembly done", 4);

            let norm = ctx.default_solve()?;
            let change = ctx.convergence().map_or(0.0, |c| c.nonlin_change);
            if nonlinear_iter > 1 {
                ctx.info(CALLER, &format!("Iteration   : {iter}"), 4);
            }
            ctx.info(CALLER, &format!("Result Norm   : {norm:e}"), 4);
            ctx.info(CALLER, &format!("Relative Change : {change:e}"), 4);
            if ctx.default_converged() {
                break;
            }
        }

        // DsMax = MAXVAL( ABS(Surface - PrevSurface) )
        let dsmax = {
            let v = ctx
                .variable_name()
                .and_then(|name| ctx.sim.vars.get(name))
                .ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
            let prev = v.prev_values.first().ok_or_else(|| {
                SolverError::fatal(CALLER, "the level-set variable has no previous values (PrevValues(:,1))")
            })?;
            let mut m = f64::MIN;
            for (x, y) in v.values.iter().zip(prev) {
                let d = (x - y).abs();
                if d > m {
                    m = d;
                }
            }
            m
        };
        ctx.info(CALLER, &format!("Maximum Levelset Change{}", es(dsmax, 12, 3)), 4);
        add_result(&mut ctx.sim.model.simulation, "res: LevelSet Max Change", dsmax);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit square element moving with `v = (1, 0)` and no flux: the
    /// Galerkin convection matrix plus the SUPG terms has zero row sums
    /// (the constant is in its null space) and the mass row sums are the
    /// consistent masses plus `Tau` times the zero-sum `SW`.
    #[test]
    fn constant_is_in_the_null_space() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let surf = [-0.5, 0.5, 0.5, -0.5];
        let ones = [1.0; 4];
        let zeros = [0.0; 4];
        let nodal = LevelSetNodal { surf: &surf, flux: &zeros, velo: [&ones, &zeros, &zeros] };
        let mut local = LocalSystem::zeros(0);
        let basis = LagrangeBasis::new(2);
        level_set_local(&basis, &ElmerQuadrature, ElementType(404), &xyz, 2, &nodal, 1.0, 0.1, &mut local).unwrap();
        let mass = local.mass.as_ref().unwrap();
        let mut total = 0.0;
        for p in 0..4 {
            let k: f64 = (0..4).map(|q| local.stiff[p * 4 + q]).sum();
            assert!(k.abs() < 1e-14, "row {p}: {k}");
            total += (0..4).map(|q| mass[p * 4 + q]).sum::<f64>();
            assert_eq!(local.force[p], 0.0);
        }
        assert!((total - 1.0).abs() < 1e-14);
        // The convection is skew: the upwind and downwind neighbours differ.
        assert!(local.stiff[1] != local.stiff[4]);
    }

    /// Without velocity and flux `Tau = dt/2` and the mass matrix is the
    /// consistent one.
    #[test]
    fn at_rest_only_the_mass_remains() {
        let xyz = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let surf = [1.0, 2.0, 3.0];
        let zeros = [0.0; 3];
        let nodal = LevelSetNodal { surf: &surf, flux: &zeros, velo: [&zeros, &zeros, &zeros] };
        let mut local = LocalSystem::zeros(0);
        let basis = LagrangeBasis::new(2);
        level_set_local(&basis, &ElmerQuadrature, ElementType(303), &xyz, 2, &nodal, 1.0, 0.1, &mut local).unwrap();
        assert!(local.stiff.iter().all(|&k| k == 0.0));
        let mass = local.mass.unwrap();
        // Area 1: 1/6 on the diagonal, 1/12 off it.
        for p in 0..3 {
            for q in 0..3 {
                let m = if p == q { 1.0 / 6.0 } else { 1.0 / 12.0 };
                assert!((mass[p * 3 + q] - m).abs() < 1e-15);
            }
        }
    }
}
