// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! `LevelSetCurvature` (LevelSetCurvature.F90): the curvature
//! `kappa = -div( grad(phi) / |grad(phi)| )` of the level-set function as
//! its L2 projection (`Curvature Diffusion` adds a Laplacian), with the
//! boundary term `n . grad(phi)/|grad(phi)|` on the boundaries with
//! `Levelset Curvature BC`, the gradient taken in the parent element. The
//! result is scaled by `Curvature Coefficient` and, given a `Levelset
//! Bandwidth`, by the smoothed delta function of the level set.

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, LocalSystem, ParamMap, Params, Quadrature, NO_DOF};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_solver::{boundary_normal, Solver, SolverCtx, SolverError};

use super::{cartesian_dim, dot, element_geometry, level_set_variable, values_at, AEPS};

const CALLER: &str = "LevelSetCurvature";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LevelSetCurvature))
}

pub struct LevelSetCurvature;

/// `LocalMatrix( StiffMatrix, ForceVector, Surf, Element, n, Nodes )`: the
/// mass matrix plus `diff` times the Laplacian, and the load `-grad(N_p) .
/// grad(phi)/|grad(phi)|`.
#[allow(clippy::too_many_arguments)]
pub fn curvature_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    dim: usize,
    surf: &[f64],
    diff: f64,
    local: &mut LocalSystem,
) -> Result<(), String> {
    let n = xyz.len();
    *local = LocalSystem::zeros(n);
    let mut grad = [0.0f64; 3];
    let mut ev = BasisEval::default();
    for qp in quad.gauss_points(etype, None) {
        basis.eval(etype, xyz, qp.uvw, &mut ev)?;
        let b = &ev.basis[..n];
        let db = &ev.dbasis_dx[..n];
        let s = ev.det_j * qp.weight;
        for (i, g) in grad.iter_mut().enumerate().take(dim) {
            let mut x = 0.0;
            for k in 0..n {
                x += db[k][i] * surf[k];
            }
            *g = x;
        }
        // `SUM( Grad * Grad )` over all three components.
        let mut g2 = 0.0;
        for g in &grad {
            g2 += g * g;
        }
        let grad_abs = g2.sqrt();
        if grad_abs > 10.0 * AEPS {
            for g in grad.iter_mut() {
                *g /= grad_abs;
            }
        }
        for p in 0..n {
            for q in 0..n {
                let mut a = b[q] * b[p];
                let mut lap = 0.0;
                for i in 0..dim {
                    lap += db[q][i] * db[p][i];
                }
                a += diff * lap;
                local.stiff[p * n + q] += s * a;
            }
            let mut g = 0.0;
            for i in 0..dim {
                g += db[p][i] * grad[i];
            }
            let bb = -g;
            local.force[p] += s * bb;
        }
    }
    Ok(())
}

/// What `LocalBoundary` needs of the boundary element and its parent.
pub struct CurvatureBoundary<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `Element % NodeIndexes`.
    pub nodes: &'a [u32],
    pub parent_type: ElementType,
    pub parent_xyz: &'a [[f64; 3]],
    pub parent_nodes: &'a [u32],
    /// The level set at the parent's nodes.
    pub surf: &'a [f64],
}

/// `LocalBoundary( BoundaryMatrix, BoundaryVector, Surf, Element, Parent,
/// n, pn, ElementNodes, ParentNodes )`: `diff` times the normal derivative
/// and the load `N_q n . grad(phi)/|grad(phi)|` with the gradient of the
/// parent element at the point. `normal` gives `NormalVector( Element,
/// ElementNodes, u, v, .TRUE. )` at a reference point.
#[allow(clippy::too_many_arguments)]
pub fn curvature_boundary_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    el: &CurvatureBoundary<'_>,
    dim: usize,
    diff: f64,
    normal: &mut dyn FnMut([f64; 2]) -> Result<[f64; 3], String>,
    local: &mut LocalSystem,
) -> Result<(), String> {
    let n = el.xyz.len();
    let pn = el.parent_xyz.len();
    *local = LocalSystem::zeros(n);
    let mut grad = [0.0f64; 3];
    let pdef = elmer_fe::element_type(el.parent_type.0).map_err(|e| e.to_string())?;
    // The parent's reference coordinates of the boundary element's nodes.
    let mut x = vec![0.0; n];
    let mut y = vec![0.0; n];
    let mut z = vec![0.0; n];
    for i in 0..n {
        let j = el.parent_nodes.iter().position(|&p| p == el.nodes[i]).ok_or_else(|| {
            format!("boundary node {} is not a node of its parent", el.nodes[i] + 1)
        })?;
        x[i] = pdef.node_u[j];
        y[i] = pdef.node_v[j];
        z[i] = pdef.node_w[j];
    }
    let mut ev = BasisEval::default();
    let mut pev = BasisEval::default();
    for qp in quad.gauss_points(el.etype, None) {
        basis.eval(el.etype, el.xyz, qp.uvw, &mut ev)?;
        let b = &ev.basis[..n];
        let db = &ev.dbasis_dx[..n];
        let s = qp.weight * ev.det_j;
        let nrm = normal([qp.uvw[0], qp.uvw[1]])?;

        let u = dot(b, &x);
        let v = dot(b, &y);
        let w = dot(b, &z);
        basis.eval(el.parent_type, el.parent_xyz, [u, v, w], &mut pev)?;
        let pdb = &pev.dbasis_dx[..pn];
        for (j, g) in grad.iter_mut().enumerate().take(dim) {
            let mut t = 0.0;
            for k in 0..pn {
                t += pdb[k][j] * el.surf[k];
            }
            *g = t;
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

        for p in 0..n {
            for q in 0..n {
                let mut nd = 0.0;
                for i in 0..dim {
                    nd += nrm[i] * db[q][i];
                }
                let a = diff * nd * b[p];
                local.stiff[p * n + q] += s * a;
            }
        }
        let mut force = 0.0;
        for i in 0..dim {
            force += nrm[i] * grad[i];
        }
        for q in 0..n {
            local.force[q] += s * b[q] * force;
        }
    }
    Ok(())
}

impl Solver for LevelSetCurvature {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let curv_perm: Vec<u32> = match ctx.primary() {
            Some(v) if !v.values.is_empty() => match v.perm {
                Some(p) => p.to_vec(),
                None => (0..v.values.len() as u32).collect(),
            },
            _ => return Ok(()),
        };
        let dim = cartesian_dim(ctx, CALLER)?;
        let (surf_name, surf_perm) = {
            let (name, v) = level_set_variable(ctx, "levelset variable");
            let v = v.ok_or_else(|| SolverError::fatal(CALLER, format!("no level-set variable {name}")))?;
            let perm: Option<Vec<u32>> = v.perm.as_deref().map(<[u32]>::to_vec);
            (name, perm)
        };
        let p = ctx.params().clone();
        let diff = ctx.creal(&p, "curvature diffusion")?.unwrap_or(0.0);
        let basis = LagrangeBasis::new(dim);
        let quad = ElmerQuadrature;

        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Solving Level set curvature", 4);
        ctx.info(CALLER, "-------------------------------------", 4);

        let surf_at = |ctx: &SolverCtx<'_>, nodes: &[u32]| -> Result<Vec<f64>, SolverError> {
            let v = ctx.sim.vars.get(&surf_name).ok_or_else(|| SolverError::fatal(CALLER, "no level-set variable"))?;
            values_at(&v.values, surf_perm.as_deref(), nodes, CALLER, &surf_name)
        };

        ctx.default_initialize()?;
        let mut local = LocalSystem::zeros(0);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for &e in &elems {
            let (etype, nodes, xyz) = element_geometry(ctx, e);
            ctx.set_current_element(e);
            let surf = surf_at(ctx, &nodes)?;
            curvature_local(&basis, &quad, etype, &xyz, dim, &surf, diff, &mut local)
                .map_err(|m| SolverError::fatal("ElementInfo", m))?;
            ctx.default_update(&local, e)?;
        }
        ctx.default_finish_bulk_assembly()?;

        let has_slot = |n: u32| curv_perm.get(n as usize).is_some_and(|&s| s != NO_DOF);
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        for e in bnd {
            let (etype, nodes, xyz) = element_geometry(ctx, e);
            ctx.set_current_element(e);
            if !nodes.iter().all(|&n| has_slot(n)) {
                continue;
            }
            let bc = ctx.bc_params(e).ok_or_else(|| SolverError::fatal(CALLER, "boundary element without a BC"))?;
            if bc.logical("levelset curvature bc") != Some(true) {
                continue;
            }
            let [left, right] = ctx.mesh.element(e).parents;
            let usable = |p: Option<ElemId>| p.filter(|&p| ctx.mesh.element(p).nodes.iter().all(|&n| has_slot(n)));
            let Some(parent) = usable(left).or_else(|| usable(right)) else {
                ctx.warn(CALLER, "No curvature solution available for specified boundary");
                continue;
            };
            let (parent_type, parent_nodes, parent_xyz) = element_geometry(ctx, parent);
            let surf = surf_at(ctx, &parent_nodes)?;
            let el = CurvatureBoundary {
                etype,
                xyz: &xyz,
                nodes: &nodes,
                parent_type,
                parent_xyz: &parent_xyz,
                parent_nodes: &parent_nodes,
                surf: &surf,
            };
            let (mesh, model) = (ctx.mesh, &ctx.sim.model);
            let mut normal = |uv: [f64; 2]| boundary_normal(mesh, model, e, uv).map_err(|m| m.to_string());
            curvature_boundary_local(&basis, &quad, &el, dim, diff, &mut normal, &mut local)
                .map_err(|m| SolverError::fatal(CALLER, m))?;
            ctx.default_update(&local, e)?;
        }
        // DefaultFinishAssembly.
        ctx.default_finish_boundary_assembly()?;
        ctx.default_solve()?;

        let coeff = ctx.creal(&p, "curvature coefficient")?;
        let alpha = match ctx.creal(ctx.simulation_params(), "levelset bandwidth")? {
            Some(a) => Some(a),
            None => ctx.creal(&p, "levelset bandwidth")?,
        };
        let surface: Vec<f64> = ctx.sim.vars.get(&surf_name).map(|v| v.values.clone()).unwrap_or_default();
        let own = ctx.variable_name().map(str::to_string).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
        let v = ctx.sim.vars.get_mut(&own).ok_or_else(|| SolverError::NoVariable(own.clone()))?;
        v.values_changed = true;
        if let Some(c) = coeff {
            for x in v.values.iter_mut() {
                *x *= c;
            }
        }
        if let Some(alpha) = alpha {
            for (i, &j) in curv_perm.iter().enumerate() {
                let Some(k) = super::slot_of(surf_perm.as_deref(), i as u32) else { continue };
                if j == NO_DOF {
                    continue;
                }
                let val = surface[k];
                let delta = if val < -alpha || val > alpha {
                    0.0
                } else {
                    (1.0 + ((val / alpha) * std::f64::consts::PI).cos()) / (2.0 * alpha)
                };
                v.values[j as usize] *= delta;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A linear level set `phi = x` has a constant unit gradient: the
    /// bulk load sums to zero over the element (`sum grad N = 0`) and on a
    /// boundary with normal `+x` the load is `N_q`.
    #[test]
    fn linear_level_set() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let surf = [0.0, 1.0, 1.0, 0.0];
        let basis = LagrangeBasis::new(2);
        let mut local = LocalSystem::zeros(0);
        curvature_local(&basis, &ElmerQuadrature, ElementType(404), &xyz, 2, &surf, 0.0, &mut local).unwrap();
        let f: f64 = local.force.iter().sum();
        assert!(f.abs() < 1e-15);
        // -int dN/dx: the left nodes get +1/2, the right ones -1/2.
        assert!((local.force[0] - 0.5).abs() < 1e-15 && (local.force[1] + 0.5).abs() < 1e-15);

        let bxyz = [xyz[1], xyz[2]];
        let el = CurvatureBoundary {
            etype: ElementType(202),
            xyz: &bxyz,
            nodes: &[1, 2],
            parent_type: ElementType(404),
            parent_xyz: &xyz,
            parent_nodes: &[0, 1, 2, 3],
            surf: &surf,
        };
        let mut normal = |_uv: [f64; 2]| Ok([1.0, 0.0, 0.0]);
        curvature_boundary_local(&basis, &ElmerQuadrature, &el, 2, 0.0, &mut normal, &mut local).unwrap();
        assert!((local.force[0] - 0.5).abs() < 1e-15 && (local.force[1] - 0.5).abs() < 1e-15);
        assert!(local.stiff.iter().all(|&k| k == 0.0));
    }
}
