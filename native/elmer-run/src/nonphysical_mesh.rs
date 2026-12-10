//! `MeshSolver` of `NonphysicalMeshSolve` (fem/src/modules/
//! NonphysicalMeshSolve.F90): the mesh moved by a linear elasticity
//! problem for the displacement `Variable` (`Mesh Elastic Modulus` /
//! `Youngs Modulus`, default 1, `Mesh Poisson Ratio` / `Poisson Ratio`,
//! default 0.25, plus `Mass Coefficient`), with the boundary terms `Mesh
//! Coefficient i`, `Mesh Force i`, `Mesh Normal Force` and `Mesh Penalty
//! Factor` pulling towards the isosurface `Reference Surface` of a `Target
//! Surface` field. The nodes then move by the solution (`Mesh Relaxation
//! Factor`): from the original coordinates unless `Cumulative
//! Displacement`, by the change of the solution from the second visit on
//! with `Moving Mesh` (default on).
//!
//! Refused: `Target Field`, `Grad Surface`, the nodal penalty (`Nodal
//! Penalty Factor`), p elements and a displacement whose dofs are not the
//! coordinate dimension.

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "NonPhysicalMeshSolve";
const PROCEDURE: (&str, &str) = ("NonphysicalMeshSolve", "MeshSolver");

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |p| {
        check(p)?;
        Ok(Box::new(MeshSolver::default()))
    });
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("NonphysicalMeshSolve MeshSolver: {what}"))
}

fn check(p: &ParamMap) -> Result<(), SolverError> {
    for key in ["target field", "grad surface"] {
        if p.get(key).is_some() {
            return Err(unsupported(key));
        }
    }
    // GetCReal: a constant zero does nothing, a varying factor may not be zero.
    let penalty = match p.get("nodal penalty factor") {
        None => false,
        Some(_) => p.real("nodal penalty factor").is_none_or(|c| c.abs() >= f64::MIN_POSITIVE),
    };
    if p.get("target surface").is_some() && penalty {
        return Err(unsupported("Nodal Penalty Factor (NodalDisplacementPenalty)"));
    }
    if p.string("element").is_some_and(|e| elmer_core::normalize_key(e) != "n:1") || p.logical("bubbles") == Some(true) {
        return Err(unsupported("p elements or bubbles"));
    }
    Ok(())
}

/// The `SAVE`d state.
#[derive(Default)]
struct MeshSolver {
    visited: usize,
    /// `OrigX/Y/Z`: the coordinates of the first visit (not cumulative).
    orig: Option<Vec<[f64; 3]>>,
    /// `PrevMeshUpdate`.
    prev: Vec<f64>,
}

fn coords_of(ctx: &SolverCtx<'_>) -> Vec<[f64; 3]> {
    (0..ctx.mesh.n_nodes() as u32).map(|n| ctx.mesh.coord(n)).collect()
}

/// `Mesh % Nodes % x/y/z` replaced (pointer swap or in-place update).
fn set_coords(old: &[[f64; 3]], new: &[[f64; 3]]) -> Result<(), SolverError> {
    if old == new || elmer_physics_meshtools::motion::set_coords(new) {
        return Ok(());
    }
    Err(SolverError::NotWired(format!("{CALLER}: moving mesh nodes (no mesh motion installed on this thread)")))
}

/// `GetReal(section, key, Found)` at the nodes of `e`.
fn nodal(ctx: &SolverCtx<'_>, section: Option<&ParamMap>, key: &str, e: ElemId) -> Result<Option<Vec<f64>>, SolverError> {
    match section {
        Some(s) => ctx.real_at_nodes(s, key, e),
        None => Ok(None),
    }
}

/// `SUM(v(1:n) * Basis(1:n))`.
fn interp(v: &[f64], b: &[f64]) -> f64 {
    v.iter().zip(b).fold(0.0, |a, (&x, &bi)| a + x * bi)
}

impl MeshSolver {
    /// `LocalMatrix` (NonphysicalMeshSolve.F90:388-480) with `PlaneStress
    /// = .FALSE.` on a nodal element.
    fn local_matrix(ctx: &SolverCtx<'_>, e: ElemId, dim: usize, coeff: f64) -> Result<LocalSystem, SolverError> {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let mat = ctx.body_params(e).and_then(|b| b.material);
        let mut young = nodal(ctx, mat, "mesh elastic modulus", e)?;
        if young.is_none() {
            young = nodal(ctx, mat, "youngs modulus", e)?;
        }
        let young = young.unwrap_or_else(|| vec![1.0; n]);
        let mut poisson = nodal(ctx, mat, "mesh poisson ratio", e)?;
        if poisson.is_none() {
            poisson = nodal(ctx, mat, "poisson ratio", e)?;
        }
        let poisson = poisson.unwrap_or_else(|| vec![0.25; n]);
        let lame1: Vec<f64> = young.iter().zip(&poisson).map(|(&y, &nu)| y * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))).collect();
        let lame2: Vec<f64> = young.iter().zip(&poisson).map(|(&y, &nu)| y / (2.0 * (1.0 + nu))).collect();
        let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let m = dim * n;
        let mut local = LocalSystem::zeros(m);
        let mut ev = BasisEval::default();
        for qp in fe.quadrature.gauss_points(el.etype, None) {
            fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
            let s = ev.det_j * qp.weight;
            let b = &ev.basis[..n];
            let db = &ev.dbasis_dx[..n];
            let (l1, l2) = (interp(&lame1, b), interp(&lame2, b));
            for p in 0..n {
                for q in p..n {
                    let at = |r: usize, c: usize| (dim * p + r) * m + dim * q + c;
                    for i in 0..dim {
                        for j in 0..dim {
                            local.stiff[at(i, j)] += s * l1 * db[q][j] * db[p][i];
                            local.stiff[at(i, i)] += s * l2 * db[q][j] * db[p][j];
                            local.stiff[at(i, j)] += s * l2 * db[q][i] * db[p][j];
                        }
                        local.stiff[at(i, i)] += s * coeff * db[q][i] * db[p][i];
                    }
                }
            }
        }
        // The symmetric block.
        for r in 0..m {
            for c in 0..r {
                local.stiff[r * m + c] = local.stiff[c * m + r];
            }
        }
        Ok(local)
    }
}

/// What `MeshBoundary` reads of the `Target Surface` field.
struct Target<'a> {
    /// `TargetSol % Values`, indexed by node number as the Fortran does
    /// (`TargetSol % Values(Element % NodeIndexes)`, without its `Perm`).
    values: &'a [f64],
}

impl Target<'_> {
    fn at(&self, node: u32) -> Result<f64, SolverError> {
        self.values
            .get(node as usize)
            .copied()
            .ok_or_else(|| SolverError::fatal(CALLER, "Target Surface indexed past its values"))
    }
}

/// The boundary data of one element (`Alpha`, `LOAD`, `Beta`, `Gamma`,
/// `RefSurface`).
struct BoundaryData {
    alpha: [Vec<f64>; 3],
    load: [Vec<f64>; 3],
    beta: Option<Vec<f64>>,
    gamma: Vec<f64>,
    ref_surface: Vec<f64>,
}

/// `MeshBoundary` (NonphysicalMeshSolve.F90:484-640) without a `Target
/// Field` or `Grad Surface`.
fn mesh_boundary(ctx: &SolverCtx<'_>, e: ElemId, d: &BoundaryData, target: Option<&Target<'_>>) -> Result<LocalSystem, SolverError> {
    let el = ctx.mesh.element(e);
    let n = el.nodes.len();
    let edim = elmer_fe::element_type(el.etype.0).map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?.dim;
    let dim = edim + 1;
    let m = dim * n;
    let mut local = LocalSystem::zeros(m);
    let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
    let parent = match target {
        Some(_) => {
            let Some(p) = el.parents[0].or(el.parents[1]) else { return Ok(local) };
            Some(p)
        }
        None => None,
    };
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let mut ev = BasisEval::default();
    let mut pev = BasisEval::default();
    for qp in fe.quadrature.gauss_points(el.etype, None) {
        fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
        let s = ev.det_j * qp.weight;
        let b = &ev.basis[..n];
        let mut load_ip = [0.0; 3];
        let mut alpha = [0.0; 3];
        for i in 0..dim {
            load_ip[i] = interp(&d.load[i], b);
            alpha[i] = interp(&d.alpha[i], b);
        }
        // `LoadAtIP + SUM(NodalBeta * Basis) * Normal`: zero without a
        // `Mesh Normal Force`.
        if let Some(beta) = &d.beta {
            let normal = elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [qp.uvw[0], qp.uvw[1]])?;
            let bn = interp(beta, b);
            for (l, nv) in load_ip.iter_mut().zip(normal) {
                *l += bn * nv;
            }
        }
        let mut gamma = 0.0;
        if let (Some(t), Some(p)) = (target, parent) {
            let ref_surface = interp(&d.ref_surface, b);
            let mut surface = 0.0;
            for (i, &k) in el.nodes.iter().enumerate() {
                surface += b[i] * t.at(k)?;
            }
            // GetParentUVW, then ElementInfo of the parent there.
            let pel = ctx.mesh.element(p);
            let pdef = elmer_fe::element_type(pel.etype.0).map_err(|m| SolverError::fatal("GetParentUVW", m.to_string()))?;
            let mut uvw = [0.0; 3];
            for (i, k) in el.nodes.iter().enumerate() {
                if let Some(j) = pel.nodes.iter().position(|q| q == k) {
                    uvw[0] += b[i] * pdef.node_u[j];
                    uvw[1] += b[i] * pdef.node_v[j];
                    uvw[2] += b[i] * pdef.node_w[j];
                }
            }
            let pxyz: Vec<[f64; 3]> = pel.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            fe.basis.eval(pel.etype, &pxyz, uvw, &mut pev).map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
            let np = pel.nodes.len();
            let mut grad = [0.0; 3];
            for (i, g) in grad.iter_mut().enumerate().take(dim) {
                let mut a = 0.0;
                for (j, &k) in pel.nodes.iter().enumerate().take(np) {
                    a += pev.dbasis_dx[j][i] * t.at(k)?;
                }
                *g = a;
            }
            let abs2 = grad[..dim].iter().fold(0.0, |a, g| a + g * g);
            gamma = interp(&d.gamma, b);
            for i in 0..dim {
                let ext = (ref_surface - surface) * grad[i] / abs2;
                load_ip[i] += ext * gamma;
            }
        }
        for p in 0..n {
            for q in 0..n {
                for i in 0..dim {
                    local.stiff[(dim * p + i) * m + dim * q + i] += s * (alpha[i] + gamma) * b[q] * b[p];
                }
            }
        }
        for q in 0..n {
            for i in 0..dim {
                local.force[dim * q + i] += s * b[q] * load_ip[i];
            }
        }
    }
    Ok(local)
}

impl Solver for MeshSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Nonphysical Mesh Solver:", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        if ctx.solver_dofs().is_some() {
            return Err(unsupported("p elements"));
        }
        self.visited += 1;
        let dim = ctx.mesh.dim();
        let (stdofs, perm) = {
            let f = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
            (f.dofs, f.perm.map(|p| p.to_vec()))
        };
        let n_nodes = ctx.mesh.n_nodes();
        let perm: Vec<u32> = perm.unwrap_or_else(|| (0..n_nodes as u32).collect());
        // A rank without nodes of the solver goes on: the assembly and the
        // solve communicate.
        if ctx.comm.size() == 1 && perm.iter().all(|&j| j == NO_DOF) {
            return Ok(());
        }
        if stdofs != dim {
            return Err(unsupported("a displacement whose dofs are not the coordinate dimension"));
        }
        let p = ctx.params().clone();
        let cumulative = p.logical("cumulative displacement") == Some(true);
        let current = coords_of(ctx);
        if !cumulative && self.orig.is_none() {
            self.orig = Some(current.clone());
        }
        // TrueX => Mesh % Nodes % x; the assembly on OrigX unless cumulative.
        let truex = current.clone();
        if !cumulative {
            set_coords(&current, self.orig.as_deref().expect("set above"))?;
            ctx.sync_model();
        }
        let moving = p.logical("moving mesh").unwrap_or(true) && self.visited > 1;
        if moving {
            self.prev = ctx.primary().expect("checked").values.to_vec();
        }

        ctx.default_initialize()?;
        let coeff = p.real("mass coefficient").unwrap_or(0.0);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for &e in &elems {
            let local = MeshSolver::local_matrix(ctx, e, dim, coeff)?;
            ctx.default_update(&local, e)?;
        }
        ctx.default_finish_bulk_assembly()?;

        let target_name = p.string("target surface").map(str::to_string);
        let target_values: Option<Vec<f64>> = match &target_name {
            Some(name) => Some(
                ctx.sim
                    .vars
                    .get(&elmer_core::normalize_key(name))
                    .ok_or_else(|| SolverError::fatal("NonphysicalMeshSolve", format!("Given > Target Surface < does not exist: {name}")))?
                    .values
                    .clone(),
            ),
            None => None,
        };
        let target = target_values.as_deref().map(|values| Target { values });
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut dofs = Vec::new();
        for &e in &bnd {
            // ActiveBoundaryElement.
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                continue;
            }
            let Some(bc) = ctx.bc_params(e) else { continue };
            let n = ctx.mesh.element(e).nodes.len();
            let mut got = false;
            let mut read = |key: &str| -> Result<Vec<f64>, SolverError> {
                match ctx.real_at_nodes(bc, key, e)? {
                    Some(v) => {
                        got = true;
                        Ok(v)
                    }
                    None => Ok(vec![0.0; n]),
                }
            };
            let alpha = [read("mesh coefficient 1")?, read("mesh coefficient 2")?, read("mesh coefficient 3")?];
            let load = [read("mesh force 1")?, read("mesh force 2")?, read("mesh force 3")?];
            let beta = ctx.real_at_nodes(bc, "mesh normal force", e)?;
            got |= beta.is_some();
            let gamma = match ctx.real_at_nodes(bc, "mesh penalty factor", e)? {
                Some(v) => {
                    got = true;
                    v
                }
                None => vec![0.0; n],
            };
            let ref_surface = match target {
                Some(_) => ctx.real_at_nodes(bc, "reference surface", e)?.unwrap_or_else(|| vec![0.0; n]),
                None => vec![0.0; n],
            };
            if !got {
                continue;
            }
            let data = BoundaryData { alpha, load, beta, gamma, ref_surface };
            let local = mesh_boundary(ctx, e, &data, target.as_ref())?;
            ctx.default_update(&local, e)?;
        }
        ctx.default_finish_boundary_assembly()?;
        ctx.info(CALLER, "Assembly done", 4);
        // NodalDisplacementPenalty: no `Nodal Penalty Factor` (checked).
        ctx.default_dirichlet()?;
        ctx.info(CALLER, "Set boundaries done", 4);
        ctx.default_solve()?;

        if let Some(relax) = ctx.creal(&p, "nonlinear system relaxation factor")? {
            ctx.primary_mut().expect("checked").values.iter_mut().for_each(|x| *x *= relax);
        }
        let relax = ctx.creal(&p, "mesh relaxation factor")?.unwrap_or(1.0);
        let update = ctx.primary().expect("checked").values.to_vec();
        let mut new = truex;
        for (i, x) in new.iter_mut().enumerate().take(perm.len()) {
            let j = perm[i];
            if j == NO_DOF {
                continue;
            }
            let j = j as usize;
            for k in 0..dim {
                let u = update[dim * j + k];
                x[k] += if moving { relax * (u - self.prev[dim * j + k]) } else { relax * u };
            }
        }
        let now = coords_of(ctx);
        // No DisplaceMesh: each moved element keeps the `Element % hK` and
        // `StabilizationMK` it had
        // ([`elmer_solver::stab`]).
        set_coords(&now, &new)?;
        ctx.sync_model();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn target_and_penalty_options_are_refused() {
        let mut p = ParamMap::new();
        assert!(check(&p).is_ok());
        p.insert("target surface", elmer_core::Value::Str("surf".into()));
        assert!(check(&p).is_ok());
        p.insert("nodal penalty factor", elmer_core::Value::real(1.0));
        assert!(check(&p).is_err());
        p.insert("nodal penalty factor", elmer_core::Value::real(0.0));
        assert!(check(&p).is_ok());
        p.insert("nodal penalty factor", elmer_core::Value::Str("time dependent".into()));
        assert!(check(&p).is_err());
        let mut p = ParamMap::new();
        p.insert("target field", elmer_core::Value::Str("x".into()));
        assert!(check(&p).is_err());
    }

    #[test]
    fn interp_sums_in_node_order() {
        assert_eq!(interp(&[1.0, 2.0, 3.0], &[0.5, 0.25, 0.25]), 0.5 + 0.5 + 0.75);
    }
}
