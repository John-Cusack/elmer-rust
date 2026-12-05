//! `FollowCurvedBoundary(Model, Mesh, SetP = .TRUE.)` (MeshBasics.F90:2893,
//! from a solver's `Follow P Curvature`, e.g. StatElecSolve.F90:363): on
//! each boundary element with p dofs of a BC following a circle or a
//! cylinder, the displacement of its straight geometry onto it is fitted
//! in the
//! element's p basis (the nodes held, `LUDecomp` / `LUSolve`), and the edge
//! dofs' coefficients become their coordinates (`Mesh % Nodes` past the
//! nodes). Elements built on those dofs then map isoparametrically.
//!
//! The circle or cylinder is the one the mesh-load follow kept in the BC
//! (`Cylinder Center`, `Cylinder Radius`, the given `Cylinder Normal`), as
//! `CylinderFit` reuses them from the list. Boundary elements without p
//! dofs (`Nd == n`) are skipped. Refused: a cylinder with p dofs on its
//! boundary (the mode-2 fit is ported, but on CurvedBoundaryCylPH it
//! leaves the potential 2.6e-5 off Elmer's, cause not found), and the
//! other `Follow` modes.

use std::collections::BTreeMap;

use elmer_core::{BasisEval, ElemId, Params, Value};

use crate::error::SolverError;
use crate::solver::SolverCtx;

const CALLER: &str = "SetCurvedBoundary";

/// `LUDecomp` (LinearAlgebra.F90:191), column-major `a[i + j*n]`, the
/// diagonal replaced by its reciprocal.
pub(crate) fn lu_decomp(a: &mut [f64], n: usize, pivot: &mut [usize]) -> bool {
    let ix = |i: usize, j: usize| i + j * n;
    for i in 0..n {
        let mut j = i;
        for k in i + 1..n {
            if a[ix(i, k)].abs() > a[ix(i, j)].abs() {
                j = k;
            }
        }
        if a[ix(i, j)].abs() == 0.0 {
            return false;
        }
        pivot[i] = j;
        if j != i {
            for k in 0..=i {
                a.swap(ix(k, j), ix(k, i));
            }
        }
        for k in i + 1..n {
            a[ix(i, k)] /= a[ix(i, i)];
        }
        for k in i + 1..n {
            if j != i {
                a.swap(ix(k, i), ix(k, j));
            }
            for l in i + 1..n {
                a[ix(k, l)] -= a[ix(k, i)] * a[ix(i, l)];
            }
        }
    }
    pivot[n - 1] = n - 1;
    for i in 0..n {
        if a[ix(i, i)].abs() == 0.0 {
            return false;
        }
        a[ix(i, i)] = 1.0 / a[ix(i, i)];
    }
    true
}

/// `LUSolve(n, A, x, pivot)` (LinearAlgebra.F90:132).
pub(crate) fn lu_solve(a: &[f64], n: usize, x: &mut [f64], pivot: &[usize]) {
    let ix = |i: usize, j: usize| i + j * n;
    for i in 0..n {
        let mut s = x[i];
        for j in 0..i {
            s -= a[ix(i, j)] * x[j];
        }
        x[i] = a[ix(i, i)] * s;
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for j in i + 1..n {
            s -= a[ix(i, j)] * x[j];
        }
        x[i] = s;
    }
    for i in (0..n).rev() {
        if pivot[i] != i {
            x.swap(i, pivot[i]);
        }
    }
}

/// The surface a BC follows: `SetCurvedBoundary`'s mode 1 (circle) or 2
/// (cylinder, in the frame of its axis and the axis' `TangentDirections`).
enum Shape {
    Circle { center: [f64; 2], r: f64 },
    Cylinder { orig: [f64; 3], nrm: [f64; 3], t1: [f64; 3], t2: [f64; 3], r: f64 },
}

impl Shape {
    /// `SetCurvedBoundary`'s `SetP` branch (MeshBasics.F90:3178-3193):
    /// the point `c` radially onto the circle or the cylinder.
    fn follow(&self, c: &mut [f64; 3]) {
        let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        match self {
            Shape::Circle { center, r } => {
                let (cx, cy) = (c[0] - center[0], c[1] - center[1]);
                let rat = r / (cx * cx + cy * cy).sqrt();
                c[0] = rat * cx + center[0];
                c[1] = rat * cy + center[1];
            }
            Shape::Cylinder { orig, nrm, t1, t2, r } => {
                let x = [c[0] - orig[0], c[1] - orig[1], c[2] - orig[2]];
                let mut nt = [dot(nrm, &x), dot(t1, &x), dot(t2, &x)];
                let rat = r / (nt[1] * nt[1] + nt[2] * nt[2]).sqrt();
                nt[1] *= rat;
                nt[2] *= rat;
                for a in 0..3 {
                    c[a] = nt[0] * nrm[a] + nt[1] * t1[a] + nt[2] * t2[a] + orig[a];
                }
            }
        }
    }
}

/// `FollowCurvedBoundary(.., SetP = .TRUE.)` for the running solver.
pub fn follow_p_curvature(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let model = &ctx.sim.model;
    if !model.boundary_conditions.iter().any(|bc| bc.0.keys().any(|k| k.starts_with("follow"))) {
        return Ok(());
    }
    let Some(d) = ctx.solver_dofs() else { return Ok(()) };
    let dim = ctx.mesh.dim().max(2);
    // `Mesh % Nodes % x(Indexes(n+1:nd)) = x(n+1:nd)`: set by slot here,
    // stored by global index below.
    let mut geometry: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
    let nb = ctx.mesh.n_bulk();
    for (b, bc) in model.boundary_conditions.iter().enumerate() {
        let shape = if bc.logical("follow circle boundary") == Some(true) {
            let center = match bc.get("cylinder center") {
                Some(Value::Real { data, .. }) if data.len() >= 2 => [data[0], data[1]],
                _ => return Err(SolverError::fatal(CALLER, "the circle of the mesh-load follow is missing")),
            };
            let r = bc.real("cylinder radius").ok_or_else(|| SolverError::fatal(CALLER, "no Cylinder Radius"))?;
            Shape::Circle { center, r }
        } else if bc.logical("follow cylinder boundary") == Some(true) {
            // CylinderFit's list branch: `Cylinder Normal` (given) with the
            // `Cylinder Center` and `Cylinder Radius` the mesh-load follow
            // kept in the BC.
            let vec3 = |k: &str| match bc.get(k) {
                Some(Value::Real { data, .. }) if data.len() >= 3 => Some([data[0], data[1], data[2]]),
                _ => None,
            };
            let (Some(nrm), Some(orig), Some(r)) = (vec3("cylinder normal"), vec3("cylinder center"), bc.real("cylinder radius")) else {
                return Err(SolverError::fatal(CALLER, "the cylinder of the mesh-load follow is missing"));
            };
            // Refused while the 3D fit is unexplained: on CurvedBoundaryCylPH
            // this mode-2 fit leaves the potential 2.6e-5 off Elmer's (both
            // edge-sharing orders, the Vec basis and a curved boundary metric
            // were tried; the fields agree to 4e-15 with the curvature off).
            let mut extra = Vec::new();
            let p_dofs = (nb..nb + ctx.mesh.n_boundary())
                .map(|t| ElemId(t as u32))
                .filter(|&e| ctx.bc_id(e) == Some(b + 1))
                .any(|e| {
                    d.boundary_extra_slots(e, &mut extra);
                    !extra.is_empty()
                });
            if p_dofs {
                return Err(SolverError::Unsupported(format!(
                    "Boundary Condition {}: Follow P Curvature on a cylinder with p dofs on its boundary (the 3D fit is 2.6e-5 off Elmer's on CurvedBoundaryCylPH)",
                    b + 1
                )));
            }
            let (t1, t2) = crate::nt::tangent_directions(nrm);
            Shape::Cylinder { orig, nrm, t1, t2, r }
        } else {
            if bc.0.keys().any(|k| k.starts_with("follow") && k.ends_with("boundary")) {
                return Err(SolverError::Unsupported(format!(
                    "Boundary Condition {}: Follow P Curvature with a boundary other than a circle or a cylinder",
                    b + 1
                )));
            }
            continue;
        };
        let mut extra = Vec::new();
        let mut ev = BasisEval::default();
        for t in nb..nb + ctx.mesh.n_boundary() {
            let e = ElemId(t as u32);
            if ctx.bc_id(e) != Some(b + 1) {
                continue;
            }
            d.boundary_extra_slots(e, &mut extra);
            if extra.is_empty() {
                continue;
            }
            let etype = ctx.mesh.element(e).etype;
            let nodes = d.element_nodes(e);
            let n = nodes.len();
            let nd = n + extra.len();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
            let mut mass = vec![0.0f64; nd * nd]; // MASS(i, j) at i + j*nd
            let mut force = vec![vec![0.0f64; nd]; dim];
            for qp in &rule {
                basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let w = qp.weight * ev.det_j;
                let mut c = [0.0f64; 3];
                for (a, ca) in c.iter_mut().enumerate() {
                    *ca = (0..n).fold(0.0, |s, i| s + xyz[i][a] * ev.basis[i]);
                }
                let c0 = c;
                shape.follow(&mut c);
                let disp = [c[0] - c0[0], c[1] - c0[1], c[2] - c0[2]];
                for q in 0..nd {
                    for i in 0..nd {
                        mass[i + q * nd] += w * ev.basis[i] * ev.basis[q];
                    }
                }
                for (a, f) in force.iter_mut().enumerate() {
                    for i in 0..nd {
                        f[i] += w * ev.basis[i] * disp[a];
                    }
                }
            }
            for i in 0..n {
                for j in 0..nd {
                    mass[i + j * nd] = 0.0;
                }
                mass[i + i * nd] = 1.0;
                for f in force.iter_mut() {
                    f[i] = 0.0;
                }
            }
            let mut pivot = vec![0usize; nd];
            if !lu_decomp(&mut mass, nd, &mut pivot) {
                return Err(SolverError::fatal(CALLER, "LU-decomposition fails"));
            }
            for (a, f) in force.iter_mut().enumerate() {
                lu_solve(&mass, nd, f, &pivot);
                for (k, &s) in extra.iter().enumerate() {
                    geometry.entry(s).or_insert([0.0; 3])[a] = f[n + k];
                }
            }
        }
    }
    ctx.info(CALLER, &format!("p-dof coordinates set: {}", geometry.len()), 10);
    let perm = d.perm().perm.clone();
    let coords = ctx.sim.p_coords.get_or_insert_with(Vec::new);
    if coords.len() < perm.len() {
        coords.resize(perm.len(), [0.0; 3]);
    }
    for (g, &s) in perm.iter().enumerate() {
        if let Some(c) = geometry.get(&s) {
            coords[g] = *c;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_cylinder_mode_moves_points_radially_off_its_axis() {
        // Axis z: the circle mode's result, the axial coordinate kept.
        let c = [0.5, -0.25, 0.0];
        let (t1, t2) = crate::nt::tangent_directions([0.0, 0.0, 1.0]);
        let cyl = Shape::Cylinder { orig: c, nrm: [0.0, 0.0, 1.0], t1, t2, r: 2.0 };
        let circ = Shape::Circle { center: [c[0], c[1]], r: 2.0 };
        let (mut p, mut q) = ([1.3, 0.4, 0.7], [1.3, 0.4, 0.7]);
        cyl.follow(&mut p);
        circ.follow(&mut q);
        for a in 0..3 {
            assert!((p[a] - q[a]).abs() < 1e-14, "{p:?} {q:?}");
        }
        // A tilted axis: the point lands at the radius from it, at the
        // same position along it.
        let s = 1.0 / 3.0f64.sqrt();
        let nrm = [s, s, s];
        let (t1, t2) = crate::nt::tangent_directions(nrm);
        let cyl = Shape::Cylinder { orig: [0.0; 3], nrm, t1, t2, r: 1.5 };
        let x = [0.2, -0.9, 0.4];
        let mut y = x;
        cyl.follow(&mut y);
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let along = dot(y, nrm);
        assert!((along - dot(x, nrm)).abs() < 1e-14);
        let off: [f64; 3] = std::array::from_fn(|a| y[a] - along * nrm[a]);
        assert!((dot(off, off).sqrt() - 1.5).abs() < 1e-14);
    }
}
