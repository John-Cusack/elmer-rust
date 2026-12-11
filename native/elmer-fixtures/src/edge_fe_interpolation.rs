//! `EdgeFEInterpolationTest.F90` (fem/src/modules) as the
//! `SecondOrderEdgeElement2D_BCs` test runs it (`Procedure =
//! "EdgeFEInterpolationTest" "BestApproximationSolver"`): the H(curl)
//! best approximation `(u, v) + MatPar (curl u, curl v)` of a manufactured
//! field in the Piola edge element space of the first kind, with the
//! boundary edge dofs fixed by `<Variable> {e} 1..3` Dirichlet conditions
//! (`VectorElementEdgeDOFs`, the tangential moments), and with `Error
//! Computation` (the default) the relative L2 (or curl) error printed as
//! `Error Norm = ...`.
//!
//! [`init_section`] is `BestApproximationSolver_Init0`: the `Element` of
//! the basis `EdgeElementStyle` picks. The Gauss rule is `GaussPoints(
//! Element, PReferenceElement=Piola, EdgeBasisDegree=k)`: of degree 2 the p
//! triangle's 6 points and the p tetrahedron's 11. Ported: second-order
//! (`Quadratic Approximation`) Piola elements of the first kind on
//! triangles, and of the second kind (`Second Kind Basis`, 30 DOFs) on
//! tetrahedra, whose `{e}` conditions go through the mesh faces
//! (`VectorElementEdgeDOFs` on each face edge, then `SolveLocalFaceDOFs`).
//! Refused: cubic and first-order elements, the first kind in 3D or with
//! `Simplicial Mesh`, the second kind in 2D.

// Index loops mirror the Fortran's.
#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe_hp::edge::{edge_element_info, edge_element_info_second, edge_element_info_trace_second, p_reference_nodal_basis};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "BestApproximationSolver";

/// `EdgeElementStyle(SolverParams, PiolaVersion, SecondFamily, BasisDegree)`.
fn edge_style(p: &ParamMap) -> (bool, bool, usize) {
    let quadratic = p.logical("quadratic approximation") == Some(true);
    let second = p.logical("second kind basis") == Some(true);
    let piola = p.logical("use piola transform") == Some(true) || quadratic || second;
    (piola, second, if quadratic { 2 } else { 1 })
}

/// `BestApproximationSolver_Init0`.
pub fn init_section(p: &mut ParamMap) {
    if p.get("element").is_some() {
        return;
    }
    let (piola, second, k) = edge_style(p);
    let e = match (k, second) {
        (2, true) => "n:0 e:3 -tri b:3 -tri_face b:3",
        (2, false) => "n:0 e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2",
        (_, true) => "n:0 e:2",
        (_, false) if piola => "n:0 e:1 -quad b:2 -brick b:3 -quad_face b:2",
        _ => "n:0 e:1",
    };
    p.insert("Element", Value::Str(e.into()));
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(BestApproximation))
}

struct BestApproximation;

/// The test field and its curl.
fn field(mode: i32, xq: f64, yq: f64) -> Result<([f64; 3], [f64; 3]), SolverError> {
    match mode {
        5 => Ok(([-xq * (yq * yq), yq * (xq * xq), 0.0], [0.0, 0.0, 4.0 * xq * yq])),
        6 => Ok(([1.5 * (yq * yq), 0.5 * (xq * xq), 0.0], [0.0, 0.0, xq - 3.0 * yq])),
        m => Err(SolverError::Unsupported(format!("{CALLER}: Test Mode {m}"))),
    }
}

struct Point {
    det: f64,
    s: f64,
    basis: Vec<f64>,
    e: Vec<[f64; 3]>,
    c: Vec<[f64; 3]>,
}

/// The integration points of element `e`: `GaussPoints(Element,
/// PReferenceElement=.TRUE., EdgeBasisDegree=2)` (`EdgeElementGaussPoints`:
/// the p triangle's 6 points, the p tetrahedron's 11) with `ElementInfo`'s
/// edge basis of the first kind on triangles, of the second kind on
/// tetrahedra.
fn points(ctx: &SolverCtx<'_>, e: ElemId, nd: usize) -> Result<(Vec<Point>, Vec<[f64; 3]>), SolverError> {
    let el = ctx.mesh.element(e);
    let etype = el.etype;
    let quad_err = |m: elmer_pdofs::Error| SolverError::fatal(CALLER, m.to_string());
    let rule = match etype.0 {
        303 => elmer_pdofs::quadrature::gauss_points_triangle_p(6).map_err(quad_err)?,
        504 => elmer_pdofs::quadrature::gauss_points_tetra_p(11).map_err(quad_err)?,
        c => return Err(SolverError::Unsupported(format!("{CALLER} on element type {c}"))),
    };
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let mut out = Vec::with_capacity(rule.len());
    for t in 0..rule.len() {
        let uvw = [rule.u[t], rule.v[t], rule.w[t]];
        let ev = if etype.0 == 504 {
            edge_element_info_second(etype, &xyz, &gindex, uvw, ctx.mesh.dim()).map_err(|m| SolverError::fatal(CALLER, m))?.0
        } else {
            edge_element_info(etype, &xyz, &gindex, uvw, 2, ctx.mesh.dim()).map_err(|m| SolverError::fatal(CALLER, m))?
        };
        if ev.dofs != nd {
            return Err(SolverError::fatal(CALLER, format!("{} edge basis functions for {nd} element dofs", ev.dofs)));
        }
        out.push(Point { det: ev.det, s: rule.s[t], basis: p_reference_nodal_basis(etype, uvw), e: ev.edge, c: ev.curl });
    }
    Ok((out, xyz))
}

fn sum(a: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for x in a {
        s += x;
    }
    s
}

/// `DefaultDirichletBCs` for `<name> {e}` on the boundary edges of
/// triangles (`PickActiveFace` gives the mesh edge, which has its only
/// triangle's edge-map node order, `FindMeshEdges2D`), and
/// `VectorElementEdgeDOFs(BC, Edge, n, Parent, np, Name//' {e}', Work,
/// EDOFs=2, SecondFamily=.FALSE., BasisDegree=2)`: `Integral(1) = int
/// (L + VL.e)`, `Integral(2) = int (L + VL.e)(Basis(2) - Basis(1))`, the
/// first negated when the edge runs against the global node order. The
/// values go to the parent's dofs of that edge.
fn edge_dirichlet(ctx: &SolverCtx<'_>, name: &str) -> Result<Vec<(u32, f64)>, SolverError> {
    const EDGES: [[usize; 2]; 3] = [[0, 1], [1, 2], [2, 0]];
    let prefix = format!("{name} {{e}}");
    let condition = format!("{name} condition");
    let nb = ctx.mesh.n_bulk();
    let active: std::collections::HashSet<u32> = ctx.active_elements().map(|e| e.0).collect();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let rule = elmer_fe::quadrature::gauss_points(ElementType(202), None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
    let mut fixed = Vec::new();
    let mut slots = Vec::new();
    let mut ev = BasisEval::default();
    for &e in &boundary {
        let Some(bc) = ctx.bc_params(e) else { continue };
        if !bc.0.keys().any(|k| k.starts_with(&prefix)) {
            continue;
        }
        if let Some(c) = ctx.real_at_nodes(bc, &condition, e)? {
            if c.iter().sum::<f64>() > 0.0 {
                continue;
            }
        }
        let el = ctx.mesh.element(e);
        if el.etype.0 != 202 {
            return Err(SolverError::Unsupported(format!("{CALLER}: {{e}} conditions on element type {}", el.etype.0)));
        }
        let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb && active.contains(&p.0)) else {
            continue;
        };
        let pel = ctx.mesh.element(parent);
        if pel.etype.0 != 303 {
            return Err(SolverError::Unsupported(format!("{CALLER}: {{e}} conditions on a parent of type {}", pel.etype.0)));
        }
        let bnodes = el.nodes.to_vec();
        let Some(l) = EDGES.iter().position(|&[j, k]| {
            (pel.nodes[j] == bnodes[0] && pel.nodes[k] == bnodes[1]) || (pel.nodes[j] == bnodes[1] && pel.nodes[k] == bnodes[0])
        }) else {
            continue;
        };
        let [j, k] = EDGES[l];
        let (nj, nk) = (pel.nodes[j], pel.nodes[k]);
        // The condition at the mesh edge's nodes (nj, nk).
        let order: [usize; 2] = if bnodes[0] == nj { [0, 1] } else { [1, 0] };
        let at = |key: &str| -> Result<[f64; 2], SolverError> {
            Ok(match ctx.real_at_nodes(bc, key, e)? {
                Some(v) => [v[order[0]], v[order[1]]],
                None => [0.0; 2],
            })
        };
        let load = at(&prefix)?;
        let vload = [at(&format!("{prefix} 1"))?, at(&format!("{prefix} 2"))?, at(&format!("{prefix} 3"))?];
        let (pj, pk) = (ctx.mesh.coord(nj), ctx.mesh.coord(nk));
        let d = [pk[0] - pj[0], pk[1] - pj[1], pk[2] - pj[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let dir = d.map(|x| x / len);
        let xyz = [pj, pk];
        let mut integral = [0.0f64; 2];
        for t in 0..rule.len() {
            elmer_fe::LagrangeBasis::new(3)
                .eval(ElementType(202), &xyz, [rule.u[t], 0.0, 0.0], &mut ev)
                .map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let s = rule.s[t] * ev.det_j;
            let (b0, b1) = (ev.basis[0], ev.basis[1]);
            let lv = load[0] * b0 + load[1] * b1;
            let vl: [f64; 3] = std::array::from_fn(|c| vload[c][0] * b0 + vload[c][1] * b1);
            let ve = (vl[0] * dir[0] + vl[1] * dir[1]) + vl[2] * dir[2];
            integral[0] += s * (lv + ve);
            let v = b1 - b0;
            integral[1] += s * (lv + ve) * v;
        }
        if nk < nj {
            integral[0] = -integral[0];
        }
        ctx.element_slots(parent, &mut slots);
        for (jj, val) in integral.iter().enumerate() {
            let s = slots[2 * l + jj];
            if s != NO_DOF {
                fixed.push((s, *val));
            }
        }
    }
    Ok(fixed)
}

/// `NormalVector(Face, Nodes, u, v, .FALSE.)` (ElementGeometry.F90) of a
/// linear triangle: the reference derivatives are constant, so the point
/// does not enter; no orientation check.
fn triangle_normal(x: &[[f64; 3]; 3]) -> [f64; 3] {
    const DL: [[f64; 2]; 3] = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    let d = |a: usize, c: usize| sum((0..3).map(|i| DL[i][a] * x[i][c]));
    let (dxdu, dydu, dzdu) = (d(0, 0), d(0, 1), d(0, 2));
    let (dxdv, dydv, dzdv) = (d(1, 0), d(1, 1), d(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det_a = 1.0 / (auu * avv - auv * auv).sqrt();
    [(dydu * dzdv - dydv * dzdu) * det_a, (dxdv * dzdu - dxdu * dzdv) * det_a, (dxdu * dydv - dxdv * dydu) * det_a]
}

/// `CrossProduct(v1, v2)` (ElementBasis.F90:2869).
fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], -a[0] * b[2] + a[2] * b[0], a[0] * b[1] - a[1] * b[0]]
}

/// `SUM(a(1:3) * b(1:3))`.
fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `DefaultDirichletBCs` for `<name> {e}` on the boundary triangles of
/// tetrahedra with the degree-2 basis of the second kind
/// (DefUtils.F90:6790-6905). The parent is `Left`, else `Right`;
/// `PickActiveFace` gives the mesh face, whose `EdgeIndexes` follow its
/// node order. For each face edge `VectorElementEdgeDOFs(BC, Edge, n,
/// Parent, np, Name//' {e}', Work(i0+1:), EDOFs=3, SecondFamily=.TRUE.,
/// BasisDegree=2)` (DefUtils.F90:7154) fixes the three edge DOFs; when the
/// parent is active `SolveLocalFaceDOFs` (DefUtils.F90:7395) fixes the
/// three face DOFs from the L2 fit of `VL x Normal` less the edge part.
fn face_dirichlet(ctx: &SolverCtx<'_>, name: &str) -> Result<Vec<(u32, f64)>, SolverError> {
    const EDGE_MAP: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
    const EDOFS: usize = 3;
    const FDOFS: usize = 3;
    let prefix = format!("{name} {{e}}");
    let condition = format!("{name} condition");
    let nb = ctx.mesh.n_bulk();
    let dofs = ctx.solver_dofs().ok_or_else(|| SolverError::fatal(CALLER, "no DofsBackend"))?;
    let active: std::collections::HashSet<u32> = ctx.active_elements().map(|e| e.0).collect();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let fe_err = |m: elmer_fe::FeError| SolverError::fatal(CALLER, m.to_string());
    let rule = elmer_fe::quadrature::gauss_points(ElementType(202), Some(3)).map_err(fe_err)?;
    let frule = elmer_pdofs::quadrature::gauss_points_triangle_p(6).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
    let mut fixed = Vec::new();
    let mut slots = Vec::new();
    let mut ev = BasisEval::default();
    for &e in &boundary {
        let Some(bc) = ctx.bc_params(e) else { continue };
        if !bc.0.keys().any(|k| k.starts_with(&prefix)) {
            continue;
        }
        if let Some(c) = ctx.real_at_nodes(bc, &condition, e)? {
            if c.iter().sum::<f64>() / c.len() as f64 > 0.0 {
                continue;
            }
        }
        let el = ctx.mesh.element(e);
        if el.etype.0 != 303 {
            return Err(SolverError::Unsupported(format!("{CALLER}: {{e}} conditions on element type {}", el.etype.0)));
        }
        let left = el.parents[0].filter(|p| (p.0 as usize) < nb);
        let Some(parent) = left.or(el.parents[1].filter(|p| (p.0 as usize) < nb)) else {
            continue;
        };
        let pel = ctx.mesh.element(parent);
        if pel.etype.0 != 504 {
            return Err(SolverError::Unsupported(format!("{CALLER}: {{e}} conditions on a parent of type {}", pel.etype.0)));
        }
        let pnodes = pel.nodes.to_vec();
        let bnodes = el.nodes.to_vec();
        let (Some((fnodes, fedges)), Some(pedges), Some(pfaces)) =
            (dofs.boundary_face(e), dofs.element_edges(parent), dofs.element_faces(parent))
        else {
            return Err(SolverError::fatal(CALLER, "the mesh has no faces or edges"));
        };
        let face_active = active.contains(&parent.0);
        // The condition at the boundary element's nodes, picked at `nodes`.
        let mut vals = Vec::new();
        for key in [prefix.clone(), format!("{prefix} 1"), format!("{prefix} 2"), format!("{prefix} 3")] {
            vals.push(ctx.real_at_nodes(bc, &key, e)?.unwrap_or_else(|| vec![0.0; bnodes.len()]));
        }
        let pick = |key: usize, nodes: &[u32]| -> Result<Vec<f64>, SolverError> {
            nodes
                .iter()
                .map(|nd| {
                    let i = bnodes.iter().position(|b| b == nd).ok_or_else(|| SolverError::fatal(CALLER, "face node off the boundary element"))?;
                    Ok(vals[key][i])
                })
                .collect()
        };
        ctx.element_slots(parent, &mut slots);
        if slots.len() != 6 * EDOFS + 4 * FDOFS {
            return Err(SolverError::fatal(CALLER, format!("{} dofs on a tetrahedron, 30 expected", slots.len())));
        }
        let mut work = [0.0f64; 3 * EDOFS + FDOFS];
        for (l, &g) in fedges.iter().enumerate() {
            let Some(pl) = pedges.iter().position(|&(k, _)| k == g) else {
                return Err(SolverError::fatal(CALLER, "face edge not an edge of the parent"));
            };
            let enodes = pedges[pl].1;
            if !(enodes.contains(&fnodes[l]) && enodes.contains(&fnodes[(l + 1) % 3])) {
                return Err(SolverError::fatal(CALLER, "face EdgeIndexes out of the face's node order"));
            }
            // VectorElementEdgeDOFs
            let mut jk = None;
            for &[j, k] in &EDGE_MAP {
                if pnodes[j] == enodes[0] && pnodes[k] == enodes[1] {
                    jk = Some((j, k, 1.0));
                    break;
                } else if pnodes[j] == enodes[1] && pnodes[k] == enodes[0] {
                    jk = Some((j, k, -1.0));
                    break;
                }
            }
            let (j, k, sgn) = jk.ok_or_else(|| SolverError::fatal(CALLER, "edge not in the parent's edge map"))?;
            let load = pick(0, &enodes)?;
            let vload = [pick(1, &enodes)?, pick(2, &enodes)?, pick(3, &enodes)?];
            let (pj, pk) = (ctx.mesh.coord(pnodes[j]), ctx.mesh.coord(pnodes[k]));
            let d = [pk[0] - pj[0], pk[1] - pj[1], pk[2] - pj[2]];
            let len = ((d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]).sqrt();
            let dir = d.map(|x| x / len);
            let xyz = [ctx.mesh.coord(enodes[0]), ctx.mesh.coord(enodes[1])];
            let mut integral = [0.0f64; EDOFS];
            for t in 0..rule.u.len() {
                elmer_fe::LagrangeBasis::new(3)
                    .eval(ElementType(202), &xyz, [rule.u[t], 0.0, 0.0], &mut ev)
                    .map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let s = rule.s[t] * ev.det_j;
                let lv = sum((0..2).map(|i| load[i] * ev.basis[i]));
                let vl: [f64; 3] = std::array::from_fn(|c| sum((0..2).map(|i| vload[c][i] * ev.basis[i])));
                let f = lv + dot3(&vl, &dir);
                let u = rule.u[t];
                integral[0] += s * f;
                let v = -3.0 * u;
                integral[1] += sgn * s * f * v;
                let v = 2.5 * (1.0 - 3.0 * (u * u));
                integral[2] += s * f * v;
            }
            if pnodes[k] < pnodes[j] {
                integral[0] = -integral[0];
                integral[2] = -integral[2];
            }
            for (jj, val) in integral.iter().enumerate() {
                work[EDOFS * l + jj] = *val;
                let s = slots[EDOFS * pl + jj];
                if s != NO_DOF {
                    fixed.push((s, *val));
                }
            }
        }
        if !face_active {
            continue;
        }
        // SolveLocalFaceDOFs on the mesh face.
        let fx: [[f64; 3]; 3] = std::array::from_fn(|i| ctx.mesh.coord(fnodes[i]));
        let gindex: Vec<i64> = fnodes.iter().map(|&k| k as i64 + 1).collect();
        let vload = [pick(1, &fnodes)?, pick(2, &fnodes)?, pick(3, &fnodes)?];
        let normal = triangle_normal(&fx);
        let mut mass = [0.0f64; FDOFS * FDOFS];
        let mut force = [0.0f64; FDOFS];
        let ed = 3 * EDOFS;
        for t in 0..frule.len() {
            let uvw = [frule.u[t], frule.v[t], frule.w[t]];
            let (fev, basis, _) =
                edge_element_info_trace_second(ElementType(303), &fx, &gindex, uvw).map_err(|m| SolverError::fatal(CALLER, m))?;
            let vl: [f64; 3] = std::array::from_fn(|c| sum((0..3).map(|i| vload[c][i] * basis[i])));
            let s = frule.s[t] * fev.det;
            let eb = &fev.edge;
            let vxn = cross(&vl, &normal);
            for i in 0..FDOFS {
                for jj in 0..FDOFS {
                    mass[i + jj * FDOFS] += dot3(&eb[ed + i], &eb[ed + jj]) * s;
                }
                force[i] += dot3(&vxn, &eb[ed + i]) * s;
                for (jj, w) in work[..ed].iter().enumerate() {
                    force[i] -= w * dot3(&eb[jj], &eb[ed + i]) * s;
                }
            }
        }
        // LUSolve(FDOFs, Mass, Force): LUDecomp, then the solve.
        let mut pivot = [0usize; FDOFS];
        elmer_fe::lu_decomp(&mut mass, FDOFS, &mut pivot).ok_or_else(|| SolverError::fatal("LUSolve", "LU-decomposition fails"))?;
        elmer_fe::lu_solve_pivot(&mass, FDOFS, &mut force, &pivot);
        let mut want = fnodes.clone();
        want.sort_unstable();
        let Some(f) = pfaces.iter().position(|(_, nodes)| {
            let mut have = nodes.clone();
            have.sort_unstable();
            have == want
        }) else {
            return Err(SolverError::fatal(CALLER, "face not a face of the parent"));
        };
        for (jj, val) in force.iter().enumerate() {
            let s = slots[6 * EDOFS + FDOFS * f + jj];
            if s != NO_DOF {
                fixed.push((s, *val));
            }
        }
    }
    Ok(fixed)
}

impl Solver for BestApproximation {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if ctx.solver_dofs().is_none() {
            return Err(SolverError::fatal(CALLER, "the edge element dofs (no DofsBackend)"));
        }
        let p = ctx.params().clone();
        let (piola, second, k) = edge_style(&p);
        if !piola || k != 2 {
            return Err(SolverError::Unsupported(format!("{CALLER}: only second-order Piola elements")));
        }
        // `Simplicial Mesh` is EdgeElementStyle's GradientVersion, which the
        // second kind of degree 2 does not use (ElemInfo.F90:5330, DefUtils.F90:7311).
        if second && ctx.mesh.dim() != 3 {
            return Err(SolverError::Unsupported(format!("{CALLER}: the second kind in 2D")));
        }
        if !second && (p.logical("simplicial mesh") == Some(true) || ctx.mesh.dim() != 2) {
            return Err(SolverError::Unsupported(format!("{CALLER}: the first kind in 3D or with Simplicial Mesh")));
        }
        let error_estimation = p.logical("error computation").unwrap_or(true);
        let curl_norm = p.logical("compute curl error").unwrap_or(false);
        let mode = p.integer("test mode").unwrap_or(2);
        let name = ctx.variable_name().unwrap_or("").to_ascii_lowercase();
        let dim = ctx.mesh.dim();
        ctx.default_initialize()?;
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let mut slots = Vec::new();
        for &e in &active {
            ctx.element_slots(e, &mut slots);
            if slots.contains(&NO_DOF) {
                return Err(SolverError::fatal(CALLER, format!("element {} lacks dofs", e.0)));
            }
            let nd = slots.len();
            let (pts, xyz) = points(ctx, e, nd)?;
            let n = xyz.len();
            let acoef = match ctx.body_params(e).and_then(|b| b.material) {
                Some(m) => ctx.real_at_nodes(m, "material param", e)?.unwrap_or_else(|| vec![0.0; n]),
                None => vec![0.0; n],
            };
            let mut stiff = vec![0.0; nd * nd];
            let mut force = vec![0.0; nd];
            for pt in &pts {
                let (dj, s) = (pt.det, pt.s);
                let xq = sum((0..n).map(|i| xyz[i][0] * pt.basis[i]));
                let yq = sum((0..n).map(|i| xyz[i][1] * pt.basis[i]));
                let mat_par = sum((0..n).map(|i| acoef[i] * pt.basis[i]));
                for pp in 0..nd {
                    for q in 0..nd {
                        let t1 = 1.0 * sum((0..dim).map(|c| pt.e[q][c] * pt.e[pp][c])) * dj * s;
                        let t2 = mat_par * sum((0..3).map(|c| pt.c[q][c] * pt.c[pp][c])) * dj * s;
                        let a = &mut stiff[pp * nd + q];
                        *a = (*a + t1) + t2;
                    }
                    let (e, c) = (&pt.e[pp], &pt.c[pp]);
                    force[pp] = match mode {
                        5 => {
                            force[pp]
                                + (-xq * (yq * yq)) * e[0] * dj * s
                                + (yq * (xq * xq)) * e[1] * dj * s
                                + mat_par * (0.0) * c[0] * dj * s
                                + mat_par * (0.0) * c[1] * dj * s
                                + mat_par * (4.0 * xq * yq) * c[2] * dj * s
                        }
                        6 => {
                            force[pp]
                                + (1.5 * (yq * yq)) * e[0] * dj * s
                                + (0.5 * (xq * xq)) * e[1] * dj * s
                                + mat_par * (0.0) * c[0] * dj * s
                                + mat_par * (0.0) * c[1] * dj * s
                                + mat_par * (xq - 3.0 * yq) * c[2] * dj * s
                        }
                        m => return Err(SolverError::Unsupported(format!("{CALLER}: Test Mode {m}"))),
                    };
                }
            }
            let ls = LocalSystem { n: nd, stiff, mass: None, damp: None, force };
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        let fixed = if dim == 3 { face_dirichlet(ctx, &name)? } else { edge_dirichlet(ctx, &name)? };
        ctx.default_dirichlet_after(&fixed)?;
        ctx.default_solve()?;

        if error_estimation {
            let vals = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?.values.to_vec();
            let (mut err, mut sol_norm) = (0.0f64, 0.0f64);
            for &e in &active {
                ctx.element_slots(e, &mut slots);
                let nd = slots.len();
                let load: Vec<f64> = slots.iter().map(|&s| vals[s as usize]).collect();
                let (pts, xyz) = points(ctx, e, nd)?;
                let n = xyz.len();
                for pt in &pts {
                    let xq = sum((0..n).map(|i| xyz[i][0] * pt.basis[i]));
                    let yq = sum((0..n).map(|i| xyz[i][1] * pt.basis[i]));
                    let mut u = [0.0; 3];
                    for i in 0..dim {
                        u[i] = sum((0..nd).map(|j| load[j] * pt.e[j][i]));
                    }
                    let rotu: [f64; 3] = std::array::from_fn(|c| sum((0..nd).map(|j| load[j] * pt.c[j][c])));
                    let (sol, rotsol) = field(mode, xq, yq)?;
                    let e3: [f64; 3] = std::array::from_fn(|c| sol[c] - u[c]);
                    let rote: [f64; 3] = std::array::from_fn(|c| rotsol[c] - rotu[c]);
                    let ss = |v: &[f64; 3]| sum(v.iter().map(|x| x * x));
                    if curl_norm {
                        sol_norm += ss(&rotsol) * pt.det * pt.s;
                        err += ss(&rote) * pt.det * pt.s;
                    } else {
                        sol_norm += ss(&sol) * pt.det * pt.s;
                        err += ss(&e3) * pt.det * pt.s;
                    }
                }
            }
            let msg = format!("Error Norm = {}", crate::poisson_ml::fortran_e(err.sqrt() / sol_norm.sqrt(), 16, 8));
            ctx.info(CALLER, &msg, 1);
        }
        Ok(())
    }
}
