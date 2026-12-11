//! `Lagrange Element Degree` of the VTU output (VtuOutputSolver.F90 `LagN`):
//! p fields written on order-`LagN` Lagrange cells.
//!
//! * `GetLagrangeIndexes` (MeshBasics.F90): each bulk element's Lagrange
//!   points are its corners, then `LagN - 1` points per edge numbered from
//!   the global edge (reversed when the orientations do not match, with
//!   the Fortran's own test), then the interior points. The points used by
//!   bulk elements are numbered in that global order (`GenerateSavePermutation`).
//! * `HierarchicPToLagrange` (PElementVisual.F90:51): the VTK point tables
//!   in the p reference element, where the p solution is evaluated with the
//!   element's p basis.
//! * `p2LagrangeSwapper` (SolverBasics.F90): element by element, each point
//!   takes the value of the last element that visits it. Coordinates go
//!   through the same swapper with the p definitions of the first p solver;
//!   only their nodal values are known, so they are bilinear (linear) maps.
//!
//! Only 2D meshes (triangles and quadrilaterals, boundary lines), 3D meshes
//! of tetrahedra and prisms up to degree 4 and hexahedra up to degree 3
//! (boundary quadrilaterals and triangles), and nodal p fields of a p solver
//! are supported; pyramids are refused. In 3D the face points come from the
//! global faces (`VTKTetraFaceMap`, `GetWedgeFaceMap`, `BrickFaceOrdering`,
//! `LagrangeQuadFacePermutation`, `LagrangeTriFacePermutation`).

use std::sync::Arc;

use elmer_core::{BasisEval, ElemId, ElementRef, ElementType, FieldKind, FieldRef, FieldSource, MeshView, NO_DOF};
use elmer_solver::{SolverDofs, SolverError, VarHandle, VariableStore};

const CALLER: &str = "VtuOutputSolver";
const MAX_DEGREE: usize = 8;

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("VTU output: Lagrange Element Degree with {what}"))
}

/// `NodesOnEdge`: `k - 1` points from corner `a` to corner `b` of `corners`,
/// by repeated steps of `2/k` along the unit direction.
fn nodes_on_edge(corners: &[(f64, f64)], a: usize, b: usize, k: usize, out: &mut Vec<(f64, f64)>) {
    let mut r = [corners[b].0 - corners[a].0, corners[b].1 - corners[a].1];
    let len = (r[0] * r[0] + r[1] * r[1]).sqrt();
    r = [r[0] / len, r[1] / len];
    let delta = 2.0 / k as f64;
    let (mut ut, mut vt) = corners[a];
    for _ in 1..k {
        ut += delta * r[0];
        vt += delta * r[1];
        out.push((ut, vt));
    }
}

/// `GetTriangleEdgeMap` / `GetQuadEdgeMap` (PElementMaps.F90), 0-based:
/// the p-element edge directions (quad edges 3 and 4 run 4 -> 3 and 1 -> 4).
const TRI_EDGES: [(usize, usize); 3] = [(0, 1), (1, 2), (2, 0)];
const QUAD_EDGES: [(usize, usize); 4] = [(0, 1), (1, 2), (3, 2), (0, 3)];

/// `VTKTriangleU/V(k, :)`: corners, edge points, interior points.
fn triangle_points(k: usize) -> Vec<(f64, f64)> {
    let s3 = 3.0f64.sqrt();
    let corners = [(-1.0, 0.0), (1.0, 0.0), (0.0, s3)];
    let mut p = corners.to_vec();
    for (a, b) in TRI_EDGES {
        nodes_on_edge(&corners, a, b, k, &mut p);
    }
    if k == 3 {
        p.push((0.0, s3 / 3.0));
    } else if k >= 4 {
        let inner = triangle_points(k - 3);
        let f = (k as f64 - 3.0) / k as f64;
        let vt = s3 / k as f64;
        for &(u, v) in &inner {
            p.push((f * u, vt + f * v));
        }
    }
    p
}

/// `VTKQuadU/V(k, :)`: corners, edge points, the interior grid row by row.
fn quad_points(k: usize) -> Vec<(f64, f64)> {
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let mut p = corners.to_vec();
    for (a, b) in QUAD_EDGES {
        nodes_on_edge(&corners, a, b, k, &mut p);
    }
    let delta = 2.0 / k as f64;
    let mut vt = -1.0;
    for _ in 1..k {
        vt += delta;
        let mut ut = -1.0;
        for _ in 1..k {
            ut += delta;
            p.push((ut, vt));
        }
    }
    p
}

/// `LagrangeDOFCount`: (points per edge, per face, interior points) of a
/// family; 0 for the families not ported. A prism's face count is its
/// quadrilaterals'.
fn dof_count(family: u16, lag_n: usize) -> (usize, usize, usize) {
    let m = lag_n - 1;
    match family {
        2 => (0, 0, m),
        3 => (m, 0, m * m.saturating_sub(1) / 2),
        4 => (m, 0, m * m),
        5 => (m, m * m.saturating_sub(1) / 2, m * m.saturating_sub(1) * m.saturating_sub(2) / 6),
        7 => (m, m * m, m * m.saturating_sub(1) / 2 * m),
        8 => (m, m * m, m * m * m),
        _ => (0, 0, 0),
    }
}

/// The corners of a family.
fn n_corners(family: u16) -> usize {
    match family {
        5..=7 => family as usize - 1,
        _ => family as usize,
    }
}

/// `GetTetraEdgeMap` (PElementMaps.F90:654), 0-based, the third edge the
/// other way round as VTK has it (MeshBasics.F90:8440, PElementVisual.F90:291).
const TETRA_EDGES: [(usize, usize); 6] = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
/// `VTKTetraFaceMap`, 0-based.
const VTK_TETRA_FACES: [[usize; 3]; 4] = [[0, 1, 3], [2, 3, 1], [0, 3, 2], [0, 2, 1]];
/// Elmer's face of each VTK face, 0-based (MeshBasics.F90:8533).
const TETRA_FACE_ORDERING: [usize; 4] = [1, 2, 3, 0];
/// `GetWedgeEdgeMap` (PElementMaps.F90:692), 0-based.
const WEDGE_EDGES: [(usize, usize); 9] = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)];
/// `GetWedgeFaceMap` (PElementMaps.F90:703), 0-based: the two triangles,
/// then the three quadrilaterals.
const WEDGE_TRI_FACES: [[usize; 3]; 2] = [[0, 1, 2], [3, 4, 5]];
const WEDGE_QUAD_FACES: [[usize; 4]; 3] = [[0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]];
/// `MAX_TETRA_DEGREE`, `MAX_PRISM_DEGREE` (PElementVisual.F90:70-75).
const MAX_SIMPLEX_DEGREE: usize = 4;
/// `GetBrickEdgeMap` (PElementMaps.F90), 0-based.
const BRICK_EDGES: [(usize, usize); 12] =
    [(0, 1), (1, 2), (3, 2), (0, 3), (4, 5), (5, 6), (7, 6), (4, 7), (0, 4), (1, 5), (2, 6), (3, 7)];
/// `VTKBrickFaceMap`, 0-based: VTK's faces -x, +x, -y, +y, -z, +z.
const VTK_BRICK_FACES: [[usize; 4]; 6] =
    [[0, 3, 7, 4], [1, 2, 6, 5], [0, 1, 5, 4], [3, 2, 6, 7], [0, 1, 2, 3], [4, 5, 6, 7]];
/// `BrickFaceOrdering`, 0-based: Elmer's face of each VTK face.
const BRICK_FACE_ORDERING: [usize; 6] = [5, 3, 2, 4, 0, 1];
/// The largest degree on hexahedra: `ElementType` codes count at most 99
/// nodes, so degree 4 (125 points, code 8125) is not representable.
const MAX_BRICK_DEGREE: usize = 3;

/// The `k`th brick edge in the Lagrange order: from degree 3 on, VTK
/// cell 72 lists edges 11 and 12 the other way round from cell 29.
fn brick_edge(k: usize, lag_n: usize) -> usize {
    match k {
        10 if lag_n > 2 => 11,
        11 if lag_n > 2 => 10,
        _ => k,
    }
}

/// `NodesOnEdge` with `NodesW`.
fn nodes_on_edge3(corners: &[[f64; 3]], a: usize, b: usize, k: usize, out: &mut Vec<[f64; 3]>) {
    let mut r = [0.0; 3];
    for c in 0..3 {
        r[c] = corners[b][c] - corners[a][c];
    }
    let len = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    for x in r.iter_mut() {
        *x /= len;
    }
    let delta = 2.0 / k as f64;
    let mut t = corners[a];
    for _ in 1..k {
        for c in 0..3 {
            t[c] += delta * r[c];
        }
        out.push(t);
    }
}

/// The interior points `inner` of a lower dimensional cell, mapped onto the
/// face `face` of `corners` with the nodal p basis `n`.
fn face_points<const N: usize>(
    corners: &[[f64; 3]],
    face: [usize; N],
    inner: &[(f64, f64)],
    n: impl Fn(f64, f64) -> [f64; N],
    out: &mut Vec<[f64; 3]>,
) {
    for &(u, v) in inner {
        let n = n(u, v);
        let mut x = [0.0; 3];
        for t in 0..N {
            for c in 0..3 {
                x[c] += n[t] * corners[face[t]][c];
            }
        }
        out.push(x);
    }
}

/// [`face_points`] with `QuadNodalPBasis`.
fn quad_face_points(corners: &[[f64; 3]], face: [usize; 4], inner: &[(f64, f64)], out: &mut Vec<[f64; 3]>) {
    let n = |u: f64, v: f64| {
        [
            (1.0 - u) * (1.0 - v) / 4.0,
            (1.0 + u) * (1.0 - v) / 4.0,
            (1.0 + u) * (1.0 + v) / 4.0,
            (1.0 - u) * (1.0 + v) / 4.0,
        ]
    };
    face_points(corners, face, inner, n, out);
}

/// [`face_points`] with `TriangleNodalPBasis` (PElementBase.F90:1493).
fn tri_face_points(corners: &[[f64; 3]], face: [usize; 3], inner: &[(f64, f64)], out: &mut Vec<[f64; 3]>) {
    let s3 = 3.0f64.sqrt();
    face_points(corners, face, inner, |u, v| [(1.0 - u - v / s3) / 2.0, (1.0 + u - v / s3) / 2.0, v / s3], out);
}

/// `VTKTetraU/V/W(k, :)` (PElementVisual.F90:272-358), `k <= 4`: corners,
/// edge points, the face interiors mapped from the triangle's, and the
/// centre at degree 4.
fn tetra_points(k: usize) -> Vec<[f64; 3]> {
    let s3 = 3.0f64.sqrt();
    let corners = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, s3, 0.0], [0.0, 1.0 / s3, 2.0 * (2.0f64 / 3.0).sqrt()]];
    let mut p = corners.to_vec();
    for (a, b) in TETRA_EDGES {
        nodes_on_edge3(&corners, a, b, k, &mut p);
    }
    let tri = triangle_points(k);
    for face in VTK_TETRA_FACES {
        tri_face_points(&corners, face, &tri[3 * k..], &mut p);
    }
    if k == 4 {
        p.push(std::array::from_fn(|c| corners.iter().map(|x| x[c]).sum::<f64>() / 4.0));
    }
    p
}

/// `VTKPrismU/V/W(k, :)` (PElementVisual.F90:420-522), `k <= 4`: corners,
/// edge points, the interiors of the triangular then of the quadrilateral
/// faces, and layers of the triangle's interior at the line's interior
/// heights.
fn prism_points(k: usize) -> Vec<[f64; 3]> {
    let s3 = 3.0f64.sqrt();
    let corners = [[-1.0, 0.0, -1.0], [1.0, 0.0, -1.0], [0.0, s3, -1.0], [-1.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, s3, 1.0]];
    let mut p = corners.to_vec();
    for (a, b) in WEDGE_EDGES {
        nodes_on_edge3(&corners, a, b, k, &mut p);
    }
    let (tri, quad) = (triangle_points(k), quad_points(k));
    let inner = &tri[3 * k..];
    for face in WEDGE_TRI_FACES {
        tri_face_points(&corners, face, inner, &mut p);
    }
    for face in WEDGE_QUAD_FACES {
        quad_face_points(&corners, face, &quad[4 * k..], &mut p);
    }
    let delta = 2.0 / k as f64;
    let mut w = -1.0;
    for _ in 1..k {
        w += delta;
        p.extend(inner.iter().map(|&(u, v)| [u, v, w]));
    }
    p
}

/// `VTKBrickU/V/W(k, :)`: corners, edge points, the face interiors mapped
/// from the quadrilateral's interior points, then the interior: the
/// centre at degree 2, else layers of the quadrilateral's interior at the
/// line's interior heights.
fn brick_points(k: usize) -> Vec<[f64; 3]> {
    let corners: [[f64; 3]; 8] = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];
    let mut p = corners.to_vec();
    for e in 0..12 {
        let (a, b) = BRICK_EDGES[brick_edge(e, k)];
        nodes_on_edge3(&corners, a, b, k, &mut p);
    }
    let quad = quad_points(k);
    let inner = &quad[4 * k..];
    for face in VTK_BRICK_FACES {
        quad_face_points(&corners, face, inner, &mut p);
    }
    if k == 2 {
        p.push([0.0, 0.0, 0.0]);
    } else {
        // `VTKLineU(k, 2 + i)`.
        let delta = 2.0 / k as f64;
        let mut w = -1.0;
        for _ in 1..k {
            w += delta;
            for &(u, v) in inner {
                p.push([u, v, w]);
            }
        }
    }
    p
}

/// `LagrangeQuadFacePermutation`: the 1-based order in which a face's
/// `(p-1)^2` interior points are listed for the face corners `f`.
fn quad_face_perm(f: [u32; 4], p: usize) -> Vec<usize> {
    if p == 2 {
        return vec![1];
    }
    let q = p - 1;
    let n = q * q;
    let min = (0..4).min_by_key(|&i| f[i]).unwrap_or(0);
    let mut perm = vec![0; n];
    for i in 1..=q {
        let i0 = (i - 1) * q;
        for j in 1..=q {
            perm[i0 + j - 1] = match min {
                0 if f[3] < f[1] => i + (j - 1) * q,
                0 => i0 + j,
                1 if f[2] < f[0] => p - i + (j - 1) * q,
                1 => i0 + p - j,
                2 if f[3] < f[1] => n + 1 - (i0 + j),
                2 => n + 1 - i - (j - 1) * q,
                _ if f[0] < f[2] => n - p + 1 + i - (j - 1) * q,
                _ => n - i * q + j,
            };
        }
    }
    perm
}

/// `LagrangeTriFacePermutation`: as [`quad_face_perm`] for a triangular
/// face (degrees 3 and 4).
fn tri_face_perm(f: [u32; 3], p: usize) -> Result<Vec<usize>, SolverError> {
    Ok(match p {
        3 => vec![1],
        4 => {
            let min = (0..3).min_by_key(|&i| f[i]).unwrap_or(0);
            match min {
                0 if f[2] < f[1] => vec![1, 3, 2],
                0 => vec![1, 2, 3],
                1 if f[2] < f[0] => vec![2, 3, 1],
                1 => vec![2, 1, 3],
                _ if f[0] < f[1] => vec![3, 1, 2],
                _ => vec![3, 2, 1],
            }
        }
        _ => {
            return Err(SolverError::fatal(
                "LagrangeTriFacePermutation",
                "For triangular faces Lagrange Element Degree < 5 supported currently",
            ))
        }
    })
}

/// The Lagrange points of the bulk mesh.
pub(crate) struct LagrangeMesh<'a> {
    base: &'a dyn MeshView,
    /// Per element (bulk, then boundary), its points (compact, 0-based).
    elems: Vec<Vec<u32>>,
    etypes: Vec<ElementType>,
    coords: Vec<[f64; 3]>,
}

impl MeshView for LagrangeMesh<'_> {
    fn dim(&self) -> usize {
        self.base.dim()
    }
    fn n_nodes(&self) -> usize {
        self.coords.len()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.coords[node as usize]
    }
    fn n_bulk(&self) -> usize {
        self.base.n_bulk()
    }
    fn n_boundary(&self) -> usize {
        self.base.n_boundary()
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let mut el = self.base.element(e);
        if let Some(nodes) = self.elems.get(e.0 as usize) {
            el.etype = self.etypes[e.0 as usize];
            el.nodes = nodes;
        }
        el
    }
}

/// The saved fields on the Lagrange points (no permutation).
pub(crate) struct LagrangeFields<'a> {
    inner: &'a dyn FieldSource,
    fields: Vec<(String, usize, Vec<f64>)>,
}

impl FieldSource for LagrangeFields<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        self.fields
            .iter()
            .map(|(name, dofs, values)| FieldRef { name, kind: FieldKind::Nodal, dofs: *dofs, perm: None, values })
            .collect()
    }
    fn time(&self) -> f64 {
        self.inner.time()
    }
    fn step(&self) -> usize {
        self.inner.step()
    }
}

/// Indexes and point tables shared by the swaps of one write.
struct Layout {
    lag_n: usize,
    /// `GetLagrangeIndexes` of each bulk element, compact 0-based.
    elems: Vec<Vec<u32>>,
    n_points: usize,
    tri: Vec<(f64, f64)>,
    quad: Vec<(f64, f64)>,
    tetra: Vec<[f64; 3]>,
    prism: Vec<[f64; 3]>,
    brick: Vec<[f64; 3]>,
}

fn layout(mesh: &dyn MeshView, pdofs: &dyn SolverDofs, lag_n: usize) -> Result<Layout, SolverError> {
    if lag_n > MAX_DEGREE {
        return Err(SolverError::fatal("HierarchicPToLagrange", "Lagrange Element Degree exceeds the supported maximum"));
    }
    let nb = mesh.n_bulk();
    let dim = mesh.dim();
    let (mut nedge_max, mut nface_max, mut nelem_max) = (0, 0, 0);
    for e in 0..nb {
        let fam = mesh.element(ElemId(e as u32)).etype.0 / 100;
        let ok = match dim {
            2 => fam == 3 || fam == 4,
            3 => matches!(fam, 5 | 7 | 8),
            _ => false,
        };
        if !ok {
            return Err(unsupported("elements other than 2D triangles and quadrilaterals or 3D tetrahedra, prisms and hexahedra"));
        }
        if matches!(fam, 5 | 7) && lag_n > MAX_SIMPLEX_DEGREE {
            let what = if fam == 5 { "tetrahedra" } else { "prisms" };
            return Err(SolverError::fatal(
                "HierarchicPToLagrange",
                format!("Lagrange Element Degree ({what}) exceeds the supported maximum"),
            ));
        }
        if fam == 8 && lag_n > MAX_BRICK_DEGREE {
            return Err(unsupported("a degree above 3 on hexahedra (more than 99 points per cell)"));
        }
        let (ne, nf, ni) = dof_count(fam, lag_n);
        nedge_max = nedge_max.max(ne);
        nface_max = nface_max.max(nf);
        nelem_max = nelem_max.max(ni);
    }
    let n_nodes = mesh.n_nodes();
    let edges_active = (0..nb).any(|e| pdofs.element_edges(ElemId(e as u32)).is_some());
    let faces_active = pdofs.n_faces() > 0;
    let n_edges = pdofs.n_edges();
    let n_faces = pdofs.n_faces();
    // `Indexes(l)` of edge `(g, [e1, e2])` traversed from local corner `a`
    // to `b` of `nodes`: its `nedge` points, reversed when the orientations
    // do not match.
    let edge_points = |ix: &mut Vec<usize>, nodes: &[u32], (a, b): (usize, usize), (g, [e1, e2]): (u32, [u32; 2]), nedge: usize| {
        let matches = if e2 < e1 { e1 == nodes[b] } else { e1 == nodes[a] };
        let at = |j: usize| n_nodes + nedge_max * g as usize + j;
        if matches {
            ix.extend((1..=nedge).map(at));
        } else {
            ix.extend((1..=nedge).rev().map(at));
        }
    };
    let mut global = Vec::with_capacity(nb);
    for e in 0..nb {
        let el = mesh.element(ElemId(e as u32));
        let fam = el.etype.0 / 100;
        // A p tetrahedron's nodes are in the p order (`ConvertToACTetra`).
        let nodes = pdofs.element_nodes(ElemId(e as u32));
        // 1-based indexes, as the Fortran.
        let mut ix: Vec<usize> = nodes[..n_corners(fam)].iter().map(|&n| n as usize + 1).collect();
        let mut n0 = n_nodes;
        let (nedge, _, nelem) = dof_count(fam, lag_n);
        if edges_active {
            let edges = pdofs.element_edges(ElemId(e as u32)).ok_or_else(|| unsupported("an element without edges"))?;
            let map: &[(usize, usize)] = match fam {
                3 => &TRI_EDGES,
                4 => &QUAD_EDGES,
                5 => &TETRA_EDGES,
                7 => &WEDGE_EDGES,
                _ => &BRICK_EDGES,
            };
            for i in 0..map.len() {
                let f = if fam == 8 { brick_edge(i, lag_n) } else { i };
                edge_points(&mut ix, &nodes, map[f], edges[f], nedge);
            }
            n0 += n_edges * nedge_max;
        }
        if faces_active {
            if fam >= 5 {
                let faces = pdofs.element_faces(ElemId(e as u32)).ok_or_else(|| unsupported("an element without faces"))?;
                // The points of Elmer's face `f`, listed for its corners.
                let mut face = |f: usize, perm: Vec<usize>, count: usize| {
                    let g = faces[f].0 as usize;
                    ix.extend(perm[..count].iter().map(|&j| n0 + nface_max * g + j));
                };
                let (tri, quad) = (dof_count(3, lag_n).2, dof_count(4, lag_n).2);
                match fam {
                    // Elmer asks for the permutation even without face points:
                    // its Fatal of a degree 2 tetrahedron with faces stands.
                    5 => {
                        for (i, vtk) in VTK_TETRA_FACES.iter().enumerate() {
                            face(TETRA_FACE_ORDERING[i], tri_face_perm(vtk.map(|t| nodes[t]), lag_n)?, tri);
                        }
                    }
                    7 => {
                        if tri > 0 {
                            for (f, c) in WEDGE_TRI_FACES.iter().enumerate() {
                                face(f, tri_face_perm(c.map(|t| nodes[t]), lag_n)?, tri);
                            }
                        }
                        if quad > 0 {
                            for (f, c) in WEDGE_QUAD_FACES.iter().enumerate() {
                                face(2 + f, quad_face_perm(c.map(|t| nodes[t]), lag_n), quad);
                            }
                        }
                    }
                    _ => {
                        for (i, vtk) in VTK_BRICK_FACES.iter().enumerate() {
                            face(BRICK_FACE_ORDERING[i], quad_face_perm(vtk.map(|t| nodes[t]), lag_n), quad);
                        }
                    }
                }
            }
            n0 += n_faces * nface_max;
        }
        ix.extend((1..=nelem).map(|j| n0 + nelem_max * e + j));
        global.push(ix);
    }
    // `DgPerm`: the indexes of the bulk elements, numbered in index order.
    let size = global.iter().flatten().copied().max().unwrap_or(0) + 1;
    let mut dg = vec![0u32; size];
    for &i in global.iter().flatten() {
        dg[i] = 1;
    }
    let mut m = 0u32;
    for d in dg.iter_mut() {
        if *d > 0 {
            m += 1;
            *d = m;
        }
    }
    for e in nb..nb + mesh.n_boundary() {
        let id = ElemId(e as u32);
        let el = mesh.element(id);
        let fam = el.etype.0 / 100;
        // The nodes are in the p order (`AssignLocalNumber`).
        let nodes = pdofs.element_nodes(id);
        let mut ix: Vec<usize> = Vec::new();
        match fam {
            // Boundary lines (`ElemDim == 1` with `BoundaryInfo`): the
            // corners, then the parent's edge points (`Find_Edge`) in the
            // line's direction.
            2 => {
                ix.extend(nodes[..2].iter().map(|&n| n as usize + 1));
                if edges_active {
                    if let Some(parent) = el.parents[0].or(el.parents[1]) {
                        let edges = pdofs.element_edges(parent).ok_or_else(|| unsupported("a parent without edges"))?;
                        let edge = *edges
                            .iter()
                            .find(|(_, en)| (en[0] == nodes[0] && en[1] == nodes[1]) || (en[0] == nodes[1] && en[1] == nodes[0]))
                            .ok_or_else(|| SolverError::fatal(CALLER, "boundary line is not an edge of its parent"))?;
                        edge_points(&mut ix, &nodes, (0, 1), edge, lag_n - 1);
                    }
                }
            }
            // Boundary faces of a 3D mesh: the corners, the points of the
            // element's own edges, then those of the parent's face
            // (`Find_Face`), permuted to the element's corners.
            3 | 4 if dim == 3 => {
                let nc = fam as usize;
                ix.extend(nodes[..nc].iter().map(|&n| n as usize + 1));
                let mut n0 = n_nodes;
                if edges_active {
                    let edges = pdofs.element_edges(id).ok_or_else(|| unsupported("a boundary face without edges"))?;
                    let map: &[(usize, usize)] = if fam == 3 { &TRI_EDGES } else { &QUAD_EDGES };
                    let (nedge, _, _) = dof_count(fam, lag_n);
                    for (i, &ab) in map.iter().enumerate() {
                        edge_points(&mut ix, &nodes, ab, edges[i], nedge);
                    }
                    n0 += n_edges * nedge_max;
                }
                let parent = el.parents[0].or(el.parents[1]);
                if let (true, Some(parent)) = (faces_active, parent) {
                    let mut want = nodes[..nc].to_vec();
                    want.sort_unstable();
                    let faces = pdofs.element_faces(parent).ok_or_else(|| unsupported("a parent without faces"))?;
                    let g = faces
                        .iter()
                        .find(|(_, fnodes)| {
                            let mut have = fnodes[..fnodes.len().min(nc)].to_vec();
                            have.sort_unstable();
                            have == want
                        })
                        .ok_or_else(|| SolverError::fatal(CALLER, "boundary face is not a face of its parent"))?
                        .0 as usize;
                    let (_, _, nelem) = dof_count(fam, lag_n);
                    if nelem >= 1 {
                        let perm = if fam == 4 {
                            quad_face_perm([nodes[0], nodes[1], nodes[2], nodes[3]], lag_n)
                        } else {
                            tri_face_perm([nodes[0], nodes[1], nodes[2]], lag_n)?
                        };
                        ix.extend(perm[..nelem].iter().map(|&j| n0 + nface_max * g + j));
                    }
                }
            }
            _ => return Err(unsupported("boundary elements other than lines (2D) or faces (3D)")),
        }
        global.push(ix);
    }
    let elems = global
        .into_iter()
        .map(|ix| {
            ix.into_iter()
                .map(|i| match dg.get(i) {
                    Some(&d) if d > 0 => Ok(d - 1),
                    _ => Err(SolverError::fatal(CALLER, "a boundary Lagrange point outside the bulk points")),
                })
                .collect()
        })
        .collect::<Result<Vec<Vec<u32>>, _>>()?;
    let has = |fam: u16| (0..nb).any(|e| mesh.element(ElemId(e as u32)).etype.0 / 100 == fam);
    let solid = |fam: u16, points: fn(usize) -> Vec<[f64; 3]>| if has(fam) { points(lag_n) } else { Vec::new() };
    Ok(Layout {
        lag_n,
        elems,
        n_points: m as usize,
        tri: triangle_points(lag_n),
        quad: quad_points(lag_n),
        tetra: solid(5, tetra_points),
        prism: solid(7, prism_points),
        brick: solid(8, brick_points),
    })
}

/// Where the p solution of one field lives.
enum Source<'s> {
    /// A field of a p solver: element slots and `dofs` components per slot.
    P { dofs_of: &'s dyn SolverDofs, values: &'s [f64], perm: bool },
    /// A field of a solver without p elements: `HierarchicPToLagrange`
    /// returns zeros.
    NotP { perm: Option<&'s [u32]> },
    /// The coordinates: node values, zero for the other p dofs.
    Coord { dofs_of: &'s dyn SolverDofs, axis: usize },
}

/// `p2LagrangeSwapper` of one `dofs`-component field.
fn swap(mesh: &dyn MeshView, lay: &Layout, src: &Source<'_>, dofs: usize) -> Result<Vec<f64>, SolverError> {
    let mut out = vec![0.0; dofs * lay.n_points];
    // `pSol` keeps the entries a smaller element does not overwrite.
    let mut psol: Vec<f64> = Vec::new();
    let mut slots = Vec::new();
    let mut eval = BasisEval::default();
    for e in 0..mesh.n_bulk() {
        let id = ElemId(e as u32);
        let el = mesh.element(id);
        let fam = el.etype.0 / 100;
        let nc = n_corners(fam);
        let pts: Vec<[f64; 3]> = match fam {
            3 => lay.tri.iter().map(|&(u, v)| [u, v, 0.0]).collect(),
            4 => lay.quad.iter().map(|&(u, v)| [u, v, 0.0]).collect(),
            5 => lay.tetra.clone(),
            7 => lay.prism.clone(),
            _ => lay.brick.clone(),
        };
        let mut lsol = vec![0.0; dofs * pts.len()];
        let dofs_of = match src {
            Source::NotP { perm } => {
                if let Some(p) = perm {
                    if el.nodes[..nc].iter().any(|&n| p.get(n as usize).is_none_or(|&s| s == NO_DOF)) {
                        continue;
                    }
                }
                None
            }
            Source::P { dofs_of, values, perm } => {
                dofs_of.element_slots(id, &mut slots);
                if *perm && slots[..nc].contains(&NO_DOF) {
                    continue;
                }
                if psol.len() < dofs * slots.len() {
                    psol.resize(dofs * slots.len(), 0.0);
                }
                for (i, &s) in slots.iter().enumerate() {
                    for k in 0..dofs {
                        psol[dofs * i + k] = if s == NO_DOF { 0.0 } else { values[dofs * s as usize + k] };
                    }
                }
                Some(*dofs_of)
            }
            Source::Coord { dofs_of, axis } => {
                dofs_of.element_slots(id, &mut slots);
                if psol.len() < slots.len() {
                    psol.resize(slots.len(), 0.0);
                }
                let nodes = dofs_of.element_nodes(id);
                for i in 0..slots.len() {
                    psol[i] = if i < nodes.len() { mesh.coord(nodes[i])[*axis] } else { 0.0 };
                }
                Some(*dofs_of)
            }
        };
        if let Some(d) = dofs_of.filter(|d| d.is_p_element(id)) {
            if lay.lag_n == 1 {
                lsol[..dofs * nc].copy_from_slice(&psol[..dofs * nc]);
            } else {
                let basis = d.element_basis(id).map_err(|err| SolverError::fatal(CALLER, err))?;
                let nodes = d.element_nodes(id);
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&n| mesh.coord(n)).collect();
                for (t, &uvw) in pts.iter().enumerate() {
                    basis.eval(el.etype, &xyz, uvw, &mut eval).map_err(|err| SolverError::fatal(CALLER, err))?;
                    let nd = eval.basis.len();
                    if psol.len() < dofs * nd {
                        psol.resize(dofs * nd, 0.0);
                    }
                    for k in 0..dofs {
                        let mut s = 0.0;
                        for (i, b) in eval.basis.iter().enumerate() {
                            s += b * psol[dofs * i + k];
                        }
                        lsol[dofs * t + k] = s;
                    }
                }
            }
        }
        for (i, &j) in lay.elems[e].iter().enumerate().take(pts.len()) {
            out[dofs * j as usize..dofs * (j as usize + 1)].copy_from_slice(&lsol[dofs * i..dofs * (i + 1)]);
        }
    }
    Ok(out)
}

/// The p solver of each variable, and the first one (`PDefsSolver`).
fn owners(sim: &elmer_solver::Simulation) -> Vec<(elmer_solver::VarId, Option<Arc<dyn SolverDofs>>)> {
    sim.slots
        .iter()
        .enumerate()
        .filter_map(|(ix, s)| Some((s.variable?, sim.slot_dofs(ix))))
        .collect()
}

/// The Lagrange mesh and fields of one write of `fields`' requested names.
pub(crate) fn build<'a>(
    sim: &'a elmer_solver::Simulation,
    mesh: &'a dyn MeshView,
    store: &'a VariableStore,
    fields: &'a dyn FieldSource,
    opts: &elmer_vtu::VtuOptions,
) -> Result<(LagrangeMesh<'a>, LagrangeFields<'a>), SolverError> {
    let owners = owners(sim);
    let is_p = |d: &Arc<dyn SolverDofs>| (0..mesh.n_bulk()).any(|e| d.is_p_element(ElemId(e as u32)));
    let pdefs = owners
        .iter()
        .find_map(|(_, d)| d.as_ref().filter(|d| is_p(d)))
        .ok_or_else(|| unsupported("no p solver"))?;
    let lay = layout(mesh, pdefs.as_ref(), opts.lagrange_degree)?;

    let mut coords = vec![[0.0; 3]; lay.n_points];
    for axis in 0..3 {
        let c = swap(mesh, &lay, &Source::Coord { dofs_of: pdefs.as_ref(), axis }, 1)?;
        for (p, x) in coords.iter_mut().zip(c) {
            p[axis] = x;
        }
    }

    // The requested names, or their `name k` components.
    let wanted = |name: &str| {
        let name = name.trim();
        opts.scalar_fields.iter().chain(&opts.vector_fields).any(|w| {
            let w = w.trim();
            w.eq_ignore_ascii_case(name)
                || name
                    .rsplit_once(' ')
                    .is_some_and(|(b, k)| b.trim().eq_ignore_ascii_case(w) && matches!(k, "1" | "2" | "3"))
        })
    };
    let mut out = Vec::new();
    for f in fields.fields() {
        if !wanted(f.name) {
            continue;
        }
        if f.kind != FieldKind::Nodal {
            return Err(unsupported(&format!("the non-nodal field {}", f.name)));
        }
        let parent = match store.resolve(f.name) {
            Some(VarHandle::Primary(id)) | Some(VarHandle::Component { parent: id, .. }) => id,
            None => return Err(unsupported(&format!("the field {} without a variable", f.name))),
        };
        // `FromVar % Solver`: the solver of the primary variable, or for an
        // exported variable the solver whose permutation it shares.
        let shares = |v: elmer_solver::VarId| {
            let (a, b) = (store.by_id(v).perm.as_ref(), store.by_id(parent).perm.as_ref());
            matches!((a, b), (Some(a), Some(b)) if Arc::ptr_eq(a, b))
        };
        let owner = owners
            .iter()
            .find(|(v, _)| *v == parent)
            .or_else(|| owners.iter().find(|(v, _)| shares(*v)))
            .map(|(_, d)| d.as_ref());
        let src = match owner {
            Some(Some(d)) => Source::P { dofs_of: d.as_ref(), values: f.values, perm: f.perm.is_some() },
            Some(None) => Source::NotP { perm: f.perm },
            None => return Err(unsupported(&format!("the field {} of no solver", f.name))),
        };
        let values = swap(mesh, &lay, &src, f.dofs)?;
        out.push((f.name.to_string(), f.dofs, values));
    }
    let etypes = lay
        .elems
        .iter()
        .enumerate()
        .map(|(e, ix)| {
            let fam = mesh.element(ElemId(e as u32)).etype.0 / 100;
            let n = ix.len() as u16;
            // `j = 100 * (code / 100) + n` (1000 * .. above 100 nodes).
            ElementType(if n > 100 { 1000 * fam + n } else { 100 * fam + n })
        })
        .collect();
    let lmesh = LagrangeMesh { base: mesh, elems: lay.elems, etypes, coords };
    Ok((lmesh, LagrangeFields { inner: fields, fields: out }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Point counts of `VTKTriangleU` / `VTKQuadU` (`TriangleNodeCounts`,
    /// `QuadNodeCounts`): the full Lagrange triangle and quadrilateral.
    #[test]
    fn point_tables_have_the_lagrange_counts() {
        for k in 1..=MAX_DEGREE {
            assert_eq!(triangle_points(k).len(), (k + 1) * (k + 2) / 2, "triangle {k}");
            assert_eq!(quad_points(k).len(), (k + 1) * (k + 1), "quad {k}");
            let (ne, _, ni) = dof_count(3, k);
            assert_eq!(3 + 3 * ne + ni, (k + 1) * (k + 2) / 2);
            let (ne, _, ni) = dof_count(4, k);
            assert_eq!(4 + 4 * ne + ni, (k + 1) * (k + 1));
            let (ne, nf, ni) = dof_count(8, k);
            assert_eq!(brick_points(k).len(), 8 + 12 * ne + 6 * nf + ni, "brick {k}");
            assert_eq!(brick_points(k).len(), (k + 1).pow(3));
        }
        // Degree 3's interior point is the centroid; degree 4's interior is
        // the degree-1 corners scaled by 1/4 and lifted by sqrt(3)/4.
        assert_eq!(triangle_points(3)[9], (0.0, 3.0f64.sqrt() / 3.0));
        let t4 = triangle_points(4);
        assert_eq!(t4[12], (-0.25, 3.0f64.sqrt() / 4.0));
    }

    /// VTK's triquadratic hexahedron (cell 29): edge midpoints in Elmer's
    /// edge order, the face centres -x, +x, -y, +y, -z, +z, the centre.
    #[test]
    fn degree_two_brick_is_vtk_cell_29() {
        let p = brick_points(2);
        assert_eq!(p[8], [0.0, -1.0, -1.0]);
        assert_eq!(p[10], [0.0, 1.0, -1.0]);
        assert_eq!(p[18], [1.0, 1.0, 0.0]);
        assert_eq!(p[19], [-1.0, 1.0, 0.0]);
        assert_eq!(p[20], [-1.0, 0.0, 0.0]);
        assert_eq!(p[23], [0.0, 1.0, 0.0]);
        assert_eq!(p[25], [0.0, 0.0, 1.0]);
        assert_eq!(p[26], [0.0, 0.0, 0.0]);
        // Degree 3 (cell 72) swaps the last two vertical edges.
        let p = brick_points(3);
        assert_eq!(p[8 + 2 * 10][..2], [-1.0, 1.0]);
        assert_eq!(p[8 + 2 * 11][..2], [1.0, 1.0]);
    }

    /// The tetrahedron's and the prism's tables have the Lagrange counts
    /// (`TetraNodeCounts`, `PrismNodeCounts`), agree with `LagrangeDOFCount`
    /// and hold distinct points.
    #[test]
    fn simplex_tables_have_the_lagrange_counts() {
        for k in 1..=MAX_SIMPLEX_DEGREE {
            let (t, p) = (tetra_points(k), prism_points(k));
            assert_eq!(t.len(), (k + 1) * (k + 2) * (k + 3) / 6, "tetra {k}");
            assert_eq!(p.len(), (k + 1) * (k + 2) / 2 * (k + 1), "prism {k}");
            let (ne, nf, ni) = dof_count(5, k);
            assert_eq!(t.len(), 4 + 6 * ne + 4 * nf + ni);
            let (ne, nf, ni) = dof_count(7, k);
            assert_eq!(p.len(), 6 + 9 * ne + 2 * dof_count(3, k).2 + 3 * nf + ni);
            for pts in [t, p] {
                for (i, a) in pts.iter().enumerate() {
                    for b in &pts[..i] {
                        assert!((0..3).any(|c| (a[c] - b[c]).abs() > 1e-6), "degree {k}: a repeated point {a:?}");
                    }
                }
            }
        }
    }

    /// Degree 2: the prism's edge midpoints, then the centres of its
    /// quadrilaterals; the tetrahedron has edge midpoints only.
    #[test]
    fn degree_two_prism_and_tetra() {
        let s3 = 3.0f64.sqrt();
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|c| (a[c] - b[c]).abs() < 1e-14);
        let p = prism_points(2);
        assert_eq!(p.len(), 18);
        assert!(near(p[6], [0.0, 0.0, -1.0]));
        assert!(near(p[8], [-0.5, s3 / 2.0, -1.0]));
        assert!(near(p[14], [0.0, s3, 0.0]));
        assert!(near(p[15], [0.0, 0.0, 0.0]));
        assert!(near(p[16], [0.5, s3 / 2.0, 0.0]));
        assert!(near(p[17], [-0.5, s3 / 2.0, 0.0]));
        let t = tetra_points(2);
        assert_eq!(t.len(), 10);
        assert!(near(t[6], [-0.5, s3 / 2.0, 0.0]));
    }

    /// `LagrangeQuadFacePermutation` gives a permutation for every corner
    /// order.
    #[test]
    fn face_permutations_are_permutations() {
        for p in 2..=4 {
            let n = (p - 1) * (p - 1);
            for f in [[1, 2, 3, 4], [2, 1, 4, 3], [3, 4, 1, 2], [4, 3, 2, 1], [1, 4, 3, 2], [2, 3, 4, 1], [3, 2, 1, 4], [4, 1, 2, 3]] {
                let mut q = quad_face_perm(f, p);
                q.sort_unstable();
                assert_eq!(q, (1..=n).collect::<Vec<_>>(), "{f:?} {p}");
            }
        }
    }
}
