//! The global matrices of the Nedelec interpolation operator
//! (Interpolation.F90): `NodalToNedelecInterpolation_GlobalMatrix`, which
//! maps a nodal vector field (`3 * vdofs` nodal DOFs) to the DOFs of its
//! H(curl) interpolant, and `NodalGradientToNedelecInterpolation_GlobalMatrix`,
//! which maps a nodal scalar to the H(curl) DOFs of its gradient. The
//! auxiliary space preconditioners (`VectorHelmholtzNodal`,
//! `DCRComplexSolve` as `Prec Solvers`) apply them with
//! `CRS_MatrixVectorMultiply` ([`elmer_sparse::spmv`]) and its transpose
//! ([`elmer_sparse::spmv_transpose`]).
//!
//! Each matrix is built as Elmer's list matrix is: an explicit zero at the
//! last row and column and at the first entry, the entries added in mesh
//! edge order and then in mesh face order (each row is one H(curl) DOF,
//! so no entry is added to twice), the zeros kept, every row sorted by
//! column (`List_toCRSMatrix`).
//!
//! The rows are the H(curl) variable's (`vdofs * (Perm - 1) + dofi`), the
//! columns the nodal variable's. Ported: the lowest-order first-kind
//! basis (one DOF per edge, two per square face: `-quad_face b:2`; the
//! triangular faces have none, as `TEMPORARY FIX FOR TRIANGULAR FACES`
//! skips), serial (the edge and face signs from the local node numbers),
//! no periodic slaves, no `NodalOffset`.

use std::collections::BTreeMap;

use elmer_core::{BasisEval, CsrMatrix, ElementType, NO_DOF};
use elmer_fe::metric::MetricStatus;

/// One mesh edge (`Mesh % Edges(j)`): its `NodeIndexes` (0-based) and the
/// slot of its H(curl) DOF ([`NO_DOF`] outside the H(curl) variable).
#[derive(Clone, Debug)]
pub struct MeshEdge {
    pub nodes: [u32; 2],
    pub slot: u32,
}

/// One square mesh face (`Mesh % Faces(j)` with `BDOFs = 2`): its
/// `NodeIndexes` (0-based) and the slots of its two DOFs.
#[derive(Clone, Debug)]
pub struct MeshQuadFace {
    pub nodes: [u32; 4],
    pub slots: [u32; 2],
}

/// The H(curl) DOFs of the mesh, in `Mesh % Edges` / `Mesh % Faces` order.
#[derive(Clone, Debug, Default)]
pub struct HcurlLayout {
    pub edges: Vec<MeshEdge>,
    pub quad_faces: Vec<MeshQuadFace>,
}

/// `x / SQRT(SUM(x**2))`.
fn unit(t: [f64; 3]) -> [f64; 3] {
    let n = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    [t[0] / n, t[1] / n, t[2] / n]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `0.5 * (a + b)` per coordinate.
fn mid(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
}

/// `ElementInfo` of a 202 line through `x` at each point of its rule:
/// `(s * detJ, Basis, dBasisdx)`.
fn line_points(x: [[f64; 3]; 2], rule: &elmer_fe::GaussRule) -> Result<Vec<(f64, BasisEval)>, String> {
    let def = elmer_fe::element_type(202).map_err(|e| e.to_string())?;
    let mut status = MetricStatus::default();
    let mut out = Vec::with_capacity(rule.s.len());
    for p in 0..rule.s.len() {
        let mut ev = BasisEval::default();
        elmer_fe::element_info(def, &x, [rule.u[p], rule.v[p], rule.w[p]], 3, &mut status, &mut ev).map_err(|e| e.to_string())?;
        out.push((rule.s[p] * ev.det_j, ev));
    }
    Ok(out)
}

/// `sgn`: -1 when the second node has the smaller global index.
fn edge_sign(i1: u32, i2: u32) -> f64 {
    if i2 < i1 {
        -1.0
    } else {
        1.0
    }
}

/// `NodalToNedelecPiMatrix` (first kind): `PiMat(1, 3*(i-1)+k)` as
/// `pi[i][k]`.
pub fn edge_pi(x: [[f64; 3]; 2], nodes: [u32; 2]) -> Result<[[f64; 3]; 2], String> {
    let t = unit(sub(x[1], x[0]));
    let sgn = edge_sign(nodes[0], nodes[1]);
    let rule = elmer_fe::gauss_points(ElementType(202), None).map_err(|e| e.to_string())?;
    let mut pi = [[0.0; 3]; 2];
    for (s, ev) in line_points(x, &rule)? {
        for k in 0..3 {
            for i in 0..2 {
                // SUM(fun * t) with fun = Basis(i) e_k.
                pi[i][k] += s * sgn * (ev.basis[i] * t[k]);
            }
        }
    }
    Ok(pi)
}

/// `NodalGradientToNedelecPiMatrix` (first kind): `PiMat(1, i)`.
pub fn edge_grad_pi(x: [[f64; 3]; 2], nodes: [u32; 2]) -> Result<[f64; 2], String> {
    let t = unit(sub(x[1], x[0]));
    let sgn = edge_sign(nodes[0], nodes[1]);
    let rule = elmer_fe::gauss_points(ElementType(202), None).map_err(|e| e.to_string())?;
    let mut pi = [0.0; 2];
    for (s, ev) in line_points(x, &rule)? {
        for (i, d) in ev.dbasis_dx.iter().enumerate().take(2) {
            pi[i] += s * sgn * (d[0] * t[0] + d[1] * t[1] + d[2] * t[2]);
        }
    }
    Ok(pi)
}

/// The two virtual edges of a square face's DOFs (`EdgeNodes` of
/// `NodalToNedelecPiMatrix_Faces`): from the midpoint of sides 4-1 to
/// that of 2-3, and from that of 1-2 to that of 3-4.
fn virtual_edges(x: &[[f64; 3]; 4]) -> [[[f64; 3]; 2]; 2] {
    [[mid(x[3], x[0]), mid(x[2], x[1])], [mid(x[1], x[0]), mid(x[2], x[3])]]
}

/// `SquareFaceDofsOrdering` of the face's node indices, then `PiMat(1,:) =
/// D1 * Work(I1,:)`, `PiMat(2,:) = D2 * Work(I2,:)`.
fn reorder<const N: usize>(work: [[f64; N]; 2], nodes: [u32; 4]) -> [[f64; N]; 2] {
    let ind: Vec<i64> = nodes.iter().map(|&n| i64::from(n) + 1).collect();
    let (i1, i2, d1, d2) = elmer_fe_hp::edge::square_face_dofs_ordering(&ind);
    [work[i1 - 1].map(|w| d1 * w), work[i2 - 1].map(|w| d2 * w)]
}

/// `NodalToNedelecPiMatrix_Faces` (`BasisDegree = 1`): `PiMat(j,
/// 3*(i-1)+k)` as `pi[j][3*i+k]`.
pub fn face_pi(x: [[f64; 3]; 4], nodes: [u32; 4]) -> Result<[[f64; 12]; 2], String> {
    // GaussPoints(Edge, EdgeBasis = .TRUE.) = EdgeElementGaussPoints(2).
    let rule = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| e.to_string())?;
    let mut work = [[0.0; 12]; 2];
    for (j, e) in virtual_edges(&x).into_iter().enumerate() {
        let t = unit(sub(e[1], e[0]));
        for (s, ev) in line_points(e, &rule)? {
            for i in 0..4 {
                let wrk = match i {
                    0 | 3 => 0.5 * ev.basis[0],
                    _ => 0.5 * ev.basis[1],
                };
                for k in 0..3 {
                    work[j][3 * i + k] += s * (wrk * t[k]);
                }
            }
        }
    }
    Ok(reorder(work, nodes))
}

/// `NodalGradientToNedelecPiMatrix_Faces` (`BasisDegree = 1`): `PiMat(j,
/// i)`, the gradient taken at the face centre (`ElementInfo(Face, Nodes,
/// 0, 0, 0, ...)`).
pub fn face_grad_pi(x: [[f64; 3]; 4], nodes: [u32; 4]) -> Result<[[f64; 4]; 2], String> {
    let def = elmer_fe::element_type(404).map_err(|e| e.to_string())?;
    let mut status = MetricStatus::default();
    let mut g = BasisEval::default();
    elmer_fe::element_info(def, &x, [0.0; 3], 3, &mut status, &mut g).map_err(|e| e.to_string())?;
    let rule = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| e.to_string())?;
    let mut work = [[0.0; 4]; 2];
    for (j, e) in virtual_edges(&x).into_iter().enumerate() {
        let t = unit(sub(e[1], e[0]));
        for (s, _) in line_points(e, &rule)? {
            for i in 0..4 {
                let d = g.dbasis_dx[i];
                work[j][i] += s * (d[0] * t[0] + d[1] * t[1] + d[2] * t[2]);
            }
        }
    }
    Ok(reorder(work, nodes))
}

/// Elmer's list matrix of `nrows x ncols`: the two explicit zeros
/// (`List_AddToMatrixElement(.., SIZE(Vector), SIZE(Nodal), 0)` and at
/// `(1, 1)`), then the entries, each row sorted by column.
struct ListMatrix {
    nrows: usize,
    ncols: usize,
    rows: Vec<BTreeMap<u32, f64>>,
}

impl ListMatrix {
    fn new(nrows: usize, ncols: usize) -> Self {
        let mut m = ListMatrix { nrows, ncols, rows: vec![BTreeMap::new(); nrows] };
        if nrows > 0 && ncols > 0 {
            m.add(nrows - 1, ncols as u32 - 1, 0.0);
            m.add(0, 0, 0.0);
        }
        m
    }

    fn add(&mut self, r: usize, c: u32, v: f64) {
        *self.rows[r].entry(c).or_insert(0.0) += v;
    }

    /// `List_toCRSMatrix`.
    fn into_crs(self) -> CsrMatrix<f64> {
        let mut row_ptr = Vec::with_capacity(self.nrows + 1);
        let (mut col_idx, mut values) = (Vec::new(), Vec::new());
        row_ptr.push(0);
        let mut diag = vec![usize::MAX; self.nrows];
        for (i, r) in self.rows.into_iter().enumerate() {
            for (c, v) in r {
                if c as usize == i {
                    diag[i] = col_idx.len();
                }
                col_idx.push(c);
                values.push(v);
            }
            row_ptr.push(col_idx.len());
        }
        let diag = diag.iter().all(|&d| d != usize::MAX).then_some(diag);
        CsrMatrix { nrows: self.nrows, ncols: self.ncols, row_ptr, col_idx, values, diag }
    }
}

/// The nodal variable's column of node `node`: `NodalPerm(node)` (0-based
/// slot), an error where the node is outside it.
fn nodal_slot(perm: &[u32], node: u32) -> Result<usize, String> {
    match perm.get(node as usize) {
        Some(&s) if s != NO_DOF => Ok(s as usize),
        _ => Err(format!("node {} outside the nodal variable", node + 1)),
    }
}

/// `NodalToNedelecInterpolation_GlobalMatrix(Mesh, NodalVar, VectorElementVar,
/// GlobalPiMat, cdim = 3)`: `nrows = SIZE(VectorElementVar % Values)`,
/// `ncols = SIZE(NodalVar % Values)`, `vdofs` the H(curl) variable's DOFs
/// (1 or 2), the nodal one holding `3 * vdofs`, `coord` the mesh nodes and
/// `nodal_perm` the nodal variable's perm (0-based slots).
pub fn nodal_to_nedelec(
    layout: &HcurlLayout,
    coord: &dyn Fn(u32) -> [f64; 3],
    nodal_perm: &[u32],
    vdofs: usize,
    nrows: usize,
    ncols: usize,
) -> Result<CsrMatrix<f64>, String> {
    if vdofs != 1 && vdofs != 2 {
        return Err("H(curl) variable has to consist of either 1 (real) or 2 (complex) components!".into());
    }
    let mut m = ListMatrix::new(nrows, ncols);
    let v = vdofs as u32;
    for e in &layout.edges {
        let pi = edge_pi([coord(e.nodes[0]), coord(e.nodes[1])], e.nodes)?;
        let k1 = nodal_slot(nodal_perm, e.nodes[0])? as u32;
        let k2 = nodal_slot(nodal_perm, e.nodes[1])? as u32;
        if e.slot == NO_DOF {
            continue;
        }
        for dofi in 0..v {
            let k0 = (v * e.slot + dofi) as usize;
            for i in 0..3u32 {
                m.add(k0, 3 * v * k1 + v * i + dofi, pi[0][i as usize]);
                m.add(k0, 3 * v * k2 + v * i + dofi, pi[1][i as usize]);
            }
        }
    }
    for f in &layout.quad_faces {
        let x = f.nodes.map(coord);
        let pi = face_pi(x, f.nodes)?;
        for dofi in 0..v {
            for (j, &s) in f.slots.iter().enumerate() {
                if s == NO_DOF {
                    continue;
                }
                let k0 = (v * s + dofi) as usize;
                for (i, &n) in f.nodes.iter().enumerate() {
                    let k1 = nodal_slot(nodal_perm, n)? as u32;
                    for k in 0..3u32 {
                        m.add(k0, 3 * v * k1 + v * k + dofi, pi[j][3 * i + k as usize]);
                    }
                }
            }
        }
    }
    Ok(m.into_crs())
}

/// `NodalGradientToNedelecInterpolation_GlobalMatrix(Mesh, NodalVar,
/// VectorElementVar, GlobalPiMat)`: `ndofs` the nodal variable's DOFs,
/// equal to `vdofs` (the `dim * vdofs` form is not ported). Elmer does
/// not skip an edge outside the H(curl) variable here; such an edge is
/// an error.
pub fn nodal_gradient_to_nedelec(
    layout: &HcurlLayout,
    coord: &dyn Fn(u32) -> [f64; 3],
    nodal_perm: &[u32],
    vdofs: usize,
    ndofs: usize,
    nrows: usize,
    ncols: usize,
) -> Result<CsrMatrix<f64>, String> {
    if ndofs != vdofs {
        return Err("a nodal variable of other than the H(curl) variable's DOF count".into());
    }
    let mut m = ListMatrix::new(nrows, ncols);
    let (v, nd) = (vdofs as u32, ndofs as u32);
    for e in &layout.edges {
        let pi = edge_grad_pi([coord(e.nodes[0]), coord(e.nodes[1])], e.nodes)?;
        if e.slot == NO_DOF {
            return Err(format!("edge {}-{} outside the H(curl) variable", e.nodes[0] + 1, e.nodes[1] + 1));
        }
        for dof in 0..v {
            for (i, &n) in e.nodes.iter().enumerate() {
                let l = nd * nodal_slot(nodal_perm, n)? as u32 + dof;
                m.add((v * e.slot + dof) as usize, l, pi[i]);
            }
        }
    }
    for f in &layout.quad_faces {
        let pi = face_grad_pi(f.nodes.map(coord), f.nodes)?;
        for dof in 0..v {
            for (p, &s) in f.slots.iter().enumerate() {
                if s == NO_DOF {
                    return Err("a face DOF outside the H(curl) variable".into());
                }
                for (i, &n) in f.nodes.iter().enumerate() {
                    let l = nd * nodal_slot(nodal_perm, n)? as u32 + dof;
                    m.add((v * s + dof) as usize, l, pi[p][i]);
                }
            }
        }
    }
    Ok(m.into_crs())
}

/// The [`HcurlLayout`] of a solver of the lowest-order first-kind Piola
/// basis without nodal DOFs (`n:0 e:1 -quad b:2 -brick b:3 -quad_face
/// b:2`, VectorHelmholtzSolver_Init0): each bulk element's slots hold its
/// edges, then its faces (two DOFs per square face), then its bubbles.
/// Every bulk element of the mesh is visited, so the edges and faces are
/// all of `Mesh % Edges` / `Mesh % Faces`.
pub fn hcurl_layout(
    n_bulk: usize,
    code: &dyn Fn(usize) -> u16,
    dofs: &dyn elmer_solver::SolverDofs,
) -> Result<HcurlLayout, String> {
    let mut edges: BTreeMap<u32, MeshEdge> = BTreeMap::new();
    let mut faces: BTreeMap<u32, MeshQuadFace> = BTreeMap::new();
    let mut slots = Vec::new();
    for i in 0..n_bulk {
        let e = elmer_core::ElemId(i as u32);
        match code(i) {
            504 | 706 | 808 => {}
            c => return Err(format!("element type {c}")),
        }
        let el_edges = dofs.element_edges(e).ok_or("a mesh without edges")?;
        let el_faces = dofs.element_faces(e).unwrap_or_default();
        dofs.element_slots(e, &mut slots);
        let nf: usize = el_faces.iter().map(|(_, n)| if n.len() == 4 { 2 } else { 0 }).sum();
        if slots.len() < el_edges.len() + nf {
            return Err(format!("element {} has {} DOFs for {} edges", i + 1, slots.len(), el_edges.len()));
        }
        for (l, (g, nodes)) in el_edges.iter().enumerate() {
            edges.entry(*g).or_insert(MeshEdge { nodes: *nodes, slot: slots[l] });
        }
        let mut off = el_edges.len();
        for (g, nodes) in &el_faces {
            if nodes.len() != 4 {
                continue;
            }
            faces.entry(*g).or_insert(MeshQuadFace { nodes: [nodes[0], nodes[1], nodes[2], nodes[3]], slots: [slots[off], slots[off + 1]] });
            off += 2;
        }
    }
    Ok(HcurlLayout { edges: edges.into_values().collect(), quad_faces: faces.into_values().collect() })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-14 * (1.0 + b.abs())
    }

    /// The edge DOF of a constant field `c` is `c . (x_hi - x_lo)`
    /// (oriented from the smaller global index), split evenly between
    /// the two nodes; the gradient of `phi = c . x` gives the same.
    #[test]
    fn an_edge_takes_the_tangential_integral() {
        let x = [[0.0, 0.0, 0.0], [1.0, 2.0, 2.0]];
        let pi = edge_pi(x, [7, 3]).unwrap();
        // sgn = -1: from node 3 (second) to node 7 (first).
        let c = [0.5, -1.0, 2.0];
        let dof: f64 = (0..3).map(|k| (pi[0][k] + pi[1][k]) * c[k]).sum();
        assert!(close(dof, -(0.5 - 2.0 + 4.0)), "{dof}");
        assert!(close(pi[0][1], pi[1][1]) && close(pi[0][1], -(2.0 / 3.0) * 3.0 / 2.0));
        let g = edge_grad_pi(x, [7, 3]).unwrap();
        let phi = |p: [f64; 3]| c[0] * p[0] + c[1] * p[1] + c[2] * p[2];
        assert!(close(g[0] * phi(x[0]) + g[1] * phi(x[1]), dof));
    }

    /// A unit square face in the z = 1 plane: the face DOFs of a constant
    /// field are its components along the two virtual edges (scaled by
    /// their length, signs and order from SquareFaceDofsOrdering), and the
    /// gradient form agrees on `phi = c . x`.
    #[test]
    fn a_square_face_takes_its_virtual_edges() {
        let x = [[0.0, 0.0, 1.0], [2.0, 0.0, 1.0], [2.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let nodes = [0, 1, 2, 3];
        let pi = face_pi(x, nodes).unwrap();
        let c = [0.5, -1.0, 2.0];
        let dof = |j: usize| (0..4).map(|i| (0..3).map(|k| pi[j][3 * i + k] * c[k]).sum::<f64>()).sum::<f64>();
        // Indices 1 2 3 4: I1 = 1, I2 = 2, both signs +1; the first virtual
        // edge runs along x (length 2), the second along y (length 1).
        assert!(close(dof(0), 2.0 * 0.5), "{}", dof(0));
        assert!(close(dof(1), -1.0), "{}", dof(1));
        let g = face_grad_pi(x, nodes).unwrap();
        let phi = |p: [f64; 3]| c[0] * p[0] + c[1] * p[1] + c[2] * p[2];
        for (j, gj) in g.iter().enumerate() {
            let gd: f64 = (0..4).map(|i| gj[i] * phi(x[i])).sum();
            assert!(close(gd, dof(j)), "{j}: {gd} {}", dof(j));
        }
    }

    /// The list matrix keeps its explicit zeros (the last row and column,
    /// the first entry) and sorts each row.
    #[test]
    fn the_list_matrix_keeps_its_corner_zeros() {
        let mut m = ListMatrix::new(3, 5);
        m.add(1, 4, 2.0);
        m.add(1, 0, 1.0);
        let a = m.into_crs();
        assert_eq!(a.row_ptr, vec![0, 1, 3, 4]);
        assert_eq!(a.col_idx, vec![0, 0, 4, 4]);
        assert_eq!(a.values, vec![0.0, 1.0, 2.0, 0.0]);
    }
}
