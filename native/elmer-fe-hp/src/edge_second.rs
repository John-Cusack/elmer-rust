//! `EdgeElementInfo`'s Nedelec basis of the second kind (`SecondFamily`,
//! Sun, Lee and Cendes) of degree 2 on the p reference triangle and
//! tetrahedron, before the Piola transformation: three DOFs per edge (the
//! Whitney form, a gradient, a weighted gradient) and three per face
//! (ElemInfo.F90:4761-4858 for triangles, :5330-5458 and :5565-5703 for
//! tetrahedra, with `UseWForms = .FALSE.`). Expression order follows the
//! Fortran.

use super::{d_tetra_nodal_p_basis, d_triangle_nodal_p_basis, tetra_nodal_p_basis, triangle_nodal_p_basis, EdgeEval};

/// `TriangleFaceDofsOrdering2nd(I1, I2, I3, Ind)` (ElemInfo.F90): the
/// positions (0-based) of the face's nodes in increasing global index.
fn face_dofs_ordering_2nd(ind: [i64; 3]) -> [usize; 3] {
    let mut i1 = if ind[0] < ind[1] { 0 } else { 1 };
    if ind[i1] > ind[2] {
        i1 = 2;
    }
    match i1 {
        0 => {
            if ind[2] > ind[1] {
                [0, 1, 2]
            } else {
                [0, 2, 1]
            }
        }
        1 => {
            if ind[2] > ind[0] {
                [1, 0, 2]
            } else {
                [1, 2, 0]
            }
        }
        _ => {
            if ind[1] > ind[0] {
                [2, 0, 1]
            } else {
                [2, 1, 0]
            }
        }
    }
}

/// The edge loop's `sfun`/`tfun` of DOF `l` (1..3) and, for `l = 3`, their
/// gradients (ElemInfo.F90:5408-5423).
struct EdgeWeights<const D: usize> {
    w: [f64; 2],
    grad: [[f64; D]; 2],
}

impl<const D: usize> EdgeWeights<D> {
    fn coeffs(&self, l: usize, i1: usize, i2: usize) -> (f64, f64, [f64; D], [f64; D]) {
        match l {
            1 => (-1.0, 1.0, [0.0; D], [0.0; D]),
            2 => (1.0, 1.0, [0.0; D], [0.0; D]),
            _ => (-self.w[i1], self.w[i2], self.grad[i1].map(|g| -g), self.grad[i2]),
        }
    }
}

/// The face DOFs' `sfun`, `tfun`, `hfun` (ElemInfo.F90:5565-5598).
const FACE_FUNS: [[f64; 3]; 3] = [[1.0, 1.0, -2.0], [1.0, -1.0, 0.0], [1.0, 1.0, 1.0]];

/// Degree-2 second-kind basis of the p reference triangle: 12 functions
/// (`EdgeBasis(:,1:2)`, `CurlBasis(:,3)`).
pub(super) fn triangle(u: f64, v: f64, g: &[i64]) -> EdgeEval {
    const EDOFS: usize = 3;
    let edge_map = [[1usize, 2], [2, 3], [3, 1]];
    let basis: [f64; 3] = std::array::from_fn(|q| triangle_nodal_p_basis(q + 1, u, v));
    let dl: [[f64; 3]; 3] = std::array::from_fn(|q| d_triangle_nodal_p_basis(q + 1, u, v));
    let mut eb = vec![[0.0f64; 3]; 12];
    let mut cb = vec![[0.0f64; 3]; 12];
    for (k, &[i, j]) in edge_map.iter().enumerate() {
        // EdgeWhitneyComponents2D(WorkBasis, WorkCurlBasis, i, j, u, v)
        let (gi, gj) = (dl[i - 1], dl[j - 1]);
        let gs12 = gj[1] * gi[0];
        let gs21 = gj[0] * gi[1];
        let gt12 = gi[1] * gj[0];
        let gt21 = gi[0] * gj[1];
        let (bi, bj) = (triangle_nodal_p_basis(i, u, v), triangle_nodal_p_basis(j, u, v));
        let wb = [[bj * gi[0], bj * gi[1]], [bi * gj[0], bi * gj[1]]];
        let wc = [gs21 - gs12, gt21 - gt12];
        let wt = EdgeWeights::<2> {
            w: [2.0 * basis[i - 1] - basis[j - 1], 2.0 * basis[j - 1] - basis[i - 1]],
            grad: [
                std::array::from_fn(|c| 2.0 * dl[i - 1][c] - dl[j - 1][c]),
                std::array::from_fn(|c| 2.0 * dl[j - 1][c] - dl[i - 1][c]),
            ],
        };
        let (i1, i2) = if g[j - 1] < g[i - 1] { (1, 0) } else { (0, 1) };
        for l in 1..=EDOFS {
            let (sfun, tfun, gsf, gtf) = wt.coeffs(l, i1, i2);
            let r = EDOFS * k + l - 1;
            for c in 0..2 {
                eb[r][c] = sfun * wb[i1][c] + tfun * wb[i2][c];
            }
            cb[r][2] = sfun * wc[i1] + tfun * wc[i2];
            if l > 2 {
                cb[r][2] = cb[r][2] + gsf[0] * wb[i1][1] + gtf[0] * wb[i2][1] - gsf[1] * wb[i1][0] - gtf[1] * wb[i2][0];
            }
        }
    }
    // FaceWhitneyComponents2D(WorkBasis, WorkCurlBasis, u, v)
    let b = basis;
    let (gi, gj, gk) = (dl[0], dl[1], dl[2]);
    let wb = [
        [b[1] * b[2] * gi[0], b[1] * b[2] * gi[1]],
        [b[0] * b[2] * gj[0], b[0] * b[2] * gj[1]],
        [b[0] * b[1] * gk[0], b[0] * b[1] * gk[1]],
    ];
    let gs12 = (gj[1] * b[2] + b[1] * gk[1]) * gi[0];
    let gs21 = (gj[0] * b[2] + b[1] * gk[0]) * gi[1];
    let gt12 = (gi[1] * b[2] + b[0] * gk[1]) * gj[0];
    let gt21 = (gi[0] * b[2] + b[0] * gk[0]) * gj[1];
    let gh12 = (gi[1] * b[1] + b[0] * gj[1]) * gk[0];
    let gh21 = (gi[0] * b[1] + b[0] * gj[0]) * gk[1];
    let wc = [gs21 - gs12, gt21 - gt12, gh21 - gh12];
    let [i1, i2, i3] = face_dofs_ordering_2nd([g[0], g[1], g[2]]);
    for (l, [sfun, tfun, hfun]) in FACE_FUNS.iter().enumerate() {
        let r = 3 * EDOFS + l;
        for c in 0..2 {
            eb[r][c] = sfun * wb[i1][c] + tfun * wb[i2][c] + hfun * wb[i3][c];
        }
        cb[r][2] = sfun * wc[i1] + tfun * wc[i2] + hfun * wc[i3];
    }
    EdgeEval { dofs: 12, det: 1.0, edge: eb, curl: cb }
}

/// `grad_svec(a,b) - ...`: the curl `(g(3,2)-g(2,3), g(1,3)-g(3,1),
/// g(2,1)-g(1,2))` of a field whose gradient is `g`.
fn curl_of(g: &[[f64; 3]; 3]) -> [f64; 3] {
    [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]]
}

/// Degree-2 second-kind basis of the p reference tetrahedron: 30
/// functions (6 edges x 3, then 4 faces x 3).
pub(super) fn tetra(u: f64, v: f64, w: f64, g: &[i64]) -> EdgeEval {
    const EDOFS: usize = 3;
    const FDOFS: usize = 3;
    let edge_map = [[1usize, 2], [2, 3], [3, 1], [1, 4], [2, 4], [3, 4]];
    let basis: [f64; 4] = std::array::from_fn(|q| tetra_nodal_p_basis(q + 1, u, v, w));
    let dl: [[f64; 3]; 4] = std::array::from_fn(|q| d_tetra_nodal_p_basis(q + 1, u, v, w));
    let mut eb = vec![[0.0f64; 3]; 30];
    let mut cb = vec![[0.0f64; 3]; 30];
    for (k, &[i, j]) in edge_map.iter().enumerate() {
        let (di, dj) = (dl[i - 1], dl[j - 1]);
        let tvec: [f64; 3] = std::array::from_fn(|c| basis[i - 1] * dj[c]);
        let svec: [f64; 3] = std::array::from_fn(|c| basis[j - 1] * di[c]);
        // grad_svec(a,b) = dLBasisdx(j,b) * dLBasisdx(i,a); grad_tvec with i, j swapped.
        let gs: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| dj[b] * di[a]));
        let gt: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| di[b] * dj[a]));
        let wb = [svec, tvec];
        let wc = [curl_of(&gs), curl_of(&gt)];
        let wt = EdgeWeights::<3> {
            w: [2.0 * basis[i - 1] - basis[j - 1], 2.0 * basis[j - 1] - basis[i - 1]],
            grad: [std::array::from_fn(|c| 2.0 * di[c] - dj[c]), std::array::from_fn(|c| 2.0 * dj[c] - di[c])],
        };
        let (i1, i2) = if g[j - 1] < g[i - 1] { (1, 0) } else { (0, 1) };
        for l in 1..=EDOFS {
            let (sfun, tfun, gsf, gtf) = wt.coeffs(l, i1, i2);
            let r = EDOFS * k + l - 1;
            for c in 0..3 {
                eb[r][c] = sfun * wb[i1][c] + tfun * wb[i2][c];
                cb[r][c] = sfun * wc[i1][c] + tfun * wc[i2][c];
            }
            if l > 2 {
                let (a, b) = (wb[i1], wb[i2]);
                cb[r][0] = cb[r][0] + gsf[1] * a[2] + gtf[1] * b[2] - gsf[2] * a[1] - gtf[2] * b[1];
                cb[r][1] = cb[r][1] + gsf[2] * a[0] + gtf[2] * b[0] - gsf[0] * a[2] - gtf[0] * b[2];
                cb[r][2] = cb[r][2] + gsf[0] * a[1] + gtf[0] * b[1] - gsf[1] * a[0] - gtf[1] * b[0];
            }
        }
    }
    let face_map = [[2usize, 1, 3], [1, 2, 4], [2, 3, 4], [3, 1, 4]];
    for (k, map) in face_map.iter().enumerate() {
        let (n1, n2, n3) = (map[0] - 1, map[1] - 1, map[2] - 1);
        let (b1, b2, b3) = (basis[n1], basis[n2], basis[n3]);
        let (d1, d2, d3) = (dl[n1], dl[n2], dl[n3]);
        let wb: [[f64; 3]; 3] = [
            std::array::from_fn(|c| b2 * b3 * d1[c]),
            std::array::from_fn(|c| b1 * b3 * d2[c]),
            std::array::from_fn(|c| b1 * b2 * d3[c]),
        ];
        let gs: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| (d2[b] * b3 + b2 * d3[b]) * d1[a]));
        let gt: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| (d1[b] * b3 + b1 * d3[b]) * d2[a]));
        let gh: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| (d1[b] * b2 + b1 * d2[b]) * d3[a]));
        let wc = [curl_of(&gs), curl_of(&gt), curl_of(&gh)];
        let [i1, i2, i3] = face_dofs_ordering_2nd(map.map(|q| g[q - 1]));
        for (l, [sfun, tfun, hfun]) in FACE_FUNS.iter().enumerate() {
            let r = 6 * EDOFS + FDOFS * k + l;
            for c in 0..3 {
                eb[r][c] = sfun * wb[i1][c] + tfun * wb[i2][c] + hfun * wb[i3][c];
                cb[r][c] = sfun * wc[i1][c] + tfun * wc[i2][c] + hfun * wc[i3][c];
            }
        }
    }
    EdgeEval { dofs: 30, det: 1.0, edge: eb, curl: cb }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_ordering_sorts_by_global_index() {
        assert_eq!(face_dofs_ordering_2nd([5, 7, 9]), [0, 1, 2]);
        assert_eq!(face_dofs_ordering_2nd([9, 7, 5]), [2, 1, 0]);
        assert_eq!(face_dofs_ordering_2nd([7, 5, 9]), [1, 0, 2]);
        assert_eq!(face_dofs_ordering_2nd([7, 9, 5]), [2, 0, 1]);
    }

    #[test]
    fn tetra_edge_tangential_moments() {
        // The first DOF of each edge is the Whitney form: its tangential
        // component integrates to +-1 along its own edge and 0 elsewhere.
        let g = [1i64, 2, 3, 4];
        let v: [[f64; 3]; 4] = [
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, f64::sqrt(3.0), 0.0],
            [0.0, 1.0 / f64::sqrt(3.0), 2.0 * f64::sqrt(2.0 / 3.0)],
        ];
        let edges = [[0usize, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
        for (k, &[a, b]) in edges.iter().enumerate() {
            let t: [f64; 3] = std::array::from_fn(|c| v[b][c] - v[a][c]);
            let mut s = 0.0;
            for q in 0..8 {
                let x = (q as f64 + 0.5) / 8.0;
                let p: [f64; 3] = std::array::from_fn(|c| v[a][c] + x * t[c]);
                let ev = tetra(p[0], p[1], p[2], &g);
                s += (0..3).map(|c| ev.edge[3 * k][c] * t[c]).sum::<f64>() / 8.0;
            }
            assert!((s.abs() - 1.0).abs() < 1e-12, "edge {k}: {s}");
        }
    }
}
