//! The `GradientVersion` branches of `EdgeElementInfo` (ElemInfo.F90:4200,
//! `Gradient Basis Functions = True`) for the second-order basis of the
//! first kind: the triangle (:4762-4908), the quadrilateral (:5020-5168),
//! the tetrahedron (:5330-5690) and the prism (:6833-7078). Each edge gets a Whitney-type function and a
//! gradient, so that the lowest-order space is a subspace spanned by the
//! first function of every edge. Operation order follows the Fortran.
//!
//! `Phi` / `dPhi` are PElementBase.F90's (`varPhi(i,x)*(1-x**2)/4`), not
//! H1Basis's Horner forms.

use super::{
    d_line_nodal_p_basis, d_tetra_nodal_p_basis, d_triangle_nodal_p_basis, get_edge_map, line_nodal_p_basis,
    square_face_dofs_ordering, tetra_nodal_p_basis, triangle_face_dofs_ordering_2nd, triangle_nodal_p_basis, Mat,
};
use crate::scalar::{d_phi, phi};

fn phi2(x: f64) -> f64 {
    phi(2, x).expect("Phi(2,x)")
}

fn dphi2(x: f64) -> f64 {
    d_phi(2, x).expect("dPhi(2,x)")
}

/// `EdgeWhitneyComponents2D(WorkBasis, WorkCurlBasis, i, j, u, v)`
/// (ElemInfo.F90:8872): `L_j grad L_i`, `L_i grad L_j` and their curls.
fn edge_whitney_2d(i: usize, j: usize, u: f64, v: f64) -> ([[f64; 3]; 2], [[f64; 3]; 2]) {
    let gi = d_triangle_nodal_p_basis(i, u, v);
    let gj = d_triangle_nodal_p_basis(j, u, v);
    let s12 = gj[1] * gi[0];
    let s21 = gj[0] * gi[1];
    let t12 = gi[1] * gj[0];
    let t21 = gi[0] * gj[1];
    let (li, lj) = (triangle_nodal_p_basis(i, u, v), triangle_nodal_p_basis(j, u, v));
    let wb = [[lj * gi[0], lj * gi[1], 0.0], [li * gj[0], li * gj[1], 0.0]];
    let wc = [[0.0, 0.0, s21 - s12], [0.0, 0.0, t21 - t12]];
    (wb, wc)
}

/// `FaceWhitneyComponents2D(WorkBasis, WorkCurlBasis, u, v)`
/// (ElemInfo.F90:8912): `L_j L_k grad L_i` and its two companions.
fn face_whitney_2d(u: f64, v: f64) -> ([[f64; 3]; 3], [[f64; 3]; 3]) {
    let l = |k: usize| triangle_nodal_p_basis(k, u, v);
    let g = |k: usize| d_triangle_nodal_p_basis(k, u, v);
    let mut wb = [[0.0; 3]; 3];
    for c in 0..2 {
        wb[0][c] = l(2) * l(3) * g(1)[c];
        wb[1][c] = l(1) * l(3) * g(2)[c];
        wb[2][c] = l(1) * l(2) * g(3)[c];
    }
    let (gi, gj, gk) = (g(1), g(2), g(3));
    let s12 = (gj[1] * l(3) + l(2) * gk[1]) * gi[0];
    let s21 = (gj[0] * l(3) + l(2) * gk[0]) * gi[1];
    let t12 = (gi[1] * l(3) + l(1) * gk[1]) * gj[0];
    let t21 = (gi[0] * l(3) + l(1) * gk[0]) * gj[1];
    let h12 = (gi[1] * l(2) + l(1) * gj[1]) * gk[0];
    let h21 = (gi[0] * l(2) + l(1) * gj[0]) * gk[1];
    let wc = [[0.0, 0.0, s21 - s12], [0.0, 0.0, t21 - t12], [0.0, 0.0, h21 - h12]];
    (wb, wc)
}

/// The triangle, `SecondOrder .AND. GradVersion`: two functions per edge
/// and two face functions (8 in all).
pub(super) fn tri(u: f64, v: f64, gindexes: &[i64], eb: &mut Mat, cb: &mut Mat) {
    let edofs = 2;
    let fdofs = 2;
    let emap = get_edge_map(3);
    for k in 1..=3 {
        let [i, j] = emap[k - 1];
        let (wb, wc) = edge_whitney_2d(i, j, u, v);
        let (i1, i2) = if gindexes[j - 1] < gindexes[i - 1] { (2, 1) } else { (1, 2) };
        for l in 1..=edofs {
            let (sfun, tfun) = if l == 1 { (-1.0, 1.0) } else { (1.0, 1.0) };
            let r = edofs * (k - 1) + l - 1;
            for c in 0..2 {
                eb[r][c] = sfun * wb[i1 - 1][c] + tfun * wb[i2 - 1][c];
            }
            cb[r][2] = sfun * wc[i1 - 1][2] + tfun * wc[i2 - 1][2];
        }
    }
    let (wb, wc) = face_whitney_2d(u, v);
    let fi = [gindexes[0], gindexes[1], gindexes[2]];
    let (i1, i2, i3) = triangle_face_dofs_ordering_2nd(&fi);
    for l in 1..=fdofs {
        let (sfun, tfun, hfun) = if l == 1 { (1.0, 1.0, -2.0) } else { (1.0, -1.0, 0.0) };
        let r = 3 * edofs + l - 1;
        for c in 0..2 {
            eb[r][c] = sfun * wb[i1 - 1][c] + tfun * wb[i2 - 1][c] + hfun * wb[i3 - 1][c];
        }
        cb[r][2] = sfun * wc[i1 - 1][2] + tfun * wc[i2 - 1][2] + hfun * wc[i3 - 1][2];
    }
}

/// The quadrilateral, `SecondOrder .AND. GradVersion`: two functions per
/// edge and four face functions (12 in all).
pub(super) fn quad(u: f64, v: f64, gindexes: &[i64], eb: &mut Mat, cb: &mut Mat) {
    let edofs = 2;
    let fdofs = 4;
    let emap = get_edge_map(4);
    let mut wb = [[0.0f64; 3]; 4];
    let mut wc = [[0.0f64; 3]; 4];
    for k in 1..=4 {
        let [i, j] = emap[k - 1];
        let i1 = match k {
            1 => {
                wb[0][0] = 0.1e1 / 0.4e1 - v / 0.4e1;
                wc[0][2] = 0.1e1 / 0.4e1;
                wb[1][0] = -1.0 / 6.0f64.sqrt() * dphi2(u) * line_nodal_p_basis(1, v);
                wb[1][1] = -1.0 / 6.0f64.sqrt() * phi2(u) * d_line_nodal_p_basis(1, v);
                wc[1][2] = 0.0;
                1
            }
            2 => {
                wb[0][1] = 0.1e1 / 0.4e1 + u / 0.4e1;
                wc[0][2] = 0.1e1 / 0.4e1;
                wb[1][0] = -1.0 / 6.0f64.sqrt() * phi2(v) * d_line_nodal_p_basis(2, u);
                wb[1][1] = -1.0 / 6.0f64.sqrt() * dphi2(v) * line_nodal_p_basis(2, u);
                wc[1][2] = 0.0;
                2
            }
            3 => {
                wb[0][0] = -0.1e1 / 0.4e1 - v / 0.4e1;
                wc[0][2] = 0.1e1 / 0.4e1;
                wb[1][0] = -1.0 / 6.0f64.sqrt() * dphi2(u) * line_nodal_p_basis(2, v);
                wb[1][1] = -1.0 / 6.0f64.sqrt() * phi2(u) * d_line_nodal_p_basis(2, v);
                wc[1][2] = 0.0;
                1
            }
            _ => {
                wb[0][1] = -0.1e1 / 0.4e1 + u / 0.4e1;
                wc[0][2] = 0.1e1 / 0.4e1;
                wb[1][0] = -1.0 / 6.0f64.sqrt() * phi2(v) * d_line_nodal_p_basis(1, u);
                wb[1][1] = -1.0 / 6.0f64.sqrt() * dphi2(v) * line_nodal_p_basis(1, u);
                wc[1][2] = 0.0;
                2
            }
        };
        if gindexes[j - 1] < gindexes[i - 1] {
            wb[0][i1 - 1] = -wb[0][i1 - 1];
            wc[0][2] = -wc[0][2];
        }
        let r = edofs * (k - 1);
        eb[r][i1 - 1] = wb[0][i1 - 1];
        cb[r][2] = wc[0][2];
        eb[r + 1][0] = wb[1][0];
        eb[r + 1][1] = wb[1][1];
        cb[r + 1][2] = wc[1][2];
    }
    let fi = [gindexes[0], gindexes[1], gindexes[2], gindexes[3]];
    let (i1, i2, d1, d2) = square_face_dofs_ordering(&fi);
    for row in wb.iter_mut() {
        row[0] = 0.0;
        row[1] = 0.0;
    }
    let s23 = (2.0f64 / 3.0).sqrt();
    wb[0][0] = -s23 * phi2(v);
    wc[0][2] = s23 * dphi2(v);
    wb[1][1] = -s23 * phi2(u);
    wc[1][2] = -s23 * dphi2(u);
    wb[2][0] = -1.0 / 2.0 * u * (-2.0) * s23 * phi2(v);
    wc[2][2] = 1.0 / 2.0 * u * (-2.0) * s23 * dphi2(v);
    wb[3][1] = (-2.0) * s23 * phi2(u) * (-1.0 / 2.0) * v;
    wc[3][2] = (-2.0) * s23 * dphi2(u) * (-1.0 / 2.0) * v;
    for l in 1..=fdofs {
        let r = 4 * edofs + l - 1;
        match l {
            1 => {
                let sfun = 1.0;
                for c in 0..2 {
                    eb[r][c] = sfun * d1 * wb[i1 - 1][c];
                }
                cb[r][2] = sfun * d1 * wc[i1 - 1][2];
            }
            2 => {
                let tfun = 1.0;
                for c in 0..2 {
                    eb[r][c] = tfun * d2 * wb[i2 - 1][c];
                }
                cb[r][2] = tfun * d2 * wc[i2 - 1][2];
            }
            3 => {
                let sfun = 1.0;
                for c in 0..2 {
                    eb[r][c] = sfun * wb[2 + i1 - 1][c];
                }
                cb[r][2] = sfun * wc[2 + i1 - 1][2];
            }
            _ => {
                let (sfun, tfun) = (1.0, 1.0);
                for c in 0..2 {
                    eb[r][c] = sfun * wb[2 + i1 - 1][c] + tfun * wb[2 + i2 - 1][c];
                }
                cb[r][2] = 0.0;
            }
        }
    }
}

/// `curl (f grad L)` from `grad f` and `grad L`, as the Fortran forms it:
/// `grad_vec(r,c) = grad f(c) * grad L(r)`, then the differences.
fn curl_of(df: &[f64; 3], gl: &[f64; 3]) -> [f64; 3] {
    let g = |r: usize, c: usize| df[c] * gl[r];
    [g(2, 1) - g(1, 2), g(0, 2) - g(2, 0), g(1, 0) - g(0, 1)]
}

/// The tetrahedron, `SecondOrder .AND. GradVersion` (`UseWForms` is false):
/// two functions per edge and two per face (20 in all).
pub(super) fn tetra(u: f64, v: f64, w: f64, gindexes: &[i64], eb: &mut Mat, cb: &mut Mat) {
    const FACES: [[usize; 3]; 4] = [[2, 1, 3], [1, 2, 4], [2, 3, 4], [3, 1, 4]];
    let (edofs, fdofs) = (2, 2);
    let l: [f64; 4] = std::array::from_fn(|k| tetra_nodal_p_basis(k + 1, u, v, w));
    let d: [[f64; 3]; 4] = std::array::from_fn(|k| d_tetra_nodal_p_basis(k + 1, u, v, w));
    for (k, &[i, j]) in get_edge_map(5).iter().enumerate() {
        let (i, j) = (i - 1, j - 1);
        let wb: [[f64; 3]; 2] = [std::array::from_fn(|c| l[j] * d[i][c]), std::array::from_fn(|c| l[i] * d[j][c])];
        let wc = [curl_of(&d[j], &d[i]), curl_of(&d[i], &d[j])];
        let (i1, i2) = if gindexes[j] < gindexes[i] { (1, 0) } else { (0, 1) };
        for q in 0..edofs {
            let (sfun, tfun) = if q == 0 { (-1.0, 1.0) } else { (1.0, 1.0) };
            let r = edofs * k + q;
            for c in 0..3 {
                eb[r][c] = sfun * wb[i1][c] + tfun * wb[i2][c];
                cb[r][c] = sfun * wc[i1][c] + tfun * wc[i2][c];
            }
        }
    }
    for (k, f) in FACES.iter().enumerate() {
        let [a, b, c0] = f.map(|n| n - 1);
        // `L_p L_q grad L_g` and its curl.
        let part = |p: usize, q: usize, g: usize| -> ([f64; 3], [f64; 3]) {
            let df: [f64; 3] = std::array::from_fn(|c| d[p][c] * l[q] + l[p] * d[q][c]);
            (std::array::from_fn(|c| l[p] * l[q] * d[g][c]), curl_of(&df, &d[g]))
        };
        let w3 = [part(b, c0, a), part(a, c0, b), part(a, b, c0)];
        let (i1, i2, i3) = triangle_face_dofs_ordering_2nd(&[gindexes[a], gindexes[b], gindexes[c0]]);
        for q in 0..fdofs {
            let (sfun, tfun, hfun) = if q == 0 { (1.0, 1.0, -2.0) } else { (1.0, -1.0, 0.0) };
            let r = 6 * edofs + fdofs * k + q;
            for c in 0..3 {
                eb[r][c] = sfun * w3[i1 - 1].0[c] + tfun * w3[i2 - 1].0[c] + hfun * w3[i3 - 1].0[c];
                cb[r][c] = sfun * w3[i1 - 1].1[c] + tfun * w3[i2 - 1].1[c] + hfun * w3[i3 - 1].1[c];
            }
        }
    }
}

/// The prism, `SecondOrder .AND. GradVersion` (`GRADIENT_VERSION_PRISM`):
/// two functions per edge, two per triangular face, four per quadrilateral
/// face and two interior functions (36 in all).
pub(super) fn prism(u: f64, v: f64, w: f64, gindexes: &[i64], eb: &mut Mat, cb: &mut Mat) {
    let edofs = 2;
    let tri_map = get_edge_map(3);
    let emap = get_edge_map(7);
    // EDGES_BOUNDING_TRIANGLE
    for k in 1..=3 {
        let [mut i, mut j] = tri_map[k - 1];
        let (wrk, wrkc) = edge_whitney_2d(i, j, u, v);
        let bfun = triangle_nodal_p_basis(i, u, v) * triangle_nodal_p_basis(j, u, v);
        for q in 1..=2 {
            let (h1, dh1) = if q == 1 {
                (0.5 * (1.0 - w), -0.5)
            } else {
                [i, j] = emap[3 + k - 1];
                (0.5 * (1.0 + w), 0.5)
            };
            let (i1, i2) = if gindexes[j - 1] < gindexes[i - 1] { (2, 1) } else { (1, 2) };
            for l in 1..=edofs {
                let (sfun, tfun) = if l == 1 { (-1.0, 1.0) } else { (1.0, 1.0) };
                let b = [sfun * wrk[i1 - 1][0] + tfun * wrk[i2 - 1][0], sfun * wrk[i1 - 1][1] + tfun * wrk[i2 - 1][1]];
                let curl_b = sfun * wrkc[i1 - 1][2] + tfun * wrkc[i2 - 1][2];
                let r = (q - 1) * 3 * edofs + edofs * (k - 1) + l - 1;
                eb[r][0] = b[0] * h1;
                eb[r][1] = b[1] * h1;
                if l == 1 {
                    cb[r][0] = -b[1] * dh1;
                    cb[r][1] = b[0] * dh1;
                    cb[r][2] = curl_b * h1;
                } else {
                    eb[r][2] = bfun * dh1;
                    cb[r] = [0.0; 3];
                }
            }
        }
    }
    // AXIAL_EDGES
    for k in 1..=3 {
        let [i, j] = emap[6 + k - 1];
        let grad = d_triangle_nodal_p_basis(k, u, v);
        let lk = triangle_nodal_p_basis(k, u, v);
        let mut wb13 = 0.5 * lk;
        let mut wc1 = [0.5 * grad[1], -0.5 * grad[0]];
        let wb2 = [
            -1.0 / 6.0f64.sqrt() * grad[0] * phi2(w),
            -1.0 / 6.0f64.sqrt() * grad[1] * phi2(w),
            -1.0 / 6.0f64.sqrt() * lk * dphi2(w),
        ];
        if gindexes[j - 1] < gindexes[i - 1] {
            wb13 = -wb13;
            wc1 = [-wc1[0], -wc1[1]];
        }
        let r = 6 * edofs + (k - 1) * edofs;
        eb[r][2] = wb13;
        cb[r][0] = wc1[0];
        cb[r][1] = wc1[1];
        eb[r + 1] = wb2;
        cb[r + 1] = [0.0; 3];
    }
    // TRIANGULAR_FACES (k = 3: the two interior functions)
    let fdofs = 2;
    for k in 1..=3 {
        let (wrk, wrkc) = face_whitney_2d(u, v);
        let (h1, dh1) = match k {
            1 => (0.5 * (1.0 - w), -0.5),
            2 => (0.5 * (1.0 + w), 0.5),
            _ => (0.25 * (1.0 - w * w), -0.5 * w),
        };
        let ((i1, i2, i3), c0) = if k == 3 {
            ((1, 2, 3), 9 * edofs + 2 * fdofs + 3 * 4)
        } else {
            let base = if k == 1 { 0 } else { 3 };
            let fi = [gindexes[base], gindexes[base + 1], gindexes[base + 2]];
            (triangle_face_dofs_ordering_2nd(&fi), 9 * edofs + (k - 1) * fdofs)
        };
        for l in 1..=fdofs {
            let (sfun, tfun, hfun) = if l == 1 { (1.0, 1.0, -2.0) } else { (1.0, -1.0, 0.0) };
            let b: [f64; 2] =
                std::array::from_fn(|c| sfun * wrk[i1 - 1][c] + tfun * wrk[i2 - 1][c] + hfun * wrk[i3 - 1][c]);
            let curl_b = sfun * wrkc[i1 - 1][2] + tfun * wrkc[i2 - 1][2] + hfun * wrkc[i3 - 1][2];
            let r = c0 + l - 1;
            eb[r][0] = b[0] * h1;
            eb[r][1] = b[1] * h1;
            cb[r][0] = -b[1] * dh1;
            cb[r][1] = b[0] * dh1;
            cb[r][2] = curl_b * h1;
        }
    }
    // QUAD_FACES_PRISM
    let fdofs = 4;
    let c0 = 9 * edofs + 2 * 2;
    const SQUARE: [[usize; 4]; 3] = [[1, 2, 5, 4], [2, 3, 6, 5], [3, 1, 4, 6]];
    for k in 1..=3 {
        let sq = SQUARE[k - 1];
        let h1 = 1.0 - w * w;
        let dh1 = -2.0 * w;
        let (i, j) = (sq[0], sq[1]);
        let (wrk, wrkc) = edge_whitney_2d(i, j, u, v);
        let mut wb = [[0.0f64; 3]; 4];
        let mut wc = [[0.0f64; 3]; 4];
        for l in 1..=fdofs / 2 {
            let (sfun, tfun) = if l == 1 { (-1.0, 1.0) } else { (1.0, 1.0) };
            let b = [sfun * wrk[0][0] + tfun * wrk[1][0], sfun * wrk[0][1] + tfun * wrk[1][1]];
            let curl_b = sfun * wrkc[0][2] + tfun * wrkc[1][2];
            let r = 2 * (l - 1);
            wb[r][0] = b[0] * h1;
            wb[r][1] = b[1] * h1;
            wc[r][0] = -b[1] * dh1;
            wc[r][1] = b[0] * dh1;
            wc[r][2] = curl_b * h1;
        }
        let gi = d_triangle_nodal_p_basis(i, u, v);
        let gj = d_triangle_nodal_p_basis(j, u, v);
        let (li, lj) = (triangle_nodal_p_basis(i, u, v), triangle_nodal_p_basis(j, u, v));
        let bfun = li * lj;
        wb[1][2] = 2.0 * bfun;
        wc[1][0] = 2.0 * (gi[1] * lj + li * gj[1]);
        wc[1][1] = -2.0 * (gi[0] * lj + li * gj[0]);
        wb[3][2] = dh1 * bfun;
        wc[3][0] = -0.5 * w * 4.0 * (gi[1] * lj + li * gj[1]);
        wc[3][1] = 0.5 * w * 4.0 * (gi[0] * lj + li * gj[0]);
        let fi = [gindexes[sq[0] - 1], gindexes[sq[1] - 1], gindexes[sq[2] - 1], gindexes[sq[3] - 1]];
        let (i1, i2, d1, d2) = square_face_dofs_ordering(&fi);
        let r = c0 + (k - 1) * fdofs;
        for c in 0..3 {
            eb[r][c] = d1 * wb[i1 - 1][c];
            cb[r][c] = d1 * wc[i1 - 1][c];
            eb[r + 1][c] = d2 * wb[i2 - 1][c];
            cb[r + 1][c] = d2 * wc[i2 - 1][c];
            eb[r + 2][c] = wb[2 + i1 - 1][c];
            cb[r + 2][c] = wc[2 + i1 - 1][c];
            eb[r + 3][c] = wb[2 + i1 - 1][c] + wb[2 + i2 - 1][c];
            cb[r + 3][c] = 0.0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The curl of each function against central differences of the
    /// function itself, at an interior point, with mixed global indices.
    fn check(n: usize, f: impl Fn([f64; 3], &mut Mat, &mut Mat), x: [f64; 3]) {
        let h = 1e-6;
        let eval = |p: [f64; 3]| {
            let (mut eb, mut cb) = ([[0.0; 3]; 64], [[0.0; 3]; 64]);
            f(p, &mut eb, &mut cb);
            (eb, cb)
        };
        let (_, cb) = eval(x);
        let d = |k: usize| {
            let (mut a, mut b) = (x, x);
            a[k] += h;
            b[k] -= h;
            let (ea, _) = eval(a);
            let (eb, _) = eval(b);
            (ea, eb)
        };
        let (dx, dy, dz) = (d(0), d(1), d(2));
        for i in 0..n {
            let g = |p: &(Mat, Mat), c: usize| (p.0[i][c] - p.1[i][c]) / (2.0 * h);
            let curl = [g(&dy, 2) - g(&dz, 1), g(&dz, 0) - g(&dx, 2), g(&dx, 1) - g(&dy, 0)];
            for c in 0..3 {
                assert!((curl[c] - cb[i][c]).abs() < 1e-6, "function {} curl {c}: {} vs {}", i + 1, curl[c], cb[i][c]);
            }
        }
    }

    #[test]
    fn gradient_version_curls_match_the_functions() {
        let x = [0.13, 0.31, -0.27];
        check(8, |p, eb, cb| tri(p[0], p[1], &[7, 2, 5], eb, cb), x);
        check(12, |p, eb, cb| quad(p[0], p[1], &[7, 2, 9, 5], eb, cb), x);
        check(20, |p, eb, cb| tetra(p[0], p[1], p[2], &[7, 2, 9, 5], eb, cb), [0.1, 0.5, 0.4]);
        check(36, |p, eb, cb| prism(p[0], p[1], p[2], &[7, 2, 5, 11, 3, 8], eb, cb), x);
    }

    /// The second function of a tetrahedron's edge is a gradient, and
    /// renumbering an edge's ends turns only its Whitney function.
    #[test]
    fn tetra_edge_gradients_and_signs() {
        let at = |g: &[i64]| {
            let (mut eb, mut cb) = ([[0.0; 3]; 64], [[0.0; 3]; 64]);
            tetra(0.1, 0.5, 0.4, g, &mut eb, &mut cb);
            (eb, cb)
        };
        let ((a, curl), (b, _)) = (at(&[1, 2, 3, 4]), at(&[2, 1, 3, 4]));
        assert!((0..6).all(|k| curl[2 * k + 1].iter().all(|c| c.abs() < 1e-15)));
        assert_eq!(a[0].map(|x| -x), b[0]);
        assert_eq!(a[1..12], b[1..12]);
        assert!(a[..20].iter().all(|r| r.iter().any(|v| *v != 0.0)));
        assert!(a[20..].iter().all(|r| r.iter().all(|v| *v == 0.0)));
    }

    #[test]
    fn the_prism_has_36_functions_all_nonzero() {
        let (mut eb, mut cb) = ([[0.0; 3]; 64], [[0.0; 3]; 64]);
        prism(0.1, 0.2, 0.3, &[1, 2, 3, 4, 5, 6], &mut eb, &mut cb);
        assert!(eb[..36].iter().all(|r| r.iter().any(|v| *v != 0.0)));
        assert!(eb[36..].iter().all(|r| r.iter().all(|v| *v == 0.0)));
    }
}
