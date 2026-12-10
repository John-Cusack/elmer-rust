//! PElementBase.F90's scalar H1 p functions, one function at one point:
//! `FooPBasis(.., u, v, w)` and `dFooPBasis` together as `foo(..) ->
//! (value, gradient)`. These are the reference the `H1BasisEvaluation`
//! test compares the vectorised `H1Basis.F90` routines (the rest of this
//! crate) against.
//!
//! Every expression keeps the Fortran's operation order. Gradients of 2D
//! functions have a zero third component. `None` is a degree beyond the
//! ported `varPhi` / `Phi` / `LegendreP` cases (2-9, 2-9, 0-10).

// Index loops mirror the Fortran's.
#![allow(clippy::needless_range_loop)]

use crate::scalar::{d_phi, d_var_phi, phi, var_phi};
use crate::scalar_tetra::{d_legendre_p, legendre_p};

/// A value and its reference gradient.
pub type ValGrad = (f64, [f64; 3]);

fn g2(g: [f64; 2]) -> [f64; 3] {
    [g[0], g[1], 0.0]
}

/// `LineBubblePBasis(i, u, invert)` and `dLineBubblePBasis`
/// (PElementBase.F90:193, :238): `Phi` and `dPhi` at `-u` when inverted.
pub fn line_bubble(i: usize, u: f64, invert: bool) -> Option<ValGrad> {
    let (v, d, _) = crate::scalar::line_bubble(i, u, invert)?;
    Some((v, [d, 0.0, 0.0]))
}

/// `TriangleNodalPBasis(node, u, v)` and `dTriangleNodalPBasis`
/// (PElementBase.F90:1493, :1556).
pub fn triangle_nodal(node: usize, u: f64, v: f64) -> ValGrad {
    let s3 = 3f64.sqrt();
    match node {
        1 => ((1.0 - u - v / s3) / 2.0, [-1.0 / 2.0, -s3 / 6.0, 0.0]),
        2 => ((1.0 + u - v / s3) / 2.0, [1.0 / 2.0, -s3 / 6.0, 0.0]),
        _ => (v / s3, [0.0, s3 / 3.0, 0.0]),
    }
}

/// `TriangleEdgePBasis(edge, i, u, v, invert)` and `dTriangleEdgePBasis`
/// (PElementBase.F90:1660, :1740).
pub fn triangle_edge(edge: usize, i: usize, u: f64, v: f64, invert: bool) -> Option<ValGrad> {
    let (val, g) = crate::scalar::triangle_edge(edge, i, u, v, invert)?;
    Some((val, g2(g)))
}

/// `TriangleBubblePBasis(i, j, u, v)` and `dTriangleBubblePBasis` without
/// `localNumbers` (PElementBase.F90:1948, :2023).
pub fn triangle_bubble(i: usize, j: usize, u: f64, v: f64) -> ValGrad {
    let (val, g) = crate::scalar::triangle_bubble(i, j, u, v);
    (val, g2(g))
}

/// `TriangleEBubblePBasis(i, j, u, v, localNumbers)` and
/// `dTriangleEBubblePBasis` (PElementBase.F90:1994, :2176).
pub fn triangle_e_bubble(i: usize, j: usize, u: f64, v: f64, local: [usize; 3]) -> Option<ValGrad> {
    let (la, dla) = triangle_nodal(local[0], u, v);
    let (lb, dlb) = triangle_nodal(local[1], u, v);
    let (lc, dlc) = triangle_nodal(local[2], u, v);
    let legi = legendre_p(i, lb - la)?;
    let legj = legendre_p(j, 2.0 * lc - 1.0)?;
    let value = la * lb * lc * legi * legj;
    let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, 2.0 * lc - 1.0)?);
    let mut grad = [0.0; 3];
    for k in 0..2 {
        grad[k] = dla[k] * lb * lc * legi * legj
            + la * dlb[k] * lc * legi * legj
            + la * lb * dlc[k] * legi * legj
            + la * lb * lc * dli * (dlb[k] - dla[k]) * legj
            + la * lb * lc * legi * dlj * (2.0 * dlc[k]);
    }
    Some((value, grad))
}

/// `QuadNodalPBasis(node, u, v)` and `dQuadNodalPBasis`
/// (PElementBase.F90:327, :386).
pub fn quad_nodal(node: usize, u: f64, v: f64) -> ValGrad {
    match node {
        1 => ((1.0 - u) * (1.0 - v) / 4.0, [-((1.0 - v) / 4.0), -((1.0 - u) / 4.0), 0.0]),
        2 => ((1.0 + u) * (1.0 - v) / 4.0, [(1.0 - v) / 4.0, -((1.0 + u) / 4.0), 0.0]),
        3 => ((1.0 + u) * (1.0 + v) / 4.0, [(1.0 + v) / 4.0, (1.0 + u) / 4.0, 0.0]),
        _ => ((1.0 - u) * (1.0 + v) / 4.0, [-((1.0 + v) / 4.0), (1.0 - u) / 4.0, 0.0]),
    }
}

/// `QuadL(which, u, v)` and `dQuadL` (PElementBase.F90:1407, :1451).
fn quad_l(which: usize, u: f64, v: f64) -> (f64, [f64; 2]) {
    match which {
        1 => ((2.0 - u - v) / 2.0, [-1.0 / 2.0, -1.0 / 2.0]),
        2 => ((2.0 + u - v) / 2.0, [1.0 / 2.0, -1.0 / 2.0]),
        3 => ((2.0 + u + v) / 2.0, [1.0 / 2.0, 1.0 / 2.0]),
        _ => ((2.0 - u + v) / 2.0, [-1.0 / 2.0, 1.0 / 2.0]),
    }
}

/// `QuadEdgePBasis(edge, i, u, v, invert)` and `dQuadEdgePBasis`
/// (PElementBase.F90:915, :981).
pub fn quad_edge(edge: usize, i: usize, u: f64, v: f64, invert: bool) -> Option<ValGrad> {
    let (val, g) = crate::scalar::quad_edge(edge, i, u, v, invert)?;
    Some((val, g2(g)))
}

/// `SD_QuadEdgePBasis(edge, i, u, v, invert)` and `SD_dQuadEdgePBasis`
/// (PElementBase.F90:495, :657).
pub fn sd_quad_edge(edge: usize, i: usize, u: f64, v: f64, invert: bool) -> Option<ValGrad> {
    let (val, g) = crate::scalar::sd_quad_edge(edge, i, u, v, invert)?;
    Some((val, g2(g)))
}

/// `QuadBubblePBasis(i, j, u, v, localNumbers)` and `dQuadBubblePBasis`
/// (PElementBase.F90:1168, :1219).
pub fn quad_bubble(i: usize, j: usize, u: f64, v: f64, local: Option<[usize; 4]>) -> Option<ValGrad> {
    let Some(ln) = local else {
        let (val, g) = crate::scalar::quad_bubble(i, j, u, v)?;
        return Some((val, g2(g)));
    };
    let ((la, dla), (lb, dlb), (lc, dlc)) = (quad_l(ln[0], u, v), quad_l(ln[1], u, v), quad_l(ln[3], u, v));
    let ((pa, dpa), (pb, dpb)) = (quad_nodal(ln[0], u, v), quad_nodal(ln[2], u, v));
    let (legi, legj) = (legendre_p(i, lb - la)?, legendre_p(j, lc - la)?);
    let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, lc - la)?);
    let mut grad = [0.0; 3];
    for k in 0..2 {
        let dlegi = dli * (dlb[k] - dla[k]);
        let dlegj = dlj * (dlc[k] - dla[k]);
        grad[k] = dpa[k] * pb * legi * legj + pa * dpb[k] * legi * legj + pa * pb * dlegi * legj + pa * pb * legi * dlegj;
    }
    Some((pa * pb * legi * legj, grad))
}

/// `SD_QuadBubblePBasis(i, j, u, v, localNumbers)` and
/// `SD_dQuadBubblePBasis` (PElementBase.F90:738, :786).
pub fn sd_quad_bubble(i: usize, j: usize, u: f64, v: f64, local: Option<[usize; 4]>) -> Option<ValGrad> {
    let Some(ln) = local else {
        let (val, g) = crate::scalar::sd_quad_bubble(i, j, u, v)?;
        return Some((val, g2(g)));
    };
    let ((la, dla), (lb, dlb), (lc, dlc)) = (quad_l(ln[0], u, v), quad_l(ln[1], u, v), quad_l(ln[3], u, v));
    let (pi, pj) = (phi(i, lb - la)?, phi(j, lc - la)?);
    let (dpi, dpj) = (d_phi(i, lb - la)?, d_phi(j, lc - la)?);
    let mut grad = [0.0; 3];
    for k in 0..2 {
        grad[k] = dpi * (dlb[k] - dla[k]) * pj + pi * dpj * (dlc[k] - dla[k]);
    }
    Some((pi * pj, grad))
}

/// `TetraNodalPBasis(node, u, v, w)` and `dTetraNodalPBasis`
/// (PElementBase.F90:4003, :4072).
pub fn tetra_nodal(node: usize, u: f64, v: f64, w: f64) -> ValGrad {
    let (s3, s6) = (3f64.sqrt(), 6f64.sqrt());
    match node {
        1 => (1.0 / 2.0 * (1.0 - u - v / s3 - w / s6), [-1.0 / 2.0, -s3 / 6.0, -s6 / 12.0]),
        2 => (1.0 / 2.0 * (1.0 + u - v / s3 - w / s6), [1.0 / 2.0, -s3 / 6.0, -s6 / 12.0]),
        3 => (s3 / 3.0 * (v - w / 8f64.sqrt()), [0.0, s3 / 3.0, -s6 / 12.0]),
        _ => ((3.0f64 / 8.0).sqrt() * w, [0.0, 0.0, s6 / 4.0]),
    }
}

/// `TetraEdgePBasis(edge, i, u, v, w, tetraType)` and `dTetraEdgePBasis`
/// (PElementBase.F90:4158, :4241).
pub fn tetra_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, t: i32) -> Option<ValGrad> {
    let (val, g, _) = crate::scalar_tetra::edge(edge, i, u, v, w, t, false)?;
    Some((val, g))
}

/// `TetraFacePBasis(face, i, j, u, v, w, tetraType)` and `dTetraFacePBasis`
/// (PElementBase.F90:4493, :4579).
pub fn tetra_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, t: i32) -> Option<ValGrad> {
    let (val, g, _) = crate::scalar_tetra::face(face, i, j, u, v, w, t, false)?;
    Some((val, g))
}

/// `TetraBubblePBasis(i, j, k, u, v, w)` and `dTetraBubblePBasis`
/// (PElementBase.F90:4936, :4971).
pub fn tetra_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    let (val, g, _) = crate::scalar_tetra::bubble(i, j, k, u, v, w, false)?;
    Some((val, g))
}

/// `WedgeL(which, u, v)` and `dWedgeL` (PElementBase.F90:7080, :7126).
fn wedge_l(which: usize, u: f64, v: f64) -> (f64, [f64; 3]) {
    let s3 = 3f64.sqrt();
    match which {
        1 | 4 => (1.0 / 2.0 * (1.0 - u - v / s3), [-1.0 / 2.0, -s3 / 6.0, 0.0]),
        2 | 5 => (1.0 / 2.0 * (1.0 + u - v / s3), [1.0 / 2.0, -s3 / 6.0, 0.0]),
        _ => (s3 / 3.0 * v, [0.0, s3 / 3.0, 0.0]),
    }
}

/// `WedgeH(which, w)` and `dWedgeH` (PElementBase.F90:7104, :7152).
fn wedge_h(which: usize, w: f64) -> (f64, [f64; 3]) {
    if which <= 3 {
        (-w / 2.0, [0.0, 0.0, -1.0 / 2.0])
    } else {
        (w / 2.0, [0.0, 0.0, 1.0 / 2.0])
    }
}

/// `WedgeNodalPBasis(node, u, v, w)` and `dWedgeNodalPBasis`
/// (PElementBase.F90:5148, :5235).
pub fn wedge_nodal(node: usize, u: f64, v: f64, w: f64) -> ValGrad {
    let (l, dl) = wedge_l(node, u, v);
    let (sign_w, h) = if node <= 3 { (-1.0, 1.0 - w) } else { (1.0, 1.0 + w) };
    let value = l * h / 2.0;
    let grad = [
        1.0 / 2.0 * dl[0] * (1.0 + sign_w * w),
        1.0 / 2.0 * dl[1] * (1.0 + sign_w * w),
        sign_w * 1.0 / 2.0 * l,
    ];
    (value, grad)
}

/// `SD_WedgeEdgePBasis(edge, i, u, v, w, invert)` and `SD_dWedgeEdgePBasis`
/// (PElementBase.F90:5402, :5489).
pub fn sd_wedge_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Option<ValGrad> {
    if edge >= 7 {
        let (par_w, dw) = if invert { (-w, -1.0) } else { (w, 1.0) };
        let (l, dl) = wedge_l(edge - 6, u, v);
        let phi_i = phi(i, par_w)?;
        return Some((l * phi_i, [dl[0] * phi_i, dl[1] * phi_i, l * d_phi(i, par_w)? * dw]));
    }
    let (par_w, dw) = if edge <= 3 { (-w, -1.0) } else { (w, 1.0) };
    let (a, b) = [(1, 2), (2, 3), (3, 1)][(edge - 1) % 3];
    let (mut la, mut dla) = wedge_l(a, u, v);
    let (mut lb, mut dlb) = wedge_l(b, u, v);
    if invert {
        std::mem::swap(&mut la, &mut lb);
        std::mem::swap(&mut dla, &mut dlb);
    }
    let phi_i = var_phi(i, lb - la)?;
    let dvp = d_var_phi(i, lb - la)?;
    let dwv = [0.0, 0.0, dw];
    let mut grad = [0.0; 3];
    for k in 0..3 {
        grad[k] = (dla[k] * lb * phi_i * (1.0 + par_w)
            + la * dlb[k] * phi_i * (1.0 + par_w)
            + la * lb * dvp * (dlb[k] - dla[k]) * (1.0 + par_w)
            + la * lb * phi_i * dwv[k])
            / 2.0;
    }
    Some((1.0 / 2.0 * la * lb * phi_i * (1.0 + par_w), grad))
}

/// `SD_WedgeFacePBasis(face, i, j, u, v, w, localNumbers)` and
/// `SD_dWedgeFacePBasis` (PElementBase.F90:5743, :5818).
pub fn sd_wedge_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Option<ValGrad> {
    let mut grad = [0.0; 3];
    if face <= 2 {
        let (par_w, dw) = if face == 1 { (-w, -1.0) } else { (w, 1.0) };
        let dwv = [0.0, 0.0, dw];
        let ((la, dla), (lb, dlb), (lc, dlc)) = (wedge_l(local[0], u, v), wedge_l(local[1], u, v), wedge_l(local[2], u, v));
        let (legi, legj) = (legendre_p(i, lb - la)?, legendre_p(j, 2.0 * lc - 1.0)?);
        let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, 2.0 * lc - 1.0)?);
        let h = 1.0 / 2.0;
        for k in 0..3 {
            grad[k] = h * dla[k] * lb * lc * legi * legj * (1.0 + par_w)
                + h * la * dlb[k] * lc * legi * legj * (1.0 + par_w)
                + h * la * lb * dlc[k] * legi * legj * (1.0 + par_w)
                + h * la * lb * lc * dli * (dlb[k] - dla[k]) * legj * (1.0 + par_w)
                + h * la * lb * lc * legi * dlj * (2.0 * dlc[k]) * (1.0 + par_w)
                + h * la * lb * lc * legi * legj * dwv[k];
        }
        return Some((h * (1.0 + par_w) * legi * legj * la * lb * lc, grad));
    }
    let ((la, dla), (lb, dlb)) = (wedge_l(local[0], u, v), wedge_l(local[1], u, v));
    let ((lha, dlha), (lhc, dlhc)) = (wedge_h(local[0], w), wedge_h(local[3], w));
    let (legi, legj) = (var_phi(i, lb - la)?, phi(j, lhc - lha)?);
    let (dvi, dpj) = (d_var_phi(i, lb - la)?, d_phi(j, lhc - lha)?);
    for k in 0..3 {
        grad[k] = dla[k] * lb * legi * legj
            + la * dlb[k] * legi * legj
            + la * lb * dvi * (dlb[k] - dla[k]) * legj
            + la * lb * legi * dpj * (dlhc[k] - dlha[k]);
    }
    Some((la * lb * legi * legj, grad))
}

/// `SD_WedgeBubblePBasis(i, j, k, u, v, w)` and `SD_dWedgeBubblePBasis`
/// (PElementBase.F90:6073, :6109).
pub fn sd_wedge_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    let ((l1, dl1), (l2, dl2), (l3, dl3)) = (wedge_l(1, u, v), wedge_l(2, u, v), wedge_l(3, u, v));
    let (legi, legj, phi_w) = (legendre_p(i, l2 - l1)?, legendre_p(j, 2.0 * l3 - 1.0)?, phi(k, w)?);
    let (dli, dlj, dpw) = (d_legendre_p(i, l2 - l1)?, d_legendre_p(j, 2.0 * l3 - 1.0)?, d_phi(k, w)?);
    let dw = [0.0, 0.0, 1.0];
    let mut grad = [0.0; 3];
    for c in 0..3 {
        grad[c] = dl1[c] * l2 * l3 * legi * legj * phi_w
            + l1 * dl2[c] * l3 * legi * legj * phi_w
            + l1 * l2 * dl3[c] * legi * legj * phi_w
            + l1 * l2 * l3 * dli * (dl2[c] - dl1[c]) * legj * phi_w
            + l1 * l2 * l3 * legi * dlj * (2.0 * dl3[c]) * phi_w
            + l1 * l2 * l3 * legi * legj * dpw * dw[c];
    }
    Some((l1 * l2 * l3 * legi * legj * phi_w, grad))
}

/// `BrickL(which, u, v, w)` and `dBrickL` (PElementBase.F90:3915, :3949).
fn brick_l(which: usize, u: f64, v: f64, w: f64) -> (f64, [f64; 3]) {
    let h = 1.0 / 2.0;
    match which {
        1 => ((3.0 - u - v - w) / 2.0, [-h, -h, -h]),
        2 => ((3.0 + u - v - w) / 2.0, [h, -h, -h]),
        3 => ((3.0 + u + v - w) / 2.0, [h, h, -h]),
        4 => ((3.0 - u + v - w) / 2.0, [-h, h, -h]),
        5 => ((3.0 - u - v + w) / 2.0, [-h, -h, h]),
        6 => ((3.0 + u - v + w) / 2.0, [h, -h, h]),
        7 => ((3.0 + u + v + w) / 2.0, [h, h, h]),
        _ => ((3.0 - u + v + w) / 2.0, [-h, h, h]),
    }
}

/// The two factors `1 -/+ x` of a brick edge function besides the edge's
/// own: per edge, (coordinate, sign) of each.
const BRICK_EDGE_FACTORS: [((usize, f64), (usize, f64)); 12] = [
    ((1, -1.0), (2, -1.0)),
    ((0, 1.0), (2, -1.0)),
    ((1, 1.0), (2, -1.0)),
    ((0, -1.0), (2, -1.0)),
    ((1, -1.0), (2, 1.0)),
    ((0, 1.0), (2, 1.0)),
    ((1, 1.0), (2, 1.0)),
    ((0, -1.0), (2, 1.0)),
    ((0, -1.0), (1, -1.0)),
    ((0, 1.0), (1, -1.0)),
    ((0, 1.0), (1, 1.0)),
    ((0, -1.0), (1, 1.0)),
];

/// The coordinate a brick edge runs along.
fn brick_edge_axis(edge: usize) -> usize {
    match edge {
        1 | 3 | 5 | 7 => 0,
        2 | 4 | 6 | 8 => 1,
        _ => 2,
    }
}

/// `1 + s x` as the Fortran writes it, `(1-x)` or `(1+x)`.
fn one_pm(s: f64, x: f64) -> f64 {
    if s < 0.0 {
        1.0 - x
    } else {
        1.0 + x
    }
}

/// `SD_BrickEdgePBasis(edge, i, u, v, w, invert)` and `SD_dBrickEdgePBasis`
/// (PElementBase.F90:2483, :2575).
pub fn sd_brick_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Option<ValGrad> {
    let x = [u, v, w];
    let axis = brick_edge_axis(edge);
    let par = if invert { -x[axis] } else { x[axis] };
    let ((ca, sa), (cb, sb)) = BRICK_EDGE_FACTORS[edge - 1];
    let (a, b) = (one_pm(sa, x[ca]), one_pm(sb, x[cb]));
    let p = phi(i, par)?;
    let mut grad = [0.0; 3];
    grad[axis] = 1.0 / 4.0 * d_phi(i, par)? * a * b;
    grad[ca] = sa * (1.0 / 4.0 * p * b);
    grad[cb] = sb * (1.0 / 4.0 * p * a);
    if invert {
        grad[axis] = -grad[axis];
    }
    Some((1.0 / 4.0 * p * a * b, grad))
}

/// `Lh` of `SD_BrickFacePBasis` and its gradient.
fn brick_face_h(face: usize, u: f64, v: f64, w: f64) -> (f64, [f64; 3]) {
    match face {
        1 => (1.0 - w, [0.0, 0.0, -1.0]),
        2 => (1.0 + w, [0.0, 0.0, 1.0]),
        3 => (1.0 - v, [0.0, -1.0, 0.0]),
        4 => (1.0 + u, [1.0, 0.0, 0.0]),
        5 => (1.0 + v, [0.0, 1.0, 0.0]),
        _ => (1.0 - u, [-1.0, 0.0, 0.0]),
    }
}

/// `SD_BrickFacePBasis(face, i, j, u, v, w, localNumbers)` and
/// `SD_dBrickFacePBasis` (PElementBase.F90:2866, :2937).
pub fn sd_brick_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Option<ValGrad> {
    let ((la, dla), (lb, dlb), (lc, dlc)) = (brick_l(local[0], u, v, w), brick_l(local[1], u, v, w), brick_l(local[3], u, v, w));
    let (lh, dlh) = brick_face_h(face, u, v, w);
    let (phi_i, phi_j) = (phi(i, lb - la)?, phi(j, lc - la)?);
    let (dpi, dpj) = (d_phi(i, lb - la)?, d_phi(j, lc - la)?);
    let mut grad = [0.0; 3];
    for k in 0..3 {
        grad[k] = 1.0 / 2.0
            * (dlh[k] * phi_i * phi_j + lh * dpi * (dlb[k] - dla[k]) * phi_j + lh * phi_i * dpj * (dlc[k] - dla[k]));
    }
    Some((1.0 / 2.0 * lh * phi_i * phi_j, grad))
}

/// `SD_BrickBubblePBasis(i, j, k, u, v, w)` and `SD_dBrickBubblePBasis`
/// (PElementBase.F90:3171, :3202).
pub fn sd_brick_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    let (pu, pv, pw) = (phi(i, u)?, phi(j, v)?, phi(k, w)?);
    Some((pu * pv * pw, [d_phi(i, u)? * pv * pw, pu * d_phi(j, v)? * pw, pu * pv * d_phi(k, w)?]))
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn neg3(a: [f64; 3]) -> [f64; 3] {
    [-a[0], -a[1], -a[2]]
}

/// The nodes of edge `edge` (1-based) of element `code`.
fn edge_nodes(code: u16, edge: usize) -> Option<[usize; 2]> {
    Some(crate::maps::edge_map(code)?[edge - 1])
}

/// `WedgeEdgePBasis(edge, i, u, v, w, invert)` and `dWedgeEdgePBasis`
/// (PElementBase.F90:6239, :6331): `Pa*Pb*varPhi(i, Lb-La)`, along `w` on
/// the vertical edges 7-9.
pub fn wedge_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Option<ValGrad> {
    let local = edge_nodes(706, edge)?;
    let ((pa, dpa), (pb, dpb)) = (wedge_nodal(local[0], u, v, w), wedge_nodal(local[1], u, v, w));
    let (mut par, mut dpar) = match edge {
        7..=9 => (w, [0.0, 0.0, 1.0]),
        _ => {
            let (a, b) = [(1, 2), (2, 3), (3, 1)][(edge - 1) % 3];
            let ((la, dla), (lb, dlb)) = (wedge_l(a, u, v), wedge_l(b, u, v));
            (lb - la, sub3(dlb, dla))
        }
    };
    if invert {
        par = -par;
        dpar = neg3(dpar);
    }
    let phi_i = var_phi(i, par)?;
    let dvp = d_var_phi(i, par)?;
    let mut grad = [0.0; 3];
    for k in 0..3 {
        let dphi_i = dvp * dpar[k];
        grad[k] = dpa[k] * pb * phi_i + pa * dpb[k] * phi_i + pa * pb * dphi_i;
    }
    Some((pa * pb * phi_i, grad))
}

/// `WedgeFacePBasis(face, i, j, u, v, w, localNumbers)` and
/// `dWedgeFacePBasis` (PElementBase.F90:6524, :6624).
pub fn wedge_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Option<ValGrad> {
    let mut grad = [0.0; 3];
    if face <= 2 {
        let (par_w, dw) = if face == 1 { (-w, -1.0) } else { (w, 1.0) };
        let ((la, dla), (lb, dlb), (lc, dlc)) = (wedge_l(local[0], u, v), wedge_l(local[1], u, v), wedge_l(local[2], u, v));
        let ld = (1.0 + par_w) / 2.0;
        let dld = [0.0, 0.0, dw / 2.0];
        let (legi, legj) = (legendre_p(i, lb - la)?, legendre_p(j, 2.0 * lc - 1.0)?);
        let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, 2.0 * lc - 1.0)?);
        for k in 0..3 {
            let dlegi = dli * (dlb[k] - dla[k]);
            let dlegj = dlj * 2.0 * dlc[k];
            grad[k] = dla[k] * lb * lc * ld * legi * legj
                + la * dlb[k] * lc * ld * legi * legj
                + la * lb * dlc[k] * ld * legi * legj
                + la * lb * lc * dld[k] * legi * legj
                + la * lb * lc * ld * dlegi * legj
                + la * lb * lc * ld * legi * dlegj;
        }
        return Some((legi * legj * la * lb * lc * ld, grad));
    }
    let ((pa, dpa), (pb, dpb)) = (wedge_nodal(local[0], u, v, w), wedge_nodal(local[2], u, v, w));
    let ((la, dla), (lb, dlb)) = (wedge_l(local[0], u, v), wedge_l(local[1], u, v));
    let ((lha, dlha), (lhc, dlhc)) = (wedge_h(local[0], w), wedge_h(local[3], w));
    let (legi, legj) = (legendre_p(i, lb - la)?, legendre_p(j, lhc - lha)?);
    let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, lhc - lha)?);
    for k in 0..3 {
        let dlegi = dli * (dlb[k] - dla[k]);
        let dlegj = dlj * (dlhc[k] - dlha[k]);
        grad[k] = dpa[k] * pb * legi * legj + pa * dpb[k] * legi * legj + pa * pb * dlegi * legj + pa * pb * legi * dlegj;
    }
    Some((pa * pb * legi * legj, grad))
}

/// `WedgeBubblePBasis(i, j, k, u, v, w)` and `dWedgeBubblePBasis`
/// (PElementBase.F90:6896, :6936).
pub fn wedge_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    let ((l1, dl1), (l2, dl2), (l3, dl3)) = (wedge_l(1, u, v), wedge_l(2, u, v), wedge_l(3, u, v));
    let (s, t) = (l2 - l1, 2.0 * l3 - 1.0);
    let (legi, legj, legk) = (legendre_p(i, s)?, legendre_p(j, t)?, phi(k + 2, w)?);
    let (dli, dlj, dpk) = (d_legendre_p(i, s)?, d_legendre_p(j, t)?, d_phi(k + 2, w)?);
    let dw = [0.0, 0.0, 1.0];
    let mut grad = [0.0; 3];
    for c in 0..3 {
        let (dlegi, dlegj, dlegk) = (dli * (dl2[c] - dl1[c]), dlj * (2.0 * dl3[c]), dpk * dw[c]);
        grad[c] = dl1[c] * l2 * l3 * legi * legj * legk
            + l1 * dl2[c] * l3 * legi * legj * legk
            + l1 * l2 * dl3[c] * legi * legj * legk
            + l1 * l2 * l3 * dlegi * legj * legk
            + l1 * l2 * l3 * legi * dlegj * legk
            + l1 * l2 * l3 * legi * legj * dlegk;
    }
    Some((l1 * l2 * l3 * legi * legj * legk, grad))
}

/// `BrickNodalPBasis(node, u, v, w)` and `dBrickNodalPBasis`
/// (PElementBase.F90:2302, :2366).
pub fn brick_nodal(node: usize, u: f64, v: f64, w: f64) -> ValGrad {
    const SU: [f64; 8] = [-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0];
    const SV: [f64; 8] = [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0];
    const SW: [f64; 8] = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
    let n = node - 1;
    let (a, b, c) = (one_pm(SU[n], u), one_pm(SV[n], v), one_pm(SW[n], w));
    let value = a * b * c / 8.0;
    let grad = [SU[n] * (b * c) / 8.0, SV[n] * (a * c) / 8.0, SW[n] * (a * b) / 8.0];
    (value, grad)
}

/// `BrickEdgePBasis(edge, i, u, v, w, invert)` and `dBrickEdgePBasis`
/// (PElementBase.F90:3289, :3374).
pub fn brick_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Option<ValGrad> {
    let local = edge_nodes(808, edge)?;
    let ((pa, dpa), (pb, dpb)) = (brick_nodal(local[0], u, v, w), brick_nodal(local[1], u, v, w));
    let ((la, dla), (lb, dlb)) = (brick_l(local[0], u, v, w), brick_l(local[1], u, v, w));
    let (mut par, mut dpar) = (lb - la, sub3(dlb, dla));
    if invert {
        par = -par;
        dpar = neg3(dpar);
    }
    let vphi = var_phi(i, par)?;
    let dvp = d_var_phi(i, par)?;
    let mut grad = [0.0; 3];
    for k in 0..3 {
        let dvphi = dvp * dpar[k];
        grad[k] = dpa[k] * pb * vphi + pa * dpb[k] * vphi + pa * pb * dvphi;
    }
    Some((pa * pb * vphi, grad))
}

/// `BrickFacePBasis(face, i, j, u, v, w, localNumbers)` and
/// `dBrickFacePBasis` (PElementBase.F90:3576, :3640).
pub fn brick_face(i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Option<ValGrad> {
    let ((la, dla), (lb, dlb), (lc, dlc)) = (brick_l(local[0], u, v, w), brick_l(local[1], u, v, w), brick_l(local[3], u, v, w));
    let ((pa, dpa), (pb, dpb)) = (brick_nodal(local[0], u, v, w), brick_nodal(local[2], u, v, w));
    let (phi_i, phi_j) = (legendre_p(i, lb - la)?, legendre_p(j, lc - la)?);
    let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, lc - la)?);
    let mut grad = [0.0; 3];
    for k in 0..3 {
        let (dphi_i, dphi_j) = (dli * (dlb[k] - dla[k]), dlj * (dlc[k] - dla[k]));
        grad[k] = dpa[k] * pb * phi_i * phi_j + pa * dpb[k] * phi_i * phi_j + pa * pb * dphi_i * phi_j + pa * pb * phi_i * dphi_j;
    }
    Some((pa * pb * phi_i * phi_j, grad))
}

/// `BrickBubblePBasis(i, j, k, u, v, w)` and `dBrickBubblePBasis`
/// (PElementBase.F90:3813, :3845): `Phi(i+2,u) Phi(j+2,v) Phi(k+2,w)`.
pub fn brick_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    sd_brick_bubble(i + 2, j + 2, k + 2, u, v, w)
}

/// `PyramidNodalPBasis(node, u, v, w)` and `dPyramidNodalPBasis`
/// (PElementBase.F90:7178, :7224).
pub fn pyramid_nodal(node: usize, u: f64, v: f64, w: f64) -> ValGrad {
    let sq2 = 2f64.sqrt();
    let s = w / sq2;
    let t = 1.0 - s;
    let (value, mut grad) = match node {
        1 => ((1.0 - u - v - s + u * v / t) / 4.0, [-1.0 + v / t, -1.0 + u / t, -1.0 + u * v / (t * t)]),
        2 => ((1.0 + u - v - s - u * v / t) / 4.0, [1.0 - v / t, -1.0 - u / t, -1.0 - u * v / (t * t)]),
        3 => ((1.0 + u + v - s + u * v / t) / 4.0, [1.0 + v / t, 1.0 + u / t, -1.0 + u * v / (t * t)]),
        4 => ((1.0 - u + v - s - u * v / t) / 4.0, [-1.0 - v / t, 1.0 - u / t, -1.0 - u * v / (t * t)]),
        _ => (s, [0.0, 0.0, 4.0]),
    };
    for g in grad.iter_mut() {
        *g /= 4.0;
    }
    grad[2] /= sq2;
    (value, grad)
}

/// `PyramidL(which, u, v)` and `dPyramidL` (PElementBase.F90:8205, :8230).
fn pyramid_l(which: usize, u: f64, v: f64) -> (f64, [f64; 3]) {
    let h = 1.0 / 2.0;
    match which {
        1 => (((1.0 - u) + (1.0 - v)) / 2.0, [-h, -h, 0.0]),
        2 => (((1.0 + u) + (1.0 - v)) / 2.0, [h, -h, 0.0]),
        3 => (((1.0 + u) + (1.0 + v)) / 2.0, [h, h, 0.0]),
        _ => (((1.0 - u) + (1.0 + v)) / 2.0, [-h, h, 0.0]),
    }
}

/// `PyramidTL(which, u, v, w)` and `dPyramidTL` (PElementBase.F90:8256,
/// :8285).
fn pyramid_tl(which: usize, u: f64, v: f64, w: f64) -> (f64, [f64; 3]) {
    let s = w / 2f64.sqrt();
    let (value, mut grad) = match which {
        1 => ((2.0 - u - v - s) / 2.0, [-1.0, -1.0, -1.0]),
        2 => ((2.0 + u - v - s) / 2.0, [1.0, -1.0, -1.0]),
        3 => ((2.0 + u + v - s) / 2.0, [1.0, 1.0, -1.0]),
        4 => ((2.0 - u + v - s) / 2.0, [-1.0, 1.0, -1.0]),
        _ => (s, [0.0, 0.0, 2.0]),
    };
    for g in grad.iter_mut() {
        *g /= 2.0;
    }
    grad[2] /= 2f64.sqrt();
    (value, grad)
}

/// `PyramidEdgePBasis(edge, i, u, v, w, invert)` and `dPyramidEdgePBasis`
/// (PElementBase.F90:7371, :7438): base edges 1-4 on `PyramidL`, the
/// slanted edges 5-8 on `PyramidTL`.
pub fn pyramid_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Option<ValGrad> {
    let local = edge_nodes(605, edge)?;
    let ((pa, dpa), (pb, dpb)) = (pyramid_nodal(local[0], u, v, w), pyramid_nodal(local[1], u, v, w));
    let ((la, dla), (lb, dlb)) = if edge <= 4 {
        (pyramid_l(local[0], u, v), pyramid_l(local[1], u, v))
    } else {
        (pyramid_tl(local[0], u, v, w), pyramid_tl(local[1], u, v, w))
    };
    let (mut par, mut dpar) = (lb - la, sub3(dlb, dla));
    if invert {
        par = -par;
        dpar = neg3(dpar);
    }
    let vphi = var_phi(i, par)?;
    let dvp = d_var_phi(i, par)?;
    let mut grad = [0.0; 3];
    for k in 0..3 {
        grad[k] = dpa[k] * pb * vphi + pa * dpb[k] * vphi + pa * pb * dvp * dpar[k];
    }
    Some((pa * pb * vphi, grad))
}

/// `PyramidFacePBasis(face, i, j, u, v, w, localNumbers)` and
/// `dPyramidFacePBasis` (PElementBase.F90:7650, :7720): the square face 1
/// and the triangles 2-5.
pub fn pyramid_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Option<ValGrad> {
    let mut grad = [0.0; 3];
    if face == 1 {
        let ((pa, dpa), (pb, dpb)) = (pyramid_nodal(local[0], u, v, w), pyramid_nodal(local[2], u, v, w));
        let ((la, dla), (lb, dlb), (lc, dlc)) = (pyramid_l(local[0], u, v), pyramid_l(local[1], u, v), pyramid_l(local[3], u, v));
        let (leg_i, leg_j) = (legendre_p(i, lb - la)?, legendre_p(j, lc - la)?);
        let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, lc - la)?);
        for k in 0..3 {
            grad[k] = dpa[k] * pb * leg_i * leg_j
                + pa * dpb[k] * leg_i * leg_j
                + pa * pb * dli * (dlb[k] - dla[k]) * leg_j
                + pa * pb * leg_i * dlj * (dlc[k] - dla[k]);
        }
        return Some((pa * pb * leg_i * leg_j, grad));
    }
    let ((pa, dpa), (pb, dpb), (pc, dpc)) =
        (pyramid_nodal(local[0], u, v, w), pyramid_nodal(local[1], u, v, w), pyramid_nodal(local[2], u, v, w));
    let ((la, dla), (lb, dlb), (lc, dlc)) =
        (pyramid_tl(local[0], u, v, w), pyramid_tl(local[1], u, v, w), pyramid_tl(local[2], u, v, w));
    let (leg_i, leg_j) = (legendre_p(i, lb - la)?, legendre_p(j, 2.0 * lc - 1.0)?);
    let (dli, dlj) = (d_legendre_p(i, lb - la)?, d_legendre_p(j, 2.0 * lc - 1.0)?);
    for k in 0..3 {
        let (dleg_i, dleg_j) = (dli * (dlb[k] - dla[k]), dlj * 2.0 * dlc[k]);
        grad[k] = dpa[k] * pb * pc * leg_i * leg_j
            + pa * dpb[k] * pc * leg_i * leg_j
            + pa * pb * dpc[k] * leg_i * leg_j
            + pa * pb * pc * dleg_i * leg_j
            + pa * pb * pc * leg_i * dleg_j;
    }
    Some((pa * pb * pc * leg_i * leg_j, grad))
}

/// `PyramidBubblePBasis(i, j, k, u, v, w)` and `dPyramidBubblePBasis`
/// (PElementBase.F90:8045, :8083).
pub fn pyramid_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Option<ValGrad> {
    let s = w / 2f64.sqrt();
    let ((p1, dp1), (p3, dp3), (p5, dp5)) = (pyramid_nodal(1, u, v, w), pyramid_nodal(3, u, v, w), pyramid_nodal(5, u, v, w));
    let (leg_i, leg_j, leg_k) = (legendre_p(i, u)?, legendre_p(j, v)?, legendre_p(k, 2.0 * s - 1.0)?);
    let dleg_i = [d_legendre_p(i, u)?, 0.0, 0.0];
    let dleg_j = [0.0, d_legendre_p(j, v)?, 0.0];
    let dleg_k = [0.0, 0.0, d_legendre_p(k, 2.0 * s - 1.0)? * 2.0 / 2f64.sqrt()];
    let mut grad = [0.0; 3];
    for c in 0..3 {
        grad[c] = dp1[c] * p3 * p5 * leg_i * leg_j * leg_k
            + p1 * dp3[c] * p5 * leg_i * leg_j * leg_k
            + p1 * p3 * dp5[c] * leg_i * leg_j * leg_k
            + p1 * p3 * p5 * dleg_i[c] * leg_j * leg_k
            + p1 * p3 * p5 * leg_i * dleg_j[c] * leg_k
            + p1 * p3 * p5 * leg_i * leg_j * dleg_k[c];
    }
    Some((p1 * p3 * p5 * leg_i * leg_j * leg_k, grad))
}

#[cfg(test)]
mod tests {
    use super::*;

    type F = Box<dyn Fn(f64, f64, f64) -> Option<ValGrad>>;

    /// The gradient against central differences at an interior point.
    fn check_grad(name: &str, f: &F, x: [f64; 3]) {
        let (_, g) = f(x[0], x[1], x[2]).unwrap();
        let h = 1e-6;
        for c in 0..3 {
            let (mut a, mut b) = (x, x);
            a[c] += h;
            b[c] -= h;
            let fd = (f(a[0], a[1], a[2]).unwrap().0 - f(b[0], b[1], b[2]).unwrap().0) / (2.0 * h);
            assert!((fd - g[c]).abs() < 1e-6 * (1.0 + g[c].abs()), "{name} d/dx{c}: {fd} vs {}", g[c]);
        }
    }

    #[test]
    fn gradients_match_finite_differences() {
        let fs: Vec<(&str, F)> = vec![
            ("wedge_edge", Box::new(|u, v, w| wedge_edge(2, 4, u, v, w, true))),
            ("wedge_edge vertical", Box::new(|u, v, w| wedge_edge(8, 3, u, v, w, false))),
            ("wedge_face tri", Box::new(|u, v, w| wedge_face(1, 2, 1, u, v, w, [2, 3, 1, 0]))),
            ("wedge_face square", Box::new(|u, v, w| wedge_face(4, 1, 2, u, v, w, [2, 3, 6, 5]))),
            ("wedge_bubble", Box::new(|u, v, w| wedge_bubble(1, 1, 2, u, v, w))),
            ("brick_edge", Box::new(|u, v, w| brick_edge(10, 5, u, v, w, true))),
            ("brick_face", Box::new(|u, v, w| brick_face(2, 3, u, v, w, [2, 3, 7, 6]))),
            ("brick_bubble", Box::new(|u, v, w| brick_bubble(1, 0, 2, u, v, w))),
            ("pyramid_nodal", Box::new(|u, v, w| Some(pyramid_nodal(2, u, v, w)))),
            ("pyramid_edge base", Box::new(|u, v, w| pyramid_edge(3, 4, u, v, w, false))),
            ("pyramid_edge slant", Box::new(|u, v, w| pyramid_edge(6, 3, u, v, w, true))),
            ("pyramid_face square", Box::new(|u, v, w| pyramid_face(1, 2, 1, u, v, w, [2, 3, 4, 1]))),
            ("pyramid_face tri", Box::new(|u, v, w| pyramid_face(3, 1, 2, u, v, w, [2, 3, 5, 0]))),
            ("pyramid_bubble", Box::new(|u, v, w| pyramid_bubble(1, 2, 1, u, v, w))),
            ("sd_wedge_face", Box::new(|u, v, w| sd_wedge_face(3, 2, 3, u, v, w, [1, 2, 5, 4]))),
            ("sd_brick_face", Box::new(|u, v, w| sd_brick_face(5, 2, 2, u, v, w, [3, 4, 8, 7]))),
        ];
        for (name, f) in &fs {
            check_grad(name, f, [0.13, 0.21, 0.27]);
        }
    }

    #[test]
    fn nodal_functions_are_a_partition_of_unity() {
        let (u, v, w) = (0.3, -0.2, 0.4);
        let brick: f64 = (1..=8).map(|n| brick_nodal(n, u, v, w).0).sum();
        let wedge: f64 = (1..=6).map(|n| wedge_nodal(n, u, 0.5, w).0).sum();
        let pyr: f64 = (1..=5).map(|n| pyramid_nodal(n, 0.1, -0.15, 0.6).0).sum();
        for s in [brick, wedge, pyr] {
            assert!((s - 1.0).abs() < 1e-14, "{s}");
        }
        // Each nodal function is 1 at its node: the pyramid apex sits at
        // w = sqrt(2) on the p reference pyramid.
        assert!((pyramid_nodal(5, 0.0, 0.0, 2f64.sqrt()).0 - 1.0).abs() < 1e-15);
        assert!((pyramid_nodal(3, 1.0, 1.0, 0.0).0 - 1.0).abs() < 1e-15);
    }

    #[test]
    fn edge_and_face_functions_vanish_at_the_vertices() {
        // The base vertices (the nodal functions divide by 0 at the apex).
        let verts = [(-1.0, -1.0, 0.0), (1.0, -1.0, 0.0), (1.0, 1.0, 0.0), (-1.0, 1.0, 0.0)];
        for &(u, v, w) in &verts {
            for e in 1..=8 {
                assert!(pyramid_edge(e, 3, u, v, w, false).unwrap().0.abs() < 1e-14);
            }
            assert!(pyramid_face(1, 1, 1, u, v, w, [1, 2, 3, 4]).unwrap().0.abs() < 1e-14);
        }
    }
}
