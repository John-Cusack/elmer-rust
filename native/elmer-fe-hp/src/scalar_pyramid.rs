//! The reference second derivatives of the p pyramid (605) on the scalar
//! `ElementInfo` path: `EvalSecondDerivativesRef` takes
//! `ddPyramidNodalPBasis` (PElementBase.F90:7282) for the nodal functions
//! and `EvalPElementBasis` (ElemInfo.F90:1149) appends
//! `ddPyramidEdgePBasis` (:7516), `ddPyramidFacePBasis` (:7821) and
//! `ddPyramidBubblePBasis` (:8136), in that order. The functions are
//! rational in `w`, so a numerical derivative of the H1Basis gradients
//! does not reproduce them.
//!
//! Each expression keeps the Fortran's operation order (constant integer
//! powers as [`pow`] expands them). The edge, face and bubble forms build on
//! the per-node `PyramidNodalPBasis` / `dPyramidNodalPBasis` (:7178, :7224),
//! `PyramidL` / `PyramidTL` (:8205, :8256) and `Product2ndDerivatives`
//! (:9414). Ported for the degrees `varPhi` and `LegendreP` cover (edges up
//! to 9, faces and bubbles up to 10); higher degrees are refused.

// Index loops and expressions mirror the Fortran's.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use crate::pbasis::PElementSpec;
use crate::scalar::{d_var_phi, pow, var_phi};
use crate::scalar_tetra::{d_legendre_p, dd_legendre_p, dd_var_phi, legendre_p};

type M3 = [[f64; 3]; 3];

/// `PyramidEdgeMap` (PElementMaps.F90:716).
const EDGE_MAP: [[usize; 2]; 8] = [[1, 2], [2, 3], [4, 3], [1, 4], [1, 5], [2, 5], [3, 5], [4, 5]];

fn sq2() -> f64 {
    2f64.sqrt()
}

/// `PyramidNodalPBasis(node, u, v, w)`.
fn nodal(node: usize, u: f64, v: f64, w: f64) -> f64 {
    let s = w / sq2();
    match node {
        1 => (1.0 - u - v - s + u * v / (1.0 - s)) / 4.0,
        2 => (1.0 + u - v - s - u * v / (1.0 - s)) / 4.0,
        3 => (1.0 + u + v - s + u * v / (1.0 - s)) / 4.0,
        4 => (1.0 - u + v - s - u * v / (1.0 - s)) / 4.0,
        _ => s,
    }
}

/// `dPyramidNodalPBasis(node, u, v, w)`.
fn d_nodal(node: usize, u: f64, v: f64, w: f64) -> [f64; 3] {
    let s = w / sq2();
    let mut g = match node {
        1 => [-1.0 + v / (1.0 - s), -1.0 + u / (1.0 - s), -1.0 + u * v / pow(1.0 - s, 2)],
        2 => [1.0 - v / (1.0 - s), -1.0 - u / (1.0 - s), -1.0 - u * v / pow(1.0 - s, 2)],
        3 => [1.0 + v / (1.0 - s), 1.0 + u / (1.0 - s), -1.0 + u * v / pow(1.0 - s, 2)],
        4 => [-1.0 - v / (1.0 - s), 1.0 - u / (1.0 - s), -1.0 - u * v / pow(1.0 - s, 2)],
        _ => [0.0, 0.0, 4.0],
    };
    for x in g.iter_mut() {
        *x /= 4.0;
    }
    g[2] /= sq2();
    g
}

/// `ddPyramidNodalPBasis(node, u, v, w)`.
fn dd_nodal(node: usize, u: f64, v: f64, w: f64) -> M3 {
    let s = w / sq2();
    let t = 1.0 - s;
    // Nodes 1 and 3 have the sign +, nodes 2 and 4 the sign -.
    let mut g = [[0.0f64; 3]; 3];
    match node {
        1 | 3 => {
            g[0][1] = 1.0 / t;
            g[0][2] = v / pow(t, 2);
            g[1][0] = 1.0 / t;
            g[1][2] = u / pow(t, 2);
            g[2][0] = v / pow(t, 2);
            g[2][1] = u / pow(t, 2);
            g[2][2] = 2.0 * u * v / pow(t, 3);
        }
        2 | 4 => {
            g[0][1] = -1.0 / t;
            g[0][2] = -v / pow(t, 2);
            g[1][0] = -1.0 / t;
            g[1][2] = -u / pow(t, 2);
            g[2][0] = -v / pow(t, 2);
            g[2][1] = -u / pow(t, 2);
            g[2][2] = -2.0 * u * v / pow(t, 3);
        }
        _ => {}
    }
    for r in g.iter_mut() {
        for x in r.iter_mut() {
            *x /= 4.0;
        }
    }
    for x in g[2].iter_mut() {
        *x /= sq2();
    }
    for r in g.iter_mut() {
        r[2] /= sq2();
    }
    g
}

/// `PyramidL(which, u, v)`.
fn l(which: usize, u: f64, v: f64) -> f64 {
    match which {
        1 => ((1.0 - u) + (1.0 - v)) / 2.0,
        2 => ((1.0 + u) + (1.0 - v)) / 2.0,
        3 => ((1.0 + u) + (1.0 + v)) / 2.0,
        _ => ((1.0 - u) + (1.0 + v)) / 2.0,
    }
}

/// `dPyramidL(which, u, v)`.
fn d_l(which: usize) -> [f64; 3] {
    match which {
        1 => [-1.0 / 2.0, -1.0 / 2.0, 0.0],
        2 => [1.0 / 2.0, -1.0 / 2.0, 0.0],
        3 => [1.0 / 2.0, 1.0 / 2.0, 0.0],
        _ => [-1.0 / 2.0, 1.0 / 2.0, 0.0],
    }
}

/// `PyramidTL(which, u, v, w)`.
fn tl(which: usize, u: f64, v: f64, w: f64) -> f64 {
    let s = w / sq2();
    match which {
        1 => (2.0 - u - v - s) / 2.0,
        2 => (2.0 + u - v - s) / 2.0,
        3 => (2.0 + u + v - s) / 2.0,
        4 => (2.0 - u + v - s) / 2.0,
        _ => s,
    }
}

/// `dPyramidTL(which, u, v, w)`.
fn d_tl(which: usize) -> [f64; 3] {
    let mut g = match which {
        1 => [-1.0, -1.0, -1.0],
        2 => [1.0, -1.0, -1.0],
        3 => [1.0, 1.0, -1.0],
        4 => [-1.0, 1.0, -1.0],
        _ => [0.0, 0.0, 2.0],
    };
    for x in g.iter_mut() {
        *x /= 2.0;
    }
    g[2] /= sq2();
    g
}

/// `Product2ndDerivatives(n, g, dg, ddg, 3, level)`: the second derivatives
/// (upper triangle) of the product of the `n` functions, multiplied in
/// pairs, the odd one into the last pair, then recursively.
fn product_2nd(n: usize, g: &mut [f64], dg: &mut [[f64; 3]], ddg: &mut [M3], level: usize) -> M3 {
    let pair = |h: f64, l: f64, dh: [f64; 3], dl: [f64; 3], ddh: M3, ddl: M3| -> (f64, [f64; 3], M3) {
        let mut d = [0.0; 3];
        for c in 0..3 {
            d[c] = dh[c] * l + h * dl[c];
        }
        let mut dd = ddh;
        dd[0][0] = ddh[0][0] * l + 2.0 * dh[0] * dl[0] + h * ddl[0][0];
        dd[0][1] = ddh[0][1] * l + dh[0] * dl[1] + dh[1] * dl[0] + h * ddl[0][1];
        dd[1][1] = ddh[1][1] * l + 2.0 * dh[1] * dl[1] + h * ddl[1][1];
        dd[0][2] = ddh[0][2] * l + dh[0] * dl[2] + dh[2] * dl[0] + h * ddl[0][2];
        dd[1][2] = ddh[1][2] * l + dh[1] * dl[2] + dh[2] * dl[1] + h * ddl[1][2];
        dd[2][2] = ddh[2][2] * l + 2.0 * dh[2] * dl[2] + h * ddl[2][2];
        (h * l, d, dd)
    };
    let mut j = 0;
    let mut i = 0;
    while i + 1 < n {
        let (p, d, dd) = pair(g[i], g[i + 1], dg[i], dg[i + 1], ddg[i], ddg[i + 1]);
        g[j] = p;
        dg[j] = d;
        // Only the upper triangle is formed; the rest stays as it was.
        for (a, b) in [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)] {
            ddg[j][a][b] = dd[a][b];
        }
        j += 1;
        i += 2;
    }
    if !n.is_multiple_of(2) {
        let (p, d, dd) = pair(g[j - 1], g[n - 1], dg[j - 1], dg[n - 1], ddg[j - 1], ddg[n - 1]);
        g[j - 1] = p;
        dg[j - 1] = d;
        for (a, b) in [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)] {
            ddg[j - 1][a][b] = dd[a][b];
        }
    }
    if n / 2 > 1 {
        product_2nd(n / 2, g, dg, ddg, level + 1);
    }
    let mut grad = [[0.0f64; 3]; 3];
    if level == 0 {
        for p in 0..3 {
            for q in p..3 {
                grad[p][q] = ddg[0][p][q];
            }
        }
    }
    grad
}

/// Lower triangle from the upper (`grad(2,1) = grad(1,2)`, ...).
fn symmetrize(g: &mut M3) {
    g[1][0] = g[0][1];
    g[2][0] = g[0][2];
    g[2][1] = g[1][2];
}

fn refuse(what: &str, i: usize) -> String {
    format!("scalar p pyramid: {what} of degree index {i} not ported")
}

/// `ddPyramidEdgePBasis(edge, i, u, v, w, invertEdge)`, `edge` 1-based.
fn dd_edge(edge: usize, i: usize, u: f64, v: f64, w: f64, invert: bool) -> Result<M3, String> {
    let local = EDGE_MAP[edge - 1];
    let pa = nodal(local[0], u, v, w);
    let pb = nodal(local[1], u, v, w);
    let dpa = d_nodal(local[0], u, v, w);
    let dpb = d_nodal(local[1], u, v, w);
    let ddpa = dd_nodal(local[0], u, v, w);
    let ddpb = dd_nodal(local[1], u, v, w);
    let (la, lb, dla, dlb) = if edge <= 4 {
        (l(local[0], u, v), l(local[1], u, v), d_l(local[0]), d_l(local[1]))
    } else {
        (tl(local[0], u, v, w), tl(local[1], u, v, w), d_tl(local[0]), d_tl(local[1]))
    };
    let mut phi_par = lb - la;
    let mut dphi_par = [dlb[0] - dla[0], dlb[1] - dla[1], dlb[2] - dla[2]];
    if invert {
        phi_par = -phi_par;
        dphi_par = [-dphi_par[0], -dphi_par[1], -dphi_par[2]];
    }
    let vphi = var_phi(i, phi_par).ok_or_else(|| refuse("varPhi", i))?;
    let dv = d_var_phi(i, phi_par).ok_or_else(|| refuse("dVarPhi", i))?;
    let ddv = dd_var_phi(i, phi_par).ok_or_else(|| refuse("ddVarPhi", i))?;
    let dvphi = [dv * dphi_par[0], dv * dphi_par[1], dv * dphi_par[2]];
    let mut ddvphi = [[0.0f64; 3]; 3];
    for p in 0..3 {
        for q in p..3 {
            ddvphi[p][q] = ddv * dphi_par[p] * dphi_par[q];
        }
    }
    // grad(a,b): the nine product-rule terms, three per statement.
    let term = |a: usize, b: usize| -> f64 {
        let mut g = 0.0;
        g = g + ddpa[a][b] * pb * vphi + dpa[b] * dpb[a] * vphi + dpa[b] * pb * dvphi[a];
        g = g + dpa[a] * dpb[b] * vphi + pa * ddpb[a][b] * vphi + pa * dpb[b] * dvphi[a];
        g = g + dpa[a] * pb * dvphi[b] + pa * dpb[a] * dvphi[b] + pa * pb * ddvphi[a][b];
        g
    };
    let mut grad = [[0.0f64; 3]; 3];
    for (a, b) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)] {
        grad[a][b] = term(a, b);
    }
    symmetrize(&mut grad);
    Ok(grad)
}

/// `ddPyramidFacePBasis(face, i, j, u, v, w, localNumbers)`, `face` 1-based.
fn dd_face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, local: [usize; 4]) -> Result<M3, String> {
    let leg = |k: usize, x: f64| legendre_p(k, x).ok_or_else(|| refuse("LegendreP", k));
    let dleg = |k: usize, x: f64| d_legendre_p(k, x).ok_or_else(|| refuse("dLegendreP", k));
    let ddleg = |k: usize, x: f64| dd_legendre_p(k, x).ok_or_else(|| refuse("ddLegendreP", k));
    if face == 1 {
        let pa = nodal(local[0], u, v, w);
        let pb = nodal(local[2], u, v, w);
        let dpa = d_nodal(local[0], u, v, w);
        let dpb = d_nodal(local[2], u, v, w);
        let ddpa = dd_nodal(local[0], u, v, w);
        let ddpb = dd_nodal(local[2], u, v, w);
        let (la, lb, lc) = (l(local[0], u, v), l(local[1], u, v), l(local[3], u, v));
        let (dla, dlb, dlc) = (d_l(local[0]), d_l(local[1]), d_l(local[3]));
        let legi = leg(i, lb - la)?;
        let legj = leg(j, lc - la)?;
        let (di, dj) = (dleg(i, lb - la)?, dleg(j, lc - la)?);
        let mut dlegi = [0.0; 3];
        let mut dlegj = [0.0; 3];
        for c in 0..3 {
            dlegi[c] = di * (dlb[c] - dla[c]);
            dlegj[c] = dj * (dlc[c] - dla[c]);
        }
        let (ddi, ddj) = (ddleg(i, lb - la)?, ddleg(j, lc - la)?);
        let mut ddlegi = [[ddi; 3]; 3];
        let mut ddlegj = [[ddj; 3]; 3];
        for p in 0..3 {
            for q in p..3 {
                ddlegi[p][q] = ddlegi[p][q] * (dlb[p] - dla[p]) * (dlb[q] - dla[q]);
                ddlegj[p][q] = ddlegj[p][q] * (dlc[p] - dla[p]) * (dlc[q] - dla[q]);
            }
        }
        // grad(a,b): the sixteen product-rule terms, four per statement.
        let term = |a: usize, b: usize| -> f64 {
            let mut g = 0.0;
            g = g + ddpa[a][b] * pb * legi * legj + dpa[b] * dpb[a] * legi * legj + dpa[b] * pb * dlegi[a] * legj + dpa[b] * pb * legi * dlegj[a];
            g = g + dpa[a] * dpb[b] * legi * legj + pa * ddpb[a][b] * legi * legj + pa * dpb[b] * dlegi[a] * legj + pa * dpb[b] * legi * dlegj[a];
            g = g + dpa[a] * pb * dlegi[b] * legj + pa * dpb[a] * dlegi[b] * legj + pa * pb * ddlegi[a][b] * legj + pa * pb * dlegi[b] * dlegj[a];
            g = g + dpa[a] * pb * legi * dlegj[b] + pa * dpb[a] * legi * dlegj[b] + pa * pb * dlegi[a] * dlegj[b] + pa * pb * legi * ddlegj[a][b];
            g
        };
        let mut grad = [[0.0f64; 3]; 3];
        for (a, b) in [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)] {
            grad[a][b] = term(a, b);
        }
        symmetrize(&mut grad);
        return Ok(grad);
    }
    let mut f = [0.0f64; 5];
    let mut df = [[0.0f64; 3]; 5];
    let mut ddf = [[[0.0f64; 3]; 3]; 5];
    for (k, &node) in local[..3].iter().enumerate() {
        f[k] = nodal(node, u, v, w);
        df[k] = d_nodal(node, u, v, w);
        ddf[k] = dd_nodal(node, u, v, w);
    }
    let (la, lb, lc) = (tl(local[0], u, v, w), tl(local[1], u, v, w), tl(local[2], u, v, w));
    let (dla, dlb, dlc) = (d_tl(local[0]), d_tl(local[1]), d_tl(local[2]));
    f[3] = leg(i, lb - la)?;
    f[4] = leg(j, 2.0 * lc - 1.0)?;
    let (di, dj) = (dleg(i, lb - la)?, dleg(j, 2.0 * lc - 1.0)?);
    for c in 0..3 {
        df[3][c] = di * (dlb[c] - dla[c]);
        df[4][c] = dj * 2.0 * dlc[c];
    }
    ddf[3] = [[ddleg(i, lb - la)?; 3]; 3];
    ddf[4] = [[ddleg(j, 2.0 * lc - 1.0)?; 3]; 3];
    for p in 0..3 {
        for q in p..3 {
            ddf[3][p][q] = ddf[3][p][q] * (dlb[p] - dla[p]) * (dlb[q] - dla[q]);
            ddf[4][p][q] = ddf[4][p][q] * 4.0 * dlc[p] * dlc[q];
        }
    }
    let mut grad = product_2nd(5, &mut f, &mut df, &mut ddf, 0);
    symmetrize(&mut grad);
    Ok(grad)
}

/// `ddPyramidBubblePBasis(i, j, k, u, v, w)`.
fn dd_bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64) -> Result<M3, String> {
    let s = w / sq2();
    let mut f = [0.0f64; 6];
    let mut df = [[0.0f64; 3]; 6];
    let mut ddf = [[[0.0f64; 3]; 3]; 6];
    for (m, node) in [1, 3, 5].into_iter().enumerate() {
        f[m] = nodal(node, u, v, w);
        df[m] = d_nodal(node, u, v, w);
        ddf[m] = dd_nodal(node, u, v, w);
    }
    let leg = |k: usize, x: f64| legendre_p(k, x).ok_or_else(|| refuse("LegendreP", k));
    let dleg = |k: usize, x: f64| d_legendre_p(k, x).ok_or_else(|| refuse("dLegendreP", k));
    let ddleg = |k: usize, x: f64| dd_legendre_p(k, x).ok_or_else(|| refuse("ddLegendreP", k));
    f[3] = leg(i, u)?;
    f[4] = leg(j, v)?;
    f[5] = leg(k, 2.0 * s - 1.0)?;
    df[3][0] = dleg(i, u)?;
    df[4][1] = dleg(j, v)?;
    df[5][2] = dleg(k, 2.0 * s - 1.0)? * 2.0 / sq2();
    ddf[3][0][0] = ddleg(i, u)?;
    ddf[4][1][1] = ddleg(j, v)?;
    ddf[5][2][2] = ddleg(k, 2.0 * s - 1.0)? * 2.0;
    let mut grad = product_2nd(6, &mut f, &mut df, &mut ddf, 0);
    symmetrize(&mut grad);
    Ok(grad)
}

/// `ddLBasisddx` of the first `nb` functions of the p pyramid `spec` at
/// `uvw`: the nodal functions (`EvalSecondDerivativesRef`), then the edge,
/// face and bubble functions in `EvalPElementBasis`' order. An edge is
/// inverted (`GIndexes(local(1)) > GIndexes(local(2))`) where its direction
/// differs from the map; the faces take their directions as `localNumbers`.
pub(crate) fn reference_dd(spec: &PElementSpec, uvw: [f64; 3], nb: usize) -> Result<Vec<M3>, String> {
    if spec.serendipity {
        return Err("p-Pyramid not implemented for serendipity scheme".into());
    }
    let [u, v, w] = uvw;
    let mut out: Vec<M3> = (1..=5).map(|n| dd_nodal(n, u, v, w)).collect();
    for e in 0..8 {
        let invert = spec.edge_dir[e] != EDGE_MAP[e];
        for k in 1..spec.edge_degree[e].max(1) as usize {
            out.push(dd_edge(e + 1, k + 1, u, v, w, invert)?);
        }
    }
    // Square face 1: i, j = 0..p-2.
    let p = spec.face_degree[0];
    for i in 0..=p - 2 {
        for j in 0..=p - 2 {
            out.push(dd_face(1, i as usize, j as usize, u, v, w, spec.face_dir[0])?);
        }
    }
    // Triangle faces 2..5: i = 0..p-3, j = 0..p-i-3.
    for f in 1..5 {
        let p = spec.face_degree[f];
        for i in 0..=p - 3 {
            for j in 0..=p - i - 3 {
                out.push(dd_face(f + 1, i as usize, j as usize, u, v, w, spec.face_dir[f])?);
            }
        }
    }
    let p = spec.bubble_p;
    for i in 0..=p - 3 {
        for j in 0..=p - i - 3 {
            for k in 0..=p - i - j - 3 {
                out.push(dd_bubble(i as usize, j as usize, k as usize, u, v, w)?);
            }
        }
    }
    if out.len() != nb {
        return Err(format!("scalar p pyramid: {} second derivatives, the basis has {nb} functions", out.len()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The analytic second derivatives agree with a central difference of
    /// the H1Basis gradients.
    #[test]
    fn second_derivatives_match_differenced_gradients() {
        // The reference directions, and edges 2, 5 and 7 inverted.
        let mut edges = EDGE_MAP;
        for e in [1, 4, 6] {
            edges[e].swap(0, 1);
        }
        for spec in [PElementSpec::uniform(605, 5, None, None).unwrap(), PElementSpec::uniform(605, 6, Some(&edges), None).unwrap()] {
            check(&spec);
        }
    }

    fn check(spec: &PElementSpec) {
        let cap = 400;
        let (mut val, mut grad) = (vec![0.0; cap], vec![[0.0; 3]; cap]);
        let uvw = [0.13, -0.21, 0.37];
        let nb = crate::h1_p_basis_spec(spec, uvw, &mut val, &mut grad).unwrap();
        let dd = reference_dd(spec, uvw, nb).unwrap();
        let h = 1e-6;
        for c in 0..3 {
            let (mut gp, mut gm) = (vec![[0.0; 3]; cap], vec![[0.0; 3]; cap]);
            let (mut p, mut m) = (uvw, uvw);
            p[c] += h;
            m[c] -= h;
            crate::h1_p_basis_spec(spec, p, &mut val, &mut gp).unwrap();
            crate::h1_p_basis_spec(spec, m, &mut val, &mut gm).unwrap();
            for q in 0..nb {
                for r in 0..3 {
                    let fd = (gp[q][r] - gm[q][r]) / (2.0 * h);
                    assert!((fd - dd[q][r][c]).abs() < 1e-5 * (1.0 + fd.abs()), "function {q} ({r},{c}): {fd} vs {}", dd[q][r][c]);
                }
            }
        }
    }
}
