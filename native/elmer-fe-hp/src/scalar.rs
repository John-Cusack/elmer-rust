//! The scalar `ElementInfo` path for p elements (ElemInfo.F90:331), as far
//! as it differs from the vectorised `ElementInfoVec` path that the rest of
//! this crate ports.
//!
//! A solver that calls `ElementInfo` gets its nodal functions from
//! `NodalBasisFunctions` / `NodalFirstDerivatives` (the `*NodalPBasisAll`
//! routines, ElementBasis.F90:2148, :2253), its edge functions from
//! PElementBase.F90's scalar `TriangleEdgePBasis` / `dTriangleEdgePBasis`
//! (each edge hand-expanded), and its geometry from `ElementMetric`
//! (ElemInfo.F90:9893), which divides by the metric determinant where
//! `ElementMetricVec` multiplies by its reciprocal. The values agree with
//! H1Basis.F90's to rounding. Matching them bit for bit matters when the
//! assembled matrix feeds an incomplete factorisation: a round-off entry
//! that one path leaves nonzero and the other cancels to zero changes
//! ILU(0)'s sparsity pattern (StokesPFEM).
//!
//! Ported so far, for degrees up to 9 (`varPhi` / `dVarPhi` / `dPhi`
//! cases 2-9). Their integer powers `x**n` are evaluated the way the
//! release build (gfortran `-O3`) does: GCC's `powi_table` addition chain
//! ([`pow`]). The debug build calls libgcc's square-and-multiply
//! `__powidf2` instead, which rounds differently from n = 5 on. Up to
//! degree 5 the two agree, which is what the debug-captured per-function
//! fixtures check.
//! * triangles (303): nodal and edge functions;
//! * quadrilaterals (404): nodal, edge and interior bubble functions, full
//!   scheme (`QuadEdgePBasis`, `QuadBubblePBasis` without `localNumbers`,
//!   PElementBase.F90:915, :981, :1168, :1219) and serendipity
//!   (`SD_QuadEdgePBasis`, `SD_QuadBubblePBasis`, :495, :657, :738, :786).
//!
//! * triangle bubbles of a 2D element (`TriangleBubblePBasis`,
//!   `dTriangleBubblePBasis`, PElementBase.F90), their variable powers
//!   through libgcc's `__powidf2` ([`powi_var`]) as both builds do;
//! * line bubbles (`LineBubblePBasis`, `Phi` / `dPhi`);
//! * the reference second derivatives `ElementInfo` takes to
//!   `GlobalSecondDerivatives` (ported here too, ElemInfo.F90:10663) for
//!   lines (`ddPhi`), triangles (`ddTriangleEdgePBasis`,
//!   `ddTriangleBubblePBasis`) and serendipity quads
//!   (`SD_ddQuadEdgePBasis`, `SD_ddQuadBubblePBasis`); the tetrahedron's
//!   are in `scalar_tetra`.
//!
//! Face-directed bubbles (a 2D element on a 3D face) and degrees above 9
//! keep the H1Basis values.

// Index loops mirror the Fortran's.
#![allow(clippy::needless_range_loop)]

/// `TriangleNodalPBasis(node, u, v)` (PElementBase.F90:1493), the form the
/// scalar edge functions use.
fn l(node: usize, u: f64, v: f64) -> f64 {
    let s3 = 3f64.sqrt();
    match node {
        1 => (1.0 - u - v / s3) / 2.0,
        2 => (1.0 + u - v / s3) / 2.0,
        _ => v / s3,
    }
}

/// `x**n` as gfortran `-O3` expands it: GCC's `powi_table` chain,
/// `x^n = x^(n - t[n]) * x^t[n]` (tree-ssa-math-opts.cc), for n up to 10.
pub(crate) fn pow(x: f64, n: usize) -> f64 {
    const T: [usize; 11] = [0, 0, 1, 2, 2, 3, 3, 4, 4, 6, 5];
    match n {
        0 => 1.0,
        1 => x,
        2 => x * x,
        _ => pow(x, n - T[n]) * pow(x, T[n]),
    }
}

/// `varPhi(i, x)` (PElementBase.F90:8600), cases 2-9.
pub(crate) fn var_phi(i: usize, x: f64) -> Option<f64> {
    let (x2, x4, x6) = (pow(x, 2), pow(x, 4), pow(x, 6));
    Some(match i {
        2 => -(6f64.sqrt()),
        3 => -(x * 10f64.sqrt()),
        4 => -((5.0 * x2 - 1.0) * 14f64.sqrt() / 4.0),
        5 => -(0.75 * (7.0 * x2 - 3.0) * x * 2f64.sqrt()),
        6 => -((21.0 * x4 - 14.0 * x2 + 1.0) * 22f64.sqrt() / 8.0),
        7 => -((33.0 * x4 - 30.0 * x2 + 5.0) * x * 26f64.sqrt() / 8.0),
        8 => -((429.0 * x6 - 495.0 * x4 + 135.0 * x2 - 5.0) * 30f64.sqrt() / 64.0),
        9 => -((715.0 * x6 - 1001.0 * x4 + 385.0 * x2 - 35.0) * x * 34f64.sqrt() / 64.0),
        _ => return None,
    })
}

/// `dVarPhi(i, x)` (PElementBase.F90:8709), cases 2-9.
pub(crate) fn d_var_phi(i: usize, x: f64) -> Option<f64> {
    let (x2, x4, x6) = (pow(x, 2), pow(x, 4), pow(x, 6));
    let (s26, s34) = (26f64.sqrt(), 34f64.sqrt());
    Some(match i {
        2 => 0.0,
        3 => -(10f64.sqrt()),
        4 => -(2.5 * x * 14f64.sqrt()),
        5 => -(15.75 * x2 * 2f64.sqrt()) + 2.25 * 2f64.sqrt(),
        6 => -(3.5 * x * (3.0 * x2 - 1.0) * 22f64.sqrt()),
        7 => -(20.625 * x4 * s26) + 11.25 * x2 * s26 - 0.625 * s26,
        8 => -(0.28125 * x * (143.0 * x4 - 110.0 * x2 + 15.0) * 30f64.sqrt()),
        9 => -(78.203125 * x6 * s34) + 78.203125 * x4 * s34 - 18.046875 * x2 * s34 + 0.546875 * s34,
        _ => return None,
    })
}

/// `TriangleNodalPBasisAll` and `dTriangleNodalPBasisAll`
/// (PElementBase.F90:1531, :1629) into `val[0..3]`, `grad[0..3]`.
pub(crate) fn triangle_nodal(u: f64, v: f64, val: &mut [f64], grad: &mut [[f64; 3]]) {
    let half = 1.0 / 2.0;
    let c3 = 1.0 / 3f64.sqrt();
    let c6 = 3f64.sqrt() / 6.0;
    val[0] = half * (1.0 - u - c3 * v);
    val[1] = half * (1.0 + u - c3 * v);
    val[2] = c3 * v;
    grad[0] = [-half, -c6, 0.0];
    grad[1] = [half, -c6, 0.0];
    grad[2] = [0.0, 2.0 * c6, 0.0];
}

/// `TriangleEdgePBasis(edge, i, u, v, invert)` and `dTriangleEdgePBasis`
/// (PElementBase.F90:1660, :1740) for `edge` in 1..=3 and `i` = degree.
/// `None` beyond the ported degrees.
pub(crate) fn triangle_edge(
    edge: usize,
    i: usize,
    u: f64,
    v: f64,
    invert: bool,
) -> Option<(f64, [f64; 2])> {
    let s3 = 3f64.sqrt();
    let (a, b, c) = (s3 / 6.0, s3 / 3.0, s3 / 2.0);
    Some(match edge {
        1 => {
            let (l1, l2) = (l(1, u, v), l(2, u, v));
            let value = l1 * l2 * var_phi(i, if invert { l1 - l2 } else { l2 - l1 })?;
            let x = if invert { -u } else { u };
            let vphi = var_phi(i, x)?;
            let dv = d_var_phi(i, x)?;
            let g0 = if invert {
                -(0.5 * l2 * vphi) + 0.5 * l1 * vphi - l1 * l2 * dv
            } else {
                -(0.5 * l2 * vphi) + 0.5 * l1 * vphi + l1 * l2 * dv
            };
            let g1 = -(a * l2 * vphi) - a * l1 * vphi;
            (value, [g0, g1])
        }
        2 => {
            let (l2, l3) = (l(2, u, v), l(3, u, v));
            let x = if invert { l2 - l3 } else { l3 - l2 };
            let vphi = var_phi(i, x)?;
            let dv = d_var_phi(i, x)?;
            let value = l2 * l3 * vphi;
            if invert {
                (
                    value,
                    [
                        0.5 * l3 * vphi + 0.5 * l2 * l3 * dv,
                        -(a * l3 * vphi) + b * l2 * vphi - c * l2 * l3 * dv,
                    ],
                )
            } else {
                (
                    value,
                    [
                        0.5 * l3 * vphi - 0.5 * l2 * l3 * dv,
                        -(a * l3 * vphi) + b * l2 * vphi + c * l2 * l3 * dv,
                    ],
                )
            }
        }
        _ => {
            let (l1, l3) = (l(1, u, v), l(3, u, v));
            let x = if invert { l3 - l1 } else { l1 - l3 };
            let vphi = var_phi(i, x)?;
            let dv = d_var_phi(i, x)?;
            let value = l1 * l3 * vphi;
            if invert {
                (
                    value,
                    [
                        -(0.5 * l3 * vphi) + 0.5 * l1 * l3 * dv,
                        -(a * l3 * vphi) + b * l1 * vphi + c * l1 * l3 * dv,
                    ],
                )
            } else {
                (
                    value,
                    [
                        -(0.5 * l3 * vphi) - 0.5 * l1 * l3 * dv,
                        -(a * l3 * vphi) + b * l1 * vphi - c * l1 * l3 * dv,
                    ],
                )
            }
        }
    })
}

/// `QuadNodalPBasis(node, u, v)` and `dQuadNodalPBasis` (PElementBase.F90:327,
/// :384), the forms the quad edge functions use.
fn quad_n(node: usize, u: f64, v: f64) -> (f64, [f64; 2]) {
    match node {
        1 => (
            (1.0 - u) * (1.0 - v) / 4.0,
            [-((1.0 - v) / 4.0), -((1.0 - u) / 4.0)],
        ),
        2 => (
            (1.0 + u) * (1.0 - v) / 4.0,
            [(1.0 - v) / 4.0, -((1.0 + u) / 4.0)],
        ),
        3 => (
            (1.0 + u) * (1.0 + v) / 4.0,
            [(1.0 + v) / 4.0, (1.0 + u) / 4.0],
        ),
        _ => (
            (1.0 - u) * (1.0 + v) / 4.0,
            [-((1.0 + v) / 4.0), (1.0 - u) / 4.0],
        ),
    }
}

/// `QuadL(which, u, v)` and `dQuadL`.
fn quad_l(node: usize, u: f64, v: f64) -> (f64, [f64; 2]) {
    match node {
        1 => ((2.0 - u - v) / 2.0, [-0.5, -0.5]),
        2 => ((2.0 + u - v) / 2.0, [0.5, -0.5]),
        3 => ((2.0 + u + v) / 2.0, [0.5, 0.5]),
        _ => ((2.0 - u + v) / 2.0, [-0.5, 0.5]),
    }
}

/// `QuadEdgePBasis(edge, i, u, v, invert)` and `dQuadEdgePBasis`, edge in
/// 1..=4 on `getQuadEdgeMap` ((1,2), (2,3), (4,3), (1,4)).
pub(crate) fn quad_edge(
    edge: usize,
    i: usize,
    u: f64,
    v: f64,
    invert: bool,
) -> Option<(f64, [f64; 2])> {
    let [a, b] = [[1, 2], [2, 3], [4, 3], [1, 4]][edge - 1];
    let ((na, dna), (nb, dnb)) = (quad_n(a, u, v), quad_n(b, u, v));
    let ((la, dla), (lb, dlb)) = (quad_l(a, u, v), quad_l(b, u, v));
    let (mut par, mut dpar) = (lb - la, [dlb[0] - dla[0], dlb[1] - dla[1]]);
    if invert {
        par = -par;
        dpar = [-dpar[0], -dpar[1]];
    }
    let vphi = var_phi(i, par)?;
    let dv = d_var_phi(i, par)?;
    let dvphi = [dv * dpar[0], dv * dpar[1]];
    let g = |k: usize| dna[k] * nb * vphi + na * dnb[k] * vphi + na * nb * dvphi[k];
    Some((na * nb * vphi, [g(0), g(1)]))
}

/// `Phi(i, x) = varPhi(i, x) (1 - x**2) / 4` (PElementBase.F90:8329) and
/// `dPhi` (:8380), cases 2-9.
pub(crate) fn phi(i: usize, x: f64) -> Option<f64> {
    Some(var_phi(i, x)? * (1.0 - x * x) / 4.0)
}

pub(crate) fn d_phi(i: usize, x: f64) -> Option<f64> {
    let (x2, x4, x6, x8) = (pow(x, 2), pow(x, 4), pow(x, 6), pow(x, 8));
    Some(match i {
        2 => 6f64.sqrt() * x / 2.0,
        3 => 10f64.sqrt() * (3.0 * x2 - 1.0) / 4.0,
        4 => 14f64.sqrt() * x * (5.0 * x2 - 3.0) / 4.0,
        5 => 3.0 / 16.0 * 2f64.sqrt() * (35.0 * x4 - 30.0 * x2 + 3.0),
        6 => 22f64.sqrt() * x * (63.0 * x4 - 70.0 * x2 + 15.0) / 16.0,
        7 => 26f64.sqrt() * (231.0 * x6 - 315.0 * x4 + 105.0 * x2 - 5.0) / 32.0,
        8 => 30f64.sqrt() * x * (429.0 * x6 - 693.0 * x4 + 315.0 * x2 - 35.0) / 32.0,
        9 => 34f64.sqrt() * (6435.0 * x8 - 12012.0 * x6 + 6930.0 * x4 - 1260.0 * x2 + 35.0) / 256.0,
        _ => return None,
    })
}

/// `QuadBubblePBasis(i, j, u, v)` and `dQuadBubblePBasis` without
/// `localNumbers`: `Phi(i+2, u) Phi(j+2, v)`.
pub(crate) fn quad_bubble(i: usize, j: usize, u: f64, v: f64) -> Option<(f64, [f64; 2])> {
    let (pu, pv) = (phi(i + 2, u)?, phi(j + 2, v)?);
    Some((pu * pv, [d_phi(i + 2, u)? * pv, pu * d_phi(j + 2, v)?]))
}

/// `SD_QuadEdgePBasis(edge, i, u, v, invert)` and `SD_dQuadEdgePBasis`.
pub fn sd_quad_edge(
    edge: usize,
    i: usize,
    u: f64,
    v: f64,
    invert: bool,
) -> Option<(f64, [f64; 2])> {
    // The edge's variable runs along u (edges 1, 3) or v (2, 4), reversed
    // when inverted; `c` is the cross factor 1/2 (1 -/+ v) or 1/2 (1 -/+ u).
    let s = if invert { -1.0 } else { 1.0 };
    Some(match edge {
        1 => {
            let x = s * u;
            (
                0.5 * (1.0 - v) * phi(i, x)?,
                [s * (0.5 * (1.0 - v) * d_phi(i, x)?), -(0.5 * phi(i, x)?)],
            )
        }
        2 => {
            let x = s * v;
            (
                0.5 * (1.0 + u) * phi(i, x)?,
                [0.5 * phi(i, x)?, s * (0.5 * (u + 1.0) * d_phi(i, x)?)],
            )
        }
        3 => {
            let x = s * u;
            (
                0.5 * (1.0 + v) * phi(i, x)?,
                [s * (0.5 * (1.0 + v) * d_phi(i, x)?), 0.5 * phi(i, x)?],
            )
        }
        _ => {
            let x = s * v;
            (
                0.5 * (1.0 - u) * phi(i, x)?,
                [-(0.5 * phi(i, x)?), s * (0.5 * (1.0 - u) * d_phi(i, x)?)],
            )
        }
    })
}

/// `SD_QuadBubblePBasis(i, j, u, v)` and `SD_dQuadBubblePBasis` without
/// `localNumbers`: `Phi(i, u) Phi(j, v)`.
pub(crate) fn sd_quad_bubble(i: usize, j: usize, u: f64, v: f64) -> Option<(f64, [f64; 2])> {
    let (pu, pv) = (phi(i, u)?, phi(j, v)?);
    Some((pu * pv, [d_phi(i, u)? * pv, pu * d_phi(j, v)?]))
}

/// `ElementMetric` (ElemInfo.F90:9893) for a 1D or 2D element in a `cdim`
/// coordinate system: `dx` from the first `n` functions, then `detJ`
/// and `LtoGMap`. `Err` for a degenerate element.
pub(crate) fn element_metric(
    dim: usize,
    cdim: usize,
    xyz: &[[f64; 3]],
    dl: &[[f64; 3]],
) -> Result<(f64, [[f64; 3]; 3]), String> {
    element_metric_full(dim, cdim, xyz, dl).map(|(detg, _, l2g)| (detg, l2g))
}

type Mat3 = [[f64; 3]; 3];

/// [`element_metric`] with the contravariant `Metric` too (a 3D element's
/// from `InvertMatrix3x3`, LinearAlgebra.F90:830): `(detJ, Metric,
/// LtoGMap)`.
pub(crate) fn element_metric_full(
    dim: usize,
    cdim: usize,
    xyz: &[[f64; 3]],
    dl: &[[f64; 3]],
) -> Result<(f64, Mat3, Mat3), String> {
    let n = xyz.len().min(dl.len());
    let mut dx = [[0.0f64; 3]; 3];
    for i in 0..dim {
        for k in 0..3 {
            let mut s = 0.0;
            for m in 0..n {
                s += xyz[m][k] * dl[m][i];
            }
            dx[k][i] = s;
        }
    }
    let mut g = [[0.0f64; 3]; 3];
    for i in 0..dim {
        for j in 0..dim {
            let mut s = 0.0;
            for k in 0..cdim {
                s += dx[k][i] * dx[k][j];
            }
            g[i][j] = s;
        }
    }
    let eps = f64::EPSILON.powi(dim as i32);
    let mut metric = [[0.0f64; 3]; 3];
    let detg = match dim {
        1 => {
            let d = g[0][0];
            if d <= eps {
                return Err("degenerate 1D element".into());
            }
            metric[0][0] = 1.0 / d;
            d.sqrt()
        }
        2 => {
            let d = g[0][0] * g[1][1] - g[0][1] * g[1][0];
            if d <= eps {
                return Err("degenerate 2D element".into());
            }
            metric[0][0] = g[1][1] / d;
            metric[0][1] = -g[0][1] / d;
            metric[1][0] = -g[1][0] / d;
            metric[1][1] = g[0][0] / d;
            d.sqrt()
        }
        _ => {
            let d = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1])
                + g[0][1] * (g[1][2] * g[2][0] - g[1][0] * g[2][2])
                + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
            if d <= eps {
                return Err("degenerate 3D element".into());
            }
            // InvertMatrix3x3(G, GI, detG).
            let s = 1.0 / d;
            metric[0][0] = s * (g[1][1] * g[2][2] - g[2][1] * g[1][2]);
            metric[1][0] = -s * (g[1][0] * g[2][2] - g[2][0] * g[1][2]);
            metric[2][0] = s * (g[1][0] * g[2][1] - g[2][0] * g[1][1]);
            metric[0][1] = -s * (g[0][1] * g[2][2] - g[2][1] * g[0][2]);
            metric[1][1] = s * (g[0][0] * g[2][2] - g[2][0] * g[0][2]);
            metric[2][1] = -s * (g[0][0] * g[2][1] - g[2][0] * g[0][1]);
            metric[0][2] = s * (g[0][1] * g[1][2] - g[1][1] * g[0][2]);
            metric[1][2] = -s * (g[0][0] * g[1][2] - g[1][0] * g[0][2]);
            metric[2][2] = s * (g[0][0] * g[1][1] - g[1][0] * g[0][1]);
            d.sqrt()
        }
    };
    let mut l2g = [[0.0f64; 3]; 3];
    for i in 0..cdim {
        for j in 0..dim {
            let mut s = 0.0;
            for k in 0..dim {
                s += dx[i][k] * metric[k][j];
            }
            l2g[i][j] = s;
        }
    }
    Ok((detg, metric, l2g))
}

/// `TriangleBubblePBasis(i, j, u, v)` and `dTriangleBubblePBasis` without
/// `localNumbers` (a 2D element's bubble).
pub(crate) fn triangle_bubble(i: usize, j: usize, u: f64, v: f64) -> (f64, [f64; 2]) {
    let (la, lb, lc) = (l(1, u, v), l(2, u, v), l(3, u, v));
    let s3 = 3f64.sqrt();
    let dla = [-1.0 / 2.0, -s3 / 6.0];
    let dlb = [1.0 / 2.0, -s3 / 6.0];
    let dlc = [0.0, s3 / 3.0];
    let (ji, ni) = (i as i32, j as i32);
    let value = la * lb * lc * powi_var(lb - la, ji) * powi_var(2.0 * lc - 1.0, ni);
    let lb_laj = to_exp_var(lb - la, ji);
    let lc_1n = to_exp_var(2.0 * lc - 1.0, ni);
    let mut grad = [0.0; 2];
    for k in 0..2 {
        grad[k] = dla[k] * lb * lc * lb_laj * lc_1n
            + la * dlb[k] * lc * lb_laj * lc_1n
            + la * lb * dlc[k] * lb_laj * lc_1n
            + la * lb * lc * f64::from(ji) * to_exp_var(lb - la, ji - 1) * (dlb[k] - dla[k]) * lc_1n
            + la * lb * lc * lb_laj * f64::from(ni) * to_exp_var(2.0 * lc - 1.0, ni - 1) * (2.0 * dlc[k]);
    }
    (value, grad)
}

/// `x**n` for a variable integer `n` (libgcc `__powidf2`, which gfortran
/// calls in both builds): square and multiply, `1 / x**-n` for `n < 0`.
pub(crate) fn powi_var(x: f64, m: i32) -> f64 {
    let mut n = m.unsigned_abs();
    let mut x = x;
    let mut y = if n % 2 == 1 { x } else { 1.0 };
    loop {
        n >>= 1;
        if n == 0 {
            break;
        }
        x *= x;
        if n % 2 == 1 {
            y *= x;
        }
    }
    if m < 0 {
        1.0 / y
    } else {
        y
    }
}

/// `toExp(x, n)` with a variable `n`, as `ddTriangleBubblePBasis` calls it.
fn to_exp_var(x: f64, n: i32) -> f64 {
    if n == 0 {
        1.0
    } else if x == 0.0 {
        0.0
    } else {
        powi_var(x, n)
    }
}

/// `ddTriangleEdgePBasis(edge, i, u, v, invert)` (PElementBase.F90:1841):
/// the reference second derivatives of a triangle edge function. `None`
/// beyond the ported degrees (`ddVarPhi` 2-9).
pub(crate) fn dd_triangle_edge(edge: usize, i: usize, u: f64, v: f64, invert: bool) -> Option<[[f64; 2]; 2]> {
    let half = 1.0 / 2.0;
    let c3 = 1.0 / 3f64.sqrt();
    let (dl1u, dl2u, dl3u) = (-half, half, 0.0);
    let (dl1v, dl2v, dl3v) = (-half * c3, -half * c3, c3);
    let (dlau, dlbu, dlav, dlbv, la, lb) = match edge {
        1 => (dl1u, dl2u, dl1v, dl2v, l(1, u, v), l(2, u, v)),
        2 => (dl2u, dl3u, dl2v, dl3v, l(2, u, v), l(3, u, v)),
        _ => (dl3u, dl1u, dl3v, dl1v, l(3, u, v), l(1, u, v)),
    };
    let (sgn, var_arg) = if invert { (-1.0, -(lb - la)) } else { (1.0, lb - la) };
    let dd = crate::scalar_tetra::dd_var_phi(i, var_arg)?;
    let vp = var_phi(i, var_arg)?;
    let dv = sgn * d_var_phi(i, var_arg)?;
    let (tu, tv) = (dlbu - dlau, dlbv - dlav);
    let g11 = la * lb * (tu * tu) * dd + 2.0 * (dlau * lb + la * dlbu) * tu * dv + (dlau * dlbu + dlau * dlbu) * vp;
    let g12 = la * lb * tu * tv * dd
        + (dlav * lb + la * dlbv) * tu * dv
        + (dlau * lb + la * dlbu) * tv * dv
        + (dlau * dlbv + dlav * dlbu) * vp;
    let g22 = la * lb * (tv * tv) * dd + 2.0 * (dlav * lb + la * dlbv) * tv * dv + (dlav * dlbv + dlav * dlbv) * vp;
    Some([[g11, g12], [g12, g22]])
}

/// `ddTriangleBubblePBasis(j, n, u, v)` without `localNumbers`
/// (PElementBase.F90:2083), each sum in the Fortran's order.
pub(crate) fn dd_triangle_bubble(j: usize, n: usize, u: f64, v: f64) -> [[f64; 2]; 2] {
    let (la, lb, lc) = (l(1, u, v), l(2, u, v), l(3, u, v));
    let s3 = 3f64.sqrt();
    let dla = [-1.0 / 2.0, -s3 / 6.0];
    let dlb = [1.0 / 2.0, -s3 / 6.0];
    let dlc = [0.0, s3 / 3.0];
    let (j, n) = (j as i32, n as i32);
    let lb_laj = to_exp_var(lb - la, j);
    let lc_1n = to_exp_var(2.0 * lc - 1.0, n);
    let tj = f64::from(j) * to_exp_var(lb - la, j - 1);
    let tn = f64::from(n) * to_exp_var(2.0 * lc - 1.0, n - 1) * 2.0;
    let dlb_laj = [tj * (dlb[0] - dla[0]), tj * (dlb[1] - dla[1])];
    let dlc_1n = [tn * dlc[0], tn * dlc[1]];
    let dd_lb_laj = f64::from(j * (j - 1)) * to_exp_var(lb - la, j - 2);
    let dd_lc_1n = f64::from(n * (n - 1)) * to_exp_var(2.0 * lc - 1.0, n - 2);
    let first = |a: usize, b: usize| {
        dla[a] * (dlb[b] * (lc * lb_laj * lc_1n) + dlc[b] * (lb * lb_laj * lc_1n) + dlb_laj[b] * (lb * lc * lc_1n) + dlc_1n[b] * (lb * lc * lb_laj))
            + dlb[a]
                * (dla[b] * (lc * lb_laj * lc_1n) + dlc[b] * (la * lb_laj * lc_1n) + dlb_laj[b] * (la * lc * lc_1n) + dlc_1n[b] * (la * lc * lb_laj))
            + dlc[a]
                * (dla[b] * (lb * lb_laj * lc_1n) + dlb[b] * (la * lb_laj * lc_1n) + dlb_laj[b] * (la * lb * lc_1n) + dlc_1n[b] * (la * lb * lb_laj))
            + dlb_laj[a] * (dla[b] * (lb * lc * lc_1n) + dlb[b] * (la * lc * lc_1n) + dlc[b] * (la * lb * lc_1n) + dlc_1n[b] * (la * lb * lc))
            + dlc_1n[a] * (dla[b] * (lb * lc * lb_laj) + dlb[b] * (la * lc * lb_laj) + dlc[b] * (la * lb * lb_laj) + dlb_laj[b] * (la * lb * lc))
    };
    let pj = la * lb * lc * lc_1n;
    let pn = la * lb * lc * lb_laj;
    let (t0, t1) = (dlb[0] - dla[0], dlb[1] - dla[1]);
    let g11 = first(0, 0) + dd_lb_laj * pj * (t0 * t0) + dd_lc_1n * pn * 4.0 * (dlc[0] * dlc[0]);
    let g12 = first(0, 1) + dd_lb_laj * pj * t0 * t1 + dd_lc_1n * pn * 4.0 * dlc[0] * dlc[1];
    let g22 = first(1, 1) + dd_lb_laj * pj * (t1 * t1) + dd_lc_1n * pn * 4.0 * (dlc[1] * dlc[1]);
    [[g11, g12], [g12, g22]]
}

/// `ddPhi(i, x)` (PElementBase.F90:8490), cases 2-9. The integer
/// products (`5 * 3*x**2`) fold to one integer first.
pub(crate) fn dd_phi(i: usize, x: f64) -> Option<f64> {
    Some(match i {
        2 => 6f64.sqrt() / 2.0,
        3 => 10f64.sqrt() * 3.0 * 2.0 * x / 4.0,
        4 => 14f64.sqrt() * (15.0 * pow(x, 2) - 3.0) / 4.0,
        5 => 3.0 / 16.0 * 2f64.sqrt() * (140.0 * pow(x, 3) - 60.0 * x),
        6 => 22f64.sqrt() * (315.0 * pow(x, 4) - 210.0 * pow(x, 2) + 15.0) / 16.0,
        7 => 26f64.sqrt() * (1386.0 * pow(x, 5) - 1260.0 * pow(x, 3) + 210.0 * x) / 32.0,
        8 => 30f64.sqrt() * (3003.0 * pow(x, 6) - 3465.0 * pow(x, 4) + 945.0 * pow(x, 2) - 35.0) / 32.0,
        9 => 34f64.sqrt() * (51480.0 * pow(x, 7) - 72072.0 * pow(x, 5) + 27720.0 * pow(x, 3) - 2520.0 * x) / 256.0,
        _ => return None,
    })
}

/// `LineBubblePBasis(i, u, invert)`, `dLineBubblePBasis` and
/// `ddLineBubblePBasis` (PElementBase.F90:185-300): `Phi`, `dPhi` and
/// `ddPhi` at `-u` when inverted (the gradient without the chain rule's
/// sign, as the Fortran).
pub(crate) fn line_bubble(i: usize, u: f64, invert: bool) -> Option<(f64, f64, f64)> {
    let x = if invert { -u } else { u };
    Some((phi(i, x)?, d_phi(i, x)?, dd_phi(i, x)?))
}

/// `SD_ddQuadEdgePBasis(edge, i, u, v, invert)` (PElementBase.F90:566).
pub(crate) fn dd_sd_quad_edge(edge: usize, i: usize, u: f64, v: f64, invert: bool) -> Option<[[f64; 2]; 2]> {
    let (g11, g12, g22) = match (edge, invert) {
        (1, false) => ((1.0 - v) * dd_phi(i, u)?, -d_phi(i, u)?, 0.0),
        (1, true) => ((1.0 - v) * dd_phi(i, -u)?, d_phi(i, -u)?, 0.0),
        (2, false) => (0.0, d_phi(i, v)?, (1.0 + u) * dd_phi(i, v)?),
        (2, true) => (0.0, -d_phi(i, -v)?, (1.0 + u) * dd_phi(i, -v)?),
        (3, false) => ((1.0 + v) * dd_phi(i, u)?, d_phi(i, u)?, 0.0),
        (3, true) => ((1.0 + v) * dd_phi(i, -u)?, -d_phi(i, -u)?, 0.0),
        (_, false) => (0.0, -d_phi(i, v)?, (1.0 - u) * dd_phi(i, v)?),
        (_, true) => (0.0, d_phi(i, -v)?, (1.0 - u) * dd_phi(i, -v)?),
    };
    let (g11, g12, g22) = (g11 / 2.0, g12 / 2.0, g22 / 2.0);
    Some([[g11, g12], [g12, g22]])
}

/// `SD_ddQuadBubblePBasis(i, j, u, v)` without `localNumbers`
/// (PElementBase.F90:839), which `EvalPElementBasis` calls for a face's
/// bubbles too.
pub(crate) fn dd_sd_quad_bubble(i: usize, j: usize, u: f64, v: f64) -> Option<[[f64; 2]; 2]> {
    let g12 = d_phi(i, u)? * d_phi(j, v)?;
    Some([[dd_phi(i, u)? * phi(j, v)?, g12], [g12, phi(i, u)? * dd_phi(j, v)?]])
}

/// `GlobalSecondDerivatives` (ElemInfo.F90:10663): the global second
/// derivatives of the first `nd` functions from their reference gradients
/// `dl` and second derivatives `ddl`, the element `Metric` and the nodal
/// coordinates `xyz` (`Nodes % x(1:nd)`, zero past those given).
pub(crate) fn global_second_derivatives(
    dim: usize,
    cdim: usize,
    xyz: &[[f64; 3]],
    dl: &[[f64; 3]],
    ddl: &[[[f64; 3]; 3]],
    metric: &[[f64; 3]; 3],
    nd: usize,
) -> Vec<[[f64; 3]; 3]> {
    let x = |k: usize, c: usize| xyz.get(k).map_or(0.0, |p| p[c]);
    let mut dx = [[0.0f64; 3]; 3];
    for i in 0..dim {
        for c in 0..cdim {
            let mut s = 0.0;
            for k in 0..nd {
                s += x(k, c) * dl[k][i];
            }
            dx[c][i] = s;
        }
    }
    let mut ddx = [[[0.0f64; 3]; 3]; 3];
    for i in 0..dim {
        for j in 0..dim {
            for c in 0..3 {
                let mut s = 0.0;
                for k in 0..nd {
                    s += ddl[k][i][j] * x(k, c);
                }
                ddx[c][i][j] = s;
            }
        }
    }
    let mut c2 = [[[0.0f64; 3]; 3]; 3];
    for i in 0..dim {
        for j in 0..dim {
            for k in 0..dim {
                let mut s = 0.0;
                for l in 0..cdim {
                    s += ddx[l][i][j] * dx[l][k];
                }
                c2[i][j][k] = s;
            }
        }
    }
    let mut c1 = [[[0.0f64; 3]; 3]; 3];
    for i in 0..dim {
        for j in 0..dim {
            for k in 0..dim {
                let mut s = 0.0;
                for l in 0..dim {
                    s += metric[k][l] * c2[i][j][l];
                }
                c1[i][j][k] = s;
            }
        }
    }
    let mut values = vec![[[0.0f64; 3]; 3]; nd];
    for q in 0..nd {
        let df = dl[q];
        let mut ddf = ddl[q];
        for i in 0..dim {
            for j in 0..dim {
                let mut s = 0.0;
                for k in 0..dim {
                    s -= c1[i][j][k] * df[k];
                }
                ddf[i][j] += s;
            }
        }
        let mut cddf = [[0.0f64; 3]; 3];
        for i in 0..dim {
            for j in 0..dim {
                let mut s = 0.0;
                for k in 0..dim {
                    for l in 0..dim {
                        s += metric[i][k] * metric[j][l] * ddf[k][l];
                    }
                }
                cddf[i][j] = s;
            }
        }
        for i in 0..cdim {
            for j in 0..cdim {
                let mut s = 0.0;
                for k in 0..dim {
                    for l in 0..dim {
                        s += dx[i][k] * dx[j][l] * cddf[k][l];
                    }
                }
                values[q][i][j] = s;
            }
        }
    }
    values
}

#[cfg(test)]
mod tests {
    /// The scalar triangle bubble is `H1Basis`'s away from `Lb == La` and
    /// stays finite on it (`toExp`), where `0 * (Lb-La)**(-1)` is NaN.
    #[test]
    fn triangle_bubble_is_finite_on_the_symmetry_line() {
        let (v0, g0) = triangle_bubble(0, 0, 0.0, 0.1);
        assert!(v0.is_finite() && g0.iter().all(|x| x.is_finite()), "{v0} {g0:?}");
        for &(u, v) in &[(0.3, 0.4), (-0.2, 0.9)] {
            let mut val = vec![0.0; 1];
            let mut grad = vec![[0.0; 3]; 1];
            let mut nb = 0;
            crate::triangle::triangle_bubble_p(u, v, 3, &mut val, &mut nb, None);
            nb = 0;
            crate::triangle::d_triangle_bubble_p(u, v, 3, &mut grad, &mut nb, None);
            let (b, g) = triangle_bubble(0, 0, u, v);
            assert!((b - val[0]).abs() < 1e-15, "{b} {}", val[0]);
            assert!((g[0] - grad[0][0]).abs() < 1e-14 && (g[1] - grad[0][1]).abs() < 1e-14, "{g:?} {:?}", grad[0]);
        }
    }

    use super::*;

    /// The hand-expanded scalar gradients are the derivatives of the values.
    #[test]
    fn edge_gradients_differentiate_the_values() {
        let (u, v, h) = (0.13, 0.41, 1e-6);
        for edge in 1..=3 {
            for i in 2..=9 {
                for invert in [false, true] {
                    let (_, g) = triangle_edge(edge, i, u, v, invert).unwrap();
                    let f = |u: f64, v: f64| triangle_edge(edge, i, u, v, invert).unwrap().0;
                    let du = (f(u + h, v) - f(u - h, v)) / (2.0 * h);
                    let dv = (f(u, v + h) - f(u, v - h)) / (2.0 * h);
                    assert!(
                        (g[0] - du).abs() < 1e-7 && (g[1] - dv).abs() < 1e-7,
                        "edge {edge} i {i} inv {invert}: {g:?} vs {du} {dv}"
                    );
                }
            }
        }
        assert!(triangle_edge(1, 10, u, v, false).is_none());
    }

    #[test]
    fn quad_gradients_differentiate_the_values() {
        let (u, v, h) = (0.13, -0.41, 1e-6);
        let check = |f: &dyn Fn(f64, f64) -> (f64, [f64; 2]), what: &str| {
            let (_, g) = f(u, v);
            let du = (f(u + h, v).0 - f(u - h, v).0) / (2.0 * h);
            let dv = (f(u, v + h).0 - f(u, v - h).0) / (2.0 * h);
            assert!(
                (g[0] - du).abs() < 1e-7 && (g[1] - dv).abs() < 1e-7,
                "{what}: {g:?} vs {du} {dv}"
            );
        };
        for edge in 1..=4 {
            for i in 2..=9 {
                for invert in [false, true] {
                    check(
                        &|u, v| quad_edge(edge, i, u, v, invert).unwrap(),
                        &format!("edge {edge} i {i} {invert}"),
                    );
                }
            }
        }
        for i in 0..=3 {
            for j in 0..=3 {
                check(
                    &|u, v| quad_bubble(i, j, u, v).unwrap(),
                    &format!("bubble {i} {j}"),
                );
            }
        }
        assert!(quad_bubble(8, 0, u, v).is_none());
        for edge in 1..=4 {
            for i in 2..=9 {
                for invert in [false, true] {
                    check(
                        &|u, v| sd_quad_edge(edge, i, u, v, invert).unwrap(),
                        &format!("sd edge {edge} i {i} {invert}"),
                    );
                }
            }
        }
        for i in 2..=3 {
            for j in 2..=3 {
                check(
                    &|u, v| sd_quad_bubble(i, j, u, v).unwrap(),
                    &format!("sd bubble {i} {j}"),
                );
            }
        }
    }
}
