//! The p tetrahedron (504) of the scalar `ElementInfo` path: nodal
//! functions from `TetraNodalPBasisAll` / `dTetraNodalPBasisAll`
//! (`NodalBasisFunctions`, ElementBasis.F90:2148), edge, face and bubble
//! functions with their first and second reference derivatives from
//! PElementBase.F90 (`TetraEdgePBasis` :4158, `TetraFacePBasis` :4493,
//! `TetraBubblePBasis` :4936 and their `d`/`dd` forms), in the order
//! `EvalPElementBasis` (ElemInfo.F90:1055) appends them.
//!
//! Each expression keeps the Fortran's operation order, so the values are
//! those of the release build (gfortran `-O3`, no FMA): constant integer
//! powers `x**n` follow GCC's `powi_table` chain ([`pow`]). The edge, face
//! and bubble functions build on the per-node `TetraNodalPBasis` /
//! `dTetraNodalPBasis`, whose rounding differs from the `*All` forms the
//! nodal functions take.
//!
//! Ported for degrees up to 9 (`varPhi` cases 2-9, `LegendreP` 0-10);
//! higher degrees are refused.

// Index loops and expressions mirror the Fortran's.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::excessive_precision)]

use crate::scalar::{d_var_phi, pow, var_phi};

fn s(x: f64) -> f64 {
    x.sqrt()
}

/// `ddVarPhi(i, x)` (PElementBase.F90:8829), cases 2-9. The integer
/// products (`3 * 3*x**2`, `143 * 5*x**4`) fold to one integer first.
pub(crate) fn dd_var_phi(i: usize, x: f64) -> Option<f64> {
    Some(match i {
        2 | 3 => 0.0,
        4 => -(0.5e1 / 0.2e1 * s(0.14e2)),
        5 => -(0.63e2 / 0.4e1 * 2.0 * x * s(0.2e1)),
        6 => -(0.7e1 / 0.2e1 * (9.0 * pow(x, 2) - 1.0) * s(0.22e2)),
        7 => -(0.165e3 / 0.8e1 * 4.0 * pow(x, 3) * s(0.26e2)) + 0.45e2 / 0.4e1 * 2.0 * x * s(0.26e2),
        8 => -(0.9e1 / 0.32e2 * (715.0 * pow(x, 4) - 330.0 * pow(x, 2) + 15.0) * s(0.30e2)),
        9 => {
            -(0.5005e4 / 0.64e2 * 6.0 * pow(x, 5) * s(0.34e2)) + 0.5005e4 / 0.64e2 * 4.0 * pow(x, 3) * s(0.34e2)
                - 0.1155e4 / 0.64e2 * 2.0 * x * s(0.34e2)
        }
        _ => return None,
    })
}

/// `LegendreP(l, x)` (PElementBase.F90:8955), cases 0-10.
pub(crate) fn legendre_p(l: usize, x: f64) -> Option<f64> {
    Some(match l {
        0 => 1.0,
        1 => x,
        2 => -0.1e1 / 0.2e1 + 0.3e1 / 0.2e1 * pow(x, 2),
        3 => 0.5e1 / 0.2e1 * pow(x, 3) - 0.3e1 / 0.2e1 * x,
        4 => 0.3e1 / 0.8e1 + 0.35e2 / 0.8e1 * pow(x, 4) - 0.15e2 / 0.4e1 * pow(x, 2),
        5 => 0.63e2 / 0.8e1 * pow(x, 5) - 0.35e2 / 0.4e1 * pow(x, 3) + 0.15e2 / 0.8e1 * x,
        6 => -0.5e1 / 0.16e2 + 0.231e3 / 0.16e2 * pow(x, 6) - 0.315e3 / 0.16e2 * pow(x, 4) + 0.105e3 / 0.16e2 * pow(x, 2),
        7 => 0.429e3 / 0.16e2 * pow(x, 7) - 0.693e3 / 0.16e2 * pow(x, 5) + 0.315e3 / 0.16e2 * pow(x, 3) - 0.35e2 / 0.16e2 * x,
        8 => {
            0.35e2 / 0.128e3 + 0.6435e4 / 0.128e3 * pow(x, 8) - 0.3003e4 / 0.32e2 * pow(x, 6) + 0.3465e4 / 0.64e2 * pow(x, 4)
                - 0.315e3 / 0.32e2 * pow(x, 2)
        }
        9 => {
            0.12155e5 / 0.128e3 * pow(x, 9) - 0.6435e4 / 0.32e2 * pow(x, 7) + 0.9009e4 / 0.64e2 * pow(x, 5) - 0.1155e4 / 0.32e2 * pow(x, 3)
                + 0.315e3 / 0.128e3 * x
        }
        10 => {
            -0.63e2 / 0.256e3 + 0.46189e5 / 0.256e3 * pow(x, 10) - 0.109395e6 / 0.256e3 * pow(x, 8) + 0.45045e5 / 0.128e3 * pow(x, 6)
                - 0.15015e5 / 0.128e3 * pow(x, 4)
                + 0.3465e4 / 0.256e3 * pow(x, 2)
        }
        _ => return None,
    })
}

/// `dLegendreP(l, x)` (PElementBase.F90:9108), cases 0-10.
pub(crate) fn d_legendre_p(l: usize, x: f64) -> Option<f64> {
    Some(match l {
        0 => 0.0,
        1 => 1.0,
        2 => 3.0 * x,
        3 => 0.15e2 / 0.2e1 * pow(x, 2) - 0.3e1 / 0.2e1,
        4 => 0.35e2 / 0.2e1 * pow(x, 3) - 0.15e2 / 0.2e1 * x,
        5 => 0.315e3 / 0.8e1 * pow(x, 4) - 0.105e3 / 0.4e1 * pow(x, 2) + 0.15e2 / 0.8e1,
        6 => 0.693e3 / 0.8e1 * pow(x, 5) - 0.315e3 / 0.4e1 * pow(x, 3) + 0.105e3 / 0.8e1 * x,
        7 => 0.3003e4 / 0.16e2 * pow(x, 6) - 0.3465e4 / 0.16e2 * pow(x, 4) + 0.945e3 / 0.16e2 * pow(x, 2) - 0.35e2 / 0.16e2,
        8 => 0.6435e4 / 0.16e2 * pow(x, 7) - 0.9009e4 / 0.16e2 * pow(x, 5) + 0.3465e4 / 0.16e2 * pow(x, 3) - 0.315e3 / 0.16e2 * x,
        9 => {
            0.109395e6 / 0.128e3 * pow(x, 8) - 0.45045e5 / 0.32e2 * pow(x, 6) + 0.45045e5 / 0.64e2 * pow(x, 4) - 0.3465e4 / 0.32e2 * pow(x, 2)
                + 0.315e3 / 0.128e3
        }
        10 => {
            0.230945e6 / 0.128e3 * pow(x, 9) - 0.109395e6 / 0.32e2 * pow(x, 7) + 0.135135e6 / 0.64e2 * pow(x, 5) - 0.15015e5 / 0.32e2 * pow(x, 3)
                + 0.3465e4 / 0.128e3 * x
        }
        _ => return None,
    })
}

/// `ddLegendreP(l, x)` (PElementBase.F90:9256), cases 0-10.
pub(crate) fn dd_legendre_p(l: usize, x: f64) -> Option<f64> {
    Some(match l {
        0 | 1 => 0.0,
        2 => 3.0,
        3 => 0.15e2 / 0.2e1 * 2.0 * x,
        4 => 0.35e2 / 0.2e1 * 3.0 * pow(x, 2) - 0.15e2 / 0.2e1,
        5 => 0.315e3 / 0.8e1 * 4.0 * pow(x, 3) - 0.105e3 / 0.4e1 * 2.0 * x,
        6 => 0.693e3 / 0.8e1 * 5.0 * pow(x, 4) - 0.315e3 / 0.4e1 * 3.0 * pow(x, 2) + 0.105e3 / 0.8e1,
        7 => 0.3003e4 / 0.16e2 * 6.0 * pow(x, 5) - 0.3465e4 / 0.16e2 * 4.0 * pow(x, 3) + 0.945e3 / 0.16e2 * 2.0 * x,
        8 => 0.6435e4 / 0.16e2 * 7.0 * pow(x, 6) - 0.9009e4 / 0.16e2 * 5.0 * pow(x, 4) + 0.3465e4 / 0.16e2 * 3.0 * pow(x, 2) - 0.315e3 / 0.16e2,
        9 => {
            0.109395e6 / 0.128e3 * 8.0 * pow(x, 7) - 0.45045e5 / 0.32e2 * 6.0 * pow(x, 5) + 0.45045e5 / 0.64e2 * 4.0 * pow(x, 3)
                - 0.3465e4 / 0.32e2 * 2.0 * x
        }
        10 => {
            0.230945e6 / 0.128e3 * 9.0 * pow(x, 8) - 0.109395e6 / 0.32e2 * 7.0 * pow(x, 6) + 0.135135e6 / 0.64e2 * 5.0 * pow(x, 4)
                - 0.15015e5 / 0.32e2 * 3.0 * pow(x, 2)
                + 0.3465e4 / 0.128e3
        }
        _ => return None,
    })
}

/// `TetraNodalPBasisAll` (PElementBase.F90:4044).
fn nodal_all(u: f64, v: f64, w: f64) -> [f64; 4] {
    let half = 1.0 / 2.0;
    let (c3, c6, c8) = (1.0 / s(3.0), 1.0 / s(6.0), s(3.0 / 8.0));
    [half * (1.0 - u - c3 * v - c6 * w), half * (1.0 + u - c3 * v - c6 * w), c3 * v - half * c6 * w, c8 * w]
}

/// `dTetraNodalPBasisAll` (PElementBase.F90:4121).
fn d_nodal_all() -> [[f64; 3]; 4] {
    let half = 1.0 / 2.0;
    let (c3, c6, c8) = (1.0 / s(3.0), 1.0 / s(6.0), s(3.0 / 8.0));
    [[-half, -c3 * half, -c6 * half], [half, -c3 * half, -c6 * half], [0.0, c3, -c6 * half], [0.0, 0.0, c8]]
}

/// `TetraNodalPBasis(node, u, v, w)` (PElementBase.F90:4003), node 1-4.
fn l(node: usize, u: f64, v: f64, w: f64) -> f64 {
    match node {
        1 => 1.0 / 2.0 * (1.0 - u - v / s(3.0) - w / s(6.0)),
        2 => 1.0 / 2.0 * (1.0 + u - v / s(3.0) - w / s(6.0)),
        3 => s(3.0) / 3.0 * (v - w / s(8.0)),
        _ => s(3.0 / 8.0) * w,
    }
}

/// `dTetraNodalPBasis(node, u, v, w)` (PElementBase.F90:4072).
fn dl(node: usize) -> [f64; 3] {
    match node {
        1 => [-1.0 / 2.0, -(s(3.0) / 6.0), -(s(6.0) / 12.0)],
        2 => [1.0 / 2.0, -(s(3.0) / 6.0), -(s(6.0) / 12.0)],
        3 => [0.0, s(3.0) / 3.0, -(s(6.0) / 12.0)],
        _ => [0.0, 0.0, s(6.0) / 4.0],
    }
}

/// The nodes `(a, b)` of `TetraEdgePBasis`'s edge (1-6) on a tetrahedron
/// of type `t`.
fn edge_nodes(edge: usize, t: i32) -> (usize, usize) {
    match edge {
        1 => (1, 2),
        2 if t == 2 => (3, 2),
        2 => (2, 3),
        3 => (1, 3),
        4 => (1, 4),
        5 => (2, 4),
        _ => (3, 4),
    }
}

/// The values, reference gradients and (when asked) reference second
/// derivatives of a scalar p tetrahedron's functions.
pub(crate) type TetraBasis = (Vec<f64>, Vec<[f64; 3]>, Vec<[[f64; 3]; 3]>);

/// `TetraEdgePBasis`, `dTetraEdgePBasis` and (with `dd`)
/// `ddTetraEdgePBasis` (PElementBase.F90:4158, :4241, :4347).
pub(crate) fn edge(edge: usize, i: usize, u: f64, v: f64, w: f64, t: i32, dd: bool) -> Option<(f64, [f64; 3], [[f64; 3]; 3])> {
    let (a, b) = edge_nodes(edge, t);
    let (la, lb) = (l(a, u, v, w), l(b, u, v, w));
    // The Fortran multiplies in node order (L2*L3*varPhi(i, L3-L2) for
    // the reversed edge 2 of a type 2 tetrahedron); a product of two
    // factors rounds the same either way.
    let value = la * lb * var_phi(i, lb - la)?;
    let (dla, dlb) = (dl(a), dl(b));
    let mut dlb_la = [0.0; 3];
    for c in 0..3 {
        dlb_la[c] = dlb[c] - dla[c];
    }
    let vphi = var_phi(i, lb - la)?;
    let dv = d_var_phi(i, lb - la)?;
    let mut grad = [0.0; 3];
    for c in 0..3 {
        grad[c] = dla[c] * lb * vphi + la * dlb[c] * vphi + la * lb * dv * dlb_la[c];
    }
    let mut g = [[0.0; 3]; 3];
    if dd {
        let ddv = dd_var_phi(i, lb - la)?;
        for (p, q) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)] {
            let mut x = 0.0;
            x += dla[p] * (dlb[q] * vphi + lb * dv * dlb_la[q]);
            x += dlb[p] * (dla[q] * vphi + la * dv * dlb_la[q]);
            x += dla[q] * lb * dv * dlb_la[p];
            x += la * dlb[q] * dv * dlb_la[p];
            x += if p == q { la * lb * ddv * pow(dlb_la[p], 2) } else { la * lb * ddv * dlb_la[q] * dlb_la[p] };
            g[p][q] = x;
            g[q][p] = x;
        }
    }
    Some((value, grad, g))
}

/// The nodes `(a, b, c)` of `dTetraFacePBasis`'s face (1-4) on a
/// tetrahedron of type `t`.
fn face_nodes(face: usize, t: i32) -> (usize, usize, usize) {
    match face {
        1 if t == 2 => (1, 3, 2),
        1 => (1, 2, 3),
        2 => (1, 2, 4),
        3 if t == 2 => (3, 2, 4),
        3 => (2, 3, 4),
        _ => (1, 3, 4),
    }
}

/// `TetraFacePBasis`, `dTetraFacePBasis` and (with `dd`)
/// `ddTetraFacePBasis` (PElementBase.F90:4493, :4579, :4696).
pub(crate) fn face(face: usize, i: usize, j: usize, u: f64, v: f64, w: f64, t: i32, dd: bool) -> Option<(f64, [f64; 3], [[f64; 3]; 3])> {
    let (a, b, c) = face_nodes(face, t);
    let (la, lb, lc) = (l(a, u, v, w), l(b, u, v, w), l(c, u, v, w));
    // The value multiplies in node order (`L1*L2*L3`, `L2*L3*L4`, ...).
    let mut ln = [a, b, c];
    ln.sort_unstable();
    let (l0, l1, l2) = (l(ln[0], u, v, w), l(ln[1], u, v, w), l(ln[2], u, v, w));
    let value = l0 * l1 * l2 * legendre_p(i, lb - la)? * legendre_p(j, 2.0 * lc - 1.0)?;
    let (dla, dlb, dlc) = (dl(a), dl(b), dl(c));
    let legi = legendre_p(i, lb - la)?;
    let legj = legendre_p(j, 2.0 * lc - 1.0)?;
    let dli = d_legendre_p(i, lb - la)?;
    let dlj = d_legendre_p(j, 2.0 * lc - 1.0)?;
    let mut grad = [0.0; 3];
    for k in 0..3 {
        grad[k] = dla[k] * lb * lc * legi * legj
            + la * dlb[k] * lc * legi * legj
            + la * lb * dlc[k] * legi * legj
            + la * lb * lc * dli * (dlb[k] - dla[k]) * legj
            + la * lb * lc * legi * dlj * 2.0 * dlc[k];
    }
    let mut g = [[0.0; 3]; 3];
    if dd {
        let ddli = dd_legendre_p(i, lb - la)?;
        let ddlj = dd_legendre_p(j, 2.0 * lc - 1.0)?;
        // grad(p,q) as the Fortran writes it for p <= q: three product-rule
        // groups by the first factor's p-derivative, then the remaining
        // derivatives of the Legendre factors in p.
        for (p, q) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)] {
            let mut x = 0.0;
            x += dla[p]
                * (dlb[q] * lc * legi * legj + lb * dlc[q] * legi * legj + lb * lc * dli * (dlb[q] - dla[q]) * legj + lb * lc * legi * dlj * 2.0 * dlc[q]);
            x += dlb[p]
                * (dla[q] * lc * legi * legj + la * dlc[q] * legi * legj + la * lc * dli * (dlb[q] - dla[q]) * legj + la * lc * legi * dlj * 2.0 * dlc[q]);
            x += dlc[p]
                * (dla[q] * lb * legi * legj + la * dlb[q] * legi * legj + la * lb * dli * (dlb[q] - dla[q]) * legj + la * lb * legi * dlj * 2.0 * dlc[q]);
            // `(dLb(p)-dLa(p))**2` and `dLc(p)**2` on the diagonal, the two
            // factors one after the other off it.
            let ddi = if p == q {
                la * lb * lc * ddli * pow(dlb[p] - dla[p], 2) * legj
            } else {
                la * lb * lc * ddli * (dlb[p] - dla[p]) * (dlb[q] - dla[q]) * legj
            };
            x = x
                + dla[q] * lb * lc * dli * (dlb[p] - dla[p]) * legj
                + la * dlb[q] * lc * dli * (dlb[p] - dla[p]) * legj
                + la * lb * dlc[q] * dli * (dlb[p] - dla[p]) * legj
                + ddi
                + la * lb * lc * dli * (dlb[p] - dla[p]) * dlj * 2.0 * dlc[q];
            let ddj = if p == q {
                la * lb * lc * legi * ddlj * 4.0 * pow(dlc[p], 2)
            } else {
                la * lb * lc * legi * ddlj * 4.0 * dlc[p] * dlc[q]
            };
            x = x
                + dla[q] * lb * lc * legi * dlj * 2.0 * dlc[p]
                + la * dlb[q] * lc * legi * dlj * 2.0 * dlc[p]
                + la * lb * dlc[q] * legi * dlj * 2.0 * dlc[p]
                + la * lb * lc * dli * (dlb[q] - dla[q]) * dlj * 2.0 * dlc[p]
                + ddj;
            g[p][q] = x;
            g[q][p] = x;
        }
    }
    Some((value, grad, g))
}

/// `TetraBubblePBasis`, `dTetraBubblePBasis` and (with `dd`)
/// `ddTetraBubblePBasis` (PElementBase.F90:4936, :4971, :5024).
pub(crate) fn bubble(i: usize, j: usize, k: usize, u: f64, v: f64, w: f64, dd: bool) -> Option<(f64, [f64; 3], [[f64; 3]; 3])> {
    let (l1, l2, l3, l4) = (l(1, u, v, w), l(2, u, v, w), l(3, u, v, w), l(4, u, v, w));
    let value = l1 * l2 * l3 * l4 * legendre_p(i, l2 - l1)? * legendre_p(j, 2.0 * l3 - 1.0)? * legendre_p(k, 2.0 * l4 - 1.0)?;
    let (dl1, dl2, dl3, dl4) = (dl(1), dl(2), dl(3), dl(4));
    let a = legendre_p(i, l2 - l1)?;
    let b = legendre_p(j, 2.0 * l3 - 1.0)?;
    let c = legendre_p(k, 2.0 * l4 - 1.0)?;
    let (dai, dbj, dck) = (d_legendre_p(i, l2 - l1)?, d_legendre_p(j, 2.0 * l3 - 1.0)?, d_legendre_p(k, 2.0 * l4 - 1.0)?);
    let mut grad = [0.0; 3];
    for m in 0..3 {
        let da = dai * (dl2[m] - dl1[m]);
        let db = dbj * 2.0 * dl3[m];
        let dc = dck * 2.0 * dl4[m];
        grad[m] = (dl1[m] * l2 * l3 * l4 + l1 * dl2[m] * l3 * l4 + l1 * l2 * dl3[m] * l4 + l1 * l2 * l3 * dl4[m]) * a * b * c
            + l1 * l2 * l3 * l4 * (da * b * c + a * db * c + a * b * dc);
    }
    let mut g = [[0.0; 3]; 3];
    if dd {
        let l12 = l1 * l2;
        let mut dl12 = [0.0; 3];
        let mut ddl12 = [[0.0; 3]; 3];
        let l34 = l3 * l4;
        let mut dl34 = [0.0; 3];
        let mut ddl34 = [[0.0; 3]; 3];
        for m in 0..3 {
            dl12[m] = dl1[m] * l2 + l1 * dl2[m];
            dl34[m] = dl3[m] * l4 + l3 * dl4[m];
        }
        for p in 0..3 {
            for q in p..3 {
                ddl12[p][q] = dl1[p] * dl2[q] + dl1[q] * dl2[p];
                ddl34[p][q] = dl3[p] * dl4[q] + dl3[q] * dl4[p];
            }
        }
        let l1234 = l12 * l34;
        let mut dl1234 = [0.0; 3];
        let mut ddl1234 = [[0.0; 3]; 3];
        for m in 0..3 {
            dl1234[m] = dl12[m] * l34 + l12 * dl34[m];
        }
        for p in 0..3 {
            for q in p..3 {
                ddl1234[p][q] = ddl12[p][q] * l34 + dl12[p] * dl34[q] + dl12[q] * dl34[p] + l12 * ddl34[p][q];
            }
        }
        let (g1, g2, g3) = (a, b, c);
        let mut dg1 = [0.0; 3];
        let mut dg2 = [0.0; 3];
        let mut dg3 = [0.0; 3];
        for m in 0..3 {
            dg1[m] = dai * (dl2[m] - dl1[m]);
            dg2[m] = dbj * 2.0 * dl3[m];
            dg3[m] = dck * 2.0 * dl4[m];
        }
        let r = dd_legendre_p(i, l2 - l1)?;
        let s_ = dd_legendre_p(j, 2.0 * l3 - 1.0)?;
        let t = dd_legendre_p(k, 2.0 * l4 - 1.0)?;
        let mut ddg1 = [[0.0; 3]; 3];
        let mut ddg2 = [[0.0; 3]; 3];
        let mut ddg3 = [[0.0; 3]; 3];
        for p in 0..3 {
            for q in p..3 {
                ddg1[p][q] = r * (dl2[p] - dl1[p]) * (dl2[q] - dl1[q]);
                ddg2[p][q] = s_ * 4.0 * dl3[p] * dl3[q];
                ddg3[p][q] = t * 4.0 * dl4[p] * dl4[q];
            }
        }
        let g12 = g1 * g2;
        let mut dg12 = [0.0; 3];
        let mut ddg12 = [[0.0; 3]; 3];
        for m in 0..3 {
            dg12[m] = dg1[m] * g2 + g1 * dg2[m];
        }
        for p in 0..3 {
            for q in p..3 {
                ddg12[p][q] = ddg1[p][q] * g2 + dg1[p] * dg2[q] + dg1[q] * dg2[p] + g1 * ddg2[p][q];
            }
        }
        let g123 = g12 * g3;
        let mut dg123 = [0.0; 3];
        let mut ddg123 = [[0.0; 3]; 3];
        for m in 0..3 {
            dg123[m] = dg12[m] * g3 + g12 * dg3[m];
        }
        for p in 0..3 {
            for q in p..3 {
                ddg123[p][q] = ddg12[p][q] * g3 + dg12[p] * dg3[q] + dg12[q] * dg3[p] + g12 * ddg3[p][q];
            }
        }
        for p in 0..3 {
            for q in p..3 {
                let x = ddl1234[p][q] * g123 + dl1234[p] * dg123[q] + dl1234[q] * dg123[p] + l1234 * ddg123[p][q];
                g[p][q] = x;
                g[q][p] = x;
            }
        }
    }
    Some((value, grad, g))
}

/// The tetrahedron's reference basis on the scalar path at `(u, v, w)`:
/// values, reference gradients and (with `dd`) reference second
/// derivatives (the nodal functions' are zero), appended in
/// `EvalPElementBasis` order. `edofs` functions per edge, faces of degree
/// `face_p` (`0` for none), bubbles of degree `bubble_p` (`0` for none),
/// tetrahedron type `t` (1 or 2). `Err` past the ported degrees.
pub(crate) fn tetra_basis(
    uvw: [f64; 3],
    edofs: usize,
    face_p: usize,
    bubble_p: usize,
    t: i32,
    dd: bool,
) -> Result<TetraBasis, String> {
    let [u, v, w] = uvw;
    let unported = || format!("scalar p tetrahedron basis: degree past 9 (edge dofs {edofs}, face p {face_p}, bubble p {bubble_p})");
    let mut val: Vec<f64> = nodal_all(u, v, w).to_vec();
    let mut grad: Vec<[f64; 3]> = d_nodal_all().to_vec();
    let mut ddl: Vec<[[f64; 3]; 3]> = vec![[[0.0; 3]; 3]; 4];
    let mut push = |f: Option<(f64, [f64; 3], [[f64; 3]; 3])>| -> Result<(), String> {
        let (a, b, c) = f.ok_or_else(unported)?;
        val.push(a);
        grad.push(b);
        ddl.push(c);
        Ok(())
    };
    for e in 1..=6 {
        for k in 1..=edofs {
            push(edge(e, k + 1, u, v, w, t, dd))?;
        }
    }
    if face_p >= 3 {
        for f in 1..=4 {
            for i in 0..=face_p - 3 {
                for j in 0..=face_p - i - 3 {
                    push(face(f, i, j, u, v, w, t, dd))?;
                }
            }
        }
    }
    if bubble_p >= 4 {
        for i in 0..=bubble_p - 4 {
            for j in 0..=bubble_p - i - 4 {
                for k in 0..=bubble_p - i - j - 4 {
                    push(bubble(i, j, k, u, v, w, dd))?;
                }
            }
        }
    }
    Ok((val, grad, ddl))
}
