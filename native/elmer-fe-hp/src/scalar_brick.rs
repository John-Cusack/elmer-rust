//! The p brick (808) of the scalar `ElementInfo` path: PElementBase.F90's
//! functions in the order of `EvalPElementBasis` (ElemInfo.F90:1495-1640).
//!
//! The nodal functions (`BrickNodalPBasisAll`) are H1Basis's already; the
//! edge, face and bubble functions evaluate `Phi = varPhi (1 - x**2) / 4`
//! where H1Basis expands the polynomial, so the two agree to rounding only.
//! That rounding is visible: the MINI brick (`p:1 b:4`) has a pressure
//! checkerboard in the null space of its divergence, whose amplitude in the
//! direct solution is set by the round-off left in the matrix.

use crate::maps::edge_map;
use crate::pbasis::PElementSpec;
use crate::pelement_base::{brick_bubble, brick_edge, brick_face, sd_brick_bubble, sd_brick_edge, sd_brick_face, ValGrad};

/// Writes the scalar edge, face and bubble functions over the H1Basis ones
/// in `val` / `grad` (which hold all `nb` functions); one of a degree past
/// the ported cases keeps its H1Basis value, as `scalar.rs` does. `Err` when
/// the scalar loops do not list exactly `nb` functions.
pub(crate) fn brick_reference(
    s: &PElementSpec,
    uvw: [f64; 3],
    val: &mut [f64],
    grad: &mut [[f64; 3]],
    nb: usize,
) -> Result<(), String> {
    let [u, v, w] = uvw;
    let map = edge_map(808).ok_or("no brick edge map")?;
    let mut q = 8;
    let mut put = |f: Option<ValGrad>| {
        if let (Some((value, g)), true) = (f, q < nb) {
            val[q] = value;
            grad[q] = g;
        }
        q += 1;
    };
    for e in 0..12 {
        // `invert`: the edge's first map node has the larger global index.
        let invert = s.edge_dir[e] != map[e];
        for i in 2..=s.edge_degree[e].max(1) as usize {
            put(if s.serendipity { sd_brick_edge(e + 1, i, u, v, w, invert) } else { brick_edge(e + 1, i, u, v, w, invert) });
        }
    }
    for f in 0..6 {
        let p = s.face_degree[f].max(0) as usize;
        let dir = s.face_dir[f];
        if s.serendipity {
            for i in 2..=p.saturating_sub(2) {
                for j in 2..=p - i {
                    put(sd_brick_face(f + 1, i, j, u, v, w, dir));
                }
            }
        } else if p >= 2 {
            for i in 0..=p - 2 {
                for j in 0..=p - 2 {
                    put(brick_face(i, j, u, v, w, dir));
                }
            }
        }
    }
    let p = s.bubble_p.max(0) as usize;
    if s.serendipity {
        for i in 2..=p.saturating_sub(4) {
            for j in 2..=p - i - 2 {
                for k in 2..=p - i - j {
                    put(sd_brick_bubble(i, j, k, u, v, w));
                }
            }
        }
    } else if p >= 2 {
        for i in 0..=p - 2 {
            for j in 0..=p - 2 {
                for k in 0..=p - 2 {
                    put(brick_bubble(i, j, k, u, v, w));
                }
            }
        }
    }
    if q == nb {
        Ok(())
    } else {
        Err(format!("scalar p brick: {q} functions, the layout has {nb}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pbasis::h1_p_basis_spec;

    /// The scalar loops list the functions of `H1Basis_BrickEdgeP`,
    /// `FaceP` and `BubbleP` in the same order, with reversed edges and
    /// permuted faces, and agree with them to rounding.
    #[test]
    fn scalar_brick_agrees_with_h1basis() {
        let x = [0.31, -0.47, 0.83];
        for serendipity in [true, false] {
            for p in 1..=8u8 {
                let mut s = PElementSpec::uniform(808, p, None, None).unwrap();
                s.serendipity = serendipity;
                for e in [0, 3, 7, 10] {
                    s.edge_dir[e].swap(0, 1);
                }
                s.face_dir[2] = [5, 1, 2, 6];
                s.face_dir[4] = [7, 8, 4, 3];
                let (mut val, mut grad) = (vec![0.0; 1000], vec![[0.0; 3]; 1000]);
                let nb = h1_p_basis_spec(&s, x, &mut val, &mut grad).unwrap();
                let (val0, grad0) = (val.clone(), grad.clone());
                brick_reference(&s, x, &mut val, &mut grad, nb).unwrap();
                for q in 0..nb {
                    assert!((val[q] - val0[q]).abs() < 1e-12, "sd {serendipity} p {p} function {q}: {} {}", val[q], val0[q]);
                    for k in 0..3 {
                        assert!((grad[q][k] - grad0[q][k]).abs() < 1e-11, "sd {serendipity} p {p} gradient {q}");
                    }
                }
            }
        }
    }
}
