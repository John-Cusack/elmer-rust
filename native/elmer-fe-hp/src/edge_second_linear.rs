//! `EdgeElementInfo`'s Nedelec basis of the second kind of degree 1
//! (`SecondFamily = .TRUE.`, `BasisDegree = 1`; ElemInfo.F90:4761-4858 for
//! triangles, :5330-5458 for tetrahedra): two DOFs per edge, the Whitney
//! form and a gradient, none on the faces. Each is the edge's `l = 1, 2`
//! function of the degree-2 basis ([`edge_element_info_second`]), the same
//! `sfun`, `tfun` of the same `WorkBasis`.

use crate::edge::{edge_element_info_second, EdgeEval};
use elmer_core::mesh::ElementType;

/// DOFs of one edge (`EDOFs`).
pub const EDGE_DOFS: usize = 2;
/// `EDOFs` of the degree-2 basis the functions are taken from.
const EDGE_DOFS_2: usize = 3;

/// `EdgeElementInfo( ..., SecondFamily = .TRUE., BasisDegree = 1,
/// ApplyPiolaTransform = .TRUE. )` on a 303 (6 functions) or 504 (12)
/// element: the basis and its curl after the Piola transformation, the
/// p-reference nodal `Basis` and `dBasisdx`.
#[allow(clippy::type_complexity)]
pub fn edge_element_info_second_linear(
    etype: ElementType,
    nodes: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
    cdim: usize,
) -> Result<(EdgeEval, Vec<f64>, Vec<[f64; 3]>), String> {
    let edges = match etype.0 {
        303 => 3,
        504 => 6,
        c => return Err(format!("Second Kind Basis on element type {c}")),
    };
    let (ev, basis, dbasis) = edge_element_info_second(etype, nodes, gindex, uvw, cdim)?;
    let pick = |v: &[[f64; 3]]| (0..EDGE_DOFS * edges).map(|i| v[EDGE_DOFS_2 * (i / EDGE_DOFS) + i % EDGE_DOFS]).collect::<Vec<_>>();
    Ok((EdgeEval { dofs: EDGE_DOFS * edges, det: ev.det, edge: pick(&ev.edge), curl: pick(&ev.curl) }, basis, dbasis))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::edge::edge_element_info;

    const TET: [[f64; 3]; 4] = [[0.1, 0.0, 0.2], [1.3, 0.1, 0.0], [0.2, 0.9, 0.1], [0.0, 0.3, 1.1]];
    const EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

    /// The second function of edge `ij` is `grad(L_i L_j)`, curl free, and
    /// the first the Whitney form of the first-kind basis.
    #[test]
    fn tetra_functions_are_whitney_forms_and_gradients() {
        let g = [7i64, 3, 9, 1];
        let p = [-0.2, 0.4, 0.5];
        let (ev, l, dl) = edge_element_info_second_linear(ElementType(504), &TET, &g, p, 3).unwrap();
        let first = edge_element_info(ElementType(504), &TET, &g, p, 1, 3).unwrap();
        assert_eq!((ev.dofs, ev.edge.len(), ev.curl.len()), (12, 12, 12));
        assert_eq!(ev.det, first.det);
        for (k, &[i, j]) in EDGES.iter().enumerate() {
            for c in 0..3 {
                let grad = l[i] * dl[j][c] + l[j] * dl[i][c];
                assert!((ev.edge[2 * k + 1][c] - grad).abs() < 1e-14, "edge {k}");
                assert_eq!(ev.curl[2 * k + 1][c], 0.0);
                assert!((ev.edge[2 * k][c] - first.edge[k][c]).abs() < 1e-14, "edge {k}");
                assert!((ev.curl[2 * k][c] - first.curl[k][c]).abs() < 1e-13, "edge {k}");
            }
        }
    }

    /// A face's basis is the tangential trace of the tetrahedron's.
    #[test]
    fn triangle_is_the_trace_of_the_tetra() {
        let g = [7i64, 3, 9, 1];
        let s3 = 3.0f64.sqrt();
        // The face 1, 2, 3 is w = 0 of the p reference tetrahedron.
        let p = [0.1, 0.3 * s3, 0.0];
        let (tet, _, _) = edge_element_info_second_linear(ElementType(504), &TET, &g, p, 3).unwrap();
        let (tri, _, _) = edge_element_info_second_linear(ElementType(303), &TET[..3], &g[..3], p, 3).unwrap();
        assert_eq!(tri.dofs, 6);
        for t in [1, 2] {
            let a: [f64; 3] = std::array::from_fn(|c| TET[t][c] - TET[0][c]);
            let along = |w: &[f64; 3]| (0..3).map(|c| w[c] * a[c]).sum::<f64>();
            for k in 0..6 {
                assert!((along(&tet.edge[k]) - along(&tri.edge[k])).abs() < 1e-13, "function {k}");
            }
            // The other edges' functions have no trace on the face.
            assert!(tet.edge[6..12].iter().all(|w| along(w).abs() < 1e-13));
        }
    }

    #[test]
    fn other_elements_are_refused() {
        assert!(edge_element_info_second_linear(ElementType(808), &[[0.0; 3]; 8], &[1; 8], [0.0; 3], 3).is_err());
    }
}
