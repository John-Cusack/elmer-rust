//! The 2-D face (edge) table of `FindMeshEdges2D` (MeshBasics.F90) as the
//! particle march uses it, and the robust segment tests of ParticleUtils.F90
//! (`SegmentElementIntersection2`, `SegmentElementInside`) on top of
//! `LineFaceIntersection2` (ElementGeometry.F90).
//!
//! Quadratic elements (306, 408, 409) have quadratic edges (203: the two
//! corners, then the midside node), but the march only uses their corners:
//! `LineFaceIntersection2` intersects with the straight line through the
//! edge's first two nodes (`ElementCode / 100` corners), and the robust
//! march's element centre and bounding box take all the element's nodes
//! (`GetElementNOFNodes`), as [`element_nodes`] gives them.

use std::collections::HashMap;

use elmer_core::{ElemId, MeshView};

pub(crate) type V3 = [f64; 3];

/// One edge: its two corner nodes in the order of the first element that
/// met it, the midside node of a quadratic edge, and its bulk parents
/// (1-based element indexes, 0 for none).
#[derive(Clone, Debug)]
pub(crate) struct Face {
    pub nodes: [u32; 2],
    pub mid: Option<u32>,
    pub left: usize,
    pub right: usize,
}

pub(crate) struct Faces {
    pub faces: Vec<Face>,
    /// `Element % EdgeIndexes` of each bulk element (0-based face ids).
    pub of_element: Vec<Vec<usize>>,
}

impl Faces {
    /// `FindMeshEdges2D`: element `k`'s edge `i` joins its corners `i` and
    /// `i + 1` (cyclically), with the midside node `corners + i` of a
    /// quadratic element; an edge keeps the node order of the first element
    /// with it, its `Left` is the first bulk element and its `Right` the
    /// second. Bulk elements must be linear or quadratic triangles or
    /// quadrilaterals (303, 306, 404, 408, 409).
    pub fn build(mesh: &dyn MeshView) -> Result<Faces, String> {
        let nb = mesh.n_bulk();
        let mut faces: Vec<Face> = Vec::new();
        let mut hash: HashMap<(u32, u32), usize> = HashMap::new();
        let mut of_element = Vec::with_capacity(nb);
        for t in 0..nb {
            let el = mesh.element(ElemId(t as u32));
            let (n, quadratic) = match el.etype.0 {
                303 => (3, false),
                306 => (3, true),
                404 => (4, false),
                408 | 409 => (4, true),
                c => return Err(format!("bulk element type {c} (303, 306, 404, 408 and 409 only)")),
            };
            let mut idx = Vec::with_capacity(n);
            for k in 0..n {
                let a = el.nodes[k];
                let b = el.nodes[(k + 1) % n];
                let key = (a.min(b), a.max(b));
                let f = *hash.entry(key).or_insert_with(|| {
                    faces.push(Face {
                        nodes: [a, b],
                        mid: quadratic.then(|| el.nodes[n + k]),
                        left: 0,
                        right: 0,
                    });
                    faces.len() - 1
                });
                if faces[f].left != 0 {
                    faces[f].right = t + 1;
                } else {
                    faces[f].left = t + 1;
                }
                idx.push(f);
            }
            of_element.push(idx);
        }
        Ok(Faces { faces, of_element })
    }
}

/// `AssignConstraints` (FindMeshEdges, MeshBasics.F90): the boundary
/// element whose constraint each face takes, found among the faces of its
/// first parent (left, else right) by its nodes (every node of the
/// boundary element among the edge's, the midside node included); a later
/// boundary element on the same face wins. Only line boundary elements
/// (202, 203) match a face.
pub(crate) fn boundary_of_faces(mesh: &dyn MeshView, faces: &Faces) -> Vec<Option<ElemId>> {
    let nb = mesh.n_bulk();
    let mut out = vec![None; faces.faces.len()];
    for t in nb..nb + mesh.n_boundary() {
        let el = mesh.element(ElemId(t as u32));
        if el.etype.0 != 202 && el.etype.0 != 203 {
            continue;
        }
        let Some(parent) = el.parents.iter().flatten().next() else {
            continue;
        };
        let Some(of) = faces.of_element.get(parent.0 as usize) else {
            continue;
        };
        for &f in of {
            let fc = &faces.faces[f];
            let mut found = 0;
            for k in el.nodes {
                for l in fc.nodes.into_iter().chain(fc.mid) {
                    if *k == l {
                        found += 1;
                    }
                }
            }
            if found == el.nodes.len() {
                out[f] = Some(ElemId(t as u32));
                break;
            }
        }
    }
    out
}

/// The node coordinates of bulk element `e1` (1-based).
pub(crate) fn element_nodes(mesh: &dyn MeshView, e1: usize) -> Vec<V3> {
    mesh.element(ElemId((e1 - 1) as u32))
        .nodes
        .iter()
        .map(|&k| mesh.coord(k))
        .collect()
}

/// `SUM( x(1:n) ) / n` per coordinate.
pub(crate) fn center(x: &[V3]) -> V3 {
    let n = x.len() as f64;
    std::array::from_fn(|d| {
        let mut s = 0.0;
        for p in x {
            s += p[d];
        }
        s / n
    })
}

/// `LineFaceIntersection2` for a two-node face: the segment parameter of
/// the crossing of `rinit -> rfin` with the face's line, `None` when they
/// are parallel or the crossing is off the face.
pub(crate) fn line_face_intersection2(face: [V3; 2], rinit: V3, rfin: V3) -> Option<f64> {
    let eps = f64::EPSILON;
    let eps2 = f64::MIN_POSITIVE.sqrt();
    let eps3 = 1.0e-12;
    // A(row, col), column-major for InvertMatrix.
    let a11 = rfin[0] - rinit[0];
    let a21 = rfin[1] - rinit[1];
    let a12 = face[0][0] - face[1][0];
    let a22 = face[0][1] - face[1][1];
    let det = a11 * a22 - a12 * a21;
    let mut r1 = 0.0;
    for v in [a11, a12] {
        r1 += v.abs();
    }
    let mut r2 = 0.0;
    for v in [a21, a22] {
        r2 += v.abs();
    }
    let abs_a = r1 * r2;
    if det.abs() <= eps * abs_a + eps2 {
        return None;
    }
    let b = [face[0][0] - rinit[0], face[0][1] - rinit[1]];
    let mut m = [a11, a21, a12, a22];
    elmer_fe::invert_matrix(&mut m, 2)?;
    let c1 = 0.0 + m[0] * b[0] + m[2] * b[1];
    let c2 = 0.0 + m[1] * b[0] + m[3] * b[1];
    if c2 < -eps3 || c2 > 1.0 + eps3 {
        return None;
    }
    Some(c1)
}

fn face_coords(mesh: &dyn MeshView, f: &Face) -> [V3; 2] {
    [mesh.coord(f.nodes[0]), mesh.coord(f.nodes[1])]
}

/// `SegmentElementIntersection2`: the first face of element `e1` crossed
/// at a parameter above `1e-10` (else the largest), and the parameter;
/// `None` when the largest is below `-1e-7`.
pub(crate) fn segment_element_intersection2(
    mesh: &dyn MeshView,
    faces: &Faces,
    e1: usize,
    rinit: V3,
    rfin: V3,
) -> (Option<usize>, f64) {
    let pos_eps = 1.0e-10;
    let neg_eps = -1.0e-7;
    let mut min_lambda = -f64::MAX;
    let mut face = None;
    for &f in &faces.of_element[e1 - 1] {
        let Some(lambda) = line_face_intersection2(face_coords(mesh, &faces.faces[f]), rinit, rfin)
        else {
            continue;
        };
        if lambda > min_lambda {
            min_lambda = lambda;
            face = Some(f);
            if min_lambda > pos_eps {
                break;
            }
        }
    }
    if min_lambda < neg_eps {
        (None, min_lambda)
    } else {
        (face, min_lambda.max(0.0))
    }
}

/// `SegmentElementInside`: `rfin` is inside element `e1` when it passes the
/// bounding box and the segment from the centre reaches no face before it.
pub(crate) fn segment_element_inside(
    mesh: &dyn MeshView,
    faces: &Faces,
    e1: usize,
    rfin: V3,
) -> bool {
    let eps = f64::EPSILON;
    let x = element_nodes(mesh, e1);
    let edim = 2;
    for (i, &r) in rfin.iter().enumerate().take(edim) {
        let mut maxx = x[0][i];
        let mut minx = x[0][i];
        for p in &x[1..] {
            maxx = maxx.max(p[i]);
            minx = minx.min(p[i]);
        }
        let dx = eps * (maxx - minx);
        if r < minx - dx || r > maxx + dx {
            return false;
        }
    }
    let rinit = center(&x);
    let mut hits = 0;
    let mut min_lambda = f64::MAX;
    for &f in &faces.of_element[e1 - 1] {
        let Some(lambda) = line_face_intersection2(face_coords(mesh, &faces.faces[f]), rinit, rfin)
        else {
            continue;
        };
        hits += 1;
        if lambda > 0.0 && min_lambda > lambda {
            min_lambda = lambda;
        }
    }
    hits > 0 && min_lambda > 1.0 - eps && min_lambda > -eps
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ElementRef, ElementType};

    /// Two unit squares side by side: nodes 0-1-2 at y = 0, 3-4-5 at y = 1.
    struct TwoQuads;

    const NODES: [[f64; 3]; 6] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 1.0, 0.0],
    ];
    const ELEMS: [[u32; 4]; 2] = [[0, 1, 4, 3], [1, 2, 5, 4]];

    impl MeshView for TwoQuads {
        fn dim(&self) -> usize {
            2
        }
        fn n_nodes(&self) -> usize {
            6
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            NODES[node as usize]
        }
        fn n_bulk(&self) -> usize {
            2
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> ElementRef<'_> {
            ElementRef {
                etype: ElementType(404),
                nodes: &ELEMS[e.0 as usize],
                tag: 1,
                parents: [None, None],
            }
        }
    }

    /// The shared edge 1-4 is one face with both parents, first met by
    /// element 1 in its node order.
    #[test]
    fn faces_follow_find_mesh_edges_2d() {
        let f = Faces::build(&TwoQuads).unwrap();
        assert_eq!(f.faces.len(), 7);
        let shared = f.of_element[0][1];
        assert_eq!(f.of_element[1][3], shared);
        assert_eq!(f.faces[shared].nodes, [1, 4]);
        assert_eq!((f.faces[shared].left, f.faces[shared].right), (1, 2));
    }

    /// A segment across x = 1 meets that edge halfway; one parallel to it
    /// does not.
    #[test]
    fn line_crosses_the_shared_edge() {
        let face = [NODES[1], NODES[4]];
        let l = line_face_intersection2(face, [0.5, 0.5, 0.0], [1.5, 0.5, 0.0]).unwrap();
        assert!((l - 0.5).abs() < 1e-15);
        assert!(line_face_intersection2(face, [0.5, 0.0, 0.0], [0.5, 1.0, 0.0]).is_none());
    }

    /// The two squares as serendipity quadrilaterals (408), with a
    /// quadratic boundary line (203) on the right side, given end first.
    struct TwoQuads8;

    const NODES8: [[f64; 3]; 13] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [0.5, 1.0, 0.0],
        [0.0, 0.5, 0.0],
        [1.5, 0.0, 0.0],
        [2.0, 0.5, 0.0],
        [1.5, 1.0, 0.0],
    ];
    const ELEMS8: [[u32; 8]; 2] = [[0, 1, 4, 3, 6, 7, 8, 9], [1, 2, 5, 4, 10, 11, 12, 7]];
    const BOUNDARY8: [u32; 3] = [5, 2, 11];

    impl MeshView for TwoQuads8 {
        fn dim(&self) -> usize {
            2
        }
        fn n_nodes(&self) -> usize {
            13
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            NODES8[node as usize]
        }
        fn n_bulk(&self) -> usize {
            2
        }
        fn n_boundary(&self) -> usize {
            1
        }
        fn element(&self, e: ElemId) -> ElementRef<'_> {
            if e.0 == 2 {
                return ElementRef {
                    etype: ElementType(203),
                    nodes: &BOUNDARY8,
                    tag: 1,
                    parents: [Some(ElemId(1)), None],
                };
            }
            ElementRef {
                etype: ElementType(408),
                nodes: &ELEMS8[e.0 as usize],
                tag: 1,
                parents: [None, None],
            }
        }
    }

    /// Quadratic elements give the same edges as their corners, each with
    /// its midside node; a 203 boundary line matches its edge.
    #[test]
    fn quadratic_quads_use_their_corners() {
        let f = Faces::build(&TwoQuads8).unwrap();
        let l = Faces::build(&TwoQuads).unwrap();
        assert_eq!(f.faces.len(), 7);
        assert_eq!(f.of_element, l.of_element);
        for (a, b) in f.faces.iter().zip(&l.faces) {
            assert_eq!((a.nodes, a.left, a.right), (b.nodes, b.left, b.right));
        }
        let shared = f.of_element[0][1];
        assert_eq!(f.faces[shared].mid, Some(7));
        let right = f.of_element[1][1];
        assert_eq!(f.faces[right].nodes, [2, 5]);
        let b = boundary_of_faces(&TwoQuads8, &f);
        assert_eq!(b[right], Some(ElemId(2)));
        assert_eq!(b.iter().flatten().count(), 1);
        // The centre and the box of the march take all eight nodes.
        assert!(segment_element_inside(&TwoQuads8, &f, 2, [1.5, 0.25, 0.0]));
        assert!(!segment_element_inside(&TwoQuads8, &f, 1, [1.5, 0.25, 0.0]));
        let (face, lambda) = segment_element_intersection2(&TwoQuads8, &f, 1, [0.5, 0.5, 0.0], [1.5, 0.5, 0.0]);
        assert_eq!(face, Some(shared));
        assert!((lambda - 0.5).abs() < 1e-15);
    }

    #[test]
    fn inside_test_of_the_robust_march() {
        let f = Faces::build(&TwoQuads).unwrap();
        assert!(segment_element_inside(&TwoQuads, &f, 2, [1.5, 0.25, 0.0]));
        assert!(!segment_element_inside(&TwoQuads, &f, 1, [1.5, 0.25, 0.0]));
    }
}
