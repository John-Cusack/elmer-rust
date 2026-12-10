// SPDX-License-Identifier: LGPL-2.1-or-later
//! `Magnetic Flux Density` boundary conditions of `WhitneyAVSolver`:
//! `DirichletAfromB` (WhitneyAVSolver.F90:2978-3301) with `FloodFill`
//! (:3306-3335), `LocalFluxBC` (:2793) and `GaugeTreeFluxBC`
//! (MagnetoDynamics/Utils.F90:932-1194).
//!
//! The edges of the flux faces get a spanning tree of zero edges grown from
//! the edges where `<var> {e}` is given; every other edge closes a cycle of
//! tree edges, and its value is the flux `(B,n)` through the faces inside.
//! Each value is put into the system at once (`SetDOFToValue`,
//! [`set_symm_dirichlet`]), and the values of the other edges of a cycle are
//! read back from it as `RHS / diagonal`; those of a `<var> {e}` boundary
//! are there too, enforced by DefaultDirichletBCs (DefUtils.F90:7137).
//!
//! Linear tetrahedra with triangular flux faces, every body active.

use std::collections::HashMap;

use elmer_core::{CsrMatrix, Params};

use crate::case::{has_prefix, Case};
use crate::error::MagnetoError;
use crate::layout::{face_nodes, geometry, AvLayout};
use crate::topology::edge_map;

pub(crate) const KEY: &str = "magnetic flux density";

/// `Magnetic Flux Density 1..3` and `Magnetic Flux Density {n}` at the nodes
/// of the boundary elements carrying them, by their index among the boundary
/// elements and in the boundary element's own node order.
pub type FluxLoads = HashMap<usize, Vec<[f64; 4]>>;

/// `CRS_SetSymmDirichlet` (CRSMatrix.F90): column `n` moved to the
/// right-hand side, row `n` the identity, `b(n) = val`. Columns sorted, the
/// pattern symmetric.
pub(crate) fn set_symm_dirichlet(a: &mut CsrMatrix<f64>, b: &mut [f64], n: usize, val: f64) -> Result<(), MagnetoError> {
    let diag = a.diag.as_ref().ok_or_else(|| MagnetoError::Input("matrix without diagonal positions".into()))?[n];
    let row = a.row_ptr[n]..a.row_ptr[n + 1];
    for l in row.clone() {
        let i = a.col_idx[l] as usize;
        if i == n {
            continue;
        }
        let (lo, hi) = (a.row_ptr[i], a.row_ptr[i + 1]);
        if let Ok(j) = a.col_idx[lo..hi].binary_search(&(n as u32)) {
            b[i] -= a.values[lo + j] * val;
            a.values[lo + j] = 0.0;
        }
    }
    a.values[row].fill(0.0);
    a.values[diag] = 1.0;
    b[n] = val;
    Ok(())
}

/// One mesh face with the flux condition.
struct Face {
    /// `Element % NodeIndexes` of `Mesh % Faces(k)`.
    nodes: [u32; 3],
    /// `Element % EdgeIndexes`: edge `k` joins nodes `(k, k+1)`.
    edges: [usize; 3],
    /// `BoundaryInfo % Left` and `Right`: the bulk elements.
    parents: [Option<usize>; 2],
    /// `LocalFluxBC`.
    bn: f64,
}

/// The surface graph `GaugeTreeFluxBC` works on.
struct Tree<'a> {
    /// `Edge % NodeIndexes(1:2)`, by mesh edge.
    edges: &'a [[u32; 2]],
    /// `Alist`: the flux edges at each node, ascending.
    alist: Vec<Vec<usize>>,
    /// `TreeEdges`.
    tree: Vec<bool>,
    /// `Done`, by node.
    done: Vec<bool>,
    first_time: bool,
    /// `BasicCycles`, each in list order (the last edge added first).
    cycles: Vec<Vec<usize>>,
}

impl Tree<'_> {
    fn other(&self, k: usize, j: u32) -> u32 {
        let [a, b] = self.edges[k];
        if a == j {
            b
        } else {
            a
        }
    }

    /// `BreadthFirstSearch` (Utils.F90:1056-1173). `node_list` are the
    /// nodes of the flux edges; `zero(k)` is `SetDOFToValue(Solver,k,0)`.
    fn search(&mut self, start: u32, node_list: &[u32], zero: &mut dyn FnMut(usize) -> Result<(), MagnetoError>) -> Result<(), MagnetoError> {
        let stuck = || MagnetoError::Input("GaugeTreeFluxBC: the cycle search does not end".into());
        let mut done_l = vec![false; self.edges.len()];
        let mut previous: Vec<Option<u32>> = vec![None; self.alist.len()];
        let (mut fifo, mut fifo1) = (Vec::new(), Vec::new());
        if self.first_time {
            let d: Vec<u32> = node_list.iter().copied().filter(|&j| self.done[j as usize]).collect();
            fifo1.extend_from_slice(&d);
            fifo.extend_from_slice(&d);
            self.first_time = false;
        }
        if fifo.is_empty() {
            self.done[start as usize] = true;
            fifo1.push(start);
            fifo.push(start);
        }
        // The edges already in the tree.
        while let Some(j) = fifo1.pop() {
            for &k in &self.alist[j as usize] {
                if !self.tree[k] || done_l[k] {
                    continue;
                }
                done_l[k] = true;
                let l = self.other(k, j);
                fifo.push(l);
                fifo1.push(l);
                previous[l as usize] = Some(j);
            }
        }
        // `Edge1` outlives the cycles in the Fortran.
        let mut edge1: Option<usize> = None;
        while let Some(j) = fifo.pop() {
            for ix in 0..self.alist[j as usize].len() {
                let k = self.alist[j as usize][ix];
                if done_l[k] {
                    continue;
                }
                done_l[k] = true;
                let l = self.other(k, j);
                if !self.done[l as usize] {
                    if !self.tree[k] {
                        zero(k)?;
                    }
                    fifo.push(l);
                    previous[l as usize] = Some(j);
                    self.done[l as usize] = true;
                    self.tree[k] = true;
                    continue;
                }
                // A fundamental cycle: the path of both ends to their
                // first common node.
                let mut cycle = vec![k];
                // The edge of node `m` that holds `Previous(m)`.
                let step = |m: u32, edge1: &mut Option<usize>, cycle: &mut Vec<usize>| {
                    for &e in &self.alist[m as usize] {
                        *edge1 = Some(e);
                        if previous[m as usize].is_some_and(|p| self.edges[e].contains(&p)) {
                            cycle.push(e);
                            break;
                        }
                    }
                };
                let mut m = Some(j);
                let mut steps = 0;
                while m != previous[l as usize] {
                    let Some(node) = m else { break };
                    step(node, &mut edge1, &mut cycle);
                    if edge1.is_some_and(|e| self.edges[e].contains(&l)) {
                        break;
                    }
                    m = previous[node as usize];
                    if m.is_none() {
                        break;
                    }
                    steps += 1;
                    if steps > self.edges.len() {
                        return Err(stuck());
                    }
                }
                let e1 = edge1.ok_or_else(|| MagnetoError::unsupported("GaugeTreeFluxBC: a cycle before any edge was visited"))?;
                if !self.edges[e1].contains(&l) {
                    step(l, &mut edge1, &mut cycle);
                }
                cycle.reverse();
                self.cycles.push(cycle);
            }
        }
        Ok(())
    }
}

/// `NormalVector(Element, Nodes, u, v)` of a triangle (ElementGeometry.F90,
/// `CASE ( 2 )`).
fn triangle_normal(x: &[[f64; 3]]) -> [f64; 3] {
    // DOT_PRODUCT( dLBasisdx(:,i), nx ) with the constant derivatives.
    let d = |a: usize, k: usize| 0.0 + -x[0][a] + if k == 1 { x[1][a] + 0.0 * x[2][a] } else { 0.0 * x[1][a] + x[2][a] };
    let (xu, yu, zu) = (d(0, 1), d(1, 1), d(2, 1));
    let (xv, yv, zv) = (d(0, 2), d(1, 2), d(2, 2));
    let auu = xu * xu + yu * yu + zu * zu;
    let auv = xu * xv + yu * yv + zu * zv;
    let avv = xv * xv + yv * yv + zv * zv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    [(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det]
}

/// `CheckNormalDirection` on a mesh face without `OutBody`: away from the
/// parent, the one of the larger body id of two.
fn checked_normal(case: &Case, parents: &[Option<usize>; 2], x: &[[f64; 3]]) -> Result<[f64; 3], MagnetoError> {
    let n = triangle_normal(x);
    let body = |p: usize| case.mesh.bulk[p].body;
    let parent = match *parents {
        [Some(l), Some(r)] if body(l) > body(r) => l,
        [Some(l), Some(r)] if body(l) < body(r) => r,
        [Some(_), Some(_)] => return Err(MagnetoError::unsupported("a 'Magnetic Flux Density' face between elements of one body")),
        [Some(p), None] | [None, Some(p)] => p,
        [None, None] => return Err(MagnetoError::Input("a 'Magnetic Flux Density' face without a parent".into())),
    };
    let pn = &case.mesh.bulk[parent].nodes;
    let mut s = 0.0;
    for a in 0..3 {
        let pc = pn.iter().fold(0.0, |s, &k| s + 0.25 * case.mesh.nodes[k as usize][a]);
        let fc = x.iter().fold(0.0, |s, v| s + v[a] / 3.0);
        s += (pc - fc) * n[a];
    }
    Ok(if s > 0.0 { n.map(|c| -c) } else { n })
}

/// `LocalFluxBC`: `(B,n)` over a face. `load` follows the boundary
/// element's nodes while the basis follows the face's, as in the Fortran.
fn local_flux(case: &Case, parents: &[Option<usize>; 2], face: &[u32; 3], load: &[[f64; 4]]) -> Result<f64, MagnetoError> {
    let (xyz, gindex) = geometry(case, face);
    let rule = elmer_fe::quadrature::gauss_points(elmer_core::ElementType(303), None).map_err(|e| MagnetoError::Input(e.to_string()))?;
    let normal = checked_normal(case, parents, &xyz)?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let mut bn = 0.0;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(303, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let at = |c: usize| (0..3).fold(0.0, |s, k| s + load[k][c] * pt.basis[k]);
        let ln = at(3);
        let l = [at(0), at(1), at(2)];
        bn += pt.det_j * rule.s[t] * (ln + (l[0] * normal[0] + l[1] * normal[1] + l[2] * normal[2]));
    }
    Ok(bn)
}

/// The flux faces and what `FloodFill` needs of them.
struct Surface {
    faces: Vec<Face>,
    /// `BoundaryInfo % Left` and `Right` of the flux edges: their faces.
    sides: HashMap<usize, [Option<usize>; 2]>,
}

impl Surface {
    /// `FloodFill`: adds the flux of the faces reachable from `f` without
    /// crossing `cycle`; `false` when the fill leaves the surface.
    fn flood(&self, f: Option<usize>, cycle: &[bool], used: &mut [bool], sum: &mut f64) -> bool {
        // Depth first with the recursion's order: each frame is a face
        // and the next of its six (edge, side) pairs, Right before Left.
        let enter = |f: Option<usize>, used: &mut [bool], sum: &mut f64| -> Option<Option<usize>> {
            let f = f?;
            if used[f] {
                return Some(None);
            }
            used[f] = true;
            *sum += self.faces[f].bn;
            Some(Some(f))
        };
        let mut stack = match enter(f, used, sum) {
            None => return false,
            Some(None) => return true,
            Some(Some(f)) => vec![(f, 0usize)],
        };
        while let Some((f, i)) = stack.last_mut() {
            if *i == 6 {
                stack.pop();
                continue;
            }
            let (e, side) = (self.faces[*f].edges[*i / 2], 1 - *i % 2);
            if cycle[e] {
                *i += 2 - *i % 2;
                continue;
            }
            *i += 1;
            match enter(self.sides[&e][side], used, sum) {
                None => return false,
                Some(None) => {}
                Some(Some(g)) => stack.push((g, 0)),
            }
        }
        true
    }
}

/// `DirichletAfromB`: sets the edge rows of `a x = rhs` the flux
/// conditions of `loads` determine; `edge_row` is each edge's row and
/// `edge_key` is `<var> {e}`.
/// Returns the number of flux edges and of tree edges among them.
pub(crate) fn dirichlet_a_from_b(
    case: &Case,
    lay: &AvLayout,
    edge_row: &[usize],
    edge_key: &str,
    loads: &FluxLoads,
    a: &mut CsrMatrix<f64>,
    rhs: &mut [f64],
) -> Result<(usize, usize), MagnetoError> {
    let refuse = |m: &str| MagnetoError::unsupported(format!("boundary condition '{KEY}' {m}"));
    if lay.active.len() != case.mesh.bulk.len() {
        return Err(refuse("with bodies outside the solver"));
    }
    if case.mesh.bulk.iter().any(|e| e.code != 504) {
        return Err(refuse("on other elements than linear tetrahedra"));
    }
    // FindMeshEdges3D: an edge's nodes in the order of the element that
    // created it (`TetraEdgeMap`); its number is the layout's.
    let mut edges = vec![[u32::MAX; 2]; lay.edges.n];
    for el in &case.mesh.bulk {
        let ids = lay.edges.of_element(504, &el.nodes).ok_or_else(|| MagnetoError::Input("an element without edges".into()))?;
        for (&e, &[i, j]) in ids.iter().zip(edge_map(5)) {
            if edges[e as usize][0] == u32::MAX {
                edges[e as usize] = [el.nodes[i], el.nodes[j]];
            }
        }
    }
    let face_edges = |nodes: &[u32]| -> Result<[usize; 3], MagnetoError> {
        let ids = lay.edges.of_element(303, nodes).ok_or_else(|| MagnetoError::Input("a boundary face outside the elements".into()))?;
        Ok([ids[0] as usize, ids[1] as usize, ids[2] as usize])
    };

    // The flux faces, the edges' Left and Right among them, and (B,n).
    let mut surface = Surface { faces: Vec::new(), sides: HashMap::new() };
    let mut seen = std::collections::HashSet::new();
    for (i, b) in case.mesh.boundary.iter().enumerate() {
        let Some(bc) = case.bc(b.constraint) else { continue };
        if matches!(b.code / 100, 1 | 2) || !has_prefix(bc, KEY) {
            continue;
        }
        if b.code != 303 {
            return Err(refuse(&format!("on element type {}", b.code)));
        }
        let mut key = b.nodes.clone();
        key.sort_unstable();
        if !seen.insert(key) {
            return Err(refuse("twice on one face"));
        }
        let f = face_nodes(case, b);
        let nodes = [f[0], f[1], f[2]];
        let load = loads.get(&i).ok_or_else(|| refuse("without its values"))?;
        // The face's Left is the element that created it.
        let mut parents: Vec<usize> = b.parents.iter().flatten().copied().filter(|&p| p < case.mesh.bulk.len()).collect();
        parents.sort_unstable();
        let parents = [parents.first().copied(), parents.get(1).copied()];
        let bn = local_flux(case, &parents, &nodes, load)?;
        let fe = face_edges(&nodes)?;
        let id = surface.faces.len();
        for e in fe {
            let s = surface.sides.entry(e).or_insert([None; 2]);
            if s[0].is_none() {
                s[0] = Some(id);
            } else if s[1].is_none() {
                s[1] = Some(id);
            }
        }
        surface.faces.push(Face { nodes, edges: fe, parents, bn });
    }
    if surface.faces.is_empty() {
        return Ok((0, 0));
    }
    let mut flux_map: Vec<usize> = surface.sides.keys().copied().collect();
    flux_map.sort_unstable();

    // GaugeTreeFluxBC.
    let n_nodes = case.mesh.nodes.len();
    let mut tree = Tree {
        edges: &edges,
        alist: vec![Vec::new(); n_nodes],
        tree: vec![false; edges.len()],
        done: vec![false; n_nodes],
        first_time: true,
        cycles: Vec::new(),
    };
    let mut node_list: Vec<u32> = flux_map.iter().flat_map(|&e| edges[e]).collect();
    node_list.sort_unstable();
    node_list.dedup();
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        if b.code / 100 == 1 || bc.get(edge_key).is_none() {
            continue;
        }
        if b.code / 100 != 3 {
            return Err(refuse(&format!("with '{edge_key}' on element type {}", b.code)));
        }
        for e in face_edges(&b.nodes)? {
            tree.tree[e] = true;
            for k in edges[e] {
                tree.done[k as usize] = true;
            }
        }
    }
    for &e in &flux_map {
        for k in edges[e] {
            tree.alist[k as usize].push(e);
        }
    }
    let row = |e: usize| edge_row[e];
    while let Some(&start) = node_list.iter().find(|&&k| !tree.done[k as usize]) {
        tree.search(start, &node_list, &mut |k| set_symm_dirichlet(a, rhs, row(k), 0.0))?;
    }
    let cycles = std::mem::take(&mut tree.cycles);
    let in_tree = flux_map.iter().filter(|&&e| tree.tree[e]).count();

    // The free edges. `Edge % NodeIndexes` keep the orientation the cycles
    // give them.
    let diag = a.diag.clone().ok_or_else(|| MagnetoError::Input("matrix without diagonal positions".into()))?;
    let x = |n: u32| case.mesh.nodes[n as usize];
    let mut used = vec![false; surface.faces.len()];
    let mut cycle_edges = vec![false; edges.len()];
    for d in &cycles {
        let j = d.len();
        if j <= 1 {
            continue;
        }
        // Orient the edges to a polygonal path.
        let last = d[j - 1];
        if edges[d[j - 2]].contains(&edges[last][0]) {
            edges[last].swap(0, 1);
        }
        for k in (0..j - 1).rev() {
            if edges[d[k + 1]][1] == edges[d[k]][1] {
                edges[d[k]].swap(0, 1);
            }
        }
        let [left, right] = surface.sides[&last];
        let mut element = left;
        let mut s;
        if j == 3 {
            let inside = left.is_some_and(|f| surface.faces[f].edges.iter().map(|e| d.iter().filter(|&&x| x == *e).count()).sum::<usize>() == 3);
            if !inside {
                // 'Right boundary element not associated, skipping.'
                if right.is_none() {
                    continue;
                }
                element = right;
            }
            s = surface.faces[element.expect("set above")].bn;
        } else {
            let f = left.ok_or_else(|| MagnetoError::Input("a flux edge without a face".into()))?;
            if !inside_polygon(&x, &surface.faces[f].nodes, &edges, d) && right.is_some() {
                element = right;
            }
            for &e in d {
                cycle_edges[e] = true;
            }
            s = 0.0;
            for _ in 0..2 {
                s = 0.0;
                used.fill(false);
                if surface.flood(element, &cycle_edges, &mut used, &mut s) {
                    break;
                }
                // The in/out guess was wrong, try the other way.
                element = if right.is_some() && right == element { left } else { right };
                if element.is_none() {
                    return Err(MagnetoError::Input("DirichletAfromB: Floodfill failing.".into()));
                }
            }
            for &e in d {
                cycle_edges[e] = false;
            }
        }
        // Orient the edge to the face and against the outward normal.
        let f = &surface.faces[element.expect("checked above")];
        let [je1, je2] = edges[last];
        let mut pe1 = u32::MAX;
        for &[p, q] in edge_map(3) {
            pe1 = f.nodes[p];
            let pe2 = f.nodes[q];
            if (pe1 == je1 && pe2 == je2) || (pe1 == je2 && pe2 == je1) {
                break;
            }
        }
        if pe1 != je1 {
            s = -s;
        }
        let xyz = f.nodes.map(x);
        let (p, q) = (triangle_normal(&xyz), checked_normal(case, &f.parents, &xyz)?);
        if p[0] * q[0] + p[1] * q[1] + p[2] * q[2] < 0.0 {
            s = -s;
        }
        // Subtract the values of the other edges of the path.
        for &e in d[..j - 1].iter().rev() {
            let l = row(e);
            let mut r = rhs[l] / a.values[diag[l]];
            if r == 0.0 {
                continue;
            }
            if edges[e][1] < edges[e][0] {
                r = -r;
            }
            s -= r;
        }
        if je2 < je1 {
            s = -s;
        }
        set_symm_dirichlet(a, rhs, row(last), s)?;
    }
    Ok((flux_map.len(), in_tree))
}

/// The planar polygon test of `DirichletAfromB` (WhitneyAVSolver.F90:
/// 3172-3237): whether the centre of the face `nodes` is inside the path
/// `d`, in the plane of its two larger extents (by the Fortran's choice).
fn inside_polygon(x: &dyn Fn(u32) -> [f64; 3], nodes: &[u32; 3], edges: &[[u32; 2]], d: &[usize]) -> bool {
    let (mut lo, mut hi) = ([f64::MAX; 3], [-f64::MAX; 3]);
    for &e in d {
        for n in edges[e] {
            let p = x(n);
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
    }
    let ext: [f64; 3] = std::array::from_fn(|a| hi[a] - lo[a]);
    let (l1, l2, l3) = (ext[0] > ext[1], ext[0] > ext[2], ext[1] > ext[2]);
    // `cx(l)`, `cx(m)`, `cx(n)` hold x, y and z: `(l, m, n)` in 0-based form.
    let (l, m, n) = if l1 {
        if l3 {
            (0, 1, 2)
        } else {
            (0, 2, 1)
        }
    } else if l2 {
        (0, 1, 2)
    } else {
        (2, 0, 1)
    };
    let place = |v: [f64; 3]| {
        let mut p = [0.0; 3];
        (p[l], p[m], p[n]) = (v[0], v[1], v[2]);
        p
    };
    let sum = |a: usize| (0.0 + x(nodes[0])[a] + x(nodes[1])[a] + x(nodes[2])[a]) / 3.0;
    let cx = place([sum(0), sum(1), sum(2)]);
    let mut inside = false;
    for &e in d.iter().rev() {
        let (p, q) = (place(x(edges[e][0])), place(x(edges[e][1])));
        if (q[m] > cx[m]) != (p[m] > cx[m]) && cx[l] < (p[l] - q[l]) * (cx[m] - q[m]) / (p[m] - q[m]) + q[l] {
            inside = !inside;
        }
    }
    inside
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Row and column `n` go to the right-hand side and the identity.
    #[test]
    fn symmetric_dirichlet_moves_the_column() {
        let mut a = CsrMatrix {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 2, 5, 7],
            col_idx: vec![0, 1, 0, 1, 2, 1, 2],
            values: vec![4.0, 1.0, 1.0, 5.0, 2.0, 2.0, 6.0],
            diag: Some(vec![0, 3, 6]),
        };
        let mut b = vec![1.0, 2.0, 3.0];
        set_symm_dirichlet(&mut a, &mut b, 1, 0.5).unwrap();
        assert_eq!(b, vec![0.5, 0.5, 2.0]);
        assert_eq!(a.values, vec![4.0, 0.0, 0.0, 1.0, 0.0, 0.0, 6.0]);
    }

    /// Two triangles of a square without any given edge: the tree takes
    /// three edges and each of the other two closes a triangle.
    #[test]
    fn tree_and_cycles_of_a_square() {
        // Edges (0,1), (1,2), (2,0), (2,3), (3,0).
        let edges = [[0, 1], [1, 2], [2, 0], [2, 3], [3, 0]];
        let mut alist = vec![Vec::new(); 4];
        for (e, n) in edges.iter().enumerate() {
            for &k in n {
                alist[k as usize].push(e);
            }
        }
        let mut t = Tree { edges: &edges, alist, tree: vec![false; 5], done: vec![false; 4], first_time: true, cycles: Vec::new() };
        let mut zeroed = Vec::new();
        t.search(0, &[0, 1, 2, 3], &mut |k| {
            zeroed.push(k);
            Ok(())
        })
        .unwrap();
        assert_eq!(zeroed.len(), 3);
        assert!(t.done.iter().all(|&d| d));
        assert_eq!(t.cycles.len(), 2);
        for c in &t.cycles {
            // The closing edge comes last and each node is met twice.
            assert!(!zeroed.contains(c.last().unwrap()));
            let mut deg = [0; 4];
            c.iter().for_each(|&e| edges[e].iter().for_each(|&k| deg[k as usize] += 1));
            assert!(deg.iter().all(|&d| d == 0 || d == 2), "{c:?}");
        }
    }
}
