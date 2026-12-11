//! The shadow mesh `Viewfactor Combine Elements` makes of the radiating
//! surfaces of a 3D mesh: a port of `PlanarReduce` (ViewUtils.F90:54) with
//! its polygon routines (`IsConvex`, `BridgeHolesAndTriangulate`,
//! `EarClipTriangulate`), followed by the bounding box elimination of
//! `ExtractMeshInfo` (ViewFactors.F90:1735).
//!
//! Every connected set of more than two elements with equal normals is
//! replaced by one quad, a fan of triangles (convex outline), or the
//! triangles of an ear clipping (non-convex outlines and outlines with
//! holes). A set whose outline does not close, or that the triangulation
//! gives up on, keeps its elements.
//!
//! Not ported: the planar plate approximation (`Viewfactor Flatten Body`),
//! which the caller refuses. The detection of circles is compiled out of the
//! Fortran.

use std::collections::HashMap;

use crate::Error;

type V3 = [f64; 3];

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// An edge (or, for the outline, a point) with the first and the last of the
/// elements that share it (`BoundaryInfo % Left` and `% Right`).
struct Edge {
    nodes: [usize; 2],
    left: usize,
    right: Option<usize>,
}

/// `FindMeshEdges2D`: the edges in the order the elements meet them, and
/// those of every element.
fn find_edges(elements: &[&[usize]]) -> (Vec<Edge>, Vec<Vec<usize>>) {
    let mut index: HashMap<(usize, usize), usize> = HashMap::new();
    let mut edges: Vec<Edge> = Vec::new();
    let mut of = Vec::with_capacity(elements.len());
    for (e, nodes) in elements.iter().enumerate() {
        let n = nodes.len();
        let mut mine = Vec::with_capacity(n);
        for k in 0..n {
            let (a, b) = (nodes[k], nodes[(k + 1) % n]);
            let at = *index.entry((a.min(b), a.max(b))).or_insert_with(|| {
                edges.push(Edge { nodes: [a, b], left: usize::MAX, right: None });
                edges.len() - 1
            });
            if edges[at].left == usize::MAX {
                edges[at].left = e;
            } else {
                edges[at].right = Some(e);
            }
            mine.push(at);
        }
        of.push(mine);
    }
    (edges, of)
}

/// `Traverse`: the elements connected to `first` through edges across which
/// the normals differ by less than 1e-4, in the order the recursion visits
/// them; they are marked in `used`.
fn traverse(first: usize, normals: &[V3], edges: &[Edge], of: &[Vec<usize>], used: &mut [bool]) -> Vec<usize> {
    let mut set = vec![first];
    let mut stack = vec![(first, 0)];
    while let Some(top) = stack.last_mut() {
        let (i, l) = *top;
        let Some(&at) = of[i].get(l) else {
            stack.pop();
            continue;
        };
        top.1 += 1;
        let ed = &edges[at];
        let Some(j) = (if ed.left == i { ed.right } else { Some(ed.left) }) else {
            continue;
        };
        if used[j] || (0..3).any(|m| (normals[i][m] - normals[j][m]).abs() >= 1.0e-4) {
            continue;
        }
        set.push(j);
        used[j] = true;
        stack.push((j, 0));
    }
    set
}

/// The outward normal, in the plane of its element, of an outer edge.
fn outer_normal(ed: &Edge, el: &[usize], coord: &[V3]) -> V3 {
    let c = sub(coord[ed.nodes[0]], coord[ed.nodes[1]]);
    let d = sub(coord[el[0]], coord[el[1]]);
    let e = sub(coord[el[0]], coord[el[2]]);
    let mut d = cross(c, cross(d, e));
    let l = dot(d, d).sqrt();
    d = d.map(|x| x / l);
    let (mut c, mut e) = ([0.0; 3], [0.0; 3]);
    for &n in &el[..3] {
        for k in 0..3 {
            c[k] += coord[n][k];
        }
    }
    for n in ed.nodes {
        for k in 0..3 {
            e[k] += coord[n][k];
        }
    }
    let to_centre = [0, 1, 2].map(|k| c[k] / 3.0 - e[k] / 2.0);
    if dot(d, to_centre) > 0.0 {
        d = d.map(|x| -x);
    }
    d
}

/// The outline of a planar set as straight segments.
enum Outline {
    /// Loops that touch in a node, or a chain that does not close.
    Pinched,
    /// The first loop traced, and the segments of the others.
    Loops(Vec<usize>, Vec<[usize; 2]>),
}

/// The outer edges of the set `elements` joined to straight segments and
/// ordered to a polygon (the first two thirds of `ReducePlanarSet`).
fn outline(elements: &[&[usize]], coord: &[V3]) -> Result<Outline, Error> {
    let (edges, _) = find_edges(elements);
    let outer: Vec<&Edge> = edges.iter().filter(|e| e.right.is_none()).collect();
    let dirs: Vec<V3> = outer.iter().map(|e| outer_normal(e, elements[e.left], coord)).collect();

    // FindEdges0: the points of the outline and the lines that share them.
    let mut points: Vec<Edge> = Vec::new();
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut of = Vec::with_capacity(outer.len());
    for (i, e) in outer.iter().enumerate() {
        let mut mine = Vec::with_capacity(2);
        for n in e.nodes {
            let at = *index.entry(n).or_insert_with(|| {
                points.push(Edge { nodes: [n, n], left: usize::MAX, right: None });
                points.len() - 1
            });
            if points[at].left == usize::MAX {
                points[at].left = i;
            } else if points[at].right.is_none() {
                points[at].right = Some(i);
            } else {
                return Ok(Outline::Pinched);
            }
            mine.push(at);
        }
        of.push(mine);
    }

    let mut used = vec![false; outer.len()];
    let mut segments: Vec<Option<[usize; 2]>> = Vec::new();
    for i in 0..outer.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let set = traverse(i, &dirs, &points, &of, &mut used);
        // The extreme nodes of the straight run.
        let mut count: HashMap<usize, usize> = HashMap::new();
        for &j in &set {
            for n in outer[j].nodes {
                *count.entry(n).or_insert(0) += 1;
            }
        }
        let ends: Vec<usize> = set.iter().flat_map(|&j| outer[j].nodes).filter(|n| count[n] == 1).take(2).collect();
        let &[a, b] = &ends[..] else {
            return Err(Error::Invalid("PlanarReduce: a straight run of outer edges without two ends".into()));
        };
        segments.push(Some([a, b]));
    }
    let Some(first) = segments.first_mut().and_then(Option::take) else {
        return Ok(Outline::Pinched);
    };
    let (start, mut end) = (first[0], first[1]);
    let mut polygon = vec![start];
    for _ in 1..segments.len() {
        let next = segments.iter_mut().find(|s| s.is_some_and(|[a, b]| a == end || b == end));
        let Some([a, b]) = next.and_then(Option::take) else { break };
        polygon.push(end);
        end = if a == end { b } else { a };
    }
    if end != start {
        return Ok(Outline::Pinched);
    }
    Ok(Outline::Loops(polygon, segments.into_iter().flatten().collect()))
}

/// `IsConvex`.
fn is_convex(coord: &[V3], iv: &[usize]) -> bool {
    let tol = 1.0e-12;
    let n = iv.len();
    let (a, b, c) = (coord[iv[0]], coord[iv[1]], coord[iv[2]]);
    let mut nrm = cross(sub(b, a), sub(c, b));
    // The Fortran divides by the sum of the absolute values.
    let ln = nrm[0].abs() + nrm[1].abs() + nrm[2].abs();
    if ln < tol {
        return false;
    }
    nrm = nrm.map(|x| x / ln);
    (0..n).all(|i| {
        let a = sub(coord[iv[i]], coord[iv[(i + n - 1) % n]]);
        let b = sub(coord[iv[(i + 1) % n]], coord[iv[i]]);
        dot(cross(a, b), nrm) >= -tol
    })
}

/// The coordinate frame of the plane of normal `n`.
fn frame(n: V3) -> (V3, V3) {
    let r = if n[0].abs() > 0.9 { [0.0, 1.0, 0.0] } else { [1.0, 0.0, 0.0] };
    let d = dot(r, n);
    let u = [0, 1, 2].map(|k| r[k] - d * n[k]);
    let l = dot(u, u).sqrt();
    let u = u.map(|x| x / l);
    (u, cross(n, u))
}

/// Twice the signed area of a polygon.
fn signed_area(p: &[(f64, f64)]) -> f64 {
    let mut s = 0.0;
    for (i, a) in p.iter().enumerate() {
        let b = p[(i + 1) % p.len()];
        s += a.0 * b.1 - b.0 * a.1;
    }
    s
}

/// `EarClipTriangulate`: the triangles of the simple polygon `iv` (which may
/// repeat nodes along hole bridges), empty when it gives up.
fn ear_clip(coord: &[V3], iv: &[usize], normal: V3) -> Vec<Vec<usize>> {
    let nv = iv.len();
    let (u, v) = frame(normal);
    let p: Vec<(f64, f64)> = iv.iter().map(|&n| (dot(coord[n], u), dot(coord[n], v))).collect();
    let area2 = signed_area(&p);
    let mut nxt: Vec<usize> = (0..nv).map(|i| (i + 1) % nv).collect();
    let mut prv: Vec<usize> = (0..nv).map(|i| (i + nv - 1) % nv).collect();
    let side = |a: usize, b: usize, m: usize| (p[b].0 - p[a].0) * (p[m].1 - p[a].1) - (p[b].1 - p[a].1) * (p[m].0 - p[a].0);
    let (mut cnt, mut i, mut steps) = (nv, 0, 0);
    let mut tris = Vec::with_capacity(nv);
    while cnt > 3 {
        if steps > cnt {
            break;
        }
        let (a, b, c) = (prv[i], i, nxt[i]);
        let turn = side(a, b, c);
        let mut ear = (area2 >= 0.0 && turn >= 0.0) || (area2 < 0.0 && turn <= 0.0);
        let mut m = nxt[c];
        while ear && m != a {
            // A copy of a corner (a hole bridge) is not inside.
            if iv[m] != iv[a] && iv[m] != iv[b] && iv[m] != iv[c] {
                let d = [side(a, b, m), side(b, c, m), side(c, a, m)];
                ear = d.iter().any(|&x| x < 0.0) && d.iter().any(|&x| x > 0.0);
            }
            m = nxt[m];
        }
        if ear {
            tris.push(vec![iv[a], iv[b], iv[c]]);
            nxt[a] = c;
            prv[c] = a;
            cnt -= 1;
            steps = 0;
            i = c;
        } else {
            steps += 1;
            i = nxt[i];
        }
    }
    if cnt != 3 {
        return Vec::new();
    }
    tris.push(vec![iv[prv[i]], iv[i], iv[nxt[i]]]);
    tris
}

/// `BridgeHolesAndTriangulate`: the triangles of the region between the
/// loops `first` and those of `segments`; empty on failure.
fn bridge_holes(coord: &[V3], normal: V3, first: &[usize], segments: &[[usize; 2]]) -> Result<Vec<Vec<usize>>, Error> {
    const MAXV: usize = 256;
    const MAXH: usize = 16;
    let (u, v) = frame(normal);
    let at = |n: usize| (dot(coord[n], u), dot(coord[n], v));
    if first.len() > MAXV {
        return Ok(Vec::new());
    }
    let mut used = vec![false; segments.len()];
    let mut loops: Vec<Vec<usize>> = Vec::new();
    for s in 0..segments.len() {
        if used[s] {
            continue;
        }
        if loops.len() >= MAXH {
            return Ok(Vec::new());
        }
        used[s] = true;
        let mut l = segments[s].to_vec();
        let mut cur = segments[s][1];
        while cur != l[0] && l.len() < MAXV {
            let Some(t) = (0..segments.len()).find(|&t| !used[t] && segments[t].contains(&cur)) else {
                break;
            };
            used[t] = true;
            cur = if segments[t][0] == cur { segments[t][1] } else { segments[t][0] };
            l.push(cur);
        }
        if cur != l[0] {
            return Ok(Vec::new());
        }
        l.pop();
        loops.push(l);
    }
    loops.push(first.to_vec());

    // The loop of the largest area is the outer one; the holes are bridged
    // to it in the order of decreasing largest x.
    let flat: Vec<Vec<(f64, f64)>> = loops.iter().map(|l| l.iter().map(|&n| at(n)).collect()).collect();
    let mut out = 0;
    let areas: Vec<f64> = flat.iter().map(|p| signed_area(p).abs()).collect();
    for (h, &a) in areas.iter().enumerate() {
        if a > areas[out] {
            out = h;
        }
    }
    let max_x: Vec<f64> = flat.iter().map(|p| p.iter().fold(-f64::MAX, |m, q| m.max(q.0))).collect();
    let mut order: Vec<usize> = (0..loops.len()).filter(|&h| h != out).collect();
    order.sort_by(|&a, &b| max_x[b].total_cmp(&max_x[a]));

    let mut outer = loops[out].clone();
    for h in order {
        let (hole, hp) = (&loops[h], &flat[h]);
        let op: Vec<(f64, f64)> = outer.iter().map(|&n| at(n)).collect();
        let reverse = signed_area(&op) * signed_area(hp) > 0.0;
        let mut hm = 0;
        for (i, q) in hp.iter().enumerate() {
            if q.0 > hp[hm].0 {
                hm = i;
            }
        }
        let (hx, hy) = hp[hm];
        // The nearest outer edge the ray to the right of the hole meets.
        let (mut bridge, mut min_x) = (0, f64::MAX);
        for i in 0..op.len() {
            let t = (i + 1) % op.len();
            let ((x1, y1), (x2, y2)) = (op[i], op[t]);
            let denom = y2 - y1;
            if denom.abs() < 1.0e-14 {
                continue;
            }
            let par = (hy - y1) / denom;
            if !(0.0..=1.0).contains(&par) {
                continue;
            }
            let x = x1 + par * (x2 - x1);
            if x < hx - 1.0e-12 {
                continue;
            }
            if x < min_x {
                min_x = x;
                bridge = if x1 >= x2 { i } else { t };
            }
        }
        let (no, nh) = (outer.len(), hole.len());
        if no + nh + 2 > MAXV + 2 * MAXH {
            return Err(Error::Invalid("PlanarReduce: a planar area with too many outline nodes".into()));
        }
        let mut merged: Vec<usize> = (0..no).map(|i| outer[(bridge + i) % no]).collect();
        merged.push(outer[bridge]);
        merged.extend((0..nh).map(|i| hole[if reverse { (hm + nh - i) % nh } else { (hm + i) % nh }]));
        merged.push(hole[hm]);
        outer = merged;
    }
    Ok(ear_clip(coord, &outer, normal))
}

/// `PlanarReduce`: the reduced elements, or `None` when their number stays
/// the same.
fn planar_reduce(elements: &[Vec<usize>], normals: &[V3], coord: &[V3]) -> Result<Option<Vec<Vec<usize>>>, Error> {
    let refs: Vec<&[usize]> = elements.iter().map(Vec::as_slice).collect();
    let (edges, of) = find_edges(&refs);
    let mut used = vec![false; elements.len()];
    let mut out: Vec<Vec<usize>> = Vec::new();
    for i in 0..elements.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let set = traverse(i, normals, &edges, &of, &mut used);
        let keep = |out: &mut Vec<Vec<usize>>| out.extend(set.iter().map(|&j| elements[j].clone()));
        if set.len() <= 2 {
            keep(&mut out);
            continue;
        }
        let members: Vec<&[usize]> = set.iter().map(|&j| refs[j]).collect();
        let new = match outline(&members, coord)? {
            Outline::Pinched => Vec::new(),
            Outline::Loops(p, rest) if !rest.is_empty() => bridge_holes(coord, normals[i], &p, &rest)?,
            Outline::Loops(p, _) if p.len() < 3 => Vec::new(),
            Outline::Loops(p, _) if !is_convex(coord, &p) => ear_clip(coord, &p, normals[i]),
            Outline::Loops(p, _) if p.len() == 4 => vec![p],
            Outline::Loops(p, _) => (1..p.len() - 1).map(|j| vec![p[0], p[j], p[j + 1]]).collect(),
        };
        if new.is_empty() {
            keep(&mut out);
        } else {
            out.extend(new);
        }
    }
    Ok((out.len() != elements.len()).then_some(out))
}

/// `ExtractMeshInfo( ..., ElimBBox )`: the elements that do not lie in a face
/// of the bounding box of them all.
fn inside_box(elements: Vec<Vec<usize>>, coord: &[V3]) -> Vec<Vec<usize>> {
    let mut faces = [(0.0, 0.0, 0.0); 3];
    for (k, f) in faces.iter_mut().enumerate() {
        let (mut lo, mut hi) = (f64::MAX, -f64::MAX);
        for &n in elements.iter().flatten() {
            lo = lo.min(coord[n][k]);
            hi = hi.max(coord[n][k]);
        }
        *f = (lo, hi, f64::EPSILON + 1.0e-8 * (hi - lo));
    }
    elements
        .into_iter()
        .filter(|e| {
            !faces.iter().enumerate().any(|(k, &(lo, hi, eps))| {
                [lo, hi].iter().any(|&b| e.iter().all(|&n| (coord[n][k] - b).abs() < eps))
            })
        })
        .collect()
}

/// The shadow mesh of `Viewfactor Combine Elements` in 3D: the corners of
/// the shadowing elements made of the radiating `elements` (their corner
/// nodes in `coord`) of unit `normals`, without those in the faces of their
/// bounding box unless `bbox_shadow` (`Viewfactor BBox Shadow`). Empty when
/// nothing could be combined, or nothing is left: the surfaces then shadow
/// each other.
pub fn shadow_mesh(
    elements: &[Vec<usize>],
    normals: &[[f64; 3]],
    coord: &[[f64; 3]],
    bbox_shadow: bool,
) -> Result<Vec<Vec<[f64; 3]>>, Error> {
    if elements.iter().any(|e| !matches!(e.len(), 3 | 4)) {
        return Err(Error::Invalid("a shadow mesh of elements that are not triangles or quads".into()));
    }
    let Some(mut mesh) = planar_reduce(elements, normals, coord)? else {
        return Ok(Vec::new());
    };
    if !bbox_shadow {
        mesh = inside_box(mesh, coord);
    }
    Ok(mesh.into_iter().map(|e| e.into_iter().map(|n| coord[n]).collect()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cells `keep` of an `n * n` grid of unit squares in `z = 0`.
    fn grid(n: usize, keep: impl Fn(usize, usize) -> bool) -> (Vec<Vec<usize>>, Vec<V3>) {
        let m = n + 1;
        let coord = (0..m * m).map(|k| [(k % m) as f64, (k / m) as f64, 0.0]).collect();
        let cells = (0..n * n)
            .filter(|c| keep(c % n, c / n))
            .map(|c| {
                let a = c / n * m + c % n;
                vec![a, a + 1, a + m + 1, a + m]
            })
            .collect();
        (cells, coord)
    }

    fn area(mesh: &[Vec<usize>], coord: &[V3]) -> f64 {
        mesh.iter()
            .map(|e| {
                (1..e.len() - 1)
                    .map(|i| {
                        let c = cross(sub(coord[e[i]], coord[e[0]]), sub(coord[e[i + 1]], coord[e[0]]));
                        0.5 * dot(c, c).sqrt()
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    fn reduce(n: usize, keep: impl Fn(usize, usize) -> bool) -> (Vec<Vec<usize>>, f64) {
        let (e, x) = grid(n, keep);
        let r = planar_reduce(&e, &vec![[0.0, 0.0, 1.0]; e.len()], &x).unwrap().unwrap();
        let a = area(&r, &x);
        (r, a)
    }

    /// A square becomes one quad, an L two or more triangles, a square with
    /// one or two holes triangles of the area that is left.
    #[test]
    fn planar_sets() {
        let (r, a) = reduce(3, |_, _| true);
        assert_eq!((r.len(), r[0].len(), a), (1, 4, 9.0));
        let (r, a) = reduce(3, |i, j| i == 0 || j == 0);
        assert_eq!((r.len(), a), (4, 5.0));
        let (r, a) = reduce(5, |i, j| (i, j) != (2, 2));
        assert!(r.iter().all(|t| t.len() == 3) && (a - 24.0).abs() < 1.0e-12, "{a}");
        let (r, a) = reduce(7, |i, j| (i, j) != (2, 2) && (i, j) != (4, 5));
        assert!(r.iter().all(|t| t.len() == 3) && (a - 47.0).abs() < 1.0e-12, "{a}");
        // Two holes that touch in a node: the elements stay.
        let (e, x) = grid(5, |i, j| (i, j) != (1, 1) && (i, j) != (2, 2));
        assert!(planar_reduce(&e, &vec![[0.0, 0.0, 1.0]; e.len()], &x).unwrap().is_none());
    }

    /// The floor of a box stays out of the shadow mesh, a raised plate stays
    /// in, and everything does with `Viewfactor BBox Shadow`.
    #[test]
    fn bounding_box() {
        let (mut e, mut x) = grid(4, |_, _| true);
        let n0 = x.len();
        for p in [[1.0, 1.0, 1.0], [2.0, 1.0, 1.0], [2.0, 2.0, 1.0], [1.0, 2.0, 1.0]] {
            x.push(p);
        }
        for p in [[0.0, 0.0, 2.0], [1.0, 0.0, 2.0], [1.0, 1.0, 2.0], [0.0, 1.0, 2.0]] {
            x.push(p);
        }
        e.push((n0..n0 + 4).collect());
        e.push((n0 + 4..n0 + 8).collect());
        let normals = vec![[0.0, 0.0, 1.0]; e.len()];
        let m = shadow_mesh(&e, &normals, &x, false).unwrap();
        assert_eq!(m, vec![x[n0..n0 + 4].to_vec()]);
        assert_eq!(shadow_mesh(&e, &normals, &x, true).unwrap().len(), 3);
    }
}
