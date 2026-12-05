//! The facet stage of `SaveSTLSurface` (SaveUtils.F90:1439-2021), shared
//! by IsosurfaceSolver's `Save STL File` and ResultOutputSolver's `STL
//! Format`: `OrientFacets` and the ASCII `solid` block.

use std::collections::HashMap;
use std::fmt::Write as _;

/// The values kept per facet (`FacetVals`): normal, three vertices, vote.
pub type Facet = [f64; 13];

/// gfortran `ESw.d`: `d.ddddddE+xx`, right-aligned, the sign of a negative
/// zero kept, a three-digit exponent without the `E`.
pub fn es(x: f64, w: usize, d: usize) -> String {
    let s = format!("{:.*e}", d, x);
    let (mant, exp) = s.split_once('e').expect("exponent");
    let e: i32 = exp.parse().expect("exponent");
    let body = if e.abs() >= 100 {
        format!("{mant}{}{:03}", if e < 0 { '-' } else { '+' }, e.abs())
    } else {
        format!("{mant}E{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
    };
    format!("{body:>w$}")
}

/// What `OrientFacets( F, nF, nRev, nComp, nBad, nBadIn, KeepDir )`
/// reports.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Oriented {
    /// `nRev`: facets turned.
    pub reversed: usize,
    /// `nComp`: connected patches.
    pub patches: usize,
    /// `nBad`: shared edges still wound alike after the walk.
    pub bad: usize,
    /// `nBadIn`: shared edges wound alike before it.
    pub bad_in: usize,
}

/// `OrientFacets` (SaveUtils.F90): the vertices welded on a grid of 1e-7
/// of the largest extent, neighbours over edges shared by two facets, each
/// connected patch walked depth first and wound consistently, then turned
/// whole when its votes sum below zero, unless `keep_dir`.
pub fn orient_facets(f: &mut [Facet], keep_dir: bool) -> Oriented {
    let nf = f.len();
    let mut out = Oriented::default();
    if nf == 0 {
        return out;
    }
    let ie = [[0usize, 1], [1, 2], [2, 0]];
    let mut cmin = [f[0][3], f[0][4], f[0][5]];
    let mut cmax = cmin;
    for fa in f.iter() {
        for j in 0..3 {
            for k in 0..3 {
                let c = fa[3 * j + 3 + k];
                cmin[k] = cmin[k].min(c);
                cmax[k] = cmax[k].max(c);
            }
        }
    }
    let mut q = (0..3).map(|k| cmax[k] - cmin[k]).fold(f64::MIN, f64::max);
    if q <= 0.0 {
        q = 1.0;
    }
    q *= 1.0e-7;
    // Vertices by their rounded position, numbered in first-seen order.
    let mut verts: HashMap<[i64; 3], usize> = HashMap::new();
    let mut vid = vec![[0usize; 3]; nf];
    for (i, fa) in f.iter().enumerate() {
        for j in 0..3 {
            let key: [i64; 3] = std::array::from_fn(|k| ((fa[3 * j + 3 + k] - cmin[k]) / q).round() as i64);
            let n = verts.len() + 1;
            vid[i][j] = *verts.entry(key).or_insert(n);
        }
    }
    let mut nbr = vec![[usize::MAX; 3]; nf];
    let mut same = vec![[false; 3]; nf];
    let mut edges: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
    for i in 0..nf {
        for j in 0..3 {
            let (va, vb) = (vid[i][ie[j][0]], vid[i][ie[j][1]]);
            let key = (va.min(vb), va.max(vb));
            match edges.get(&key) {
                None => {
                    edges.insert(key, (i, j));
                }
                Some(&(k, l)) => {
                    if nbr[k][l] == usize::MAX {
                        nbr[i][j] = k;
                        nbr[k][l] = i;
                        let da = vid[i][ie[j][0]] < vid[i][ie[j][1]];
                        let db = vid[k][ie[l][0]] < vid[k][ie[l][1]];
                        same[i][j] = da == db;
                        same[k][l] = same[i][j];
                    }
                }
            }
        }
    }
    // `IF( Nbr(j,i) <= i ) CYCLE`, 1-based with 0 for none.
    let later = |i: usize, k: usize| k != usize::MAX && k > i;
    for i in 0..nf {
        for j in 0..3 {
            if later(i, nbr[i][j]) && same[i][j] {
                out.bad_in += 1;
            }
        }
    }
    let mut flip = vec![false; nf];
    let mut visited = vec![false; nf];
    for i in 0..nf {
        if visited[i] {
            continue;
        }
        out.patches += 1;
        let mut stack = vec![i];
        visited[i] = true;
        let mut comp = Vec::new();
        while let Some(k) = stack.pop() {
            comp.push(k);
            for j in 0..3 {
                let l = nbr[k][j];
                if l == usize::MAX || visited[l] {
                    continue;
                }
                flip[l] = same[k][j] != flip[k];
                visited[l] = true;
                stack.push(l);
            }
        }
        let mut vote = 0.0;
        for &k in &comp {
            if flip[k] {
                vote -= f[k][12];
            } else {
                vote += f[k][12];
            }
        }
        if vote < 0.0 && !keep_dir {
            for &k in &comp {
                flip[k] = !flip[k];
            }
        }
    }
    for i in 0..nf {
        for j in 0..3 {
            let k = nbr[i][j];
            if later(i, k) && same[i][j] != (flip[i] != flip[k]) {
                out.bad += 1;
            }
        }
    }
    for (fa, &fl) in f.iter_mut().zip(&flip) {
        if !fl {
            continue;
        }
        out.reversed += 1;
        for k in 0..3 {
            fa[k] = -fa[k];
            fa.swap(3 + k, 9 + k);
        }
    }
    out
}

/// One `solid <name> ... endsolid <name>` block of the facets.
pub fn write_solid(out: &mut String, name: &str, facets: &[Facet]) {
    let _ = writeln!(out, "solid {name}");
    for fa in facets {
        let _ = writeln!(out, "  facet normal{}{}{}", es(fa[0], 15, 6), es(fa[1], 15, 6), es(fa[2], 15, 6));
        let _ = writeln!(out, "    outer loop");
        for j in 0..3 {
            let v = &fa[3 * j + 3..3 * j + 6];
            let _ = writeln!(out, "      vertex{}{}{}", es(v[0], 15, 6), es(v[1], 15, 6), es(v[2], 15, 6));
        }
        let _ = writeln!(out, "    endloop");
        let _ = writeln!(out, "  endfacet");
    }
    let _ = writeln!(out, "endsolid {name}");
}

/// `NormalVector( Element, Nodes )` of a linear triangle, without an
/// orientation check: the derivatives of `1-u-v, u, v`, the unit normal
/// `(dx/du x dx/dv) / SQRT(det A)`.
pub fn triangle_normal(xyz: &[[f64; 3]; 3]) -> [f64; 3] {
    let dl = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    let dot = |k: usize, c: usize| {
        let mut s = 0.0;
        for i in 0..3 {
            s += dl[i][k] * xyz[i][c];
        }
        s
    };
    let (dxdu, dydu, dzdu) = (dot(0, 0), dot(0, 1), dot(0, 2));
    let (dxdv, dydv, dzdv) = (dot(1, 0), dot(1, 1), dot(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    [
        (dydu * dzdv - dydv * dzdu) * det,
        (dxdv * dzdu - dxdu * dzdv) * det,
        (dxdu * dydv - dxdv * dydu) * det,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn es_matches_gfortran() {
        assert_eq!(es(0.0, 15, 6), "   0.000000E+00");
        assert_eq!(es(-0.0, 15, 6), "  -0.000000E+00");
        assert_eq!(es(-1.0, 15, 6), "  -1.000000E+00");
        assert_eq!(es(0.25, 15, 6), "   2.500000E-01");
    }

    /// Two triangles sharing an edge, wound alike along it: one turns.
    #[test]
    fn opposite_winding_is_aligned() {
        let tri = |a: [f64; 3], b: [f64; 3], c: [f64; 3], vote: f64| {
            let mut f: Facet = [0.0; 13];
            f[3..6].copy_from_slice(&a);
            f[6..9].copy_from_slice(&b);
            f[9..12].copy_from_slice(&c);
            f[12] = vote;
            f
        };
        let (p0, p1, p2, p3) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]);
        let mut f = vec![tri(p0, p1, p2, 1.0), tri(p1, p2, p3, 1.0)];
        let o = orient_facets(&mut f, true);
        assert_eq!(o, Oriented { reversed: 1, patches: 1, bad: 0, bad_in: 1 });
    }
}
