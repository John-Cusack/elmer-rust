//! The facet handling of `SaveSTLSurface` (SaveUtils.F90:1439-2021) shared
//! by its callers: ResultOutputSolver's `STL Format` and IsosurfaceSolver's
//! `Save STL File`.

use std::collections::HashMap;
use std::fmt::Write as _;

use crate::fortran_fmt::es;

/// The values kept per facet: normal, three vertices, vote (`FacetVals`).
pub type Facet = [f64; 13];

/// What `OrientFacets` reports: the facets turned (`nRev`), the connected
/// patches (`nComp`), the shared edges left inconsistent (`nBad`) and those
/// that came in inconsistent (`nBadIn`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Oriented {
    pub rev: usize,
    pub comp: usize,
    pub bad: usize,
    pub bad_in: usize,
}

/// `OrientFacets` (SaveUtils.F90): the vertices welded on a grid of 1e-7
/// of the largest extent, the facets sharing an edge made neighbours, each
/// connected patch walked and wound consistently, then turned as a whole
/// to agree with the sum of its votes unless `keep_dir`
/// (`KeepOrientation`).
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
    for i in 0..nf {
        for j in 0..3 {
            let k = nbr[i][j];
            if k != usize::MAX && k > i && same[i][j] {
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
        out.comp += 1;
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
            if k != usize::MAX && k > i && same[i][j] != (flip[i] != flip[k]) {
                out.bad += 1;
            }
        }
    }
    for (fa, &fl) in f.iter_mut().zip(&flip) {
        if !fl {
            continue;
        }
        out.rev += 1;
        for k in 0..3 {
            fa[k] = -fa[k];
            fa.swap(3 + k, 9 + k);
        }
    }
    out
}

/// One `solid <name>` ... `endsolid <name>` of the file, the facets in
/// `'(A,3ES15.6)'`.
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

#[cfg(test)]
mod tests {
    use super::*;

    fn facet(a: [f64; 3], b: [f64; 3], c: [f64; 3], vote: f64) -> Facet {
        let mut f = [0.0; 13];
        f[2] = 1.0;
        f[3..6].copy_from_slice(&a);
        f[6..9].copy_from_slice(&b);
        f[9..12].copy_from_slice(&c);
        f[12] = vote;
        f
    }

    #[test]
    fn a_patch_is_wound_consistently_and_kept_or_turned_by_its_votes() {
        // Two triangles of the unit square, the second wound the wrong way.
        let base = [
            facet([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], -1.0),
            facet([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], 1.0),
        ];
        let mut f = base;
        let o = orient_facets(&mut f, true);
        assert_eq!(o, Oriented { rev: 1, comp: 1, bad: 0, bad_in: 1 });
        assert_eq!(f[0], base[0]);
        assert_eq!(f[1][9..12], [0.0, 0.0, 0.0]);
        // The votes, counted as wound after the walk, say the patch faces the
        // other way: the first facet turns instead of the second.
        let mut f = base;
        let o = orient_facets(&mut f, false);
        assert_eq!(o.rev, 1);
        assert_eq!(f[1], base[1]);
        assert_eq!(f[0][2], -1.0);
    }
}
