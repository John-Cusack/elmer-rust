//! Cartesian view factors of `fem/tests/radiation2dsymm` (a quarter of a 2D
//! cavity, mirrored in `Viewfactor Symmetry x max = 0.5` and `y max = 0.5`,
//! 12 rays) against the `ViewFactors.dat` the pristine `ViewFactors` program
//! writes for it. `mesh.nodes` is the `f20.12` rewrite RadiationFactors
//! gives the program.

use std::fs;
use std::path::PathBuf;

use elmer_viewfactors::{
    normalize_factors, saved_rows, surface_direction, view_factors_3d, CartSurface, ParentInfo, RadiatorParams,
};

fn data() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/radiation2dsymm")
}

fn lines(name: &str) -> Vec<Vec<f64>> {
    fs::read_to_string(data().join(name))
        .unwrap()
        .lines()
        .map(|l| l.split_whitespace().map(|t| t.parse().unwrap()).collect())
        .collect()
}

/// A radiating line after `SymmetryDuplication`: its (mirrored) node
/// numbers, end points and parents.
#[derive(Clone)]
struct Line {
    nodes: [usize; 2],
    ends: [[f64; 3]; 2],
    parents: [Option<ParentInfo>; 2],
}

impl Line {
    /// `MirrorMesh` in the plane `axis = at`: node `k` becomes `k + nd`.
    fn mirrored(&self, axis: usize, at: f64, nd: usize) -> Self {
        let flip = |mut p: [f64; 3]| {
            p[axis] = 2.0 * at - p[axis];
            p
        };
        Line {
            nodes: self.nodes.map(|k| k + nd),
            ends: self.ends.map(flip),
            parents: self.parents.map(|p| {
                p.map(|mut q| {
                    q.node = flip(q.node);
                    q
                })
            }),
        }
    }

    /// `NormalVector` of the two-node element, turned by
    /// `DirectedNormalVector` (`Radiation Target Body = -1`).
    fn normal(&self) -> [f64; 3] {
        let [a, b] = self.ends;
        let (dxdu, dydu) = (-0.5 * a[0] + 0.5 * b[0], -0.5 * a[1] + 0.5 * b[1]);
        let det = 1.0 / (dxdu * dxdu + dydu * dydu).sqrt();
        let nrm = [-dydu * det, dxdu * det, 0.0];
        let centre = [0, 1, 2].map(|i| (a[i] + b[i]) / 2.0);
        let dir = surface_direction(nrm, centre, self.parents[0], self.parents[1], Some(-1), (false, false)).unwrap();
        if dir > 0.0 {
            nrm
        } else {
            nrm.map(|c| -c)
        }
    }
}

/// The radiating lines (boundaries 1 and 2), then their mirror images.
fn lines_mirrored() -> (Vec<Line>, usize) {
    let nodes: Vec<[f64; 3]> = lines("mesh.nodes").iter().map(|l| [l[2], l[3], l[4]]).collect();
    let bulk = lines("mesh.elements");
    let parent = |id: usize, own: &[usize]| -> Option<ParentInfo> {
        if id == 0 {
            return None;
        }
        let e = &bulk[id - 1];
        let last = e[3..].iter().rev().map(|&n| n as usize).find(|n| !own.contains(n))?;
        Some(ParentInfo {
            body: e[1] as i32,
            node: nodes[last - 1],
        })
    };
    let mut out = Vec::new();
    for l in lines("mesh.boundary") {
        if ![1.0, 2.0].contains(&l[1]) {
            continue;
        }
        let own = [l[5] as usize, l[6] as usize];
        out.push(Line {
            nodes: own,
            ends: own.map(|k| nodes[k - 1]),
            parents: [parent(l[2] as usize, &own), parent(l[3] as usize, &own)],
        });
    }
    let n = out.len();
    let mut nd = nodes.len();
    for axis in [0, 1] {
        let copies: Vec<Line> = out.iter().map(|s| s.mirrored(axis, 0.5, nd)).collect();
        out.extend(copies);
        nd *= 2;
    }
    (out, n)
}

#[test]
fn matches_the_viewfactors_program() {
    let (all, n) = lines_mirrored();
    assert_eq!((n, all.len()), (39, 156));

    // ExtractMeshInfo: the nodes in use, renumbered in ascending order.
    let mut used: Vec<(usize, [f64; 3])> = all
        .iter()
        .flat_map(|s| s.nodes.into_iter().zip(s.ends))
        .collect();
    used.sort_by_key(|u| u.0);
    used.dedup_by_key(|u| u.0);
    let coord: Vec<[f64; 3]> = used.iter().map(|u| u.1).collect();
    let at = |k: usize| used.binary_search_by_key(&k, |u| u.0).unwrap();
    let surfaces: Vec<CartSurface> = all
        .iter()
        .map(|s| CartSurface {
            nodes: s.nodes.iter().map(|&k| at(k)).collect(),
            normal: s.normal(),
        })
        .collect();

    // Viewfactor area tolerance 1, factor tolerance 1, 12 rays; the 2D
    // shadowing segments combined (the default).
    let params = RadiatorParams::from_keywords(Some(1.0), Some(1.0), Some(12), None, None, None);
    let mut f = view_factors_3d(&surfaces, &coord, &params, true).unwrap();

    // SymmetryReduction, then FindInitialMinMax's cut and NormalizeFactors.
    let mut m = all.len();
    for _ in 0..2 {
        let half = m / 2;
        let mut g = Vec::with_capacity(half * half);
        for i in 0..half {
            for j in 0..half {
                g.push(f[i * m + j] + f[i * m + j + half]);
            }
        }
        f = g;
        m = half;
    }
    f.iter_mut().filter(|x| **x < 1e-20).for_each(|x| *x = 0.0);
    let areas: Vec<f64> = all[..n]
        .iter()
        .map(|s| {
            let [a, b] = s.ends;
            ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt()
        })
        .collect();
    normalize_factors(&mut f, &areas, false);
    let rows = saved_rows(&f, n, n, 1e-20, false);

    let dat = lines("ViewFactors.dat");
    let mut at = 0;
    let mut worst: f64 = 0.0;
    for (i, row) in rows.iter().enumerate() {
        let k = dat[at][0] as usize;
        at += 1;
        assert_eq!(k, row.len(), "row {i}");
        for (j, v) in row {
            let want = &dat[at];
            at += 1;
            assert_eq!((want[0] as usize, want[1] as usize), (i + 1, j + 1));
            worst = worst.max((v - want[2]).abs() / want[2].abs().max(1e-12));
        }
    }
    assert_eq!(at, dat.len());
    assert!(worst < 1e-9, "worst relative difference {worst:e}");
}
