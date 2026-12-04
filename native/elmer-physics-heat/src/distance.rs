//! `DistanceSolver1` (fem/src/modules/DistanceSolve.F90, `Procedure =
//! "DistanceSolve" "DistanceSolver1"`): the geometric distance of each node
//! to the nodes of known distance, as the turbulence models read it for
//! `Wall Distance`.
//!
//! The known nodes are those of a body force giving the variable (unless
//! its `<var> Condition` is negative there) and of the active boundary
//! elements whose BC gives it or is a `Noslip Wall BC` (distance zero
//! unless given). `distcomp` sorts all nodes and known points by their
//! distance from a shifted origin (`SortR`, decreasing) and searches the
//! known points outward from each node's place in that order, pruning with
//! the triangle inequality; `Dummy Distance Computation` takes `distcomp0`,
//! the least squared distance by brute force.
//!
//! The shift: the origin moves by `(2c - 1)` times the coordinate ranges,
//! `c` three draws of `RANDOM_NUMBER` from the run's stream, which
//! ElmerSolver seeds with `Random Number Seed` (314159265 by default,
//! `InitializeRandomSeed`); [`elmer_solver::even_random`] is that stream.
//! The distances are measured from the shifted coordinates, so their
//! rounding depends on it.
//!
//! Refused: a partitioned run (the `MPI_ALLREDUCE` of the known points).

use elmer_core::{ElemId, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

/// `Procedure = "DistanceSolve" "DistanceSolver1"`.
pub const DISTANCE1_PROCEDURE: (&str, &str) = ("DistanceSolve", "DistanceSolver1");

const CALLER: &str = "DistanceSolver1";

pub fn distance1_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(DistanceSolver1))
}

/// `DistanceSolver1`.
pub struct DistanceSolver1;

/// `SortR` (GeneralUtils.F90): heap sort of `b` into decreasing order,
/// permuting `a` alongside (a copy of elmer-eigen's `sort_r`; the heap
/// sort's order of equal keys is the Fortran's).
fn sort_r(a: &mut [usize], b: &mut [f64]) {
    let n = a.len().min(b.len());
    if n <= 1 {
        return;
    }
    // 1-based indices, as in the Fortran.
    let mut l = n / 2 + 1;
    let mut ir = n;
    loop {
        let (ra, rb);
        if l > 1 {
            l -= 1;
            ra = a[l - 1];
            rb = b[l - 1];
        } else {
            ra = a[ir - 1];
            rb = b[ir - 1];
            a[ir - 1] = a[0];
            b[ir - 1] = b[0];
            ir -= 1;
            if ir == 1 {
                a[0] = ra;
                b[0] = rb;
                return;
            }
        }
        let mut i = l;
        let mut j = l + l;
        while j <= ir {
            if j < ir && b[j - 1] > b[j] {
                j += 1;
            }
            if rb > b[j - 1] {
                a[i - 1] = a[j - 1];
                b[i - 1] = b[j - 1];
                i = j;
                j += i;
            } else {
                j = ir + 1;
            }
            a[i - 1] = ra;
            b[i - 1] = rb;
        }
    }
}

/// The known points: their mesh nodes in the order found (`aperm`), each
/// node's place in that list (`bperm`, 0 for none) and the known distance
/// at each mesh node (`bdist`).
struct Known {
    aperm: Vec<usize>,
    bperm: Vec<usize>,
    bdist: Vec<f64>,
}

impl Known {
    fn add(&mut self, j: usize, d: f64) {
        if self.bperm[j] == 0 {
            self.aperm.push(j);
            self.bperm[j] = self.aperm.len();
            self.bdist[j] = d;
        }
    }
}

/// `distcomp`: the distance of each mesh node `j` (0-based) to the nearest
/// known point plus that point's known distance, a known node keeping its
/// own; `xyz` the node coordinates, `p` the known points' coordinates and
/// `bd` their distances, `c` the origin shift of `RANDOM_NUMBER`.
fn distcomp(xyz: &[[f64; 3]], known: &Known, p: &[[f64; 3]], bd: &[f64], c: [f64; 3]) -> Vec<f64> {
    let n = xyz.len();
    let nb = p.len();
    let nnb = n + nb;
    // 1-based point arrays of the Fortran, coordinate by coordinate.
    let mut xx: [Vec<f64>; 3] = std::array::from_fn(|a| xyz.iter().chain(p).map(|x| x[a]).collect());
    let bbd: Vec<f64> = known.bdist.iter().chain(bd).copied().collect();
    for (a, v) in xx.iter_mut().enumerate() {
        let max = v.iter().fold(f64::NEG_INFINITY, |m, &x| m.max(x));
        let min = v.iter().fold(f64::INFINITY, |m, &x| m.min(x));
        let l = max - min;
        for x in v.iter_mut() {
            *x += l * (2.0 * c[a] - 1.0);
        }
    }
    let mut d: Vec<f64> = (0..nnb).map(|i| (xx[0][i] * xx[0][i] + xx[1][i] * xx[1][i] + xx[2][i] * xx[2][i]).sqrt()).collect();
    let mut dperm: Vec<usize> = (1..=nnb).collect();
    sort_r(&mut dperm, &mut d);

    // The known points in the sorted order, and how many precede each place.
    let mut near = vec![0usize; nnb];
    let (mut xp, mut yp, mut zp, mut dd, mut bds) = (vec![0.0; nb], vec![0.0; nb], vec![0.0; nb], vec![0.0; nb], vec![0.0; nb]);
    let mut j = 0;
    for i in 0..nnb {
        near[i] = j;
        if dperm[i] > n {
            let q = dperm[i] - 1;
            xp[j] = xx[0][q];
            yp[j] = xx[1][q];
            zp[j] = xx[2][q];
            dd[j] = d[i];
            bds[j] = bbd[q];
            j += 1;
        }
    }

    let mut distance = vec![0.0; n];
    for i in 0..nnb {
        let jn = dperm[i];
        if jn > n {
            continue;
        }
        let j = jn - 1;
        if known.bperm[j] != 0 {
            distance[j] = known.bdist[j];
            continue;
        }
        let dl = d[i];
        let (xl, yl, zl) = (xx[0][j], xx[1][j], xx[2][j]);
        let mut dist = f64::MAX;
        let mut minl = 0;
        let mut probe = |l: usize, dist: &mut f64| -> bool {
            let s = dd[l] - dl;
            if s * s > *dist {
                return false;
            }
            let (a, b, c) = (xp[l] - xl, yp[l] - yl, zp[l] - zl);
            let ldist = a * a + b * b + c * c;
            if *dist > ldist {
                minl = l;
                *dist = ldist;
            }
            true
        };
        // DO l=near(i)+1,nb then DO l=near(i),1,-1 (1-based).
        for l in near[i]..nb {
            if !probe(l, &mut dist) {
                break;
            }
        }
        for l in (0..near[i]).rev() {
            if !probe(l, &mut dist) {
                break;
            }
        }
        distance[j] = dist.sqrt() + bds[minl];
    }
    distance
}

/// `distcomp0`: the least squared distance to the known points (not its
/// square root), zero at the known nodes.
fn distcomp0(xyz: &[[f64; 3]], known: &Known, p: &[[f64; 3]]) -> Vec<f64> {
    xyz.iter()
        .enumerate()
        .map(|(i, x)| {
            if known.bperm[i] != 0 {
                return 0.0;
            }
            let mut d = f64::MAX;
            for q in p {
                let (a, b, c) = (q[0] - x[0], q[1] - x[1], q[2] - x[2]);
                d = d.min(a * a + b * b + c * c);
            }
            d
        })
        .collect()
}

fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key).unwrap_or(false)
}

impl Solver for DistanceSolver1 {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if ctx.primary().map(|v| v.dofs) != Some(1) {
            return Err(SolverError::fatal(CALLER, "the solver variable must be a scalar"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------------", 5);
        ctx.info(CALLER, "Using geometric distance solver", 5);
        ctx.info(CALLER, "-------------------------------------------", 5);
        if ctx.node_owned().is_some() {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: a partitioned run (the known points' MPI_ALLREDUCE)"
            )));
        }
        let name = ctx.variable_name().unwrap_or_default().to_string();
        let n = ctx.mesh.n_nodes();
        let mut known = Known { aperm: Vec::new(), bperm: vec![0; n], bdist: vec![0.0; n] };
        let dummy = flag(ctx.params(), "dummy distance computation");

        // Body forces giving the distance: `<var> Condition` < 0 skips a node.
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for e in elems {
            let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force) else { continue };
            let Some(work) = ctx.real_at_nodes(bf, &name, e)? else { continue };
            let cond = ctx.real_at_nodes(bf, &format!("{name} condition"), e)?;
            for (i, &node) in ctx.mesh.element(e).nodes.iter().enumerate() {
                if cond.as_ref().is_some_and(|c| c[i] < 0.0) {
                    continue;
                }
                known.add(node as usize, work[i]);
            }
        }

        // ActiveBoundaryElement: all of the element's dofs in the system.
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut dofs = Vec::new();
        for e in bnd {
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                continue;
            }
            let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
            let work = ctx.real_at_nodes(bc, &name, e)?;
            if work.is_some() || flag(bc, "noslip wall bc") {
                for (i, &node) in ctx.mesh.element(e).nodes.iter().enumerate() {
                    known.add(node as usize, work.as_ref().map_or(0.0, |w| w[i]));
                }
            }
        }

        if known.aperm.is_empty() {
            ctx.warn(CALLER, "No known distances given for the distance solver!");
            return Ok(());
        }
        ctx.info(CALLER, &format!("Number of fixed nodes on bulk: {}", known.aperm.len()), 8);

        let xyz: Vec<[f64; 3]> = (0..n as u32).map(|k| ctx.mesh.coord(k)).collect();
        let p: Vec<[f64; 3]> = known.aperm.iter().map(|&j| xyz[j]).collect();
        let bd: Vec<f64> = known.aperm.iter().map(|&j| known.bdist[j]).collect();
        let at_nodes = if dummy { distcomp0(&xyz, &known, &p) } else {
            // CALL RANDOM_NUMBER(c), c(1:3) in order.
            let c: [f64; 3] = std::array::from_fn(|_| elmer_solver::even_random());
            distcomp(&xyz, &known, &p, &bd, c)
        };

        let var = ctx.sim.vars.get_mut(&name).ok_or_else(|| SolverError::NoVariable(name.clone()))?;
        // distcomp0 starts from HUGE everywhere; distcomp writes the nodes.
        if dummy {
            var.values.iter_mut().for_each(|x| *x = f64::MAX);
        }
        for (j, &d) in at_nodes.iter().enumerate() {
            let k = match &var.perm {
                Some(perm) => perm.get(j).copied().unwrap_or(NO_DOF),
                None => j as u32,
            };
            if k != NO_DOF {
                var.values[k as usize] = d;
            }
        }
        let max = var.values.iter().fold(f64::MIN, |m, &x| m.max(x));
        let mut sum = 0.0;
        for x in &var.values {
            sum += x * x;
        }
        var.conv.norm = sum.sqrt();
        var.values_changed = true;
        ctx.info(
            CALLER,
            &format!("Maximum distance from given nodes: {}", elmer_solver::fortran_fmt::es(max, 12, 3)),
            8,
        );
        ctx.info(CALLER, "All done", 4);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn known(n: usize, nodes: &[(usize, f64)]) -> Known {
        let mut k = Known { aperm: Vec::new(), bperm: vec![0; n], bdist: vec![0.0; n] };
        for &(j, d) in nodes {
            k.add(j, d);
        }
        k
    }

    /// A 5 x 4 grid with the bottom row and the left column known:
    /// distcomp's pruned search finds the brute-force nearest point, at
    /// any origin shift.
    #[test]
    fn distcomp_is_the_nearest_known_point() {
        let mut xyz = Vec::new();
        for j in 0..4 {
            for i in 0..5 {
                xyz.push([0.3 * i as f64 - 0.2, 0.17 * (j * j) as f64, 0.0]);
            }
        }
        let fixed: Vec<(usize, f64)> = (0..5).map(|i| (i, 0.0)).chain((1..4).map(|j| (5 * j, 0.0))).collect();
        let k = known(xyz.len(), &fixed);
        let p: Vec<[f64; 3]> = k.aperm.iter().map(|&j| xyz[j]).collect();
        let bd = vec![0.0; p.len()];
        for c in [[0.5; 3], [0.1, 0.9, 0.3], [0.97, 0.02, 0.5]] {
            let d = distcomp(&xyz, &k, &p, &bd, c);
            for (j, x) in xyz.iter().enumerate() {
                let want = p
                    .iter()
                    .map(|q| ((q[0] - x[0]).powi(2) + (q[1] - x[1]).powi(2)).sqrt())
                    .fold(f64::MAX, f64::min);
                assert!((d[j] - want).abs() <= 1e-14, "node {j}: {} vs {want}", d[j]);
            }
        }
        // Without a shift the known nodes are exact zeros and the others
        // the exact square roots of the nearest squared distances.
        let d = distcomp(&xyz, &k, &p, &bd, [0.5; 3]);
        assert_eq!(d[0], 0.0);
        assert_eq!(d[6], (0.3f64 * 0.3).sqrt().min(0.17));
    }

    /// The known distances are added: a point of distance 1 at the origin.
    #[test]
    fn distcomp_adds_the_known_distance() {
        let xyz = vec![[0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [6.0, 8.0, 0.0]];
        let k = known(3, &[(0, 1.0)]);
        let d = distcomp(&xyz, &k, &[[0.0; 3]], &[1.0], [0.5; 3]);
        assert_eq!(d, vec![1.0, 6.0, 11.0]);
        // distcomp0: the squared distance, zero at the known node.
        assert_eq!(distcomp0(&xyz, &k, &[[0.0; 3]]), vec![0.0, 25.0, 100.0]);
    }

    #[test]
    fn sort_r_is_decreasing() {
        let mut a: Vec<usize> = (1..=6).collect();
        let mut b = vec![0.3, 2.0, -1.0, 2.0, 0.5, 7.0];
        sort_r(&mut a, &mut b);
        assert_eq!(b, vec![7.0, 2.0, 2.0, 0.5, 0.3, -1.0]);
        assert_eq!(a[0], 6);
        assert_eq!(a[5], 3);
    }
}
