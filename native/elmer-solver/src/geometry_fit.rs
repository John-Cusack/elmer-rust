//! The circle part of `CylinderFit` (GeometryFitting.F90:68-449), shared by
//! `FollowCurvedBoundary` (elmer-run) and the `<var> Hinge` condition of
//! `SetDirichletBoundaries` (BoundaryConditionUtils.F90:1355-1363), with
//! the collective reductions it makes in BC mode ([`FitReduce`]).

use crate::error::SolverError;
use crate::nt::tangent_directions;

/// The collective steps of `CylinderFit` over the partitions (`BCMode`
/// with `ParEnv % PEs > 1`) and the node tags of `SetCurvedBoundary`.
/// [`Serial`] for one partition.
pub trait FitReduce {
    /// `MPI_ALLREDUCE(..., MPI_MAX)` of `v`, in place.
    fn max(&self, v: &mut [f64]);
    /// More than one partition (`ParEnv % PEs > 1`).
    fn parallel(&self) -> bool;
    /// `CommunicateParallelSystemTag(ParallelInfo, LTag = tags)`: a node
    /// tagged on any partition that holds it is tagged on every one.
    fn share_tags(&self, tags: &mut [bool]);
}

/// One partition: no reductions.
pub struct Serial;

impl FitReduce for Serial {
    fn max(&self, _v: &mut [f64]) {}

    fn parallel(&self) -> bool {
        false
    }

    fn share_tags(&self, _tags: &mut [bool]) {}
}

/// `ParallelReduction(x, 2)`: the maximum over the partitions.
pub fn reduce_max(r: &dyn FitReduce, x: f64) -> f64 {
    let mut v = [x];
    r.max(&mut v);
    v[0]
}

/// `ParallelReduction(x, 1)`: the minimum, as the negated maximum.
pub fn reduce_min(r: &dyn FitReduce, x: f64) -> f64 {
    -reduce_max(r, -x)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `Det3x3` (LinearAlgebra.F90:883), `a[row][col]`.
pub fn det3x3(a: [[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// The circle part of `CylinderFit` (GeometryFitting.F90:68) for the axis
/// `axis`, over the `active` nodes: in the plane of `TangentDirections(axis)`,
/// the extremes along `Tangent1` and the node farthest from both, and the
/// circle through the three. Returns the centre `x0 Tangent1 + y0 Tangent2`
/// and the radius.
///
/// In parallel the extremes and the farthest node are those of every
/// partition: a partition whose own value is within 1e-8 of the reduced one
/// gives its node's coordinates, the others `-HUGE`, and the coordinates
/// are reduced by their maximum.
pub fn fit_circle(x: &[[f64; 3]], active: &[bool], axis: [f64; 3], r: &dyn FitReduce) -> Result<([f64; 3], f64), SolverError> {
    let (t1, t2) = tangent_directions(axis);
    let (mut min_d, mut max_d) = (f64::MAX, -f64::MAX);
    let mut ind = [0usize; 3];
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let d1 = dot(t1, *p);
        if d1 < min_d {
            min_d = d1;
            ind[0] = i;
        }
        if d1 > max_d {
            max_d = d1;
            ind[1] = i;
        }
    }
    let mut cc = [[-f64::MAX; 3]; 3];
    for j in 0..2 {
        if r.parallel() {
            let (mine, all) = if j == 0 { (min_d, reduce_min(r, min_d)) } else { (max_d, reduce_max(r, max_d)) };
            if (mine - all).abs() > 1.0e-8 {
                continue;
            }
        }
        let p = x[ind[j]];
        cc[j] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    }
    if r.parallel() {
        let mut v = [cc[0][0], cc[0][1], cc[0][2], cc[1][0], cc[1][1], cc[1][2]];
        r.max(&mut v);
        cc[0] = [v[0], v[1], v[2]];
        cc[1] = [v[3], v[4], v[5]];
    }
    let mut maxdist = 0.0;
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let (d1, d2) = (dot(t1, *p), dot(t2, *p));
        let mut mind = f64::MAX;
        for c in cc.iter().take(2) {
            mind = mind.min((d1 - c[0]).powi(2) + (d2 - c[1]).powi(2));
        }
        if maxdist < mind {
            maxdist = mind;
            ind[2] = i;
        }
    }
    let doit = !r.parallel() || (maxdist - reduce_max(r, maxdist)).abs() < 1.0e-8;
    if doit {
        let p = x[ind[2]];
        cc[2] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    }
    if r.parallel() {
        let mut v: Vec<f64> = cc.iter().flatten().copied().collect();
        r.max(&mut v);
        cc = std::array::from_fn(|k| [v[3 * k], v[3 * k + 1], v[3 * k + 2]]);
    }
    let sq = |k: usize| cc[k][0] * cc[k][0] + cc[k][1] * cc[k][1];
    let m11 = det3x3(std::array::from_fn(|k| [cc[k][0], cc[k][1], 1.0]));
    let m12 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][1], 1.0]));
    let m13 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], 1.0]));
    let m14 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], cc[k][1]]));
    if m11.abs() < f64::EPSILON {
        return Err(SolverError::fatal("CylinderFit", "Points cannot be an a circle"));
    }
    let x0 = 0.5 * m12 / m11;
    let y0 = -0.5 * m13 / m11;
    let rad = (x0 * x0 + y0 * y0 + m14 / m11).sqrt();
    let c: [f64; 3] = std::array::from_fn(|a| x0 * t1[a] + y0 * t2[a]);
    Ok((c, rad))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_circle_through_boundary_points_is_recovered() {
        let (c, rad) = ([1.5, -0.5, 0.0], 2.0);
        let x: Vec<[f64; 3]> = (0..12)
            .map(|k| {
                let t = 0.4 + 0.2 * k as f64;
                [c[0] + rad * t.cos(), c[1] + rad * t.sin(), 0.0]
            })
            .collect();
        let mut active = vec![true; x.len()];
        active[5] = false;
        let (fc, fr) = fit_circle(&x, &active, [0.0, 0.0, 1.0], &Serial).unwrap();
        assert!((fr - rad).abs() < 1e-12, "{fr}");
        assert!((fc[0] - c[0]).abs() < 1e-12 && (fc[1] - c[1]).abs() < 1e-12, "{fc:?}");
        assert_eq!(fc[2], 0.0);
    }

    #[test]
    fn collinear_points_are_refused() {
        let x: Vec<[f64; 3]> = (0..4).map(|k| [k as f64, 2.0 * k as f64, 0.0]).collect();
        assert!(fit_circle(&x, &[true; 4], [0.0, 0.0, 1.0], &Serial).is_err());
    }

    #[test]
    fn det3x3_of_a_permutation_is_its_sign() {
        assert_eq!(det3x3([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]), -1.0);
        assert_eq!(det3x3([[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]]), 24.0);
    }
}
