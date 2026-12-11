//! The potential-field recovery shared by StatElecSolve and StatCurrentSolve:
//! `LocalPostAssembly` of both modules (StatElecSolve.F90:1206,
//! StatCurrentSolve.F90:1028) and their dense element solve.

use std::f64::consts::PI;

use elmer_core::{BasisEval, ElementBasis, ElementType, Quadrature};

use crate::common::{check_len, interp};
use crate::error::ScalarError;

/// A material coefficient at the element nodes, by the shape of its keyword
/// (`ListGetElementReal`'s `Rdim`): one value, a diagonal or a full tensor.
#[derive(Clone, Debug, PartialEq)]
pub enum Coefficient {
    /// A constant keyword on an element of `n` nodes: `ListGetElementReal`
    /// returns its value as it is, without `SUM(Basis * values)`, which
    /// differs from it in the last bits (Lists.F90:7025, 7057).
    Constant { value: f64, n: usize },
    Scalar(Vec<f64>),
    Diagonal(Vec<[f64; 3]>),
    Full(Vec<[[f64; 3]; 3]>),
}

impl Coefficient {
    pub fn len(&self) -> usize {
        match self {
            Coefficient::Constant { n, .. } => *n,
            Coefficient::Scalar(v) => v.len(),
            Coefficient::Diagonal(v) => v.len(),
            Coefficient::Full(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// `CondAtIp` of a scalar keyword at the point with basis values `phi`;
    /// `None` for a tensor.
    fn scalar_at(&self, phi: &[f64]) -> Option<f64> {
        match self {
            Coefficient::Constant { value, .. } => Some(*value),
            Coefficient::Scalar(c) => Some(interp(phi, c)),
            Coefficient::Diagonal(_) | Coefficient::Full(_) => None,
        }
    }

    /// `scale C grad`, restricted to the first `dim` components, at the point
    /// with basis values `phi`; a scalar as `EpsAtIp = Eps0 * eps`, then
    /// `EpsAtIp * Grad` (StatElecSolve.F90:1281-1297).
    pub(crate) fn times(&self, phi: &[f64], grad: &[f64; 3], dim: usize, scale: f64) -> [f64; 3] {
        let mut out = [0.0; 3];
        match self {
            Coefficient::Constant { .. } | Coefficient::Scalar(_) => {
                let c = scale * self.scalar_at(phi).expect("a scalar");
                for i in 0..dim {
                    out[i] = c * grad[i];
                }
                return out;
            }
            Coefficient::Diagonal(c) => {
                for i in 0..dim {
                    out[i] = phi.iter().zip(c).map(|(b, c)| b * c[i]).sum::<f64>() * grad[i];
                }
            }
            Coefficient::Full(c) => {
                for i in 0..dim {
                    for j in 0..dim {
                        out[i] +=
                            phi.iter().zip(c).map(|(b, c)| b * c[i][j]).sum::<f64>() * grad[j];
                    }
                }
            }
        }
        out.iter_mut().for_each(|v| *v *= scale);
        out
    }

    /// Adds one point's stiffness of weight `w` to the row-major `n x n`
    /// `stiff` as `LocalMatrix` forms it (StatCurrentSolve.F90:671-692): for
    /// a scalar `(Weight * CondAtIp) * MATMUL(dBasisdx, TRANSPOSE(dBasisdx))`,
    /// for a tensor `Weight * A` with `A` over the first `dim` components.
    pub(crate) fn add_stiffness(&self, stiff: &mut [f64], w: f64, phi: &[f64], dphi: &[[f64; 3]], dim: usize) {
        let n = dphi.len();
        if let Some(c) = self.scalar_at(phi) {
            let wc = w * c;
            for (row, dp) in stiff.chunks_exact_mut(n).zip(dphi) {
                for (s, dq) in row.iter_mut().zip(dphi) {
                    *s += wc * (dp[0] * dq[0] + dp[1] * dq[1] + dp[2] * dq[2]);
                }
            }
            return;
        }
        for p in 0..n {
            for q in 0..n {
                stiff[p * n + q] += w * self.tensor_integrand(phi, dphi, p, q, dim);
            }
        }
    }

    /// `A` of a tensor coefficient: `grad phi_p . C grad phi_q` over the
    /// first `dim` components.
    fn tensor_integrand(&self, phi: &[f64], dphi: &[[f64; 3]], p: usize, q: usize, dim: usize) -> f64 {
        match self {
            Coefficient::Constant { .. } | Coefficient::Scalar(_) => 0.0,
            Coefficient::Diagonal(c) => (0..dim)
                .map(|i| {
                    phi.iter().zip(c).map(|(b, c)| b * c[i]).sum::<f64>() * dphi[p][i] * dphi[q][i]
                })
                .sum(),
            Coefficient::Full(c) => {
                let mut a = 0.0;
                for i in 0..dim {
                    for j in 0..dim {
                        a += phi.iter().zip(c).map(|(b, c)| b * c[i][j]).sum::<f64>()
                            * dphi[p][i]
                            * dphi[q][j];
                    }
                }
                a
            }
        }
    }
}

/// Element-level switches for [`potential_post_local`].
#[derive(Clone, Debug, PartialEq)]
pub struct PostConfig {
    pub dim: usize,
    /// The measure becomes `2 pi r dr dz`.
    pub axisymmetric: bool,
    pub quad_points: Option<usize>,
}

/// One element's contribution to the postprocessing fields. The rows are the
/// right-hand sides `int f phi_i` of the nodal projection of each field
/// against `mass`.
#[derive(Clone, Debug, Default)]
pub struct PotentialPostLocal {
    pub n: usize,
    /// Consistent mass matrix, row-major `n x n`.
    pub mass: Vec<f64>,
    /// `int phi_i`: the nodal weights.
    pub weights: Vec<f64>,
    /// `int E.J phi_i`: twice the energy density, or the Joule heating.
    pub heat: Vec<f64>,
    /// `int -C grad(V)_j phi_i` for j in 0..dim (rest zero).
    pub flux: [Vec<f64>; 3],
    /// `int -grad(V)_j phi_i` for j in 0..dim (rest zero).
    pub field: [Vec<f64>; 3],
    /// `int dV`.
    pub volume: f64,
    /// `int E.J dV`.
    pub heat_integral: f64,
    /// `int V dV`.
    pub potential_integral: f64,
    /// `Weight`, `Weight * Heat` and `Weight * SUM(Basis * ElementPot)` at
    /// each integration point: the solvers' totals over all elements add
    /// these one by one (StatCurrentSolve.F90:1124-1135), not the element
    /// integrals above.
    pub points: Vec<[f64; 3]>,
}

/// The postprocessing integrals of one element for the potential `pot` at its
/// nodes and the coefficient `coef` (relative permittivity or electric
/// conductivity) times `scale` (the permittivity of vacuum, or 1).
#[allow(clippy::too_many_arguments)]
pub fn potential_post_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    pot: &[f64],
    coef: &Coefficient,
    scale: f64,
    cfg: &PostConfig,
    out: &mut PotentialPostLocal,
) -> Result<(), ScalarError> {
    let n = xyz.len();
    check_len("potential", n, pot.len())?;
    check_len("coefficient", n, coef.len())?;
    if !(1..=3).contains(&cfg.dim) {
        return Err(ScalarError::Invalid(format!(
            "dim {} not in 1..=3",
            cfg.dim
        )));
    }
    let dim = cfg.dim;
    out.n = n;
    out.mass.clear();
    out.mass.resize(n * n, 0.0);
    for v in [&mut out.weights, &mut out.heat] {
        v.clear();
        v.resize(n, 0.0);
    }
    for v in out.flux.iter_mut().chain(out.field.iter_mut()) {
        v.clear();
        v.resize(n, 0.0);
    }
    out.volume = 0.0;
    out.heat_integral = 0.0;
    out.potential_integral = 0.0;
    out.points.clear();

    let ips = quad.gauss_points(etype, cfg.quad_points);
    if ips.is_empty() {
        return Err(ScalarError::NoQuadrature(etype.0));
    }
    let mut be = BasisEval::default();
    for qp in &ips {
        basis
            .eval(etype, xyz, qp.uvw, &mut be)
            .map_err(ScalarError::Basis)?;
        let phi = &be.basis[..n];
        let dphi = &be.dbasis_dx[..n];
        let mut w = qp.weight * be.det_j;
        if cfg.axisymmetric {
            w = w * 2.0 * PI * phi.iter().zip(xyz).map(|(b, x)| b * x[0]).sum::<f64>();
        }

        for i in 0..n {
            for j in 0..n {
                out.mass[i * n + j] += w * phi[i] * phi[j];
            }
            out.weights[i] += w * phi[i];
        }
        let mut grad = [0.0; 3];
        for (j, g) in grad.iter_mut().enumerate().take(dim) {
            *g = (0..n).map(|k| dphi[k][j] * pot[k]).sum();
        }
        let cgrad = coef.times(phi, &grad, dim, scale);
        let heat: f64 = (0..dim).map(|j| grad[j] * cgrad[j]).sum();
        for j in 0..dim {
            for i in 0..n {
                out.field[j][i] -= grad[j] * w * phi[i];
                out.flux[j][i] -= cgrad[j] * w * phi[i];
            }
        }
        for i in 0..n {
            out.heat[i] += heat * w * phi[i];
        }
        let terms = [w, w * heat, w * interp(phi, pot)];
        out.volume += terms[0];
        out.heat_integral += terms[1];
        out.potential_integral += terms[2];
        out.points.push(terms);
    }
    Ok(())
}

/// `LUDecomp` (LinearAlgebra.F90:191) of the small element mass matrix: `AP =
/// LU` with column pivoting and the reciprocal diagonal, for repeated
/// `LUSolve`s (:132) against different right-hand sides.
pub struct DenseLu {
    n: usize,
    lu: Vec<f64>,
    /// `pivot(i)`: the column swapped with column `i`.
    piv: Vec<usize>,
}

impl DenseLu {
    /// Factors the row-major `n x n` matrix `a`.
    pub fn new(mut a: Vec<f64>, n: usize) -> Result<Self, ScalarError> {
        let singular = || ScalarError::Invalid("LU-decomposition fails".into());
        let at = |i: usize, j: usize| i * n + j;
        let mut piv: Vec<usize> = (0..n).collect();
        for i in 0..n {
            let mut j = i;
            for k in i + 1..n {
                if a[at(i, k)].abs() > a[at(i, j)].abs() {
                    j = k;
                }
            }
            if a[at(i, j)] == 0.0 {
                return Err(singular());
            }
            piv[i] = j;
            if j != i {
                for k in 0..=i {
                    a.swap(at(k, j), at(k, i));
                }
            }
            for k in i + 1..n {
                a[at(i, k)] /= a[at(i, i)];
            }
            for k in i + 1..n {
                if j != i {
                    a.swap(at(k, i), at(k, j));
                }
                for l in i + 1..n {
                    a[at(k, l)] -= a[at(k, i)] * a[at(i, l)];
                }
            }
        }
        for i in 0..n {
            a[at(i, i)] = 1.0 / a[at(i, i)];
        }
        Ok(Self { n, lu: a, piv })
    }

    /// Solves `A x = b` in place.
    pub fn solve(&self, x: &mut [f64]) {
        let n = self.n;
        for i in 0..n {
            let mut s = x[i];
            for j in 0..i {
                s -= self.lu[i * n + j] * x[j];
            }
            x[i] = self.lu[i * n + i] * s;
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for j in i + 1..n {
                s -= self.lu[i * n + j] * x[j];
            }
            x[i] = s;
        }
        for i in (0..n).rev() {
            if self.piv[i] != i {
                x.swap(i, self.piv[i]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A constant conductivity is used as it is, and multiplied into the
    /// weight before the gradient product (StatCurrentSolve.F90:671-672).
    #[test]
    fn constant_coefficient_is_not_interpolated() {
        let (c, w) = (58.14e6, 0.037);
        let phi = [0.5854101966249685, 0.1381966011250105, 0.1381966011250105, 0.1381966011250105];
        let dphi = [[-1.1, -0.7, 0.3], [0.9, 0.2, -0.4], [0.1, 0.6, 0.7], [0.1, -0.1, -0.6]];
        // The nodal form differs: the basis sums to one only to rounding.
        assert_ne!(interp(&phi, &[c; 4]).to_bits(), f64::to_bits(c));
        let k = Coefficient::Constant { value: c, n: 4 };
        let mut stiff = vec![0.0; 16];
        k.add_stiffness(&mut stiff, w, &phi, &dphi, 3);
        for p in 0..4 {
            for q in 0..4 {
                let s = dphi[p][0] * dphi[q][0] + dphi[p][1] * dphi[q][1] + dphi[p][2] * dphi[q][2];
                assert_eq!(stiff[p * 4 + q].to_bits(), (w * c * s).to_bits());
            }
        }
        let g = k.times(&phi, &dphi[0], 3, 1.0);
        assert_eq!(g, [c * dphi[0][0], c * dphi[0][1], c * dphi[0][2]]);
    }
}
