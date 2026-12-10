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

    /// `C grad`, restricted to the first `dim` components, at the point with
    /// basis values `phi`.
    pub(crate) fn times(&self, phi: &[f64], grad: &[f64; 3], dim: usize) -> [f64; 3] {
        let mut out = [0.0; 3];
        match self {
            Coefficient::Constant { .. } | Coefficient::Scalar(_) => {
                let c = self.scalar_at(phi).expect("a scalar");
                for i in 0..dim {
                    out[i] = c * grad[i];
                }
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
            w *= 2.0 * PI * phi.iter().zip(xyz).map(|(b, x)| b * x[0]).sum::<f64>();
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
        let mut cgrad = coef.times(phi, &grad, dim);
        cgrad.iter_mut().for_each(|c| *c *= scale);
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
        out.volume += w;
        out.heat_integral += w * heat;
        out.potential_integral += w * interp(phi, pot);
    }
    Ok(())
}

/// `LUdecomp` of the small element mass matrix (partial pivoting), for
/// repeated `LUSolve`s against different right-hand sides.
pub struct DenseLu {
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
}

impl DenseLu {
    /// Factors the row-major `n x n` matrix `a`.
    pub fn new(mut a: Vec<f64>, n: usize) -> Result<Self, ScalarError> {
        let mut piv = vec![0usize; n];
        for c in 0..n {
            let p = (c..n)
                .max_by(|&x, &y| a[x * n + c].abs().total_cmp(&a[y * n + c].abs()))
                .expect("non-empty range");
            if a[p * n + c] == 0.0 {
                return Err(ScalarError::Invalid("LU-decomposition fails".into()));
            }
            piv[c] = p;
            if p != c {
                for j in 0..n {
                    a.swap(c * n + j, p * n + j);
                }
            }
            for i in c + 1..n {
                let f = a[i * n + c] / a[c * n + c];
                a[i * n + c] = f;
                for j in c + 1..n {
                    a[i * n + j] -= f * a[c * n + j];
                }
            }
        }
        Ok(Self { n, lu: a, piv })
    }

    /// Solves `A x = b` in place.
    pub fn solve(&self, x: &mut [f64]) {
        let n = self.n;
        // LAPACK order: all row interchanges first, then the unit lower factor
        // (whose rows carry the later interchanges).
        for (c, &p) in self.piv.iter().enumerate() {
            x.swap(c, p);
        }
        for c in 0..n {
            for i in c + 1..n {
                x[i] -= self.lu[i * n + c] * x[c];
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= self.lu[i * n + j] * x[j];
            }
            x[i] /= self.lu[i * n + i];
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
        let g = k.times(&phi, &dphi[0], 3);
        assert_eq!(g, [c * dphi[0][0], c * dphi[0][1], c * dphi[0][2]]);
    }
}
