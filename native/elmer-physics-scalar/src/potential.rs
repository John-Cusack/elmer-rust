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
    Scalar(Vec<f64>),
    Diagonal(Vec<[f64; 3]>),
    Full(Vec<[[f64; 3]; 3]>),
}

/// `ListGetElementReal` of a scalar keyword: a constant as given, else
/// interpolated from the nodal values.
fn scalar_at_ip(phi: &[f64], c: &[f64]) -> f64 {
    match c {
        [c0, rest @ ..] if rest.iter().all(|x| x == c0) => *c0,
        _ => interp(phi, c),
    }
}

impl Coefficient {
    pub fn len(&self) -> usize {
        match self {
            Coefficient::Scalar(v) => v.len(),
            Coefficient::Diagonal(v) => v.len(),
            Coefficient::Full(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// `C grad`, restricted to the first `dim` components, at the point with
    /// basis values `phi`.
    pub(crate) fn times(&self, phi: &[f64], grad: &[f64; 3], dim: usize) -> [f64; 3] {
        let mut out = [0.0; 3];
        match self {
            Coefficient::Scalar(c) => {
                let c = scalar_at_ip(phi, c);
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

    /// The stiffness integrand `w grad phi_p . C grad phi_q`: the first
    /// `dim` components for a tensor, all three for a scalar, whose weight
    /// multiplies first (`Weight * CondAtIp * MATMUL(...)`).
    pub(crate) fn stiffness(
        &self,
        w: f64,
        phi: &[f64],
        dphi: &[[f64; 3]],
        p: usize,
        q: usize,
        dim: usize,
    ) -> f64 {
        match self {
            Coefficient::Scalar(c) => {
                let s: f64 = (0..3).map(|i| dphi[p][i] * dphi[q][i]).sum();
                w * scalar_at_ip(phi, c) * s
            }
            Coefficient::Diagonal(c) => w * (0..dim)
                .map(|i| {
                    phi.iter().zip(c).map(|(b, c)| b * c[i]).sum::<f64>() * dphi[p][i] * dphi[q][i]
                })
                .sum::<f64>(),
            Coefficient::Full(c) => {
                let mut a = 0.0;
                for i in 0..dim {
                    for j in 0..dim {
                        a += phi.iter().zip(c).map(|(b, c)| b * c[i][j]).sum::<f64>()
                            * dphi[p][i]
                            * dphi[q][j];
                    }
                }
                w * a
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

/// `LUDecomp` (LinearAlgebra.F90:191-256) of the small element mass matrix,
/// columns pivoted and the diagonal stored inverted, for repeated `LUSolve`s
/// (:132-180) against different right-hand sides.
pub struct DenseLu {
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
}

impl DenseLu {
    /// Factors the row-major `n x n` matrix `a`.
    pub fn new(mut a: Vec<f64>, n: usize) -> Result<Self, ScalarError> {
        let fails = || ScalarError::Invalid("LU-decomposition fails".into());
        let mut piv = vec![0usize; n];
        for i in 0..n {
            let mut j = i;
            for k in i + 1..n {
                if a[i * n + k].abs() > a[i * n + j].abs() {
                    j = k;
                }
            }
            if a[i * n + j] == 0.0 {
                return Err(fails());
            }
            piv[i] = j;
            if j != i {
                for k in 0..=i {
                    a.swap(k * n + j, k * n + i);
                }
            }
            for k in i + 1..n {
                a[i * n + k] /= a[i * n + i];
            }
            for k in i + 1..n {
                if j != i {
                    a.swap(k * n + i, k * n + j);
                }
                for l in i + 1..n {
                    a[k * n + l] -= a[k * n + i] * a[i * n + l];
                }
            }
        }
        for i in 0..n {
            if a[i * n + i] == 0.0 {
                return Err(fails());
            }
            a[i * n + i] = 1.0 / a[i * n + i];
        }
        Ok(Self { n, lu: a, piv })
    }

    /// Solves `A x = b` in place.
    pub fn solve(&self, x: &mut [f64]) {
        let (n, a) = (self.n, &self.lu);
        for i in 0..n {
            let mut s = x[i];
            for j in 0..i {
                s -= a[i * n + j] * x[j];
            }
            x[i] = a[i * n + i] * s;
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for j in i + 1..n {
                s -= a[i * n + j] * x[j];
            }
            x[i] = s;
        }
        for i in (0..n).rev() {
            x.swap(i, self.piv[i]);
        }
    }
}
