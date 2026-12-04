//! Element kernels of the k-epsilon and V2-F turbulence solvers
//! (fem/src/modules/TurbulenceModels): `LocalMatrixVec` of KESolver.F90
//! (`KESolverLocalForms`) and of V2FSolver.F90 (`V2FSolverLocalForms`),
//! Cartesian coordinates, without SUPG.
//!
//! Both solve two interleaved fields per basis function: K and epsilon,
//! or V2 and F (odd local rows the first, even rows the second, as the
//! Fortran's `STIFF(1:2*ntot-1:2, ..)`). Each block is built with the forms
//! of `LinearForms.F90` (see `linear_forms`) in the order the Fortran calls
//! them, then the blocks are interleaved. The basis is evaluated at every
//! point first (`ElementInfoVec`) on the `nd + nb` functions of the
//! element, bubbles last; the driver condenses them (`CondensateP`).
//!
//! Solution fields are interpolated with the first `n` (nodal) functions,
//! as `MATMUL(BasisVec(1:ngp,1:n), Nodal(1:n))`. Material keywords are taken
//! as `ListGetElementRealVec` returns them: their nodal values exactly when
//! all agree (a constant keyword), interpolated otherwise; a missing one
//! gets the Fortran's default.

// Index loops spell out the Fortran loop order, which fixes the rounding.
#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};

use crate::bulk::reset;
use crate::error::HeatError;
use crate::linear_forms::{grad_u_dot_grad_u, grad_u_dot_u, u_dot_f, u_dot_v};

/// `ElementInfoVec` at the points of `GaussPointsAdapt`: `Basis(t,p)`,
/// `dBasisdx(t,p,k)` and `DetJVec = detJ * s`.
pub(crate) struct Points {
    pub ngp: usize,
    pub nf: usize,
    pub bas: Vec<f64>,
    pub dbas: Vec<f64>,
    pub w: Vec<f64>,
}

impl Points {
    pub(crate) fn eval(
        basis: &dyn ElementBasis,
        quad: &dyn Quadrature,
        etype: ElementType,
        xyz: &[[f64; 3]],
        nf: usize,
        dim: usize,
    ) -> Result<Self, HeatError> {
        let ips = quad.gauss_points(etype, None);
        let ngp = ips.len();
        if ngp == 0 {
            return Err(HeatError::NoQuadrature(etype.0));
        }
        let mut bas = vec![0.0; ngp * nf];
        let mut dbas = vec![0.0; 3 * ngp * nf];
        let mut w = vec![0.0; ngp];
        let mut be = BasisEval::default();
        for (t, qp) in ips.iter().enumerate() {
            basis.eval(etype, xyz, qp.uvw, &mut be).map_err(HeatError::Basis)?;
            if be.basis.len() < nf || be.dbasis_dx.len() < nf {
                return Err(HeatError::Basis(format!(
                    "{} basis functions evaluated, {nf} needed",
                    be.basis.len()
                )));
            }
            bas[t * nf..(t + 1) * nf].copy_from_slice(&be.basis[..nf]);
            for p in 0..nf {
                for k in 0..dim {
                    dbas[(k * ngp + t) * nf + p] = be.dbasis_dx[p][k];
                }
            }
            w[t] = be.det_j * qp.weight;
        }
        Ok(Self { ngp, nf, bas, dbas, w })
    }

    /// `MATMUL(BasisVec(1:ngp,1:n), v(1:n))`.
    pub(crate) fn field(&self, v: &[f64]) -> Vec<f64> {
        (0..self.ngp)
            .map(|t| {
                let mut s = 0.0;
                for (b, x) in self.bas[t * self.nf..t * self.nf + v.len()].iter().zip(v) {
                    s += b * x;
                }
                s
            })
            .collect()
    }

    /// `MATMUL(dBasisdxVec(1:ngp,1:n,k), v(1:n))`.
    fn grad(&self, v: &[f64], k: usize) -> Vec<f64> {
        (0..self.ngp)
            .map(|t| {
                let row = &self.dbas[(k * self.ngp + t) * self.nf..];
                let mut s = 0.0;
                for (b, x) in row[..v.len()].iter().zip(v) {
                    s += b * x;
                }
                s
            })
            .collect()
    }

    /// `ListGetElementRealVec` of a keyword with its nodal values `v`, or
    /// `default` for every point when it is missing.
    pub(crate) fn keyword(&self, v: Option<&[f64]>, default: f64) -> Vec<f64> {
        match v {
            None => vec![default; self.ngp],
            Some(v) if v.iter().all(|&x| x == v[0]) => vec![v[0]; self.ngp],
            Some(v) => self.field(v),
        }
    }

    /// `VeloVec(1:ngp,1:dim)` and `dVelodxVec(1:ngp,i,k)` of nodal velocities.
    #[allow(clippy::type_complexity)]
    fn velocity(&self, u: &[[f64; 3]], dim: usize) -> (Vec<[f64; 3]>, Vec<[[f64; 3]; 3]>) {
        let mut velo = vec![[0.0; 3]; self.ngp];
        let mut dvdx = vec![[[0.0; 3]; 3]; self.ngp];
        for i in 0..dim {
            let ui: Vec<f64> = u.iter().map(|x| x[i]).collect();
            for (t, v) in self.field(&ui).into_iter().enumerate() {
                velo[t][i] = v;
            }
            for k in 0..dim {
                for (t, g) in self.grad(&ui, k).into_iter().enumerate() {
                    dvdx[t][i][k] = g;
                }
            }
        }
        (velo, dvdx)
    }
}

/// `SecInvVec = 2 * sum_ij Strain(i,j)**2`, `Strain = (dV + dV^T) / 2`, in
/// the Fortran's loop order (Cartesian, no floor).
fn second_invariant(dvdx: &[[[f64; 3]; 3]], dim: usize) -> Vec<f64> {
    dvdx.iter()
        .map(|g| {
            let mut strain = [[0.0; 3]; 3];
            for i in 0..dim {
                for k in 0..dim {
                    strain[i][k] = 0.5 * (g[i][k] + g[k][i]);
                }
            }
            let mut s = 0.0;
            for i in 0..dim {
                for j in 0..dim {
                    s += strain[i][j] * strain[i][j];
                }
            }
            2.0 * s
        })
        .collect()
}

/// Interleaves the blocks of a two-field element: `a(i,j)` is the
/// `(first, second)` field coupling of rows and columns `i`, `j` of the
/// `ntot` functions.
fn interleave(ntot: usize, blocks: [(&[f64], usize, usize); 4], out: &mut [f64]) {
    let m = 2 * ntot;
    for (b, r0, c0) in blocks {
        if b.is_empty() {
            continue;
        }
        for i in 0..ntot {
            for j in 0..ntot {
                out[(2 * i + r0) * m + 2 * j + c0] = b[i * ntot + j];
            }
        }
    }
}

fn check(what: &'static str, expected: usize, got: usize) -> Result<(), HeatError> {
    if expected == got {
        Ok(())
    } else {
        Err(HeatError::NodalLength { what, expected, got })
    }
}

fn check_opt(what: &'static str, n: usize, v: Option<&[f64]>) -> Result<(), HeatError> {
    v.map_or(Ok(()), |v| check(what, n, v.len()))
}

/// What KESolver's `LocalMatrixVec` reads for one bulk element, at its `n`
/// nodes. A missing material keyword is `None`.
#[derive(Clone, Copy)]
pub struct KeBulkInput<'a> {
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `GetElementNOFDOFs` and `GetElementNOFBDOFs`: the basis has `nd + nb`
    /// functions, the bubbles last.
    pub nd: usize,
    pub nb: usize,
    /// `KE Model = v2-f` (else `standard`).
    pub v2f: bool,
    /// Also build the mass matrix.
    pub want_mass: bool,
    /// `Velocity 1..dim` of the flow solution.
    pub velocity: &'a [[f64; 3]],
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub pressure: &'a [f64],
    /// `V2` (read with `v2-f` only).
    pub v2: &'a [f64],
    pub density: Option<&'a [f64]>,
    pub viscosity: Option<&'a [f64]>,
    /// `KE SigmaK`, `KE SigmaE`, `KE Cmu`, `KE C1`, `KE C2`, `V2-F CT`.
    pub sigma_k: Option<&'a [f64]>,
    pub sigma_e: Option<&'a [f64]>,
    pub cmu: Option<&'a [f64]>,
    pub c1: Option<&'a [f64]>,
    pub c2: Option<&'a [f64]>,
    pub ct: Option<&'a [f64]>,
    /// `V2-F Cp` (default 0.05), `Specific Heat Ratio` and `Reference
    /// Pressure` (`GetCReal`, zero when missing).
    pub cp: f64,
    pub specific_heat_ratio: f64,
    pub reference_pressure: f64,
}

/// KESolver's `LocalMatrixVec` (KESolver.F90) before the time
/// discretization and the condensation: the `2 (nd + nb)` local system,
/// K on the odd rows, epsilon on the even ones, the K-row/epsilon-column
/// block the destruction term linearized in epsilon.
pub fn ke_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    inp: &KeBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    let dim = inp.dim;
    let ntot = inp.nd + inp.nb;
    check("velocity", n, inp.velocity.len())?;
    check("kinetic energy", n, inp.kinetic_energy.len())?;
    check("kinetic dissipation", n, inp.dissipation.len())?;
    check("pressure", n, inp.pressure.len())?;
    if inp.v2f {
        check("v2", n, inp.v2.len())?;
    }
    for (what, v) in [
        ("density", inp.density),
        ("viscosity", inp.viscosity),
        ("ke sigmak", inp.sigma_k),
        ("ke sigmae", inp.sigma_e),
        ("ke cmu", inp.cmu),
        ("ke c1", inp.c1),
        ("ke c2", inp.c2),
        ("v2-f ct", inp.ct),
    ] {
        check_opt(what, n, v)?;
    }
    if !(1..=3).contains(&dim) || ntot < n {
        return Err(HeatError::Invalid(format!("KESolver: dim {dim}, {ntot} functions on {n} nodes")));
    }
    let pts = Points::eval(basis, quad, etype, xyz, ntot, dim)?;
    let ngp = pts.ngp;
    let (bas, dbas, w) = (&pts.bas, &pts.dbas, &pts.w);
    let v2f = inp.v2f;

    let rho = pts.keyword(inp.density, 0.0);
    let mu = pts.keyword(inp.viscosity, 0.0);
    let sigma_k = pts.keyword(inp.sigma_k, 1.0);
    let sigma_o = pts.keyword(inp.sigma_e, 1.3);
    let cmu = pts.keyword(inp.cmu, if v2f { 0.22 } else { 0.09 });
    let mut c1 = pts.keyword(inp.c1, if v2f { 1.4 } else { 1.44 });
    let c2 = pts.keyword(inp.c2, if v2f { 1.9 } else { 1.92 });

    let (velo, dvdx) = pts.velocity(inp.velocity, dim);
    let kv = pts.field(inp.kinetic_energy);
    let ov = pts.field(inp.dissipation);
    let pv = pts.field(inp.pressure);
    let secinv = second_invariant(&dvdx, dim);

    let mut tscale = vec![0.0; ngp];
    let mut tmu = vec![0.0; ngp];
    if v2f {
        let v2 = pts.field(inp.v2);
        let ct = pts.keyword(inp.ct, 6.0);
        for t in 0..ngp {
            // C1 is overridden for v2-f: 1.4*(1+Cp*SQRT(K/V2)).
            c1[t] = 1.4 * (1.0 + inp.cp * (kv[t] / v2[t]).sqrt());
            tscale[t] = (kv[t] / ov[t]).max(ct[t] * (mu[t] / rho[t] / ov[t]).sqrt());
            tmu[t] = rho[t] * cmu[t] * v2[t] * tscale[t];
        }
    } else {
        for t in 0..ngp {
            tmu[t] = rho[t] * cmu[t] * (kv[t] * kv[t]) / ov[t];
        }
    }

    let mut prod = vec![0.0; ngp];
    let mut effmu1 = vec![0.0; ngp];
    let mut effmu2 = vec![0.0; ngp];
    let mut react_o = vec![0.0; ngp];
    let mut load_o = vec![0.0; ngp];
    let mut load_k = vec![0.0; ngp];
    for t in 0..ngp {
        prod[t] = tmu[t] * secinv[t] / rho[t];
        effmu1[t] = mu[t] + tmu[t] / sigma_k[t];
        effmu2[t] = mu[t] + tmu[t] / sigma_o[t];
        let sound = (pv[t] + inp.reference_pressure) * inp.specific_heat_ratio / rho[t];
        let mach = if sound > 0.0 { kv[t] / sound } else { 0.0 };
        if v2f {
            react_o[t] = rho[t] * c2[t] / tscale[t];
            load_o[t] = rho[t] * c1[t] * prod[t] / tscale[t];
        } else {
            react_o[t] = rho[t] * c2[t] * ov[t] / kv[t];
            load_o[t] = rho[t] * c1[t] * prod[t] * ov[t] / kv[t];
        }
        load_k[t] = rho[t] * (prod[t] - 2.0 * ov[t] * mach);
    }

    let nn = ntot * ntot;
    let (mut mass_k, mut stiff_k, mut force_k) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);
    let (mut mass_o, mut stiff_o, mut force_o) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);
    let mut stiff_ko = vec![0.0; nn];

    u_dot_v(ngp, ntot, bas, bas, w, &mut mass_k, Some(&rho));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_k, &effmu1);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_k, &rho, &velo);
    u_dot_f(ngp, ntot, bas, w, &load_k, &mut force_k);

    u_dot_v(ngp, ntot, bas, bas, w, &mut mass_o, Some(&rho));
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_o, Some(&react_o));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_o, &effmu2);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_o, &rho, &velo);
    u_dot_f(ngp, ntot, bas, w, &load_o, &mut force_o);

    // The K-row/epsilon-column block: C0(1) = Rho.
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_ko, Some(&rho));

    reset(out, 2 * ntot, inp.want_mass);
    interleave(ntot, [(&stiff_k, 0, 0), (&stiff_o, 1, 1), (&stiff_ko, 0, 1), (&[], 1, 0)], &mut out.stiff);
    if let Some(m) = out.mass.as_mut() {
        interleave(ntot, [(&mass_k, 0, 0), (&mass_o, 1, 1), (&[], 0, 1), (&[], 1, 0)], m);
    }
    for i in 0..ntot {
        out.force[2 * i] = force_k[i];
        out.force[2 * i + 1] = force_o[i];
    }
    Ok(())
}

/// What V2FSolver's `LocalMatrixVec` reads for one bulk element, at its `n`
/// nodes. A missing material keyword is `None`.
#[derive(Clone, Copy)]
pub struct V2fBulkInput<'a> {
    pub dim: usize,
    pub nd: usize,
    pub nb: usize,
    pub want_mass: bool,
    pub velocity: &'a [[f64; 3]],
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub v2: &'a [f64],
    pub density: Option<&'a [f64]>,
    pub viscosity: Option<&'a [f64]>,
    /// `V2-F Sigma`, `KE Cmu`, `V2-F C1`, `V2-F C2`, `V2-F CT`, `V2-F CL`,
    /// `V2-F Cnu`.
    pub sigma: Option<&'a [f64]>,
    pub cmu: Option<&'a [f64]>,
    pub c1: Option<&'a [f64]>,
    pub c2: Option<&'a [f64]>,
    pub ct: Option<&'a [f64]>,
    pub cl: Option<&'a [f64]>,
    pub cnu: Option<&'a [f64]>,
}

/// V2FSolver's `LocalMatrixVec` (V2FSolver.F90) before the time
/// discretization and the condensation: the `2 (nd + nb)` local system, V2
/// on the odd rows, F on the even ones, coupled both ways.
pub fn v2f_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    inp: &V2fBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    let dim = inp.dim;
    let ntot = inp.nd + inp.nb;
    check("velocity", n, inp.velocity.len())?;
    check("kinetic energy", n, inp.kinetic_energy.len())?;
    check("kinetic dissipation", n, inp.dissipation.len())?;
    check("v2", n, inp.v2.len())?;
    for (what, v) in [
        ("density", inp.density),
        ("viscosity", inp.viscosity),
        ("v2-f sigma", inp.sigma),
        ("ke cmu", inp.cmu),
        ("v2-f c1", inp.c1),
        ("v2-f c2", inp.c2),
        ("v2-f ct", inp.ct),
        ("v2-f cl", inp.cl),
        ("v2-f cnu", inp.cnu),
    ] {
        check_opt(what, n, v)?;
    }
    if !(1..=3).contains(&dim) || ntot < n {
        return Err(HeatError::Invalid(format!("V2FSolver: dim {dim}, {ntot} functions on {n} nodes")));
    }
    let pts = Points::eval(basis, quad, etype, xyz, ntot, dim)?;
    let ngp = pts.ngp;
    let (bas, dbas, w) = (&pts.bas, &pts.dbas, &pts.w);

    let rho = pts.keyword(inp.density, 0.0);
    let mu = pts.keyword(inp.viscosity, 0.0);
    let sigma = pts.keyword(inp.sigma, 1.0);
    let cmu = pts.keyword(inp.cmu, 0.22);
    let c1 = pts.keyword(inp.c1, 1.4);
    let c2 = pts.keyword(inp.c2, 0.3);
    let ct = pts.keyword(inp.ct, 6.0);
    let cl = pts.keyword(inp.cl, 0.23);
    let cnu = pts.keyword(inp.cnu, 70.0);

    let (velo, dvdx) = pts.velocity(inp.velocity, dim);
    let kv: Vec<f64> = pts.field(inp.kinetic_energy).into_iter().map(|x| x.max(1.0e-10)).collect();
    let ov: Vec<f64> = pts.field(inp.dissipation).into_iter().map(|x| x.max(1.0e-10)).collect();
    let v2 = pts.field(inp.v2);
    let secinv = second_invariant(&dvdx, dim);

    let mut effvisc = vec![0.0; ngp];
    let mut length2 = vec![0.0; ngp];
    let mut react_v2 = vec![0.0; ngp];
    let mut cross_v2f = vec![0.0; ngp];
    let mut cross_fv2 = vec![0.0; ngp];
    let mut load_f = vec![0.0; ngp];
    for t in 0..ngp {
        let nu = mu[t] / rho[t];
        let tscale = (kv[t] / ov[t]).max(ct[t] * (nu / ov[t]).sqrt());
        let k3 = kv[t] * kv[t] * kv[t];
        let nu3 = nu * nu * nu;
        length2[t] = (cl[t] * cl[t]) * (k3 / (ov[t] * ov[t])).max((cnu[t] * cnu[t]) * (nu3 / ov[t]).sqrt());
        let tmu = rho[t] * cmu[t] * v2[t] * tscale;
        effvisc[t] = mu[t] + tmu / sigma[t];
        let prod = tmu * secinv[t] / rho[t];
        react_v2[t] = 6.0 * rho[t] / tscale;
        cross_v2f[t] = -rho[t] * kv[t];
        cross_fv2[t] = (c1[t] - 6.0) / kv[t] / tscale;
        load_f[t] = ((c1[t] - 1.0) * (2.0 / 3.0) + c2[t] * prod / ov[t]) / tscale;
    }

    let nn = ntot * ntot;
    let (mut mass_v2, mut stiff_v2) = (vec![0.0; nn], vec![0.0; nn]);
    let (mut stiff_v2f, mut stiff_fv2, mut stiff_ff) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]);
    let mut force_f = vec![0.0; ntot];

    u_dot_v(ngp, ntot, bas, bas, w, &mut mass_v2, Some(&rho));
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_v2, Some(&react_v2));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_v2, &effvisc);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_v2, &rho, &velo);

    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_v2f, Some(&cross_v2f));
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_fv2, Some(&cross_fv2));

    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_ff, None);
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_ff, &length2);
    u_dot_f(ngp, ntot, bas, w, &load_f, &mut force_f);

    reset(out, 2 * ntot, inp.want_mass);
    interleave(
        ntot,
        [(&stiff_v2, 0, 0), (&stiff_ff, 1, 1), (&stiff_v2f, 0, 1), (&stiff_fv2, 1, 0)],
        &mut out.stiff,
    );
    if let Some(m) = out.mass.as_mut() {
        interleave(ntot, [(&mass_v2, 0, 0), (&[], 1, 1), (&[], 0, 1), (&[], 1, 0)], m);
    }
    for i in 0..ntot {
        out.force[2 * i + 1] = force_f[i];
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::info_vec::ElementInfoVec;

    fn square() -> Vec<[f64; 3]> {
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
    }

    fn ke_input<'a>(
        velocity: &'a [[f64; 3]],
        k: &'a [f64],
        e: &'a [f64],
        zero: &'a [f64],
        one: &'a [f64],
    ) -> KeBulkInput<'a> {
        KeBulkInput {
            dim: 2,
            nd: 4,
            nb: 0,
            v2f: false,
            want_mass: false,
            velocity,
            kinetic_energy: k,
            dissipation: e,
            pressure: zero,
            v2: zero,
            density: Some(one),
            viscosity: Some(one),
            sigma_k: None,
            sigma_e: None,
            cmu: None,
            c1: None,
            c2: None,
            ct: None,
            cp: 0.05,
            specific_heat_ratio: 0.0,
            reference_pressure: 0.0,
        }
    }

    /// At rest with constant K and epsilon the standard model is a
    /// diffusion-reaction system: the epsilon block is symmetric, the
    /// epsilon-row/K-column block is zero, the K-row/epsilon-column block is
    /// the mass matrix, and the loads vanish (no production).
    #[test]
    fn ke_blocks_at_rest() {
        let xyz = square();
        let v = vec![[0.0; 3]; 4];
        let (k, e, zero, one) = (vec![2.0; 4], vec![3.0; 4], vec![0.0; 4], vec![1.0; 4]);
        let inp = ke_input(&v, &k, &e, &zero, &one);
        let mut out = LocalSystem::zeros(0);
        let basis = ElementInfoVec { cdim: 2 };
        ke_bulk_local_vec(&basis, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out).unwrap();
        assert_eq!(out.n, 8);
        let a = |i: usize, j: usize| out.stiff[i * 8 + j];
        for p in 0..4 {
            assert_eq!(out.force[2 * p], 0.0);
            assert_eq!(out.force[2 * p + 1], 0.0);
            for q in 0..4 {
                assert_eq!(a(2 * p + 1, 2 * q), 0.0);
                assert!((a(2 * p + 1, 2 * q + 1) - a(2 * q + 1, 2 * p + 1)).abs() < 1e-14);
            }
        }
        // Row sums of the K-row/epsilon-column block: the integral of the
        // basis function, a quarter of the unit square.
        for p in 0..4 {
            let s: f64 = (0..4).map(|q| a(2 * p, 2 * q + 1)).sum();
            assert!((s - 0.25).abs() < 1e-14, "{s}");
        }
        // Epsilon reaction: rho C2 eps/K = 1.92 * 3 / 2 on the mass matrix,
        // plus diffusion that sums to zero across a row.
        for p in 0..4 {
            let s: f64 = (0..4).map(|q| a(2 * p + 1, 2 * q + 1)).sum();
            assert!((s - 0.25 * 1.92 * 1.5).abs() < 1e-13, "{s}");
        }
    }

    /// The epsilon load is C1 eps/K times the K load (without compressibility).
    #[test]
    fn ke_production_loads() {
        let xyz = square();
        let v: Vec<[f64; 3]> = xyz.iter().map(|x| [x[1], 0.0, 0.0]).collect();
        let (k, e, zero, one) = (vec![2.0; 4], vec![3.0; 4], vec![0.0; 4], vec![1.0; 4]);
        let inp = ke_input(&v, &k, &e, &zero, &one);
        let mut out = LocalSystem::zeros(0);
        let basis = ElementInfoVec { cdim: 2 };
        ke_bulk_local_vec(&basis, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out).unwrap();
        for p in 0..4 {
            let (fk, fe) = (out.force[2 * p], out.force[2 * p + 1]);
            assert!(fk > 0.0);
            assert!((fe - fk * 1.44 * 1.5).abs() < 1e-13 * fk, "{fe} {fk}");
        }
    }

    /// V2-F: the F block is mass plus L^2 diffusion, the cross blocks are
    /// mass-type with the coefficients -rho K and (C1-6)/K/T.
    #[test]
    fn v2f_cross_blocks() {
        let xyz = square();
        let v = vec![[0.0; 3]; 4];
        let (k, e, v2, one) = (vec![2.0; 4], vec![4.0; 4], vec![0.5; 4], vec![1.0; 4]);
        let inp = V2fBulkInput {
            dim: 2,
            nd: 4,
            nb: 0,
            want_mass: true,
            velocity: &v,
            kinetic_energy: &k,
            dissipation: &e,
            v2: &v2,
            density: Some(&one),
            viscosity: Some(&one),
            sigma: None,
            cmu: None,
            c1: None,
            c2: None,
            ct: None,
            cl: None,
            cnu: None,
        };
        let mut out = LocalSystem::zeros(0);
        let basis = ElementInfoVec { cdim: 2 };
        v2f_bulk_local_vec(&basis, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out).unwrap();
        let a = |i: usize, j: usize| out.stiff[i * 8 + j];
        // T = max(K/eps, CT sqrt(nu/eps)) = max(0.5, 3) = 3.
        let t = 3.0;
        for p in 0..4 {
            let s: f64 = (0..4).map(|q| a(2 * p, 2 * q + 1)).sum();
            assert!((s - 0.25 * (-2.0)).abs() < 1e-14, "{s}");
            let s: f64 = (0..4).map(|q| a(2 * p + 1, 2 * q)).sum();
            assert!((s - 0.25 * (1.4 - 6.0) / 2.0 / t).abs() < 1e-14, "{s}");
            // The L^2 diffusion (L^2 about 130 here) sums to zero up to rounding.
            let s: f64 = (0..4).map(|q| a(2 * p + 1, 2 * q + 1)).sum();
            assert!((s - 0.25).abs() < 1e-12, "{s}");
            // F has no time derivative.
            let m = out.mass.as_ref().unwrap();
            for q in 0..8 {
                assert_eq!(m[(2 * p + 1) * 8 + q], 0.0);
            }
            assert_eq!(out.force[2 * p], 0.0);
        }
    }

    /// Coordinates, velocity, K, epsilon and V2 at the nodes.
    type Quad = (Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<f64>, Vec<f64>, Vec<f64>);

    /// A distorted quadrilateral with nodal fields that vary.
    fn distorted() -> Quad {
        let xyz = vec![[0.0, 0.0, 0.0], [1.3, 0.1, 0.0], [1.1, 0.9, 0.0], [-0.1, 1.2, 0.0]];
        let v = vec![[0.3, -0.2, 0.0], [1.1, 0.4, 0.0], [0.7, 0.9, 0.0], [-0.4, 0.2, 0.0]];
        (xyz, v, vec![2.0, 1.5, 3.1, 0.7], vec![3.0, 4.5, 1.2, 2.2], vec![0.4, 0.9, 0.3, 0.6])
    }

    /// The legacy `ElementKernel` (KESolver.F90, LocalMatrixScalar),
    /// Cartesian, no buoyancy, no RNG, one point at a time.
    fn ke_legacy(xyz: &[[f64; 3]], v: &[[f64; 3]], k: &[f64], e: &[f64], v2: &[f64], v2f: bool) -> Vec<f64> {
        let n = 4;
        let basis = elmer_fe::LagrangeBasis::new(2);
        let mut be = BasisEval::default();
        let mut stiff = vec![0.0; 64];
        let (rho, mu, cp) = (1.2, 0.01, 0.05);
        let (cmu, c1d, c2, ct) = if v2f { (0.22, 1.4, 1.9, 6.0) } else { (0.09, 1.44, 1.92, 6.0) };
        for qp in elmer_fe::ElmerQuadrature.gauss_points(ElementType(404), None) {
            basis.eval(ElementType(404), xyz, qp.uvw, &mut be).unwrap();
            let s = be.det_j * qp.weight;
            let (b, db) = (&be.basis, &be.dbasis_dx);
            let at = |f: &dyn Fn(usize) -> f64| (0..n).map(|j| f(j) * b[j]).sum::<f64>();
            let velo = [at(&|j| v[j][0]), at(&|j| v[j][1])];
            let kk = at(&|j| k[j]);
            let ee = at(&|j| e[j]);
            let (tmu, c0_2) = if v2f {
                let lv2 = at(&|j| v2[j]);
                let ts = (kk / ee).max(ct * (mu / rho / ee).sqrt());
                (rho * cmu * lv2 * ts, rho * c2 / ts)
            } else {
                (rho * cmu * kk * kk / ee, rho * c2 * ee / kk)
            };
            let _ = c1d;
            let _ = cp;
            let effmu = [mu + tmu, mu + tmu / 1.3];
            for p in 0..n {
                for q in 0..n {
                    let mut a = [[0.0; 2]; 2];
                    a[0][1] = rho * b[q] * b[p];
                    a[1][1] = c0_2 * b[q] * b[p];
                    for i in 0..2 {
                        a[0][0] += effmu[0] * db[q][i] * db[p][i];
                        a[1][1] += effmu[1] * db[q][i] * db[p][i];
                    }
                    for i in 0..2 {
                        a[0][0] += rho * velo[i] * db[q][i] * b[p];
                        a[1][1] += rho * velo[i] * db[q][i] * b[p];
                    }
                    for i in 0..2 {
                        for j in 0..2 {
                            stiff[(2 * p + i) * 8 + 2 * q + j] += s * a[i][j];
                        }
                    }
                }
            }
        }
        stiff
    }

    /// LocalMatrixVec and the legacy kernel agree to rounding, standard and
    /// v2-f.
    #[test]
    fn ke_vec_matches_legacy_kernel() {
        let (xyz, v, k, e, v2) = distorted();
        let (zero, rho, mu) = (vec![0.0; 4], vec![1.2; 4], vec![0.01; 4]);
        for v2f in [false, true] {
            let inp = KeBulkInput {
                v2f,
                density: Some(&rho),
                viscosity: Some(&mu),
                v2: &v2,
                ..ke_input(&v, &k, &e, &zero, &zero)
            };
            let mut out = LocalSystem::zeros(0);
            ke_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
                .unwrap();
            let want = ke_legacy(&xyz, &v, &k, &e, &v2, v2f);
            for (i, (a, b)) in out.stiff.iter().zip(&want).enumerate() {
                assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()), "v2f {v2f} entry {i}: {a} vs {b}");
            }
        }
    }

    /// V2FSolver's LocalMatrixVec against its legacy kernel.
    #[test]
    fn v2f_vec_matches_legacy_kernel() {
        let (xyz, v, k, e, v2) = distorted();
        let (rho, mu) = (vec![1.2; 4], vec![0.01; 4]);
        let inp = V2fBulkInput {
            dim: 2,
            nd: 4,
            nb: 0,
            want_mass: false,
            velocity: &v,
            kinetic_energy: &k,
            dissipation: &e,
            v2: &v2,
            density: Some(&rho),
            viscosity: Some(&mu),
            sigma: None,
            cmu: None,
            c1: None,
            c2: None,
            ct: None,
            cl: None,
            cnu: None,
        };
        let mut out = LocalSystem::zeros(0);
        v2f_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
            .unwrap();
        let basis = elmer_fe::LagrangeBasis::new(2);
        let mut be = BasisEval::default();
        let (mut stiff, mut force) = (vec![0.0; 64], vec![0.0; 8]);
        let (r, m) = (1.2, 0.01);
        for qp in elmer_fe::ElmerQuadrature.gauss_points(ElementType(404), None) {
            basis.eval(ElementType(404), &xyz, qp.uvw, &mut be).unwrap();
            let s = be.det_j * qp.weight;
            let (b, db) = (&be.basis, &be.dbasis_dx);
            let at = |f: &dyn Fn(usize) -> f64| (0..4).map(|j| f(j) * b[j]).sum::<f64>();
            let velo = [at(&|j| v[j][0]), at(&|j| v[j][1])];
            let g = |c: usize, i: usize| (0..4).map(|j| v[j][c] * db[j][i]).sum::<f64>();
            let mut sec = 0.0;
            for i in 0..2 {
                for j in 0..2 {
                    let st = 0.5 * (g(i, j) + g(j, i));
                    sec += st * st;
                }
            }
            sec *= 2.0;
            let kk = at(&|j| k[j]).max(1e-10);
            let ee = at(&|j| e[j]).max(1e-10);
            let lv2 = at(&|j| v2[j]);
            let ts = (kk / ee).max(6.0 * ((m / r) / ee).sqrt());
            let l2 = 0.23f64.powi(2) * (kk.powi(3) / ee.powi(2)).max(70.0f64.powi(2) * ((m / r).powi(3) / ee).sqrt());
            let tmu = r * 0.22 * lv2 * ts;
            let eff = m + tmu;
            let prod = tmu * sec / r;
            for p in 0..4 {
                for q in 0..4 {
                    let mut a = [[0.0; 2]; 2];
                    a[0][0] = 6.0 * r / ts * b[q] * b[p];
                    a[0][1] = -r * kk * b[q] * b[p];
                    a[1][0] = (1.4 - 6.0) / kk / ts * b[q] * b[p];
                    a[1][1] = b[q] * b[p];
                    for i in 0..2 {
                        a[0][0] += eff * db[q][i] * db[p][i];
                        a[1][1] += l2 * db[q][i] * db[p][i];
                    }
                    for i in 0..2 {
                        a[0][0] += r * velo[i] * db[q][i] * b[p];
                    }
                    for i in 0..2 {
                        for j in 0..2 {
                            stiff[(2 * p + i) * 8 + 2 * q + j] += s * a[i][j];
                        }
                    }
                }
                force[2 * p + 1] += s * ((1.4 - 1.0) * 2.0 / 3.0 + 0.3 * prod / ee) / ts * b[p];
            }
        }
        for (a, b) in out.stiff.iter().zip(&stiff).chain(out.force.iter().zip(&force)) {
            assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()), "{a} vs {b}");
        }
    }

}
