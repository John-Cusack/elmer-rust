//! Element kernels of the k-epsilon, V2-F, Spalart-Allmaras and SST
//! k-omega turbulence solvers (fem/src/modules/TurbulenceModels):
//! `LocalMatrixVec` of KESolver.F90 (`KESolverLocalForms`) and of
//! V2FSolver.F90 (`V2FSolverLocalForms`), Cartesian coordinates, without
//! SUPG; of Spalart-Allmaras.F90 (`SpalartAllmarasLocalForms`), one field,
//! Cartesian, with its optional SUPG block; and of SSTKomega.F90
//! (`SSTKOmegaLocalForms`) and of Komega.F90 (`KOmegaLocalForms`),
//! Cartesian, with their optional SUPG blocks.
//!
//! The others solve two interleaved fields per basis function: K and epsilon,
//! V2 and F, or K and omega (odd local rows the first, even rows the second, as the
//! Fortran's `STIFF(1:2*ntot-1:2, ..)`). Each block is built with the forms
//! of `LinearForms.F90` (see `linear_forms`) in the order the Fortran calls
//! them, then the blocks are interleaved. The basis is evaluated at every
//! point first (`ElementInfoVec`) on the `nd + nb` functions of the
//! element, bubbles last; the driver condenses them (`CondensateP`).
//!
//! Spalart-Allmaras's `fw` takes its `**(1/6)` as the release (-O3) build
//! does in that vectorized point loop: pairs of points through libmvec's
//! `pow` ([`elmer_fe::libmvec`]), an odd last point through scalar `pow`;
//! SSTKomega's blending functions F1 and F2 take their `TANH` the same way.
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
use elmer_fe::libmvec::{pow_vec_loop, tanh_vec_loop};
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

/// What Spalart-Allmaras.F90's `LocalMatrixVec` reads for one bulk element,
/// at its `n` nodes. A missing material keyword is `None`.
#[derive(Clone, Copy)]
pub struct SaBulkInput<'a> {
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `GetElementNOFDOFs` and `GetElementNOFBDOFs`: the basis has `nd + nb`
    /// functions, the bubbles last.
    pub nd: usize,
    pub nb: usize,
    /// A transient run: also build the mass matrix (and SUPG's
    /// streamline-weighted mass).
    pub want_mass: bool,
    /// `Velocity 1..dim` of the flow solution.
    pub velocity: &'a [[f64; 3]],
    /// The solver variable (`Turbulent Viscosity`) and `Wall Distance`.
    pub turbulent_viscosity: &'a [f64],
    pub wall_distance: &'a [f64],
    pub density: Option<&'a [f64]>,
    pub viscosity: Option<&'a [f64]>,
    /// SUPG (`GetStabilizeFlag`): `Element % hK` and `Element %
    /// StabilizationMK`.
    pub supg: Option<(f64, f64)>,
}

/// `x**3` of a variable: gfortran's `x*(x*x)`.
fn cube(x: f64) -> f64 {
    x * (x * x)
}

/// Spalart-Allmaras.F90's `LocalMatrixVec` (`SpalartAllmarasLocalForms`)
/// before the time discretization and the condensation: the `nd + nb`
/// local system of the turbulent viscosity, Cartesian coordinates, with
/// the optional SUPG block. The rotation and curvature correction is left
/// out as there (`r = 1`).
pub fn sa_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    inp: &SaBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    let dim = inp.dim;
    let ntot = inp.nd + inp.nb;
    check("velocity", n, inp.velocity.len())?;
    check("turbulent viscosity", n, inp.turbulent_viscosity.len())?;
    check("wall distance", n, inp.wall_distance.len())?;
    check_opt("density", n, inp.density)?;
    check_opt("viscosity", n, inp.viscosity)?;
    if !(1..=3).contains(&dim) || ntot < n {
        return Err(HeatError::Invalid(format!("SpalartAllmaras: dim {dim}, {ntot} functions on {n} nodes")));
    }
    let pts = Points::eval(basis, quad, etype, xyz, ntot, dim)?;
    let ngp = pts.ngp;
    let (bas, dbas, w) = (&pts.bas, &pts.dbas, &pts.w);

    let rho = pts.keyword(inp.density, 0.0);
    let mu = pts.keyword(inp.viscosity, 0.0);

    let (velo, dvdx) = pts.velocity(inp.velocity, dim);
    let tmu = pts.field(inp.turbulent_viscosity);
    let mut grad_tmu = vec![[0.0; 3]; ngp];
    for k in 0..dim {
        for (t, g) in pts.grad(inp.turbulent_viscosity, k).into_iter().enumerate() {
            grad_tmu[t][k] = g;
        }
    }
    let dist: Vec<f64> = pts.field(inp.wall_distance).into_iter().map(|d| d.max(1.0e-10)).collect();

    // The strain-rate and vorticity measures SQRT(2*SUM(T(i,k)**2)), i
    // outer, k inner.
    let mut strain_m = vec![0.0; ngp];
    let mut vort_m = vec![0.0; ngp];
    for t in 0..ngp {
        let g = &dvdx[t];
        let (mut s, mut v) = (0.0, 0.0);
        for i in 0..dim {
            for k in 0..dim {
                let st = 0.5 * (g[i][k] + g[k][i]);
                let vo = 0.5 * (g[i][k] - g[k][i]);
                s += st * st;
                v += vo * vo;
            }
        }
        strain_m[t] = (2.0 * s).sqrt();
        vort_m[t] = (2.0 * v).sqrt();
    }

    let cb1 = 0.1355;
    let cb2 = 0.6220;
    let cv1: f64 = 7.1;
    let sigma = 2.0 / 3.0;
    // 0.41_dp**2, folded: the one correctly rounded product.
    let kappa2 = 0.41 * 0.41;
    let cw1 = cb1 / kappa2 + (1.0 + cb2) / sigma;
    let cw2 = 0.3;
    let cw3: f64 = 2.0;
    let cw3_6 = cube(cw3) * cube(cw3);
    let cv1_3 = cube(cv1);

    let mut st = vec![0.0; ngp];
    let mut g = vec![0.0; ngp];
    let mut base = vec![0.0; ngp];
    for t in 0..ngp {
        let xi = tmu[t] / (mu[t] / rho[t]);
        let fw1 = cube(xi) / (cube(xi) + cv1_3);
        let fw2 = 1.0 - xi / (1.0 + xi * fw1);
        let d2 = dist[t] * dist[t];
        st[t] = vort_m[t] + 2.0 * 0.0f64.min(strain_m[t] - vort_m[t]);
        st[t] += tmu[t] / d2 / kappa2 * fw2;
        let r = tmu[t] / st[t].max(1.0e-10) / kappa2 / d2;
        let r6 = cube(r) * cube(r);
        g[t] = r + cw2 * (r6 - r);
        let g6 = cube(g[t]) * cube(g[t]);
        base[t] = (1.0 + cw3_6) / (g6 + cw3_6);
    }
    // `( ... )**(1._dp/6._dp)` over the points: the release build
    // vectorizes this loop, so pairs of points take libmvec's `pow`.
    let root = pow_vec_loop(&base, &vec![1.0 / 6.0; ngp]);

    let mut react = vec![0.0; ngp];
    let mut load = vec![0.0; ngp];
    let mut effmu = vec![0.0; ngp];
    let mut eff_velo = vec![[0.0; 3]; ngp];
    for t in 0..ngp {
        let (st, d2) = (st[t], dist[t] * dist[t]);
        let fw = g[t] * root[t];
        effmu[t] = (mu[t] + rho[t] * tmu[t]) / sigma;
        react[t] = rho[t] * (-(cb1 * st / 4.0) + cw1 * fw * tmu[t] / d2);
        load[t] = 3.0 * rho[t] * cb1 * st * tmu[t] / 4.0;
        for i in 0..dim {
            eff_velo[t][i] = velo[t][i] - (cb2 / sigma) * grad_tmu[t][i];
        }
    }

    reset(out, ntot, inp.want_mass);
    if let Some(m) = out.mass.as_mut() {
        u_dot_v(ngp, ntot, bas, bas, w, m, Some(&rho));
    }
    u_dot_v(ngp, ntot, bas, bas, w, &mut out.stiff, Some(&react));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut out.stiff, &effmu);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut out.stiff, &rho, &eff_velo);
    u_dot_f(ngp, ntot, bas, w, &load, &mut out.force);

    // SUPG: the streamline-weighted test function rho EffVelo.grad(Basis)
    // and Franca's tau; the reaction stays out of the residual.
    if let Some((h_k, m_k)) = inp.supg {
        let mut stream = vec![0.0; ngp * ntot];
        for i in 0..dim {
            for p in 0..ntot {
                for t in 0..ngp {
                    stream[t * ntot + p] += rho[t] * eff_velo[t][i] * dbas[(i * ngp + t) * ntot + p];
                }
            }
        }
        let tau: Vec<f64> = (0..ngp)
            .map(|t| {
                let mut s = 0.0;
                for i in 0..dim {
                    s += eff_velo[t][i] * eff_velo[t][i];
                }
                let vnorm = s.sqrt();
                if vnorm > 0.0 && effmu[t] != 0.0 {
                    let tau = (m_k * h_k * rho[t] * vnorm / (2.0 * effmu[t].abs())).min(1.0);
                    h_k * tau / (2.0 * rho[t] * vnorm)
                } else {
                    0.0
                }
            })
            .collect();
        let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * w[t]).collect();
        u_dot_v(ngp, ntot, &stream, &stream, &tw, &mut out.stiff, None);
        u_dot_f(ngp, ntot, &stream, &tw, &load, &mut out.force);
        if let Some(m) = out.mass.as_mut() {
            let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * rho[t] * w[t]).collect();
            u_dot_v(ngp, ntot, &stream, bas, &tw, m, None);
        }
    }
    Ok(())
}

/// What SSTKomega.F90's `LocalMatrixVec` reads for one bulk element, at its
/// `n` nodes. A missing material keyword is `None`.
#[derive(Clone, Copy)]
pub struct SstBulkInput<'a> {
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `GetElementNOFDOFs` and `GetElementNOFBDOFs`: the basis has `nd + nb`
    /// functions, the bubbles last.
    pub nd: usize,
    pub nb: usize,
    /// A transient run: also build the mass matrix (and SUPG's
    /// streamline-weighted mass).
    pub want_mass: bool,
    /// `Velocity 1..dim` of the flow solution.
    pub velocity: &'a [[f64; 3]],
    /// `Kinetic Energy`, `Kinetic Dissipation` (omega), `Wall Distance` and
    /// `Pressure`.
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub wall_distance: &'a [f64],
    pub pressure: &'a [f64],
    pub density: Option<&'a [f64]>,
    pub viscosity: Option<&'a [f64]>,
    /// `Specific Heat Ratio` and `Reference Pressure` (`GetCReal`, zero
    /// when missing).
    pub specific_heat_ratio: f64,
    pub reference_pressure: f64,
    /// SUPG (`GetStabilizeFlag`): `Element % hK` and `Element %
    /// StabilizationMK`.
    pub supg: Option<(f64, f64)>,
}

/// SSTKomega.F90's `LocalMatrixVec` (`SSTKOmegaLocalForms`) before the time
/// discretization and the condensation: the `2 (nd + nb)` local system, K on
/// the odd rows, omega on the even ones, two uncoupled blocks (omega's with
/// the cross-diffusion folded into its convection velocity), Cartesian
/// coordinates, with the optional SUPG block. The buoyancy term is zero
/// there (a uniform density) and `Turbulent Prandtl Number` / `Dissipation
/// buoyancy coefficient` are read but not used.
///
/// The blending functions' `TANH` over the points: the release build
/// vectorizes both loops, so pairs of points take libmvec's `tanh`
/// ([`tanh_vec_loop`]).
pub fn sst_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    inp: &SstBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    let dim = inp.dim;
    let ntot = inp.nd + inp.nb;
    check("velocity", n, inp.velocity.len())?;
    check("kinetic energy", n, inp.kinetic_energy.len())?;
    check("kinetic dissipation", n, inp.dissipation.len())?;
    check("wall distance", n, inp.wall_distance.len())?;
    check("pressure", n, inp.pressure.len())?;
    check_opt("density", n, inp.density)?;
    check_opt("viscosity", n, inp.viscosity)?;
    if !(1..=3).contains(&dim) || ntot < n {
        return Err(HeatError::Invalid(format!("SSTKomega: dim {dim}, {ntot} functions on {n} nodes")));
    }
    let pts = Points::eval(basis, quad, etype, xyz, ntot, dim)?;
    let ngp = pts.ngp;
    let (bas, dbas, w) = (&pts.bas, &pts.dbas, &pts.w);

    let rho = pts.keyword(inp.density, 0.0);
    let mu = pts.keyword(inp.viscosity, 0.0);

    let (velo, dvdx) = pts.velocity(inp.velocity, dim);
    let kv = pts.field(inp.kinetic_energy);
    let ov = pts.field(inp.dissipation);
    let mut grad_k = vec![[0.0; 3]; ngp];
    let mut grad_o = vec![[0.0; 3]; ngp];
    for i in 0..dim {
        for (t, g) in pts.grad(inp.kinetic_energy, i).into_iter().enumerate() {
            grad_k[t][i] = g;
        }
        for (t, g) in pts.grad(inp.dissipation, i).into_iter().enumerate() {
            grad_o[t][i] = g;
        }
    }
    let dist: Vec<f64> = pts.field(inp.wall_distance).into_iter().map(|d| d.max(1.0e-10)).collect();
    let pv = pts.field(inp.pressure);

    // The vorticity measure, SUM(Strain*dVelodx), div(Velo) and the
    // cross-diffusion CD: sums from zero, i outer, k inner.
    let mut vort_m = vec![0.0; ngp];
    let mut sdg = vec![0.0; ngp];
    let mut div = vec![0.0; ngp];
    let mut cd = vec![0.0; ngp];
    let mut f1 = vec![0.0; ngp];
    let mut f2 = vec![0.0; ngp];
    for t in 0..ngp {
        let g = &dvdx[t];
        // StrainMeasureVec is computed there but not used further.
        let mut strain = [[0.0; 3]; 3];
        let mut v = 0.0;
        for i in 0..dim {
            for k in 0..dim {
                strain[i][k] = 0.5 * (g[i][k] + g[k][i]);
                let vo = 0.5 * (g[i][k] - g[k][i]);
                v += vo * vo;
            }
        }
        vort_m[t] = (2.0 * v).sqrt();
        for i in 0..dim {
            for j in 0..dim {
                sdg[t] += strain[i][j] * g[i][j];
            }
        }
        for i in 0..dim {
            div[t] += g[i][i];
        }
        for i in 0..dim {
            cd[t] += grad_k[t][i] * grad_o[t][i];
        }
        cd[t] = (2.0 * rho[t] / 1.168 / ov[t] * cd[t]).max(1.0e-10);

        let d2 = dist[t] * dist[t];
        let sk = kv[t].sqrt();
        let lam = 500.0 * mu[t] / rho[t] / ov[t] / d2;
        let a = sk / 0.09 / ov[t] / dist[t];
        let a = a.max(lam);
        let a = a.min(4.0 * rho[t] / 1.168 * kv[t] / cd[t] / d2);
        // F1Vec**4: gfortran's (x*x)*(x*x).
        let a2 = a * a;
        f1[t] = a2 * a2;
        let b = (2.0 * sk / 0.09 / ov[t] / dist[t]).max(lam);
        f2[t] = b * b;
    }
    // TANH over the points, each statement a vectorized loop.
    let f1 = tanh_vec_loop(&f1);
    let f2 = tanh_vec_loop(&f2);

    let mut react_k = vec![0.0; ngp];
    let mut react_o = vec![0.0; ngp];
    let mut load_k = vec![0.0; ngp];
    let mut load_o = vec![0.0; ngp];
    let mut effmu1 = vec![0.0; ngp];
    let mut effmu2 = vec![0.0; ngp];
    let mut eff_velo = vec![[0.0; 3]; ngp];
    for t in 0..ngp {
        let (f1, f2) = (f1[t], f2[t]);
        let beta = 0.075 * f1 + 0.0828 * (1.0 - f1);
        let sigma_k = 1.176 * f1 + 1.0 * (1.0 - f1);
        let sigma_o = 2.000 * f1 + 1.1680 * (1.0 - f1);
        let r_gamma = (5.0 / 9.0) * f1 + 0.44 * (1.0 - f1);
        let tmu = 0.31 * rho[t] * kv[t] / (0.31 * ov[t]).max(vort_m[t] * f2);
        effmu1[t] = mu[t] + tmu / sigma_k;
        effmu2[t] = mu[t] + tmu / sigma_o;
        let sound = (pv[t] + inp.reference_pressure) * inp.specific_heat_ratio / rho[t];
        let mach = if sound > 0.0 { kv[t] / sound } else { 0.0 };
        let prod_k = 2.0 * tmu * sdg[t] - (2.0 / 3.0) * rho[t] * kv[t] * div[t] - 2.0 * rho[t] * 0.09 * kv[t] * ov[t] * mach;
        let prod_o = 2.0 * rho[t] * sdg[t] - (2.0 / 3.0) * rho[t] * ov[t] * div[t];
        react_k[t] = rho[t] * 0.09 * ov[t];
        react_o[t] = rho[t] * beta * ov[t];
        load_k[t] = prod_k;
        load_o[t] = r_gamma * prod_o;
        for i in 0..dim {
            eff_velo[t][i] = velo[t][i] - 2.0 * (1.0 - f1) / 1.168 * grad_k[t][i] / ov[t];
        }
    }

    let nn = ntot * ntot;
    let (mut mass_k, mut stiff_k, mut force_k) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);
    let (mut mass_o, mut stiff_o, mut force_o) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);

    if inp.want_mass {
        u_dot_v(ngp, ntot, bas, bas, w, &mut mass_k, Some(&rho));
    }
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_k, Some(&react_k));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_k, &effmu1);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_k, &rho, &velo);
    u_dot_f(ngp, ntot, bas, w, &load_k, &mut force_k);

    if inp.want_mass {
        u_dot_v(ngp, ntot, bas, bas, w, &mut mass_o, Some(&rho));
    }
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_o, Some(&react_o));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_o, &effmu2);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_o, &rho, &eff_velo);
    u_dot_f(ngp, ntot, bas, w, &load_o, &mut force_o);

    // SUPG: each equation streamline-weighted by its own convection
    // velocity, Franca's tau from its own effective viscosity.
    if let Some((h_k, m_k)) = inp.supg {
        // Convection velocity, effective viscosity, load; stiffness, force, mass.
        type Block<'b> = (&'b [[f64; 3]], &'b [f64], &'b [f64], &'b mut Vec<f64>, &'b mut Vec<f64>, &'b mut Vec<f64>);
        let blocks: [Block<'_>; 2] = [
            (&velo, &effmu1, &load_k, &mut stiff_k, &mut force_k, &mut mass_k),
            (&eff_velo, &effmu2, &load_o, &mut stiff_o, &mut force_o, &mut mass_o),
        ];
        for (a, effmu, load, stiff, force, mass) in blocks {
            let mut stream = vec![0.0; ngp * ntot];
            for i in 0..dim {
                for p in 0..ntot {
                    for t in 0..ngp {
                        stream[t * ntot + p] += rho[t] * a[t][i] * dbas[(i * ngp + t) * ntot + p];
                    }
                }
            }
            let tau: Vec<f64> = (0..ngp)
                .map(|t| {
                    let mut s = 0.0;
                    for i in 0..dim {
                        s += a[t][i] * a[t][i];
                    }
                    let vnorm = s.sqrt();
                    if vnorm > 0.0 && effmu[t] != 0.0 {
                        let tau = (m_k * h_k * rho[t] * vnorm / (2.0 * effmu[t].abs())).min(1.0);
                        h_k * tau / (2.0 * rho[t] * vnorm)
                    } else {
                        0.0
                    }
                })
                .collect();
            let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * w[t]).collect();
            u_dot_v(ngp, ntot, &stream, &stream, &tw, stiff, None);
            u_dot_f(ngp, ntot, &stream, &tw, load, force);
            if inp.want_mass {
                let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * rho[t] * w[t]).collect();
                u_dot_v(ngp, ntot, &stream, bas, &tw, mass, None);
            }
        }
    }

    reset(out, 2 * ntot, inp.want_mass);
    interleave(ntot, [(&stiff_k, 0, 0), (&stiff_o, 1, 1), (&[], 0, 1), (&[], 1, 0)], &mut out.stiff);
    if let Some(m) = out.mass.as_mut() {
        interleave(ntot, [(&mass_k, 0, 0), (&mass_o, 1, 1), (&[], 0, 1), (&[], 1, 0)], m);
    }
    for i in 0..ntot {
        out.force[2 * i] = force_k[i];
        out.force[2 * i + 1] = force_o[i];
    }
    Ok(())
}

/// What Komega.F90's `LocalMatrixVec` reads for one bulk element, at its
/// `n` nodes. A missing material keyword is `None`.
#[derive(Clone, Copy)]
pub struct KoBulkInput<'a> {
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `GetElementNOFDOFs` and `GetElementNOFBDOFs`: the basis has `nd + nb`
    /// functions, the bubbles last.
    pub nd: usize,
    pub nb: usize,
    /// A transient run: also build the mass matrix (and SUPG's
    /// streamline-weighted mass).
    pub want_mass: bool,
    /// `Velocity 1..dim` of the flow solution.
    pub velocity: &'a [[f64; 3]],
    /// `Kinetic Energy` and `Kinetic Dissipation` (omega).
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub density: Option<&'a [f64]>,
    pub viscosity: Option<&'a [f64]>,
    /// SUPG (`GetStabilizeFlag`): `Element % hK` and `Element %
    /// StabilizationMK`.
    pub supg: Option<(f64, f64)>,
}

/// Komega.F90's `LocalMatrixVec` (`KOmegaLocalForms`, :140-426) before the
/// time discretization and the condensation: the `2 (nd + nb)` local
/// system, K on the odd rows, omega on the even ones, two uncoupled blocks,
/// Cartesian coordinates, with the optional SUPG block (both equations
/// streamline-weighted by the flow velocity). `Tmu = rho K / max(omega,
/// 1e-10)`, `Prod = 2 Tmu SUM(Strain*dVelodx)`; K: reaction `0.09 rho
/// omega`, diffusion `mu + Tmu/2`, load `Prod`; omega: reaction `0.075 rho
/// omega`, diffusion `mu + Tmu/2`, load `5/9 Prod omega / K`.
pub fn ko_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    inp: &KoBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    let dim = inp.dim;
    let ntot = inp.nd + inp.nb;
    check("velocity", n, inp.velocity.len())?;
    check("kinetic energy", n, inp.kinetic_energy.len())?;
    check("kinetic dissipation", n, inp.dissipation.len())?;
    check_opt("density", n, inp.density)?;
    check_opt("viscosity", n, inp.viscosity)?;
    if !(1..=3).contains(&dim) || ntot < n {
        return Err(HeatError::Invalid(format!("KOmega: dim {dim}, {ntot} functions on {n} nodes")));
    }
    let pts = Points::eval(basis, quad, etype, xyz, ntot, dim)?;
    let ngp = pts.ngp;
    let (bas, dbas, w) = (&pts.bas, &pts.dbas, &pts.w);

    let rho = pts.keyword(inp.density, 0.0);
    let mu = pts.keyword(inp.viscosity, 0.0);
    let (velo, dvdx) = pts.velocity(inp.velocity, dim);
    let kv = pts.field(inp.kinetic_energy);
    let ov = pts.field(inp.dissipation);

    // :265-301, SigmaK = SigmaO = 2, Beta = 0.075, rGamma = 5/9. The strain
    // and vorticity measures are computed there but not used further.
    let (beta, sigma_k, sigma_o, r_gamma) = (0.075, 2.000, 2.000, 5.0 / 9.0);
    let mut react_k = vec![0.0; ngp];
    let mut react_o = vec![0.0; ngp];
    let mut load_k = vec![0.0; ngp];
    let mut load_o = vec![0.0; ngp];
    let mut effmu1 = vec![0.0; ngp];
    let mut effmu2 = vec![0.0; ngp];
    for t in 0..ngp {
        let g = &dvdx[t];
        let mut strain = [[0.0; 3]; 3];
        for i in 0..dim {
            for k in 0..dim {
                strain[i][k] = 0.5 * (g[i][k] + g[k][i]);
            }
        }
        let tmu = rho[t] * kv[t] / ov[t].max(1.0e-10);
        effmu1[t] = mu[t] + tmu / sigma_k;
        effmu2[t] = mu[t] + tmu / sigma_o;
        let mut prod = 0.0;
        for i in 0..dim {
            for j in 0..dim {
                prod += strain[i][j] * g[i][j];
            }
        }
        prod *= 2.0 * tmu;
        react_k[t] = rho[t] * 0.09 * ov[t];
        load_k[t] = prod;
        react_o[t] = rho[t] * beta * ov[t];
        load_o[t] = r_gamma * prod * ov[t] / kv[t];
    }

    let nn = ntot * ntot;
    let (mut mass_k, mut stiff_k, mut force_k) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);
    let (mut mass_o, mut stiff_o, mut force_o) = (vec![0.0; nn], vec![0.0; nn], vec![0.0; ntot]);
    // :303-315, both equations convected by the flow velocity.
    if inp.want_mass {
        u_dot_v(ngp, ntot, bas, bas, w, &mut mass_k, Some(&rho));
    }
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_k, Some(&react_k));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_k, &effmu1);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_k, &rho, &velo);
    u_dot_f(ngp, ntot, bas, w, &load_k, &mut force_k);
    if inp.want_mass {
        u_dot_v(ngp, ntot, bas, bas, w, &mut mass_o, Some(&rho));
    }
    u_dot_v(ngp, ntot, bas, bas, w, &mut stiff_o, Some(&react_o));
    grad_u_dot_grad_u(ngp, ntot, dim, dbas, w, &mut stiff_o, &effmu2);
    grad_u_dot_u(ngp, ntot, dim, dbas, bas, w, &mut stiff_o, &rho, &velo);
    u_dot_f(ngp, ntot, bas, w, &load_o, &mut force_o);

    // :324-371, SUPG: one streamline-weighted test function, each
    // equation's tau from its own effective viscosity.
    if let Some((h_k, m_k)) = inp.supg {
        let mut stream = vec![0.0; ngp * ntot];
        for i in 0..dim {
            for p in 0..ntot {
                for t in 0..ngp {
                    stream[t * ntot + p] += rho[t] * velo[t][i] * dbas[(i * ngp + t) * ntot + p];
                }
            }
        }
        let tau = |effmu: &[f64]| -> Vec<f64> {
            (0..ngp)
                .map(|t| {
                    let mut s = 0.0;
                    for i in 0..dim {
                        s += velo[t][i] * velo[t][i];
                    }
                    let vnorm = s.sqrt();
                    if vnorm > 0.0 && effmu[t] != 0.0 {
                        let tau = (m_k * h_k * rho[t] * vnorm / (2.0 * effmu[t].abs())).min(1.0);
                        h_k * tau / (2.0 * rho[t] * vnorm)
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let (tau_k, tau_o) = (tau(&effmu1), tau(&effmu2));
        let tw: Vec<f64> = (0..ngp).map(|t| tau_k[t] * w[t]).collect();
        u_dot_v(ngp, ntot, &stream, &stream, &tw, &mut stiff_k, None);
        u_dot_f(ngp, ntot, &stream, &tw, &load_k, &mut force_k);
        let tw: Vec<f64> = (0..ngp).map(|t| tau_o[t] * w[t]).collect();
        u_dot_v(ngp, ntot, &stream, &stream, &tw, &mut stiff_o, None);
        u_dot_f(ngp, ntot, &stream, &tw, &load_o, &mut force_o);
        if inp.want_mass {
            let tw: Vec<f64> = (0..ngp).map(|t| tau_k[t] * rho[t] * w[t]).collect();
            u_dot_v(ngp, ntot, &stream, bas, &tw, &mut mass_k, None);
            let tw: Vec<f64> = (0..ngp).map(|t| tau_o[t] * rho[t] * w[t]).collect();
            u_dot_v(ngp, ntot, &stream, bas, &tw, &mut mass_o, None);
        }
    }

    // :377-387, the blocks interleaved.
    reset(out, 2 * ntot, inp.want_mass);
    interleave(ntot, [(&stiff_k, 0, 0), (&stiff_o, 1, 1), (&[], 0, 1), (&[], 1, 0)], &mut out.stiff);
    if let Some(m) = out.mass.as_mut() {
        interleave(ntot, [(&mass_k, 0, 0), (&mass_o, 1, 1), (&[], 0, 1), (&[], 1, 0)], m);
    }
    for i in 0..ntot {
        out.force[2 * i] = force_k[i];
        out.force[2 * i + 1] = force_o[i];
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_fe::ElementInfoVec;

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

    /// The legacy `ElementKernel` of Spalart-Allmaras.F90 (`LocalMatrixScalar`),
    /// Cartesian, no bubbles, one point at a time: stiffness, force, mass.
    fn sa_legacy(xyz: &[[f64; 3]], v: &[[f64; 3]], tv: &[f64], d: &[f64], rho: f64, mu: f64) -> [Vec<f64>; 3] {
        let n = 4;
        let basis = elmer_fe::LagrangeBasis::new(2);
        let mut be = BasisEval::default();
        let (mut stiff, mut force, mut mass) = (vec![0.0; 16], vec![0.0; 4], vec![0.0; 16]);
        for qp in elmer_fe::ElmerQuadrature.gauss_points(ElementType(404), None) {
            basis.eval(ElementType(404), xyz, qp.uvw, &mut be).unwrap();
            let s = be.det_j * qp.weight;
            let (b, db) = (&be.basis, &be.dbasis_dx);
            let at = |f: &dyn Fn(usize) -> f64| (0..n).map(|j| f(j) * b[j]).sum::<f64>();
            let velo = [at(&|j| v[j][0]), at(&|j| v[j][1])];
            let g = |c: usize, i: usize| (0..n).map(|j| v[j][c] * db[j][i]).sum::<f64>();
            let (mut sm, mut vm) = (0.0, 0.0);
            for i in 0..2 {
                for j in 0..2 {
                    sm += (0.5 * (g(i, j) + g(j, i))).powi(2);
                    vm += (0.5 * (g(i, j) - g(j, i))).powi(2);
                }
            }
            let (sm, vm) = ((2.0 * sm).sqrt(), (2.0 * vm).sqrt());
            let tmu = at(&|j| tv[j]);
            let gt: Vec<f64> = (0..2).map(|i| (0..n).map(|j| tv[j] * db[j][i]).sum()).collect();
            let dist = at(&|j| d[j]).max(1e-10);
            let (cb1, cb2, cv1, sigma) = (0.1355, 0.622, 7.1f64, 2.0 / 3.0);
            let cw1 = cb1 / 0.41f64.powi(2) + (1.0 + cb2) / sigma;
            let (cw2, cw3) = (0.3, 2.0f64);
            let xi = tmu / (mu / rho);
            let fw1 = xi.powi(3) / (xi.powi(3) + cv1.powi(3));
            let fw2 = 1.0 - xi / (1.0 + xi * fw1);
            let mut st = vm + 2.0 * (sm - vm).min(0.0);
            st += tmu / dist.powi(2) / 0.41f64.powi(2) * fw2;
            let r = tmu / st.max(1e-10) / 0.41f64.powi(2) / dist.powi(2);
            let gg = r + cw2 * (r.powi(6) - r);
            let fw = gg * ((1.0 + cw3.powi(6)) / (gg.powi(6) + cw3.powi(6))).powf(1.0 / 6.0);
            let effmu = (mu + rho * tmu) / sigma;
            for p in 0..n {
                for q in 0..n {
                    let mut a = -rho * cb1 * st * b[q] * b[p] / 4.0;
                    a += rho * cw1 * fw * tmu / dist.powi(2) * b[q] * b[p];
                    for i in 0..2 {
                        a += effmu * db[q][i] * db[p][i];
                    }
                    for i in 0..2 {
                        a += rho * (velo[i] - cb2 * gt[i] / sigma) * db[q][i] * b[p];
                    }
                    stiff[p * n + q] += s * a;
                    mass[p * n + q] += s * rho * b[q] * b[p];
                }
                force[p] += s * 3.0 * rho * cb1 * st * tmu / 4.0 * b[p];
            }
        }
        [stiff, force, mass]
    }

    fn sa_input<'a>(v: &'a [[f64; 3]], tv: &'a [f64], d: &'a [f64], rho: &'a [f64], mu: &'a [f64]) -> SaBulkInput<'a> {
        SaBulkInput {
            dim: 2,
            nd: 4,
            nb: 0,
            want_mass: true,
            velocity: v,
            turbulent_viscosity: tv,
            wall_distance: d,
            density: Some(rho),
            viscosity: Some(mu),
            supg: None,
        }
    }

    /// Spalart-Allmaras's LocalMatrixVec and its legacy kernel agree to
    /// rounding, in both the production- and the destruction-dominated
    /// regimes (near and far from the wall).
    #[test]
    fn sa_vec_matches_legacy_kernel() {
        let (xyz, v, _, _, _) = distorted();
        let (rho, mu) = (vec![1.2; 4], vec![0.01; 4]);
        for (tv, d) in [
            (vec![0.02, 0.05, 0.03, 0.01], vec![0.01, 0.02, 0.4, 0.3]),
            (vec![0.5, 0.1, 0.9, 0.3], vec![1.5, 2.0, 0.7, 1.1]),
        ] {
            let inp = sa_input(&v, &tv, &d, &rho, &mu);
            let mut out = LocalSystem::zeros(0);
            sa_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
                .unwrap();
            let [stiff, force, mass] = sa_legacy(&xyz, &v, &tv, &d, 1.2, 0.01);
            let got = out.stiff.iter().zip(&stiff).chain(out.force.iter().zip(&force));
            for (a, b) in got.chain(out.mass.as_ref().unwrap().iter().zip(&mass)) {
                assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()), "{a} vs {b}");
            }
        }
    }

    /// The steady SUPG element of a Step_sa_vec run (wall row, uniform
    /// turbulent viscosity) bit for bit against LocalMatrixVec's arithmetic
    /// as gfortran 13 -O3 compiles it, with the point loops vectorized and
    /// `fw`'s `**(1/6)` through libmvec; scalar `pow` there moves entries.
    #[test]
    fn sa_matches_the_release_build() {
        let xyz = [
            [1.27e-1, 0.0, 0.0],
            [1.3259411738983987e-1, 0.0, 0.0],
            [1.3259411738983987e-1, 1.10780595168751e-3, 0.0],
            [1.27e-1, 1.10780595168751e-3, 0.0],
        ];
        let v = [
            [1.6815125418382152e-3, 0.0, 0.0],
            [1.681512541838216e-3, 0.0, 0.0],
            [-1.0919872074553075e-1, 2.0393398387097486e-2, 0.0],
            [1.6815125418382165e-3, 0.0, 0.0],
        ];
        let (tv, d) = ([0.1; 4], [0.0, 0.0, 1.10780595168751e-3, 0.0]);
        let (rho, mu) = ([1.0; 4], [1.49691e-5; 4]);
        let inp = SaBulkInput {
            want_mass: false,
            supg: Some((1.5368297598224794e-3, 1.0 / 3.0)),
            ..sa_input(&v, &tv, &d, &rho, &mu)
        };
        let mut out = LocalSystem::zeros(0);
        sa_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
            .unwrap();
        let stiff: [u64; 16] = [
            0x40641f03c6b290e0, 0x4047042b91fc8db7, 0x4029f9b4c733776a, 0x4046d596775cb71f,
            0x4047042bb7b618ff, 0x40373874a0c59af9, 0x40193f5fb758e3e8, 0x4029f9b56881c809,
            0x4029f9b4c90498ce, 0x40193f5bfa595fe8, 0x400c56557817ee96, 0x401ab40d56ce38cf,
            0x4046d5964f7cbc49, 0x4029f9b427b0cffd, 0x401ab4097a122d3f, 0x40373875bd4106de,
        ];
        let force: [u64; 4] = [0x3f384a4aa1a87555, 0x3f204f4df72b53a0, 0x3f062167270d4fc4, 0x3f203e61fd93d72d];
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&out.stiff), stiff);
        assert_eq!(bits(&out.force), force);
    }

    /// SUPG adds tau (rho a.grad u, rho a.grad v) to the stiffness and tau
    /// (load, rho a.grad v) to the force, `a` the effective convection
    /// velocity; at rest with a uniform field nothing changes.
    #[test]
    fn sa_supg_terms() {
        let (xyz, v, _, _, _) = distorted();
        let (rho, mu) = (vec![1.2; 4], vec![0.01; 4]);
        let (tv, d) = (vec![0.02, 0.05, 0.03, 0.01], vec![0.01, 0.02, 0.4, 0.3]);
        let basis = ElementInfoVec { cdim: 2 };
        let q = elmer_fe::ElmerQuadrature;
        let plain = sa_input(&v, &tv, &d, &rho, &mu);
        let (h_k, m_k) = (0.8, 1.0 / 3.0);
        let supg = SaBulkInput { supg: Some((h_k, m_k)), ..plain };
        let (mut a, mut b) = (LocalSystem::zeros(0), LocalSystem::zeros(0));
        sa_bulk_local_vec(&basis, &q, ElementType(404), &xyz, &plain, &mut a).unwrap();
        sa_bulk_local_vec(&basis, &q, ElementType(404), &xyz, &supg, &mut b).unwrap();
        // The difference, rebuilt point by point.
        let pts = Points::eval(&basis, &q, ElementType(404), &xyz, 4, 2).unwrap();
        let (velo, _) = pts.velocity(&v, 2);
        let tmu = pts.field(&tv);
        let (g0, g1) = (pts.grad(&tv, 0), pts.grad(&tv, 1));
        let (mut ds, mut dm) = (vec![0.0; 16], vec![0.0; 16]);
        for t in 0..pts.ngp {
            let ev = [velo[t][0] - 0.622 / (2.0 / 3.0) * g0[t], velo[t][1] - 0.622 / (2.0 / 3.0) * g1[t]];
            let effmu = (0.01 + 1.2 * tmu[t]) / (2.0 / 3.0);
            let vn = (ev[0] * ev[0] + ev[1] * ev[1]).sqrt();
            let tau = h_k * (m_k * h_k * 1.2 * vn / (2.0 * effmu)).min(1.0) / (2.0 * 1.2 * vn);
            let sv = |p: usize| (0..2).map(|i| 1.2 * ev[i] * pts.dbas[(i * pts.ngp + t) * 4 + p]).sum::<f64>();
            for p in 0..4 {
                for q in 0..4 {
                    ds[p * 4 + q] += tau * pts.w[t] * sv(p) * sv(q);
                    dm[p * 4 + q] += tau * 1.2 * pts.w[t] * sv(p) * pts.bas[t * 4 + q];
                }
            }
        }
        for i in 0..16 {
            let got = b.stiff[i] - a.stiff[i];
            assert!((got - ds[i]).abs() < 1e-12 * (1.0 + ds[i].abs()), "stiff {i}: {got} vs {}", ds[i]);
            let got = b.mass.as_ref().unwrap()[i] - a.mass.as_ref().unwrap()[i];
            assert!((got - dm[i]).abs() < 1e-12 * (1.0 + dm[i].abs()), "mass {i}: {got} vs {}", dm[i]);
        }
        assert!(b.force.iter().zip(&a.force).any(|(x, y)| x != y));

        // At rest with a uniform turbulent viscosity there is no streamline.
        let rest = vec![[0.0; 3]; 4];
        let flat = vec![0.03; 4];
        let plain = sa_input(&rest, &flat, &d, &rho, &mu);
        let supg = SaBulkInput { supg: Some((h_k, m_k)), ..plain };
        sa_bulk_local_vec(&basis, &q, ElementType(404), &xyz, &plain, &mut a).unwrap();
        sa_bulk_local_vec(&basis, &q, ElementType(404), &xyz, &supg, &mut b).unwrap();
        assert_eq!(a.stiff, b.stiff);
        assert_eq!(a.force, b.force);
    }

    /// Nodal fields of an SST k-omega element: velocity, K, omega, wall
    /// distance, pressure, density, viscosity.
    struct SstFields {
        v: Vec<[f64; 3]>,
        k: Vec<f64>,
        o: Vec<f64>,
        d: Vec<f64>,
        p: Vec<f64>,
        rho: Vec<f64>,
        mu: Vec<f64>,
    }

    /// Near-wall fields of an SST k-omega run.
    fn sst_fields() -> SstFields {
        SstFields {
            v: vec![[0.31, 0.012, 0.0], [0.47, -0.02, 0.0], [0.22, 0.031, 0.0], [0.05, 0.004, 0.0]],
            k: vec![1.0e-4, 1.6e-4, 0.7e-4, 1.2e-4],
            o: vec![4.6, 3.1, 5.9, 4.0],
            d: vec![0.05, 0.065, 0.045, 0.058],
            p: vec![0.01, -0.02, 0.005, 0.0],
            rho: vec![1.0; 4],
            mu: vec![1.0 / 43000.0; 4],
        }
    }

    fn sst_input(n: usize, f: &SstFields) -> SstBulkInput<'_> {
        SstBulkInput {
            dim: 2,
            nd: n,
            nb: 0,
            want_mass: false,
            velocity: &f.v[..n],
            kinetic_energy: &f.k[..n],
            dissipation: &f.o[..n],
            wall_distance: &f.d[..n],
            pressure: &f.p[..n],
            density: Some(&f.rho[..n]),
            viscosity: Some(&f.mu[..n]),
            specific_heat_ratio: 0.0,
            reference_pressure: 0.0,
            supg: None,
        }
    }

    /// The bits of an SST local system's K block, omega block, K force
    /// and omega force; the blocks coupling them are zero.
    fn sst_blocks(out: &LocalSystem, nt: usize) -> [Vec<u64>; 4] {
        let m = 2 * nt;
        let mut b: [Vec<u64>; 4] = Default::default();
        for i in 0..nt {
            for j in 0..nt {
                b[0].push(out.stiff[2 * i * m + 2 * j].to_bits());
                b[1].push(out.stiff[(2 * i + 1) * m + 2 * j + 1].to_bits());
                assert_eq!(out.stiff[2 * i * m + 2 * j + 1], 0.0);
                assert_eq!(out.stiff[(2 * i + 1) * m + 2 * j], 0.0);
            }
            b[2].push(out.force[2 * i].to_bits());
            b[3].push(out.force[2 * i + 1].to_bits());
        }
        b
    }

    /// SSTKomega's LocalMatrixVec bit for bit against its arithmetic as
    /// gfortran 13 -O3 compiles it (LinearForms.F90, the reference BLAS,
    /// F1's and F2's TANH loops vectorized through libmvec): a quadrilateral
    /// (two pairs of points), and a triangle with SUPG (a pair and a last
    /// scalar point). Scalar `tanh` at every point moves entries.
    #[test]
    fn sst_matches_the_release_build() {
        let f = sst_fields();
        let basis = ElementInfoVec { cdim: 2 };
        let q = elmer_fe::ElmerQuadrature;

        let quad = [[2.05, 0.05, 0.0], [2.31, 0.05, 0.0], [2.33, 0.12, 0.0], [2.04, 0.13, 0.0]];
        let inp = sst_input(4, &f);
        let mut out = LocalSystem::zeros(0);
        sst_bulk_local_vec(&basis, &q, ElementType(404), &quad, &inp, &mut out).unwrap();
        // The K block, the omega block (row-major), K's force, omega's.
        let want: [&[u64]; 4] = [
            &[
                0xBF6AE5F7F877FBC1, 0x3F70C85B6899D070, 0x3F5E40A16B20E59C, 0xBF45CC2198E6A8A5,
                0xBF707D6DFF0BD1A9, 0x3F7445756E9AD067, 0x3F63389FB9CDAD4B, 0xBF571647E7C33541,
                0xBF5F46BA85E84E36, 0x3F559A6F773F6BDD, 0x3F72FBD514CB943A, 0xBF5E72B503BB79DD,
                0xBF5AEFD2BD5BE8CE, 0x3F5600CB12A3BCF5, 0x3F68D9819A4724EA, 0xBF430B70B0504C00,
            ],
            &[
                0xBF6BEE51FB317C3A, 0x3F708ABBFD8A1E43, 0x3F5DD894968B815F, 0xBF479BD78D0C81C8,
                0xBF70BA0AA44D2172, 0x3F73D0D9912036C9, 0x3F62DB1A0763C980, 0xBF577C95F09BF26E,
                0xBF5FBE9348E417D0, 0x3F54A322581D2B57, 0x3F72745C57BF63A8, 0xBF5F7E7B8AD70BAD,
                0xBF5BDE6B92AA69B6, 0x3F5588C92D6C5E86, 0x3F6853BBF45DE4DF, 0xBF473CD34335B492,
            ],
            &[0x3EA3C61504CDB4FA, 0x3EA164BC8A742BDC, 0x3EA1AD7F181B264C, 0x3EA3C8FAE20D121D],
            &[0x3F9BB5645B4EB6CF, 0x3F9C6DEC201E14B2, 0x3F9B1C0A1B54599F, 0x3F9ADCDA9A921D4E],
        ];
        assert_eq!(sst_blocks(&out, 4), want.map(|w| w.to_vec()));

        let tri = [[2.05, 0.05, 0.0], [2.31, 0.05, 0.0], [2.12, 0.14, 0.0]];
        let inp = SstBulkInput { supg: Some((0.0844, 1.0 / 3.0)), ..sst_input(3, &f) };
        sst_bulk_local_vec(&basis, &q, ElementType(303), &tri, &inp, &mut out).unwrap();
        let want: [&[u64]; 4] = [
            &[
                0xBF5B2B43CD97FED8, 0x3F661050245EBCC2, 0x3F426A4DCC46EB21, 0xBF7F591C1D1C305B, 0x3F81858AA00B6885,
                0x3F42751721BC15E4, 0xBF73BDCC6BC42AD5, 0x3F7444A45DB4465C, 0x3F59ED9AB2C49346,
            ],
            &[
                0xBF5D1649197D5237, 0x3F65A1C0A1CCE4F6, 0x3F40DDBC5070E738, 0xBF7F91831D005E1C, 0x3F81551E4E2D7636,
                0x3F410A16954E0761, 0xBF73F46ECD912801, 0x3F741192AEF1FB71, 0x3F57D7B6E2FC4C74,
            ],
            &[0x3E6159E6E7CAD0C5, 0x3E858BDC393849EB, 0x3E6B8FBD25088029],
            &[0x3F475A15078962A2, 0x3F64D429D645056C, 0x3F511ABC41498B87],
        ];
        assert_eq!(sst_blocks(&out, 3), want.map(|w| w.to_vec()));
    }

    /// The two SST blocks are uncoupled and, at rest with uniform fields,
    /// K's is a diffusion-reaction block: rho 0.09 omega on the mass matrix.
    #[test]
    fn sst_blocks_at_rest() {
        let xyz = square();
        let f = SstFields {
            v: vec![[0.0; 3]; 4],
            k: vec![2.0e-3; 4],
            o: vec![3.0; 4],
            d: vec![0.4; 4],
            p: vec![0.0; 4],
            rho: vec![1.2; 4],
            mu: vec![1.0e-3; 4],
        };
        let inp = SstBulkInput { want_mass: true, ..sst_input(4, &f) };
        let mut out = LocalSystem::zeros(0);
        sst_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
            .unwrap();
        assert_eq!(out.n, 8);
        let a = |i: usize, j: usize| out.stiff[i * 8 + j];
        for p in 0..4 {
            assert_eq!(out.force[2 * p], 0.0);
            assert_eq!(out.force[2 * p + 1], 0.0);
            for q in 0..4 {
                assert_eq!(a(2 * p, 2 * q + 1), 0.0);
                assert_eq!(a(2 * p + 1, 2 * q), 0.0);
                assert!((a(2 * p, 2 * q) - a(2 * q, 2 * p)).abs() < 1e-15);
            }
            let s: f64 = (0..4).map(|q| a(2 * p, 2 * q)).sum();
            assert!((s - 0.25 * 1.2 * 0.09 * 3.0).abs() < 1e-14, "{s}");
            let m: f64 = (0..4).map(|q| out.mass.as_ref().unwrap()[(2 * p + 1) * 8 + 2 * q + 1]).sum();
            assert!((m - 0.25 * 1.2).abs() < 1e-14, "{m}");
        }
    }

    /// KOmega at rest with constant K and omega: two uncoupled symmetric
    /// diffusion-reaction blocks (reactions 0.09 and 0.075 rho omega), no
    /// production; in a shear flow the loads are `Prod` and `5/9 Prod
    /// omega / K`, `Prod = 2 rho K / omega (du/dy)^2 / 2`.
    #[test]
    fn ko_blocks_at_rest_and_in_shear() {
        let xyz = square();
        let (k, o, rho, mu) = (vec![2.0e-3; 4], vec![3.0; 4], vec![1.2; 4], vec![1.0e-3; 4]);
        let run = |v: &[[f64; 3]]| {
            let inp = KoBulkInput {
                dim: 2,
                nd: 4,
                nb: 0,
                want_mass: true,
                velocity: v,
                kinetic_energy: &k,
                dissipation: &o,
                density: Some(&rho),
                viscosity: Some(&mu),
                supg: None,
            };
            let mut out = LocalSystem::zeros(0);
            ko_bulk_local_vec(&ElementInfoVec { cdim: 2 }, &elmer_fe::ElmerQuadrature, ElementType(404), &xyz, &inp, &mut out)
                .unwrap();
            out
        };
        let out = run(&[[0.0; 3]; 4]);
        let a = |i: usize, j: usize| out.stiff[i * 8 + j];
        for p in 0..4 {
            assert_eq!(out.force[2 * p], 0.0);
            assert_eq!(out.force[2 * p + 1], 0.0);
            for q in 0..4 {
                assert_eq!(a(2 * p, 2 * q + 1), 0.0);
                assert_eq!(a(2 * p + 1, 2 * q), 0.0);
                assert!((a(2 * p + 1, 2 * q + 1) - a(2 * q + 1, 2 * p + 1)).abs() < 1e-15);
            }
            let sk: f64 = (0..4).map(|q| a(2 * p, 2 * q)).sum();
            let so: f64 = (0..4).map(|q| a(2 * p + 1, 2 * q + 1)).sum();
            assert!((sk - 0.25 * 1.2 * 0.09 * 3.0).abs() < 1e-14, "{sk}");
            assert!((so - 0.25 * 1.2 * 0.075 * 3.0).abs() < 1e-14, "{so}");
        }
        // u = y: du/dy = 1, Strain:grad u = 1/2.
        let out = run(&[[0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let prod = 2.0 * (1.2 * 2.0e-3 / 3.0) * 0.5;
        for p in 0..4 {
            assert!((out.force[2 * p] - 0.25 * prod).abs() < 1e-15, "{}", out.force[2 * p]);
            assert!((out.force[2 * p + 1] - 0.25 * 5.0 / 9.0 * prod * 3.0 / 2.0e-3).abs() < 1e-12);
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
