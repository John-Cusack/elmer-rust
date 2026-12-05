// Index loops spell out the Fortran loop order, which fixes the rounding.
#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};

use crate::bulk::{check_nodal_inputs, interp_diag, interp_full, reset};
use crate::error::HeatError;
use crate::linear_forms::{grad_u_dot_grad_u, grad_u_dot_u, u_dot_f, u_dot_v};
use crate::material::{
    CompressModel, Conductivity, HeatBulkConfig, HeatMaterialAtNodes, JouleHeat, PhaseChange, Stabilization,
};

/// [`crate::heat_bulk_local`] in the summation order of `LocalMatrixVec`
/// (HeatSolve.F90:1006), the kernel of the HeatSolveVec path.
///
/// The basis is evaluated at every integration point first, as
/// `ElementInfoVec` does. Each term is then added over all points at once
/// with the forms of `LinearForms.F90` (see `linear_forms`), in the order
/// the Fortran adds them:
/// * stiffness: diffusion, convection, SUPG;
/// * force: pressure work, then source;
/// * mass: SUPG, then `rho*cp`.
///
/// A keyword is taken at the points as `ListGetElementRealVec` does. When its
/// values at the element nodes all agree, that value is used exactly, as
/// the Fortran returns a constant keyword. Otherwise it is interpolated with
/// the basis. A dependent keyword whose nodal values happen to agree is
/// interpolated by the Fortran and so can differ from this in the last bit.
/// Solution fields (the temperature, the flow velocity and pressure, the
/// mesh velocity) are always interpolated.
///
/// Inputs, outputs and unsupported features are as for
/// [`crate::heat_bulk_local`].
pub fn heat_bulk_local_vec(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    mat: &HeatMaterialAtNodes,
    cfg: &HeatBulkConfig,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    // Basis functions: the n nodal ones, then the p element's others
    // (`nd` of LocalMatrixVec, bubbles included).
    let nf = n + cfg.extra_functions;
    check_nodal_inputs(n, mat)?;
    if !(1..=3).contains(&cfg.dim) {
        return Err(HeatError::Invalid(format!("dim {} not in 1..=3", cfg.dim)));
    }
    let dim = cfg.dim;
    let convected = mat.convection_velocity.is_some();
    let transient = cfg.transient;
    let supg = match cfg.stabilization {
        Stabilization::Supg { h_k, m_k } if convected && mat.conductivity.is_some() => {
            Some((h_k, m_k))
        }
        _ => None,
    };

    reset(out, nf, transient);

    let ips = quad.gauss_points(etype, cfg.quad_points);
    let ngp = ips.len();
    if ngp == 0 {
        return Err(HeatError::NoQuadrature(etype.0));
    }

    // ElementInfoVec: Basis(t,p), dBasisdx(t,p,k), and the weights
    // DetJVec = s*detJ (times r when axisymmetric).
    let mut bas = vec![0.0; ngp * nf];
    let mut dbas = vec![0.0; 3 * ngp * nf];
    let mut w = vec![0.0; ngp];
    let mut be = BasisEval::default();
    for (t, qp) in ips.iter().enumerate() {
        basis
            .eval(etype, xyz, qp.uvw, &mut be)
            .map_err(HeatError::Basis)?;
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
        w[t] = qp.weight * be.det_j;
    }
    if cfg.axisymmetric {
        for t in 0..ngp {
            w[t] *= field_at(&bas, nf, n, t, xyz.iter().map(|x| x[0]));
        }
    }
    let grad = |t: usize, p: usize, k: usize| dbas[(k * ngp + t) * nf + p];

    // ListGetElementRealVec of a keyword, ListGetElementScalarSolutionVec of
    // a field.
    let keyword = |v: &[f64]| -> Vec<f64> {
        if v.iter().all(|&x| x == v[0]) {
            vec![v[0]; ngp]
        } else {
            (0..ngp)
                .map(|t| field_at(&bas, nf, n, t, v.iter().copied()))
                .collect()
        }
    };
    let solution = |v: &[f64]| -> Vec<f64> {
        (0..ngp)
            .map(|t| field_at(&bas, nf, n, t, v.iter().copied()))
            .collect()
    };
    // ListGetElementReal at the first point.
    let first = |v: &[f64]| -> f64 { keyword(v)[0] };
    let zero = || vec![0.0; ngp];

    let mut rho = mat.density.as_deref().map_or_else(zero, keyword);

    // Diffusion: STIFF += (kappa grad u, grad v).
    let mut cond_tau: Option<Vec<f64>> = None;
    match &mat.conductivity {
        None => {}
        Some(Conductivity::Scalar(k)) => {
            let k = keyword(k);
            grad_u_dot_grad_u(ngp, nf, dim, &dbas, &w, &mut out.stiff, &k);
            cond_tau = Some(k);
        }
        Some(Conductivity::Diagonal(k)) => {
            let kt = if k.iter().all(|x| *x == k[0]) {
                vec![k[0]; ngp]
            } else {
                (0..ngp)
                    .map(|t| interp_diag(&bas[t * nf..t * nf + n], k))
                    .collect()
            };
            for t in 0..ngp {
                for q in 0..nf {
                    for p in 0..nf {
                        let mut a = 0.0;
                        for i in 0..dim {
                            a += kt[t][i] * grad(t, p, i) * grad(t, q, i);
                        }
                        out.stiff[p * nf + q] += w[t] * a;
                    }
                }
            }
            cond_tau = Some(kt.iter().map(|k| k[0]).collect());
        }
        Some(Conductivity::Full(k)) => {
            let kt = if k.iter().all(|x| *x == k[0]) {
                vec![k[0]; ngp]
            } else {
                (0..ngp)
                    .map(|t| interp_full(&bas[t * nf..t * nf + n], k))
                    .collect()
            };
            for t in 0..ngp {
                for q in 0..nf {
                    for p in 0..nf {
                        let mut a = 0.0;
                        for i in 0..dim {
                            for j in 0..dim {
                                a += kt[t][i][j] * grad(t, p, i) * grad(t, q, j);
                            }
                        }
                        out.stiff[p * nf + q] += w[t] * a;
                    }
                }
            }
            cond_tau = Some(kt.iter().map(|k| k[0][0]).collect());
        }
    }

    // rho*cp (TmpVec): the convection and mass coefficient.
    let cp = if convected || transient {
        mat.heat_capacity.as_deref().map_or_else(zero, keyword)
    } else {
        zero()
    };
    let mut rho_cp: Vec<f64> = (0..ngp).map(|t| cp[t] * rho[t]).collect();

    // Compressibility Model: the density, and the pressure-work coefficient.
    let mut pressure_work = None;
    if let Some(c) = &mat.compressibility {
        let temp = solution(&c.temperature);
        match &c.model {
            CompressModel::Thermal {
                heat_expansion,
                reference_temperature,
            } => {
                let t_ref = reference_temperature.as_deref().map_or_else(zero, keyword);
                let beta = heat_expansion.as_deref().map_or_else(zero, keyword);
                for t in 0..ngp {
                    rho[t] *= 1.0 - beta[t] * (temp[t] - t_ref[t]);
                }
                if convected || transient {
                    rho_cp = (0..ngp).map(|t| cp[t] * rho[t]).collect();
                }
                if let Some(p) = c.pressure.as_deref() {
                    let pcoeff: Vec<f64> = (0..ngp)
                        .map(|t| temp[t] * beta[t] / (1.0 - beta[t] * (temp[t] - t_ref[t])))
                        .collect();
                    pressure_work = Some((pcoeff, p));
                }
            }
            CompressModel::PerfectGas {
                specific_heat_ratio,
                reference_pressure,
            } => {
                let Some(p) = c.pressure.as_deref() else {
                    return Err(HeatError::Invalid(
                        "Compressibility Model \"Perfect Gas\" requires computed convection".into(),
                    ));
                };
                let gamma = specific_heat_ratio.as_deref().map_or(5.0 / 3.0, first);
                let p0 = reference_pressure.as_deref().map_or(0.0, first);
                let press = solution(p);
                for t in 0..ngp {
                    rho[t] = (press[t] + p0) / ((gamma - 1.0) / gamma * cp[t] * temp[t]);
                }
                rho_cp = (0..ngp).map(|t| cp[t] * rho[t]).collect();
                pressure_work = Some((vec![1.0; ngp], p));
            }
        }
    }

    // Phase Change Model (PhaseChangeAddVec, HeatSolve.F90:1361-1366,
    // 1784-1817): the latent heat capacity adds to TmpVec, after the
    // compressibility model.
    if convected || transient {
        match &mat.phase_change {
            Some(PhaseChange::Gradient { temperature, enthalpy }) => {
                for t in 0..ngp {
                    let (mut enth_sq, mut temp_sq) = (0.0, 0.0);
                    for i in 0..dim {
                        let mut g = 0.0;
                        for p in 0..n {
                            g += enthalpy[p] * grad(t, p, i);
                        }
                        enth_sq += g * g;
                        let mut g = 0.0;
                        for p in 0..n {
                            g += temperature[p] * grad(t, p, i);
                        }
                        temp_sq += g * g;
                    }
                    if temp_sq > f64::MIN_POSITIVE {
                        rho_cp[t] += (enth_sq / temp_sq).sqrt();
                    }
                }
            }
            // MATMUL( Basis(1:ngp,1:n), FallbackCp(1:n) ).
            Some(PhaseChange::Fallback { cp }) => {
                for t in 0..ngp {
                    let mut s = 0.0;
                    for p in 0..n {
                        s += bas[t * nf + p] * cp[p];
                    }
                    rho_cp[t] += s;
                }
            }
            None => {}
        }
    }

    // Convection: STIFF += (rho cp v.grad u, v).
    let mut vel = vec![[0.0; 3]; ngp];
    let mut stream = Vec::new();
    let mut tau = Vec::new();
    if let Some(v) = &mat.convection_velocity {
        for i in 0..dim {
            let vi: Vec<f64> = v.iter().map(|x| x[i]).collect();
            let at = if mat.convection_computed {
                solution(&vi)
            } else {
                keyword(&vi)
            };
            for t in 0..ngp {
                vel[t][i] = at[t];
            }
        }
        if let Some(m) = &mat.mesh_velocity {
            for i in 0..dim {
                let mi: Vec<f64> = m.iter().map(|x| x[i]).collect();
                let at = solution(&mi);
                for t in 0..ngp {
                    vel[t][i] -= at[t];
                }
            }
        }
        grad_u_dot_u(ngp, nf, dim, &dbas, &bas, &w, &mut out.stiff, &rho_cp, &vel);

        // Pressure work: FORCE += Pcoeff*(dp/dt + v.grad p).
        if let Some((pcoeff, pn)) = &pressure_work {
            if let Some(c) = &mat.compressibility {
                if let Some((prev, dt)) = &c.prev_pressure {
                    let (press, prev) = (solution(pn), solution(prev));
                    let f: Vec<f64> = (0..ngp)
                        .map(|t| pcoeff[t] * (press[t] - prev[t]) / dt)
                        .collect();
                    u_dot_f(ngp, nf, &bas, &w, &f, &mut out.force);
                }
            }
            let f: Vec<f64> = (0..ngp)
                .map(|t| {
                    let mut vg = 0.0;
                    for i in 0..dim {
                        let mut gp = 0.0;
                        for (p, pv) in pn.iter().enumerate() {
                            gp += pv * grad(t, p, i);
                        }
                        vg += vel[t][i] * gp;
                    }
                    pcoeff[t] * vg
                })
                .collect();
            u_dot_f(ngp, nf, &bas, &w, &f, &mut out.force);
        }

        // SUPG: STIFF += tau (rho cp v.grad u, rho cp v.grad v), and the
        // streamline-weighted mass.
        if let (Some((h_k, m_k)), Some(k)) = (supg, &cond_tau) {
            stream = vec![0.0; ngp * nf];
            for i in 0..dim {
                for p in 0..nf {
                    for t in 0..ngp {
                        stream[t * nf + p] += rho_cp[t] * vel[t][i] * grad(t, p, i);
                    }
                }
            }
            tau = (0..ngp)
                .map(|t| {
                    let vnorm = vel[t][..dim].iter().map(|v| v * v).sum::<f64>().sqrt();
                    if vnorm > 0.0 && k[t] != 0.0 && rho_cp[t] != 0.0 {
                        let tmin = (m_k * h_k * rho_cp[t] * vnorm / (2.0 * k[t].abs())).min(1.0);
                        h_k * tmin / (2.0 * rho_cp[t] * vnorm)
                    } else {
                        0.0
                    }
                })
                .collect();
            let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * w[t]).collect();
            u_dot_v(ngp, nf, &stream, &stream, &tw, &mut out.stiff, None);
            if let Some(mass) = out.mass.as_mut() {
                let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * rho_cp[t] * w[t]).collect();
                u_dot_v(ngp, nf, &stream, &bas, &tw, mass, None);
            }
        }
    }

    // Time derivative: MASS += (rho cp dT/dt, v).
    if let Some(mass) = out.mass.as_mut() {
        u_dot_v(ngp, nf, &bas, &bas, &w, mass, Some(&rho_cp));
    }

    // Source: Volumetric Heat Source wins; otherwise Heat Source * rho.
    let src = match (&mat.volumetric_heat_source, &mat.heat_source) {
        (Some(s), _) => Some(keyword(s)),
        (None, Some(s)) => {
            let s = keyword(s);
            Some((0..ngp).map(|t| s[t] * rho[t]).collect::<Vec<f64>>())
        }
        (None, None) => None,
    };
    if let Some(src) = src {
        u_dot_f(ngp, nf, &bas, &w, &src, &mut out.force);
        if !stream.is_empty() {
            let tw: Vec<f64> = (0..ngp).map(|t| tau[t] * w[t]).collect();
            u_dot_f(ngp, nf, &stream, &tw, &src, &mut out.force);
        }
    }

    // Joule heat: FORCE += DetJ * JouleH * Basis at each point where it is
    // not zero.
    if let Some(j) = &mat.joule_heat {
        for t in 0..ngp {
            let jh = match j {
                JouleHeat::Field {
                    electric_conductivity,
                    field,
                } => {
                    let sigma = field_at(&bas, nf, n, t, electric_conductivity.iter().copied());
                    sigma * field_at(&bas, nf, n, t, field.iter().copied())
                }
                JouleHeat::Potential {
                    electric_conductivity,
                    potential,
                } => {
                    let sigma = field_at(&bas, nf, n, t, electric_conductivity.iter().copied());
                    let mut bb = 0.0;
                    for k in 0..dim {
                        let mut b = 0.0;
                        for (p, v) in potential.iter().enumerate() {
                            b += grad(t, p, k) * v;
                        }
                        bb += b * b;
                    }
                    sigma * bb
                }
            };
            if jh != 0.0 {
                for p in 0..nf {
                    out.force[p] += w[t] * jh * bas[t * nf + p];
                }
            }
        }
    }

    // Heat Transfer Multiplier, at the first point, on the whole system.
    if let Some(m) = mat.heat_transfer_multiplier.as_deref().map(first) {
        out.stiff.iter_mut().for_each(|x| *x *= m);
        out.force.iter_mut().for_each(|x| *x *= m);
        if let Some(mass) = out.mass.as_mut() {
            mass.iter_mut().for_each(|x| *x *= m);
        }
    }
    Ok(())
}

/// `SUM(Basis(t,1:n) * values(1:n))`, the `MATMUL` of the vector getters,
/// from rows of `nf` functions.
fn field_at(bas: &[f64], nf: usize, n: usize, t: usize, values: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for (b, v) in bas[t * nf..t * nf + n].iter().zip(values) {
        s += b * v;
    }
    s
}
