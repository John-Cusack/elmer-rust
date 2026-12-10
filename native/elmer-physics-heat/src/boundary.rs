use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};

use crate::error::HeatError;
use crate::material::{check_len, check_opt, interp, HeatBcAtNodes, HeatBoundaryConfig};

/// Boundary element matrices of `LocalMatrixBC` (HeatSolve.F90:2399) for the
/// `Heat Flux` and Robin (`Heat Transfer Coefficient`, `External
/// Temperature`) conditions.
///
/// `out` is reset to `n x n` with no mass: `force` gets `w * q * phi` for the
/// flux and `w * c * Text * phi` for the Robin source, `stiff` gets
/// `w * c * phi_p * phi_q`. The weight is the quadrature weight times the
/// boundary Jacobian, times `r` when axisymmetric. A value that
/// [`crate::HeatBcConstants`] marks constant is used as it is, the others
/// are interpolated at each point.
///
/// `Infinity BC <variable>` ([`crate::InfinityBc`]) takes the Robin term's
/// place. Radiation, `Farfield Temperature`, `Phase Change` and radiator
/// conditions are not implemented here (see [`crate::check_supported`]).
pub fn heat_boundary_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    bc: &HeatBcAtNodes,
    cfg: &HeatBoundaryConfig,
    out: &mut LocalSystem,
) -> Result<(), HeatError> {
    let n = xyz.len();
    check_opt("heat flux", n, &bc.heat_flux)?;
    check_opt(
        "heat transfer coefficient",
        n,
        &bc.heat_transfer_coefficient,
    )?;
    check_opt("external temperature", n, &bc.external_temperature)?;

    out.n = n;
    out.stiff.clear();
    out.stiff.resize(n * n, 0.0);
    out.force.clear();
    out.force.resize(n, 0.0);
    out.mass = None;
    out.damp = None;

    let ips = quad.gauss_points(etype, cfg.quad_points);
    if ips.is_empty() {
        return Err(HeatError::NoQuadrature(etype.0));
    }

    if let Some(q) = &bc.heat_flux_at_ips {
        check_len("heat flux at the Gauss points", ips.len(), q.len())?;
    }
    if let Some(inf) = &bc.infinity {
        check_len("Infinity BC conductivity", n, inf.conductivity.len())?;
        check_opt("Infinity BC offset", n, &inf.offset)?;
        check_len("Infinity BC normals at the Gauss points", ips.len(), inf.normals.len())?;
    }
    let mut be = BasisEval::default();
    for (k, qp) in ips.iter().enumerate() {
        basis
            .eval(etype, xyz, qp.uvw, &mut be)
            .map_err(HeatError::Basis)?;
        let phi = &be.basis[..n];
        // ListGetElementReal: a constant as it is, nodal values interpolated.
        let at = |constant: bool, nodal: &[f64]| if constant { nodal[0] } else { interp(phi, nodal) };
        let cst = &bc.constant;

        let mut w = qp.weight * be.det_j;
        if cfg.axisymmetric {
            w *= phi.iter().zip(xyz).map(|(b, x)| b * x[0]).sum::<f64>();
        }

        let flux = match (&bc.heat_flux_at_ips, &bc.heat_flux) {
            (Some(q), _) => Some(q[k]),
            (None, Some(q)) => Some(at(cst.heat_flux, q)),
            (None, None) => None,
        };
        if let Some(f) = flux {
            for p in 0..n {
                out.force[p] += w * f * phi[p];
            }
        }

        let robin = match (&bc.infinity, &bc.heat_transfer_coefficient) {
            (Some(inf), _) => {
                let text = inf.offset.as_deref().map_or(0.0, |t| at(cst.infinity_offset, t));
                let x: [f64; 3] = std::array::from_fn(|a| {
                    phi.iter().zip(xyz).map(|(b, p)| p[a] * b).sum()
                });
                let nrm = inf.normals[k];
                let xn = x[0] * nrm[0] + x[1] * nrm[1] + x[2] * nrm[2];
                let xx = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                Some((at(cst.infinity_conductivity, &inf.conductivity) * xn / xx, text))
            }
            (None, Some(h)) => Some((
                at(cst.heat_transfer_coefficient, h),
                bc.external_temperature
                    .as_deref()
                    .map_or(0.0, |t| at(cst.external_temperature, t)),
            )),
            (None, None) => None,
        };
        if let Some((c, text)) = robin {
            for p in 0..n {
                for q in 0..n {
                    out.stiff[p * n + q] += w * c * phi[q] * phi[p];
                }
                // FORCE += Weight * (C * Text + RadF) * Basis (HeatSolve.F90:2645).
                out.force[p] += w * (c * text) * phi[p];
            }
        }
    }
    Ok(())
}
