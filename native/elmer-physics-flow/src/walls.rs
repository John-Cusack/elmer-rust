//! The wall law of fem/src/Walls.F90: `WALL_LAW`, `D_WALL_LAW`,
//! `SOLVE_UFRIC` and `KEWALL`, the math of the repo's port in
//! `crates/elmer-fem-a/ports/walls` without its FFI shim. The operation
//! order is the Fortran's; `x**n` with an integer `n` is repeated
//! multiplication; `-0.33` in `D_WALL_LAW` is a default-real literal,
//! widened from `REAL(4)`. elmer-physics-heat keeps a copy for
//! KESolver's `KEWall` (it does not depend on this crate). Also
//! `NavierStokesWallLaw` (NavierStokes.F90), FlowSolve's `Wall Law`.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};

use crate::boundary::tangent_directions;
use crate::error::FlowError;

/// von Karman constant of the Reichardt wall law (`DKAPPA`).
const DKAPPA: f64 = 0.41;
/// `CMYY`.
const CMYY: f64 = 0.09;
/// von Karman constant of the wall-energy model (`KARMAN`).
const KARMAN: f64 = 0.41;
/// Lower bound on the tangential velocity (`SMALL`).
const SMALL: f64 = 1.0e-10;
/// Newton iteration limit (`MAXITER`).
const MAXITER: i32 = 100;
/// Newton convergence tolerance (`TOL`).
const TOL: f64 = 1.0e-14;
/// `0.33D0`.
const C033: f64 = 0.33;
/// `-0.33`, a default-real literal.
const NEG033: f64 = -(0.33f32 as f64);

/// `WALL_LAW`: the Reichardt wall-law residual.
pub fn wall_law(ufric: f64, ut: f64, densit: f64, viscos: f64, dist: f64) -> f64 {
    let yplus = densit * ufric * dist / viscos;
    (ufric / DKAPPA) * (1.0 + 0.4 * yplus).ln()
        + ufric * 7.8 * (1.0 - (-yplus / 11.0).exp() - (yplus / 11.0) * (-C033 * yplus).exp())
        - ut
}

/// `D_WALL_LAW`: the derivative of the wall-law residual.
pub fn d_wall_law(ufric: f64, densit: f64, viscos: f64, dist: f64) -> f64 {
    let yplus = densit * ufric * dist / viscos;
    (1.0 + 0.4 * yplus).ln() / DKAPPA
        + (0.4 / DKAPPA) * yplus / (1.0 + 0.4 * yplus)
        + 7.8 * (1.0 - (-yplus / 11.0).exp() - (yplus / 11.0) * (NEG033 * yplus).exp())
        + 7.8 * (yplus / 11.0) * ((-yplus / 11.0).exp() - (NEG033 * yplus).exp() + C033 * yplus * (NEG033 * yplus).exp())
}

/// `SOLVE_UFRIC`: the friction velocity of tangential velocity `ut` at
/// distance `dist` (Newton on the wall law) and the last derivative.
/// `ROUGH` is unused by the Fortran; it stops when the derivative is zero.
pub fn solve_ufric(densit: f64, viscos: f64, dist: f64, ut: f64) -> Result<(f64, f64), String> {
    let tauw = ut / dist;
    let mut ufric = (tauw / densit).sqrt();
    let mut iter = 0;
    loop {
        let fx = wall_law(ufric, ut, densit, viscos, dist);
        let dfx = d_wall_law(ufric, densit, viscos, dist);
        if dfx == 0.0 {
            return Err("SOLVE_UFRIC: dfx = 0".into());
        }
        ufric -= fx / dfx;
        iter += 1;
        if fx.abs() <= TOL || iter >= MAXITER {
            return Ok((ufric, dfx));
        }
    }
}

/// `KEWALL`: the wall values of the kinetic energy, its dissipation and the
/// specific dissipation from the wall law.
pub fn kewall(ut: f64, dist: f64, viscos: f64, densit: f64) -> Result<[f64; 3], String> {
    let (ufric, _) = solve_ufric(densit, viscos, dist, ut.max(SMALL))?;
    let yplus = densit * ufric * dist / viscos;
    let alpha = 1.0f64.min(yplus / 10.0);
    let tk = (ufric * ufric) / CMYY.sqrt() * alpha;
    let teps =
        (ufric * ufric * ufric) / (KARMAN * dist) * 1.0f64.min(alpha + 0.2 * KARMAN * (1.0 - alpha * alpha) / CMYY.sqrt());
    let omega_plus = 6.0 / (0.072 * (yplus * yplus));
    let tomgl = densit * (ufric * ufric) * omega_plus / viscos;
    let tomgt = ufric / (CMYY.sqrt() * KARMAN * dist);
    let tomg = if yplus < 4.0 {
        tomgl
    } else if yplus < 32.0 {
        ((tomgl * tomgl) + (tomgt * tomgt)).sqrt()
    } else {
        tomgt
    };
    Ok([tk, teps, tomg])
}

/// `NormalVector(Element, Nodes, u, v, .FALSE.)` (ElementGeometry.F90) of
/// a linear line element in 2-D, as the Fortran forms it: `dx/du` and
/// `dy/du` as `DOT_PRODUCT(dLBasisdx, x)`, then times `1 / SQRT(dx^2 +
/// dy^2)`, which is not always the quotient by the length (on a straight
/// wall the tangent can be 1 - 2^-53). `crate::boundary::raw_normal`
/// divides; the wall law needs the Fortran's bits. Other boundary
/// elements (3-D walls) are refused.
pub fn line_normal(etype: ElementType, xyz: &[[f64; 3]]) -> Result<[f64; 3], FlowError> {
    if etype.0 != 202 {
        return Err(FlowError::Unsupported(format!(
            "Wall Law on boundary element type {} (NormalVector is ported for 202 line elements)",
            etype.0
        )));
    }
    // NodalFirstDerivatives of 202: -1/2, 1/2 for any u.
    let dl = [-0.5, 0.5];
    let dot = |a: usize| (0..2).fold(0.0, |acc, k| acc + dl[k] * xyz[k][a]);
    let (dxdu, dydu) = (dot(0), dot(1));
    let deta = dxdu * dxdu + dydu * dydu;
    if deta <= 0.0 {
        return Ok([0.0; 3]);
    }
    let deta = 1.0 / deta.sqrt();
    Ok([-dydu * deta, dxdu * deta, 0.0])
}

/// What `NavierStokesWallLaw` reads for one boundary element, at its nodes.
pub struct WallLawInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// The parent's `Density` and `Viscosity` (`GetParentMatProp`).
    pub density: &'a [f64],
    pub viscosity: &'a [f64],
    /// `Boundary Layer Thickness`.
    pub thickness: &'a [f64],
    /// The velocity of the current iterate.
    pub velocity: &'a [[f64; 3]],
}

/// `NavierStokesWallLaw` (NavierStokes.F90): the wall-law friction of a
/// boundary element, added to `out` (`n * (dim + 1)` rows, as
/// `NavierStokesBoundary` leaves it): with `ut` the tangential velocity and
/// `uf` its friction velocity, `2 rho uf / dfx (t.u)(t.v)` in the matrix and
/// `(2 rho uf / dfx ut - rho uf^2) (t.v)` in the force.
pub fn navier_stokes_wall_law(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &WallLawInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), FlowError> {
    let n = inp.xyz.len();
    let (dim, c) = (inp.dim, inp.dim + 1);
    for (what, got) in [
        ("element nodes", inp.etype.n_nodes()),
        ("density", inp.density.len()),
        ("viscosity", inp.viscosity.len()),
        ("boundary layer thickness", inp.thickness.len()),
        ("velocity", inp.velocity.len()),
    ] {
        if got != n {
            return Err(FlowError::NodalLength { what, expected: n, got });
        }
    }
    let nd = n * c;
    if out.n != nd {
        *out = LocalSystem::zeros(nd);
    }
    let points = quad.gauss_points(inp.etype, None);
    if points.is_empty() {
        return Err(FlowError::NoQuadrature(inp.etype.0));
    }
    let mut be = BasisEval::default();
    for qp in &points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(FlowError::Basis)?;
        let s = be.det_j * qp.weight;
        let b = &be.basis[..n];
        let at = |v: &dyn Fn(usize) -> f64| (0..n).fold(0.0, |acc, k| acc + v(k) * b[k]);
        let rho = at(&|k| inp.density[k]);
        let mu = at(&|k| inp.viscosity[k]);
        let mut velo = [0.0; 3];
        velo[0] = at(&|k| inp.velocity[k][0]);
        velo[1] = at(&|k| inp.velocity[k][1]);
        if dim > 2 {
            velo[2] = at(&|k| inp.velocity[k][2]);
        }
        let normal = line_normal(inp.etype, inp.xyz)?;
        let (mut tangent, mut tangent2) = if dim <= 2 {
            ([normal[1], -normal[0], 0.0], [0.0; 3])
        } else {
            tangent_directions(normal)
        };
        let dot = |t: &[f64; 3]| (0..dim).fold(0.0, |acc, i| acc + velo[i] * t[i]);
        let mut ut = [dot(&tangent), 0.0];
        if ut[0] < 0.0 {
            tangent = tangent.map(|x| -x);
            ut[0] = -ut[0];
        }
        if dim == 3 {
            ut[1] = dot(&tangent2);
            if ut[1] < 0.0 {
                tangent2 = tangent2.map(|x| -x);
                ut[1] = -ut[1];
            }
        }
        let dist = at(&|k| inp.thickness[k]);
        let mut uf = [0.0; 2];
        let mut dkerr = [0.0; 2];
        for d in 0..(if dim == 3 { 2 } else { 1 }) {
            if ut[d] > 1.0e-9 {
                let (f, dfx) = solve_ufric(rho, mu, dist, ut[d]).map_err(FlowError::Unsupported)?;
                uf[d] = f;
                dkerr[d] = 2.0 * rho * f / dfx;
            }
        }
        for p in 0..n {
            for q in 0..n {
                for i in 0..dim {
                    for j in 0..dim {
                        let (k1, k2) = (p * c + i, q * c + j);
                        out.stiff[k1 * nd + k2] += s * dkerr[0] * tangent[i] * tangent[j] * b[q] * b[p];
                        if dim == 3 {
                            out.stiff[k1 * nd + k2] += s * dkerr[1] * tangent2[i] * tangent2[j] * b[q] * b[p];
                        }
                    }
                }
            }
        }
        for (q, &bq) in b.iter().enumerate() {
            for i in 0..dim {
                let k1 = q * c + i;
                out.force[k1] += s * (dkerr[0] * ut[0] - rho * (uf[0] * uf[0])) * tangent[i] * bq;
                if dim == 3 {
                    out.force[k1] += s * (dkerr[1] * ut[1] - rho * (uf[1] * uf[1])) * tangent2[i] * bq;
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The friction velocity solves the wall law; the wall k and epsilon
    /// follow from it.
    #[test]
    fn ufric_solves_the_wall_law() {
        let (rho, mu, d, ut) = (1.0, 1.0 / 19000.0, 0.05, 0.8);
        let (uf, dfx) = solve_ufric(rho, mu, d, ut).unwrap();
        assert!(wall_law(uf, ut, rho, mu, d).abs() < 1e-12);
        assert!(dfx > 0.0);
        let [k, eps, _] = kewall(ut, d, mu, rho).unwrap();
        // y+ = rho uf d / mu is far above 10: alpha = 1.
        assert_eq!(k, (uf * uf) / CMYY.sqrt());
        assert_eq!(eps, (uf * uf * uf) / (KARMAN * d));
    }

    /// A uniform tangential velocity on a straight wall: the wall law's
    /// residual `A u - f` is the wall shear `rho uf^2` times the length,
    /// along the flow, whichever way the element runs.
    #[test]
    fn wall_law_residual_is_the_wall_shear() {
        let (rho, mu, d, ut) = (1.0, 1.0 / 19000.0, 0.05, 0.8);
        let (uf, _) = solve_ufric(rho, mu, d, ut).unwrap();
        for xyz in [[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], [[2.0, 0.0, 0.0], [0.0, 0.0, 0.0]]] {
            let inp = WallLawInput {
                etype: ElementType(202),
                xyz: &xyz,
                dim: 2,
                density: &[rho; 2],
                viscosity: &[mu; 2],
                thickness: &[d; 2],
                velocity: &[[ut, 0.0, 0.0]; 2],
            };
            let mut out = LocalSystem::zeros(0);
            navier_stokes_wall_law(&elmer_fe::LagrangeBasis::new(2), &elmer_fe::ElmerQuadrature, &inp, &mut out).unwrap();
            let nd = 6;
            let x = [ut, 0.0, 0.0, ut, 0.0, 0.0];
            let r: Vec<f64> = (0..nd).map(|i| (0..nd).map(|j| out.stiff[i * nd + j] * x[j]).sum::<f64>() - out.force[i]).collect();
            assert!((r[0] + r[3] - 2.0 * rho * uf * uf).abs() < 1e-12, "{r:?}");
            assert!(r[1].abs() < 1e-15 && r[4].abs() < 1e-15 && r[2] == 0.0 && r[5] == 0.0, "{r:?}");
        }
    }

    /// NormalVector multiplies by the reciprocal of the length: on a
    /// horizontal edge whose length `L` has `L * (1 / L) != 1`, the
    /// normal's y component is that product, not 1.
    #[test]
    fn line_normal_multiplies_by_the_reciprocal_length() {
        let l = (1..1000).map(|i| 1.0 + i as f64 / 997.0).find(|&l: &f64| (l / 2.0) * (1.0 / (l / 2.0)) != 1.0).unwrap();
        let n = line_normal(ElementType(202), &[[0.0, 2.0, 0.0], [l, 2.0, 0.0]]).unwrap();
        assert_eq!(n, [-0.0, (l / 2.0) * (1.0 / (l / 2.0)), 0.0]);
        assert_ne!(n[1], 1.0);
        assert!(line_normal(ElementType(303), &[[0.0; 3]; 3]).is_err());
    }
}
