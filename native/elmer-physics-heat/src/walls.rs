//! The wall law of fem/src/Walls.F90: `WALL_LAW`, `D_WALL_LAW`,
//! `SOLVE_UFRIC` and `KEWALL`, the math of the repo's port in
//! `crates/elmer-fem-a/ports/walls` without its FFI shim. The operation
//! order is the Fortran's; `x**n` with an integer `n` is repeated
//! multiplication; `-0.33` in `D_WALL_LAW` is a default-real literal,
//! widened from `REAL(4)`. A copy of elmer-physics-flow's `walls` (this
//! crate does not depend on that one), for KESolver's `KEWall`.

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
pub(crate) fn wall_law(ufric: f64, ut: f64, densit: f64, viscos: f64, dist: f64) -> f64 {
    let yplus = densit * ufric * dist / viscos;
    (ufric / DKAPPA) * (1.0 + 0.4 * yplus).ln()
        + ufric * 7.8 * (1.0 - (-yplus / 11.0).exp() - (yplus / 11.0) * (-C033 * yplus).exp())
        - ut
}

/// `D_WALL_LAW`: the derivative of the wall-law residual.
pub(crate) fn d_wall_law(ufric: f64, densit: f64, viscos: f64, dist: f64) -> f64 {
    let yplus = densit * ufric * dist / viscos;
    (1.0 + 0.4 * yplus).ln() / DKAPPA
        + (0.4 / DKAPPA) * yplus / (1.0 + 0.4 * yplus)
        + 7.8 * (1.0 - (-yplus / 11.0).exp() - (yplus / 11.0) * (NEG033 * yplus).exp())
        + 7.8 * (yplus / 11.0) * ((-yplus / 11.0).exp() - (NEG033 * yplus).exp() + C033 * yplus * (NEG033 * yplus).exp())
}

/// `SOLVE_UFRIC`: the friction velocity of tangential velocity `ut` at
/// distance `dist` (Newton on the wall law) and the last derivative.
/// `ROUGH` is unused by the Fortran; it stops when the derivative is zero.
pub(crate) fn solve_ufric(densit: f64, viscos: f64, dist: f64, ut: f64) -> Result<(f64, f64), String> {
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
pub(crate) fn kewall(ut: f64, dist: f64, viscos: f64, densit: f64) -> Result<[f64; 3], String> {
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
}
