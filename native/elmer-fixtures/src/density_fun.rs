//! `CompressIdealGas2`: `DensityFun.F90`, the ideal gas density and its
//! pressure derivative about a reference state, of the pressure deviation
//! `dpres` (`Density = Variable "pressure"; Real Procedure "DensityFun"
//! "GasDensity"`, `drho/dp` likewise with `GasDrhodp`).
//!
//! Both read, at their first call (`SAVE Visited`), `Specific Heat Ratio`,
//! `Equilibrium Density` and `Equilibrium Pressure` of a material:
//! `GasDensity` that of the mesh's first element, `GasDrhodp` that of the
//! element being evaluated (`GetMaterial()`). The values are taken here, when
//! the functions are installed, from the first element's material; the case
//! has a single material.

use std::sync::Arc;

use elmer_core::{ElemId, MeshView, Params};
use elmer_expr::Udf;
use elmer_solver::Simulation;

/// The `SAVE`d constants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GasState {
    /// `Ratio`.
    pub ratio: f64,
    /// `Rho0`.
    pub rho0: f64,
    /// `Pres0`.
    pub pres0: f64,
}

impl GasState {
    /// `rho = Rho0 * ( dpres/pres0 + 1 )**InvRatio`.
    pub fn density(&self, dpres: f64) -> f64 {
        let inv_ratio = 1.0 / self.ratio;
        self.rho0 * (dpres / self.pres0 + 1.0).powf(inv_ratio)
    }

    /// `drhodp = Coeff * (dpres+pres0)**(InvRatio-1)`, `Coeff = Rho0 / (
    /// Ratio * Pres0**InvRatio )`.
    pub fn drhodp(&self, dpres: f64) -> f64 {
        let inv_ratio = 1.0 / self.ratio;
        let coeff = self.rho0 / (self.ratio * self.pres0.powf(inv_ratio));
        coeff * (dpres + self.pres0).powf(inv_ratio - 1.0)
    }
}

/// `ListGetCReal` of the first element's material (zero when missing).
fn gas_state(sim: &Simulation, mesh: &dyn MeshView) -> GasState {
    let model = &sim.model;
    let material = (mesh.n_bulk() > 0)
        .then(|| model.body_of_tag(mesh.element(ElemId(0)).tag))
        .flatten()
        .and_then(|b| model.bodies.get(b - 1))
        .and_then(|b| b.integer("material"))
        .filter(|&m| m >= 1)
        .and_then(|m| model.materials.get(m as usize - 1));
    let get = |k: &str| material.and_then(|m| sim.creal(m, k, mesh).ok().flatten()).unwrap_or(0.0);
    GasState {
        ratio: get("specific heat ratio"),
        rho0: get("equilibrium density"),
        pres0: get("equilibrium pressure"),
    }
}

/// `FUNCTION GasDensity( Model, n, dpres )`.
pub fn gas_density(sim: &Simulation, mesh: &dyn MeshView) -> Udf {
    let g = gas_state(sim, mesh);
    Udf::Node(Arc::new(move |_, t| g.density(t[0])))
}

/// `FUNCTION GasDrhodp( Model, n, dpres )`.
pub fn gas_drhodp(sim: &Simulation, mesh: &dyn MeshView) -> Udf {
    let g = gas_state(sim, mesh);
    Udf::Node(Arc::new(move |_, t| g.drhodp(t[0])))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// At the reference state the density is `Rho0` and `drho/dp` is
    /// `Rho0 / (Ratio Pres0)`; `drho/dp` is the derivative of the density.
    #[test]
    fn drhodp_is_the_derivative_of_the_density() {
        let g = GasState { ratio: 5.0 / 3.0, rho0: 1.0, pres0: 1.0e5 };
        assert!((g.density(0.0) - 1.0).abs() < 1e-15);
        assert!((g.drhodp(0.0) - 1.0 / (g.ratio * g.pres0)).abs() < 1e-18);
        let (p, h) = (2.0e4, 1.0);
        let fd = (g.density(p + h) - g.density(p - h)) / (2.0 * h);
        assert!((fd - g.drhodp(p)).abs() < 1e-9 * g.drhodp(p));
    }
}
