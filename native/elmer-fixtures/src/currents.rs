// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/tests/mgdyn_anisotropic_cond, mgdyn_lamstack_lowfreq_transient), LGPL-2.1-or-later.
//! The `currents.f90` source current densities of the toroidal coil tests,
//! `Current Density 1..3 = Variable Coordinate 1, Coordinate 2, Coordinate
//! 3, time`: the coil current `I = 2 sin(omega t)` of 100 turns spread over
//! the coil's cross-section around the circle `r = r0 = 45 mm` in the `xz`
//! plane. `mgdyn_anisotropic_cond` (module `ToroidCurrents1`) runs at 50 Hz,
//! `mgdyn_lamstack_lowfreq_transient` (`ToroidCurrents2`) at 500 Hz.

use std::f64::consts::PI;
use std::sync::Arc;

use elmer_expr::Udf;

/// `rho(r, r0, y)`.
fn rho(r: f64, r0: f64, y: f64) -> f64 {
    ((r - r0) * (r - r0) + y * y).sqrt()
}

/// `turns * I / (2*pi*(rho2-rho1)*r)`, the common factor of
/// `currentInToroidR` and `currentInToroidY`.
fn amplitude(r: f64, r0: f64, y: f64, turns: f64, i: f64) -> f64 {
    let rho1 = rho(8e-3, r0, y);
    let rho2 = rho(10e-3, r0, y);
    turns * i / (2.0 * PI * (rho2 - rho1) * r)
}

/// `currentInToroidR(r, r0, y, turns, I)`.
fn current_r(r: f64, r0: f64, y: f64, turns: f64, i: f64) -> f64 {
    amplitude(r, r0, y, turns, i) * (-y / rho(r, r0, y))
}

/// `currentInToroidY(r, r0, y, turns, I)`.
fn current_y(r: f64, r0: f64, y: f64, turns: f64, i: f64) -> f64 {
    amplitude(r, r0, y, turns, i) * ((r - r0) / rho(r, r0, y))
}

/// Which of `currdens1`, `currdens2`, `currdens3`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Component {
    /// `currentInToroidR * sin(theta)`.
    X,
    /// `currentInToroidY`.
    Y,
    /// `currentInToroidR * cos(theta)`.
    Z,
}

/// `FUNCTION currdens<k>(model, n, args)` at the frequency `f` (Hz) of the
/// case's module: `args = (x, y, z, t)`.
pub fn currdens(f: f64, c: Component) -> Udf {
    Udf::Node(Arc::new(move |_, args| value(f, c, args[0], args[1], args[2], args[3])))
}

fn value(f: f64, c: Component, x: f64, y: f64, z: f64, t: f64) -> f64 {
    let r0 = 45e-3;
    let turns = 100.0;
    let omega = 2.0 * PI * f;
    let i = 2.0 * (omega * t).sin();
    let r = (x * x + z * z).sqrt();
    let theta = x.atan2(z);
    match c {
        Component::X => current_r(r, r0, y, turns, i) * theta.sin(),
        Component::Y => current_y(r, r0, y, turns, i),
        Component::Z => current_r(r, r0, y, turns, i) * theta.cos(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// On the coil's mid-circle (`r = r0`, `y` above it) the current runs
    /// along `-y/rho` radially only: no `y` component.
    #[test]
    fn the_current_is_radial_straight_above_the_mid_circle() {
        let t = 1.0 / 400.0;
        let (x, z) = (45e-3 * 0.6, 45e-3 * 0.8);
        assert_eq!(value(50.0, Component::Y, x, 9e-3, z, t), 0.0);
        let cx = value(50.0, Component::X, x, 9e-3, z, t);
        let cz = value(50.0, Component::Z, x, 9e-3, z, t);
        assert!((cx / cz - 0.75).abs() < 1e-12);
    }
}
