//! `LorentzForce` and `ComputeLorentz` (Differentials.F90:61-275): the
//! Lorentz force `J x B` of the `Magnetic Field` that `MagneticSolve`
//! solves, `J = curl(B / mu)`, at a point of an element, with `B` the
//! solved field plus the material's `Applied Magnetic Field`. FlowSolve
//! adds it to the momentum load (NavierStokes.F90:476,
//! NavierStokesCylindrical.F90:341) and `MagneticSolve` evaluates it at
//! the element nodes (`LorentzForceNodal`).
//!
//! Ported: Cartesian and `Cylindric Symmetric` coordinates, the latter
//! without `SI_UNITS` (the azimuthal force is divided by `r`, and is zero
//! on the axis). `Magnetic Flux Density` fields are refused by the callers.

/// What `LorentzForce` reads at the element nodes.
#[derive(Clone, Copy, Debug)]
pub struct LorentzNodal<'a> {
    /// `Magnetic Field 1..3` at the nodes; empty when the field is missing
    /// or does not cover the element (`LorentzForce` returns zero).
    pub field: &'a [[f64; 3]],
    /// `Applied Magnetic Field 1..3` of the element's material.
    pub applied: &'a [[f64; 3]],
    /// `Magnetic Permeability` of the element's material.
    pub permeability: &'a [f64],
}

/// `LorentzForce(Element, Nodes, u, v, w, n)` from the basis `phi`, its
/// gradient `dphi` and node coordinates `xyz` at the point:
/// `ComputeLorentz` in Cartesian coordinates, or in `Cylindric Symmetric`
/// ones when `cylindric`.
pub fn lorentz_force(l: &LorentzNodal<'_>, phi: &[f64], dphi: &[[f64; 3]], xyz: &[[f64; 3]], cylindric: bool) -> [f64; 3] {
    let n = l.field.len();
    if n == 0 {
        return [0.0; 3];
    }
    let mut b = [0.0; 3];
    for (c, bc) in b.iter_mut().enumerate() {
        *bc = (0..n).fold(0.0, |acc, k| acc + phi[k] * l.field[k][c]);
    }
    for (c, bc) in b.iter_mut().enumerate() {
        *bc += (0..n).fold(0.0, |acc, k| acc + phi[k] * l.applied[k][c]);
    }
    // dHdx(c, i) = SUM(dBasisdx(1:n,i) * M_c / Permeability(1:n)).
    let mut dhdx = [[0.0; 3]; 3];
    for i in 0..3 {
        for (c, row) in dhdx.iter_mut().enumerate() {
            row[i] = (0..n).fold(0.0, |acc, k| acc + dphi[k][i] * l.field[k][c] / l.permeability[k]);
        }
    }
    if !cylindric {
        let ji = [dhdx[2][1] - dhdx[1][2], dhdx[0][2] - dhdx[2][0], dhdx[1][0] - dhdx[0][1]];
        return [ji[1] * b[2] - ji[2] * b[1], ji[2] * b[0] - ji[0] * b[2], ji[0] * b[1] - ji[1] * b[0]];
    }
    // CoordinateSystemInfo of Cylindric Symmetric: SqrtMetric = r = x.
    let r = (0..n).fold(0.0, |acc, k| acc + xyz[k][0] * phi[k]);
    let mu = (0..n).fold(0.0, |acc, k| acc + l.permeability[k] * phi[k]);
    let mut ji = [-dhdx[2][1], dhdx[2][0], dhdx[0][1] - dhdx[1][0]];
    if r > 1.0e-10 {
        ji[1] += b[2] / (r * mu);
    } else {
        ji[1] += ji[1];
    }
    let lf3 = if r > 1.0e-10 { (ji[1] * b[0] - ji[0] * b[1]) / r } else { 0.0 };
    [ji[2] * b[1] - ji[1] * b[2], ji[0] * b[2] - ji[2] * b[0], lf3]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A uniform applied field `B = (0, B0, 0)` and a solved `B_x = a y`
    /// (mu = 1): `J = curl B = (0, 0, -a)`, `J x B = (a B0', ...)` with
    /// `B' = B0 + (a y, 0, 0)`.
    #[test]
    fn cartesian_force_is_curl_b_cross_b() {
        let a = 2.0;
        let y = 0.25;
        let phi = [1.0];
        let dphi = [[0.0, 1.0, 0.0]];
        // One "node" whose basis gradient in y is 1 and value a*y/1 at the
        // point: dHdx(1,2) = a.
        let field = [[a, 0.0, 0.0]];
        let applied = [[a * y - a, 3.0, 0.0]];
        let l = LorentzNodal { field: &field, applied: &applied, permeability: &[1.0] };
        let f = lorentz_force(&l, &phi, &dphi, &[[0.0; 3]], false);
        // B = (a y, 3, 0), J = (0, 0, -a): J x B = (a * 3, -(-a) * a y ... ).
        let bv = [a * y, 3.0, 0.0];
        let j = [0.0, 0.0, -a];
        let want = [j[1] * bv[2] - j[2] * bv[1], j[2] * bv[0] - j[0] * bv[2], j[0] * bv[1] - j[1] * bv[0]];
        assert_eq!(f, want);
        let none = LorentzNodal { field: &[], applied: &applied, permeability: &[1.0] };
        assert_eq!(lorentz_force(&none, &phi, &dphi, &[[0.0; 3]], false), [0.0; 3]);
    }

    /// On the axis (r = 0) the cylindric azimuthal force vanishes and the
    /// `B_phi / (r mu)` term is replaced by doubling.
    #[test]
    fn cylindric_axis() {
        let phi = [1.0];
        let dphi = [[0.5, 0.0, 0.0]];
        let field = [[0.0, 1.0, 2.0]];
        let applied = [[0.0; 3]];
        let l = LorentzNodal { field: &field, applied: &applied, permeability: &[1.0] };
        let f = lorentz_force(&l, &phi, &dphi, &[[0.0; 3]], true);
        // dHdx(3,1) = 1, Ji = (0, 2, -dHdx(2,1) = -0.5).
        assert_eq!(f, [-0.5 * 1.0 - 2.0 * 2.0, 0.0 * 2.0 + 0.5 * 0.0, 0.0]);
        let f = lorentz_force(&l, &phi, &dphi, &[[2.0, 0.0, 0.0]], true);
        // Ji(2) = 1 + 2 / 2 = 2, LF3 = (2 * 0 - 0 * 1) / 2.
        assert_eq!(f, [-0.5 * 1.0 - 2.0 * 2.0, 0.0 * 2.0 + 0.5 * 0.0, 0.0]);
    }
}
