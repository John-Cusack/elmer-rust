//! `LocalBoundaryMatrix` (IncompressibleNS.F90:1749) for the boundary terms
//! this crate ports: `Surface Traction i`, `Normal Surface Traction` /
//! `External Pressure` along the outward normal, and `Slip Coefficient i`;
//! and its `Wall Law` friction ([`incompressible_wall_law`]).
//!
//! The element integrals are those of `NavierStokesBoundary`, which
//! `elmer-physics-flow` already carries bit for bit, so this delegates to
//! `flow_boundary_local` with no mass flux; on p elements
//! [`incompressible_boundary_local_with`] integrates them over all the
//! boundary element's functions.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint, Quadrature};
use elmer_physics_flow::walls::{line_normal, solve_ufric};
use elmer_physics_flow::{flow_boundary_local, outward_normal, FlowBoundaryInput, FlowError};

use crate::error::IncompressibleError;

/// What `LocalBoundaryMatrix` reads for one boundary element, at its nodes.
pub struct IncompressibleBoundaryInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub dim: usize,
    /// `Surface Traction 1..3`.
    pub traction: &'a [[f64; 3]],
    /// `Normal Surface Traction`, else `External Pressure`.
    pub ext_pressure: &'a [f64],
    /// `Slip Coefficient 1..3`.
    pub slip: &'a [[f64; 3]],
    /// A point inside the parent element, orienting the normal outward.
    pub parent_center: Option<[f64; 3]>,
    pub np: Option<usize>,
    /// `Coordinate System = Axi Symmetric`: the measure is r ds
    /// ([`incompressible_boundary_local_with`] only).
    pub axisymmetric: bool,
    /// `Normal-Tangential Velocity` (or `Normal-Tangential <var>`): the
    /// slip coefficients and loads are given in the normal and tangent
    /// directions of the integration point's outward normal, assembled in
    /// Cartesian components for the framework's n-t rotation.
    pub normal_tangential: bool,
}

fn convert(e: FlowError) -> IncompressibleError {
    match e {
        FlowError::NodalLength { what, expected, got } => IncompressibleError::NodalLength { what, expected, got },
        FlowError::Basis(s) => IncompressibleError::Basis(s),
        FlowError::NoQuadrature(t) => IncompressibleError::NoQuadrature(t),
        FlowError::Unsupported(s) => IncompressibleError::Unsupported(s),
    }
}

/// The local boundary matrix and force vector of one boundary element.
pub fn incompressible_boundary_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &IncompressibleBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), IncompressibleError> {
    if inp.axisymmetric || inp.normal_tangential {
        let points = quad.gauss_points(inp.etype, inp.np);
        return incompressible_boundary_local_with(basis, &points, inp.xyz.len(), inp, out);
    }
    let zero = vec![0.0; inp.xyz.len()];
    let f = FlowBoundaryInput {
        etype: inp.etype,
        xyz: inp.xyz,
        dim: inp.dim,
        traction: inp.traction,
        ext_pressure: inp.ext_pressure,
        mass_flux: &zero,
        slip: inp.slip,
        parent_center: inp.parent_center,
        np: inp.np,
        normal_tangential: false,
        surface_tension: None,
    };
    flow_boundary_local(basis, quad, &f, out).map_err(convert)
}

/// [`incompressible_boundary_local`] for `nd >= n` basis functions (a p
/// boundary element: its nodes, then its edge and face functions) on the
/// given rule: `LocalBoundaryMatrix(Element, n, nd)`. The loads and slip are
/// interpolated with the nodal functions. `out` is resized to
/// `nd * (dim + 1)`.
pub fn incompressible_boundary_local_with(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &IncompressibleBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), IncompressibleError> {
    incompressible_boundary_local_sums(basis, points, nd, inp, out, None)
}

/// `Save Slip`'s sums of one boundary element at its `n` nodes: the largest
/// slip coefficient of the components and the weight, each against the
/// nodal functions and the rule's weights (no `detJ`, as in the Fortran).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SlipSums {
    pub slip: Vec<f64>,
    pub weight: Vec<f64>,
}

/// [`incompressible_boundary_local_with`], also filling `sums` when given.
pub fn incompressible_boundary_local_sums(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &IncompressibleBoundaryInput<'_>,
    out: &mut LocalSystem,
    mut sums: Option<&mut SlipSums>,
) -> Result<(), IncompressibleError> {
    let n = inp.xyz.len();
    if let Some(sm) = sums.as_deref_mut() {
        sm.slip = vec![0.0; n];
        sm.weight = vec![0.0; n];
    }
    let dim = inp.dim;
    let c = dim + 1;
    for (what, got) in [
        ("element nodes", inp.etype.n_nodes()),
        ("traction", inp.traction.len()),
        ("external pressure", inp.ext_pressure.len()),
        ("slip coefficient", inp.slip.len()),
    ] {
        if got != n {
            return Err(IncompressibleError::NodalLength { what, expected: n, got });
        }
    }
    if nd < n {
        return Err(IncompressibleError::Unsupported(format!("{nd} basis functions for {n} nodes")));
    }
    let m = nd * c;
    *out = LocalSystem::zeros(m);
    let has_normal_force = inp.ext_pressure.iter().any(|&p| p != 0.0);
    let has_slip = inp.slip.iter().any(|s| s.iter().any(|&x| x != 0.0));
    let has_force = has_normal_force || inp.traction.iter().any(|t| t.iter().any(|&x| x != 0.0));
    let nt = inp.normal_tangential;
    let parent_center = match (has_normal_force || nt, inp.parent_center) {
        (true, None) => {
            return Err(IncompressibleError::Unsupported(
                "a normal force or normal-tangential slip on a boundary element with no parent (normal orientation)"
                    .into(),
            ))
        }
        (_, pc) => pc,
    };
    if points.is_empty() {
        return Err(IncompressibleError::NoQuadrature(inp.etype.0));
    }
    let mut be = BasisEval::default();
    for qp in points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(IncompressibleError::Basis)?;
        if be.basis.len() < nd {
            return Err(IncompressibleError::Unsupported(format!("{} basis functions for {nd} dofs", be.basis.len())));
        }
        let phi = &be.basis[..nd];
        let mut s = be.det_j * qp.weight;
        if inp.axisymmetric {
            s *= (0..n).map(|k| phi[k] * inp.xyz[k][0]).sum::<f64>();
        }
        let mut force = [0.0; 3];
        for (i, f) in force.iter_mut().enumerate().take(dim) {
            *f = (0..n).map(|k| inp.traction[k][i] * phi[k]).sum();
        }
        if nt {
            // IncompressibleNS.F90:2085-2215: NormalVector( Element, Nodes,
            // u, v, .TRUE. ) at the point (no `Normal Vector` variable, which
            // the caller refuses); the pressure is the normal component of
            // the traction, and (Normal, Tangent, Tangent2) weight the slip
            // and the loads.
            let pc = parent_center.expect("checked above");
            let normal = outward_normal(inp.etype, inp.xyz, qp.uvw, pc).map_err(convert)?;
            if has_normal_force {
                force[0] += (0..n).map(|k| inp.ext_pressure[k] * phi[k]).sum::<f64>();
            }
            let (t1, t2) = if dim == 2 {
                ([normal[1], -normal[0], 0.0], [0.0; 3])
            } else {
                elmer_solver::tangent_directions(normal)
            };
            let dirs = [normal, t1, t2];
            if has_slip {
                for (i, vect) in dirs.iter().enumerate().take(dim) {
                    let slip: f64 = (0..n).map(|k| inp.slip[k][i] * phi[k]).sum();
                    for p in 0..nd {
                        for q in 0..nd {
                            for j in 0..dim {
                                for k in 0..dim {
                                    out.stiff[(p * c + j) * m + q * c + k] +=
                                        s * slip * phi[q] * phi[p] * vect[j] * vect[k];
                                }
                            }
                        }
                    }
                }
            }
            if let Some(sm) = sums.as_deref_mut() {
                slip_sums(sm, inp, phi, qp.weight, n, dim);
            }
            if has_force {
                for (i, vect) in dirs.iter().enumerate().take(dim) {
                    for q in 0..nd {
                        for j in 0..dim {
                            out.force[q * c + j] += s * phi[q] * force[i] * vect[j];
                        }
                    }
                }
            }
            continue;
        }
        if let Some(pc) = parent_center.filter(|_| has_normal_force) {
            let normal = outward_normal(inp.etype, inp.xyz, qp.uvw, pc).map_err(convert)?;
            let alpha: f64 = (0..n).map(|k| inp.ext_pressure[k] * phi[k]).sum();
            for i in 0..dim {
                force[i] += alpha * normal[i];
            }
        }
        if has_slip {
            for i in 0..dim {
                let slip: f64 = (0..n).map(|k| inp.slip[k][i] * phi[k]).sum();
                for p in 0..nd {
                    for q in 0..nd {
                        out.stiff[(p * c + i) * m + q * c + i] += s * slip * phi[q] * phi[p];
                    }
                }
            }
        }
        if let Some(sm) = sums.as_deref_mut() {
            slip_sums(sm, inp, phi, qp.weight, n, dim);
        }
        for q in 0..nd {
            for (i, f) in force.iter().enumerate().take(dim) {
                out.force[q * c + i] += s * phi[q] * f;
            }
        }
    }
    Ok(())
}

/// `Save Slip`'s sums at one point: `MAXVAL(SlipCoeff(1:dim))` and the
/// weight against the nodal functions.
fn slip_sums(sm: &mut SlipSums, inp: &IncompressibleBoundaryInput<'_>, phi: &[f64], w: f64, n: usize, dim: usize) {
    let max = (0..dim)
        .map(|i| (0..n).map(|k| inp.slip[k][i] * phi[k]).sum::<f64>())
        .fold(f64::MIN, f64::max);
    for k in 0..n {
        sm.slip[k] += phi[k] * w * max;
        sm.weight[k] += phi[k] * w;
    }
}

/// What the `Wall Law = True` branch of `LocalBoundaryMatrix` reads for one
/// boundary element (no `Slip Coefficient`, `Friction Linear Velocity`,
/// `Friction Normal Velocity Zero` or normal-tangential system).
pub struct WallLawInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub dim: usize,
    /// The velocity of the current iterate at the element's nodes
    /// (`ListGetElementVectorSolution`, `dofs = dim`).
    pub velocity: &'a [[f64; 3]],
    /// The parent's `Density` and `Viscosity` (`ListGetElementRealParent`).
    pub density: f64,
    pub viscosity: f64,
    /// `Boundary Layer Thickness`.
    pub thickness: f64,
}

/// `LocalBoundaryMatrix`'s `Wall Law` (IncompressibleNS.F90): at each point
/// the velocity less its normal component gives `ut`, `Solve_UFric` (Walls.F90)
/// its friction velocity `uf`, and `rho uf^2 / max(ut, 1e-9)` is the slip
/// coefficient of the components other than the normal's dominant one,
/// `s Slip Basis(q) Basis(p)` added to their diagonal blocks of `out`
/// (`nd * (dim + 1)` rows, as the boundary loads leave it). The normal is
/// `NormalVector`'s; its orientation does not change the result.
pub fn incompressible_wall_law(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &WallLawInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), IncompressibleError> {
    let n = inp.xyz.len();
    let dim = inp.dim;
    let c = dim + 1;
    let m = nd * c;
    for (what, got) in [("element nodes", inp.etype.n_nodes()), ("velocity", inp.velocity.len())] {
        if got != n {
            return Err(IncompressibleError::NodalLength { what, expected: n, got });
        }
    }
    if out.n != m || out.stiff.len() != m * m {
        return Err(IncompressibleError::Unsupported(format!("a {}-row boundary system for {m} dofs", out.n)));
    }
    if points.is_empty() {
        return Err(IncompressibleError::NoQuadrature(inp.etype.0));
    }
    let mut be = BasisEval::default();
    for qp in points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(IncompressibleError::Basis)?;
        if be.basis.len() < nd {
            return Err(IncompressibleError::Unsupported(format!("{} basis functions for {nd} dofs", be.basis.len())));
        }
        let phi = &be.basis[..nd];
        let s = be.det_j * qp.weight;
        let normal = line_normal(inp.etype, inp.xyz).map_err(convert)?;
        let mut norm_comp = 0;
        for i in 1..dim {
            if normal[i].abs() > normal[norm_comp].abs() {
                norm_comp = i;
            }
        }
        let mut velo = [0.0; 3];
        for (i, v) in velo.iter_mut().enumerate().take(dim) {
            *v = (0..n).fold(0.0, |acc, k| acc + phi[k] * inp.velocity[k][i]);
        }
        let un = (0..dim).fold(0.0, |acc, i| acc + normal[i] * velo[i]);
        for i in 0..dim {
            velo[i] -= un * normal[i];
        }
        // ut = MAX(wut0, SQRT(SUM(Velo**2))) with wut0 = 0 (no Friction
        // Linear Velocity), then MAX(ut, 1.0d-9).
        let ut = (0..dim).fold(0.0, |acc, i| acc + velo[i] * velo[i]).sqrt().max(1.0e-9);
        let (ufric, _) = solve_ufric(inp.density, inp.viscosity, inp.thickness, ut)
            .map_err(IncompressibleError::Unsupported)?;
        let slip = inp.density * (ufric * ufric) / ut;
        for p in 0..nd {
            for q in 0..nd {
                for i in 0..dim {
                    if i == norm_comp {
                        continue;
                    }
                    out.stiff[(p * c + i) * m + q * c + i] += s * slip * phi[q] * phi[p];
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nt_input<'a>(
        xyz: &'a [[f64; 3]],
        traction: &'a [[f64; 3]],
        pressure: &'a [f64],
        slip: &'a [[f64; 3]],
        normal_tangential: bool,
    ) -> IncompressibleBoundaryInput<'a> {
        IncompressibleBoundaryInput {
            etype: ElementType(202),
            xyz,
            dim: 2,
            traction,
            ext_pressure: pressure,
            slip,
            parent_center: Some([0.5, 0.5, 0.0]),
            np: None,
            axisymmetric: false,
            normal_tangential,
        }
    }

    /// On a wall along x the tangent is -x: the n-t slip coefficient 2 is
    /// the Cartesian slip coefficient 1, entry for entry, and the normal
    /// slip coefficient 1 the Cartesian 2.
    #[test]
    fn normal_tangential_slip_on_an_axis_wall_is_the_cartesian_one() {
        let xyz = [[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]];
        let zero = [[0.0; 3]; 2];
        let nt_slip = [[0.7, 2.0, 0.0], [0.9, 3.0, 0.0]];
        let xy_slip = [[2.0, 0.7, 0.0], [3.0, 0.9, 0.0]];
        let basis = elmer_fe::LagrangeBasis::new(2);
        let quad = elmer_fe::ElmerQuadrature;
        let mut nt = LocalSystem::zeros(6);
        let mut xy = LocalSystem::zeros(6);
        incompressible_boundary_local(&basis, &quad, &nt_input(&xyz, &zero, &[0.0; 2], &nt_slip, true), &mut nt).unwrap();
        incompressible_boundary_local(&basis, &quad, &nt_input(&xyz, &zero, &[0.0; 2], &xy_slip, false), &mut xy).unwrap();
        for (a, b) in nt.stiff.iter().zip(&xy.stiff) {
            assert_eq!(a.abs(), b.abs());
        }
        assert!(nt.stiff[0] > 0.0 && nt.stiff[7] > 0.0);
    }

    /// On a tilted wall each direction's block is `slip M d d^T`, and the
    /// pressure and traction act along the normal and the tangent.
    #[test]
    fn normal_tangential_terms_follow_the_directions() {
        let (c, s) = (0.6f64, 0.8f64);
        let xyz = [[0.0, 0.0, 0.0], [c, s, 0.0]];
        // Parent on the left of the wall: the outward normal is (s, -c).
        let parent = [-0.3, 0.6, 0.0];
        let slip = [[0.0, 1.5, 0.0], [0.0, 1.5, 0.0]];
        let traction = [[0.25, 0.5, 0.0], [0.25, 0.5, 0.0]];
        let pressure = [0.125, 0.125];
        let mut inp = nt_input(&xyz, &traction, &pressure, &slip, true);
        inp.parent_center = Some(parent);
        let basis = elmer_fe::LagrangeBasis::new(2);
        let mut out = LocalSystem::zeros(6);
        incompressible_boundary_local(&basis, &elmer_fe::ElmerQuadrature, &inp, &mut out).unwrap();
        let (n, t) = ([s, -c], [-c, -s]);
        // Length 1: the mass matrix of a linear segment is [1/3 1/6; 1/6 1/3].
        let mass = [[1.0 / 3.0, 1.0 / 6.0], [1.0 / 6.0, 1.0 / 3.0]];
        for p in 0..2 {
            for q in 0..2 {
                for j in 0..2 {
                    for k in 0..2 {
                        let got = out.stiff[(p * 3 + j) * 6 + q * 3 + k];
                        assert!((got - 1.5 * mass[p][q] * t[j] * t[k]).abs() < 1e-14);
                    }
                }
            }
        }
        // Traction (0.25 + 0.125) along n and 0.5 along t, integrated over
        // the half segment of each node.
        for q in 0..2 {
            for j in 0..2 {
                let want = 0.5 * (0.375 * n[j] + 0.5 * t[j]);
                assert!((out.force[q * 3 + j] - want).abs() < 1e-14);
            }
            assert_eq!(out.force[q * 3 + 2], 0.0);
        }
    }

    /// A wall along x: the velocity's y component is the normal one and is
    /// removed, the slip `rho uf^2 / ut` lands on the x rows only.
    #[test]
    fn wall_law_slips_the_tangential_component() {
        let xyz = [[1.0, 0.5, 0.0], [1.25, 0.5, 0.0]];
        let velocity = [[0.31, 0.02, 0.0], [0.47, -0.01, 0.0]];
        let (rho, mu, h) = (1.0, 1.0 / 19000.0, 0.05);
        let inp = WallLawInput { etype: ElementType(202), xyz: &xyz, dim: 2, velocity: &velocity, density: rho, viscosity: mu, thickness: h };
        let basis = elmer_fe::LagrangeBasis::new(2);
        let points = elmer_fe::ElmerQuadrature.gauss_points(ElementType(202), None);
        let mut out = LocalSystem::zeros(6);
        incompressible_wall_law(&basis, &points, 2, &inp, &mut out).unwrap();
        let mut want = [0.0; 4];
        let mut be = BasisEval::default();
        for qp in &points {
            basis.eval(ElementType(202), &xyz, qp.uvw, &mut be).unwrap();
            let ut = (be.basis[0] * velocity[0][0] + be.basis[1] * velocity[1][0]).abs();
            let (uf, _) = solve_ufric(rho, mu, h, ut).unwrap();
            let slip = rho * (uf * uf) / ut;
            for p in 0..2 {
                for q in 0..2 {
                    want[p * 2 + q] += be.det_j * qp.weight * slip * be.basis[q] * be.basis[p];
                }
            }
        }
        for r in 0..6 {
            for c in 0..6 {
                let v = out.stiff[r * 6 + c];
                if r % 3 == 0 && c % 3 == 0 {
                    assert_eq!(v, want[(r / 3) * 2 + c / 3]);
                    assert!(v > 0.0);
                } else {
                    assert_eq!(v, 0.0, "row {r} column {c}");
                }
            }
        }
        assert!(out.force.iter().all(|&f| f == 0.0));
    }
}
