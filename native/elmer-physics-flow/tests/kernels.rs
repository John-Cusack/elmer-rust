//! Kernel-level checks that do not need a pristine run: normal orientation,
//! the pressure stabilization block, and the Newton linearization's
//! consistency with Picard at the linearization point.

use elmer_core::{ElementType, LocalSystem};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_physics_flow::{flow_bulk_local, outward_normal, Discretization, FlowBulkInput, StabParams};

#[test]
fn normals_point_away_from_the_parent() {
    let bottom = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let n = outward_normal(ElementType(202), &bottom, [0.0; 3], [0.5, 0.5, 0.0]).unwrap();
    assert!((n[0]).abs() < 1e-15 && (n[1] + 1.0).abs() < 1e-15);
    let face = [[2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [2.0, 1.0, 1.0], [2.0, 0.0, 1.0]];
    let n = outward_normal(ElementType(404), &face, [0.3, -0.2, 0.0], [1.5, 0.5, 0.5]).unwrap();
    assert!((n[0] - 1.0).abs() < 1e-15 && n[1].abs() < 1e-15 && n[2].abs() < 1e-15);
}

fn triangle() -> Vec<[f64; 3]> {
    vec![[0.1, 0.0, 0.0], [1.0, 0.2, 0.0], [0.3, 0.9, 0.0]]
}

fn quad() -> Vec<[f64; 3]> {
    vec![[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [1.0, 1.1, 0.0], [-0.1, 0.9, 0.0]]
}

#[allow(clippy::too_many_arguments)]
fn input<'a>(
    etype: u16,
    xyz: &'a [[f64; 3]],
    velocity: &'a [[f64; 3]],
    load: &'a [[f64; 4]],
    props: &'a [f64],
    convect: bool,
    newton: bool,
    mk: f64,
) -> FlowBulkInput<'a> {
    let et = ElementType(etype);
    let (_, hk) = elmer_fe::stab_param(et, xyz, 2, false).unwrap();
    let stab = StabParams { hk, mk };
    FlowBulkInput {
        power_law: None,
        ke: None,
        spalart_allmaras: None,
        bubbles: false,
        porous: None,
        potential: None,
        thermal: false,
        etype: et,
        xyz,
        dim: 2,
        density: props,
        viscosity: props,
        velocity,
        mesh_velocity: None,
        load,
        convect,
        newton,
        stab,
        discretization: Discretization::default(),
        want_mass: false,
        np: None,
        omega: None,
    }
}

/// For P1 triangles without convection and with constant viscosity, the
/// pressure-pressure block is exactly the stabilization `Tau (grad q,
/// grad p)` with `Tau = mK hK^2 / (8 mu)`; with `mK = 0` (no `Mesh %
/// Stabilize`) it vanishes.
#[test]
fn pressure_block_is_tau_laplacian() {
    let xyz = triangle();
    let velocity = vec![[0.0; 3]; 3];
    let load = vec![[0.0; 4]; 3];
    let mu = vec![0.7; 3];
    let mut out = LocalSystem::zeros(0);
    let inp = input(303, &xyz, &velocity, &load, &mu, false, false, 1.0 / 3.0);
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();

    let StabParams { hk, mk } = inp.stab;
    let tau = mk * hk * hk / (8.0 * 0.7);
    let (a, b, c) = (xyz[0], xyz[1], xyz[2]);
    let det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
    let grads = [
        [(b[1] - c[1]) / det, (c[0] - b[0]) / det],
        [(c[1] - a[1]) / det, (a[0] - c[0]) / det],
        [(a[1] - b[1]) / det, (b[0] - a[0]) / det],
    ];
    let area = det.abs() / 2.0;
    for p in 0..3 {
        for q in 0..3 {
            let want = tau * area * (grads[p][0] * grads[q][0] + grads[p][1] * grads[q][1]);
            let got = out.stiff[(p * 3 + 2) * 9 + q * 3 + 2];
            assert!((got - want).abs() < 1e-14 * want.abs().max(1.0), "({p},{q}): {got} vs {want}");
        }
    }

    let inp = input(303, &xyz, &velocity, &load, &mu, false, false, 0.0);
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();
    for p in 0..3 {
        for q in 0..3 {
            assert_eq!(out.stiff[(p * 3 + 2) * 9 + q * 3 + 2], 0.0);
        }
    }
}

/// Newton adds `rho (grad u_k) delta u` to the matrix and `rho (grad u_k) u_k`
/// to the force, in the Galerkin and in the stabilization terms, so at the
/// linearization point `A_newton u_k - f_newton = A_picard u_k - f_picard`.
#[test]
fn newton_residual_equals_picard_residual_at_the_iterate() {
    for (etype, xyz) in [(303u16, triangle()), (404, quad())] {
        let n = xyz.len();
        let velocity: Vec<[f64; 3]> = (0..n)
            .map(|k| [0.3 + 0.7 * k as f64, -0.4 + 0.5 * (k * k) as f64, 0.0])
            .collect();
        let pressure: Vec<f64> = (0..n).map(|k| 1.0 - 0.3 * k as f64).collect();
        let load: Vec<[f64; 4]> = (0..n).map(|k| [0.5, -1.0 + k as f64, 0.0, 0.0]).collect();
        let props: Vec<f64> = (0..n).map(|k| 0.05 + 0.01 * k as f64).collect();
        let x: Vec<f64> = (0..n)
            .flat_map(|k| [velocity[k][0], velocity[k][1], pressure[k]])
            .collect();
        let residual = |newton: bool| {
            let mut out = LocalSystem::zeros(0);
            let inp = input(etype, &xyz, &velocity, &load, &props, true, newton, 1.0 / 3.0);
            flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();
            let nd = out.n;
            (0..nd)
                .map(|r| (0..nd).map(|c| out.stiff[r * nd + c] * x[c]).sum::<f64>() - out.force[r])
                .collect::<Vec<f64>>()
        };
        let (rn, rp) = (residual(true), residual(false));
        let scale = rp.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for (a, b) in rn.iter().zip(&rp) {
            assert!((a - b).abs() < 1e-12 * scale, "{etype}: {a} vs {b}");
        }
    }
}

/// `Viscosity Model = ke` with uniform `K` and `eps`: the element sees the
/// constant viscosity `mu + Cmu rho K^2 / eps` (v2-f: `mu + Cmu rho V2
/// max(K / eps, CT sqrt(mu / rho / eps))`).
#[test]
fn ke_viscosity_is_the_turbulent_constant() {
    let xyz = quad();
    let velocity = vec![[0.3, -0.1, 0.0], [0.5, 0.2, 0.0], [0.1, 0.4, 0.0], [-0.2, 0.1, 0.0]];
    let load = vec![[0.0; 4]; 4];
    let props = vec![1.5; 4];
    let (k, e, v2) = (vec![0.8; 4], vec![0.05; 4], vec![0.3; 4]);
    for v2f in [None, Some(6.0)] {
        let cmu = if v2f.is_some() { 0.22 } else { 0.09 };
        let mut inp = input(404, &xyz, &velocity, &load, &props, true, false, 0.0);
        inp.ke = Some(elmer_physics_flow::KeViscosity {
            kinetic_energy: &k,
            dissipation: &e,
            v2f: v2f.map(|ct| (v2.as_slice(), ct)),
            cmu,
        });
        let mut out = LocalSystem::zeros(0);
        flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();

        let mu_t = match v2f {
            Some(ct) => 1.5 + cmu * 1.5 * 0.3 * (0.8f64 / 0.05).max(ct * (1.5f64 / 1.5 / 0.05).sqrt()),
            None => 1.5 + cmu * 1.5 * 0.8 * 0.8 / 0.05,
        };
        let mu = vec![mu_t; 4];
        let mut want = LocalSystem::zeros(0);
        let mut plain = input(404, &xyz, &velocity, &load, &props, true, false, 0.0);
        plain.viscosity = &mu;
        flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &plain, &mut want).unwrap();
        for (a, b) in out.stiff.iter().zip(&want.stiff) {
            assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "v2f {v2f:?}: {a} vs {b}");
        }
    }
}

/// `Viscosity Model = spalart-allmaras` with a uniform turbulent viscosity:
/// the element sees the constant `mu + T rho Xi^3 / (Xi^3 + 7.1^3)`, `Xi =
/// T rho / mu`.
#[test]
fn spalart_allmaras_viscosity_is_the_turbulent_constant() {
    use elmer_physics_flow::spalart_allmaras_viscosity;
    // 7.1_dp**3 folds to the correctly rounded cube.
    assert_eq!(7.1f64 * 7.1 * 7.1, 357.91099999999994);
    // Xi = 7.1: half of T rho is added.
    assert!((spalart_allmaras_viscosity(1.0, 1.0, 7.1) - (1.0 + 7.1 * 0.5)).abs() < 1e-15);
    assert_eq!(spalart_allmaras_viscosity(2.0, 3.0, 0.0), 2.0);

    let xyz = quad();
    let velocity = vec![[0.3, -0.1, 0.0], [0.5, 0.2, 0.0], [0.1, 0.4, 0.0], [-0.2, 0.1, 0.0]];
    let load = vec![[0.0; 4]; 4];
    let props = vec![1.5; 4];
    let tv = vec![20.0; 4];
    let mut inp = input(404, &xyz, &velocity, &load, &props, true, false, 0.0);
    inp.spalart_allmaras = Some(&tv);
    let mut out = LocalSystem::zeros(0);
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();

    let xi = 20.0 * 1.5 / 1.5f64;
    let mu = vec![1.5 + 20.0 * 1.5 * xi.powi(3) / (xi.powi(3) + 7.1f64.powi(3)); 4];
    let mut want = LocalSystem::zeros(0);
    let mut plain = input(404, &xyz, &velocity, &load, &props, true, false, 0.0);
    plain.viscosity = &mu;
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &plain, &mut want).unwrap();
    for (a, b) in out.stiff.iter().zip(&want.stiff) {
        assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} vs {b}");
    }
}
