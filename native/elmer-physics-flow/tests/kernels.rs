//! Kernel-level checks that do not need a pristine run: normal orientation,
//! the pressure stabilization block, and the Newton linearization's
//! consistency with Picard at the linearization point.

use elmer_core::{ElementType, LocalSystem};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_physics_flow::{
    flow_bulk_local, outward_normal, Discretization, FlowBulkInput, PressureDependent, PseudoCompressible, StabParams,
};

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
        sst: None,
        bubbles: false,
        p_bubbles: 0,
        porous: None,
        potential: None,
        lorentz: None,
        pseudo: None,
        thermal: false,
        pressure_dependent: None,
        p2p1: false,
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

/// Artificial compressibility adds `rho c` times the pressure mass matrix
/// to the continuity rows and that times the reference pressure to the load
/// (NavierStokes.F90:960, 1223); at the reference pressure the two cancel.
#[test]
fn artificial_compressibility_relaxes_to_the_reference_pressure() {
    let xyz = triangle();
    let velocity = vec![[0.0; 3]; 3];
    let load = vec![[0.0; 4]; 3];
    let rho = vec![2.0; 3];
    let (pressure, comp) = ([3.0, -1.0, 0.5], [0.25; 3]);
    let mut out = LocalSystem::zeros(0);
    let mut inp = input(303, &xyz, &velocity, &load, &rho, true, false, 0.0);
    inp.pseudo = Some(PseudoCompressible { pressure: &pressure, compressibility: &comp });
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();
    let area = 0.5 * ((0.9 * 0.9) - (0.2 * 0.2));
    for p in 0..3 {
        let mut ap = 0.0;
        for q in 0..3 {
            let m = area / if p == q { 6.0 } else { 12.0 };
            let got = out.stiff[(p * 3 + 2) * 9 + q * 3 + 2];
            assert!((got - 2.0 * 0.25 * m).abs() < 1e-14, "({p},{q}): {got}");
            ap += got * pressure[q];
        }
        assert!((out.force[p * 3 + 2] - ap).abs() < 1e-14);
        assert_eq!(&out.force[p * 3..p * 3 + 2], &[0.0, 0.0]);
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

/// `Viscosity Model = sst k-omega` (MaterialModels' TurbulentViscosityVec
/// with one point, as EffectiveViscosity calls it) bit for bit against the
/// gfortran -O3 build of its arithmetic, scalar TANH: F2 strictly inside
/// (0, 1) with either side of the limiter's MAX, and F2 = 1. Each row is
/// the basis, nodal K, omega and wall distance, the 3x3 velocity gradient,
/// the viscosity, the density and the effective viscosity.
#[test]
fn sst_viscosity_matches_the_release_build() {
    use elmer_physics_flow::{sst_viscosity, SstViscosity};
    let rows: [[u64; 24]; 3] = [
        [
            0x3FC48CA1CADC83E5, 0x3FDA77407EE14C92, 0x3FDB426E9BB0717C, 0x3F31F7F95501CD6C, 0x3F28AC1BA8FE7A51, 0x3F01FD8DB85FB7D4,
            0x4005383098AF7DBF, 0x4040CEA4AE11AA15, 0x4054F3F7C06110E9, 0x3F7140DA2859D6FB, 0x3F60E04AE4FD20E9, 0x3F9AA4FA64775615,
            0xC0216AB5A0AFAA07, 0xC03E5F382414F4E2, 0x0000000000000000, 0x400D559CFD3F4195, 0xC01FB0F2F919EC6C, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x3EF862AF5DAF20B8, 0x3FFC087E62013BFC, 0x3EFC7D5AC0E09420,
        ],
        [
            0x3FC443382969FBAB, 0x3FE944F2EB4F43D5, 0x3FAAA3F0A563D400, 0x3F2C636591F6EBF9, 0x3F10719DB79F5170, 0x3F091177E4AF24F1,
            0x3FCB1F178F0AE979, 0x404DA36806097E46, 0x4022CFDEBD1A8389, 0x3F5924C58EA89D4F, 0x3F9B91AB6DE762E8, 0x3F8FAC8154C60500,
            0x402051CBC632383D, 0x4016B6FFC0DF84EF, 0x0000000000000000, 0x40120D7603DDAAD2, 0xC004A9985DC71867, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x3EF862AF5DAF20B8, 0x4000EF0332F3D3B0, 0x3EFC6EC734197CE0,
        ],
        [
            0x3FD941A505B227F3, 0x3FD6C668EA2F5089, 0x3FCFEFE4203D0F06, 0x3EE971A9F4AEDDC5, 0x3EDE10BD1210754A, 0x3ED51FDF3F0A95A9,
            0x3FDD11A943D9769A, 0x40057E2C34EB6FE2, 0x4020D31DE6DE362D, 0x3F72DB881BB7979F, 0x3F7FD6F460E45D3A, 0x3F87659C149DDBC2,
            0x401A185AD7CF5468, 0x40493425467665B8, 0x0000000000000000, 0xC002F022233C5445, 0x401FB309752B9818, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x3EF862AF5DAF20B8, 0x3FFF6C6203A8E274, 0x3EF87EAD2673996B,
        ],
    ];
    for r in rows {
        let v = r.map(f64::from_bits);
        let mut g = [[0.0; 3]; 3];
        for (i, gi) in g.iter_mut().enumerate() {
            gi.copy_from_slice(&v[12 + 3 * i..15 + 3 * i]);
        }
        let sst = SstViscosity { kinetic_energy: &v[3..6], dissipation: &v[6..9], wall_distance: &v[9..12] };
        assert_eq!(sst_viscosity(&sst, &v[0..3], &g, v[21], v[22]).to_bits(), r[23]);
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

/// P2/P1 on a 408 element: the pressure lives on the four corners only. The
/// mid-edge pressures are decoupled with a unit diagonal and a zero load,
/// there is no pressure-pressure (stabilization) block, a constant pressure
/// gives the momentum equations no net force, and a constant velocity
/// satisfies the continuity rows.
#[test]
fn p2p1_pressure_on_the_corners() {
    let c4 = quad();
    let mid = |a: [f64; 3], b: [f64; 3]| [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, 0.0];
    let mut xyz = c4.clone();
    for k in 0..4 {
        xyz.push(mid(c4[k], c4[(k + 1) % 4]));
    }
    let velocity = vec![[0.3, -0.2, 0.0]; 8];
    let load = vec![[0.5, -1.0, 0.0, 0.0]; 8];
    let mu = vec![0.7; 8];
    let mut out = LocalSystem::zeros(0);
    let mut inp = input(408, &xyz, &velocity, &load, &mu, false, false, 1.0 / 3.0);
    inp.p2p1 = true;
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();
    let nd = 24;
    let at = |p: usize, i: usize| p * 3 + i;
    for p in 4..8 {
        let r = at(p, 2);
        for k in 0..nd {
            let want = if k == r { 1.0 } else { 0.0 };
            assert_eq!(out.stiff[r * nd + k], want);
            assert_eq!(out.stiff[k * nd + r], want);
        }
        assert_eq!(out.force[r], 0.0);
    }
    for p in 0..4 {
        for q in 0..4 {
            assert_eq!(out.stiff[at(p, 2) * nd + at(q, 2)], 0.0);
        }
    }
    for i in 0..2 {
        let net: f64 = (0..8).flat_map(|p| (0..4).map(move |q| (p, q))).map(|(p, q)| out.stiff[at(p, i) * nd + at(q, 2)]).sum();
        assert!(net.abs() < 1e-13, "momentum {i}: {net}");
    }
    for p in 0..4 {
        let div: f64 = (0..8).map(|q| out.stiff[at(p, 2) * nd + at(q, 0)] * 0.3 - out.stiff[at(p, 2) * nd + at(q, 1)] * 0.2).sum();
        assert!(div.abs() < 1e-13, "continuity {p}: {div}");
    }
}

/// `Compressibility Model = pressure dependent` on legacy bubbles: the
/// pressure mass is `drho/dp` times the velocity mass over `rho` (both
/// `Basis(q) Basis(p)`), and at rest under a uniform pressure the
/// `drho/dp` continuity terms vanish, leaving the pressure block empty.
#[test]
fn pressure_dependent_mass_is_drhodp() {
    let xyz = quad();
    let velocity = vec![[0.0; 3]; 4];
    let load = vec![[0.0; 4]; 4];
    let rho = vec![1.3; 4];
    let pressure = vec![2.0e4; 4];
    let drhodp = vec![4.0e-6; 4];
    let mut inp = input(404, &xyz, &velocity, &load, &rho, true, false, 0.0);
    inp.bubbles = true;
    inp.want_mass = true;
    inp.pressure_dependent = Some(PressureDependent { pressure: &pressure, drhodp: &drhodp });
    let mut out = LocalSystem::zeros(0);
    flow_bulk_local(&LagrangeBasis::new(2), &ElmerQuadrature, &inp, &mut out).unwrap();
    let nd = out.n;
    assert_eq!(nd, 8 * 3);
    let m = out.mass.as_ref().unwrap();
    for p in 0..8 {
        for q in 0..8 {
            let mu = m[(p * 3) * nd + q * 3];
            let mp = m[(p * 3 + 2) * nd + q * 3 + 2];
            assert!((mp - 4.0e-6 / 1.3 * mu).abs() < 1e-14 * mu.abs().max(1e-12), "({p},{q}): {mp} vs {mu}");
            assert_eq!(out.stiff[(p * 3 + 2) * nd + q * 3 + 2], 0.0);
        }
    }
}
