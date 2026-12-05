//! The element kernels of `HydrostaticNSSolver` (HydrostaticNS.F90) on a
//! unit cube: the glen viscosity, `LocalBulkMatrix`, `LocalBoundaryMatrix`
//! and `LocalDuz`.

use elmer_core::{ElementType, LocalSystem, Quadrature};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_physics_incompressible::hydrostatic::{
    hydrostatic_boundary_local, hydrostatic_bulk_local, hydrostatic_defaults, local_duz, BcValue, HydroBoundaryInput,
    HydroBulkInput, HydroGlen,
};

const BRICK: ElementType = ElementType(808);
const QUAD: ElementType = ElementType(404);

fn cube() -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
}

const GLEN: HydroGlen = HydroGlen { exponent: 3.0, critical: Some(1.0e-10), arrhenius: 100.0 };

#[test]
fn glen_clamps_at_the_critical_rate() {
    // ss = 0: s takes c3 = 1e-20 and the derivative is zero there.
    let (mu, der) = GLEN.at(0.0);
    assert_eq!(mu, 0.5 * 100f64.powf(-1.0 / 3.0) * 1.0e-20f64.powf(((1.0 / 3.0) - 1.0) / 2.0));
    assert_eq!(der, 0.0);
    let (mu, der) = GLEN.at(4.0);
    assert_eq!(mu, 0.5 * 100f64.powf(-1.0 / 3.0));
    assert!(der < 0.0);
}

#[test]
fn bulk_matrix_is_symmetric_and_loads_the_x_component() {
    let xyz = cube();
    let velocity = vec![[0.0; 2]; 8];
    let height = vec![1.0; 8];
    let inp = HydroBulkInput {
        etype: BRICK,
        xyz: &xyz,
        density: 2.0,
        specific_load: false,
        load: [Some(3.0), None, None],
        glen: GLEN,
        velocity: &velocity,
        height: &height,
        newton: false,
    };
    let points = ElmerQuadrature.gauss_points(BRICK, None);
    let mut out = LocalSystem::zeros(0);
    let means = hydrostatic_bulk_local(&LagrangeBasis::new(3), &points, &inp, &mut out).unwrap();
    assert_eq!(out.n, 16);
    assert_eq!(means.shear_rate, 0.0);
    assert_eq!(means.viscosity, GLEN.at(0.0).0);
    for r in 0..16 {
        for c in 0..16 {
            let (a, b) = (out.stiff[r * 16 + c], out.stiff[c * 16 + r]);
            assert!((a - b).abs() <= 1e-12 * a.abs().max(1.0), "({r},{c}) {a} {b}");
        }
    }
    // rho f integrates to rho f |V| / 8 per node, nothing in y.
    for p in 0..8 {
        assert!((out.force[2 * p] - 0.75).abs() < 1e-14);
        assert_eq!(out.force[2 * p + 1], 0.0);
    }
}

#[test]
fn boundary_adds_slip_on_the_diagonal_blocks_only() {
    let xyz = cube()[..4].to_vec();
    let none: [Option<BcValue>; 3] = Default::default();
    let slip = [Some(BcValue::Constant(2.0)), Some(BcValue::Nodal(vec![1.0; 4])), None];
    let points = ElmerQuadrature.gauss_points(QUAD, None);
    let mut out = LocalSystem::zeros(0);
    let basis = LagrangeBasis::new(3);
    let inp = HydroBoundaryInput { etype: QUAD, xyz: &xyz, traction: &none, slip: &none };
    assert!(!hydrostatic_boundary_local(&basis, &points, &inp, &mut out).unwrap());
    let inp = HydroBoundaryInput { etype: QUAD, xyz: &xyz, traction: &none, slip: &slip };
    assert!(hydrostatic_boundary_local(&basis, &points, &inp, &mut out).unwrap());
    let (mut sx, mut sy) = (0.0, 0.0);
    for r in 0..8 {
        for c in 0..8 {
            let v = out.stiff[r * 8 + c];
            match (r % 2, c % 2) {
                (0, 0) => sx += v,
                (1, 1) => sy += v,
                _ => assert_eq!(v, 0.0),
            }
        }
    }
    // The mass of the unit square times the coefficient.
    assert!((sx - 2.0).abs() < 1e-14 && (sy - 1.0).abs() < 1e-14, "{sx} {sy}");
}

#[test]
fn duz_is_minus_the_horizontal_divergence() {
    let xyz = cube();
    // u_x = x, u_y = 2 y: du_z/dz = -3.
    let velocity: Vec<[f64; 2]> = xyz.iter().map(|x| [x[0], 2.0 * x[1]]).collect();
    let points = ElmerQuadrature.gauss_points(BRICK, None);
    let s = local_duz(&LagrangeBasis::new(3), &points, BRICK, &xyz, &velocity, Some(GLEN)).unwrap();
    for p in 0..8 {
        assert!((s.duz[p] / s.wuz[p] + 3.0).abs() < 1e-13);
        // A flat element: no velocity across z.
        assert!(s.ub[p].abs() < 1e-15);
    }
    assert!(s.dpr.is_some());
}

#[test]
fn init_keywords() {
    let mut p = elmer_core::ParamMap::new();
    hydrostatic_defaults(&mut p);
    use elmer_core::Params;
    assert_eq!(p.string("element"), Some("p:1"));
    assert_eq!(p.integer("active coordinate"), Some(3));
    assert_eq!(p.logical("bubbles in global system"), Some(false));
}

/// EffectiveViscosityVec's vectorized `s(1:ngp)**e`: each pair of points
/// through libmvec's two-lane `pow`, an odd last point through the scalar
/// one; the masked `ViscDerVec` stays scalar.
#[test]
fn glen_points_pair_through_libmvec_pow() {
    let ss = [3.7e-9, 1.234e-7, 5.5e-12];
    let v = GLEN.at_points(&ss);
    let pa = 100f64.powf(-1.0 / 3.0);
    let e = ((1.0 / 3.0) - 1.0) / 2.0;
    for (t, &x) in ss.iter().enumerate() {
        let s = x / 4.0;
        let p = if t < 2 { elmer_fe::libmvec::svml_pow(s, e) } else { s.powf(e) };
        assert_eq!(v[t].0, 0.5 * pa * p);
        assert_eq!(v[t].1, GLEN.at(x).1);
    }
    assert_eq!(v[2], GLEN.at(ss[2]));
}
