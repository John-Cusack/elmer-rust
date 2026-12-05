//! The `FSI BC` traction of `LocalBoundaryMatrix` (ElasticSolve.F90:5452):
//! the flow stress of the adjacent flow element against the normal out of
//! the structure.

mod support;

use elmer_core::{ElementType, LocalSystem};
use elmer_physics_elastic::{CoordSystem, Spring};
use elmer_physics_elasticsolve::{elastic_boundary_local, BoundaryInput, FlowInput, ParentInput};
use support::{Gauss, P1Basis};

/// The edge `y = 0` from `(0,0)` to `(1,0)`: the solid quad below it, the
/// flow quad above it.
fn fsi_force(velocity: &[[f64; 3]], pressure: f64, compressible: bool, edge: [[f64; 3]; 2]) -> Vec<f64> {
    let solid = [[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let fluid = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let at = |p: [f64; 3], quad: &[[f64; 3]; 4], uvw: &[[f64; 3]; 4]| uvw[quad.iter().position(|q| *q == p).unwrap()];
    let ref404 = [[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]];
    let solid_uvw: Vec<[f64; 3]> = edge.iter().map(|&p| at(p, &solid, &ref404)).collect();
    let fluid_uvw: Vec<[f64; 3]> = edge.iter().map(|&p| at(p, &fluid, &ref404)).collect();
    let zero = vec![[0.0; 3]; 4];
    let inp = BoundaryInput {
        etype: ElementType(202),
        xyz: &edge,
        cdim: 2,
        coord: CoordSystem::Cartesian,
        large_deflection: false,
        pseudo_traction: false,
        traction: &[[0.0; 3]; 2],
        normal_traction: &[0.0; 2],
        spring: Spring::None,
        parent: ParentInput { etype: ElementType(404), xyz: &solid, disp: &zero, node_uvw: &solid_uvw, center: [0.5, -0.5, 0.0] },
        np: None,
        stride: 2,
        flow: Some(FlowInput {
            etype: ElementType(404),
            xyz: &fluid,
            node_uvw: &fluid_uvw,
            velocity,
            pressure: &[pressure; 4],
            viscosity: &[0.5; 4],
            compressible,
        }),
    };
    let mut out = LocalSystem::zeros(0);
    elastic_boundary_local(&P1Basis, &Gauss, &inp, &mut out).unwrap();
    out.force
}

#[test]
fn pressure_pushes_into_the_structure() {
    let f = fsi_force(&[[0.0; 3]; 4], 2.0, false, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let want = [0.0, -1.0, 0.0, -1.0];
    for (a, b) in f.iter().zip(want) {
        assert!((a - b).abs() < 1e-14, "{f:?}");
    }
    // The edge's node order does not change the side.
    let g = fsi_force(&[[0.0; 3]; 4], 2.0, false, [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]);
    for (a, b) in g.iter().zip(want) {
        assert!((a - b).abs() < 1e-14, "{g:?}");
    }
}

#[test]
fn shear_and_compressible_terms() {
    // v = (y, x): grad v = [[0, 1], [1, 0]], sigma_xy = 0.5 (1 + 1) = 1.
    let vel = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.0, 0.0]];
    let f = fsi_force(&vel, 0.0, false, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let want = [0.5, 0.0, 0.5, 0.0];
    for (a, b) in f.iter().zip(want) {
        assert!((a - b).abs() < 1e-14, "{f:?}");
    }
    // v = (x, 0): div v = 1 enters only with a compressibility model,
    // sigma_yy = -0.5 * 2/3 * 1.
    let vel = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let f = fsi_force(&vel, 0.0, false, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    assert!(f.iter().all(|v| v.abs() < 1e-14), "{f:?}");
    let f = fsi_force(&vel, 0.0, true, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let want = [0.0, -1.0 / 6.0, 0.0, -1.0 / 6.0];
    for (a, b) in f.iter().zip(want) {
        assert!((a - b).abs() < 1e-14, "{f:?}");
    }
}
