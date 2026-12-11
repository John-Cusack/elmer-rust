//! Keywords of `ElasticSolver` on the fixture cases: the expected values are
//! worked from the Fortran's formulas, not from a run.

mod support;

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint, Value};
use elmer_physics_elastic::{CoordSystem, Spring};
use elmer_physics_elasticsolve::boundary::elastic_boundary_local_p;
use elmer_physics_elasticsolve::{BoundaryInput, NormalSide, ParentInput};
use elmer_solver::Model;
use support::{run_sif, Run};

fn real(x: f64) -> Value {
    Value::Real { rows: 1, cols: 1, data: vec![x] }
}

/// The bimetal strip at its reference temperature, so that only what `edit`
/// adds loads it.
fn cold_strip(edit: impl FnOnce(&mut Model)) -> Result<Run, elmer_solver::SolverError> {
    run_sif("elasticthermalbimetal", "case.sif", |m| {
        m.initial_conditions[0].insert("Temperature", real(300.0));
        edit(m);
    })
}

/// A boundary condition on boundary 3, the interface of body 1 (below, the
/// left parent) and body 2 (above).
fn on_interface(m: &mut Model, keys: &[(&str, Value)]) {
    let mut bc = elmer_core::ParamMap::default();
    bc.insert("Target Boundaries", Value::Integer(vec![3]));
    for (k, v) in keys {
        bc.insert(k, v.clone());
    }
    m.boundary_conditions.push(bc);
}

/// `CheckNormalDirection` (ElementGeometry.F90:455-565): the normal between two
/// bodies points into the one of the lower number, or into the `Normal Target
/// Body`.
#[test]
fn normal_traction_on_an_interface_acts_towards_the_lower_body() {
    let uy = |target: Option<i32>| -> f64 {
        let run = cold_strip(|m| {
            let mut keys = vec![("Normal Force", real(1.0e3))];
            if let Some(b) = target {
                keys.push(("Normal Target Body", Value::Integer(vec![b])));
            }
            on_interface(m, &keys);
        })
        .unwrap();
        run.values("displacement").chunks(2).map(|u| u[1]).sum()
    };
    let default = uy(None);
    assert!(default < 0.0, "{default:e}");
    assert!((uy(Some(1)) - default).abs() < 1e-9 * default.abs());
    assert!((uy(Some(2)) + default).abs() < 1e-9 * default.abs());
}

#[test]
fn the_side_of_the_normal() {
    let no = [false; 2];
    // Two bodies: away from the higher number.
    assert_eq!(NormalSide::parent(Some(1), Some(2), 0, no), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(2), Some(1), 0, no), Some((0, false)));
    // The target body: away from the other one; one parent alone, into it.
    assert_eq!(NormalSide::parent(Some(1), Some(2), 2, no), Some((0, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(2), 1, no), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(2), None, 2, no), Some((0, true)));
    assert_eq!(NormalSide::parent(None, Some(2), 1, no), Some((1, false)));
    // One body: away from the active side, else as it comes.
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, [true, false]), Some((1, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, [false, true]), Some((0, false)));
    assert_eq!(NormalSide::parent(Some(1), Some(1), 0, no), None);
}

fn close(a: &[f64], b: &[f64], tol: f64) {
    assert_eq!(a.len(), b.len());
    let scale = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    assert!(scale > 0.0);
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        assert!((x - y).abs() <= tol * scale, "{k}: {x:e} {y:e} (scale {scale:e})");
    }
}

fn neo_hookean(steps: usize, keys: &[(&str, Value)]) -> Run {
    run_sif("neohookean2d", "cooksmembrane.sif", |m| {
        // The norms of the fixture are the Newton iteration's; two are enough.
        m.solvers[0].insert("Nonlinear System Max Iterations", Value::Integer(vec![2]));
        if steps > 0 {
            m.simulation.insert("Simulation Type", Value::Str("Transient".into()));
            m.simulation.insert("Timestep Intervals", Value::Integer(vec![steps as i32]));
            m.simulation.insert("Timestep Sizes", real(1.0));
        }
        for (k, v) in keys {
            m.solvers[0].insert(k, v.clone());
        }
    })
    .unwrap()
}

/// NeoHookeanLocalMatrix does not read `Quasi Stationary` (ElasticSolve.F90:5159):
/// its mass stays.
#[test]
fn quasi_stationary_leaves_the_neo_hookean_mass() {
    let plain = neo_hookean(1, &[]).values("displacement");
    let quasi = neo_hookean(1, &[("Quasi Stationary", Value::Logical(true))]).values("displacement");
    let steady = neo_hookean(0, &[]).values("displacement");
    assert_eq!(plain, quasi);
    assert!((plain[0] - steady[0]).abs() + plain.iter().zip(&steady).map(|(a, b)| (a - b).abs()).sum::<f64>() > 1e-3);
}

/// ElasticGaussPoints serves the neo-Hookean matrix too (ElasticSolve.F90:1878,
/// 4963): one point per triangle asked for by count or by the relative order.
#[test]
fn element_integration_points_reach_the_neo_hookean_material() {
    let count = neo_hookean(0, &[("Element Integration Points", Value::Str("-tri 1".into()))]).values("displacement");
    let order = neo_hookean(0, &[("Bulk Relative Integration Order", Value::Integer(vec![-1]))]).values("displacement");
    let plain = neo_hookean(0, &[]).values("displacement");
    assert_eq!(count, order);
    assert_ne!(count, plain);
}

/// The stresses are projected with `GaussPoints( Element )` (ElasticSolve.F90:6073)
/// whatever `Relative Integration Order` says. One point per triangle integrates the
/// linear triangle's small-strain stiffness exactly, so nothing changes.
#[test]
fn the_stress_projection_keeps_its_own_rule() {
    let run = |order: i32| {
        run_sif("neohookean2d", "cooksmembrane.sif", |m| {
            let s = &mut m.solvers[0];
            s.insert("Neo-Hookean Material", Value::Logical(false));
            s.insert("Large Deflection", Value::Logical(false));
            s.insert("Calculate Stresses", Value::Logical(true));
            s.insert("Bulk Relative Integration Order", Value::Integer(vec![order]));
        })
        .unwrap()
    };
    let (a, b) = (run(0), run(-1));
    close(&b.values("displacement"), &a.values("displacement"), 1e-9);
    close(&b.values("stress"), &a.values("stress"), 1e-8);
}

/// `Plane Stress` under axial symmetry: LocalMatrix and the neo-Hookean one take
/// `Lame1 = E nu / (1 - nu**2)` whatever the dimension (ElasticSolve.F90:3835, 4942).
/// With `mu = E / (2 (1 + nu))` that is the material `nu' = nu / (1 + nu)`,
/// `E' = E (1 + 2 nu) / (1 + nu)**2`. The strain's zz entry is then replaced by
/// `-nu / (1 - nu) (E11 + E22)` (:6161).
#[test]
fn plane_stress_changes_lame1_under_axial_symmetry() {
    let (e, nu) = (1.0e3, 0.3);
    let run = |neo: bool, plane: bool, e: f64, nu: f64| {
        run_sif("elasticcylindric", "case.sif", |m| {
            m.equations[0].insert("Plane Stress", Value::Logical(plane));
            m.materials[0].insert("Youngs Modulus", real(e));
            m.materials[0].insert("Poisson Ratio", real(nu));
            m.solvers[0].insert("Neo-Hookean Material", Value::Logical(neo));
            m.solvers[0].insert("Large Deflection", Value::Logical(neo));
        })
        .unwrap()
    };
    let (e1, nu1) = (e * (1.0 + 2.0 * nu) / ((1.0 + nu) * (1.0 + nu)), nu / (1.0 + nu));
    for neo in [false, true] {
        let plane = run(neo, true, e, nu);
        close(&plane.values("displacement"), &run(neo, false, e1, nu1).values("displacement"), 1e-9);
        let strain = plane.values("strain");
        let zz: Vec<f64> = strain.chunks(4).map(|s| s[2]).collect();
        let want: Vec<f64> = strain.chunks(4).map(|s| -nu / (1.0 - nu) * (s[0] + s[1])).collect();
        close(&zz, &want, 1e-9);
    }
}

#[test]
fn dropped_keywords_are_fatal() {
    let fatal = |what: &str, edit: &dyn Fn(&mut Model)| {
        let e = run_sif("elasticcylindric", "case.sif", |m| edit(m)).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains(what), "{what}: {e}");
    };
    let load = |m: &mut Model, key: &str| {
        let mut bf = elmer_core::ParamMap::default();
        bf.insert(key, real(1.0));
        m.body_forces.push(bf);
        m.bodies[0].insert("Body Force", Value::Integer(vec![1]));
    };
    let umat = |m: &mut Model| {
        m.materials[0].insert("UMAT Subroutine", Value::Str("\"UMATLib\" \"linear_isotropic\"".into()));
    };
    fatal("Temperature Name", &|m| {
        m.equations[0].insert("Temperature Name", Value::Str("T2".into()));
    });
    fatal("Strain Load", &|m| {
        umat(m);
        load(m, "Strain Load 1");
    });
    fatal("Update Reference Displacement", &|m| {
        umat(m);
        load(m, "Update Reference Displacement");
    });
}

/// The four nodal functions of a quadrilateral and `(1 - u**2) (1 - v) / 2`, the
/// first p function of its edge `v = -1`.
struct QuadWithEdge;

impl ElementBasis for QuadWithEdge {
    fn eval(&self, etype: ElementType, xyz: &[[f64; 3]], uvw: [f64; 3], out: &mut BasisEval) -> Result<(), String> {
        support::P1Basis.eval(etype, xyz, uvw, out)?;
        let [u, v, _] = uvw;
        // The unit square: dx = du / 2, dy = dv / 2.
        out.basis.push((1.0 - u * u) * (1.0 - v) / 2.0);
        out.dbasis_dx.push([-2.0 * u * (1.0 - v) / 2.0 * 2.0, -(1.0 - u * u) / 2.0 * 2.0, 0.0]);
        Ok(())
    }
}

/// LocalBoundaryMatrix takes the deformation gradient from all the parent's dofs
/// (ElasticSolve.F90:2556, 5438). With `d` the x-displacement of the edge function,
/// `F11 = 1 - 4 d u` on the bottom edge and `cof(F) n = (0, -F11)`; a normal force
/// `b` then gives the nodes `-b INT (1 - 4 d u) (1 -+ u) / 2 du / 2 = -b (1/2 +- 2 d / 3)`.
#[test]
fn the_deformed_normal_sees_the_parents_p_dofs() {
    let d = 0.06;
    let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let disp = [[0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3], [d, 0.0, 0.0]];
    let g = 1.0 / 3f64.sqrt();
    let points = [-g, g].map(|u| QuadPoint { uvw: [u, 0.0, 0.0], weight: 1.0 });
    let inp = BoundaryInput {
        etype: ElementType(202),
        xyz: &xyz[..2],
        cdim: 2,
        coord: CoordSystem::Cartesian,
        large_deflection: true,
        pseudo_traction: true,
        traction: &[[0.0; 3]; 2],
        normal_traction: &[3.0, 3.0],
        spring: Spring::None,
        parent: ParentInput {
            etype: ElementType(404),
            xyz: &xyz,
            disp: &disp,
            basis: Some(&QuadWithEdge),
            node_uvw: &[[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0]],
            center: [0.5, 0.5, 0.0],
        },
        side: NormalSide::Away([0.5, 0.5, 0.0]),
        np: None,
        stride: 2,
        fsi: None,
        p_element: false,
    };
    let mut out = LocalSystem::zeros(0);
    elastic_boundary_local_p(&support::P1Basis, &points, 2, &inp, &mut out).unwrap();
    close(&out.force, &[0.0, -3.0 * (0.5 + 2.0 * d / 3.0), 0.0, -3.0 * (0.5 - 2.0 * d / 3.0)], 1e-14);
}
