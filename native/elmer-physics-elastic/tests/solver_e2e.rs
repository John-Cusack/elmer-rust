//! `StressSolver` driven through `elmer_solver::Simulation`: a uniaxial
//! plane-stress bar has an exactly linear displacement field, which any mesh
//! of bilinear quads reproduces. Assembly and the direct solve are test-local
//! stand-ins for `elmer-assembly` and `elmer-direct`.

mod support;

use elmer_core::{
    CsrMatrix, DirectSolver, ElemId, ElementRef, ElementType, LinalgError, LocalSystem, MeshView, NullLogger,
    ParamMap, SerialComm, Value, NO_DOF,
};
use elmer_physics_elastic::{install_fe, register, FeServices};
use elmer_solver::backend::{AssemblyBackend, Perm};
use elmer_solver::{Model, Simulation, SolverError, SolverRegistry};
use support::{Gauss, P1Basis};

type Elem = (u16, i32, Vec<u32>, [Option<ElemId>; 2]);

struct Mesh {
    xyz: Vec<[f64; 3]>,
    /// (etype, tag, nodes, parents)
    elems: Vec<Elem>,
    n_bulk: usize,
}

impl MeshView for Mesh {
    fn dim(&self) -> usize {
        2
    }
    fn n_nodes(&self) -> usize {
        self.xyz.len()
    }
    fn coord(&self, n: u32) -> [f64; 3] {
        self.xyz[n as usize]
    }
    fn n_bulk(&self) -> usize {
        self.n_bulk
    }
    fn n_boundary(&self) -> usize {
        self.elems.len() - self.n_bulk
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let (t, tag, nodes, parents) = &self.elems[e.0 as usize];
        ElementRef { etype: ElementType(*t), nodes, tag: *tag, parents: *parents }
    }
}

fn bar_mesh() -> Mesh {
    let mut xyz = vec![];
    for j in 0..3 {
        for i in 0..3 {
            xyz.push([i as f64, j as f64 * 0.5, 0.0]);
        }
    }
    xyz[4] = [1.15, 0.55, 0.0]; // off-centre interior node
    let id = |i: u32, j: u32| 3 * j + i;
    let mut elems = vec![];
    for j in 0..2 {
        for i in 0..2 {
            elems.push((404, 1, vec![id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)], [None, None]));
        }
    }
    let n_bulk = elems.len();
    // left (tag 1), bottom (tag 2), right (tag 3)
    elems.push((202, 1, vec![id(0, 0), id(0, 1)], [Some(ElemId(0)), None]));
    elems.push((202, 1, vec![id(0, 1), id(0, 2)], [Some(ElemId(2)), None]));
    elems.push((202, 2, vec![id(0, 0), id(1, 0)], [Some(ElemId(0)), None]));
    elems.push((202, 2, vec![id(1, 0), id(2, 0)], [Some(ElemId(1)), None]));
    elems.push((202, 3, vec![id(2, 0), id(2, 1)], [Some(ElemId(1)), None]));
    elems.push((202, 3, vec![id(2, 1), id(2, 2)], [Some(ElemId(3)), None]));
    Mesh { xyz, elems, n_bulk }
}

struct DenseAssembly;

impl AssemblyBackend for DenseAssembly {
    fn build_perm(&self, mesh: &dyn MeshView, active: &[ElemId], _opt: bool) -> Perm {
        let mut perm = vec![NO_DOF; mesh.n_nodes()];
        let mut n = 0;
        for &e in active {
            for &nd in mesh.element(e).nodes {
                if perm[nd as usize] == NO_DOF {
                    perm[nd as usize] = n;
                    n += 1;
                }
            }
        }
        Perm { perm, n_slots: n as usize }
    }

    fn create_matrix(&self, _m: &dyn MeshView, _a: &[ElemId], perm: &Perm, dofs: usize) -> CsrMatrix<f64> {
        let n = perm.n_slots * dofs;
        CsrMatrix {
            nrows: n,
            ncols: n,
            row_ptr: (0..=n).map(|i| i * n).collect(),
            col_idx: (0..n).flat_map(|_| 0..n as u32).collect(),
            values: vec![0.0; n * n],
            diag: Some((0..n).map(|i| i * n + i).collect()),
        }
    }

    fn add_local(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], slots: &[u32], l: &LocalSystem) {
        // One perm slot per element node; local row `dofs * i + c` is component `c` of node `i`.
        let dofs = l.n / slots.len();
        let idx: Vec<u32> = slots
            .iter()
            .flat_map(|&s| (0..dofs as u32).map(move |c| if s == NO_DOF { NO_DOF } else { s * dofs as u32 + c }))
            .collect();
        let n = a.nrows;
        for (i, &gi) in idx.iter().enumerate() {
            if gi == NO_DOF {
                continue;
            }
            rhs[gi as usize] += l.force[i];
            for (j, &gj) in idx.iter().enumerate() {
                if gj != NO_DOF {
                    a.values[gi as usize * n + gj as usize] += l.stiff[i * l.n + j];
                }
            }
        }
    }

    fn apply_dirichlet(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], fixed: &[(u32, f64)], _p: &ParamMap) {
        let n = a.nrows;
        for &(d, v) in fixed {
            let d = d as usize;
            for j in 0..n {
                a.values[d * n + j] = 0.0;
            }
            a.values[d * n + d] = 1.0;
            rhs[d] = v;
        }
    }
}

struct Dense {
    a: Vec<f64>,
    n: usize,
}

impl DirectSolver<f64> for Dense {
    fn factor(&mut self, a: &CsrMatrix<f64>) -> Result<(), LinalgError> {
        self.n = a.nrows;
        self.a = a.values.clone();
        Ok(())
    }

    fn solve_in_place(&self, b: &mut [f64]) -> Result<(), LinalgError> {
        let n = self.n;
        let mut m = self.a.clone();
        for c in 0..n {
            let p = (c..n).max_by(|&x, &y| m[x * n + c].abs().partial_cmp(&m[y * n + c].abs()).unwrap()).unwrap();
            if m[p * n + c] == 0.0 {
                return Err(LinalgError::Singular(c));
            }
            for j in 0..n {
                m.swap(c * n + j, p * n + j);
            }
            b.swap(c, p);
            for r in c + 1..n {
                let f = m[r * n + c] / m[c * n + c];
                for j in c..n {
                    m[r * n + j] -= f * m[c * n + j];
                }
                b[r] -= f * b[c];
            }
        }
        for c in (0..n).rev() {
            let s: f64 = (c + 1..n).map(|j| m[c * n + j] * b[j]).sum();
            b[c] = (b[c] - s) / m[c * n + c];
        }
        Ok(())
    }
}

fn dense_factory(_: &ParamMap) -> Result<Box<dyn DirectSolver<f64> + Send>, SolverError> {
    Ok(Box::new(Dense { a: vec![], n: 0 }))
}

fn sec(entries: &[(&str, Value)]) -> ParamMap {
    let mut p = ParamMap::default();
    for (k, v) in entries {
        p.insert(k, v.clone());
    }
    p
}

fn model(plane_stress: bool, extra_solver: &[(&str, Value)]) -> Model {
    let mut solver = vec![
        ("Equation", Value::Str("Stress Solver".into())),
        ("Procedure", Value::Str("\"StressSolve\" \"StressSolver\"".into())),
        ("Variable", Value::Str("Displacement".into())),
        ("Variable DOFs", Value::Integer(vec![2])),
        ("Linear System Solver", Value::Str("Direct".into())),
        ("Linear System Direct Method", Value::Str("umfpack".into())),
    ];
    solver.extend(extra_solver.iter().map(|(k, v)| (*k, v.clone())));
    Model {
        simulation: sec(&[
            ("Coordinate System", Value::Str("Cartesian 2D".into())),
            ("Simulation Type", Value::Str("Steady State".into())),
            ("Steady State Max Iterations", Value::Integer(vec![1])),
        ]),
        solvers: vec![sec(&solver)],
        equations: vec![sec(&[
            ("Active Solvers", Value::Integer(vec![1])),
            ("Plane Stress", Value::Logical(plane_stress)),
        ])],
        bodies: vec![sec(&[("Equation", Value::Integer(vec![1])), ("Material", Value::Integer(vec![1]))])],
        materials: vec![sec(&[
            ("Youngs Modulus", Value::real(100.0)),
            ("Poisson Ratio", Value::real(0.3)),
            ("Density", Value::real(1.0)),
        ])],
        boundary_conditions: vec![
            sec(&[("Target Boundaries", Value::Integer(vec![1])), ("Displacement 1", Value::real(0.0))]),
            sec(&[("Target Boundaries", Value::Integer(vec![2])), ("Displacement 2", Value::real(0.0))]),
            sec(&[("Target Boundaries", Value::Integer(vec![3])), ("Surface Traction 1", Value::real(5.0))]),
        ],
        ..Model::default()
    }
}

fn run(model: Model) -> Result<(Simulation, Mesh), SolverError> {
    run_on(model, bar_mesh())
}

fn run_on(model: Model, mesh: Mesh) -> Result<(Simulation, Mesh), SolverError> {
    let _ = install_fe(FeServices { basis: Box::new(P1Basis), quad: Box::new(Gauss) });
    let mut reg = SolverRegistry::new();
    register(&mut reg);
    let mut sim = Simulation::new(model);
    sim.backends.assembly = Some(Box::new(DenseAssembly));
    sim.backends.linear.register_direct("umfpack", dense_factory);
    sim.setup(&mesh, &reg, &NullLogger, &SerialComm)?;
    sim.run(&mesh, &NullLogger, &SerialComm)?;
    Ok((sim, mesh))
}

#[test]
fn uniaxial_plane_stress_bar_is_exact_and_aliases_are_views() {
    let (sim, mesh) = run(model(true, &[])).unwrap();
    let u = sim.vars.get("displacement").unwrap();
    let (e, nu, s) = (100.0, 0.3, 5.0);
    for n in 0..mesh.n_nodes() as u32 {
        let slot = u.slot(n).unwrap();
        let x = mesh.coord(n);
        let (ux, uy) = (u.values[2 * slot], u.values[2 * slot + 1]);
        assert!((ux - s * x[0] / e).abs() < 1e-12, "node {n}: ux {ux}");
        assert!((uy + nu * s * x[1] / e).abs() < 1e-12, "node {n}: uy {uy}");
    }
    // `Displacement 1` / `Displacement 2` are strided views of the same storage.
    let c2 = sim.vars.strided("displacement 2").unwrap();
    let slot = u.slot(8).unwrap();
    assert_eq!(c2.get(slot), u.values[2 * slot + 1]);
}

#[test]
fn plane_strain_differs_from_plane_stress() {
    let (a, _) = run(model(true, &[])).unwrap();
    let (b, _) = run(model(false, &[])).unwrap();
    let ux = |s: &Simulation| s.vars.get("displacement").unwrap().values[2 * 8];
    assert!((ux(&a) - ux(&b)).abs() > 1e-4);
}

#[test]
fn unimplemented_options_are_refused() {
    let r = run(model(true, &[("Large Deflection", Value::Logical(true))]));
    assert!(matches!(r, Err(SolverError::Unsupported(_))), "{:?}", r.err());
    let r = run(model(true, &[("Calculate Loads", Value::Logical(true))]));
    assert!(matches!(r, Err(SolverError::Unsupported(_))));
}

/// GetVoigtLoad (ElasticSolve.F90:2943): `Strain Load 1 = e0` alone is the
/// initial strain of the free bar, so `ux = (s/E + e0) x` and the lateral
/// strain stays `-nu s/E`.
#[test]
fn componentwise_strain_load_is_an_initial_strain() {
    let mut m = model(true, &[]);
    m.bodies[0].insert("Body Force", Value::Integer(vec![1]));
    m.body_forces = vec![sec(&[("Strain Load 1", Value::real(0.01))])];
    let (sim, mesh) = run(m).unwrap();
    let u = sim.vars.get("displacement").unwrap();
    for n in 0..mesh.n_nodes() as u32 {
        let (k, x) = (u.slot(n).unwrap(), mesh.coord(n));
        assert!((u.values[2 * k] - 0.06 * x[0]).abs() < 1e-12, "node {n}: {}", u.values[2 * k]);
        assert!((u.values[2 * k + 1] + 0.015 * x[1]).abs() < 1e-12, "node {n}: {}", u.values[2 * k + 1]);
    }
}

/// ElasticSolve.F90:1302-1327: the keyword is a body force's; without a
/// `Reference Displacement` variable it is fatal, with one a non-negative
/// value makes the solution the reference (:2693-2706).
#[test]
fn update_reference_displacement_is_read_from_the_body_force() {
    let staged = |extra: &[(&str, Value)]| {
        let mut m = model(true, extra);
        m.bodies[0].insert("Body Force", Value::Integer(vec![1]));
        m.body_forces = vec![sec(&[("Update Reference Displacement", Value::real(1.0))])];
        run(m)
    };
    let e = staged(&[]).err().expect("fatal without the variable");
    assert!(e.to_string().contains("Reference Displacement"), "{e}");
    let var = [("Exported Variable 1", Value::Str("-dofs 2 Reference Displacement".into()))];
    let (sim, mesh) = staged(&var).unwrap();
    let (u, r) = (sim.vars.get("displacement").unwrap(), sim.vars.get("reference displacement").unwrap());
    let (k, j) = (u.slot(8).unwrap(), r.slot(8).unwrap());
    assert!((r.values[2 * j] - 0.05 * mesh.coord(8)[0]).abs() < 1e-12);
    assert_eq!(r.values[2 * j + 1], u.values[2 * k + 1]);
}

/// CheckNormalDirection (ElementGeometry.F90:455-565): between body 1 (below, the
/// left parent) and body 2 the normal points into body 1, or into the `Normal
/// Target Body`.
#[test]
fn normal_force_between_two_bodies_points_into_the_lower_one() {
    let uy = |target: Option<i32>| -> f64 {
        let mut mesh = bar_mesh();
        mesh.elems[2].1 = 2;
        mesh.elems[3].1 = 2;
        for (i, below, above) in [(3u32, 0, 2), (4, 1, 3)] {
            mesh.elems.push((202, 4, vec![i, i + 1], [Some(ElemId(below)), Some(ElemId(above))]));
        }
        let mut m = model(true, &[]);
        m.bodies.push(m.bodies[0].clone());
        m.boundary_conditions.pop();
        let mut keys = vec![("Target Boundaries", Value::Integer(vec![4])), ("Normal Force", Value::real(1.0))];
        keys.extend(target.map(|b| ("Normal Target Body", Value::Integer(vec![b]))));
        m.boundary_conditions.push(sec(&keys));
        let (sim, _) = run_on(m, mesh).unwrap();
        let u = sim.vars.get("displacement").unwrap();
        u.values.chunks(2).map(|c| c[1]).sum()
    };
    let default = uy(None);
    assert!(default < -1e-6, "{default:e}");
    assert!((uy(Some(1)) - default).abs() < 1e-12);
    assert!((uy(Some(2)) + default).abs() < 1e-12);
}
