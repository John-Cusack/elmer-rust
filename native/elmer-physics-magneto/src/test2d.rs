// SPDX-License-Identifier: LGPL-2.1-or-later
//! A small 2D model for the unit tests of the nodal 2D solvers: 8 x 4
//! squares on `[0, 2] x [0, 1]`, body 1 left of `x = 1` and body 2 right of
//! it, boundaries 1 (bottom), 2 (right), 3 (top) and 4 (left).

use elmer_core::{Communicator, NullLogger, ParamMap, SerialComm, Value};
use elmer_mesh::{BoundElem, Elem, Mesh};
use elmer_solver::{Model, Simulation, SolverCtx, SolverError, SolverRegistry};

const NX: usize = 8;
const NY: usize = 4;

pub(crate) fn mesh() -> Mesh {
    let node = |i: usize, j: usize| (j * (NX + 1) + i) as u32;
    let mut m = Mesh { dim: 2, max_dim: 2, ..Default::default() };
    for j in 0..=NY {
        for i in 0..=NX {
            m.nodes.push([2.0 * i as f64 / NX as f64, j as f64 / NY as f64, 0.0]);
            m.node_tags.push(m.nodes.len() as i32);
        }
    }
    for j in 0..NY {
        for i in 0..NX {
            let nodes = vec![node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)];
            let tag = m.bulk.len() as i32 + 1;
            m.bulk.push(Elem { code: 404, body: if 2 * i < NX { 1 } else { 2 }, nodes, tag, edges: Vec::new() });
        }
    }
    let mut line = |constraint: i32, parent: usize, nodes: Vec<u32>| {
        let tag = m.boundary.len() as i32 + 1;
        m.boundary.push(BoundElem { code: 202, constraint, parents: [Some(parent), None], nodes, tag, edges: Vec::new() });
    };
    for i in 0..NX {
        line(1, i, vec![node(i, 0), node(i + 1, 0)]);
        line(3, (NY - 1) * NX + i, vec![node(i + 1, NY), node(i, NY)]);
    }
    for j in 0..NY {
        line(2, j * NX + NX - 1, vec![node(NX, j), node(NX, j + 1)]);
        line(4, j * NX, vec![node(0, j + 1), node(0, j)]);
    }
    m
}

pub(crate) fn section(entries: &[(&str, Value)]) -> ParamMap {
    let mut p = ParamMap::new();
    for (k, v) in entries {
        p.insert(k, v.clone());
    }
    p
}

pub(crate) fn int(i: i32) -> Value {
    Value::Integer(vec![i])
}

/// The model with `solver` as its only one, a direct linear solver, unit
/// permeabilities and a body force per body; the boundaries have conditions
/// 1 to 4 without values.
pub(crate) fn model(procedure: (&str, &str), solver: &[(&str, Value)]) -> Model {
    let mut s = section(&[
        ("Equation", Value::Str("mag".into())),
        ("Procedure", Value::Str(format!("\"{}\" \"{}\"", procedure.0, procedure.1))),
        ("Linear System Solver", Value::Str("Direct".into())),
        ("Nonlinear System Max Iterations", int(1)),
    ]);
    for (k, v) in solver {
        s.insert(k, v.clone());
    }
    let body = |k: i32| section(&[("Equation", int(1)), ("Material", int(k)), ("Body Force", int(k))]);
    let material = section(&[("Relative Permeability", Value::real(1.0))]);
    Model {
        header: ParamMap::new(),
        simulation: section(&[("Simulation Type", Value::Str("Steady State".into())), ("Steady State Max Iterations", int(1))]),
        constants: ParamMap::new(),
        solvers: vec![s],
        equations: vec![section(&[("Active Solvers", int(1))])],
        bodies: vec![body(1), body(2)],
        materials: vec![material.clone(), material],
        body_forces: vec![ParamMap::new(), ParamMap::new()],
        initial_conditions: Vec::new(),
        boundary_conditions: (1..=4).map(|k| section(&[("Target Boundaries", int(k))])).collect(),
        components: Vec::new(),
        distributed: Vec::new(),
        rpar: Vec::new(),
    }
}

pub(crate) fn run(model: Model) -> Result<(Mesh, Simulation), SolverError> {
    let mesh = mesh();
    let mut registry = SolverRegistry::new();
    crate::register(&mut registry);
    let mut sim = Simulation::new(model);
    sim.setup(&mesh, &registry, &NullLogger, &SerialComm)?;
    sim.run(&mesh, &NullLogger, &SerialComm)?;
    Ok((mesh, sim))
}

/// One of two ranks whose peer holds the same sums, and `max` as its
/// maxima.
pub(crate) struct Twin {
    pub(crate) max: f64,
}

impl Communicator for Twin {
    fn rank(&self) -> usize {
        0
    }
    fn size(&self) -> usize {
        2
    }
    fn sum_f64(&self, buf: &mut [f64]) {
        buf.iter_mut().for_each(|x| *x *= 2.0);
    }
    fn max_f64(&self, buf: &mut [f64]) {
        buf.iter_mut().for_each(|x| *x = x.max(self.max));
    }
    fn barrier(&self) {}
}

/// `f` with the context of the first solver on `comm`.
pub(crate) fn with_ctx<R>(mesh: &Mesh, sim: &mut Simulation, comm: &dyn Communicator, f: impl FnOnce(&mut SolverCtx<'_>) -> R) -> R {
    f(&mut SolverCtx::new(sim, 0, mesh, &NullLogger, comm))
}

/// The integral over body 1 of the bilinear field with the nodal values
/// `v`: its squares are equal parallelograms.
pub(crate) fn body1_integral(mesh: &Mesh, v: impl Fn(u32) -> f64) -> f64 {
    let area = 1.0 / (NX / 2 * NY) as f64;
    mesh.bulk.iter().filter(|e| e.body == 1).map(|e| area * e.nodes.iter().map(|&n| v(n)).sum::<f64>() / 4.0).sum()
}

pub(crate) fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol * b.abs(), "{a} is not {b}");
}
