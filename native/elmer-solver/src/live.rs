//! [`LiveModel`]: the part of Elmer's `Model_t` a `Procedure` function
//! reads on every call (`Model % Nodes`, `Model % NumberOfNodes`, `Time`,
//! `VariableGet` + `Perm`), as a shared object that follows the run.
//!
//! A user function is an [`elmer_expr::NodeFn`]: it gets a node and its
//! dependency values, not the simulation, so one that reads other fields
//! keeps an `Arc` to this view. The [`crate::Simulation`] publishes its
//! fields into it at the points where a Fortran function would see new
//! values: setup (before each solver's initial conditions), every solver
//! visit, every `DefaultInitialize` and after every `DefaultSolve`
//! ([`crate::SolverCtx::sync_model`] does it on demand). Nothing is
//! published until [`crate::Simulation::live_model`] creates the view.
//!
//! A function that writes a field (`P % Values = c` and `P % PrevValues =
//! c`, the 1sttime and 2ndtime `Source`) queues the write with
//! [`LiveModel::assign`]; the solver that evaluated it applies the queue
//! ([`crate::SolverCtx::apply_assignments`]).
//!
//! The Simulation section's constant reals are published with the fields,
//! for a function that reads `ListGetConstReal(Model % Simulation, ...)`
//! (a `res:` result another solver left). One that adds a result
//! (`ListAddConstReal(Model % Simulation, ...)`) queues it with
//! [`LiveModel::add_result`]; the simulation adds the queue to the section
//! after the timestep size is evaluated and after every solver visit.
//!
//! `Model % Solver`, the solver a function's `ListGetSolverParams()` reads,
//! is published as its 1-based id ([`LiveModel::current_solver`]).

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError, RwLock};

use elmer_core::{normalize_key, MeshView, ParamMap, Value};
use elmer_expr::FieldLookup;

use crate::variable::VariableStore;

/// Where the mesh's current node coordinates are read: `Model % Nodes` is
/// the mesh's own `Nodes`, which `DisplaceMesh` and the mesh mappers move.
pub type CoordSource = Arc<dyn Fn(u32) -> Option<[f64; 3]> + Send + Sync>;

/// One [`LiveModel::assign_at`] write.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct IndexedWrite {
    pub var: String,
    pub element: u32,
    pub k: usize,
    pub value: f64,
}

/// The published state: node coordinates and the current values of every
/// variable (histories are not copied).
pub struct LiveModel {
    /// The coordinates at creation, read when no [`CoordSource`] is set
    /// (or it has no such node).
    coords: Vec<[f64; 3]>,
    source: RwLock<Option<CoordSource>>,
    vars: RwLock<VariableStore>,
    /// Whole-field writes queued by user functions, in call order.
    assigned: Mutex<Vec<(String, f64)>>,
    /// Single-value writes `Values(Perm(element) + k)` queued by user
    /// functions, in call order.
    assigned_at: Mutex<Vec<IndexedWrite>>,
    /// The Simulation section's constant real scalars as last published,
    /// with the results added since.
    simulation: RwLock<BTreeMap<String, f64>>,
    /// `res:` results added by user functions, in call order.
    results: Mutex<Vec<(String, f64)>>,
    /// `Model % Solver` as a 1-based solver id; 0 before any is set.
    solver: AtomicUsize,
}

impl LiveModel {
    pub(crate) fn new(mesh: &dyn MeshView, vars: &VariableStore) -> Self {
        Self {
            coords: (0..mesh.n_nodes() as u32).map(|n| mesh.coord(n)).collect(),
            source: RwLock::new(None),
            vars: RwLock::new(vars.values_snapshot()),
            assigned: Mutex::new(Vec::new()),
            assigned_at: Mutex::new(Vec::new()),
            simulation: RwLock::new(BTreeMap::new()),
            results: Mutex::new(Vec::new()),
            solver: AtomicUsize::new(0),
        }
    }

    /// `Model % Solver` (the section `ListGetSolverParams()` reads): its
    /// 1-based solver id, `None` before the simulation set one.
    pub fn current_solver(&self) -> Option<usize> {
        Some(self.solver.load(Ordering::Relaxed)).filter(|&s| s > 0)
    }

    /// `Model % Solver => Solver` of solver `id` (1-based).
    pub(crate) fn set_current_solver(&self, id: usize) {
        self.solver.store(id, Ordering::Relaxed);
    }

    /// `ListGetConstReal(Model % Simulation, key, Found)` of a constant
    /// real keyword (a `res:` result, say) as last published, or as a user
    /// function added it since; `None` when the section has no such value.
    pub fn simulation_real(&self, key: &str) -> Option<f64> {
        self.simulation
            .read()
            .unwrap_or_else(PoisonError::into_inner)
            .get(&normalize_key(key))
            .copied()
    }

    /// Queues `ListAddConstReal(Model % Simulation, key, value)` for the
    /// simulation to apply ([`crate::results::add_result`]); later reads
    /// through [`simulation_real`](Self::simulation_real) see it at once.
    pub fn add_result(&self, key: &str, value: f64) {
        let k = normalize_key(key);
        self.simulation
            .write()
            .unwrap_or_else(PoisonError::into_inner)
            .insert(k.clone(), value);
        self.results
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push((k, value));
    }

    /// The queued results, oldest first, leaving the queue empty.
    pub(crate) fn take_results(&self) -> Vec<(String, f64)> {
        std::mem::take(&mut *self.results.lock().unwrap_or_else(PoisonError::into_inner))
    }

    /// Copies the Simulation section's constant real scalars; the results
    /// still queued stay on top.
    pub(crate) fn publish_simulation(&self, simulation: &ParamMap) {
        let mut reals: BTreeMap<String, f64> = simulation
            .0
            .iter()
            .filter_map(|(k, v)| match v {
                Value::Real { rows: 1, cols: 1, data } => data.first().map(|x| (k.clone(), *x)),
                _ => None,
            })
            .collect();
        for (k, v) in self.results.lock().unwrap_or_else(PoisonError::into_inner).iter() {
            reals.insert(k.clone(), *v);
        }
        *self.simulation.write().unwrap_or_else(PoisonError::into_inner) = reals;
    }

    /// Queues `var % Values = value` and `var % PrevValues(:,:) = value`
    /// for the evaluating solver to apply.
    pub fn assign(&self, var: &str, value: f64) {
        let mut q = self.assigned.lock().unwrap_or_else(PoisonError::into_inner);
        q.push((elmer_core::normalize_key(var), value));
    }

    /// The queued writes, oldest first, leaving the queue empty.
    pub(crate) fn take_assignments(&self) -> Vec<(String, f64)> {
        std::mem::take(&mut *self.assigned.lock().unwrap_or_else(PoisonError::into_inner))
    }

    /// Reads the node coordinates from `source` from now on.
    pub(crate) fn set_coord_source(&self, source: Option<CoordSource>) {
        *self.source.write().unwrap_or_else(PoisonError::into_inner) = source;
    }

    /// Queues `j = var % Perm(element + 1) + k; var % Values(j) = value`
    /// (`element` 0-based, `k` 1-based: an integration point's value of an
    /// IP variable, say) for the evaluating solver to apply.
    pub fn assign_at(&self, var: &str, element: u32, k: usize, value: f64) {
        let mut q = self.assigned_at.lock().unwrap_or_else(PoisonError::into_inner);
        q.push(IndexedWrite { var: elmer_core::normalize_key(var), element, k, value });
    }

    /// The queued single-value writes, oldest first, leaving the queue empty.
    pub(crate) fn take_indexed_assignments(&self) -> Vec<IndexedWrite> {
        std::mem::take(&mut *self.assigned_at.lock().unwrap_or_else(PoisonError::into_inner))
    }

    pub(crate) fn publish(&self, vars: &VariableStore) {
        *self.vars.write().unwrap_or_else(PoisonError::into_inner) = vars.values_snapshot();
    }

    /// `Model % NumberOfNodes`.
    pub fn n_nodes(&self) -> usize {
        self.coords.len()
    }
}

impl FieldLookup for LiveModel {
    fn value(&self, var: &str, node: u32) -> Option<f64> {
        crate::expr::lookup(&self.vars.read().unwrap_or_else(PoisonError::into_inner), var, node)
    }

    fn coord(&self, node: u32) -> [f64; 3] {
        let source = self.source.read().unwrap_or_else(PoisonError::into_inner);
        source.as_ref().and_then(|f| f(node)).unwrap_or_else(|| self.coords[node as usize])
    }

    /// Component `k` of `var` (a dof of a multi-dof field, or of a global
    /// vector as `Var % Values(k+1)`).
    fn component_values(&self, var: &str, k: usize, nodes: &[u32], out: &mut [f64]) {
        let vars = self.vars.read().unwrap_or_else(PoisonError::into_inner);
        for (o, &n) in out.iter_mut().zip(nodes) {
            *o = crate::expr::component(&vars, var, k, n, None).unwrap_or(elmer_expr::MISSING);
        }
    }

    fn time(&self) -> f64 {
        self.vars
            .read()
            .unwrap_or_else(PoisonError::into_inner)
            .scalar("time")
            .unwrap_or(0.0)
    }
}
