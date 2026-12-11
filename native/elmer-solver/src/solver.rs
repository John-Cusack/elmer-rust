//! The `Solver` trait every physics crate implements, the registry that maps
//! a `Procedure = "Lib" "Entry"` to one, and [`SolverCtx`], the view a solver
//! gets of the running simulation (Elmer's `Solver_t` plus DefUtils.F90).

use std::collections::BTreeMap;
use std::sync::Arc;

use elmer_core::{
    normalize_key, Communicator, DependentKind, ElemId, FieldRef, LocalSystem, Logger, MeshView, ParamMap, Params,
    Value, NO_DOF,
};

use crate::backend::{LinearSolverChoice, Perm, TimeTerms};
use crate::error::SolverError;
use crate::model::BodyParams;
use crate::sim::{LinearSystem, Simulation};
use crate::variable::{FieldMut, Strided, StridedMut};

/// One `Solver n` section's procedure.
///
/// `solve` is one visit of the solver in the coupled-system loop: Elmer's
/// `CALL Proc(Model, Solver, dt, Transient)` from `SingleSolver`
/// (MainUtils.F90:5235). A typical implementation loops
/// `Nonlinear System Max Iterations` times over
/// `default_initialize` / `default_update` / `default_dirichlet` /
/// `default_solve` and stops early when `default_converged` is true.
pub trait Solver: Send {
    /// Once, after the solver's variable exists (`<Proc>_init`).
    fn init(&mut self, _ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError>;
}

/// Builds a solver from its section.
pub type SolverFactory = fn(&ParamMap) -> Result<Box<dyn Solver>, SolverError>;

/// An element assembly routine named by `Bulk Assembly Procedure` or
/// `Boundary Assembly Procedure` (Elmer's 11-argument `BulkAssembly(Model,
/// Solver, dt, Transient, Mass, Damp, Stiff, Force, Element, Nrow, Ncol)`,
/// called through `ExecLocalAssembly`).
pub trait ElementAssembly: Send {
    /// Adds element `e`'s contributions to `local`, which arrives zeroed and
    /// sized for the element's dofs with `mass` and `damp` present.
    /// `ctx` is the solver the routine assembles for
    /// (`CurrentModel % CurrentElement` is `e`).
    fn assemble(
        &mut self,
        ctx: &SolverCtx<'_>,
        e: ElemId,
        dt: f64,
        transient: bool,
        local: &mut LocalSystem,
    ) -> Result<(), SolverError>;
}

/// Builds an assembly routine from its solver section. A closure, so the
/// composition can hand it the basis and quadrature it needs.
pub type AssemblyFactory = Arc<dyn Fn(&ParamMap) -> Result<Box<dyn ElementAssembly>, SolverError> + Send + Sync>;

/// `(library, entry)` -> factory, for solver procedures and for element
/// assembly routines. Names are matched case-insensitively and a library
/// suffix such as `.so` and any directory part are ignored.
#[derive(Default)]
pub struct SolverRegistry {
    map: BTreeMap<(String, String), SolverFactory>,
    assembly: BTreeMap<(String, String), AssemblyFactory>,
}

fn proc_key(library: &str, entry: &str) -> (String, String) {
    let lib = normalize_key(library);
    let lib = lib.strip_suffix(".so").or_else(|| lib.strip_suffix(".dll")).unwrap_or(&lib);
    let lib = lib.rsplit('/').next().unwrap_or(lib).to_string();
    (lib, normalize_key(entry))
}

impl SolverRegistry {
    pub fn new() -> Self {
        Self::default()
    }

    /// Registers e.g. `("HeatSolve", "HeatSolver")`.
    pub fn register(&mut self, library: &str, entry: &str, f: SolverFactory) {
        self.map.insert(proc_key(library, entry), f);
    }

    pub fn get(&self, library: &str, entry: &str) -> Option<SolverFactory> {
        self.map.get(&proc_key(library, entry)).copied()
    }

    /// Registers an element assembly routine, e.g.
    /// `("PoissonAssembly", "BulkAssembly")`.
    pub fn register_assembly(&mut self, library: &str, entry: &str, f: AssemblyFactory) {
        self.assembly.insert(proc_key(library, entry), f);
    }

    pub fn assembly(&self, library: &str, entry: &str) -> Option<AssemblyFactory> {
        self.assembly.get(&proc_key(library, entry)).cloned()
    }
}

/// Reads a `Procedure` keyword: a `Dependent` procedure value, or a string
/// holding the two (optionally quoted) names.
pub fn procedure_of(params: &ParamMap) -> Option<(String, String)> {
    procedure_value(params, "procedure")
}

/// [`procedure_of`] for any procedure-valued keyword (`Bulk Assembly
/// Procedure`, ...).
pub fn procedure_value(params: &ParamMap, key: &str) -> Option<(String, String)> {
    match params.get(key)? {
        Value::Dependent(d) => match &d.kind {
            elmer_core::DependentKind::Procedure { library, entry } => Some((library.clone(), entry.clone())),
            _ => None,
        },
        Value::Str(s) | Value::File(s) => {
            let parts: Vec<&str> = s
                .split('"')
                .map(str::trim)
                .filter(|t| !t.is_empty())
                .flat_map(|t| t.split_whitespace())
                .collect();
            match parts.as_slice() {
                [lib, entry] => Some((lib.to_string(), entry.to_string())),
                _ => None,
            }
        }
        _ => None,
    }
}

/// What a running solver sees: the simulation (fields, other sections),
/// the mesh, the message sink and the communicator, focused on one solver
/// Dirichlet values `(row, value)` and the rows set as a whole
/// ([`SolverCtx::dirichlet_values_with_rows`]).
pub type DirichletRows = (Vec<(u32, f64)>, Vec<crate::backend::DirectRow>);

/// slot.
pub struct SolverCtx<'a> {
    pub sim: &'a mut Simulation,
    pub mesh: &'a dyn MeshView,
    pub log: &'a dyn Logger,
    pub comm: &'a dyn Communicator,
    pub(crate) slot: usize,
    /// The run's first mesh (`Model % Meshes`' head) while this solver runs
    /// on a solver mesh of its own ([`SolverCtx::first_mesh`],
    /// [`SolverCtx::main_mesh`]).
    first: Option<&'a dyn MeshView>,
}

/// A local system of `n` rows over `slots` slots: `dofs` rows per slot.
fn sizes_match(n: usize, slots: usize) -> bool {
    if slots == 0 {
        n == 0
    } else {
        n.is_multiple_of(slots)
    }
}

impl<'a> SolverCtx<'a> {
    pub fn new(
        sim: &'a mut Simulation,
        slot: usize,
        mesh: &'a dyn MeshView,
        log: &'a dyn Logger,
        comm: &'a dyn Communicator,
    ) -> Self {
        Self { sim, mesh, log, comm, slot, first: None }
    }

    /// The run's first mesh, the one a solver of a mesh of its own reaches
    /// as `Model % Meshes` (or another solver's `Solver % Mesh`): `mesh`
    /// itself when the solver runs on it. `None` when this context was made
    /// without it for a solver of another mesh.
    pub fn first_mesh(&self) -> Option<&'a dyn MeshView> {
        if self.sim.meshes.active == 0 || self.sim.meshes.is_empty() {
            return Some(self.mesh);
        }
        self.first
    }

    /// The variables of the run's first mesh (`Mesh % Variables` of
    /// [`first_mesh`](Self::first_mesh)): the active list when the solver
    /// runs on it, the parked one otherwise.
    pub fn first_mesh_vars(&self) -> Option<&crate::variable::VariableStore> {
        self.sim.mesh_vars(0)
    }

    /// The context of a solver on a solver mesh (`mesh`), with `first` the
    /// run's first mesh.
    pub(crate) fn with_first_mesh(mut self, first: Option<&'a dyn MeshView>) -> Self {
        self.first = first;
        self
    }

    /// `Model % Meshes` seen from a solver on a solver mesh of its own
    /// (`Solver % Mesh`, DistributeSource's `GlobalMesh`): the run's first
    /// mesh, its variable list and the solvers on it, read-only. `None` for
    /// a solver on the first mesh. Its variables change only through
    /// [`Self::set_main_mesh_values`].
    pub fn main_mesh(&self) -> Option<crate::multimesh::MainMesh<'_>> {
        let mesh = self.first?;
        let vars = self.sim.meshes.parked_vars(0)?;
        Some(crate::multimesh::MainMesh { mesh, vars, slots: &self.sim.slots })
    }

    /// `VariableGet( Model % Meshes % Variables, name ) % Values = values`
    /// from a solver on a solver mesh: the values of an existing variable
    /// of the run's first mesh, replaced whole (same length; its `Perm`
    /// stays).
    pub fn set_main_mesh_values(&mut self, name: &str, values: Vec<f64>) -> Result<(), SolverError> {
        if self.first.is_none() {
            return Err(SolverError::fatal("set_main_mesh_values", "the solver runs on the first mesh"));
        }
        let store = self
            .sim
            .meshes
            .parked_vars_mut(0)
            .ok_or_else(|| SolverError::fatal("set_main_mesh_values", "the first mesh's variables are not parked"))?;
        let id = store
            .id(&elmer_core::normalize_key(name))
            .ok_or_else(|| SolverError::fatal("set_main_mesh_values", format!("no variable {name} on the first mesh")))?;
        let v = store.by_id_mut(id);
        if v.values.len() != values.len() {
            return Err(SolverError::fatal(
                "set_main_mesh_values",
                format!("{name} has {} values, not {}", v.values.len(), values.len()),
            ));
        }
        v.values = values;
        v.values_changed = true;
        Ok(())
    }

    /// 1-based Elmer solver id.
    /// `Solver % TimesVisited` (this visit counted).
    pub fn times_visited(&self) -> usize {
        self.sim.slots[self.slot].times_visited
    }

    pub fn solver_id(&self) -> usize {
        self.sim.slots[self.slot].id
    }

    /// The `Solver n` section.
    /// The running solver's section, to rewrite a keyword the framework
    /// reads later (Elmer's `ListAddLogical( Solver % Values, ... )`).
    pub fn params_mut(&mut self) -> &mut ParamMap {
        &mut self.sim.slots[self.slot].params
    }

    pub fn params(&self) -> &ParamMap {
        &self.sim.slots[self.slot].params
    }

    pub fn simulation_params(&self) -> &ParamMap {
        &self.sim.model.simulation
    }

    pub fn constants(&self) -> &ParamMap {
        &self.sim.model.constants
    }

    /// The first value of a global variable (`time`, `timestep size`, ...).
    pub fn scalar(&self, name: &str) -> Option<f64> {
        self.sim.vars.scalar(name)
    }

    /// Registers the solver's `BoundaryWaveFlux` for its `Constraint Modes
    /// EM Wave` fluxes ([`crate::WaveFluxFn`]).
    pub fn set_wave_flux(&mut self, f: crate::constraint_modes::WaveFluxFn) {
        self.sim.slots[self.slot].wave_flux = Some(f);
    }

    /// The solver's primary variable name, if it has one.
    pub fn variable_name(&self) -> Option<&str> {
        let id = self.sim.slots[self.slot].variable?;
        Some(&self.sim.vars.by_id(id).name)
    }

    /// `ComponentName(Solver % Variable, i)` in dof order: the declared
    /// component names or `"<name> i"`; empty for a scalar or no variable.
    pub fn component_names(&self) -> Vec<String> {
        self.sim.slots[self.slot].variable.map(|id| self.sim.vars.component_names(id)).unwrap_or_default()
    }

    /// Where `Element % hK` and `Element % StabilizationMK` of element `e`
    /// of the solver's mesh come from ([`crate::stab`]).
    pub fn element_stab_source(&self, e: ElemId) -> Result<crate::stab::StabOrigin<'_>, SolverError> {
        let m = self.sim.slots[self.slot].mesh_ix;
        let stab = self
            .sim
            .stab
            .get(m)
            .filter(|s| s.n_elements() == self.mesh.n_bulk() + self.mesh.n_boundary())
            .ok_or_else(|| SolverError::fatal("MeshStabParams", "no stabilization parameters for the solver's mesh"))?;
        stab.source(e)
            .ok_or_else(|| SolverError::fatal("MeshStabParams", format!("element {} beyond the solver's mesh", e.0)))
    }

    /// `DisplaceMesh( Solver % Mesh, .., 1, Perm, .. )`'s recomputation of
    /// `Element % hK` and `Element % StabilizationMK` ([`crate::stab`]),
    /// after the caller moved the nodes; `perm` `None` for every node.
    pub fn stab_after_displace(&mut self, perm: Option<&[u32]>) {
        let m = self.sim.slots[self.slot].mesh_ix;
        self.sim.stab_displaced(m, self.mesh, perm);
    }

    /// `MeshStabParams( Solver % Mesh )` after the caller moved the nodes
    /// ([`crate::stab`]).
    pub fn stab_mesh_params(&mut self) -> Result<(), SolverError> {
        let m = self.sim.slots[self.slot].mesh_ix;
        self.sim.stab_mesh_params(m, self.mesh)
    }

    /// `MoveBoundary`'s `StabParam` on every bulk element of the solver's
    /// mesh after the caller moved the nodes ([`crate::stab`]).
    pub fn stab_after_free_surface(&mut self) {
        let m = self.sim.slots[self.slot].mesh_ix;
        self.sim.stab_free_surface(m, self.mesh);
    }

    pub fn primary(&self) -> Option<FieldRef<'_>> {
        let id = self.sim.slots[self.slot].variable?;
        Some(self.sim.vars.by_id(id).field_ref())
    }

    pub fn primary_mut(&mut self) -> Option<FieldMut<'_>> {
        let id = self.sim.slots[self.slot].variable?;
        Some(self.sim.vars.by_id_mut(id).field_mut())
    }

    /// Any primary variable by name.
    pub fn variable(&self, name: &str) -> Option<FieldRef<'_>> {
        self.sim.vars.get(name).map(|v| v.field_ref())
    }

    pub fn variable_mut(&mut self, name: &str) -> Option<FieldMut<'_>> {
        self.sim.vars.get_mut(name).map(|v| v.field_mut())
    }

    /// A primary variable or a component alias (`"displacement 2"`).
    pub fn component(&self, name: &str) -> Option<Strided<'_>> {
        self.sim.vars.strided(name)
    }

    pub fn component_mut(&mut self, name: &str) -> Option<StridedMut<'_>> {
        self.sim.vars.strided_mut(name)
    }

    /// The share of a face (or boundary) element's contribution this
    /// partition assembles (`DefaultUpdateEquations` in parallel,
    /// DefUtils.F90:4815): `None` when its parents are all on other
    /// partitions, `0.5` when one of two is, else `1.0`. Always `1.0`
    /// without halo elements, and on a solver's own mesh (the halo flags are
    /// the first mesh's).
    pub fn partition_share(&self, parents: [Option<ElemId>; 2]) -> Option<f64> {
        let Some(h) = self.sim.halo_elements().filter(|_| self.sim.slots[self.slot].mesh_ix == 0) else {
            return Some(1.0);
        };
        let halo = |e: ElemId| h[e.0 as usize];
        match parents {
            [Some(l), Some(r)] => match (halo(l), halo(r)) {
                (true, true) => None,
                (false, false) => Some(1.0),
                _ => Some(0.5),
            },
            [Some(p), None] | [None, Some(p)] => (!halo(p)).then_some(1.0),
            [None, None] => Some(1.0),
        }
    }

    /// The share of element `e`'s local system that every
    /// `DefaultUpdate...` adds: [`partition_share`](Self::partition_share)
    /// of a boundary element's parents (its own partition does not matter),
    /// nothing for another partition's bulk element (DefUtils.F90:4815-4845,
    /// and the same block in DefaultUpdatePrec, -Mass, -Damp, -Force).
    pub(crate) fn element_share(&self, e: ElemId) -> Option<f64> {
        if self.sim.halo_elements().is_none() {
            return Some(1.0);
        }
        if (e.0 as usize) < self.mesh.n_bulk() {
            return self.partition_share([Some(e), None]);
        }
        self.partition_share(self.mesh.element(e).parents)
    }

    /// Bulk elements the solver is active on, in mesh order
    /// (`Solver % ActiveElements`).
    pub fn active_elements(&self) -> impl Iterator<Item = ElemId> + '_ {
        self.sim.slots[self.slot].active.iter().copied()
    }

    /// Whether this rank owns each mesh node; `None` in a serial run.
    pub fn node_owned(&self) -> Option<&[bool]> {
        self.sim.node_owned()
    }

    /// Each shared node's sum over its holders (per mesh node), this rank's
    /// own value first; nothing in a serial run. Collective.
    pub fn nodes_sum(&self, v: &mut [f64]) -> Result<(), SolverError> {
        match &self.sim.backends.nodes {
            Some(n) => n.sum_shared(v),
            None => Ok(()),
        }
    }

    /// Each shared node's least value over its holders (per mesh node);
    /// nothing in a serial run. Collective.
    pub fn nodes_min(&self, v: &mut [f64]) -> Result<(), SolverError> {
        match &self.sim.backends.nodes {
            Some(n) => n.min_shared(v),
            None => Ok(()),
        }
    }

    /// Each shared node's greatest value over its holders (per mesh node);
    /// nothing in a serial run. Collective.
    pub fn nodes_max(&self, v: &mut [f64]) -> Result<(), SolverError> {
        match &self.sim.backends.nodes {
            Some(n) => n.max_shared(v),
            None => Ok(()),
        }
    }

    /// The active elements plus, in a partitioned run with halo elements,
    /// the halo bulk elements whose body has the solver: what
    /// `CheckElementEquation` loops (`InitialPermutation`, `CreateNodalPerm`)
    /// take, in mesh order.
    pub fn equation_elements(&self) -> Vec<ElemId> {
        self.sim.active_with_halo(&self.sim.slots[self.slot], self.mesh)
    }

    /// Boundary elements that carry a boundary condition, in mesh order.
    pub fn boundary_elements(&self) -> impl Iterator<Item = ElemId> + '_ {
        let nb = self.mesh.n_bulk() as u32;
        let foreign = self.sim.foreign_boundary();
        (nb..nb + self.mesh.n_boundary() as u32)
            .map(ElemId)
            .filter(move |&e| !foreign.is_some_and(|f| f[e.0 as usize]))
            .filter(|&e| self.bc_id(e).is_some())
    }

    /// The boundary elements of other partitions that a partitioned run
    /// imported for the radiation factors (`RadiationParallelMeshDistribute`),
    /// with a boundary condition; none in a serial run.
    pub fn foreign_boundary_elements(&self) -> impl Iterator<Item = ElemId> + '_ {
        let nb = self.mesh.n_bulk() as u32;
        let foreign = self.sim.foreign_boundary();
        (nb..nb + self.mesh.n_boundary() as u32)
            .map(ElemId)
            .filter(move |&e| foreign.is_some_and(|f| f[e.0 as usize]))
            .filter(|&e| self.bc_id(e).is_some())
    }

    /// `GlobalDOFs` of a node: its global id in a partitioned mesh, its
    /// 1-based index otherwise.
    pub fn node_gid(&self, n: u32) -> u64 {
        self.sim.node_gids().map_or(u64::from(n) + 1, |g| g[n as usize])
    }

    /// `Element % GElementIndex`: the global element id of a partitioned
    /// mesh, the 1-based element index otherwise.
    pub fn element_gid(&self, e: ElemId) -> u64 {
        self.sim.element_gids().map_or(u64::from(e.0) + 1, |g| g[e.0 as usize])
    }

    /// Body, equation, material, body force and initial condition of a
    /// bulk element. `None` if the element's tag maps to no body.
    /// The sections of element `e`'s body; a boundary element has one only
    /// through its BC's `Body Id` ([`Model::boundary_body`]).
    pub fn body_params(&self, e: ElemId) -> Option<BodyParams<'_>> {
        let tag = self.mesh.element(e).tag;
        let b = if (e.0 as usize) < self.mesh.n_bulk() {
            self.sim.model.body_of_tag(tag)?
        } else {
            self.sim.model.boundary_body(tag)?
        };
        self.sim.model.body_params(b)
    }

    /// 1-based boundary condition id of a boundary element.
    pub fn bc_id(&self, e: ElemId) -> Option<usize> {
        if (e.0 as usize) < self.mesh.n_bulk() {
            return None;
        }
        self.sim.model.bc_of_tag(self.mesh.element(e).tag)
    }

    pub fn bc_params(&self, e: ElemId) -> Option<&ParamMap> {
        self.bc_id(e).map(|i| &self.sim.model.boundary_conditions[i - 1])
    }

    /// Global equation indices of an element's dofs: `slot * dofs + k` for
    /// each node, [`NO_DOF`] where the node is not in the system (Elmer
    /// GetElementDOFs + Perm).
    pub fn element_dofs(&self, e: ElemId, out: &mut Vec<u32>) {
        out.clear();
        let Some(id) = self.sim.slots[self.slot].variable else {
            return;
        };
        let v = self.sim.vars.by_id(id);
        let dofs = v.dofs as u32;
        if let Some(d) = &self.sim.slots[self.slot].dofs {
            let mut slots = Vec::new();
            d.element_slots(e, &mut slots);
            for s in slots {
                match s {
                    NO_DOF => out.extend(std::iter::repeat_n(NO_DOF, dofs as usize)),
                    s => out.extend((0..dofs).map(|k| s * dofs + k)),
                }
            }
            return;
        }
        for &n in self.mesh.element(e).nodes {
            match v.slot(n) {
                Some(s) => out.extend((0..dofs).map(|k| s as u32 * dofs + k)),
                None => out.extend(std::iter::repeat_n(NO_DOF, dofs as usize)),
            }
        }
    }

    /// Builds this solver's permutation again with extra list-matrix rows
    /// `(node, coupled nodes)` (`MakeListMatrix`'s radiation couplings, which
    /// Elmer has before `OptimizeBandwidth`), for a solver's `init`, before
    /// its matrix exists. Every variable on the old permutation is carried
    /// over node by node. `false` when nothing changed: a non-nodal solver,
    /// a matrix already made, or a backend that keeps its permutation.
    pub fn reorder_perm(&mut self, extra: &[(u32, Vec<u32>)]) -> Result<bool, SolverError> {
        let slot = &self.sim.slots[self.slot];
        let (Some(old), Some(b)) = (slot.perm.clone(), self.sim.backends.assembly.as_ref()) else {
            return Ok(false);
        };
        if slot.dofs.is_some() || slot.system.is_some() {
            return Ok(false);
        }
        let Some(new) = b.build_perm_coupled(self.mesh, &slot.active, &slot.params, extra)? else {
            return Ok(false);
        };
        if *new.perm == *old {
            return Ok(false);
        }
        let new: Arc<[u32]> = new.perm.into();
        // The radiation branch may number nodes the old Perm had not (a
        // partitioned run's imported radiation nodes): the values grow.
        let (n_old, n_new) = (
            old.iter().filter(|&&p| p != NO_DOF).count(),
            new.iter().filter(|&&p| p != NO_DOF).count(),
        );
        let remap = |values: &mut Vec<f64>, dofs: usize| {
            let len = if n_old > 0 && values.len() == n_old * dofs { n_new * dofs } else { values.len() };
            let mut out = vec![0.0; len];
            for (&o, &n) in old.iter().zip(new.iter()) {
                if o != NO_DOF && n != NO_DOF {
                    for c in 0..dofs {
                        out[n as usize * dofs + c] = values[o as usize * dofs + c];
                    }
                }
            }
            *values = out;
        };
        let ids: Vec<_> = self
            .sim
            .vars
            .iter()
            .filter(|(_, v)| v.perm.as_ref().is_some_and(|p| Arc::ptr_eq(p, &old)))
            .map(|(id, _)| id)
            .collect();
        for id in ids {
            let v = self.sim.vars.by_id_mut(id);
            let dofs = v.dofs;
            remap(&mut v.values, dofs);
            for p in &mut v.prev_values {
                remap(p, dofs);
            }
            for p in [&mut v.nonlin_values, &mut v.steady_values, &mut v.delta_values].into_iter().flatten() {
                remap(p, dofs);
            }
            v.perm = Some(new.clone());
        }
        self.sim.slots[self.slot].perm = Some(new);
        Ok(true)
    }

    /// The element blocks of `VankaCreate` (VankaCreate.F90:111, `Vanka
    /// Mode = 0`) when the section asks for the Vanka preconditioner: each
    /// active element's rows `DOFs*(Perm(Indexes)-1)+dof`.
    fn vanka_blocks(&self) -> Option<crate::vanka::Blocks> {
        if !crate::vanka::wanted(self.params()) {
            return None;
        }
        let id = self.sim.slots[self.slot].variable?;
        let dofs = self.sim.vars.by_id(id).dofs;
        let mut slots = Vec::new();
        let blocks = self
            .active_elements()
            .map(|e| {
                self.element_slots(e, &mut slots);
                slots
                    .iter()
                    .filter(|&&s| s != NO_DOF)
                    .flat_map(|&s| (0..dofs as u32).map(move |d| dofs as u32 * s + d))
                    .collect()
            })
            .collect();
        Some(blocks)
    }

    /// Perm slot of each element node, [`NO_DOF`] where the node is not in
    /// the system (Elmer `Perm(Indexes)`), as the assembly glue takes it.
    pub fn element_slots(&self, e: ElemId, out: &mut Vec<u32>) {
        out.clear();
        let Some(id) = self.sim.slots[self.slot].variable else {
            return;
        };
        if let Some(d) = &self.sim.slots[self.slot].dofs {
            d.element_slots(e, out);
            return;
        }
        let v = self.sim.vars.by_id(id);
        out.extend(
            self.mesh
                .element(e)
                .nodes
                .iter()
                .map(|&n| v.slot(n).map_or(NO_DOF, |s| s as u32)),
        );
    }

    /// `Mesh % PeriodicFlip(Indexes(1:nd))` of element `e`'s local
    /// functions while `Solver % PeriodicFlipActive` (`Apply Conforming
    /// BCs` with an antisymmetric or flipped pair in the field): by the
    /// layout's dof indexes, else by the element nodes. `None` otherwise.
    pub fn conforming_flips(&self, e: ElemId) -> Option<Vec<bool>> {
        let slot = &self.sim.slots[self.slot];
        if !slot.conforming_flip {
            return None;
        }
        match &slot.dofs {
            Some(d) => {
                let mut f = Vec::new();
                d.element_flips(e, &mut f);
                Some(f)
            }
            None => {
                let map = self.sim.backends.conforming.as_ref()?;
                Some(self.mesh.element(e).nodes.iter().map(|&n| map.flipped(n)).collect())
            }
        }
    }

    /// `Mesh % PeriodicFlip` (by dof index) while `Solver %
    /// PeriodicFlipActive`; `None` otherwise.
    pub fn periodic_flip(&self) -> Option<Vec<bool>> {
        if !self.sim.slots[self.slot].conforming_flip {
            return None;
        }
        self.sim.backends.conforming.as_ref().map(|m| m.flip.clone())
    }

    /// The solver's non-nodal dofs (`Element = "p:..."`), when a
    /// [`crate::DofsBackend`] numbered them: kernels take the element basis,
    /// rule, node order and bubble count from it.
    pub fn solver_dofs(&self) -> Option<&dyn crate::SolverDofs> {
        self.sim.slots[self.slot].dofs.as_deref()
    }

    /// `Linear System Block Mode` without `Block Solvers` (BlockSolveExt
    /// splitting the solver's own matrix) for a system the solver assembled
    /// and keeps itself, in its slot's dof order (or `Linear System Solver =
    /// Block` with such a split, SolveLinearSystem's scaling included): `x` holds the initial
    /// guess and gets the solution. Call
    /// [`block_solve_own_done`](Self::block_solve_own_done) after it.
    pub fn block_solve_own_system(
        &self,
        a: &elmer_core::CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<(), SolverError> {
        crate::block_own::solve_system(self, a, b, x)
    }

    /// BlockSolveInt allocated the solver's block matrix (`TotMatrix`).
    pub fn block_solve_own_done(&mut self) {
        crate::block_own::mark_block_matrix(self.sim, self.slot);
    }

    /// Whether SolveLinearSystem calls BlockSolveExt (`Linear System Solver
    /// = Block`): [`block_solve_own_system`](Self::block_solve_own_system)
    /// then scales the system around the block solve.
    pub fn block_linear_solver(&self) -> bool {
        crate::block_alias::is_block(self.params())
    }

    /// Whether `default_solve` goes through `Linear System Block Mode`.
    pub fn block_mode(&self) -> bool {
        crate::block_mode::active(self.params())
    }

    /// [`solver_dofs`](Self::solver_dofs) of solver `id` (1-based): what
    /// `GetElementDOFs(.., USolver = Model % Solvers(id))` reads.
    pub fn solver_dofs_of(&self, id: usize) -> Option<&dyn crate::SolverDofs> {
        self.sim.slots.iter().find(|s| s.id == id).and_then(|s| s.dofs.as_deref())
    }

    /// `key` of `section` on boundary element `e` at the boundary points
    /// `uvw`, when it depends on an integration-point variable
    /// (`ListGetElementReal(.., GaussPoint)` with `EvaluateAtIp`); `None`
    /// when it is absent or depends on none, for the nodal path.
    pub fn boundary_real_at_ips(
        &self,
        section: &ParamMap,
        key: &str,
        e: ElemId,
        uvw: &[[f64; 3]],
    ) -> Result<Option<Vec<f64>>, SolverError> {
        match section.get(key) {
            Some(v) if crate::exported::depends_on_ip(self.sim, v) => {
                crate::exported::boundary_ip_values(self.sim, self.mesh, v, e, uvw).map(Some)
            }
            _ => Ok(None),
        }
    }

    /// The coordinates of this solver's p dof slots past the nodes, when
    /// `Follow P Curvature` set them.
    pub fn p_geometry(&self) -> Option<std::collections::BTreeMap<u32, [f64; 3]>> {
        let coords = self.sim.p_coords.as_ref()?;
        let d = self.solver_dofs()?;
        let perm = d.perm();
        let n = self.mesh.n_nodes();
        Some(
            perm.perm
                .iter()
                .enumerate()
                .skip(n)
                .filter(|(_, &s)| s != NO_DOF)
                .map(|(g, &s)| (s, coords.get(g).copied().unwrap_or([0.0; 3])))
                .collect(),
        )
    }

    /// Adds `f(slot)` to the p dofs' coordinates (`Mesh % Nodes` past the
    /// nodes, by global index) of this solver's p dofs, creating them as
    /// zeros (`EnlargeCoordinates`).
    pub fn add_p_coords(&mut self, f: &dyn Fn(u32) -> [f64; 3]) {
        let Some(d) = self.solver_dofs() else { return };
        let perm = d.perm().perm.clone();
        let n = self.mesh.n_nodes();
        let coords = self.sim.p_coords.get_or_insert_with(Vec::new);
        if coords.len() < perm.len() {
            coords.resize(perm.len(), [0.0; 3]);
        }
        for (g, &s) in perm.iter().enumerate().skip(n) {
            if s != NO_DOF {
                let d = f(s);
                for a in 0..3 {
                    coords[g][a] += d[a];
                }
            }
        }
    }

    /// The simulation's fields as `elmer-expr` reads them.
    pub fn fields(&self) -> crate::expr::SimFields<'_> {
        crate::expr::SimFields {
            vars: &self.sim.vars,
            mesh: self.mesh,
            dg: self.sim.dg_indexes.as_ref(),
        }
    }

    /// `SetFrictionBoundaries` (BoundaryConditionUtils.F90:2454), part of
    /// SetDirichletBoundaries' variable-level call (`DOF = -1`) for a vector
    /// variable: at every node of a boundary with `Friction BC <var>`, the
    /// tangential row becomes itself minus `Friction Coefficient <var>`
    /// times the normal row (`Normal-Tangential <var>` makes component 1
    /// the normal one, else `Friction Normal Component <var>`), matrix and
    /// right-hand side, once per node in boundary element order.
    fn friction_boundaries(&mut self) -> Result<(), SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(()) };
        let (name, dofs, perm) = {
            let v = self.sim.vars.by_id(id);
            (v.name.to_lowercase(), v.dofs, v.perm.clone())
        };
        let key = format!("friction bc {name}");
        if dofs < 2 || !self.sim.model.boundary_conditions.iter().any(|bc| bc.get(&key).is_some()) {
            return Ok(());
        }
        let Some(perm) = perm else { return Ok(()) };
        if dofs != 2 {
            self.log.warn("SetFrictionBoundaries", "Assumes friction only in 2D system");
        }
        // (row, coefficient, normal component) in the order the Fortran applies them.
        let mut ops: Vec<(usize, f64, usize)> = Vec::new();
        let mut done = vec![false; perm.len()];
        let elems: Vec<ElemId> = self.boundary_elements().collect();
        for e in elems {
            let bc = self.bc_params(e).expect("boundary element with a BC").clone();
            if bc.logical(&key) != Some(true) {
                continue;
            }
            let coeff = self
                .real_at_nodes(&bc, &format!("friction coefficient {name}"), e)?
                .ok_or_else(|| SolverError::fatal("SetFrictionBoundaries", format!("no 'Friction Coefficient {name}'")))?;
            let normal = if bc.logical(&format!("normal-tangential {name}")) == Some(true) {
                1
            } else {
                bc.integer(&format!("friction normal component {name}")).unwrap_or(0).max(0) as usize
            };
            if !(1..=2).contains(&normal) {
                return Err(SolverError::fatal("SetFrictionBoundaries", "Friction Normal Component must be 1 or 2"));
            }
            for (i, &node) in self.mesh.element(e).nodes.iter().enumerate() {
                let j = perm[node as usize];
                if j == elmer_core::NO_DOF || done[j as usize] {
                    continue;
                }
                ops.push((j as usize, coeff[i], normal));
                done[j as usize] = true;
            }
        }
        let sys = self.sim.slots[self.slot]
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("SetFrictionBoundaries", "call default_initialize first"))?;
        let a = &mut sys.matrix;
        for (j, c, normal) in ops {
            let k = dofs * j + normal - 1;
            let k2 = dofs * j + (3 - normal) - 1;
            for l in a.row_ptr[k]..a.row_ptr[k + 1] {
                let col = a.col_idx[l];
                let l2 = (a.row_ptr[k2]..a.row_ptr[k2 + 1]).find(|&l2| a.col_idx[l2] == col).ok_or_else(|| {
                    SolverError::fatal("SetFrictionBoundaries", "normal and tangential rows of different patterns")
                })?;
                a.values[l2] -= c * a.values[l];
            }
            sys.rhs[k2] -= c * sys.rhs[k];
        }
        Ok(())
    }

    /// `ListGetReal(section, key, n, Indexes)`: a scalar keyword at the
    /// nodes of element `e`, `None` when the section lacks it.
    pub fn real_at_nodes(&self, section: &ParamMap, key: &str, e: ElemId) -> Result<Option<Vec<f64>>, SolverError> {
        let Some(v) = section.get(key) else { return Ok(None) };
        let nodes = self.mesh.element(e).nodes;
        self.set_current_element(e);
        let b = &self.sim.backends;
        let fields = self.fields();
        // A dependency may be another keyword of `section` (Lists.F90).
        let sf = crate::expr::SectionFields { inner: &fields, section, matc: b.matc.as_deref(), udfs: &b.udfs, depth: 0 };
        crate::expr::eval_at_nodes_with(v, nodes, &sf, b.matc.as_deref(), &b.udfs).map(Some)
    }

    /// `ListGetElementReal(Handle, Basis, Element)` of a scalar keyword at
    /// the point of element `e` whose basis values are `basis`: evaluated at
    /// the element's nodes and interpolated, or, with `<key> At IP` or an
    /// integration-point variable among its dependencies, evaluated at the
    /// point itself (its dependencies interpolated there). `None` when the
    /// section lacks the keyword.
    pub fn element_real(&self, section: &ParamMap, key: &str, e: ElemId, basis: &[f64]) -> Result<Option<f64>, SolverError> {
        let Some(v) = section.get(key) else { return Ok(None) };
        let nodes = self.mesh.element(e).nodes;
        self.set_current_element(e);
        let fields = self.fields();
        crate::exported::element_real_at_ip(v, section, key, self.sim, &fields, nodes, &basis[..nodes.len()]).map(Some)
    }

    /// `ListGetElementReal(Handle, Basis, Element, GaussPoint = t, Rdim,
    /// Rtensor, DummyVals)` of a handle made by `ListInitElementKeyword(...,
    /// EvaluateAtIp=.TRUE., DummyCount = dummies.len())` (Lists.F90:6986):
    /// the keyword at integration point `t` (1-based) of element `e`, whose
    /// first `dummies.len()` dependencies are the internal variables
    /// `dummies`, the others interpolated with the point's `basis`. A
    /// procedure is called with `n = -t` ([`elmer_expr::current_gauss_point`]).
    /// `(rows, cols, values)` row-major; `None` when the section lacks the
    /// keyword. A dummy name that is a variable is fatal, as in
    /// `ListParseStrToVars`.
    #[allow(clippy::type_complexity)]
    pub fn element_array_at_ip_dummies(
        &self,
        section: &ParamMap,
        key: &str,
        e: ElemId,
        basis: &[f64],
        t: usize,
        dummies: &[f64],
    ) -> Result<Option<(usize, usize, Vec<f64>)>, SolverError> {
        let Some(v) = section.get(key) else { return Ok(None) };
        let b = &self.sim.backends;
        let c = crate::expr::compile_value(v, &b.udfs);
        let k = dummies.len();
        // (Without `k` plain names the evaluation below reports it.)
        if let Some(n) = c.dummy_names(k).and_then(|names| names.into_iter().find(|n| self.sim.vars.id(n).is_some())) {
            return Err(SolverError::fatal(
                "ListParseStrToVars",
                format!("Function has {k} internal variables, use dummy names not: {n}"),
            ));
        }
        let nodes = self.mesh.element(e).nodes;
        self.set_current_element(e);
        let fields = self.fields();
        let sf = crate::expr::SectionFields { inner: &fields, section, matc: b.matc.as_deref(), udfs: &b.udfs, depth: 0 };
        let mut out = vec![0.0; c.ncomp()];
        elmer_expr::set_current_gauss_point(Some(t));
        let r = c.eval_ip_dummies(dummies, nodes, &basis[..nodes.len()], &sf, b.matc.as_deref().unwrap_or(&crate::expr::NoMatc), &mut out);
        elmer_expr::set_current_gauss_point(None);
        r?;
        Ok(Some((c.rows(), c.cols(), out)))
    }

    /// `ListGetRealArray(section, key, ..., Indexes)` at the nodes of `e`:
    /// `(rows, cols, values)`, node-major and row-major within a node;
    /// `None` when the section lacks the keyword.
    #[allow(clippy::type_complexity)]
    pub fn real_array_at_nodes(
        &self,
        section: &ParamMap,
        key: &str,
        e: ElemId,
    ) -> Result<Option<(usize, usize, Vec<f64>)>, SolverError> {
        let Some(v) = section.get(key) else { return Ok(None) };
        let nodes = self.mesh.element(e).nodes;
        self.set_current_element(e);
        let b = &self.sim.backends;
        let fields = self.fields();
        let sf = crate::expr::SectionFields { inner: &fields, section, matc: b.matc.as_deref(), udfs: &b.udfs, depth: 0 };
        crate::expr::eval_array_at_nodes_with(v, nodes, &sf, b.matc.as_deref(), &b.udfs).map(Some)
    }

    /// `ListGetReal(section, key, n, Indexes)` at arbitrary mesh `nodes`
    /// (an edge's, say), `None` when the section lacks the keyword.
    pub fn real_at_node_list(&self, section: &ParamMap, key: &str, nodes: &[u32]) -> Result<Option<Vec<f64>>, SolverError> {
        let Some(v) = section.get(key) else { return Ok(None) };
        let b = &self.sim.backends;
        let fields = self.fields();
        let sf = crate::expr::SectionFields { inner: &fields, section, matc: b.matc.as_deref(), udfs: &b.udfs, depth: 0 };
        crate::expr::eval_at_nodes_with(v, nodes, &sf, b.matc.as_deref(), &b.udfs).map(Some)
    }

    /// What the stored stabilization parameters (`Element % hK`,
    /// `Element % StabilizationMK`) of element `e` were computed from: the
    /// input element for a copy made by MeshExtrude
    /// ([`Simulation::stab_source`]), else the element itself in `dim`
    /// dimensions, at the coordinates they were last computed at
    /// ([`crate::stab`]), or its present ones where no computation ran.
    pub fn stab_element(&self, e: ElemId, dim: usize) -> crate::sim::StabSource {
        if let Some(s) = self.copied_stab(e) {
            return s.clone();
        }
        let el = self.mesh.element(e);
        let xyz = match self.element_stab_source(e) {
            Ok(crate::stab::StabOrigin::Computed { coords, .. }) => el.nodes.iter().map(|&k| coords[k as usize]).collect(),
            _ => el.nodes.iter().map(|&k| self.mesh.coord(k)).collect(),
        };
        crate::sim::StabSource { etype: el.etype, xyz, cdim: dim }
    }

    /// [`Simulation::stab_source`] for a solver on the run's first mesh,
    /// whose elements those are.
    pub fn copied_stab(&self, e: ElemId) -> Option<&crate::sim::StabSource> {
        if self.sim.slots[self.slot].mesh_ix != 0 {
            return None;
        }
        self.sim.stab_source(e)
    }

    /// Makes `e` the `Model % CurrentElement` user functions see
    /// ([`elmer_expr::current_element`]), as `GetActiveElement` /
    /// `GetBoundaryElement` do in the Fortran loops.
    pub fn set_current_element(&self, e: ElemId) {
        let nodes = self.mesh.element(e).nodes;
        elmer_expr::set_current_element(e.0, nodes);
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&n| self.mesh.coord(n)).collect();
        elmer_expr::set_current_coords(&xyz);
    }

    /// `ListGetCReal(section, key)`: a scalar keyword at node 1, so it may
    /// depend on `time` or a field (MATC, tables, procedures). `None` when
    /// the section lacks it.
    pub fn creal(&self, section: &ParamMap, key: &str) -> Result<Option<f64>, SolverError> {
        let b = &self.sim.backends;
        crate::expr::eval_creal(section, key, &self.fields(), b.matc.as_deref(), &b.udfs)
    }

    /// Publishes the current field values to the [`crate::LiveModel`], for a
    /// solver that changed values itself before calling a property that reads
    /// them through a user function. The `default_*` steps do it already.
    pub fn sync_model(&self) {
        self.sim.publish_live();
    }

    /// Applies the field writes user functions queued on the live model
    /// ([`crate::LiveModel::assign`]) since the last call: every value and
    /// every `PrevValues` column of the named variable takes the value, as
    /// the Fortran function's own `P % Values = c; P % PrevValues(:,:) = c`
    /// did during the keyword fetch, then the single values queued with
    /// [`crate::LiveModel::assign_at`]. Call it right after the fetch. An
    /// unknown variable is a fatal error (`VariableGet` gives a null
    /// pointer).
    pub fn apply_assignments(&mut self) -> Result<(), SolverError> {
        let Some(live) = self.sim.live.clone() else { return Ok(()) };
        for (name, value) in live.take_assignments() {
            let id = self.sim.vars.id(&name).ok_or_else(|| SolverError::fatal("VariableGet", format!("no variable '{name}'")))?;
            let v = self.sim.vars.by_id_mut(id);
            v.values.iter_mut().for_each(|x| *x = value);
            v.prev_values.iter_mut().flatten().for_each(|x| *x = value);
            v.values_changed = true;
        }
        // `Var % Values(Var % Perm(el) + k) = value`.
        for w in live.take_indexed_assignments() {
            let id = self.sim.vars.id(&w.var).ok_or_else(|| SolverError::fatal("VariableGet", format!("no variable '{}'", w.var)))?;
            let v = self.sim.vars.by_id_mut(id);
            let base = v.perm.as_ref().and_then(|p| p.get(w.element as usize).copied()).filter(|&p| p != elmer_core::NO_DOF);
            let j = base.map(|p| p as usize + w.k).filter(|&j| j >= 1 && j <= v.values.len()).ok_or_else(|| {
                SolverError::fatal("VariableGet", format!("'{}' has no value {} of element {}", w.var, w.k, w.element + 1))
            })?;
            v.values[j - 1] = w.value;
            v.values_changed = true;
        }
        self.sim.publish_live();
        Ok(())
    }

    /// Asks the run to move to another mesh once this steady-state
    /// iteration is saved (adaptive mesh refinement, [`crate::remesh`]).
    pub fn request_mesh_change(&mut self, change: crate::remesh::MeshChange) {
        // The old mesh as it is now: the interpolation runs here in
        // RefineMesh, before the solver displaces the mesh.
        let coords = (0..self.mesh.n_nodes() as u32).map(|k| self.mesh.coord(k)).collect();
        self.sim.adaptive.pending_coords = Some(coords);
        self.sim.adaptive.pending_var = self.primary().map(|f| f.name.to_string());
        self.sim.adaptive.pending = Some(change);
    }

    /// `Mesh % AdaptiveFinished`: the current mesh needs no more refinement.
    /// A mesh directory read with the runner's reader (an external
    /// mesher's output, `External_ReMesh`).
    pub fn load_mesh(&mut self, dir: &std::path::Path) -> Result<Box<dyn elmer_core::MeshView>, SolverError> {
        match self.sim.adaptive.loader.as_mut() {
            Some(l) => l(dir).map(|m| m as Box<dyn elmer_core::MeshView>),
            None => Err(SolverError::NotWired("a mesh reader (Simulation::set_mesh_loader)".into())),
        }
    }

    pub fn set_adaptive_finished(&mut self, finished: bool) {
        self.sim.adaptive.finished = finished;
    }

    /// `Mesh % AdaptiveDepth` of the current mesh.
    pub fn adaptive_depth(&self) -> usize {
        self.sim.adaptive.depth
    }

    pub fn info(&self, caller: &str, msg: &str, level: u8) {
        self.log.info(caller, msg, level);
    }

    pub fn warn(&self, caller: &str, msg: &str) {
        self.log.warn(caller, msg);
    }

    /// `DefaultStart` (DefUtils.F90:3983), for a solver to call when its
    /// visit begins: `Nonlinear System Reset Newton`, `Nonlinear System
    /// Nullify Guess`, then the `Pre Solvers`. `CutFEM` (of a `CutFEM
    /// Solver`) first puts the cut system in place ([`crate::cutfem`]);
    /// `Harmonic Mode` other than for an eigen analysis is refused.
    pub fn default_start(&mut self) -> Result<(), SolverError> {
        if self.params().logical("cutfem") == Some(true) {
            self.cutfem_start()?;
        }
        if self.params().logical("harmonic mode") == Some(true)
            && self.params().logical("eigen analysis") != Some(true)
            && self.comm.size() > 1
        {
            return Err(SolverError::Unsupported("Harmonic Mode outside an eigen analysis in parallel".into()));
        }
        let eq = self.params().string("equation").unwrap_or_default().to_string();
        self.info("DefaultStart", &format!("Starting solver: {eq}"), 10);
        let slot = &mut self.sim.slots[self.slot];
        if slot.state.newton_active && slot.params.logical("nonlinear system reset newton") == Some(true) {
            slot.state.newton_active = false;
        }
        if slot.params.logical("nonlinear system nullify guess") == Some(true) {
            if let Some(id) = slot.variable {
                self.sim.vars.by_id_mut(id).values.fill(0.0);
            }
        }
        // DefUtils.F90:4074-4079: an adjoint solve freezes the constraint
        // modes (`Matrix % RhsAdjoint` is made where it is used).
        if slot.params.logical("solve adjoint equation") == Some(true) {
            slot.params.insert("Constraint Modes Analysis Frozen", elmer_core::Value::Logical(true));
        }
        self.sim.slots[self.slot].started = true;
        let (mesh, log, comm) = (self.mesh, self.log, self.comm);
        self.sim.run_slave_solvers(self.slot, "Pre Solvers", mesh, log, comm)?;
        self.sim.publish_live();
        Ok(())
    }

    /// `DefaultFinish` (DefUtils.F90:4127), for a solver to call when its
    /// visit is done: the `Post Solvers` run, then `Apply Explicit Control`
    /// updates `cpar` from the new field, then `Solve Adjoint Equation`
    /// solves the adjoint system ([`crate::adjoint`]).
    pub fn default_finish(&mut self) -> Result<(), SolverError> {
        self.sim.slots[self.slot].finished = true;
        // DefUtils.F90:4234: the frozen state's constraint modes.
        crate::constraint_modes::frozen_modes(self)?;
        let (mesh, log, comm) = (self.mesh, self.log, self.comm);
        self.sim.run_slave_solvers(self.slot, "Post Solvers", mesh, log, comm)?;
        self.sim.publish_live();
        if self.params().logical("apply explicit control") == Some(true) {
            crate::control::apply_explicit_control(self)?;
        }
        // DefUtils.F90:4160-4228.
        if self.params().logical("solve adjoint equation") == Some(true) {
            crate::adjoint::solve_adjoint(self)?;
        }
        // DefUtils.F90:4290.
        if self.params().logical("cutfem") == Some(true) {
            self.cutfem_finish()?;
        }
        Ok(())
    }

    /// `DefaultInitialize`: run the `Slave Solvers` and `Nonlinear Pre
    /// Solvers`, create the matrix on first use, then zero the matrix values
    /// and the right-hand side.
    pub fn default_initialize(&mut self) -> Result<(), SolverError> {
        // DefUtils.F90:3897, before the slave solvers.
        if self.params().logical("apply explicit control") == Some(true) {
            crate::control::apply_explicit_control(self)?;
        }
        let (mesh, log, comm) = (self.mesh, self.log, self.comm);
        self.sim.run_slave_solvers(self.slot, "Slave Solvers", mesh, log, comm)?;
        self.sim.run_slave_solvers(self.slot, "Nonlinear Pre Solvers", mesh, log, comm)?;
        self.sim.publish_live();
        self.sim.slots[self.slot].asm = Default::default();
        // ChangeToHarmonicSystem( Solver, .TRUE. ) (DefUtils.F90:3907).
        self.sim.slots[self.slot].harmonic = None;
        // MakeListMatrix's elements: the halo ones too.
        let graph = self.sim.halo_elements().is_some().then(|| self.sim.active_with_halo(&self.sim.slots[self.slot], mesh));
        let sim = &mut *self.sim;
        let slot = &mut sim.slots[self.slot];
        // `Allocate Preconditioning Matrix` (CreateMatrix) / InitializeToZero:
        // the separate preconditioning matrix starts from zero.
        if slot.params.logical("allocate preconditioning matrix") == Some(true) {
            if let Some(sys) = slot.system.as_ref() {
                slot.asm.prec = Some(vec![0.0; sys.matrix.values.len()]);
            }
        }
        // `CreateOdeMatrix` (MainUtils.F90): a solver of a global variable
        // with `Ode Matrix` gets a full `Dofs x Dofs` system.
        if slot.system.is_none() && slot.params.logical("ode matrix") == Some(true) {
            let id = slot
                .variable
                .ok_or_else(|| SolverError::fatal("CreateOdeMatrix", "solver has no variable"))?;
            let v = sim.vars.by_id(id);
            if v.kind != elmer_core::FieldKind::Global {
                return Err(SolverError::Unsupported("Ode Matrix for a variable that is not global".into()));
            }
            let n = v.dofs;
            let matrix = elmer_core::CsrMatrix {
                nrows: n,
                ncols: n,
                row_ptr: (0..=n).map(|i| i * n).collect(),
                col_idx: (0..n * n).map(|k| (k % n) as u32).collect(),
                values: vec![0.0; n * n],
                diag: Some((0..n).map(|i| i * n + i).collect()),
            };
            let global_mass = slot.params.logical("use global mass matrix") == Some(true)
                || slot.params.logical("harmonic mode") == Some(true);
            let mass = (slot.nof_eigen > 0 || global_mass).then(|| matrix.clone());
            let damp = (slot.time_order >= 2).then(|| matrix.clone());
            slot.system = Some(LinearSystem { matrix, rhs: vec![0.0; n], mass, damp });
        }
        if slot.system.is_none() {
            let backend = sim
                .backends
                .assembly
                .as_ref()
                .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
            let id = slot
                .variable
                .ok_or_else(|| SolverError::fatal("DefaultInitialize", "solver has no variable"))?;
            let perm = slot
                .perm
                .clone()
                .ok_or_else(|| SolverError::fatal("DefaultInitialize", "solver variable has no permutation"))?;
            let v = sim.vars.by_id(id);
            let perm = Perm {
                perm: perm.to_vec(),
                n_slots: v.values.len() / v.dofs,
            };
            let matrix = match &slot.dofs {
                Some(d) => d.create_matrix(v.dofs),
                None => backend.create_matrix(self.mesh, graph.as_deref().unwrap_or(&slot.active), &perm, v.dofs),
            };
            let n = matrix.nrows;
            // `Matrix % MassValues` of an eigen solver, or of a solver with
            // `Use Global Mass Matrix`, on the same pattern.
            let global_mass = slot.params.logical("use global mass matrix") == Some(true)
                || slot.params.logical("harmonic mode") == Some(true);
            let mass = (slot.nof_eigen > 0 || global_mass).then(|| matrix.clone());
            slot.system = Some(LinearSystem { matrix, rhs: vec![0.0; n], mass, damp: None });
        }
        // A harmonic eigen analysis's DampValues (DefaultUpdateDamp) start
        // each assembly from zero, as do those of a second-order solver with
        // `Use Global Mass Matrix`.
        let harmonic_eigen = slot.params.logical("harmonic mode") == Some(true)
            || (slot.time_order >= 2 && slot.params.logical("use global mass matrix") == Some(true));
        let sys = slot.system.as_mut().expect("system created above");
        sys.matrix.values.iter_mut().for_each(|v| *v = 0.0);
        sys.rhs.iter_mut().for_each(|v| *v = 0.0);
        if let Some(m) = sys.mass.as_mut() {
            m.values.iter_mut().for_each(|v| *v = 0.0);
        }
        if let (Some(d), true) = (sys.damp.as_mut(), harmonic_eigen) {
            d.values.iter_mut().for_each(|v| *v = 0.0);
        }
        // DefUtils.F90:3916-3952: the mesh moved by the solution for the n-t
        // normals and the nonlinear projectors, then moved back.
        let contact = self.contact_backend()?;
        if let Some(c) = &contact {
            c.begin_initialize(self)?;
        }
        self.setup_normal_tangential()?;
        if let Some(c) = &contact {
            c.initialize(self)?;
        }
        // DefUtils.F90:3973: solvers that contribute to this assembly.
        let (mesh, log, comm) = (self.mesh, self.log, self.comm);
        self.sim.run_slave_solvers(self.slot, "Assembly Solvers", mesh, log, comm)
    }

    /// DefaultInitialize (DefUtils.F90:3910-3943): a vector variable with a
    /// `Normal-Tangential <var>` boundary gets its n-t system, the boundary
    /// normals averaged again at each call.
    fn setup_normal_tangential(&mut self) -> Result<(), SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(()) };
        let v = self.sim.vars.by_id(id);
        if v.dofs <= 1 {
            return Ok(());
        }
        let name = crate::nt::nt_name(&v.name);
        if !self.sim.model.boundary_conditions.iter().any(|bc| bc.logical(&name) == Some(true)) {
            self.sim.slots[self.slot].nt = None;
            return Ok(());
        }
        // DefUtils.F90:3923-3952: `Displace Mesh At Init` (StressSolve_Init's
        // default) moves the mesh by the solution for the n-t normals, then
        // back by subtraction; mortar contact moves it itself.
        let displace = self.params().logical("displace mesh at init") == Some(true)
            && self.params().logical("apply contact bcs") != Some(true);
        let moved = if displace {
            let v = self.sim.vars.by_id(id);
            let (dofs, values) = (v.dofs, v.values.clone());
            let perm = v.perm.as_deref().ok_or_else(|| SolverError::fatal("DefaultInitialize", "solver variable has no permutation"))?.to_vec();
            match crate::node_mover::mover() {
                Some(m) => {
                    let base: Vec<[f64; 3]> = (0..self.mesh.n_nodes() as u32).map(|n| self.mesh.coord(n)).collect();
                    let x = crate::node_mover::displaced(&base, &values, 1.0, &perm, dofs);
                    m(&x);
                    // DisplaceMesh(.., 1, ..) recomputes Element % hK.
                    self.stab_after_displace(Some(&perm));
                    Some((m, x, values, perm, dofs))
                }
                None if values.iter().any(|&v| v != 0.0) => {
                    return Err(SolverError::Unsupported("Displace Mesh At Init without the runner's node mover".into()));
                }
                None => {
                    self.stab_after_displace(Some(&perm));
                    None
                }
            }
        } else {
            None
        };
        let projectors = self
            .sim
            .backends
            .assembly
            .as_ref()
            .map(|b| b.nodal_periodic_projectors())
            .unwrap_or_default();
        let bc_of = |e: ElemId| self.bc_id(e);
        let nt = crate::nt::NtSystem::build(
            self.mesh,
            &self.sim.model,
            &bc_of,
            &name,
            self.mesh.dim(),
            &projectors,
            self.sim.backends.fe.as_ref(),
        );
        if let Some((m, x, values, perm, dofs)) = moved {
            m(&crate::node_mover::displaced(&x, &values, -1.0, &perm, dofs));
        }
        let nt = nt?;
        if let Some(nt) = nt.as_ref().filter(|_| self.sim.model.simulation.logical("save averaged normals") == Some(true)) {
            let v = nt.averaged_normals();
            match self.sim.vars.get_mut("averaged normals") {
                // VariableGet: the existing variable keeps its Perm and
                // takes the new normals.
                Some(old) => {
                    old.values = v.values;
                    old.values_changed = true;
                }
                None => {
                    self.sim.vars.add(v)?;
                }
            }
        }
        self.sim.slots[self.slot].nt = nt;
        Ok(())
    }

    /// `Solver % NOFEigenValues`: the eigenpairs this solver's `Eigen
    /// Analysis` computes, 0 when it does none. A solver assembles its mass
    /// matrix with [`default_update_mass`](Self::default_update_mass) when
    /// this is positive.
    pub fn nof_eigen(&self) -> usize {
        self.sim.slots[self.slot].nof_eigen
    }

    /// `DefaultUpdateDamp`: add an element damping matrix to `Matrix %
    /// DampValues`, allocated (zero, on the matrix's pattern) by the first
    /// call as DefaultUpdateDamp does. Only a harmonic eigen analysis reads
    /// it; for any other solve this does nothing.
    pub fn default_update_damp(&mut self, damp: &[f64], e: ElemId) -> Result<(), SolverError> {
        if self.is_passive(e)? {
            return Ok(());
        }
        let Some(share) = self.element_share(e) else { return Ok(()) };
        let mut idx = Vec::new();
        self.element_slots(e, &mut idx);
        let flips = self.conforming_flips(e);
        self.add_damp(&shared(damp, share), &idx, flips.as_deref())
    }

    /// [`default_update_damp`](Self::default_update_damp) at the slots
    /// given (`DefaultUpdateDamp(B, UElement=Face)` of a mesh face whose
    /// DOFs the solver gathered from the parent). Refused with an active
    /// `PeriodicFlip`: the slots do not say which couplings change sign.
    pub fn update_damp_at(&mut self, damp: &[f64], idx: &[u32], e: ElemId) -> Result<(), SolverError> {
        if self.sim.slots[self.slot].conforming_flip {
            return Err(SolverError::Unsupported("DefaultUpdateDamp of a mesh face with antisymmetric conforming couplings".into()));
        }
        let Some(share) = self.element_share(e) else { return Ok(()) };
        self.add_damp(&shared(damp, share), idx, None)
    }

    fn add_damp(&mut self, damp: &[f64], idx: &[u32], flips: Option<&[bool]>) -> Result<(), SolverError> {
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let n = (damp.len() as f64).sqrt().round() as usize;
        if n * n != damp.len() {
            return Err(SolverError::fatal("DefaultUpdateDamp", "element damping matrix is not square"));
        }
        let mut local = LocalSystem { n, stiff: damp.to_vec(), mass: None, damp: None, force: vec![0.0; n] };
        // DefaultUpdateDampR flips the antisymmetric conforming couplings.
        if let Some(f) = flips {
            crate::conforming::flip_local_by(&mut local, f);
        }
        let slot = &mut sim.slots[self.slot];
        // `Matrix % DampValues`: a `Harmonic Mode` solver's (eigen or not),
        // or of a second-order solver with `Use Global Mass Matrix`.
        let harmonic_eigen = slot.params.logical("harmonic mode") == Some(true);
        let global_2nd = slot.time_order >= 2 && slot.params.logical("use global mass matrix") == Some(true);
        if !harmonic_eigen && !global_2nd {
            return Ok(());
        }
        let Some(sys) = slot.system.as_mut() else {
            return Ok(());
        };
        let d = sys.damp.get_or_insert_with(|| {
            let mut z = sys.matrix.clone();
            z.values.iter_mut().for_each(|v| *v = 0.0);
            z
        });
        let mut rhs = vec![0.0; d.nrows];
        backend.add_local(d, &mut rhs, idx, &local);
        Ok(())
    }

    /// `DefaultUpdateMass`: add an element mass matrix (row-major, the
    /// local system's size) at element `e`'s dofs to `Matrix % MassValues`.
    /// Nothing happens for a solver without a mass matrix.
    pub fn default_update_mass(&mut self, mass: &[f64], e: ElemId) -> Result<(), SolverError> {
        if self.is_passive(e)? {
            return Ok(());
        }
        let Some(share) = self.element_share(e) else { return Ok(()) };
        let mass = &*shared(mass, share);
        let mut idx = Vec::new();
        self.element_slots(e, &mut idx);
        let flips = self.conforming_flips(e);
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        if sim.slots[self.slot].system.as_ref().is_none_or(|s| s.mass.is_none()) {
            return Ok(());
        }
        let n = (mass.len() as f64).sqrt().round() as usize;
        if n * n != mass.len() {
            return Err(SolverError::fatal("DefaultUpdateMass", "element mass matrix is not square"));
        }
        let mut local = LocalSystem { n, stiff: mass.to_vec(), mass: None, damp: None, force: vec![0.0; n] };
        // DefaultUpdateMass flips the antisymmetric conforming couplings too.
        if let Some(f) = &flips {
            crate::conforming::flip_local_by(&mut local, f);
        }
        let Some(m) = sim.slots[self.slot].system.as_mut().and_then(|s| s.mass.as_mut()) else {
            return Ok(());
        };
        let mut rhs = vec![0.0; m.nrows];
        backend.add_local(m, &mut rhs, &idx, &local);
        Ok(())
    }

    /// `Default1stOrderTime`: fold `local.mass` into the local system with
    /// the solver's time scheme, using this slot's committed histories at
    /// the element's dofs.
    pub fn default_first_order_time(&mut self, local: &mut LocalSystem, e: ElemId, dt: f64) -> Result<(), SolverError> {
        self.time_terms(local, e, dt, false)
    }

    fn time_terms(&mut self, local: &mut LocalSystem, e: ElemId, dt: f64, second: bool) -> Result<(), SolverError> {
        // Default1stOrderTime / Default2ndOrderTime: with `Use Global Mass
        // Matrix` the element mass (and, second order, damping) go to the
        // global matrices; DefaultFinishAssembly adds the time terms to the
        // assembled system (Add1stOrderTime_CRS / Time2ndOrder_CRS).
        if self.params().logical("use global mass matrix") == Some(true) {
            if let Some(m) = local.mass.take() {
                self.default_update_mass(&m, e)?;
            }
            if second {
                if let Some(d) = local.damp.take() {
                    self.default_update_damp(&d, e)?;
                }
            }
            return Ok(());
        }
        let mut idx = Vec::new();
        self.element_dofs(e, &mut idx);
        let id = self.sim.slots[self.slot]
            .variable
            .ok_or_else(|| SolverError::fatal("Default1stOrderTime", "solver has no variable"))?;
        let v = self.sim.vars.by_id(id);
        let prev: Vec<Vec<f64>> = v
            .prev_values
            .iter()
            .map(|h| idx.iter().map(|&i| if i == NO_DOF { 0.0 } else { h[i as usize] }).collect())
            .collect();
        let cur: Vec<f64> = idx
            .iter()
            .map(|&i| if i == NO_DOF { 0.0 } else { v.values[i as usize] })
            .collect();
        let method = self.params().string("timestepping method").map(normalize_key);
        if !second && matches!(method.as_deref(), Some("adams-bashforth") | Some("adams-moulton")) {
            let bashforth = method.as_deref() == Some("adams-bashforth");
            return self.adams(local, e, dt, &prev, bashforth);
        }
        let backend = self
            .sim
            .backends
            .time
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("time backend (elmer-timeint)".into()))?;
        let slot = &self.sim.slots[self.slot];
        let terms = TimeTerms {
            dt,
            params: &slot.params,
            simulation: &self.sim.model.simulation,
            prev: &prev,
            cur: &cur,
            done_time: slot.done_time,
            order: slot.order,
            dts: &self.sim.prev_sizes,
        };
        if second {
            backend.add_2nd_order_time_terms(local, &terms)
        } else {
            backend.add_time_terms(local, &terms)
        }
    }

    /// `AdamsBashforth` / `AdamsMoulton` (TimeIntegrate.F90:134-254) for
    /// `Add1stOrderTime`: `PredCorrOrder = MIN(Predictor-Corrector Scheme
    /// Order, DoneTime / 2)`, `Adams Zeta` for the predictor; the
    /// predictor's residual and force of each element are kept for the
    /// corrector (`Element % PropertyData`, zero before the first one).
    fn adams(&mut self, local: &mut LocalSystem, e: ElemId, dt: f64, prev: &[Vec<f64>], bashforth: bool) -> Result<(), SolverError> {
        let n = local.n;
        let mass = local.mass.take().ok_or_else(|| SolverError::fatal("Add1stOrderTime", "no mass matrix"))?;
        let slot = &mut self.sim.slots[self.slot];
        let order = (slot.params.integer("predictor-corrector scheme order").unwrap_or(2) as usize).min(slot.done_time / 2);
        let zeta = slot.params.real("adams zeta").unwrap_or(1.0);
        let p1 = prev.first().ok_or_else(|| SolverError::fatal("Add1stOrderTime", "no history"))?;
        if bashforth {
            let store = slot.adams.entry(e.0).or_insert_with(|| vec![0.0; 2 * n]);
            if store.len() != 2 * n {
                store.resize(2 * n, 0.0);
            }
            for i in 0..n {
                let (mut s_curr, mut m_curr) = (0.0, 0.0);
                for j in 0..n {
                    s_curr += local.stiff[i * n + j] * p1[j];
                    m_curr += (1.0 / dt) * mass[i * n + j] * p1[j];
                }
                let curr_res = -s_curr;
                let (residual, pre_force) = if order == 1 { (curr_res, local.force[i]) } else { (store[i], store[i + n]) };
                store[i] = curr_res;
                store[i + n] = local.force[i];
                let f = local.force[i];
                local.force[i] = f - s_curr + m_curr + 0.5 * zeta * (f - pre_force) + 0.5 * zeta * (curr_res - residual);
                for j in 0..n {
                    local.stiff[i * n + j] = (1.0 / dt) * mass[i * n + j];
                }
            }
        } else {
            let p2 = prev.get(1).ok_or_else(|| SolverError::fatal("AdamsMoulton", "two history columns needed"))?;
            let store = slot.adams.get(&e.0).ok_or_else(|| {
                SolverError::fatal("AdamsMoulton", "Adams-Moulton method must be executed after Adams-Bashforth method!")
            })?;
            for i in 0..n {
                let (mut s_curr, mut m_curr) = (0.0, 0.0);
                for j in 0..n {
                    s_curr += local.stiff[i * n + j] * p1[j];
                    m_curr += (1.0 / dt) * mass[i * n + j] * p2[j];
                }
                for j in 0..n {
                    local.stiff[i * n + j] = (1.0 / dt) * mass[i * n + j];
                }
                let (residual, pre_force) = (store[i], store[i + n]);
                local.force[i] = if order == 1 {
                    local.force[i] + m_curr - s_curr
                } else {
                    0.5 * (local.force[i] + pre_force) + m_curr + 0.5 * (-s_curr + residual)
                };
            }
        }
        Ok(())
    }

    /// `Default2ndOrderTime`: fold `local.mass` and `local.damp` into the
    /// local system with the solver's second-order scheme (Bossak or
    /// generalized-alpha), using the seven `PrevValues` columns at the
    /// element's dofs.
    pub fn default_second_order_time(&mut self, local: &mut LocalSystem, e: ElemId, dt: f64) -> Result<(), SolverError> {
        self.time_terms(local, e, dt, true)
    }

    /// `ListAddInteger(Params, 'Time Derivative Order', k)` from a solver's
    /// `init`, as Elmer's `_Init` routines do (ElasticSolver_Init sets 2).
    /// Those run before the variable's histories are allocated and `init`
    /// runs after, so in a transient run this also sets `Solver % TimeOrder`
    /// and reallocates the `PrevValues` columns (seven for order 2).
    pub fn set_time_derivative_order(&mut self, k: u8) -> Result<(), SolverError> {
        let k = k.clamp(1, 2);
        let slot = &mut self.sim.slots[self.slot];
        if slot.done_time > 0 {
            return Err(SolverError::fatal(
                "SetTimeDerivativeOrder",
                "Time Derivative Order changed after time stepping started",
            ));
        }
        slot.params.insert("Time Derivative Order", Value::Integer(vec![i32::from(k)]));
        if slot.time_order == 0 {
            return Ok(());
        }
        slot.time_order = k;
        let m = if k == 2 { 7 } else { slot.order };
        if !slot.prev_mirrors.is_empty() && slot.prev_mirrors.len() != m {
            return Err(SolverError::Unsupported(
                "Transient Restart of a solver whose init changes the Time Derivative Order".into(),
            ));
        }
        if let Some(id) = slot.variable {
            let v = self.sim.vars.by_id_mut(id);
            v.prev_values = vec![vec![0.0; v.values.len()]; m];
        }
        Ok(())
    }

    /// The solver variable's convergence record (`Norm`, `NonlinChange`, ...).
    pub fn convergence(&self) -> Option<&crate::variable::Convergence> {
        let id = self.sim.slots[self.slot].variable?;
        Some(&self.sim.vars.by_id(id).conv)
    }

    /// `DefaultUpdateEquations`: add a local system at element `e`'s dofs.
    /// `UpdateGlobalEquations(Solver % Matrix, STIFF, rhs, FORCE, n, 1,
    /// Indexes)` with the slots given: `local` is added at rows and columns
    /// `slots` (a DG solver's boundary and jump terms, assembled at DG
    /// indexes the element itself does not own).
    /// With `dofs` components per slot, `local.n` is `dofs * slots.len()`.
    pub fn update_global_equations(&mut self, local: &LocalSystem, slots: &[u32]) -> Result<(), SolverError> {
        if !sizes_match(local.n, slots.len()) {
            return Err(SolverError::fatal("UpdateGlobalEquations", "local system and index list sizes differ"));
        }
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let sys = sim.slots[self.slot]
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("UpdateGlobalEquations", "call default_initialize first"))?;
        backend.add_local(&mut sys.matrix, &mut sys.rhs, slots, local);
        Ok(())
    }

    /// `DefaultUpdateEquations(STIFF, FORCE, UElement=e)` of an element whose
    /// dofs the solver gathered itself (a face with its parent's edge dofs):
    /// [`update_global_equations`](Self::update_global_equations) with `e`'s
    /// share in a partitioned run with halo elements.
    pub fn update_equations_at(&mut self, local: &LocalSystem, slots: &[u32], e: ElemId) -> Result<(), SolverError> {
        match self.element_share(e) {
            None => Ok(()),
            Some(1.0) => self.update_global_equations(local, slots),
            Some(share) => self.update_global_equations(&shared_system(local, share), slots),
        }
    }

    /// `DefaultUpdateEquations`: adds the element's local system to the
    /// solver's matrix and force. In a partitioned run with halo elements a
    /// boundary element with one parent of this partition and one of another
    /// is on both and adds half on each; one without a parent here adds
    /// nothing (DefUtils.F90:4815-4832).
    pub fn default_update(&mut self, local: &LocalSystem, e: ElemId) -> Result<(), SolverError> {
        // UpdateGlobalEquations: a passive element adds nothing.
        if self.is_passive(e)? {
            return Ok(());
        }
        let halved;
        let local = match self.element_share(e) {
            None => return Ok(()),
            Some(1.0) => local,
            Some(share) => {
                halved = shared_system(local, share);
                &halved
            }
        };
        let mut idx = Vec::new();
        self.element_slots(e, &mut idx);
        // DefUtils.F90:4874: UseLocalMatrixStorage before anything else.
        let stored = self.use_local_matrix_storage(local, e)?;
        let local = stored.as_ref().unwrap_or(local);
        // UpdateGlobalEquations (SolverBasics.F90:700-727): the local system
        // in the n-t coordinates of the element's n-t nodes.
        let rotated = self.rotate_nt(local, e, idx.len())?;
        let local = rotated.as_ref().unwrap_or(local);
        let flips = self.conforming_flips(e);
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        // FlipPeriodicLocalMatrix / FlipPeriodicLocalForce: antisymmetric
        // conforming nodes enter with the opposite sign.
        let flipped = flips.and_then(|f| {
            let mut l = local.clone();
            crate::conforming::flip_local_by(&mut l, &f).then_some(l)
        });
        let local = flipped.as_ref().unwrap_or(local);
        let sys = sim.slots[self.slot]
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultUpdateEquations", "call default_initialize first"))?;
        backend.add_local(&mut sys.matrix, &mut sys.rhs, &idx, local);
        if e.0 as usize >= self.mesh.n_bulk() && crate::loads::is_nonzero(local) {
            sim.slots[self.slot].asm.boundary_touched = true;
        }
        Ok(())
    }

    /// `DefaultUpdatePrec`: `local.stiff` into the separate preconditioning
    /// matrix (`A % PrecValues`, allocated at zero on first use), glued as
    /// [`default_update`](Self::default_update) glues the system matrix. The
    /// local force is ignored.
    pub fn default_update_prec(&mut self, local: &LocalSystem, e: ElemId) -> Result<(), SolverError> {
        if self.is_passive(e)? {
            return Ok(());
        }
        let Some(share) = self.element_share(e) else { return Ok(()) };
        let mut idx = Vec::new();
        self.element_slots(e, &mut idx);
        let flips = self.conforming_flips(e);
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let flipped = flips.and_then(|f| {
            let mut l = local.clone();
            crate::conforming::flip_local_by(&mut l, &f).then_some(l)
        });
        let local = flipped.as_ref().unwrap_or(local);
        let slot = &mut sim.slots[self.slot];
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultUpdatePrec", "call default_initialize first"))?;
        let prec = slot.asm.prec.get_or_insert_with(|| vec![0.0; sys.matrix.values.len()]);
        // The system matrix's pattern with the preconditioning values; the
        // force goes nowhere.
        let mut zero = LocalSystem::zeros(local.n);
        zero.stiff.copy_from_slice(&shared(&local.stiff, share));
        std::mem::swap(&mut sys.matrix.values, prec);
        let mut scratch = vec![0.0; sys.rhs.len()];
        backend.add_local(&mut sys.matrix, &mut scratch, &idx, &zero);
        std::mem::swap(&mut sys.matrix.values, prec);
        Ok(())
    }

    /// `DefaultUpdatePrec` at the slots given, as
    /// [`update_global_equations`](Self::update_global_equations) adds the
    /// system's (a boundary face's terms at its parent's dofs),
    /// with element `e`'s share in a run with halo elements.
    pub fn update_prec_at(&mut self, local: &LocalSystem, slots: &[u32], e: ElemId) -> Result<(), SolverError> {
        let Some(share) = self.element_share(e) else { return Ok(()) };
        if !sizes_match(local.n, slots.len()) {
            return Err(SolverError::fatal("DefaultUpdatePrec", "local system and index list sizes differ"));
        }
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let slot = &mut sim.slots[self.slot];
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultUpdatePrec", "call default_initialize first"))?;
        let prec = slot.asm.prec.get_or_insert_with(|| vec![0.0; sys.matrix.values.len()]);
        let mut zero = LocalSystem::zeros(local.n);
        zero.stiff.copy_from_slice(&shared(&local.stiff, share));
        std::mem::swap(&mut sys.matrix.values, prec);
        let mut scratch = vec![0.0; sys.rhs.len()];
        backend.add_local(&mut sys.matrix, &mut scratch, slots, &zero);
        std::mem::swap(&mut sys.matrix.values, prec);
        Ok(())
    }

    /// `UseLocalMatrixStorage` (MatrixAssembly.F90:389) with `Local Matrix
    /// Storage`: keeps the local system of an active bulk element and scales
    /// it by the elemental `Matrix Multiplier Name` (`Matrix Multiplier
    /// Invert`) and `Rhs Multiplier Name` fields. `None` when nothing
    /// changes.
    fn use_local_matrix_storage(&mut self, local: &LocalSystem, e: ElemId) -> Result<Option<LocalSystem>, SolverError> {
        const CALLER: &str = "UseLocalMatrixStorage";
        let slot = &mut self.sim.slots[self.slot];
        if slot.params.logical("local matrix storage") != Some(true) {
            return Ok(None);
        }
        let identical = slot.params.logical("local matrix identical") == Some(true);
        if !identical && slot.params.logical("local matrix identical bodies") == Some(true) {
            return Err(SolverError::Unsupported("Local Matrix Storage with local matrix identical bodies".into()));
        }
        if slot.local_store.is_none() {
            self.log.info("DefaultStart", &format!("Allocating local storage of size: {}", slot.active.len()), 7);
            if identical {
                self.log.info("DefaultStart", "Assuming all elements to be identical!", 4);
            }
            slot.local_store = Some(crate::sim::LocalStore::new(&slot.active, identical));
        }
        let store = slot.local_store.as_mut().expect("allocated");
        let Some(&ix) = store.inv.get(&e.0) else { return Ok(None) };
        // MatrixAssembly.F90:422-441: an element saves its own system, or
        // takes that of the element it copies (`Local Matrix Identical`).
        let copied = match store.source[ix] {
            Some(src) if src != ix => {
                let (k, f) = store.systems[src].as_ref().ok_or_else(|| {
                    SolverError::fatal(CALLER, "the element a local matrix is copied from has not been assembled")
                })?;
                if k.len() != local.stiff.len() || f.len() != local.force.len() {
                    return Err(SolverError::fatal(CALLER, "a copied local matrix differs in size"));
                }
                let mut out = local.clone();
                out.stiff.copy_from_slice(k);
                out.force.copy_from_slice(f);
                Some(out)
            }
            _ => {
                store.source[ix] = Some(ix);
                store.systems[ix] = Some((local.stiff.clone(), local.force.clone()));
                None
            }
        };
        let Some(name) = slot.params.string("matrix multiplier name").map(str::to_string) else {
            return Ok(copied);
        };
        let invert = slot.params.logical("matrix multiplier invert") == Some(true);
        let rhs_name = slot.params.string("rhs multiplier name").map(str::to_string);
        let factor = |vars: &crate::variable::VariableStore, name: &str| -> Result<Option<f64>, SolverError> {
            let v = vars
                .get(name)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("Field not found: {name}")))?;
            if v.kind != elmer_core::FieldKind::Elemental {
                return Err(SolverError::fatal(CALLER, format!("\"Field should be elemental: {name}")));
            }
            let slot = match v.perm.as_deref() {
                Some(p) => match p.get(e.0 as usize) {
                    Some(&s) if s != NO_DOF => s as usize,
                    _ => return Ok(None),
                },
                None => e.0 as usize,
            };
            Ok(v.values.get(slot).copied())
        };
        let mut out = copied.unwrap_or_else(|| local.clone());
        if let Some(c) = factor(&self.sim.vars, &name)? {
            let c = if invert { 1.0 / c } else { c };
            for k in &mut out.stiff {
                *k *= c;
            }
        }
        if let Some(r) = rhs_name {
            if let Some(m) = factor(&self.sim.vars, &r)? {
                for f in &mut out.force {
                    *f *= m;
                }
            }
        }
        Ok(Some(out))
    }

    /// `RotateMatrix` of a local system of element `e` (`nslots` element
    /// dofs) when the solver has an n-t system and as many dofs as the
    /// coordinate dimension; `None` when nothing rotates.
    fn rotate_nt(&self, local: &LocalSystem, e: ElemId, nslots: usize) -> Result<Option<LocalSystem>, SolverError> {
        let slot = &self.sim.slots[self.slot];
        let Some(nt) = slot.nt.as_ref() else { return Ok(None) };
        let Some(id) = slot.variable else { return Ok(None) };
        let dofs = self.sim.vars.by_id(id).dofs;
        let dim = self.mesh.dim();
        if dofs < dim || nslots == 0 || local.n != nslots * dofs {
            return Ok(None);
        }
        // mGetElementDOFs: the element's nodes first (a p element's in its
        // dof order), then indexes beyond the mesh nodes, which do not rotate.
        let nodes: Vec<u32> = match &slot.dofs {
            Some(d) => d.element_nodes(e),
            None => self.mesh.element(e).nodes.to_vec(),
        };
        let mut normal = vec![0u32; nslots];
        for (i, &n) in nodes.iter().take(nslots).enumerate() {
            normal[i] = nt.reorder.get(n as usize).copied().unwrap_or(0);
        }
        if normal.iter().all(|&k| k == 0) {
            return Ok(None);
        }
        let mut out = local.clone();
        crate::nt::rotate_local(&mut out, &normal, nt, dim, dofs);
        Ok(Some(out))
    }

    /// `DefaultFinishBulkAssembly`: keeps the bulk system for `Calculate
    /// Loads`. Call it between the bulk and the boundary element loops; when
    /// a solver does not, [`default_dirichlet`](Self::default_dirichlet)
    /// keeps it there instead, which is the same system unless boundary
    /// elements added something (then it refuses).
    pub fn default_finish_bulk_assembly(&mut self) -> Result<(), SolverError> {
        let slot = &mut self.sim.slots[self.slot];
        if !slot.asm.bulk_done && crate::loads::keeps_bulk(&slot.params)? {
            if let Some(sys) = slot.system.as_ref() {
                slot.asm.bulk = Some((sys.matrix.values.clone(), sys.rhs.clone()));
                slot.saved_bulk = slot.asm.bulk.clone();
                // DefUtils.F90:7814-7819: `BulkMass` whenever the matrix has
                // `MassValues` (with or without `Constraint Modes Mass
                // Lumping`).
                if let Some(m) = sys.mass.as_ref() {
                    slot.saved_bulk_mass = Some(m.values.clone());
                }
            }
        }
        slot.asm.bulk_done = true;
        Ok(())
    }

    /// `DefaultFinishBoundaryAssembly`: adds the `<var> Load` nodal loads of
    /// boundary conditions and body forces to the right-hand side
    /// (`SetNodalLoads`). [`default_dirichlet`](Self::default_dirichlet)
    /// does it when the solver has not.
    pub fn default_finish_boundary_assembly(&mut self) -> Result<(), SolverError> {
        if !self.sim.slots[self.slot].asm.bulk_done {
            if self.sim.slots[self.slot].asm.boundary_touched && crate::loads::keeps_bulk(self.params())? {
                return Err(SolverError::Unsupported(
                    "Calculate Loads after boundary contributions: call default_finish_bulk_assembly after the bulk loop"
                        .into(),
                ));
            }
            self.default_finish_bulk_assembly()?;
        }
        if !self.sim.slots[self.slot].asm.boundary_done {
            // DefUtils.F90:7988-7995: `Linear System FCT` makes the low order
            // matrix before the global time terms.
            let fct = crate::fct::active(self.params());
            if self.params().logical("nonlinear timestepping") == Some(true) {
                if fct {
                    return Err(SolverError::Unsupported("Linear System FCT with Nonlinear Timestepping".into()));
                }
                // DefaultFinishBoundaryAssembly's nodal loads, then
                // DefaultFinishAssembly: CopyBulkMatrix before the time terms.
                if !self.limiter_loads_after(false) {
                    self.sim.set_nodal_loads(self.slot, self.mesh, self.log)?;
                }
                self.copy_bulk_for_timestepping()?;
                self.global_time_terms()?;
            } else {
                if fct {
                    crate::fct::low_order(self)?;
                }
                self.global_time_terms()?;
                // DefUtils.F90:7876-7889: with `Apply Limiter Loads After` the
                // nodal loads wait for the limiter (DefaultDirichletBCs).
                if !self.limiter_loads_after(false) {
                    self.sim.set_nodal_loads(self.slot, self.mesh, self.log)?;
                }
            }
            self.sim.slots[self.slot].asm.boundary_done = true;
            // DefUtils.F90:7917: `Constant System` keeps the whole system
            // (bulk and boundary, before the Dirichlet conditions) in
            // `BulkValues` / `BulkRHS`.
            let slot = &mut self.sim.slots[self.slot];
            if slot.params.logical("constant system") == Some(true) {
                if let Some(sys) = slot.system.as_ref() {
                    slot.saved_bulk = Some((sys.matrix.values.clone(), sys.rhs.clone()));
                }
            }
            // DefUtils.F90:7935: the contact conditions from this system.
            if let Some(c) = self.contact_backend()? {
                c.finish_boundary(self)?;
            }
        }
        Ok(())
    }

    /// `Apply Limiter` with `Apply Limiter Loads After`: DefaultFinish-
    /// BoundaryAssembly leaves the nodal loads out (DefUtils.F90:7880-7881)
    /// and DefaultDirichletBCs sets them after `DetermineSoftLimiter`
    /// (DefUtils.F90:6289-6306), which `soft` asks for: not with `Linear
    /// System Limiter`, which then gets no nodal loads at all, as in the
    /// Fortran.
    fn limiter_loads_after(&self, soft: bool) -> bool {
        let p = self.params();
        p.logical("apply limiter") == Some(true)
            && p.logical("apply limiter loads after") == Some(true)
            && !(soft && p.logical("linear system limiter") == Some(true))
    }

    /// The contact backend of a solver with `Apply Contact BCs`.
    fn contact_backend(&self) -> Result<Option<Arc<dyn crate::backend::ContactBackend>>, SolverError> {
        if self.params().logical("apply contact bcs") != Some(true) {
            return Ok(None);
        }
        match &self.sim.backends.contact {
            Some(c) => Ok(Some(c.clone())),
            None => Err(SolverError::NotWired("mortar contact (Apply Contact BCs)".into())),
        }
    }

    /// `GetSolutionRotation(A, node)` (SolverBasics.F90): the columns of the
    /// node's n-t frame (normal, tangents), `None` off the n-t boundary.
    pub fn nt_solution_rotation(&self, node: u32) -> Option<[[f64; 3]; 3]> {
        let nt = self.sim.slots[self.slot].nt.as_ref()?;
        let k = *nt.reorder.get(node as usize)? as usize;
        if k == 0 {
            return None;
        }
        let n = nt.normals[k - 1];
        let mut a = [[0.0; 3]; 3];
        if self.mesh.dim() == 2 {
            a[0][0] = n[0];
            a[0][1] = -n[1];
            a[1][0] = n[1];
            a[1][1] = n[0];
            a[2][2] = 1.0;
        } else {
            let (t1, t2) = (nt.tangent1[k - 1], nt.tangent2[k - 1]);
            for r in 0..3 {
                a[r] = [n[r], t1[r], t2[r]];
            }
        }
        Some(a)
    }

    /// `RotateNTSystem(Vec, node)`: a Cartesian vector in the node's n-t
    /// system (unchanged off the n-t boundary).
    pub fn nt_rotate(&self, v: [f64; 3], node: u32) -> [f64; 3] {
        match self.sim.slots[self.slot].nt.as_ref() {
            Some(nt) => nt.rotate_vector(v, node, self.mesh.dim()),
            None => v,
        }
    }

    /// The constraint rows a library feature generates for the next solve
    /// (`A % ConstraintMatrix` of `GenerateConstraintMatrix`), replaced at
    /// each solve.
    pub fn set_generated_constraints(&mut self, c: Option<crate::constraints::ConstraintMatrix>) {
        self.sim.slots[self.slot].constraints = c;
    }

    /// DefaultFinishAssembly's `CopyBulkMatrix(A)` of `Nonlinear
    /// Timestepping` (DefUtils.F90:7983): the system as assembled, for the
    /// next step's residual. Kept apart from the `Calculate Loads` bulk
    /// system, with which Elmer would share `BulkValues` (refused), and
    /// taken before the matrix-level implicit friction, which Elmer applies
    /// first (refused).
    fn copy_bulk_for_timestepping(&mut self) -> Result<(), SolverError> {
        let p = self.params();
        if crate::loads::keeps_bulk(p)? {
            return Err(SolverError::Unsupported("Nonlinear Timestepping with a saved bulk system (Calculate Loads and the like)".into()));
        }
        if self.sim.model.boundary_conditions.iter().any(|bc| bc.get("implicit friction coefficient").is_some()) {
            return Err(SolverError::Unsupported("Nonlinear Timestepping with Implicit Friction Coefficient".into()));
        }
        if self.sim.slots[self.slot].time_order != 1 {
            return Err(SolverError::Unsupported("Nonlinear Timestepping of a second-order equation".into()));
        }
        let slot = &mut self.sim.slots[self.slot];
        if let Some(sys) = slot.system.as_ref() {
            slot.nlts_bulk = Some((sys.matrix.values.clone(), sys.rhs.clone()));
        }
        Ok(())
    }

    /// `Default1stOrderTimeGlobal(Solver)` called by the solver itself:
    /// the time terms of [`default_finish_boundary_assembly`]'s `Use Global
    /// Mass Matrix` path on the present system (BatterySolver's
    /// `SolidPhaseCons` restores one bulk system per node and adds them
    /// each time).
    ///
    /// [`default_finish_boundary_assembly`]: Self::default_finish_boundary_assembly
    pub fn default_first_order_time_global(&mut self) -> Result<(), SolverError> {
        self.global_time_terms()
    }

    /// DefaultFinishAssembly's `Use Global Mass Matrix` branch: in a
    /// transient run (`Steady State Condition` not positive) of time order
    /// 1, `Default1stOrderTimeGlobal` -> `Add1stOrderTime_CRS`.
    fn global_time_terms(&mut self) -> Result<(), SolverError> {
        if self.params().logical("use global mass matrix") != Some(true) {
            return Ok(());
        }
        let transient = self
            .sim
            .model
            .simulation
            .string("simulation type")
            .is_some_and(|t| normalize_key(t) == "transient");
        let ss = self.creal(self.params(), "steady state condition")?;
        if !transient || ss.is_some_and(|c| c > 0.0) {
            return Ok(());
        }
        let slot = &self.sim.slots[self.slot];
        let order = slot
            .params
            .integer("time derivative order")
            .unwrap_or(slot.time_order as i32);
        if order == 2 {
            // Default2ndOrderTimeGlobal -> Add2ndOrderTime_CRS.
            if slot.params.logical("old global time integration") == Some(true) {
                return Err(SolverError::Unsupported("Old Global Time Integration".into()));
            }
            let scheme = elmer_timeint::Scheme::from_params(&slot.params, &self.sim.model.simulation, 2)
                .map_err(|e| SolverError::fatal("Add2ndOrderTime_CRS", e.to_string()))?;
            let (alpha, beta) = scheme
                .second_order_params()
                .ok_or_else(|| SolverError::Unsupported("second-order global time terms without Bossak or generalized-alpha parameters".into()))?;
            let dt = slot.dt;
            let id = slot
                .variable
                .ok_or_else(|| SolverError::fatal("Default2ndOrderTimeGlobal", "solver has no variable"))?;
            let prev = self.sim.vars.by_id(id).prev_values.clone();
            let sys = self.sim.slots[self.slot]
                .system
                .as_mut()
                .ok_or_else(|| SolverError::fatal("Default2ndOrderTimeGlobal", "call default_initialize first"))?;
            return crate::global_time::time_2nd_order_crs(dt, &mut sys.matrix, sys.mass.as_ref(), sys.damp.as_ref(), &mut sys.rhs, alpha, beta, &prev);
        }
        if order != 1 {
            return Err(SolverError::Unsupported(format!(
                "Use Global Mass Matrix with Time Derivative Order {order}"
            )));
        }
        if slot.params.logical("lumped mass matrix") == Some(true) {
            return Err(SolverError::Unsupported("Use Global Mass Matrix with a lumped mass matrix".into()));
        }
        // `A % MassValuesLumped` (only CRS_FCTLowOrder makes it here), which
        // NewmarkBeta_CRS takes in place of the consistent mass.
        let lumped = crate::fct::lumped(self);
        let slot = &self.sim.slots[self.slot];
        let scheme = elmer_timeint::Scheme::from_params(&slot.params, &self.sim.model.simulation, 1)
            .map_err(|e| SolverError::fatal("Add1stOrderTime_CRS", e.to_string()))?
            .for_step(slot.done_time);
        let n = slot.done_time.min(slot.order);
        let dt = slot.dt;
        let id = slot
            .variable
            .ok_or_else(|| SolverError::fatal("Default1stOrderTimeGlobal", "solver has no variable"))?;
        let prev = self.sim.vars.by_id(id).prev_values.clone();
        let dts = self.sim.prev_sizes.clone();
        let slot = &mut self.sim.slots[self.slot];
        let residual = slot.bulk_residual.as_deref();
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("Default1stOrderTimeGlobal", "call default_initialize first"))?;
        // MainUtils.F90:2175-2178: `Nonlinear Timestepping` allocates
        // MassValues, zero, at the start, so the time terms run even when no
        // element adds mass (FlowSolve's condensed transient bubbles
        // integrate locally). `Linear System FCT` and `Apply Conforming BCs`
        // allocate it too; they are left as they were.
        let zero;
        let mass = match sys.mass.as_ref() {
            Some(m) => m,
            None if slot.params.logical("nonlinear timestepping") == Some(true) => {
                zero = elmer_core::CsrMatrix {
                    nrows: sys.matrix.nrows,
                    ncols: sys.matrix.ncols,
                    row_ptr: sys.matrix.row_ptr.clone(),
                    col_idx: sys.matrix.col_idx.clone(),
                    values: vec![0.0; sys.matrix.values.len()],
                    diag: sys.matrix.diag.clone(),
                };
                &zero
            }
            None => return Ok(()),
        };
        let h = crate::global_time::History { prev: &prev, dts: &dts, residual };
        crate::global_time::add_1st_order_time_crs(&mut sys.matrix, mass, lumped.as_deref(), &mut sys.rhs, dt, scheme, n, &h)
    }

    /// The Dirichlet values this solver's variable gets from boundary
    /// conditions: for each boundary element whose BC sets the variable (or
    /// one of its components, by its declared name or `"<name> k"`), the
    /// value at each node,
    /// evaluated with `elmer-expr` (`ListGetReal(BC, name, n, Indexes)`),
    /// in boundary-element order (a later element overwrites an earlier
    /// one). `<name> Condition` masks are refused.
    pub fn dirichlet_values(&self) -> Result<Vec<(u32, f64)>, SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else {
            return Ok(Vec::new());
        };
        self.refuse_curve_rows()?;
        let values = self.dirichlet_values_of(id, 0)?;
        self.with_body_force_dirichlet(values)
    }

    /// `values` (sorted by row) with SetDirichletBoundaries' body-force pass
    /// of the solver's own variable on top: DefaultDirichletBCs makes both,
    /// whichever way a solver takes its values.
    fn with_body_force_dirichlet(&self, values: Vec<(u32, f64)>) -> Result<Vec<(u32, f64)>, SolverError> {
        let bodies = self.body_force_dirichlet()?;
        if bodies.is_empty() {
            return Ok(values);
        }
        let mut fixed: BTreeMap<u32, f64> = values.into_iter().collect();
        fixed.extend(bodies);
        Ok(fixed.into_iter().collect())
    }

    /// [`dirichlet_values`](Self::dirichlet_values) of any nodal variable,
    /// with `offset` added to every row (`DefaultDirichletBCs(Ux=Var,
    /// UOffset=offset)`).
    pub fn dirichlet_values_of(&self, id: crate::VarId, offset: usize) -> Result<Vec<(u32, f64)>, SolverError> {
        let slot = &self.sim.slots[self.slot];
        if slot.nt.is_some() && slot.variable == Some(id) {
            return Err(SolverError::Unsupported(
                "normal-tangential boundaries in a solver that takes its Dirichlet values without their rows".into(),
            ));
        }
        let mut none = Vec::new();
        Ok(self.dirichlet_values_core(id, offset, &mut none)?.0)
    }

    /// [`dirichlet_values`](Self::dirichlet_values) with the rows that the
    /// n-t system sets directly ([`apply_dirichlet_values_with_rows`](Self::apply_dirichlet_values_with_rows)).
    /// SetDirichletBoundaries' body-force pass (BoundaryConditionUtils.F90,
    /// after the boundary conditions, so its values win where both set a
    /// dof): each bulk element whose body's body force gives the field (or
    /// a component) fixes its nodes at those values, except where `<name>
    /// Condition` is negative. Refused: `<name> DOFs`, the passive
    /// variants, p elements and the solver's own n-t system.
    pub fn body_force_dirichlet(&self) -> Result<Vec<(u32, f64)>, SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(Vec::new()) };
        let v = self.sim.vars.by_id(id);
        let names = self.sim.vars.component_names(id);
        let keys: Vec<String> = if v.dofs == 1 {
            vec![v.name.clone()]
        } else {
            (0..v.dofs).map(|k| names.get(k).cloned().unwrap_or_else(|| format!("{} {}", v.name, k + 1))).collect()
        };
        let model = &self.sim.model;
        let mut out = Vec::new();
        for (k, name) in keys.iter().enumerate() {
            if !model.body_forces.iter().any(|b| b.get(name).is_some()) {
                continue;
            }
            for extra in [format!("{name} dofs"), format!("{name} passive"), format!("{name} passive condition")] {
                if model.body_forces.iter().any(|b| b.get(&extra).is_some()) {
                    return Err(SolverError::Unsupported(format!("body-force Dirichlet with \"{extra}\"")));
                }
            }
            if self.sim.slots[self.slot].dofs.is_some() || self.sim.slots[self.slot].nt.is_some() {
                return Err(SolverError::Unsupported("body-force Dirichlet values with p elements or an n-t system".into()));
            }
            let cond = format!("{name} condition");
            for t in 0..self.mesh.n_bulk() {
                let e = ElemId(t as u32);
                let Some(bf) = self.body_params(e).and_then(|b| b.body_force) else { continue };
                let Some(vals) = self.real_at_nodes(bf, name, e)? else { continue };
                let c = if bf.get(&cond).is_some() { self.real_at_nodes(bf, &cond, e)? } else { None };
                for (j, &node) in self.mesh.element(e).nodes.iter().enumerate() {
                    if c.as_ref().is_some_and(|c| c[j] < 0.0) {
                        continue;
                    }
                    if let Some(s) = v.slot(node) {
                        out.push(((s * v.dofs + k) as u32, vals[j]));
                    }
                }
            }
        }
        Ok(out)
    }

    pub fn dirichlet_values_with_rows(&mut self) -> Result<DirichletRows, SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else {
            return Ok((Vec::new(), Vec::new()));
        };
        // `NTZeroing_done`: SetDirichletBoundaries' `DOF = -1` call, made
        // first for a vector variable, clears it at every n-t node, so it
        // only keeps one call's components from setting a row twice.
        let m = self.sim.slots[self.slot].nt.as_ref().map_or(0, |n| n.normals.len());
        let mut done = vec![[false; 3]; m];
        let (values, rows) = self.dirichlet_values_core(id, 0, &mut done)?;
        Ok((self.with_body_force_dirichlet(values)?, rows))
    }

    /// The solver's `Extruded Child BC Zero`: the bodies' `Extruded Child
    /// BCs` (MeshExtrudeSlices), whose boundary elements SetDirichletBoundaries
    /// sets to zero (BoundaryConditionUtils.F90:664-700). A boundary
    /// element's tag is its `Constraint` on the extruded mesh, whose BC
    /// targets are the identity. `special`: a solver whose element dofs are
    /// not its nodes, or that has an n-t system, refused.
    fn child_bc_zero(&self, special: bool) -> Result<Option<Vec<i32>>, SolverError> {
        const CALLER: &str = "SetDirichletBoundaries";
        if self.sim.slots[self.slot].params.logical("extruded child bc zero") != Some(true) {
            return Ok(None);
        }
        if special {
            return Err(SolverError::Unsupported("Extruded Child BC Zero of a solver with non-nodal dofs or an n-t system".into()));
        }
        self.info(CALLER, "Setting extruded BCs (start & end) to zero!", 10);
        let mut child = Vec::new();
        for body in &self.sim.model.bodies {
            if let Some(Value::Integer(v)) = body.get("extruded child bcs") {
                child.extend(v.iter().take(2));
            }
        }
        if child.is_empty() {
            return Err(SolverError::fatal(CALLER, "No \"Extruded Child BCs\" to set"));
        }
        Ok(Some(child))
    }

    /// DefaultDirichletBCs over the components (`DOF` outer, the boundary
    /// elements inner, as SetDirichletBoundaries is called per component).
    /// On the nodes of the solver's own n-t system, a boundary condition
    /// that is not itself n-t sets the Cartesian component `DOF`: the row of
    /// the n-t component closest to it becomes that component
    /// (`RotateNTSystem` of the unit vector) and the value, once per n-t
    /// component (`NTZeroing_done`, BoundaryConditionUtils.F90:1750-1803).
    fn dirichlet_values_core(
        &self,
        id: crate::VarId,
        offset: usize,
        zero_done: &mut [[bool; 3]],
    ) -> Result<DirichletRows, SolverError> {
        let v = self.sim.vars.by_id(id);
        // DefaultDirichletBCs: `ComponentName(name, DOF)`, the declared
        // component names or `"<name> k"`.
        let names = self.sim.vars.component_names(id);
        let keys: Vec<(usize, String)> = if v.dofs == 1 {
            vec![(0, v.name.clone())]
        } else {
            (0..v.dofs)
                .map(|k| (k, names.get(k).cloned().unwrap_or_else(|| format!("{} {}", v.name, k + 1))))
                .collect()
        };
        let mut fixed: BTreeMap<u32, f64> = BTreeMap::new();
        // Non-nodal dofs (DefUtils.F90:6355): of this solver's own variable,
        // or of a variable numbered over the same dofs (a block variable),
        // through the dof index each layout slot stands for.
        let slot = &self.sim.slots[self.slot];
        let own = slot.variable == Some(id);
        let layout = slot.dofs.as_deref().filter(|d| own || v.perm.as_ref().is_some_and(|p| p.len() == d.perm().perm.len()));
        let raw: Vec<u32> = match layout {
            Some(d) if !own => {
                let perm = d.perm();
                let mut raw = vec![NO_DOF; perm.n_slots];
                for (i, &s) in perm.perm.iter().enumerate() {
                    if s != NO_DOF {
                        raw[s as usize] = i as u32;
                    }
                }
                raw
            }
            _ => Vec::new(),
        };
        let extra_slot = |s: u32| -> Option<usize> {
            if own {
                Some(s as usize)
            } else {
                raw.get(s as usize).copied().filter(|&i| i != NO_DOF).and_then(|i| v.slot(i))
            }
        };
        // A DG solver (BoundaryConditionUtils.F90:611): the boundary node's
        // value goes to the DG index of that node in the element's left
        // parent.
        let dg = layout.filter(|_| own).and_then(|d| d.dg_layout());
        let node_slot = |e: ElemId, n: u32| -> Option<usize> {
            let Some(ix) = dg else { return v.slot(n) };
            let left = self.mesh.element(e).parents[0]?;
            let pos = self.mesh.element(left).nodes.iter().position(|&m| m == n)?;
            let d = *ix.index.get(left.0 as usize)?.get(pos)?;
            (d != NO_DOF).then(|| v.slot(d)).flatten()
        };
        let mut extra = Vec::new();
        let order = self.dirichlet_element_order()?;
        let nt = self.sim.slots[self.slot].nt.as_ref().filter(|_| own);
        let dim = self.mesh.dim();
        let mut rows: BTreeMap<u32, crate::backend::DirectRow> = BTreeMap::new();
        // Boundary elements whose p edge dofs take a procedure's values
        // (`LocalBcBDOFs`, after the nodal values).
        let mut pending: Vec<(ElemId, usize, String)> = Vec::new();
        let child_zero = self.child_bc_zero(layout.is_some() || nt.is_some())?;
        for (k, key) in &keys {
            for &e in &order {
                let bc = self.bc_params(e).expect("boundary_elements filters on BC");
                if let Some(d) = layout {
                    d.boundary_extra_slots(e, &mut extra);
                }
                // SetElementValues (BoundaryConditionUtils.F90:1734-1752): a
                // node whose `<name> Condition` is negative is not fixed.
                // Refused where the mask would meet the p edge dofs or the
                // DG indexes, which take their values elsewhere.
                let cond_key = format!("{key} condition");
                let conditional = bc.get(&cond_key).is_some();
                if conditional && bc.get(key).is_some() && (!extra.is_empty() || dg.is_some()) {
                    return Err(SolverError::Unsupported(format!("Dirichlet mask > {key} Condition < on p or DG dofs")));
                }
                match bc.get(key) {
                    Some(Value::Dependent(dep))
                        if !extra.is_empty() && matches!(dep.kind, DependentKind::Procedure { .. }) =>
                    {
                        if !dep.variables.is_empty() {
                            return Err(SolverError::Unsupported(format!(
                                "p-element Dirichlet value > {key} < given by a procedure of variables (LocalBcBDOFs)"
                            )));
                        }
                        pending.push((e, *k, key.clone()));
                    }
                    // Any other value fixes the extra (edge) dofs to zero.
                    Some(_) => {
                        for &s in &extra {
                            if let Some(t) = extra_slot(s) {
                                fixed.insert((offset + t * v.dofs + k) as u32, 0.0);
                            }
                        }
                    }
                    None => {}
                }
                if dg.is_some() && matches!(bc.get(key), Some(Value::Dependent(_))) {
                    return Err(SolverError::Unsupported(format!(
                        "DG Dirichlet value > {key} < that is not a constant (ListGetReal at DG indexes)"
                    )));
                }
                let Some(vals) = self.real_at_nodes(bc, key, e)? else { continue };
                // `Conditional = Conditional .AND. GotIt`.
                let condition = if conditional { self.real_at_nodes(bc, &cond_key, e)? } else { None };
                let nodes = self.mesh.element(e).nodes;
                let check_nt = nt.is_some_and(|nt| {
                    bc.logical(&nt.name) != Some(true)
                        && nodes.iter().any(|&n| nt.reorder.get(n as usize).is_some_and(|&r| r > 0))
                });
                for (j, (&n, &x)) in nodes.iter().zip(&vals).enumerate() {
                    if condition.as_ref().is_some_and(|c| c[j] < 0.0) {
                        continue;
                    }
                    let Some(s) = node_slot(e, n) else { continue };
                    let m = nt.map_or(0, |nt| nt.reorder.get(n as usize).copied().unwrap_or(0)) as usize;
                    match nt {
                        Some(nt) if m > 0 && check_nt => {
                            let mut unit = [0.0; 3];
                            if *k < 3 {
                                unit[*k] = 1.0;
                            }
                            let rot = nt.rotate_vector(unit, n, dim);
                            let mut kmax = 0;
                            for c in 1..dim {
                                if rot[c].abs() > rot[kmax].abs() {
                                    kmax = c;
                                }
                            }
                            let row = (offset + s * v.dofs + kmax) as u32;
                            if !zero_done[m - 1][kmax] {
                                let entries = (0..dim).map(|c| ((offset + s * v.dofs + c) as u32, rot[c])).collect();
                                rows.insert(row, crate::backend::DirectRow { row, entries, rhs: x });
                                // `A % ConstrainedDOF(lmax) = .FALSE.`
                                fixed.remove(&row);
                                zero_done[m - 1][kmax] = true;
                            }
                        }
                        _ => {
                            fixed.insert((offset + s * v.dofs + k) as u32, x);
                        }
                    }
                }
            }
            // `Extruded Child BC Zero` (BoundaryConditionUtils.F90:664-700):
            // after the BCs, every node of a boundary element of a child BC.
            if let Some(child) = &child_zero {
                let nb = self.mesh.n_bulk();
                for t in nb..nb + self.mesh.n_boundary() {
                    let el = self.mesh.element(ElemId(t as u32));
                    if !child.contains(&el.tag) {
                        continue;
                    }
                    for &n in el.nodes {
                        if let Some(s) = v.slot(n) {
                            fixed.insert((offset + s * v.dofs + k) as u32, 0.0);
                        }
                    }
                }
            }
        }
        if dg.is_some()
            && self.sim.model.boundary_conditions.iter().any(|bc| {
                keys.iter().any(|(_, key)| bc.get(key).is_some()) && self.target_nodes(bc).is_some()
            })
        {
            return Err(SolverError::Unsupported("point Dirichlet values (Target Nodes) of a DG solver".into()));
        }
        // SetDirichletBoundaries' point values (BoundaryConditionUtils.F90:803):
        // a condition with `Target Nodes` (or `Target Coordinates`) sets the
        // variable at those nodes.
        for bc in &self.sim.model.boundary_conditions {
            if !keys.iter().any(|(_, key)| bc.get(key).is_some()) {
                continue;
            }
            let Some(nodes) = self.target_nodes(bc) else { continue };
            for (k, key) in &keys {
                let Some(value) = bc.get(key) else { continue };
                let b = &self.sim.backends;
                let vals = crate::expr::eval_at_nodes_with(value, &nodes, &self.fields(), b.matc.as_deref(), &b.udfs)?;
                // SetPointValues (BoundaryConditionUtils.F90:1987-2028): with
                // `<name> Condition` a node whose condition is negative is
                // left free.
                let cond = match bc.get(&format!("{key} condition")) {
                    Some(c) => Some(crate::expr::eval_at_nodes_with(c, &nodes, &self.fields(), b.matc.as_deref(), &b.udfs)?),
                    None => None,
                };
                for (j, (&n, &x)) in nodes.iter().zip(&vals).enumerate() {
                    if cond.as_ref().is_some_and(|c| c[j] < 0.0) {
                        continue;
                    }
                    if let Some(s) = v.slot(n) {
                        fixed.insert((offset + s * v.dofs + k) as u32, x);
                    }
                }
            }
        }
        // SetDirichletBoundaries: `<name> Single Node` after the others.
        for (k, key) in &keys {
            for (n, x) in self.single_nodes(id, key)? {
                if let Some(s) = v.slot(n) {
                    fixed.insert((offset + s * v.dofs + k) as u32, x);
                }
            }
        }
        // DefaultDirichletBCs' procedure values on p edges (DefUtils.F90:
        // 6520-6575): `LocalBcBDOFs` projects the value over the boundary
        // element, the (fixed) node values are moved to the right-hand
        // side, and the edge dofs get the solution (`SolveLinSys`).
        if !pending.is_empty() {
            let d = layout.ok_or_else(|| SolverError::fatal("DefaultDirichletBCs", "p edges without a layout"))?;
            if self.mesh.dim() > 2 {
                return Err(SolverError::Unsupported("procedure Dirichlet values on 3D p elements (LocalBcBDOFs)".into()));
            }
            let geometry = self.p_geometry();
            let b = &self.sim.backends;
            let fields = self.fields();
            let mut ev = elmer_core::BasisEval::default();
            for (e, k, key) in &pending {
                let e = *e;
                d.boundary_extra_slots(e, &mut extra);
                let nodes = d.element_nodes(e);
                let n = nodes.len();
                let nd = n + extra.len();
                let mut xyz: Vec<[f64; 3]> = nodes.iter().map(|&m| self.mesh.coord(m)).collect();
                xyz.extend(extra.iter().map(|s| geometry.as_ref().and_then(|g| g.get(s).copied()).unwrap_or([0.0; 3])));
                let etype = self.mesh.element(e).etype;
                let basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                let value = self.bc_params(e).and_then(|bc| bc.get(key)).expect("pending from a BC value");
                // STIFF(p, q) at stiff[p * nd + q].
                let mut stiff = vec![0.0f64; nd * nd];
                let mut work = vec![0.0f64; nd];
                for qp in &rule {
                    basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let s = qp.weight * ev.det_j;
                    let mut ip = [0.0f64; 3];
                    for (a, c) in ip.iter_mut().enumerate() {
                        *c = (0..nd).fold(0.0, |acc, i| acc + ev.basis[i] * xyz[i][a]);
                    }
                    let at = PointLookup { inner: &fields, point: ip };
                    let load = crate::expr::eval_at_nodes_with(value, &[0], &at, b.matc.as_deref(), &b.udfs)?[0];
                    for p in 0..nd {
                        for q in 0..nd {
                            stiff[p * nd + q] += s * ev.basis[p] * ev.basis[q];
                        }
                        work[p] += s * load * ev.basis[p];
                    }
                }
                for (l, &m) in nodes.iter().enumerate() {
                    let row = node_slot(e, m).map(|s| (offset + s * v.dofs + k) as u32);
                    match row.and_then(|r| fixed.get(&r).copied()) {
                        Some(sv) => {
                            for kk in n..nd {
                                work[kk] -= sv * stiff[kk * nd + l];
                                stiff[kk * nd + l] = 0.0;
                            }
                        }
                        None => {
                            return Err(SolverError::Unsupported(
                                "p-edge procedure Dirichlet values with free boundary nodes (LocalBcBDOFs)".into(),
                            ))
                        }
                    }
                }
                let m = nd - n;
                if m == 1 {
                    work[nd - 1] /= stiff[(nd - 1) * nd + nd - 1];
                } else {
                    // SolveLinSys(STIFF(n+1:nd, n+1:nd), Work(n+1:nd), m).
                    let mut a: Vec<f64> = (0..m * m).map(|ij| stiff[(n + ij % m) * nd + n + ij / m]).collect();
                    let x = &mut work[n..];
                    match m {
                        2 => {
                            let det = a[0] * a[3] - a[2] * a[1];
                            if det == 0.0 {
                                return Err(SolverError::fatal("SolveLinSys2x2", "Singular matrix, sorry!"));
                            }
                            let det = 1.0 / det;
                            let bb = [x[0], x[1]];
                            x[0] = det * (a[3] * bb[0] - a[2] * bb[1]);
                            x[1] = det * (a[0] * bb[1] - a[1] * bb[0]);
                        }
                        4..=25 => {
                            let mut pivot = vec![0usize; m];
                            if !crate::follow_p::lu_decomp(&mut a, m, &mut pivot) {
                                return Err(SolverError::fatal("SolveLinSys", "LU-decomposition fails"));
                            }
                            crate::follow_p::lu_solve(&a, m, x, &pivot);
                        }
                        _ => {
                            return Err(SolverError::Unsupported(format!("SolveLinSys of {m} p edge dofs (3x3 or LAPACK)")))
                        }
                    }
                }
                for (j, &s) in extra.iter().enumerate() {
                    if let Some(t) = extra_slot(s) {
                        fixed.insert((offset + t * v.dofs + k) as u32, work[n + j]);
                    }
                }
            }
        }
        Ok((fixed.into_iter().collect(), rows.into_values().collect()))
    }

    /// `CheckPassiveElement` (ElementGeometry.F90:341): a bulk element whose
    /// body force gives `<var> Passive` is passive when the value is
    /// positive at all of its nodes; at some of them, when `Passive Element
    /// Min Nodes` or `Active Element Min Nodes` (solver, else body force)
    /// says so, else when at more than half.
    pub fn is_passive(&self, e: ElemId) -> Result<bool, SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(false) };
        if (e.0 as usize) >= self.mesh.n_bulk() {
            return Ok(false);
        }
        let key = format!("{} passive", self.sim.vars.by_id(id).name);
        if !self.sim.model.body_forces.iter().any(|b| b.get(&key).is_some()) {
            return Ok(false);
        }
        let Some(bf) = self.body_params(e).and_then(|b| b.body_force) else { return Ok(false) };
        let Some(vals) = self.real_at_nodes(bf, &key, e)? else { return Ok(false) };
        let n = vals.len();
        let pass = vals.iter().filter(|&&v| v > 0.0).count();
        let min = |k: &str| self.params().integer(k).or_else(|| bf.integer(k)).filter(|&m| m > 0);
        Ok(if pass == 0 {
            false
        } else if pass == n {
            true
        } else if let Some(m) = min("passive element min nodes") {
            pass >= m as usize
        } else if let Some(m) = min("active element min nodes") {
            pass > n - (m as usize).min(n)
        } else {
            2 * pass > n
        })
    }

    /// `DefaultDirichletBCs`' passive part (BoundaryConditionUtils.F90:941):
    /// a node of a passive element that no other active element has keeps
    /// its current value, unless a condition already fixes it.
    fn passive_values(&self, fixed: &mut BTreeMap<u32, f64>) -> Result<(), SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(()) };
        let v = self.sim.vars.by_id(id);
        let key = format!("{} passive", v.name);
        if !self.sim.model.body_forces.iter().any(|b| b.get(&key).is_some()) {
            return Ok(());
        }
        if self.sim.model.boundary_conditions.iter().any(|b| b.logical("passive target") == Some(true)) {
            return Err(SolverError::Unsupported("Passive Target (GetPassiveBoundary)".into()));
        }
        let active: Vec<ElemId> = self.active_elements().collect();
        let mut passive = Vec::with_capacity(active.len());
        let mut used = vec![false; self.mesh.n_nodes()];
        for &e in &active {
            let p = self.is_passive(e)?;
            if !p {
                for &k in self.mesh.element(e).nodes {
                    used[k as usize] = true;
                }
            }
            passive.push(p);
        }
        for (&e, &p) in active.iter().zip(&passive) {
            if !p {
                continue;
            }
            for &k in self.mesh.element(e).nodes {
                if used[k as usize] {
                    continue;
                }
                let Some(s) = v.slot(k) else { continue };
                for l in 0..v.dofs {
                    let d = (s * v.dofs + l) as u32;
                    fixed.entry(d).or_insert(v.values[d as usize]);
                }
            }
        }
        Ok(())
    }

    /// The boundary elements in the order `SetDirichletBoundaries` visits
    /// them (BoundaryConditionUtils.F90:487-640): element order, or with
    /// `Set Dirichlet BCs by BC Numbering` condition by condition (in the
    /// solver's `Dirichlet BC Order`, if given), so that at a node two
    /// conditions share the later one wins.
    fn dirichlet_element_order(&self) -> Result<Vec<ElemId>, SolverError> {
        const CALLER: &str = "SetDirichletBoundaries";
        let by_bc = self.sim.model.simulation.logical("set dirichlet bcs by bc numbering") == Some(true);
        let nbc = self.sim.model.boundary_conditions.len();
        let order = match self.params().get("dirichlet bc order") {
            Some(Value::Integer(v)) if by_bc => {
                if v.len() != nbc {
                    return Err(SolverError::fatal(CALLER, "'Dirichlet BC Order' is the wrong length!"));
                }
                Some(v.clone())
            }
            Some(_) if !by_bc => {
                self.warn(
                    CALLER,
                    "Requested 'Dirichlet BC Order' but not 'Set Dirichlet BCs by BC Numbering', ignoring...",
                );
                None
            }
            _ => None,
        };
        let elements: Vec<ElemId> = self.boundary_elements().collect();
        if !by_bc {
            return Ok(elements);
        }
        let mut out = Vec::with_capacity(elements.len());
        for i in 1..=nbc {
            let bc = match &order {
                Some(o) => o[i - 1] as usize,
                None => i,
            };
            out.extend(elements.iter().copied().filter(|&e| self.bc_id(e) == Some(bc)));
        }
        Ok(out)
    }

    /// The nodes of a condition's `Target Nodes` (1-based in the input), or
    /// of its `Target Coordinates`: for each row the closest node within
    /// `Target Coordinates Eps` over as many coordinates as given
    /// (`TargetCoordinatesToTargetNodes`, `FindClosestNode`). `None` without
    /// either.
    pub(crate) fn target_nodes(&self, bc: &ParamMap) -> Option<Vec<u32>> {
        target_nodes_of(self.mesh, bc)
    }

    /// `CalculateNodalWeights(Solver, WeightAtBoundary, Perm, VarName)`
    /// (SolverBasics.F90): the integral of each basis function over the
    /// boundary (or bulk) elements whose nodes all have a slot in `perm`,
    /// into the nodal variable `var_name` on `perm` (created when missing).
    /// When some BC (Body Force) gives `mask_name` only its elements count.
    pub fn calculate_nodal_weights(&mut self, at_boundary: bool, perm: &[u32], var_name: &str, mask_name: &str) -> Result<(), SolverError> {
        const CALLER: &str = "CalculateNodalWeights";
        let model = &self.sim.model;
        let cs = model.simulation.string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
        if !cs.starts_with("cartesian") {
            return Err(SolverError::Unsupported("CalculateNodalWeights in non-Cartesian coordinates".into()));
        }
        let key = normalize_key(var_name);
        let mask = normalize_key(mask_name);
        let use_mask = if at_boundary {
            model.boundary_conditions.iter().any(|b| b.get(&mask).is_some())
        } else {
            model.body_forces.iter().any(|b| b.get(&mask).is_some())
        };
        if !at_boundary && use_mask {
            return Err(SolverError::Unsupported("CalculateNodalWeights masked by a Body Force".into()));
        }
        let fe = self
            .sim
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature for nodal weights (elmer-fe)".into()))?;
        let n = perm.iter().filter(|&&p| p != NO_DOF).map(|&p| p as usize + 1).max().unwrap_or(0);
        let mut w = vec![0.0; n];
        let mesh = self.mesh;
        let nb = mesh.n_bulk();
        let range = if at_boundary { nb..nb + mesh.n_boundary() } else { 0..nb };
        let mut ev = elmer_core::BasisEval::default();
        for e in range.map(|e| ElemId(e as u32)) {
            let el = mesh.element(e);
            if el.nodes.iter().any(|&k| perm[k as usize] == NO_DOF) {
                continue;
            }
            if use_mask {
                let Some(bc) = model.bc_of_tag(el.tag).and_then(|b| model.boundary_conditions.get(b - 1)) else {
                    continue;
                };
                if bc.get(&mask).is_none() {
                    continue;
                }
            }
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
            for qp in fe.quadrature.gauss_points(el.etype, None) {
                fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
                for (j, &k) in el.nodes.iter().enumerate() {
                    w[perm[k as usize] as usize] += qp.weight * ev.det_j * ev.basis[j];
                }
            }
        }
        match self.sim.vars.id(&key) {
            Some(wid) => {
                let v = self.sim.vars.by_id_mut(wid);
                if v.values.len() != w.len() {
                    return Err(SolverError::fatal(CALLER, format!("{var_name}: an existing variable of another size")));
                }
                v.values = w;
            }
            None => {
                self.sim.vars.add(crate::Variable::new(&key, elmer_core::FieldKind::Nodal, 1, Some(perm.into()), w))?;
            }
        }
        Ok(())
    }

    /// `CalculateNodalWeights(Solver, .FALSE.)` / `(Solver, .TRUE.)` of
    /// SolverActivate: `<Var> Weights` over the bulk and `<Var> Boundary
    /// Weights` over the boundary, on the solver's permutation, masked by
    /// `Calculate <name>`. Nothing for a solver without a permuted variable.
    pub fn library_nodal_weights(&mut self, bulk: bool, boundary: bool) -> Result<(), SolverError> {
        let Some(v) = self.primary() else { return Ok(()) };
        let Some(perm) = v.perm.map(|p| p.to_vec()) else { return Ok(()) };
        if v.dofs != 1 {
            return Err(SolverError::Unsupported("Calculate Weights on a multi-component field".into()));
        }
        let name = v.name.to_string();
        if bulk {
            let w = format!("{name} weights");
            self.calculate_nodal_weights(false, &perm, &w, &format!("calculate {w}"))?;
        }
        if boundary {
            let w = format!("{name} boundary weights");
            self.calculate_nodal_weights(true, &perm, &w, &format!("calculate {w}"))?;
        }
        Ok(())
    }

    /// `CalculateNodalWeights(Solver, .TRUE., Perm, 'Periodic BC
    /// Coefficient '//Name, WeightVar)` of SetPeriodicBoundariesPass1/2: the
    /// boundary integral of each basis function over the boundaries that
    /// give the coefficient, kept as the variable of that name (on the
    /// solver's Perm) and handed to the backend for the jump rows.
    /// Returns the weights by permutation slot, `None` when no boundary
    /// gives a coefficient.
    pub fn periodic_jump_weights(&mut self) -> Result<Option<Vec<f64>>, SolverError> {
        const CALLER: &str = "CalculateNodalWeights";
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(None) };
        let var = self.sim.vars.by_id(id);
        let key = normalize_key(&format!("periodic bc coefficient {}", var.name));
        let model = &self.sim.model;
        let periodic = |bc: &ParamMap| {
            let n = &var.name;
            bc.logical(&format!("periodic bc {n}")) == Some(true)
                || bc.logical(&format!("anti periodic bc {n}")) == Some(true)
                || bc.get(&format!("periodic bc scale {n}")).is_some()
        };
        if !model.boundary_conditions.iter().any(|bc| bc.get(&key).is_some() && periodic(bc)) {
            return Ok(None);
        }
        if var.dofs != 1 {
            return Err(SolverError::Unsupported("Periodic BC Coefficient on a multi-component field".into()));
        }
        let cs = model.simulation.string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
        if !cs.starts_with("cartesian") {
            return Err(SolverError::Unsupported("Periodic BC Coefficient weights in non-Cartesian coordinates".into()));
        }
        let Some(perm) = var.perm.clone() else {
            return Err(SolverError::fatal("SetPeriodicBoundariesPass1", "Nodal weights needed for setting jumps!"));
        };
        let fe = self
            .sim
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature for nodal weights (elmer-fe)".into()))?;
        let n = perm.iter().filter(|&&p| p != NO_DOF).map(|&p| p as usize + 1).max().unwrap_or(0);
        let mut w = vec![0.0; n];
        let mesh = self.mesh;
        let nb = mesh.n_bulk();
        let mut ev = elmer_core::BasisEval::default();
        for e in (nb..nb + mesh.n_boundary()).map(|e| ElemId(e as u32)) {
            let el = mesh.element(e);
            if el.nodes.iter().any(|&k| perm[k as usize] == NO_DOF) {
                continue;
            }
            let Some(bc) = model.bc_of_tag(el.tag).and_then(|b| model.boundary_conditions.get(b - 1)) else {
                continue;
            };
            if bc.get(&key).is_none() {
                continue;
            }
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
            for qp in fe.quadrature.gauss_points(el.etype, None) {
                fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
                for (j, &k) in el.nodes.iter().enumerate() {
                    w[perm[k as usize] as usize] += qp.weight * ev.det_j * ev.basis[j];
                }
            }
        }
        if let Some(backend) = self.sim.backends.assembly.as_ref() {
            backend.set_periodic_jump_weights(&self.sim.vars.by_id(id).name, &w);
        }
        match self.sim.vars.id(&key) {
            Some(wid) => self.sim.vars.by_id_mut(wid).values = w.clone(),
            None => {
                self.sim.vars.add(crate::Variable::new(&key, elmer_core::FieldKind::Nodal, 1, Some(perm), w.clone()))?;
            }
        }
        Ok(Some(w))
    }

    /// How the variables go to the mesh of the next [`request_mesh_change`](Self::request_mesh_change).
    pub fn set_mesh_transfer(&mut self, t: crate::remesh::MeshTransfer) {
        self.sim.adaptive.transfer = t;
    }

    /// The rows of `A % ConstrainedDOF`: the Dirichlet dofs of the
    /// solver's last assembly.
    pub fn constrained_rows(&self) -> Vec<u32> {
        self.sim.slots[self.slot].asm.constrained.iter().map(|&(r, _)| r).collect()
    }

    /// `A % ConstrainedDOF(row) = .TRUE.` for rows a solver fixed itself
    /// after the Dirichlet conditions (`ConstrainUnused`), with value 0.
    pub fn mark_constrained(&mut self, rows: &[u32]) {
        let c = &mut self.sim.slots[self.slot].asm.constrained;
        let mut have: std::collections::HashSet<u32> = c.iter().map(|&(d, _)| d).collect();
        for &r in rows {
            if have.insert(r) {
                c.push((r, 0.0));
            }
        }
    }

    /// The `Periodic BC Explicit` Dirichlet values of the solver's
    /// variable, from its current values (`SetPeriodicBoundariesPass1`).
    fn explicit_periodic_values(&self) -> Result<Vec<(u32, f64)>, SolverError> {
        let (Some(backend), Some(id)) = (self.sim.backends.assembly.as_ref(), self.sim.slots[self.slot].variable) else {
            return Ok(Vec::new());
        };
        backend.explicit_periodic_values(&self.sim.slots[self.slot].params, &self.sim.vars.by_id(id).values)
    }

    /// Refuses `Periodic BC Explicit` on a path that takes the solver's own
    /// Dirichlet values.
    fn refuse_explicit_periodic(&self) -> Result<(), SolverError> {
        if self.explicit_periodic_values()?.is_empty() {
            Ok(())
        } else {
            Err(SolverError::Unsupported("Periodic BC Explicit with a solver's own Dirichlet values".into()))
        }
    }

    /// `DefaultDirichletBCs` + `EnforceDirichletConditions`.
    pub fn default_dirichlet(&mut self) -> Result<(), SolverError> {
        self.default_dirichlet_after(&[])
    }

    /// [`default_dirichlet`](Self::default_dirichlet) after the solver set
    /// `first` itself (`SetDirichletPoint` before `DefaultDirichletBCs`):
    /// the boundary conditions' own values win where both set a dof.
    pub fn default_dirichlet_after(&mut self, first: &[(u32, f64)]) -> Result<(), SolverError> {
        // DefUtils.F90:6326 and 6662-6726: `release <var> {e}` takes the
        // edge DOFs of a BC's faces out of every Dirichlet condition. Only
        // for a solver that gathers them itself
        // ([`default_dirichlet_released`](Self::default_dirichlet_released)).
        if let Some(var) = self.variable_name() {
            let key = format!("release {} {{e}}", var.to_ascii_lowercase());
            let released = self.sim.model.boundary_conditions.iter().any(|bc| {
                bc.0.keys().any(|k| k.starts_with(&key) && bc.logical(k) == Some(true))
            });
            if released {
                return Err(SolverError::Unsupported(format!(
                    "'{key}': releasing edge DOFs from Dirichlet conditions (DefaultDirichletBCs ReleaseDir)"
                )));
            }
        }
        self.default_dirichlet_released(first, &std::collections::HashSet::new())
    }

    /// [`default_dirichlet_after`](Self::default_dirichlet_after) with the
    /// dofs `released` (`ReleaseDir`) taken out of every condition once all
    /// are known (DefUtils.F90:7106-7121).
    pub fn default_dirichlet_released(
        &mut self,
        first: &[(u32, f64)],
        released: &std::collections::HashSet<u32>,
    ) -> Result<(), SolverError> {
        self.default_finish_boundary_assembly()?;
        if total_feti(self.params()) {
            return self.total_feti_dirichlet(first);
        }
        self.periodic_jump_weights()?;
        // DefUtils.F90:6289: the soft limiter, after what the solver set and
        // before the boundary conditions.
        let limited = if self.params().logical("apply limiter") == Some(true) {
            let limited = self.determine_soft_limiter()?;
            // DefUtils.F90:6295-6305: `Apply Limiter Loads After`, the
            // nodal loads after the limiter has read the loads of the
            // system.
            if self.limiter_loads_after(true) {
                self.sim.set_nodal_loads(self.slot, self.mesh, self.log)?;
            }
            limited
        } else {
            Vec::new()
        };
        // The body-force values are in `values`, after the BCs' own.
        let (values, rows) = self.dirichlet_values_with_rows()?;
        let mut fixed: BTreeMap<u32, f64> = first.iter().copied().collect();
        fixed.extend(limited);
        // SetDirichletBoundaries: the periodic passes, with the explicit
        // slave values, come before the boundary conditions' own.
        fixed.extend(self.explicit_periodic_values()?);
        fixed.extend(values);
        self.passive_values(&mut fixed)?;
        fixed.retain(|s, _| !released.contains(s));
        crate::constraint_modes::set_boundaries(self, &mut fixed)?;
        let fixed: Vec<(u32, f64)> = fixed.into_iter().collect();
        self.plane_rows()?;
        self.lumped_rows()?;
        self.curve_rows()?;
        self.friction_boundaries()?;
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let slot = &mut sim.slots[self.slot];
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"))?;
        let bulk = match slot.asm.bulk.as_mut() {
            Some((v, r)) => (Some(v.as_mut_slice()), Some(r.as_mut_slice())),
            None => (None, None),
        };
        let dp = crate::assembly::with_matrix_complex(&slot.params, slot.matrix_complex);
        backend.try_apply_dirichlet_rows_bulk(&mut sys.matrix, &mut sys.rhs, bulk, &rows, &fixed, &dp)?;
        if let Some(m) = sys.mass.as_mut() {
            crate::eigen::dirichlet_mass(m, &fixed, &slot.params, slot.nof_eigen)?;
        }
        // `A % ConstrainedDOF`, which source control reads.
        slot.asm.constrained = fixed;
        Ok(())
    }

    /// `DefaultDirichletBCs` with `Total Feti` returns at once
    /// (DefUtils.F90:6252): the conditions become Lagrange coefficients
    /// (`FetiAddDtoB`, Feti.F90:612-669), gathered here for the backend over
    /// the boundary elements in mesh order, where the first element that
    /// sets a dof gives its value. Body force values are no part of that
    /// scheme in Elmer, which drops them; they are refused.
    fn total_feti_dirichlet(&mut self, first: &[(u32, f64)]) -> Result<(), SolverError> {
        let refuse = |m: &str| Err(SolverError::Unsupported(format!("Total Feti with {m}")));
        let v = self.primary().ok_or_else(|| SolverError::fatal("FetiAddDtoB", "solver has no variable"))?;
        if v.dofs != 1 {
            return refuse("more than one dof per node");
        }
        if !first.is_empty() {
            return refuse("Dirichlet values set by the solver");
        }
        let name = self.variable_name().unwrap_or_default().to_string();
        let model = &self.sim.model;
        if model.body_forces.iter().any(|b| b.get(&name).is_some()) {
            return refuse("a Dirichlet value in a Body Force");
        }
        for bc in &model.boundary_conditions {
            for k in ["upper limit", "lower limit", "condition", "single node"] {
                if bc.get(&format!("{name} {k}")).is_some() {
                    return refuse(&format!("{name} {k}"));
                }
            }
            if bc.get(&name).is_some() && self.target_nodes(bc).is_some() {
                return refuse("point Dirichlet values (Target Nodes)");
            }
        }
        let mut conditions: Vec<(u32, f64)> = Vec::new();
        let mut done = std::collections::HashSet::new();
        for e in self.boundary_elements().collect::<Vec<ElemId>>() {
            let Some(bc) = self.bc_params(e) else { continue };
            let nodes = self.mesh.element(e).nodes;
            let slots: Vec<Option<usize>> = nodes
                .iter()
                .map(|&n| v.perm.map_or(Some(n), |p| p.get(n as usize).copied().filter(|&s| s != NO_DOF)).map(|s| s as usize))
                .collect();
            // ActiveBoundaryElement: every node has a dof.
            if slots.iter().any(Option::is_none) {
                continue;
            }
            let Some(vals) = self.real_at_nodes(bc, &name, e)? else { continue };
            for (s, x) in slots.into_iter().flatten().zip(vals) {
                if done.insert(s) {
                    conditions.push((s as u32, x));
                }
            }
        }
        let backend = self
            .sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let sys = self.sim.slots[self.slot]
            .system
            .as_ref()
            .ok_or_else(|| SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"))?;
        backend.total_feti_conditions(&sys.matrix, &conditions)?;
        self.sim.slots[self.slot].asm.constrained = Vec::new();
        Ok(())
    }

    /// `DefaultDirichletBCs` once more with `A % PrecValues` in place of
    /// `A % Values`, after [`default_dirichlet`](Self::default_dirichlet): the same constrained dofs,
    /// their rows cleared and the diagonal scaled from the preconditioning
    /// values (EnforceDirichletConditions, BoundaryConditionUtils.F90:3269).
    /// It sets the right-hand side again too, with that scale, which a zero
    /// value does not show. Nothing without a preconditioning matrix.
    pub fn default_dirichlet_prec(&mut self) -> Result<(), SolverError> {
        let sim = &mut *self.sim;
        let slot = &sim.slots[self.slot];
        if slot.asm.prec.is_none() || slot.asm.constrained.is_empty() {
            return Ok(());
        }
        if !self.dirichlet_values_with_rows()?.1.is_empty() {
            return Err(SolverError::Unsupported("periodic or other dependent rows with a preconditioning matrix".into()));
        }
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let slot = &mut sim.slots[self.slot];
        let (Some(sys), Some(prec)) = (slot.system.as_mut(), slot.asm.prec.as_mut()) else { return Ok(()) };
        if prec.len() != sys.matrix.values.len() {
            return Err(SolverError::fatal("DefaultDirichletBCs", "the preconditioning matrix has another size"));
        }
        let dp = crate::assembly::with_matrix_complex(&slot.params, slot.matrix_complex);
        std::mem::swap(&mut sys.matrix.values, prec);
        let done = backend.try_apply_dirichlet_rows_bulk(&mut sys.matrix, &mut sys.rhs, (None, None), &[], &slot.asm.constrained, &dp);
        std::mem::swap(&mut sys.matrix.values, prec);
        done
    }

    /// `DefaultDirichletBCs` with the dof values a solver gathered itself:
    /// applies `fixed` to the system and records them as the constrained
    /// dofs (`A % ConstrainedDOF`), as [`default_dirichlet`](Self::default_dirichlet)
    /// does, so that linear constraints, source control and loads see them.
    /// [`apply_dirichlet_values`](Self::apply_dirichlet_values) with the
    /// rows of [`dirichlet_values_with_rows`](Self::dirichlet_values_with_rows)
    /// set first (after the backend's periodic dependencies).
    pub fn apply_dirichlet_values_with_rows(
        &mut self,
        fixed: &[(u32, f64)],
        rows: &[crate::backend::DirectRow],
    ) -> Result<(), SolverError> {
        self.refuse_explicit_periodic()?;
        self.periodic_jump_weights()?;
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let slot = &mut sim.slots[self.slot];
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"))?;
        let bulk = match slot.asm.bulk.as_mut() {
            Some((v, r)) => (Some(v.as_mut_slice()), Some(r.as_mut_slice())),
            None => (None, None),
        };
        let dp = crate::assembly::with_matrix_complex(&slot.params, slot.matrix_complex);
        backend.try_apply_dirichlet_rows_bulk(&mut sys.matrix, &mut sys.rhs, bulk, rows, fixed, &dp)?;
        slot.asm.constrained = fixed.to_vec();
        Ok(())
    }

    /// The mass half of `DefaultDirichletBCs` for a solver that applied its
    /// Dirichlet rows with [`apply_dirichlet_values_with_rows`](Self::apply_dirichlet_values_with_rows):
    /// the mass rows of the `fixed` dofs zeroed (`CRS_ZeroRow` on `Matrix %
    /// MassValues`). Nothing happens without a mass matrix.
    pub fn dirichlet_mass(&mut self, fixed: &[(u32, f64)]) -> Result<(), SolverError> {
        let slot = &mut self.sim.slots[self.slot];
        if let Some(m) = slot.system.as_mut().and_then(|s| s.mass.as_mut()) {
            crate::eigen::dirichlet_mass(m, fixed, &slot.params, slot.nof_eigen)?;
        }
        Ok(())
    }

    pub fn apply_dirichlet_values(&mut self, fixed: &[(u32, f64)]) -> Result<(), SolverError> {
        self.refuse_explicit_periodic()?;
        self.periodic_jump_weights()?;
        let sim = &mut *self.sim;
        let backend = sim
            .backends
            .assembly
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let slot = &mut sim.slots[self.slot];
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"))?;
        let dp = crate::assembly::with_matrix_complex(&slot.params, slot.matrix_complex);
        backend.try_apply_dirichlet(&mut sys.matrix, &mut sys.rhs, fixed, &dp)?;
        if let Some(m) = sys.mass.as_mut() {
            crate::eigen::dirichlet_mass(m, fixed, &slot.params, slot.nof_eigen)?;
        }
        slot.asm.constrained = fixed.to_vec();
        Ok(())
    }

    /// `DefaultSolve` (DefUtils.F90:4470): returns early when `Linear System
    /// Solver Disabled`; with `Monolithic Slave` the system is merged with
    /// the slave solver's first (`MergeSlaveSolvers`, ContactUtils.F90:2619),
    /// solved and split again; otherwise see [`solve_system`](Self::solve_system).
    /// Returns the variable norm.
    pub fn default_solve(&mut self) -> Result<f64, SolverError> {
        let disabled = self.params().logical("linear system solver disabled") == Some(true);
        let norm = self.default_solve_namespaces()?;
        // DefUtils.F90:4621-4624: with flux corrected transport the
        // corrector goes on the low order solution.
        if crate::fct::active(self.params()) && !disabled {
            crate::fct::correction(self)?;
        }
        Ok(norm)
    }

    /// [`default_solve`](Self::default_solve) up to the FCT correction.
    fn default_solve_namespaces(&mut self) -> Result<f64, SolverError> {
        // DefUtils.F90:4502-4508: `Linear System Namespace Number` n > 0
        // pushes the namespace `linsys<n>:`, so that `linsys<n>: <key>`
        // stands for `<key>` until the solve returns.
        let p = self.params();
        let ns = self.creal(p, "linear system namespace number")?.map_or(0, |x| x.round() as i64);
        if p.logical("linear system trialing") == Some(true) {
            return self.default_solve_trialing(ns.max(1));
        }
        if ns <= 0 {
            return self.default_solve_in_namespace();
        }
        self.info("DefaultSolve", &format!("Linear system namespace number: {}", crate::fortran_fmt::i2s(ns)), 7);
        crate::block_system::with_namespace(self, &format!("linsys{ns}:"), |ctx| ctx.default_solve_in_namespace())
    }

    /// `Linear System Trialing` (DefUtils.F90:4579-4604): the solve starts
    /// in namespace `linsys<n>:` and, while the linear solver does not
    /// converge, `SolveSystem` is repeated in the next one; none left is
    /// fatal. With `Linear System Trialing Conserve` the converged namespace
    /// becomes the next solve's `Linear System Namespace Number`, back to the
    /// first after `Linear System Trialing Conserve Rounds` reuses. Only
    /// `SolveSystem` is repeated, so the source control, monolithic slave,
    /// constraint, complex and nonlinear post-solver paths are refused.
    fn default_solve_trialing(&mut self, mut ns: i64) -> Result<f64, SolverError> {
        let p = self.params();
        for k in ["apply source control", "monolithic slave", "linear system complex", "harmonic mode", "apply contact bcs", "linear system block mode"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("Linear System Trialing with {k}")));
            }
        }
        if p.get("nonlinear post solvers").is_some() {
            return Err(SolverError::Unsupported("Linear System Trialing with Nonlinear Post Solvers".into()));
        }
        crate::constraints::generate(self)?;
        let slot = &self.sim.slots[self.slot];
        if slot.constraints.is_some() || slot.own_constraints.is_some() || slot.add_matrix.is_some() {
            return Err(SolverError::Unsupported("Linear System Trialing with linear constraints".into()));
        }
        self.sim.slots[self.slot].lin_converged = true;
        let mut norm;
        let mut first = true;
        loop {
            let prefix = format!("linsys{ns}");
            if !first && !self.params().0.keys().any(|k| k.starts_with(&prefix)) {
                return Err(SolverError::fatal("DefaultSolve", "Exhausted all linear system strategies!"));
            }
            self.info("DefaultSolve", &format!("Linear system namespace number: {}", crate::fortran_fmt::i2s(ns)), 7);
            norm = crate::block_system::with_namespace(self, &format!("{prefix}:"), |ctx| {
                if ctx.params().logical("linear system solver disabled") == Some(true) {
                    ctx.info("DefaultSolve", "Solver disabled, exiting early!", 10);
                    return Ok(ctx.convergence().map_or(0.0, |c| c.norm));
                }
                ctx.solve_system()
            })?;
            if self.sim.slots[self.slot].lin_converged {
                break;
            }
            ns += 1;
            first = false;
        }
        let p = &mut self.sim.slots[self.slot].params;
        if p.logical("linear system trialing conserve") == Some(true) {
            if let Some(max) = p.integer("linear system trialing conserve rounds") {
                let prev = p.real("linear system namespace number").map(|x| x.round() as i64);
                let mut count = if prev == Some(ns) {
                    1 + p.integer("linear system namespace conserve count").unwrap_or(0)
                } else {
                    0
                };
                if count > max {
                    ns = 0;
                    count = 0;
                }
                p.insert("Linear System Namespace Conserve Count", Value::Integer(vec![count]));
            }
            p.insert("Linear System Namespace Number", Value::real(ns as f64));
        }
        Ok(norm)
    }

    fn default_solve_in_namespace(&mut self) -> Result<f64, SolverError> {
        crate::constraints::generate(self)?;
        if let Some(c) = self.contact_backend()? {
            c.before_solve(self)?;
        }
        let slot = &self.sim.slots[self.slot];
        if (slot.constraints.is_some() || slot.own_constraints.is_some())
            && ["apply source control", "monolithic slave"]
                .iter()
                .any(|k| slot.params.logical(k) == Some(true))
        {
            return Err(SolverError::Unsupported(
                "linear constraints with Apply Source Control or Monolithic Slave".into(),
            ));
        }
        if self.params().logical("linear system solver disabled") == Some(true) {
            // ChangeToHarmonicSystem (DefUtils.F90:4535) comes first.
            if self.params().logical("harmonic mode") == Some(true)
                && self.params().logical("harmonic mode real") != Some(true)
                && self.params().logical("eigen analysis") != Some(true)
            {
                crate::harmonic::harmonic_mode_disabled(self)?;
            }
            self.info("DefaultSolve", "Solver disabled, exiting early!", 10);
            return Ok(self.convergence().map_or(0.0, |c| c.norm));
        }
        // SolveSystem's BlockMode (SolveCore.F90:3242): BlockSolveExt in
        // place of SolveLinearSystem.
        // DefaultSolve's `Harmonic Mode` (DefUtils.F90:4535) comes before
        // SolveSystem: the block solve of the harmonic system.
        if crate::block_mode::active(self.params())
            && self.params().logical("harmonic mode") == Some(true)
            && self.params().logical("harmonic mode real") != Some(true)
            && !crate::eigen::active(self)
            && !crate::harmonic::active(self)
        {
            for k in ["apply source control", "apply nonlinear control", "monolithic slave", "nonlinear system acceleration"] {
                if self.params().logical(k) == Some(true) {
                    return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
                }
            }
            return crate::harmonic::harmonic_mode(self);
        }
        if crate::block_mode::active(self.params()) {
            for k in ["apply source control", "apply nonlinear control", "monolithic slave", "nonlinear system acceleration"] {
                if self.params().logical(k) == Some(true) {
                    return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
                }
            }
            return crate::block_mode::solve(self);
        }
        // Only SolveSystem's restriction path merges an AddMatrix.
        if self.sim.slots[self.slot].add_matrix.is_some() {
            let p = self.params();
            if ["apply source control", "apply nonlinear control", "monolithic slave", "harmonic mode"]
                .iter()
                .any(|k| p.logical(k) == Some(true))
                || self.sim.slots[self.slot].cmodes.as_ref().is_some_and(|m| !m.frozen)
                || crate::eigen::active(self)
                || crate::harmonic::active(self)
            {
                return Err(SolverError::Unsupported("an AddMatrix (circuit rows) outside a plain linear solve".into()));
            }
        }
        if self.params().logical("apply source control") == Some(true) {
            return crate::control::solve_controlled(self);
        }
        if self.params().logical("apply nonlinear control") == Some(true) {
            return crate::control::solve_nonlinear_controlled(self);
        }
        if self.params().logical("monolithic slave") == Some(true) {
            return crate::monolithic::solve_merged(self);
        }
        if let Some(modes) = self.sim.slots[self.slot].cmodes.clone().filter(|m| !m.frozen) {
            // SolveSystem (SolveCore.F90:3214-3292) with `Eigen Analysis`:
            // the first loop is the eigen solve (ConstraintModesDriver
            // returns at once, SolveCore.F90:4093-4095 and 4239-4241), then
            // each mode with `Skip Eigen Analysis` set for good
            // (SolveCore.F90:4103).
            if crate::eigen::active(self) {
                crate::eigen::solve(self)?;
                self.sim.slots[self.slot].params.insert("Skip Eigen Analysis", Value::Logical(true));
            }
            return crate::constraint_modes::solve_modes(self, modes);
        }
        // SolveSystem's eigen branch (SolveCore.F90:1410): no ComputeChange.
        if crate::eigen::active(self) {
            return crate::eigen::solve(self);
        }
        // SolveSystem's harmonic branch (SolveCore.F90:1408).
        if crate::harmonic::active(self) {
            return crate::harmonic::solve(self);
        }
        // DefaultSolve's `Harmonic Mode` (DefUtils.F90:4535).
        if self.params().logical("harmonic mode") == Some(true) {
            if self.params().logical("harmonic mode real") == Some(true) {
                crate::harmonic::harmonic_mode_real(self)?;
            } else {
                return crate::harmonic::harmonic_mode(self);
            }
        }
        self.solve_system()
    }

    /// `SolveSystem` -> `SolveLinearSystem` (SolveCore.F90:1186): keep the
    /// previous iterate when needed, the zero right-hand-side shortcut,
    /// `Linear System Scaling` (default on) around the solve, the
    /// nullify-guess options, the solve with the linear solver the section
    /// selects, then the nonlinear `ComputeChange`. Returns the variable norm.
    pub(crate) fn solve_system(&mut self) -> Result<f64, SolverError> {
        let vanka_blocks = self.vanka_blocks();
        let (mesh, log, comm, slot_ix) = (self.mesh, self.log, self.comm, self.slot);
        let sim = &mut *self.sim;
        let nonlin_iter = sim.vars.scalar("nonlin iter");
        // `Nonlinear System Acceleration`: the SAVEd history, taken here and
        // put back on the way out.
        let mut anderson = None;
        if sim.slots[slot_ix].params.logical("nonlinear system acceleration") == Some(true) {
            let p = &sim.slots[slot_ix].params;
            if p.logical("linear system residual mode") == Some(true) {
                return Err(SolverError::Unsupported("Nonlinear System Acceleration with Linear System Residual Mode".into()));
            }
            if comm.size() > 1 {
                return Err(SolverError::Unsupported("Nonlinear System Acceleration in parallel".into()));
            }
            if sim.slots.iter().enumerate().any(|(i, s)| i != slot_ix && s.params.logical("nonlinear system acceleration") == Some(true)) {
                return Err(SolverError::fatal("NonlinearAcceleration", "Current implementation only supports one solver!"));
            }
            anderson = match sim.slots[slot_ix].anderson.take() {
                Some(a) => Some(a),
                None => {
                    let n = sim.slots[slot_ix].system.as_ref().map_or(0, |s| s.matrix.nrows);
                    log.info("NonlinearAcceleration", "Allocating structures for solution history", 8);
                    Some(crate::anderson::Anderson::new(&sim.slots[slot_ix].params, n)?)
                }
            };
        }
        let schur = schur_matrix(sim, slot_ix, &sim.slots[slot_ix].params);
        let mg = crate::multigrid::transfers(sim, slot_ix, mesh)?;
        let pmg_degrees = match crate::amg::wants_preconditioner(&sim.slots[slot_ix].params)? {
            Some(crate::amg::MgPrec::PElement) => {
                let n = sim.slots[slot_ix].variable.map_or(0, |id| sim.vars.by_id(id).values.len());
                Some(crate::pmg::degrees(sim, slot_ix, mesh, n)?)
            }
            _ => None,
        };
        let eliminate = before_linsolve(&sim.slots[slot_ix].params)?;
        // BlockSolve.F90's shared block matrix ([`crate::block_alias`]).
        let mut block_plan = crate::block_alias::plan(sim, slot_ix, !eliminate, comm.size() > 1);
        // SolveCore.F90:3150-3163 (ListGetCReal).
        let relaxation = crate::expr::eval_creal(
            &sim.slots[slot_ix].params,
            "nonlinear system relaxation factor",
            &crate::expr::SimFields { vars: &sim.vars, mesh, dg: sim.dg_indexes.as_ref() },
            sim.backends.matc.as_deref(),
            &sim.backends.udfs,
        )?;
        let slot = &mut sim.slots[slot_ix];
        let id = slot
            .variable
            .ok_or_else(|| SolverError::fatal("DefaultSolve", "solver has no variable"))?;
        // The bound of an MPRGP solve (`Var % LowerLimit` / `UpperLimit`).
        let lim = slot.limiter.as_ref().and_then(|l| l.mprgp_bound());
        // The preconditioner of a matrix's first solve is computed whatever
        // `Linear System Precondition Recompute` and friends say; a later
        // solve would reuse it, which the preconditioner factory refuses.
        // IterSolve.F90:1108-1118: with `Linear System Refactorize = False`
        // and no `Linear System Precondition Recompute` above 1, the ILU
        // (`A % ILUValues`) of the first solve is kept for every later one:
        // the kept preconditioner of a real iterative solve with an ILU
        // preconditioner. `No Precondition Recompute` uses the ILU an
        // earlier solve left, and makes none itself.
        let first_solve;
        let p = &slot.params;
        // Serial only: a distributed solve keeps its preconditioner in its
        // own backend, which reads the reuse keywords from `p` itself.
        let keep_ilu = self.comm.size() == 1 && crate::linsys::keeps_ilu(p);
        let no_ilu = keep_ilu && p.logical("no precondition recompute") == Some(true) && slot.kept_ilu.borrow().is_none();
        let p = if no_ilu {
            first_solve = crate::linsys::without_ilu(p);
            &first_solve
        } else if keep_ilu || (slot.linear_solves == 0 && crate::linsys::precond_reuse(p)) {
            first_solve = crate::linsys::without_precond_reuse(p);
            &first_solve
        } else {
            p
        };
        // A solve that recomputes it (`No Precondition Recompute = False`, set
        // between the solves) leaves its ILU for such a later one.
        let refill = !keep_ilu
            && self.comm.size() == 1
            && p.get("no precondition recompute").is_some()
            && crate::linsys::keeps_ilu(&crate::linsys::with_precond_kept(p));
        let kept_ilu = if (keep_ilu && !no_ilu) || refill { Some(std::mem::take(&mut slot.kept_ilu)) } else { None };
        if let Some(k) = kept_ilu.as_ref().filter(|_| refill) {
            *k.borrow_mut() = None;
        }
        slot.linear_solves += 1;
        // Only a factorized (ILU) preconditioner is kept; the diagonal one
        // reads the matrix at each application, so `No Precondition
        // Recompute` changes nothing for it.
        let factorized = p.string("linear system preconditioning").is_some_and(|m| normalize_key(m).starts_with("ilu"));
        let p_unkept;
        let p = if !factorized && p.logical("no precondition recompute") == Some(true) {
            let mut q = p.clone();
            q.0.remove("no precondition recompute");
            if p.string("linear system solver").is_some_and(|m| normalize_key(m) == "iterative") {
                q.0.remove("linear system refactorize");
            }
            p_unkept = q;
            &p_unkept
        } else {
            p
        };
        for k in [
            "nonlinear system acceleration scaled",
            "nonlinear system compute change in scaled system",
            "linear system normalize guess",
        ] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("SolveLinearSystem option {k}")));
            }
        }
        // `A % PrecValues` of this assembly, for the preconditioner (taken:
        // the next `DefaultInitialize` starts a new one).
        let prec_values = slot.asm.prec.take();
        let sys = slot
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("DefaultSolve", "no assembled system"))?;
        // SolveWithLinearRestriction: `Export Lagrange Multiplier` keeps the
        // multipliers in `Lagrange Multiplier <equation>` (or `Lagrange
        // Multiplier Name`), the initial guess of the next solve.
        // SolveCore.F90:5688-5693: the multipliers of the constraint rows,
        // or the AddMatrix's rows past the system's (the circuit unknowns).
        // HaveRestrictionMatrix (SolveCore.F90:3064-3087) reduces over the
        // ranks of a partitioned run: one without constraint rows of its own
        // still solves with restrictions, and exports none (j = 0).
        let any_constraints = sim.backends.collection.as_ref().map(|_| {
            let mut any = [if slot.constraints.is_some() || slot.own_constraints.is_some() { 1.0 } else { 0.0 }];
            comm.max_f64(&mut any);
            any[0] != 0.0
        });
        let restriction_rows = match (slot.constraints.as_ref().or(slot.own_constraints.as_ref()), slot.add_matrix.as_ref()) {
            (Some(c), _) => Some(c.matrix.nrows),
            (None, Some(add)) => Some(add.matrix.nrows.saturating_sub(sys.matrix.nrows)),
            (None, None) => (any_constraints == Some(true)).then_some(0),
        };
        let mult: Option<(crate::VarId, Vec<f64>)> = match restriction_rows {
            Some(m) if slot.params.logical("export lagrange multiplier") == Some(true) => {
                let name = match slot.params.string("lagrange multiplier name") {
                    Some(n) => normalize_key(n),
                    None => normalize_key(&format!(
                        "lagrange multiplier {}",
                        slot.params.string("equation").unwrap_or("")
                    )),
                };
                let mid = match sim.vars.id(&name) {
                    Some(mid) => mid,
                    None => {
                        log.info("SolveWithLinearRestriction", "Creating variable for Lagrange multiplier", 8);
                        // A complex system's multipliers are a 2-component
                        // vector (VariableAddVector, `<name> 1|2`).
                        if slot.params.logical("linear system complex") == Some(true) {
                            let comps = [format!("{name} 1"), format!("{name} 2")];
                            sim.vars.add_with_components(
                                crate::Variable::new(&name, elmer_core::FieldKind::Global, 2, None, vec![0.0; m]),
                                &comps,
                            )?
                        } else {
                            sim.vars.add(crate::Variable::new(
                                &name,
                                elmer_core::FieldKind::Global,
                                1,
                                None,
                                vec![0.0; m],
                            ))?
                        }
                    }
                };
                let mv = sim.vars.by_id_mut(mid);
                if mv.values.len() < m {
                    log.info(
                        "SolveWithLinearRestriction",
                        &format!("Increasing Lagrange multiplier size to: {}", crate::fortran_fmt::i2s(m as i64)),
                        8,
                    );
                    mv.values.resize(m, 0.0);
                }
                Some((mid, mv.values[..m].to_vec()))
            }
            _ => None,
        };
        // SolveCore.F90:6059-6070 (SkipConstraints): the change of the
        // collection solution is skipped and taken over the first n entries
        // once the solution is picked (:6223-6226).
        // The `solution` measure must skip them too (:6062-6066).
        let skip_constraints = p.logical("nonlinear system convergence without constraints") == Some(true)
            || p.logical("nonlinear system consistent norm") == Some(true)
            || p.string("nonlinear system convergence measure") == Some("solution");
        let var = sim.vars.by_id_mut(id);
        let n = sys.matrix.nrows;
        // SolveSystem's RestrictionMode: SolveWithLinearRestriction solves
        // the collection system [A C^T; C 0] instead.

        // SolveCore.F90:3150-3186: keep the previous iterate in residual
        // mode, when relaxing or when measuring the solution change.
        let residual_mode = p.logical("linear system residual mode") == Some(true);
        if residual_mode
            && matches!(
                p.string("nonlinear system convergence measure"),
                Some("residual") | Some("linear system residual")
            )
        {
            return Err(SolverError::Unsupported(
                "Linear System Residual Mode with a residual convergence measure".into(),
            ));
        }
        let need_prev = residual_mode
            || relaxation.is_some_and(|r| r != 1.0)
            || matches!(
                p.string("nonlinear system convergence measure"),
                Some("residual") | Some("solution")
            );
        if need_prev {
            var.nonlin_values = Some(var.values[..n].to_vec());
        }

        // SolveCore.F90:3177-3189: in residual mode solve A dx = b - A x0
        // from dx = 0; ComputeChange adds x0 back.
        let mut res = if residual_mode {
            // :3180-3181: x0 in the n-t components of the n-t system first
            // (RotateNTSystemAll); NonlinValues above stay Cartesian.
            let mut x0 = var.values[..n].to_vec();
            if let (Some(nt), Some(perm)) = (slot.nt.as_ref(), var.perm.as_deref()) {
                nt.rotate_all(&mut x0, perm, var.dofs, mesh.dim());
            }
            // LinearSystemResidual (SolveCore.F90:2991-3015): the product is
            // MatrixVectorMultiply's, CRS_MatrixVectorMultiply for the
            // system's `A % ndeg` (its dofs).
            let r = match &sim.backends.matvec {
                // In parallel (:3004-3006) the owned rows take the split
                // matrix's product off the rhs summed over the copies
                // (ParallelInitSolve's ExchangeRHSIf adds them into b
                // itself), and a copy's row its own rhs off itself
                // (SParUpdateResult hands it `A % RHS`): zero.
                Some(mv) => {
                    let mut r = mv.owned_residual(&sys.matrix, &x0, &sys.rhs[..n])?;
                    r.iter_mut().for_each(|ri| *ri = 0.0 - *ri);
                    r
                }
                None => {
                    let mut r = vec![0.0; n];
                    crate::matvec::crs_matrix_vector_multiply(&sys.matrix, var.dofs, &x0, &mut r);
                    for (ri, bi) in r.iter_mut().zip(&sys.rhs[..n]) {
                        *ri = bi - *ri;
                    }
                    r
                }
            };
            var.values[..n].iter_mut().for_each(|x| *x = 0.0);
            Some(r)
        } else {
            None
        };
        // SolveWithLinearRestriction gets the residual in residual mode
        // (SolveCore.F90:3183-3186), its initial guess zeroed.
        // In a partitioned run the collection system is solved by every
        // rank once any has constraint rows; one without takes none.
        let local = slot.constraints.as_ref().or(slot.own_constraints.as_ref());
        // `StiffMatrix % AddMatrix` (the circuit rows), alone.
        let add_rows = slot.add_matrix.as_ref().filter(|a| a.matrix.nrows > 0);
        let add_nrows = add_rows.map_or(0, |a| a.matrix.nrows);
        if add_rows.is_some() {
            if local.is_some() {
                return Err(SolverError::Unsupported("an AddMatrix (circuit rows) with linear constraints".into()));
            }
            // In a partitioned run the circuit rows need their owners
            // (`SetCircuitsParallelInfo`) and the parallel numbering of
            // the collection matrix (`SetupExtraDOFs`).
            let owners = add_rows.map_or(0, |a| a.row_owner.len());
            if comm.size() > 1 && (sim.backends.collection.is_none() || add_nrows < n || owners != add_nrows - n) {
                return Err(SolverError::Unsupported("an AddMatrix (circuit rows) in a partitioned run without its row owners".into()));
            }
        }
        let no_rows;
        let local = match (local, &sim.backends.collection) {
            (local, Some(_)) => {
                no_rows = crate::constraints::ConstraintMatrix {
                    matrix: elmer_core::CsrMatrix { nrows: 0, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None },
                    rhs: Vec::new(),
                    inv_perm: Vec::new(),
                    tvalues: None,
                };
                local.or((any_constraints == Some(true)).then_some(&no_rows))
            }
            (local, None) => local,
        };
        let mut eliminated = None;
        let restricted = match local {
            None => match add_rows {
                None => None,
                Some(add) => {
                    // SolveWithLinearRestriction with the AddMatrix only
                    // (SolveCore.F90:5904-5956).
                    crate::constraints::refuse_options(p)?;
                    if residual_mode {
                        return Err(SolverError::Unsupported("Linear System Residual Mode with an AddMatrix (circuit rows)".into()));
                    }
                    if var.values.len() != n {
                        return Err(SolverError::Unsupported("an AddMatrix on a variable longer than its system".into()));
                    }
                    if add.matrix.nrows < n {
                        return Err(SolverError::Unsupported("an AddMatrix smaller than its system".into()));
                    }
                    let (a, b) = crate::circuits::collection(&sys.matrix, &sys.rhs, add, &slot.asm.constrained, p, log);
                    if let (Some(pc), true) = (&sim.backends.collection, comm.size() > 1) {
                        pc.register_global(&sys.matrix, &a, &add.row_owner)?;
                    }
                    let mut x = var.values.clone();
                    x.resize(a.nrows, 0.0);
                    if let Some((_, init)) = &mult {
                        x[n..n + init.len()].copy_from_slice(init);
                    }
                    Some((a, b, x))
                }
            },
            Some(c) => {
                crate::constraints::refuse_options(p)?;
                // The residual mode's x0 is the n long NonlinValues: its
                // ComputeChange over the collection solution is not defined.
                if residual_mode && !skip_constraints {
                    return Err(SolverError::Unsupported(
                        "Linear System Residual Mode with linear constraints without Nonlinear System Convergence Without Constraints".into(),
                    ));
                }
                if var.values.len() != n {
                    return Err(SolverError::Unsupported(
                        "linear constraints on a variable longer than its system".into(),
                    ));
                }
                let eliminate_constraints = p.logical("eliminate linear constraints") == Some(true);
                // ComputeChange over the multipliers too: their parallel
                // norm is not ported. Eliminated constraints add no rows.
                if !skip_constraints && !eliminate_constraints && sim.backends.collection.is_some() {
                    return Err(SolverError::Unsupported(
                        "linear constraints in a partitioned run without Nonlinear System Consistent Norm".into(),
                    ));
                }
                let (a, b) = if eliminate_constraints {
                    if mult.is_some() && res.is_some() {
                        return Err(SolverError::Unsupported(
                            "Export Lagrange Multiplier with Eliminate Linear Constraints in residual mode".into(),
                        ));
                    }
                    let (a, b, e) = crate::constraints::eliminate(&sys.matrix, res.as_deref().unwrap_or(&sys.rhs), c, p, log)?;
                    eliminated = mult.is_some().then_some(e);
                    (a, b)
                } else {
                    // The collection matrix of a dual projector's `TValues`
                    // (SolveCore.F90:5829-5853) is not ported.
                    if c.tvalues.is_some() {
                        return Err(SolverError::Unsupported("biorthogonal projectors without Eliminate Linear Constraints".into()));
                    }
                    // SolveCore.F90:5773-5776: `iperm`, the last mesh index
                    // of each Perm slot (0 for none); only a slot whose iperm
                    // is a node (or 0) makes its Dirichlet row `lambda = 0`.
                    let nodal: Option<Vec<bool>> = var.perm.as_deref().map(|perm| {
                        let mut iperm = vec![0usize; n / var.dofs.max(1) + 1];
                        for (i, &q) in perm.iter().enumerate() {
                            if q != NO_DOF && (q as usize) < iperm.len() {
                                iperm[q as usize] = i + 1;
                            }
                        }
                        iperm.iter().map(|&i| i <= mesh.n_nodes()).collect()
                    });
                    crate::constraints::collection(
                        &sys.matrix,
                        res.as_deref().unwrap_or(&sys.rhs),
                        c,
                        &slot.asm.constrained,
                        nodal.as_deref(),
                        var.dofs.max(1),
                        p,
                        log,
                    )
                };
                // In parallel each partition eliminates its own constraint
                // rows (EliminateLinearRestriction communicates nothing) and
                // the collection matrix keeps the system's rows only
                // (`ExtraDOFs = 0`).
                if let Some(pc) = &sim.backends.collection {
                    pc.register(&sys.matrix, &a, if eliminate_constraints { &[] } else { &c.inv_perm })?;
                }
                let mut x = var.values.clone();
                x.resize(a.nrows, 0.0);
                if let Some((_, init)) = mult.as_ref().filter(|_| !eliminate_constraints) {
                    x[n..n + init.len()].copy_from_slice(init);
                }
                Some((a, b, x))
            }
        };
        let (mut ca, mut cb, mut cx) = match restricted {
            Some((a, b, x)) => (Some(a), Some(b), Some(x)),
            None => (None, None, None),
        };
        let b: &mut [f64] = match (&mut cb, &mut res) {
            (Some(bc), _) => bc,
            (None, Some(r)) => r,
            (None, None) => &mut sys.rhs[..n],
        };

        // SolveCore.F90:1318-1340: with a lumped mass matrix (`Matrix %
        // Lumped`, MainUtils.F90:2686) a first-order `Runge-Kutta` or
        // `Explicit Euler` step is diagonal: x(i) = b(i) / A(i,i) where the
        // diagonal is nonzero, and the variable's norm is that of x.
        // SolveLinearSystem returns there, before the loads, ComputeChange
        // and the rest of the solve.
        if p.logical("lumped mass matrix") == Some(true) && slot.time_order == 1 {
            let method = p
                .string("timestepping method")
                .or_else(|| sim.model.simulation.string("timestepping method"))
                .map(normalize_key);
            if matches!(method.as_deref(), Some("runge-kutta") | Some("explicit euler")) {
                if ca.is_some() || residual_mode || need_prev || eliminate || anderson.is_some() || (slot.nt.is_some() && p.logical("back rotate n-t solution").unwrap_or(true)) {
                    return Err(SolverError::Unsupported(
                        "the lumped explicit solve with constraints, residual mode, relaxation, EliminateDirichlet, acceleration or n-t rotation".into(),
                    ));
                }
                if comm.size() > 1 {
                    return Err(SolverError::Unsupported("the lumped explicit solve in parallel (ParallelSumVector)".into()));
                }
                let a = &sys.matrix;
                for (i, xi) in var.values[..n].iter_mut().enumerate() {
                    let k = match &a.diag {
                        Some(d) => Some(d[i]),
                        None => (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i),
                    };
                    let d = k.map(|k| a.values[k]).ok_or_else(|| SolverError::fatal("SolveLinearSystem", "matrix row without a diagonal"))?;
                    if d.abs() != 0.0 {
                        *xi = b[i] / d;
                    }
                }
                var.values_changed = true;
                // `Norm = ComputeNorm(Solver, n, x)`, which is `x % Norm`
                // (DefaultSolve passes it to SolveSystem).
                let spec = crate::norm::NormSpec::from_params(p, var.dofs);
                let (vals, m) = crate::norm::select_norm_entries(&spec, &var.values[..n], n, var.perm.as_deref(), mesh.n_nodes(), log);
                var.conv.norm = crate::norm::compute_norm(&spec, &vals, m, comm);
                if let Some(b) = block_plan {
                    sim.finish_block_solve(b);
                }
                sim.slots[slot_ix].anderson = anderson;
                sim.update_2nd_order(slot_ix, n)?;
                sim.publish_live();
                sim.run_slave_solvers(slot_ix, "Nonlinear Post Solvers", mesh, log, comm)?;
                return Ok(sim.vars.by_id(id).conv.norm);
            }
        }

        // SolveCore.F90:1502-1527: b = 0 has only the trivial solution. In
        // residual mode that zeroes the solution too, as in Elmer: the
        // early return skips ComputeChange, which would add x0 back.
        let mut bb = [b.iter().fold(0.0, |s, b| s + b * b)];
        comm.sum_f64(&mut bb);
        let bnorm = bb[0].sqrt();
        if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
            log.info("SolveLinearSystem", "Solution trivially zero!", 5);
            var.values.iter_mut().for_each(|x| *x = 0.0);
            var.values_changed = true;
            if let Some(it) = nonlin_iter {
                var.conv.nonlin_iter = it.round() as i32;
                sim.vars.set_scalar("nonlin iter", it + 1.0);
            }
            let var = sim.vars.by_id_mut(id);
            var.conv.norm = 0.0;
            var.conv.nonlin_converged = 1;
            sim.slots[slot_ix].anderson = anderson;
            sim.update_2nd_order(slot_ix, n)?;
            sim.publish_live();
            if let Some(k) = kept_ilu {
                sim.slots[slot_ix].kept_ilu = k;
            }
            sim.run_slave_solvers(slot_ix, "Nonlinear Post Solvers", mesh, log, comm)?;
            return Ok(0.0);
        }

        // SolveCore.F90:1254-1261: the interleaved real system of a complex
        // one is solved in complex arithmetic, and `A % COMPLEX` is set from
        // `Linear System Complex` (SolverSlot::note_solve_linear_system).
        // EnforceDirichletConditions scaled the Dirichlet rows before that:
        // by the real diagonal while the flag was still false (the first
        // solve), by the complex diagonal's modulus once set
        // (MatrixScaling.F90:118-215, SolverSlot::dirichlet_params).
        let nullify = p.logical("linear system nullify guess") == Some(true)
            || (p.logical("linear system nullify first guess") == Some(true) && nonlin_iter.is_some_and(|i| i.round() <= 1.0));
        let nt_sys = slot.nt.clone().filter(|_| p.logical("back rotate n-t solution").unwrap_or(true));
        if slot.nt.is_some() && eliminate {
            return Err(SolverError::Unsupported("normal-tangential systems with EliminateDirichlet".into()));
        }
        if eliminate && ca.is_some() {
            return Err(SolverError::Unsupported("Before Linsolve = EliminateDirichlet with linear constraints".into()));
        }
        // A solve that only leaves its ILU (`refill`) has none of these limits.
        if keep_ilu && kept_ilu.is_some() && (eliminate || block_plan.is_some() || mg.is_some()) {
            return Err(SolverError::Unsupported(
                "a kept ILU (Linear System Refactorize = False) with EliminateDirichlet, a block or multigrid solve".into(),
            ));
        }
        // SolveCore.F90:5632-5662: without `Linear System Refactorize` the
        // collection matrix keeps its structure, and with it its ILU.
        if let (Some(_), Some(a)) = (&kept_ilu, &ca) {
            let params = &slot.params;
            if keep_ilu
                && (params.logical("linear system refactorize") != Some(false)
                    || params.logical("eliminate linear constraints") == Some(true)
                    || residual_mode
                    || add_nrows > 0)
            {
                return Err(SolverError::Unsupported(
                    "a kept ILU with linear constraints that are eliminated, in residual mode, of an AddMatrix or refactorized".into(),
                ));
            }
            let size = (a.nrows, a.values.len());
            if slot.kept_ilu_size.replace(size).is_some_and(|s| s != size) && keep_ilu {
                return Err(SolverError::Unsupported("a kept ILU with linear constraints whose matrix changes its structure".into()));
            }
        }
        if anderson.is_some() && (ca.is_some() || eliminate) {
            return Err(SolverError::Unsupported("Nonlinear System Acceleration with linear constraints or EliminateDirichlet".into()));
        }
        if let (Some(a), Some(x)) = (&mut ca, &mut cx) {
            // A constraint block changes the split; no aliasing.
            if let Some(b) = block_plan.as_mut() {
                b.demote();
            }
            log.info("SolveWithLinearRestriction", "Now solving the linear system with constraints!", 10);
            let env = BlockEnv {
                dofs: var.dofs,
                // CollectionMatrix comes from AllocateMatrix: ndeg -1.
                ndeg: 0,
                simulation: &sim.model.simulation,
                schur: schur.as_ref(),
                multigrid: mg.as_deref(),
                p_degrees: None,
                alias: None,
                precond: kept_ilu.as_ref(),
                prec_values: None,
                limits: None,
                vanka: None,
            };
            // The collection matrix's `ExtraDOFs` for the `Edge Basis` ILU
            // and the Circuit preconditioner.
            let pe;
            let circuit = p.string("linear system preconditioning").is_some_and(|s| normalize_key(s) == "circuit");
            let p = if (p.logical("edge basis") == Some(true) || circuit) && a.nrows > n {
                let mut q = p.clone();
                q.insert(crate::linsys::EXTRA_DOFS_KEY, elmer_core::Value::Integer(vec![(a.nrows - n) as i32]));
                // `ParallelDOFs` (SolveCore.F90:6010): the rows the AddMatrix
                // adds, whose block the Circuit preconditioner solves.
                if add_nrows > 0 {
                    let pd = add_nrows.saturating_sub(n);
                    q.insert(crate::linsys::CIRCUIT_DOFS_KEY, elmer_core::Value::Integer(vec![pd as i32]));
                }
                pe = q;
                &pe
            } else {
                p
            };
            let pc;
            let p = if sim.backends.collection.is_some() {
                let mut q = p.clone();
                q.insert(crate::linsys::COLLECTION_KEY, elmer_core::Value::Logical(true));
                pc = q;
                &pc
            } else {
                p
            };
            sim.slots[slot_ix].lin_converged = solve_linear(&sim.backends.linear, &env, p, a, b, x, bnorm, nullify, log, comm)?;
            // ComputeChange over the collection solution, multipliers
            // included; then 'Picking solution from collection solution'.
            // Without NonlinValues the Fortran's x0 is the variable's own
            // (previous, n long) values.
            let nc = x.len();
            let own_x0 = var.nonlin_values.is_none();
            let prev = std::mem::replace(&mut var.values, std::mem::take(x));
            if own_x0 {
                var.nonlin_values = Some(prev);
            }
            var.values_changed = true;
            // CalculateLoads with the original matrix (BulkMatrix =
            // StiffMatrix) on the first n entries, still in n-t components;
            // then SolveCore.F90:1744-1748: SolveLinearSystem back-rotates
            // the collection solution (through the variable's perm, so only
            // its first n entries) and the loads.
            sim.calculate_loads(slot_ix, n, true, mesh, log)?;
            if let Some(nt) = nt_sys.as_ref() {
                back_rotate_with_loads(sim, slot_ix, id, nt, n, mesh.dim());
            }
            if !skip_constraints {
                sim.compute_change(slot_ix, false, Some(nc), true, mesh, log, comm)?;
            }
            sim.calculate_loads(slot_ix, n, false, mesh, log)?;
            log.info("SolveWithLinearRestriction", "Picking solution from collection solution", 10);
            let var = sim.vars.by_id_mut(id);
            let tail = var.values[n..].to_vec();
            var.values.truncate(n);
            if own_x0 {
                var.nonlin_values = None;
            }
            if let Some((mid, _)) = mult {
                log.info("SolveWithLinearRestriction", "Separating Lagrange multiplier from collection solution", 10);
                let relax = crate::expr::eval_creal(
                    &sim.slots[slot_ix].params,
                    "lagrange multiplier relaxation factor",
                    &crate::expr::SimFields { vars: &sim.vars, mesh, dg: sim.dg_indexes.as_ref() },
                    sim.backends.matc.as_deref(),
                    &sim.backends.udfs,
                )?;
                if let Some(e) = &eliminated {
                    let x = &sim.vars.by_id(id).values;
                    let new = sim.slots[slot_ix].system.as_ref().map(|s| e.multipliers(&s.matrix, &s.rhs, x));
                    let new = new.ok_or_else(|| SolverError::fatal("SolveWithLinearRestriction", "no assembled system"))?;
                    let mv = sim.vars.by_id_mut(mid);
                    mv.values.iter_mut().for_each(|v| *v = 0.0);
                    mv.values[..new.len()].copy_from_slice(&new);
                }
                let mv = sim.vars.by_id_mut(mid);
                for (old, new) in mv.values.iter_mut().zip(&tail) {
                    *old = match relax {
                        Some(r) => (1.0 - r) * *old + r * new,
                        None => *new,
                    };
                }
                mv.values_changed = true;
            }
            if skip_constraints {
                sim.compute_change(slot_ix, false, Some(n), true, mesh, log, comm)?;
            }
            log.info("SolveWithLinearRestriction", "All done", 10);
        } else if crate::slaveprec::wanted(p) {
            // `Linear System Preconditioning = auxiliary space solver`
            // (IterSolve's SlavePrec): each Krylov step runs the `Prec
            // Solvers`, which needs the whole simulation; the system and the
            // solution leave their slot and variable for the solve and come
            // back after it. Only this path does that.
            crate::slaveprec::refuse_with(eliminate, anderson.is_some(), slot.nt.is_some(), prec_values.is_some(), residual_mode)?;
            if block_plan.as_ref().and_then(|b| b.alias()).is_some() {
                return Err(SolverError::Unsupported("the auxiliary space preconditioner of a shared block matrix".into()));
            }
            let p = p.clone();
            let empty = elmer_core::CsrMatrix { nrows: 0, ncols: 0, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
            let mut matrix = std::mem::replace(&mut sys.matrix, empty);
            let rhs = std::mem::take(&mut sys.rhs);
            let mut x = std::mem::take(&mut var.values);
            let r = crate::slaveprec::solve(sim, slot_ix, &p, &mut matrix, &rhs[..n], &mut x[..n], nullify, mesh, log, comm);
            if let Some(s) = sim.slots[slot_ix].system.as_mut() {
                s.matrix = matrix;
                s.rhs = rhs;
            }
            let var = sim.vars.by_id_mut(id);
            var.values = x;
            var.values_changed = true;
            sim.slots[slot_ix].lin_converged = r?;
            sim.calculate_loads(slot_ix, n, true, mesh, log)?;
            sim.compute_change(slot_ix, false, Some(n), true, mesh, log, comm)?;
            sim.calculate_loads(slot_ix, n, false, mesh, log)?;
        } else {
            let x = &mut var.values[..n];
            let env = BlockEnv {
                dofs: var.dofs,
                ndeg: var.dofs,
                simulation: &sim.model.simulation,
                schur: schur.as_ref(),
                multigrid: mg.as_deref(),
                p_degrees: pmg_degrees.as_deref(),
                alias: if eliminate { None } else { block_plan.as_ref().and_then(|b| b.alias()) },
                precond: kept_ilu.as_ref(),
                prec_values: prec_values.as_deref(),
                limits: lim.as_ref().map(|(c, u)| (&c[..], *u)),
                vanka: vanka_blocks.as_deref(),
            };
            if eliminate {
                // SolveCore.F90:3188-3192: the procedure solves and computes
                // the change itself; SolveLinearSystem is skipped.
                sim.slots[slot_ix].lin_converged =
                    eliminate_dirichlet(&sim.backends.linear, &env, p, &sys.matrix, b, x, nullify, log, comm)?;
                var.values_changed = true;
                sim.compute_change(slot_ix, false, Some(n), false, mesh, log, comm)?;
            } else {
                // SolveCore.F90:1530-1535 and :1718-1720: NonlinearAcceleration
                // before the solve (which it may replace) and after it.
                let no_solve = match anderson.as_mut() {
                    Some(acc) => {
                        let iter = nonlin_iter.ok_or_else(|| SolverError::fatal("NonlinearAcceleration", "nonlin iter not found"))?;
                        acc.pre_solve(iter.round() as i64, x, b, crate::anderson::matvec(&sys.matrix, var.dofs))?
                    }
                    None => false,
                };
                if !no_solve {
                    sim.slots[slot_ix].lin_converged =
                        solve_linear(&sim.backends.linear, &env, p, &mut sys.matrix, b, x, bnorm, nullify, log, comm)?;
                }
                if let Some(acc) = anderson.as_mut() {
                    acc.post_solve(x);
                }
                var.values_changed = true;
                // `A % COMPLEX` as SolveLinearSystem left it (SolveCore.F90:
                // 1254-1261, also when NonlinearAcceleration skipped the solve).
                sim.slots[slot_ix].note_solve_linear_system();
                // SolveCore.F90:1727-1741: the loads (and boundary fluxes) of
                // the n-t system, then :1744-1748 the solution and the loads
                // back to Cartesian components (`Back Rotate N-T Solution`,
                // default true); the change; :1763-1771 the residual.
                sim.calculate_loads(slot_ix, n, true, mesh, log)?;
                if let Some(nt) = nt_sys.as_ref() {
                    back_rotate_with_loads(sim, slot_ix, id, nt, n, mesh.dim());
                }
                sim.compute_change(slot_ix, false, Some(n), true, mesh, log, comm)?;
                sim.calculate_loads(slot_ix, n, false, mesh, log)?;
            }
        }
        if let Some(b) = block_plan {
            sim.finish_block_solve(b);
        }
        if let Some(k) = kept_ilu {
            sim.slots[slot_ix].kept_ilu = k;
        }
        sim.slots[slot_ix].anderson = anderson;
        sim.update_2nd_order(slot_ix, n)?;
        sim.publish_live();
        sim.run_slave_solvers(slot_ix, "Nonlinear Post Solvers", mesh, log, comm)?;
        Ok(sim.vars.by_id(id).conv.norm)
    }

    /// The nonlinear `ComputeChange` alone, for a solver that updates its
    /// primary variable itself instead of through `default_solve`. Returns
    /// the variable norm.
    pub fn nonlinear_change(&mut self) -> Result<f64, SolverError> {
        let (mesh, log, comm) = (self.mesh, self.log, self.comm);
        self.sim.compute_change(self.slot, false, None, false, mesh, log, comm)?;
        Ok(self.sim.slots[self.slot]
            .variable
            .map_or(0.0, |id| self.sim.vars.by_id(id).conv.norm))
    }

    /// `DefaultConverged` (DefUtils.F90:4666): the last nonlinear
    /// `ComputeChange` converged. With `Parallel Timestepping` the ranks of
    /// the job agree on the least converged status (`ParallelReduction`
    /// min and max over `ParEnv`, a `Single Mesh` job's here). Collective
    /// then.
    pub fn default_converged(&mut self) -> bool {
        let Some(id) = self.sim.slots[self.slot].variable else { return false };
        if self.sim.model.simulation.logical("parallel timestepping") == Some(true) {
            let i = self.sim.vars.by_id(id).conv.nonlin_converged;
            self.log.info("DefaultConverged", &format!("Convergence status: {i}"), 12);
            if let Some(job) = self.comm.single_mesh_job() {
                let mut b = [f64::from(i), -f64::from(i)];
                job.max_f64(&mut b);
                let (imax, imin) = (b[0] as i32, -b[1] as i32);
                if imin != imax {
                    self.log.info("DefaultConverged", "Parallel timestepping converging at different rates!", 6);
                    self.sim.vars.by_id_mut(id).conv.nonlin_converged = imin;
                }
            }
        }
        self.sim.vars.by_id(id).conv.nonlin_converged > 0
    }

    /// `A % BulkValues` and `A % BulkRHS`: the last bulk snapshot of this
    /// solver's matrix, kept across assemblies.
    pub fn saved_bulk(&self) -> Option<&(Vec<f64>, Vec<f64>)> {
        self.sim.slots[self.slot].saved_bulk.as_ref()
    }

    /// `Solver % Matrix % Values = Solver % Matrix % BulkValues` (and the
    /// right-hand side from `BulkRHS` when `rhs`), after `DefaultInitialize`.
    /// `false` when no bulk system has been saved yet.
    pub fn restore_saved_bulk(&mut self, rhs: bool) -> bool {
        let slot = &mut self.sim.slots[self.slot];
        let (Some((values, brhs)), Some(sys)) = (slot.saved_bulk.as_ref(), slot.system.as_mut()) else {
            return false;
        };
        if values.len() != sys.matrix.values.len() || brhs.len() != sys.rhs.len() {
            return false;
        }
        sys.matrix.values.copy_from_slice(values);
        if rhs {
            sys.rhs.copy_from_slice(brhs);
        }
        true
    }

    /// The bulk assembly of this pass is the restored one: a solver that
    /// skips its bulk loop (`Constant Bulk System`) does not call
    /// `DefaultFinishBulkAssembly`, so the saved bulk system stays as it was.
    /// With `boundary` the boundary assembly is restored too (`Constant
    /// System`): its nodal loads are in the saved right-hand side already.
    pub fn reuse_bulk_assembly(&mut self, boundary: bool) {
        let slot = &mut self.sim.slots[self.slot];
        slot.asm.bulk = slot.saved_bulk.clone();
        slot.asm.bulk_done = true;
        if boundary {
            slot.asm.boundary_done = true;
        }
    }

    /// `ListAddLogical( Solver % Values, key, v )` and the like: sets a
    /// keyword of this solver's section while it runs.
    pub fn set_param(&mut self, key: &str, v: Value) {
        self.sim.slots[self.slot].params.insert(key, v);
    }

    /// `A % BulkValues` of this assembly pass (kept by
    /// [`default_finish_bulk_assembly`](Self::default_finish_bulk_assembly)
    /// for `Calculate Loads`) with the matrix whose structure it shares.
    /// `None` before the bulk system is kept.
    pub fn bulk_values_mut(&mut self) -> Option<(&elmer_core::CsrMatrix<f64>, &mut [f64])> {
        let slot = &mut self.sim.slots[self.slot];
        let sys = slot.system.as_ref()?;
        let (values, _) = slot.asm.bulk.as_mut()?;
        Some((&sys.matrix, values.as_mut_slice()))
    }

    /// The assembled system, if any.
    pub fn system(&self) -> Option<&LinearSystem> {
        self.sim.slots[self.slot].system.as_ref()
    }

    pub fn system_mut(&mut self) -> Option<&mut LinearSystem> {
        self.sim.slots[self.slot].system.as_mut()
    }

    /// `CalculateLoads(Solver, Solver % Matrix, x, ..., UseBulkValues =
    /// .FALSE.)`'s `A x - b` of the assembled system: in a partitioned run
    /// of a nodal solver every copy of a shared dof gets its owner's load
    /// (SolveCore.F90:419-490). The serial product is CalculateLoads'
    /// MatrixVectorMultiply (SolveCore.F90:364-428), CRS_MatrixVectorMultiply
    /// for the system's `A % ndeg`. `None` without a system. Collective in
    /// parallel.
    pub fn system_loads(&self, x: &[f64]) -> Result<Option<Vec<f64>>, SolverError> {
        let Some(sys) = self.system() else { return Ok(None) };
        let n = sys.matrix.nrows;
        let x = x.get(..n).ok_or_else(|| SolverError::fatal("CalculateLoads", "a solution shorter than its system"))?;
        let ndeg = self.sim.slots[self.slot].variable.map_or(1, |id| self.sim.vars.by_id(id).dofs);
        if let Some(y) = self.sim.parallel_nodal_loads(self.slot, &sys.matrix.values, ndeg, x, &sys.rhs[..n])? {
            return Ok(Some(y));
        }
        let mut r = vec![0.0; n];
        crate::crs_matrix_vector_multiply(&sys.matrix, ndeg, x, &mut r);
        for (ri, bi) in r.iter_mut().zip(&sys.rhs) {
            *ri -= bi;
        }
        Ok(Some(r))
    }

    /// Tells the assembly backend that the solver extended its system's
    /// pattern ([`AssemblyBackend::pattern_changed`](crate::AssemblyBackend::pattern_changed)).
    pub fn system_pattern_changed(&self) {
        let slot = &self.sim.slots[self.slot];
        let (Some(b), Some(perm), Some(id), Some(sys)) =
            (self.sim.backends.assembly.as_ref(), slot.perm.as_ref(), slot.variable, slot.system.as_ref())
        else {
            return;
        };
        let v = self.sim.vars.by_id(id);
        let perm = Perm { perm: perm.to_vec(), n_slots: v.values.len() / v.dofs.max(1) };
        b.pattern_changed(&perm, v.dofs, &sys.matrix);
    }

    /// `BackRotateNTSystem(Values, Perm, DOFs)`: the solver variable's
    /// normal-tangential components back to Cartesian ones, for a solver
    /// that solves its rotated system itself (no-op without n-t
    /// boundaries).
    pub fn back_rotate_nt(&mut self) {
        let slot = &self.sim.slots[self.slot];
        let (Some(nt), Some(id)) = (slot.nt.clone(), slot.variable) else { return };
        let conforming = conforming_of(self.sim, self.slot);
        let dim = self.mesh.dim();
        let v = self.sim.vars.by_id_mut(id);
        if let Some(perm) = v.perm.clone() {
            let dofs = v.dofs;
            nt.back_rotate(&mut v.values, &perm, dofs, dim, conforming.as_deref());
        }
    }

    /// `RowEquilibration(Solver, A, f, Parallel)` (MatrixScaling.F90) on
    /// the assembled system, serial: each row and its right-hand side
    /// scaled to unit absolute row sum. Returns `A % DiagScaling`, the
    /// factors `1 / rowsum` (1 for a row sum not above `TINY`).
    pub fn row_equilibrate(&mut self) -> Result<Vec<f64>, SolverError> {
        let sys = self
            .sim
            .slots[self.slot]
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal("RowEquilibration", "no assembled system"))?;
        let a = &mut sys.matrix;
        let mut diag = vec![0.0; a.nrows];
        for (i, d) in diag.iter_mut().enumerate() {
            let mut tmp = 0.0;
            for v in &a.values[a.row_ptr[i]..a.row_ptr[i + 1]] {
                tmp += v.abs();
            }
            *d = tmp;
        }
        let norm = diag.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        self.log.info("RowEquilibration", &format!(" Unscaled matrix norm: {norm:>25.17E}"), 5);
        for d in diag.iter_mut() {
            *d = if *d > f64::MIN_POSITIVE { 1.0 / *d } else { 1.0 };
        }
        for (i, &d) in diag.iter().enumerate() {
            let (lo, hi) = (a.row_ptr[i], a.row_ptr[i + 1]);
            for v in &mut a.values[lo..hi] {
                *v *= d;
            }
        }
        for (f, &d) in sys.rhs.iter_mut().zip(&diag) {
            *f *= d;
        }
        Ok(diag)
    }
}

/// What `Linear System Solver = Block` needs beyond the section
/// (`BlockSolveExt`): the variable's components, the Simulation section and
/// the matrix of the `Block Matrix Schur Variable` solver.
#[derive(Clone, Copy)]
pub(crate) struct BlockEnv<'a> {
    pub dofs: usize,
    /// The matrix's `A % ndeg` for the Krylov product ([`crate::matvec`]):
    /// the variable's dofs for the solver matrix (`CRS_CreateMatrix`), 0
    /// for one built without it.
    pub ndeg: usize,
    pub simulation: &'a ParamMap,
    pub schur: Option<&'a elmer_core::CsrMatrix<f64>>,
    /// The interpolation operators of geometric multigrid, level 2 up.
    pub multigrid: Option<&'a [elmer_core::CsrMatrix<f64>]>,
    /// The basis degree of each matrix row, for the p-multigrid
    /// preconditioner ([`crate::pmg`]).
    pub p_degrees: Option<&'a [u32]>,
    /// For a block solve through another solver's block matrix: that
    /// solver's variable values, the start and the destination of the
    /// solution ([`crate::block_alias`]).
    pub alias: Option<&'a std::cell::RefCell<Vec<f64>>>,
    /// A matrix whose preconditioner is kept over its solves
    /// (`Linear System Precondition Recompute`): built by the first solve
    /// through it, reused by the later ones.
    pub precond: Option<&'a PrecondCache>,
    /// `A % PrecValues` on the matrix's pattern: the preconditioner of a
    /// complex system is built from it ([`crate::loads::AssemblyState::prec`]).
    pub prec_values: Option<&'a [f64]>,
    /// The bound MPRGP takes (`Linear System Limiter`): the variable's
    /// lower limits, else its upper ones (`true`).
    pub limits: Option<(&'a [f64], bool)>,
    /// The element blocks of `Linear System Preconditioning = Vanka`.
    pub vanka: Option<&'a [Vec<u32>]>,
}

/// The kept preconditioner of [`BlockEnv::precond`].
pub type PrecondCache = std::cell::RefCell<Option<Box<dyn elmer_core::Preconditioner<f64> + Send>>>;

/// The matrix of the solver whose variable `Block Matrix Schur Variable`
/// names (`BlockPrecMatrix`, BlockSolve.F90:2523), if any: a child solver
/// of solver `slot` ([`SolverCtx::child_initialize`]) or another solver.
pub(crate) fn schur_matrix(sim: &Simulation, slot: usize, p: &ParamMap) -> Option<elmer_core::CsrMatrix<f64>> {
    let name = p.string("block matrix schur variable")?;
    if let Some(c) = sim.slots[slot].children.iter().find(|c| c.name.eq_ignore_ascii_case(name)) {
        return Some(c.system.matrix.clone());
    }
    let id = sim.vars.id(name)?;
    let slot = sim.slots.iter().find(|s| s.variable == Some(id))?;
    slot.system.as_ref().map(|s| s.matrix.clone())
}

/// `BlockError` as the framework's error, one to one.
pub(crate) fn block_error(e: elmer_block::BlockError) -> SolverError {
    match e {
        elmer_block::BlockError::Fatal { caller, msg } => SolverError::Fatal { caller, msg },
        elmer_block::BlockError::Numerical { caller, msg } => SolverError::Numerical { caller, msg },
        elmer_block::BlockError::Unsupported(m) => SolverError::Unsupported(m),
        elmer_block::BlockError::Linalg(e) => SolverError::Linalg(e),
    }
}

/// `SolveLinearSystem`'s scaling, solve and back-scaling of `A x = b`
/// (SolveCore.F90:1254-1700): `Linear System Scaling` (with the complex
/// form for `Linear System Complex`), the nullify-guess flag, the solver
/// the section selects (`block` through `elmer-block`, after the scaling
/// as in Elmer). `bnorm` is `|b|`, which turns the rhs scaling on.
/// `Before Linsolve` / `After Linsolve` (MainUtils.F90:2183-2188): only
/// the `EliminateDirichlet` module's procedure is ported; any other is
/// refused rather than skipped.
pub(crate) fn before_linsolve(p: &ParamMap) -> Result<bool, SolverError> {
    if p.get("after linsolve").is_some() {
        return Err(SolverError::Unsupported("After Linsolve procedures".into()));
    }
    if p.get("before linsolve").is_none() {
        return Ok(false);
    }
    match procedure_value(p, "before linsolve") {
        Some((lib, entry)) if lib.eq_ignore_ascii_case("eliminatedirichlet") && entry.eq_ignore_ascii_case("eliminatedirichlet") => {
            for k in ["calculate loads", "calculate residual", "linear system complex", "linear system residual mode"] {
                if p.logical(k) == Some(true) {
                    return Err(SolverError::Unsupported(format!("Before Linsolve = EliminateDirichlet with {k}")));
                }
            }
            Ok(true)
        }
        other => Err(SolverError::Unsupported(format!("Before Linsolve = {other:?}"))),
    }
}

/// `EliminateDirichlet` (fem/src/modules/EliminateDirichlet.F90, real
/// systems): the rows whose off-diagonal entries are all below 1e-12 are
/// Dirichlet rows; the others form the reduced system (nonzero entries and
/// the diagonal, columns renumbered and sorted), its right-hand side moving
/// each Dirichlet column over as `a_it b_t / a_tt`. The reduced system is
/// solved as `SolveLinearSystem` would (scaling included); a Dirichlet
/// unknown is `b_t / a_tt`. Returns whether the linear solve converged.
#[allow(clippy::too_many_arguments)]
pub(crate) fn eliminate_dirichlet(
    linear: &crate::LinearSolverRegistry,
    block: &BlockEnv<'_>,
    p: &ParamMap,
    a: &elmer_core::CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    nullify: bool,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    if comm.size() > 1 {
        return Err(SolverError::Unsupported("EliminateDirichlet in parallel".into()));
    }
    let n = a.nrows;
    let diag: Vec<usize> = (0..n)
        .map(|i| {
            (a.row_ptr[i]..a.row_ptr[i + 1])
                .find(|&k| a.col_idx[k] as usize == i)
                .ok_or_else(|| SolverError::fatal("EliminateDirichlet", format!("no diagonal entry in row {}", i + 1)))
        })
        .collect::<Result<_, _>>()?;
    let mut new = vec![usize::MAX; n];
    let mut m = 0;
    for i in 0..n {
        let dirichlet = (a.row_ptr[i]..a.row_ptr[i + 1]).all(|k| k == diag[i] || a.values[k].abs() < 1.0e-12);
        if !dirichlet {
            new[i] = m;
            m += 1;
        }
    }
    let mut bm = elmer_core::CsrMatrix { nrows: m, ncols: m, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut f = vec![0.0; m];
    let mut u = vec![0.0; m];
    for i in 0..n {
        let j = new[i];
        if j == usize::MAX {
            continue;
        }
        f[j] = b[i];
        u[j] = x[i];
        let mut row: Vec<(u32, f64)> = Vec::new();
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let t = a.col_idx[k] as usize;
            if new[t] == usize::MAX {
                f[j] -= a.values[k] * b[t] / a.values[diag[t]];
            } else if a.values[k] != 0.0 || k == diag[i] {
                row.push((new[t] as u32, a.values[k]));
            }
        }
        // CRS_SortMatrix
        row.sort_by_key(|&(c, _)| c);
        for (c, v) in row {
            bm.col_idx.push(c);
            bm.values.push(v);
        }
        bm.row_ptr.push(bm.values.len());
    }
    log.info(
        "Dirichlet",
        &format!(
            " Eliminated {} unknowns out of {}",
            crate::fortran_fmt::i2s((n - m) as i64),
            crate::fortran_fmt::i2s(n as i64)
        ),
        5,
    );
    let fnorm = f.iter().map(|v| v * v).sum::<f64>().sqrt();
    let converged = if fnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
        u.iter_mut().for_each(|v| *v = 0.0);
        true
    } else {
        // Bmatrix comes from AllocateMatrix: ndeg -1.
        let block = BlockEnv { ndeg: 0, alias: None, ..*block };
        solve_linear(linear, &block, p, &mut bm, &mut f, &mut u, fnorm, nullify, log, comm)?
    };
    for i in 0..n {
        x[i] = if new[i] == usize::MAX { b[i] / a.values[diag[i]] } else { u[new[i]] };
    }
    Ok(converged)
}

/// `DefaultSolve` of a one-dof matrix a solver keeps besides its own
/// (`NodalProjectorSolve`'s `PSolver`, Stress.F90): from `x = 0`,
/// SolveSystem's zero right-hand side test, the scaling and the linear solve
/// of the section `p`. Returns whether the linear solver converged.
#[allow(clippy::too_many_arguments)]
pub fn solve_other_matrix(
    linear: &crate::LinearSolverRegistry,
    simulation: &ParamMap,
    p: &ParamMap,
    matrix: &mut elmer_core::CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
    precond: Option<&PrecondCache>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    x.iter_mut().for_each(|v| *v = 0.0);
    solve_given_matrix(linear, simulation, p, matrix, b, x, precond, log, comm)
}

/// [`solve_other_matrix`] from the `x` given, as `SolveLinearSystem( A, b,
/// x, ... )` starts an iterative solver from `x`: for a solver that
/// assembles and solves a one-dof system itself. A zero right-hand side
/// leaves `x = 0` (SolveCore.F90:1186).
#[allow(clippy::too_many_arguments)]
pub fn solve_given_matrix(
    linear: &crate::LinearSolverRegistry,
    simulation: &ParamMap,
    p: &ParamMap,
    matrix: &mut elmer_core::CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
    precond: Option<&PrecondCache>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    let mut bb = [b.iter().fold(0.0, |s, b| s + b * b)];
    comm.sum_f64(&mut bb);
    let bnorm = bb[0].sqrt();
    if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
        log.info("SolveLinearSystem", "Solution trivially zero!", 5);
        x.iter_mut().for_each(|v| *v = 0.0);
        return Ok(true);
    }
    let env = BlockEnv { dofs: 1, ndeg: 1, simulation, schur: None, multigrid: None, p_degrees: None, alias: None, precond, prec_values: None, limits: None, vanka: None };
    solve_linear(linear, &env, p, matrix, b, x, bnorm, false, log, comm)
}

/// `Linear System Solver = feti` with `Total Feti` (DefUtils.F90:6252).
pub fn total_feti(p: &ParamMap) -> bool {
    p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "feti") && p.logical("total feti") == Some(true)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_linear(
    linear: &crate::LinearSolverRegistry,
    block: &BlockEnv<'_>,
    p: &ParamMap,
    matrix: &mut elmer_core::CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
    bnorm: f64,
    nullify: bool,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    let complex = p.logical("linear system complex") == Some(true)
        && p.logical("linear system skip complex") != Some(true);
    // The complex solves below are rank-local: in parallel each partition
    // would solve its own piece alone. A partitioned run supplies its own
    // complex solve (`ParallelIter`); without one the system is refused.
    if complex && comm.size() > 1 {
        let Some(solve) = linear.complex_parallel() else {
            return Err(SolverError::Unsupported("a complex linear system in parallel".into()));
        };
        return solve(p, matrix, block.prec_values, block.ndeg, block.p_degrees, b, x, nullify, log);
    }
    if complex {
        log.info("SolveLinearSystem", "Assuming complex valued linear system", 6);
        if p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "block") {
            return Err(SolverError::Unsupported("Linear System Solver = Block with Linear System Complex".into()));
        }
    }
    let scale = p.logical("linear system skip scaling") != Some(true)
        && p.logical("linear system scaling").unwrap_or(true);
    let scale_opts = || -> Result<elmer_sparse::ScaleOptions, SolverError> {
        let method = if p.logical("linear system row equilibration") == Some(true) {
            elmer_sparse::ScalingMethod::RowEquilibration
        } else {
            elmer_sparse::ScalingMethod::from_keyword(p.string("linear system scaling method").unwrap_or("diagonal"))?
        };
        Ok(elmer_sparse::ScaleOptions {
            method,
            apply: true,
            rhs_scaling: bnorm != 0.0,
        })
    };
    // DirectSolve.F90:`UMFPack_SolveSystem` factors the interleaved real
    // system whatever `A % COMPLEX` says; the complex flag only changes the
    // scaling (ScaleLinearSystem's pairwise diagonal). Without scaling an
    // UMFPACK solve of a complex system is the real one; this also keeps a
    // pair whose 2x2 block a single-component Dirichlet row broke.
    let real_umfpack = complex
        && !scale
        && p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "direct")
        && p
            .string("linear system direct method")
            .is_none_or(|m| matches!(elmer_core::normalize_key(m).as_str(), "umfpack" | "big umfpack"));
    if complex && !real_umfpack {
        let mut ac = crate::linsys::to_complex(matrix)?;
        let mut bc = crate::linsys::pair_up(b);
        let mut xc = crate::linsys::pair_up(x);
        let scaling = if scale {
            Some(elmer_sparse::scale_system(&mut ac, Some(&mut bc[..]), Some(&mut xc[..]), &scale_opts()?))
        } else {
            None
        };
        // `A % PrecValues`, scaled as the matrix is (ScaleLinearSystem), in
        // its complex form (CPrecValues): what CRS_ComplexIncompleteLU factors.
        let prec_c = match block.prec_values {
            Some(v) if v.len() == matrix.values.len() => {
                let pm = elmer_core::CsrMatrix { values: v.to_vec(), ..matrix.clone() };
                let mut pc = crate::linsys::to_complex(&pm)?;
                if let Some(rs) = scaling.as_ref() {
                    rs.scale_values(&ac, &mut pc.values);
                }
                Some(pc)
            }
            _ => None,
        };
        if nullify {
            xc.iter_mut().for_each(|v| *v = num_complex::Complex64::new(0.0, 0.0));
        }
        // IterSolver's complex product: CRS_BlockComplexMatrixVectorMultiply
        // on the block view (`Linear System Block CRS`, on by default), which
        // is CRS_ComplexMatrixVectorMultiply's default branch bit for bit
        // whatever `A % ndeg` is. Without the view that routine takes a dense
        // block branch for an even `ndeg` above 2, which is not ported.
        let block_crs = p.logical("linear system block crs") != Some(false);
        let elmer_product = block_crs || !(block.ndeg > 2 && block.ndeg.is_multiple_of(2));
        // `Linear System Preconditioning = multigrid` with `MG Method = p`:
        // MultigridPrec over the scaled interleaved system (`GlobalMatrix`).
        let pmg = crate::amg::wants_preconditioner(p)? == Some(crate::amg::MgPrec::PElement)
            && p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "iterative");
        let r = if pmg {
            if prec_c.is_some() {
                return Err(SolverError::Unsupported("p-multigrid with a preconditioning matrix".into()));
            }
            let degrees = block
                .p_degrees
                .ok_or_else(|| SolverError::Unsupported("p-multigrid of a constrained or block system".into()))?;
            let ar = crate::linsys::to_interleaved(&ac);
            let q = crate::pmg::lowest_params(p);
            let q_dm = crate::linsys::serial_direct_default(&q, comm);
            let q = q_dm.as_ref().unwrap_or(&q);
            let direct = match linear.select_for(q, &ar, log)? {
                LinearSolverChoice::Direct(d) => d,
                _ => return Err(SolverError::fatal("PMGSolve", "the lowest level is not a direct solver")),
            };
            let m = crate::pmg::complex_preconditioner(p, &ar, block.ndeg, degrees, direct)?;
            let op = crate::matvec::ElmerComplexMatvec(&ac);
            crate::linsys::solve_complex_iterative_with(p, &op, &m, &bc, &mut xc, log, comm).map(|_| true)
        } else if crate::vanka::wanted(p) {
            // SolveCore.F90:1593: VankaCreate on the scaled matrix (its
            // `PrecValues` when present), then IterSolver with VankaPrec.
            if comm.size() > 1 {
                return Err(SolverError::Unsupported("the Vanka preconditioner in parallel".into()));
            }
            let blocks = block
                .vanka
                .ok_or_else(|| SolverError::Unsupported("the Vanka preconditioner without the solver's elements".into()))?;
            let tot = crate::vanka::real_values(matrix, prec_c.as_ref().unwrap_or(&ac));
            let precond = crate::vanka::VankaComplex { ilu: crate::vanka::create(p, &tot, blocks)?, ndeg: block.ndeg };
            if elmer_product {
                crate::linsys::solve_complex_iterative_with(p, &crate::matvec::ElmerComplexMatvec(&ac), &precond, &bc, &mut xc, log, comm)
            } else {
                crate::linsys::solve_complex_iterative_with(p, &ac, &precond, &bc, &mut xc, log, comm)
            }
            .map(|_| true)
        } else {
            crate::linsys::solve_complex_prec(p, &ac, prec_c.as_ref(), elmer_product, &bc, &mut xc, log, comm).map(|_| true)
        };
        if let Some(rs) = scaling {
            rs.unscale(&mut ac, Some(&mut bc[..]), Some(&mut xc[..]));
            // Elmer scales and back-scales `A % Values` and `b` themselves:
            // their rounding stays for the next use of the matrix.
            rs.round_trip_interleaved(matrix);
            for (k, z) in bc.iter().enumerate() {
                b[2 * k] = z.re;
                b[2 * k + 1] = z.im;
            }
        }
        for (k, z) in xc.iter().enumerate() {
            x[2 * k] = z.re;
            x[2 * k + 1] = z.im;
        }
        r
    } else {
        // SolveCore.F90:1263-1268, 1540 and MatrixScaling.F90 method choice.
        let scaling = if scale {
            Some(elmer_sparse::scale_system(matrix, Some(&mut *b), Some(&mut *x), &scale_opts()?))
        } else {
            None
        };
        if nullify {
            x.iter_mut().for_each(|v| *v = 0.0);
        }
        let is_block = p
            .string("linear system solver")
            .is_some_and(|s| elmer_core::normalize_key(s) == "block");
        let is_multigrid = p
            .string("linear system solver")
            .is_some_and(|s| elmer_core::normalize_key(s) == "multigrid");
        let solved = if is_multigrid {
            let interps = block
                .multigrid
                .ok_or_else(|| SolverError::Unsupported("Linear System Solver = Multigrid without its mesh hierarchy".into()))?;
            crate::multigrid::solve(p, matrix, b, x, interps, log).map(|_| true)
        } else if is_block {
            let opts = elmer_block::BlockOptions {
                additive_namespaces: block.simulation.logical("additive namespaces") == Some(true),
                outer_scaling: scaling.as_ref().map(|rs| elmer_block::OuterScaling {
                    diag: rs.diag(),
                    rhs_scaling: rs.rhs_scaling(),
                }),
                global_abort: block.simulation.logical("global abort not converged").unwrap_or(true),
                schur: block.schur,
                ..Default::default()
            };
            // Through another solver's block matrix (crate::block_alias):
            // BlockKrylovIter starts from that solver's variable and leaves
            // its solution there (BlockSolve.F90:4527, :4640-4643); this
            // solver's (scaled) values stay as they were.
            let own = block.alias.map(|al| {
                let own = x.to_vec();
                x.copy_from_slice(&al.borrow()[..x.len()]);
                own
            });
            let inner = crate::cmg::elmer_inner(log, comm, opts.global_abort);
            let r = elmer_block::block_solve_with(p, block.dofs, matrix, b, x, &opts, Box::new(inner), log, comm)
                .map(|_| true)
                .map_err(block_error);
            if let (Some(al), Some(own)) = (block.alias, own) {
                al.borrow_mut()[..x.len()].copy_from_slice(x);
                x.copy_from_slice(&own);
            }
            r
        } else {
            if p.string("linear system solver").is_none_or(|s| elmer_core::normalize_key(s) == "iterative")
                && p.string("linear system iterative method").is_some_and(|m| elmer_core::normalize_key(m) == "mprgp")
            {
                return mprgp(block, p, matrix, b, x, scaling, log, comm);
            }
            // `Linear System Preconditioning = multigrid` with `MG Method =
            // algebraic`: the Krylov method with the AMG cycle as its
            // preconditioner (`MultigridPrec`), built here as the registry's
            // factories do not know the dofs.
            let mg_prec = crate::amg::wants_preconditioner(p)?;
            let amg_prec = mg_prec == Some(crate::amg::MgPrec::Algebraic);
            let pmg_prec = mg_prec == Some(crate::amg::MgPrec::PElement);
            if amg_prec && comm.size() > 1 {
                return Err(SolverError::fatal("AMGSolve", "This algebraic multigrid is not parallel"));
            }
            if pmg_prec && comm.size() > 1 {
                return Err(SolverError::Unsupported("parallel p-multigrid".into()));
            }
            // `Linear System Preconditioning = BILU<n>`: ILU(n) of the
            // block diagonal, which needs the dofs too.
            let bilu = crate::linsys::bilu_level(p);
            let bilu_prec = bilu.is_some() && block.dofs > 1;
            if bilu.is_some() && block.dofs == 1 {
                log.warn("IterSolver", "BILU for one dofs is equal to ILU!");
            }
            let p_sel;
            let p = if let (Some(k), false) = (bilu, bilu_prec) {
                let mut q = p.clone();
                q.insert("Linear System Preconditioning", elmer_core::Value::Str(format!("ilu{k}")));
                p_sel = q;
                &p_sel
            } else if amg_prec || pmg_prec || bilu_prec {
                let mut q = p.clone();
                q.insert("Linear System Preconditioning", elmer_core::Value::Str("none".into()));
                p_sel = q;
                &p_sel
            } else {
                p
            };
            // CheckLinearSolverOptions (MainUtils.F90:164): a serial direct
            // solve without `Linear System Direct Method` is UMFPACK in
            // Elmer (HAVE_UMFPACK), not `banded`.
            let p_dm = crate::linsys::serial_direct_default(p, comm);
            let p = p_dm.as_ref().unwrap_or(p);
            match linear.select_for(p, matrix, log) {
            Err(e) => Err(e),
            Ok(LinearSolverChoice::Direct(mut d)) => d
                .factor(matrix)
                .and_then(|_| {
                    let mut y = b.to_vec();
                    d.solve_in_place(&mut y).map(|_| x.copy_from_slice(&y))
                })
                .map(|_| true)
                .map_err(SolverError::from),
            // The normwise backward errors reduce their maxima over the
            // partitions (ParallelReduction in BackwardError.F90); the stop
            // functions here see only the local system.
            Ok(LinearSolverChoice::Iterative { .. })
                if comm.size() > 1
                    && p.logical("linear system componentwise backward error") != Some(true)
                    && p.logical("linear system normwise backward error") == Some(true) =>
            {
                Err(SolverError::Unsupported("Linear System Normwise Backward Error in parallel".into()))
            }
            Ok(LinearSolverChoice::Iterative { mut solver, precond }) => {
                let m: Result<Box<dyn elmer_core::Preconditioner<f64> + Send>, SolverError> = match precond {
                    _ if amg_prec => crate::amg::preconditioner(p, matrix, block.dofs),
                    _ if pmg_prec => {
                        // The lowest level's direct solver (`mglowest:`
                        // namespace, the section's direct method).
                        let q = crate::pmg::lowest_params(p);
                        let q_dm = crate::linsys::serial_direct_default(&q, comm);
                        let q = q_dm.as_ref().unwrap_or(&q);
                        let degrees = block
                            .p_degrees
                            .ok_or_else(|| SolverError::Unsupported("p-multigrid of a constrained or block system".into()))?;
                        match linear.select_for(q, matrix, log)? {
                            LinearSolverChoice::Direct(d) => crate::pmg::preconditioner(p, matrix, degrees, d),
                            _ => Err(SolverError::fatal("PMGSolve", "the lowest level is not a direct solver")),
                        }
                    }
                    _ if bilu_prec => crate::linsys::bilu(matrix, block.dofs, bilu.unwrap_or(0)),
                    // A kept preconditioner (`BlockEnv::precond`): the first
                    // solve's, for every later one of the matrix.
                    Some(_) if block.precond.is_some_and(|c| c.borrow().is_some()) => Ok(Box::new(elmer_core::IdentityPrecond)),
                    Some(f) => f(p, matrix),
                    None => Ok(Box::new(elmer_core::IdentityPrecond)),
                };
                let r = m.and_then(|m| {
                    // `Variable % LinConverged` (IterSolve.F90:1646, 1664).
                    let a = crate::matvec::ElmerMatvec::new(matrix, block.ndeg);
                    let kept = block.precond.filter(|_| precond.is_some() && !amg_prec && !pmg_prec && !bilu_prec);
                    if let Some(c) = kept {
                        if c.borrow().is_none() {
                            *c.borrow_mut() = Some(m);
                        }
                        let guard = c.borrow();
                        let m = guard.as_ref().expect("kept above");
                        return solver
                            .solve(&a, &**m, b, x, comm)
                            .map(|s| matches!(s.status, elmer_core::SolveStatus::Converged))
                            .map_err(SolverError::from);
                    }
                    solver
                        .solve(&a, &*m, b, x, comm)
                        .map(|s| matches!(s.status, elmer_core::SolveStatus::Converged))
                        .map_err(SolverError::from)
                });
                solver.after_solve(matrix, b);
                r
            }
            }
        };
        // BackScaleLinearSystem before anything else reads the system.
        if let Some(rs) = scaling {
            rs.unscale(matrix, Some(b), Some(x));
        }
        solved
    }
}

/// `itermethod_mprgp` (IterativeMethods.F90:1946) through IterSolve, on
/// the scaled system: the variable's bound scaled as its values are
/// (`cser / (DiagScaling * RhsScaling)`), no preconditioner; then
/// BackScaleLinearSystem.
#[allow(clippy::too_many_arguments)]
fn mprgp(
    block: &BlockEnv<'_>,
    p: &ParamMap,
    matrix: &mut elmer_core::CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
    scaling: Option<elmer_sparse::RowScaling>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    let r = (|| {
        if comm.size() > 1 {
            return Err(SolverError::Unsupported("MPRGP in parallel".into()));
        }
        if p.string("linear system preconditioning").is_some_and(|m| elmer_core::normalize_key(m) != "none") {
            return Err(SolverError::Unsupported("MPRGP with a preconditioner".into()));
        }
        let (c, upper) = block.limits.ok_or_else(|| SolverError::fatal("itermethod_mprgp", "No limits found"))?;
        let mut c = c.to_vec();
        if let Some(rs) = &scaling {
            if rs.method() != elmer_sparse::ScalingMethod::Diagonal {
                return Err(SolverError::Unsupported("MPRGP with a scaling other than the diagonal one".into()));
            }
            for (ci, d) in c.iter_mut().zip(rs.diag()) {
                *ci /= d * rs.rhs_scaling();
            }
        }
        let cfg = elmer_itermethods::IterMethodsConfig::from_params(p)?;
        let a = crate::matvec::ElmerMatvec::new(matrix, block.ndeg);
        let mut solver = elmer_itermethods::Mprgp::new(&cfg, c, upper);
        let stats = elmer_core::IterativeSolver::solve(&mut solver, &a, &elmer_core::IdentityPrecond, b, x, comm)?;
        log.info(
            "MPRGPSolver",
            &format!("MPRGP finished: iters={}", crate::fortran_fmt::i2s(stats.iterations as i64)),
            10,
        );
        Ok(matches!(stats.status, elmer_core::SolveStatus::Converged))
    })();
    if let Some(rs) = scaling {
        rs.unscale(matrix, Some(b), Some(x));
    }
    r
}

/// The nodes of a condition's `Target Nodes` (1-based in the input), or of
/// its `Target Coordinates`: for each row the closest node within `Target
/// Coordinates Eps` over as many coordinates as given
/// (`TargetCoordinatesToTargetNodes`, `FindClosestNode`). `None` without
/// either.
pub fn target_nodes_of(mesh: &dyn MeshView, bc: &ParamMap) -> Option<Vec<u32>> {
    let n = mesh.n_nodes();
    if let Some(Value::Integer(ids)) = bc.get("target nodes") {
        return Some(ids.iter().filter(|&&i| i >= 1 && i as usize <= n).map(|&i| i as u32 - 1).collect());
    }
    let Some(Value::Real { rows, cols, data }) = bc.get("target coordinates") else { return None };
    let eps = bc.real("target coordinates eps").map_or(f64::MAX, |e| e * e);
    let mut out = Vec::new();
    for r in 0..*rows {
        let c = &data[r * cols..(r + 1) * cols];
        let mut best: Option<(f64, u32)> = None;
        for node in 0..n as u32 {
            let x = mesh.coord(node);
            let d: f64 = c.iter().take(3).enumerate().map(|(k, ck)| (x[k] - ck).powi(2)).sum();
            if d > eps {
                continue;
            }
            if best.is_none_or(|(m, _)| d < m) {
                best = Some((d, node));
            }
        }
        out.extend(best.map(|(_, node)| node));
    }
    Some(out)
}

/// A field lookup at one point: its coordinates for every node (a
/// constant real procedure's `x, y, z`).
struct PointLookup<'a> {
    inner: &'a crate::expr::SimFields<'a>,
    point: [f64; 3],
}

impl elmer_expr::FieldLookup for PointLookup<'_> {
    fn value(&self, _var: &str, _node: u32) -> Option<f64> {
        None
    }
    fn coord(&self, _node: u32) -> [f64; 3] {
        self.point
    }
    fn time(&self) -> f64 {
        elmer_expr::FieldLookup::time(self.inner)
    }
}

/// SolveCore.F90:1744-1748: the solution's first `n` entries and the
/// `<var> Loads` back from n-t to Cartesian components.
fn back_rotate_with_loads(sim: &mut Simulation, slot: usize, id: crate::variable::VarId, nt: &crate::nt::NtSystem, n: usize, dim: usize) {
    let conforming = conforming_of(sim, slot);
    let var = sim.vars.by_id_mut(id);
    let (dofs, perm) = (var.dofs, var.perm.clone());
    let Some(perm) = perm.as_deref() else { return };
    nt.back_rotate(&mut var.values[..n], perm, dofs, dim, conforming.as_deref());
    let lname = format!("{} loads", var.name);
    if let Some(lv) = sim.vars.get_mut(&lname) {
        if let Some(lp) = lv.perm.clone() {
            nt.back_rotate(&mut lv.values, &lp, dofs, dim, conforming.as_deref());
        }
    }
}

/// A matrix times a partition's share; itself at share 1.
fn shared(v: &[f64], share: f64) -> std::borrow::Cow<'_, [f64]> {
    if share == 1.0 {
        v.into()
    } else {
        v.iter().map(|x| share * x).collect()
    }
}

/// A local system times a partition's share (`G = G/2; F = F/2`).
pub(crate) fn shared_system(local: &LocalSystem, share: f64) -> LocalSystem {
    let times = |v: &[f64]| shared(v, share).into_owned();
    LocalSystem {
        n: local.n,
        stiff: times(&local.stiff),
        mass: local.mass.as_deref().map(times),
        damp: local.damp.as_deref().map(times),
        force: times(&local.force),
    }
}

/// `Mesh % PeriodicPerm` when the solver of `slot` has `Apply Conforming
/// BCs` (BackRotateNTSystem's skip of the mapped nodes).
fn conforming_of(sim: &Simulation, slot: usize) -> Option<Arc<crate::conforming::ConformingMap>> {
    if sim.slots[slot].params.logical("apply conforming bcs") != Some(true) {
        return None;
    }
    sim.backends.conforming.clone()
}

#[cfg(test)]
mod eliminate_tests {
    use super::*;
    use elmer_core::{CsrMatrix, NullLogger, SerialComm, Value};

    /// Two ranks, reductions the identity: enough for a solve that must
    /// refuse before it communicates.
    struct TwoRanks;

    impl Communicator for TwoRanks {
        fn rank(&self) -> usize {
            0
        }
        fn size(&self) -> usize {
            2
        }
        fn sum_f64(&self, _buf: &mut [f64]) {}
        fn max_f64(&self, _buf: &mut [f64]) {}
        fn barrier(&self) {}
    }

    #[test]
    fn a_complex_system_in_parallel_is_refused() {
        let mut a = CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 2, 4], col_idx: vec![0, 1, 0, 1], values: vec![2.0, -1.0, 1.0, 2.0], diag: None };
        let mut p = ParamMap::new();
        p.insert("Linear System Solver", Value::Str("Iterative".into()));
        p.insert("Linear System Complex", Value::Logical(true));
        let linear = crate::linsys::elmer_registry();
        let sim = ParamMap::new();
        let env = BlockEnv { dofs: 2, ndeg: 1, simulation: &sim, schur: None, multigrid: None, p_degrees: None, alias: None, precond: None, prec_values: None, limits: None, vanka: None };
        let (mut b, mut x) = (vec![1.0, 0.0], vec![0.0; 2]);
        let r = solve_linear(&linear, &env, &p, &mut a, &mut b, &mut x, 1.0, false, &NullLogger, &TwoRanks);
        assert!(matches!(r, Err(SolverError::Unsupported(m)) if m.contains("complex linear system in parallel")));
    }

    /// 1D Laplacian on 6 nodes with the end rows Dirichlet (identity times
    /// 2, as Dirichlet scaling leaves them): the reduced solve gives the
    /// full system's solution, the ends `b / a_tt`.
    #[test]
    fn eliminated_solve_matches_the_full_system() {
        let n = 6;
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            if i == 0 || i == n - 1 {
                a.col_idx.push(i as u32);
                a.values.push(2.0);
            } else {
                for (c, v) in [(i - 1, -1.0), (i, 2.0), (i + 1, -1.0)] {
                    a.col_idx.push(c as u32);
                    a.values.push(v);
                }
            }
            a.row_ptr.push(a.values.len());
        }
        let b = vec![2.0 * 0.5, 0.1, 0.1, 0.1, 0.1, 2.0 * -0.25];
        let mut p = ParamMap::new();
        p.insert("Linear System Solver", Value::Str("Direct".into()));
        p.insert("Linear System Direct Method", Value::Str("umfpack".into()));
        let linear = crate::linsys::elmer_registry();
        let sim = ParamMap::new();
        let env = BlockEnv { dofs: 1, ndeg: 1, simulation: &sim, schur: None, multigrid: None, p_degrees: None, alias: None, precond: None , prec_values: None, limits: None, vanka: None };
        let mut x = vec![0.0; n];
        eliminate_dirichlet(&linear, &env, &p, &a, &b, &mut x, false, &NullLogger, &SerialComm).unwrap();
        assert_eq!((x[0], x[n - 1]), (0.5, -0.25));
        // The interior equations of the full system hold.
        for i in 1..n - 1 {
            let r = -x[i - 1] + 2.0 * x[i] - x[i + 1] - b[i];
            assert!(r.abs() < 1e-12, "row {i}: {r}");
        }
    }
}
