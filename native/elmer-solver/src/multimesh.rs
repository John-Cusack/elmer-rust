//! Solver-specific meshes (`Solver i :: Mesh = "<dir>"`): solvers that run
//! on meshes of their own, side by side with the run's first mesh, as
//! Elmer's `Model % Meshes` list.
//!
//! Each mesh has its own variable list (`Mesh % Variables`), so the
//! [`VariableStore`] of a slot's mesh is the one in [`Simulation::vars`]
//! while that slot runs, and the others are parked; the global variables
//! (`Time`, `Timestep`, ...) are shared, as AddTimeEtc points every mesh's
//! globals at the same storage, so they move with each switch.
//!
//! A field read on a mesh that does not have it (`globalT = Equals localT`
//! on the mesh of `globalT`) is `VariableGet( Mesh % Variables, Name,
//! ThisOnly = .FALSE. )`: a copy of the field on the reading mesh, with the
//! identity permutation and the values interpolated from the mesh the field
//! lives on (`InterpolateMeshToMesh`; nodes not found keep zero). The copy is
//! made when the case is set up (the Dirichlet initialisation reads it
//! first) and interpolated again before a solver of its mesh runs once the
//! field's own solver has changed it (`Var % Valid`). The copies the
//! reading mesh needs are those its solvers' Dirichlet conditions depend
//! on; a cross-mesh dependency elsewhere is not found, as before. A field
//! lives on the mesh of the solver whose `Variable` it is, or else whose
//! nodal scalar `Exported Variable` it is. Mesh2MeshSolver
//! ([`crate::mesh2mesh`]) maps into a copy and makes it valid.
//!
//! The same mesh projector and interpolation as the mesh change of
//! [`crate::remesh`] (`elmer-interp`).

use std::collections::HashMap;
use std::sync::Arc;

use elmer_core::{FieldKind, Logger, MeshView, ParamMap, Params, Value};
use elmer_interp::field::FieldData;
use elmer_interp::transfer::{build_projector, Extras, Projector};
use elmer_interp::{InterpOptions, Locator};

use crate::error::SolverError;
use crate::sim::{SaveCurrent, Simulation};
use crate::variable::{VarHandle, Variable, VariableStore};

/// The internal key, `<key> n` in a solver section, of a field the
/// solver's procedure reads with `VariableGet` from another mesh: its copy
/// is interpolated only when that solver is about to run. Set by a
/// fixture's section edit; the `→` (outside Latin-1, which is all the sif
/// reader produces) keeps a sif from spelling it, and it is lower case and
/// single-spaced as `normalize_key` leaves it.
pub const INTERPOLATED_FIELD_KEY: &str = "\u{2192}interpolated field";

/// A mesh of the solvers that name it (`Mesh % Name`).
pub struct SolverMesh {
    pub name: String,
    pub mesh: Arc<dyn MeshView>,
    /// `Mesh % SingleMesh`: read whole by every rank of a parallel run
    /// (`Mesh = -single <name>`, ModelDescription.F90:3189-3196, 3340).
    pub single: bool,
}

/// An interpolated copy of a field on a mesh that reads it.
struct Copy {
    /// The reading mesh (0 is the run's first mesh).
    mesh: usize,
    name: String,
    /// The mesh the field lives on.
    source: usize,
    stale: bool,
    /// Read only by the solvers that list it under [`INTERPOLATED_FIELD_KEY`]:
    /// interpolated when one of them is about to run (their
    /// `VariableGet`), not before every solver of the mesh.
    lazy: bool,
}

/// The run's solver-specific meshes and their parked variable lists.
#[derive(Default)]
pub(crate) struct Meshes {
    /// Mesh `m` is `list[m - 1]`.
    list: Vec<SolverMesh>,
    /// The variable list of each mesh but the active one, by mesh index.
    pub(crate) parked: Vec<Option<VariableStore>>,
    pub(crate) active: usize,
    copies: Vec<Copy>,
    /// The `Output File` writer of each solver mesh, by `m - 1`.
    writers: Vec<Option<Box<dyn SaveCurrent>>>,
    projectors: HashMap<(usize, usize), Projector>,
    /// The mapping of the Mesh2MeshSolver visit that just ran.
    pub(crate) mesh2mesh: Option<crate::mesh2mesh::Request>,
}

/// The mesh a solver's `Mesh` keyword names, as LoadModel reads it
/// (ModelDescription.F90:3187-3196): a leading `-single ` is dropped (the
/// whole mesh is read; in a serial run that is how every mesh is read) and
/// the rest is one mesh directory under the Mesh DB. `None` for the forms
/// not ported: `-part n` and a directory followed by a mesh name.
pub fn solver_mesh_name(text: &str) -> Option<&str> {
    let t = text.trim();
    let t = t.strip_prefix("-single ").map(str::trim).unwrap_or(t);
    (t.split_whitespace().count() == 1 && !t.starts_with('-')).then_some(t)
}

/// Whether a solver section's `Exported Variable n` is the nodal scalar
/// field `name`.
fn exports(params: &elmer_core::ParamMap, name: &str) -> bool {
    (1..)
        .map_while(|l| params.string(&format!("exported variable {l}")).map(|t| (l, t)))
        .filter_map(|(l, t)| crate::sim::parse_variable_spec(t, params.integer(&format!("exported variable {l} dofs"))).ok())
        .any(|spec| spec.name == name && spec.dofs == 1 && spec.kind == FieldKind::Nodal)
}

/// A slot's mesh: the run's first mesh, borrowed, or a solver mesh.
pub(crate) enum MeshRef<'a> {
    First(&'a dyn MeshView),
    Solver(Arc<dyn MeshView>),
}

impl MeshRef<'_> {
    pub(crate) fn get(&self) -> &dyn MeshView {
        match self {
            MeshRef::First(m) => *m,
            MeshRef::Solver(m) => &**m,
        }
    }
}

impl Meshes {
    pub(crate) fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// The variable list of mesh `m` while another mesh is active.
    pub(crate) fn parked_vars(&self, m: usize) -> Option<&VariableStore> {
        self.parked.get(m)?.as_ref()
    }

    pub(crate) fn parked_vars_mut(&mut self, m: usize) -> Option<&mut VariableStore> {
        self.parked.get_mut(m)?.as_mut()
    }
}

/// The run's first mesh as a solver on a solver mesh sees it
/// ([`crate::SolverCtx::main_mesh`]): its geometry, its variable list and
/// the solvers on it, all read-only.
pub struct MainMesh<'a> {
    pub mesh: &'a dyn MeshView,
    pub vars: &'a VariableStore,
    pub(crate) slots: &'a [crate::sim::SolverSlot],
}

/// The solver a variable of the first mesh belongs to (`Var % Solver`).
pub struct VariableOwner<'a> {
    /// 1-based solver id.
    pub id: usize,
    /// `Solver % Values`.
    pub params: &'a ParamMap,
    /// The solver's non-nodal DOFs (`GetElementDOFs` and `Perm`), `None`
    /// for a nodal solver.
    pub dofs: Option<&'a dyn crate::SolverDofs>,
}

impl<'a> MainMesh<'a> {
    /// `VariableGet( Mesh % Variables, name, ThisOnly = .TRUE. )`.
    pub fn variable(&self, name: &str) -> Option<&'a Variable> {
        self.vars.get(&elmer_core::normalize_key(name))
    }

    /// `Var % Solver` of variable `name`: the solver on the first mesh whose
    /// primary variable or `Exported Variable n` it is.
    pub fn owner(&self, name: &str) -> Option<VariableOwner<'a>> {
        let name = elmer_core::normalize_key(name);
        let slots: &'a [crate::sim::SolverSlot] = self.slots;
        let vars: &'a VariableStore = self.vars;
        let slot = slots.iter().filter(|s| s.mesh_ix == 0).find(|s| {
            if s.variable.is_some_and(|id| vars.by_id(id).name == name) {
                return true;
            }
            (1..).map_while(|l| s.params.string(&format!("exported variable {l}")).map(|t| (l, t))).any(|(l, t)| {
                crate::sim::parse_variable_spec(t, s.params.integer(&format!("exported variable {l} dofs"))).is_ok_and(|spec| spec.name == name)
            })
        })?;
        Some(VariableOwner { id: slot.id, params: &slot.params, dofs: slot.dofs.as_deref() })
    }
}

impl Simulation {
    /// Adds the mesh named `name` (a solver's `Mesh` keyword) for solvers
    /// on it; call before [`setup`](Simulation::setup). Returns its index.
    pub fn add_solver_mesh(&mut self, name: &str, mesh: Arc<dyn MeshView>) -> usize {
        let mm = &mut self.meshes;
        if mm.parked.is_empty() {
            mm.parked.push(None);
        }
        mm.list.push(SolverMesh { name: name.to_string(), mesh, single: false });
        mm.parked.push(Some(VariableStore::new()));
        mm.writers.push(None);
        mm.list.len()
    }

    /// Marks solver mesh `m` (1-based) `Mesh % SingleMesh`.
    pub fn set_solver_mesh_single(&mut self, m: usize) {
        if let Some(sm) = self.meshes.list.get_mut(m.wrapping_sub(1)) {
            sm.single = true;
        }
    }

    /// The solver meshes, in the order they were added.
    pub fn solver_meshes(&self) -> &[SolverMesh] {
        &self.meshes.list
    }

    /// Installs the `Output File` writer of solver mesh `m` (1-based).
    pub fn set_solver_mesh_writer(&mut self, m: usize, writer: Box<dyn SaveCurrent>) {
        if let Some(w) = self.meshes.writers.get_mut(m.wrapping_sub(1)) {
            *w = Some(writer);
        }
    }

    /// The mesh index of a solver section: 0 without `Mesh` or with the
    /// first mesh's name (`Mesh with the same name has already been loaded`,
    /// ModelDescription.F90:3270-3306, unless `Mesh Enforce Local Copy`),
    /// else the solver mesh of that name.
    pub(crate) fn mesh_index_of(&self, params: &elmer_core::ParamMap) -> Result<usize, SolverError> {
        let Some(text) = params.string("mesh") else { return Ok(0) };
        let name = solver_mesh_name(text).unwrap_or(text.trim());
        if params.logical("mesh enforce local copy") != Some(true)
            && self.model.header.string("mesh name").is_some_and(|n| n.trim() == name)
        {
            return Ok(0);
        }
        self.meshes
            .list
            .iter()
            .position(|m| m.name == name)
            .map(|i| i + 1)
            .ok_or_else(|| SolverError::Unsupported(format!("Solver Mesh \"{name}\" was not loaded")))
    }

    /// Mesh `m`, with `first` the run's first mesh.
    pub(crate) fn mesh_ref<'a>(&self, m: usize, first: &'a dyn MeshView) -> MeshRef<'a> {
        if m == 0 {
            MeshRef::First(first)
        } else {
            MeshRef::Solver(Arc::clone(&self.meshes.list[m - 1].mesh))
        }
    }

    /// [`mesh_vars`](Self::mesh_vars), mutable: a solver of one mesh
    /// writing the fields of another (BatterySolver's `SolidPhaseCons` on
    /// its 1D mesh updates `Cs` of the first mesh, `BatteryPost` the 1D
    /// `Cs OneDim`), as a Fortran solver writes through `Variable_t`
    /// pointers of any mesh.
    pub fn mesh_vars_mut(&mut self, m: usize) -> Option<&mut VariableStore> {
        if self.meshes.list.is_empty() || m == self.meshes.active {
            Some(&mut self.vars)
        } else {
            self.meshes.parked.get_mut(m).and_then(Option::as_mut)
        }
    }

    /// Mesh `m`'s variable list: the active one ([`Simulation::vars`]) or
    /// the one parked for it.
    pub(crate) fn mesh_vars(&self, m: usize) -> Option<&VariableStore> {
        if self.meshes.list.is_empty() || m == self.meshes.active {
            Some(&self.vars)
        } else {
            self.meshes.parked.get(m).and_then(Option::as_ref)
        }
    }

    /// Makes mesh `m`'s variable list the active one ([`Simulation::vars`]),
    /// carrying the global variables over.
    pub(crate) fn enter_mesh(&mut self, m: usize) {
        crate::node_mover::set_active_mesh(m);
        let a = self.meshes.active;
        if a == m || self.meshes.list.is_empty() {
            return;
        }
        let globals: Vec<(String, f64)> = self
            .vars
            .iter()
            .filter(|(_, v)| v.kind == FieldKind::Global)
            .filter_map(|(_, v)| v.values.first().map(|&x| (v.name.clone(), x)))
            .collect();
        let next = self.meshes.parked[m].take().expect("a parked variable list");
        self.meshes.parked[a] = Some(std::mem::replace(&mut self.vars, next));
        for (name, x) in globals {
            self.vars.set_scalar(&name, x);
        }
        self.meshes.active = m;
    }

    /// The copies mesh `m` needs: the variables its solvers' Dirichlet
    /// conditions depend on that live on another mesh only. Made with zero
    /// values on the run's first visit to mesh `m`'s Dirichlet values.
    pub(crate) fn make_mesh_copies(&mut self, m: usize, mesh: &dyn MeshView) -> Result<(), SolverError> {
        let own: Vec<String> = self
            .slots
            .iter()
            .filter(|s| s.mesh_ix == m)
            .filter_map(|s| s.params.string("variable").map(|v| crate::sim::parse_variable_spec(v, s.params.integer("variable dofs"))))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .flat_map(|spec| {
                let mut v = vec![spec.name.clone()];
                v.extend(spec.components);
                v
            })
            .collect();
        let mut wanted: Vec<String> = Vec::new();
        let mut lazy: Vec<String> = Vec::new();
        let mut eager: Vec<String> = Vec::new();
        // The fields an output solver of this mesh names (`Scalar Field n`,
        // `Vector Field n` of ResultOutputSolver, `Variable n` of SaveData),
        // and the [`INTERPOLATED_FIELD_KEY`] `n` entries a solver section
        // holds for the fields its procedure reads with `VariableGet(
        // Solver % Mesh % Variables, Name )` (a test-local solver's, set by
        // its fixture). Mesh2MeshSolver's `Variable i` are fields of its own
        // mesh only (`VariableGet( ThisMesh % Variables, Name, ThisOnly =
        // .TRUE. )`).
        for slot in self.slots.iter().filter(|s| s.mesh_ix == m && !crate::mesh2mesh::is_section(&s.params)) {
            for (k, v) in &slot.params.0 {
                let mut w = k.rsplitn(2, ' ');
                let (Some(num), Some(head)) = (w.next(), w.next()) else { continue };
                if !num.bytes().all(|c| c.is_ascii_digit()) || !["scalar field", "vector field", "variable", INTERPOLATED_FIELD_KEY].contains(&head) {
                    continue;
                }
                if let Value::Str(name) | Value::File(name) = v {
                    let name = elmer_core::normalize_key(name.trim_matches('"'));
                    if head == INTERPOLATED_FIELD_KEY {
                        lazy.push(name.clone());
                    } else {
                        eager.push(name.clone());
                    }
                    if !wanted.contains(&name) {
                        wanted.push(name);
                    }
                }
            }
        }
        for bc in &self.model.boundary_conditions {
            for (k, v) in &bc.0 {
                if !own.iter().any(|o| o == k) {
                    continue;
                }
                if let Value::Dependent(d) = v {
                    for dep in &d.variables {
                        let dep = elmer_core::normalize_key(dep);
                        eager.push(dep.clone());
                        if !wanted.contains(&dep) {
                            wanted.push(dep);
                        }
                    }
                }
            }
        }
        // The fields the initial conditions of this mesh's variables
        // depend on (InitCond reads them with `ThisOnly = .FALSE.`).
        for ic in &self.model.initial_conditions {
            for (k, v) in &ic.0 {
                if !own.iter().any(|o| o == k) {
                    continue;
                }
                if let Value::Dependent(d) = v {
                    for dep in &d.variables {
                        let dep = elmer_core::normalize_key(dep);
                        eager.push(dep.clone());
                        if !wanted.contains(&dep) {
                            wanted.push(dep);
                        }
                    }
                }
            }
        }
        for name in wanted {
            if self.vars.resolve(&name).is_some() {
                continue;
            }
            // The mesh the field lives on: a solver's own variable there,
            // else one of its exported variables (a nodal scalar one).
            let source = self
                .slots
                .iter()
                .find_map(|s| {
                    let spec = crate::sim::parse_variable_spec(s.params.string("variable")?, s.params.integer("variable dofs")).ok()?;
                    (spec.name == name || spec.components.contains(&name)).then_some(s.mesh_ix)
                })
                .or_else(|| self.slots.iter().find(|s| exports(&s.params, &name)).map(|s| s.mesh_ix));
            let Some(source) = source.filter(|&s| s != m) else { continue };
            let dofs = {
                let store = self.meshes.parked[source].as_ref().expect("parked");
                match store.resolve(&name) {
                    Some(VarHandle::Primary(id)) => store.by_id(id).dofs,
                    Some(VarHandle::Component { .. }) => 1,
                    None => continue,
                }
            };
            if dofs != 1 {
                return Err(SolverError::Unsupported(format!(
                    "solver meshes: an interpolated copy of {name} with {dofs} components"
                )));
            }
            let n = mesh.n_nodes();
            let perm: Arc<[u32]> = (0..n as u32).collect::<Vec<_>>().into();
            self.vars.add(Variable::new(&name, FieldKind::Nodal, 1, Some(perm), vec![0.0; n]))?;
            // Lazy when only `INTERPOLATED_FIELD_KEY` entries ask for it.
            let only_lazy = lazy.contains(&name) && !eager.contains(&name);
            self.meshes.copies.push(Copy { mesh: m, name, source, stale: true, lazy: only_lazy });
        }
        Ok(())
    }

    /// Interpolates the stale copies on the active mesh (`mesh`) from the
    /// meshes their fields live on; `first` is the run's first mesh.
    /// A lazy copy only when slot `reader`, about to run, lists it.
    pub(crate) fn refresh_mesh_copies(&mut self, mesh: &dyn MeshView, first: &dyn MeshView, log: &dyn Logger) -> Result<(), SolverError> {
        self.refresh_mesh_copies_for(mesh, first, log, None)
    }

    pub(crate) fn refresh_mesh_copies_for(
        &mut self,
        mesh: &dyn MeshView,
        first: &dyn MeshView,
        log: &dyn Logger,
        reader: Option<usize>,
    ) -> Result<(), SolverError> {
        let m = self.meshes.active;
        for i in 0..self.meshes.copies.len() {
            let c = &self.meshes.copies[i];
            if c.mesh != m || !c.stale {
                continue;
            }
            if c.lazy {
                let listed = reader.is_some_and(|ix| {
                    self.slots[ix].params.0.iter().any(|(k, v)| {
                        k.strip_prefix(INTERPOLATED_FIELD_KEY).is_some_and(|r| r.starts_with(' '))
                            && matches!(v, Value::Str(n) | Value::File(n) if elmer_core::normalize_key(n.trim_matches('"')) == c.name)
                    })
                });
                if !listed {
                    continue;
                }
            }
            let (name, source) = (c.name.clone(), c.source);
            if !self.meshes.projectors.contains_key(&(source, m)) {
                let held = (source > 0).then(|| Arc::clone(&self.meshes.list[source - 1].mesh));
                let src: &dyn MeshView = match &held {
                    Some(m) => &**m,
                    None => first,
                };
                let opts = InterpOptions::from_params(&self.model.simulation, None);
                let loc = Locator::new(src, opts).map_err(|e| SolverError::fatal("InterpolateMeshToMesh", e.to_string()))?;
                let fe = self.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
                let extras = Extras { body_mask: None, new_mask_perm: None, old_dg: None, new_dg: None };
                let p = build_projector(&loc, mesh, fe.basis.as_ref(), &extras, log)
                    .map_err(|e| SolverError::fatal("InterpolateMeshToMesh", e.to_string()))?;
                self.meshes.projectors.insert((source, m), p);
            }
            let old = {
                let store = self.meshes.parked[source].as_ref().expect("parked");
                let (id, offset, stride) = match store.resolve(&name) {
                    Some(VarHandle::Primary(id)) => (id, 0, 1),
                    Some(VarHandle::Component { parent, component }) => (parent, component, store.by_id(parent).dofs),
                    None => continue,
                };
                let v = store.by_id(id);
                let slots = v.values.len() / stride;
                FieldData {
                    name: name.clone(),
                    location: elmer_interp::Location::Nodes,
                    values: (0..slots).map(|s| v.values[stride * s + offset]).collect(),
                    perm: v.perm.as_deref().map(|p| p.to_vec()),
                    prev_values: Vec::new(),
                }
            };
            let id = self.vars.id(&name).expect("the copy");
            let nv = self.vars.by_id_mut(id);
            let mut new = vec![FieldData {
                name: name.clone(),
                location: elmer_interp::Location::Nodes,
                values: vec![0.0; nv.values.len()],
                perm: nv.perm.as_deref().map(|p| p.to_vec()),
                prev_values: Vec::new(),
            }];
            self.meshes.projectors[&(source, m)].apply(std::slice::from_ref(&old), &mut new);
            nv.values.copy_from_slice(&new[0].values);
            if self.backends.points.is_some() {
                self.interpolate_unfound(mesh, first, source, &name, &old)?;
            }
            self.meshes.copies[i].stale = false;
        }
        Ok(())
    }

    /// The nodes of the active mesh this rank's piece of mesh `source` did
    /// not contain, evaluated on the other ranks' pieces (the parallel part
    /// of `InterpolateMeshToMesh`). Collective.
    fn interpolate_unfound(
        &mut self,
        mesh: &dyn MeshView,
        first: &dyn MeshView,
        source: usize,
        name: &str,
        old: &FieldData,
    ) -> Result<(), SolverError> {
        let m = self.meshes.active;
        let unfound: Vec<usize> = {
            let p = &self.meshes.projectors[&(source, m)];
            (0..mesh.n_nodes()).filter(|&i| !p.found.get(i).copied().unwrap_or(false)).collect()
        };
        let points: Vec<[f64; 3]> = unfound.iter().map(|&i| mesh.coord(i as u32)).collect();
        let held = (source > 0).then(|| Arc::clone(&self.meshes.list[source - 1].mesh));
        let src: &dyn MeshView = match &held {
            Some(m) => &**m,
            None => first,
        };
        let bbox = (src.n_nodes() > 0).then(|| {
            let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            for k in 0..src.n_nodes() {
                let x = src.coord(k as u32);
                for a in 0..3 {
                    b[a] = b[a].min(x[a]);
                    b[a + 3] = b[a + 3].max(x[a]);
                }
            }
            let eps = 0.1 * (0..3).map(|a| b[a + 3] - b[a]).fold(f64::NEG_INFINITY, f64::max);
            for a in 0..3 {
                b[a] -= eps;
                b[a + 3] += eps;
            }
            b
        });
        let opts = InterpOptions::from_params(&self.model.simulation, None);
        let loc = Locator::new(src, opts).map_err(|e| SolverError::fatal("InterpolateMeshToMesh", e.to_string()))?;
        let fe = self.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let mut eval = |pts: &[[f64; 3]]| -> Vec<Option<f64>> {
            let mut out = elmer_core::BasisEval::default();
            pts.iter()
                .map(|&p| {
                    let hit = loc.locate(p, None)?;
                    let el = src.element(hit.element);
                    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| src.coord(k)).collect();
                    fe.basis.eval(el.etype, &xyz, hit.uvw, &mut out).ok()?;
                    let np = el.nodes.len();
                    let rowsum: f64 = out.basis[..np].iter().sum();
                    let mut v = 0.0;
                    for (j, &k) in el.nodes.iter().enumerate() {
                        let slot = match &old.perm {
                            Some(p) => p[k as usize],
                            None => k,
                        };
                        if slot != elmer_core::NO_DOF {
                            v += old.values[slot as usize] * (out.basis[j] / rowsum);
                        }
                    }
                    Some(v)
                })
                .collect()
        };
        let got = self.backends.points.as_ref().expect("checked").exchange(bbox, &points, &mut eval)?;
        let id = self.vars.id(name).expect("the copy");
        let nv = self.vars.by_id_mut(id);
        for (&i, v) in unfound.iter().zip(got) {
            if let Some(v) = v {
                let slot = match nv.perm.as_deref() {
                    Some(p) => p[i],
                    None => i as u32,
                };
                if slot != elmer_core::NO_DOF {
                    nv.values[slot as usize] = v;
                }
            }
        }
        Ok(())
    }

    /// After a restart of mesh `m`: the copies of its fields on other
    /// meshes are stale (`InvalidateVariable` in LoadRestartFile).
    pub(crate) fn invalidate_copies_of_mesh(&mut self, m: usize) {
        for c in &mut self.meshes.copies {
            if c.source == m {
                c.stale = true;
            }
        }
    }

    /// `Var % Valid = .TRUE.` for the copy of `name` on mesh `m`: its
    /// values were just mapped there (Mesh2MeshSolver).
    pub(crate) fn validate_mesh_copy(&mut self, m: usize, name: &str) {
        for c in &mut self.meshes.copies {
            if c.mesh == m && c.name == name {
                c.stale = false;
            }
        }
    }

    /// After slot `ix` ran: its field's copies on other meshes are stale
    /// (`InvalidateVariable`).
    pub(crate) fn invalidate_mesh_copies(&mut self, ix: usize) {
        let m = self.slots[ix].mesh_ix;
        let Some(id) = self.slots[ix].variable else { return };
        let name = self.vars.by_id(id).name.clone();
        let comps = self.vars.component_names(id);
        for c in &mut self.meshes.copies {
            if c.source == m && (c.name == name || comps.contains(&c.name)) {
                c.stale = true;
            }
        }
    }

    /// The equation (`Var % Solver`'s) a field of the active mesh belongs
    /// to, for the `Output File` header: a slot of this mesh, or for a copy
    /// the slot of the field's own mesh.
    pub fn equation_of(&self, id: crate::variable::VarId) -> Option<String> {
        let m = self.meshes.active;
        let name = &self.vars.by_id(id).name;
        let slot = match self.meshes.copies.iter().find(|c| c.mesh == m && &c.name == name) {
            Some(c) => self.slots.iter().find(|s| {
                s.mesh_ix == c.source
                    && s.params.string("variable").is_some_and(|v| {
                        crate::sim::parse_variable_spec(v, s.params.integer("variable dofs")).is_ok_and(|sp| sp.name == c.name)
                    })
            }),
            None => self.slots.iter().find(|s| s.mesh_ix == m && (s.variable == Some(id) || s.prev_mirrors.contains(&id))),
        };
        // A copy of an exported variable: `Var % Solver` of the exporting
        // solver, which VariableGet hands to the copy.
        let slot = slot.or_else(|| {
            let c = self.meshes.copies.iter().find(|c| c.mesh == m && &c.name == name)?;
            self.slots.iter().find(|s| s.mesh_ix == c.source && exports(&s.params, &c.name))
        });
        slot.and_then(|s| self.model.solvers.get(s.id - 1)).and_then(|p| p.string("equation")).map(elmer_core::normalize_key)
    }

    /// The variable list of slot `ix`'s mesh.
    pub fn slot_vars(&self, ix: usize) -> &VariableStore {
        let m = self.slots[ix].mesh_ix;
        if m == self.meshes.active {
            &self.vars
        } else {
            self.meshes.parked[m].as_ref().expect("a parked variable list")
        }
    }

    /// The norm of slot `ix`'s variable, from its mesh's variable list.
    pub fn slot_norm(&self, ix: usize) -> Option<f64> {
        let slot = &self.slots[ix];
        let id = slot.variable?;
        let store = if slot.mesh_ix == self.meshes.active { &self.vars } else { self.meshes.parked[slot.mesh_ix].as_ref()? };
        Some(store.by_id(id).conv.norm)
    }

    /// `SaveCurrent` of every mesh: the first mesh's writer, then each
    /// solver mesh's with its variable list.
    pub(crate) fn save_meshes(&mut self, first: &dyn MeshView, log: &dyn Logger) -> Result<(), SolverError> {
        if let Some(mut writer) = self.save_current.take() {
            self.enter_mesh(0);
            self.sync_prev_value_variables();
            let saved = writer.save(self, first, log);
            self.save_current = Some(writer);
            saved?;
        }
        for m in 1..=self.meshes.list.len() {
            let Some(mut writer) = self.meshes.writers[m - 1].take() else { continue };
            self.enter_mesh(m);
            let mesh = Arc::clone(&self.meshes.list[m - 1].mesh);
            let saved = writer.save(self, &*mesh, log);
            self.meshes.writers[m - 1] = Some(writer);
            self.enter_mesh(0);
            saved?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solver_mesh_names() {
        assert_eq!(solver_mesh_name(" mesh_coarse "), Some("mesh_coarse"));
        assert_eq!(solver_mesh_name("-single rect"), Some("rect"));
        assert_eq!(solver_mesh_name("-part 2 rect"), None);
        assert_eq!(solver_mesh_name("dir name"), None);
        assert_eq!(solver_mesh_name("-single dir name"), None);
    }
}
