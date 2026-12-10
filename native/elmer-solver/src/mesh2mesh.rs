//! `Mesh2MeshSolver` (modules/Mesh2MeshSolver.F90): maps fields of the
//! solver's own mesh (`Solver i :: Mesh`, typically restarted from a result
//! of another run) onto the run's other mesh, the non-conforming restart.
//!
//! The named fields `Variable 1, 2, ...` of this mesh are interpolated onto
//! the same-named fields of the target mesh by `InterpolateMeshToMesh`
//! without a projector (`elmer-interp`'s [`interpolate`]): a target node
//! not found in this mesh keeps its value, and a field the target mesh
//! lacks is not created. The target fields are then valid (`Var % Valid`),
//! so an interpolated copy of one (`crate::multimesh`) is not interpolated
//! again from this mesh.
//!
//! The solver runs on its own mesh, whose `MeshView` its [`SolverCtx`]
//! carries; the target may be the run's first mesh, which only
//! [`Simulation::solver_activate`] holds. So `solve` checks the keywords and
//! records the request, and the activation carries it out right after the
//! procedure returns ([`Simulation::mesh_to_mesh_pending`]), before anything
//! else runs.
//!
//! Refused: mapping every field of the mesh (no `Variable 1`), `Target
//! Variable i`, `Variable Additive i`, `Target Mesh Solver Index`, a named
//! field this mesh does not have, fields on the nodes of elements (DG),
//! more than two meshes, another solver sharing this solver's mesh (`Mesh
//! Enforce Local Copy`) and a parallel run from a partitioned mesh. From a
//! `-single` mesh each rank maps onto its partition from its own copy.

use std::sync::Arc;

use elmer_core::{FieldKind, Logger, MeshView, ParamMap, Params, Value};
use elmer_interp::field::FieldData;
use elmer_interp::transfer::{interpolate, Extras};
use elmer_interp::{InterpOptions, Locator};

use crate::error::SolverError;
use crate::sim::Simulation;
use crate::solver::{procedure_of, Solver, SolverCtx, SolverRegistry};
use crate::variable::{VarHandle, VariableStore};

/// `Procedure = "Mesh2MeshSolver" "Mesh2MeshSolver"`.
pub const PROCEDURE: (&str, &str) = ("Mesh2MeshSolver", "Mesh2MeshSolver");
const CALLER: &str = "Mesh2MeshSolver";

/// Whether `p` is a Mesh2MeshSolver section.
pub fn is_section(p: &ParamMap) -> bool {
    procedure_of(p).is_some_and(|(l, e)| {
        let lib = l.rsplit('/').next().unwrap_or(&l);
        lib.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1)
    })
}

/// `Mesh2MeshSolver_init0` (Mesh2MeshSolver.F90:41): `ListAddNewLogical`
/// of `No Matrix` and `Mesh Enforce Local Copy`.
pub fn init_section(p: &mut ParamMap) {
    if p.get("no matrix").is_none() {
        p.insert("No Matrix", Value::Logical(true));
    }
    if p.get("mesh enforce local copy").is_none() {
        p.insert("Mesh Enforce Local Copy", Value::Logical(true));
    }
}

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(Mesh2MeshSolver)));
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

/// A mapping `solve` checked, for the activation to carry out.
#[derive(Clone, Debug)]
pub(crate) struct Request {
    /// The mesh mapped to (`TargetMesh`).
    target: usize,
    /// `Variable 1, 2, ...`, normalised.
    names: Vec<String>,
    /// The solver's section (`CurrentModel % Solver % Values`).
    params: ParamMap,
    /// `ParEnv % PEs > 1`, the source a `-single` mesh.
    parallel: bool,
}

/// `Variable 1, 2, ...` up to the first missing one (at most 100).
fn listed_variables(params: &ParamMap) -> Vec<String> {
    (1..=100)
        .map_while(|i| params.get(&format!("variable {i}")).map(|v| (i, v.clone())))
        .filter_map(|(i, _)| params.string(&format!("variable {i}")).map(elmer_core::normalize_key))
        .collect()
}

pub struct Mesh2MeshSolver;

impl Solver for Mesh2MeshSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Mapping result between meshes", 4);
        let params = ctx.params().clone();
        let this = ctx.sim.slots[ctx.slot].mesh_ix;
        // In parallel only a whole (`-single`) mesh maps from: each rank then
        // finds every node it can in its own copy (InterpolateMeshToMesh.F90:
        // 131-161), and the partition exchange is never reached.
        let parallel = ctx.comm.size() > 1;
        if parallel && (this == 0 || !ctx.sim.solver_meshes()[this - 1].single) {
            return Err(unsupported("a parallel run from a partitioned mesh (the partitions' exchange of unfound nodes)"));
        }
        let name = if this == 0 {
            ctx.sim.model.header.string("mesh name").unwrap_or("").to_string()
        } else {
            ctx.sim.solver_meshes()[this - 1].name.clone()
        };
        ctx.info(
            CALLER,
            &format!("This mesh dimension is {} and name: {name}", crate::fortran_fmt::i2s(ctx.mesh.dim() as i64)),
            7,
        );
        if params.get("target mesh solver index").is_some() {
            return Err(unsupported("Target Mesh Solver Index"));
        }
        // The first mesh in `Model % Meshes` that is not this one: with two
        // meshes, the other one.
        let n_meshes = ctx.sim.solver_meshes().len() + 1;
        if n_meshes < 2 {
            return Err(SolverError::fatal(CALLER, "Could not find target mesh that is not this mesh!"));
        }
        if n_meshes > 2 {
            return Err(unsupported("more than two meshes (the first mesh that is not this one)"));
        }
        let target = if this == 0 { 1 } else { 0 };
        ctx.info(CALLER, "Using target mesh as the first mesh different from this mesh", 8);
        // `Mesh Enforce Local Copy`: this solver's mesh is its own.
        if this > 0 {
            let name_of = |p: &ParamMap| p.string("mesh").map(|t| crate::multimesh::solver_mesh_name(t).unwrap_or(t.trim()).to_string());
            let mesh_name = name_of(&params);
            let shared = ctx
                .sim
                .model
                .solvers
                .iter()
                .enumerate()
                .any(|(i, s)| i + 1 != ctx.solver_id() && name_of(s) == mesh_name);
            if shared {
                return Err(unsupported("another solver on this solver's mesh (Mesh Enforce Local Copy)"));
            }
        }
        let target_name = if target == 0 {
            ctx.sim.model.header.string("mesh name").unwrap_or("").to_string()
        } else {
            ctx.sim.solver_meshes()[target - 1].name.clone()
        };
        ctx.info(CALLER, &format!("Target mesh name is: {target_name}"), 7);

        let names = listed_variables(&params);
        if names.is_empty() {
            return Err(unsupported("mapping every field of the mesh (no Variable 1)"));
        }
        if params.0.keys().any(|k| k.starts_with("variable additive")) {
            return Err(unsupported("Variable Additive"));
        }
        ctx.info(CALLER, &format!("Mapping {} hand-picked fields as requested", crate::fortran_fmt::i2s(names.len() as i64)), 7);
        for (i, name) in names.iter().enumerate() {
            if params.get(&format!("target variable {}", i + 1)).is_some() {
                return Err(unsupported("Target Variable"));
            }
            let Some(h) = ctx.sim.vars.resolve(name) else {
                return Err(unsupported(&format!("Variable {}: {name} is not a field of this mesh", i + 1)));
            };
            let id = match h {
                VarHandle::Primary(id) | VarHandle::Component { parent: id, .. } => id,
            };
            let kind = ctx.sim.vars.by_id(id).kind;
            if kind == FieldKind::Dg {
                return Err(unsupported(&format!("the field {name} on the nodes of elements")));
            }
        }
        ctx.info(CALLER, "Mapping all fields in primary mesh to target mesh!", 7);
        ctx.sim.meshes.mesh2mesh = Some(Request { target, names, params, parallel });
        Ok(())
    }
}

/// `Var` as InterpolateMeshToMesh sees it: one scalar field with its
/// permutation and history, or `None` when `LegitInterpVar` rejects it
/// (not on the nodes, several components).
fn field_of(store: &VariableStore, name: &str) -> Option<FieldData> {
    let (id, offset, stride) = match store.resolve(name)? {
        VarHandle::Primary(id) => (id, 0, 1),
        VarHandle::Component { parent, component } => (parent, component, store.by_id(parent).dofs),
    };
    let v = store.by_id(id);
    if v.kind != FieldKind::Nodal || (stride == 1 && v.dofs != 1) {
        return None;
    }
    let pick = |col: &[f64]| -> Vec<f64> { (0..col.len() / stride).map(|s| col[stride * s + offset]).collect() };
    Some(FieldData {
        name: name.to_string(),
        location: elmer_interp::Location::Nodes,
        values: pick(&v.values),
        perm: v.perm.as_deref().map(|p| p.to_vec()),
        prev_values: v.prev_values.iter().map(|c| pick(c)).collect(),
    })
}

/// Writes `f` back into the field `name` of `store`.
fn store_field(store: &mut VariableStore, name: &str, f: &FieldData) {
    let Some(h) = store.resolve(name) else { return };
    let (id, offset, stride) = match h {
        VarHandle::Primary(id) => (id, 0, 1),
        VarHandle::Component { parent, component } => (parent, component, store.by_id(parent).dofs),
    };
    let v = store.by_id_mut(id);
    for (s, &x) in f.values.iter().enumerate() {
        v.values[stride * s + offset] = x;
    }
    for (col, new) in v.prev_values.iter_mut().zip(&f.prev_values) {
        for (s, &x) in new.iter().enumerate() {
            col[stride * s + offset] = x;
        }
    }
    v.values_changed = true;
}

impl Simulation {
    /// Carries out the mapping a Mesh2MeshSolver visit recorded
    /// (Mesh2MeshSolver.F90:221-306): `mesh` is the solver's mesh (the
    /// active one), `first` the run's first mesh.
    pub(crate) fn mesh_to_mesh_pending(&mut self, mesh: &dyn MeshView, first: &dyn MeshView, log: &dyn Logger, comm: &dyn elmer_core::Communicator) -> Result<(), SolverError> {
        let Some(req) = self.meshes.mesh2mesh.take() else { return Ok(()) };
        // FromVars: the named fields of this mesh.
        let old: Vec<FieldData> = req.names.iter().filter_map(|n| field_of(&self.vars, n)).collect();
        let held = (req.target > 0).then(|| Arc::clone(&self.solver_meshes()[req.target - 1].mesh));
        let target: &dyn MeshView = match &held {
            Some(m) => &**m,
            None => first,
        };
        // `CurrentModel % Solver` is this solver: its `Interpolation
        // Passive Coordinate` and `Interpolation Cylindric` count.
        let mut opts = InterpOptions::from_params(&self.model.simulation, Some(&req.params));
        // InterpolateMeshToMeshQ in parallel leaves out the search through
        // every element after the quadrant tree (InterpolateMeshToMesh.F90:905).
        if req.parallel {
            opts.try_linear_search = false;
        }
        let loc = Locator::new(mesh, opts).map_err(|e| SolverError::fatal("InterpolateMeshToMesh", e.to_string()))?;
        let store = self.meshes.parked[req.target].as_mut().expect("the target mesh's variable list");
        // NewVariables: the target mesh's fields of the same names
        // (`VariableGet( NewMesh % Variables, Name, ThisOnly )`).
        let mut new: Vec<FieldData> = Vec::new();
        for f in &old {
            match field_of(store, &f.name) {
                Some(n) => new.push(n),
                None if store.resolve(&f.name).is_some() => {
                    return Err(unsupported(&format!("the target field {} is not a nodal scalar field", f.name)));
                }
                None => {}
            }
        }
        let report = interpolate(&loc, target, &old, &mut new, &Extras::default(), log)
            .map_err(|e| SolverError::fatal("InterpolateMeshToMesh", e.to_string()))?;
        if req.parallel {
            // SParActiveSUM of the unfound nodes; a single mesh is the same
            // in every partition, so there is nothing more to find.
            let mut dn = [report.n_not_found as f64];
            comm.sum_f64(&mut dn);
            if dn[0] != 0.0 {
                log.warn("InterpolateMeshToMesh", &format!("Could not find all dofs in single mesh: {}", dn[0] as i64));
            }
        }
        for f in &new {
            store_field(store, &f.name, f);
        }
        log.info(CALLER, "Done mapping all fields in primary mesh to target mesh!", 15);
        // `pVar % Valid = .TRUE.`: an interpolated copy on the target mesh
        // now holds this mapping.
        for name in &req.names {
            self.validate_mesh_copy(req.target, name);
        }
        log.info(CALLER, "Interpolated variables between meshes", 7);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn init0_adds_only_missing_keywords() {
        let mut p = ParamMap::new();
        p.insert("Mesh Enforce Local Copy", Value::Logical(false));
        init_section(&mut p);
        assert_eq!(p.logical("no matrix"), Some(true));
        assert_eq!(p.logical("mesh enforce local copy"), Some(false));
    }

    #[test]
    fn variables_are_listed_up_to_the_first_gap() {
        let mut p = ParamMap::new();
        p.insert("Variable 1", Value::Str("Trigo".into()));
        p.insert("Variable 2", Value::Str("Height".into()));
        p.insert("Variable 4", Value::Str("Other".into()));
        assert_eq!(listed_variables(&p), vec!["trigo".to_string(), "height".to_string()]);
    }

    #[test]
    fn the_section_is_recognised_by_its_procedure() {
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("\"Mesh2MeshSolver\" \"Mesh2MeshSolver\"".into()));
        assert!(is_section(&p));
        p.insert("Procedure", Value::Str("\"SaveData\" \"SaveScalars\"".into()));
        assert!(!is_section(&p));
    }

    /// A component of a vector field reads and writes its own column.
    #[test]
    fn component_fields_are_strided() {
        use crate::variable::Variable;
        let mut store = VariableStore::new();
        let perm: Arc<[u32]> = Arc::from(vec![1u32, 0]);
        let v = Variable::new("flow", FieldKind::Nodal, 2, Some(perm), vec![1.0, 2.0, 3.0, 4.0]);
        store.add_with_components(v, &["u".to_string(), "w".to_string()]).unwrap();
        let f = field_of(&store, "w").unwrap();
        assert_eq!(f.values, vec![2.0, 4.0]);
        assert_eq!(f.perm, Some(vec![1, 0]));
        assert!(field_of(&store, "flow").is_none());
        let mut g = f.clone();
        g.values = vec![7.0, 8.0];
        store_field(&mut store, "w", &g);
        assert_eq!(store.get("flow").unwrap().values, vec![1.0, 7.0, 3.0, 8.0]);
    }
}
