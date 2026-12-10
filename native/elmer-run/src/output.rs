//! VTU output with `ResultOutputSolver` semantics (`VtuOutputSolver.F90`)
//! as a scheduled solver: every `ResultOutputSolver` section with VTU
//! format, including the `Post File = "*.vtu"` auto-solver
//! (ElmerSolver.F90 `AddVtuOutputSolverHack`, which `elmer-sif` usually has
//! already appended), becomes a [`VtuSolver`] in its slot, so
//! `elmer-solver` visits it as its `Exec Solver` says (always, after
//! saving, each output step of a transient run). Each visit writes one
//! piece with `elmer-vtu`, numbered as `VtuOutputSolver` numbers them.

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use elmer_core::{ElemId, ElementRef, FieldKind, FieldRef, FieldSource, MeshView, ParamMap, Params};
use elmer_solver::{
    solver::procedure_of,
    variable::{Snapshot, VarHandle, VarId, VariableStore},
    Model, Simulation, Solver, SolverCtx, SolverError,
};
use elmer_vtu::{post_file_solver, FileIndexer, GeometryIds, MaskHits, VtuNaming, VtuOptions};

/// One VTU output section, checked and with its directory resolved.
#[derive(Clone, Debug)]
pub struct VtuOutput {
    /// Index of the section in `Model::solvers` (solver id - 1).
    pub index: usize,
    opts: VtuOptions,
    dir: PathBuf,
    /// `Reference Values` (first column): the visit's norm is then
    /// `AscBinCompareNorm` of the written piece against them.
    reference: Option<[f64; 6]>,
    /// `Eigen Analysis` / `Constraint Modes Analysis` of the section: one
    /// piece per eigen or constraint mode ([`VtuSolver::write_mode_files`]).
    mode_files: bool,
    /// `EigenVectorMode` (VtuOutputSolver.F90:525-542) of the mode files:
    /// 0 `re`, 1 `im`, 2 `abs`, 3 `complex` (the real part under the field
    /// name, then the imaginary part under `<name> Im`).
    eigen_mode: u8,
    /// Without `Scalar Field n` / `Vector Field n`: `(Enforce Vectors,
    /// dim)`, and the field list is made again at every write from the
    /// variables that exist then, as VtuOutputSolver does (a solver may add
    /// one during the run, `Extruded Coordinate` say).
    auto_fields: Option<(bool, usize)>,
    /// The last part of the mesh's name (`Mesh % Name` after its last `/`),
    /// which prefixes the files when other meshes are written too.
    mesh_name: String,
    /// Whether the directory is an `Output Directory` rather than the
    /// mesh's own.
    given_dir: bool,
}

/// A ResultOutputSolver section that writes STL only.
pub fn is_stl_output(params: &ParamMap) -> bool {
    let vtu = params.logical("vtu format") == Some(true)
        || params.string("output format").is_some_and(|f| f.eq_ignore_ascii_case("vtu"));
    let stl = params.logical("stl format") == Some(true)
        || params.string("output format").is_some_and(|f| f.eq_ignore_ascii_case("stl"));
    is_result_output(params) && stl && !vtu
}

pub fn is_result_output(params: &ParamMap) -> bool {
    procedure_of(params).is_some_and(|(lib, entry)| {
        lib.eq_ignore_ascii_case("resultoutputsolve") && entry.eq_ignore_ascii_case("resultoutputsolver")
    })
}

/// Finds the model's VTU outputs: a Simulation `Post File` is first turned
/// into an appended `ResultOutputSolver` section (and removed, as Fortran's
/// `ListRemove` does); then every `ResultOutputSolver` section is checked.
/// `mesh_dir` is the default output directory (`SolverOutputDirectory(...,
/// UseMeshDir = .TRUE.)`), `case_dir` the base of a relative `Output
/// Directory`. `parallel` is whether the run has several ranks. Refuses
/// what the composition cannot write correctly, before any side effect.
pub fn prepare_vtu_output(
    model: &mut Model,
    case_dir: &Path,
    mesh_dir: &Path,
    parallel: bool,
) -> Result<Vec<VtuOutput>, SolverError> {
    if let Some(post) = model.simulation.string("post file").map(str::to_string) {
        match post_file_solver(&model.simulation, &model.solvers) {
            Some(params) => model.solvers.push(params),
            None if post.contains(".vtu") => {} // A VTU ResultOutputSolver already exists.
            None => return Err(SolverError::Unsupported(format!("Post File = {post} (only .vtu is composed)"))),
        }
        model.simulation.0.remove("post file");
    }
    let mut outputs = Vec::new();
    for (index, params) in model.solvers.iter().enumerate() {
        if !is_result_output(params) {
            continue;
        }
        let id = index + 1;
        if params.string("exec solver").is_some_and(|e| e.eq_ignore_ascii_case("never")) {
            continue;
        }
        let vtu = params.logical("vtu format") == Some(true)
            || params.string("output format").is_some_and(|f| f.eq_ignore_ascii_case("vtu"));
        let stl = params.logical("stl format") == Some(true)
            || params.string("output format").is_some_and(|f| f.eq_ignore_ascii_case("stl"));
        if stl && !vtu {
            // `SaveSTLSurface`, installed by the case ([`crate::stl`]).
            if parallel {
                return Err(SolverError::Unsupported(format!("Solver {id}: STL output in parallel")));
            }
            crate::stl::StlSolver::check(params)?;
            continue;
        }
        if !vtu {
            return Err(SolverError::Unsupported(format!("Solver {id}: ResultOutputSolver other than VTU")));
        }
        let mut opts = VtuOptions::from_params(params);
        opts.apply_simulation(&model.simulation);
        // ResultOutputSolver.F90:349: the solver's norm becomes
        // `AscBinCompareNorm(Reference Values)`, a pseudonorm of the written
        // data ([`asc_bin_sums`]), reproduced for one binary serial piece.
        let reference = match params.get("reference values") {
            None => None,
            Some(v) => match reference_values(v) {
                Some(r) if !opts.ascii && !parallel => Some(r),
                Some(_) => {
                    opts.unsupported.push("Reference Values with ASCII or parallel output".into());
                    None
                }
                None => {
                    opts.unsupported.push("Reference Values with fewer than 6 values".into());
                    None
                }
            },
        };
        // VtuOutputSolver.F90:561: each mode to its own file. `Ignore
        // Eigenmodes` turns it off (and the mode fields with it).
        let ignore_modes = params.logical("ignore eigenmodes") == Some(true);
        let mode_files = !ignore_modes
            && (params.logical("eigen analysis") == Some(true) || params.logical("constraint modes analysis") == Some(true));
        if mode_files || ignore_modes {
            opts.unsupported.retain(|u| u != "eigen analysis" && u != "constraint modes analysis");
        }
        if mode_files && reference.is_some() {
            opts.unsupported.push("eigen or constraint mode files with Reference Values".into());
        }
        // VtuOutputSolver.F90:525-542: `Eigen Vector Component` when there
        // are modes (`MaxModes > 0`).
        let mut eigen_mode = 0;
        if !ignore_modes && max_modes(model, params) > 0 {
            if let Some(c) = params.string("eigen vector component") {
                eigen_mode = match c.trim() {
                    "re" => 0,
                    "im" => 1,
                    "abs" => 2,
                    "complex" => 3,
                    other => {
                        return Err(SolverError::Fatal {
                            caller: "VtuOutputSolver".into(),
                            msg: format!("Invalid value for >Eigen System Mode< :{other}"),
                        })
                    }
                };
            }
        }
        // The complement of a mode field keeps its ordinary values in a
        // mode file ([`ModeVariables`]); with another component it would be
        // `PickComplex` of the complement's eigenvectors (:1280-1309).
        if eigen_mode != 0
            && opts.scalar_complements.iter().chain(&opts.vector_complements).any(Option::is_some)
        {
            opts.unsupported.push("Scalar/Vector Field Complement with Eigen Vector Component other than re".into());
        }
        // VtuOutputSolver.F90:652: the `.pvd` collections, serially and
        // without the pseudonorm or Lagrange points.
        if (opts.time_collection || opts.part_collection)
            && (parallel || mode_files || opts.lagrange_degree > 0 || params.get("reference values").is_some())
        {
            opts.unsupported.push("vtu time/part collection (.pvd) in parallel, with mode files, Lagrange points or Reference Values".into());
        }
        if opts.lagrange_degree > 0 {
            // The displaced-coordinate, discontinuous and mode paths are not
            // ported with Lagrange points.
            if opts.discontinuous_galerkin || opts.discontinuous_bodies || mode_files || parallel || opts.fixed_mesh {
                opts.unsupported.push(
                    "lagrange element degree with discontinuous, mode-file, fixed-mesh or parallel output".into(),
                );
            }
        }
        if !opts.unsupported.is_empty() {
            return Err(SolverError::Unsupported(format!("Solver {id}: VTU output: {}", opts.unsupported.join(", "))));
        }
        if opts.output_file_name.contains('/') {
            return Err(SolverError::Unsupported(format!("Solver {id}: a directory in the VTU output file name")));
        }
        if opts.save_geometry_ids || opts.part_collection {
            opts = opts.with_geometry(geometry(model));
        }
        opts.mask_hits = mask_hits(model, &opts.mask_names);
        let given = params.string("output directory").or_else(|| model.simulation.string("output directory"));
        let given_dir = given.is_some();
        let mesh_name = mesh_dir.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let dir = match given {
            Some(d) => case_dir.join(d),
            // An output on a solver mesh writes into that mesh's directory.
            None => match params.string("mesh") {
                Some(m) => mesh_dir.parent().unwrap_or(case_dir).join(elmer_solver::multimesh::solver_mesh_name(m).unwrap_or(m.trim())),
                None => mesh_dir.to_path_buf(),
            },
        };
        outputs.push(VtuOutput { index, opts, dir, reference, mode_files, eigen_mode, auto_fields: None, mesh_name, given_dir });
    }
    Ok(outputs)
}

/// Body and BC facts for `GeometryIds`. The writer sees [`MappedTags`], so
/// BC `i` has tag `i` (`Model % BCs(i) % Tag = i`, ModelDescription.F90:658).
fn geometry(model: &Model) -> GeometryIds {
    let ids = |secs: &[ParamMap]| secs.iter().map(|s| s.integer("geometry id")).collect();
    let names = |secs: &[ParamMap]| secs.iter().map(|s| s.string("name").map(str::to_string)).collect();
    GeometryIds {
        n_bodies: model.bodies.len(),
        bc_tags: (1..=model.boundary_conditions.len() as i32).collect(),
        body_geometry_id: ids(&model.bodies),
        bc_geometry_id: ids(&model.boundary_conditions),
        body_names: names(&model.bodies),
        bc_names: names(&model.boundary_conditions),
    }
}

/// What each `Mask Name` selects (GenerateSaveMask, SaveUtils.F90:494-512):
/// a body whose body force, else whose equation, has the keyword true; a
/// boundary condition that has it true.
fn mask_hits(model: &Model, names: &[Option<String>; 3]) -> Vec<MaskHits> {
    let mut out: Vec<MaskHits> = Vec::new();
    for name in names.iter().flatten() {
        if out.iter().any(|h| &h.name == name) {
            continue;
        }
        let linked = |body: &ParamMap, link: &str, sections: &[ParamMap]| {
            body.integer(link)
                .and_then(|k| usize::try_from(k).ok()?.checked_sub(1))
                .and_then(|k| sections.get(k))
                .is_some_and(|s| s.logical(name) == Some(true))
        };
        let body = model
            .bodies
            .iter()
            .map(|b| linked(b, "body force", &model.body_forces) || linked(b, "equation", &model.equations))
            .collect();
        let bc = model.boundary_conditions.iter().map(|b| b.logical(name) == Some(true)).collect();
        out.push(MaskHits { name: name.clone(), body, bc });
    }
    out
}

/// The mesh as Fortran's writers see it after `MapBodiesAndBCs`
/// (MeshLoad.F90:330-455): a boundary element's tag is the BC that targets
/// it, or 0 when none does; a bulk element's tag is its body. The solver
/// keeps the file tags and maps them on lookup, so only the writer needs
/// this view.
pub(crate) struct MappedTags<'a> {
    mesh: &'a dyn MeshView,
    model: &'a Model,
}

impl<'a> MappedTags<'a> {
    pub(crate) fn new(mesh: &'a dyn MeshView, model: &'a Model) -> Self {
        MappedTags { mesh, model }
    }
}

impl MeshView for MappedTags<'_> {
    fn dim(&self) -> usize {
        self.mesh.dim()
    }
    fn n_nodes(&self) -> usize {
        self.mesh.n_nodes()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.mesh.coord(node)
    }
    fn n_bulk(&self) -> usize {
        self.mesh.n_bulk()
    }
    fn n_boundary(&self) -> usize {
        self.mesh.n_boundary()
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let mut el = self.mesh.element(e);
        el.tag = if (e.0 as usize) < self.mesh.n_bulk() {
            self.model.body_of_tag(el.tag).map_or(el.tag, |b| b as i32)
        } else {
            self.model.bc_of_tag(el.tag).map_or(0, |b| b as i32)
        };
        el
    }
    fn element_edges(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_edges(e)
    }
    fn element_faces(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_faces(e)
    }
}

impl VtuOutput {
    /// A parallel run's halo: which elements belong to another partition
    /// (`PartIndex /= myPE`), for `Skip Halo Elements` / `Save Halo Elements
    /// Only` (SaveUtils.F90:465-497). Not called serially, where both are
    /// off.
    pub fn set_partition_halo(&mut self, halo: std::sync::Arc<[bool]>) {
        self.opts.partition_halo = Some(halo);
    }

    /// `CreateListForSaving` (Lists.F90:10031) when the section names no
    /// `Scalar Field 1` / `Vector Field 1`: every output variable of the
    /// mesh's variable list ([`ElmerVariables`]) in order. Multi-dof
    /// variables are saved through their components; components that make
    /// up a `dim`- or 3-vector (`velocity 1..3`) become one vector field.
    /// `Displacement` and `Mesh Update` are vectors, and `Mesh Update`
    /// becomes the complement of `Displacement` ([`apply_saving`]). Call
    /// after `Simulation::setup`, before the run; `dim` is the mesh
    /// dimension (`Mesh % MeshDim`).
    pub fn select_fields(&mut self, sim: &Simulation, dim: usize) -> Result<(), SolverError> {
        if !self.opts.scalar_fields.is_empty() || !self.opts.vector_fields.is_empty() {
            return Ok(());
        }
        let enforce_vectors = sim.model.solvers[self.index].logical("enforce vectors").unwrap_or(true);
        // The fields of this output's mesh (a solver mesh's own list).
        let store = match sim.slots.iter().position(|s| s.id == self.index + 1) {
            Some(ix) => sim.slot_vars(ix),
            None => &sim.vars,
        };
        let saving = fields_for_saving(store, enforce_vectors, dim)?;
        apply_saving(&mut self.opts, saving, &sim.model.solvers[self.index]);
        self.auto_fields = Some((enforce_vectors, dim));
        Ok(())
    }

    /// The solver to install in this output's slot; it appends each file it
    /// writes to `written`.
    pub fn into_solver(self, written: Arc<Mutex<Vec<PathBuf>>>) -> VtuSolver {
        VtuSolver { out: self, indexer: FileIndexer::new(), written, part: 0, parts: 1, pvd: Vec::new() }
    }
}

/// `VtuOutputSolver` for one section: one `.vtu` piece per visit.
pub struct VtuSolver {
    out: VtuOutput,
    indexer: FileIndexer,
    written: Arc<Mutex<Vec<PathBuf>>>,
    /// This rank and the number of ranks writing pieces (`Part`, `ParEnv % PEs`).
    part: usize,
    parts: usize,
    /// The `DataSet`s of the `.pvd` so far (`WritePvdFile`'s saved lines).
    pvd: Vec<elmer_vtu::PvdEntry>,
}

impl VtuSolver {
    /// The pieces of rank `part` of `parts` ranks that each hold a whole
    /// mesh (`Single Mesh`): `<base>_<np>np<part+1>.vtu`, and rank 0 also
    /// writes the `.pvtu` listing every piece (`WritePvtuFile` with all
    /// partitions active). One rank keeps the serial names.
    pub fn in_job(mut self, part: usize, parts: usize) -> Self {
        self.part = part;
        self.parts = parts;
        self
    }

    /// `Vtu Time Collection` / `Vtu Part Collection` (VtuOutputSolver.F90:
    /// 446-680): one `.vtu` per group (each body, then each BC, named after
    /// its `Name`, else `Body<i>` / `BC<i>`; only the time collection's one
    /// group 0 without parts), none for a group without nodes, and after
    /// each written file a `DataSet` in `<base>.pvd`, which keeps the lines
    /// of every visit.
    fn write_collection(
        &mut self,
        ctx: &SolverCtx<'_>,
        mesh: &dyn MeshView,
        variables: &dyn FieldSource,
        opts: &VtuOptions,
        naming: &VtuNaming,
        index: i32,
    ) -> Result<(), SolverError> {
        let model = &ctx.sim.model;
        let groups: Vec<usize> =
            if opts.part_collection { (1..=model.bodies.len() + model.boundary_conditions.len()).collect() } else { vec![0] };
        let time = ctx.sim.vars.scalar("time").unwrap_or(0.0);
        let dt = ctx.sim.vars.scalar("timestep size").unwrap_or(0.0);
        let pvd = self.out.dir.join(format!("{}.pvd", opts.output_file_name));
        for g in groups {
            let mut naming = naming.clone();
            if g > 0 {
                let nb = model.bodies.len();
                naming.group_name = Some(if g <= nb {
                    model.bodies[g - 1].string("name").map_or_else(|| format!("Body{g}"), |n| n.trim().to_string())
                } else {
                    model.boundary_conditions[g - nb - 1].string("name").map_or_else(|| format!("BC{}", g - nb), |n| n.trim().to_string())
                });
            }
            let group = (g > 0).then_some(g);
            let Some(bytes) = elmer_vtu::render_vtu(mesh, variables, opts, group)? else { continue };
            let path = self.out.dir.join(naming.file_name(&opts.output_file_name, ".vtu", index, None, false));
            std::fs::write(&path, &bytes)?;
            self.written.lock().unwrap().push(path);
            self.pvd.push(elmer_vtu::PvdEntry {
                timestep: elmer_vtu::pvd_time(time, dt, opts),
                group: g,
                file: naming.file_name(&opts.output_file_name, ".vtu", index, None, true),
            });
            elmer_vtu::write_pvd(&pvd, &self.pvd)?;
        }
        if !self.pvd.is_empty() {
            let mut w = self.written.lock().unwrap();
            if !w.contains(&pvd) {
                w.push(pvd);
            }
        }
        Ok(())
    }
}

/// The kind of the variable a saved field name stands for (`name` or
/// `name 1`): the variable itself or, for a component name such as
/// `magnetic flux density re e 1`, the variable it belongs to.
fn saved_kind(store: &elmer_solver::VariableStore, name: &str) -> Option<FieldKind> {
    let h = store.resolve(name).or_else(|| store.resolve(&format!("{name} 1")))?;
    let id = match h {
        elmer_solver::VarHandle::Primary(id) => id,
        elmer_solver::VarHandle::Component { parent, .. } => parent,
    };
    Some(store.by_id(id).kind)
}

/// VtuOutputSolver.F90:312-330 for `Discontinuous Galerkin` / `Discontinuous
/// Bodies`: without a DG or integration-point field among the saved names
/// (`CheckAnyDGField`, exact names or `name 1`) nothing changes; otherwise
/// the mesh's DG indexes are made if no DG variable made them
/// (`CheckAndCreateDGIndexes`), `Average Within Materials` (default true)
/// replaces each scalar DG field by its body-wise nodal means once
/// (`AverageBodyFields`), and the writer gets the DG indexes.
fn prepare_discontinuous(ctx: &mut SolverCtx<'_>, opts: &mut VtuOptions) -> Result<(), SolverError> {
    if !(opts.discontinuous_galerkin || opts.discontinuous_bodies) {
        // A DG field is then cell data, the element mean of its DG values
        // (VtuOutputSolver.F90:1443-1447, 1629-1655): the writer needs the
        // mesh's DG indexes.
        let store = &ctx.sim.vars;
        let dg_field = opts
            .scalar_fields
            .iter()
            .chain(&opts.vector_fields)
            .any(|name| saved_kind(store, name) == Some(FieldKind::Dg));
        if dg_field {
            let index = ctx.sim.ensure_dg_indexes(ctx.mesh).index.clone();
            opts.dg_layout = Some(Arc::new(elmer_vtu::DgLayout { index }));
        }
        return Ok(());
    }
    let store = &ctx.sim.vars;
    let any = opts
        .scalar_fields
        .iter()
        .chain(&opts.vector_fields)
        .any(|name| matches!(saved_kind(store, name), Some(FieldKind::Dg | FieldKind::Ip)));
    if !any {
        ctx.info("VtuOutputSolver", "No DG or IP fields, omitting discontinuity creation!", 6);
        opts.discontinuous_galerkin = false;
        opts.discontinuous_bodies = false;
        return Ok(());
    }
    let index = ctx.sim.ensure_dg_indexes(ctx.mesh).index.clone();
    if opts.average_within_materials {
        let n = ctx.sim.average_body_fields(ctx.mesh)?;
        ctx.info("AverageBodyFields", &format!("Reduced {n} elemental fields"), 7);
    }
    opts.dg_layout = Some(Arc::new(elmer_vtu::DgLayout { index }));
    Ok(())
}

/// `MaxModes` of VtuOutputSolver (F90:506-528): the section's `Number of
/// EigenModes`, else its `Eigen System Values`, else the largest `Eigen System Values` / `Harmonic System
/// Values` (or `Scanning Loops` with `Save Scanning Modes`) of any solver.
fn max_modes(model: &Model, p: &ParamMap) -> usize {
    if let Some(n) = p.integer("number of eigenmodes").or_else(|| p.integer("eigen system values")) {
        return n.max(0) as usize;
    }
    let mut m = 0;
    for s in &model.solvers {
        m = m.max(s.integer("eigen system values").unwrap_or(0));
        m = m.max(s.integer("harmonic system values").unwrap_or(0));
        if s.logical("save scanning modes") == Some(true) {
            m = m.max(s.integer("scanning loops").unwrap_or(0));
        }
    }
    m.max(0) as usize
}

/// `MaxModes2`: the largest `NumberOfConstraintModes` of a solver variable.
fn max_constraint_modes(sim: &Simulation) -> usize {
    sim.slots
        .iter()
        .filter_map(|s| s.variable)
        .map(|id| sim.vars.by_id(id).constraint_modes.len())
        .max()
        .unwrap_or(0)
}

/// The primary variable a `Scalar Field` / `Vector Field` name saves.
fn field_variable(store: &VariableStore, name: &str) -> Option<VarId> {
    let of = |h: VarHandle| match h {
        VarHandle::Primary(id) => id,
        VarHandle::Component { parent, .. } => parent,
    };
    store.resolve(name).or_else(|| store.resolve(&format!("{name} 1"))).map(of)
}

impl VtuSolver {
    /// `Eigen Analysis` / `Constraint Modes Analysis` output
    /// (VtuOutputSolver.F90:561, :1028-1062): `FileIndex` 1 to `MaxModes`
    /// holds eigenmode `FileIndex` of each saved variable that has
    /// eigenvectors, the following `MaxModes2` files constraint mode
    /// `FileIndex - MaxModes` of each one that has constraint modes, under
    /// the variable's own name. A variable without such a mode is not in
    /// that file; one with too few is left out with Elmer's warning.
    fn write_mode_files(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        const CALLER: &str = "VtuOutputSolver";
        ctx.info(CALLER, "Saving each mode to different file", 4);
        let params = &ctx.sim.model.solvers[self.out.index];
        let mm = max_modes(&ctx.sim.model, params);
        let mm2 = max_constraint_modes(ctx.sim);
        let opts = &self.out.opts;
        let naming =
            VtuNaming { pes: self.parts, no_fileindex: opts.no_fileindex, parallel_base: opts.partition_numbering, ..VtuNaming::default() };
        std::fs::create_dir_all(&self.out.dir)?;
        let store = &ctx.sim.vars;
        let mut warnings = Vec::new();
        // `PickComplex(zval, EigenVectorMode+DoIm)` (:696-709); `ABS` is
        // the complex modulus.
        let pick = |re: f64, im: f64, mode: u8| match mode {
            0 | 3 => re,
            2 => re.hypot(im),
            _ => im,
        };
        let eigen_mode = self.out.eigen_mode;
        for file_index in 1..=mm + mm2 {
            let mut over: std::collections::HashMap<VarId, Vec<f64>> = std::collections::HashMap::new();
            let mut over_im: std::collections::HashMap<VarId, Vec<f64>> = std::collections::HashMap::new();
            let mut keep = |names: &[String]| -> Vec<String> {
                let mut kept = Vec::new();
                for name in names {
                    let Some(id) = field_variable(store, name) else { continue };
                    if let std::collections::hash_map::Entry::Vacant(slot) = over.entry(id) {
                        let v = store.by_id(id);
                        let (modes, ind, what): (Vec<Vec<f64>>, usize, &str) = if file_index <= mm {
                            if v.eigen_vectors.is_empty() {
                                continue;
                            }
                            let modes = v.eigen_vectors.iter().map(|m| m.iter().map(|z| pick(z.re, z.im, eigen_mode)).collect());
                            (modes.collect(), file_index, "eigenmodes")
                        } else {
                            if v.constraint_modes.is_empty() {
                                continue;
                            }
                            (v.constraint_modes.clone(), file_index - mm, "constraint modes")
                        };
                        if ind > modes.len() {
                            warnings.push(format!("Too few {what} ({ind},{}) in {name}", modes.len()));
                            continue;
                        }
                        slot.insert(modes[ind - 1].clone());
                        if file_index <= mm && eigen_mode == 3 {
                            over_im.insert(id, v.eigen_vectors[ind - 1].iter().map(|z| pick(z.re, z.im, 4)).collect());
                        }
                    }
                    kept.push(name.clone());
                    // :1376-1384: `complex` writes the field again with
                    // `DoIm = 1`, as `<name> Im`, right after the real part.
                    if over_im.contains_key(&id) {
                        kept.push(format!("{name} Im"));
                    }
                }
                kept
            };
            let mut fopts = opts.clone();
            fopts.scalar_fields = keep(&opts.scalar_fields);
            fopts.vector_fields = keep(&opts.vector_fields);
            let variables = ModeVariables::new(store, &over, &over_im);
            // VtuOutputSolver.F90:633-646: in parallel rank 0's .pvtu, then
            // each rank's piece.
            let part = if self.parts > 1 {
                if self.part == 0 {
                    let fi = file_index as i32;
                    let pvtu = self.out.dir.join(naming.file_name(&opts.output_file_name, ".pvtu", fi, None, false));
                    let pieces: Vec<String> =
                        (1..=self.parts).map(|p| naming.file_name(&opts.output_file_name, ".vtu", fi, Some(p), true)).collect();
                    elmer_vtu::write_pvtu(&pvtu, &variables, &fopts, &pieces)?;
                    self.written.lock().unwrap().push(pvtu);
                }
                Some(self.part + 1)
            } else {
                None
            };
            let path = self.out.dir.join(naming.file_name(&opts.output_file_name, ".vtu", file_index as i32, part, false));
            let mapped = MappedTags { mesh: ctx.mesh, model: &ctx.sim.model };
            elmer_vtu::write_vtu(&path, &mapped, &variables, &fopts)?;
            self.written.lock().unwrap().push(path);
        }
        for w in warnings {
            ctx.warn(CALLER, &w);
        }
        Ok(())
    }
}

impl VtuSolver {
    /// What this output cannot write as ResultOutputSolver would when the
    /// mesh list holds an isosurface mesh besides the main mesh (each mesh
    /// is written by its own `VtuOutputSolver` call, ResultOutputSolver.F90:
    /// 190-333): the mesh selection keywords, a solver mesh, the options
    /// ported for one mesh only, and a field list of the section's own.
    fn multi_mesh_refusal(&self, ctx: &SolverCtx<'_>) -> Option<String> {
        let params = &ctx.sim.model.solvers[self.out.index];
        for k in [
            "save all meshes",
            "save this mesh only",
            "save solver mesh index",
            "minimum mesh dimension",
            "maximum mesh dimension",
            "mesh name",
            "output mesh level",
            "mesh",
        ] {
            if params.get(k).is_some() {
                return Some(format!("'{k}'"));
            }
        }
        if ctx.sim.model.header.string("results directory").is_some_and(|d| !d.trim().is_empty()) {
            return Some("a Results Directory".into());
        }
        let o = &self.out.opts;
        if self.out.auto_fields.is_none() {
            return Some("Scalar Field / Vector Field lists of the section".into());
        }
        if self.out.mode_files || self.out.reference.is_some() {
            return Some("eigen or constraint mode files, or Reference Values".into());
        }
        if o.time_collection || o.part_collection || o.lagrange_degree > 0 || o.discontinuous_galerkin || o.discontinuous_bodies {
            return Some("time or part collections, Lagrange points or discontinuous output".into());
        }
        if o.mask_names.iter().any(Option::is_some) {
            return Some("a Mask Name".into());
        }
        None
    }

    /// `VtuOutputSolver` for each isosurface mesh after the main one
    /// (ResultOutputSolver.F90:190-333): `<mesh>_<Output File Name>` in the
    /// mesh's own directory (`SolverOutputDirectory(UseMeshDir)`, the
    /// mesh's name in the working directory) unless an `Output Directory`
    /// is given, the same file index, the fields `CreateListForSaving`
    /// makes of the mesh's variables (its interpolants; none on an empty
    /// mesh, whose dummies hold one value), no halo. In parallel partition 0
    /// writes the `.pvtu` of the partitions that have nodes (`WritePvtuFile`
    /// with `ActivePartition`), and a partition without nodes no piece.
    #[allow(clippy::too_many_arguments)]
    fn write_extra_meshes(
        &mut self,
        ctx: &SolverCtx<'_>,
        opts: &VtuOptions,
        base: &str,
        index: i32,
        naming: &VtuNaming,
        time: f64,
        step: usize,
    ) -> Result<(), SolverError> {
        for m in &ctx.sim.extra_meshes {
            let Some(g) = &m.geometry else { continue };
            let name = m.name.as_deref().unwrap_or_default();
            let short = name.rsplit('/').next().unwrap_or(name);
            let mut o = opts.clone();
            o.output_file_name = format!("{short}_{base}");
            o.partition_halo = None;
            o.scalar_fields = if m.n_nodes > 0 { m.fields.iter().map(|f| f.0.clone()).collect() } else { Vec::new() };
            o.scalar_complements = vec![None; o.scalar_fields.len()];
            o.vector_fields = Vec::new();
            o.vector_complements = Vec::new();
            let dir = if self.out.given_dir { self.out.dir.clone() } else { PathBuf::from(name) };
            std::fs::create_dir_all(&dir)?;
            let view = ExtraView(g);
            let fields = ExtraMeshFields { fields: &m.fields, n_nodes: m.n_nodes, time, step };
            let part = if self.parts > 1 {
                let mut active = vec![0.0; self.parts];
                active[self.part] = if m.n_nodes > 0 { 1.0 } else { 0.0 };
                ctx.comm.sum_f64(&mut active);
                if self.part == 0 {
                    let pvtu = dir.join(naming.file_name(&o.output_file_name, ".pvtu", index, None, false));
                    let pieces: Vec<String> = (1..=self.parts)
                        .filter(|&p| active[p - 1] > 0.0)
                        .map(|p| naming.file_name(&o.output_file_name, ".vtu", index, Some(p), true))
                        .collect();
                    elmer_vtu::write_pvtu(&pvtu, &fields, &o, &pieces)?;
                    self.written.lock().unwrap().push(pvtu);
                }
                Some(self.part + 1)
            } else {
                None
            };
            if let Some(bytes) = elmer_vtu::render_vtu(&view, &fields, &o, None)? {
                let path = dir.join(naming.file_name(&o.output_file_name, ".vtu", index, part, false));
                std::fs::write(&path, &bytes)?;
                self.written.lock().unwrap().push(path);
            }
        }
        Ok(())
    }
}

/// An isosurface mesh as the writer sees it: bulk elements only, their
/// `BodyId` as the tag.
struct ExtraView<'a>(&'a elmer_solver::cutfem::ExtraGeometry);

impl MeshView for ExtraView<'_> {
    fn dim(&self) -> usize {
        self.0.dim
    }
    fn n_nodes(&self) -> usize {
        self.0.coords.len()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.0.coords[node as usize]
    }
    fn n_bulk(&self) -> usize {
        self.0.elements.len()
    }
    fn n_boundary(&self) -> usize {
        0
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let i = e.0 as usize;
        ElementRef {
            etype: elmer_core::ElementType(self.0.etype),
            nodes: &self.0.elements[i],
            tag: self.0.body[i],
            parents: [None, None],
        }
    }
}

/// The nodal scalars of an isosurface mesh (its interpolants).
struct ExtraMeshFields<'a> {
    fields: &'a [(String, Vec<f64>, String)],
    n_nodes: usize,
    time: f64,
    step: usize,
}

impl FieldSource for ExtraMeshFields<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        if self.n_nodes == 0 {
            return Vec::new();
        }
        self.fields.iter().map(|(name, values, _)| FieldRef { name, kind: FieldKind::Nodal, dofs: 1, perm: None, values }).collect()
    }
    fn time(&self) -> f64 {
        self.time
    }
    fn step(&self) -> usize {
        self.step
    }
}

impl Solver for VtuSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        // The other meshes in the list (`Model % Meshes`) with nodes and
        // elements of their own: the isosurface meshes.
        let multi = ctx.sim.extra_meshes.iter().any(|m| m.geometry.is_some());
        if multi {
            if let Some(why) = self.multi_mesh_refusal(ctx) {
                return Err(SolverError::Unsupported(format!("VTU output of the main mesh and another (an isosurface mesh): {why}")));
            }
        }
        if self.out.mode_files {
            return self.write_mode_files(ctx);
        }
        // Without `Eigen Analysis`, Elmer adds `<name> EigenMode<i>` /
        // `ConstraintMode<i>` arrays to the one piece. Written here: the
        // constraint modes of a frozen variable ([`frozen_mode_fields`]) and
        // the eigenmodes ([`eigen_mode_fields`]).
        let frozen = frozen_variables(ctx.sim);
        let ignore_modes = ctx.sim.model.solvers[self.out.index].logical("ignore eigenmodes").unwrap_or(false);
        let mm = if ignore_modes { 0 } else { max_modes(&ctx.sim.model, &ctx.sim.model.solvers[self.out.index]) };
        if !ignore_modes {
            let has_modes =
                ctx.sim.vars.iter().any(|(id, v)| v.output && !v.constraint_modes.is_empty() && !frozen.contains(&id));
            if has_modes {
                return Err(SolverError::Unsupported(
                    "VTU output: constraint modes as extra fields of one piece (no Eigen Analysis in the output section)".into(),
                ));
            }
        }
        let mut owned = self.out.opts.clone();
        if let Some((enforce_vectors, dim)) = self.out.auto_fields {
            let saving = fields_for_saving(&ctx.sim.vars, enforce_vectors, dim)?;
            apply_saving(&mut owned, saving, &ctx.sim.model.solvers[self.out.index]);
        }
        // VtuOutputSolver.F90:435: a time collection needs the file index
        // and a transient run.
        if owned.time_collection {
            if owned.no_fileindex {
                ctx.warn("VtuOutputSolver", "Vtu time collection cannot work without file indexes");
                owned.no_fileindex = false;
            }
            if !transient {
                ctx.warn("VtuOutputSolver", "Vtu time collection requires a transient simulation!");
                owned.time_collection = false;
            }
        }
        prepare_discontinuous(ctx, &mut owned)?;
        let mut mode_fields =
            eigen_mode_fields(ctx.sim, mm, self.out.eigen_mode, &ctx.sim.model.solvers[self.out.index], &mut owned)?;
        mode_fields.extend(frozen_mode_fields(ctx.sim, &frozen, &ctx.sim.model.solvers[self.out.index], &mut owned)?);
        // VtuOutputSolver.F90:409-417: with more than one mesh to write
        // (`Number of Output Meshes`) each file name starts with its mesh's.
        let base = owned.output_file_name.clone();
        if multi {
            owned.output_file_name = format!("{}_{base}", self.out.mesh_name);
        }
        let opts = &owned;
        let index = self.indexer.advance(opts);
        let naming = VtuNaming {
            pes: self.parts,
            no_fileindex: opts.no_fileindex,
            parallel_base: opts.partition_numbering,
            ..VtuNaming::default()
        };
        std::fs::create_dir_all(&self.out.dir)?;
        let plain = ElmerVariables::new(&ctx.sim.vars);
        // VtuOutputSolver.F90:965: integration-point fields of a
        // discontinuous write as DG fields (`Ip2DgSwapper`).
        let ip_dg = if opts.dg_layout.is_some() { ip_fields_as_dg(ctx, opts)? } else { Vec::new() };
        let swapped = IpAsDg { inner: &plain, over: ip_dg };
        let with_modes = ExtraFields { inner: &swapped, extra: mode_fields };
        let variables = &with_modes;
        let part = if self.parts > 1 {
            // VtuOutputSolver.F90:622-627 then :633: the .pvtu first.
            if self.part == 0 {
                let pvtu = self.out.dir.join(naming.file_name(&opts.output_file_name, ".pvtu", index, None, false));
                let pieces: Vec<String> =
                    (1..=self.parts).map(|p| naming.file_name(&opts.output_file_name, ".vtu", index, Some(p), true)).collect();
                elmer_vtu::write_pvtu(&pvtu, variables, opts, &pieces)?;
                self.written.lock().unwrap().push(pvtu);
            }
            Some(self.part + 1)
        } else {
            None
        };
        let name = naming.file_name(&opts.output_file_name, ".vtu", index, part, false);
        let path = self.out.dir.join(name);
        let mapped = MappedTags { mesh: ctx.mesh, model: &ctx.sim.model };
        let lagrange = if opts.lagrange_degree > 0 {
            Some(crate::lagrange::build(ctx.sim, &mapped, &ctx.sim.vars, variables, opts)?)
        } else {
            None
        };
        let (mapped, variables): (&dyn MeshView, &dyn FieldSource) = match &lagrange {
            Some((m, f)) => (m, f),
            None => (&mapped, variables),
        };
        if opts.time_collection || opts.part_collection {
            return self.write_collection(ctx, mapped, variables, opts, &naming, index);
        }
        let Some(reference) = self.out.reference else {
            elmer_vtu::write_vtu(&path, mapped, variables, opts)?;
            self.written.lock().unwrap().push(path);
            if multi {
                let (time, step) = (variables.time(), variables.step());
                self.write_extra_meshes(ctx, opts, &base, index, &naming, time, step)?;
            }
            return Ok(());
        };
        // `AscBinInitNorm` at each visit, then the sums of what this visit
        // writes (no file when nothing is selected: all sums zero).
        let mut sums = [0.0; 6];
        if let Some(bytes) = elmer_vtu::render_vtu(mapped, variables, opts, None)? {
            std::fs::write(&path, &bytes)?;
            self.written.lock().unwrap().push(path);
            let params = &ctx.sim.model.solvers[self.out.index];
            let buffer = match params.integer("binary output buffer size") {
                Some(b) if b > 0 => b as usize,
                _ => ctx.mesh.n_nodes().max(1000),
            };
            sums = asc_bin_sums(&bytes, buffer)
                .ok_or_else(|| SolverError::fatal("ResultOutputSolver", "written VTU piece is not binary appended"))?;
        }
        // `Solver % Variable % Norm = Nrm`: the Post File hack's
        // `vtu_internal_dummy`, or the null variable of a section without one.
        let nrm = asc_bin_compare_norm(&reference, &sums);
        let id = ctx.solver_id();
        if let Some(slot) = ctx.sim.slots.iter_mut().find(|s| s.id == id) {
            match slot.variable {
                Some(v) => ctx.sim.vars.by_id_mut(v).conv.norm = nrm,
                None => slot.null_norm = nrm,
            }
        }
        ctx.info("ResultOutputSolver", &format!("Calculate Pseudonorm:{}", elmer_solver::fortran_fmt::es(nrm, 15, 6)), 4);
        Ok(())
    }
}

/// The first column of `Reference Values` (`RefResults(:,1)`); `None` with
/// fewer than the six entries `AscBinCompareNorm` reads.
pub(crate) fn reference_values(v: &elmer_core::Value) -> Option<[f64; 6]> {
    let col: Vec<f64> = match v {
        elmer_core::Value::Real { cols, data, .. } => data.iter().step_by((*cols).max(1)).copied().collect(),
        elmer_core::Value::Integer(v) => v.iter().map(|&i| f64::from(i)).collect(),
        _ => return None,
    };
    col.get(..6)?.try_into().ok()
}

/// The `AscBinOutputUtils` checksums (GeneralUtils.F90:2810-3051) of one
/// binary VTU piece written by `elmer-vtu`, whose bytes are Fortran's:
/// `[scount, icount, rcount, ssum, isum, rsum]`. `buffer` is `BufferSize`
/// (`Binary Output Buffer Size`, else `MAX(1000, Mesh % NumberOfNodes)`).
///
/// * Strings: one `AscBinStrWrite` per XML line, except a `DataArray` tag,
///   which is two calls, three when it has both a `Name` and
///   `NumberOfComponents`; then `</AppendedData>`, `</VTKFile>` and the
///   empty `' '`. `ssum` is their length, every XML byte but the `_`.
/// * Data arrays go through a buffer of `buffer` values flushed when full
///   and at the end of each array: every integer flush adds one to `icount`
///   and its sum to `isum`; every real flush adds its count to `rcount` and
///   *sets* `rsum` to its sum (`Rsum = SUM(...)`), so `rsum` is the sum of
///   the last real flush.
///
/// `None` when `bytes` is not a binary appended piece.
pub fn asc_bin_sums(bytes: &[u8], buffer: usize) -> Option<[f64; 6]> {
    const HEAD: &[u8] = b"<AppendedData encoding=\"raw\">\n";
    let head = bytes.windows(HEAD.len()).position(|w| w == HEAD)?;
    let xml = std::str::from_utf8(&bytes[..head + HEAD.len()]).ok()?;
    let data = bytes.get(head + HEAD.len() + 1..)?;
    let attr = |tag: &str, key: &str| -> Option<String> {
        let at = tag.find(&format!(" {key}=\""))? + key.len() + 3;
        Some(tag[at..].split('"').next()?.to_string())
    };
    let buffer = buffer.max(1);
    let (mut scount, mut icount, mut rcount) = (0usize, 0usize, 0usize);
    let (mut isum, mut rsum) = (0i64, 0.0f64);
    for line in xml.split_inclusive('\n') {
        if !line.trim_start().starts_with("<DataArray") {
            scount += 1;
            continue;
        }
        scount += if line.contains(" Name=\"") && line.contains(" NumberOfComponents=\"") { 3 } else { 2 };
        let offset: usize = attr(line, "offset")?.parse().ok()?;
        let len = u32::from_le_bytes(data.get(offset..offset + 4)?.try_into().ok()?) as usize;
        let raw = data.get(offset + 4..offset + 4 + len)?;
        match attr(line, "type")?.as_str() {
            "Int32" => {
                for chunk in raw.chunks(4 * buffer) {
                    icount += 1;
                    isum += chunk.as_chunks::<4>().0.iter().map(|&b| i64::from(i32::from_le_bytes(b))).sum::<i64>();
                }
            }
            "Float64" => {
                for chunk in raw.chunks(8 * buffer) {
                    rcount += chunk.len() / 8;
                    rsum = chunk.as_chunks::<8>().0.iter().fold(0.0, |s, &b| s + f64::from_le_bytes(b));
                }
            }
            "Float32" => {
                for chunk in raw.chunks(4 * buffer) {
                    rcount += chunk.len() / 4;
                    rsum = f64::from(chunk.as_chunks::<4>().0.iter().fold(0.0f32, |s, &b| s + f32::from_le_bytes(b)));
                }
            }
            _ => return None,
        }
    }
    const TAIL: &str = "\n</AppendedData>\n</VTKFile>\n";
    scount += 3;
    let ssum = xml.len() + TAIL.len();
    Some([scount as f64, icount as f64, rcount as f64, ssum as f64, isum as f64, rsum])
}

/// `AscBinCompareNorm` (GeneralUtils.F90:3053): the mean over the six
/// checksums of `max(c, 1/c)` with `c` this over the reference (`1 + |this|`
/// where the reference is zero); one when they agree.
pub fn asc_bin_compare_norm(reference: &[f64; 6], this: &[f64; 6]) -> f64 {
    let mut norm = 0.0;
    for (&r, &t) in reference.iter().zip(this) {
        let c = if r.abs() > f64::EPSILON {
            let c = t / r;
            if t.abs() > f64::EPSILON {
                c.max(1.0 / c)
            } else {
                c
            }
        } else {
            1.0 + t.abs()
        };
        norm += c;
    }
    norm / 6.0
}

/// [`VtuOutput::select_fields`]'s lists: `Scalar Field n`, `Vector Field n`
/// and the `Vector Field n Complement`s it adds.
struct Saving {
    scalars: Vec<String>,
    vectors: Vec<String>,
    /// `(n - 1, name)` of each `Vector Field n Complement`.
    complements: Vec<(usize, String)>,
}

/// Sets `opts`' field lists to `saving`; the complements are the section's
/// own `<rank> Field n Complement` with `saving`'s added over them
/// (`ListAddString` into the section, Lists.F90:10228).
fn apply_saving(opts: &mut VtuOptions, saving: Saving, section: &ParamMap) {
    let given = |rank: &str, n: usize| section.string(&format!("{rank} field {n} complement")).map(str::to_string);
    opts.scalar_complements = (1..=saving.scalars.len()).map(|n| given("scalar", n)).collect();
    opts.vector_complements = (1..=saving.vectors.len()).map(|n| given("vector", n)).collect();
    for (i, name) in saving.complements {
        opts.vector_complements[i] = Some(name);
    }
    opts.scalar_fields = saving.scalars;
    opts.vector_fields = saving.vectors;
}

fn fields_for_saving(store: &VariableStore, enforce_vectors: bool, dim: usize) -> Result<Saving, SolverError> {
    let exists = |name: &str| store.resolve(name).is_some();
    let variables = ElmerVariables::new(store);
    let (mut scalars, mut vectors, mut complements) = (Vec::new(), Vec::new(), Vec::new());
    let fields = variables.fields();
    let displacement_v = fields.iter().any(|f| f.name == "displacement");
    for f in &fields {
        if f.kind == FieldKind::Global || f.values.len() == f.dofs {
            continue;
        }
        let (mut name, mut is_vector) = (f.name.to_string(), f.dofs > 1);
        let set = match f.name {
            "coordinate 1" | "coordinate 2" | "coordinate 3" => false,
            "mesh update 1" | "mesh update 2" | "mesh update 3" => false,
            "mesh update" => !exists("displacement"),
            // `Mesh Update` complements `Displacement` where it has no dofs.
            "displacement" => {
                if exists("mesh update") {
                    complements.push((vectors.len(), "mesh update".to_string()));
                }
                true
            }
            _ if f.dofs > 1 => false,
            _ => {
                let mut set = true;
                // A trailing component index: `velocity 2`.
                let index = f.name.rsplit_once(' ').filter(|(_, t)| t.bytes().all(|b| b.is_ascii_digit()));
                let comp = index.and_then(|(_, t)| t.parse::<usize>().ok()).unwrap_or(0);
                let base = index.map_or(f.name, |(b, _)| b);
                let parent = index.and_then(|(b, _)| store.resolve(b)).map(|_| store.get(base));
                if let Some(parent) = parent {
                    let dofs = parent.map_or(1, |v| v.dofs);
                    is_vector = dofs == dim || dofs == 3;
                    set = comp == 1 || !is_vector;
                } else if enforce_vectors && comp == 1 {
                    if exists(&format!("{base} {dim}")) {
                        is_vector = !exists(&format!("{base} 4"));
                    }
                } else if enforce_vectors && (comp == 2 || comp == 3) && exists(&format!("{base} 1")) {
                    set = exists(&format!("{base} 4"));
                    if !set && comp == 2 && dim == 3 {
                        set = !exists(&format!("{base} {dim}"));
                    }
                }
                if set && is_vector {
                    name = base.to_string();
                }
                set && !(name == "displacement" && displacement_v)
            }
        };
        if set {
            if is_vector {
                vectors.push(name);
            } else {
                scalars.push(name);
            }
        }
    }
    Ok(Saving { scalars, vectors, complements })
}


/// Elmer's `Mesh % Variables` list as the writer sees it: each output
/// variable followed by its components, which Elmer keeps as variables of
/// their own (`VariableAddVector`: `pot` and `temperature`, `potential` for
/// `POT[Temperature:1 Potential:1]`; `displacement 1..n` otherwise).
/// `elmer-solver` keeps components as aliases, so their values are copied
/// out of the parent here.
struct ElmerVariables<'a> {
    store: &'a VariableStore,
    /// `(name, parent, values)` of each component.
    components: Vec<(String, VarId, Vec<f64>)>,
}

impl<'a> ElmerVariables<'a> {
    fn new(store: &'a VariableStore) -> Self {
        let components = store
            .names_in_order()
            .into_iter()
            .filter_map(|(name, h)| match h {
                VarHandle::Component { parent, component } => {
                    let v = store.by_id(parent);
                    let values = v.values.iter().skip(component).step_by(v.dofs).copied().collect();
                    Some((name, parent, values))
                }
                VarHandle::Primary(_) => None,
            })
            .collect();
        ElmerVariables { store, components }
    }
}

/// [`ElmerVariables`] for one mode file: only the variables in `over`, with
/// the mode's values in place of their own (their components too).
struct ModeVariables<'a> {
    store: &'a VariableStore,
    over: &'a std::collections::HashMap<VarId, Vec<f64>>,
    components: Vec<(String, VarId, Vec<f64>)>,
    /// The `<name> Im` arrays of `Eigen Vector Component = complex`: the
    /// variable's own, then those of its components, the component `F k`
    /// as `F Im k` so that the field `F Im` finds it as `WriteVtuFile`
    /// finds `F` through `F 1`.
    im: Vec<(String, VarId, usize, Vec<f64>)>,
}

impl<'a> ModeVariables<'a> {
    fn new(
        store: &'a VariableStore,
        over: &'a std::collections::HashMap<VarId, Vec<f64>>,
        over_im: &std::collections::HashMap<VarId, Vec<f64>>,
    ) -> Self {
        let split = |vals: &[f64], dofs: usize, component: usize| -> Vec<f64> {
            vals.iter().skip(component).step_by(dofs).copied().collect()
        };
        let components = store
            .names_in_order()
            .into_iter()
            .filter_map(|(name, h)| match h {
                VarHandle::Component { parent, component } => {
                    let vals = over.get(&parent)?;
                    Some((name, parent, split(vals, store.by_id(parent).dofs, component)))
                }
                VarHandle::Primary(_) => None,
            })
            .collect();
        let mut im = Vec::new();
        for (name, h) in store.names_in_order() {
            match h {
                VarHandle::Primary(id) => {
                    if let Some(vals) = over_im.get(&id) {
                        im.push((format!("{name} Im"), id, store.by_id(id).dofs, vals.clone()));
                    }
                }
                VarHandle::Component { parent, component } => {
                    let Some(vals) = over_im.get(&parent) else { continue };
                    let im_name = match name.rsplit_once(' ') {
                        Some((base, k)) if matches!(k, "1" | "2" | "3") => format!("{base} Im {k}"),
                        _ => format!("{name} Im"),
                    };
                    im.push((im_name, parent, 1, split(vals, store.by_id(parent).dofs, component)));
                }
            }
        }
        ModeVariables { store, over, components, im }
    }
}

impl FieldSource for ModeVariables<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        let mut out = Vec::new();
        for (id, v) in self.store.iter() {
            let Some(vals) = self.over.get(&id) else { continue };
            if !v.output {
                continue;
            }
            out.push(FieldRef { values: vals, ..v.field_ref() });
            out.extend(self.components.iter().filter(|(_, p, _)| *p == id).map(|(name, _, values)| FieldRef {
                name,
                kind: v.kind,
                dofs: 1,
                perm: v.perm.as_deref(),
                values,
            }));
            out.extend(self.im.iter().filter(|(_, p, _, _)| *p == id).map(|(name, _, dofs, values)| FieldRef {
                name,
                kind: v.kind,
                dofs: *dofs,
                perm: v.perm.as_deref(),
                values,
            }));
        }
        out
    }

    fn time(&self) -> f64 {
        Snapshot { store: self.store }.time()
    }

    fn step(&self) -> usize {
        Snapshot { store: self.store }.step()
    }
}

impl FieldSource for ElmerVariables<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        let mut out = Vec::new();
        for (id, v) in self.store.iter() {
            if !v.output {
                continue;
            }
            out.push(v.field_ref());
            out.extend(self.components.iter().filter(|(_, p, _)| *p == id).map(|(name, _, values)| FieldRef {
                name,
                kind: v.kind,
                dofs: 1,
                perm: v.perm.as_deref(),
                values,
            }));
        }
        out
    }

    fn time(&self) -> f64 {
        Snapshot { store: self.store }.time()
    }

    fn step(&self) -> usize {
        Snapshot { store: self.store }.step()
    }
}

/// `(name, dofs, perm over DG indexes, values)` of a swapped field.
type DgField = (String, usize, Vec<u32>, Vec<f64>);

/// The solver variables whose `Constraint Modes Analysis Frozen` keeps
/// their (zero) constraint modes (`Var % FrozenMode`).
fn frozen_variables(sim: &Simulation) -> Vec<VarId> {
    sim.slots
        .iter()
        .filter(|s| s.params.logical("constraint modes analysis frozen") == Some(true))
        .filter_map(|s| s.variable)
        .filter(|&id| !sim.vars.by_id(id).constraint_modes.is_empty())
        .collect()
}

/// VtuOutputSolver.F90:1068-1200 for a frozen variable: after its own
/// field (`iField0 = 0` with `FrozenMode`), `<field> ConstraintMode<i>` for
/// `i = 1..MIN(MaxModes2, NumberOfConstraintModes)` (`Active Constraint
/// Modes` refused), each inserted after the field's name in `opts` and
/// returned as an extra array on the variable's numbering.
fn frozen_mode_fields(
    sim: &Simulation,
    frozen: &[VarId],
    params: &ParamMap,
    opts: &mut VtuOptions,
) -> Result<Vec<DgField>, SolverError> {
    if frozen.is_empty() {
        return Ok(Vec::new());
    }
    if params.get("active constraint modes").is_some() {
        return Err(SolverError::Unsupported("VTU output: Active Constraint Modes".into()));
    }
    let max2 = max_constraint_modes(sim);
    let mut extra = Vec::new();
    for list in [&mut opts.scalar_fields, &mut opts.vector_fields] {
        let mut out = Vec::with_capacity(list.len());
        for name in list.drain(..) {
            let id = field_variable(&sim.vars, &name).filter(|id| frozen.contains(id));
            out.push(name.clone());
            let Some(id) = id else { continue };
            let v = sim.vars.by_id(id);
            if !name.trim().eq_ignore_ascii_case(&v.name) {
                return Err(SolverError::Unsupported(format!("VTU output: constraint modes of the component field {name}")));
            }
            let perm: Vec<u32> = match v.perm.as_deref() {
                Some(p) => p.to_vec(),
                None => (0..(v.values.len() / v.dofs.max(1)) as u32).collect(),
            };
            for (i, mode) in v.constraint_modes.iter().take(max2).enumerate() {
                let mname = format!("{} ConstraintMode{}", name.trim(), i + 1);
                out.push(mname.clone());
                extra.push((mname, v.dofs, perm.clone(), mode.clone()));
            }
        }
        *list = out;
    }
    Ok(extra)
}

/// The eigenmodes of a one-piece write (VtuOutputSolver.F90:1063-1068,
/// :1172-1199, :1287-1309): a listed field whose variable (or `name 1`
/// component) has eigenvectors is written as its first `min(MaxModes,
/// modes)` modes, `<name> EigenMode<i>` (`HarmonicMode<i>` for a solver
/// with `Harmonic System Values`), in place of its values (`iField0 = 1`),
/// each `PickComplex(zval, EigenVectorMode)`. The modes of a component
/// field are its strided slices of the parent's modes.
fn eigen_mode_fields(
    sim: &Simulation,
    mm: usize,
    eigen_mode: u8,
    params: &ParamMap,
    opts: &mut VtuOptions,
) -> Result<Vec<DgField>, SolverError> {
    if mm == 0 {
        return Ok(Vec::new());
    }
    let store = &sim.vars;
    let has_modes = |id: VarId| !store.by_id(id).eigen_vectors.is_empty();
    let parent_of = |h: VarHandle| match h {
        VarHandle::Primary(id) | VarHandle::Component { parent: id, .. } => id,
    };
    let any = opts
        .scalar_fields
        .iter()
        .chain(&opts.vector_fields)
        .any(|n| field_variable(store, n).is_some_and(has_modes));
    if !any {
        return Ok(Vec::new());
    }
    if params.get("active eigenmodes").is_some() {
        return Err(SolverError::Unsupported("VTU output: Active EigenModes in one piece".into()));
    }
    if eigen_mode == 3 {
        return Err(SolverError::Unsupported("VTU output: Eigen Vector Component = complex in one piece".into()));
    }
    if opts.scalar_complements.iter().chain(&opts.vector_complements).any(Option::is_some) {
        return Err(SolverError::Unsupported("VTU output: Scalar/Vector Field Complement with eigenmodes in one piece".into()));
    }
    let mut extra = Vec::new();
    for list in [&mut opts.scalar_fields, &mut opts.vector_fields] {
        let mut out = Vec::with_capacity(list.len());
        for name in list.drain(..) {
            // `name` itself, else its components `name 1..3`.
            let (handles, packed): (Vec<VarHandle>, bool) = match store.resolve(&name) {
                Some(h) => (vec![h], true),
                None => (
                    (1..=3).map_while(|k| store.resolve(&format!("{} {k}", name.trim()))).collect(),
                    false,
                ),
            };
            let Some(&first) = handles.first() else {
                out.push(name);
                continue;
            };
            let id = parent_of(first);
            if !has_modes(id) {
                out.push(name);
                continue;
            }
            let v = store.by_id(id);
            if v.kind != FieldKind::Nodal {
                return Err(SolverError::Unsupported(format!("VTU output: eigenmodes of the non-nodal field {name}")));
            }
            let harmonic = sim
                .slots
                .iter()
                .any(|s| s.variable == Some(id) && s.params.get("harmonic system values").is_some());
            let what = if harmonic { "HarmonicMode" } else { "EigenMode" };
            let perm: Vec<u32> = match v.perm.as_deref() {
                Some(p) => p.to_vec(),
                None => (0..(v.values.len() / v.dofs.max(1)) as u32).collect(),
            };
            let slice = |mode: &[f64], h: VarHandle| -> (usize, Vec<f64>) {
                match h {
                    VarHandle::Primary(_) => (v.dofs, mode.to_vec()),
                    VarHandle::Component { component, .. } => {
                        (1, mode.iter().skip(component).step_by(v.dofs.max(1)).copied().collect())
                    }
                }
            };
            // `PickComplex(zval, EigenVectorMode)`; `ABS` is the modulus.
            let modes: Vec<Vec<f64>> = v
                .eigen_vectors
                .iter()
                .take(mm)
                .map(|m| {
                    m.iter()
                        .map(|z| match eigen_mode {
                            0 => z.re,
                            2 => z.norm(),
                            _ => z.im,
                        })
                        .collect()
                })
                .collect();
            for (i, mode) in modes.iter().enumerate() {
                let mname = format!("{} {what}{}", name.trim(), i + 1);
                out.push(mname.clone());
                if packed {
                    let (dofs, vals) = slice(mode, first);
                    extra.push((mname, dofs, perm.clone(), vals));
                } else {
                    for (k, &h) in handles.iter().enumerate() {
                        if parent_of(h) != id {
                            return Err(SolverError::Unsupported(format!(
                                "VTU output: eigenmodes of the component field {name} over several variables"
                            )));
                        }
                        let (dofs, vals) = slice(mode, h);
                        extra.push((format!("{mname} {}", k + 1), dofs, perm.clone(), vals));
                    }
                }
            }
        }
        *list = out;
    }
    Ok(extra)
}

/// `inner`'s fields and nodal `extra` arrays.
struct ExtraFields<'a> {
    inner: &'a dyn FieldSource,
    extra: Vec<DgField>,
}

impl FieldSource for ExtraFields<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        let mut out = self.inner.fields();
        for (name, dofs, perm, values) in &self.extra {
            out.push(FieldRef { name, kind: FieldKind::Nodal, dofs: *dofs, perm: Some(perm), values });
        }
        out
    }
    fn time(&self) -> f64 {
        self.inner.time()
    }
    fn step(&self) -> usize {
        self.inner.step()
    }
}

/// A field source whose integration-point fields are replaced by their DG
/// projections, under their own and their components' names.
struct IpAsDg<'a> {
    inner: &'a dyn FieldSource,
    over: Vec<DgField>,
}

impl FieldSource for IpAsDg<'_> {
    fn fields(&self) -> Vec<FieldRef<'_>> {
        let mut out = Vec::new();
        for f in self.inner.fields() {
            match self.over.iter().find(|o| o.0.eq_ignore_ascii_case(f.name)) {
                Some((name, dofs, perm, values)) => out.push(FieldRef {
                    name,
                    kind: FieldKind::Dg,
                    dofs: *dofs,
                    perm: Some(perm),
                    values,
                }),
                None => out.push(f),
            }
        }
        out
    }
    fn time(&self) -> f64 {
        self.inner.time()
    }
    fn step(&self) -> usize {
        self.inner.step()
    }
}

/// `Ip2DgSwapper(Mesh, Var, TmpSolDg, Variable_on_nodes_on_elements)`
/// (SolverBasics.F90:9222) of every output integration-point variable and
/// its components: per bulk element with points, the nodal values of the
/// local L2 projection on `GaussPoints(Element, nip)` (`Ip2DgFieldInElement`,
/// solved with `LuSolve`), numbered over the elements' DG indexes in index
/// order.
fn ip_fields_as_dg(
    ctx: &SolverCtx<'_>,
    opts: &VtuOptions,
) -> Result<Vec<DgField>, SolverError> {
    // With `Discontinuous Bodies` CalculateBodyAverage follows the swap
    // (VtuOutputSolver.F90:979-980), but `TmpSolDg` keeps its DgAveraged from
    // the first call on (MeshBasics.F90:7560). Appended data is written in a
    // second pass (:2127), after another swap and no averaging, so the plain
    // projection is what the file gets. ASCII data is written in the first
    // pass, where the first field alone is averaged.
    if opts.discontinuous_bodies && opts.ascii && ctx.sim.vars.iter().any(|(_, v)| v.output && v.kind == FieldKind::Ip) {
        return Err(SolverError::Unsupported(
            "VTU output: integration-point fields with Discontinuous Bodies and Ascii Output (CalculateBodyAverage)".into(),
        ));
    }
    let Some(layout) = opts.dg_layout.as_ref() else { return Ok(Vec::new()) };
    let fe = ctx
        .sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature for Ip2DgSwapper (elmer-fe)".into()))?;
    let mesh = ctx.mesh;
    let nb = mesh.n_bulk();
    let axi = ctx
        .sim
        .model
        .simulation
        .string("coordinate system")
        .is_some_and(|c| matches!(elmer_core::normalize_key(c).as_str(), "axi symmetric" | "cylindric symmetric"));
    let mut out = Vec::new();
    for (id, v) in ctx.sim.vars.iter() {
        if !v.output || v.kind != FieldKind::Ip {
            continue;
        }
        let offs = v.perm.as_deref().ok_or_else(|| SolverError::fatal("Ip2DgSwapper", "IP field without a permutation"))?;
        let dofs = v.dofs.max(1);
        // TmpVar % Perm over the DG indexes of the elements with points.
        let size: usize = layout.index.iter().take(nb).map(|ix| ix.len()).sum::<usize>().max(1);
        let mut perm = vec![0u32; size.max(layout.index.iter().take(nb).flatten().map(|&d| d as usize + 1).max().unwrap_or(0))];
        for t in 0..nb {
            if offs[t + 1] > offs[t] {
                for &d in &layout.index[t] {
                    perm[d as usize] = 1;
                }
            }
        }
        let mut j = 0u32;
        for p in perm.iter_mut() {
            if *p != 0 {
                *p = j + 1;
                j += 1;
            }
        }
        let mut values = vec![0.0; j as usize * dofs];
        for t in 0..nb {
            let m = (offs[t + 1] - offs[t]) as usize;
            if m == 0 {
                continue;
            }
            let el = mesh.element(ElemId(t as u32));
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
            let fip = &v.values[dofs * offs[t] as usize..dofs * offs[t + 1] as usize];
            let fdg = elmer_solver::ip_to_dg_in_element(fe, el.etype, &xyz, fip, dofs, axi)?;
            for (k, load) in fdg.iter().enumerate() {
                for (i, &d) in layout.index[t].iter().enumerate() {
                    let s = perm[d as usize];
                    if s > 0 {
                        values[dofs * (s as usize - 1) + k] = load[i];
                    }
                }
            }
        }
        let perm0: Vec<u32> = perm.iter().map(|&p| if p == 0 { elmer_core::NO_DOF } else { p - 1 }).collect();
        let comps = ctx.sim.vars.component_names(id);
        for (c, name) in comps.iter().enumerate() {
            let cv: Vec<f64> = values.iter().skip(c).step_by(dofs).copied().collect();
            out.push((name.clone(), 1, perm0.clone(), cv));
        }
        out.push((v.name.clone(), dofs, perm0, values));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_solver::variable::Variable;

    fn nodal(name: &str, dofs: usize, values: Vec<f64>) -> Variable {
        Variable::new(name, FieldKind::Nodal, dofs, None, values)
    }

    /// `POT[Temperature:1 Potential:1]` is saved through its two named
    /// components; a 2-vector through `velocity 1` as one vector field.
    #[test]
    fn components_are_fields_and_vectors_are_merged() {
        let mut store = VariableStore::new();
        store
            .add_with_components(nodal("pot", 2, vec![1.0, 10.0, 2.0, 20.0]), &["temperature".into(), "potential".into()])
            .unwrap();
        store.add(nodal("velocity", 2, vec![0.0; 4])).unwrap();
        store.add(nodal("coordinate 1", 1, vec![0.0, 1.0])).unwrap();
        store.add(Variable::new("time", FieldKind::Global, 1, None, vec![0.0])).unwrap();

        let s = fields_for_saving(&store, true, 2).unwrap();
        assert_eq!(s.scalars, ["temperature", "potential"]);
        assert_eq!(s.vectors, ["velocity"]);

        let variables = ElmerVariables::new(&store);
        let fields = variables.fields();
        let potential = fields.iter().find(|f| f.name == "potential").unwrap();
        assert_eq!(potential.values, [10.0, 20.0]);
    }

    /// A mode file shows only the variables that have the mode, with the
    /// mode's values under the variable's and its components' own names.
    #[test]
    fn mode_files_show_the_mode_values_under_the_field_names() {
        let mut store = VariableStore::new();
        let pot = store
            .add_with_components(nodal("pot", 2, vec![1.0, 10.0, 2.0, 20.0]), &["temperature".into(), "potential".into()])
            .unwrap();
        store.add(nodal("other", 1, vec![7.0, 8.0])).unwrap();
        assert_eq!(field_variable(&store, "potential"), Some(pot));
        assert_eq!(field_variable(&store, "pot"), Some(pot));
        let over = std::collections::HashMap::from([(pot, vec![5.0, 50.0, 6.0, 60.0])]);
        let variables = ModeVariables::new(&store, &over, &std::collections::HashMap::new());
        let fields = variables.fields();
        let names: Vec<&str> = fields.iter().map(|f| f.name).collect();
        assert_eq!(names, ["pot", "temperature", "potential"]);
        assert_eq!(fields[0].values, [5.0, 50.0, 6.0, 60.0]);
        assert_eq!(fields[1].values, [5.0, 6.0]);
        assert_eq!(fields[2].values, [50.0, 60.0]);
    }

    /// `Eigen Vector Component = complex`: after the real part, the
    /// imaginary one as `<name> Im`, a component `F k` as `F Im k` so that
    /// `F Im` finds it through `F Im 1`.
    #[test]
    fn complex_mode_files_add_the_imaginary_parts() {
        let mut store = VariableStore::new();
        let e = store
            .add_with_components(nodal("e", 2, vec![1.0, 10.0, 2.0, 20.0]), &["e 1".into(), "e 2".into()])
            .unwrap();
        let over = std::collections::HashMap::from([(e, vec![5.0, 50.0, 6.0, 60.0])]);
        let over_im = std::collections::HashMap::from([(e, vec![-5.0, -50.0, -6.0, -60.0])]);
        let variables = ModeVariables::new(&store, &over, &over_im);
        let fields = variables.fields();
        let names: Vec<&str> = fields.iter().map(|f| f.name).collect();
        assert_eq!(names, ["e", "e 1", "e 2", "e Im", "e Im 1", "e Im 2"]);
        assert_eq!(fields[3].values, [-5.0, -50.0, -6.0, -60.0]);
        assert_eq!(fields[3].dofs, 2);
        assert_eq!(fields[5].values, [-50.0, -60.0]);
    }

    /// Buffers of 2: reals flush [1, 2] then [4] (`rsum` is the last flush,
    /// 4), integers [1, 2] then [3] (two flushes, sum 6).
    #[test]
    fn asc_bin_sums_follow_the_buffered_writes() {
        let mut xml = String::new();
        xml.push_str("<?xml version=\"1.0\"?>\n");
        xml.push_str("<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
        xml.push_str("        <DataArray type=\"Float64\" Name=\"t\" NumberOfComponents=\"1\" format=\"appended\" offset=\"0\"/>\n");
        xml.push_str("        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"appended\" offset=\"28\"/>\n");
        xml.push_str("<AppendedData encoding=\"raw\">\n");
        let mut bytes = xml.clone().into_bytes();
        bytes.push(b'_');
        bytes.extend_from_slice(&24u32.to_le_bytes());
        for x in [1.0f64, 2.0, 4.0] {
            bytes.extend_from_slice(&x.to_le_bytes());
        }
        bytes.extend_from_slice(&12u32.to_le_bytes());
        for i in [1i32, 2, 3] {
            bytes.extend_from_slice(&i.to_le_bytes());
        }
        bytes.extend_from_slice(b"\n</AppendedData>\n</VTKFile>\n");
        let sums = asc_bin_sums(&bytes, 2).unwrap();
        assert_eq!(sums, [11.0, 2.0, 3.0, (xml.len() + 28) as f64, 6.0, 4.0]);
        assert_eq!(asc_bin_compare_norm(&sums, &sums), 1.0);
        let mut off = sums;
        off[1] = 4.0;
        assert_eq!(asc_bin_compare_norm(&sums, &off), (5.0 + 2.0) / 6.0);
        assert_eq!(asc_bin_sums(b"<VTKFile/>", 2), None);
    }

    #[test]
    fn mesh_update_complements_displacement() {
        let mut store = VariableStore::new();
        store.add(nodal("velocity", 2, vec![0.0; 4])).unwrap();
        store.add(nodal("displacement", 2, vec![0.0; 4])).unwrap();
        store.add(nodal("mesh update", 2, vec![0.0; 4])).unwrap();
        let s = fields_for_saving(&store, true, 2).unwrap();
        assert_eq!(s.vectors, ["velocity", "displacement"]);
        assert_eq!(s.complements, [(1, "mesh update".to_string())]);
        let mut opts = VtuOptions::default();
        apply_saving(&mut opts, s, &ParamMap::new());
        assert_eq!(opts.vector_complements, [None, Some("mesh update".to_string())]);
    }
}
