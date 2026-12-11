//! [`SifFrontend`]: `elmer-sif` as the case reader of [`crate::NativeEngine`].
//!
//! The `.sif` is parsed and completed by `elmer-sif` (`LoadInputFile`,
//! `CompleteModelKeywords`, the `Post File` auto-solver) and converted into
//! `elmer-solver`'s [`Model`]. The mesh reader is pluggable until
//! `elmer-mesh` merges.

use std::path::{Path, PathBuf};

use elmer_core::{normalize_key, MeshView, ParamMap, Value};
use elmer_sif::{section_to_param_map, Section};
use elmer_solver::Model;

use crate::engine::{Frontend, LoadedCase};

/// Loads the `Mesh DB` directory after Elmer's mesh-load transforms
/// (`Coordinate Scaling`, ...), given the Simulation section.
pub type MeshLoader = fn(dir: &Path, simulation: &ParamMap) -> Result<Box<dyn MeshView>, String>;

/// `elmer-sif` plus a mesh loader.
pub struct SifFrontend {
    pub mesh: MeshLoader,
}

/// Sections by their 1-based id (`Body 3` at index 2); missing ids are
/// empty, as an unset section is in Elmer. `elmer-sif` leaves an empty
/// id-0 section for each gap in the numbering (`Solver 1`, `Solver 3`);
/// those are skipped, and an id-0 section with content is refused.
fn numbered(kind: &str, sections: &[Section]) -> Result<Vec<ParamMap>, String> {
    let n = sections.iter().map(|s| s.id as usize).max().unwrap_or(0);
    let mut out = vec![ParamMap::new(); n];
    for s in sections {
        match (s.id as usize).checked_sub(1) {
            Some(i) => out[i] = section_to_param_map(s),
            None if s.entries.is_empty() => {}
            None => return Err(format!("{kind} section without a number")),
        }
    }
    Ok(out)
}

fn single(section: &Option<Section>) -> ParamMap {
    section.as_ref().map(section_to_param_map).unwrap_or_default()
}

/// The `-distribute` keywords (SetNormalizedKeywords, MainUtils.F90:224,
/// applied by `elmer-run`'s setup) of the sections whose weights scale them;
/// elsewhere the tag changes nothing (`ListSetParameters` has no weights
/// for them).
fn distributed(m: &elmer_sif::Model) -> Vec<(elmer_solver::model::DistEntity, usize, String)> {
    use elmer_solver::model::DistEntity as D;
    let mut out = Vec::new();
    for (kind, secs) in [(D::Body, &m.bodies), (D::BodyForce, &m.body_forces), (D::BoundaryCondition, &m.bcs), (D::Material, &m.materials)] {
        for s in secs.iter() {
            for e in s.entries.iter().filter(|e| e.distribute) {
                out.push((kind, s.id as usize, normalize_key(&e.name)));
            }
        }
    }
    out
}

/// The `-rpar <tag>` keywords (`ptr % partag`), for `ListSetParameters`.
fn rpar(m: &elmer_sif::Model) -> Vec<(elmer_solver::model::RparSection, usize, String, i64)> {
    use elmer_solver::model::RparSection as R;
    let single = |s: &Option<Section>| s.iter().cloned().collect::<Vec<_>>();
    let mut out = Vec::new();
    for (kind, secs) in [
        (R::Simulation, &single(&m.simulation)),
        (R::Constants, &single(&m.constants)),
        (R::Body, &m.bodies),
        (R::BodyForce, &m.body_forces),
        (R::BoundaryCondition, &m.bcs),
        (R::Material, &m.materials),
        (R::Equation, &m.equations),
        (R::Component, &m.components),
        (R::InitialCondition, &m.ics),
        (R::Solver, &m.solvers),
    ] {
        for s in secs.iter() {
            let id = if matches!(kind, R::Simulation | R::Constants) { 1 } else { s.id as usize };
            for e in &s.entries {
                if let Some(t) = e.partag {
                    out.push((kind, id, normalize_key(&e.name), t));
                }
            }
        }
    }
    out
}

/// `elmer-solver`'s view of a parsed and completed model. Sections it has
/// no place for are refused.
pub fn to_model(m: &elmer_sif::Model) -> Result<Model, String> {
    if !m.boundaries.is_empty() {
        return Err("Boundary <n> sections".into());
    }
    // The `Run Control` section is the front end's ([`SifFrontend`]); the
    // solver framework never reads it.
    Ok(Model {
        header: ParamMap::new(),
        simulation: single(&m.simulation),
        constants: single(&m.constants),
        solvers: numbered("Solver", &m.solvers)?,
        equations: numbered("Equation", &m.equations)?,
        bodies: numbered("Body", &m.bodies)?,
        materials: numbered("Material", &m.materials)?,
        body_forces: numbered("Body Force", &m.body_forces)?,
        initial_conditions: numbered("Initial Condition", &m.ics)?,
        boundary_conditions: numbered("Boundary Condition", &m.bcs)?,
        components: numbered("Component", &m.components)?,
        distributed: distributed(m),
        rpar: rpar(m),
    })
}

/// A `RUN` block with no entries: the one a trailing `RUN` leaves, after
/// which Elmer stops at end of file.
fn is_empty(m: &elmer_sif::Model) -> bool {
    let none = |s: &Option<Section>| s.as_ref().is_none_or(|s| s.entries.is_empty());
    !m.header.present
        && none(&m.control)
        && none(&m.simulation)
        && none(&m.constants)
        && m.boundaries.is_empty()
        && [&m.bodies, &m.bcs, &m.ics, &m.materials, &m.body_forces, &m.equations, &m.solvers, &m.components]
            .iter()
            .all(|v| v.iter().all(|s| s.entries.is_empty()))
}

/// `elmer-mesh`'s reader and its load transforms (`MapCoordinates`,
/// `MapBodiesAndBCs`, `MapInternalExternalBCs`, `SplitMeshQuads`,
/// `CreateIntersectionBCs`, MeshLoad.F90 / MeshTagging.F90), for the cases
/// whose BCs need the `Intersection BC` elements or whose mesh is split
/// (`Split Mesh Prisms/Quads`), which the pluggable reader does not do. The
/// transformed mesh is tagged with body and BC indices, so the model's
/// targets become the identity.
fn load_with_transforms(
    dir: &Path,
    sif: &elmer_sif::Model,
    model: &mut Model,
) -> Result<elmer_mesh::Mesh, String> {
    let path = dir.to_str().ok_or("non-UTF-8 mesh path")?;
    let mut mesh = elmer_mesh::load(path).map_err(|e| format!("mesh: {}", e.msg))?;
    elmer_mesh::transform(&mut mesh, sif).map_err(|e| format!("mesh load transforms: {}", e.msg))?;
    for (i, body) in model.bodies.iter_mut().enumerate() {
        body.insert("Target Bodies", Value::Integer(vec![i as i32 + 1]));
    }
    for (i, bc) in model.boundary_conditions.iter_mut().enumerate() {
        bc.insert("Target Boundaries", Value::Integer(vec![i as i32 + 1]));
    }
    Ok(mesh)
}

/// ElmerSolver.F90:360-382: the `Run Control` section is read before the
/// model (`LoadInputFile(..., ControlOnly=.TRUE.)`) and its first parameters
/// set (`ControlParameters(..., 1, ...)`), so that the model's `$rpar(i)`
/// find them. Only a file that names the section is read this way.
fn run_control(path: &str) -> Result<Option<crate::run_control::RunControl>, String> {
    let text = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    if !String::from_utf8_lossy(&text).to_lowercase().contains("run control") {
        return Ok(None);
    }
    let Some(section) = elmer_sif::parse_control_section(path).map_err(|e| e.to_string())? else { return Ok(None) };
    let mut rc = crate::run_control::RunControl::new(elmer_sif::section_to_param_map(&section)).map_err(|e| e.to_string())?;
    rc.parameters(1, &elmer_core::NullLogger).map_err(|e| e.to_string())?;
    Ok(Some(rc))
}

/// [`run_control`]'s parameters set in MATC for a caller that reads the
/// model of `path` without running it.
pub fn set_control_parameters(path: &str) -> Result<(), String> {
    run_control(path).map(|_| ())
}

/// The directory a case runs in. ElmerSolver reads its `Mesh DB`, includes
/// and outputs from its working directory wherever the `.sif` is
/// (`ElmerSolver sif/case.sif` in the circuits and wire tests), so a
/// relative case path means the working directory (the empty path, which
/// paths join onto unchanged); an absolute one stands for a run in its own
/// directory.
pub fn case_dir_of(sif: &Path) -> PathBuf {
    if sif.is_relative() {
        PathBuf::new()
    } else {
        sif.parent().map(Path::to_path_buf).unwrap_or_else(|| PathBuf::from("."))
    }
}

impl Frontend for SifFrontend {
    fn load(&self, sif: &Path) -> Result<LoadedCase, String> {
        self.load_in(sif, &case_dir_of(sif))
    }

    fn load_in(&self, sif: &Path, case_dir: &Path) -> Result<LoadedCase, String> {
        let path = sif.to_str().ok_or("non-UTF-8 case path")?;
        let mut control = run_control(path)?;
        let mut parsed = elmer_sif::parse_file(path).map_err(|e| e.to_string())?;
        // Each further `RUN` block is a reload of the same simulation; the
        // empty block after a trailing `RUN` is none. Judged before
        // completion, which adds `Solver Input File` to every block.
        let empty: Vec<bool> = parsed.sif.runs.iter().map(is_empty).collect();
        elmer_sif::complete(&mut parsed.sif, path)?;
        let mut runs = parsed.sif.runs.iter().zip(empty);
        let (first, _) = runs.next().ok_or("empty .sif")?;
        let mut model = to_model(first)?;
        // `LoadModel`'s defaults for the section kinds the input omits
        // (ModelDescription.F90:1314).
        model.add_default_sections();
        let mut reloads = Vec::new();
        for (block, _) in runs.filter(|(_, empty)| !empty) {
            if block.header.present {
                return Err("a Header section in a later RUN block".into());
            }
            if block.control.is_some() {
                return Err("a Run Control section in a later RUN block".into());
            }
            reloads.push(to_model(block)?);
        }
        // The parameters have to be set before the first reading of the model
        // (ElmerSolver.F90:360-382), so a section that `run_control` did not
        // reach, behind another section or in an included file, is refused
        // instead of running the case once without its loop.
        if control.is_none() && first.control.is_some() {
            return Err("a Run Control section that is not the first section of the case file itself".into());
        }
        if let Some(rc) = control.as_mut() {
            if !reloads.is_empty() {
                return Err("Run Control with more than one RUN block".into());
            }
            // The section as the model reads it (`CurrentModel % Control`),
            // and how `ReloadInputFile` reads the file again.
            rc.params = first.control.as_ref().map(elmer_sif::section_to_param_map).unwrap_or_default();
            let owned = path.to_string();
            let reparse: crate::run_control::Reparse = Box::new(move || {
                let mut parsed = elmer_sif::parse_file(&owned).map_err(|e| e.to_string())?;
                elmer_sif::complete(&mut parsed.sif, &owned)?;
                let first = parsed.sif.runs.first().ok_or("empty .sif")?;
                let mut m = to_model(first)?;
                m.add_default_sections();
                Ok(m)
            });
            rc.set_reparse(reparse, model.clone());
        }
        let case_dir = case_dir.to_path_buf();
        let (db, name) = first.header.mesh_db.clone().ok_or("no Mesh DB in Header")?;
        let mesh_dir = case_dir.join(&db).join(&name);
        // `Mesh % Name`: the Output File goes to `<case>/<name>/`, whatever
        // the Mesh DB directory (ElmerSolver.F90:3886). The name is the part
        // of the mesh path after its last `/` (ModelDescription.F90:3131-3155).
        let base = name.trim_end_matches('/').rsplit('/').next().unwrap_or(&name).to_string();
        model.header.insert("Mesh Name", elmer_core::Value::Str(base.clone()));
        // `OutputPath` (ModelDescription.F90): the Header's `Results
        // Directory`, where SaveData puts its files without an `Output
        // Directory`.
        if let Some(r) = first.header.results_dir.as_deref() {
            let r = r.trim().trim_matches('"').trim();
            if !r.is_empty() {
                model.header.insert("Results Directory", elmer_core::Value::Str(r.to_string()));
            }
        }
        let intersection = first
            .bcs
            .iter()
            .any(|b| b.get("intersection bc").is_some() || b.get("intersection body").is_some());
        // SplitMeshQuads (MeshLoad.F90:172) is one of elmer-mesh's transforms.
        let split = ["split mesh prisms", "split mesh quads"]
            .iter()
            .any(|k| elmer_core::Params::logical(&model.simulation, k) == Some(true));
        let mesh: Box<dyn MeshView> = if intersection || split {
            Box::new(load_with_transforms(&mesh_dir, first, &mut model)?)
        } else {
            (self.mesh)(&mesh_dir, &model.simulation)?
        };
        // `Solver i :: Mesh = "<name>"`: the mesh `<name>` under the Mesh DB
        // directory, read once (LoadModel's solver meshes).
        let mut solver_meshes: Vec<(String, Box<dyn MeshView>)> = Vec::new();
        for s in &model.solvers {
            let Some(name) = elmer_core::Params::string(s, "mesh").and_then(elmer_solver::multimesh::solver_mesh_name) else { continue };
            if solver_meshes.iter().any(|(n, _)| n == name) {
                continue;
            }
            // The first mesh's name: the solver shares it
            // (ModelDescription.F90:3270-3306).
            if name == base && elmer_core::Params::logical(s, "mesh enforce local copy") != Some(true) {
                continue;
            }
            let dir = case_dir.join(&db).join(name);
            solver_meshes.push((name.to_string(), (self.mesh)(&dir, &model.simulation)?));
        }
        // OutletCompute_Init's `CreateLineMesh` (ArteryOutlet.F90:59-76).
        crate::artery_outlet::create_line_meshes(&mut model, &mut solver_meshes)?;
        Ok(LoadedCase { model, reloads, mesh, case_dir, mesh_dir, solver_meshes, control })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Params;

    #[test]
    fn case_dir_is_the_working_directory_for_relative_paths() {
        assert_eq!(case_dir_of(Path::new("sif/case.sif")), PathBuf::new());
        assert_eq!(case_dir_of(Path::new("case.sif")), PathBuf::new());
        assert_eq!(case_dir_of(Path::new("/t/run/case.sif")), PathBuf::from("/t/run"));
    }

    #[test]
    fn numbering_gaps_are_empty_sections() {
        let dir = std::env::temp_dir().join(format!("elmer-run-sif-gaps-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sif = dir.join("case.sif");
        std::fs::write(
            &sif,
            "Header\n  Mesh DB \".\" \"m\"\nEnd\nSolver 1\n  Equation = \"a\"\nEnd\nSolver 3\n  Equation = \"b\"\nEnd\n",
        )
        .unwrap();
        let parsed = elmer_sif::parse_file(sif.to_str().unwrap()).unwrap();
        let model = to_model(&parsed.sif.merged()).unwrap();
        assert_eq!(model.solvers.len(), 3);
        assert!(model.solvers[1].0.is_empty());
        assert_eq!(model.solvers[2].string("equation"), Some("b"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
