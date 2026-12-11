//! The front end of the harness: `elmer-run`'s [`SifFrontend`] (`elmer-sif`
//! parse and completion) with the test-local mesh loader and basis, plus the
//! same model read without a mesh for the static screen.

use std::path::{Path, PathBuf};

use elmer_run::output::prepare_vtu_output;
use elmer_run::sif::to_model;
use elmer_run::{Frontend, LoadedCase, SifFrontend};
use elmer_solver::{Model, SolverError};

use crate::standin;

/// The front end `NativeEngine` runs the quick tests through.
pub fn frontend() -> SifFrontend {
    SifFrontend { mesh: standin::mesh::load }
}

/// [`frontend`] with the oracle's O2 `Output File` injected
/// ([`crate::fields::output_file`]).
pub struct O2Frontend {
    pub inner: SifFrontend,
    /// `ELMERSOLVER_STARTINFO`'s case.
    pub startinfo: Option<String>,
}

impl Frontend for O2Frontend {
    fn load(&self, sif: &Path) -> Result<LoadedCase, String> {
        self.load_in(sif, &elmer_run::sif::case_dir_of(sif))
    }

    fn load_in(&self, sif: &Path, case_dir: &Path) -> Result<LoadedCase, String> {
        let mut case = self.inner.load_in(sif, case_dir)?;
        let name = sif.file_name().and_then(|n| n.to_str()).unwrap_or_default();
        crate::fields::output_file(&mut case.model, name, self.startinfo.as_deref());
        Ok(case)
    }
}

/// The model `elmer-run` would run `sif` with, before the mesh is read and
/// after the `Post File` auto-solver has been taken out. The second value is
/// a refusal reason when that step already declines the case.
pub fn read_model(sif: &Path) -> Result<(Model, Option<String>), String> {
    let path = sif.to_str().ok_or("non-UTF-8 case path")?;
    // The model's `$rpar(i)` need the first `Run Control` parameters.
    elmer_run::sif::set_control_parameters(path)?;
    let mut parsed = elmer_sif::parse_file(path).map_err(|e| e.to_string())?;
    elmer_sif::complete(&mut parsed.sif, path)?;
    let merged = parsed.sif.merged();
    let mut model = to_model(&merged)?;
    let case_dir = Some(elmer_run::sif::case_dir_of(sif)).filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| PathBuf::from("."));
    let mesh_dir = match &merged.header.mesh_db {
        Some((db, name)) => case_dir.join(db).join(name),
        None => case_dir.clone(),
    };
    // Several RUN blocks run as reloads of one simulation; the screen looks
    // at all of them merged.
    let refusal = match prepare_vtu_output(&mut model, &case_dir, &mesh_dir, false) {
        Ok(_) => None,
        Err(SolverError::Unsupported(m) | SolverError::NotWired(m)) => Some(m),
        Err(e) => Some(e.to_string()),
    };
    Ok((model, refusal))
}
