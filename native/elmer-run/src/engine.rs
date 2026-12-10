//! [`NativeEngine`]: the native solver behind `elmer-cli`'s [`Engine`] trait.

use std::path::{Path, PathBuf};

use elmer_cli::driver::{Engine, EngineOutcome, RunRequest};
use elmer_cli::{ElmerLogger, ExitCode};
use elmer_core::{LinalgError, MeshView, SerialComm};
use elmer_solver::{Model, SolverError};

use crate::case::Case;

/// A case read from disk.
pub struct LoadedCase {
    pub model: Model,
    /// The later `RUN` blocks, each holding only its own entries.
    pub reloads: Vec<Model>,
    pub mesh: Box<dyn MeshView>,
    pub case_dir: PathBuf,
    pub mesh_dir: PathBuf,
    /// The meshes solvers name with `Mesh` (`Model % Meshes` after the
    /// first), by name.
    pub solver_meshes: Vec<(String, Box<dyn MeshView>)>,
    /// The `Run Control` section and its loop state
    /// ([`crate::run_control`]).
    pub control: Option<crate::run_control::RunControl>,
}

/// The `.sif` parser and mesh reader (S1's `elmer-sif` and `elmer-mesh`).
pub trait Frontend {
    /// Parses `sif` and loads its `Mesh DB`. An `Err` is a refusal reason.
    fn load(&self, sif: &Path) -> Result<LoadedCase, String>;

    /// [`Frontend::load`] with the directory the case runs in given:
    /// ElmerSolver reads its `Mesh DB`, includes and outputs from its
    /// working directory wherever the `.sif` is. The default keeps
    /// [`Frontend::load`]'s own choice.
    fn load_in(&self, sif: &Path, case_dir: &Path) -> Result<LoadedCase, String> {
        let _ = case_dir;
        self.load(sif)
    }
}

/// Runs cases natively when a [`Frontend`] is installed and refuses them
/// otherwise.
#[derive(Default)]
pub struct NativeEngine {
    frontend: Option<Box<dyn Frontend>>,
}

impl NativeEngine {
    pub fn new(frontend: Box<dyn Frontend>) -> Self {
        NativeEngine { frontend: Some(frontend) }
    }
}

impl Engine for NativeEngine {
    fn run(&self, req: &RunRequest<'_>, log: &ElmerLogger) -> EngineOutcome {
        let Some(frontend) = &self.frontend else {
            return EngineOutcome::Refused(vec!["no .sif and mesh front end (elmer-sif, elmer-mesh) in this build".into()]);
        };
        // The process's working directory, the empty path paths join onto
        // unchanged, or the one the request stands for.
        let case_dir = match std::env::current_dir() {
            Ok(d) if d == req.env.cwd => PathBuf::new(),
            _ => req.env.cwd.clone(),
        };
        let loaded = match frontend.load_in(req.sif, &case_dir) {
            Ok(c) => c,
            Err(e) => return EngineOutcome::Refused(vec![e]),
        };
        let case = Case {
            model: loaded.model,
            reloads: loaded.reloads,
            mesh: loaded.mesh.as_ref(),
            case_dir: loaded.case_dir,
            mesh_dir: loaded.mesh_dir,
        };
        match crate::case::run_case_with_control(case, loaded.solver_meshes, loaded.control, log, &SerialComm) {
            // Fortran exits 0 whatever the reference verdict; TEST.PASSED carries it.
            Ok(_) => EngineOutcome::Done(ExitCode::Pass),
            Err(
                e @ (SolverError::Unsupported(_)
                | SolverError::NotWired(_)
                | SolverError::Linalg(LinalgError::Unsupported(_))),
            ) => {
                EngineOutcome::Refused(vec![e.to_string()])
            }
            Err(e) => {
                let (caller, msg) = match &e {
                    SolverError::Fatal { caller, msg } | SolverError::Numerical { caller, msg } => {
                        (caller.as_str(), msg.clone())
                    }
                    other => ("MAIN", other.to_string()),
                };
                log.fatal(caller, &msg);
                EngineOutcome::Done(ExitCode::Fail)
            }
        }
    }
}
