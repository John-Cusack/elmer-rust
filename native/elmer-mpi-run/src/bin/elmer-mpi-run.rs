//! `mpirun -np N elmer-mpi-run [case.sif]`: a partitioned run of the
//! Rust-native Elmer, the native counterpart of `ElmerSolver_mpi`. Without
//! an argument the case is the one `ELMERSOLVER_STARTINFO` names. Rank 0
//! prints Elmer's messages, every rank its own refusal or fatal error; a
//! rank that does not pass ends the job with `MPI_Abort`. Exit codes are
//! `elmer-cli`'s (0 solved, 1 failed, 2 bad input, 78 refused). Run with
//! `HWLOC_COMPONENTS=-gl`.

use std::path::PathBuf;

use elmer_cli::driver::EngineOutcome;
use elmer_cli::{ElmerLogger, ExitCode};
use elmer_core::{Communicator, Logger, NullLogger};
use elmer_mpi::MpiRuntime;
use elmer_mpi_run::{ending, MpiEngine, WorldExchange};

fn case_path() -> Option<PathBuf> {
    let cwd = std::env::current_dir().ok()?;
    match std::env::args_os().nth(1) {
        Some(a) => Some(cwd.join(a)),
        None => elmer_cli::args::read_startinfo(&cwd).map(|s| cwd.join(s.trim())),
    }
}

fn main() {
    let code = {
        let runtime = match MpiRuntime::init() {
            Ok(r) => r,
            Err(e) => {
                eprintln!("elmer-mpi-run: {e}");
                std::process::exit(ExitCode::Input.code());
            }
        };
        let world = runtime.world();
        let (rank, size) = (world.rank(), world.size());
        let elmer_log = ElmerLogger::stdout();
        let log: &dyn Logger = if rank == 0 { &elmer_log } else { &NullLogger };
        let outcome = match case_path() {
            Some(sif) if sif.is_file() => {
                let engine = MpiEngine::new(Box::new(WorldExchange(world)));
                // Every rank prints its own fatal error: the failing rank
                // may not be rank 0.
                let fatal = |caller: &str, msg: &str| elmer_log.fatal(caller, msg);
                engine.run_sif(&sif, log, &fatal)
            }
            other => {
                if rank == 0 {
                    eprintln!("elmer-mpi-run: no case file ({other:?})");
                }
                EngineOutcome::Done(ExitCode::Input)
            }
        };
        let end = ending(outcome, rank, size);
        for line in &end.lines {
            eprintln!("{line}");
        }
        if end.abort {
            // The other ranks may be blocked in a collective this rank will
            // never enter; MPI_Abort ends them too.
            runtime.world().abort(end.code.code());
        }
        // A passing run: every rank reaches here, so MPI_Finalize runs on
        // all of them.
        drop(runtime);
        end.code
    };
    std::process::exit(code.code());
}
