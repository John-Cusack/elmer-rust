//! What `IterSolver` does with the return code of an iterative solve
//! (IterSolve.F90:1640-1665) and `NumericalError` (:1680-1712): a solve
//! that did not converge ends the run unless the section says `Linear
//! System Abort Not Converged = False` or the simulation `Global Abort Not
//! Converged = False`; one over the divergence limit only heeds the second.

use elmer_core::{Communicator, Logger, ParamMap, Params, SolveStatus};

use crate::error::SolverError;

/// The fatal message `HUTI_INFO = status` gives for the section `p`, before
/// `Global Abort Not Converged`; `None` when the run goes on. FetiSolver is
/// not called by IterSolver (SolveCore.F90:1685): it ends the run itself, and
/// only where `Linear System Abort Not Converged` is true (Feti.F90:1533).
fn numerical_error(status: &SolveStatus, p: &ParamMap) -> Option<&'static str> {
    if p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "feti") {
        return None;
    }
    match status {
        SolveStatus::Diverged => Some("System diverged over maximum tolerance."),
        SolveStatus::MaxIterations if p.logical("linear system abort not converged").unwrap_or(true) => {
            Some("Too many iterations were needed.")
        }
        SolveStatus::Converged | SolveStatus::MaxIterations | SolveStatus::Breakdown(_) => None,
    }
}

/// `Variable % LinConverged` of a solve that ended with `status`, or the
/// `NumericalError` that ends the run. The ranks of a partitioned run whose
/// systems share nothing end each with their own status; one rank's Fatal
/// ends them all. Collective.
pub fn lin_converged(
    status: &SolveStatus,
    p: &ParamMap,
    simulation: &ParamMap,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<bool, SolverError> {
    const CALLER: &str = "IterSolve";
    if let SolveStatus::Breakdown(_) = status {
        log.warn(CALLER, "Iteration halted due to problem in algorithm, trying to continue");
    }
    let error = numerical_error(status, p);
    let abort = simulation.logical("global abort not converged").unwrap_or(true);
    if let (Some(msg), false) = (error, abort) {
        log.warn(CALLER, &format!("Numerical Error: {msg}"));
    }
    let mut fatal = [if error.is_some() && abort { 1.0 } else { 0.0 }];
    if comm.size() > 1 {
        comm.max_f64(&mut fatal);
    }
    if fatal[0] != 0.0 {
        let msg = error.unwrap_or("a solve on another partition failed.");
        return Err(SolverError::numerical(CALLER, format!("Numerical Error: {msg}")));
    }
    Ok(matches!(status, SolveStatus::Converged))
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{NullLogger, SerialComm, Value};

    #[test]
    fn abort_rules_of_iter_solver() {
        let run = |status: SolveStatus, own: Option<bool>, global: Option<bool>| {
            let (mut p, mut sim) = (ParamMap::new(), ParamMap::new());
            if let Some(v) = own {
                p.insert("Linear System Abort Not Converged", Value::Logical(v));
            }
            if let Some(v) = global {
                sim.insert("Global Abort Not Converged", Value::Logical(v));
            }
            lin_converged(&status, &p, &sim, &NullLogger, &SerialComm)
        };
        use SolveStatus::{Breakdown, Converged, Diverged, MaxIterations};
        assert!(run(Converged, None, None).unwrap());
        assert!(matches!(run(MaxIterations, None, None), Err(SolverError::Numerical { .. })));
        assert!(!run(MaxIterations, Some(false), None).unwrap());
        assert!(!run(MaxIterations, None, Some(false)).unwrap());
        // The section's keyword is not asked about a divergence.
        assert!(run(Diverged, Some(false), None).is_err());
        assert!(!run(Diverged, None, Some(false)).unwrap());
        // HUTI_HALTED only warns.
        assert!(!run(Breakdown("rho0".into()), None, None).unwrap());
    }

    /// Feti.F90:1531-1535: FetiSolver's own rule, not IterSolver's.
    #[test]
    fn feti_goes_on_without_converging() {
        let mut p = ParamMap::new();
        p.insert("Linear System Solver", Value::Str("Feti".into()));
        let run = |p: &ParamMap| lin_converged(&SolveStatus::MaxIterations, p, &ParamMap::new(), &NullLogger, &SerialComm);
        assert!(!run(&p).unwrap());
        p.insert("Linear System Solver", Value::Str("Iterative".into()));
        assert!(run(&p).is_err());
    }
}
