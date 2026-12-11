//! `Store Cyclic System`: `StoreCyclicSolution` (SolverBasics.F90:9749),
//! called at the end of `InitializeTimestep` (:2848). The solution of each
//! step of the period `Periodic Timesteps` is kept; from the second period
//! on, the step's initial guess is moved by the change the same step saw in
//! the previous period, the average nonlinear change over a period decides
//! the cyclic convergence (the `Produce` flag), and a full period after it
//! sets `Finish`.
//!
//! In a time-parallel run (`Parallel Timestepping` of a `Single Mesh` job)
//! each rank takes one sector of the period: at the first step of its
//! sector a rank's `PrevValues(:,1)` becomes the solution of the rank before
//! it (`CommunicateCyclicSolution`), and the cyclic error and norm are
//! averaged over the ranks.
//!
//! Refused: `Cyclic Lagrange Multiplier` (or `Export Lagrange Multiplier`).

use elmer_core::{all_gather_f64, Communicator, Logger, Params};

use crate::error::SolverError;
use crate::fortran_fmt::{es, i2s};
use crate::sim::Simulation;

const CALLER: &str = "StoreCyclicSolution";

/// The per-solver `CyclicSol_t` (SolverBasics.F90:9751).
#[derive(Default)]
pub(crate) struct CyclicSol {
    /// `PeriodicSol(:, 1:Ncycle)`, one solution per step of the period.
    sol: Vec<Vec<f64>>,
    nrm: Vec<f64>,
    change: Vec<f64>,
    do_guess: bool,
    conv: bool,
    n_conv: i64,
    n_1st: i64,
}

/// `CommunicateCyclicSolution`: `x` sent to rank `MyPe + Nslices` and the
/// values of rank `MyPe - Nslices` received (MPI_BSEND / MPI_RECV), carried
/// by [`all_gather_f64`]. A NaN, which that would not carry, is refused.
fn shift_from_previous(job: &dyn Communicator, x: &[f64], n_slices: usize) -> Result<Vec<f64>, SolverError> {
    let (me, np) = (job.rank(), job.size());
    let all = all_gather_f64(job, x)
        .ok_or_else(|| SolverError::Unsupported("a NaN in a cyclic solution sent between time sectors".into()))?;
    let from = (me + np - n_slices % np) % np;
    if all[from].len() != x.len() {
        return Err(SolverError::fatal(CALLER, "the time sectors' cyclic solutions differ in size"));
    }
    Ok(all[from].clone())
}

impl Simulation {
    /// `StoreCyclicSolution(Solver)` for slot `ix`, when its `Store Cyclic
    /// System` is set.
    pub(crate) fn store_cyclic(&mut self, ix: usize, log: &dyn Logger, comm: &dyn Communicator) -> Result<(), SolverError> {
        let params = &self.slots[ix].params;
        if params.logical("store cyclic system") != Some(true) {
            return Ok(());
        }
        log.info(CALLER, "Saving and restoring cyclic solution!", 7);
        let export = params
            .logical("cyclic lagrange multiplier")
            .or_else(|| params.logical("export lagrange multiplier"))
            .unwrap_or(false);
        if export {
            return Err(SolverError::Unsupported("Store Cyclic System with Cyclic Lagrange Multiplier".into()));
        }
        if self.vars.scalar("coupled iter").is_some_and(|c| c.round() > 1.0) {
            return Ok(());
        }
        let simulation = &self.model.simulation;
        let Some(mut n_cycle) = simulation.integer("periodic timesteps").map(i64::from) else {
            return Err(SolverError::fatal(CALLER, "\"Periodic Timesteps\" needed to store the cyclic solution!"));
        };
        let n_times = simulation.integer("number of times").map_or(0, i64::from);
        let n_slices = simulation.integer("number of slices").map_or(0, i64::from);
        let parallel_slices = n_slices > 1;
        let parallel_time = n_times > 1;
        if parallel_time {
            // CommunicateCyclicSolution's `Relax` (SolverBasics.F90:9820).
            if params.get("parallel timestepping relaxation factor").is_some() && params.real("parallel timestepping relaxation factor") != Some(1.0) {
                return Err(SolverError::Unsupported("Parallel Timestepping Relaxation Factor".into()));
            }
            n_cycle /= n_times;
        }
        if n_cycle <= 0 {
            return Err(SolverError::fatal(CALLER, "\"Periodic Timesteps\" needed to store the cyclic solution!"));
        }
        let n_time = self.vars.scalar("timestep").map_or(0, |t| t.round() as i64);
        if n_time == 1 {
            return Ok(());
        }
        let Some(id) = self.slots[ix].variable else {
            log.warn(CALLER, "Cannot store solution without a solution!");
            return Ok(());
        };
        let params = &self.slots[ix].params;
        let guess_mode = params.integer("cyclic guess mode").unwrap_or(0);
        let tol = params.real("cyclic system convergence tolerance");
        let mmin = params.integer("cyclic system min iterations").map_or(0, i64::from);
        let solver_id = self.slots[ix].id;
        let n = self.vars.by_id(id).values.len();
        if n == 0 {
            log.warn(CALLER, "Cannot store solution without a solution!");
            return Ok(());
        }

        let mut p = self.cyclic.remove(&solver_id).unwrap_or_default();
        if n_time == 2 && p.sol.is_empty() {
            log.info(CALLER, &format!("Allocating for periodic solver values for Solver: {}", i2s(solver_id as i64)), 6);
            p.sol = vec![vec![0.0; n]; n_cycle as usize];
            p.nrm = vec![0.0; n_cycle as usize];
            p.change = vec![0.0; n_cycle as usize];
        }
        if p.sol.len() != n_cycle as usize || p.sol.iter().any(|s| s.len() != n) {
            return Err(SolverError::fatal(CALLER, "the stored cyclic solution does not fit the solver"));
        }

        // Both in [1, Ncycle], here 0-based.
        let n_store = (n_time - 2).rem_euclid(n_cycle) as usize;
        let n_guess = (n_time - 1).rem_euclid(n_cycle) as usize;
        if !p.do_guess && n_time > n_cycle + 1 {
            p.do_guess = true;
            p.n_1st = n_time;
        }
        if p.do_guess {
            p.n_1st = p.n_1st.min(n_time);
        }

        if n_guess == 0 && parallel_time {
            log.info(CALLER, "Performing parallel initial guess!", 4);
            log.info(CALLER, "Communicating data between time segments!", 5);
            let job = comm.single_mesh_job().ok_or_else(|| SolverError::Unsupported("time-parallel cyclic systems outside a Single Mesh job".into()))?;
            let slices = if n_slices > 0 { n_slices as usize } else { 1 };
            let from = shift_from_previous(job, &self.vars.by_id(id).values, slices)?;
            let v = self.vars.by_id_mut(id);
            match v.prev_values.first_mut() {
                Some(pv) if pv.len() == from.len() => pv.copy_from_slice(&from),
                _ => return Err(SolverError::fatal(CALLER, "no PrevValues for the time-parallel initial guess")),
            }
        }

        let dx: Option<Vec<f64>> = (p.do_guess && guess_mode == 0)
            .then(|| p.sol[n_guess].iter().zip(&p.sol[n_store]).map(|(a, b)| a - b).collect());
        let v = self.vars.by_id_mut(id);
        p.sol[n_store].copy_from_slice(&v.values);
        p.nrm[n_store] = v.conv.norm;
        p.change[n_store] = v.conv.nonlin_change;

        if p.do_guess {
            log.info(CALLER, "Using values from previous cycle for initial guess!", 4);
            if let Some(dx) = dx {
                for (x, d) in v.values.iter_mut().zip(&dx) {
                    *x += d;
                }
                let mut ss = 0.0;
                for x in &v.values[..n] {
                    ss += x * x;
                }
                v.conv.norm = (ss / n as f64).sqrt();
            } else {
                v.values.copy_from_slice(&p.sol[n_guess]);
                v.conv.norm = p.nrm[n_guess];
            }
        }

        // One full cycle computed decides the convergence; the cycle after
        // it produces the results.
        if n_time > p.n_1st + n_cycle {
            let mut ave_err = p.change.iter().sum::<f64>() / n_cycle as f64;
            log.info(CALLER, &format!("Average cyclic error {}: {}", i2s(n_time), es(ave_err, 12, 5)), 4);
            let mut ave_nrm = p.nrm.iter().sum::<f64>() / n_cycle as f64;
            log.info(CALLER, &format!("Average cyclic norm {}: {}", i2s(n_time), es(ave_nrm, 12, 5)), 4);
            if parallel_time || parallel_slices {
                let job = comm.single_mesh_job().ok_or_else(|| SolverError::Unsupported("time-parallel cyclic systems outside a Single Mesh job".into()))?;
                let pes = job.size() as f64;
                let mut b = [ave_err];
                job.sum_f64(&mut b);
                ave_err = b[0] / pes;
                log.info(CALLER, &format!("Parallel cyclic error {}: {}", i2s(n_time), es(ave_err, 12, 5)), 4);
                let mut b = [ave_nrm];
                job.sum_f64(&mut b);
                ave_nrm = b[0] / pes;
                log.info(CALLER, &format!("Parallel cyclic norm {}: {}", i2s(n_time), es(ave_nrm, 12, 5)), 4);
            }
            if let Some(tol) = tol {
                let m = (n_time as f64 / n_cycle as f64).round() as i64;
                if n_guess == 0 && ave_err < tol && m >= mmin {
                    p.conv = true;
                    log.info(CALLER, &format!("Cyclic convergence reached at step: {}", i2s(n_time)), 4);
                    log.info(CALLER, &format!("Cyclic convergence reached at cycle: {}", i2s(m)), 4);
                    self.vars.set_scalar("produce", 1.0);
                }
                if p.conv {
                    p.n_conv += 1;
                    if p.n_conv == n_cycle {
                        self.vars.set_scalar("finish", 1.0);
                    }
                }
            }
        }
        self.cyclic.insert(solver_id, p);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Model;
    use crate::sim::SolverSlot;
    use crate::variable::Variable;
    use elmer_core::{FieldKind, NullLogger, ParamMap, SerialComm, Value};

    /// A period of two steps: the guess moves by the previous period's
    /// change from the fourth step on, the cycle converges at step 7 (the
    /// first step of a period whose stored changes are all small) and
    /// finishes a period later.
    #[test]
    fn guesses_converges_and_finishes_a_period_apart() {
        let mut model = Model::default();
        model.simulation.insert("Periodic Timesteps", Value::Integer(vec![2]));
        let mut sim = Simulation::new(model);
        let mut p = ParamMap::new();
        p.insert("Store Cyclic System", Value::Logical(true));
        p.insert("Cyclic System Convergence Tolerance", Value::Real { data: vec![0.5], rows: 1, cols: 1 });
        let mut slot = SolverSlot::new(1, p).unwrap();
        slot.time_order = 1;
        slot.variable = Some(sim.vars.add(Variable::new("u", FieldKind::Nodal, 1, None, vec![0.0])).unwrap());
        sim.slots.push(slot);
        for step in 1..=8 {
            sim.vars.set_scalar("timestep", step as f64);
            sim.vars.set_scalar("coupled iter", 1.0);
            let v = sim.vars.get_mut("u").unwrap();
            v.values[0] = step as f64;
            // `N1st` starts at 0: the average is taken from step 3 on, over
            // the changes stored so far.
            v.conv.nonlin_change = if step <= 4 { 1.0 } else { 0.1 };
            sim.store_cyclic(0, &NullLogger, &SerialComm).unwrap();
            let u = sim.vars.get("u").unwrap();
            if step == 4 {
                // dx = PeriodicSol(:,2) - PeriodicSol(:,1) = 3 - 2.
                assert_eq!((u.values[0], u.conv.norm), (5.0, 5.0));
            }
            if step < 4 {
                assert_eq!(u.values[0], step as f64);
            }
            assert_eq!(sim.vars.scalar("produce"), Some(if step >= 7 { 1.0 } else { -1.0 }), "step {step}");
            assert_eq!(sim.vars.scalar("finish"), Some(if step >= 8 { 1.0 } else { -1.0 }), "step {step}");
        }
    }

    #[test]
    fn lagrange_multipliers_are_refused() {
        let mut model = Model::default();
        model.simulation.insert("Periodic Timesteps", Value::Integer(vec![2]));
        let mut sim = Simulation::new(model);
        let mut p = ParamMap::new();
        p.insert("Store Cyclic System", Value::Logical(true));
        p.insert("Cyclic Lagrange Multiplier", Value::Logical(true));
        sim.slots.push(SolverSlot::new(1, p).unwrap());
        assert!(matches!(sim.store_cyclic(0, &NullLogger, &SerialComm), Err(SolverError::Unsupported(_))));
    }

    #[test]
    fn one_rank_gets_its_own_values_back() {
        let x = [1.0, -0.0, f64::NEG_INFINITY, 3.5];
        let y = shift_from_previous(&SerialComm, &x, 1).unwrap();
        assert_eq!(y.len(), 4);
        assert!(y[1] == 0.0 && y[1].is_sign_negative());
        assert_eq!(y[2], f64::NEG_INFINITY);
        assert!(shift_from_previous(&SerialComm, &[f64::NAN], 1).is_err());
    }
}
