//! Time derivatives of exported variables: the two previous values an
//! exported variable keeps with `<name> Transient`, `<name> Calculate
//! Velocity` or `<name> Calculate Acceleration` (AddEquationBasics,
//! MainUtils.F90:2124-2144), their advance at a new time step
//! (InitializeTimestep, SolverBasics.F90:2817-2844) and `<name> Velocity`
//! (CreateTimeDerivativeVariables, MainUtils.F90:2204;
//! DerivateExportedVariables, SolverBasics.F90:6909).

use elmer_core::{normalize_key, FieldKind, ParamMap, Params};

use crate::error::SolverError;
use crate::sim::{parse_variable_spec, Simulation};
use crate::variable::Variable;

/// `TransientVar`: the first of the three keywords that is present decides.
fn keeps_history(p: &ParamMap, name: &str) -> bool {
    ["transient", "calculate velocity", "calculate acceleration"]
        .iter()
        .find_map(|k| p.logical(&format!("{name} {k}")))
        .unwrap_or(false)
}

/// The names of the section's `Exported Variable n`, in order.
fn exported_names(p: &ParamMap) -> Vec<String> {
    (1..)
        .map_while(|l| p.string(&format!("exported variable {l}")).map(|t| (l, t)))
        .filter_map(|(l, t)| parse_variable_spec(t, p.integer(&format!("exported variable {l} dofs"))).ok())
        .map(|spec| spec.name)
        .collect()
}

impl Simulation {
    /// The history of the exported variable `name` of a solver section, zero
    /// until the first time step, and with `<name> Calculate Velocity` its
    /// `<name> Velocity` of the same kind, size and permutation. A solver
    /// whose `_init` exports a field calls this after adding it. The
    /// acceleration, the nonlinear-level velocity and the restart of the
    /// history are refused.
    pub fn add_exported_velocity(&mut self, params: &ParamMap, name: &str) -> Result<(), SolverError> {
        if !keeps_history(params, name) {
            return Ok(());
        }
        for k in ["calculate acceleration", "nonlinear calculate velocity", "transient restart"] {
            if params.logical(&format!("{name} {k}")) == Some(true) {
                return Err(SolverError::Unsupported(format!("{name} {k} of an exported variable")));
            }
        }
        let Some(id) = self.vars.id(name) else { return Ok(()) };
        let v = self.vars.by_id_mut(id);
        v.prev_values = vec![vec![0.0; v.values.len()]; 2];
        if params.logical(&format!("{name} calculate velocity")) != Some(true) {
            return Ok(());
        }
        let vel = format!("{name} velocity");
        if self.vars.resolve(&vel).is_some() {
            return Ok(());
        }
        let v = self.vars.by_id(id);
        let comps: Vec<String> = if v.dofs > 1 { (1..=v.dofs).map(|k| format!("{vel} {k}")).collect() } else { Vec::new() };
        let nv = Variable::new(&vel, v.kind, v.dofs, v.perm.clone(), vec![0.0; v.values.len()]);
        self.vars.add_with_components(nv, &comps)?;
        Ok(())
    }

    /// The end of `InitializeTimestep` (SolverBasics.F90:2817-2844): the
    /// histories of slot `ix`'s exported variables shift by one and take the
    /// current values, whatever the order of the time scheme. Skipped where
    /// the routine returns before it: without a matrix (no variable of the
    /// solver's own, a global one, `No Matrix`), for an eigen or harmonic
    /// analysis (`Solver % TimeOrder` 0; `Time Derivative Order = 0` is 1
    /// there, MainUtils.F90:2501) and with `Timestepping Method = none`.
    pub(crate) fn advance_exported_history(&mut self, ix: usize) {
        let slot = &self.slots[ix];
        let p = &slot.params;
        let on = |k: &str| p.logical(k) == Some(true);
        let matrix = slot.variable.is_some_and(|id| self.vars.by_id(id).kind != FieldKind::Global) && !on("no matrix");
        if !matrix
            || on("eigen analysis")
            || on("harmonic analysis")
            || p.string("timestepping method").is_some_and(|m| normalize_key(m) == "none")
        {
            return;
        }
        for name in exported_names(p) {
            let Some(id) = self.vars.id(&name) else { continue };
            let v = self.vars.by_id_mut(id);
            if v.prev_values.is_empty() {
                continue;
            }
            v.prev_values.rotate_right(1);
            v.prev_values[0].copy_from_slice(&v.values);
        }
    }

    /// `DerivateExportedVariables` at the end of each solver call:
    /// `<name> Velocity = (Values - PrevValues(:,1)) / dt` with the global
    /// `timestep size`, for the exported variables that keep a history and
    /// ask for it.
    pub(crate) fn derivate_exported_variables(&mut self, ix: usize) {
        let p = &self.slots[ix].params;
        let names: Vec<String> = exported_names(p)
            .into_iter()
            .filter(|n| p.logical(&format!("{n} calculate velocity")) == Some(true))
            .collect();
        for name in names {
            let dt = self.vars.scalar("timestep size").unwrap_or(1.0);
            let (Some(src), Some(dst)) = (self.vars.id(&name), self.vars.id(&format!("{name} velocity"))) else { continue };
            let v = self.vars.by_id(src);
            let Some(prev) = v.prev_values.first() else { continue };
            let velocity: Vec<f64> = v.values.iter().zip(prev).map(|(x, p)| (x - p) / dt).collect();
            self.vars.by_id_mut(dst).values = velocity;
        }
    }
}
