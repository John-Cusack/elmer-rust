//! `Apply Limiter`: the soft limiter `DefaultDirichletBCs` sets before the
//! boundary conditions (`DetermineSoftLimiter`, SolveCore.F90:7912). The
//! dofs whose value passes the `<var> Upper Limit` / `<var> Lower Limit` of
//! their element's body force are fixed at the limit, and leave the set
//! again when their nodal load (`CalculateLoads` of the assembled system,
//! kept in `<var> Contact Load`) pushes back; in the first nonlinear
//! iteration of the first timestep the set starts from the values, and in
//! the first nonlinear iteration of a later timestep it is kept as it is.
//!
//! The load of dof `ind` is read as `LoadValues(ind)`, `ind` the dof's
//! index in the solver variable, from the `Contact Load` field that
//! `CalculateLoads` fills in the field's own numbering: the two are the
//! same unless the variable's permutation has changed since the field was
//! made (CutFEM), and then the Fortran reads another node's load. That is
//! kept.
//!
//! A variable of several dofs is limited per component (`<var> k Lower
//! Limit`), its dof `dofs*(j-1)+k`; limits come from body forces (the bulk
//! elements) and boundary conditions (the boundary elements).
//!
//! With `Linear System Limiter` the limits are only gathered for the linear
//! solver (`PopulateLimiterValues`), and no dof is fixed.
//!
//! With `Apply Limiter Loads After` the nodal loads are added after the
//! limiter has read the loads of the system (see `limiter_loads_after`).
//!
//! Refused: the conservative and downstream options,
//! relative tolerances, the global active/passive conditions, given
//! initial or active sets.
//!
//! `Save Limiter` keeps the active sets in `<var> Contact Active`: -1 on
//! the dofs at their lower limit, +1 at their upper one, 0 elsewhere.

use std::sync::Arc;

use elmer_core::{normalize_key, ElemId, Params, NO_DOF};

use crate::error::SolverError;
use crate::solver::SolverCtx;
use crate::variable::Variable;

const CALLER: &str = "DetermineSoftLimiter";

/// `Var % LowerLimitActive` / `Var % UpperLimitActive` of the solver's
/// variable, kept between calls.
#[derive(Clone, Debug, Default)]
pub struct LimiterState {
    active: [Vec<bool>; 2],
    /// `Var % LowerLimit` and `Var % UpperLimit` of `PopulateLimiterValues`.
    bounds: [Option<Vec<f64>>; 2],
}

impl LimiterState {
    /// The dofs at their lower or upper limit; `None` before any limit.
    pub(crate) fn active_mask(&self) -> Option<Vec<bool>> {
        let [lower, upper] = &self.active;
        match (lower.is_empty(), upper.is_empty()) {
            (true, true) => None,
            (false, true) => Some(lower.clone()),
            (true, false) => Some(upper.clone()),
            (false, false) => Some(lower.iter().zip(upper).map(|(a, b)| *a || *b).collect()),
        }
    }

    /// The bound MPRGP takes (`itermethod_mprgp`): the lower limits if
    /// there are any, else the upper ones (`true` for upper).
    pub(crate) fn mprgp_bound(&self) -> Option<(Vec<f64>, bool)> {
        match &self.bounds {
            [Some(l), _] => Some((l.clone(), false)),
            [None, Some(u)] => Some((u.clone(), true)),
            _ => None,
        }
    }
}

impl SolverCtx<'_> {
    /// `DetermineSoftLimiter(Solver)`: the dofs to fix at their limits.
    pub(crate) fn determine_soft_limiter(&mut self) -> Result<Vec<(u32, f64)>, SolverError> {
        let p = self.params().clone();
        // DefUtils.F90:6290: a linear solver with limits of its own (MPRGP)
        // gets the limit values instead.
        if p.logical("linear system limiter") == Some(true) {
            let id = self.sim.slots[self.slot].variable.ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
            self.contact_load_variable(id)?;
            self.populate_limiter_values()?;
            return Ok(Vec::new());
        }
        for k in [
            "apply limiter conservative add after iterations",
            "apply limiter conservative remove after iterations",
            "apply limiter remove downstream",
            "limiter relative tolerance",
            "limiter global active condition",
            "limiter global passive condition",
        ] {
            if p.get(k).is_some_and(|v| !matches!(v, elmer_core::Value::Logical(false))) {
                return Err(SolverError::Unsupported(format!("Apply Limiter with {k}")));
            }
        }
        let id = self.sim.slots[self.slot].variable.ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        let (name, dofs) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs)
        };
        // `ComponentName(name, DOF)` of a string: `<name> <DOF>`.
        let comp_names: Vec<String> =
            if dofs == 1 { vec![name.clone()] } else { (1..=dofs).map(|k| format!("{name} {k}")).collect() };
        let it = |k: &str| self.sim.vars.scalar(k).map_or(1, |x| x.round() as i64);
        let (nonlin, coupled, time) = (it("nonlin iter"), it("coupled iter"), it("timestep"));
        let first_time = nonlin <= 1 && coupled <= 1 && time == 1;
        let mut freeze = time > 1 && nonlin <= 1 && coupled <= 1;
        if time == 1 && !first_time {
            freeze = p.logical("limiter passive first timestep") == Some(true);
        }
        let load_eps = p.real("limiter load tolerance").unwrap_or(1.0e-8);
        let val_eps = p.real("limiter value tolerance").unwrap_or(1.0e-8);
        let eq_sign = if p.logical("limiter load sign negative") == Some(true) { -1.0 } else { 1.0 };

        // CalculateLoads(Solver, Solver % Matrix, Var % Values, ...): A x - b
        // of the system as it is now, into `<var> Contact Load`, which has
        // the variable's dofs (and their components `<load> k`).
        let load_id = self.contact_load_variable(id)?;
        let temp = {
            let sys = self.sim.slots[self.slot].system.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no system"))?;
            let x = &self.sim.vars.by_id(id).values;
            let mut t = vec![0.0; sys.matrix.nrows];
            // `MatrixVectorMultiply` of a matrix CreateMatrix made with
            // `Ndeg = DOFs`: the blocked product for a vector variable.
            crate::matvec::crs_matrix_vector_multiply(&sys.matrix, dofs, x, &mut t);
            for (ti, bi) in t.iter_mut().zip(&sys.rhs) {
                *ti -= bi;
            }
            t
        };
        {
            let var_perm: Option<Arc<[u32]>> = self.sim.vars.by_id(id).perm.clone();
            let lv = self.sim.vars.by_id_mut(load_id);
            let lperm = lv.perm.clone();
            let n = lperm.as_ref().map_or(lv.values.len() / dofs, |p| p.len());
            for i in 0..n {
                let j = match &lperm {
                    Some(p) => p[i],
                    None => i as u32,
                };
                let k = match &var_perm {
                    Some(p) => p.get(i).copied().unwrap_or(NO_DOF),
                    None => i as u32,
                };
                if j != NO_DOF && k != NO_DOF {
                    for d in 0..dofs {
                        lv.values[j as usize * dofs + d] = temp[k as usize * dofs + d];
                    }
                }
            }
        }
        let loads = self.sim.vars.by_id(load_id).values.clone();

        let totsize = self.sim.vars.by_id(id).values.len();
        let nb = self.mesh.n_bulk();
        let n_all = nb + self.mesh.n_boundary();
        let mut fixed: Vec<(u32, f64)> = Vec::new();
        for upper in [0usize, 1] {
            let limit_sign = if upper == 0 { -eq_sign } else { eq_sign };
            let mut state = self.sim.slots[self.slot].limiter.take().unwrap_or_default();
            // `LimitDone`, for all the components of one direction.
            let mut done = vec![false; totsize];
            let (mut added, mut removed) = (0usize, 0usize);
            let mut direction_active = false;
            for (dof, cname) in comp_names.iter().enumerate() {
                let (limit_name, init_name, active_name) = if upper == 0 {
                    (format!("{cname} lower limit"), format!("{cname} lower initial"), format!("{cname} lower active"))
                } else {
                    (format!("{cname} upper limit"), format!("{cname} upper initial"), format!("{cname} upper active"))
                };
                let model = &self.sim.model;
                let any_bc = model.boundary_conditions.iter().any(|b| b.get(&limit_name).is_some());
                let any_bf = model.body_forces.iter().any(|b| b.get(&limit_name).is_some());
                if !(any_bc || any_bf) {
                    continue;
                }
                direction_active = true;
                for sec in model.body_forces.iter().chain(&model.initial_conditions).chain(&model.boundary_conditions) {
                    for k in [&init_name, &active_name, &format!("{active_name} initial")] {
                        if sec.get(k).is_some() {
                            return Err(SolverError::Unsupported(format!("Apply Limiter with {k}")));
                        }
                    }
                }
                if model.initial_conditions.iter().any(|ic| ic.get(&limit_name).is_some()) {
                    return Err(SolverError::Unsupported(format!("{limit_name} in an initial condition")));
                }
                self.info(CALLER, &format!("Applying limit: {limit_name}"), 8);
                if state.active[upper].len() != totsize {
                    state.active[upper] = vec![false; totsize];
                }
                (added, removed) = (0, 0);
                // `ElemFirst:ElemLast`: the bulk elements with a body-force
                // limit, the boundary elements with a BC one.
                let first = if any_bf { 0 } else { nb };
                let last = if any_bc { n_all } else { nb };
                for t in first..last {
                    let e = ElemId(t as u32);
                    let entity = if t < nb {
                        let body = match self.cutfem_body(e) {
                            Ok(b) => b,
                            Err(_) => self.sim.model.body_of_tag(self.mesh.element(e).tag).map_or(0, |b| b as i32),
                        };
                        if body <= 0 {
                            continue;
                        }
                        let Some(bf) = self.sim.model.body_params(body as usize).and_then(|b| b.body_force).cloned() else { continue };
                        bf
                    } else {
                        let Some(bc) = self.sim.model.bc_of_tag(self.mesh.element(e).tag) else { continue };
                        self.sim.model.boundary_conditions[bc - 1].clone()
                    };
                    let Some(lim) = self.real_at_nodes(&entity, &limit_name, e)? else { continue };
                    let nodes = self.mesh.element(e).nodes.to_vec();
                    for (i, &node) in nodes.iter().enumerate() {
                        let Some(slot) = self.sim.vars.by_id(id).slot(node) else { continue };
                        let ind = slot * dofs + dof;
                        if done[ind] {
                            continue;
                        }
                        let act = &mut state.active[upper];
                        let val = self.sim.vars.by_id(id).values[ind];
                        let over = |v: f64| if upper == 0 { v < lim[i] - val_eps } else { v > lim[i] + val_eps };
                        if first_time {
                            if over(val) {
                                added += 1;
                                act[ind] = true;
                            } else {
                                act[ind] = false;
                            }
                        } else if freeze {
                        } else if act[ind] {
                            let load = *loads.get(ind).ok_or_else(|| {
                                SolverError::fatal(CALLER, "a dof beyond the Contact Load field (out-of-bounds read in the Fortran)")
                            })?;
                            if limit_sign * load > limit_sign * load_eps {
                                removed += 1;
                                act[ind] = false;
                            }
                        } else if over(val) {
                            added += 1;
                            act[ind] = true;
                        }
                        if act[ind] {
                            fixed.push((ind as u32, lim[i]));
                            let v = &mut self.sim.vars.by_id_mut(id).values[ind];
                            *v = if upper == 0 { v.max(lim[i]) } else { v.min(lim[i]) };
                        }
                        done[ind] = true;
                    }
                }
            }
            if direction_active {
                let count = state.active[upper].iter().filter(|&&a| a).count();
                let which = if upper == 0 { "lower" } else { "upper" };
                self.info(CALLER, &format!("Number of {which} limited dofs for {name}: {count}"), 5);
                self.info(CALLER, &format!("Added {added} and removed {removed} dofs in contact set"), 6);
            }
            self.sim.slots[self.slot].limiter = Some(state);
        }
        // SolveCore.F90:8576: `Save Limiter`, the active sets as a field of
        // the variable's dofs and permutation, made at the first call.
        if p.logical("save limiter") == Some(true) {
            let save_name = normalize_key(&format!("{name} contact active"));
            let save_id = match self.sim.vars.id(&save_name) {
                Some(s) => s,
                None => {
                    self.info(CALLER, &format!("Creating field for contact: {name}"), 7);
                    let perm = self.sim.vars.by_id(id).perm.clone();
                    let v = Variable::new(&save_name, elmer_core::FieldKind::Nodal, dofs, perm, vec![0.0; totsize]);
                    if dofs > 1 {
                        let comps: Vec<String> = (1..=dofs).map(|k| format!("{save_name} {k}")).collect();
                        self.sim.vars.add_with_components(v, &comps)?
                    } else {
                        self.sim.vars.add(v)?
                    }
                }
            };
            let state = self.sim.slots[self.slot].limiter.clone().unwrap_or_default();
            let sv = self.sim.vars.by_id_mut(save_id);
            sv.values.iter_mut().for_each(|v| *v = 0.0);
            for (upper, mark) in [(0usize, -1.0), (1, 1.0)] {
                let act = &state.active[upper];
                if act.is_empty() {
                    continue;
                }
                if act.len() != sv.values.len() {
                    return Err(SolverError::fatal(CALLER, "Mismatch in size for LimitVar values!"));
                }
                for (v, &a) in sv.values.iter_mut().zip(act) {
                    if a {
                        *v = mark;
                    }
                }
            }
        }
        Ok(fixed)
    }

    /// `<var> Contact Load`, made as AddEquationBasics makes it for `Apply
    /// Limiter` (MainUtils.F90:2436): zero, with the variable's dofs,
    /// permutation and output flag (here at its first use).
    fn contact_load_variable(&mut self, id: crate::variable::VarId) -> Result<crate::variable::VarId, SolverError> {
        let (name, dofs) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs)
        };
        let load_name = normalize_key(&format!("{name} contact load"));
        Ok(match self.sim.vars.id(&load_name) {
            Some(l) => l,
            None => {
                // Made with the variable (AddEquationBasics): its own
                // permutation and size, before any CutFEM swap.
                let (perm, len) = match self.cutfem_original() {
                    Some((perm, len)) => (perm, len),
                    None => {
                        let v = self.sim.vars.by_id(id);
                        (v.perm.clone(), v.values.len())
                    }
                };
                let output = self.sim.vars.by_id(id).output;
                let mut lv = Variable::new(&load_name, elmer_core::FieldKind::Nodal, dofs, perm, vec![0.0; len]);
                lv.output = output;
                if dofs > 1 {
                    let comps: Vec<String> = (1..=dofs).map(|k| format!("{load_name} {k}")).collect();
                    self.sim.vars.add_with_components(lv, &comps)?
                } else {
                    self.sim.vars.add(lv)?
                }
            }
        })
    }

    /// `PopulateLimiterValues(Solver)` (SolverBasics.F90:1169): for each
    /// component and direction with a `<name> Lower Limit` / `<name> Upper
    /// Limit` in a body force or boundary condition, the dof's tightest
    /// limit over the elements that give one (bulk elements through their
    /// body's `Body Force`, boundary elements through their BC), the other
    /// dofs at `-+1/EPSILON`. Kept over the calls, as the Fortran keeps the
    /// variable's arrays.
    fn populate_limiter_values(&mut self) -> Result<(), SolverError> {
        const C: &str = "PopulateLimiterValues";
        let id = self.sim.slots[self.slot].variable.ok_or_else(|| SolverError::fatal(C, "solver has no variable"))?;
        let (name, dofs, totsize) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs, v.values.len())
        };
        let comp_names: Vec<String> =
            if dofs == 1 { vec![name.clone()] } else { (1..=dofs).map(|k| format!("{name} {k}")).collect() };
        let bigval = 1.0 / f64::EPSILON;
        let nb = self.mesh.n_bulk();
        let n_all = nb + self.mesh.n_boundary();
        let mut state = self.sim.slots[self.slot].limiter.take().unwrap_or_default();
        let r = (|| {
            for upper in [0usize, 1] {
                for (dof, cname) in comp_names.iter().enumerate() {
                    let limit_name = format!("{cname} {} limit", if upper == 0 { "lower" } else { "upper" });
                    let model = &self.sim.model;
                    let any_bc = model.boundary_conditions.iter().any(|b| b.get(&limit_name).is_some());
                    let any_bf = model.body_forces.iter().any(|b| b.get(&limit_name).is_some());
                    if !(any_bc || any_bf) {
                        continue;
                    }
                    self.info(C, &format!("Populating limit: {limit_name}"), 10);
                    let fill = if upper == 0 { -bigval } else { bigval };
                    let vals = state.bounds[upper].get_or_insert_with(Vec::new);
                    if vals.len() != totsize {
                        *vals = vec![fill; totsize];
                    }
                    let first = if any_bf { 0 } else { nb };
                    let last = if any_bc { n_all } else { nb };
                    for t in first..last {
                        let e = ElemId(t as u32);
                        let entity = if t < nb {
                            let Some(body) = self.sim.model.body_of_tag(self.mesh.element(e).tag) else { continue };
                            let Some(bf) = self.sim.model.body_params(body).and_then(|b| b.body_force).cloned() else { continue };
                            bf
                        } else {
                            let Some(bc) = self.sim.model.bc_of_tag(self.mesh.element(e).tag) else { continue };
                            self.sim.model.boundary_conditions[bc - 1].clone()
                        };
                        let Some(lim) = self.real_at_nodes(&entity, &limit_name, e)? else { continue };
                        let nodes = self.mesh.element(e).nodes.to_vec();
                        let vals = state.bounds[upper].as_mut().expect("made above");
                        for (i, &node) in nodes.iter().enumerate() {
                            let Some(slot) = self.sim.vars.by_id(id).slot(node) else { continue };
                            let ind = slot * dofs + dof;
                            vals[ind] = if upper == 0 { vals[ind].max(lim[i]) } else { vals[ind].min(lim[i]) };
                        }
                    }
                }
            }
            Ok(())
        })();
        self.sim.slots[self.slot].limiter = Some(state);
        r
    }
}
