//! `SaveScalars` (`fem/src/modules/SaveData/SaveScalars.F90`) as a scheduled
//! [`Solver`].
//!
//! One visit walks the `Variable n` / `Operator n` keywords the way the
//! Fortran does (an operator or variable that is left out is inherited from
//! the previous number), collects `(name, value)` pairs, appends one row to
//! the `.dat` file through `elmer-saveio`, stores every value in the
//! `Simulation` section for later solvers and exports `Target Variable n`
//! as a global variable.

use std::path::PathBuf;

use elmer_core::{normalize_key, ElemId, FieldKind, ParamMap, Params, Value};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::shape::Shape;
use elmer_saveio::fortran::{fortran_es_e, fortran_i};
use elmer_saveio::savedata::{append_text, scalar_column_name, NamesMeta, ScalarScope, ScalarsWriter};
use elmer_solver::fortran_fmt::g;
use elmer_solver::{Solver, SolverCtx, SolverError, VarHandle, VarId, Variable};

use crate::integrals::{
    bc_is_active, boundary_integrals, boundary_statistics, bulk_integral, node_mask, vector_mean_deviation,
    vector_statistics, BulkRequest, Fe,
};
use crate::plan::{parse_operator, MaskKind, OperKind, PseudoNorm, ScalarPlan};
use crate::view::{component_name, resolve, resolve_boundary, resolve_bulk, resolve_values, Resolved, VarView};

const CALLER: &str = "SaveScalars";

/// Variables the Fortran saves as integers (SaveScalars.F90:503-506).
const INTEGER_GLOBALS: [&str; 4] = ["timestep", "nonlin iter", "coupled iter", "run"];

/// The `ValueNames`/`Values` lists and the host-associated `VariableName` of
/// the Fortran: `AddToSaveList` overwrites that variable with its `Target
/// Variable n` lookup, which is blank when the keyword is absent. The
/// column names of the second and later boundary conditions of a boundary
/// operator therefore come out without a variable name.
#[derive(Default)]
struct SaveList {
    names: Vec<String>,
    values: Vec<f64>,
    integer: Vec<bool>,
    variable_name: String,
    /// `Parallel Reduce` in a parallel run: each value is reduced over the
    /// ranks as it is added.
    reduce: bool,
    /// The `ParallelOperator` argument of `AddToSaveList`, given by the
    /// operator branches; `None` reads `Parallel Operator <value index>`.
    par_oper: Option<String>,
}

/// `OperToParOperMap` (SaveScalars.F90:1581) for the operators reduced in
/// parallel here.
///
/// `None`: refused. `VectorStatistics` gives `rms` the global sum over the
/// rank's own count (SaveScalars.F90:1977 leaves it out of the reduced
/// counts) and `VectorMeanDeviation` does the same with its second count
/// (:2143-2147), so Elmer's value depends on the partitioning; `range` has
/// no reduction.
fn oper_to_par_oper(oper: &str) -> Option<&'static str> {
    Some(match oper {
        "max" | "max abs" | "boundary max" | "boundary max abs" => "max",
        "min" | "min abs" | "boundary min" | "boundary min abs" => "min",
        "sum" | "sum square" | "sum abs" => "sum",
        "boundary int" | "area" | "diffusive flux" | "convective flux" => "sum",
        // Reduced inside VectorStatistics.
        "mean" | "mean abs" | "mean square" | "variance" => "none",
        _ => return None,
    })
}

/// The permutation entries of `view` this rank counts in `VectorStatistics`
/// of `name` in a partitioned run: `NeighbourList(j) % Neighbours(1) ==
/// MyPE` of the matrix of the variable's solver (SaveScalars.F90:1894-1902,
/// 1940-1948). That list is indexed by matrix row, yet `j` is the entry's
/// slot: with several dofs per slot the owner of row `j` decides, as here,
/// not that of the slot's own rows. Other variables are refused.
fn owned_entries(ctx: &SolverCtx<'_>, name: &str, oper: &str, view: &VarView<'_>) -> Result<Option<Vec<bool>>, SolverError> {
    let Some(owned) = ctx.node_owned() else { return Ok(None) };
    if solver_variable(ctx, name) && view.ncomp == 1 && view.stride == 1 && view.n_perm() <= owned.len() {
        return Ok(Some(owned.to_vec()));
    }
    let rows = solver_matrix(ctx, name).and_then(|a| ctx.sim.backends.assembly.as_ref()?.rows_owned(a));
    match rows {
        Some(rows) => Ok(Some(entries_by_row(view, &rows))),
        None => Err(SolverError::Unsupported(format!(
            "SaveScalars: operator {oper} of '{name}' in parallel (only for a variable of a solver with a matrix)"
        ))),
    }
}

/// Per permutation entry, whether the matrix row of its slot's number is
/// owned (`rows`); an entry without a slot counts for nothing.
fn entries_by_row(view: &VarView<'_>, rows: &[bool]) -> Vec<bool> {
    (0..view.n_perm()).map(|i| view.slot(i).is_some_and(|j| rows.get(j).copied().unwrap_or(true))).collect()
}

/// `Var % Solver % Matrix` of a solver's own variable or one of its
/// components.
fn solver_matrix<'a>(ctx: &'a SolverCtx<'_>, name: &str) -> Option<&'a elmer_core::CsrMatrix<f64>> {
    let id = match ctx.sim.vars.resolve(name)? {
        VarHandle::Primary(id) | VarHandle::Component { parent: id, .. } => id,
    };
    let slot = ctx.sim.slots.iter().find(|s| s.variable == Some(id) && s.system.is_some())?;
    slot.system.as_ref().map(|s| &s.matrix)
}

/// `OperToParOperMap` for the mesh and meta operators: the counts sum over
/// the ranks, the rest are left as each rank has them. `None`: the
/// operator is not one of them (`bounding box` reduces each extent with
/// its own min or max).
/// Whether `name` is a solver's own variable with a matrix (its primary
/// variable or `<primary> Loads`): `Var % Solver % Matrix`, whose
/// `ParallelInfo` BoundaryStatistics asks for each node's owner.
fn solver_variable(ctx: &SolverCtx<'_>, name: &str) -> bool {
    let name = normalize_key(name);
    ctx.sim.slots.iter().any(|s| {
        s.system.is_some()
            && s.variable.is_some_and(|id| {
                let v = &ctx.sim.vars.by_id(id).name;
                *v == name || format!("{v} loads") == name
            })
    })
}

fn count_par_oper(oper: &str) -> Option<&'static str> {
    match oper {
        "nodes" | "elements" | "dofs" | "nans" | "partition checksum" | "partition neighbours checksum" => Some("sum"),
        "partitions" | "threads" | "cpu time" | "wall time" | "cpu memory" | "norm" | "nonlin change"
        | "steady state change" | "nonlin iter" | "nonlin converged" | "steady converged" => Some("none"),
        _ => None,
    }
}

/// `OperToParOperMap` for the bulk integrals: they sum over the ranks.
fn bulk_par_oper(oper: &str) -> &'static str {
    match oper {
        "int" | "int square" | "int abs" | "volume" | "potential energy" | "convective energy" | "diffusive energy" => "sum",
        // The means, the rms and the variance are reduced inside
        // BulkIntegrals.
        _ => "none",
    }
}

impl SaveList {
    fn add(&mut self, plan: &ScalarPlan, ctx: &mut SolverCtx<'_>, name: &str, val: f64, integer: bool) -> Result<(), SolverError> {
        self.names.push(name.to_lowercase());
        self.values.push(val);
        self.integer.push(integer);
        let n = self.values.len();
        // AddToSaveList's `ParallelReduction( Val, MPIOper )`.
        if self.reduce {
            let op = match &self.par_oper {
                Some(o) => Some(o.clone()),
                None => plan.section.string(&format!("parallel operator {n}")).map(normalize_key),
            };
            if let Some(op) = op {
                let mut b = [self.values[n - 1]];
                let reduced = match op.as_str() {
                    "sum" => {
                        ctx.comm.sum_f64(&mut b);
                        true
                    }
                    "min" => {
                        b[0] = -b[0];
                        ctx.comm.max_f64(&mut b);
                        b[0] = -b[0];
                        true
                    }
                    "max" => {
                        ctx.comm.max_f64(&mut b);
                        true
                    }
                    "mean" => {
                        ctx.comm.sum_f64(&mut b);
                        b[0] /= ctx.comm.size() as f64;
                        true
                    }
                    "none" => false,
                    other => {
                        ctx.warn(CALLER, &format!("Unknown parallel operator: {other}"));
                        false
                    }
                };
                if reduced {
                    self.values[n - 1] = b[0];
                    self.names[n - 1] = format!("{} : mpi_{op}", self.names[n - 1]);
                }
            }
        }
        let val = self.values[n - 1];
        let target = plan.section.string(&format!("target variable {n}"));
        self.variable_name = target.unwrap_or("").to_string();
        if let Some(target) = target {
            match ctx.sim.vars.get_mut(target) {
                Some(v) if v.kind == FieldKind::Global => v.values[0] = val,
                Some(_) => {
                    return Err(SolverError::fatal(
                        CALLER,
                        format!("Target Variable {n}: '{target}' exists and is not a global scalar"),
                    ))
                }
                None => {
                    ctx.sim.vars.add(Variable::global(target, val))?;
                }
            }
            ctx.info(CALLER, &format!("Defining: {target} = {}", self.names[n - 1]), 8);
        }
        Ok(())
    }
}

/// The `SaveScalars` solver.
pub struct SaveScalars {
    plan: ScalarPlan,
    fe: Option<Fe>,
    meta: fn() -> NamesMeta,
    writer: Option<ScalarsWriter>,
    closest: Option<Vec<usize>>,
    /// `Save Coordinate Elements` of exact coordinates (`ClosestIndex`).
    closest_elements: Option<Vec<Option<ElemId>>>,
}

impl SaveScalars {
    pub(crate) fn new(plan: ScalarPlan, fe: Option<Fe>, meta: fn() -> NamesMeta) -> Self {
        SaveScalars {
            plan,
            fe,
            meta,
            writer: None,
            closest: None,
            closest_elements: None,
        }
    }

    pub fn plan(&self) -> &ScalarPlan {
        &self.plan
    }

    fn fe(&self) -> Result<&Fe, SolverError> {
        self.fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("element basis and quadrature (elmer-fe)".into()))
    }
}

fn slot_index(ctx: &SolverCtx<'_>) -> usize {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().position(|s| s.id == id).expect("running solver has a slot")
}

/// `ListGetLogicalAnyBody` and friends: some section of the kind has
/// `name` true.
fn any_mask(ctx: &SolverCtx<'_>, kind: MaskKind, name: &str) -> bool {
    let m = &ctx.sim.model;
    let sections: &[ParamMap] = match kind {
        MaskKind::Body => &m.bodies,
        MaskKind::BodyForce => &m.body_forces,
        MaskKind::Material => &m.materials,
        MaskKind::None => return true,
    };
    sections.iter().any(|s| s.logical(name) == Some(true))
}

impl Solver for SaveScalars {
    /// `SaveScalars_init`: a solver that reports a norm gets the global
    /// variable `<Equation>_var`, unless the section names a `Variable`.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if !self.plan.reports_norm() || self.plan.section.get("variable").is_some() {
            return Ok(());
        }
        let eq = self.plan.equation.clone().unwrap_or_else(|| CALLER.to_string());
        let name = normalize_key(&format!("{eq}_var"));
        let id = match ctx.sim.vars.id(&name) {
            Some(id) => id,
            None => {
                let mut v = Variable::global(&name, 0.0);
                v.output = false;
                ctx.sim.vars.add(v)?
            }
        };
        let ix = slot_index(ctx);
        ctx.sim.slots[ix].variable = Some(id);
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        // SaveScalars.F90:283-325. In parallel with `Parallel Reduce` over
        // all ranks the values are reduced and rank 0 writes and echoes;
        // without it each rank keeps its own values (unreduced), only rank 0
        // echoes them, and each writes its own rows to `<file>.<rank>`
        // (ParallelWrite, WriteCore on every rank; SaveScalars.F90:1364).
        let parallel = ctx.comm.size() > 1;
        let mut reduce = false;
        if parallel {
            let p = &self.plan.section;
            if p.logical("slices reduce") == Some(true) || p.logical("times reduce") == Some(true) {
                return Err(SolverError::Unsupported("SaveScalars: Slices Reduce / Times Reduce".into()));
            }
            reduce = p.logical("parallel reduce") == Some(true);
            // Every rank would write the same `.csv` (SaveScalars.F90:1422).
            if !reduce && self.plan.filename.is_some() && self.plan.live_graph {
                return Err(SolverError::Unsupported(
                    "SaveScalars: Live Graph per-partition files in parallel (without Parallel Reduce)".into(),
                ));
            }
            // With `Parallel Reduce` the save coordinates are exact ones
            // (SaveScalars.F90:347).
            if !self.plan.save_points.is_empty() || (!reduce && !self.plan.save_coordinates.is_empty()) {
                return Err(SolverError::Unsupported(
                    "SaveScalars: Save Points, or Save Coordinates without Parallel Reduce, in parallel".into(),
                ));
            }
        }
        let write_core = ctx.comm.rank() == 0;
        ctx.info(CALLER, "-----------------------------------------", 4);
        ctx.info(CALLER, "Saving scalar values of various kinds", 4);

        let mut list = SaveList { reduce, ..SaveList::default() };
        self.collect(ctx, &mut list)?;
        if list.values.is_empty() {
            ctx.warn(CALLER, "Found no values to save");
            return Ok(());
        }
        ctx.info(CALLER, &format!("Found {} values to save in total", list.values.len()), 6);

        if self.plan.filename.is_some() && (write_core || (parallel && !reduce)) {
            self.write_files(ctx, &list, parallel && !reduce)?;
        }
        if self.plan.echo_values && write_core {
            ctx.info(CALLER, "Showing computed results:", 3);
            for (i, (n, v)) in list.names.iter().zip(&list.values).enumerate() {
                ctx.info(
                    CALLER,
                    &format!("{}: {n}{}", fortran_i(i as i64 + 1, 4), fortran_es_e(*v, 22, 12, Some(3))),
                    3,
                );
            }
        }

        // Data for later solvers in the Simulation section.
        for (n, v) in list.names.iter().zip(&list.values) {
            ctx.sim.model.simulation.insert(n, Value::real(*v));
        }
        self.set_pseudo_norm(ctx, &list)?;
        if let Some(i) = self.plan.cost_function_index.filter(|&i| i <= list.values.len()) {
            ctx.sim.model.simulation.insert("Cost Function", Value::real(list.values[i - 1]));
        }
        ctx.info(CALLER, "-----------------------------------------", 7);
        Ok(())
    }
}

impl SaveScalars {
    /// The `Variable n` / `Operator n` walk, then the point values and the
    /// scalars other solvers left in the Simulation section.
    fn collect(&mut self, ctx: &mut SolverCtx<'_>, list: &mut SaveList) -> Result<(), SolverError> {
        let plan = self.plan.clone();
        let p = &plan.section;
        let n_nodes = ctx.mesh.n_nodes();

        let mut got_var = true;
        let mut got_oper = false;
        let mut got_old_oper = false;
        let mut old_var: Option<String> = None;
        let mut old_variable_name = String::new();
        let mut old_oper0 = String::new();
        let mut old_mask = "save scalars".to_string();
        let mut nodal_oper = false;
        let mut got_nodal = false;
        let mut simulation_visited = false;
        let mut n = 0usize;

        while got_var || got_oper {
            got_oper = false;
            n += 1;
            let var_kw = p.string(&format!("variable {n}")).map(|s| normalize_key(s.trim_matches('"')));
            got_var = var_kw.is_some();
            list.variable_name = var_kw.clone().unwrap_or_default();

            let mut have_var = false;
            if got_var {
                let name = list.variable_name.clone();
                // Existence only: an operator that needs a nodal field refuses
                // an elemental or Gauss-point one when it resolves it.
                match resolve_values(&ctx.sim.vars, &name)? {
                    Some(Resolved::GlobalComponent(id, k)) => {
                        old_var = Some(name.clone());
                        old_variable_name = name.clone();
                        let val = ctx.sim.vars.by_id(id).values.get(k).copied().unwrap_or(0.0);
                        list.add(&plan, ctx, &format!("value: {name} scalar variable"), val, false)?;
                        continue;
                    }
                    Some(Resolved::Global(id)) => {
                        old_var = Some(name.clone());
                        old_variable_name = name.clone();
                        let v = ctx.sim.vars.by_id(id);
                        if v.dofs == 1 {
                            let (val, int) = (v.values[0], INTEGER_GLOBALS.contains(&name.as_str()));
                            list.add(&plan, ctx, &format!("value: {name} scalar variable"), val, int)?;
                        } else {
                            for j in 1..=v.dofs {
                                let val = ctx.sim.vars.by_id(id).values[j - 1];
                                let label = format!("value: {} scalar variable", component_name(&name, j));
                                list.add(&plan, ctx, &label, val, false)?;
                            }
                        }
                        continue;
                    }
                    Some(_) => {
                        have_var = true;
                        old_var = Some(name.clone());
                        old_variable_name = name;
                    }
                    None => {
                        if let Some(val) = ctx.simulation_params().real(&name) {
                            ctx.info(CALLER, &format!("Adding keyword from simulation section as variable: {name}"), 10);
                            list.add(&plan, ctx, &name, val, false)?;
                            simulation_visited = true;
                        } else {
                            ctx.warn(CALLER, &format!("Requested variable does not exist: {name}"));
                        }
                        continue;
                    }
                }
                let kw = p.logical(&format!("nodal variable {n}"));
                got_nodal = kw.is_some();
                nodal_oper = kw.unwrap_or(false);
            } else if old_var.is_some() {
                list.variable_name = old_variable_name.clone();
                have_var = true;
            }
            if let Some(b) = p.logical(&format!("nodal variable {n}")) {
                got_nodal = true;
                nodal_oper = b;
            }

            let oper_kw = p.string(&format!("operator {n}"));
            got_oper = oper_kw.is_some();
            let mut oper0 = oper_kw.map(|s| normalize_key(s.trim_matches('"'))).unwrap_or_default();
            if !got_oper && got_old_oper {
                oper0 = old_oper0.clone();
            }
            let mask_kw = p.string(&format!("mask name {n}")).map(normalize_key);
            let got_mask_name = mask_kw.is_some();
            let mask_name = match mask_kw {
                Some(m) => {
                    old_mask = m.clone();
                    m
                }
                None => old_mask.clone(),
            };
            if !(got_oper || got_var || got_mask_name) {
                continue;
            }
            if got_oper {
                old_oper0 = oper0.clone();
                got_old_oper = true;
            } else if got_old_oper {
                oper0 = old_oper0.clone();
                got_oper = true;
            } else {
                ctx.info(CALLER, &format!("No operator given for variable: {}", list.variable_name), 3);
                continue;
            }

            let op = parse_operator(&oper0)?;
            // `Coefficient n` (SaveScalars.F90:621): only the integrals use it.
            let coeff = p.string(&format!("coefficient {n}")).map(|c| c.trim_matches('"').to_string());
            let passive = p
                .integer("passive coordinate")
                .or_else(|| p.integer(&format!("passive coordinate {n}")))
                .filter(|&c| c > 0)
                .map(|c| c as usize);
            if op.mask != MaskKind::None && !any_mask(ctx, op.mask, &mask_name) {
                ctx.warn(CALLER, &format!("Masked operators require mask: {mask_name}"));
            }
            if matches!(op.oper.as_str(), "area" | "volume") && !have_var {
                // SaveScalars.F90:700 lets both pass without a variable, then
                // reads `Var % Perm` and `Var % Solver` of none.
                return Err(SolverError::Unsupported(format!("SaveScalars: Operator {n} = {} without a Variable", op.oper)));
            }
            if op.kind != OperKind::Mesh && !have_var {
                ctx.warn(CALLER, &format!("Operator > {} < requires variable", op.oper));
                continue;
            }
            let variable = list.variable_name.clone();
            let mut save_name = String::new();
            if have_var {
                save_name = format!("{}: {variable}", op.oper0);
                if got_mask_name {
                    save_name = format!("{save_name} mask {mask_name}");
                }
                if got_nodal {
                    save_name.push_str(if nodal_oper { " nodal" } else { " non-nodal" });
                }
            }

            // The mesh and meta operators pass `ParOper` (`Parallel Operator
            // n`, else OperToParOperMap) to AddToSaveList (SaveScalars.F90:624).
            // The counts are each rank's own: refused on a halo partitioning,
            // whose extra elements and nodes this port's mesh may not count
            // as Elmer's does.
            let count_oper = matches!(op.kind, OperKind::Mesh | OperKind::Meta)
                .then(|| count_par_oper(&op.oper))
                .flatten()
                .filter(|&m| m == "none" || ctx.sim.halo_elements().is_none() || op.oper.starts_with("partition "));
            if let (true, Some(map)) = (list.reduce, count_oper) {
                list.par_oper = Some(p.string(&format!("parallel operator {n}")).map_or_else(|| map.to_string(), normalize_key));
            } else if list.reduce
                && op.kind == OperKind::BoundaryStatistic
                && matches!(op.oper.as_str(), "boundary sum" | "boundary dofs")
                && solver_variable(ctx, &variable)
            {
                // `OperToParOperMap`: the sums over the ranks; each rank
                // counts the nodes it owns (BoundaryStatistics).
                list.par_oper = Some(p.string(&format!("parallel operator {n}")).map_or_else(|| "sum".to_string(), normalize_key));
            } else if list.reduce
                && (matches!(op.oper.as_str(), "boundary max" | "boundary max abs" | "boundary min" | "boundary min abs")
                    || (matches!(op.oper.as_str(), "boundary int" | "area" | "diffusive flux" | "convective flux")
                        && ctx.sim.halo_elements().is_none()))
            {
                // Each rank integrates its own boundary elements.
                let map = oper_to_par_oper(&op.oper).unwrap_or("none");
                list.par_oper = Some(p.string(&format!("parallel operator {n}")).map_or_else(|| map.to_string(), normalize_key));
            } else if list.reduce
                && op.oper != "bounding box"
                && !matches!(op.kind, OperKind::Statistic | OperKind::Deviation | OperKind::Bulk)
            {
                return Err(SolverError::Unsupported(format!("SaveScalars: operator {} in parallel", op.oper)));
            }
            match op.kind {
                OperKind::Mesh => {
                    self.mesh_operator(ctx, list, &plan, &op.oper, &variable)?;
                    list.par_oper = None;
                }
                OperKind::Meta => {
                    let (val, int) = meta_value(ctx, &variable, &op.oper)?;
                    list.add(&plan, ctx, &save_name, val, int)?;
                    list.par_oper = None;
                }
                OperKind::Statistic | OperKind::Deviation => {
                    if list.reduce {
                        let map = match op.kind {
                            OperKind::Statistic => oper_to_par_oper(&op.oper),
                            _ => None,
                        }
                        .ok_or_else(|| SolverError::Unsupported(format!("SaveScalars: operator {} in parallel", op.oper)))?;
                        list.par_oper =
                            Some(p.string(&format!("parallel operator {n}")).map_or_else(|| map.to_string(), normalize_key));
                    }
                    let val = {
                        let view = match resolve_values(&ctx.sim.vars, &variable)? {
                            Some(Resolved::Field(v)) => v,
                            Some(Resolved::Components { first, .. }) => first,
                            _ => return Err(SolverError::Unsupported(format!("SaveScalars: {} of a global variable", op.oper))),
                        };
                        // The node mask and the nodal range of a DG field
                        // run over its DG indexes (`Element % DgIndexes`).
                        if view.dg && (op.mask != MaskKind::None || got_nodal) {
                            return Err(SolverError::Unsupported(format!(
                                "SaveScalars: masked or nodal {} of the DG variable {variable}",
                                op.oper
                            )));
                        }
                        let mask = (op.mask != MaskKind::None)
                            .then(|| node_mask(ctx, op.mask, &mask_name, view.n_perm()));
                        // The extrema are the same over all of the rank's
                        // nodes, shared ones included.
                        let owned = match op.oper.as_str() {
                            "max" | "max abs" | "min" | "min abs" | "range" => None,
                            o => owned_entries(ctx, &variable, o, &view)?,
                        };
                        if op.kind == OperKind::Deviation {
                            vector_mean_deviation(&view, mask.as_deref(), owned.as_deref())
                        } else {
                            vector_statistics(
                                &view,
                                &op.oper,
                                got_nodal.then_some(nodal_oper),
                                mask.as_deref(),
                                n_nodes,
                                owned.as_deref(),
                                list.reduce.then_some(ctx.comm),
                            )
                        }
                    };
                    list.add(&plan, ctx, &save_name, val, false)?;
                    list.par_oper = None;
                }
                OperKind::Bulk => {
                    // Reduced in parallel by `OperToParOperMap` (the
                    // integrals sum): each rank integrates its own elements.
                    if list.reduce {
                        let par = p
                            .string(&format!("parallel operator {n}"))
                            .map(normalize_key)
                            .unwrap_or_else(|| bulk_par_oper(&op.oper).to_string());
                        if ctx.sim.halo_elements().is_some() {
                            return Err(SolverError::Unsupported(format!("SaveScalars: operator {} in parallel", op.oper)));
                        }
                        list.par_oper = Some(par);
                    }
                    let val = {
                        let view = match resolve_bulk(&ctx.sim.vars, &variable)? {
                            Some(Resolved::Field(v)) => v,
                            Some(Resolved::Components { first, .. }) => first,
                            _ => return Err(SolverError::Unsupported(format!("SaveScalars: {} of a global variable", op.oper))),
                        };
                        let req = BulkRequest {
                            oper: &op.oper,
                            mask: op.mask,
                            mask_name: &mask_name,
                            passive,
                            coeff: coeff.as_deref(),
                            reduce: list.reduce,
                        };
                        bulk_integral(ctx, self.fe()?, &view, &req)?
                    };
                    if let Some(c) = &coeff {
                        save_name = format!("{save_name} with {c}");
                    }
                    list.add(&plan, ctx, &save_name, val, false)?;
                    list.par_oper = None;
                }
                OperKind::BoundaryStatistic => {
                    if !ctx.sim.model.boundary_conditions.iter().any(|bc| bc_is_active(bc, &mask_name)) {
                        ctx.warn(CALLER, &format!("No flag > {mask_name} < active for operator: {}", op.oper));
                        continue;
                    }
                    let (mut val, count) = {
                        let view = match resolve(&ctx.sim.vars, &variable)? {
                            Some(Resolved::Field(v)) => v,
                            Some(Resolved::Components { first, .. }) => first,
                            _ => return Err(SolverError::Unsupported(format!("SaveScalars: {} of a global variable", op.oper))),
                        };
                        boundary_statistics(ctx, &view, &op.oper, &mask_name)?
                    };
                    if op.oper == "boundary mean" && count > 0 {
                        val /= count as f64;
                    }
                    let name = scalar_column_name(&op.oper, &variable, &ScalarScope::BcMask(mask_name.clone()));
                    list.add(&plan, ctx, &name, val, false)?;
                    list.par_oper = None;
                }
                OperKind::BoundaryIntegral => {
                    let active: Vec<bool> = ctx
                        .sim
                        .model
                        .boundary_conditions
                        .iter()
                        .map(|bc| bc_is_active(bc, &mask_name))
                        .collect();
                    if !active.iter().any(|&a| a) {
                        return Err(SolverError::fatal(
                            CALLER,
                            format!("No flag > {mask_name}< active for operator: {}", op.oper),
                        ));
                    }
                    let totals = {
                        // ComponentVar (SaveScalars.F90:472): `<name> 1` is the
                        // variable, `<name> 2` and `<name> 3` its Var2 and Var3.
                        let mut others = Vec::new();
                        let view = match resolve_boundary(&ctx.sim.vars, &variable)? {
                            Some(Resolved::Field(v)) => Some(v),
                            Some(Resolved::Components { first, count }) if op.oper == "convective flux" => {
                                for k in 2..=count {
                                    match resolve(&ctx.sim.vars, &format!("{variable} {k}"))? {
                                        Some(Resolved::Field(v)) => others.push(v),
                                        _ => {
                                            return Err(SolverError::Unsupported(format!(
                                                "SaveScalars: component {k} of '{variable}' is not a nodal field"
                                            )))
                                        }
                                    }
                                }
                                Some(first)
                            }
                            Some(Resolved::Components { .. }) => {
                                return Err(SolverError::Unsupported(format!(
                                    "SaveScalars: {} of a component variable",
                                    op.oper
                                )))
                            }
                            _ => None,
                        };
                        boundary_integrals(
                            ctx,
                            self.fe()?,
                            view.as_ref(),
                            &others,
                            &op.oper,
                            &mask_name,
                            passive,
                            coeff.as_deref(),
                        )?
                    };
                    for (j, _) in active.iter().enumerate().filter(|(_, &a)| a) {
                        let mut val = totals.fluxes[j];
                        if op.oper == "boundary int mean" && totals.areas[j] > 0.0 {
                            val /= totals.areas[j];
                        }
                        // The variable name here is whatever AddToSaveList left behind.
                        let name = scalar_column_name(&op.oper, &list.variable_name, &ScalarScope::Bc(j + 1));
                        list.add(&plan, ctx, &name, val, false)?;
                    }
                    // `Save Flux Range` (default true): the point flux range
                    // follows the per-BC values (SaveScalars.F90:888).
                    if (op.oper == "diffusive flux" || op.oper == "convective flux")
                        && plan.section.logical("save flux range").unwrap_or(true)
                    {
                        let var = list.variable_name.clone();
                        list.par_oper = list.reduce.then(|| "min".to_string());
                        list.add(&plan, ctx, &format!("min {}: {var}", op.oper), totals.range.0, false)?;
                        list.par_oper = list.reduce.then(|| "max".to_string());
                        list.add(&plan, ctx, &format!("max {}: {var}", op.oper), totals.range.1, false)?;
                    }
                    list.par_oper = None;
                }
            }
        }
        ctx.info(CALLER, &format!("Performed {} reduction operations", n.saturating_sub(1)), 7);

        self.eigen_values(ctx, list, &plan)?;
        self.point_values(ctx, list, &plan)?;

        // `Simulation Timing`: the time since the start (SaveScalars.F90:1203).
        if ctx.simulation_params().logical("simulation timing") == Some(true) {
            let (ct, rt) = crate::timing::since_start();
            list.add(&plan, ctx, "simulation: cpu time (s)", ct, false)?;
            list.add(&plan, ctx, "simulation: real time (s)", rt, false)?;
        }

        // Scalars other solvers left in the Simulation section.
        let prefix: String = plan.results_prefix.chars().take(4).collect();
        let mut found: Vec<(String, f64)> = ctx
            .simulation_params()
            .0
            .iter()
            .filter(|(k, _)| {
                let head: String = k.chars().take(4).collect();
                format!("{head:<4}") == format!("{prefix:<4}") && plan.results_prefix.len() <= 4
            })
            .filter_map(|(k, v)| match v {
                Value::Real { data, .. } => data.first().map(|x| (k.clone(), *x)),
                _ => None,
            })
            .collect();
        // In the order Elmer's list keeps them (stable: the rest as before).
        let sim = ctx.simulation_params().clone();
        found.sort_by_key(|(k, _)| elmer_solver::results::result_rank(&sim, k));
        for (k, v) in found {
            if simulation_visited && list.names.contains(&k.to_lowercase()) {
                continue;
            }
            list.add(&plan, ctx, &k, v, false)?;
        }

        // Free-form expressions with GetCReal, until the first one missing.
        let params = ctx.params().clone();
        for k in 1.. {
            let name = format!("Expression {k}");
            let Some(val) = ctx.creal(&params, &name)? else { break };
            list.add(&plan, ctx, &name, val, false)?;
        }

        // `Save Component Results` (default: whenever there are components):
        // the components' own result scalars.
        let comps = ctx.sim.model.components.clone();
        if plan.results_prefix.len() <= 4 && params.logical("save component results").unwrap_or(!comps.is_empty()) {
            for (i, c) in comps.iter().enumerate() {
                for (k, v) in &c.0 {
                    let head: String = k.chars().take(4).collect();
                    if format!("{head:<4}") != format!("{prefix:<4}") {
                        continue;
                    }
                    if let Value::Real { data, .. } = v {
                        if let Some(x) = data.first() {
                            list.add(&plan, ctx, &format!("component {}: {k}", i + 1), *x, false)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn mesh_operator(
        &self,
        ctx: &mut SolverCtx<'_>,
        list: &mut SaveList,
        plan: &ScalarPlan,
        oper: &str,
        variable: &str,
    ) -> Result<(), SolverError> {
        match oper {
            "partitions" => list.add(plan, ctx, "value: number of partitions", ctx.comm.size() as f64, true),
            // Run-dependent values, as the POSIX branch of CPUTime.c gives
            // them: `ru_utime`, `gettimeofday`, `ru_maxrss` (kB).
            "threads" => list.add(plan, ctx, "value: number of threads", 1.0, true),
            "cpu time" => list.add(plan, ctx, "value: cpu time (s)", crate::timing::cpu_time(), false),
            "wall time" => list.add(plan, ctx, "value: real time (s)", crate::timing::real_time(), false),
            "cpu memory" => list.add(plan, ctx, "value: maximum memory usage (kb)", crate::timing::cpu_memory(), false),
            // (MyPe+1) times the sum of the global node ids, or of every
            // node's neighbour partitions; 0 in a serial run.
            "partition checksum" => {
                let val = match ctx.sim.node_gids().filter(|_| ctx.comm.size() > 1) {
                    Some(g) => (ctx.comm.rank() + 1) as f64 * g.iter().map(|&x| x as f64).sum::<f64>(),
                    None => 0.0,
                };
                list.add(plan, ctx, "value: partition checksum", val, false)
            }
            "partition neighbours checksum" => {
                let val = match ctx.sim.node_parts().filter(|_| ctx.comm.size() > 1) {
                    Some(parts) => {
                        let mut v = 0.0;
                        for p in parts {
                            v += p.iter().map(|&r| r as f64).sum::<f64>();
                        }
                        (ctx.comm.rank() + 1) as f64 * v
                    }
                    None => 0.0,
                };
                list.add(plan, ctx, "value: partition neighbours checksum", val, false)
            }
            "nodes" => list.add(plan, ctx, &format!("{oper}: {variable}"), ctx.mesh.n_nodes() as f64, true),
            "elements" => list.add(plan, ctx, &format!("{oper}: {variable}"), ctx.mesh.n_bulk() as f64, true),
            "bounding box" => {
                let (mut lo, mut hi) = ([f64::MAX; 3], [-f64::MAX; 3]);
                for n in 0..ctx.mesh.n_nodes() as u32 {
                    let x = ctx.mesh.coord(n);
                    for d in 0..3 {
                        lo[d] = lo[d].min(x[d]);
                        hi[d] = hi[d].max(x[d]);
                    }
                }
                let ndim = if ctx.mesh.dim() > 2 { 3 } else { 2 };
                for (d, axis) in ["x", "y", "z"].iter().enumerate().take(ndim) {
                    // MinOper and MaxOper, whatever `Parallel Operator n` says.
                    list.par_oper = list.reduce.then(|| "min".to_string());
                    list.add(plan, ctx, &format!("{oper} min {axis}"), lo[d], false)?;
                    list.par_oper = list.reduce.then(|| "max".to_string());
                    list.add(plan, ctx, &format!("{oper} max {axis}"), hi[d], false)?;
                }
                Ok(())
            }
            _ => unreachable!("mesh operator {oper} is classified in plan.rs"),
        }
    }

    /// `Save Points` and the nearest nodes of `Save Coordinates`: every
    /// scalar field with `Output` set, at each node (SaveScalars.F90:1000).
    /// `Save Eigenvalues` / `Save Eigenfrequencies` (SaveScalars.F90:940):
    /// every eigenpair of every solver with an eigen analysis, in solver
    /// order, skipping a `Linear System Solver Disabled` one. A frequency is
    /// `sqrt(lambda) / 2 pi`, negative for a negative eigenvalue.
    fn eigen_values(&mut self, ctx: &mut SolverCtx<'_>, list: &mut SaveList, plan: &ScalarPlan) -> Result<(), SolverError> {
        let sec = &plan.section;
        let either = |a: &str, b: &str| sec.logical(a).or_else(|| sec.logical(b)).unwrap_or(false);
        let save_value = either("save eigenvalues", "save eigen values");
        let save_freq = either("save eigenfrequencies", "save eigen frequencies");
        if !(save_value || save_freq) {
            return Ok(());
        }
        if list.reduce {
            return Err(SolverError::Unsupported("SaveScalars: eigenvalues in parallel".into()));
        }
        let complex = either("complex eigen values", "complex eigenvalues");
        let mut found = 0usize;
        let mut rows: Vec<(String, f64)> = Vec::new();
        for slot in &ctx.sim.slots {
            if slot.params.logical("linear system solver disabled") == Some(true) || slot.nof_eigen == 0 {
                continue;
            }
            let values = slot.variable.map(|id| ctx.sim.vars.by_id(id).eigen_values.clone()).unwrap_or_default();
            for k in 1..=slot.nof_eigen {
                let z = values.get(k - 1).copied().unwrap_or_default();
                found += 1;
                if save_value {
                    rows.push((format!("eigen: re value {k}"), z.re));
                    if complex {
                        rows.push((format!("eigen: im value {k}"), z.im));
                    }
                }
                if save_freq {
                    let f = if z.re >= 0.0 { z.re.sqrt() } else { -(-z.re).sqrt() } / (2.0 * std::f64::consts::PI);
                    rows.push((format!("eigen: frequency {k} [hz]"), f));
                }
            }
        }
        for (name, val) in rows {
            list.add(plan, ctx, &name, val, false)?;
        }
        ctx.info(CALLER, &format!("Found {found} Eigenvalues"), 4);
        Ok(())
    }

    fn point_values(&mut self, ctx: &mut SolverCtx<'_>, list: &mut SaveList, plan: &ScalarPlan) -> Result<(), SolverError> {
        if plan.save_points.is_empty() && plan.save_coordinates.is_empty() {
            return Ok(());
        }
        let exact = plan.exact_coordinates || list.reduce;
        if exact && list.reduce && !plan.exact_coordinates {
            ctx.warn(CALLER, "Only Exact Save Coordinates works in parallel, enforcing...");
        }
        let mut nodes: Vec<usize> = Vec::new();
        for &l in &plan.save_points {
            if l < 0 || l as usize > ctx.mesh.n_nodes() {
                return Err(SolverError::fatal(CALLER, format!("Save Points: node {l} is not in the mesh")));
            }
            nodes.push(l as usize);
        }
        // `Moving Mesh`: the points are searched again at every visit
        // (SaveScalars.F90:206, 355, 383).
        if plan.section.logical("moving mesh") == Some(true) {
            self.closest = None;
            self.closest_elements = None;
        }
        // Elmer tabulates the eigenvectors of a variable that has them, not
        // its values (SaveScalars.F90:1019).
        if let Some((_, v)) = ctx.sim.vars.iter().find(|(_, v)| v.output && v.kind != FieldKind::Global && !v.eigen_vectors.is_empty()) {
            return Err(SolverError::Unsupported(format!("SaveScalars: point values of the eigenvectors of '{}'", v.name)));
        }
        if self.closest.is_none() && !exact {
            let mesh = ctx.mesh;
            let found = plan
                .save_coordinates
                .iter()
                .map(|c| {
                    let mut best = (f64::MAX, 0usize);
                    for n in 0..mesh.n_nodes() {
                        let x = mesh.coord(n as u32);
                        let d: f64 = (0..3).map(|k| (x[k] - c[k]).powi(2)).sum();
                        if d < best.0 {
                            best = (d, n + 1);
                        }
                    }
                    best.1
                })
                .collect();
            self.closest = Some(found);
        }
        nodes.extend(self.closest.iter().flatten());

        for l in nodes {
            if l == 0 {
                continue;
            }
            // The mesh coordinates come first, then the variables in
            // registration order; vector fields appear as their components.
            let mut entries: Vec<(String, Option<f64>)> = Vec::new();
            let x = ctx.mesh.coord(l as u32 - 1);
            for (k, c) in x.iter().enumerate() {
                entries.push((format!("coordinate {}", k + 1), Some(*c)));
            }
            for (_, v) in ctx.sim.vars.iter() {
                if !v.output || v.kind == FieldKind::Global {
                    continue;
                }
                let slot = match v.kind {
                    FieldKind::Nodal => v.slot(l as u32 - 1),
                    // SaveScalars.F90:1069 reads `Var % Perm(l)` whatever
                    // the variable's kind, so for a Gauss-point field the
                    // node number indexes its element offsets: `Perm(l)` is
                    // the 1-based point count before element `l`, read only
                    // when positive.
                    FieldKind::Ip => v
                        .perm
                        .as_deref()
                        .and_then(|p| p.get(l - 1))
                        .filter(|&&o| o > 0)
                        .map(|&o| o as usize - 1),
                    _ => {
                        return Err(SolverError::Unsupported(format!(
                            "SaveScalars: point values of {:?} variable '{}'",
                            v.kind, v.name
                        )))
                    }
                };
                for k in 0..v.dofs {
                    let name = if v.dofs == 1 { v.name.clone() } else { component_name(&v.name, k + 1) };
                    entries.push((name, slot.map(|s| v.values[s * v.dofs + k])));
                }
            }
            for (name, val) in entries {
                if let Some(val) = val {
                    list.add(plan, ctx, &format!("value: {name} at node {l}"), val, false)?;
                }
            }
        }
        let n_coords = if exact { 0 } else { plan.save_coordinates.len() };
        if plan.save_points.len() + n_coords > 0 {
            ctx.info(CALLER, &format!("Tabulated all field values at {} points", plan.save_points.len() + n_coords), 3);
        }
        if exact {
            self.exact_values(ctx, list, plan)?;
        }
        Ok(())
    }

    /// The values at `Exact Coordinates` (SaveScalars.F90:1106): every
    /// output nodal variable of one dof, the mesh coordinates first,
    /// interpolated in the element holding the point and named by its
    /// global index. In parallel the ranks without the element give
    /// `-HUGE`, and the element index and the values take their maximum.
    fn exact_values(&mut self, ctx: &mut SolverCtx<'_>, list: &mut SaveList, plan: &ScalarPlan) -> Result<(), SolverError> {
        if self.closest_elements.is_none() {
            ctx.info(CALLER, "Searching for elements containing save coordinates", 8);
            let found = plan
                .save_coordinates
                .iter()
                .map(|&c| closest_element_in_mesh(ctx, c))
                .collect::<Result<Vec<_>, _>>()?;
            self.closest_elements = Some(found);
        }
        let elements = self.closest_elements.clone().unwrap_or_default();
        let mut vars: Vec<VarId> = Vec::new();
        for (id, v) in ctx.sim.vars.iter() {
            if !v.output || v.kind == FieldKind::Global || v.values.len() == v.dofs {
                continue;
            }
            if v.kind != FieldKind::Nodal {
                return Err(SolverError::Unsupported(format!(
                    "SaveScalars: exact coordinate values of {:?} variable '{}'",
                    v.kind, v.name
                )));
            }
            if v.dofs > 1 {
                return Err(SolverError::Unsupported(format!(
                    "SaveScalars: exact coordinate values with the vector variable '{}'",
                    v.name
                )));
            }
            vars.push(id);
        }
        list.par_oper = Some("max".to_string());
        for (k, &c) in plan.save_coordinates.iter().enumerate() {
            let l = elements[k];
            let mut lpar = [l.map_or(0.0, |e| ctx.element_gid(e) as f64)];
            if list.reduce {
                ctx.comm.max_f64(&mut lpar);
            }
            if lpar[0] == 0.0 {
                continue;
            }
            let lpar = lpar[0] as u64;
            // PointInElement( GlobalEps = 1, LocalEps = 0.1 ) for the
            // local coordinates, then ElementInfo's basis.
            let at = match l {
                Some(e) => {
                    let el = ctx.mesh.element(e);
                    let shape = Shape::get(el.etype.0).ok_or_else(|| {
                        SolverError::Unsupported(format!("SaveScalars: save coordinates in element type {}", el.etype.0))
                    })?;
                    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                    let tol = PointTol { global: Some(1.0), local: Some(0.1), ..PointTol::default() };
                    let probe = point_in_element(shape, &xyz, c, tol, false, ctx.mesh.dim());
                    let mut basis = vec![0.0; xyz.len()];
                    shape.basis(probe.uvw, &mut basis);
                    Some((el.nodes.to_vec(), xyz, basis))
                }
                None => None,
            };
            let mut entries: Vec<(String, f64)> = Vec::new();
            for d in 0..3 {
                let val = at.as_ref().map_or(-f64::MAX, |(_, xyz, basis)| {
                    let mut acc = 0.0;
                    for (b, x) in basis.iter().zip(xyz) {
                        acc += b * x[d];
                    }
                    acc
                });
                entries.push((format!("coordinate {}", d + 1), val));
            }
            for &id in &vars {
                let v = ctx.sim.vars.by_id(id);
                let val = at.as_ref().map_or(-f64::MAX, |(nodes, _, basis)| {
                    let slots: Vec<Option<usize>> = nodes.iter().map(|&n| v.slot(n)).collect();
                    if slots.iter().all(Option::is_some) {
                        let mut acc = 0.0;
                        for (b, s) in basis.iter().zip(&slots) {
                            acc += b * v.values[s.expect("all present")];
                        }
                        acc
                    } else {
                        0.0
                    }
                });
                entries.push((v.name.clone(), val));
            }
            for (name, val) in entries {
                list.add(plan, ctx, &format!("value: {name} in element {lpar}"), val, false)?;
            }
        }
        list.par_oper = None;
        ctx.info(CALLER, &format!("Tabulated points within {} elements", plan.save_coordinates.len()), 3);
        Ok(())
    }

    /// `per_rank`: the rows go to `<file>.<rank>` (ParallelWrite without
    /// `Parallel Reduce`), the names file to `<file>.names` from every rank
    /// as the Fortran writes it.
    fn write_files(&mut self, ctx: &mut SolverCtx<'_>, list: &SaveList, per_rank: bool) -> Result<(), SolverError> {
        let visited = ctx.sim.slots[slot_index(ctx)].times_visited;
        let (display, path) = output_path(ctx, self.plan.filename.as_deref().unwrap_or_default(), &self.plan, visited == 0)?;
        if self.writer.is_none() {
            let mut meta = (self.meta)();
            meta.simulation_comment = ctx.simulation_params().string("comment").map(str::to_string);
            meta.comment = self.plan.section.string("comment").map(str::to_string);
            let mut w = ScalarsWriter::new(&path, &display, meta).with_file_append(self.plan.file_append);
            if self.plan.line_marker != 0 {
                w = w.with_line_marker(self.plan.line_marker);
            }
            if per_rank {
                w = w.with_rows_path(&PathBuf::from(format!("{}.{}", path.display(), ctx.comm.rank())));
            }
            self.writer = Some(w);
        }
        ctx.info(CALLER, &format!("Saving values to file: {display}"), 4);
        let row: Vec<(String, f64, bool)> = list
            .names
            .iter()
            .zip(&list.values)
            .zip(&list.integer)
            .map(|((n, v), i)| (n.clone(), *v, *i))
            .collect();
        self.writer
            .as_mut()
            .expect("created above")
            .row_flagged(&row)
            .map_err(|e| SolverError::fatal(CALLER, format!("Could not save {display}: {e}")))?;

        if visited == 0 && self.plan.file_append && self.plan.line_marker != 0 {
            if let Some(comment) = self.plan.section.string("comment") {
                let text = format!("{}: {comment}\n", fortran_i(self.plan.line_marker.into(), 6));
                append_text(&PathBuf::from(format!("{}.marker", path.display())), &text, true)
                    .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
            }
        }
        if self.plan.live_graph {
            let csv = PathBuf::from(format!("{}.csv", path.display()));
            let append = visited > 0 || self.plan.file_append;
            let mut text = String::new();
            if !append {
                text.push_str(&list.names.join(","));
                text.push('\n');
            }
            let cells: Vec<String> = list.values.iter().map(|v| fortran_es_e(*v, 22, 12, Some(3))).collect();
            text.push_str(&cells.join(","));
            text.push('\n');
            append_text(&csv, &text, append).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        }
        Ok(())
    }

    /// `SetPseudoNorm` (SaveScalars.F90:3434).
    fn set_pseudo_norm(&self, ctx: &mut SolverCtx<'_>, list: &SaveList) -> Result<(), SolverError> {
        let Some(spec) = &self.plan.pseudo_norm else { return Ok(()) };
        let nvalues = list.values.len();
        let norm = match spec {
            PseudoNorm::Name(name) => match list.names.iter().position(|n| n == name) {
                Some(i) => {
                    ctx.info(CALLER, &format!("Associating scalar {} to norm!", i + 1), 8);
                    Some(list.values[i])
                }
                None => {
                    ctx.warn(CALLER, &format!("Could not find scalar for norm: {name}"));
                    None
                }
            },
            PseudoNorm::Index(i) => (*i <= nvalues).then(|| list.values[i - 1]),
            PseudoNorm::Reference(refs) => {
                if refs.len() > nvalues {
                    return Err(SolverError::fatal(
                        CALLER,
                        "Size of \"Reference Values\" bigger than computed values!",
                    ));
                }
                let sum: f64 = refs
                    .iter()
                    .zip(&list.values)
                    .map(|(r, v)| {
                        if r.abs() > f64::EPSILON {
                            let c = v / r;
                            c.max(1.0 / c)
                        } else {
                            1.0 + v.abs()
                        }
                    })
                    .sum();
                Some(sum / refs.len() as f64)
            }
        };
        let Some(norm) = norm else { return Ok(()) };
        if matches!(spec, PseudoNorm::Reference(_)) {
            // By construction the reference norm is 1 (ListAddNewConstReal).
            let ix = slot_index(ctx);
            if ctx.sim.slots[ix].params.get("reference norm").is_none() {
                ctx.sim.slots[ix].params.insert("Reference Norm", Value::real(1.0));
            }
        }
        let ix = slot_index(ctx);
        if let Some(id) = ctx.sim.slots[ix].variable {
            set_variable_norm(ctx, id, norm);
        }
        // `Name` is the equation name for the indexed and named norms. The
        // `Reference Values` branch never sets it, so the line ends empty.
        let name = match spec {
            PseudoNorm::Reference(_) => String::new(),
            _ => self.plan.equation.clone().unwrap_or_else(|| CALLER.to_string()),
        };
        let msg = format!("SS (ITER=1) (NRM,RELC): ({}{} ) :: {name}", g(norm, 15, 8), g(0.0, 15, 8));
        ctx.info("ComputeChange", &msg, 3);
        Ok(())
    }
}

pub(crate) fn set_variable_norm(ctx: &mut SolverCtx<'_>, id: VarId, norm: f64) {
    let v = ctx.sim.vars.by_id_mut(id);
    v.values.iter_mut().for_each(|x| *x = norm);
    v.conv.norm = norm.abs();
}

/// `norm`, `nonlin change`, `dofs`, ... of a primary variable.
fn meta_value(ctx: &SolverCtx<'_>, variable: &str, oper: &str) -> Result<(f64, bool), SolverError> {
    let id = ctx.sim.vars.id(variable).ok_or_else(|| {
        SolverError::Unsupported(format!("SaveScalars: '{oper}' of '{variable}', which is not a primary variable"))
    })?;
    let v = ctx.sim.vars.by_id(id);
    Ok(match oper {
        "norm" => (v.conv.norm, false),
        "nonlin change" => (v.conv.nonlin_change, false),
        "steady state change" => (v.conv.steady_change, false),
        "nonlin iter" => (v.conv.nonlin_iter as f64, true),
        "nonlin converged" => (v.conv.nonlin_converged as f64, true),
        "steady converged" => (v.conv.steady_converged as f64, true),
        "dofs" => (v.values.len() as f64, true),
        "nans" => (v.values.iter().filter(|x| x.is_nan()).count() as f64, true),
        _ => unreachable!("meta operator {oper} is classified in plan.rs"),
    })
}

/// `SolverOutputDirectory` (SaveUtils.F90:788) plus the `Partition
/// Numbering` suffix: the file name as it appears in the metadata and the
/// path to write. Creates a one-level directory on the first visit.
pub(crate) fn output_path(
    ctx: &SolverCtx<'_>,
    filename: &str,
    plan: &ScalarPlan,
    first_visit: bool,
) -> Result<(String, PathBuf), SolverError> {
    let mut file = filename.to_string();
    if plan.partition_numbering {
        let np = ctx.comm.size();
        file = match file.rfind('.') {
            Some(i) => format!("{}_np{np}{}", &file[..i], &file[i..]),
            None => format!("{file}_np{np}"),
        };
    }
    split_output_path(ctx, plan.section.string("output directory"), &file, first_visit)
}

pub(crate) fn split_output_path(
    ctx: &SolverCtx<'_>,
    solver_dir: Option<&str>,
    filename: &str,
    first_visit: bool,
) -> Result<(String, PathBuf), SolverError> {
    let found = solver_dir.or_else(|| ctx.simulation_params().string("output directory"));
    // `IF(.NOT. Found) OutputDirectory = TRIM(OutputPath)`: the Header's
    // `Results Directory` ("." when not given).
    let output_path = ctx.sim.model.header.string("results directory").map(str::trim).filter(|s| !s.is_empty()).unwrap_or(".");
    let mut dir = found.unwrap_or(output_path).trim().to_string();
    let mut nd = if found.is_none() && dir == "." { 0 } else { dir.len() };
    let abs = filename.contains(':') || filename.starts_with('/') || filename.starts_with('\\');
    if nd > 0 && !abs {
        if let Some(rest) = dir.strip_prefix("~/") {
            if let Ok(home) = std::env::var("HOME") {
                dir = format!("{home}/{rest}");
                nd = dir.len();
            }
        }
        if first_visit {
            let _ = std::fs::create_dir(&dir);
        }
    }
    let mut file = filename.to_string();
    if let Some(n) = file.find('/').map(|i| i + 1).filter(|&n| n > 2) {
        if abs || nd == 0 {
            dir = file[..n - 1].to_string();
        } else {
            dir = format!("{dir}/{}", &file[..n - 1]);
        }
        file = file[n..].to_string();
        if first_visit {
            let _ = std::fs::create_dir(&dir);
        }
    }
    if ctx.simulation_params().logical("output partitioning directory") == Some(true) {
        return Err(SolverError::Unsupported("Output Partitioning Directory".into()));
    }
    let display = format!("{dir}/{file}");
    let path = PathBuf::from(&display);
    Ok((display, path))
}

/// `ClosestElementInMesh` (MeshBasics.F90:6871): the first bulk element
/// holding `c`, else the one closest in local coordinates when it passes
/// a looser test; `None` on a rank where it is elsewhere. Collective.
pub(crate) fn closest_element_in_mesh(ctx: &SolverCtx<'_>, c: [f64; 3]) -> Result<Option<ElemId>, SolverError> {
    let dim = ctx.mesh.dim();
    let probe = |e: ElemId, tol: PointTol| -> Result<elmer_interp::geom::Probe, SolverError> {
        let el = ctx.mesh.element(e);
        let shape = Shape::get(el.etype.0)
            .ok_or_else(|| SolverError::Unsupported(format!("SaveScalars: save coordinates in element type {}", el.etype.0)))?;
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
        Ok(point_in_element(shape, &xyz, c, tol, false, dim))
    };
    let mut min_dist = f64::MAX;
    let mut l = None;
    let mut hit = false;
    for e in (0..ctx.mesh.n_bulk() as u32).map(ElemId) {
        let p = probe(e, PointTol::default())?;
        if p.distance < min_dist {
            min_dist = p.distance;
            l = Some(e);
        }
        if p.inside {
            hit = true;
            break;
        }
    }
    let mut hits = [if hit { 1.0 } else { 0.0 }];
    ctx.comm.sum_f64(&mut hits);
    if hits[0] < 0.5 {
        let mut cands = [if l.is_some() { 1.0 } else { 0.0 }];
        ctx.comm.sum_f64(&mut cands);
        if let Some(e) = l {
            let tol = if cands[0] > 1.5 {
                PointTol { global: Some(1.0e-3), local: Some(1.0e-4), ..PointTol::default() }
            } else {
                PointTol { global: Some(1.0), local: Some(0.1), ..PointTol::default() }
            };
            hit = probe(e, tol)?.inside;
        }
        let mut hits = [if hit { 1.0 } else { 0.0 }];
        ctx.comm.sum_f64(&mut hits);
        if hits[0] < 0.5 {
            ctx.warn("ClosestElementInMesh", &format!("Coordinate not found in any of the elements! {c:?}"));
        }
    }
    Ok(if hit { l } else { None })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// SaveScalars.F90:1936-1943: an entry in slot `j` (1-based) counts by
    /// `nlist(j)`, the owner of matrix row `j`, whatever the dofs per slot.
    #[test]
    fn a_component_counts_by_the_owner_of_the_row_numbered_as_its_slot() {
        let values = [1.0, -1.0, 2.0, -2.0, 4.0, -4.0];
        let perm = [2, elmer_core::NO_DOF, 0, 1];
        let view = VarView { values: &values, perm: Some(&perm), stride: 2, offset: 0, ncomp: 1, elemental: false, dg: false, ip: false };
        // Rows 1 and 2 (slot 1) are ours, rows 3 to 6 are not.
        let rows = [true, true, false, false, false, false];
        let owned = entries_by_row(&view, &rows);
        assert_eq!(owned, [false, false, true, true]);
        assert_eq!(vector_statistics(&view, "sum", None, None, 4, Some(&owned), None), 3.0);
    }
}
