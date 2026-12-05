//! `FourierLossSolver` (FourierLoss.F90): an on-the-fly Fourier series of a
//! transient target field over a cycle of the base frequency, and at the end
//! of each cycle the losses `sum_j C_i(f_j) f_j^a_i |F_j|^b_i` of its
//! components, integrated over the elements (`res: fourier loss ...`), as
//! the r.h.s. of a mass matrix (`Nodal Fourier Loss`), its solution
//! (`Fourier Loss`) and the element-wise projection (`Fourier Loss e`).
//!
//! [`init_section`] is `FourierLossSolver_init`. Ported: a target used
//! directly with one DOF (`Target Variable Direct`) and the curl of a
//! lowest-order (non-Piola) `n:1 e:1` AV target in 3D. Refused: the curl of
//! a nodal target (3D three-component or 2D `Az`), separate components with
//! nodal fields or nodal losses, `Discontinuous Galerkin`, `Series Loss
//! Filename`, loss coefficients that are not constants or linear tables,
//! and parallel runs.

use std::f64::consts::PI;
use std::sync::Arc;

use elmer_core::{ElemId, FieldKind, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, VarId};

const CALLER: &str = "FourierLossSolver";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("FourierLoss", "FourierLossSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(FourierLoss::default()))
}

/// Whether `params` runs `FourierLossSolver`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

fn fatal(msg: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, msg)
}

/// `NextFreeKeyword('Exported Variable ', SolverParams)`.
fn next_exported(p: &ParamMap) -> String {
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    format!("Exported Variable {k}")
}

/// The number of components: the largest `i <= 10` such that every
/// `Harmonic Loss Coefficient 1..i` is in some material
/// (FourierLoss.F90:66-73, 194-201).
fn n_components(materials: &[ParamMap]) -> usize {
    let mut n = 0;
    for i in 1..=10 {
        if materials.iter().any(|m| m.get(&format!("harmonic loss coefficient {i}")).is_some()) {
            n = i;
        } else {
            break;
        }
    }
    n
}

/// `FourierLossSolver_init` (FourierLoss.F90:31-125), but for the `res:`
/// keys, which [`FourierLoss::init`] adds: `Variable = -nooutput
/// FourierTmp` unless given, `Calculate Elemental Fields` when neither
/// nodal nor elemental fields are asked for, and the exported `Fourier
/// Loss`, `-dg Fourier Loss e` (`[...:Ncomp]` with `Separate Loss
/// Components`) and `Nodal Fourier Loss`.
pub fn init_section(p: &mut ParamMap, materials: &[ParamMap]) {
    let ncomp = n_components(materials);
    if p.get("variable").is_none() {
        p.insert("Variable", Value::Str("-nooutput FourierTmp".into()));
    }
    let nodal = p.logical("calculate nodal fields");
    let elemental = p.logical("calculate elemental fields");
    let nodal_found = p.get("calculate nodal fields").is_some();
    let elemental_found = p.get("calculate elemental fields").is_some();
    let mut elemental = elemental == Some(true);
    if !(nodal_found || elemental_found) {
        elemental = true;
        p.insert("Calculate Elemental Fields", Value::Logical(true));
    }
    let separate = p.logical("separate loss components") == Some(true);
    if nodal == Some(true) {
        let s = if separate { format!("Fourier Loss[Fourier Loss:{ncomp}]") } else { "Fourier Loss".into() };
        let k = next_exported(p);
        p.insert(&k, Value::Str(s));
    }
    if elemental {
        let s = if separate { format!("-dg Fourier Loss e[Fourier Loss e:{ncomp}]") } else { "-dg Fourier Loss e".into() };
        let k = next_exported(p);
        p.insert(&k, Value::Str(s));
    }
    if p.logical("calculate nodal losses") == Some(true) {
        let k = next_exported(p);
        p.insert(&k, Value::Str("Nodal Fourier Loss".into()));
    }
}

/// The `SAVE`d state of `LocalFourierTransform` (FourierLoss.F90:383-392).
#[derive(Default)]
struct Transform {
    time: f64,
    ratio: f64,
    tcycle: f64,
    init_pending: bool,
    t0: f64,
    previous_cycle: i64,
}

#[derive(Default)]
pub struct FourierLoss {
    times_visited: usize,
    /// `FourierVars`: `<target> Fourier 0`, `Cos1`, `Sin1`, ...
    fourier_vars: Vec<VarId>,
    tr: Transform,
}

/// What one visit reads from the solver section.
struct Setup {
    ncomp: usize,
    separate: bool,
    elemental_field: bool,
    exact: bool,
    simpsons: bool,
    omega: f64,
    direct: bool,
    target: VarId,
    /// The target solver's slot index (`TargetSolverPtr`).
    target_slot: usize,
}

/// `ListGetFun(List, Name, x, Found)` (Lists.F90) of a constant or a
/// linear table: `Coeff * value`, or `InterpolateCurve` at `x`.
fn list_get_fun(list: &ParamMap, name: &str, x: f64) -> Result<Option<f64>, SolverError> {
    match list.get(name) {
        None => Ok(None),
        Some(Value::Real { rows: 1, cols: 1, data }) => Ok(Some(data[0])),
        Some(Value::Dependent(d)) => match &d.kind {
            elmer_core::DependentKind::Table { x: tx, y, cubic: false, .. } if d.rows * d.cols == 1 => {
                Ok(Some(elmer_solver::elmer_expr::curve::interpolate_curve(tx, y, x, None)))
            }
            _ => Err(unsupported(format!("'{name}' other than a constant or a linear table"))),
        },
        Some(_) => Err(unsupported(format!("'{name}' other than a constant or a linear table"))),
    }
}

/// `GetLossExponents(vList, FreqPower, FieldPower, Ncomp)` (MagnetoDynamics
/// Utils.F90:577) in the new keyword format: the arrays `Harmonic Loss
/// Frequency Exponent` and `Harmonic Loss Field Exponent`, else their
/// numbered scalars (zero when absent).
fn loss_exponents(ctx: &SolverCtx<'_>, list: &ParamMap, ncomp: usize) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let mut out = [vec![0.0; ncomp], vec![0.0; ncomp]];
    for (key, v) in ["harmonic loss frequency exponent", "harmonic loss field exponent"].into_iter().zip(out.iter_mut()) {
        match list.get(key) {
            Some(Value::Real { rows, data, .. }) => {
                if *rows < ncomp {
                    return Err(SolverError::fatal("GetLossExponents", format!("> {key} < too small")));
                }
                let cols = data.len() / rows;
                for (i, vi) in v.iter_mut().enumerate() {
                    *vi = data[i * cols];
                }
            }
            Some(_) => return Err(unsupported(format!("a non-constant '{key}'"))),
            None => {
                for (i, vi) in v.iter_mut().enumerate() {
                    *vi = ctx.creal(list, &format!("{key} {}", i + 1))?.unwrap_or(0.0);
                }
            }
        }
    }
    let [a, b] = out;
    Ok((a, b))
}

impl FourierLoss {
    /// `LocalFourierTransform(EndCycle)` (FourierLoss.F90:381-562): adds
    /// this timestep's share of the series integrals to the `Fourier`
    /// variables; with `end_cycle` the remainder of a cycle that ended
    /// inside the timestep starts the next series. Returns `EndCycle`.
    fn local_fourier_transform(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        s: &Setup,
        dt: f64,
        end_cycle_in: bool,
    ) -> Result<bool, SolverError> {
        const RATIO_EPS: f64 = 1.0e-8;
        let mut end_cycle = end_cycle_in;
        let omega = s.omega;
        let fourier_dofs = self.fourier_vars.len();
        let tr = &mut self.tr;
        if tr.init_pending {
            for &v in &self.fourier_vars {
                ctx.sim.vars.by_id_mut(v).values.fill(0.0);
            }
        }
        tr.init_pending = false;
        let left_rule;
        let mut right_rule = false;
        if end_cycle {
            tr.ratio = 1.0 - tr.ratio;
            if tr.ratio < RATIO_EPS {
                tr.init_pending = true;
                return Ok(end_cycle);
            }
            for &v in &self.fourier_vars {
                ctx.sim.vars.by_id_mut(v).values.fill(0.0);
            }
            left_rule = true;
            ctx.info(CALLER, "Finishing the timestep using left rule", 8);
        } else {
            let mut time = ctx.sim.vars.scalar("time").unwrap_or(0.0);
            let sp = ctx.params();
            if let Some(n0) = sp.integer("fourier start timestep") {
                let i = ctx.sim.vars.scalar("timestep").unwrap_or(0.0).round() as i32;
                if i < n0 {
                    ctx.info(CALLER, "Fourier transform not yet active, returning...", 6);
                    return Ok(end_cycle);
                } else if i == n0 {
                    tr.t0 = time;
                }
            } else if let Some(cycles) = sp.integer("fourier start cycles") {
                tr.t0 = f64::from(cycles * 2) * PI / omega;
            } else if let Some(t) = ctx.creal(sp, "fourier start time")? {
                tr.t0 = t;
            } else if self.times_visited == 1 {
                tr.t0 = (time - dt).max(0.0);
            }
            time -= tr.t0;
            tr.time = time;
            let mut lr = false;
            if time <= 0.0 {
                tr.ratio = 0.0;
                ctx.info(CALLER, "Fourier transform not yet active, returning...", 6);
                return Ok(end_cycle);
            } else if time - dt < 0.0 {
                tr.ratio = time / dt;
                lr = true;
                ctx.info(CALLER, "Starting Fourier transform cycle", 6);
            } else {
                tr.ratio = 1.0;
            }
            left_rule = lr;
            let cycles = ctx.params().integer("fourier integrate cycles").unwrap_or(1);
            tr.tcycle = f64::from(cycles * 2) * PI / omega;
            let current_cycle = (time / tr.tcycle).round() as i64;
            if current_cycle != tr.previous_cycle {
                right_rule = (time / tr.tcycle).trunc() != ((time - dt) / tr.tcycle).trunc();
                right_rule = right_rule || (current_cycle as f64 - time / tr.tcycle).abs() < RATIO_EPS;
                if right_rule {
                    if left_rule {
                        return Err(fatal("Cannot use left and right rule at the same time!"));
                    }
                    tr.ratio = 1.0 - (time - (time / tr.tcycle).round() * tr.tcycle) / dt;
                    ctx.info(CALLER, "Finising Fourier transform cycle", 6);
                    end_cycle = true;
                    tr.previous_cycle = current_cycle;
                }
            }
        }

        let time = tr.time;
        let ratio = tr.ratio;
        let tcycle = tr.tcycle;
        let mut ta = time - dt;
        let mut tb = time;
        if left_rule {
            ta = time - ratio * dt;
        } else if right_rule {
            tb = time - (1.0 - ratio) * dt;
        }
        let dt_fraction = (tb - ta) / tcycle;

        let tvar = ctx.sim.vars.by_id(s.target);
        let target = tvar.values.clone();
        let prev = tvar
            .prev_values
            .first()
            .cloned()
            .ok_or_else(|| fatal("Target field does not have PrevValues"))?;
        for j in 1..=fourier_dofs {
            let (mut ca, mut cb);
            if s.exact {
                let (mut a0, mut a1) = (0.0, 0.0);
                if j == 1 {
                    ca = 0.5 * dt_fraction;
                    cb = 0.5 * dt_fraction;
                } else {
                    let k = (j / 2) as f64;
                    let c1 = k * omega;
                    let angle_a = omega * ta;
                    let angle_b = omega * tb;
                    if j.is_multiple_of(2) {
                        a0 = 2.0 / (c1 * tcycle) * ((k * angle_b).sin() - (k * angle_a).sin());
                        a1 = 2.0 / (c1 * tcycle)
                            * (1.0 / (c1 * (tb - ta)) * ((k * angle_b).cos() - (k * angle_a).cos()) + (k * angle_b).sin());
                    } else {
                        a0 = 2.0 / (c1 * tcycle) * (-(k * angle_b).cos() + (k * angle_a).cos());
                        a1 = 2.0 / (c1 * tcycle)
                            * (1.0 / (c1 * (tb - ta)) * ((k * angle_b).sin() - (k * angle_a).sin()) - (k * angle_b).cos());
                    }
                    ca = a0 - a1;
                    cb = a1;
                }
                if j == 1 {
                    if left_rule {
                        ca *= ratio;
                        cb += (1.0 - ratio) * ca;
                    } else if right_rule {
                        cb *= ratio;
                        ca += (1.0 - ratio) * cb;
                    }
                } else if left_rule {
                    ca = ratio * (a0 - a1);
                    cb = (1.0 - ratio) * a0 + ratio * a1;
                } else if right_rule {
                    ca = a0 - ratio * a1;
                    cb = ratio * a1;
                }
            } else {
                if j == 1 {
                    ca = 0.5 * dt_fraction;
                    cb = 0.5 * dt_fraction;
                } else {
                    let k = (j / 2) as f64;
                    let angle_a = omega * ta;
                    let angle_b = omega * tb;
                    let cosine = j.is_multiple_of(2);
                    let f = |x: f64| if cosine { x.cos() } else { x.sin() };
                    ca = f(k * angle_a) * dt_fraction;
                    cb = f(k * angle_b) * dt_fraction;
                    if s.simpsons {
                        let angle_c = (angle_a + angle_b) / 2.0;
                        ca = (ca + 2.0 * f(k * angle_c) * dt_fraction) / 3.0;
                        cb = (cb + 2.0 * f(k * angle_c) * dt_fraction) / 3.0;
                    }
                }
                if left_rule {
                    ca *= ratio;
                    cb += (1.0 - ratio) * ca;
                } else if right_rule {
                    cb *= ratio;
                    ca += (1.0 - ratio) * cb;
                }
            }
            // Component = Component + CompCoeffA * PrevTargetField(:,1) +
            // CompCoeffB * TargetField.
            let comp = &mut ctx.sim.vars.by_id_mut(self.fourier_vars[j - 1]).values;
            for ((c, p), t) in comp.iter_mut().zip(&prev).zip(&target) {
                *c = *c + ca * p + cb * t;
            }
        }
        Ok(end_cycle)
    }
}

/// The DG slots of the elemental field `var` on element `e`
/// (`Perm(Element % DGIndexes)`), `None` where it has none.
fn dg_slots(ctx: &mut SolverCtx<'_>, var: VarId, e: ElemId) -> Option<Vec<u32>> {
    let dg = ctx.sim.ensure_dg_indexes(ctx.mesh).index[e.0 as usize].clone();
    let perm = ctx.sim.vars.by_id(var).perm.clone()?;
    let ind: Vec<u32> = dg.iter().map(|&d| if d == NO_DOF { NO_DOF } else { perm[d as usize] }).collect();
    (!ind.contains(&NO_DOF)).then_some(ind)
}

impl Solver for FourierLoss {
    /// The `res:` keys of `FourierLossSolver_init` (FourierLoss.F90:75-78)
    /// and its obsolete-keyword check (lines 47-60).
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let m = &ctx.sim.model;
        if m.materials.iter().any(|x| {
            x.get("harmonic loss linear coefficient").is_some() || x.get("harmonic loss quadratic coefficient").is_some()
        }) {
            return Err(fatal("The keyword format is obsolite. Make the fixes and continue!"));
        }
        let pref = ctx.params().string("scalars prefix").unwrap_or("res:").trim().to_string();
        if ctx.params().string("target variable").is_none() {
            return Err(fatal("Give > Target Variable < !"));
        }
        let ncomp = n_components(&ctx.sim.model.materials);
        let sim = &mut ctx.sim.model.simulation;
        elmer_solver::results::add_result(sim, &format!("{pref} fourier loss total"), 0.0);
        for i in 1..=ncomp {
            elmer_solver::results::add_result(sim, &format!("{pref} fourier loss {i}"), 0.0);
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Computing Fourier losses             ", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        self.times_visited += 1;
        if ctx.comm.size() > 1 {
            return Err(unsupported("parallel runs"));
        }
        let sp = ctx.params().clone();
        let pref = sp.string("scalars prefix").unwrap_or("res:").trim().to_string();
        let ncomp = n_components(&ctx.sim.model.materials);
        if ncomp == 0 {
            return Err(fatal("Some material must have > Harmonic Loss Coefficient i <"));
        }
        ctx.info(CALLER, &format!("Considering number of components: {ncomp}"), 5);
        let separate = sp.logical("separate loss components") == Some(true);
        let nvar = if separate { ncomp } else { 1 };
        let nodal_field = sp.logical("calculate nodal fields") == Some(true);
        let elemental_field = sp.logical("calculate elemental fields") == Some(true);
        if nodal_field && nvar > 1 {
            return Err(unsupported("Separate Loss Components with Calculate Nodal Fields"));
        }
        if sp.logical("discontinuous galerkin") == Some(true) {
            return Err(unsupported("Discontinuous Galerkin"));
        }
        if sp.get("series loss filename").is_some() {
            return Err(unsupported("Series Loss Filename"));
        }
        let get = |ctx: &SolverCtx<'_>, n: &str| ctx.sim.vars.id(n);
        let comp_var = if nodal_field {
            Some(get(ctx, "fourier loss").ok_or_else(|| fatal("Variable for component does not exist: 1"))?)
        } else {
            None
        };
        let comp_var_e = if elemental_field {
            Some(get(ctx, "fourier loss e").ok_or_else(|| fatal("Variable e for component does not exist: 1"))?)
        } else {
            None
        };
        let nodal_loss_var = get(ctx, "nodal fourier loss");
        if nodal_loss_var.is_some() && nvar > 1 {
            return Err(unsupported("Separate Loss Components with Calculate Nodal Losses"));
        }

        let id = ctx.solver_id();
        let ix = ctx.sim.slots.iter().position(|s| s.id == id).expect("the running solver has a slot");
        let Some(loss_var) = ctx.sim.slots[ix].variable else { return Ok(()) };
        if !ctx.sim.slots[ix].perm.as_ref().is_some_and(|p| p.iter().any(|&x| x != NO_DOF)) {
            return Ok(());
        }

        let var_name = sp.string("target variable").unwrap_or("").trim().to_string();
        let target = ctx.sim.vars.id(&var_name).ok_or_else(|| fatal(format!("Target field not present: {var_name}")))?;
        if ctx.sim.vars.by_id(target).prev_values.is_empty() {
            return Err(fatal(format!("Target field does not have PrevValues: {var_name}")));
        }
        let tdofs = ctx.sim.vars.by_id(target).dofs;
        let dim = ctx.mesh.dim();
        let direct = sp.logical("target variable direct") == Some(true);
        if direct {
            ctx.info(CALLER, &format!("Using the target field with {tdofs} dofs directly!"), 0);
            if tdofs != 1 {
                return Err(unsupported("a direct target field of more than one DOF"));
            }
        } else if dim == 3 {
            let av = match sp.logical("target variable av") {
                Some(b) => b,
                None => ctx.sim.vars.by_id(target).perm.as_ref().is_some_and(|p| p.len() > ctx.mesh.n_nodes()),
            };
            if !av {
                if tdofs != 3 {
                    return Err(fatal("Assuming precisely three nodal components in 3D!"));
                }
                return Err(unsupported("the curl of a nodal three-component target"));
            }
            if tdofs > 1 {
                return Err(fatal("Assuming only one component for AV field!"));
            }
        } else {
            if tdofs != 1 {
                return Err(fatal("Assuming only one nodal component Az in 2D!"));
            }
            return Err(unsupported("the curl of a 2D target"));
        }
        // TargetSolverPtr: the first solver whose `Variable` is the name.
        let target_slot = ctx
            .sim
            .slots
            .iter()
            .position(|s| s.params.string("variable").is_some_and(|v| v.trim() == var_name))
            .ok_or_else(|| fatal(format!("Target field solver cannot be found: {var_name}")))?;
        let fourier_dofs = 1 + 2 * sp.integer("fourier series components").ok_or_else(|| fatal("Give > Fourier Series Components < !"))? as usize;
        if self.fourier_vars.is_empty() {
            let output = sp.logical("fourier series output") == Some(true);
            let tv = ctx.sim.vars.by_id(target);
            let (nsize, perm, kind): (usize, Option<Arc<[u32]>>, FieldKind) = (tv.values.len(), tv.perm.clone(), tv.kind);
            for i in 1..=fourier_dofs {
                let name = if i == 1 {
                    format!("{var_name} Fourier 0")
                } else if i.is_multiple_of(2) {
                    format!("{var_name} Fourier Cos{}", i / 2)
                } else {
                    format!("{var_name} Fourier Sin{}", i / 2)
                };
                let mut v = elmer_solver::variable::Variable::new(&name, kind, tdofs, perm.clone(), vec![0.0; nsize]);
                v.output = output;
                self.fourier_vars.push(ctx.sim.vars.add(v)?);
            }
        }
        let omega = crate::bsolver::angular_frequency(ctx).map_err(|_| SolverError::fatal("FourierLosses", "The Fourier transform requires frequency!"))?;
        let exact = sp.logical("inexact integration") != Some(true);
        let simpsons = !exact && sp.logical("simpsons rule") == Some(true);
        if exact {
            ctx.info(CALLER, "Using exact integration", 0);
        } else if simpsons {
            ctx.info(CALLER, "Using Simpsons rule for integration", 0);
        } else {
            ctx.info(CALLER, "Using trapetsoidal rule for integration", 0);
        }
        let setup = Setup {
            ncomp,
            separate,
            elemental_field,
            exact,
            simpsons,
            omega,
            direct,
            target,
            target_slot,
        };

        if !self.local_fourier_transform(ctx, &setup, dt, false)? {
            return Ok(());
        }

        ctx.default_initialize()?;
        let (series, body_loss) = self.bulk_assembly(ctx, &setup, comp_var_e, nodal_loss_var)?;

        if nodal_field {
            ctx.set_param("linear system compute change", Value::Logical(false));
            ctx.default_solve()?;
            let vals = ctx.sim.vars.by_id(loss_var).values.clone();
            if let Some(cv) = comp_var {
                ctx.sim.vars.by_id_mut(cv).values = vals;
            }
        }

        // CommunicateLosess (FourierLoss.F90:803-900).
        let comp_loss: Vec<f64> = series.iter().map(|row| row.iter().sum()).collect();
        let total: f64 = comp_loss.iter().sum();
        {
            let sim = &mut ctx.sim.model.simulation;
            elmer_solver::results::add_result(sim, &format!("{pref} fourier loss total"), total);
            for (k, c) in comp_loss.iter().enumerate() {
                elmer_solver::results::add_result(sim, &format!("{pref} fourier loss {}", k + 1), *c);
            }
        }
        let es = |x: f64| elmer_solver::fortran_fmt::es(x, 12, 3);
        for (k, c) in comp_loss.iter().enumerate() {
            ctx.info(CALLER, &format!("Total component {} loss: {}", k + 1, es(*c)), 5);
        }
        ctx.info(CALLER, &format!("Total loss: {}", es(total)), 5);
        if let Some(file) = sp.string("fourier loss filename") {
            use std::fmt::Write as _;
            let mut s = String::from("!body_id   loss(1)   loss(2) ....\n");
            for (j, _) in body_loss[0].iter().enumerate() {
                let sum: f64 = body_loss.iter().map(|r| r[j]).sum();
                if sum <= f64::MIN_POSITIVE {
                    continue;
                }
                let _ = write!(s, "{:>6}", j + 1);
                for r in &body_loss {
                    s.push_str(&elmer_solver::fortran_fmt::es(r[j], 15, 6));
                }
                s.push('\n');
            }
            std::fs::write(file.trim(), s).map_err(|e| fatal(format!("{}: {e}", file.trim())))?;
        }

        if !nodal_field {
            ctx.sim.vars.by_id_mut(loss_var).values.fill(total);
        }
        self.local_fourier_transform(ctx, &setup, dt, true)?;
        Ok(())
    }
}

impl FourierLoss {
    /// `BulkAssembly(Ncomp)` (FourierLoss.F90:566-800): the mass matrix and
    /// the loss load of every active element, the series and body losses,
    /// the element-wise solution into `Fourier Loss e`, and `Nodal Fourier
    /// Loss` from the r.h.s. Returns `(SeriesLoss, BodyLoss)`, component
    /// major.
    #[allow(clippy::type_complexity)]
    fn bulk_assembly(
        &self,
        ctx: &mut SolverCtx<'_>,
        s: &Setup,
        comp_var_e: Option<VarId>,
        nodal_loss_var: Option<VarId>,
    ) -> Result<(Vec<Vec<f64>>, Vec<Vec<f64>>), SolverError> {
        let ncomp = s.ncomp;
        let fourier_dofs = self.fourier_vars.len();
        let freq = s.omega / (2.0 * PI);
        let material_exponents = ctx
            .sim
            .model
            .materials
            .iter()
            .any(|m| m.0.keys().any(|k| k.starts_with("harmonic loss frequency exponent")));
        let (mut freq_power, mut field_power) = (vec![0.0; ncomp], vec![0.0; ncomp]);
        if !material_exponents {
            (freq_power, field_power) = loss_exponents(ctx, &ctx.params().clone(), ncomp)?;
        }
        let n_bodies = ctx.sim.model.bodies.len();
        let mut series = vec![vec![0.0; fourier_dofs]; ncomp];
        let mut body_loss = vec![vec![0.0; n_bodies]; ncomp];
        let target_dofs = if s.direct { None } else { ctx.sim.slot_dofs(s.target_slot) };
        if !s.direct && target_dofs.is_none() {
            return Err(unsupported("an AV target without the framework's DOF layout"));
        }
        let nsum = if s.separate { ncomp } else { 1 };
        let tperm = ctx.sim.vars.by_id(s.target).perm.clone();
        let elems: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < ctx.mesh.n_bulk()).collect();
        let mut slots = Vec::new();
        for e in elems {
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            let etype = el.etype;
            let nodes: Vec<u32> = el.nodes.to_vec();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            ctx.element_dofs(e, &mut slots);
            let nd = slots.len();
            if nd != n {
                return Err(unsupported("a loss variable with element DOFs beyond the nodes"));
            }
            let body = ctx.body_params(e);
            let body_id = body.as_ref().map(|b| b.body_id).unwrap_or(0);
            let material = body.as_ref().and_then(|b| b.material).cloned().unwrap_or_default();
            if material_exponents {
                (freq_power, field_power) = loss_exponents(ctx, &material, ncomp)?;
            }
            // The target's element DOFs (`GetElementDOFs(Indeces,
            // TargetElement, TargetSolverPtr)`), already through its Perm.
            let mut tslots = Vec::new();
            let mut av: Option<(Vec<i64>, usize)> = None;
            if let Some(d) = &target_dofs {
                d.element_slots(e, &mut tslots);
                let ne = crate::topology::edge_map(etype.0 / 100).len();
                if tslots.len() != n + ne || tslots.contains(&NO_DOF) {
                    return Err(unsupported("an AV target other than the lowest-order n:1 e:1 basis"));
                }
                // `layout::geometry`: the 1-based node numbers orient the edges.
                let gindex: Vec<i64> = nodes.iter().map(|&k| k as i64 + 1).collect();
                av = Some((gindex, ne));
            }
            let def = elmer_fe::element_type(etype.0).map_err(|x| fatal(x.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|x| fatal(x.to_string()))?;
            let mut status = elmer_fe::metric::MetricStatus::default();
            let mut stiff = vec![0.0; n * n];
            let mut force = vec![vec![0.0; n]; ncomp];
            for t in 0..rule.len() {
                let uvw = [rule.u[t], rule.v[t], rule.w[t]];
                let (basis, det_j, curl) = match &av {
                    None => {
                        let mut be = elmer_core::BasisEval::default();
                        elmer_fe::info::element_info(def, &xyz, uvw, ctx.mesh.dim(), &mut status, &mut be)
                            .map_err(|x| fatal(x.to_string()))?;
                        (be.basis[..n].to_vec(), be.det_j, Vec::new())
                    }
                    Some((gindex, _)) => {
                        let pt = crate::local::eval_point(etype.0, &xyz, gindex, uvw, &mut status).map_err(|x| fatal(x.to_string()))?;
                        (pt.basis[..n].to_vec(), pt.det_j, pt.curl.clone())
                    }
                };
                let weight = rule.s[t] * det_j;
                for p in 0..n {
                    for q in 0..n {
                        stiff[q * n + p] += weight * basis[q] * basis[p];
                    }
                }
                for j in 1..=fourier_dofs {
                    let fourier_freq = if j == 1 { 0.0 } else { (j / 2) as f64 * freq };
                    let mut found2 = false;
                    let mut loss_coeff = vec![0.0; ncomp];
                    for (icomp, lc) in loss_coeff.iter_mut().enumerate() {
                        if let Some(v) = list_get_fun(&material, &format!("harmonic loss coefficient {}", icomp + 1), fourier_freq)? {
                            *lc = v;
                            found2 = true;
                        }
                    }
                    if !found2 {
                        continue;
                    }
                    let comp = &ctx.sim.vars.by_id(self.fourier_vars[j - 1]).values;
                    let val_at_ip = if s.direct {
                        let perm = tperm.as_ref().ok_or_else(|| fatal("the target field has no Perm"))?;
                        let mut v = 0.0;
                        for (p, &node) in nodes.iter().enumerate() {
                            let sl = perm[node as usize];
                            if sl == NO_DOF {
                                return Err(fatal("a loss element node outside the target field"));
                            }
                            v += basis[p] * comp[sl as usize];
                        }
                        v
                    } else {
                        let ne = curl.len();
                        let mut c = [0.0; 3];
                        for (k, ck) in c.iter_mut().enumerate() {
                            let mut acc = 0.0;
                            for i in 0..ne {
                                acc += comp[tslots[n + i] as usize] * curl[i][k];
                            }
                            *ck = acc;
                        }
                        (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt()
                    };
                    for icomp in 0..ncomp {
                        let coeff = weight * loss_coeff[icomp] * fourier_freq.powf(freq_power[icomp]) * val_at_ip.powf(field_power[icomp]);
                        let ns = if s.separate { icomp } else { 0 };
                        for p in 0..n {
                            force[ns][p] += coeff * basis[p];
                        }
                        series[icomp][j - 1] += coeff;
                        if body_id >= 1 && body_id <= n_bodies {
                            body_loss[icomp][body_id - 1] += coeff;
                        }
                    }
                }
            }
            // DefaultUpdateEquations(STIFF, FORCE(1, 1:nd)).
            let mut local = LocalSystem::zeros(n);
            for p in 0..n {
                for q in 0..n {
                    local.stiff[p * n + q] = stiff[q * n + p];
                }
            }
            local.force.copy_from_slice(&force[0]);
            ctx.default_update(&local, e)?;
            if s.elemental_field {
                let ev = comp_var_e.expect("checked by the caller");
                let mut pivot = vec![0usize; n];
                if !crate::calcfields2d::lu_decomp(&mut stiff, n, &mut pivot) {
                    return Err(SolverError::fatal("FourierLoss", "LU-decomposition fails"));
                }
                let Some(ind) = dg_slots(ctx, ev, e) else { continue };
                let var = ctx.sim.vars.by_id_mut(ev);
                let dofs = var.dofs;
                for (icomp, f) in force.iter().enumerate().take(nsum) {
                    let mut x = f.clone();
                    crate::calcfields2d::lu_solve(n, &stiff, &mut x, &pivot);
                    for (a, &r) in ind.iter().enumerate() {
                        var.values[dofs * r as usize + icomp] = x[a];
                    }
                }
                var.values_changed = true;
            }
        }
        if let Some(nl) = nodal_loss_var {
            let rhs = ctx.system().map(|sys| sys.rhs.clone()).unwrap_or_default();
            let v = &mut ctx.sim.vars.by_id_mut(nl).values;
            if v.len() != rhs.len() {
                return Err(fatal("Nodal Fourier Loss and the r.h.s. differ in size"));
            }
            v.copy_from_slice(&rhs);
        }
        Ok((series, body_loss))
    }
}
