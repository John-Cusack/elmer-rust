//! `bSolver` of `MagnetoDynamics2D` (MagnetoDynamics2D.F90:2833-4118), the
//! obsolete post-processor of a nodal 2D vector potential (`Target
//! Variable`, default `Potential`): the magnetic flux density `B = curl(A
//! e_z)` (with the `A/r` term in axial symmetry), and with `Calculate Joule
//! Heating` of a harmonic potential the Joule field `|E|^2 / 2`, the Joule
//! heating `sigma |E|^2 / 2` and the current density `sigma E`, `E = -i
//! omega A`. Each is the L2 projection onto the solver's own variable (DG
//! with `Discontinuous Galerkin`), one `DefaultSolve` per component of the
//! same mass matrix, the solver norm the root of the sum of their squared
//! norms.
//!
//! [`init_section`] is `Bsolver_init`. Refused: coils (a body with a
//! `Component`), `Loss Estimation`, the homogenization parameters, complex
//! power, average flux density, body currents, Lorentz forces, the extended
//! Bertotti and user core losses, `Constant Bulk Matrix`, `Average Within
//! Materials`, slices and times, and Dirichlet conditions on the solver's
//! variable (Elmer applies them to the last load only).

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::mgdyn2d::{interp, points};

const CALLER: &str = "BSolver";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("MagnetoDynamics2D", "bSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(BSolver))
}

/// Whether `params` runs `bSolver`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

/// `NextFreeKeyword('Exported Variable', SolverParams)`.
fn next_exported(p: &ParamMap) -> String {
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    format!("Exported Variable {k}")
}

/// `Bsolver_init`: `Variable = -nooutput bsolver_temp` unless given, the
/// exported `B` (`B[B re:2 B im:2]` with `Target Variable Complex`, else
/// `B[B:2]`; an earlier one of the same name is kept), with `Calculate
/// Joule Heating` the exported `Joule Heating`, `Joule Field` and `Current
/// Density[Current Density re:1 Current Density im:1]`, and `Skip Compute
/// Steady State Change` unless given.
pub fn init_section(p: &mut ParamMap) {
    if p.get("variable").is_none() {
        p.insert("Variable", Value::Str("-nooutput bsolver_temp".into()));
    }
    let b = if p.logical("target variable complex") == Some(true) { "B[B re:2 B im:2]" } else { "B[B:2]" };
    let k = next_exported(p);
    p.insert(&k, Value::Str(b.into()));
    if p.logical("calculate joule heating") == Some(true) {
        for s in ["Joule Heating", "Joule Field", "Current Density[Current Density re:1 Current Density im:1]"] {
            let k = next_exported(p);
            p.insert(&k, Value::Str(s.into()));
        }
    }
    if p.get("skip compute steady state change").is_none() {
        p.insert("Skip Compute Steady State Change", Value::Logical(true));
    }
}

pub struct BSolver;

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

/// `GetAngularFrequency()` without an element: the bodies' equations and
/// materials (which the current element would select) are refused, then
/// the simulation and the solver section.
fn angular_frequency(ctx: &SolverCtx<'_>) -> Result<f64, SolverError> {
    let m = &ctx.sim.model;
    let keys = ["frequency", "angular frequency"];
    if m.equations.iter().chain(&m.materials).any(|s| keys.iter().any(|k| s.get(k).is_some())) {
        return Err(unsupported("an angular frequency given in an equation or material"));
    }
    for p in [ctx.simulation_params(), ctx.params()] {
        if let Some(f) = ctx.creal(p, "frequency")? {
            return Ok(2.0 * std::f64::consts::PI * f);
        }
        if let Some(w) = ctx.creal(p, "angular frequency")? {
            return Ok(w);
        }
    }
    Err(SolverError::fatal("GetAngularFrequency", "Angular frequency could not be determined!"))
}

fn check_supported(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let sp = ctx.params();
    for k in [
        "constant bulk matrix",
        "loss estimation",
        "calculate homogenization parameters",
        "calculate complex power",
        "calculate average magnetic flux density",
        "calculate body current",
        "calculate component lorentz force",
        "average within materials",
    ] {
        if sp.logical(k) == Some(true) {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    let m = &ctx.sim.model;
    if ctx.comm.size() > 1 {
        return Err(unsupported("parallel runs"));
    }
    for mat in &m.materials {
        for k in ["extended bertotti coefficient 1", "core loss user function"] {
            if mat.get(k).is_some() {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
    }
    if m.bodies.iter().any(|b| b.get("component").is_some()) {
        return Err(unsupported("coils (a body with a 'Component')"));
    }
    Ok(())
}

impl Solver for BSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.warn(CALLER, "This module is obsolete! USE MagnetoDynamicsCalcFields instead");
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Computing the magnetic field density ", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let axi = match ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key) {
            None => false,
            Some(s) if s == "cartesian" || s == "cartesian 2d" => false,
            Some(s) if s == "axi symmetric" || s == "cylindric symmetric" => true,
            Some(s) => return Err(unsupported(format!("Coordinate System = {s}"))),
        };
        if ctx.mesh.dim() != 2 {
            return Err(unsupported("a mesh that is not 2D"));
        }
        let id = ctx.solver_id();
        let ix = ctx.sim.slots.iter().position(|s| s.id == id).expect("the running solver has a slot");
        let Some(hr) = ctx.sim.slots[ix].variable else { return Ok(()) };
        if ctx.sim.vars.by_id(hr).values.is_empty() {
            return Ok(());
        }
        let sim = ctx.simulation_params();
        let slices = sim.integer("number of slices").unwrap_or(0);
        let times = sim.integer("number of times").unwrap_or(0);
        if slices > 1 || times > 1 {
            return Err(SolverError::fatal(CALLER, "BSolver cannot deal with Slices or Times, use CalcFields!"));
        }
        check_supported(ctx)?;

        let var_name = ctx.params().string("target variable").unwrap_or("Potential").trim().to_string();
        let az = ctx
            .sim
            .vars
            .id(&var_name)
            .ok_or_else(|| SolverError::fatal(CALLER, format!("Target field not present: {var_name}")))?;
        let flux = ctx.sim.vars.id("b").ok_or_else(|| SolverError::fatal(CALLER, "Solution field not present: B"))?;
        let az_dofs = ctx.sim.vars.by_id(az).dofs;
        let flux_dofs = ctx.sim.vars.by_id(flux).dofs;
        if flux_dofs / az_dofs != 2 {
            return Err(SolverError::fatal(CALLER, format!("B field should have {} dofs!", 2 * az_dofs)));
        }
        if az_dofs > 2 {
            return Err(unsupported(format!("a target of {az_dofs} components")));
        }

        ctx.default_initialize()?;
        let mut tot_dofs = flux_dofs;
        let joule = ctx.params().logical("calculate joule heating") == Some(true);
        let mut joule_vars = None;
        if joule {
            if flux_dofs != 4 {
                return Err(SolverError::fatal(CALLER, "Joule heating can only be computed for complex problems!"));
            }
            tot_dofs += 4;
            let get = |n: &str| ctx.sim.vars.id(n).ok_or_else(|| SolverError::fatal(CALLER, format!("Solution field not present: {n}")));
            joule_vars = Some((get("Joule Heating")?, get("Joule Field")?, get("Current Density")?));
        }
        // Every field shares the solver's permutation.
        let slot_perm = ctx.sim.slots[ix].perm.clone();
        let mut targets = vec![flux];
        if let Some((h, j, c)) = joule_vars {
            targets.extend([h, j, c]);
        }
        for &v in &targets {
            let var = ctx.sim.vars.by_id(v);
            let same = match (&var.perm, &slot_perm) {
                (Some(a), Some(b)) => std::sync::Arc::ptr_eq(a, b) || a[..] == b[..],
                _ => false,
            };
            if !same {
                return Err(unsupported(format!("the field '{}' on another permutation", var.name)));
            }
        }

        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut force_vector = vec![vec![0.0; n_rows]; tot_dofs];
        let omega = if joule { angular_frequency(ctx)? } else { 0.0 };
        let mut total_heating = 0.0;
        let elems: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < ctx.mesh.n_bulk()).collect();
        let mut slots = Vec::new();
        for &e in &elems {
            let el = ctx.mesh.element(e);
            let etype = el.etype;
            let nodes: Vec<u32> = el.nodes.to_vec();
            let n = nodes.len();
            let nd = n;
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            // GetLocalSolution(POT, VarName).
            let mut pot = [vec![0.0; nd], vec![0.0; nd]];
            {
                let a = ctx.sim.vars.by_id(az);
                for (j, &node) in nodes.iter().enumerate() {
                    if let Some(s) = a.slot(node) {
                        for (k, pk) in pot.iter_mut().enumerate().take(az_dofs) {
                            pk[j] = a.values[az_dofs * s + k];
                        }
                    }
                }
            }
            let cond = if joule {
                let material = ctx.body_params(e).and_then(|b| b.material);
                match material {
                    Some(m) => ctx.real_at_nodes(m, "electric conductivity", e)?.unwrap_or_else(|| vec![0.0; n]),
                    None => vec![0.0; n],
                }
            } else {
                Vec::new()
            };
            let mut stiff = vec![0.0; nd * nd];
            let mut force = vec![vec![0.0; nd]; tot_dofs];
            let xs: Vec<f64> = xyz.iter().map(|c| c[0]).collect();
            for pt in points(etype, &xyz, false)? {
                let (basis, db) = (&pt.basis[..nd], &pt.dbasis[..nd]);
                // Weight = IP % s(t) * detJ, times x in axial symmetry.
                let mut weight = pt.s_detj;
                let mut x = 0.0;
                if axi {
                    x = interp(&basis[..n], &xs);
                    weight *= x;
                }
                for p in 0..nd {
                    for q in 0..nd {
                        stiff[p * nd + q] += weight * basis[q] * basis[p];
                    }
                }
                let sum = |v: &[f64], w: &dyn Fn(usize) -> f64| {
                    let mut s = 0.0;
                    for (k, vk) in v.iter().enumerate() {
                        s += vk * w(k);
                    }
                    s
                };
                let mut b_at = [0.0f64; 8];
                if axi {
                    b_at[0] = -sum(&pot[0], &|k| db[k][1]);
                    b_at[1] = sum(&pot[0], &|k| db[k][0]) + sum(&pot[0], &|k| basis[k]) / x;
                    if flux_dofs == 4 {
                        b_at[2] = -sum(&pot[1], &|k| db[k][1]);
                        b_at[3] = sum(&pot[1], &|k| db[k][0]) + sum(&pot[1], &|k| basis[k]) / x;
                    }
                } else {
                    b_at[0] = sum(&pot[0], &|k| db[k][1]);
                    b_at[1] = -sum(&pot[0], &|k| db[k][0]);
                    if flux_dofs == 4 {
                        b_at[2] = sum(&pot[1], &|k| db[k][1]);
                        b_at[3] = -sum(&pot[1], &|k| db[k][0]);
                    }
                }
                if tot_dofs > 4 {
                    // CondAtIp (real), PotAtIp = -i omega A (no coil).
                    let c = interp(basis, &cond);
                    let p1 = omega * sum(&pot[1], &|k| basis[k]);
                    let p2 = -omega * sum(&pot[0], &|k| basis[k]);
                    b_at[4] = 0.5 * (p1 * p1 + p2 * p2);
                    b_at[5] = c * b_at[4];
                    total_heating += weight * b_at[5];
                    b_at[6] = c * p1;
                    b_at[7] = c * p2;
                }
                for (i, fi) in force.iter_mut().enumerate() {
                    let coeff = weight * b_at[i];
                    for (p, f) in fi.iter_mut().enumerate() {
                        *f += coeff * basis[p];
                    }
                }
            }
            let ls = LocalSystem { n: nd, stiff, mass: None, damp: None, force: force[0].clone() };
            ctx.default_update(&ls, e)?;
            ctx.element_slots(e, &mut slots);
            for (fv, f) in force_vector.iter_mut().zip(&force) {
                for (p, &r) in slots.iter().enumerate().take(nd) {
                    if r != NO_DOF {
                        fv[r as usize] += f[p];
                    }
                }
            }
        }
        if joule {
            total_heating *= 2.0 * std::f64::consts::PI;
            ctx.info(CALLER, &format!("Joule Heating (W): {}", elmer_solver::fortran_fmt::es(total_heating, 15, 4)), 4);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Joule heating", total_heating);
            if let Some(desired) = ctx.creal(ctx.params(), "desired heating power")? {
                if total_heating > 0.0 {
                    let coeff = desired / total_heating;
                    ctx.info(CALLER, &format!("Joule coefficient: {}", elmer_solver::fortran_fmt::es(coeff, 15, 4)), 4);
                    elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Joule coefficient", coeff);
                    for col in &mut force_vector[4..6] {
                        col.iter_mut().for_each(|v| *v *= coeff);
                    }
                }
            }
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_dirichlet()?;
        if !ctx.constrained_rows().is_empty() {
            return Err(unsupported("Dirichlet conditions on the solver variable"));
        }

        let save_rhs = ctx.system().map(|s| s.rhs.clone());
        let mut tot_norm = 0.0;
        for (i, rhs) in force_vector.into_iter().enumerate() {
            if let Some(s) = ctx.system_mut() {
                s.rhs = rhs;
            }
            ctx.sim.vars.by_id_mut(hr).values.iter_mut().for_each(|x| *x = 0.0);
            let unorm = ctx.default_solve()?;
            tot_norm += unorm * unorm;
            let x = ctx.sim.vars.by_id(hr).values.clone();
            // FluxSol % Values(i::FluxDofs), JouleSol, HeatingSol and
            // CurrDensSol % Values(i-FluxDofs-2::2).
            let (v, stride, offset) = if i < flux_dofs {
                (flux, flux_dofs, i)
            } else {
                let (h, j, c) = joule_vars.expect("joule fields");
                match i - flux_dofs {
                    0 => (j, 1, 0),
                    1 => (h, 1, 0),
                    k => (c, 2, k - 2),
                }
            };
            let var = ctx.sim.vars.by_id_mut(v);
            for (r, xr) in x.iter().enumerate() {
                if let Some(t) = var.values.get_mut(stride * r + offset) {
                    *t = *xr;
                }
            }
            var.values_changed = true;
        }
        if let (Some(s), Some(r)) = (ctx.system_mut(), save_rhs) {
            s.rhs = r;
        }
        let tot_norm = tot_norm.sqrt();
        ctx.sim.vars.by_id_mut(hr).conv.norm = tot_norm;
        ctx.info(CALLER, &format!("Result Norm: {tot_norm}"), 4);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn section(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    /// `Bsolver_init` keeps a given variable and adds the exported fields
    /// after the section's own, the real `B[B:2]` without `Target Variable
    /// Complex`.
    #[test]
    fn init_adds_the_exported_fields() {
        let mut p = section(&[
            ("Variable", Value::Str("-nooutput temp".into())),
            ("Exported Variable 1", Value::Str("B[B re:2 B im:2]".into())),
            ("Calculate Joule Heating", Value::Logical(true)),
        ]);
        init_section(&mut p);
        assert_eq!(p.string("variable"), Some("-nooutput temp"));
        assert_eq!(p.string("exported variable 2"), Some("B[B:2]"));
        assert_eq!(p.string("exported variable 3"), Some("Joule Heating"));
        assert_eq!(p.string("exported variable 4"), Some("Joule Field"));
        assert_eq!(p.string("exported variable 5"), Some("Current Density[Current Density re:1 Current Density im:1]"));
        assert_eq!(p.logical("skip compute steady state change"), Some(true));

        let mut q = section(&[("Target Variable Complex", Value::Logical(true))]);
        init_section(&mut q);
        assert_eq!(q.string("variable"), Some("-nooutput bsolver_temp"));
        assert_eq!(q.string("exported variable 1"), Some("B[B re:2 B im:2]"));
        assert!(q.get("exported variable 2").is_none());
    }
}
