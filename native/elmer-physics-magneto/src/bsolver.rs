//! `bSolver` of `MagnetoDynamics2D` (MagnetoDynamics2D.F90:2833-4118), the
//! obsolete post-processor of a nodal 2D vector potential (`Target
//! Variable`, default `Potential`): the magnetic flux density `B = curl(A
//! e_z)` (with the `A/r` term in axial symmetry), and with `Calculate Joule
//! Heating` of a harmonic potential the Joule field `|E|^2 / 2`, the Joule
//! heating `sigma |E|^2 / 2` and the current density `sigma E`, `E = -i
//! omega A`, less `grads_coeff V` in a massive coil and `grads_coeff
//! V(alpha)` in a foil winding, or `N_j I / sigma` in a stranded coil (the
//! circuit unknowns from the target solver's Lagrange multiplier; `sigma`
//! the complex `sigma 33` of a stranded homogenization model). Each is
//! the L2 projection onto the solver's own variable (DG with
//! `Discontinuous Galerkin`), one `DefaultSolve` per component of the same
//! mass matrix, the solver norm the root of the sum of their squared
//! norms. `Calculate Complex Power` and `Calculate Body Current` (with the
//! Joule heating) give the per-body and per-component `res:` values.
//!
//! [`init_section`] is `Bsolver_init`. Refused: foil in-plane proximity, `Loss Estimation`, the
//! homogenization parameters, average flux density, Lorentz forces, the
//! extended Bertotti and user core losses, slices and times, and Dirichlet
//! conditions on the solver's variable (Elmer applies them to the last load
//! only). `Constant Bulk Matrix` reassembles the bulk matrix at each call:
//! it is the same matrix Elmer keeps from the first one. With `Discontinuous
//! Galerkin` and `Average Within Materials` the jumps across the interior
//! edges between elements of the same material are penalized
//! (`AddLocalFaceTerms`, `LocalJumps`).

use elmer_core::{BasisEval, ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};
use num_complex::Complex64;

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
pub(crate) fn angular_frequency(ctx: &SolverCtx<'_>) -> Result<f64, SolverError> {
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
    if sp.logical("loss estimation") == Some(true) {
        return Err(unsupported("'loss estimation'"));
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
    Ok(())
}

/// A bulk element's coil (MagnetoDynamics2D.F90:3256-3330).
enum Coil {
    /// The 1-based `Circuit Voltage Variable Id`.
    Massive(usize),
    /// The 1-based `Circuit Current Variable Id`, `Stranded Coil N_j` and
    /// the current multiplier.
    Stranded(usize, f64, Complex64),
    /// The 1-based `Circuit Voltage Variable Id`, its dofs, the `Coil
    /// Thickness` and, with `Foil In Plane Proximity`, the
    /// `LaminateThickness` (`Coil Thickness / Number of Turns`) of the
    /// laminate loss model.
    Foil(usize, usize, f64, Option<f64>),
}

/// `StrandedHomogenization` of a stranded coil (MagnetoDynamics2D.F90:
/// 3285-3298): the component's `sigma 33` and `sigma 33 im` at the
/// element's nodes (zero where not given), `None` without the model.
#[allow(clippy::type_complexity)]
fn homogenization_sigma(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<(Vec<f64>, Vec<f64>)>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let coil = cp.string("coil type").map(elmer_core::normalize_key).unwrap_or_default();
    if coil != "stranded" || cp.logical("homogenization model") != Some(true) {
        return Ok(None);
    }
    let n = ctx.mesh.element(e).nodes.len();
    let re = ctx.real_at_nodes(cp, "sigma 33", e)?;
    let imv = ctx.real_at_nodes(cp, "sigma 33 im", e)?;
    if re.is_none() && imv.is_none() {
        return Err(SolverError::fatal(CALLER, "Homogenization Model Sigma 33 not found!"));
    }
    Ok(Some((re.unwrap_or_else(|| vec![0.0; n]), imv.unwrap_or_else(|| vec![0.0; n]))))
}

/// The coil of a bulk element (`GetComponentParams(Element)`, the body's
/// `Component`), `None` outside coils.
fn element_coil(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<Coil>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let coil = cp.string("coil type").map(elmer_core::normalize_key).unwrap_or_default();
    let int = |key: &str, what: &str| -> Result<usize, SolverError> {
        cp.integer(key)
            .map(|i| i as usize)
            .ok_or_else(|| SolverError::fatal(CALLER, format!("{what} not found!")))
    };
    let real = |key: &str, what: &str| -> Result<f64, SolverError> {
        ctx.creal(cp, key)?.ok_or_else(|| SolverError::fatal(CALLER, format!("{what} not found!")))
    };
    match coil.as_str() {
        "stranded" => {
            let ivar = int("circuit current variable id", "Circuit Current Variable Id")?;
            let n_j = real("stranded coil n_j", "Stranded Coil N_j")?;
            let re = ctx.creal(cp, "current multiplier re")?.unwrap_or(0.0);
            let imv = ctx.creal(cp, "current multiplier im")?.unwrap_or(0.0);
            Ok(Some(Coil::Stranded(ivar, n_j, Complex64::new(re, 0.0) + Complex64::new(0.0, 1.0) * imv)))
        }
        "massive" => Ok(Some(Coil::Massive(int("circuit voltage variable id", "Circuit Voltage Variable Id")?))),
        "foil winding" => {
            let vvar = int("circuit voltage variable id", "Circuit Voltage Variable Id")?;
            let thickness = real("coil thickness", "Foil Winding: Coil Thickness")?;
            let turns = real("number of turns", "Foil Winding: Number of Turns")?;
            let dofs = int("circuit voltage variable dofs", "Circuit Voltage Variable dofs")?;
            // LaminateThickness = coilthickness/nofturns (:3319-3323).
            let laminate = (cp.logical("foil in plane proximity") == Some(true)).then_some(thickness / turns);
            Ok(Some(Coil::Foil(vvar, dofs, thickness, laminate)))
        }
        _ => Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
    }
}

/// `GetComponentHomogenizationBodyIds`: `Homogenization Parameters Body`,
/// else `GetComponentBodyIds` (`Body`, else `Master Bodies`).
fn homogenization_body_ids(cp: &ParamMap) -> Option<Vec<i32>> {
    ["homogenization parameters body", "body", "master bodies"].iter().find_map(|k| match cp.get(k) {
        Some(Value::Integer(v)) => Some(v.clone()),
        _ => None,
    })
}

/// `ComputeHomogenizationParams` (MagnetoDynamics2D.F90:3964-4006): the
/// skin-effect conductivity `1 / (P V / |I|^2)` and the proximity
/// reluctivity `P / i / V / omega / (|B_1|^2 + |B_2|^2)` (its imaginary
/// part negated) from the current, average flux density (`av[re/im][i]`),
/// volume and complex power; `TINY` and `HUGE` where the current or the
/// flux density is not positive.
fn homogenization_params(current: [f64; 2], av: [[f64; 2]; 2], volume: f64, power: [f64; 2], omega: f64) -> ([f64; 2], [f64; 2]) {
    use elmer_itermethods::IterScalar;
    let real = |x: f64| Complex64::new(x, 0.0);
    let skin = if current[0] > f64::MIN_POSITIVE || current[1] > f64::MIN_POSITIVE {
        let i = Complex64::new(current[0], current[1]);
        let a = i.norm();
        let z = (Complex64::new(power[0], power[1]) * real(volume)).fortran_div(real(a * a));
        let z2 = real(1.0).fortran_div(z);
        [z2.re, z2.im]
    } else {
        [f64::MIN_POSITIVE; 2]
    };
    let prox = if av[0][0] > f64::MIN_POSITIVE || av[0][1] > f64::MIN_POSITIVE || av[1][0] > f64::MIN_POSITIVE || av[1][1] > f64::MIN_POSITIVE {
        let b1 = Complex64::new(av[0][0], av[1][0]).norm();
        let b2 = Complex64::new(av[0][1], av[1][1]).norm();
        let z = Complex64::new(power[0], power[1])
            .fortran_div(Complex64::new(0.0, 1.0))
            .fortran_div(real(volume))
            .fortran_div(real(omega))
            .fortran_div(real(b1 * b1 + b2 * b2));
        [z.re, (-z).im]
    } else {
        [f64::MAX; 2]
    };
    (skin, prox)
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

        // LagrangeVar: the circuit unknowns of the target's solver
        // (LagrangeMultiplierName(Azsol % Solver)).
        let lagrange: Option<Vec<f64>> = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.variable == Some(az))
            .map(|s| crate::circuits::lagrange_multiplier_name(&s.params))
            .and_then(|name| ctx.sim.vars.id(&name))
            .map(|v| ctx.sim.vars.by_id(v).values.clone());
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut force_vector = vec![vec![0.0; n_rows]; tot_dofs];
        let omega = if joule { angular_frequency(ctx)? } else { 0.0 };
        let mut total_heating = 0.0;
        // Calculate Complex Power / Calculate Body Current (MagnetoDynamics2D.F90:
        // 3011-3022, 3186-3199), per body; both read BAtIp(7:8), which only
        // Joule heating computes.
        let homogenization = ctx.params().logical("calculate homogenization parameters") == Some(true);
        if homogenization && flux_dofs != 4 {
            return Err(SolverError::fatal(CALLER, "Real solution, Calculate Homogenization Parameters omitted"));
        }
        let complex_power = ctx.params().logical("calculate complex power") == Some(true);
        if complex_power && flux_dofs != 4 {
            return Err(SolverError::fatal(CALLER, "Real solution, Complex Power omitted"));
        }
        // Calculate Homogenization Parameters turns on the body currents,
        // complex powers and average flux densities (:3168-3184).
        let complex_power = complex_power || homogenization;
        let body_current = ctx.params().logical("calculate body current") == Some(true) || homogenization;
        let average_b = ctx.params().logical("calculate average magnetic flux density") == Some(true) || homogenization;
        // BodyId = GetBody() is set by the Joule heating branch.
        if (complex_power || body_current || average_b) && !joule {
            return Err(unsupported(
                "Calculate Complex Power, Body Current, Average Magnetic Flux Density or Homogenization Parameters without Calculate Joule Heating",
            ));
        }
        if homogenization {
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Angular Frequency", omega);
        }
        // Calculate Component Lorentz Force (MagnetoDynamics2D.F90:3023,
        // 3491-3516, 3686-3746) reads BAtIp(1:4) and BAtIp(7:8).
        let lorentz = ctx.params().logical("calculate component lorentz force") == Some(true);
        if lorentz && (!joule || flux_dofs != 4) {
            return Err(unsupported("Calculate Component Lorentz Force without the harmonic Joule heating"));
        }
        let n_bodies = ctx.sim.model.bodies.len();
        let mut body_power = vec![[0.0f64; 2]; n_bodies];
        let mut body_currents = vec![[0.0f64; 2]; n_bodies];
        let mut body_lorentz = vec![[[0.0f64; 2]; 2]; n_bodies];
        // BodyVolumes and BodyAvBre / BodyAvBim (:3214-3245), with
        // `Compute Average Magnetic Flux Density` of each body (default
        // true).
        let mut body_volumes = vec![0.0f64; n_bodies];
        let mut body_av_b = vec![[[0.0f64; 2]; 2]; n_bodies];
        let body_av_on: Vec<bool> =
            ctx.sim.model.bodies.iter().map(|b| b.logical("compute average magnetic flux density") != Some(false)).collect();
        // ModelDepth = GetCircuitModelDepth() (:3146).
        let depth = crate::circuits::circuit_model_depth(ctx)?;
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
            let coil = if ctx.body_params(e).is_some_and(|b| b.body.get("component").is_some()) {
                element_coil(ctx, e)?
            } else {
                None
            };
            let sigma33 = if matches!(coil, Some(Coil::Stranded(..))) { homogenization_sigma(ctx, e)? } else { None };
            if complex_power && sigma33.is_some() {
                return Err(SolverError::fatal(
                    CALLER,
                    "Calculate Complex Power for Stranded & Homogenization model is not implemented.",
                ));
            }
            // LagrangeVar % Values(Id), 1-based.
            let lag = |id: usize| -> Result<f64, SolverError> {
                let l = lagrange.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "Lagrange multiplier of the circuits not found"))?;
                l.get(id.wrapping_sub(1))
                    .copied()
                    .ok_or_else(|| SolverError::fatal(CALLER, "Circuit variable id out of range"))
            };
            let mut coil_values = Vec::new();
            if joule {
                match coil {
                    // localV(1:2) of a massive coil.
                    Some(Coil::Massive(id)) => coil_values = vec![0.0 + lag(id)?, 0.0 + lag(id + 1)?],
                    Some(Coil::Stranded(id, ..)) => coil_values = vec![lag(id)?, lag(id + 1)?],
                    // V0, V1, ... of a foil winding, re and im.
                    Some(Coil::Foil(id, dofs, ..)) => {
                        for k in 1..dofs {
                            coil_values.push(lag(id + 2 * k)?);
                            coil_values.push(lag(id + 2 * k + 1)?);
                        }
                    }
                    None => {}
                }
            }
            let alpha = match coil {
                Some(Coil::Foil(..)) => {
                    let id = ctx.sim.vars.id("alpha");
                    nodes
                        .iter()
                        .map(|&k| {
                            id.map(|id| ctx.sim.vars.by_id(id))
                                .and_then(|v| v.slot(k).and_then(|s| v.values.get(v.dofs * s).copied()))
                                .unwrap_or(0.0)
                        })
                        .collect()
                }
                _ => Vec::new(),
            };
            let body_id = ctx.body_params(e).map(|b| b.body_id);
            // mu = 'Relative Permeability' * 4d-7*PI, for the complex power.
            let mu: Vec<f64> = if complex_power {
                let material = ctx.body_params(e).and_then(|b| b.material);
                if material.is_some_and(|m| matches!(m.get("relative permeability"), Some(Value::Real { rows, cols, .. }) if rows * cols > 1)) {
                    return Err(unsupported("Calculate Complex Power with a tensor Relative Permeability"));
                }
                match material.map(|m| ctx.real_at_nodes(m, "relative permeability", e)).transpose()?.flatten() {
                    Some(v) => v.iter().map(|m| m * 4.0e-7 * std::f64::consts::PI).collect(),
                    None => {
                        ctx.warn(CALLER, "Relative Permeability not found!");
                        vec![0.0; n]
                    }
                }
            } else {
                Vec::new()
            };
            let model_depth = if coil.is_some() && joule { crate::circuits::circuit_model_depth(ctx)? } else { 1.0 };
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
                    // CondAtIp (complex under the stranded homogenization
                    // model's sigma 33), PotAtIp = -i omega A (0 in a
                    // stranded coil), with the coil's circuit term.
                    let (c, c_im) = match &sigma33 {
                        Some((re, imv)) => (interp(basis, re), interp(basis, imv)),
                        None => (interp(basis, &cond), 0.0),
                    };
                    let cond_c = Complex64::new(c, 0.0) + Complex64::new(0.0, 1.0) * c_im;
                    let (mut p1, mut p2) = if matches!(coil, Some(Coil::Stranded(..))) {
                        (0.0, 0.0)
                    } else {
                        (omega * sum(&pot[1], &|k| basis[k]), -omega * sum(&pot[0], &|k| basis[k]))
                    };
                    let mut grads_coeff = -1.0 / model_depth;
                    if axi {
                        grads_coeff /= x;
                    }
                    match coil {
                        Some(Coil::Stranded(_, n_j, mult)) => {
                            let current = Complex64::new(coil_values[0], coil_values[1]);
                            let v = if mult != Complex64::new(0.0, 0.0) {
                                crate::circuits::cdiv(mult * current * n_j, cond_c)
                            } else {
                                crate::circuits::cdiv(current * n_j, cond_c)
                            };
                            p1 += v.re;
                            p2 += v.im;
                        }
                        Some(Coil::Massive(_)) => {
                            p1 -= grads_coeff * coil_values[0];
                            p2 -= grads_coeff * coil_values[1];
                        }
                        Some(Coil::Foil(_, _, thickness, _)) => {
                            let local_alpha = thickness * sum(&alpha, &|k| basis[k]);
                            let (mut v1, mut v2) = (0.0, 0.0);
                            for (k, pair) in coil_values.chunks(2).enumerate() {
                                v1 += pair[0] * local_alpha.powi(k as i32);
                                v2 += pair[1] * local_alpha.powi(k as i32);
                            }
                            p1 -= grads_coeff * v1;
                            p2 -= grads_coeff * v2;
                        }
                        None => {}
                    }
                    b_at[4] = 0.5 * (p1 * p1 + p2 * p2);
                    // REAL(CondAtIp * BAtIp(5)), CondAtIp * (p1 + i p2).
                    b_at[5] = c * b_at[4];
                    total_heating += weight * b_at[5];
                    if sigma33.is_some() {
                        let j = cond_c * Complex64::new(p1, p2);
                        b_at[6] = j.re;
                        b_at[7] = j.im;
                    } else {
                        b_at[6] = c * p1;
                        b_at[7] = c * p2;
                    }
                    // BMagnAtIP = SQRT(ABS(Bx*Bx) + ABS(By*By)).
                    let bx = Complex64::new(b_at[0], b_at[2]);
                    let by = Complex64::new(b_at[1], b_at[3]);
                    let bmagn = ((bx * bx).norm() + (by * by).norm()).sqrt();
                    let bid = body_id.unwrap_or(0);
                    if lorentz && (1..=n_bodies).contains(&bid) {
                        // LorentzForceDensX = ModelDepth*Weight*By/Jz*ABS(Jz)*ABS(Jz),
                        // Y = -ModelDepth*Weight*Bx/Jz*ABS(Jz)*ABS(Jz), 0 where Jz = 0.
                        let jz = Complex64::new(b_at[6], b_at[7]);
                        let (fx, fy) = if jz != Complex64::new(0.0, 0.0) {
                            let a = jz.norm();
                            let f = |b: Complex64| crate::circuits::cdiv(b * (depth * weight), jz) * a * a;
                            (f(by), -f(bx))
                        } else {
                            (Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0))
                        };
                        let bl = &mut body_lorentz[bid - 1];
                        bl[0][0] += fx.re;
                        bl[0][1] += fy.re;
                        bl[1][0] += fx.im;
                        bl[1][1] += fy.im;
                    }
                    // The laminate loss model of a foil winding with in-plane
                    // proximity (:3518-3527), real conductivity assumed.
                    let laminate_power = match coil {
                        Some(Coil::Foil(_, _, _, Some(lt))) => {
                            let mu0 = 4.0e-7 * std::f64::consts::PI;
                            let skindepth = (2.0 / (omega * c * mu0)).sqrt();
                            let lambda = lt / skindepth;
                            let fsk = 3.0 / lambda * (lambda.sinh() - lambda.sin()) / (lambda.cosh() - lambda.cos());
                            let t = lt * omega * bmagn;
                            let lpd = 1.0 / 24.0 * c * (t * t) * fsk;
                            total_heating += weight * depth * lpd;
                            Some(lpd)
                        }
                        _ => None,
                    };
                    if complex_power && (1..=n_bodies).contains(&bid) {
                        let mut power = Complex64::new(0.0, 0.0);
                        let current = Complex64::new(b_at[6], b_at[7]);
                        let mu_at_ip = interp(&basis[..n], &mu);
                        let cond_at_ip = Complex64::new(c, 0.0);
                        if cond_at_ip.norm() > f64::MIN_POSITIVE {
                            let a = current.norm();
                            power += crate::circuits::cdiv(Complex64::new(depth * weight * (a * a), 0.0), cond_at_ip);
                        }
                        let (b1, b2) = (Complex64::new(b_at[0], b_at[2]).norm(), Complex64::new(b_at[1], b_at[3]).norm());
                        power += Complex64::new(0.0, 1.0) * depth * weight * omega / mu_at_ip * (b1 * b1 + b2 * b2);
                        if let Some(lpd) = laminate_power {
                            power.re += depth * weight * lpd;
                        }
                        body_power[bid - 1][0] += power.re;
                        body_power[bid - 1][1] += power.im;
                    }
                    if body_current && (1..=n_bodies).contains(&bid) {
                        body_currents[bid - 1][0] += weight * b_at[6];
                        if flux_dofs == 4 {
                            body_currents[bid - 1][1] += weight * b_at[7];
                        }
                    }
                    if average_b && (1..=n_bodies).contains(&bid) {
                        body_volumes[bid - 1] += weight * depth;
                        if body_av_on[bid - 1] {
                            let av = &mut body_av_b[bid - 1];
                            av[0][0] += weight * b_at[0];
                            av[0][1] += weight * b_at[1];
                            if flux_dofs == 4 {
                                av[1][0] += weight * b_at[2];
                                av[1][1] += weight * b_at[3];
                            }
                        }
                    }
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
        // The face terms (MagnetoDynamics2D.F90:3642-3651); no RHS.
        if ctx.params().logical("discontinuous galerkin") == Some(true)
            && ctx.params().logical("average within materials") == Some(true)
        {
            add_local_face_terms(ctx, axi)?;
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
        let es = |v: f64| elmer_solver::fortran_fmt::es(v, 12, 3);
        if lorentz {
            for (j, bl) in body_lorentz.iter_mut().enumerate() {
                for part in bl.iter_mut() {
                    for v in part.iter_mut() {
                        if v.is_nan() {
                            *v = 0.0;
                        }
                    }
                }
                for (i, (part, name)) in [(0, "re"), (1, "re"), (0, "im"), (1, "im")].into_iter().enumerate() {
                    let v = bl[i / 2][part];
                    let key = format!("Lorentz Force {} {name}", part + 1);
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: {key} in Body {}:", j + 1), v);
                    ctx.info(&key, &format!("Body {} : {}", j + 1, es(v)), 6);
                }
            }
            // GetComponentBodyIds: `Body`, else `Master Bodies`.
            for j in 0..ctx.sim.model.components.len() {
                let cp = &ctx.sim.model.components[j];
                let ids = ["body", "master bodies"].iter().find_map(|k| match cp.get(k) {
                    Some(Value::Integer(v)) => Some(v.clone()),
                    _ => None,
                });
                let Some(ids) = ids else { continue };
                let mut total = [[0.0f64; 2]; 2];
                for (part, t) in total.iter_mut().enumerate() {
                    for (i, ti) in t.iter_mut().enumerate() {
                        for &bid in &ids {
                            let bl = body_lorentz
                                .get((bid as usize).wrapping_sub(1))
                                .ok_or_else(|| SolverError::fatal(CALLER, format!("Component {} names no body {bid}", j + 1)))?;
                            *ti += bl[part][i];
                        }
                    }
                }
                let sim = &mut ctx.sim.model.simulation;
                for (part, name) in [(0, "re"), (1, "im")] {
                    for (i, v) in total[part].iter().enumerate() {
                        // The Fortran literal is continued without a leading
                        // `&`, so the next line's indentation is part of it.
                        let key = format!("res: Lorentz Force {} {name}{:18}in Component {}", i + 1, "", j + 1);
                        elmer_solver::results::add_result(sim, &key, *v);
                    }
                }
            }
        }
        if complex_power {
            for (j, pw) in body_power.iter().enumerate() {
                let sim = &mut ctx.sim.model.simulation;
                elmer_solver::results::add_result(sim, &format!("res: Power re in Body {}:", j + 1), pw[0]);
                ctx.info("Compex Power re", &format!("Body {} : {}", j + 1, es(pw[0])), 6);
                let sim = &mut ctx.sim.model.simulation;
                elmer_solver::results::add_result(sim, &format!("res: Power im in Body {}:", j + 1), pw[1]);
                ctx.info("Compex Power im", &format!("Body {} : {}", j + 1, es(pw[1])), 6);
            }
            // The components' bodies: GetComponentHomogenizationBodyIds.
            for j in 0..ctx.sim.model.components.len() {
                let cp = &ctx.sim.model.components[j];
                let ids = ["homogenization parameters body", "body", "master bodies"]
                    .iter()
                    .find_map(|k| match cp.get(k) {
                        Some(Value::Integer(v)) => Some(v.clone()),
                        _ => None,
                    });
                let Some(ids) = ids else { continue };
                let mut total = [0.0f64; 2];
                for (i, t) in total.iter_mut().enumerate() {
                    for &bid in &ids {
                        let pw = body_power
                            .get((bid as usize).wrapping_sub(1))
                            .ok_or_else(|| SolverError::fatal(CALLER, format!("Component {} names no body {bid}", j + 1)))?;
                        *t += pw[i];
                    }
                }
                let sim = &mut ctx.sim.model.simulation;
                elmer_solver::results::add_result(sim, &format!("res: Power re in Component {}", j + 1), total[0]);
                elmer_solver::results::add_result(sim, &format!("res: Power im in Component {}", j + 1), total[1]);
            }
        }
        if body_current {
            for (j, bc) in body_currents.iter().enumerate() {
                let sim = &mut ctx.sim.model.simulation;
                elmer_solver::results::add_result(sim, &format!("res: Body Current re in Body {}:", j + 1), bc[0]);
                ctx.info("Body Current re", &format!("Body {} : {}", j + 1, es(bc[0])), 6);
                if flux_dofs == 4 {
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: Body Current im in Body {}:", j + 1), bc[1]);
                    ctx.info("Body Current im", &format!("Body {} : {}", j + 1, es(bc[1])), 6);
                }
            }
        }
        // The components' sums over GetComponentHomogenizationBodyIds
        // (:3787-3830): volumes, currents and complex powers.
        let n_comp = ctx.sim.model.components.len();
        let comp_bodies: Vec<Option<Vec<i32>>> = ctx.sim.model.components.iter().map(homogenization_body_ids).collect();
        let body = |v: &[f64], bid: i32, j: usize| -> Result<f64, SolverError> {
            v.get((bid as usize).wrapping_sub(1))
                .copied()
                .ok_or_else(|| SolverError::fatal(CALLER, format!("Component {} names no body {bid}", j + 1)))
        };
        let mut comp_volumes = vec![0.0f64; n_comp];
        let mut comp_currents = vec![[0.0f64; 2]; n_comp];
        let mut comp_power = vec![[0.0f64; 2]; n_comp];
        if average_b {
            let vols = body_volumes.clone();
            for (j, ids) in comp_bodies.iter().enumerate() {
                for &bid in ids.iter().flatten() {
                    comp_volumes[j] += body(&vols, bid, j)?;
                }
            }
        }
        if body_current {
            for (j, ids) in comp_bodies.iter().enumerate() {
                let Some(ids) = ids else { continue };
                for i in 0..2 {
                    let col: Vec<f64> = body_currents.iter().map(|c| c[i]).collect();
                    for &bid in ids {
                        comp_currents[j][i] += body(&col, bid, j)?;
                    }
                }
            }
        }
        if complex_power {
            for (j, ids) in comp_bodies.iter().enumerate() {
                let Some(ids) = ids else { continue };
                for i in 0..2 {
                    let col: Vec<f64> = body_power.iter().map(|c| c[i]).collect();
                    for &bid in ids {
                        comp_power[j][i] += body(&col, bid, j)?;
                    }
                }
            }
        }
        // Average Magnetic Flux Density (:3832-3877): the body averages
        // times ModelDepth, then the components' volume-weighted sums.
        let mut comp_av_b = vec![[[0.0f64; 2]; 2]; n_comp];
        if average_b {
            for j in 0..n_bodies {
                if !body_av_on[j] {
                    continue;
                }
                for i in 0..2 {
                    body_av_b[j][0][i] = body_av_b[j][0][i] * depth / body_volumes[j];
                    let key = format!("Average Magnetic Flux Density {}", i + 1);
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: {key} in Body {}:", j + 1), body_av_b[j][0][i]);
                    ctx.info(&key, &format!("Body {} : {}", j + 1, es(body_av_b[j][0][i])), 6);
                    if flux_dofs == 4 {
                        body_av_b[j][1][i] = body_av_b[j][1][i] * depth / body_volumes[j];
                        let sim = &mut ctx.sim.model.simulation;
                        elmer_solver::results::add_result(sim, &format!("res: {key} im in Body {}:", j + 1), body_av_b[j][1][i]);
                        ctx.info(&format!("{key} im"), &format!("Body {} : {}", j + 1, es(body_av_b[j][1][i])), 6);
                    }
                }
            }
            for (j, ids) in comp_bodies.iter().enumerate() {
                let Some(ids) = ids else { continue };
                for i in 0..2 {
                    for &bid in ids {
                        let b = (bid as usize).wrapping_sub(1);
                        let (vol, av) = match (body_volumes.get(b), body_av_b.get(b)) {
                            (Some(v), Some(a)) => (*v, a),
                            _ => return Err(SolverError::fatal(CALLER, format!("Component {} names no body {bid}", j + 1))),
                        };
                        comp_av_b[j][0][i] += vol / comp_volumes[j] * av[0][i];
                        comp_av_b[j][1][i] += vol / comp_volumes[j] * av[1][i];
                    }
                }
            }
        }
        if homogenization {
            for j in 0..n_bodies {
                let (skin, prox) = homogenization_params(
                    body_currents[j],
                    [body_av_b[j][0], body_av_b[j][1]],
                    body_volumes[j],
                    body_power[j],
                    omega,
                );
                let bp = &ctx.sim.model.bodies[j];
                let cond_comp = bp.string("homogenization conductivity output component").map(|c| c.trim().to_string());
                let nu_comp = bp.string("homogenization reluctivity output component").map(|c| c.trim().to_string());
                for (what, comp, v) in [("Conductivity", cond_comp, skin), ("Reluctivity", nu_comp, prox)] {
                    let Some(comp) = comp else { continue };
                    for (part, x) in [("re", v[0]), ("im", v[1])] {
                        let key = format!("Homogenization {what} {comp} {part}");
                        let sim = &mut ctx.sim.model.simulation;
                        elmer_solver::results::add_result(sim, &format!("res: {key} in Body {}:", j + 1), x);
                        ctx.info(&key, &format!("Body {} : {}", j + 1, es(x)), 6);
                    }
                }
            }
            for j in 0..n_comp {
                let (skin, prox) = homogenization_params(
                    comp_currents[j],
                    [comp_av_b[j][0], comp_av_b[j][1]],
                    comp_volumes[j],
                    comp_power[j],
                    omega,
                );
                let cp = &ctx.sim.model.components[j];
                let cond_comp = cp.string("homogenization conductivity output component").map(|c| c.trim().to_string());
                let nu_comp = cp.string("homogenization reluctivity output component").map(|c| c.trim().to_string());
                for (what, comp, v) in [("sigma", cond_comp, skin), ("nu", nu_comp, prox)] {
                    let Some(comp) = comp else { continue };
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: {what}_{comp}_component({}) re ", j + 1), v[0]);
                    elmer_solver::results::add_result(sim, &format!("res: {what}_{comp}_component({}) im ", j + 1), v[1]);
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
        // WRITE( Message, * ) 'Result Norm: ',TotNorm (list-directed).
        let msg = format!(" Result Norm: {}", elmer_solver::elmer_saveio::fortran::list_real(tot_norm));
        ctx.info(CALLER, msg.trim_end(), 4);
        Ok(())
    }
}

/// `AddLocalFaceTerms` and `LocalJumps` (MagnetoDynamics2D.F90:4011-4115):
/// on each interior edge whose parents share a material, `(s [u], [v])`
/// with `[u] = u_1 - u_2`, the weight times `x` in axial symmetry.
fn add_local_face_terms(ctx: &mut SolverCtx<'_>, axi: bool) -> Result<(), SolverError> {
    let fatal = |m: String| SolverError::fatal("LocalJumps", m);
    let (mut ls1, mut ls2) = (Vec::new(), Vec::new());
    for (p1, p2, face) in elmer_solver::dg_edges(ctx.mesh)? {
        let Some(p2) = p2 else { continue };
        // ActiveBoundaryElement(Face): every DG index of both parents.
        ctx.element_slots(p1, &mut ls1);
        ctx.element_slots(p2, &mut ls2);
        if ls1.contains(&NO_DOF) || ls2.contains(&NO_DOF) {
            continue;
        }
        // ASSOCIATED(GetMaterial(P1), GetMaterial(P2)).
        let m1 = ctx.body_params(p1).and_then(|b| b.material);
        let m2 = ctx.body_params(p2).and_then(|b| b.material);
        match (m1, m2) {
            (Some(a), Some(b)) if std::ptr::eq(a, b) => {}
            _ => continue,
        }
        let n = face.len();
        let ftype = ElementType(match n {
            2 => 202,
            3 => 203,
            _ => return Err(unsupported("edges of more than 3 nodes")),
        });
        let (el1, el2) = (ctx.mesh.element(p1), ctx.mesh.element(p2));
        let (n1, n2) = (el1.nodes.len(), el2.nodes.len());
        if ls1.len() != n1 || ls2.len() != n2 {
            return Err(unsupported("face terms of elements with other than nodal DG dofs"));
        }
        let fxyz: Vec<[f64; 3]> = face.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let x1: Vec<[f64; 3]> = el1.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let x2: Vec<[f64; 3]> = el2.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let fdef = elmer_fe::element_type(ftype.0).map_err(|e| fatal(e.to_string()))?;
        let d1 = elmer_fe::element_type(el1.etype.0).map_err(|e| fatal(e.to_string()))?;
        let d2 = elmer_fe::element_type(el2.etype.0).map_err(|e| fatal(e.to_string()))?;
        let rule = elmer_fe::quadrature::gauss_points(ftype, None).map_err(|e| fatal(e.to_string()))?;
        let m = n1 + n2;
        let mut stiff = vec![0.0; m * m];
        let mut status = MetricStatus::default();
        for t in 0..rule.len() {
            let mut fb = BasisEval::default();
            elmer_fe::info::element_info(fdef, &fxyz, [rule.u[t], rule.v[t], rule.w[t]], 2, &mut status, &mut fb)
                .map_err(|e| fatal(e.to_string()))?;
            let mut s = rule.s[t] * fb.det_j;
            if axi {
                s *= interp(&fb.basis[..n], &fxyz.iter().map(|c| c[0]).collect::<Vec<_>>());
            }
            let mut jump = vec![0.0; m];
            for (k, (def, nodes, xyz)) in [(d1, &el1.nodes, &x1), (d2, &el2.nodes, &x2)].into_iter().enumerate() {
                let uvw = parent_uvw(&face, nodes, def, &fb.basis[..n])?;
                let mut pb = BasisEval::default();
                elmer_fe::info::element_info(def, xyz, uvw, 2, &mut status, &mut pb).map_err(|e| fatal(e.to_string()))?;
                let (off, cnt, sign) = if k == 0 { (0, n1, 1.0) } else { (n1, n2, -1.0) };
                for q in 0..cnt {
                    jump[off + q] = sign * pb.basis[q];
                }
            }
            for p in 0..m {
                for q in 0..m {
                    stiff[p * m + q] += s * jump[q] * jump[p];
                }
            }
        }
        // In parallel a face between partitions is half on each.
        let Some(share) = ctx.partition_share([Some(p1), Some(p2)]) else { continue };
        if share != 1.0 {
            stiff.iter_mut().for_each(|v| *v *= share);
        }
        let ls = LocalSystem { n: m, stiff, mass: None, damp: None, force: vec![0.0; m] };
        let mut slots = ls1.clone();
        slots.extend_from_slice(&ls2);
        ctx.update_global_equations(&ls, &slots)?;
    }
    Ok(())
}

/// `GetParentUVW`: the parent's reference coordinates at a point of the
/// edge `face` whose basis values there are `fb`.
pub(crate) fn parent_uvw(face: &[u32], parent: &[u32], def: &elmer_fe::ElementTypeDef, fb: &[f64]) -> Result<[f64; 3], SolverError> {
    let mut uvw = [0.0; 3];
    for (i, f) in face.iter().enumerate() {
        let j = parent
            .iter()
            .position(|p| p == f)
            .ok_or_else(|| SolverError::fatal("GetParentUVW", "Could not find all nodes in parent!"))?;
        uvw[0] += fb[i] * def.node_u[j];
        uvw[1] += fb[i] * def.node_v[j];
        uvw[2] += fb[i] * def.node_w[j];
    }
    Ok(uvw)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// GetParentUVW: the edge midpoint of a triangle's second edge.
    #[test]
    fn parent_uvw_maps_an_edge_point_into_the_parent() {
        let def = elmer_fe::element_type(303).unwrap();
        let uvw = parent_uvw(&[12, 13], &[11, 12, 13], def, &[0.5, 0.5]).unwrap();
        assert!((uvw[0] - 0.5).abs() < 1e-15 && (uvw[1] - 0.5).abs() < 1e-15);
        assert!(parent_uvw(&[12, 14], &[11, 12, 13], def, &[0.5, 0.5]).is_err());
    }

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
