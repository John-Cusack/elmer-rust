//! `MagnetoDynamicsCalcFields` (CalcFields.F90) when its target is a nodal
//! 2D potential (`MagnetoDynamics2D`, `MagnetoDynamics2DHarmonic`): the
//! magnetic flux density `B = curl(A e_z)` (with the `A/r` term in axial
//! symmetry), the magnetic field strength (constant scalar reluctivity), the
//! magnetic vector potential, the electric field, the current density and
//! the Joule heating, real or complex (`re`/`im`),
//! as nodal fields (one L2 projection per component with the section's
//! linear solver, `GlobalSol`) and as elemental DG fields (the element mass
//! matrix inverted locally, `LocalSol`).
//!
//! [`init_section`] is `MagnetoDynamicsCalcFields_Init0` and `_Init`: the
//! target solver, `Variable = -nooutput hr_dummy` and the `Exported
//! Variable` list, so the fields exist before the solvers run, as in Elmer.
//! The solver variable keeps the last component solved, its norm the one
//! `Show Norm Index` names.
//!
//! For a `WhitneyAVSolver` target the reluctivity at each point is the
//! scalar, the nodal `Reluctivity(3,3)` tensor interpolated, or the
//! `Reluctivity Function` of the point's `B` (CalcFields.F90:1700-1830), and
//! `Separate Magnetic Energy` gives the electric and magnetic field
//! energies and the magnetic coenergy (CalcFields.F90:2746-2756).
//!
//! A transient Piola target (first-order time derivative) has `E = -dA/dt
//! - grad V`, the time derivative from the previous time level's
//! solution (CalcFields.F90:1151-1156, 1592-1600, 1663-1666), and its thin
//! lines give `res: thin line power` (CalcFields.F90:2958-3070).
//!
//! Coil components of a circuit: a transient nodal 2D target, massive
//! coils of a harmonic nodal 2D one, and a 3D edge-element one, harmonic (massive coils and foil windings) or
//! transient (massive, stranded and foil winding coils), whose `E` takes
//! the circuit voltages (`- localV grad W`) or currents (`I N_j w /
//! sigma`) from the Lagrange multiplier.
//!
//! Refused rather than skipped: the other `Calculate *` fields (field
//! strength, JxB, Maxwell stress, winding voltage, permeability, nodal
//! forces and heating), other coils, velocities,
//! tensor conductivities, transient targets other than the Piola one, eigen
//! targets, `Vtu Style`, the
//! elemental modes, DG averaging and a constant mass matrix; in parallel
//! also the nodal fields, halo elements, layer and component results.
//! The integral results (`res:` energies, powers) are only logged; a
//! SaveScalars that would save them is refused in `elmer-run`.

use std::sync::Arc;

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Model, SolverCtx, SolverError};

const CALLER: &str = "MagnetoDynamicsCalcFields";

/// Whether `params` runs `MagnetoDynamicsCalcFields`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params).is_some_and(|(_, e)| e.eq_ignore_ascii_case("magnetodynamicscalcfields"))
}

/// The `Procedure` string as `GetString` returns it (`"<file> <entry>"`).
fn procedure_string(p: &ParamMap) -> String {
    elmer_solver::solver::procedure_of(p).map_or_else(String::new, |(l, e)| format!("{l} {e}"))
}

/// The target of `MagnetoDynamicsCalcFields_Init0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Target {
    /// 1-based solver index (`Target Variable Solver Index`).
    pub index: usize,
    /// Components of the target variable (2 for a harmonic one).
    pub vdofs: usize,
    /// An edge-element (`WhitneyAV*`) target.
    pub hcurl: bool,
}

/// `MagnetoDynamicsCalcFields_Init0`: `Potential Variable`'s solver (its
/// components counted from the `:n` of its `Variable`), else the last
/// solver whose `Procedure` names one of the four potential solvers.
pub fn target(solvers: &[ParamMap], sp: &ParamMap) -> Result<Target, SolverError> {
    if let Some(pname) = sp.string("potential variable") {
        let pname = pname.trim();
        for (i, s) in solvers.iter().enumerate() {
            let sname = s.string("variable").unwrap_or("");
            let j = sname.find('[').filter(|&j| j > 0).unwrap_or(sname.trim_end().len());
            if sname[..j].eq_ignore_ascii_case(pname) {
                let vdofs = sname.match_indices(':').filter_map(|(k, _)| sname[k + 1..].chars().next()?.to_digit(10)).sum::<u32>();
                let hcurl = procedure_string(s).contains("WhitneyAV");
                return Ok(Target { index: i + 1, vdofs: vdofs as usize, hcurl });
            }
        }
        return Err(SolverError::fatal(
            "MagnetoDynamicsCalcFields_Init0",
            format!("Could not find solver for variable: {pname}"),
        ));
    }
    for (i, s) in solvers.iter().enumerate().rev() {
        let sname = procedure_string(s);
        let found = if sname.contains("WhitneyAVHarmonicSolver") {
            Some((2, true))
        } else if sname.contains("MagnetoDynamics2DHarmonic") {
            Some((2, false))
        } else if sname.contains("WhitneyAVSolver") {
            Some((1, true))
        } else if sname.contains("MagnetoDynamics2D") {
            Some((1, false))
        } else {
            None
        };
        if let Some((vdofs, hcurl)) = found {
            return Ok(Target { index: i + 1, vdofs, hcurl });
        }
    }
    Err(SolverError::fatal(
        "MagnetoDynamicsCalcFields_Init0",
        "Could not determine target variable type (real or complex)",
    ))
}

fn logical(p: &ParamMap, k: &str) -> Option<bool> {
    p.logical(k)
}

fn has_prefix(p: &ParamMap, prefix: &str) -> bool {
    p.0.keys().any(|k| k.starts_with(prefix))
}

/// `MagnetoDynamicsCalcFields_Init0` and `_Init` for solver section `i`
/// (nothing when Init0 finds no target: the solve then fails as Elmer's
/// Init0 does). `dim` is `CoordinateSystemDimension()`.
pub fn init_section(model: &mut Model, i: usize, dim: usize) {
    let Ok(t) = target(&model.solvers, &model.solvers[i]) else { return };
    let transient = model.simulation.string("simulation type").is_some_and(|s| s.trim().eq_ignore_ascii_case("transient"));
    let lorentz = model.body_forces.iter().any(|b| has_prefix(b, "angular velocity") || has_prefix(b, "lorentz velocity"));
    let layer_bc = model.boundary_conditions.iter().any(|b| b.get("layer electric conductivity").is_some());
    let force_components = model
        .components
        .iter()
        .any(|c| logical(c, "calculate magnetic force") == Some(true) || logical(c, "calculate magnetic torque") == Some(true));
    let target_eigen = logical(&model.solvers[t.index - 1], "eigen analysis") == Some(true);
    // `_Init`: the integral results start at zero in the Simulation section.
    elmer_solver::results::add_result(&mut model.simulation, "res: Eddy current power", 0.0);
    if logical(&model.solvers[i], "separate magnetic energy") == Some(true) {
        elmer_solver::results::add_result(&mut model.simulation, "res: Electric Field Energy", 0.0);
        elmer_solver::results::add_result(&mut model.simulation, "res: Magnetic Field Energy", 0.0);
    } else {
        elmer_solver::results::add_result(&mut model.simulation, "res: ElectroMagnetic Field Energy", 0.0);
    }
    if logical(&model.solvers[i], "show angular frequency") == Some(true) {
        elmer_solver::results::add_result(&mut model.simulation, "res: Angular Frequency", 0.0);
    }
    // CalcFields.F90:227-239.
    if model.boundary_conditions.iter().any(|b| logical(b, "magnetic flux average") == Some(true)) {
        let sim = &mut model.simulation;
        elmer_solver::results::add_result(sim, "res: Magnetic Flux Average", 0.0);
        elmer_solver::results::add_result(sim, "res: Magnetic Flux Density Average", 0.0);
        if t.vdofs != 1 {
            elmer_solver::results::add_result(sim, "res: Magnetic Flux im Average", 0.0);
            elmer_solver::results::add_result(sim, "res: Magnetic Flux Density im Average", 0.0);
        }
        elmer_solver::results::add_result(sim, "res: Magnetic Flux Area", 0.0);
    }
    let sp = &mut model.solvers[i];
    let add_new = |sp: &mut ParamMap, k: &str, v: Value| {
        if sp.get(k).is_none() {
            sp.insert(k, v);
        }
    };
    // _Init0.
    if target_eigen {
        add_new(sp, "Eigen Analysis", Value::Logical(true));
    }
    add_new(sp, "Target Variable Real Field", Value::Logical(t.vdofs != 2));
    add_new(sp, "Target Variable Solver Index", Value::Integer(vec![t.index as i32]));

    // _Init.
    let fdim = if logical(sp, "2d result fields") == Some(true) && dim == 2 { dim } else { 3 };
    let mut real = logical(sp, "target variable real field").unwrap_or(false);
    if logical(sp, "vtu style") == Some(true) {
        real = true;
    }
    let complex = !real;
    sp.insert("Variable", Value::Str("-nooutput hr_dummy".into()));
    sp.insert("Linear System refactorize", Value::Logical(false));
    let mut list: Vec<String> = Vec::new();
    let vec_field = |name: &str, n: usize, e: &str| {
        if real {
            format!("{name}{e}[{name}{e}:{n}]")
        } else {
            format!("{name}{e}[{name} re{e}:{n} {name} im{e}:{n}]")
        }
    };
    let on = |sp: &ParamMap, k: &str| logical(sp, k) == Some(true);
    let nodal = match logical(sp, "skip nodal fields") {
        Some(skip) => !skip,
        None => logical(sp, "calculate nodal fields").unwrap_or(true),
    };
    if nodal {
        if logical(sp, "calculate magnetic flux density").unwrap_or(true) {
            list.push(vec_field("Magnetic Flux Density", fdim, ""));
        }
        if on(sp, "calculate magnetic vector potential") {
            list.push(vec_field("Magnetic Vector Potential", 3, ""));
        }
        if on(sp, "calculate magnetic field strength") {
            list.push(vec_field("Magnetic Field Strength", fdim, ""));
        }
        if on(sp, "calculate jxb") {
            list.push(vec_field("JxB", 3, ""));
        }
        if on(sp, "calculate maxwell stress") {
            list.push(vec_field("Maxwell Stress", 6, ""));
        }
        if on(sp, "calculate current density") {
            list.push(vec_field("Current Density", 3, ""));
        }
        if on(sp, "calculate joule heating") {
            list.push("Joule Heating".into());
        }
        if on(sp, "calculate harmonic loss") && !real {
            list.push("Harmonic Loss Linear".into());
            list.push("Harmonic Loss Quadratic".into());
        }
        if on(sp, "calculate homogenization loss") && !real {
            list.push("Proximity Loss".into());
        }
        if transient || complex || lorentz {
            if on(sp, "calculate electric field") {
                list.push(vec_field("Electric Field", 3, ""));
            }
            if on(sp, "calculate winding voltage") {
                list.push(if real { "Winding Voltage".into() } else { vec_field("Winding Voltage", 1, "") });
            }
        }
        if on(sp, "calculate relative permeability") {
            list.push(if real { "Relative Permeability".into() } else { vec_field("Relative Permeability", 1, "") });
        }
        if on(sp, "calculate electric scalar potential") && real {
            list.push("Electric Scalar Potential".into());
        }
    }
    if on(sp, "calculate current density") && layer_bc && !real {
        list.push("Surface Current[Surface Current re:3 Surface Current im:3]".into());
    }
    if on(sp, "calculate nodal heating") {
        list.push("Nodal Joule Heating".into());
    }
    if force_components || on(sp, "calculate nodal forces") {
        list.push(format!("Nodal Force[Nodal Force:{fdim}]"));
    }
    if !on(sp, "discontinuous galerkin") {
        let elemental = match logical(sp, "skip elemental fields") {
            Some(skip) => !skip,
            None => logical(sp, "calculate elemental fields").unwrap_or(true),
        };
        if elemental {
            let dg = |s: String| format!("-dg {s}");
            if logical(sp, "calculate magnetic flux density").unwrap_or(true) {
                list.push(dg(vec_field("Magnetic Flux Density", fdim, " E")));
            }
            if on(sp, "calculate magnetic vector potential") {
                list.push(dg(vec_field("Magnetic Vector Potential", 3, " E")));
            }
            if on(sp, "calculate magnetic field strength") {
                list.push(dg(vec_field("Magnetic Field Strength", fdim, " E")));
            }
            if on(sp, "calculate jxb") {
                list.push(dg(vec_field("JxB", 3, " E")));
            }
            if on(sp, "calculate maxwell stress") {
                list.push(dg(vec_field("Maxwell Stress", 6, " E")));
            }
            if on(sp, "calculate current density") {
                list.push(dg(vec_field("Current Density", 3, " E")));
            }
            if on(sp, "calculate joule heating") {
                list.push("-dg Joule Heating E".into());
            }
            if on(sp, "calculate harmonic loss") && !real {
                list.push("-dg Harmonic Loss Linear E".into());
                list.push("-dg Harmonic Loss Quadratic E".into());
            }
            if on(sp, "calculate homogenization loss") && !real {
                list.push("-dg Proximity Loss E".into());
            }
            if transient || complex || lorentz {
                if on(sp, "calculate electric field") {
                    list.push(dg(vec_field("Electric Field", 3, " E")));
                }
                if on(sp, "calculate winding voltage") {
                    list.push(if real { "-dg Winding Voltage E".into() } else { dg(vec_field("Winding Voltage", 1, " E")) });
                }
            }
            if on(sp, "calculate relative permeability") {
                list.push(if real {
                    "-dg Relative Permeability E".into()
                } else {
                    dg(vec_field("Relative Permeability", 1, " E"))
                });
            }
            if force_components || on(sp, "calculate nodal forces") {
                list.push(format!("-dg Nodal Force E[Nodal Force E:{fdim}]"));
            }
        }
    }
    let mut k = 1;
    while sp.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    for s in list {
        sp.insert(&format!("Exported Variable {k}"), Value::Str(s));
        k += 1;
    }
}

/// `LUDecomp` (LinearAlgebra.F90:191) of the column-major `n x n` matrix:
/// column pivoting, the diagonal replaced by its reciprocal.
pub(crate) fn lu_decomp(a: &mut [f64], n: usize, pivot: &mut [usize]) -> bool {
    let at = |i: usize, j: usize| j * n + i;
    for i in 0..n {
        let mut j = i;
        for k in i + 1..n {
            if a[at(i, k)].abs() > a[at(i, j)].abs() {
                j = k;
            }
        }
        if a[at(i, j)].abs() == 0.0 {
            return false;
        }
        pivot[i] = j;
        if j != i {
            for k in 0..=i {
                a.swap(at(k, j), at(k, i));
            }
        }
        for k in i + 1..n {
            a[at(i, k)] /= a[at(i, i)];
        }
        for k in i + 1..n {
            if j != i {
                a.swap(at(k, i), at(k, j));
            }
            for l in i + 1..n {
                a[at(k, l)] -= a[at(k, i)] * a[at(i, l)];
            }
        }
    }
    pivot[n - 1] = n - 1;
    for i in 0..n {
        if a[at(i, i)].abs() == 0.0 {
            return false;
        }
        a[at(i, i)] = 1.0 / a[at(i, i)];
    }
    true
}

/// `LUSolve` (LinearAlgebra.F90) with the pivots of [`lu_decomp`].
pub(crate) fn lu_solve(n: usize, a: &[f64], x: &mut [f64], pivot: &[usize]) {
    let at = |i: usize, j: usize| j * n + i;
    for i in 0..n {
        let mut s = x[i];
        for j in 0..i {
            s -= a[at(i, j)] * x[j];
        }
        x[i] = a[at(i, i)] * s;
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for j in i + 1..n {
            s -= a[at(i, j)] * x[j];
        }
        x[i] = s;
    }
    for i in (0..n).rev() {
        if pivot[i] != i {
            x.swap(i, pivot[i]);
        }
    }
}

/// `SUM(a(1:n) * b(1:n))`.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b) {
        s += x * y;
    }
    s
}

/// One of the computed fields: the nodal and elemental variables Elmer
/// finds by name (`VariableGet`), and its number of components.
struct Field {
    nodal: Option<elmer_solver::VarId>,
    elem: Option<elmer_solver::VarId>,
    m: usize,
}

impl Field {
    fn any(&self) -> bool {
        self.nodal.is_some() || self.elem.is_some()
    }
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

/// `ListGetAngularFrequency(pSolver % Values, Found, Element)`.
pub(crate) fn angular_frequency(ctx: &SolverCtx<'_>, psp: &ParamMap, e: ElemId) -> Result<Option<f64>, SolverError> {
    let two_pi = 2.0 * std::f64::consts::PI;
    let bp = ctx.body_params(e);
    let lists = [
        Some(psp),
        bp.as_ref().and_then(|b| b.equation),
        bp.as_ref().and_then(|b| b.material),
        Some(ctx.simulation_params()),
        Some(ctx.params()),
    ];
    for p in lists.into_iter().flatten() {
        if let Some(f) = ctx.creal(p, "frequency")? {
            return Ok(Some(two_pi * f));
        }
        if let Some(w) = ctx.creal(p, "angular frequency")? {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

/// A scalar (1x1 or dependent) keyword; tensors are refused.
fn scalar_at_nodes(ctx: &SolverCtx<'_>, p: &ParamMap, k: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    if let Some(Value::Real { rows, cols, .. }) = p.get(k) {
        if *rows * *cols != 1 {
            return Err(unsupported(format!("a tensor '{k}'")));
        }
    }
    Ok(ctx.real_at_nodes(p, k, e)?.unwrap_or_else(|| vec![0.0; n]))
}

/// `MagnetoDynamicsCalcFields` for the nodal 2D target `t`.
pub fn solve(ctx: &mut SolverCtx<'_>, t: Target, dt: f64, transient: bool) -> Result<(), SolverError> {
    let sp = ctx.params().clone();
    let parallel = ctx.comm.size() > 1;
    if sp.integer("target variable solver index").is_none() {
        return Err(unsupported("a section without the MagnetoDynamicsCalcFields_Init edits"));
    }
    for k in [
        "eigen analysis",
        "vtu style",
        "constant mass matrix",
        "average within materials",
        "discontinuous galerkin",
        "impose circuit current",
    ] {
        if logical(&sp, k) == Some(true) {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    // A variable name (CalcFields.F90:756), not a logical.
    if sp.get("precomputed electric potential").is_some() {
        return Err(unsupported("'Precomputed Electric Potential'"));
    }
    if sp.integer("calculate elemental mode").is_some_and(|m| m != 0) {
        return Err(unsupported("'Calculate Elemental Mode'"));
    }
    let m = &ctx.sim.model;
    // `LorentzConductivity` (CalcFields.F90:790).
    let lorentz = m.body_forces.iter().any(|b| has_prefix(b, "angular velocity") || has_prefix(b, "lorentz velocity"));
    // Coils are ported for a transient nodal 2D target and a steady
    // harmonic edge-element one (below).
    let has_coils = m.components.iter().any(|c| c.get("coil type").is_some());
    let harmonic_edge = t.hcurl && t.vdofs == 2 && !transient;
    let transient_edge = t.hcurl && t.vdofs != 2 && transient;
    let harmonic_nodal = !t.hcurl && t.vdofs == 2 && !transient;
    if has_coils && !(transient && !t.hcurl) && !harmonic_edge && !transient_edge && !harmonic_nodal {
        return Err(unsupported("coil components outside a transient nodal 2D, a harmonic or a transient edge-element target"));
    }
    // LossEstimation (CalcFields.F90:982-1012): without loss coefficients
    // in the materials only the Joule loss by bodies.
    let loss_estimation = logical(&sp, "loss estimation") == Some(true);
    if loss_estimation {
        if m.materials.iter().any(|mt| has_prefix(mt, "harmonic loss")) {
            return Err(unsupported("'Loss Estimation' with harmonic loss coefficients or exponents in a material"));
        }
        if sp.get("harmonic loss filename").is_some() {
            return Err(unsupported("'Harmonic Loss Filename'"));
        }
        // OldLossKeywords without `Harmonic Loss Frequency Exponent`.
        if sp.get("harmonic loss frequency exponent").is_none() {
            ctx.warn(CALLER, "Harmonic loss requires > Harmonic Loss Linear Coefficient < in material section!");
            ctx.warn(CALLER, "Harmonic loss requires > Harmonic Loss Quadratic Coefficient < in material section!");
            ctx.info(CALLER, "Consider using more generic keywords for loss computation!", 4);
        }
    }
    let mut body_loss = vec![0.0f64; m.bodies.len() + 1];
    // CalculateFluxLinkage (CalcFields.F90:1019-1031): per component, real
    // and imaginary.
    let flux_linkage = logical(&sp, "calculate flux linkage") == Some(true);
    if flux_linkage && sp.get("flux linkage current name").is_some() {
        return Err(unsupported("'Flux Linkage Current Name'"));
    }
    let mut comp_flux = vec![[0.0f64; 2]; m.components.len() + 1];
    if m.materials.iter().any(|mt| mt.get("reluctivity function").is_some()) && t.vdofs == 2 {
        return Err(SolverError::fatal(CALLER, "Reluctivity Function not implemented in complex cases!"));
    }
    let psp = m
        .solvers
        .get(t.index - 1)
        .cloned()
        .ok_or_else(|| SolverError::fatal(CALLER, "no target solver section"))?;
    if logical(&psp, "eigen analysis") == Some(true) || psp.get("matrix multiplier name").is_some() {
        return Err(unsupported("an eigen or topology-optimisation target"));
    }
    // A transient edge target: its WhitneyAVSolver refuses all but the
    // first-order time derivative (`pSolver % TimeOrder == 1`). Transient
    // nodal targets are checked below.
    let axi = match ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key) {
        None => false,
        Some(s) if s == "cartesian" || s == "cartesian 2d" || s == "cartesian 3d" => false,
        Some(s) if s == "axi symmetric" || s == "cylindric symmetric" => true,
        Some(s) => return Err(unsupported(format!("Coordinate System = {s}"))),
    };
    let dim = ctx.mesh.dim();
    if t.hcurl && dim != 3 {
        return Err(SolverError::fatal(CALLER, "an edge-element target needs a 3D mesh"));
    }
    if !t.hcurl && dim != 2 {
        return Err(unsupported("a nodal target on a mesh that is not 2D"));
    }
    // The target potential.
    let pvar = ctx
        .sim
        .slots
        .iter()
        .find(|s| s.id == t.index)
        .and_then(|s| s.variable)
        .ok_or_else(|| SolverError::fatal(CALLER, "the target solver has no variable"))?;
    // `vDOFs = pSolver % Variable % DOFs` (Init0's count only decides the
    // exported names).
    let vdofs = ctx.sim.vars.by_id(pvar).dofs;
    if !(1..=2).contains(&vdofs) {
        return Err(unsupported(format!("a target variable of {vdofs} components")));
    }
    let real = vdofs == 1;
    // A transient target: an edge-element one (above), or a real nodal one
    // of first order in time, PSOL = (SOL - SOL(tstep=-1)) / dt
    // (CalcFields.F90:1151-1155).
    if transient && !t.hcurl {
        if !real {
            return Err(unsupported("a transient run of a harmonic nodal target"));
        }
        let order = ctx.sim.slots.iter().find(|s| s.id == t.index).map_or(0, |s| s.time_order);
        if order != 1 {
            return Err(unsupported(format!("a transient target of time order {order}")));
        }
    }
    // LagrangeVar: the circuit unknowns of the target solver.
    let lagrange: Option<Vec<f64>> = ctx
        .sim
        .vars
        .id(&crate::circuits::lagrange_multiplier_name(&psp))
        .map(|v| ctx.sim.vars.by_id(v).values.clone());
    let model_depth = if has_coils { crate::circuits::circuit_model_depth(ctx)? } else { 1.0 };
    let fdim = if logical(&sp, "2d result fields") == Some(true) { dim } else { 3 };
    let norm_index = sp.integer("show norm index").map_or(0, |i| i.max(0) as usize);
    let harm_power = if logical(&sp, "calculate harmonic peak power") == Some(true) { 1.0 } else { 0.5 };

    // The fields Elmer finds by name; the ones not ported are refused.
    let vars = &ctx.sim.vars;
    let get = |n: &str| vars.id(n);
    for n in [
        "jxb",
        "winding voltage",
        "maxwell stress",
        "nodal joule heating",
        "harmonic loss linear",
        "harmonic loss quadratic",
        "proximity loss",
        "electric scalar potential",
        "surface current",
    ] {
        // The 3D skin boundaries fill `Surface Current` (below).
        if n == "surface current" && dim == 3 {
            continue;
        }
        if get(n).is_some() || get(&format!("{n} e")).is_some() {
            return Err(unsupported(format!("the field '{n}'")));
        }
    }
    let field = |n: &str, m: usize| Field { nodal: get(n), elem: get(&format!("{n} e")), m };
    let mfd = field("magnetic flux density", fdim * vdofs);
    let mfs = field("magnetic field strength", fdim * vdofs);
    let vp = field("magnetic vector potential", 3 * vdofs);
    // `Electric Field` is exported for a transient or harmonic target, or
    // with a moving conductor (CalcFields.F90:356, 849).
    let ef = if real && !transient && !lorentz {
        Field { nodal: None, elem: None, m: 3 }
    } else {
        field("electric field", 3 * vdofs)
    };
    let cd = field("current density", 3 * vdofs);
    // `MPerm`: `1/Nu(1,1)/mu0`, between the current density and the Joule
    // heating (JXB and FWP, refused above, would come between).
    let mperm = field("relative permeability", vdofs);
    let jh = field("joule heating", 1);
    // `Nodal Force`: the assembled load itself, not projected.
    let nf = field("nodal force", fdim);
    let fields = [&mfd, &mfs, &vp, &ef, &cd, &mperm, &jh, &nf];
    if flux_linkage && !(vp.any() && cd.any()) {
        ctx.warn("CalcFields", "Calculate Flux Linkage requested but Vector Potential and/or Current Density missing!");
    }
    // GetHystereticMFS adds to FORCE(:,4:6), the field strength only after
    // a real 3-component flux density.
    let zirka = mfs.any() && crate::zirka::any_zirka(ctx);
    if zirka && !(real && !t.hcurl && mfd.any() && fdim == 3) {
        return Err(unsupported(
            "a Zirka material's field strength other than after a real 3-component flux density on a nodal target",
        ));
    }
    if mfs.any() {
        let m = &ctx.sim.model;
        if m.body_forces.iter().chain(&m.materials).any(|b| b.get("magnetization").is_some() || b.get("magnetization im").is_some())
        {
            return Err(unsupported("a 'Magnetization' array"));
        }
    }
    if nf.any() {
        if axi {
            return Err(unsupported("nodal forces in axial symmetry"));
        }
        if ctx.sim.model.boundary_conditions.iter().any(|b| b.get("air gap length").is_some()) {
            return Err(unsupported("nodal forces with 'Air Gap Length' (CalcBoundaryModels)"));
        }
        if ctx.sim.model.bodies.iter().any(|b| b.get("torque groups").is_some()) {
            return Err(unsupported("'Torque Groups' (NodalTorque)"));
        }
        if logical(&sp, "nodal force jxb") == Some(true) {
            return Err(unsupported("'Nodal Force JxB'"));
        }
        for c in &ctx.sim.model.components {
            if logical(c, "rotor mode") == Some(true) {
                return Err(unsupported("a component in 'Rotor Mode'"));
            }
        }
    }
    let ncol: usize = fields.iter().filter(|f| f.any()).map(|f| f.m).sum();
    let nodal_fields = fields.iter().any(|f| f.nodal.is_some());
    let elemental_fields = fields.iter().any(|f| f.elem.is_some());
    // In parallel the elemental fields are local to each partition and the
    // integrals are summed (CalcFields.F90:2700-2706). The nodal fields'
    // projection (GlobalSol, :3661-3716) is the partitioned DefaultSolve of
    // the local mass matrix and load; `Nodal Force` is the partition's own
    // `Gforce` column (:2471-2474), not summed over the interface. Halo
    // elements, layer and component results are not ported there.
    if parallel {
        if ctx.sim.halo_elements().is_some() {
            return Err(unsupported("halo elements in parallel"));
        }
        if ctx.sim.model.boundary_conditions.iter().any(|b| b.get("layer electric conductivity").is_some()) {
            return Err(unsupported("'Layer Electric Conductivity' in parallel"));
        }
        let comp_forces = ctx.sim.model.components.iter().any(|c| {
            logical(c, "calculate magnetic force") == Some(true) || logical(c, "calculate magnetic torque") == Some(true)
        });
        if nf.any() && comp_forces {
            return Err(unsupported("component forces and torques in parallel (ComponentNodalForceReduction)"));
        }
    }

    let id = ctx.solver_id();
    let ix = ctx.sim.slots.iter().position(|s| s.id == id).expect("running solver has a slot");
    let slot_perm = ctx.sim.slots[ix].perm.clone();
    let hr = ctx.sim.slots[ix].variable.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
    for f in &fields {
        if let Some(v) = f.nodal {
            let var = ctx.sim.vars.by_id(v);
            let same = match (&var.perm, &slot_perm) {
                (Some(a), Some(b)) => Arc::ptr_eq(a, b) || a[..] == b[..],
                _ => false,
            };
            if !same || var.dofs != f.m {
                return Err(unsupported(format!("the field '{}' on another permutation", var.name)));
            }
        }
        if let Some(v) = f.elem {
            let var = ctx.sim.vars.by_id(v);
            if var.kind != elmer_core::FieldKind::Dg || var.dofs != f.m {
                return Err(unsupported(format!("the field '{}' that is not a DG field", var.name)));
            }
        }
    }

    let impose_bf_current = match logical(&sp, "impose body force current") {
        Some(b) => b,
        None => ctx.sim.model.body_forces.iter().any(|b| has_prefix(b, "current density")),
    };

    // An edge-element target: its DOF layout (`WhitneyAV*` keep their own,
    // nodal V first, then the edges).
    // `ImposeBodyForcePotential` of an edge-element target.
    let mut bf_potential_on = false;
    let edge = if t.hcurl {
        if axi {
            return Err(unsupported("an edge-element target in axial symmetry"));
        }
        if logical(&psp, "second kind basis") == Some(true) {
            return Err(unsupported("an edge-element target with 'second kind basis'"));
        }
        elmer_solver::edge_style::check_edge_style(&psp, false, CALLER)?;
        let piola = crate::piola::is_piola(&psp);
        let bf_potential = match logical(&sp, "impose body force potential") {
            Some(b) => b,
            None => ctx.sim.model.body_forces.iter().any(|b| b.get("electric potential").is_some()),
        };
        // `ElPotSol = GetReal(BodyForce, 'Electric Potential')` (CalcFields.F90:
        // 1143-1150): taken off `E` at the points below. Without one in any
        // body force only `JouleHeatingFromCurrent` changes.
        if bf_potential && (vdofs != 1 || transient) && ctx.sim.model.body_forces.iter().any(|b| b.get("electric potential").is_some()) {
            return Err(unsupported("'Impose Body Force Potential' with a body force 'Electric Potential' outside a steady real target"));
        }
        bf_potential_on = bf_potential;
        if piola {
            if vdofs != 1 {
                return Err(unsupported("a harmonic Piola edge-element target"));
            }
            let degree = if logical(&psp, "quadratic approximation") == Some(true) { 2 } else { 1 };
            Some(EdgeTarget::Piola(degree))
        } else {
            let case = crate::Case::from_view(ctx.mesh, &ctx.sim.model);
            let with_v = vdofs == 2 || crate::steady::scalar_potential(&case, &psp);
            let lay = crate::layout::AvLayout::build(&case, t.index, with_v)?;
            // The framework layout's slots (conformed under `Apply
            // Conforming BCs`), else the AvLayout's.
            let n_slots = ctx
                .sim
                .slots
                .iter()
                .position(|s| s.variable == Some(pvar))
                .and_then(|ix| ctx.sim.slot_dofs(ix))
                .map_or(lay.n(), |d| d.perm().n_slots);
            if ctx.sim.vars.by_id(pvar).values.len() != vdofs * n_slots {
                return Err(SolverError::fatal(CALLER, "the potential has not been solved on the edge layout yet"));
            }
            Some(EdgeTarget::Whitney(Box::new(case), lay))
        }
    } else {
        None
    };

    ctx.default_initialize()?;
    let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
    let mut gforce = if nodal_fields { vec![vec![0.0; n_rows]; ncol] } else { Vec::new() };
    let elems: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < ctx.mesh.n_bulk()).collect();
    let mut slots = Vec::new();
    let mut power = 0.0;
    let mut energy = [0.0f64; 3];
    let mut energy_known = true;
    let mut hb_integ_problem = false;
    let eps0 = ctx.constants().real("permittivity of vacuum").unwrap_or(8.854187817e-12);
    let mut omega = 0.0;
    // `Wbase` as the last coil element left it (`GetWPotential`, :1234),
    // for the 3D skin boundaries; zero before any (:974).
    let mut last_wbase: Vec<f64> = Vec::new();
    let mut status = MetricStatus::default();
    // `dt` of a transient Piola run, for `PSOL = (SOL - SOL(Tstep=-1)) / dt`.
    let piola_dt = if transient {
        Some(ctx.scalar("timestep size").ok_or_else(|| SolverError::fatal(CALLER, "a transient run without a timestep size"))?)
    } else {
        None
    };
    for &e in &elems {
        let el = ctx.mesh.element(e);
        let etype = el.etype;
        let nodes: Vec<u32> = el.nodes.to_vec();
        let n = nodes.len();
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let eq_n = n;
        let bp = ctx.body_params(e);
        // `GetComponentParams`: `Components(i)` of the body's `Component`,
        // which Elmer indexes unchecked.
        if let Some(c) = bp.as_ref().and_then(|b| b.body.integer("component")) {
            let nc = ctx.sim.model.components.len();
            if usize::try_from(c).map_or(true, |c| c == 0 || c > nc) {
                return Err(SolverError::fatal(CALLER, format!("a body has Component = {c}, but the case has {nc} components")));
            }
        }
        let material = bp.as_ref().and_then(|b| b.material).cloned();
        let body_force = bp.as_ref().and_then(|b| b.body_force).cloned();
        omega = angular_frequency(ctx, &psp, e)?.unwrap_or(0.0);
        // BodyForceCurrDens(3, 1:n), complex: in 3D `GetComplexVector(...,
        // 'Current Density')` (components `1..3`, `im 1..3`), in 2D the z
        // component from the scalar.
        let mut bf_cd: [(Vec<f64>, Vec<f64>); 3] = std::array::from_fn(|_| (vec![0.0; n], vec![0.0; n]));
        if impose_bf_current {
            if let Some(bf) = &body_force {
                if dim == 3 {
                    if bf.get("current density").is_some() || bf.get("current density im").is_some() {
                        return Err(unsupported("a 'Current Density' array in 3D"));
                    }
                    for (c, cd_c) in bf_cd.iter_mut().enumerate() {
                        cd_c.0 = scalar_at_nodes(ctx, bf, &format!("current density {}", c + 1), e, n)?;
                        if vdofs == 2 {
                            cd_c.1 = scalar_at_nodes(ctx, bf, &format!("current density im {}", c + 1), e, n)?;
                        }
                    }
                } else {
                    bf_cd[2].0 = scalar_at_nodes(ctx, bf, "current density", e, n)?;
                    if vdofs == 2 {
                        bf_cd[2].1 = scalar_at_nodes(ctx, bf, "current density im", e, n)?;
                    }
                }
                if let Some(mult) = ctx.creal(bf, "current density multiplier")? {
                    for cd_c in bf_cd.iter_mut() {
                        cd_c.0.iter_mut().chain(cd_c.1.iter_mut()).for_each(|v| *v *= mult);
                    }
                }
            }
        }
        // GetCMPLXElectricConductivityTensor (MagnetoDynamicsUtils.F90:37-126):
        // a scalar on the diagonal, or a constant real array (a row or
        // column on the diagonal, else the 3x3 tensor), the same at every
        // node.
        let c_tensor = match &material {
            Some(mt) => match mt.get("electric conductivity") {
                Some(Value::Real { rows, cols, .. }) if *rows * *cols != 1 => Some(crate::material::conductivity(mt)?),
                _ => None,
            },
            None => None,
        };
        let (c_re, c_im) = match &material {
            Some(mt) => (
                if c_tensor.is_some() { vec![0.0; n] } else { scalar_at_nodes(ctx, mt, "electric conductivity", e, n)? },
                scalar_at_nodes(ctx, mt, "electric conductivity im", e, n)?,
            ),
            None => (vec![0.0; n], vec![0.0; n]),
        };

        let mut mass = vec![0.0; eq_n * eq_n];
        let mut force = vec![vec![0.0; eq_n]; ncol.max(1)];
        // GetHystereticMFS(Element, FORCE(:,4:6)) (CalcFields.F90:1377-1380).
        if zirka {
            if let Some(zf) = crate::zirka::hysteretic_mfs(ctx, pvar, e, axi)? {
                for (p, h) in zf.iter().enumerate() {
                    force[3][p] += h[0];
                    force[4][p] += h[1];
                }
            }
        }
        // `HasReluctivityFunction`, else GetReluctivity: a tensor at the
        // nodes or a constant scalar (`Nu = diag(R_ip)`), CalcFields.F90:
        // 1331-1349.
        let has_function = material.as_ref().is_some_and(crate::reluct::has_function);
        // `HasHBCurve` (CalcFields.F90:1124), as WhitneyAVSolver_Init left it.
        let hbc = match &material {
            Some(mt) if !has_function => crate::material::hb_curve(mt)?,
            _ => None,
        };
        if hbc.is_some() && edge.is_none() {
            return Err(unsupported("an H-B Curve with a nodal potential"));
        }
        let tensor = match (&material, has_function || hbc.is_some()) {
            (Some(mt), false) => crate::reluct::nodal_tensor(ctx, mt, e, CALLER)?,
            _ => None,
        };
        let needs_nu = mfs.any() || nf.any() || mperm.any();
        let nu_nodes = match &material {
            _ if has_function || hbc.is_some() || tensor.is_some() => vec![0.0; n],
            None if needs_nu => return Err(SolverError::fatal(CALLER, format!("element {} has no material", e.0))),
            // Only the field energy needs it: without one the energy is
            // not known (and a SaveScalars of it is refused below).
            m => match m.as_ref().map(|mt| scalar_reluctivity(ctx, mt, e, n)) {
                Some(Ok(v)) => v,
                Some(Err(err)) if needs_nu => return Err(err),
                _ => {
                    energy_known = false;
                    vec![0.0; n]
                }
            },
        };
        // `AIMAG(Nu)` of a complex target: `Reluctivity im`, constant over
        // the element (GetReluctivityTensorC, Utils.F90:296).
        let nu_im_el = match &material {
            Some(mt)
                if !real && !has_function && hbc.is_none() && (mt.get("reluctivity im").is_some() || mt.get("relative reluctivity im").is_some()) =>
            {
                crate::material::complex_reluctivity(mt, ctx.constants())?.map(|(_, im)| im).filter(|im| im.iter().flatten().any(|v| *v != 0.0))
            }
            _ => None,
        };
        // GetComplexVector('Magnetization') (DefUtils.F90:1749): the body
        // force's, else the material's; real and imaginary parts.
        let mut magnetization: Option<[[Vec<f64>; 3]; 2]> = None;
        if mfs.any() {
            for src in [&body_force, &material].into_iter().flatten() {
                let found = (1..=3).any(|c| {
                    src.get(&format!("magnetization {c}")).is_some() || src.get(&format!("magnetization im {c}")).is_some()
                });
                if found {
                    let part = |im: &str| -> Result<[Vec<f64>; 3], SolverError> {
                        Ok([
                            scalar_at_nodes(ctx, src, &format!("magnetization{im} 1"), e, n)?,
                            scalar_at_nodes(ctx, src, &format!("magnetization{im} 2"), e, n)?,
                            scalar_at_nodes(ctx, src, &format!("magnetization{im} 3"), e, n)?,
                        ])
                    };
                    magnetization = Some([part("")?, part(" im")?]);
                    break;
                }
            }
        }
        // GetPermittivity: `Relative Permittivity` times that of vacuum, else
        // `Permittivity`, else vacuum.
        let pr_nodes = match &material {
            Some(mt) => match ctx.real_at_nodes(mt, "relative permittivity", e)? {
                Some(r) => r.iter().map(|x| eps0 * x).collect(),
                None => ctx.real_at_nodes(mt, "permittivity", e)?.unwrap_or_else(|| vec![eps0; n]),
            },
            None => vec![eps0; n],
        };
        // The transient real E (CalcFields.F90:1592-1650): -dA/dt outside
        // stranded coils and the coil terms of the circuit unknowns.
        let real_e = if transient {
            let coil = element_coil(ctx, e, lagrange.as_deref(), n)?;
            let pv = ctx.sim.vars.by_id(pvar);
            let prev = pv
                .prev_values
                .first()
                .ok_or_else(|| SolverError::fatal(CALLER, "the target has no previous solution"))?;
            let psol: Vec<f64> = nodes
                .iter()
                .map(|&nd| pv.slot(nd).map_or(0.0, |s| (pv.values[s] - prev[s]) / dt))
                .collect();
            // CMat_ip(1,1), of the array when the conductivity is one
            // (GetElectricConductivityTensor, MagnetoDynamicsUtils.F90:37-90).
            let c11 = match &c_tensor {
                _ if matches!(coil_kind(&coil), Some("foil winding")) => vec![0.0; n],
                Some(t) => vec![t[0][0]; n],
                None => c_re.clone(),
            };
            Some(RealE { psol, coil, c11, depth: model_depth })
        } else {
            None
        };
        if lorentz && edge.is_none() {
            return Err(unsupported("velocity body forces without an edge basis"));
        }
        // A coil of a harmonic (CalcFields.F90:1472-1545) or a transient
        // (:1592-1650) edge-element target.
        let hcoil = if harmonic_edge && has_coils {
            harmonic_coil(ctx, e, lagrange.as_deref(), &c_re, &c_im)?
        } else if transient_edge && has_coils {
            if matches!(edge, Some(EdgeTarget::Piola(_))) {
                return Err(unsupported("coil components of a Piola edge-element target"));
            }
            // A massive coil's or a foil winding's E reads `Wbase`, which
            // `Coil Use W Vector` leaves unread.
            if let Some(cp) = crate::circuits::component_params(ctx, e)? {
                let ct = cp.string("coil type").map(elmer_core::normalize_key);
                if logical(cp, "coil use w vector") == Some(true) && ct.as_deref() != Some("stranded") {
                    return Err(unsupported("'Coil Use W Vector' outside a stranded coil of a transient edge-element target"));
                }
            }
            match real_e.as_ref().map(|r| &r.coil) {
                None | Some(None) => None,
                Some(Some(CoilE::Massive { v })) => Some(EdgeCoil { v: [*v, 0.0], wbase: w_potential_base(ctx, e)?, stranded: None, foil: None }),
                Some(Some(CoilE::Foil { v, thickness, alpha: _ })) => {
                    let v = v.iter().map(|&(x, vf)| ([x, 0.0], vf)).collect();
                    let foil = foil_edge(ctx, e, cp_of(ctx, e)?, v, *thickness, &c_re, &c_im, false)?;
                    Some(EdgeCoil { v: [0.0; 2], wbase: w_potential_base(ctx, e)?, stranded: None, foil: Some(foil) })
                }
                Some(Some(CoilE::Stranded { current, n_j })) => {
                    if c_tensor.is_some() {
                        return Err(unsupported("a tensor conductivity in a stranded coil of a transient edge-element target"));
                    }
                    let wvec = stranded_wvec(ctx, e)?;
                    let wbase = if wvec.is_some() { Vec::new() } else { w_potential_base(ctx, e)? };
                    let stranded = StrandedE { current: *current, n_j: *n_j, wvec, c33: c_re.clone() };
                    Some(EdgeCoil { v: [0.0; 2], wbase, stranded: Some(stranded), foil: None })
                }
            }
        } else {
            None
        };
        if let Some(h) = hcoil.as_ref().filter(|h| !h.wbase.is_empty()) {
            last_wbase.clone_from(&h.wbase);
        }
        if c_tensor.is_some() && hcoil.as_ref().is_some_and(|h| h.foil.is_some()) {
            return Err(unsupported("a tensor conductivity in a 3D foil winding"));
        }
        // A massive coil of a harmonic nodal 2D target (CalcFields.F90:
        // 1503-1510): its voltage, re and im, times `Circuit Equation
        // Voltage Factor`.
        let massive_v = if harmonic_nodal && has_coils { harmonic_nodal_coil(ctx, e, lagrange.as_deref())? } else { None };
        // HasAngularVelocity / HasLorenzVelocity (CalcFields.F90:1351-1357).
        let mut motion = crate::local::Motion::default();
        if let Some(bf) = body_force.as_ref().filter(|_| lorentz) {
            if has_prefix(bf, "angular velocity") {
                motion.omega = Some(vector_at_nodes(ctx, bf, "angular velocity", e, n)?);
            }
            if has_prefix(bf, "lorentz velocity") {
                motion.lorentz = Some(vector_at_nodes(ctx, bf, "lorentz velocity", e, n)?);
            }
        }
        let (ips, np) = match &edge {
            None => (
                nodal_points(ctx, pvar, vdofs, &nodes, &xyz, etype, axi, omega, real_e.as_ref(), massive_v, model_depth, &mut status)?,
                n,
            ),
            Some(EdgeTarget::Whitney(case, lay)) => {
                edge_points(ctx, pvar, vdofs, case, lay, e, omega, &motion, piola_dt, hcoil.as_ref(), &mut status)?
            }
            Some(EdgeTarget::Piola(degree)) => piola_points(ctx, pvar, e, *degree, &motion, piola_dt)?,
        };
        let el_pot = match &body_force {
            Some(bf) if bf_potential_on => ctx.real_at_nodes(bf, "electric potential", e)?,
            _ => None,
        };
        for (j, ip) in ips.iter().enumerate() {
            let (s, basis, b, mut ev, vp_ip, ccj) = (ip.s, &ip.basis[..n], ip.b, ip.e, ip.vp, ip.ccj);
            // `E(1,:) - MATMUL(ElPotSol(1,1:n), dBasisdx(1:n,:))`
            // (CalcFields.F90:1685-1687).
            if let Some(pot) = &el_pot {
                for k in 0..3 {
                    ev[0][k] -= pot.iter().zip(&ip.db).fold(0.0, |a, (v, d)| a + v * d[k]);
                }
            }
            // Nu(1:3,1:3): the function at B (`DummyVals = B(1,:)`, point
            // j), the interpolated tensor, or diag(R_ip).
            // HasHBCurve (CalcFields.F90:1697-1716): `R_ip = H(babs)/babs`
            // and `w_dens` the integral of the curve up to `babs`.
            let mut hb_w = None;
            let nu_t: [[f64; 3]; 3] = if let Some(c) = &hbc {
                let mut ss = 0.0;
                for k in 0..3 {
                    ss += if real { b[0][k] * b[0][k] } else { b[0][k] * b[0][k] + b[1][k] * b[1][k] };
                }
                let babs = ss.sqrt().max(1.0e-8);
                let r_ip = c.h(babs) / babs;
                hb_w = Some(c.energy(babs).unwrap_or_else(|| {
                    hb_integ_problem = true;
                    0.0
                }));
                let mut d = [[0.0; 3]; 3];
                for (k, dk) in d.iter_mut().enumerate() {
                    dk[k] = r_ip;
                }
                d
            } else if has_function {
                let mt = material.as_ref().expect("a material with the function");
                crate::reluct::function_at_calcfields(ctx, mt, e, basis, j + 1, &b[0], CALLER)?
            } else if let Some(tn) = &tensor {
                crate::reluct::interp_tensor(basis, tn)
            } else {
                let r_ip = dot(basis, &nu_nodes);
                let mut d = [[0.0; 3]; 3];
                for (k, dk) in d.iter_mut().enumerate() {
                    dk[k] = r_ip;
                }
                d
            };
            let nu_im: [[f64; 3]; 3] = nu_im_el.map_or([[0.0; 3]; 3], |t| t.map(|r| r.map(|v| basis.iter().fold(0.0, |acc, b| acc + b * v))));
            // MATMUL(REAL(Nu), x)(k).
            let nub = |x: &[f64; 3], k: usize| {
                let mut v = 0.0;
                for (l, xl) in x.iter().enumerate() {
                    v += nu_t[k][l] * xl;
                }
                v
            };
            let mut cmat_re = [[0.0f64; 3]; 3];
            let mut cmat_im = [[0.0f64; 3]; 3];
            let c_re_ip = dot(&c_re, basis);
            let c_im_ip = dot(&c_im, basis);
            for k in 0..3 {
                cmat_re[k][k] = c_re_ip;
                cmat_im[k][k] = c_im_ip;
            }
            // `CMat_ip(k,l) = SUM( Tcoef(k,l,1:n) * Basis(1:n) )` (CalcFields.F90:1463).
            if let Some(t) = &c_tensor {
                for k in 0..3 {
                    for l in 0..3 {
                        cmat_re[k][l] = basis[..n].iter().fold(0.0, |acc, b| acc + t[k][l] * b);
                    }
                }
            }
            // GetElectricConductivityTensor: a foil winding's Tcoef(1,1) = 0;
            // in 3D the nodal tensors are then turned by RotM.
            if let Some(f) = hcoil.as_ref().and_then(|h| h.foil.as_ref()) {
                for k in 0..3 {
                    for l in 0..3 {
                        let (mut v, mut w) = (0.0, 0.0);
                        for ((t, ti), b) in f.tensor.iter().zip(&f.tensor_im).zip(basis) {
                            v += t[k][l] * b;
                            w += ti[k][l] * b;
                        }
                        cmat_re[k][l] = v;
                        cmat_im[k][l] = w;
                    }
                }
            } else if real_e.as_ref().is_some_and(|r| matches!(coil_kind(&r.coil), Some("foil winding"))) {
                cmat_re[0][0] = 0.0;
                cmat_im[0][0] = 0.0;
            }
            let bf_ip: [[f64; 2]; 3] = if impose_bf_current {
                std::array::from_fn(|l| [dot(&bf_cd[l].0, basis), dot(&bf_cd[l].1, basis)])
            } else {
                [[0.0; 2]; 3]
            };
            // JatIp, with the circuit term CC_J of a stranded coil of zero
            // conductivity.
            let mut jat = [[0.0f64; 3]; 2];
            for l in 0..3 {
                if real {
                    jat[0][l] = dot(&cmat_re[l], &ev[0]) + ccj[l] + bf_ip[l][0];
                } else {
                    jat[0][l] = dot(&cmat_re[l], &ev[0]) - dot(&cmat_im[l], &ev[1]) + bf_ip[l][0];
                    jat[1][l] = dot(&cmat_im[l], &ev[0]) + dot(&cmat_re[l], &ev[1]) + bf_ip[l][1];
                }
            }
            let joule_from_current = np == 0 && !bf_potential_on;
            // `HdotB` and `w_dens` (CalcFields.F90:1700-1714, 1757-1768,
            // 1800-1805): the H-B curve's integral, else 0.5 B.(Nu B); a
            // harmonic field's is twice the time average.
            let hb = |x: &[f64; 3]| {
                let mut t = 0.0;
                for k in 0..3 {
                    t += nub(x, k) * x[k];
                }
                t
            };
            let hdotb = if real { hb(&b[0]) } else { hb(&b[0]) + hb(&b[1]) };
            let w_dens = hb_w.unwrap_or(0.5 * hdotb);
            // Energy(1:3): 0.5 |eps| E.E, w_dens and HdotB - w_dens.
            {
                let pr_ip = dot(basis, &pr_nodes);
                // SUM(E**2), E(2,3) in column-major order.
                let mut e2 = 0.0;
                for c in 0..3 {
                    for el in &ev {
                        e2 += el[c] * el[c];
                    }
                }
                energy[0] += s * 0.5 * pr_ip.abs() * e2;
                energy[1] += s * w_dens;
                energy[2] += (hdotb - w_dens) * s;
            }
            let nf_ip = if nf.any() { nodal_force_ip(&b[..vdofs], &nu_t, hdotb - w_dens, &ip.db[..n]) } else { Vec::new() };
            for p in 0..eq_n {
                for q in 0..eq_n {
                    mass[q * eq_n + p] += s * basis[p] * basis[q];
                }
            }
            // MATMUL(C, E^T) summed against E^T.
            let quad = |c: &[[f64; 3]; 3], x: &[f64; 3], y: &[f64; 3]| {
                let mut tot = 0.0;
                for r in 0..3 {
                    let mut v = 0.0;
                    for l in 0..3 {
                        v += c[r][l] * x[l];
                    }
                    tot += v * y[r];
                }
                tot
            };
            for p in 0..eq_n {
                let mut k = 0;
                if mfd.any() {
                    for bl in &b[..vdofs] {
                        for c in 0..fdim {
                            force[k + c][p] += s * bl[c] * basis[p];
                        }
                        k += fdim;
                    }
                }
                if mfs.any() {
                    // MATMUL(REAL(Nu), B) - MATMUL(AIMAG(Nu), B_im) - REAL(MG_ip),
                    // and the imaginary part, less AIMAG(MG_ip).
                    let nmv = |re: bool, x: &[f64; 3], c: usize| {
                        let mut v = 0.0;
                        for (l, xl) in x[..fdim].iter().enumerate() {
                            v += if re { nu_t[c][l] } else { nu_im[c][l] } * xl;
                        }
                        v
                    };
                    // MG_ip = SUM(Magnetization(l, 1:n) * Basis(1:n)).
                    let mg: [[f64; 3]; 2] = match &magnetization {
                        Some(m) => std::array::from_fn(|c| std::array::from_fn(|l| dot(&m[c][l], basis))),
                        None => [[0.0; 3]; 2],
                    };
                    for c in 0..fdim {
                        let h = if real {
                            nmv(true, &b[0], c) - mg[0][c]
                        } else {
                            nmv(true, &b[0], c) - nmv(false, &b[1], c) - mg[0][c]
                        };
                        force[k + c][p] += s * h * basis[p];
                    }
                    k += fdim;
                    if !real {
                        for c in 0..fdim {
                            let h = nmv(false, &b[0], c) + nmv(true, &b[1], c) - mg[1][c];
                            force[k + c][p] += s * h * basis[p];
                        }
                        k += fdim;
                    }
                }
                if vp.any() {
                    for vl in &vp_ip[..vdofs] {
                        for c in 0..3 {
                            force[k + c][p] += s * vl[c] * basis[p];
                        }
                        k += 3;
                    }
                }
                if ef.any() {
                    for el in &ev[..vdofs] {
                        for c in 0..3 {
                            force[k + c][p] += s * el[c] * basis[p];
                        }
                        k += 3;
                    }
                }
                if cd.any() {
                    for jl in &jat[..vdofs] {
                        for l in 0..3 {
                            force[k + l][p] += s * jl[l] * basis[p];
                        }
                        k += 3;
                    }
                }
                if mperm.any() {
                    // s*1_dp/Nu(1,1)/mu0*Basis(p) with the complex Nu
                    // (CalcFields.F90:2004-2014); the harmonic one takes
                    // REAL and AIMAG of 1_dp/Nu(1,1)/mu0.
                    use elmer_itermethods::IterScalar;
                    let nu11 = num_complex::Complex64::new(nu_t[0][0], nu_im[0][0]);
                    if real {
                        let x = num_complex::Complex64::new(s, 0.0).fortran_div(nu11);
                        let x = num_complex::Complex64::new(x.re / MU0_CALCFIELDS, x.im / MU0_CALCFIELDS);
                        force[k][p] += x.re * basis[p];
                        k += 1;
                    } else {
                        let x = num_complex::Complex64::new(1.0, 0.0).fortran_div(nu11);
                        let x = num_complex::Complex64::new(x.re / MU0_CALCFIELDS, x.im / MU0_CALCFIELDS);
                        force[k][p] += s * x.re * basis[p];
                        force[k + 1][p] += s * x.im * basis[p];
                        k += 2;
                    }
                }
                let coeff = if real && joule_from_current && cd.any() {
                    // J.J / sigma.
                    let mut c = 0.0;
                    for l in 0..3 {
                        if cmat_re[l][l] > f64::EPSILON {
                            c += jat[0][l] * jat[0][l] / cmat_re[l][l] * basis[p] * s;
                        }
                    }
                    c
                } else if real {
                    quad(&cmat_re, &ev[0], &ev[0]) * basis[p] * s
                } else {
                    harm_power
                        * (quad(&cmat_re, &ev[0], &ev[0]) * basis[p] * s - quad(&cmat_im, &ev[1], &ev[0]) * basis[p] * s
                            + quad(&cmat_im, &ev[0], &ev[1]) * basis[p] * s
                            + quad(&cmat_re, &ev[1], &ev[1]) * basis[p] * s)
                };
                power += coeff;
                if loss_estimation {
                    // BodyLoss(3, BodyId).
                    body_loss[bp.as_ref().map_or(0, |b| b.body_id)] += coeff;
                }
                if jh.any() {
                    force[k][p] += coeff;
                    k += 1;
                }
                if nf.any() {
                    // A harmonic field's load is halved (CalcFields.F90:2174).
                    let w = if real { s } else { 0.5 * s };
                    for c in 0..fdim {
                        force[k + c][p] += w * nf_ip[p][c];
                    }
                    k += fdim;
                }
                debug_assert!(k <= ncol);
                // The flux linkage of the element's component
                // (CalcFields.F90:2180-2220).
                if flux_linkage {
                    if let Some(cid) = bp.as_ref().and_then(|b| b.body.integer("component")) {
                        let fl = &mut comp_flux[cid as usize];
                        let im = num_complex::Complex64::new(0.0, 1.0);
                        let curdens: [num_complex::Complex64; 3] = std::array::from_fn(|l| jat[0][l] + im * jat[1][l]);
                        if real {
                            let mut sum = num_complex::Complex64::new(0.0, 0.0);
                            for l in 0..3 {
                                sum += curdens[l] * vp_ip[0][l];
                            }
                            fl[0] += (s * basis[p] * sum).re;
                        } else {
                            let mut sum = num_complex::Complex64::new(0.0, 0.0);
                            for l in 0..3 {
                                let vecpot = vp_ip[0][l] + im * vp_ip[1][l];
                                sum += vecpot * curdens[l].conj();
                            }
                            let fluxlink = s * basis[p] * sum;
                            fl[0] += fluxlink.re;
                            fl[1] += fluxlink.im;
                        }
                    }
                }
            }
        }

        if nodal_fields {
            let mut stiff = vec![0.0; eq_n * eq_n];
            for p in 0..eq_n {
                for q in 0..eq_n {
                    stiff[p * eq_n + q] = mass[q * eq_n + p];
                }
            }
            let ls = LocalSystem { n: eq_n, stiff, mass: None, damp: None, force: force[0].clone() };
            ctx.default_update(&ls, e)?;
            ctx.element_slots(e, &mut slots);
            for (c, f) in force.iter().enumerate().take(ncol) {
                for (p, &r) in slots.iter().enumerate().take(eq_n) {
                    if r != NO_DOF {
                        gforce[c][r as usize] += f[p];
                    }
                }
            }
        }

        if elemental_fields {
            let mut pivot = vec![0usize; eq_n];
            if !lu_decomp(&mut mass, eq_n, &mut pivot) {
                return Err(SolverError::fatal(CALLER, "LU-decomposition fails"));
            }
            let dg = ctx.sim.ensure_dg_indexes(ctx.mesh).index[e.0 as usize].clone();
            let mut dofs = 0;
            for f in &fields {
                let Some(v) = f.elem else { continue };
                let var = ctx.sim.vars.by_id_mut(v);
                let perm = var.perm.clone().expect("a DG field has a permutation");
                let ind: Vec<u32> = dg.iter().map(|&d| if d == NO_DOF { NO_DOF } else { perm[d as usize] }).collect();
                if ind.contains(&NO_DOF) {
                    continue;
                }
                for i in 0..f.m {
                    let mut x = force[dofs].clone();
                    dofs += 1;
                    // `LocalCopy(EL_NF, ...)`: a nodal quantity, not solved.
                    if !std::ptr::eq(*f, &nf) {
                        lu_solve(eq_n, &mass, &mut x, &pivot);
                    }
                    for (a, &r) in ind.iter().enumerate() {
                        var.values[var.dofs * r as usize + i] = x[a];
                    }
                    var.values_changed = true;
                }
            }
        }
    }
    // What a `Reluctivity Function` wrote into variables at the solution's
    // own `B` (CalcFields.F90:1718), after Newton's perturbed calls.
    ctx.apply_assignments()?;
    let surf_power = if vdofs == 2 && ctx.sim.model.boundary_conditions.iter().any(|b| b.get("layer electric conductivity").is_some()) {
        // FORCE(:,jh_k): the Joule heating column after the fields before it.
        let mut jh_col = 0;
        for f in [&mfd, &mfs, &vp, &ef, &cd, &mperm] {
            if f.any() {
                jh_col += f.m;
            }
        }
        let jh_load = if nodal_fields && jh.any() { gforce.get_mut(jh_col) } else { None };
        if dim == 3 {
            let last = Stale { wbase: &last_wbase, element: elems.last().copied() };
            Some(layer_surface_3d(ctx, pvar, omega, harm_power, lagrange.as_deref(), last, jh.nodal.is_some(), jh_load)?)
        } else {
            // `FORCE` is only filled for the nodal `Joule Heating`.
            let jh_load = jh_load.filter(|_| jh.nodal.is_some());
            Some(layer_surface_power(ctx, pvar, &psp, omega, harm_power, axi, jh_load)?)
        }
    } else {
        None
    };
    // CalcFields.F90:2699-2729: `ParallelReduction(x) / NoSlices`.
    if parallel {
        let slices = ctx.simulation_params().integer("number of slices").unwrap_or(1).max(1) as f64;
        let reduce = |v: f64| {
            let mut x = [v];
            ctx.comm.sum_f64(&mut x);
            x[0] / slices
        };
        power = reduce(power);
        energy[0] = reduce(energy[0]);
        energy[1] = reduce(energy[1]);
        energy[2] = reduce(energy[2]);
        // The same report on every rank.
        energy_known = reduce(if energy_known { 0.0 } else { 1.0 }) == 0.0;
        if loss_estimation {
            for l in &mut body_loss[1..] {
                *l = reduce(*l);
            }
        }
        if flux_linkage {
            for fl in &mut comp_flux[1..] {
                *fl = fl.map(&reduce);
            }
        }
    }
    if hb_integ_problem {
        ctx.warn(CALLER, "Could not integrate over H-B curve for magnetic energy!");
    }
    ctx.info(CALLER, &format!("Eddy current power: {}", elmer_solver::fortran_fmt::es(power, 15, 6)), 4);
    elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Eddy current power", power);
    if let Some(sp) = surf_power {
        // WRITE(Message,*): list-directed.
        let msg = format!(" Surface current power (the Joule effect): {}", elmer_sparse::save::list_f64(sp));
        ctx.info(CALLER, msg.trim_end(), 4);
        elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Surface current power", sp);
    }
    let em_energy = energy[0] + energy[1];
    if energy_known && logical(&sp, "separate magnetic energy") == Some(true) {
        let es = |x: f64| elmer_solver::fortran_fmt::es(x, 15, 6);
        ctx.info(CALLER, &format!("Electric Field Energy: {}", es(energy[0])), 4);
        ctx.info(CALLER, &format!("Magnetic Field Energy: {}", es(energy[1])), 4);
        ctx.info(CALLER, &format!("Magnetic Coenergy: {}", es(energy[2])), 4);
        let sim = &mut ctx.sim.model.simulation;
        elmer_solver::results::add_result(sim, "res: Electric Field Energy", energy[0]);
        elmer_solver::results::add_result(sim, "res: Magnetic Field Energy", energy[1]);
        elmer_solver::results::add_result(sim, "res: Magnetic Coenergy", energy[2]);
    } else if energy_known {
        ctx.info(
            CALLER,
            &format!("ElectroMagnetic Field Energy: {}", elmer_solver::fortran_fmt::es(em_energy, 15, 6)),
            4,
        );
        elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: ElectroMagnetic Field Energy", em_energy);
    } else {
        // A SaveScalars without `Variable 1` saves the `res:` values.
        let saves = ctx.sim.model.solvers.iter().any(|p| {
            elmer_solver::solver::procedure_of(p).is_some_and(|(_, e)| e.eq_ignore_ascii_case("savescalars"))
                && p.get("variable 1").is_none()
        });
        if saves {
            return Err(unsupported("the field energy for SaveScalars without a constant scalar reluctivity"));
        }
    }
    if loss_estimation {
        loss_output(ctx, &body_loss)?;
    }
    if flux_linkage {
        for (j, fl) in comp_flux.iter().enumerate().skip(1) {
            let cp = &mut ctx.sim.model.components[j - 1];
            if real {
                elmer_solver::results::add_result(cp, "res: Flux Linkage", fl[0]);
            } else {
                elmer_solver::results::add_result(cp, "res: Flux Linkage Re", fl[0]);
                elmer_solver::results::add_result(cp, "res: Flux Linkage Im", fl[1]);
            }
        }
    }

    // GlobalSol, field by field.
    let mut save_norm = 0.0;
    if nodal_fields {
        // `_Init` sets `Linear System Refactorize = False` (CalcFields.F90:
        // 208): the first solve's ILU is kept for the other components
        // (IterSolve.F90:1108-1118), whose matrix has been through the
        // scaling round trip and would give another one in the last bits.
        // Where the preconditioner is no ILU or the solve not iterative
        // there is nothing to keep, and the keyword is taken out.
        let key = elmer_core::normalize_key("linear system refactorize");
        let refactorize = if elmer_solver::linsys::keeps_ilu(ctx.params()) { None } else { ctx.params_mut().0.remove(&key) };
        let save_rhs = ctx.system().map(|s| s.rhs.clone());
        let mut dofs = 0;
        for f in &fields {
            let Some(v) = f.nodal else {
                if f.elem.is_some() {
                    dofs += f.m;
                }
                continue;
            };
            if std::ptr::eq(*f, &nf) {
                // `NF % Values(i::fdim) = Gforce(:,dofs)`.
                let var = ctx.sim.vars.by_id_mut(v);
                for i in 0..f.m {
                    for (r, g) in gforce[dofs].iter().enumerate() {
                        var.values[f.m * r + i] = *g;
                    }
                    dofs += 1;
                }
                var.values_changed = true;
                continue;
            }
            let name = ctx.sim.vars.by_id(v).name.clone();
            ctx.info(CALLER, &format!("Solving for field: {name}"), 6);
            for i in 0..f.m {
                let rhs = std::mem::take(&mut gforce[dofs]);
                dofs += 1;
                if let Some(s) = ctx.system_mut() {
                    s.rhs = rhs;
                }
                ctx.sim.vars.by_id_mut(hr).values.iter_mut().for_each(|x| *x = 0.0);
                let norm = ctx.default_solve()?;
                let x = ctx.sim.vars.by_id(hr).values.clone();
                let var = ctx.sim.vars.by_id_mut(v);
                for (r, xr) in x.iter().enumerate() {
                    var.values[f.m * r + i] = *xr;
                }
                var.values_changed = true;
                if norm_index == dofs {
                    save_norm = norm;
                }
            }
        }
        if let (Some(s), Some(r)) = (ctx.system_mut(), save_rhs) {
            s.rhs = r;
        }
        if let Some(v) = refactorize {
            ctx.params_mut().0.insert(key, v);
        }
    }
    if let Some(v) = nf.nodal {
        component_nodal_forces(ctx, v)?;
    } else if nf.elem.is_some() {
        let calc = ctx.sim.model.components.iter().any(|c| {
            logical(c, "calculate magnetic force") == Some(true) || logical(c, "calculate magnetic torque") == Some(true)
        });
        if calc {
            return Err(unsupported("component forces from the elemental 'Nodal Force E' (ReduceElementalVar)"));
        }
    }
    // CalcFields.F90:2848-2852: the `Omega` of the last element.
    if logical(&sp, "show angular frequency") == Some(true) {
        let msg = format!(" Angular Frequency: {}", elmer_sparse::save::list_f64(omega));
        ctx.info(CALLER, msg.trim_end(), 4);
        elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Angular Frequency", omega);
    }
    // CalcFields.F90:2879-2956; `Area < EPSILON(Area)` returns from
    // CalcFields.
    if ctx.sim.model.boundary_conditions.iter().any(|b| logical(b, "magnetic flux average") == Some(true))
        && !flux_average(ctx, pvar, vdofs, &edge)?
    {
        return Ok(());
    }
    if ctx.sim.model.boundary_conditions.iter().any(|b| b.get("thin line crossection area").is_some()) {
        thin_line_power(ctx, pvar, &edge, vdofs)?;
    }
    if ctx.sim.model.boundary_conditions.iter().any(|b| b.get("thin sheet thickness").is_some()) {
        thin_sheet_power(ctx, pvar, &edge, vdofs, harm_power)?;
    }
    if norm_index > 0 {
        ctx.info(CALLER, &format!("Reverting norm to: {save_norm}"), 4);
        ctx.sim.vars.by_id_mut(hr).conv.norm = save_norm;
    }
    Ok(())
}

/// `NF_ip` (CalcFields.F90:1807-1826): the virtual work of the field,
/// `-(Nu B)_l (grad N_k . B) + (HdotB - w_dens) dN_k/dx_l`; a harmonic
/// field (two `B`) subtracts its imaginary part's first term as well.
/// `coenergy` is `HdotB - w_dens`, `db` the nodal `dBasisdx`.
fn nodal_force_ip(b: &[[f64; 3]], nu: &[[f64; 3]; 3], coenergy: f64, db: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let mut out = vec![[0.0f64; 3]; db.len()];
    for (m, bm) in b.iter().enumerate() {
        let h: [f64; 3] = std::array::from_fn(|l| {
            let mut v = 0.0;
            for (c, bc) in bm.iter().enumerate() {
                v += nu[l][c] * bc;
            }
            v
        });
        for (f, d) in out.iter_mut().zip(db) {
            let val = d[0] * bm[0] + d[1] * bm[1] + d[2] * bm[2];
            for l in 0..3 {
                f[l] -= h[l] * val;
                if m == 0 {
                    f[l] += coenergy * d[l];
                }
            }
        }
    }
    out
}

/// CalcFields.F90:2657-2690 (no air gap, a nodal `Nodal Force`): the
/// components' `Calculate Magnetic Force` and `Calculate Magnetic Torque`
/// through `ComponentNodalForceReduction` (LumpingUtils.F90), stored as the
/// component's `res: magnetic force i` and `res: magnetic torque`.
fn component_nodal_forces(ctx: &mut SolverCtx<'_>, nfv: elmer_solver::VarId) -> Result<(), SolverError> {
    let (perm, dofs, values) = {
        let v = ctx.sim.vars.by_id(nfv);
        (v.perm.clone().ok_or_else(|| SolverError::fatal(CALLER, "Nodal Force has no permutation"))?, v.dofs, v.values.clone())
    };
    let ncomp = ctx.sim.model.components.len();
    for j in 0..ncomp {
        let cp = ctx.sim.model.components[j].clone();
        let want_force = logical(&cp, "calculate magnetic force") == Some(true);
        let want_torque = logical(&cp, "calculate magnetic torque") == Some(true);
        if !(want_force || want_torque) {
            continue;
        }
        let name = cp.string("name").unwrap_or("").to_string();
        let red = reduce_component(ctx, &cp, &perm, dofs, &values)?;
        let Some((force, torque)) = red else { continue };
        if want_force {
            ctx.info(
                CALLER,
                &format!(
                    "Magnetic force reduced: > {name} < :{}{}{}",
                    elmer_solver::fortran_fmt::es(force[0], 15, 6),
                    elmer_solver::fortran_fmt::es(force[1], 15, 6),
                    elmer_solver::fortran_fmt::es(force[2], 15, 6)
                ),
                6,
            );
            let fdim = dofs;
            for (i, f) in force.iter().enumerate().take(fdim) {
                ctx.sim.model.components[j].insert(&format!("res: magnetic force {}", i + 1), Value::real(*f));
            }
        }
        if want_torque {
            ctx.info(CALLER, &format!("Magnetic torque reduced: > {name} < :{}", elmer_solver::fortran_fmt::es(torque, 15, 6)), 6);
            ctx.sim.model.components[j].insert("res: magnetic torque", Value::real(torque));
        }
    }
    Ok(())
}

/// `ComponentNodalForceReduction(..., NF, Force, Torque)` over the
/// component's `Master Bodies` (or `Master Boundaries`), each node once.
/// `None` when neither is given (Elmer warns and returns).
fn reduce_component(
    ctx: &SolverCtx<'_>,
    cp: &ParamMap,
    perm: &[u32],
    dofs: usize,
    values: &[f64],
) -> Result<Option<([f64; 3], f64)>, SolverError> {
    let ints = |k: &str| match cp.get(k) {
        Some(Value::Integer(v)) => Some(v.clone()),
        _ => None,
    };
    let (masters, bc_mode) = match (ints("master bodies"), ints("master boundaries")) {
        (Some(b), _) => (b, false),
        (None, Some(b)) => (b, true),
        (None, None) => {
            ctx.warn("ComponentNodalForceReduction", "> Master Bodies < or > Master Boundaries < not given");
            return Ok(None);
        }
    };
    let vec3 = |k: &str| -> Result<Option<[f64; 3]>, SolverError> {
        match cp.get(k) {
            None => Ok(None),
            Some(Value::Real { data, .. }) if data.len() == 3 => Ok(Some([data[0], data[1], data[2]])),
            Some(_) => Err(SolverError::fatal("ComponentNodalForceReduction", format!("Size of > {k} < should be 3!"))),
        }
    };
    let origin = vec3("torque origin")?.unwrap_or([0.0; 3]);
    let axis = match vec3("torque axis")? {
        Some(a) => {
            let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            [a[0] / l, a[1] / l, a[2] / l]
        }
        None => [0.0, 0.0, 1.0],
    };
    let nb = ctx.mesh.n_bulk();
    let range = if bc_mode { nb..nb + ctx.mesh.n_boundary() } else { 0..nb };
    let mut visited = vec![false; ctx.mesh.n_nodes()];
    let (mut force, mut torque) = ([0.0f64; 3], 0.0f64);
    for t in range {
        let e = ElemId(t as u32);
        // Element % BoundaryInfo % Constraint, or Element % BodyId.
        let id = if bc_mode { ctx.bc_id(e) } else { ctx.sim.model.body_of_tag(ctx.mesh.element(e).tag) };
        let Some(id) = id else { continue };
        if !masters.contains(&(id as i32)) {
            continue;
        }
        for &node in ctx.mesh.element(e).nodes {
            let k = perm.get(node as usize).copied().unwrap_or(NO_DOF);
            if k == NO_DOF || visited[node as usize] {
                continue;
            }
            visited[node as usize] = true;
            let k = k as usize;
            let f = [values[dofs * k], values[dofs * k + 1], if dofs == 3 { values[dofs * k + 2] } else { 0.0 }];
            for c in 0..3 {
                force[c] += f[c];
            }
            let p = ctx.mesh.coord(node);
            let mut v1 = [p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]];
            let ax = axis[0] * v1[0] + axis[1] * v1[1] + axis[2] * v1[2];
            for c in 0..3 {
                v1[c] -= ax * axis[c];
            }
            // CrossProduct (ElementBasis.F90:2869).
            let v2 = [v1[1] * f[2] - v1[2] * f[1], -v1[0] * f[2] + v1[2] * f[0], v1[0] * f[1] - v1[1] * f[0]];
            torque += axis[0] * v2[0] + axis[1] * v2[1] + axis[2] * v2[2];
        }
    }
    Ok(Some((force, torque)))
}

/// One integration point of the element loop: `s = IP % s * detJ` (times
/// `x` in axial symmetry), the nodal basis, and `B`, `E` and the vector
/// potential, real and imaginary parts.
/// The potential of an edge-element target: the lowest-order Whitney
/// basis (with its own edge numbering) or the Piola basis of degree 1 or 2
/// on the framework layout.
enum EdgeTarget {
    Whitney(Box<crate::Case>, crate::layout::AvLayout),
    Piola(u8),
}

struct Ip {
    s: f64,
    basis: Vec<f64>,
    /// `dBasisdx(1:n, :)` of the nodal basis (the p-reference element's of
    /// a Piola target).
    db: Vec<[f64; 3]>,
    b: [[f64; 3]; 2],
    e: [[f64; 3]; 2],
    vp: [[f64; 3]; 2],
    /// `CC_J(1,:) = ItoJCoeff * wvec * CircuitCurrent`: the circuit current
    /// density of a stranded coil of zero conductivity (zero elsewhere).
    ccj: [f64; 3],
}

/// The `LossEstimation` results (CalcFields.F90:2763-2830) without loss
/// coefficients: the harmonic losses zero, the Joule loss `body_loss`
/// (indexed by body id) by bodies, and by components with `Calculate
/// Magnetic Losses`.
fn loss_output(ctx: &mut SolverCtx<'_>, body_loss: &[f64]) -> Result<(), SolverError> {
    let es = |x: f64| elmer_solver::fortran_fmt::es(x, 15, 6);
    let joule: f64 = body_loss[1..].iter().sum();
    let total = [0.0, 0.0, joule];
    let sim = &mut ctx.sim.model.simulation;
    elmer_solver::results::add_result(sim, "res: harmonic loss linear", total[0]);
    elmer_solver::results::add_result(sim, "res: harmonic loss quadratic", total[1]);
    elmer_solver::results::add_result(sim, "res: joule loss", total[2]);
    for (k, what) in ["Harmonic Loss Linear", "Harmonic Loss Quadratic"].iter().enumerate() {
        ctx.info(CALLER, &format!("{what} by components"), 6);
        ctx.info(CALLER, &format!("Loss for cos mode: {}", es(0.0)), 6);
        ctx.info(CALLER, &format!("Loss for sin mode: {}", es(0.0)), 6);
        ctx.info(CALLER, &format!("Total loss: {}", es(total[k])), 5);
    }
    // k = 3, the only one that can be nonzero.
    if total[2] < f64::MIN_POSITIVE {
        return Ok(());
    }
    ctx.info(CALLER, "Joule Loss by bodies", 6);
    for (j, &l) in body_loss.iter().enumerate().skip(1) {
        if l < f64::MIN_POSITIVE {
            continue;
        }
        ctx.info(CALLER, &format!("Body {j} : {}", es(l)), 6);
    }
    for j in 0..ctx.sim.model.components.len() {
        let cp = &ctx.sim.model.components[j];
        if logical(cp, "calculate magnetic losses") != Some(true) {
            continue;
        }
        let Some(Value::Integer(mb)) = cp.get("master bodies") else { continue };
        let val: f64 = mb.iter().map(|&b| body_loss.get(b as usize).copied().unwrap_or(0.0)).sum();
        elmer_solver::results::add_result(&mut ctx.sim.model.components[j], "res: joule loss", val);
    }
    Ok(())
}

/// A massive coil element of a harmonic edge-element target
/// (CalcFields.F90:1200-1230, 1512-1520): `localV` (the circuit voltage
/// times `Circuit Equation Voltage Factor`, real and imaginary) and
/// `GetWPotential(Wbase)`.
struct EdgeCoil {
    v: [f64; 2],
    wbase: Vec<f64>,
    /// A stranded coil of a transient target.
    stranded: Option<StrandedE>,
    /// A foil winding of a transient target.
    foil: Option<FoilE>,
}

/// A foil winding of a transient edge-element target (CalcFields.F90:
/// 1290-1325, 1637-1646): the voltage dofs (value, voltage factor), `Coil
/// Thickness`, `Alpha` and the nodal conductivity turned by `RotM`.
struct FoilE {
    v: Vec<([f64; 2], f64)>,
    thickness: f64,
    alpha: Vec<f64>,
    tensor: Vec<[[f64; 3]; 3]>,
    tensor_im: Vec<[[f64; 3]; 3]>,
    /// The W vector at the nodes with `Coil Use W Vector` (harmonic only).
    wvec: Option<Option<Vec<[f64; 3]>>>,
}

/// A foil winding's `localV` (CalcFields.F90:1527-1535, 1637-1640) at the
/// point of `basis`.
fn foil_local_v(f: &FoilE, basis: &[f64]) -> [f64; 2] {
    let mut a = 0.0;
    for (x, b) in f.alpha.iter().zip(basis) {
        a += x * b;
    }
    let la = f.thickness * a;
    let mut lv = [0.0; 2];
    for (k, (x, vf)) in f.v.iter().enumerate() {
        lv[0] += x[0] * la.powi(k as i32) * vf;
        lv[1] += x[1] * la.powi(k as i32) * vf;
    }
    lv
}

/// A stranded coil of a transient edge-element target (CalcFields.F90:
/// 1606-1625): the circuit current, `N_j`, the W vector at the nodes with
/// `Coil Use W Vector` (`None` inside: the element has no value) and the
/// nodal `Tcoef(3,3)`.
struct StrandedE {
    current: f64,
    n_j: f64,
    wvec: Option<Option<Vec<[f64; 3]>>>,
    c33: Vec<f64>,
}

/// `Coil Use W Vector` of the element's component: the nodal values of its
/// `W Vector Variable Name` (`W Vector E`), as `ListGetElementVectorSolution`
/// reads them.
fn stranded_wvec(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<Option<Vec<[f64; 3]>>>, SolverError> {
    let Some(cp) = crate::circuits::component_params(ctx, e)? else { return Ok(None) };
    if logical(cp, "coil use w vector") != Some(true) {
        return Ok(None);
    }
    Ok(Some(coil_wvec(ctx, cp, e)?))
}

/// The component's element of `e`.
fn cp_of<'a>(ctx: &'a SolverCtx<'_>, e: ElemId) -> Result<&'a ParamMap, SolverError> {
    crate::circuits::component_params(ctx, e)?.ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found"))
}

/// `ListGetElementVectorSolution(Wvec_h, ...)` at the nodes of `e`, the
/// handle on the `W Vector Variable Name` (`W Vector E`) of `cp`.
fn coil_wvec(ctx: &SolverCtx<'_>, cp: &ParamMap, e: ElemId) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    // `CoilWVecVarname` is set once, from the first coil element's
    // component (`WvecInitHandle`).
    let names: Vec<&str> = ctx
        .sim
        .model
        .components
        .iter()
        .filter(|c| logical(c, "coil use w vector") == Some(true))
        .map(|c| c.string("w vector variable name").unwrap_or("W Vector E"))
        .collect();
    if names.iter().any(|n| !n.eq_ignore_ascii_case(names[0])) {
        return Err(unsupported("components with different 'W Vector Variable Name's"));
    }
    let name = cp.string("w vector variable name").unwrap_or("W Vector E");
    let id = ctx.sim.vars.id(name).ok_or_else(|| unsupported(format!("the W vector field '{name}' that does not exist")))?;
    crate::wsolve::local_vector_of(ctx, id, e)
}

/// `GetWPotential(Wbase)` (CalcFields.F90:1234): `W Potential`, else (all
/// zero) `W`, at the element's nodes.
fn w_potential_base(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Vec<f64>, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    let field = |name: &str| -> Result<Vec<f64>, SolverError> {
        match ctx.sim.vars.id(name) {
            Some(id) => crate::wsolve::local_field_of(ctx, id, e),
            None => Ok(vec![0.0; n]),
        }
    };
    let wbase = field("w potential")?;
    if wbase.iter().all(|&w| w == 0.0) {
        return field("w");
    }
    Ok(wbase)
}

/// The voltage of a massive coil (`LagrangeVar % Values(VvarId)` and
/// `(VvarId+1)` times `Circuit Equation Voltage Factor`) for a bulk element
/// of a harmonic nodal 2D target; stranded coils and foil windings are
/// refused there.
fn harmonic_nodal_coil(ctx: &SolverCtx<'_>, e: ElemId, lagrange: Option<&[f64]>) -> Result<Option<[f64; 2]>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let Some(coil) = cp.string("coil type").map(elmer_core::normalize_key) else { return Ok(None) };
    if logical(cp, "coil use w vector") == Some(true) {
        return Err(unsupported("'Coil Use W Vector'"));
    }
    if coil != "massive" {
        return Err(unsupported(format!("a {coil} coil of a harmonic nodal 2D target")));
    }
    let vf = ctx.creal(cp, "circuit equation voltage factor")?.unwrap_or(1.0);
    let vvar = cp
        .integer("circuit voltage variable id")
        .map(|i| i as usize)
        .ok_or_else(|| SolverError::fatal(CALLER, "Circuit Voltage Variable Id not found!"))?;
    let l = lagrange.ok_or_else(|| SolverError::fatal(CALLER, "the Lagrange multiplier of the circuits not found"))?;
    let lv = |id: usize| -> Result<f64, SolverError> {
        l.get(id.wrapping_sub(1))
            .copied()
            .ok_or_else(|| SolverError::fatal(CALLER, format!("circuit variable {id} outside the Lagrange multiplier")))
    };
    Ok(Some([0.0 + lv(vvar)? * vf, 0.0 + lv(vvar + 1)? * vf]))
}

/// The coil of a bulk element of a harmonic edge-element target; stranded
/// coils, foil windings and `Coil Use W Vector` are refused.
fn harmonic_coil(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    lagrange: Option<&[f64]>,
    c_re: &[f64],
    c_im: &[f64],
) -> Result<Option<EdgeCoil>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let Some(coil) = cp.string("coil type").map(elmer_core::normalize_key) else { return Ok(None) };
    let use_wvec = logical(cp, "coil use w vector") == Some(true);
    // A massive coil's E reads `Wbase`, which `Coil Use W Vector` leaves
    // unread.
    if use_wvec && coil == "massive" {
        return Err(unsupported("'Coil Use W Vector' in a massive coil"));
    }
    if coil != "massive" && coil != "foil winding" {
        return Err(unsupported(format!("a {coil} coil of a harmonic edge-element target")));
    }
    let vf = ctx.creal(cp, "circuit equation voltage factor")?.unwrap_or(1.0);
    let vvar = cp
        .integer("circuit voltage variable id")
        .map(|i| i as usize)
        .ok_or_else(|| SolverError::fatal(CALLER, "Circuit Voltage Variable Id not found!"))?;
    let l = lagrange.ok_or_else(|| SolverError::fatal(CALLER, "the Lagrange multiplier of the circuits not found"))?;
    let lv = |id: usize| -> Result<f64, SolverError> {
        l.get(id.wrapping_sub(1))
            .copied()
            .ok_or_else(|| SolverError::fatal(CALLER, format!("circuit variable {id} outside the Lagrange multiplier")))
    };
    if coil == "foil winding" {
        let thickness = ctx
            .creal(cp, "coil thickness")?
            .ok_or_else(|| SolverError::fatal(CALLER, "Foil Winding: Coil Thickness not found!"))?;
        let dofs = cp
            .integer("circuit voltage variable dofs")
            .map(|i| i as usize)
            .ok_or_else(|| SolverError::fatal(CALLER, "Circuit Voltage Variable dofs not found!"))?;
        // Reindex = 2k, Imindex = 2k+1.
        let v = (1..dofs).map(|k| Ok(([lv(vvar + 2 * k)?, lv(vvar + 2 * k + 1)?], vf))).collect::<Result<Vec<_>, SolverError>>()?;
        let foil = foil_edge(ctx, e, cp, v, thickness, c_re, c_im, use_wvec)?;
        let wbase = if use_wvec { Vec::new() } else { w_potential_base(ctx, e)? };
        return Ok(Some(EdgeCoil { v: [0.0; 2], wbase, stranded: None, foil: Some(foil) }));
    }
    let v = [0.0 + lv(vvar)? * vf, 0.0 + lv(vvar + 1)? * vf];
    Ok(Some(EdgeCoil { v, wbase: w_potential_base(ctx, e)?, stranded: None, foil: None }))
}

/// A foil winding's [`FoilE`]: `Alpha` at the nodes, the conductivity with
/// `Tcoef(1,1) = 0` turned by the element's `RotM` node by node
/// (CalcFields.F90:1290-1318), and the W vector with `Coil Use W Vector`.
#[allow(clippy::too_many_arguments)]
fn foil_edge(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    cp: &ParamMap,
    v: Vec<([f64; 2], f64)>,
    thickness: f64,
    c_re: &[f64],
    c_im: &[f64],
    use_wvec: bool,
) -> Result<FoilE, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    // GetLocalSolution(alpha, 'Alpha'): zero without the variable.
    let alpha = match ctx.sim.vars.id("alpha") {
        Some(a) => {
            let av = ctx.sim.vars.by_id(a);
            ctx.mesh.element(e).nodes.iter().map(|&nd| av.slot(nd).map_or(0.0, |s| av.values[s])).collect()
        }
        None => vec![0.0; n],
    };
    let rotm = crate::wsolve::element_rotm(ctx, e, cp)?;
    let turn = |c: &[f64]| -> Vec<[[f64; 3]; 3]> {
        rotm.iter()
            .zip(c)
            .map(|(r, &c)| {
                let mut t = [[0.0; 3]; 3];
                t[1][1] = c;
                t[2][2] = c;
                crate::local::rotate_tensor(&t, std::slice::from_ref(r), &[1.0])
            })
            .collect()
    };
    let wvec = if use_wvec { Some(coil_wvec(ctx, cp, e)?) } else { None };
    Ok(FoilE { v, thickness, alpha, tensor: turn(c_re), tensor_im: turn(c_im), wvec })
}

/// The coil of a bulk element in a transient real target with the circuit
/// unknowns it needs (CalcFields.F90:1200-1325): a stranded coil's current
/// and `N_j`, a massive coil's voltage times `Circuit Equation Voltage
/// Factor`, a foil winding's voltage dofs (value, factor), `Coil Thickness`
/// and `Alpha`.
enum CoilE {
    Stranded { current: f64, n_j: f64 },
    Massive { v: f64 },
    Foil { v: Vec<(f64, f64)>, thickness: f64, alpha: Vec<f64> },
}

fn coil_kind(c: &Option<CoilE>) -> Option<&'static str> {
    match c {
        Some(CoilE::Stranded { .. }) => Some("stranded"),
        Some(CoilE::Massive { .. }) => Some("massive"),
        Some(CoilE::Foil { .. }) => Some("foil winding"),
        None => None,
    }
}

/// What the transient real `E` of an element needs.
struct RealE {
    /// `(SOL - SOL(tstep=-1)) / dt` at the nodes.
    psol: Vec<f64>,
    coil: Option<CoilE>,
    /// The nodal `Tcoef(1,1)`.
    c11: Vec<f64>,
    /// `GetCircuitModelDepth()`.
    depth: f64,
}

/// `GetComponentParams(Element)` and its coil (CalcFields.F90:1200-1325).
/// Refused: `Coil Use W Vector` and the stranded homogenization model.
fn element_coil(ctx: &SolverCtx<'_>, e: ElemId, lagrange: Option<&[f64]>, n: usize) -> Result<Option<CoilE>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let Some(coil) = cp.string("coil type").map(elmer_core::normalize_key) else { return Ok(None) };
    // The 3D edge-element target reads the W vector itself.
    if logical(cp, "coil use w vector") == Some(true) && ctx.mesh.dim() != 3 {
        return Err(unsupported("'Coil Use W Vector'"));
    }
    let vf = ctx.creal(cp, "circuit equation voltage factor")?.unwrap_or(1.0);
    let int = |key: &str, what: &str| -> Result<usize, SolverError> {
        cp.integer(key)
            .map(|i| i as usize)
            .ok_or_else(|| SolverError::fatal(CALLER, format!("{what} not found!")))
    };
    // LagrangeVar % Values(Id), 1-based.
    let lv = |id: usize| -> Result<f64, SolverError> {
        let l = lagrange.ok_or_else(|| SolverError::fatal(CALLER, "the Lagrange multiplier of the circuits not found"))?;
        l.get(id.wrapping_sub(1))
            .copied()
            .ok_or_else(|| SolverError::fatal(CALLER, format!("circuit variable {id} outside the Lagrange multiplier")))
    };
    match coil.as_str() {
        "stranded" => {
            let ivar = int("circuit current variable id", "Circuit Current Variable Id")?;
            let n_j = ctx
                .creal(cp, "stranded coil n_j")?
                .ok_or_else(|| SolverError::fatal(CALLER, "Stranded Coil N_j not found!"))?;
            if logical(cp, "homogenization model") == Some(true) {
                return Err(unsupported("the stranded coil Homogenization Model"));
            }
            Ok(Some(CoilE::Stranded { current: lv(ivar)?, n_j }))
        }
        "massive" => {
            let vvar = int("circuit voltage variable id", "Circuit Voltage Variable Id")?;
            Ok(Some(CoilE::Massive { v: lv(vvar)? * vf }))
        }
        "foil winding" => {
            let vvar = int("circuit voltage variable id", "Circuit Voltage Variable Id")?;
            let thickness = ctx
                .creal(cp, "coil thickness")?
                .ok_or_else(|| SolverError::fatal(CALLER, "Foil Winding: Coil Thickness not found!"))?;
            let dofs = int("circuit voltage variable dofs", "Circuit Voltage Variable dofs")?;
            // GetLocalSolution(alpha, 'Alpha'): zero without the variable.
            let alpha = match ctx.sim.vars.id("alpha") {
                Some(a) => {
                    let av = ctx.sim.vars.by_id(a);
                    ctx.mesh.element(e).nodes.iter().map(|&nd| av.slot(nd).map_or(0.0, |s| av.values[s])).collect()
                }
                None => vec![0.0; n],
            };
            let v = (1..dofs).map(|k| lv(vvar + k).map(|x| (x, vf))).collect::<Result<Vec<_>, _>>()?;
            Ok(Some(CoilE::Foil { v, thickness, alpha }))
        }
        _ => Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
    }
}

/// Whether the potential `pvar` has `PeriodicFlipActive` (its solver's
/// `Apply Conforming BCs` with a flipped dof): the readers below that do
/// not apply the flips refuse it.
fn flip_active(ctx: &SolverCtx<'_>, pvar: elmer_solver::VarId) -> bool {
    ctx.sim.slots.iter().position(|s| s.variable == Some(pvar)).is_some_and(|ix| ctx.sim.slot_flip_active(ix))
}

/// The 2D nodal kernel: `GaussPoints(Element)`, `B = curl(A e_z)`, the
/// harmonic `E_z = (Omega A_im, -Omega A_re)` (less `localV * grads_coeff`
/// in a massive coil of voltage `massive_v`); a real steady target has
/// `E = -dA/dt = 0`.
#[allow(clippy::too_many_arguments)]
fn nodal_points(
    ctx: &SolverCtx<'_>,
    pvar: elmer_solver::VarId,
    vdofs: usize,
    nodes: &[u32],
    xyz: &[[f64; 3]],
    etype: elmer_core::ElementType,
    axi: bool,
    omega: f64,
    real_e: Option<&RealE>,
    massive_v: Option<[f64; 2]>,
    depth: f64,
    status: &mut MetricStatus,
) -> Result<Vec<Ip>, SolverError> {
    let n = nodes.len();
    // GetVectorLocalSolution(SOL, Pname, uSolver=pSolver), a flipped
    // node's value negated while `PeriodicFlipActive` (DefUtils.F90:909).
    let map = if flip_active(ctx, pvar) { ctx.sim.backends.conforming.clone() } else { None };
    let sign = |nd: u32| if map.as_ref().is_some_and(|m| m.flipped(nd)) { -1.0 } else { 1.0 };
    let sol: Vec<Vec<f64>> = {
        let pv = ctx.sim.vars.by_id(pvar);
        (0..vdofs)
            .map(|k| nodes.iter().map(|&nd| pv.slot(nd).map_or(0.0, |s| sign(nd) * pv.values[vdofs * s + k])).collect())
            .collect()
    };
    let def = elmer_fe::element_type(etype.0).map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
    let xs: Vec<f64> = xyz.iter().map(|c| c[0]).collect();
    let mut out = Vec::with_capacity(rule.len());
    for j in 0..rule.len() {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, xyz, [rule.u[j], rule.v[j], rule.w[j]], 2, status, &mut be)
            .map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
        let basis = &be.basis[..n];
        let dbx: Vec<f64> = be.dbasis_dx[..n].iter().map(|d| d[0]).collect();
        let dby: Vec<f64> = be.dbasis_dx[..n].iter().map(|d| d[1]).collect();
        let mut s = rule.s[j] * be.det_j;
        let mut xcoord = 0.0;
        if axi {
            xcoord = dot(basis, &xs);
            s *= xcoord;
        }
        let mut b = [[0.0f64; 3]; 2];
        for k in 0..vdofs {
            if axi {
                b[k][0] = -dot(&sol[k], &dby);
                b[k][1] = dot(&sol[k], &dbx) + dot(&sol[k], basis) / xcoord;
            } else {
                b[k][0] = dot(&sol[k], &dby);
                b[k][1] = -dot(&sol[k], &dbx);
            }
        }
        let mut e = [[0.0f64; 3]; 2];
        if vdofs == 2 {
            e[0][2] = omega * dot(&sol[1], basis);
            e[1][2] = -omega * dot(&sol[0], basis);
            if let Some(v) = massive_v {
                // grads_coeff = -1/GetCircuitModelDepth(), over x in axial
                // symmetry.
                let mut grads_coeff = -1.0 / depth;
                if axi {
                    grads_coeff /= xcoord;
                }
                e[0][2] -= v[0] * grads_coeff;
                e[1][2] -= v[1] * grads_coeff;
            }
        } else if let Some(re) = real_e {
            // grads_coeff = -1/GetCircuitModelDepth(), over x in axial symmetry.
            let mut grads_coeff = -1.0 / re.depth;
            if axi {
                grads_coeff /= xcoord;
            }
            if !matches!(re.coil, Some(CoilE::Stranded { .. })) {
                e[0][2] = -dot(&re.psol, basis);
            }
            match &re.coil {
                Some(CoilE::Stranded { current, n_j }) => {
                    // wvec = (0, 0, 1).
                    let c11 = dot(&re.c11, basis);
                    if c11 != 0.0 {
                        e[0][2] += current * n_j * 1.0 / c11;
                    }
                }
                Some(CoilE::Massive { v }) => {
                    let local_v = 0.0 + v;
                    e[0][2] -= local_v * grads_coeff;
                }
                Some(CoilE::Foil { v, thickness, alpha }) => {
                    let local_alpha = thickness * dot(alpha, basis);
                    let mut local_v = 0.0;
                    for (k, vk) in v.iter().enumerate() {
                        local_v += vk.0 * local_alpha.powi(k as i32) * vk.1;
                    }
                    e[0][2] -= local_v * grads_coeff;
                }
                None => {}
            }
        } else {
            // -SUM(PSOL * Basis) with PSOL = 0 outside transient runs.
            e[0][2] = -dot(&vec![0.0; n], basis);
        }
        let mut vp = [[0.0f64; 3]; 2];
        for l in 0..vdofs {
            vp[l][2] = dot(&sol[l], basis);
        }
        out.push(Ip { s, basis: basis.to_vec(), db: be.dbasis_dx[..n].to_vec(), b, e, vp, ccj: [0.0; 3] });
    }
    Ok(out)
}

/// The edge-element kernel (lowest-order Whitney basis): `GaussPoints(
/// Element, EdgeBasis=.TRUE.)`, `B = MATMUL(SOL(np+1:nd), RotWBasis)`, the
/// harmonic `E = (Omega A_im, -Omega A_re) - grad V`, the real steady
/// `E = -grad V` (zero without the nodal V, `np = 0`). Returns the points
/// and `np`.
#[allow(clippy::too_many_arguments)]
fn edge_points(
    ctx: &SolverCtx<'_>,
    pvar: elmer_solver::VarId,
    vdofs: usize,
    case: &crate::Case,
    lay: &crate::layout::AvLayout,
    e: ElemId,
    omega: f64,
    motion: &crate::local::Motion,
    dt: Option<f64>,
    hcoil: Option<&EdgeCoil>,
    status: &mut MetricStatus,
) -> Result<(Vec<Ip>, usize), SolverError> {
    let el = &case.mesh.bulk[e.0 as usize];
    let n = el.nodes.len();
    let eids = lay
        .edges
        .of_element(el.code, &el.nodes)
        .ok_or_else(|| SolverError::fatal(CALLER, "a CalcFields element outside the potential's elements"))?;
    let np = if lay.with_v { n } else { 0 };
    let pv = ctx.sim.vars.by_id(pvar);
    // The element's slots: the target's framework layout (`GetElementDOFs`
    // of `Element = n:1 e:1`, nodes then edges, as elmer-run sets it), else
    // its own AvLayout.
    let target = ctx.sim.slots.iter().position(|s| s.variable == Some(pvar)).and_then(|ix| ctx.sim.slot_dofs(ix));
    let mut flips = Vec::new();
    let slots: Vec<u32> = match &target {
        Some(d) => {
            let mut v = Vec::new();
            d.element_slots(e, &mut v);
            d.element_flips(e, &mut flips);
            v
        }
        None => lay.dofs_of(&el.nodes, &eids),
    };
    if slots.len() != np + eids.len() || slots.contains(&elmer_core::NO_DOF) {
        return Err(SolverError::fatal(CALLER, "the potential's element DOFs do not match its layout"));
    }
    if dt.is_some() && vdofs != 1 {
        return Err(unsupported("a transient complex target"));
    }
    // GetVectorLocalSolution with `PeriodicFlipActive`: a flipped dof's
    // value is its partner's negated (DefUtils.F90:909-921).
    let sign = |i: usize| if flips.get(i).copied().unwrap_or(false) { -1.0 } else { 1.0 };
    // PSOL = (SOL - SOL(Tstep=-1)) / dt of the edge DOFs.
    let psol_e = match dt {
        Some(_) => {
            let sol: Vec<f64> = slots[np..].iter().enumerate().map(|(j, &k)| sign(np + j) * pv.values[k as usize]).collect();
            time_derivative(pv, &slots[np..], &sol, dt, flips.get(np..).unwrap_or(&[]))?
        }
        None => None,
    };
    let mut solv = vec![vec![0.0; np]; vdofs];
    let mut sole = vec![vec![0.0; eids.len()]; vdofs];
    for k in 0..vdofs {
        for i in 0..np {
            solv[k][i] = sign(i) * pv.values[vdofs * slots[i] as usize + k];
        }
        for j in 0..eids.len() {
            sole[k][j] = sign(np + j) * pv.values[vdofs * slots[np + j] as usize + k];
        }
    }
    let (xyz, gindex) = crate::layout::geometry(case, &el.nodes);
    let rule = crate::local::edge_rule(el.code)?;
    let mut out = Vec::with_capacity(rule.len());
    // MATMUL(x(1:m), M(1:m, :)).
    let mv = |x: &[f64], m: &[[f64; 3]]| {
        let mut r = [0.0; 3];
        for (c, rc) in r.iter_mut().enumerate() {
            let mut acc = 0.0;
            for (xi, mi) in x.iter().zip(m) {
                acc += xi * mi[c];
            }
            *rc = acc;
        }
        r
    };
    // `ItoJCoeffFound`, reset per element (CalcFields.F90:1129).
    let mut itoj_found = false;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.code, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], status)?;
        let s = rule.s[t] * pt.det_j;
        let mut ccj = [0.0f64; 3];
        let mut b = [[0.0f64; 3]; 2];
        let mut vp = [[0.0f64; 3]; 2];
        for k in 0..vdofs {
            b[k] = mv(&sole[k], &pt.curl);
            vp[k] = mv(&sole[k], &pt.w);
        }
        let mut ef = [[0.0f64; 3]; 2];
        if vdofs == 2 {
            let a_im = mv(&sole[1], &pt.w);
            let a_re = mv(&sole[0], &pt.w);
            if let Some(hc) = hcoil {
                // A massive coil or a foil winding: `-j omega A`, then
                // `- localV grad W` (no `grad V`), the foil's W vector with
                // `Coil Use W Vector`.
                let (local_v, gw) = match &hc.foil {
                    Some(f) => {
                        let gw = match &f.wvec {
                            Some(Some(v)) => {
                                let mut w = [0.0; 3];
                                for (c, wc) in w.iter_mut().enumerate() {
                                    for k in 0..n {
                                        *wc += pt.basis[k] * v[k][c];
                                    }
                                }
                                w
                            }
                            Some(None) => [0.0; 3],
                            None => mv(&hc.wbase, &pt.dbasis[..n]),
                        };
                        (foil_local_v(f, &pt.basis[..n]), gw)
                    }
                    None => (hc.v, mv(&hc.wbase, &pt.dbasis[..n])),
                };
                for c in 0..3 {
                    ef[0][c] = omega * a_im[c];
                    ef[1][c] = -omega * a_re[c];
                }
                for c in 0..3 {
                    ef[0][c] -= local_v[0] * gw[c];
                    ef[1][c] -= local_v[1] * gw[c];
                }
            } else {
                let g_re = mv(&solv[0], &pt.dbasis[..np]);
                let g_im = mv(&solv[1], &pt.dbasis[..np]);
                for c in 0..3 {
                    ef[0][c] = omega * a_im[c] - g_re[c];
                    ef[1][c] = -omega * a_re[c] - g_im[c];
                }
            }
        } else if let Some(ps) = &psol_e {
            // The real transient case (CalcFields.F90:1592-1600): `E =
            // -MATMUL(PSOL(np+1:nd), WBasis)`, then `- grad V`, in a
            // massive coil `- localV grad W` instead.
            let a = mv(ps, &pt.w);
            if let Some(st) = hcoil.and_then(|h| h.stranded.as_ref()) {
                // A stranded coil: `I N_j wvec / CMat_ip(3,3)`, `wvec` the
                // W vector or the normalized `-grad W`.
                let mut wvec = [0.0; 3];
                match &st.wvec {
                    Some(Some(v)) => {
                        for (c, wc) in wvec.iter_mut().enumerate() {
                            for k in 0..n {
                                *wc += pt.basis[k] * v[k][c];
                            }
                        }
                    }
                    Some(None) => {}
                    None => {
                        let gw = mv(&hcoil.expect("a coil").wbase, &pt.dbasis[..n]);
                        let norm = (gw[0] * gw[0] + gw[1] * gw[1] + gw[2] * gw[2]).sqrt();
                        for c in 0..3 {
                            wvec[c] = -gw[c] / norm;
                        }
                    }
                }
                let c33 = dot(&st.c33, &pt.basis[..n]);
                if c33 != 0.0 {
                    for c in 0..3 {
                        ef[0][c] = 0.0 + st.current * st.n_j * wvec[c] / c33;
                    }
                } else {
                    // Without `Impose Circuit Current` (refused): the
                    // current density `ItoJCoeff * wvec * CircuitCurrent`
                    // with `ItoJCoeff = N_j`, found for the rest of the
                    // element (CalcFields.F90:1620-1623).
                    itoj_found = true;
                }
                if itoj_found {
                    for c in 0..3 {
                        ccj[c] = st.n_j * wvec[c] * st.current;
                    }
                }
            } else if let Some(hc) = hcoil {
                // localV: a massive coil's, or a foil winding's polynomial
                // at `coilthickness * SUM(alpha * Basis)`.
                let local_v = match &hc.foil {
                    Some(f) => foil_local_v(f, &pt.basis[..n])[0],
                    None => hc.v[0],
                };
                let gw = mv(&hc.wbase, &pt.dbasis[..n]);
                for c in 0..3 {
                    ef[0][c] = -a[c];
                    ef[0][c] -= local_v * gw[c];
                }
            } else {
                let g = mv(&solv[0], &pt.dbasis[..np]);
                for c in 0..3 {
                    ef[0][c] = -a[c];
                    ef[0][c] -= g[c];
                }
            }
        } else if np > 0 {
            let g = mv(&solv[0], &pt.dbasis[..np]);
            for c in 0..3 {
                ef[0][c] = -g[c];
            }
        }
        // `E = E + CrossProduct(rot_velo, B)` outside a coil: of a harmonic
        // target (CalcFields.F90:1555-1584), of a real one in steady state
        // with the nodal V (:1660-1681).
        let moving = hcoil.is_none() && (vdofs == 2 || (dt.is_none() && np > 0));
        if moving && (motion.omega.is_some() || motion.lorentz.is_some()) {
            let v = motion.velocity(&pt.basis[..n], &xyz);
            for k in 0..vdofs {
                let c = crate::local::cross(&v, &b[k]);
                for (x, cx) in ef[k].iter_mut().zip(c) {
                    *x += cx;
                }
            }
        }
        out.push(Ip { s, basis: pt.basis[..n].to_vec(), db: pt.dbasis[..n].to_vec(), b, e: ef, vp, ccj });
    }
    Ok((out, np))
}

/// `GetRealVector(List, x(1:3,1:n), name)`: components `name 1..3` at the
/// nodes, zero where absent.
fn vector_at_nodes(ctx: &SolverCtx<'_>, p: &ParamMap, name: &str, e: ElemId, n: usize) -> Result<[Vec<f64>; 3], SolverError> {
    if p.get(name).is_some() {
        return Err(unsupported(format!("'{name}' given as an array")));
    }
    Ok([
        scalar_at_nodes(ctx, p, &format!("{name} 1"), e, n)?,
        scalar_at_nodes(ctx, p, &format!("{name} 2"), e, n)?,
        scalar_at_nodes(ctx, p, &format!("{name} 3"), e, n)?,
    ])
}

/// `GaussPointsPBrick(3,3,3)`: the 3-point Gauss rule in each direction,
/// `u` outermost, `s = (W_i W_j) W_k`.
pub(crate) fn p_brick_27() -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let g = elmer_fe::quadrature::gauss_points(elmer_core::ElementType(202), Some(3))
        .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let mut r = elmer_fe::quadrature::GaussRule { u: Vec::new(), v: Vec::new(), w: Vec::new(), s: Vec::new() };
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                r.u.push(g.u[i]);
                r.v.push(g.u[j]);
                r.w.push(g.u[k]);
                r.s.push(g.s[i] * g.s[j] * g.s[k]);
            }
        }
    }
    Ok(r)
}

/// `EdgeElementGaussPoints` of the first-order Piola tetrahedron: the
/// 4-point rule on the p-reference element.
fn p_tetra_4() -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let mut p = elmer_fe::quadrature::gauss_points_tetra(4).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    for i in 0..p.len() {
        let (uq, vq, wq, sq) = (p.u[i], p.v[i], p.w[i], p.s[i]);
        p.u[i] = -1.0 + 2.0 * uq + vq + wq;
        p.v[i] = 3.0f64.sqrt() * vq + 1.0 / 3.0f64.sqrt() * wq;
        p.w[i] = 8.0f64.sqrt() / 3.0f64.sqrt() * wq;
        p.s[i] = 8.0f64.sqrt() * 2.0 * sq;
    }
    Ok(p)
}

/// `EdgeElementGaussPoints` of the Piola basis on bulk elements.
pub(crate) fn piola_rule(code: u16, degree: u8) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    match code {
        c if c / 100 == 8 => p_brick_27(),
        504 if degree == 1 => p_tetra_4(),
        // EdgeElementGaussPoints(7, .TRUE., 1): GaussPointsWedge2(6, 3).
        706 if degree == 1 => crate::piola::rule(706, degree),
        c => Err(unsupported(format!("a Piola edge-element target on element type {c}"))),
    }
}

/// The edge-element kernel of a steady Piola target (bricks, first-order
/// tetrahedra and wedges): `GaussPoints(Element, EdgeBasis=.TRUE.,
/// PReferenceElement=.TRUE., EdgeBasisDegree)` (`EdgeElementGaussPoints`:
/// `GaussPointsPBrick(3,3,3)`, [`p_tetra_4`]),
/// `ElementInfo(..., EdgeBasis, RotBasis, USolver=pSolver)` through
/// [`crate::piola::edge_info`], `B = MATMUL(SOL(np+1:nd), RotWBasis)`,
/// `E = -grad V` (zero without the nodal V), with a velocity body force
/// `+ v x B` (`motion`, steady state only). The target's DOFs are its
/// framework layout's. Transient (`dt`): `E = -MATMUL(PSOL(np+1:nd),
/// WBasis) - MATMUL(SOL(1:np), dBasisdx)` with `PSOL = (SOL - SOL(Tstep=-1))
/// / dt` (CalcFields.F90:1151-1156, 1592-1600, 1663-1666).
fn piola_points(ctx: &SolverCtx<'_>, pvar: elmer_solver::VarId, e: ElemId, degree: u8, motion: &crate::local::Motion, dt: Option<f64>) -> Result<(Vec<Ip>, usize), SolverError> {
    let el = ctx.mesh.element(e);
    let rule = piola_rule(el.etype.0, degree)?;
    let n = el.nodes.len();
    let target = ctx.sim.slots.iter().position(|s| s.variable == Some(pvar)).and_then(|ix| ctx.sim.slot_dofs(ix));
    let Some(d) = target else {
        return Err(SolverError::fatal(CALLER, "the Piola potential has no DOF layout"));
    };
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    if slots.contains(&elmer_core::NO_DOF) {
        return Err(SolverError::fatal(CALLER, "a CalcFields element outside the potential's elements"));
    }
    let mut flips = Vec::new();
    d.element_flips(e, &mut flips);
    let pv = ctx.sim.vars.by_id(pvar);
    let sign = |i: usize| if flips.get(i).copied().unwrap_or(false) { -1.0 } else { 1.0 };
    let sol: Vec<f64> = slots.iter().enumerate().map(|(i, &s)| sign(i) * pv.values[s as usize]).collect();
    let psol = time_derivative(pv, &slots, &sol, dt, &flips)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let mv = |x: &[f64], m: &[[f64; 3]]| {
        let mut r = [0.0; 3];
        for (c, rc) in r.iter_mut().enumerate() {
            let mut acc = 0.0;
            for (xi, mi) in x.iter().zip(m) {
                acc += xi * mi[c];
            }
            *rc = acc;
        }
        r
    };
    let mut out = Vec::with_capacity(rule.len());
    let mut np = 0;
    for t in 0..rule.len() {
        let (ev, basis, dbasis) = crate::piola::edge_info(el.etype, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], degree)?;
        np = match sol.len().checked_sub(ev.dofs) {
            Some(p) if p == 0 || p == n => p,
            _ => return Err(SolverError::fatal(CALLER, "the potential's element DOFs do not match its basis")),
        };
        let s = rule.s[t] * ev.det;
        let mut b = [[0.0f64; 3]; 2];
        let mut vp = [[0.0f64; 3]; 2];
        b[0] = mv(&sol[np..], &ev.curl);
        vp[0] = mv(&sol[np..], &ev.edge);
        let mut ef = [[0.0f64; 3]; 2];
        if let Some(psol) = &psol {
            let a = mv(&psol[np..], &ev.edge);
            let g = mv(&sol[..np], &dbasis[..np]);
            for c in 0..3 {
                ef[0][c] = -a[c];
                ef[0][c] -= g[c];
            }
        } else if np > 0 {
            let g = mv(&sol[..np], &dbasis[..np]);
            for c in 0..3 {
                ef[0][c] = -g[c];
            }
            // `E = E + CrossProduct(rot_velo, MATMUL(SOL, RotWBasis))`
            // (CalcFields.F90:1671-1680).
            if motion.omega.is_some() || motion.lorentz.is_some() {
                let c = crate::local::cross(&motion.velocity(&basis[..n], &xyz), &b[0]);
                for (x, cx) in ef[0].iter_mut().zip(c) {
                    *x += cx;
                }
            }
        }
        let db = dbasis[..n].to_vec();
        out.push(Ip { s, basis, db, b, e: ef, vp, ccj: [0.0; 3] });
    }
    Ok((out, np))
}

/// `GetLocalSolution(PSOL, Tstep=-1)` and `PSOL = (SOL - PSOL) / dt` of a
/// transient target at its DOFs `slots` (`None` when steady).
/// `flips`: the local dofs whose previous value is negated as the
/// current one (`PeriodicFlipActive`); empty for none.
fn time_derivative(pv: &elmer_solver::Variable, slots: &[u32], sol: &[f64], dt: Option<f64>, flips: &[bool]) -> Result<Option<Vec<f64>>, SolverError> {
    let Some(dt) = dt else { return Ok(None) };
    let prev = pv
        .prev_values
        .first()
        .ok_or_else(|| SolverError::fatal(CALLER, "the potential has no previous time level"))?;
    let sign = |i: usize| if flips.get(i).copied().unwrap_or(false) { -1.0 } else { 1.0 };
    Ok(Some(slots.iter().zip(sol).enumerate().map(|(i, (&k, x))| (x - sign(i) * prev[k as usize]) / dt).collect()))
}

/// `Magnetic Flux Average` (CalcFields.F90:2879-2956, `calcAverageFlux`
/// :3936): over the boundary elements of a BC with the flag, the mesh face
/// (`GetBoundaryFaceIndex`), its DOFs in the target's layout (nodes, then
/// the face edges `(k, k+1)` of `FixFaceEdges`), at `GaussPoints(Face)`:
/// `Flux(k) += s SUM(Normal * MATMUL(SOL(k, np+1:nd), RotWBasis))` and
/// `Area += s`, with `NormalVector(Face, Nodes, u, v, .TRUE.)`. Only
/// triangular faces created by a linear tetrahedron, of the lowest-order
/// Whitney target, serial. `false` when the area is below `EPSILON` (the
/// warning, then CalcFields returns).
fn flux_average(ctx: &mut SolverCtx<'_>, pvar: elmer_solver::VarId, vdofs: usize, edge: &Option<EdgeTarget>) -> Result<bool, SolverError> {
    if flip_active(ctx, pvar) {
        return Err(unsupported("'Magnetic Flux Average' with antiperiodic conforming dofs"));
    }
    if matches!(edge, Some(EdgeTarget::Piola(_))) {
        ctx.warn(CALLER, "Magnetic Flux Average: The feature is not yet available for Piola transformed basis functions");
        return Ok(true);
    }
    if !matches!(edge, Some(EdgeTarget::Whitney(..))) {
        return Err(unsupported("'Magnetic Flux Average' of a nodal target"));
    }
    if ctx.mesh.dim() != 3 {
        return Err(unsupported("'Magnetic Flux Average' in 2D"));
    }
    if ctx.comm.size() > 1 {
        return Err(unsupported("'Magnetic Flux Average' in parallel"));
    }
    let target = ctx
        .sim
        .slots
        .iter()
        .position(|s| s.variable == Some(pvar))
        .and_then(|ix| ctx.sim.slot_dofs(ix))
        .ok_or_else(|| unsupported("'Magnetic Flux Average' without the target's element DOFs"))?;
    let mut status = MetricStatus::default();
    let (mut flux, mut area) = ([0.0f64; 2], 0.0f64);
    let nb = ctx.mesh.n_bulk();
    let mut slots = Vec::new();
    for i in nb..nb + ctx.mesh.n_boundary() {
        let b = ElemId(i as u32);
        let Some(bc) = ctx.bc_params(b) else { continue };
        if logical(bc, "magnetic flux average") != Some(true) {
            continue;
        }
        let el = ctx.mesh.element(b);
        match el.etype.0 {
            101 => continue,
            303 | 404 => {}
            t => return Err(unsupported(format!("'Magnetic Flux Average' on boundary elements of type {t}"))),
        }
        // The face's parents: `Left` the bulk element that created it (the
        // lowest-numbered), `Right` the other.
        let mut parents: Vec<ElemId> = el.parents.iter().flatten().copied().filter(|p| (p.0 as usize) < nb).collect();
        parents.sort_unstable_by_key(|p| p.0);
        let Some(&left) = parents.first() else {
            return Err(SolverError::fatal(CALLER, "Magnetic Flux Average: Boundary Element has not got a parent element."));
        };
        let right = parents.get(1).copied();
        let lp = ctx.mesh.element(left);
        let fam = lp.etype.0 / 100;
        let face = face_of_parent(lp.etype.0, lp.nodes, el.nodes)?;
        let nf = face.len();
        // ActiveBoundaryElement(Face): the target's DOFs of the face.
        target.element_slots(left, &mut slots);
        let pmap = crate::topology::edge_map(fam);
        let pn = lp.nodes.len();
        let pnp = if slots.len() == pn + pmap.len() {
            pn
        } else if slots.len() == pmap.len() {
            0
        } else {
            return Err(SolverError::fatal(CALLER, "the potential's element DOFs do not match its layout"));
        };
        if slots.contains(&elmer_core::NO_DOF) {
            continue;
        }
        let np = if pnp > 0 { nf } else { 0 };
        let mut fslots: Vec<u32> = Vec::with_capacity(np + nf);
        if np > 0 {
            for &k in &face {
                let j = lp.nodes.iter().position(|&x| x == k).expect("face node on its parent");
                fslots.push(slots[j]);
            }
        }
        // FixFaceEdges: the edge of face nodes (k, k+1) at EdgeIndexes(k).
        for k in 0..nf {
            let (a, c) = (face[k], face[(k + 1) % nf]);
            let j = pmap
                .iter()
                .position(|t| {
                    let (x, y) = (lp.nodes[t[0]], lp.nodes[t[1]]);
                    (x, y) == (a, c) || (y, x) == (a, c)
                })
                .expect("face edge on its parent");
            fslots.push(slots[pnp + j]);
        }
        let pv = ctx.sim.vars.by_id(pvar);
        let sol: Vec<Vec<f64>> = (0..vdofs).map(|k| fslots.iter().map(|&s| pv.values[vdofs * s as usize + k]).collect()).collect();
        let xyz: Vec<[f64; 3]> = face.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = face.iter().map(|&k| ctx.node_gid(k) as i64).collect();
        let code: u16 = if nf == 3 { 303 } else { 404 };
        // CheckNormalDirection's element: the larger body id of two, else
        // Right; its centre against the face's.
        let parent = match right {
            Some(r) => {
                let body = |p: ElemId| ctx.sim.model.body_of_tag(ctx.mesh.element(p).tag);
                if body(left) > body(r) {
                    left
                } else {
                    r
                }
            }
            None => left,
        };
        let pe = ctx.mesh.element(parent);
        let pc: [f64; 3] = std::array::from_fn(|a| pe.nodes.iter().map(|&k| ctx.mesh.coord(k)[a]).sum::<f64>() / pe.nodes.len() as f64);
        let fc: [f64; 3] = std::array::from_fn(|a| xyz.iter().map(|x| x[a]).sum::<f64>() / nf as f64);
        let rule = elmer_fe::quadrature::gauss_points(elmer_core::ElementType(code), None).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        for t in 0..rule.len() {
            let (u, v) = (rule.u[t], rule.v[t]);
            // NormalVector(Face, Nodes, u, v, .TRUE.).
            let (du, dv): (Vec<f64>, Vec<f64>) = if nf == 3 {
                (vec![-1.0, 1.0, 0.0], vec![-1.0, 0.0, 1.0])
            } else {
                (
                    vec![-(1.0 - v) / 4.0, (1.0 - v) / 4.0, (1.0 + v) / 4.0, -(1.0 + v) / 4.0],
                    vec![-(1.0 - u) / 4.0, -(1.0 + u) / 4.0, (1.0 + u) / 4.0, (1.0 - u) / 4.0],
                )
            };
            let dot = |d: &[f64], a: usize| d.iter().zip(&xyz).fold(0.0, |s, (di, xi)| s + di * xi[a]);
            let (xu, yu, zu) = (dot(&du, 0), dot(&du, 1), dot(&du, 2));
            let (xv, yv, zv) = (dot(&dv, 0), dot(&dv, 1), dot(&dv, 2));
            let auu = xu * xu + yu * yu + zu * zu;
            let auv = xu * xv + yu * yv + zu * zv;
            let avv = xv * xv + yv * yv + zv * zv;
            let det = 1.0 / (auu * avv - auv * auv).sqrt();
            let mut normal = [(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det];
            if (0..3).map(|a| (pc[a] - fc[a]) * normal[a]).sum::<f64>() > 0.0 {
                normal = normal.map(|c| -c);
            }
            let pt = crate::local::eval_point(code, &xyz, &gindex, [u, v, rule.w[t]], &mut status)
                .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
            let s = rule.s[t] * pt.det_j;
            for (k, fk) in flux.iter_mut().enumerate().take(vdofs) {
                let mut bk = [0.0f64; 3];
                for (c, bc) in bk.iter_mut().enumerate() {
                    let mut acc = 0.0;
                    for (x, r) in sol[k][np..].iter().zip(&pt.curl) {
                        acc += x * r[c];
                    }
                    *bc = acc;
                }
                let mut dotp = 0.0;
                for c in 0..3 {
                    dotp += normal[c] * bk[c];
                }
                *fk += s * dotp;
            }
            area += s;
        }
    }
    if area < f64::EPSILON {
        ctx.warn(CALLER, "Magnetic Flux Average Computation: Area < Epsilon(Area)");
        return Ok(false);
    }
    let avg = [flux[0] / area, flux[1] / area];
    let lf = elmer_sparse::save::list_f64;
    let sim_res = |ctx: &mut SolverCtx<'_>, label: &str, key: &str, v: f64| {
        let msg = format!(" {label}: {}", lf(v));
        ctx.info(CALLER, msg.trim_end(), 4);
        elmer_solver::results::add_result(&mut ctx.sim.model.simulation, key, v);
    };
    sim_res(ctx, "Magnetic Flux Average", "res: Magnetic Flux Average", flux[0]);
    if vdofs == 2 {
        sim_res(ctx, "Magnetic Flux im Average", "res: Magnetic Flux im Average", flux[1]);
    }
    sim_res(ctx, "Magnetic Flux Density Average", "res: Magnetic Flux Density Average", avg[0]);
    if vdofs == 2 {
        sim_res(ctx, "Magnetic Flux Density im Average", "res: Magnetic Flux Density im Average", avg[1]);
    }
    sim_res(ctx, "Magnetic Flux Area", "res: Magnetic Flux Area", area);
    Ok(true)
}

/// The node order of the mesh face boundary element `nodes` stands for:
/// `FindMeshFaces3D` (MeshBasics.F90:4175-4197, 4497-4500) stores it in the
/// face map order of the bulk element `pnodes` (of type `ptype`) that
/// created it.
fn face_of_parent(ptype: u16, pnodes: &[u32], nodes: &[u32]) -> Result<Vec<u32>, SolverError> {
    const TETRA: [&[usize]; 4] = [&[0, 1, 2], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]];
    const WEDGE: [&[usize]; 5] = [&[0, 1, 2], &[3, 4, 5], &[0, 1, 4, 3], &[2, 1, 4, 5], &[2, 0, 3, 5]];
    const BRICK: [&[usize]; 6] = [&[0, 1, 2, 3], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]];
    let maps: &[&[usize]] = match ptype {
        504 => &TETRA,
        706 => &WEDGE,
        808 => &BRICK,
        t => return Err(unsupported(format!("'Magnetic Flux Average' on a face created by element type {t}"))),
    };
    let mut own = nodes.to_vec();
    own.sort_unstable();
    maps.iter()
        .map(|f| f.iter().map(|&j| pnodes[j]).collect::<Vec<u32>>())
        .find(|f| {
            let mut s = f.clone();
            s.sort_unstable();
            s == own
        })
        .ok_or_else(|| SolverError::fatal(CALLER, "a flux face not on its parent"))
}

/// The thin lines' Joule power (CalcFields.F90:2958-3070) of a real Piola
/// target: over each boundary element of a BC with `Thin Line Crossection
/// Area`, its mesh edge (`GetBoundaryEdgeIndex`, the DOFs of its nodes and
/// edge: the boundary element's own slots in the target's layout), at
/// `GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=.TRUE.)`
/// (GaussPoints1D(2)), `Area * C * SUM(E**2) * s`. The total goes to `res:
/// thin line power`.
///
/// `E = -MATMUL(PSOL(np+1:nd), WBasis) - MATMUL(SOL(1:np), dBasisdx)` takes
/// `nd = GetElementNOFDOFs(Element)` and `np = n*MAXVAL(Solver %
/// Def_Dofs(2,:,1))` of this solver, not of `pSolver`: its nodal DOFs only,
/// so `nd = np = 2`, the `dA/dt` part is empty and `E = -grad V`, transient
/// or not.
fn thin_line_power(ctx: &mut SolverCtx<'_>, pvar: elmer_solver::VarId, edge: &Option<EdgeTarget>, vdofs: usize) -> Result<(), SolverError> {
    if flip_active(ctx, pvar) {
        return Err(unsupported("thin lines with antiperiodic conforming dofs"));
    }
    if !matches!(edge, Some(EdgeTarget::Piola(1))) || vdofs != 1 {
        return Err(unsupported("thin lines of a target other than the real first-order Piola one"));
    }
    // This solver's `Def_Dofs`: nodal only (`n:1`).
    if ctx.solver_dofs().is_some() {
        return Err(unsupported("thin lines with a CalcFields 'Element' definition"));
    }
    let target = ctx.sim.slots.iter().position(|s| s.variable == Some(pvar));
    let fatal = |m: String| SolverError::fatal(CALLER, m);
    let ip = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| fatal(e.to_string()))?;
    let mut total = 0.0;
    let mut slots = Vec::new();
    let nb = ctx.mesh.n_bulk();
    for i in nb..nb + ctx.mesh.n_boundary() {
        let b = ElemId(i as u32);
        let Some(bc) = ctx.bc_params(b) else { continue };
        if bc.get("thin line crossection area").is_none() {
            continue;
        }
        ctx.info(CALLER, "Found a Thin Line Element", 10);
        // `ThinLineCrossect(n)` is allocated with the last bulk element's
        // node count and filled from the boundary element's nodes, while
        // `Basis` follows the mesh edge's: constants only.
        let constant = |k: &str| -> Result<Option<f64>, SolverError> {
            match bc.get(k) {
                None => Ok(None),
                Some(_) => match crate::material::const_real(bc, k) {
                    Ok(Some(v)) => Ok(Some(v)),
                    _ => Err(unsupported(format!("a '{k}' that is not a constant"))),
                },
            }
        };
        let area = constant("thin line crossection area")?.unwrap_or(0.0);
        let Some(cond) = constant("thin line conductivity")? else {
            return Err(SolverError::fatal("CalcFields", "Thin Line Conductivity not found!"));
        };
        let el = ctx.mesh.element(b);
        match el.etype.0 / 100 {
            2 => {}
            _ => continue,
        }
        if el.etype.0 != 202 {
            return Err(unsupported(format!("a thin line of element type {}", el.etype.0)));
        }
        let nodes = [el.nodes[0], el.nodes[1]];
        let Some(d) = target.and_then(|ix| ctx.sim.slot_dofs(ix)) else {
            return Err(fatal("the Piola potential has no DOF layout".into()));
        };
        d.element_slots(b, &mut slots);
        // ActiveBoundaryElement(Edge). `GetVectorLocalSolution(SOL,
        // uElement=Edge, uSolver=pSolver)`: the nodal V first.
        if slots.contains(&NO_DOF) {
            continue;
        }
        if slots.len() != 3 {
            return Err(unsupported("thin lines of a target without the nodal scalar potential"));
        }
        let pv = ctx.sim.vars.by_id(pvar);
        let sol: Vec<f64> = slots.iter().map(|&s| pv.values[s as usize]).collect();
        let xyz = [ctx.mesh.coord(nodes[0]), ctx.mesh.coord(nodes[1])];
        let reverse = ctx.node_gid(nodes[1]) < ctx.node_gid(nodes[0]);
        for j in 0..ip.len() {
            let ev = elmer_fe_hp::edge::line_edge_element_info(&xyz, ip.u[j], reverse).map_err(fatal)?;
            let c_ip = ev.basis[0] * cond + ev.basis[1] * cond;
            let a_ip = ev.basis[0] * area + ev.basis[1] * area;
            let s = ev.det * ip.s[j];
            let mut e = [0.0f64; 3];
            for (c, ec) in e.iter_mut().enumerate() {
                // The (empty) da/dt part, then the grad V part.
                *ec = -0.0;
                *ec -= sol[0] * ev.dbasis[0][c] + sol[1] * ev.dbasis[1][c];
            }
            total += a_ip * c_ip * (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]) * s;
        }
    }
    // `ParallelReduction(ThinLinePower) / NoSlices`.
    if ctx.comm.size() > 1 {
        let slices = ctx.simulation_params().integer("number of slices").unwrap_or(1).max(1) as f64;
        let mut x = [total];
        ctx.comm.sum_f64(&mut x);
        total = x[0] / slices;
    }
    // WRITE(Message,*): list-directed.
    let msg = format!(" Total thin line power (the Joule effect): {}", elmer_solver::elmer_saveio::fortran::list_real(total));
    ctx.info(CALLER, msg.trim_end(), 4);
    elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: thin line power", total);
    Ok(())
}

/// The real part of the scalar `R_Z(1:n)` of `GetReluctivity` (CalcFields.F90:
/// 1333-1349): `GetReluctivityTensorC` (Utils.F90:296), with `Reluctivity
/// im` alone a zero real part, else `GetReluctivityC` (:212) from the
/// permeability; every keyword taken at the nodes.
fn scalar_reluctivity(ctx: &SolverCtx<'_>, mt: &ParamMap, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    let mu0 = ctx.constants().real("permeability of vacuum").unwrap_or(crate::material::PI * 4.0e-7);
    if let Some(nu) = ctx.real_at_nodes(mt, "reluctivity", e)? {
        return Ok(nu);
    }
    if let Some(r) = ctx.real_at_nodes(mt, "relative reluctivity", e)? {
        let nu_vacuum = 1.0 / mu0;
        return Ok(r.iter().map(|r| nu_vacuum * r).collect());
    }
    if mt.get("reluctivity im").is_some() || mt.get("relative reluctivity im").is_some() {
        return Ok(vec![0.0; n]);
    }
    if let Some(mur) = ctx.real_at_nodes(mt, "relative permeability", e)? {
        return Ok(mur.iter().map(|mur| 1.0 / (mu0 * mur)).collect());
    }
    if let Some(mu) = ctx.real_at_nodes(mt, "permeability", e)? {
        return Ok(mu.iter().map(|mu| 1.0 / mu).collect());
    }
    Err(SolverError::fatal("GetReluctivityC", "Give > Relative Permeability < or > Reluctivity <  for material!"))
}

/// One face of [`thin_sheet_power`]: `v` the nodal scalar potential of each
/// component; without `HarmPowerCoeff`.
fn sheet_face_power(etype: elmer_core::ElementType, xyz: &[[f64; 3]], gindex: &[i64], v: &[Vec<f64>], thickness: f64, cond: f64) -> Result<f64, SolverError> {
    let fatal = |m: String| SolverError::fatal(CALLER, m);
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|e| fatal(e.to_string()))?;
    let mut total = 0.0;
    for j in 0..rule.len() {
        let (ev, basis, db) = elmer_fe_hp::edge::edge_element_info_nodal(etype, xyz, gindex, [rule.u[j], rule.v[j], rule.w[j]], 1, 3).map_err(fatal)?;
        let at = |c: f64| basis.iter().fold(0.0, |a, b| a + b * c);
        let s = ev.det * rule.s[j];
        let mut e2 = 0.0;
        for vc in v {
            for k in 0..3 {
                let g = vc.iter().zip(&db).fold(0.0, |a, (x, d)| a + x * d[k]);
                e2 += at(cond) * g * g;
            }
        }
        total += at(thickness) * e2 * s;
    }
    Ok(total)
}

/// The thin sheets' Joule power (CalcFields.F90:3073-3176): over the mesh
/// face of each boundary element of a BC with `Thin Sheet Thickness`,
/// `thickness * C * SUM(E**2) * s` (both parts times `HarmPowerCoeff` for a
/// harmonic target), with `Thin Sheet Electric Conductivity` one when not
/// given. The total goes to `res: Thin sheet current power`.
///
/// As for the thin lines, `nd` and `np` are this solver's, so `E = -grad V`
/// without the `dA/dt` part. `GaussPoints(Element)` is the standard rule
/// while `EdgeElementInfo` takes the p-reference element: the weights of a
/// triangle then sum to its area over `2 sqrt(3)`, kept as Elmer has it.
fn thin_sheet_power(ctx: &mut SolverCtx<'_>, pvar: elmer_solver::VarId, edge: &Option<EdgeTarget>, vdofs: usize, harm_power: f64) -> Result<(), SolverError> {
    if flip_active(ctx, pvar) {
        return Err(unsupported("'Thin Sheet Thickness' with antiperiodic conforming dofs"));
    }
    let Some(edge) = edge else {
        return Err(unsupported("'Thin Sheet Thickness' with a nodal target"));
    };
    if ctx.solver_dofs().is_some() {
        return Err(unsupported("'Thin Sheet Thickness' with a CalcFields 'Element' definition"));
    }
    let target = ctx.sim.slots.iter().position(|s| s.variable == Some(pvar)).and_then(|ix| ctx.sim.slot_dofs(ix));
    let own = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.perm.clone());
    let pv = ctx.sim.vars.by_id(pvar);
    let mut total = 0.0;
    let mut slots = Vec::new();
    let nb = ctx.mesh.n_bulk();
    for i in nb..nb + ctx.mesh.n_boundary() {
        let b = ElemId(i as u32);
        let Some(bc) = ctx.bc_params(b) else { continue };
        let Some(thickness) = ctx.creal(bc, "thin sheet thickness")? else { continue };
        let cond = ctx.creal(bc, "thin sheet electric conductivity")?.unwrap_or(1.0);
        let el = ctx.mesh.element(b);
        match el.etype.0 {
            101 => continue,
            303 | 404 => {}
            t => return Err(unsupported(format!("'Thin Sheet Thickness' on boundary elements of type {t}"))),
        }
        // ActiveBoundaryElement(Face): the nodes of this solver.
        if own.as_ref().is_some_and(|p| el.nodes.iter().any(|&k| p.get(k as usize).is_none_or(|&s| s == NO_DOF))) {
            continue;
        }
        // `SOL(1:vDOFs,1:np)`: the nodal V, first in the target's layout.
        let n = el.nodes.len();
        match (&target, edge) {
            (Some(d), _) => d.element_slots(b, &mut slots),
            (None, EdgeTarget::Whitney(_, lay)) if lay.with_v => {
                slots.clear();
                slots.extend(el.nodes.iter().map(|&k| lay.node_slot[k as usize]));
                slots.resize(2 * n, 0);
            }
            (None, _) => slots.clear(),
        }
        if slots.len() < 2 * n {
            return Err(unsupported("'Thin Sheet Thickness' with a target without the nodal scalar potential"));
        }
        if slots[..n].contains(&NO_DOF) {
            continue;
        }
        let v: Vec<Vec<f64>> = (0..vdofs).map(|c| slots[..n].iter().map(|&s| pv.values[vdofs * s as usize + c]).collect()).collect();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = el.nodes.iter().map(|&k| ctx.node_gid(k) as i64).collect();
        total += if vdofs == 1 { 1.0 } else { harm_power } * sheet_face_power(el.etype, &xyz, &gindex, &v, thickness, cond)?;
    }
    // `ParallelReduction(Power) / NoSlices`.
    if ctx.comm.size() > 1 {
        let slices = ctx.simulation_params().integer("number of slices").unwrap_or(1).max(1) as f64;
        let mut x = [total];
        ctx.comm.sum_f64(&mut x);
        total = x[0] / slices;
    }
    let msg = format!(" Thin sheet current power (the Joule effect): {}", elmer_sparse::save::list_f64(total));
    ctx.info(CALLER, msg.trim_end(), 4);
    elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Thin sheet current power", total);
    Ok(())
}

/// CalcFields' `mu0` (`SAVE :: mu0 = 1.2566370614359173e-6_dp`, :626).
const MU0_CALCFIELDS: f64 = 1.2566370614359173e-6;

/// What the bulk loop of CalcFields leaves behind for its boundary loop:
/// `Wbase` of the last coil element, and the last active element, whose
/// `Indexes(1:eq_n)` and `CircEqVoltageFactor` the loop reads.
struct Stale<'a> {
    wbase: &'a [f64],
    element: Option<ElemId>,
}

/// CalcFields.F90:2279-2420 (`LayerBC`, 3D time-harmonic): over the mesh
/// face of each boundary element with a `Layer Electric Conductivity`
/// (`GetBoundaryFaceIndex`; `ActiveBoundaryElement` for the CalcFields
/// solver), at `GaussPoints(Face, EdgeBasis=.TRUE.)`, the face's E of a
/// circuit-driven BC (a massive coil): `E = (Omega A_im, -Omega A_re)` on
/// the face's edges less `localV grad Wbase`, where `localV` adds the
/// coil voltage times `CircEqVoltageFactor` at every point and `Wbase`,
/// `CircEqVoltageFactor` are what the bulk loop left (`Stale`). Then the
/// power `HarmPowerCoeff Re(1/Zs) |E|^2 s` (`Zs = (1+i)/(C delta)`, `delta
/// = SQRT(2/(C omega 4 pi 1e-7 mu_r))`), the nodal Joule heating load
/// `Basis(p) Coeff` added at the last bulk element's `Indexes(1:eq_n)` (the
/// face's are not set in 3D) when the field is nodal, and `Surface
/// Current` `s delta C Basis(p) (E_re +- E_im)/2` over the single
/// precision `SurfWeight`. Refused: a BC without a `Component` (the
/// nodal-potential E).
#[allow(clippy::too_many_arguments)]
fn layer_surface_3d(
    ctx: &mut SolverCtx<'_>,
    pvar: elmer_solver::VarId,
    omega: f64,
    harm_power: f64,
    lagrange: Option<&[f64]>,
    last: Stale<'_>,
    jh_nodal: bool,
    jh_load: Option<&mut Vec<f64>>,
) -> Result<f64, SolverError> {
    use elmer_itermethods::IterScalar;
    use num_complex::Complex64;
    if flip_active(ctx, pvar) {
        return Err(unsupported("layer conductivity with antiperiodic conforming dofs"));
    }
    let pix = ctx
        .sim
        .slots
        .iter()
        .position(|s| s.variable == Some(pvar))
        .ok_or_else(|| SolverError::fatal(CALLER, "the target solver has no slot"))?;
    if ctx.sim.slot_dofs(pix).is_none() {
        return Err(unsupported("3D layer conductivity of a target off the framework edge layout"));
    }
    // The last bulk element's `Indexes(1:eq_n)` (its nodes) and
    // `CircEqVoltageFactor`.
    let mut last_slots = Vec::new();
    let mut vf = 1.0;
    if let Some(e) = last.element {
        ctx.element_slots(e, &mut last_slots);
        if let Some(cp) = crate::circuits::component_params(ctx, e)? {
            vf = ctx.creal(cp, "circuit equation voltage factor")?.unwrap_or(1.0);
        }
    }
    let scd = ctx.sim.vars.id("surface current");
    let mut scd_values = scd.map(|v| vec![0.0; ctx.sim.vars.by_id(v).values.len()]);
    let mut surf_weight: Vec<f32> = match scd {
        Some(v) => vec![0.0; ctx.sim.vars.by_id(v).values.len() / 6],
        None => Vec::new(),
    };
    let own_perm = |n: u32| -> Option<usize> {
        let ix = ctx.sim.slots.iter().position(|s| s.id == ctx.solver_id())?;
        let p = ctx.sim.slots[ix].perm.as_ref()?;
        p.get(n as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize)
    };
    let mut total = 0.0;
    let mut load_add: Vec<(usize, f64)> = Vec::new();
    let mut bslots = Vec::new();
    let mut status = MetricStatus::default();
    let nb = ctx.mesh.n_bulk();
    for i in nb..nb + ctx.mesh.n_boundary() {
        let b = ElemId(i as u32);
        let Some(bc) = ctx.bc_params(b) else { continue };
        let el = ctx.mesh.element(b);
        let code = el.etype.0;
        match code / 100 {
            1 => continue,
            3 | 4 => {}
            _ => {
                if bc.get("layer electric conductivity").is_some() {
                    return Err(unsupported(format!("a 3D layer conductivity on element type {code}")));
                }
                continue;
            }
        }
        // ActiveBoundaryElement(Face) of the CalcFields solver (its nodes),
        // then `Layer Electric Conductivity` found.
        if el.nodes.iter().any(|&k| own_perm(k).is_none()) {
            continue;
        }
        let Some(c_ip) = ctx.creal(bc, "layer electric conductivity")? else { continue };
        let d = ctx.sim.slot_dofs(pix).expect("checked above");
        let Some((fnodes, fslots)) = crate::avharmonic::face_dofs(&*d, el.nodes, b, &mut bslots)? else {
            return Err(unsupported("a layer conductivity face outside the target's dofs"));
        };
        let mu_r = ctx.creal(bc, "layer relative permeability")?.unwrap_or(1.0);
        if bc.integer("component").is_none() {
            return Err(unsupported("a 3D layer conductivity without a circuit Component (the nodal-potential E)"));
        }
        let cp = crate::circuits::component_params(ctx, b)?
            .ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found"))?;
        let vvar = cp
            .integer("circuit voltage variable id")
            .map(|k| k as usize)
            .ok_or_else(|| SolverError::fatal(CALLER, "Circuit Voltage Variable Id not found!"))?;
        let l = lagrange.ok_or_else(|| SolverError::fatal(CALLER, "the Lagrange multiplier of the circuits not found"))?;
        let lv = |id: usize| -> Result<f64, SolverError> {
            l.get(id.wrapping_sub(1))
                .copied()
                .ok_or_else(|| SolverError::fatal(CALLER, format!("circuit variable {id} outside the Lagrange multiplier")))
        };
        let (v_re, v_im) = (lv(vvar)?, lv(vvar + 1)?);
        let n = fnodes.len();
        let np = n;
        let nd = fslots.len();
        let pv = ctx.sim.vars.by_id(pvar);
        let sol: [Vec<f64>; 2] = std::array::from_fn(|c| fslots.iter().map(|&s| pv.values[2 * s as usize + c]).collect());
        let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = fnodes.iter().map(|&k| k as i64 + 1).collect();
        let rule = crate::local::edge_rule(code).map_err(SolverError::from)?;
        let mut wbase = last.wbase.to_vec();
        wbase.resize(np.max(wbase.len()), 0.0);
        let mut force = vec![0.0; n];
        let mut local_v = [0.0f64; 2];
        for t in 0..rule.len() {
            let pt = crate::local::eval_point(code, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)
                .map_err(SolverError::from)?;
            let val = (2.0 / (c_ip * omega * 4.0 * std::f64::consts::PI * 1e-7 * mu_r)).sqrt();
            let zs = Complex64::new(1.0, 1.0).fortran_div(Complex64::new(c_ip * val, 0.0));
            // MATMUL(SOL(c,np+1:nd), WBasis(1:nd-np,:)).
            let edge_sum = |c: usize| -> [f64; 3] {
                let mut r = [0.0; 3];
                for (k, rk) in r.iter_mut().enumerate() {
                    for j in 0..nd - np {
                        *rk += sol[c][np + j] * pt.w[j][k];
                    }
                }
                r
            };
            let (s1, s0) = (edge_sum(1), edge_sum(0));
            let mut e1 = [0.0; 3];
            let mut e2 = [0.0; 3];
            for k in 0..3 {
                e1[k] = omega * s1[k];
                e2[k] = -omega * s0[k];
            }
            local_v[0] += v_re * vf;
            local_v[1] += v_im * vf;
            // MATMUL(Wbase(1:np), dBasisdx(1:np,:)).
            let mut gw = [0.0; 3];
            for (k, g) in gw.iter_mut().enumerate() {
                for j in 0..np {
                    *g += wbase[j] * pt.dbasis[j][k];
                }
            }
            for k in 0..3 {
                e1[k] -= local_v[0] * gw[k];
                e2[k] -= local_v[1] * gw[k];
            }
            let s = rule.s[t] * pt.det_j;
            let inv_zs = Complex64::new(1.0, 0.0).fortran_div(zs).re;
            let sq = |e: &[f64; 3]| {
                let mut acc = 0.0;
                for x in e {
                    acc += x * x;
                }
                acc
            };
            let coeff = harm_power * inv_zs * (sq(&e1) + sq(&e2)) * s;
            total += coeff;
            if jh_nodal {
                for p in 0..n {
                    force[p] += pt.basis[p] * coeff;
                }
            }
            if let Some(sv) = scd_values.as_mut() {
                for p in 0..n {
                    let k = own_perm(fnodes[p]).expect("an active face");
                    let w = s * val * c_ip * pt.basis[p];
                    for c in 0..3 {
                        sv[6 * k + c] += w * (e1[c] + e2[c]) / 2.0;
                        sv[6 * k + 3 + c] += w * (-e1[c] + e2[c]) / 2.0;
                    }
                    surf_weight[k] = (f64::from(surf_weight[k]) + s * pt.basis[p]) as f32;
                }
            }
        }
        // UpdateGlobalForce(GForce(:,jh_k), FORCE(1:eq_n,jh_k), ...,
        // Perm(Indexes(1:eq_n))): the last bulk element's slots.
        for (p, &r) in last_slots.iter().enumerate() {
            if r != NO_DOF {
                load_add.push((r as usize, force.get(p).copied().unwrap_or(0.0)));
            }
        }
    }
    if let Some(g) = jh_load {
        for (r, f) in load_add {
            g[r] += f;
        }
    }
    if let (Some(v), Some(mut sv)) = (scd, scd_values) {
        // SCD % Values(i::3*vdofs) / SurfWeight where SurfWeight > 0.
        for (k, &w) in surf_weight.iter().enumerate() {
            if w > 0.0 {
                for c in 0..6 {
                    sv[6 * k + c] /= f64::from(w);
                }
            }
        }
        let var = ctx.sim.vars.by_id_mut(v);
        var.values.copy_from_slice(&sv);
        var.values_changed = true;
    }
    Ok(total)
}

/// CalcFields.F90:2279-2400 (`LayerBC`, 2D time-harmonic): the Joule power
/// of the `Layer Electric Conductivity` boundaries, `HarmPowerCoeff *
/// REAL(1/Zs) * |E|^2` over each boundary element, with `E_z = omega
/// (A_im, -A_re)` plus `omega` times the boundary's Lagrange multipliers
/// when it has a `Flux Integral BC`, `Zs = (1+i)/(sigma delta)` and the
/// skin depth `delta = SQRT(2/(sigma omega 4 pi 1e-7 mu_r))`. The point's
/// power times `Basis(p)` goes to `jh_load`, the nodal Joule heating
/// column, at the boundary nodes (:2390, :2408-2413). Refused: a BC with a
/// `Component` (the 3D massive coil's E).
fn layer_surface_power(
    ctx: &SolverCtx<'_>,
    pvar: elmer_solver::VarId,
    psp: &ParamMap,
    omega: f64,
    harm_power: f64,
    axi: bool,
    mut jh_load: Option<&mut Vec<f64>>,
) -> Result<f64, SolverError> {
    if flip_active(ctx, pvar) {
        return Err(unsupported("layer conductivity with antiperiodic conforming dofs"));
    }
    use elmer_itermethods::IterScalar;
    use num_complex::Complex64;
    let model = &ctx.sim.model;
    // `MortarBCs(k) % rowoffset` of a Flux Integral BC: only the single
    // constraint block is placed here.
    let flux_bcs = model.boundary_conditions.iter().filter(|b| logical(b, "flux integral bc") == Some(true)).count();
    let other_constraints = model.boundary_conditions.iter().chain(&model.body_forces).any(|b| {
        logical(b, "integral bc") == Some(true) || b.get("mortar bc").is_some() || b.get("contact bc").is_some()
    }) || model.body_forces.iter().any(|b| logical(b, "flux integral bc") == Some(true));
    if flux_bcs > 1 || (flux_bcs == 1 && other_constraints) {
        return Err(unsupported("surface current power with several constraint blocks (MortarBCs rowoffset)"));
    }
    let lagrange = ctx.sim.vars.get(&crate::circuits::lagrange_multiplier_name(psp)).map(|v| v.values.to_vec());
    let pv = ctx.sim.vars.by_id(pvar);
    let mut own = Vec::new();
    let mut total = 0.0;
    let mut status = MetricStatus::default();
    let nb = ctx.mesh.n_bulk();
    for i in nb..nb + ctx.mesh.n_boundary() {
        let e = ElemId(i as u32);
        let Some(bc) = ctx.bc_params(e) else { continue };
        let el = ctx.mesh.element(e);
        // ActiveBoundaryElement: the potential is defined at its nodes.
        let slots: Option<Vec<usize>> = el.nodes.iter().map(|&k| pv.slot(k)).collect();
        let Some(slots) = slots else { continue };
        let Some(c_ip) = ctx.creal(bc, "layer electric conductivity")? else { continue };
        if bc.integer("component").is_some() {
            return Err(unsupported("a 2D 'Layer Electric Conductivity' boundary with a circuit 'Component'"));
        }
        let mu_r = ctx.creal(bc, "layer relative permeability")?.unwrap_or(1.0);
        ctx.element_slots(e, &mut own);
        let mut lm = [0.0f64; 2];
        if let Some(l) = &lagrange {
            if logical(bc, "flux integral bc") == Some(true) {
                lm = [l.first().copied().unwrap_or(0.0), l.get(1).copied().unwrap_or(0.0)];
            }
        }
        let etype = el.etype;
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let sol: [Vec<f64>; 2] = std::array::from_fn(|c| slots.iter().map(|&s| pv.values[2 * s + c]).collect());
        let def = elmer_fe::element_type(etype.0).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
        // EdgeElementGaussPoints(2): two points, whatever the element's order.
        let rule = elmer_fe::quadrature::gauss_points_1d(2).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
        for t in 0..rule.len() {
            let mut be = BasisEval::default();
            elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], 2, &mut status, &mut be)
                .map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?;
            let b = &be.basis[..n];
            let val = (2.0 / (c_ip * omega * 4.0 * std::f64::consts::PI * 1e-7 * mu_r)).sqrt();
            let zs = Complex64::new(1.0, 1.0).fortran_div(Complex64::new(c_ip * val, 0.0));
            let sum = |c: usize| {
                let mut acc = 0.0;
                for k in 0..n {
                    acc += sol[c][k] * b[k];
                }
                acc
            };
            let mut e1 = omega * sum(1);
            let mut e2 = -omega * sum(0);
            e1 += omega * lm[0];
            e2 += omega * lm[1];
            let mut s = rule.s[t] * be.det_j;
            if axi {
                let mut x = 0.0;
                for k in 0..n {
                    x += b[k] * xyz[k][0];
                }
                s *= x;
            }
            let inv_zs = Complex64::new(1.0, 0.0).fortran_div(zs).re;
            // SUM(E(1,:)**2) + SUM(E(2,:)**2), the x and y parts zero.
            let e1sq = (0.0 + 0.0) + e1 * e1;
            let e2sq = (0.0 + 0.0) + e2 * e2;
            let coeff = harm_power * inv_zs * (e1sq + e2sq) * s;
            total += coeff;
            if let Some(g) = jh_load.as_deref_mut() {
                for (&r, bp) in own.iter().zip(b) {
                    if r != NO_DOF {
                        g[r as usize] += bp * coeff;
                    }
                }
            }
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lu_matches_a_direct_solve() {
        // Column-major [[4, 1, 2], [1, 5, 3], [2, 3, 6]] and b = A [1, 2, 3].
        let a0 = [4.0, 1.0, 2.0, 1.0, 5.0, 3.0, 2.0, 3.0, 6.0];
        let mut a = a0;
        let mut piv = [0usize; 3];
        assert!(lu_decomp(&mut a, 3, &mut piv));
        let mut x = [12.0, 20.0, 26.0];
        lu_solve(3, &a, &mut x, &piv);
        for (xi, want) in x.iter().zip([1.0, 2.0, 3.0]) {
            assert!((xi - want).abs() < 1e-13, "{x:?}");
        }
    }

    #[test]
    fn a_thin_sheet_face_has_the_reference_weights_of_elmer() {
        // V = 2 x + 3 y + 5 z on faces of the plane z = 0: |E_t|^2 = 13.
        let v = |p: &[[f64; 3]]| vec![p.iter().map(|x| 2.0 * x[0] + 3.0 * x[1] + 5.0 * x[2]).collect::<Vec<f64>>()];
        let tri = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.5, 3.0, 0.0]];
        let p = sheet_face_power(elmer_core::ElementType(303), &tri, &[1, 2, 3], &v(&tri), 0.5, 4.0).unwrap();
        let want = 0.5 * 4.0 * 13.0 * 3.0 / (2.0 * 3.0f64.sqrt());
        assert!((p - want).abs() < 1e-12 * want, "{p} {want}");
        let quad = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.5, 3.0, 0.0], [0.0, 2.0, 0.0]];
        let p = sheet_face_power(elmer_core::ElementType(404), &quad, &[1, 2, 3, 4], &v(&quad), 0.5, 4.0).unwrap();
        let want = 0.5 * 4.0 * 13.0 * 5.5;
        assert!((p - want).abs() < 1e-12 * want, "{p} {want}");
    }

    #[test]
    fn target_follows_init0() {
        let mut s1 = ParamMap::new();
        s1.insert("Procedure", Value::Str("\"MagnetoDynamics2D\" \"MagnetoDynamics2DHarmonic\"".into()));
        let mut s2 = ParamMap::new();
        s2.insert("Procedure", Value::Str("\"MagnetoDynamics\" \"MagnetoDynamicsCalcFields\"".into()));
        let solvers = vec![s1, s2.clone()];
        assert_eq!(target(&solvers, &s2).unwrap(), Target { index: 1, vdofs: 2, hcurl: false });
    }
}
