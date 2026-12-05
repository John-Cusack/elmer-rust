//! `WhitneyAVHarmonicSolver`'s `DoSolve` (WhitneyAVHarmonicSolver.F90:400-790)
//! through the solver framework, for a model with coil `Component`s: the
//! elements are assembled with `DefaultUpdateEquations` into the
//! framework's `n:1 e:1` layout (each complex dof two interleaved rows),
//! so that the circuit matrix of `CircuitsAndDynamicsHarmonic`
//! (`slot.add_matrix`) is merged by `DefaultSolve` as Elmer's
//! `SolveWithLinearRestriction` does, the circuit preconditioner and the
//! Lagrange multiplier export included.
//!
//! `LocalMatrix` is [`crate::local::harmonic_bulk_matrix`] with the coil
//! terms ([`crate::local::CoilTerms`]): `ConstraintActive` from `Activate
//! Constraint` (off by default), no `<i omega C A, eta>` in a stranded
//! coil, the conductivity turned by `RotM` in a foil winding. Then
//! `DefaultDirichletBCs` (the `<re> {e}` / `<im> {e}` edge values on the
//! even / odd rows) and `ConstrainUnused` of the complex diagonal.
//!
//! Harmonic models without components keep the standalone solve of
//! [`crate::harmonic`].
//!
//! Refused: the boundary terms (`LocalMatrixBC`, air gap, skin and thin
//! sheet conditions), sources (`Current Density`, `Magnetization`,
//! `Electric Potential`, velocities) and with them `Fix Input Current
//! Density`, laminate stacks, H-B curves, complex or tensor material
//! values other than the conductivity, `Activate Constraint` (the
//! automatic electrode BC), the stranded `Homogenization Model`, nodal
//! Dirichlet values of the potential, nonlinear iterations, and the
//! options [`crate::steady::REFUSED_SOLVER_KEYS`] lists.

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{SolverCtx, SolverError};
use num_complex::Complex64;

use crate::case::has_prefix;
use crate::local::{self, BulkCoeffs, CoilTerms, HarmonicSources};
use crate::material::{const_real, reluctivity, PI};
use crate::steady::{inert, REFUSED_BC_PREFIXES, REFUSED_SOLVER_KEYS};

const CALLER: &str = "WhitneyAVHarmonicSolver";

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER} with coil components: {}", what.into()))
}

fn magneto(e: crate::error::MagnetoError) -> SolverError {
    e.into()
}

/// Whether the framework path takes the solve: a model with components.
pub fn applies(ctx: &SolverCtx<'_>) -> bool {
    !ctx.sim.model.components.is_empty()
}

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    for k in REFUSED_SOLVER_KEYS.iter().chain(&["h-b curve variable", "use lagrange gauge", "fix input current density"]) {
        match sp.get(k) {
            None | Some(elmer_core::Value::Logical(false)) => {}
            Some(v) if inert(k, v) => {}
            Some(_) => return Err(unsupported(format!("option '{k}'"))),
        }
    }
    let element = sp.string("element").map(|e| e.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase());
    if element.is_some_and(|e| e != "n:1 e:1") {
        return Err(unsupported("an explicit 'Element' definition"));
    }
    if sp.logical("linear system complex") == Some(false) {
        return Err(unsupported("Linear System Complex = False"));
    }
    if sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() != Some("iterative") {
        // A direct solve defaults to the tree gauge (:679).
        return Err(unsupported("a non-iterative linear solver"));
    }
    if sp.integer("nonlinear system max iterations").unwrap_or(1) > 1 {
        return Err(unsupported("nonlinear iterations"));
    }
    let model = &ctx.sim.model;
    for bf in &model.body_forces {
        for k in ["current density", "magnetization", "electric potential", "angular velocity", "lorentz velocity"] {
            if has_prefix(bf, k) {
                return Err(unsupported(format!("body force '{k}'")));
            }
        }
    }
    for m in &model.materials {
        for k in ["magnetization", "h-b curve", "reluctivity function", "laminate stack model", "electric permittivity"] {
            if has_prefix(m, k) {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
        if m.0.keys().any(|k| k.ends_with(" im") || k.contains(" im ")) {
            return Err(unsupported("complex material values"));
        }
    }
    let (re, im) = crate::harmonic::components(sp).map_err(magneto)?;
    for bc in &model.boundary_conditions {
        for k in REFUSED_BC_PREFIXES.iter().chain(&[
            "layer electric conductivity",
            "component",
            "magnetic field strength",
            "electric current density",
            "electric flux",
            "electric transfer coefficient",
            "magnetic transfer coefficient",
            "air gap length",
            "thin sheet thickness",
        ]) {
            if has_prefix(bc, k) {
                return Err(unsupported(format!("boundary condition '{k}'")));
            }
        }
        for name in [&re, &im] {
            if bc.get(name).is_some() || bc.get(&format!("{name} condition")).is_some() {
                return Err(unsupported(format!("a nodal Dirichlet value '{name}'")));
            }
        }
    }
    for cp in &model.components {
        let ct = cp.string("coil type").map(elmer_core::normalize_key).unwrap_or_default();
        if cp.logical("activate constraint") == Some(true) {
            return Err(unsupported("'Activate Constraint' (the automatic electrode BC)"));
        }
        if ct == "stranded" && cp.logical("homogenization model") == Some(true) {
            return Err(unsupported("the stranded Homogenization Model"));
        }
    }
    Ok(())
}

/// `GetAngularFrequency(UElement=Element)` (`ListGetAngularFrequency`,
/// Lists.F90:10543): `Frequency` (times 2 pi) or `Angular Frequency` of
/// the body's equation, its material, the simulation, the solver.
fn angular_frequency(ctx: &SolverCtx<'_>, e: ElemId) -> Result<f64, SolverError> {
    let bp = ctx.body_params(e);
    let lists = [
        bp.as_ref().and_then(|b| b.equation),
        bp.as_ref().and_then(|b| b.material),
        Some(ctx.simulation_params()),
        Some(ctx.params()),
    ];
    for p in lists.into_iter().flatten() {
        if let Some(f) = const_real(p, "frequency").map_err(magneto)? {
            return Ok(2.0 * PI * f);
        }
        if let Some(w) = const_real(p, "angular frequency").map_err(magneto)? {
            return Ok(w);
        }
    }
    Err(SolverError::fatal(CALLER, "Harmonic solution requires frequency!"))
}

/// `(CoilType, ConstraintActive, RotM)` of a component's element.
pub(crate) type ElementCoil = (String, bool, Option<Vec<[[f64; 3]; 3]>>);

/// The coil of an element (:472-499).
pub(crate) fn element_coil(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<ElementCoil>, SolverError> {
    let Some(cp) = crate::circuits::component_params(ctx, e)? else { return Ok(None) };
    let constraint = cp.logical("activate constraint").unwrap_or(false);
    let Some(ct) = cp.string("coil type").map(elmer_core::normalize_key) else {
        return Ok(Some((String::new(), constraint, None)));
    };
    let rotm = match ct.as_str() {
        "stranded" | "massive" => None,
        "foil winding" => Some(crate::wsolve::element_rotm(ctx, e, cp)?),
        _ => return Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
    };
    Ok(Some((ct, constraint, rotm)))
}

/// One `DoSolve`.
pub fn solve(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let sp = ctx.params().clone();
    check(ctx, &sp)?;
    if ctx.mesh.dim() != 3 {
        return Err(SolverError::fatal(CALLER, "Solver requires 3D mesh!"));
    }
    if ctx.solver_dofs().is_none() {
        return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
    }
    let (name_re, name_im) = crate::harmonic::components(&sp).map_err(magneto)?;
    // AddComponentsToBodyLists ran in the circuit solver; GetComponentParams
    // reads the bodies' `Component`.
    crate::circuits::add_components_to_body_lists(ctx)?;
    let constants = ctx.sim.model.constants.clone();
    let nbulk = ctx.mesh.n_bulk();
    let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
    let mut slots = Vec::new();
    let mut local = LocalSystem::zeros(0);
    ctx.default_initialize()?;
    for &e in &active {
        ctx.element_slots(e, &mut slots);
        if slots.contains(&NO_DOF) {
            return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
        }
        let el = ctx.mesh.element(e);
        let code = el.etype.0;
        let nn = el.nodes.len();
        let ne = crate::topology::edge_map(code / 100).len();
        if slots.len() != nn + ne {
            return Err(unsupported(format!("an element of {} DOFs, not n:1 e:1", slots.len())));
        }
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
        let material = ctx
            .body_params(e)
            .and_then(|b| b.material)
            .ok_or_else(|| SolverError::fatal(CALLER, "an element without a material"))?;
        let nu = reluctivity(material, &constants).map_err(magneto)?;
        let coil = element_coil(ctx, e)?;
        let coil_type = coil.as_ref().map(|c| c.0.as_str()).filter(|t| !t.is_empty());
        let sigma = crate::wsolve::conductivity_tensor(ctx, e, false, coil_type)?;
        let omega = angular_frequency(ctx, e)?;
        let co = BulkCoeffs { nu: vec![nu; nn], sigma, load: vec![[0.0; 7]; nn] };
        let src = HarmonicSources {
            coil: coil.as_ref().map(|(ct, constraint, rotm)| CoilTerms {
                constraint_active: *constraint,
                stranded: ct == "stranded",
                rotm: rotm.as_deref(),
            }),
            ..Default::default()
        };
        let h = local::harmonic_bulk_matrix(code, &xyz, &gindex, nn, &co, None, &src).map_err(magneto)?;
        // STIFF = -omega^2 MASS + i omega DAMP + STIFF, MASS = 0.
        let stiff: Vec<Complex64> = h
            .loc
            .stiff
            .iter()
            .zip(&h.damp)
            .zip(&h.stiff_im)
            .map(|((&k, &d), &ki)| Complex64::new(k, omega * d + ki))
            .collect();
        let force: Vec<Complex64> = h.loc.force.iter().zip(&h.force_im).map(|(&f, &fi)| Complex64::new(f, fi)).collect();
        crate::mgdyn2d::interleave(&stiff, &force, slots.len(), &mut local);
        ctx.default_update(&local, e)?;
    }
    ctx.default_finish_bulk_assembly()?;
    // The boundary loop adds nothing without its keywords (refused above).
    ctx.default_finish_boundary_assembly()?;
    // DefaultDirichletBCs: `<re> {e}` on the even rows, `<im> {e}` on the
    // odd ones.
    let mut fixed: Vec<(u32, f64)> = Vec::new();
    for (k, name) in [(0, &name_re), (1, &name_im)] {
        let var = elmer_core::normalize_key(name);
        let f = crate::piola::edge_dirichlet(ctx, &var, 0, &|p| ctx.mesh.element(p).nodes.len())?;
        fixed.extend(f.into_iter().map(|(s, v)| (2 * s + k, v)));
    }
    ctx.default_dirichlet_after(&fixed)?;
    constrain_unused(ctx)?;
    ctx.default_solve()?;
    Ok(())
}

/// `ConstrainUnused` (:795-840): a dof whose complex diagonal
/// `(A(2j-1,2j-1), -A(2j-1,2j))` is zero gets identity rows, zero
/// right-hand sides and `ConstrainedDOF`.
fn constrain_unused(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
    let a = &mut sys.matrix;
    let diag = a.diag.clone().ok_or_else(|| SolverError::fatal(CALLER, "matrix without a diagonal"))?;
    let mut rows = Vec::new();
    for r in (0..a.nrows).step_by(2) {
        let d = diag[r];
        let re = a.values[d];
        let im = if d + 1 < a.row_ptr[r + 1] { -a.values[d + 1] } else { 0.0 };
        if Complex64::new(re, im).norm() == 0.0 {
            for k in [r, r + 1] {
                a.values[a.row_ptr[k]..a.row_ptr[k + 1]].fill(0.0);
                a.values[diag[k]] = 1.0;
                sys.rhs[k] = 0.0;
                rows.push(k as u32);
            }
        }
    }
    ctx.mark_constrained(&rows);
    Ok(())
}
