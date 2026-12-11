//! `Harmonic Analysis` (SolveCore.F90:1408, `SolveHarmonicSystem` at
//! SolveCore.F90:4650): the assembled stiffness `K`, mass `M` (and
//! damping `D`) of a solver become, at `omega = 2 pi Frequency`, the real
//! doubled system
//!
//! ```text
//! [ K - w^2 M   -w D      ] [Re u]   [RHS   ]
//! [ w D          K - w^2 M] [Im u] = [RHS_im]
//! ```
//!
//! interleaved per dof (the `CreateMatrix(..., 2 DOFs)` pattern). Its
//! Dirichlet rows are `<component>` and `<component> im` (a missing one of
//! the pair is zero); it is solved with the solver's own linear system
//! settings and the solution is kept as `EigenVectors(1, :)`; the
//! variable's values are left alone (`SolveSystem` returns before its
//! `ComputeChange`).
//!
//! Refused: frequency sweeps (`Harmonic System Values` > 1), a damping
//! matrix, `<component> im` Dirichlet values and parallel runs.

use num_complex::Complex64;

use elmer_core::{CsrMatrix, ParamMap, Params};

use crate::error::SolverError;
use crate::sim::LinearSystem;
use crate::solver::SolverCtx;

const CALLER: &str = "SolveHarmonicSystem";

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("Harmonic Analysis: {}", what.into()))
}

/// Whether this visit's solve is a harmonic one (`HarmonicAnalysis` of
/// `SolveSystem`).
pub(crate) fn active(ctx: &SolverCtx<'_>) -> bool {
    ctx.nof_eigen() > 0 && ctx.params().logical("harmonic analysis") == Some(true) && ctx.params().logical("eigen analysis") != Some(true)
}

/// The doubled pattern of `g`: each entry becomes a 2x2 block.
fn doubled(g: &CsrMatrix<f64>, kmw: impl Fn(usize) -> f64) -> CsrMatrix<f64> {
    let n = g.nrows;
    let mut row_ptr = Vec::with_capacity(2 * n + 1);
    let mut col_idx = Vec::with_capacity(4 * g.values.len());
    let mut values = Vec::with_capacity(4 * g.values.len());
    let mut diag = Vec::with_capacity(2 * n);
    row_ptr.push(0);
    for k in 0..n {
        for part in 0..2 {
            let (start, end) = (g.row_ptr[k], g.row_ptr[k + 1]);
            for (j, &cj) in (start..end).zip(&g.col_idx[start..end]) {
                let c = cj as usize;
                let v = kmw(j);
                // (re, re) / (re, im) on the first row, (im, re) / (im, im)
                // on the second; no damping, so the off blocks are zero.
                for q in 0..2 {
                    let col = 2 * c + q;
                    if col == 2 * k + part {
                        diag.push(col_idx.len());
                    }
                    col_idx.push(col as u32);
                    values.push(if q == part { v } else { 0.0 });
                }
            }
            row_ptr.push(col_idx.len());
        }
    }
    CsrMatrix { nrows: 2 * n, ncols: 2 * n, row_ptr, col_idx, values, diag: (diag.len() == 2 * n).then_some(diag) }
}

/// `ListGetAngularFrequency(Solver % Values, Found)` (Lists.F90:10543):
/// `Frequency` (times 2 pi), else `Angular Frequency`, from the solver, the
/// simulation, then the equation and the material of the solver's first
/// active element. (Its `CurrentModel % Solver % Values` is the solver's.)
fn angular_frequency(ctx: &SolverCtx<'_>, solver: &ParamMap) -> Result<Option<f64>, SolverError> {
    let first = ctx.active_elements().next().and_then(|e| ctx.body_params(e));
    let sections = [
        Some(solver),
        Some(ctx.simulation_params()),
        first.as_ref().and_then(|b| b.equation),
        first.as_ref().and_then(|b| b.material),
    ];
    for s in sections.into_iter().flatten() {
        if let Some(f) = ctx.creal(s, "frequency")? {
            return Ok(Some(2.0 * std::f64::consts::PI * f));
        }
        if let Some(w) = ctx.creal(s, "angular frequency")? {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

/// `ChangeToHarmonicSystem(Solver)` (SolveCore.F90:4811) with `Harmonic
/// Mode Real`: `A = A - omega**2 M` on the real system, then
/// EnforceDirichletConditions again; the solve stays real.
pub(crate) fn harmonic_mode_real(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "ChangeToHarmonicSystem";
    let p = ctx.params().clone();
    if p.logical("harmonic mode real") != Some(true) {
        return Err(SolverError::Unsupported("Harmonic Mode other than Harmonic Mode Real".into()));
    }
    if ctx.comm.size() > 1 {
        return Err(SolverError::Unsupported("Harmonic Mode Real in parallel".into()));
    }
    ctx.info(CALLER, "Changing the real transient system to harmonic one!", 6);
    let omega = angular_frequency(ctx, &p)?
        .ok_or_else(|| SolverError::fatal(CALLER, "> Frequency < must be given for harmonic analysis."))?;
    let frequency = omega / (2.0 * std::f64::consts::PI);
    ctx.info(CALLER, &format!("Frequency value: {}", crate::fortran_fmt::es(frequency, 12, 3)), 5);
    let omega = 2.0 * std::f64::consts::PI * frequency;
    crate::results::add_result(&mut ctx.sim.model.simulation, "res: frequency", frequency);
    ctx.info(CALLER, "Enforcing harmonic system to be real valued", 8);
    let fixed = ctx.dirichlet_values()?;
    let ix = ctx.slot;
    let sim = &mut *ctx.sim;
    let slot = &mut sim.slots[ix];
    let sys = slot.system.as_mut().ok_or_else(|| SolverError::fatal(CALLER, "no assembled system"))?;
    let mass = sys.mass.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "Harmonic system requires mass!"))?;
    let w2 = omega * omega;
    for (v, m) in sys.matrix.values.iter_mut().zip(&mass.values) {
        *v -= w2 * m;
    }
    let backend = sim.backends.assembly.as_ref().ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
    // The solver's own matrix, with its `A % COMPLEX`.
    let dp = crate::assembly::with_matrix_complex(&slot.params, slot.matrix_complex);
    backend.try_apply_dirichlet(&mut sys.matrix, &mut sys.rhs, &fixed, &dp)?;
    Ok(())
}

/// The harmonic system ChangeToHarmonicSystem puts in place of a solver's
/// real one (`Solver % Matrix => Aharm`, `Solver % Variable => HarmVar`).
#[derive(Clone, Debug)]
pub(crate) struct HarmonicSystem {
    pub system: LinearSystem,
    pub info: HarmonicInfo,
}

/// What a [`HarmonicSystem`] is besides its matrix and right-hand side.
#[derive(Clone, Debug)]
pub(crate) struct HarmonicInfo {
    /// Twice the dofs of the solver's variable: real and imaginary
    /// components interleaved (`HarmVar % Dofs`).
    pub dofs: usize,
    /// `Aharm % COMPLEX`.
    pub complex: bool,
    /// `Aharm`'s Dirichlet rows and values (`ConstrainedDOF`).
    pub fixed: Vec<(u32, f64)>,
}

/// The name of the imaginary part's variable (not parsed names).
fn im_name(name: &str) -> String {
    format!("{name} im")
}

/// `ChangeToHarmonicSystem(Solver)` (SolveCore.F90:4811-5169) outside an
/// eigen analysis: the real system's rows interleaved with their imaginary
/// twins. With `Time Derivative Order` 2 each entry is `K - omega**2 M` on
/// both parts and `-/+ omega D` between them (zero without DampValues);
/// first order, `K` and `-/+ omega M`. The Dirichlet dofs of the real parts
/// get zero imaginary twins. `Linear System Complex` defaults to true.
fn change_to_harmonic(ctx: &mut SolverCtx<'_>) -> Result<HarmonicSystem, SolverError> {
    const CALLER: &str = "ChangeToHarmonicSystem";
    let (comm, ix) = (ctx.comm, ctx.slot);
    if comm.size() > 1 {
        return Err(SolverError::Unsupported("Harmonic Mode in parallel".into()));
    }
    let p = ctx.params().clone();
    ctx.info(CALLER, "Changing the real transient system to harmonic one!", 6);
    let omega = angular_frequency(ctx, &p)?
        .ok_or_else(|| SolverError::fatal(CALLER, "> Frequency < must be given for harmonic analysis."))?;
    let frequency = omega / (2.0 * std::f64::consts::PI);
    ctx.info(CALLER, &format!("Frequency value: {}", crate::fortran_fmt::es(frequency, 12, 3)), 5);
    let omega = 2.0 * std::f64::consts::PI * frequency;
    crate::results::add_result(&mut ctx.sim.model.simulation, "res: frequency", frequency);
    let time_order = (ctx.sim.slots[ix].time_order as i32).max(p.integer("time derivative order").unwrap_or(0));

    let id = ctx.sim.slots[ix].variable.ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let comps = ctx.sim.vars.component_names(id);
    let vname = ctx.sim.vars.by_id(id).name.clone();
    let dofs = ctx.sim.vars.by_id(id).dofs;
    if vname.contains('[') {
        return Err(SolverError::Unsupported("Harmonic Mode of a variable with named components (Imaginary Variable)".into()));
    }
    let names: Vec<String> = if dofs == 1 {
        vec![vname.clone()]
    } else {
        (0..dofs).map(|k| comps.get(k).cloned().unwrap_or_else(|| format!("{vname} {}", k + 1))).collect()
    };
    for bc in &ctx.sim.model.boundary_conditions {
        if names.iter().any(|n| bc.get(&format!("{n} im")).is_some()) {
            return Err(SolverError::Unsupported("Harmonic Mode with Dirichlet values of the imaginary part".into()));
        }
    }
    let fixed = ctx.dirichlet_values()?;
    let fixed2: Vec<(u32, f64)> = fixed.iter().flat_map(|&(r, v)| [(2 * r, v), (2 * r + 1, 0.0)]).collect();

    let sim = &mut *ctx.sim;
    let slot = &mut sim.slots[ix];
    let sys = slot.system.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no assembled system"))?;
    let g = &sys.matrix;
    let mass = sys.mass.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "We do not have mass matrix values!"))?;
    let damp = sys.damp.as_ref();
    let diagonal = if time_order == 2 {
        let d = p.logical("harmonic mode block diagonal").unwrap_or(damp.is_none());
        if d && damp.is_some() {
            return Err(SolverError::fatal(CALLER, "Damping matrix cannot be block diagonal!"));
        }
        d
    } else {
        false
    };
    if diagonal {
        return Err(SolverError::Unsupported("Harmonic Mode of a block diagonal (undamped) system".into()));
    }
    let complex = p.logical("linear system complex").unwrap_or(!diagonal);
    // `Aharm % COMPLEX` is set when the child matrix is created
    // (SolveCore.F90:4930-4931), so EnforceDirichletConditions scales by
    // the complex diagonal from the first solve on. `Linear System Skip
    // Complex` would clear it in SolveLinearSystem for the next visit.
    if p.logical("linear system skip complex") == Some(true) {
        return Err(SolverError::Unsupported("Harmonic Mode with Linear System Skip Complex".into()));
    }
    let w2 = omega * omega;
    let mut a = doubled_coupled(
        g,
        |j| if time_order == 2 { g.values[j] - w2 * mass.values[j] } else { g.values[j] },
        |j| {
            if time_order == 2 {
                damp.map(|d| d.values[j] * omega)
            } else {
                Some(mass.values[j] * omega)
            }
        },
    );
    let n = g.nrows;
    let mut b = vec![0.0f64; 2 * n];
    for k in 0..n {
        b[2 * k] = sys.rhs[k];
    }
    if !fixed2.is_empty() {
        let backend = sim.backends.assembly.as_ref().ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
        let dp = crate::assembly::with_matrix_complex(&slot.params, complex);
        backend.try_apply_dirichlet(&mut a, &mut b, &fixed2, &dp)?;
    }
    Ok(HarmonicSystem { system: LinearSystem { matrix: a, rhs: b, mass: None, damp: None }, info: HarmonicInfo { dofs: 2 * dofs, complex, fixed: fixed2 } })
}

/// `HarmVar % Values` of `n` complex dofs: the real parts are the
/// variable's values, the imaginary ones `<name> im`'s.
pub(crate) fn harmonic_values(vars: &crate::variable::VariableStore, id: crate::VarId, n: usize) -> Vec<f64> {
    let mut x = vec![0.0f64; 2 * n];
    let var = vars.by_id(id);
    for k in 0..n.min(var.values.len()) {
        x[2 * k] = var.values[k];
    }
    if let Some(iv) = vars.get(&im_name(&var.name)) {
        for k in 0..n.min(iv.values.len()) {
            x[2 * k + 1] = iv.values[k];
        }
    }
    x
}

/// `<name> im` of the variable `id`, made of zeros when missing.
fn imaginary_variable(vars: &mut crate::variable::VariableStore, id: crate::VarId) -> Result<crate::VarId, SolverError> {
    let var = vars.by_id(id);
    let name = im_name(&var.name);
    if let Some(im) = vars.id(&name) {
        return Ok(im);
    }
    let (dofs, perm, len) = (var.dofs, var.perm.clone(), var.values.len());
    vars.add(crate::Variable::new(&name, elmer_core::FieldKind::Nodal, dofs, perm, vec![0.0; len]))
}

/// The harmonic solution `x` as `HarmVar % Values`: the real parts go to
/// the variable, the imaginary ones to `<name> im`, made when missing.
pub(crate) fn store_harmonic_values(vars: &mut crate::variable::VariableStore, id: crate::VarId, x: &[f64]) -> Result<(), SolverError> {
    let var = vars.by_id_mut(id);
    for (v, z) in var.values.iter_mut().zip(x.as_chunks::<2>().0) {
        *v = z[0];
    }
    var.values_changed = true;
    let im_id = imaginary_variable(vars, id)?;
    let iv = vars.by_id_mut(im_id);
    for (v, z) in iv.values.iter_mut().zip(x.as_chunks::<2>().0) {
        *v = z[1];
    }
    iv.values_changed = true;
    Ok(())
}

/// DefaultSolve's `Harmonic Mode` with `Linear System Solver Disabled`
/// (DefUtils.F90:4535-4548): the harmonic system stays in place of the real
/// one until the solver's next DefaultStart or DefaultInitialize, for the
/// block solve of another solver ([`crate::block_mode`]).
pub(crate) fn harmonic_mode_disabled(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let h = change_to_harmonic(ctx)?;
    let ix = ctx.slot;
    let id = ctx.sim.slots[ix].variable.expect("checked by change_to_harmonic");
    // The imaginary field is there from here on.
    imaginary_variable(&mut ctx.sim.vars, id)?;
    ctx.sim.slots[ix].harmonic = Some(h);
    Ok(())
}

/// DefaultSolve with `Harmonic Mode` outside an eigen analysis:
/// [`change_to_harmonic`], `SolveSystem` on the harmonic system, then the
/// change back.
pub(crate) fn harmonic_mode(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    const CALLER: &str = "ChangeToHarmonicSystem";
    let h = change_to_harmonic(ctx)?;
    let (log, comm, ix, mesh) = (ctx.log, ctx.comm, ctx.slot, ctx.mesh);
    let HarmonicSystem { system: LinearSystem { matrix: mut a, rhs: mut b, .. }, info: HarmonicInfo { dofs, complex, .. } } = h;
    let n = a.nrows / 2;
    let sim = &mut *ctx.sim;
    let id = sim.slots[ix].variable.expect("checked by change_to_harmonic");
    // The harmonic variable's values are the initial guess.
    let mut x = harmonic_values(&sim.vars, id, n);
    let slot = &mut sim.slots[ix];
    if crate::block_mode::active(&slot.params) {
        // SolveSystem's BlockMode on the harmonic system (SolveCore.F90:3242).
        if slot.params.get("block solvers").is_some() {
            return Err(SolverError::Unsupported("Harmonic Mode with Block Solvers".into()));
        }
        crate::block_own::solve_harmonic(sim, ix, mesh, &a, &b, &mut x, dofs, complex, log, comm)?;
        crate::block_own::mark_block_matrix(sim, ix);
    } else {
        let mut cp = slot.params.clone();
        cp.insert("Linear System Complex", elmer_core::Value::Logical(complex));
        let converged = crate::solver::solve_other_matrix(&sim.backends.linear, &sim.model.simulation, &cp, &mut a, &mut b, &mut x, None, log, comm)?;
        if !converged && slot.params.logical("linear system abort not converged").unwrap_or(true) {
            return Err(SolverError::fatal("SolveLinearSystem", "Failed convergence tolerances."));
        }
    }
    let slot = &mut sim.slots[ix];
    let spec = crate::norm::NormSpec::from_params(&slot.params, dofs);
    let norm = crate::norm::compute_norm(&spec, &x, 2 * n, comm);
    store_harmonic_values(&mut sim.vars, id, &x)?;
    log.info(CALLER, "Changing the harmonic results back to real system!", 6);
    sim.vars.by_id_mut(id).conv.norm = norm;
    Ok(norm)
}

/// [`doubled`] with the real-imaginary coupling of
/// ChangeToHarmonicSystem: `(re, im) = -off`, `(im, re) = off`, zero where
/// `off` is `None` (no DampValues).
fn doubled_coupled(g: &CsrMatrix<f64>, val: impl Fn(usize) -> f64, off: impl Fn(usize) -> Option<f64>) -> CsrMatrix<f64> {
    let mut a = doubled(g, &val);
    let n = g.nrows;
    for k in 0..n {
        for part in 0..2 {
            let row = 2 * k + part;
            let mut at = a.row_ptr[row];
            for j in g.row_ptr[k]..g.row_ptr[k + 1] {
                if let Some(o) = off(j) {
                    if part == 0 {
                        a.values[at + 1] = -o;
                    } else {
                        a.values[at] = o;
                    }
                }
                at += 2;
            }
        }
    }
    a
}

pub(crate) fn solve(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    let (log, comm, ix) = (ctx.log, ctx.comm, ctx.slot);
    if comm.size() > 1 {
        return Err(unsupported("parallel runs"));
    }
    let p = ctx.params().clone();
    if p.integer("harmonic system values").is_some_and(|n| n > 1) {
        return Err(unsupported("frequency sweeps (Harmonic System Values > 1)"));
    }
    let omega = angular_frequency(ctx, &p)?
        .ok_or_else(|| SolverError::fatal(CALLER, "> Frequency < must be given for harmonic analysis."))?;
    // `Frequency = ListGetAngularFrequency / (2 PI)`, then `omega = 2 PI
    // Frequency`.
    let frequency = omega / (2.0 * std::f64::consts::PI);
    let omega = 2.0 * std::f64::consts::PI * frequency;
    log.info(CALLER, "Solving initially transient style system as harmonic one", 5);
    log.info(CALLER, &format!("Frequency value: {}", crate::fortran_fmt::es(frequency, 12, 3)), 4);

    // The Dirichlet rows of the real parts; the imaginary parts are zero.
    let id = ctx.sim.slots[ix].variable.ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let comps = ctx.sim.vars.component_names(id);
    let vname = ctx.sim.vars.by_id(id).name.clone();
    let dofs = ctx.sim.vars.by_id(id).dofs;
    let names: Vec<String> = if dofs == 1 { vec![vname.clone()] } else { (0..dofs).map(|k| comps.get(k).cloned().unwrap_or_else(|| format!("{vname} {}", k + 1))).collect() };
    for bc in &ctx.sim.model.boundary_conditions {
        if names.iter().any(|n| bc.get(&format!("{n} im")).is_some()) {
            return Err(unsupported("Dirichlet values of the imaginary part (<component> im)"));
        }
    }
    let fixed = ctx.dirichlet_values()?;
    let fixed2: Vec<(u32, f64)> = fixed.iter().flat_map(|&(r, v)| [(2 * r, v), (2 * r + 1, 0.0)]).collect();

    let sim = &mut *ctx.sim;
    let slot = &mut sim.slots[ix];
    let sys = slot.system.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no assembled system"))?;
    if sys.damp.is_some() {
        return Err(unsupported("a damping matrix"));
    }
    let g = &sys.matrix;
    let mass = sys.mass.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no mass matrix (DefaultUpdateMass)"))?;
    let w2 = omega * omega;
    let mut a = doubled(g, |j| g.values[j] - w2 * mass.values[j]);
    let n = g.nrows;
    let mut b = vec![0.0f64; 2 * n];
    for k in 0..n {
        b[2 * k] = sys.rhs[k];
        // `RHS_im`: the solvers that get here assemble no imaginary load.
    }
    let backend = sim.backends.assembly.as_ref().ok_or_else(|| SolverError::NotWired("assembly backend (elmer-assembly)".into()))?;
    // `A % COMPLEX = .TRUE.` when the harmonic matrix is created
    // (SolveCore.F90:4693), before EnforceDirichletConditions (:4786) of
    // its one frequency.
    let dp = crate::assembly::with_matrix_complex(&slot.params, true);
    backend.try_apply_dirichlet(&mut a, &mut b, &fixed2, &dp)?;
    let mut x = vec![0.0f64; 2 * n];
    // `A % COMPLEX = .TRUE.`: SolveLinearSystem solves it as the complex
    // system it interleaves.
    let mut cp = slot.params.clone();
    cp.insert("Linear System Complex", elmer_core::Value::Logical(true));
    let converged = crate::solver::solve_other_matrix(
        &sim.backends.linear,
        &sim.model.simulation,
        &cp,
        &mut a,
        &mut b,
        &mut x,
        None,
        log,
        comm,
    )?;
    if !converged && slot.params.logical("linear system abort not converged").unwrap_or(true) {
        return Err(SolverError::fatal("SolveLinearSystem", "Failed convergence tolerances."));
    }
    let spec = crate::norm::NormSpec::from_params(&slot.params, 2 * dofs);
    let norm = crate::norm::compute_norm(&spec, &x, 2 * n, comm);
    let var = sim.vars.by_id_mut(id);
    let mut vec = vec![Complex64::new(0.0, 0.0); var.values.len()];
    for (j, z) in vec.iter_mut().enumerate().take(n) {
        *z = Complex64::new(x[2 * j], x[2 * j + 1]);
    }
    var.eigen_values = vec![Complex64::new(0.0, 0.0)];
    var.eigen_vectors = vec![vec];
    var.conv.norm = norm;
    Ok(norm)
}
