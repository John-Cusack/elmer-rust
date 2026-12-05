//! `Constraint Modes Analysis` on boundary conditions: every dof of a
//! boundary with `Constraint Modes <var> = True` (or `Constraint Modes`) is
//! a mode (`SetConstraintModesBoundaries`, BoundaryConditionUtils.F90:2765):
//! all of them are held at zero, and the linear system is solved once per
//! mode with that dof at one (with `Constraint Modes Lumped`, a mode per
//! boundary and component, all its dofs at one) (`ConstraintModesDriver` around
//! `SolveLinearSystem`, SolveCore.F90:3215-3290, 3995-4290), each solve with
//! its own nonlinear change. `Constraint Mode <var> = Integer k` numbers a
//! boundary (0 is the ground, held at zero).
//!
//! With `Constraint Modes Fluxes` each mode's fluxes `A_bulk x` summed over
//! the mode dofs make a row of the lumped matrix (`ConstraintModesFluxes`,
//! `StoreLumpedFluxes`), printed after the last mode (`FinalizeLumpedMatrix`,
//! SolveCore.F90:3526-3840), optionally symmetrised, its norm optionally
//! stored as `res: <var> lumped matrix norm` and its entries as `res: CMF i
//! j`.
//!
//! With `Constraint Modes Analysis Frozen` the solve is the standard one
//! and, from `DefaultFinish`, the linearized modes of the frozen state are
//! solved with `Constraint Modes Rhs` loads (the mode direction times the
//! boundary's basis integrals), one per boundary with a `Constraint Mode
//! Direction` (`SingleMode`).
//!
//! With `Constraint Modes Rhs` the modes are loads instead: mode `m` puts
//! its weights on its dofs' right-hand side (SolveCore.F90:4166-4171).
//! `Constraint Modes Linkage` sums the potential over the boundary elements
//! of each mode (`ConstraintModesLinkage`, 2-D only). A complex system
//! (`Linear System Complex`, lumped) constrains each mode in turn from the
//! system `DefaultDirichletBCs` left, its real dofs at one and imaginary
//! ones at zero, and its lumped matrix is complex.
//!
//! Refused: modes set by `mode <n>: <component>` conditions, `Single` and
//! mode directions without `Frozen` (and `Frozen` without `rhs`), the `EM
//! Wave` and `Coils` variants, complex systems other than the lumped
//! Dirichlet modes, modes over components, the external loops (`Nonlinear
//! System`, `Steady State` and `Run Control Constraint Modes`), symmetric
//! Dirichlet elimination and p fluxes.
//! In a partitioned run each mode's flux row is summed over the ranks
//! (`CommunicateConstraintModesFluxes`) and the lowest rank writes the file.

use std::collections::BTreeMap;

use elmer_core::{ParamMap, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::i2s;
use crate::solver::SolverCtx;

const CALLER: &str = "SetConstraintModesBoundaries";

/// The mode of each matrix row: `k > 0` the `k`-th mode, `< 0` the ground,
/// `0` none.
#[derive(Clone, Debug, Default)]
pub(crate) struct Modes {
    pub index: Vec<i32>,
    pub count: usize,
    /// `ConstraintModesWeights` of `Constraint Modes Rhs`: each mode's load,
    /// the mode direction times the boundary's basis integrals.
    pub weights: Vec<f64>,
    /// `Constraint Modes Analysis Frozen`: the solve is the standard one and
    /// the modes are solved by [`frozen_modes`] from `DefaultFinish`.
    pub frozen: bool,
}

/// A solver's "compute a lumped matrix" flag, which its `_init` expands
/// into the library's constraint-mode lumping ([`lumping_init`]).
pub struct Lumping {
    /// The solver flag, e.g. `Calculate Conductance Matrix`.
    pub flag: &'static str,
    /// The default `Constraint Modes Matrix Filename`.
    pub filename: &'static str,
    /// A solver keyword renamed `Constraint Modes Matrix Filename` when given.
    pub filename_key: Option<&'static str>,
    /// The BC (and, with `body_forces`, Body Force) keyword renamed
    /// `Constraint Mode <var>`: (from, to).
    pub rename: (&'static str, &'static str),
    pub body_forces: bool,
    /// `Optimize Bandwidth = False` is set (`ListAddLogical`, overriding).
    pub no_bandwidth: bool,
}

/// `HeatSolver_init` (HeatSolve.F90:201).
pub const CONDUCTANCE: Lumping = Lumping {
    flag: "calculate conductance matrix",
    filename: "ThermalConductanceMatrix.dat",
    filename_key: None,
    rename: ("conductivity body", "Constraint Mode Temperature"),
    body_forces: false,
    no_bandwidth: false,
};

/// `StatCurrentSolver_init` (StatCurrentSolve.F90:186).
pub const CONDUCTIVITY: Lumping = Lumping {
    flag: "calculate conductivity matrix",
    filename: "ConductivityMatrix.dat",
    filename_key: None,
    rename: ("conductivity body", "Constraint Mode Potential"),
    body_forces: false,
    no_bandwidth: false,
};

/// `StatElecSolver_init` (StatElecSolve.F90:211).
pub const CAPACITANCE: Lumping = Lumping {
    flag: "calculate capacitance matrix",
    filename: "CapacitanceMatrix.dat",
    filename_key: Some("capacitance matrix filename"),
    rename: ("capacitance body", "Constraint Mode Potential"),
    body_forces: true,
    no_bandwidth: true,
};

/// The `_init` expansion of `l.flag`, on the solver section `p` and the
/// model's BCs and body forces; nothing when the flag is off. `Constraint
/// Modes Analysis`, `... Lumped`, `... Fluxes` and `... Matrix Symmetric`
/// are added unless given (`ListAddNewLogical`), the matrix filename is
/// renamed from `l.filename_key` or defaults to `l.filename`, and the
/// BC / body force keyword is renamed (`ListRenameAllBC`,
/// `ListRenameAllBodyForce`). Elmer runs this before the solver's variable
/// and permutation exist (`Optimize Bandwidth`), so a caller building the
/// model calls it before [`Simulation::setup`](crate::Simulation::setup).
/// Returns whether the flag is on; a second call changes nothing.
pub fn lumping_init(p: &mut ParamMap, bcs: &mut [ParamMap], body_forces: &mut [ParamMap], l: &Lumping) -> bool {
    if p.logical(l.flag) != Some(true) {
        return false;
    }
    for k in [
        "Constraint Modes Analysis",
        "Constraint Modes Lumped",
        "Constraint Modes Fluxes",
        "Constraint Modes Matrix Symmetric",
    ] {
        if p.get(k).is_none() {
            p.insert(k, Value::Logical(true));
        }
    }
    if let Some(v) = l.filename_key.and_then(|k| p.0.remove(k)) {
        p.insert("Constraint Modes Matrix Filename", v);
    } else if p.get("constraint modes matrix filename").is_none() {
        p.insert("Constraint Modes Matrix Filename", Value::Str(l.filename.to_string()));
    }
    let (from, to) = l.rename;
    let n = if l.body_forces { body_forces.len() } else { 0 };
    for sec in bcs.iter_mut().chain(body_forces[..n].iter_mut()) {
        if let Some(v) = sec.0.remove(from) {
            sec.insert(to, v);
        }
    }
    if l.no_bandwidth {
        p.insert("Optimize Bandwidth", Value::Logical(false));
    }
    true
}

/// [`lumping_init`] on the running solver, for a model built without it.
/// `Optimize Bandwidth` then comes too late for a variable created by
/// setup: its dofs keep the optimized order (the same lumped matrix up to
/// rounding).
pub fn constraint_modes_lumping(ctx: &mut SolverCtx<'_>, l: &Lumping) {
    let sim = &mut *ctx.sim;
    let model = &mut sim.model;
    lumping_init(&mut sim.slots[ctx.slot].params, &mut model.boundary_conditions, &mut model.body_forces, l);
}

/// `Constraint Modes Analysis Frozen`: ConstraintModesDriver returns at
/// once (`FrozenMode`), so the system is solved as it is and the modes stay
/// the zeros `SetConstraintModesBoundaries` allocated.
fn frozen(ctx: &SolverCtx<'_>) -> bool {
    ctx.params().logical("constraint modes analysis frozen") == Some(true)
}

fn refuse(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let p = ctx.params();
    // The rhs modes (`ConstraintModesWeights` as the load) and the single
    // modes with their directions only matter to a driver that runs.
    if !frozen(ctx) {
        if p.logical("constraint modes single") == Some(true) {
            return Err(SolverError::Unsupported("Constraint Modes Analysis with constraint modes single".into()));
        }
        let m = &ctx.sim.model;
        if m.boundary_conditions.iter().chain(&m.body_forces).any(|b| b.get("constraint mode direction").is_some()) {
            return Err(SolverError::Unsupported("Constraint Mode Direction".into()));
        }
    }
    for k in [
        "constraint modes em wave",
        "constraint modes coils",
        "nonlinear system constraint modes",
        "steady state constraint modes",
        "run control constraint modes",
        "consider p fluxes",
        "constraint modes constant matrix",
        "linear system symmetric",
        "eigen analysis",
        "solve adjoint equation",
        "apply source control",
        "monolithic slave",
    ] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("Constraint Modes Analysis with {k}")));
        }
    }
    let m = &ctx.sim.model;
    // Lumped modes set by `mode <n>: <component>` boundary conditions.
    if m.boundary_conditions.iter().any(|b| b.0.keys().any(|k| k.starts_with("mode "))) {
        return Err(SolverError::Unsupported("constraint modes set by mode <n>: boundary conditions".into()));
    }
    if p.get("nonlinear post solvers").is_some() {
        return Err(SolverError::Unsupported("Constraint Modes Analysis with Nonlinear Post Solvers".into()));
    }
    // Complex systems: only the lumped modes of the plain driver branch
    // (SolveCore.F90:4176-4190), not the rhs, frozen or capacitance ones.
    if p.logical("linear system complex") == Some(true) {
        if p.logical("constraint modes lumped") != Some(true) {
            return Err(SolverError::Unsupported("Constraint Modes Analysis with linear system complex without Constraint Modes Lumped".into()));
        }
        for k in ["constraint modes rhs", "constraint modes analysis frozen", "calculate capacitance matrix", "constraint modes single"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("Constraint Modes Analysis with linear system complex and {k}")));
            }
        }
        let m = &ctx.sim.model;
        if m.boundary_conditions.iter().any(|b| b.get("constraint mode direction").is_some()) {
            return Err(SolverError::Unsupported("Constraint Mode Direction with linear system complex".into()));
        }
        if p.logical("constraint modes linkage") == Some(true) {
            return Err(SolverError::Unsupported("Constraint Modes Linkage with linear system complex".into()));
        }
    }
    Ok(())
}

/// `SetConstraintModesBoundaries` (from `DefaultDirichletBCs`,
/// DefUtils.F90:7125): numbers the mode dofs and holds them (and the ground)
/// at zero in `fixed`, over any other condition.
pub(crate) fn set_boundaries(ctx: &mut SolverCtx<'_>, fixed: &mut BTreeMap<u32, f64>) -> Result<(), SolverError> {
    if ctx.params().logical("constraint modes analysis") != Some(true) {
        return Ok(());
    }
    let model = &ctx.sim.model;
    // BCMode / BFMode: the modes are numbered over the boundary conditions
    // when any has a `Constraint Mode...` keyword (ListCheckPrefixAnyBC),
    // else over the body forces.
    let has = |s: &[elmer_core::ParamMap]| s.iter().any(|b| b.0.keys().any(|k| k.starts_with("constraint mode")));
    let bc_mode = has(&model.boundary_conditions);
    if !bc_mode && !has(&model.body_forces) {
        // NumberOfConstraintModes = 0: nothing to do.
        ctx.sim.slots[ctx.slot].cmodes = None;
        return Ok(());
    }
    refuse(ctx)?;
    let id = ctx.sim.slots[ctx.slot]
        .variable
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let (name, dofs, perm, nrows) = {
        let v = ctx.sim.vars.by_id(id);
        (v.name.clone(), v.dofs, v.perm.clone(), v.values.len())
    };
    let perm = perm.ok_or_else(|| SolverError::fatal(CALLER, "solver variable has no permutation"))?;
    ctx.info(CALLER, &format!("Setting constraint modes boundaries for variable: {name}"), 7);

    // BCPerm: `Constraint Mode <var>` numbers a boundary (0 the ground),
    // `Constraint Modes <var>` the next one.
    let model = &ctx.sim.model;
    let entities = if bc_mode { &model.boundary_conditions } else { &model.body_forces };
    let mut bc_perm = vec![0i32; entities.len()];
    let mut j = 0;
    for (i, bc) in entities.iter().enumerate() {
        let k = bc.integer("constraint mode").or_else(|| bc.integer(&format!("constraint mode {name}")));
        if let Some(k) = k {
            bc_perm[i] = if k == 0 { -1 } else { k };
        } else {
            let on = bc
                .logical("constraint modes")
                .or_else(|| bc.logical(&format!("constraint modes {name}")));
            if on == Some(true) {
                j += 1;
                bc_perm[i] = j;
            }
        }
    }
    let active = bc_perm.iter().copied().max().unwrap_or(0);
    ctx.info(CALLER, &format!("Number of active constraint modes boundaries: {}", i2s(i64::from(active))), 7);
    if active == 0 {
        return Err(SolverError::fatal(CALLER, "Constraint Modes Analysis requested but no constrained BCs given!"));
    }

    // `HaveP` is whether the first bulk element is an active p element;
    // `Ignore Constraint Modes p` then leaves the p dofs out (`nb = n`).
    let have_p = ctx.mesh.n_bulk() > 0 && ctx.solver_dofs().is_some_and(|d| d.is_p_element(elmer_core::ElemId(0)));
    let ignore_p = have_p && ctx.params().logical("ignore constraint modes p") == Some(true);
    // `SingleMode` (`Constraint Modes Single`, else any `Constraint Mode
    // Direction`): one mode per boundary for all components.
    let single = match ctx.params().logical("constraint modes single") {
        Some(s) => s,
        None => {
            let m = &ctx.sim.model;
            m.boundary_conditions.iter().any(|b| b.get("constraint mode direction").is_some())
        }
    };
    let rhs_mode = ctx.params().logical("constraint modes rhs") == Some(true);
    // `ComplexMode` (BoundaryConditionUtils.F90:2933): a complex mode is a
    // (real, imaginary) dof pair, so `NoModes = NDOFS * j / Ncomplex`.
    let complex = ctx.params().logical("linear system complex") == Some(true);
    let ncomplex = if complex { 2 } else { 1 };
    let mut index = vec![0i32; nrows];
    let mut weights = if rhs_mode { vec![0.0; nrows] } else { Vec::new() };
    let mut ev = elmer_core::BasisEval::default();
    let (nb, nt) = (ctx.mesh.n_bulk(), ctx.mesh.n_bulk() + ctx.mesh.n_boundary());
    // BCMode: the boundary elements; BFMode: every bulk element, active
    // or not, through its body's `Body Force`.
    let range = if bc_mode { nb..nt } else { 0..nb };
    let mut slots = Vec::new();
    for e in range {
        let e = elmer_core::ElemId(e as u32);
        let ent = if bc_mode {
            ctx.bc_id(e)
        } else {
            let model = &ctx.sim.model;
            model
                .body_of_tag(ctx.mesh.element(e).tag)
                .and_then(|b| model.bodies.get(b - 1))
                .and_then(|b| b.integer("body force"))
                .filter(|&f| f > 0)
                .map(|f| f as usize)
        };
        let Some(ent) = ent else { continue };
        let Some(&k) = bc_perm.get(ent - 1) else { continue };
        if k == 0 {
            continue;
        }
        if rhs_mode {
            // ModeDir(1:ndofs) from `Constraint Mode Direction`, else ones;
            // the weights get ModeDir(k) * s * Basis at the element's nodes.
            let entity = if bc_mode { &ctx.sim.model.boundary_conditions[ent - 1] } else { &ctx.sim.model.body_forces[ent - 1] };
            let mut dir = vec![1.0; dofs];
            if let Some(Value::Real { data, .. }) = entity.get("constraint mode direction") {
                for (d, &x) in dir.iter_mut().zip(data) {
                    *d = x;
                }
            }
            let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature for Constraint Modes Rhs".into()))?;
            let el = ctx.mesh.element(e);
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            for qp in fe.quadrature.gauss_points(el.etype, None) {
                fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
                let s = qp.weight * ev.det_j;
                for c in 0..dofs {
                    for (i, &nd) in el.nodes.iter().enumerate() {
                        let p = perm.get(nd as usize).copied().unwrap_or(elmer_core::NO_DOF);
                        if p != elmer_core::NO_DOF {
                            weights[dofs * p as usize + c] += dir[c] * s * ev.basis[i];
                        }
                    }
                }
            }
        }
        // `Perm(Indexes(1:nb))` of `mGetElementDOFs`: the nodes, then any
        // p dofs of the element.
        let nodes = ctx.mesh.element(e).nodes;
        match ctx.solver_dofs() {
            Some(d) => {
                d.element_slots(e, &mut slots);
                if ignore_p {
                    slots.truncate(nodes.len());
                }
            }
            None => {
                slots.clear();
                slots.extend(nodes.iter().map(|&n| perm.get(n as usize).copied().unwrap_or(elmer_core::NO_DOF)));
            }
        }
        for &s in &slots {
            if s == elmer_core::NO_DOF {
                continue;
            }
            for c in 0..dofs {
                index[dofs * s as usize + c] = if single { k } else { dofs as i32 * (k - 1) + c as i32 + 1 };
            }
        }
    }
    // CommunicateParallelSystemTag(A % ParallelInfo, Itag =
    // ConstraintModesIndeces, ParOper = 2): a shared dof takes the greatest
    // index of the ranks that have it, so a boundary node is a mode dof on
    // a rank without an element of its boundary too.
    if ctx.comm.size() > 1 {
        let nn = ctx.mesh.n_nodes();
        let slot_of = |n: usize| perm.get(n).copied().filter(|&s| s != elmer_core::NO_DOF);
        for c in 0..dofs {
            let mut v: Vec<f64> =
                (0..nn).map(|n| slot_of(n).map_or(f64::NEG_INFINITY, |s| f64::from(index[dofs * s as usize + c]))).collect();
            ctx.nodes_max(&mut v)?;
            for (n, &x) in v.iter().enumerate() {
                if let Some(s) = slot_of(n) {
                    index[dofs * s as usize + c] = x as i32;
                }
            }
        }
    }
    // The p dofs (perm entries past the nodes) are shifted by
    // `2*(NoModes+1)` below zero: held at zero in every mode, apart from
    // the nodal mode dofs (BoundaryConditionUtils.F90:3047).
    if have_p && !ignore_p {
        let no_modes = if single { active } else { dofs as i32 * active / ncomplex };
        let poffset = 2 * (no_modes + 1);
        for &s in perm.iter().skip(ctx.mesh.n_nodes()) {
            if s == elmer_core::NO_DOF {
                continue;
            }
            for c in 0..dofs {
                let v = &mut index[dofs * s as usize + c];
                if *v != 0 {
                    *v -= poffset;
                }
            }
        }
    }
    // Lumped: a mode per boundary and component; otherwise every mode dof
    // is a mode of its own, in row order.
    let count = if ctx.params().logical("constraint modes lumped") == Some(true) {
        if single {
            active
        } else {
            dofs as i32 * active / ncomplex
        }
    } else {
        let mut count = 0;
        for v in index.iter_mut().filter(|v| **v > 0) {
            count += 1;
            *v = count;
        }
        ctx.info(CALLER, &format!("Number of active constraint modes: {}", i2s(i64::from(count))), 7);
        count
    };
    // Rhs modes are loads, not constraints; neither are the modes of a
    // complex system, which the driver constrains one at a time
    // (BoundaryConditionUtils.F90:3105).
    if !(rhs_mode || complex) {
        for (r, &k) in index.iter().enumerate() {
            if k != 0 {
                fixed.insert(r as u32, 0.0);
            }
        }
    }
    // `Var % ConstraintModes`, allocated and zeroed (no external loop).
    ctx.sim.vars.by_id_mut(id).constraint_modes = vec![vec![0.0; nrows]; count as usize];
    let frozen = frozen(ctx);
    ctx.sim.slots[ctx.slot].cmodes = Some(Modes { index, count: count as usize, weights, frozen });
    Ok(())
}

/// DefUtils.F90:4234 (`DefaultFinish`): a frozen state's linearized
/// constraint modes, on the last system with a zero right-hand side,
/// `Skip Compute Nonlinear Change`, the solution and right-hand side kept.
/// Each rhs mode loads its dofs with the weights (SolveCore.F90:4161-4171),
/// is solved, stored as `Var % ConstraintModes(m, :)` and unloaded.
pub(crate) fn frozen_modes(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const DRIVER: &str = "ConstraintModesDriver";
    let Some(modes) = ctx.sim.slots[ctx.slot].cmodes.clone().filter(|m| m.frozen && m.count > 0) else {
        return Ok(());
    };
    if modes.weights.is_empty() {
        return Err(SolverError::Unsupported("Constraint Modes Analysis Frozen without Constraint Modes Rhs".into()));
    }
    let id = ctx.sim.slots[ctx.slot].variable.ok_or_else(|| SolverError::fatal(DRIVER, "solver has no variable"))?;
    let saved_x = ctx.sim.vars.by_id(id).values.clone();
    let saved_b = {
        let sys = ctx.sim.slots[ctx.slot].system.as_mut().ok_or_else(|| SolverError::fatal(DRIVER, "no assembled system"))?;
        let b = sys.rhs.clone();
        sys.rhs.iter_mut().for_each(|x| *x = 0.0);
        b
    };
    let params = &mut ctx.sim.slots[ctx.slot].params;
    params.insert("Skip Compute Nonlinear Change", Value::Logical(true));
    params.insert("Skip Zero Rhs Test", Value::Logical(true));
    let set = |ctx: &mut SolverCtx<'_>, m: i32, load: bool| {
        if let Some(sys) = ctx.sim.slots[ctx.slot].system.as_mut() {
            for (r, &k) in modes.index.iter().enumerate() {
                if k == m {
                    sys.rhs[r] = if load { modes.weights[r] } else { 0.0 };
                }
            }
        }
    };
    let mut r = Ok(());
    for m in 1..=modes.count as i32 {
        ctx.info(DRIVER, &format!("Setting up constrained mode: {}", i2s(i64::from(m))), 6);
        set(ctx, m, true);
        if let Err(e) = ctx.solve_system() {
            r = Err(e);
            break;
        }
        ctx.info(DRIVER, &format!("Mode {} computed, doing some postprocessing", i2s(i64::from(m))), 10);
        set(ctx, m, false);
        let v = ctx.sim.vars.by_id_mut(id);
        let x = v.values.clone();
        v.constraint_modes[m as usize - 1] = x;
    }
    let params = &mut ctx.sim.slots[ctx.slot].params;
    params.insert("Skip Compute Nonlinear Change", Value::Logical(false));
    params.insert("Skip Zero Rhs Test", Value::Logical(false));
    if let Some(sys) = ctx.sim.slots[ctx.slot].system.as_mut() {
        sys.rhs = saved_b;
    }
    ctx.sim.vars.by_id_mut(id).values = saved_x;
    r
}

/// The `ConstraintModesDriver` loop: mode `m` moves the one from mode
/// `m - 1`'s dof to its own (Dirichlet row: `b = diag * 1`), solves, and
/// takes it back. Returns the last solve's norm.
pub(crate) fn solve_modes(ctx: &mut SolverCtx<'_>, modes: Modes) -> Result<f64, SolverError> {
    const DRIVER: &str = "ConstraintModesDriver";
    ctx.info(DRIVER, &format!("Number of constraint modes is: {}", i2s(modes.count as i64)), 8);
    if ctx.params().logical("linear system complex") == Some(true) {
        return solve_modes_complex(ctx, modes);
    }
    // SolveCore.F90:4243: after a mode's solve its rhs entries are zero.
    let zero_rhs = |ctx: &mut SolverCtx<'_>, m: i32| -> Result<(), SolverError> {
        let sys = ctx.sim.slots[ctx.slot]
            .system
            .as_mut()
            .ok_or_else(|| SolverError::fatal(DRIVER, "no assembled system"))?;
        for (r, &k) in modes.index.iter().enumerate() {
            if k == m {
                sys.rhs[r] = 0.0;
            }
        }
        Ok(())
    };
    let params = &mut ctx.sim.slots[ctx.slot].params;
    let skip = params.get("skip zero rhs test").cloned();
    params.insert("Skip Zero Rhs Test", Value::Logical(true));
    let fluxes = ctx.params().logical("constraint modes fluxes") == Some(true);
    let linkage = ctx.params().logical("constraint modes linkage") == Some(true);
    if linkage && !fluxes && ctx.mesh.dim() == 3 {
        return Err(SolverError::fatal("ConstraintModesLinkage", "Currently only available in 2D!"));
    }
    // `RhsMode` (SolveCore.F90:4166-4171): the modes are loads.
    let rhs_mode = !modes.weights.is_empty();
    let mut lumped: Vec<Vec<f64>> = Vec::new();
    let mut norm = 0.0;
    let mut r = Ok(());
    for m in 1..=modes.count as i32 {
        // SolveCore.F90:4123-4125: from the second mode on the solves keep
        // the first one's preconditioner (left on the section, as Elmer
        // does). Only the partitioned solve honours it so far; the serial
        // preconditioner factory refuses reuse, so a serial run recomputes.
        if m == 2 && ctx.comm.size() > 1 {
            ctx.sim.slots[ctx.slot].params.insert("No Precondition Recompute", Value::Logical(true));
        }
        ctx.info(DRIVER, &format!("Setting up constrained mode: {}", i2s(i64::from(m))), 6);
        // SolveCore.F90:4205-4213: the previous mode's dofs back to 0 and
        // this mode's to 1 (`A % DValues`), then EnforceDirichletConditions
        // over every constrained dof of the matrix as it now is: each
        // constrained diagonal is set anew from the (summed) diagonal it
        // holds, and its rhs to that times the value.
        if rhs_mode {
            // The previous mode's load off, this mode's weights on.
            if let Some(sys) = ctx.sim.slots[ctx.slot].system.as_mut() {
                for (row, &k) in modes.index.iter().enumerate() {
                    if m > 1 && k == m - 1 {
                        sys.rhs[row] = 0.0;
                    }
                }
                for (row, &k) in modes.index.iter().enumerate() {
                    if k == m {
                        sys.rhs[row] = modes.weights[row];
                    }
                }
            }
            r = ctx.solve_system().map(|n| norm = n);
        } else {
            let fixed: Vec<(u32, f64)> = ctx.sim.slots[ctx.slot]
                .asm
                .constrained
                .iter()
                .map(|&(row, v)| match modes.index.get(row as usize).copied() {
                    Some(k) if k == m => (row, 1.0),
                    Some(k) if m > 1 && k == m - 1 => (row, 0.0),
                    _ => (row, v),
                })
                .collect();
            r = ctx.apply_dirichlet_values(&fixed).and_then(|_| ctx.solve_system().map(|n| norm = n));
        }
        if r.is_err() {
            break;
        }
        // SolveCore.F90:4250: `Var % ConstraintModes(NMode,:) = x`.
        if let Some(id) = ctx.sim.slots[ctx.slot].variable {
            let v = ctx.sim.vars.by_id_mut(id);
            let mode = v.values.clone();
            let k = m as usize;
            v.constraint_modes.resize(modes.count.max(k), Vec::new());
            v.constraint_modes[k - 1] = mode;
        }
        ctx.info(DRIVER, &format!("Mode {} computed, doing some postprocessing", i2s(i64::from(m))), 10);
        r = zero_rhs(ctx, m);
        if r.is_err() {
            break;
        }
        if fluxes || linkage {
            ctx.info(DRIVER, "Computing lumped fluxes", 8);
            let row = if fluxes { flux_row(ctx, &modes, m) } else { linkage_row(ctx, &modes) };
            match row {
                Ok(row) => {
                    ctx.info("StoreLumpedFluxes", "Storing lumped fluxes", 10);
                    if lumped.is_empty() {
                        ctx.info(
                            "StoreLumpedFluxes",
                            &format!("Allocating lumped model of size: {}", i2s(modes.count as i64)),
                            5,
                        );
                    }
                    lumped.push(row);
                }
                Err(e) => {
                    r = Err(e);
                    break;
                }
            }
        }
    }
    if r.is_ok() && (fluxes || linkage) {
        finalize(ctx, lumped);
    }
    let params = &mut ctx.sim.slots[ctx.slot].params;
    match skip {
        Some(v) => params.insert("Skip Zero Rhs Test", v),
        None => params.0.remove("skip zero rhs test"),
    };
    r.map(|_| norm)
}

/// The complex branch of `ConstraintModesDriver` (SolveCore.F90:4118-4124,
/// 4176-4190, 4241-4300): each mode starts from the system as
/// `DefaultDirichletBCs` left it (`A0`, `b0`, `ConstrainedDOF0`), holds its
/// own dofs only, the real ones (index `2m - 1`) at one and the imaginary
/// ones (`2m`) at zero, with `EnforceDirichletConditions`, solves, and the
/// system is put back. The other modes' dofs are free.
fn solve_modes_complex(ctx: &mut SolverCtx<'_>, modes: Modes) -> Result<f64, SolverError> {
    const DRIVER: &str = "ConstraintModesDriver";
    let fluxes = ctx.params().logical("constraint modes fluxes") == Some(true);
    let (a0, b0) = {
        let sys = ctx.sim.slots[ctx.slot]
            .system
            .as_ref()
            .ok_or_else(|| SolverError::fatal(DRIVER, "no assembled system"))?;
        (sys.matrix.values.clone(), sys.rhs.clone())
    };
    let constrained0 = ctx.sim.slots[ctx.slot].asm.constrained.clone();
    let restore = |ctx: &mut SolverCtx<'_>| {
        let slot = &mut ctx.sim.slots[ctx.slot];
        if let Some(sys) = slot.system.as_mut() {
            sys.matrix.values.copy_from_slice(&a0);
            sys.rhs.copy_from_slice(&b0);
        }
        slot.asm.constrained = constrained0.clone();
    };
    let params = &mut ctx.sim.slots[ctx.slot].params;
    let skip = params.get("skip zero rhs test").cloned();
    params.insert("Skip Zero Rhs Test", Value::Logical(true));
    let mut lumped: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut norm = 0.0;
    let mut r = Ok(());
    for m in 1..=modes.count as i32 {
        if m == 2 && ctx.comm.size() > 1 {
            ctx.sim.slots[ctx.slot].params.insert("No Precondition Recompute", Value::Logical(true));
        }
        ctx.info(DRIVER, &format!("Setting up constrained mode: {}", i2s(i64::from(m))), 6);
        restore(ctx);
        let mut fixed: BTreeMap<u32, f64> = constrained0.iter().copied().collect();
        for (row, &k) in modes.index.iter().enumerate() {
            if k == 2 * m - 1 {
                fixed.insert(row as u32, 1.0);
            } else if k == 2 * m {
                fixed.insert(row as u32, 0.0);
            }
        }
        let fixed: Vec<(u32, f64)> = fixed.into_iter().collect();
        r = ctx.apply_dirichlet_values(&fixed).and_then(|_| ctx.solve_system().map(|n| norm = n));
        if r.is_err() {
            break;
        }
        if let Some(id) = ctx.sim.slots[ctx.slot].variable {
            let v = ctx.sim.vars.by_id_mut(id);
            let mode = v.values.clone();
            let k = m as usize;
            v.constraint_modes.resize(modes.count.max(k), Vec::new());
            v.constraint_modes[k - 1] = mode;
        }
        ctx.info(DRIVER, &format!("Mode {} computed, doing some postprocessing", i2s(i64::from(m))), 10);
        if fluxes {
            ctx.info(DRIVER, "Computing lumped fluxes", 8);
            match flux_row_complex(ctx, &modes, m) {
                Ok(row) => {
                    ctx.info("StoreLumpedFluxes", "Storing lumped fluxes", 10);
                    if lumped.is_empty() {
                        ctx.info(
                            "StoreLumpedFluxes",
                            &format!("Allocating lumped model of size: {}", i2s(modes.count as i64)),
                            5,
                        );
                    }
                    lumped.push(row);
                }
                Err(e) => {
                    r = Err(e);
                    break;
                }
            }
        }
        restore(ctx);
    }
    if r.is_ok() && fluxes {
        finalize_complex(ctx, lumped);
    }
    let params = &mut ctx.sim.slots[ctx.slot].params;
    match skip {
        Some(v) => params.insert("Skip Zero Rhs Test", v),
        None => params.0.remove("skip zero rhs test"),
    };
    r.map(|_| norm)
}

/// `ConstraintModesFluxes` (complex): `A_bulk x` read as complex pairs at
/// the real rows of the mode dofs (odd index `k`, mode `(k + 1) / 2`); mode
/// `n`'s row gets its own dofs' fluxes and minus the other modes'.
fn flux_row_complex(ctx: &SolverCtx<'_>, modes: &Modes, n: i32) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let slot = &ctx.sim.slots[ctx.slot];
    let sys = slot.system.as_ref().ok_or_else(|| SolverError::fatal("ConstraintModesDriver", "no assembled system"))?;
    let (values, _) = slot
        .asm
        .bulk
        .as_ref()
        .ok_or_else(|| SolverError::fatal("ConstraintModesDriver", "BulkValues not associated!"))?;
    let a = &sys.matrix;
    let id = slot.variable.expect("set up with a variable");
    let x = &ctx.sim.vars.by_id(id).values;
    let flux = |j: usize| -> f64 { (a.row_ptr[j]..a.row_ptr[j + 1]).map(|p| values[p] * x[a.col_idx[p] as usize]).sum() };
    let (mut re, mut im) = (vec![0.0; modes.count], vec![0.0; modes.count]);
    for (j, &k) in modes.index.iter().enumerate() {
        if k <= 0 || k % 2 == 0 || j + 1 >= modes.index.len() {
            continue;
        }
        let mm = ((k + 1) / 2) as usize;
        let (fr, fi) = (flux(j), flux(j + 1));
        if mm != n as usize {
            re[mm - 1] -= fr;
            im[mm - 1] -= fi;
        } else {
            re[mm - 1] += fr;
            im[mm - 1] += fi;
        }
    }
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(&mut re);
        ctx.comm.sum_f64(&mut im);
    }
    Ok((re, im))
}

/// `FinalizeLumpedMatrix` (complex, no EM wave): the symmetrised pair of
/// matrices, printed as pairs; the file gets the real part, `_im`, `_abs`
/// and `_angle` the rest, with the row sums of squares as the
/// `Normalization checksum`; the norm sums both parts.
fn finalize_complex(ctx: &mut SolverCtx<'_>, rows: Vec<(Vec<f64>, Vec<f64>)>) {
    const FIN: &str = "FinalizeLumpedMatrix";
    ctx.info(FIN, "Finalizing lumped matrix", 8);
    let n = rows.len();
    let (mut cr, mut ci): (Vec<Vec<f64>>, Vec<Vec<f64>>) = rows.into_iter().unzip();
    let p = ctx.params();
    let symmetric = p
        .logical("constraint modes fluxes symmetric")
        .or_else(|| p.logical("constraint modes matrix symmetric"))
        == Some(true);
    let es = |v: f64| crate::fortran_fmt::es(v, 17, 9);
    if symmetric {
        ctx.info(FIN, "Enforcing symmetry of reduced system!", 8);
        for i in 0..n {
            for j in i + 1..n {
                ctx.info(FIN, &format!("{:>3}{:>3}{}{}", i + 1, j + 1, es(cr[i][j] - cr[j][i]), es(ci[i][j] - ci[j][i])), 10);
            }
        }
        for c in [&mut cr, &mut ci] {
            let t = c.clone();
            for i in 0..n {
                for j in 0..n {
                    c[i][j] = 0.5 * (t[i][j] + t[j][i]);
                }
            }
        }
    }
    ctx.info(FIN, "Lumped Matrix", 5);
    for i in 0..n {
        for j in 0..n {
            if symmetric && j < i {
                continue;
            }
            ctx.info(FIN, &format!("{:>3}{:>3}{}{}", i + 1, j + 1, es(cr[i][j]), es(ci[i][j])), 5);
        }
    }
    let file = p
        .string("constraint modes fluxes filename")
        .or_else(|| p.string("constraint modes matrix filename"))
        .map(str::to_string);
    if let Some(file) = file.filter(|_| ctx.comm.rank() == 0) {
        let lines = |f: &dyn Fn(usize, usize) -> f64| -> String {
            (0..n)
                .map(|i| (0..n).map(|j| elmer_saveio::fortran::list_real(f(i, j))).collect::<String>() + "\n")
                .collect()
        };
        let deg = 180.0 / std::f64::consts::PI;
        let checksum: Vec<f64> = (0..n).map(|i| (0..n).map(|j| cr[i][j] * cr[i][j] + ci[i][j] * ci[i][j]).sum()).collect();
        let outputs = [
            (file.clone(), lines(&|i, j| cr[i][j])),
            (format!("{file}_im"), lines(&|i, j| ci[i][j])),
            (format!("{file}_abs"), lines(&|i, j| (cr[i][j] * cr[i][j] + ci[i][j] * ci[i][j]).sqrt())),
            (format!("{file}_angle"), lines(&|i, j| deg * ci[i][j].atan2(cr[i][j]))),
        ];
        for (name, text) in outputs {
            if let Err(e) = std::fs::write(&name, text) {
                ctx.warn(FIN, &format!("could not write {name}: {e}"));
            }
        }
        // `WRITE(Message,*) 'Normalization checksum: ', CheckSum`.
        let msg: String =
            std::iter::once(" Normalization checksum: ".to_string()).chain(checksum.iter().map(|&v| elmer_saveio::fortran::list_real(v))).collect();
        ctx.info(FIN, msg.trim_end(), 4);
        ctx.info(FIN, &format!("Constraint modes fluxes was saved to file {file}"), 5);
    }
    let nrm: f64 = cr.iter().flatten().chain(ci.iter().flatten()).map(|v| v.abs()).sum();
    let name = ctx
        .sim
        .slots[ctx.slot]
        .variable
        .map(|id| ctx.sim.vars.by_id(id).name.clone())
        .unwrap_or_default();
    ctx.info(FIN, &format!("{name} lumped matrix norm: {}", crate::fortran_fmt::es(nrm, 12, 5)), 6);
    let p = ctx.params();
    let store_norm = p
        .logical("constraint modes fluxes norm")
        .or_else(|| p.logical("constraint modes matrix norm"))
        == Some(true);
    let results = p.logical("constraint modes matrix results") == Some(true);
    if results {
        ctx.info(FIN, "Adding Constraint Modes Fluxes with \"res:\" to list", 5);
    }
    let sim = &mut ctx.sim.model.simulation;
    if store_norm {
        sim.insert(&format!("res: {name} lumped matrix norm"), Value::real(nrm));
    }
    if results {
        for (tag, c) in [("", &cr), ("Im ", &ci)] {
            for (i, row) in c.iter().enumerate() {
                for (j, v) in row.iter().enumerate() {
                    sim.insert(&format!("res: CMF {tag}{} {}", i + 1, j + 1), Value::real(*v));
                }
            }
        }
    }
}

/// `ConstraintModesLinkage` (real, SolveCore.F90:4563): the integral of
/// the potential over each boundary element whose nodes all belong to one
/// mode, summed per mode.
fn linkage_row(ctx: &SolverCtx<'_>, modes: &Modes) -> Result<Vec<f64>, SolverError> {
    const LINK: &str = "ConstraintModesLinkage";
    let slot = &ctx.sim.slots[ctx.slot];
    let id = slot.variable.ok_or_else(|| SolverError::fatal(LINK, "solver has no variable"))?;
    let var = ctx.sim.vars.by_id(id);
    let perm = var.perm.as_ref().ok_or_else(|| SolverError::fatal(LINK, "solver variable has no permutation"))?;
    let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature for Constraint Modes Linkage".into()))?;
    let mut row = vec![0.0; modes.count];
    let mut ev = elmer_core::BasisEval::default();
    let (nb, nt) = (ctx.mesh.n_bulk(), ctx.mesh.n_bulk() + ctx.mesh.n_boundary());
    for e in nb..nt {
        let el = ctx.mesh.element(elmer_core::ElemId(e as u32));
        let slots: Vec<usize> = el
            .nodes
            .iter()
            .map(|&nd| perm.get(nd as usize).copied().filter(|&p| p != elmer_core::NO_DOF).map(|p| p as usize))
            .collect::<Option<_>>()
            .ok_or_else(|| SolverError::fatal(LINK, "boundary node outside the solver's permutation"))?;
        // `Var % ConstraintModesIndeces(Perm(Indexes(1)))`.
        let k = modes.index[slots[0]];
        if k == 0 || slots.iter().any(|&p| modes.index[p] != k) {
            continue;
        }
        if k < 0 {
            return Err(SolverError::Unsupported("Constraint Modes Linkage over the ground".into()));
        }
        let pot: Vec<f64> = slots.iter().map(|&p| var.values[p]).collect();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&nd| ctx.mesh.coord(nd)).collect();
        for qp in fe.quadrature.gauss_points(el.etype, None) {
            fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(LINK, m))?;
            let s = qp.weight * ev.det_j;
            let at: f64 = (0..pot.len()).map(|i| ev.basis[i] * pot[i]).sum();
            row[k as usize - 1] += s * at;
        }
    }
    // CommunicateConstraintModesFluxes.
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(&mut row);
    }
    Ok(row)
}

/// `ConstraintModesFluxes` (real): `A_bulk x` over the mode dofs; mode `n`'s
/// row gets the fluxes of every mode dof, each other mode's entry minus its
/// own.
fn flux_row(ctx: &SolverCtx<'_>, modes: &Modes, n: i32) -> Result<Vec<f64>, SolverError> {
    let slot = &ctx.sim.slots[ctx.slot];
    let sys = slot.system.as_ref().ok_or_else(|| SolverError::fatal("ConstraintModesDriver", "no assembled system"))?;
    let (values, _) = slot
        .asm
        .bulk
        .as_ref()
        .ok_or_else(|| SolverError::fatal("ConstraintModesDriver", "BulkValues not associated!"))?;
    let a = &sys.matrix;
    let id = slot.variable.expect("set up with a variable");
    let x = &ctx.sim.vars.by_id(id).values;
    let mut row = vec![0.0; modes.count];
    for (j, &k) in modes.index.iter().enumerate() {
        if k <= 0 {
            continue;
        }
        let flux: f64 = (a.row_ptr[j]..a.row_ptr[j + 1]).map(|p| values[p] * x[a.col_idx[p] as usize]).sum();
        if k != n {
            row[k as usize - 1] -= flux;
        }
        row[n as usize - 1] += flux;
    }
    // CommunicateConstraintModesFluxes: MPI_ALLREDUCE(SUM) of the row. Each
    // rank's partial rows of its mode dofs sum to the global rows.
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(&mut row);
    }
    Ok(row)
}

/// `FinalizeLumpedMatrix` (real).
fn finalize(ctx: &mut SolverCtx<'_>, mut c: Vec<Vec<f64>>) {
    const FIN: &str = "FinalizeLumpedMatrix";
    ctx.info(FIN, "Finalizing lumped matrix", 8);
    let n = c.len();
    let p = ctx.params();
    let symmetric = p
        .logical("constraint modes fluxes symmetric")
        .or_else(|| p.logical("constraint modes matrix symmetric"))
        == Some(true);
    if symmetric {
        ctx.info(FIN, "Enforcing symmetry of reduced system!", 8);
        for i in 0..n {
            for j in i + 1..n {
                ctx.info(FIN, &format!("{:>3}{:>3}{}", i + 1, j + 1, crate::fortran_fmt::es(c[i][j] - c[j][i], 17, 9)), 10);
            }
        }
        let t = c.clone();
        for i in 0..n {
            for j in 0..n {
                c[i][j] = 0.5 * (t[i][j] + t[j][i]);
            }
        }
    }
    ctx.info(FIN, "Lumped Matrix", 5);
    for (i, row) in c.iter().enumerate() {
        for (j, v) in row.iter().enumerate() {
            if symmetric && j < i {
                continue;
            }
            ctx.info(FIN, &format!("{:>3}{:>3}{}", i + 1, j + 1, crate::fortran_fmt::es(*v, 17, 9)), 5);
        }
    }
    // `Constraint Modes Fluxes Filename` (or `... Matrix Filename`): the
    // matrix one row per record, list-directed (`WRITE(10,*)
    // FluxesMatrix(i,:)`), in the working directory.
    let file = p
        .string("constraint modes fluxes filename")
        .or_else(|| p.string("constraint modes matrix filename"))
        .map(str::to_string);
    // Written by the lowest rank (`ParallelReduction(MyPe, 1)`).
    if let Some(file) = file.filter(|_| ctx.comm.rank() == 0) {
        let text: String = c
            .iter()
            .map(|row| row.iter().map(|&v| elmer_saveio::fortran::list_real(v)).collect::<String>() + "\n")
            .collect();
        if let Err(e) = std::fs::write(&file, text) {
            ctx.warn(FIN, &format!("could not write {file}: {e}"));
        }
    }
    let nrm: f64 = c.iter().flatten().map(|v| v.abs()).sum();
    let name = ctx
        .sim
        .slots[ctx.slot]
        .variable
        .map(|id| ctx.sim.vars.by_id(id).name.clone())
        .unwrap_or_default();
    ctx.info(FIN, &format!("{name} lumped matrix norm: {}", crate::fortran_fmt::es(nrm, 12, 5)), 6);
    let p = ctx.params();
    let store_norm = p
        .logical("constraint modes fluxes norm")
        .or_else(|| p.logical("constraint modes matrix norm"))
        == Some(true);
    let results = p.logical("constraint modes matrix results") == Some(true);
    if results {
        ctx.info(FIN, "Adding Constraint Modes Fluxes with \"res:\" to list", 5);
    }
    let sim = &mut ctx.sim.model.simulation;
    if store_norm {
        sim.insert(&format!("res: {name} lumped matrix norm"), Value::real(nrm));
    }
    if results {
        for (i, row) in c.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                sim.insert(&format!("res: CMF {} {}", i + 1, j + 1), Value::real(*v));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Calculate Capacitance Matrix` (StatElecSolve.F90:211): the
    /// constraint-mode keywords are added unless given, `Capacitance Matrix
    /// Filename` becomes the matrix filename, `Capacitance Body` of BCs and
    /// body forces becomes `Constraint Mode Potential`, bandwidth
    /// optimization is off; a second call changes nothing.
    #[test]
    fn capacitance_flag_expands_to_constraint_mode_lumping() {
        let mut p = ParamMap::new();
        p.insert("Calculate Capacitance Matrix", Value::Logical(true));
        p.insert("Constraint Modes Lumped", Value::Logical(false));
        p.insert("Capacitance Matrix Filename", Value::Str("c.dat".into()));
        let mut bc = ParamMap::new();
        bc.insert("Capacitance Body", Value::Integer(vec![2]));
        let mut bf = ParamMap::new();
        bf.insert("Capacitance Body", Value::Integer(vec![1]));
        let (mut bcs, mut bfs) = (vec![bc], vec![bf]);
        for _ in 0..2 {
            assert!(lumping_init(&mut p, &mut bcs, &mut bfs, &CAPACITANCE));
            assert_eq!(p.logical("constraint modes analysis"), Some(true));
            assert_eq!(p.logical("constraint modes lumped"), Some(false));
            assert_eq!(p.string("constraint modes matrix filename"), Some("c.dat"));
            assert!(p.get("capacitance matrix filename").is_none());
            assert_eq!(p.logical("optimize bandwidth"), Some(false));
            assert_eq!(bcs[0].integer("constraint mode potential"), Some(2));
            assert_eq!(bfs[0].integer("constraint mode potential"), Some(1));
            assert!(bcs[0].get("capacitance body").is_none());
        }
        // HeatSolve: BCs only, the default filename, bandwidth untouched.
        let mut h = ParamMap::new();
        h.insert("Calculate Conductance Matrix", Value::Logical(true));
        let mut bfs = vec![ParamMap::new()];
        bfs[0].insert("Conductivity Body", Value::Integer(vec![1]));
        assert!(lumping_init(&mut h, &mut [], &mut bfs, &CONDUCTANCE));
        assert_eq!(h.string("constraint modes matrix filename"), Some("ThermalConductanceMatrix.dat"));
        assert!(h.get("optimize bandwidth").is_none());
        assert_eq!(bfs[0].integer("conductivity body"), Some(1));
        assert!(!lumping_init(&mut ParamMap::new(), &mut [], &mut [], &CONDUCTANCE));
    }
}
