//! `Apply Source Control` (`ControlLinearSystem`, SolveCore.F90:6478): the
//! amplitudes of the `<var> Control [i]` source terms are chosen so that the
//! solution takes `Control Target Value [i]` at the control nodes (or, for
//! one control without a node, at the extremum easiest reached).
//!
//! Before the solve the sources, times their current amplitudes, are added
//! to the right-hand side. After it each source is solved for on its own
//! (`A dx = f_i`), the sensitivities give the amplitude changes `dc`
//! (`LuSolve`), and the field moves by `dc_i dx`. As in the Fortran that is
//! the `dx` of the last control for every `i`, and the nonlinear change of
//! the solve is the one before this correction.

use elmer_core::{BasisEval, ElemId, ParamMap, Params, Value};

use crate::error::SolverError;
use crate::solver::{solve_linear, SolverCtx};

const CALLER: &str = "ControlLinearSystem";

fn numbered(base: &str, i: usize, n: usize) -> String {
    if n > 1 {
        format!("{base} {i}")
    } else {
        base.to_string()
    }
}

/// `SetNodalSources`: the load vector of `name` from the body forces and
/// boundary conditions whose keywords start with it, integrated with the
/// framework's basis (`LocalSourceAssembly`), over the variable's dofs.
fn nodal_sources(ctx: &SolverCtx<'_>, name: &str) -> Result<Vec<f64>, SolverError> {
    let id = ctx.sim.slots[ctx.slot].variable.expect("checked by the caller");
    let v = ctx.sim.vars.by_id(id);
    let (dofs, nsize) = (v.dofs, v.values.len());
    let mut f = vec![0.0; nsize];
    let model = &ctx.sim.model;
    let prefixed = |p: &ParamMap| p.0.keys().any(|k| k.starts_with(name));
    let active_bc: Vec<bool> = model
        .boundary_conditions
        .iter()
        .map(|b| b.get("target boundaries").is_some() && prefixed(b))
        .collect();
    let active_bf: Vec<bool> = model.body_forces.iter().map(prefixed).collect();
    let (any_bc, any_bf) = (active_bc.contains(&true), active_bf.contains(&true));
    if !any_bc && !any_bf {
        return Ok(f);
    }
    let fe = ctx
        .sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature for source control (elmer-fe)".into()))?;
    let axi = model
        .simulation
        .string("coordinate system")
        .is_some_and(|c| elmer_core::normalize_key(c).starts_with("axi"));
    let nb = ctx.mesh.n_bulk() as u32;
    let first = if any_bf { 0 } else { nb };
    let last = if any_bc { nb + ctx.mesh.n_boundary() as u32 } else { nb };
    let mut ev = BasisEval::default();
    for e in (first..last).map(ElemId) {
        let section = if e.0 >= nb {
            match model.bc_of_tag(ctx.mesh.element(e).tag) {
                Some(bc) if active_bc[bc - 1] => &model.boundary_conditions[bc - 1],
                _ => continue,
            }
        } else {
            let Some(b) = ctx.body_params(e) else { continue };
            let Some(bf) = b.body.integer("body force").filter(|&k| k >= 1) else { continue };
            if !active_bf.get(bf as usize - 1).copied().unwrap_or(false) {
                continue;
            }
            &model.body_forces[bf as usize - 1]
        };
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let mut src = vec![vec![0.0; n]; dofs];
        if dofs == 1 {
            src[0] = ctx.real_at_nodes(section, name, e)?.unwrap_or_else(|| vec![0.0; n]);
        } else {
            let mut found = 0;
            for (i, s) in src.iter_mut().enumerate() {
                if let Some(x) = ctx.real_at_nodes(section, &format!("{name} {}", i + 1), e)? {
                    *s = x;
                    found += 1;
                }
            }
            if found == 0 {
                return Err(SolverError::fatal("SetNodalSources", format!("Could not find for any component: {name}")));
            }
        }
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let mut force = vec![vec![0.0; n]; dofs];
        for qp in fe.quadrature.gauss_points(el.etype, None) {
            fe.basis
                .eval(el.etype, &xyz, qp.uvw, &mut ev)
                .map_err(|m| SolverError::fatal("SetNodalSources", m))?;
            let mut w = qp.weight * ev.det_j;
            if axi {
                w *= xyz.iter().zip(&ev.basis).map(|(c, b)| c[0] * b).sum::<f64>();
            }
            for (i, s) in src.iter().enumerate() {
                let at_ip: f64 = s.iter().zip(&ev.basis).map(|(a, b)| a * b).sum();
                for p in 0..n {
                    force[i][p] += w * ev.basis[p] * at_ip;
                }
            }
        }
        for (p, &node) in el.nodes.iter().enumerate() {
            let Some(slot) = v.slot(node) else { continue };
            for (i, fi) in force.iter().enumerate() {
                f[dofs * slot + i] += fi[p];
            }
        }
    }
    Ok(f)
}

/// `GetControlNode`: `Control Node Index [i]` (1-based), else the node
/// with a dof nearest to `Control Node Coordinates` (row `i` of a
/// multi-row array, or `Control Node Coordinates i`), remembered as
/// `Control Node Index i`. `None` when neither is given (or the index is
/// negative); `Some(0)` when this rank has no such node.
///
/// In parallel this is `FindClosestNode` with `Parallel` (SolverBasics.F90):
/// a node this rank holds but does not own does not count, and only the
/// ranks at the global minimum distance keep their node (collective).
pub(crate) fn control_node(ctx: &mut SolverCtx<'_>, i: usize) -> Option<usize> {
    let p = ctx.params();
    let idx = p
        .integer(&format!("control node index {i}"))
        .or_else(|| (i == 1).then(|| p.integer("control node index")).flatten());
    if let Some(k) = idx {
        return usize::try_from(k).ok();
    }
    let (arr, row) = match p.get("control node coordinates") {
        Some(Value::Real { rows, cols, data }) => ((*rows, *cols, data.clone()), i),
        _ => match p.get(&format!("control node coordinates {i}")) {
            Some(Value::Real { rows, cols, data }) => ((*rows, *cols, data.clone()), 1),
            _ => return None,
        },
    };
    let (rows, cols, data) = arr;
    let mut c = [0.0; 3];
    if cols == 1 {
        for (k, ck) in c.iter_mut().enumerate().take(rows.min(3)) {
            *ck = data[k];
        }
    } else {
        for (k, ck) in c.iter_mut().enumerate().take(cols.min(3)) {
            *ck = data[(row - 1) * cols + k];
        }
    }
    let id = ctx.sim.slots[ctx.slot].variable?;
    let v = ctx.sim.vars.by_id(id);
    let mut best = (f64::MAX, 0usize);
    for node in 0..ctx.mesh.n_nodes() as u32 {
        if v.slot(node).is_none() {
            continue;
        }
        let x = ctx.mesh.coord(node);
        let d = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
        if d < best.0 {
            best = (d, node as usize + 1);
        }
    }
    let (mut dist, mut node) = (best.0.sqrt(), best.1);
    if ctx.comm.size() > 1 {
        if node > 0 && ctx.sim.node_owned().is_some_and(|o| !o[node - 1]) {
            dist = f64::MAX;
        }
        // ParallelReduction(Dist, 1): the minimum, as the max of -Dist.
        let mut m = [-dist];
        ctx.comm.max_f64(&mut m);
        if (-m[0] - dist).abs() > f64::EPSILON {
            node = 0;
        }
    }
    ctx.info("GetControlNode", &format!("Control Node located to index: {node}"), 6);
    ctx.sim.slots[ctx.slot]
        .params
        .insert(&format!("Control Node Index {i}"), Value::Integer(vec![node as i32]));
    Some(node)
}

/// `LuSolve(n, A, x)`: Gaussian elimination with partial pivoting; `a` is
/// row-major `n x n`.
pub fn lu_solve(n: usize, a: &mut [f64], x: &mut [f64]) -> Result<(), SolverError> {
    for k in 0..n {
        let piv = (k..n)
            .max_by(|&i, &j| a[i * n + k].abs().total_cmp(&a[j * n + k].abs()))
            .expect("k < n");
        if a[piv * n + k] == 0.0 {
            return Err(SolverError::fatal("LuSolve", "singular control sensitivity matrix"));
        }
        if piv != k {
            for j in 0..n {
                a.swap(k * n + j, piv * n + j);
            }
            x.swap(k, piv);
        }
        for i in k + 1..n {
            let m = a[i * n + k] / a[k * n + k];
            for j in k..n {
                a[i * n + j] -= m * a[k * n + j];
            }
            x[i] -= m * x[k];
        }
    }
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| a[k * n + j] * x[j]).sum();
        x[k] = (x[k] - s) / a[k * n + k];
    }
    Ok(())
}

/// `DefaultSolve` with `Apply Source Control`.
pub(crate) fn solve_controlled(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    if ctx.comm.size() > 1 {
        return Err(SolverError::fatal(CALLER, "Controlling of source terms implemented only in serial!"));
    }
    let p = ctx.params().clone();
    // `Control Use Loads`: the target and the sensitivities are the nodal
    // loads of the bulk system (CalculateLoads with NodalValues) rather
    // than the solution; the amplitude still moves the solution.
    let use_loads = p.logical("control use loads") == Some(true);
    if use_loads && p.logical("calculate boundary fluxes") == Some(true) {
        return Err(SolverError::Unsupported("Control Use Loads with Calculate Boundary Fluxes".into()));
    }
    let id = ctx.sim.slots[ctx.slot]
        .variable
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let (name, dofs) = {
        let v = ctx.sim.vars.by_id(id);
        (v.name.clone(), v.dofs)
    };
    let nc = p.integer("number of controls").unwrap_or(1).max(1) as usize;

    // PreSolve: the sources and their current amplitudes on the rhs.
    ctx.info(CALLER, "Applying controlled sources", 7);
    let mut f = Vec::with_capacity(nc);
    for i in 1..=nc {
        let mut amp = ctx.creal(&p, &numbered("control amplitude", i, nc))?;
        if amp.is_none() {
            amp = ctx.creal(&p, &numbered("initial control amplitude", i, nc))?;
        }
        let amp = amp.unwrap_or(0.0);
        let src = numbered(&format!("{name} control"), i, nc);
        ctx.info(CALLER, &format!("Computing source term for: {src}"), 7);
        let mut fi = nodal_sources(ctx, &src)?;
        for &(row, _) in &ctx.sim.slots[ctx.slot].asm.constrained {
            if let Some(x) = fi.get_mut(row as usize) {
                *x = 0.0;
            }
        }
        if amp.abs() > 1.0e-20 {
            let sys = ctx.sim.slots[ctx.slot].system.as_mut().ok_or_else(|| SolverError::fatal(CALLER, "no assembled system"))?;
            for (b, x) in sys.rhs.iter_mut().zip(&fi) {
                *b += amp * x;
            }
        }
        f.push(fi);
    }

    ctx.solve_system()?;

    // PostSolve: the amplitude changes.
    ctx.info(CALLER, "Dertermining source term amplitude", 7);
    let diag = p.logical("control diagonal") == Some(true);
    let dof0 = if dofs > 1 {
        p.integer("control target component")
            .ok_or_else(|| SolverError::fatal("ListGetInteger", "Requested property: [control target component] not found"))?
            as usize
    } else {
        1
    };
    let mut target = vec![0.0; nc];
    let mut cdof: Vec<Option<usize>> = vec![None; nc];
    for i in 1..=nc {
        let key = numbered("control target value", i, nc);
        target[i - 1] = ctx
            .creal(&p, &key)?
            .ok_or_else(|| SolverError::fatal("ListGetCReal", format!("Requested property: [{key}] not found")))?;
        if let Some(node) = control_node(ctx, i) {
            let v = ctx.sim.vars.by_id(id);
            cdof[i - 1] = v.slot(node as u32 - 1).map(|s| dofs * s + dof0 - 1);
        }
    }
    let extremum = cdof.iter().any(Option::is_none);
    if extremum && nc > 1 {
        return Err(SolverError::fatal(CALLER, format!("Extremum control cannot be used with {nc} controls!")));
    }
    if extremum && dofs > 1 {
        return Err(SolverError::Unsupported("extremum source control of a multi-dof variable".into()));
    }
    let mut sens = vec![0.0; nc * nc];
    let mut cval = vec![0.0; nc];
    let mut dx = Vec::new();
    let mut r0 = Vec::new();
    let schur = crate::solver::schur_matrix(ctx.sim, ctx.slot, ctx.params());
    for i in 0..nc {
        let (log, comm) = (ctx.log, ctx.comm);
        let sim = &mut *ctx.sim;
        let slot = &mut sim.slots[ctx.slot];
        let sys = slot.system.as_mut().expect("solved above");
        let mut b = f[i].clone();
        b.truncate(sys.matrix.nrows);
        dx = vec![0.0; sys.matrix.nrows];
        let bnorm = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        if bnorm > f64::MIN_POSITIVE {
            let env = crate::solver::BlockEnv {
                dofs: sim.vars.by_id(id).dofs,
                ndeg: sim.vars.by_id(id).dofs,
                alias: None,
                simulation: &sim.model.simulation,
                schur: schur.as_ref(),
                multigrid: None,
                p_degrees: None,
                precond: None, prec_values: None, limits: None, vanka: None,
            };
            solve_linear(&sim.backends.linear, &env, &slot.params, &mut sys.matrix, &mut b, &mut dx, bnorm, false, log, comm)?;
        }
        let x0 = &sim.vars.by_id(id).values;
        let dr;
        let (y0, dy): (&[f64], &[f64]) = if use_loads {
            let n = sys.matrix.nrows;
            let (values, rhs) = slot
                .asm
                .bulk
                .as_ref()
                .ok_or_else(|| SolverError::fatal("CalculateLoads", "\"BulkValues\" are not associated!"))?;
            let ndeg = sim.vars.by_id(id).dofs;
            if i == 0 {
                r0 = crate::loads::residual(&sys.matrix, ndeg, values, &x0[..n], &rhs[..n]);
            }
            // The control source stands in for BulkRhs.
            let mut fi = f[i].clone();
            fi.resize(n, 0.0);
            dr = crate::loads::residual(&sys.matrix, ndeg, values, &dx, &fi);
            (&r0, &dr)
        } else {
            (x0, &dx)
        };
        if extremum {
            let val = target[0];
            let mut mincand = f64::MAX;
            for j in 0..dy.len() {
                if dy[j].abs() < f64::MIN_POSITIVE {
                    continue;
                }
                let cand = (val - y0[j]) / dy[j];
                if cand.abs() < mincand.abs() {
                    mincand = cand;
                    sens[0] = dy[j];
                    cval[i] = y0[j];
                }
            }
            ctx.info(CALLER, "Extremum value is easiest found in dof: 0", 7);
        } else {
            for (j, c) in cdof.iter().enumerate() {
                if diag && j != i {
                    continue;
                }
                sens[j * nc + i] = dy[c.expect("not extremum")];
            }
            cval[i] = y0[cdof[i].expect("not extremum")];
        }
    }
    let mut dc: Vec<f64> = target.iter().zip(&cval).map(|(t, v)| t - v).collect();
    lu_solve(nc, &mut sens, &mut dc)?;
    if let Some(r) = ctx.creal(&p, "control relaxation factor")? {
        dc.iter_mut().for_each(|d| *d *= r);
    }
    for i in 1..=nc {
        let key = numbered("Control Amplitude", i, nc);
        let amp = ctx.creal(ctx.params(), &key)?.unwrap_or(0.0) + dc[i - 1];
        ctx.sim.slots[ctx.slot].params.insert(&key, Value::real(amp));
        let v = ctx.sim.vars.by_id_mut(id);
        for (x, d) in v.values.iter_mut().zip(&dx) {
            *x += dc[i - 1] * d;
        }
        v.values_changed = true;
        ctx.info(CALLER, &format!("Applied {key}: {}", crate::fortran_fmt::es(amp, 15, 6)), 5);
    }
    ctx.sync_model();
    Ok(ctx.convergence().map_or(0.0, |c| c.norm))
}


/// `ApplyExplicitControl` (SolveCore.F90:6441): for each of `Number Of
/// Controls`, the solver's field at its control node minus `Control Target
/// Value [i]`, kept in the global vector `cpar` that keywords may depend on.
pub(crate) fn apply_explicit_control(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "ApplyExplicitControl";
    let n = ctx.params().integer("number of controls").unwrap_or(0).max(0) as usize;
    if n == 0 {
        ctx.warn(CALLER, "Explicit control points requested but no controls available!");
        return Ok(());
    }
    let p = ctx.params();
    if p.get("control variable").is_some() || (1..=n).any(|i| p.get(&format!("control variable {i}")).is_some()) {
        return Err(SolverError::Unsupported("Control Variable other than the solver's (explicit control)".into()));
    }
    let id = ctx.sim.slots[ctx.slot]
        .variable
        .ok_or_else(|| SolverError::fatal("GetControlValue", "Could not find keyword for: Control Variable"))?;
    let mut vals = Vec::with_capacity(n);
    for i in 1..=n {
        let node = control_node(ctx, i).ok_or_else(|| SolverError::fatal("GetControlValue", "Could not find control node!"))?;
        let v = ctx.sim.vars.by_id(id);
        let dof = if v.dofs > 1 {
            ctx.params().integer("control target component").ok_or_else(|| {
                SolverError::fatal("ListGetInteger", "Requested property: [control target component] not found")
            })? as usize
        } else {
            1
        };
        // GetControlValue: -HUGE where this rank has no control node, then
        // ParallelReduction(val, 2), the maximum over the ranks.
        let mut val = if node == 0 {
            -f64::MAX
        } else {
            let s = v
                .slot(node as u32 - 1)
                .ok_or_else(|| SolverError::fatal("GetControlValue", "Could not find control node!"))?;
            v.values[v.dofs * s + dof - 1]
        };
        if ctx.comm.size() > 1 {
            let mut m = [val];
            ctx.comm.max_f64(&mut m);
            val = m[0];
        }
        let p = ctx.params().clone();
        let target = match ctx.creal(&p, "control target value")? {
            Some(t) => t,
            None => ctx.creal(&p, &format!("control target value {i}"))?.unwrap_or(0.0),
        };
        vals.push(val - target);
    }
    let cpar = match ctx.sim.vars.id("cpar") {
        Some(c) => c,
        None => ctx
            .sim
            .vars
            .add(crate::Variable::new("cpar", elmer_core::FieldKind::Global, n, None, vec![0.0; n]))?,
    };
    let c = ctx.sim.vars.by_id_mut(cpar);
    c.values[..n].copy_from_slice(&vals);
    c.values_changed = true;
    ctx.sim.publish_live();
    Ok(())
}

/// `ControlNonlinearSystem`'s `SAVE`d state between the solves of one
/// control cycle, and the `-rpar` keywords' coefficients.
#[derive(Clone, Debug, Default)]
pub(crate) struct NlControl {
    /// `iControl`: 0 at the start of a cycle, else the parameter varied in
    /// the solve under way.
    i_control: usize,
    x0: Vec<f64>,
    dx: Vec<Vec<f64>>,
    prev: Vec<f64>,
    target: Vec<f64>,
    cval: Vec<f64>,
    /// `cSens(j, i)` at `j * n + i`.
    sens: Vec<f64>,
    camp: Vec<f64>,
    /// 0-based dof of each control node.
    cdof: Vec<usize>,
    diag: bool,
    eps: f64,
    /// The solver keywords the `control:` namespace shadows, as they were.
    shadowed: Vec<(String, Option<Value>)>,
    /// `ptr % coeff` of each `-rpar` keyword (by index into `model.rpar`)
    /// with the value it multiplies.
    coeff: std::collections::BTreeMap<usize, (Value, f64)>,
}

/// `ListSetParameters(Model, partag, val, mult)` for `partag > 0`: the
/// `-rpar partag` keywords of every section get `coeff = val * coeff` (or
/// `val`), and read as `coeff` times their value.
pub(crate) fn list_set_parameters(
    sim: &mut crate::sim::Simulation,
    partag: usize,
    val: f64,
    mult: bool,
    log: &dyn elmer_core::Logger,
) -> Result<(), SolverError> {
    log.info("ListSetParameters", &format!("Setting variation to parameter: {partag}"), 12);
    let mut cnt = 0;
    for (k, (sec, id, key, tag)) in sim.model.rpar.clone().into_iter().enumerate() {
        if usize::try_from(tag).ok() != Some(partag) {
            continue;
        }
        let Some(cur) = sim.model.rpar_section_mut(sec, id).and_then(|p| p.0.get_mut(&key)) else { continue };
        let (orig, coeff) = sim.nl_control.coeff.entry(k).or_insert_with(|| (cur.clone(), 1.0));
        *coeff = if mult { val * *coeff } else { val };
        let mut v = orig.clone();
        match &mut v {
            Value::Real { data, .. } => data.iter_mut().for_each(|x| *x *= *coeff),
            _ => return Err(SolverError::Unsupported(format!("-rpar on \"{key}\", not a constant real"))),
        }
        *cur = v;
        cnt += 1;
    }
    if cnt > 0 {
        log.info("ListSetParameters", &format!("Scaled number of parameters: {cnt}"), 6);
    } else {
        log.warn("ListSetParameters", "No parameters were altered!");
    }
    Ok(())
}

/// `DefaultSolve` with `Apply Nonlinear Control` (`ControlNonlinearSystem`,
/// SolveCore.F90:6720): over `Number Of Controls + 1` successive solves the
/// first gives the base solution `x0`; each of the others solves with its
/// `-rpar` parameter scaled by `1 + Control Epsilon`, from the solution
/// before the cycle, for the sensitivities of the control nodes' values.
/// After the last the parameters are scaled by `1 + dc` (`LuSolve` of the
/// sensitivities for the targets) and the solution moves to `x0 + sum dc_i
/// dx_i`. The varied solves skip the nonlinear change and do not advance
/// the nonlinear iteration (the `control:` namespace).
pub(crate) fn solve_nonlinear_controlled(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    const CALLER: &str = "ControlNonlinearSystem";
    if ctx.comm.size() > 1 {
        return Err(SolverError::fatal(CALLER, "Controlling of source terms implemented only in serial!"));
    }
    let p = ctx.params().clone();
    for k in ["apply source control", "control use loads"] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("Apply Nonlinear Control with {k}")));
        }
    }
    let id = ctx.sim.slots[ctx.slot]
        .variable
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let dofs = ctx.sim.vars.by_id(id).dofs;
    let nc = p.integer("number of controls").unwrap_or(1).max(1) as usize;
    let log = ctx.log;

    // PreSolve.
    let ic = ctx.sim.nl_control.i_control;
    if ic == 0 {
        ctx.info(CALLER, "Applying controlled sources", 7);
        let dof0 = if dofs > 1 {
            p.integer("control target component")
                .ok_or_else(|| SolverError::fatal("ListGetInteger", "Requested property: [control target component] not found"))?
                as usize
        } else {
            1
        };
        let mut target = vec![0.0; nc];
        let mut cdof = vec![0; nc];
        for j in 1..=nc {
            let key = numbered("control target value", j, nc);
            target[j - 1] = ctx
                .creal(&p, &key)?
                .ok_or_else(|| SolverError::fatal("ListGetCReal", format!("Requested property: [{key}] not found")))?;
            let slot = control_node(ctx, j).and_then(|node| ctx.sim.vars.by_id(id).slot((node as u32).checked_sub(1)?));
            cdof[j - 1] = dofs * slot.ok_or_else(|| SolverError::Unsupported(format!("{CALLER}: control {j} without a control node")))? + dof0 - 1;
        }
        let eps = ctx.creal(&p, "control epsilon")?.unwrap_or(0.01);
        let x = ctx.sim.vars.by_id(id).values.clone();
        let n = x.len();
        ctx.sim.nl_control = NlControl {
            i_control: 0,
            x0: vec![0.0; n],
            dx: vec![vec![0.0; n]; nc],
            prev: x,
            target,
            cval: vec![0.0; nc],
            sens: vec![0.0; nc * nc],
            camp: vec![1.0; nc],
            cdof,
            diag: p.logical("control diagonal") == Some(true),
            eps,
            shadowed: Vec::new(),
            coeff: std::mem::take(&mut ctx.sim.nl_control.coeff),
        };
    } else if ic == 1 {
        // ListPushNameSpace('control:') with its two keywords.
        let params = &mut ctx.sim.slots[ctx.slot].params;
        let mut shadowed = Vec::new();
        for k in ["Skip Compute Nonlinear Change", "Skip Advance Nonlinear iter"] {
            shadowed.push((k.to_string(), params.get(k).cloned()));
            params.insert(k, Value::Logical(true));
        }
        ctx.sim.nl_control.shadowed = shadowed;
    }

    ctx.solve_system()?;

    // PostSolve.
    let x = ctx.sim.vars.by_id(id).values.clone();
    if ic == 0 {
        ctx.sim.nl_control.x0 = x;
    } else {
        let eps = ctx.sim.nl_control.eps;
        list_set_parameters(ctx.sim, ic, 1.0 / (1.0 + eps), true, log)?;
        let st = &mut ctx.sim.nl_control;
        let dx: Vec<f64> = x.iter().zip(&st.x0).map(|(a, b)| a - b).collect();
        for j in 0..nc {
            if st.diag && j != ic - 1 {
                continue;
            }
            st.sens[j * nc + ic - 1] = dx[st.cdof[j]] / eps;
        }
        st.cval[ic - 1] = st.x0[st.cdof[ic - 1]];
        st.dx[ic - 1] = dx;
    }
    if ic == nc {
        ctx.info(CALLER, "Dertermining source term amplitude", 7);
        let st = &mut ctx.sim.nl_control;
        let mut dc: Vec<f64> = st.target.iter().zip(&st.cval).map(|(t, v)| t - v).collect();
        let mut sens = st.sens.clone();
        lu_solve(nc, &mut sens, &mut dc)?;
        if let Some(r) = ctx.creal(&p, "control relaxation factor")? {
            dc.iter_mut().for_each(|d| *d *= r);
        }
        let mut x = ctx.sim.nl_control.x0.clone();
        // `str` is built with iControl, not jControl, as the Fortran.
        let key = numbered("Control Amplitude", ic, nc);
        for j in 0..nc {
            let amp = ctx.creal(ctx.params(), &key)?.unwrap_or(1.0);
            let val = 1.0 + dc[j];
            ctx.sim.nl_control.camp[j] = val * amp;
            list_set_parameters(ctx.sim, j + 1, val, true, log)?;
            let camp = ctx.sim.nl_control.camp[j];
            ctx.sim.slots[ctx.slot].params.insert(&key, Value::real(camp));
            for (xi, d) in x.iter_mut().zip(&ctx.sim.nl_control.dx[j]) {
                *xi += dc[j] * d;
            }
            let shown = ctx.sim.nl_control.camp[ic - 1];
            ctx.info(CALLER, &format!("Applied {key}: {}", crate::fortran_fmt::es(shown, 15, 6)), 5);
        }
        let v = ctx.sim.vars.by_id_mut(id);
        v.values = x;
        v.values_changed = true;
        // ListPopNamespace().
        let shadowed = std::mem::take(&mut ctx.sim.nl_control.shadowed);
        let params = &mut ctx.sim.slots[ctx.slot].params;
        for (k, v) in shadowed {
            match v {
                Some(v) => {
                    params.insert(&k, v);
                }
                None => {
                    params.0.remove(&elmer_core::normalize_key(&k));
                }
            }
        }
        let coeff = std::mem::take(&mut ctx.sim.nl_control.coeff);
        ctx.sim.nl_control = NlControl { coeff, ..Default::default() };
    } else {
        ctx.sim.nl_control.i_control = ic + 1;
        let eps = ctx.sim.nl_control.eps;
        list_set_parameters(ctx.sim, ic + 1, 1.0 + eps, true, log)?;
        let v = ctx.sim.vars.by_id_mut(id);
        v.values.clone_from(&ctx.sim.nl_control.prev);
        v.values_changed = true;
    }
    ctx.sync_model();
    ctx.info(CALLER, "All done for now", 15);
    Ok(ctx.convergence().map_or(0.0, |c| c.norm))
}
