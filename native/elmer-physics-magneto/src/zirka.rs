//! `ZirkaUtils` (ZirkaHysteresis.F90:795-1229) for the 2D solvers:
//! `InitHysteresis`, `DriveHysteresis`, `GetZirkaHBAtIP`
//! (MagnetoDynamics2D.F90:1419) and `GetHystereticMFS`, over the model
//! state of [`elmer_solver::zirka`].
//!
//! Refused: a `Zirka Material` other than a logical, an input `Zirka
//! Initialized`, Zirka materials naming different `Zirka Variable`s, curves
//! without an initial state (neither `Zirka Init Sequence` nor `Init to
//! Zero`: Elmer then evaluates a cache it never built), and a Zirka
//! element's Gauss point outside the variable (Elmer then keeps the
//! previous point's H).

use elmer_core::{ElemId, ParamMap, Params, Value};
use elmer_solver::zirka::{create_ip_variable, ip_index, HysteresisModel, MasterCurve, MasterInit, SplineLoop, ZirkaAbc};
use elmer_solver::{SolverCtx, SolverError, VarId};

use crate::mgdyn2d::points;

const CALLER: &str = "InitHysteresis";

/// `default_zirka_variable_name`.
const DEFAULT_VARIABLE: &str = "zirka_ipvar";

/// `n_dir_default`.
const N_DIR_DEFAULT: usize = 8;

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("Zirka hysteresis: {}", what.into()))
}

/// `ListGetLogical(Material, 'zirka material')`.
pub(crate) fn is_zirka(m: &ParamMap) -> bool {
    m.logical("zirka material") == Some(true)
}

/// Whether any material sets `Zirka Material` (`ListGetLogicalAnyMaterial`).
pub(crate) fn any_zirka(ctx: &SolverCtx<'_>) -> bool {
    ctx.sim.model.materials.iter().any(is_zirka)
}

/// The 0-based material index of element `e`.
fn material_index(ctx: &SolverCtx<'_>, e: ElemId) -> Option<usize> {
    let bp = ctx.body_params(e)?;
    bp.body.integer("material").filter(|&m| m >= 1).map(|m| m as usize - 1)
}

/// `Zirka variable`, else `zirka_ipvar` (`GetZirkaVariable`).
fn variable_name(m: &ParamMap) -> String {
    m.string("zirka variable").unwrap_or(DEFAULT_VARIABLE).to_string()
}

/// `GetConstRealArray`: the rows of a constant real array.
fn real_rows(m: &ParamMap, key: &str) -> Result<Option<(usize, usize, Vec<f64>)>, SolverError> {
    match m.get(key) {
        None => Ok(None),
        Some(Value::Real { rows, cols, data }) => Ok(Some((*rows, *cols, data.clone()))),
        Some(_) => Err(unsupported(format!("'{key}' that is not a constant real array"))),
    }
}

/// A `(N,2)` (or wider) curve as `(B, H)` rows.
fn bh_curve(m: &ParamMap, key: &str, name: &str) -> Result<Vec<[f64; 2]>, SolverError> {
    let (rows, cols, data) = real_rows(m, key)?.ok_or_else(|| SolverError::fatal(CALLER, format!("{name} not found")))?;
    if cols < 2 {
        return Err(SolverError::fatal(CALLER, format!("{name} needs two columns")));
    }
    Ok((0..rows).map(|i| [data[i * cols], data[i * cols + 1]]).collect())
}

/// The Zirka variable of the materials, after checking they agree.
fn zirka_variable(ctx: &SolverCtx<'_>) -> Result<Option<VarId>, SolverError> {
    let mut name: Option<String> = None;
    for m in ctx.sim.model.materials.iter().filter(|m| is_zirka(m)) {
        let n = variable_name(m);
        if name.as_ref().is_some_and(|x| !x.eq_ignore_ascii_case(&n)) {
            return Err(unsupported("Zirka materials with different 'Zirka Variable's"));
        }
        name = Some(n);
    }
    Ok(name.and_then(|n| ctx.sim.vars.id(&n)))
}

/// `InitHysteresis` (ZirkaHysteresis.F90:807), on each call of the solver:
/// the models of the Zirka materials not yet initialised and, at each
/// Gauss point of the solver's elements in them, `Zirka Directions` master
/// curves along `(sin phi, cos phi)`, `phi = (i-1) pi / n_dir`.
pub(crate) fn init_hysteresis(ctx: &mut SolverCtx<'_>, elems: &[ElemId]) -> Result<(), SolverError> {
    let (mut n_zirka, mut n_initialized) = (0usize, 0usize);
    let mut hystvar: Option<VarId> = None;
    let n_mat = ctx.sim.model.materials.len();
    for n in 0..n_mat {
        let mat = &ctx.sim.model.materials[n];
        match mat.get("zirka material") {
            None | Some(Value::Logical(false)) => continue,
            Some(Value::Logical(true)) => {}
            Some(_) => return Err(unsupported("a 'Zirka Material' that is not a logical")),
        }
        if mat.get("zirka initialized").is_some() {
            return Err(unsupported("'Zirka Initialized' given in the input"));
        }
        n_zirka += 1;
        if ctx.sim.zirka.initialized.contains(&n) {
            n_initialized += 1;
            continue;
        }
        zirka_variable(ctx)?;
        let mat = &ctx.sim.model.materials[n];
        let name = variable_name(mat);
        let n_dir = match mat.integer("zirka directions").or_else(|| mat.integer("n_dir")) {
            Some(k) if k >= 1 => k as usize,
            Some(k) => return Err(SolverError::fatal(CALLER, format!("Zirka Directions = {k}"))),
            None => N_DIR_DEFAULT,
        };
        let asc = bh_curve(mat, "ascending bh curve", "Ascending BH curve")?;
        let single = bh_curve(mat, "single valued bh curve", "Single valued BH curve")?;
        let cache_subsample = match mat.integer("zirka spline cache subsample") {
            Some(k) if k >= 1 => k as usize,
            Some(k) => return Err(unsupported(format!("Zirka Spline Cache Subsample = {k}"))),
            None => 2,
        };
        let mut abc = ZirkaAbc::default();
        if let Some((rows, cols, data)) = real_rows(mat, "zirka model coefficients")? {
            if rows == 4 {
                for k in 0..4 {
                    abc.coeffs[k] = data[k * cols];
                }
            }
        }
        if let Some(b) = mat.real("zirka model b multiplier") {
            abc.b_mult = b;
        }
        if let Some(c) = mat.real("zirka model c multiplier") {
            abc.c_mult = c;
        }
        let masterloop = SplineLoop::new(&asc, &single)?;
        // GetZirkaVariable, else CreateZirkaVariable.
        let var = match ctx.sim.vars.id(&name) {
            Some(v) => v,
            None => create_ip_variable(ctx, &name)?,
        };
        let v = ctx.sim.vars.by_id(var);
        if v.kind != elmer_core::FieldKind::Ip {
            return Err(SolverError::fatal("GetIpCount", "Variable is not of type gauss points!"));
        }
        let ip_count = v.values.len() / v.dofs.max(1);
        hystvar = Some(var);
        ctx.sim
            .zirka
            .models
            .insert(n, HysteresisModel { masterloop, abc, cache_subsample, n_dir, curves: vec![None; ip_count] });
    }
    if n_zirka != n_initialized {
        for &e in elems {
            let Some(mi) = material_index(ctx, e) else { continue };
            let Some(mat) = ctx.sim.model.materials.get(mi) else { continue };
            if mat.get("zirka material").is_none() || ctx.sim.zirka.initialized.contains(&mi) {
                continue;
            }
            let init = match real_rows(mat, "zirka init sequence")? {
                Some((rows, cols, data)) => MasterInit::Sequence((0..rows).map(|i| data[i * cols]).collect()),
                None if mat.logical("init to zero") == Some(true) => MasterInit::Zero,
                None => return Err(unsupported("a Zirka material with neither 'Zirka Init Sequence' nor 'Init to Zero'")),
            };
            if !ctx.sim.zirka.models.contains_key(&mi) {
                // 'zirkamodel is not associated, cycling'.
                continue;
            }
            let Some(var) = hystvar else { continue };
            let etype = ctx.mesh.element(e).etype;
            let n_ip = elmer_fe::quadrature::gauss_points(etype, None).map_err(|x| SolverError::fatal(CALLER, x.to_string()))?.len();
            let ips: Vec<usize> = (0..n_ip).filter_map(|t| ip_index(ctx, var, e, t)).collect();
            let model = ctx.sim.zirka.models.get_mut(&mi).expect("checked above");
            for ip in ips {
                let mut cs = Vec::with_capacity(model.n_dir);
                for i in 1..=model.n_dir {
                    // phi = (i-1.0)*pi/n_dir.
                    let phi = (i as f64 - 1.0) * std::f64::consts::PI / model.n_dir as f64;
                    cs.push(MasterCurve::new(&model.masterloop, &model.abc, &init, [phi.sin(), phi.cos(), 0.0], model.cache_subsample)?);
                }
                if ip >= model.curves.len() {
                    return Err(SolverError::fatal(CALLER, "integration point index past the Zirka variable"));
                }
                model.curves[ip] = Some(cs);
            }
        }
    }
    for n in 0..n_mat {
        if ctx.sim.model.materials[n].get("zirka material").is_some() && !ctx.sim.zirka.initialized.contains(&n) {
            ctx.sim.zirka.initialized.push(n);
        }
    }
    ctx.info(
        "InitHysteresis",
        &format!("Found {n_zirka} Zirka hysteresis models and skipped initialization of {n_initialized}"),
        10,
    );
    Ok(())
}

/// The element's potential at its nodes (`GetLocalSolution`).
pub(crate) fn local_solution(ctx: &SolverCtx<'_>, var: VarId, e: ElemId) -> Vec<f64> {
    let v = ctx.sim.vars.by_id(var);
    ctx.mesh.element(e).nodes.iter().map(|&k| v.slot(k).map_or(0.0, |s| v.values[s * v.dofs])).collect()
}

/// `MATMUL(POT, dBasisdx)`.
fn agrad(pot: &[f64], db: &[[f64; 3]]) -> [f64; 3] {
    let mut g = [0.0; 3];
    for (j, gj) in g.iter_mut().enumerate() {
        for (p, d) in pot.iter().zip(db) {
            *gj += p * d[j];
        }
    }
    g
}

/// The model and variable of a Zirka element.
fn model_of<'c>(ctx: &'c SolverCtx<'_>, e: ElemId) -> Result<(&'c HysteresisModel, VarId), SolverError> {
    let mi = material_index(ctx, e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?;
    let model = ctx
        .sim
        .zirka
        .models
        .get(&mi)
        .ok_or_else(|| SolverError::fatal(CALLER, format!("no Zirka model of material {}", mi + 1)))?;
    let var = zirka_variable(ctx)?.ok_or_else(|| SolverError::fatal(CALLER, "the Zirka variable does not exist"))?;
    Ok((model, var))
}

/// `H` and `dH/dB` at Gauss point `t` of Zirka element `e` from the cached
/// curves (`GetZirkaHBAtIP`, MagnetoDynamics2D.F90:1419): the sum over the
/// directions `B0` of `H(B . B0) B0` and `dH B0 B0^T`.
pub(crate) fn hb_at_ip(ctx: &SolverCtx<'_>, e: ElemId, t: usize, b_ip: [f64; 2]) -> Result<([f64; 2], [[f64; 2]; 2]), SolverError> {
    let (model, var) = model_of(ctx, e)?;
    let ip = ip_index(ctx, var, e, t)
        .ok_or_else(|| unsupported(format!("a Gauss point of element {} outside the Zirka variable", e.0 + 1)))?;
    let mut h = [0.0; 2];
    let mut dhdb = [[0.0; 2]; 2];
    for mc in model.curves_at(ip)? {
        let b0 = mc.b0;
        let bdir = b_ip[0] * b0[0] + b_ip[1] * b0[1];
        let (hd, dh) = mc.eval_cached(bdir)?;
        for k in 0..2 {
            h[k] += hd * b0[k];
        }
        for k in 0..2 {
            for l in 0..2 {
                dhdb[k][l] += dh * b0[k] * b0[l];
            }
        }
    }
    Ok((h, dhdb))
}

/// `DriveHysteresis` (ZirkaHysteresis.F90:1055): after the solve, moves
/// the curves of every Gauss point of the Zirka elements to
/// `B = (dA/dy, -dA/dx)` (the Cartesian form, in axial symmetry too).
pub(crate) fn drive_hysteresis(ctx: &mut SolverCtx<'_>, pvar: VarId, elems: &[ElemId]) -> Result<(), SolverError> {
    for &e in elems {
        let Some(mi) = material_index(ctx, e) else { continue };
        if !ctx.sim.model.materials.get(mi).is_some_and(is_zirka) {
            continue;
        }
        let (_, var) = model_of(ctx, e)?;
        let pot = local_solution(ctx, pvar, e);
        let el = ctx.mesh.element(e);
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let mut drives = Vec::new();
        for (t, pt) in points(el.etype, &xyz, false)?.iter().enumerate() {
            let Some(ip) = ip_index(ctx, var, e, t) else { continue };
            let g = agrad(&pot, &pt.dbasis[..pot.len()]);
            drives.push((ip, [g[1], -g[0], 0.0]));
        }
        let model = ctx.sim.zirka.models.get_mut(&mi).expect("model_of found it");
        for (ip, b) in drives {
            model.drive_ip(ip, b)?;
        }
    }
    Ok(())
}

/// `GetHystereticMFS` (ZirkaHysteresis.F90:1149): the Zirka field strength
/// `s detJ H Basis(p)` of element `e` (`detJ x` and the axisymmetric B in
/// axial symmetry), to add to the two first components of the field
/// strength load. `None` when the element is not of a Zirka material.
pub(crate) fn hysteretic_mfs(ctx: &SolverCtx<'_>, pvar: VarId, e: ElemId, axi: bool) -> Result<Option<Vec<[f64; 2]>>, SolverError> {
    let Some(mi) = material_index(ctx, e) else { return Ok(None) };
    if !ctx.sim.model.materials.get(mi).is_some_and(is_zirka) {
        return Ok(None);
    }
    let (model, var) = model_of(ctx, e)?;
    let pot = local_solution(ctx, pvar, e);
    let el = ctx.mesh.element(e);
    let n = el.nodes.len();
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let mut force = vec![[0.0; 2]; n];
    for (t, pt) in points(el.etype, &xyz, axi)?.iter().enumerate() {
        let Some(ip) = ip_index(ctx, var, e, t) else { continue };
        let basis = &pt.basis[..n];
        let g = agrad(&pot, &pt.dbasis[..n]);
        let mut b_ip = [g[1], -g[0]];
        if axi {
            let alocal: f64 = pot.iter().zip(basis).fold(0.0, |a, (p, b)| a + p * b);
            b_ip = [-b_ip[0], -b_ip[1]];
            b_ip[1] += alocal / pt.x;
        }
        let mut h = [0.0; 2];
        for mc in model.curves_at(ip)? {
            let b0 = mc.b0;
            let (hd, _) = mc.eval_cached(b_ip[0] * b0[0] + b_ip[1] * b0[1])?;
            for k in 0..2 {
                h[k] += hd * b0[k];
            }
        }
        for p in 0..n {
            for k in 0..2 {
                force[p][k] += pt.s_detj * h[k] * basis[p];
            }
        }
    }
    Ok(Some(force))
}
