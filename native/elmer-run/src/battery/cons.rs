//! `ElectrolyteCons` (ElectrolyteCons.F90) and `SolidPhaseCons`
//! (SolidPhaseCons.F90): the concentrations of the electrolyte and of the
//! solid phase.

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, Value};
use elmer_fe::gauss_points_rel;
use elmer_solver::fortran_fmt::{es, g};
use elmer_solver::{Solver, SolverCtx, SolverError};

use super::pot::{all_in, dot, gather, grad_dot};
use super::{
    butler_volmer_update, coordinate_dim, creal, creal_or0, electrolyte_flux_scaling, extreme_nodes, initialize_battery,
    integration_points_rule, main_vars, material_of, perm, solid_flux_scaling, unsupported, var, var_mut, variable_range,
    with_state,
};

pub(super) fn electrolyte_factory(_p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(ElectrolyteCons { visited_times: 0 }))
}

pub(super) fn solid_factory(p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    for key in ["maximum local change speed", "potential relaxation factor", "fix potential"] {
        if p.get(key).is_some() {
            return Err(unsupported(&format!("SolidPhaseCons with `{key}`")));
        }
    }
    Ok(Box::new(SolidPhaseCons))
}

fn header(ctx: &SolverCtx<'_>, caller: &str, what: &str, dashes: usize) {
    let line = "-".repeat(dashes);
    ctx.info(caller, &line, 4);
    ctx.info(caller, what, 4);
    ctx.info(caller, &line, 4);
}

struct ElectrolyteCons {
    /// `VisitedTimes` (an implicitly `SAVE`d local).
    visited_times: i32,
}

impl Solver for ElectrolyteCons {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "ElectrolyteCons";
        header(ctx, CALLER, "Solving concentration of electrolyte phase", 48);
        with_state(|st| initialize_battery(ctx, st))?;
        ctx.default_start()?;
        let cdim = coordinate_dim(ctx)?;
        let maxiter = ctx.params().integer("nonlinear system max iterations").map_or(1, |n| n.max(1));
        let newton = ctx.params().logical("linearize flux") == Some(true);
        if ctx.params().string("variable").map(elmer_core::normalize_key).as_deref() != Some("ce") {
            return Err(SolverError::fatal(CALLER, "This solver should own \"Ce\""));
        }
        self.visited_times += 1;
        if self.visited_times < ctx.params().integer("number of passive visits").unwrap_or(0) {
            return Ok(());
        }
        if ctx.params().logical("use solid phase relaxation") == Some(true) {
            let r = creal(ctx.simulation_params(), "res: concentration relax")?
                .ok_or_else(|| SolverError::fatal("ListGetConstReal", "Requested property \"res: concentration relax\" not found"))?;
            ctx.set_param("Nonlinear System Relaxation Factor", Value::real(r));
        }
        let bulk: Vec<ElemId> = ctx.active_elements().collect();
        for iter in 1..=maxiter {
            if maxiter > 1 {
                ctx.info(CALLER, &format!("Nonlinear system iteration: {iter}"), 5);
            }
            let ce = var(main_vars(ctx), "ce")?.clone();
            variable_range(ctx, &ce, 7, None);
            let n = ce.values.iter().filter(|&&c| c < 0.0).count();
            if n > 0 {
                return Err(SolverError::fatal(CALLER, format!("Number of negative concentrations: {n}")));
            }
            with_state(|st| butler_volmer_update(ctx, st))?;
            let mean_flux = with_state(|st| st.use_mean_flux);
            if mean_flux {
                let j = var(main_vars(ctx), "jli")?.values.clone();
                with_state(|st| st.jli0 = j);
            }
            if newton && main_vars(ctx).get("djli dce").is_none() {
                return Err(SolverError::fatal("ButlerVolmer", "Variable \"dJli dCe\" not present!"));
            }
            ctx.default_initialize()?;
            for &e in &bulk {
                let mut local = local_matrix_ce(ctx, e, cdim, newton, mean_flux)?;
                if transient {
                    ctx.default_first_order_time(&mut local, e, dt)?;
                }
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
            let ce = var(main_vars(ctx), "ce")?.clone();
            variable_range(ctx, &ce, 8, None);
        }
        ctx.default_finish()?;
        Ok(())
    }
}

/// `LocalMatrix` of ElectrolyteCons.F90: Eq. (3.6) of the thesis.
fn local_matrix_ce(ctx: &mut SolverCtx<'_>, e: ElemId, cdim: usize, newton: bool, mean_flux: bool) -> Result<LocalSystem, SolverError> {
    let el = ctx.mesh.element(e);
    let (code, nodes) = (el.etype.0, el.nodes.to_vec());
    let xyz: Vec<[f64; 3]> = nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nd = nodes.len();
    let m = ctx.body_params(e).and_then(|b| b.material).cloned().unwrap_or_default();
    let eps = creal_or0(&m, "electrolyte volume fraction")?;
    let diff = creal_or0(&m, "electrolyte diffusion coefficient")?;
    let diff_ce = if ctx.params().logical("use effective diffusion") == Some(true) { diff * eps } else { diff };
    let have_source = all_in(ctx, "jli", &nodes)?;
    let mut flux_coeff = 0.0;
    let (mut src, mut sens, mut ce) = (Vec::new(), Vec::new(), Vec::new());
    if have_source {
        flux_coeff = with_state(|st| electrolyte_flux_scaling(&ctx.sim.model, st))?;
        src = gather(ctx, "jli", &nodes)?;
        if mean_flux {
            let jv = var(main_vars(ctx), "jli")?;
            let idx: Vec<usize> = nodes.iter().map(|&n| perm(jv, n).expect("checked")).collect();
            with_state(|st| {
                for (s, &k) in src.iter_mut().zip(&idx) {
                    *s = 0.5 * (*s + st.jli0[k]);
                }
            });
        }
        if newton {
            sens = gather(ctx, "djli dce", &nodes)?;
            ce = gather(ctx, "ce", &nodes)?;
        }
    }
    let mut local = LocalSystem::zeros(nd);
    let mut mass = vec![0.0; nd * nd];
    let rule = elmer_fe::gauss_points(elmer_core::ElementType(code), None).map_err(|x| SolverError::fatal("GaussPoints", x.to_string()))?;
    for ip in integration_points_rule(code, &xyz, cdim, &rule, false)? {
        let (b, gr, w) = (&ip.basis[..nd], &ip.dbasis, ip.weight);
        for p in 0..nd {
            for q in 0..nd {
                local.stiff[p * nd + q] += w * diff_ce * grad_dot(gr, p, q);
            }
        }
        for p in 0..nd {
            for q in 0..nd {
                mass[p * nd + q] += w * eps * b[p] * b[q];
            }
        }
        if have_source {
            let mut s = dot(b, &src);
            if newton {
                let mut sa = dot(b, &sens);
                if mean_flux {
                    sa *= 0.5;
                }
                let ca = dot(b, &ce);
                s -= sa * ca;
                for p in 0..nd {
                    for q in 0..nd {
                        local.stiff[p * nd + q] -= w * flux_coeff * sa * b[p] * b[q];
                    }
                }
            }
            for p in 0..nd {
                local.force[p] += w * flux_coeff * s * b[p];
            }
        }
    }
    local.mass = Some(mass);
    Ok(local)
}

/// The `SAVE`d state of SolidPhaseCons and the `Cs Profile` field it keeps
/// on the first mesh (`CsFullVar`): the 1D profile of every `Cs` node, one
/// stride of `dofs` values per node.
#[derive(Default)]
pub(crate) struct SpcSaved {
    visited: bool,
    visited_times: i32,
    prev_timestep: Option<i64>,
    pub(super) j_left: usize,
    pub(super) j_right: usize,
    cs_nodes: usize,
    pub(super) dofs: usize,
    pub(super) full: Vec<f64>,
    full_prev: Vec<Vec<f64>>,
}

struct SolidPhaseCons;

/// `Solver % Matrix` after `LocalAssembly1D` (`CopyBulkMatrix( Amat,
/// BulkMass = .TRUE. )`).
struct Bulk {
    values: Vec<f64>,
    rhs: Vec<f64>,
    mass: Option<Vec<f64>>,
}

const ONEDIM: &str = "cs onedim";

impl Solver for SolidPhaseCons {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "SolidPhaseCons";
        header(ctx, CALLER, "Solving 1D evolution equation for each solid phase node", 55);
        with_state(|st| initialize_battery(ctx, st))?;
        let params = ctx.params().clone();
        let dofs = ctx.mesh.n_nodes();
        let elems = ctx.mesh.n_bulk();
        if params.string("variable").map(elmer_core::normalize_key).as_deref() != Some(ONEDIM) {
            return Err(SolverError::fatal(CALLER, "This solver should own \"Cs OneDim\""));
        }
        let maxiter = params.integer("nonlinear system max iterations").unwrap_or(1);
        let relax = creal(&params, "nonlinear system relaxation factor")?;
        let ss_relax0 = creal(&params, "solid phase relaxation factor")?;
        let do_ss_relax = ss_relax0.is_some();
        let ss_relax0 = ss_relax0.unwrap_or(1.0);
        let prev_ss_relax = ss_relax0;
        let nonlin_tol = creal_or0(&params, "nonlinear system convergence tolerance")?;
        let dxlimg = creal(&params, "maximum global change speed")?.map(|v| dt * v);
        let cdim = coordinate_dim(ctx)?;

        let first = with_state(|st| !st.spc.visited);
        if first {
            ctx.info(CALLER, &format!("Local mesh has {dofs} nodes and {elems} elements"), 4);
            let v = ctx.sim.vars.get(ONEDIM).ok_or_else(|| SolverError::fatal(CALLER, "no variable \"Cs OneDim\""))?;
            if v.values.len() != dofs {
                return Err(SolverError::fatal(
                    CALLER,
                    format!("Size of variable \"{}\" should be equal to number of 1D mesh nodes!", v.name),
                ));
            }
            let nprev = v.prev_values.len();
            let sub_x = with_state(|st| st.sub_x.clone());
            let (il, ir) = extreme_nodes(&sub_x);
            let jl = perm(v, il).ok_or_else(|| SolverError::fatal(CALLER, "left end outside the 1D system"))?;
            let jr = perm(v, ir).ok_or_else(|| SolverError::fatal(CALLER, "right end outside the 1D system"))?;
            ctx.info(CALLER, "Allocating full solution for solid phase", 8);
            if params.logical("save solid phase profile") == Some(true) {
                return Err(unsupported("SolidPhaseCons with `Save Solid Phase Profile` (the `Cs Profile` output)"));
            }
            let cs = var(main_vars(ctx), "cs")?.values.clone();
            let mut full = vec![0.0; cs.len() * dofs];
            for (i, &c) in cs.iter().enumerate() {
                full[i * dofs..(i + 1) * dofs].fill(c);
            }
            if let Some(ci) = main_vars(ctx).get_mut("cs init") {
                ci.values.clone_from(&cs);
            }
            with_state(|st| {
                let s = &mut st.spc;
                s.full_prev = vec![full.clone(); nprev];
                s.full = full;
                s.cs_nodes = cs.len();
                s.dofs = dofs;
                s.j_left = jl;
                s.j_right = jr;
                s.visited = true;
            });
        }
        let visited_times = with_state(|st| {
            st.spc.visited_times += 1;
            st.spc.visited_times
        });
        if visited_times < params.integer("number of passive visits").unwrap_or(0) {
            return Ok(());
        }
        let post_fix = params.logical("check material balance") == Some(true);
        let mut minfluxerr = f64::MAX;
        let mut maxfluxerr = -f64::MAX;
        let timestep = ctx.sim.vars.scalar("timestep").unwrap_or(0.0) as i64;
        let moved = with_state(|st| {
            let s = &mut st.spc;
            if s.prev_timestep == Some(timestep) {
                return false;
            }
            s.prev_timestep = Some(timestep);
            if timestep > 1 {
                for i in (1..s.full_prev.len()).rev() {
                    s.full_prev[i] = s.full_prev[i - 1].clone();
                }
                if let Some(p) = s.full_prev.first_mut() {
                    p.clone_from(&s.full);
                }
                return true;
            }
            false
        });
        if moved {
            ctx.info(CALLER, &format!("Moving concentration forward in time: {timestep}"), 4);
        }
        let mut newton = params.logical("linearize flux") == Some(true);
        let newton_const = params.logical("linearize flux average") == Some(true);
        let newton_coeff = creal(&params, "linearize flux multiplier")?.unwrap_or(1.0);
        if newton_const {
            newton = true;
        }
        let fullx0 = if do_ss_relax || dxlimg.is_some() { with_state(|st| st.spc.full.clone()) } else { Vec::new() };
        let (j_right, cs_nodes) = with_state(|st| (st.spc.j_right, st.spc.cs_nodes));
        let (mean_flux, main_elems) = with_state(|st| (st.use_mean_flux, st.main.elems.clone()));
        let cs_var = var(main_vars(ctx), "cs")?.clone();
        let n_main = with_state(|st| st.main.x.len());

        let mut dxmax;
        let mut iter = 0;
        let mut norm;
        loop {
            iter += 1;
            if maxiter > 1 {
                ctx.info(CALLER, &format!("Nonlinear system iteration: {iter}"), 5);
            }
            if iter == 1 {
                with_state(|st| butler_volmer_update(ctx, st))?;
                if mean_flux {
                    let j = var(main_vars(ctx), "jli")?.values.clone();
                    with_state(|st| st.jli0 = j);
                }
            }
            let mut sens = Vec::new();
            let mut newton_factor = 0.0;
            if newton {
                sens = main_vars(ctx)
                    .get("djli dcs")
                    .ok_or_else(|| SolverError::fatal(CALLER, "Could not find variable \"dJli dCs\""))?
                    .values
                    .clone();
                if newton_const {
                    newton_factor = sens.iter().fold(0.0, |s, x| s + x.abs()) / sens.len() as f64;
                    let mn = sens.iter().copied().fold(f64::MAX, f64::min);
                    let mx = sens.iter().copied().fold(-f64::MAX, f64::max);
                    super::print_reals("newton factor:", &[newton_factor, newton_coeff, mn, mx], "");
                }
            }
            let jli = var(main_vars(ctx), "jli")?.values.clone();
            let jli0 = if mean_flux { with_state(|st| st.jli0.clone()) } else { Vec::new() };
            let mut sum_norm = 0.0;
            let mut sum_dnorm = 0.0;
            let mut prev_material: Option<*const ParamMap> = None;
            let mut node_done = vec![false; n_main];
            let mut flux_coeff = 0.0;
            let mut bulk: Option<Bulk> = None;
            dxmax = 0.0;
            for (_, nodes, tag) in &main_elems {
                if nodes.iter().any(|&n| perm(&cs_var, n).is_none()) {
                    continue;
                }
                let material = material_of(&ctx.sim.model, *tag).ok_or_else(|| SolverError::fatal(CALLER, "element without a material"))?;
                let mat_ptr = material as *const ParamMap;
                let material = material.clone();
                for &j in nodes {
                    if node_done[j as usize] {
                        continue;
                    }
                    node_done[j as usize] = true;
                    let k = perm(&cs_var, j).expect("checked");
                    let (x0, xprev) = with_state(|st| {
                        let s = &st.spc;
                        (s.full[dofs * k..dofs * (k + 1)].to_vec(), s.full_prev.iter().map(|p| p[dofs * k..dofs * (k + 1)].to_vec()).collect::<Vec<_>>())
                    });
                    {
                        let v = ctx.sim.vars.get_mut(ONEDIM).expect("checked");
                        v.values.copy_from_slice(&x0);
                        for (p, h) in v.prev_values.iter_mut().zip(&xprev) {
                            p.copy_from_slice(h);
                        }
                    }
                    let flux = if mean_flux { 0.5 * (jli[k] + jli0[k]) } else { jli[k] };
                    let mut diff_flux = 0.0;
                    if newton {
                        diff_flux = if newton_const { newton_coeff * newton_factor } else { newton_coeff * sens[k] };
                        if mean_flux {
                            diff_flux /= 2.0;
                        }
                    }
                    if prev_material != Some(mat_ptr) {
                        flux_coeff = with_state(|st| solid_flux_scaling(st, &material))?;
                        let d = creal_or0(&material, "solid phase diffusion coefficient")?;
                        let r_s = creal_or0(&material, "particle radius")?;
                        let diff_coeff = d / (r_s * r_s);
                        with_state(|st| st.mass_mult_1d.fill(0.0));
                        local_assembly_1d(ctx, diff_coeff, cdim, dt, transient)?;
                        prev_material = Some(mat_ptr);
                        let sys = ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                        bulk = Some(Bulk {
                            values: sys.matrix.values.clone(),
                            rhs: sys.rhs.clone(),
                            mass: sys.mass.as_ref().map(|m| m.values.clone()),
                        });
                    } else {
                        let b = bulk.as_ref().expect("saved with the first material");
                        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                        sys.matrix.values.copy_from_slice(&b.values);
                        sys.rhs.copy_from_slice(&b.rhs);
                        if let (Some(m), Some(bm)) = (sys.mass.as_mut(), b.mass.as_ref()) {
                            m.values.copy_from_slice(bm);
                        }
                    }
                    ctx.default_first_order_time_global()?;
                    {
                        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                        sys.rhs[j_right] -= flux_coeff * flux;
                        if newton {
                            let a = &mut sys.matrix;
                            let pos = (a.row_ptr[j_right]..a.row_ptr[j_right + 1])
                                .find(|&i| a.col_idx[i] as usize == j_right)
                                .ok_or_else(|| SolverError::fatal("CRS_AddToMatrixElement", "no diagonal entry"))?;
                            a.values[pos] += flux_coeff * diff_flux;
                            sys.rhs[j_right] += flux_coeff * diff_flux * x0[j_right];
                        }
                    }
                    ctx.default_solve()?;
                    let mut x = ctx.sim.vars.get(ONEDIM).expect("checked").values.clone();
                    if post_fix {
                        let mm = with_state(|st| st.mass_mult_1d.clone());
                        let p0 = xprev.first().ok_or_else(|| unsupported("Check Material Balance without a time history"))?;
                        let s = mm.iter().zip(p0.iter().zip(&x)).fold(0.0, |s, (m, (a, b))| s + m * (a - b));
                        let fluxerr = s / (flux_coeff * flux) - 1.0;
                        maxfluxerr = maxfluxerr.max(fluxerr);
                        minfluxerr = minfluxerr.min(fluxerr);
                    }
                    if let Some(r) = relax {
                        for (xi, x0i) in x.iter_mut().zip(&x0) {
                            *xi = r * *xi + (1.0 - r) * x0i;
                        }
                    }
                    let dx = x[j_right] - x0[j_right];
                    dxmax = dx.abs().max(dxmax);
                    let n2 = x.iter().fold(0.0, |s, v| s + v * v);
                    let d2 = x.iter().zip(&x0).fold(0.0, |s, (a, b)| s + (a - b) * (a - b));
                    sum_norm += n2;
                    sum_dnorm += d2;
                    ctx.sim.vars.get_mut(ONEDIM).expect("checked").values.copy_from_slice(&x);
                    with_state(|st| st.spc.full[dofs * k..dofs * (k + 1)].copy_from_slice(&x));
                    var_mut(main_vars(ctx), "cs")?.values[k] = x[j_right];
                }
            }
            let change = (sum_dnorm / sum_norm).sqrt();
            norm = (sum_norm / cs_nodes as f64).sqrt();
            ctx.sim.vars.get_mut(ONEDIM).expect("checked").conv.norm = norm;
            let eq = params.string("equation").unwrap_or("").trim().to_string();
            ctx.info(CALLER, &format!("NS (ITER={iter}) (NRM,RELC): ({}{} ) :: {eq}", g(norm, 15, 8), g(change, 15, 8)), 4);
            if change < nonlin_tol || iter >= maxiter {
                break;
            }
        }
        let _ = norm;
        let mut ss_relax = ss_relax0;
        if do_ss_relax || dxlimg.is_some() {
            if let Some(lim) = dxlimg {
                ss_relax = ss_relax.min(lim / dxmax);
                if ss_relax > prev_ss_relax {
                    ss_relax = (ss_relax * prev_ss_relax).sqrt();
                }
            }
            let cs = with_state(|st| {
                let s = &mut st.spc;
                for (f, f0) in s.full.iter_mut().zip(&fullx0) {
                    *f = ss_relax * *f + (1.0 - ss_relax) * f0;
                }
                s.full.iter().skip(j_right).step_by(dofs).copied().collect::<Vec<_>>()
            });
            var_mut(main_vars(ctx), "cs")?.values = cs;
        }
        let n = var(main_vars(ctx), "cs")?.values.iter().filter(|&&c| c < 0.0).count();
        if n > 0 {
            return Err(SolverError::fatal(CALLER, format!("We got {n} negative concentration!")));
        }
        if let Some(i) = params.integer("visualize node index") {
            let j = perm(&cs_var, (i - 1) as u32).ok_or_else(|| SolverError::fatal(CALLER, "Visualize Node Index outside Cs"))?;
            let x = with_state(|st| st.spc.full[dofs * j..dofs * (j + 1)].to_vec());
            ctx.sim.vars.get_mut(ONEDIM).expect("checked").values.copy_from_slice(&x);
        }
        if post_fix {
            ctx.info(CALLER, &format!("Flux error range in 1D solution:{}{}", es(minfluxerr, 12, 4), es(maxfluxerr, 12, 4)), 5);
        }
        if dxlimg.is_some() {
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: concentration relax", ss_relax);
            ctx.info(CALLER, &format!("Solid phase relaxation factor: {}", es(ss_relax, 12, 4)), 5);
        }
        ctx.info(CALLER, "Solid phase concentration computed", 8);
        Ok(())
    }
}

/// `LocalAssembly1D( DiffCoeff )` of SolidPhaseCons.F90: the radial
/// diffusion in the unit sphere (weight `r**2`), the mass to the global
/// mass matrix, and `MassMult1D`, the weights of the volume integral.
fn local_assembly_1d(ctx: &mut SolverCtx<'_>, diff_coeff: f64, cdim: usize, dt: f64, transient: bool) -> Result<(), SolverError> {
    ctx.default_initialize()?;
    let n = ctx.mesh.n_bulk();
    let mut mass_mult = with_state(|st| std::mem::take(&mut st.mass_mult_1d));
    for e in 0..n as u32 {
        let e = ElemId(e);
        let el = ctx.mesh.element(e);
        let (code, nodes) = (el.etype.0, el.nodes.to_vec());
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let m = nodes.len();
        let rule = gauss_points_rel(elmer_core::ElementType(code), 1).map_err(|x| SolverError::fatal("GaussPoints", x.to_string()))?;
        let mut local = LocalSystem::zeros(m);
        let mut mass = vec![0.0; m * m];
        let mut force = vec![0.0; m];
        for ip in integration_points_rule(code, &xyz, cdim, &rule, false)? {
            let b = &ip.basis[..m];
            let rad = (0..m).fold(0.0, |s, p| s + xyz[p][0] * b[p]);
            let w = ip.weight * (rad * rad);
            for p in 0..m {
                for q in 0..m {
                    local.stiff[p * m + q] += w * diff_coeff * grad_dot(&ip.dbasis, p, q);
                    mass[p * m + q] += w * b[p] * b[q];
                }
                force[p] += w * b[p];
            }
        }
        for (p, &k) in nodes.iter().enumerate() {
            mass_mult[k as usize] += force[p];
        }
        local.mass = Some(mass);
        if transient {
            ctx.default_first_order_time(&mut local, e, dt)?;
        }
        ctx.default_update(&local, e)?;
    }
    with_state(|st| st.mass_mult_1d = mass_mult);
    Ok(())
}
