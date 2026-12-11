//! `SolidPhasePot` (SolidPhasePot.F90) and `ElectrolytePot`
//! (ElectrolytePot.F90): the potentials of the solid phase and of the
//! electrolyte, nonlinear through the Butler-Volmer flux `Jli`.

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

use super::{
    butler_volmer_update, coordinate_dim, creal, creal_or0, eff_diff_conductivity, eff_ion_conductivity,
    initialize_battery, integration_points, main_vars, perm, print_reals, unsupported, var, variable_range, with_state,
};

pub(super) fn solid_factory(_p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(SolidPhasePot))
}

pub(super) fn electrolyte_factory(p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    if p.logical("ignore electrolyte diffusion") == Some(true) {
        return Err(unsupported("ElectrolytePot with `Ignore Electrolyte Diffusion`"));
    }
    Ok(Box::new(ElectrolytePot))
}

/// `Var % Values( Var % Perm( NodeIndexes ) )` of the first mesh.
pub(super) fn gather(ctx: &mut SolverCtx<'_>, name: &str, nodes: &[u32]) -> Result<Vec<f64>, SolverError> {
    let v = var(main_vars(ctx), name)?;
    nodes
        .iter()
        .map(|&n| perm(v, n).map(|k| v.values[k]).ok_or_else(|| SolverError::fatal("BatterySolver", format!("node {} outside {name}", n + 1))))
        .collect()
}

/// Whether every node of the element has a `Jli` (`ALL( JliVar % Perm(
/// Element % NodeIndexes ) > 0 )`).
pub(super) fn all_in(ctx: &mut SolverCtx<'_>, name: &str, nodes: &[u32]) -> Result<bool, SolverError> {
    let v = var(main_vars(ctx), name)?;
    Ok(nodes.iter().all(|&n| perm(v, n).is_some()))
}

/// `SUM( a(1:n) * b(1:n) )`.
pub(super) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |s, (x, y)| s + x * y)
}

/// `MATMUL( dBasisdx(1:nd,:), TRANSPOSE( dBasisdx(1:nd,:) ) )(p,q)`, as the
/// release build inlines it.
pub(super) fn grad_dot(g: &[[f64; 3]], p: usize, q: usize) -> f64 {
    (0..3).fold(0.0, |s, k| s + g[p][k] * g[q][k])
}

/// `Solver % Variable % NonlinConverged == 1`.
pub(super) fn nonlin_converged(ctx: &SolverCtx<'_>) -> bool {
    let Some(v) = ctx.params().string("variable").map(elmer_core::normalize_key) else { return false };
    ctx.sim.vars.get(&v).is_some_and(|v| v.conv.nonlin_converged == 1)
}

fn element_geometry(ctx: &SolverCtx<'_>, e: ElemId) -> (u16, Vec<u32>, Vec<[f64; 3]>) {
    let el = ctx.mesh.element(e);
    let nodes = el.nodes.to_vec();
    let xyz = nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    (el.etype.0, nodes, xyz)
}

fn header(ctx: &SolverCtx<'_>, caller: &str, what: &str) {
    let line = "------------------------------------------------";
    ctx.info(caller, line, 4);
    ctx.info(caller, what, 4);
    ctx.info(caller, line, 4);
}

fn nonlinear_max(ctx: &SolverCtx<'_>) -> i32 {
    ctx.params().integer("nonlinear system max iterations").map_or(1, |n| n.max(1))
}

struct SolidPhasePot;

impl Solver for SolidPhasePot {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "SolidPhasePot";
        header(ctx, CALLER, "Solving potential of the solid phase");
        with_state(|st| initialize_battery(ctx, st))?;
        ctx.default_start()?;
        let cdim = coordinate_dim(ctx)?;
        let maxiter = nonlinear_max(ctx);
        let newton = ctx.params().logical("linearize flux") == Some(true);
        if newton {
            ctx.info(CALLER, "Using linearized flux", 8);
        }
        if ctx.params().string("variable").map(elmer_core::normalize_key).as_deref() != Some("phis") {
            return Err(SolverError::fatal(CALLER, "This solver should own \"Phis\""));
        }
        let bulk: Vec<ElemId> = ctx.active_elements().collect();
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut dofs = Vec::new();
        for iter in 1..=maxiter {
            if maxiter > 1 {
                ctx.info(CALLER, &format!("Nonlinear system iteration: {iter}"), 5);
            }
            with_state(|st| butler_volmer_update(ctx, st))?;
            if newton && main_vars(ctx).get("djli dphis").is_none() {
                return Err(SolverError::fatal(CALLER, "Variable \"dJli dPhis\" not present!"));
            }
            ctx.default_initialize()?;
            for &e in &bulk {
                let local = self.local_matrix(ctx, e, cdim, newton)?;
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            for &e in &boundary {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                if let Some(local) = self.local_matrix_bc(ctx, e, cdim)? {
                    ctx.default_update(&local, e)?;
                }
            }
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            let phis = var(main_vars(ctx), "phis")?.clone();
            with_state(|st| variable_range(ctx, &phis, 8, Some(&st.anode_weight)));
            if nonlin_converged(ctx) {
                break;
            }
        }
        ctx.default_finish()?;
        ctx.info(CALLER, "All done", 10);
        Ok(())
    }
}

impl SolidPhasePot {
    /// `LocalMatrix` of SolidPhasePot.F90: Eq. (3.9) of the thesis.
    fn local_matrix(&self, ctx: &mut SolverCtx<'_>, e: ElemId, cdim: usize, newton: bool) -> Result<LocalSystem, SolverError> {
        let (code, nodes, xyz) = element_geometry(ctx, e);
        let nd = nodes.len();
        let m = ctx.body_params(e).and_then(|b| b.material).cloned().unwrap_or_default();
        let cond = creal_or0(&m, "solid phase electrical conductivity")?;
        let eps = creal_or0(&m, "active particle volume fraction")?;
        let src = gather(ctx, "jli", &nodes)?;
        let (sens, phis) = if newton { (gather(ctx, "djli dphis", &nodes)?, gather(ctx, "phis", &nodes)?) } else { (Vec::new(), Vec::new()) };
        let mut local = LocalSystem::zeros(nd);
        for ip in integration_points(code, &xyz, cdim, false)? {
            let (b, g, w) = (&ip.basis[..nd], &ip.dbasis, ip.weight);
            let c = w * eps * cond;
            for p in 0..nd {
                for q in 0..nd {
                    local.stiff[p * nd + q] += c * grad_dot(g, p, q);
                }
            }
            let s = dot(b, &src);
            for p in 0..nd {
                local.force[p] -= w * s * b[p];
            }
            if newton {
                let sa = dot(b, &sens);
                let pa = dot(b, &phis);
                for p in 0..nd {
                    for q in 0..nd {
                        local.stiff[p * nd + q] += w * sa * b[p] * b[q];
                    }
                    local.force[p] += w * sa * pa * b[p];
                }
            }
        }
        Ok(local)
    }

    /// `LocalMatrixBC` of SolidPhasePot.F90: `Current Density`, and
    /// `External Conductivity` with `External Potential`.
    fn local_matrix_bc(&self, ctx: &mut SolverCtx<'_>, e: ElemId, cdim: usize) -> Result<Option<LocalSystem>, SolverError> {
        let Some(bc) = ctx.bc_params(e).cloned() else { return Ok(None) };
        let (code, nodes, xyz) = element_geometry(ctx, e);
        let nd = nodes.len();
        let cd = creal(&bc, "current density")?;
        let ext_cond = creal(&bc, "external conductivity")?;
        let ext_pot = creal(&bc, "external potential")?;
        let mut local = LocalSystem::zeros(nd);
        for ip in integration_points(code, &xyz, cdim, false)? {
            let (b, w) = (&ip.basis[..nd], ip.weight);
            if let Some(c) = cd {
                for p in 0..nd {
                    local.force[p] += w * c * b[p];
                }
            }
            if let Some(k) = ext_cond {
                if let Some(x) = ext_pot {
                    for p in 0..nd {
                        local.force[p] += w * k * x * b[p];
                    }
                }
                for p in 0..nd {
                    for q in 0..nd {
                        local.stiff[p * nd + q] += w * k * b[q] * b[p];
                    }
                }
            }
        }
        Ok(Some(local))
    }
}

struct ElectrolytePot;

impl Solver for ElectrolytePot {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "ElectrolytePot";
        header(ctx, CALLER, "Solving potential of electrolyte phase");
        with_state(|st| initialize_battery(ctx, st))?;
        ctx.default_start()?;
        let cdim = coordinate_dim(ctx)?;
        let maxiter = nonlinear_max(ctx);
        let newton = ctx.params().logical("linearize flux") == Some(true);
        let correct = ctx.params().logical("correct source disbalance") == Some(true);
        let quad = ctx.params().logical("quadratic electrolyte diffusion") == Some(true);
        if ctx.params().string("variable").map(elmer_core::normalize_key).as_deref() != Some("phie") {
            return Err(SolverError::fatal(CALLER, "This solver should own \"Phie\""));
        }
        let bulk: Vec<ElemId> = ctx.active_elements().collect();
        if quad {
            // `Mesh % Elements(1) % TYPE % ElementCode`.
            let code = ctx.mesh.element(ElemId(0)).etype.0;
            if matches!(code, 202 | 303 | 404) {
                return Err(SolverError::fatal(CALLER, "Quadratic mesh required for quadratic diffusion!"));
            }
        }
        let n = var(main_vars(ctx), "phie")?.values.len();
        for iter in 1..=maxiter {
            if maxiter > 1 {
                ctx.info(CALLER, &format!("Nonlinear system iteration: {iter}"), 5);
            }
            with_state(|st| butler_volmer_update(ctx, st))?;
            if newton && main_vars(ctx).get("djli dphie").is_none() {
                return Err(SolverError::fatal(CALLER, "Variable \"dJli dPhie\" not present!"));
            }
            ctx.default_initialize()?;
            let mut phie_force = vec![0.0; n];
            let mut phie_weight = vec![0.0; n];
            for &e in &bulk {
                let local = local_matrix_phie(ctx, e, cdim, newton, quad, &mut phie_force, &mut phie_weight)?;
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            let force_sum = phie_force.iter().fold(0.0, |s, x| s + x);
            if super::info_active(ctx, 7) || correct {
                let abs_sum = phie_force.iter().fold(0.0, |s, x| s + x.abs());
                print_reals("Phie Source disbalance:", &[force_sum, abs_sum, force_sum / abs_sum], "");
            }
            if correct {
                let weight_sum = phie_weight.iter().fold(0.0, |s, x| s + x);
                let coeff = -force_sum / weight_sum;
                let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                for (r, w) in sys.rhs.iter_mut().zip(&phie_weight) {
                    *r += coeff * w;
                }
            }
            ctx.default_finish_boundary_assembly()?;
            ctx.default_solve()?;
            let phie = var(main_vars(ctx), "phie")?.clone();
            variable_range(ctx, &phie, 8, None);
            if nonlin_converged(ctx) {
                break;
            }
        }
        ctx.default_finish()?;
        Ok(())
    }
}

/// `LocalMatrix` of ElectrolytePot.F90: Eq. (3.12) of the thesis, with the
/// diffusion term `div( K_D grad ln Ce )` as a load, from the second
/// derivatives (`Quadratic Electrolyte Diffusion`) or in weak form.
fn local_matrix_phie(
    ctx: &mut SolverCtx<'_>,
    e: ElemId,
    cdim: usize,
    newton: bool,
    quad: bool,
    phie_force: &mut [f64],
    phie_weight: &mut [f64],
) -> Result<LocalSystem, SolverError> {
    let (code, nodes, xyz) = element_geometry(ctx, e);
    let nd = nodes.len();
    let m = ctx.body_params(e).and_then(|b| b.material).cloned().unwrap_or_default();
    let have_source = all_in(ctx, "jli", &nodes)?;
    let (src, sens, phie) = if have_source {
        let src = gather(ctx, "jli", &nodes)?;
        if newton {
            (src, gather(ctx, "djli dphie", &nodes)?, gather(ctx, "phie", &nodes)?)
        } else {
            (src, Vec::new(), Vec::new())
        }
    } else {
        (Vec::new(), Vec::new(), Vec::new())
    };
    let ce = gather(ctx, "ce", &nodes)?;
    // `SUM( ddBasisddx(1:nd,i,i) * LOG( ElemCe(1:nd) ) )` (and the gradient
    // form's `SUM( dBasisdx(1:n,i) * LOG( ElemCe(1:n) ) )`): the release
    // build vectorizes the LOG, two nodes at a time through libmvec's
    // `_ZGVbN2v_log` and an odd last node through `log`, then adds the
    // products in order.
    let log_ce = elmer_fe::libmvec::log_vec_loop(&ce);
    let pv = var(main_vars(ctx), "phie")?;
    let pidx: Vec<usize> = nodes.iter().map(|&n| perm(pv, n).expect("an active element")).collect();
    let model = &ctx.sim.model;
    let mut local = LocalSystem::zeros(nd);
    let mut newton_force = vec![0.0; nd];
    for ip in integration_points(code, &xyz, cdim, quad)? {
        let (b, g, w) = (&ip.basis[..nd], &ip.dbasis, ip.weight);
        let ce_ip = dot(b, &ce);
        let kappa = eff_ion_conductivity(&m, ce_ip)?;
        for p in 0..nd {
            for q in 0..nd {
                local.stiff[p * nd + q] += w * kappa * grad_dot(g, p, q);
            }
        }
        if have_source {
            let s = dot(b, &src);
            for p in 0..nd {
                local.force[p] += w * s * b[p];
            }
        }
        let diff = with_state(|st| eff_diff_conductivity(model, st, &m, ce_ip))?;
        if quad {
            // Fortran's DO i=1,dim over the Laplacian's diagonal.
            #[allow(clippy::needless_range_loop)]
            for i in 0..cdim {
                let lap = (0..nd).fold(0.0, |s, p| s + ip.dd[p][i][i] * log_ce[p]);
                for p in 0..nd {
                    local.force[p] += b[p] * w * diff * lap;
                }
            }
        } else {
            let mut grad = [0.0; 3];
            for (i, gi) in grad.iter_mut().enumerate().take(cdim) {
                *gi = (0..nd).fold(0.0, |s, p| s + g[p][i] * log_ce[p]);
            }
            for (i, gi) in grad.iter().enumerate().take(cdim) {
                for p in 0..nd {
                    local.force[p] -= w * g[p][i] * diff * gi;
                }
            }
        }
        if have_source && newton {
            let sa = dot(b, &sens);
            let pa = dot(b, &phie);
            for p in 0..nd {
                for q in 0..nd {
                    local.stiff[p * nd + q] -= w * sa * b[p] * b[q];
                }
                newton_force[p] -= w * sa * pa * b[p];
            }
        }
        for p in 0..nd {
            phie_weight[pidx[p]] += w * b[p];
        }
    }
    for p in 0..nd {
        phie_force[pidx[p]] += local.force[p];
    }
    if newton {
        for p in 0..nd {
            local.force[p] += newton_force[p];
        }
    }
    Ok(local)
}

