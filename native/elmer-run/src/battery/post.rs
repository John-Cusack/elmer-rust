//! `BatteryPost` (BatteryPost.F90): the solid phase averages, the states of
//! charge and the cell voltage, as `res:` result scalars.

use elmer_core::{ParamMap, Params, Value};
use elmer_solver::fortran_fmt::es;
use elmer_solver::results::add_result;
use elmer_solver::{Solver, SolverCtx, SolverError};

use super::{
    cell_voltage, coordinate_dim, creal, creal_or0, extreme_nodes, integration_points, main_vars, masked_sum, perm,
    solid_flux_scaling, unsupported, var, var_mut, variable_range, with_state,
};

/// The `SAVE`d values of BatteryPost.
#[derive(Default)]
pub(crate) struct PostSaved {
    visited: bool,
    j_left: usize,
    j_right: usize,
    init_soc: f64,
    prev_soc: f64,
}

pub(super) fn factory(p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    if let Some(m) = p.string("soc model") {
        if !matches!(elmer_core::normalize_key(m).as_str(), "default" | "simplified" | "coulomb") {
            return Err(unsupported(&format!("BatteryPost `Soc Model = {m}`")));
        }
    }
    Ok(Box::new(BatteryPost))
}

struct BatteryPost;

impl Solver for BatteryPost {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "BatteryPost";
        let line = "-".repeat(55);
        ctx.info(CALLER, &line, 4);
        ctx.info(CALLER, "Postprocessing information on battery status", 4);
        ctx.info(CALLER, &line, 4);
        let params = ctx.params().clone();
        if !with_state(|st| st.initialized) {
            return Err(unsupported("BatteryPost before any other BatterySolver procedure"));
        }
        let end_area = creal(&ctx.sim.model.constants, "electrode plate area")?.unwrap_or(1.0);
        let (sub_m, onedim_len) = (1..=ctx.sim.model.solvers.len())
            .find_map(|m| ctx.sim.mesh_vars_mut(m).and_then(|v| v.get("cs onedim")).map(|v| (m, v.values.len())))
            .ok_or_else(|| SolverError::fatal(CALLER, "Variable \"Cs Onedim\" not present!"))?;
        if !with_state(|st| st.post.visited) {
            let sub_x = with_state(|st| st.sub_x.clone());
            let (il, ir) = extreme_nodes(&sub_x);
            let v = ctx.sim.mesh_vars_mut(sub_m).and_then(|v| v.get("cs onedim")).expect("found");
            let jl = perm(v, il).ok_or_else(|| SolverError::fatal(CALLER, "left end outside Cs OneDim"))?;
            let jr = perm(v, ir).ok_or_else(|| SolverError::fatal(CALLER, "right end outside Cs OneDim"))?;
            let init_soc = creal(&params, "initial soc")?.unwrap_or(1.0);
            with_state(|st| {
                st.post = PostSaved { visited: true, j_left: jl, j_right: jr, init_soc, prev_soc: init_soc };
            });
        }
        let (jl, jr) = with_state(|st| (st.post.j_left, st.post.j_right));
        // `Jli Integral`.
        if main_vars(ctx).get("jli integral").is_some() {
            let jli = var(main_vars(ctx), "jli")?.values.clone();
            let ji = &mut var_mut(main_vars(ctx), "jli integral")?.values;
            for (a, j) in ji.iter_mut().zip(&jli) {
                *a += j * dt;
            }
        }
        let (full, dofs) = with_state(|st| (st.spc.full.clone(), st.spc.dofs));
        if dofs == 0 {
            return Err(unsupported("BatteryPost before SolidPhaseCons has run"));
        }
        if dofs != onedim_len {
            return Err(SolverError::fatal(CALLER, "Cs Profile and Cs OneDim differ in size"));
        }
        let mass_mult = with_state(|st| st.mass_mult_1d.clone());
        let cs_var = var(main_vars(ctx), "cs")?.clone();
        let n_nodes = with_state(|st| st.main.x.len());
        let mut cs = cs_var.values.clone();
        let mut cs_ave = var(main_vars(ctx), "cs ave")?.values.clone();
        let mut cs_diff = main_vars(ctx).get("cs diff").cloned();
        let mut cs1d = ctx.sim.mesh_vars_mut(sub_m).and_then(|v| v.get("cs onedim")).expect("found").values.clone();
        for j in 0..n_nodes as u32 {
            let Some(k) = perm(&cs_var, j) else { continue };
            cs1d.copy_from_slice(&full[dofs * k..dofs * (k + 1)]);
            cs[k] = cs1d[jr];
            let avg = 3.0 * mass_mult.iter().zip(&cs1d).fold(0.0, |s, (m, c)| s + m * c);
            cs_ave[k] = avg;
            if let Some(d) = cs_diff.as_mut() {
                let (p1, p2) = (cs1d[jr], cs1d[jl]);
                if let Some(i) = perm(d, j) {
                    d.values[i] = p2 - p1;
                }
            }
        }
        ctx.sim.mesh_vars_mut(sub_m).and_then(|v| v.get_mut("cs onedim")).expect("found").values = cs1d;
        var_mut(main_vars(ctx), "cs")?.values = cs.clone();
        var_mut(main_vars(ctx), "cs ave")?.values = cs_ave.clone();
        if let Some(d) = cs_diff {
            var_mut(main_vars(ctx), "cs diff")?.values = d.values;
        }

        let surface = params.logical("soc on surface") == Some(true);
        if surface {
            ctx.info(CALLER, "Using surface concentration to evaluate SOC", 7);
        }
        let ave = if surface { cs } else { cs_ave };
        let soc_model = match params.string("soc model").map(elmer_core::normalize_key).as_deref() {
            None | Some("default") => 1,
            Some("simplified") => 2,
            _ => 3,
        };
        let (aw, aws, cws, faraday) = with_state(|st| (st.anode_weight.clone(), st.anode_weight_sum, st.cathode_weight_sum, st.faraday));
        let mut soc = var(main_vars(ctx), "soc")?.values.clone();
        let mut anode_q = 0.0;
        let mut cathode_q = 0.0;
        let materials = ctx.sim.model.materials.clone();
        let err_vars = main_vars(ctx).get("cs err").is_some();
        for m in &materials {
            let anode = m.logical("anode") == Some(true);
            let cathode = m.logical("cathode") == Some(true);
            if !(anode || cathode) {
                continue;
            }
            let p_full = creal_or0(m, "stoichiometry at full charge")?;
            let p_nill = creal_or0(m, "stoichiometry at nill charge")?;
            let cs_max = creal_or0(m, "maximum solid phase concentration")?;
            let p_active = creal_or0(m, "active particle volume fraction")?;
            if soc_model != 3 {
                for ((s, &a), &w) in soc.iter_mut().zip(&ave).zip(&aw) {
                    if (anode && w > 0.0) || (!anode && w < 0.0) {
                        *s = if soc_model == 2 { a / cs_max } else { ((a / cs_max) - p_nill) / (p_full - p_nill) };
                    }
                }
            }
            if anode {
                anode_q = faraday * end_area * p_active * masked_sum(ave.iter().zip(&aw).map(|(a, w)| a * w), aw.iter().map(|&w| w > 0.0));
            } else {
                cathode_q = faraday * end_area * p_active * masked_sum(ave.iter().zip(&aw).map(|(a, w)| -a * w), aw.iter().map(|&w| w < 0.0));
            }
            if err_vars {
                let flux_coeff = with_state(|st| solid_flux_scaling(st, m))?;
                let init = var(main_vars(ctx), "cs init")?.values.clone();
                let integ = var(main_vars(ctx), "jli integral")?.values.clone();
                let cave = var(main_vars(ctx), "cs ave")?.values.clone();
                let err = &mut var_mut(main_vars(ctx), "cs err")?.values;
                for i in 0..err.len() {
                    if (anode && aw[i] > 0.0) || (!anode && aw[i] < 0.0) {
                        err[i] = (init[i] - cave[i]) / (3.0 * flux_coeff * integ[i]) - 1.0;
                    }
                }
                let mn = err.iter().copied().fold(f64::MAX, f64::min);
                let mx = err.iter().copied().fold(-f64::MAX, f64::max);
                add_result(&mut ctx.sim.model.simulation, "res: min cs error", mn);
                add_result(&mut ctx.sim.model.simulation, "res: max cs error", mx);
            }
        }
        var_mut(main_vars(ctx), "soc")?.values = soc.clone();
        if soc_model != 3 {
            let mut a_soc = masked_sum(soc.iter().zip(&aw).map(|(s, w)| s * w), aw.iter().map(|&w| w > 0.0));
            let mut c_soc = -masked_sum(soc.iter().zip(&aw).map(|(s, w)| s * w), aw.iter().map(|&w| w < 0.0));
            let mean = (a_soc + c_soc) / (aws + cws);
            a_soc /= aws;
            c_soc /= cws;
            let socv = var(main_vars(ctx), "soc")?.clone();
            variable_range(ctx, &socv, 6, Some(&aw));
            let sim = &mut ctx.sim.model.simulation;
            add_result(sim, "res: Anode SoC", a_soc);
            add_result(sim, "res: Cathode SoC", c_soc);
            add_result(sim, "res: Mean SoC", mean);
        }
        if params.logical("calculate charges") == Some(true) {
            let (eq, eu) = integrate_electrolyte(ctx, end_area, faraday)?;
            let phis = var(main_vars(ctx), "phis")?.values.clone();
            let au = masked_sum(aw.iter().zip(&phis).map(|(w, p)| w * p), aw.iter().map(|&w| w > 0.0)) / aws;
            let cu = masked_sum(aw.iter().zip(&phis).map(|(w, p)| -w * p), aw.iter().map(|&w| w < 0.0)) / cws;
            let sim = &mut ctx.sim.model.simulation;
            add_result(sim, "res: Anode charge", anode_q);
            add_result(sim, "res: Cathode charge", cathode_q);
            add_result(sim, "res: Electrolyte charge", eq);
            add_result(sim, "res: Anode Mean Potential", au);
            add_result(sim, "res: Cathode Mean Potential", cu);
            add_result(sim, "res: Electrolyte Mean Potential", eu);
        }
        if let Some(lim) = creal(&params, "stoichiometric limit")? {
            let n = var(main_vars(ctx), "cs")?.values.iter().filter(|&&c| c <= lim).count();
            if n > 0 {
                ctx.warn(CALLER, &format!("Discharge in {n} nodes has reached the stoichiometric limit!"));
            }
        }
        for name in ["ce", "cs"] {
            let v = &var(main_vars(ctx), name)?.values;
            let (i, n) = (v.iter().filter(|&&c| c < 0.0).count(), v.len());
            if i > 0 {
                let label = if name == "ce" { "Ce" } else { "Cs" };
                ctx.warn(CALLER, &format!("Number of negative concentrations (out of {n}) for {label}: {i}"));
            }
        }
        let cell_v = with_state(|st| cell_voltage(ctx, st))?;
        ctx.info(CALLER, &format!("Cell voltage is: {}", es(cell_v, 12, 5)), 7);
        add_result(&mut ctx.sim.model.simulation, "res: cell voltage", cell_v);
        if let Some(vlimit) = creal(&params, "cutoff voltage")? {
            if cell_v <= vlimit {
                ctx.warn(CALLER, "Cell Voltage has reached the cut-off Voltage!");
                ctx.info(CALLER, "Setting exit condition for early termination!", 4);
                ctx.sim.model.simulation.insert("Exit Condition", Value::real(1.0));
            }
        }
        if let Some(curr) = creal(&params, "applied current")? {
            let time = ctx.sim.vars.scalar("time").unwrap_or(0.0);
            let capacity = curr.abs() * (time / 3600.0);
            add_result(&mut ctx.sim.model.simulation, "res: capacity", capacity);
            add_result(&mut ctx.sim.model.simulation, "res: applied current", curr);
            if soc_model == 3 {
                if let Some(cap) = creal(&params, "cell capacity")? {
                    let alt = with_state(|st| {
                        let alt = st.post.init_soc - ((1.0 / (cap * 3600.0)) * curr * dt + (1.0 - st.post.prev_soc));
                        st.post.prev_soc = alt;
                        alt
                    });
                    add_result(&mut ctx.sim.model.simulation, "res: Coulomb SoC", alt);
                }
            }
        }
        Ok(())
    }
}

/// `IntegrateElectrolyte` of BatteryPost.F90: the electrolyte charge and
/// mean potential over the whole mesh.
fn integrate_electrolyte(ctx: &mut SolverCtx<'_>, end_area: f64, faraday: f64) -> Result<(f64, f64), SolverError> {
    let cdim = coordinate_dim(ctx)?;
    let elems = with_state(|st| st.main.elems.clone());
    let coords = with_state(|st| st.main.coords.clone());
    let phie = var(main_vars(ctx), "phie")?.clone();
    let (mut q, mut u, mut sw) = (0.0, 0.0, 0.0);
    for (code, nodes, tag) in &elems {
        let m = super::material_of(&ctx.sim.model, *tag).ok_or_else(|| SolverError::fatal("IntegrateElectrolyte", "element without a material"))?;
        let p_active = creal_or0(m, "electrolyte volume fraction")?;
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&n| coords[n as usize]).collect();
        let pot: Vec<f64> = nodes
            .iter()
            .map(|&n| perm(&phie, n).map(|k| phie.values[k]).ok_or_else(|| SolverError::fatal("IntegrateElectrolyte", "node outside Phie")))
            .collect::<Result<_, _>>()?;
        for ip in integration_points(*code, &xyz, cdim, false)? {
            sw += ip.weight;
            q += ip.weight * p_active;
            u += ip.weight * super::pot::dot(&ip.basis[..nodes.len()], &pot);
        }
    }
    Ok((faraday * end_area * q, u / sw))
}
