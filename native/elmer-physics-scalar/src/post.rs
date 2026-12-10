//! The postprocessing solver `StatElecSolver_post` (StatElecSolve.F90:1010)
//! and `StatCurrentSolver_post` (StatCurrentSolve.F90:830) share one
//! structure: element integrals of the requested fields, their local nodal
//! projection, weighted nodal averaging, the totals and the control scaling.
//! [`PostSpec`] holds what differs between the two modules.

use std::sync::Arc;

use elmer_core::{ElemId, ElementBasis, FieldKind, ParamMap, Params, Quadrature, NO_DOF};
use elmer_solver::{SolverCtx, SolverError, Variable};

use crate::common::slot_mut;
use crate::potential::{
    potential_post_local, Coefficient, DenseLu, PostConfig, PotentialPostLocal,
};

/// A postprocessing field. Nodal fields (`Nodal Energy Density`, `Nodal
/// Electric Flux`) come before the distributed ones of the same type, as the
/// Fortran requires.
pub(crate) struct PostField {
    pub name: &'static str,
    pub flag: &'static str,
    /// 1 energy density or heating (one component), 2 flux or current, 3 field.
    pub field_type: u8,
    pub nodal: bool,
}

impl PostField {
    pub fn dofs(&self, dim: usize) -> usize {
        if self.field_type == 1 {
            1
        } else {
            dim
        }
    }

    fn components(&self, dim: usize) -> Vec<String> {
        if self.dofs(dim) == 1 {
            Vec::new()
        } else {
            (1..=dim).map(|k| format!("{} {k}", self.name)).collect()
        }
    }
}

/// What the total integral is divided by to give the module's second result.
pub(crate) enum Derived {
    /// `2 W / dV^2`, the effective capacitance.
    Capacitance(&'static str),
    /// `dV^2 / P`, the effective resistance.
    Resistance(&'static str),
}

pub(crate) struct PostSpec {
    pub caller: &'static str,
    pub fields: &'static [PostField],
    /// 0.5 turns the stored `int E.D` into the energy; 1 keeps the power.
    pub total_factor: f64,
    pub total_key: &'static str,
    pub potential_difference_key: Option<&'static str>,
    pub derived: Derived,
    /// Nodal weights at or below this are not divided by.
    pub weight_eps: f64,
    /// Keywords scaling the total (`Energy Control`) and the flux through the
    /// potential difference (`Charge Control`) to a target.
    pub control_total: &'static str,
    pub control_flux: &'static str,
    pub scaling_key: &'static str,
    /// Run the global scaling for a control keyword even with no
    /// distributed field (StatCurrentSolve).
    pub scale_on_control: bool,
}

fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key) == Some(true)
}

/// Whether the post solver does anything for this solver section.
pub(crate) fn post_active(p: &ParamMap, spec: &PostSpec) -> bool {
    spec.fields.iter().any(|f| flag(p, f.flag))
        || flag(p, "calculate average potential")
        || (spec.scale_on_control
            && (p.get(spec.control_total).is_some() || p.get(spec.control_flux).is_some()))
}

/// The exported fields of `_init`, on the permutation of the primary variable.
pub(crate) fn create_fields(
    ctx: &mut SolverCtx<'_>,
    spec: &PostSpec,
    dim: usize,
) -> Result<(), SolverError> {
    let perm: Option<Arc<[u32]>> = slot_mut(ctx).perm.clone();
    let n_slots = ctx
        .primary()
        .ok_or_else(|| SolverError::fatal(spec.caller, "solver has no variable"))?
        .values
        .len();
    let wanted: Vec<&PostField> = spec
        .fields
        .iter()
        .filter(|f| flag(ctx.params(), f.flag))
        .collect();
    for f in wanted {
        if ctx.sim.vars.id(f.name).is_some() {
            continue;
        }
        let dofs = f.dofs(dim);
        let mut v = Variable::new(
            f.name,
            FieldKind::Nodal,
            dofs,
            perm.clone(),
            vec![0.0; n_slots * dofs],
        );
        v.secondary = true;
        ctx.sim.vars.add_with_components(v, &f.components(dim))?;
    }
    Ok(())
}

pub(crate) type CoefOf<'a> =
    &'a dyn Fn(&SolverCtx<'_>, ElemId, usize) -> Result<Coefficient, SolverError>;

/// The postprocessing pass after a solve.
#[allow(clippy::too_many_arguments)]
pub(crate) fn postprocess(
    ctx: &mut SolverCtx<'_>,
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    scratch: &mut PotentialPostLocal,
    spec: &PostSpec,
    cfg: &PostConfig,
    scale: f64,
    coef_of: CoefOf<'_>,
) -> Result<(), SolverError> {
    let caller = spec.caller;
    let dim = cfg.dim;
    let constant_weights = flag(ctx.params(), "constant weights");
    let calc_ave = flag(ctx.params(), "calculate average potential");
    let control = spec.scale_on_control
        && (ctx.params().get(spec.control_total).is_some()
            || ctx.params().get(spec.control_flux).is_some());

    ctx.info(
        caller,
        "------------------------------------------------",
        4,
    );
    ctx.info(caller, "Calculating postprocessing fields", 4);

    // The fields that exist, with their accumulators (Values = 0 first).
    let mut active: Vec<(&PostField, usize, Vec<f64>)> = Vec::new();
    for f in spec.fields {
        if let Some(v) = ctx.sim.vars.get(f.name) {
            active.push((f, v.dofs, vec![0.0; v.values.len()]));
        }
    }
    let need_scaling = active.iter().any(|(f, _, _)| !f.nodal);
    let n_slots = ctx
        .primary()
        .ok_or_else(|| SolverError::fatal(caller, "solver has no variable"))?
        .values
        .len();
    let mut weight_vector = vec![0.0; n_slots];
    let n_bodies = ctx.sim.model.bodies.len();
    let (mut pot_int, mut pot_vol) = (vec![0.0; n_bodies], vec![0.0; n_bodies]);
    let mut total = 0.0;

    // In a partitioned run each rank integrates its own elements only
    // (`Element % PartIndex == MyPe`).
    let halo: Option<Vec<bool>> = ctx.sim.halo_elements().map(<[bool]>::to_vec);
    let elems: Vec<ElemId> = ctx
        .active_elements()
        .filter(|e| halo.as_ref().is_none_or(|h| !h[e.0 as usize]))
        .collect();
    let mut slots = Vec::new();
    for e in elems {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&nd| ctx.mesh.coord(nd)).collect();
        let coef = coef_of(ctx, e, n)?;
        ctx.element_slots(e, &mut slots);
        let pot: Vec<f64> = {
            let p = ctx.primary().expect("checked above");
            slots
                .iter()
                .map(|&s| {
                    if s == NO_DOF {
                        0.0
                    } else {
                        p.values[s as usize]
                    }
                })
                .collect()
        };
        potential_post_local(
            basis, quad, el.etype, &xyz, &pot, &coef, scale, cfg, scratch,
        )?;
        let post = &*scratch;
        // `HeatingTot = HeatingTot + Weight * Heat`, and the body averages,
        // point by point over all elements (StatCurrentSolve.F90:1124-1135).
        for t in &post.points {
            total += t[1];
        }
        if calc_ave {
            if let Some(b) = ctx.body_params(e) {
                for t in &post.points {
                    pot_vol[b.body_id - 1] += t[0];
                    pot_int[b.body_id - 1] += t[2];
                }
            }
        }
        if need_scaling {
            for (i, &s) in slots.iter().enumerate().filter(|(_, &s)| s != NO_DOF) {
                weight_vector[s as usize] += if constant_weights {
                    1.0
                } else {
                    post.weights[i]
                };
            }
        }

        let lu = DenseLu::new(post.mass.clone(), n)?;
        for field_type in 1..=3u8 {
            let comps = if field_type == 1 { 1 } else { dim };
            for m in 0..comps {
                let raw: &[f64] = match field_type {
                    1 => &post.heat,
                    2 => &post.flux[m],
                    _ => &post.field[m],
                };
                let mut x = raw.to_vec();
                let mut solved = false;
                for (f, vdofs, acc) in active
                    .iter_mut()
                    .filter(|(f, _, _)| f.field_type == field_type)
                {
                    if m >= *vdofs {
                        continue;
                    }
                    if !f.nodal && !solved {
                        lu.solve(&mut x);
                        solved = true;
                    }
                    for (i, &s) in slots.iter().enumerate().filter(|(_, &s)| s != NO_DOF) {
                        acc[s as usize * *vdofs + m] += if constant_weights {
                            x[i]
                        } else {
                            post.weights[i] * x[i]
                        };
                    }
                }
            }
        }
    }

    let parallel = ctx.comm.size() > 1;
    if need_scaling || control {
        // `ParallelReduction(HeatingTot)`.
        let mut total = total;
        if parallel {
            let mut t = [total];
            ctx.comm.sum_f64(&mut t);
            total = t[0];
        }
        let total = total * spec.total_factor;
        ctx.info(
            caller,
            &format!("Total {}: {total:12.3E}", spec.total_key),
            6,
        );
        // `ListAddConstReal`: Elmer's lists keep the order of first addition.
        elmer_solver::results::add_result(&mut ctx.sim.model.simulation, spec.total_key, total);
        // `DirichletDofsRange`: the range of the fixed values over every
        // rank (`ParallelReduction` min and max).
        let fixed = ctx.dirichlet_values()?;
        let mut ends = [
            fixed.iter().fold(f64::NEG_INFINITY, |m, &(_, v)| m.max(v)),
            -fixed.iter().fold(f64::INFINITY, |m, &(_, v)| m.min(v)),
        ];
        if parallel {
            ctx.comm.max_f64(&mut ends);
        }
        let pot_diff = if ends[0].is_finite() && ends[1].is_finite() { ends[0] + ends[1] } else { 0.0 };
        if pot_diff > f64::MIN_POSITIVE {
            if let Some(k) = spec.potential_difference_key {
                elmer_solver::results::add_result(&mut ctx.sim.model.simulation, k, pot_diff);
            }
            let (key, v) = match spec.derived {
                Derived::Capacitance(k) => (k, 2.0 * total / (pot_diff * pot_diff)),
                Derived::Resistance(k) => (k, pot_diff * pot_diff / total),
            };
            ctx.info(caller, &format!("{key}: {v:12.3E}"), 6);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, key, v);
        }
        // `ParallelSumVector` of the weights and of each distributed field,
        // component by component, before the division.
        if parallel && need_scaling {
            let perm: Option<Vec<u32>> = ctx.primary().and_then(|p| p.perm.map(|q| q.to_vec()));
            let n_nodes = ctx.mesh.n_nodes();
            let slot_of = |n: usize| perm.as_ref().map_or(n as u32, |p| p[n]);
            let mut v = vec![0.0; n_nodes];
            let mut sum = |y: &mut [f64], stride: usize, k: usize| -> Result<(), SolverError> {
                for (n, x) in v.iter_mut().enumerate() {
                    let s = slot_of(n);
                    *x = if s == NO_DOF { 0.0 } else { y[stride * s as usize + k] };
                }
                ctx.nodes_sum(&mut v)?;
                for (n, x) in v.iter().enumerate() {
                    let s = slot_of(n);
                    if s != NO_DOF {
                        y[stride * s as usize + k] = *x;
                    }
                }
                Ok(())
            };
            sum(&mut weight_vector, 1, 0)?;
            for (f, vdofs, acc) in active.iter_mut() {
                if f.nodal {
                    continue;
                }
                for k in 0..*vdofs {
                    sum(acc, *vdofs, k)?;
                }
            }
        }
        for (f, vdofs, acc) in active.iter_mut() {
            if f.nodal {
                continue;
            }
            for slot in 0..acc.len() / *vdofs {
                let w = weight_vector[slot];
                if w.abs() > spec.weight_eps {
                    for m in 0..*vdofs {
                        acc[slot * *vdofs + m] /= w;
                    }
                }
            }
        }

        // Physical scaling of the solution, if requested.
        // `GetCReal`: the target may depend on time.
        let mut factor = ctx.creal(ctx.params(), spec.control_total)?.map(|t| (t / total).sqrt());
        if factor.is_none() {
            if let Some(q) = ctx.creal(ctx.params(), spec.control_flux)? {
                if pot_diff < f64::MIN_POSITIVE {
                    return Err(SolverError::fatal(
                        caller,
                        "Flux cannot be controlled without pot. difference",
                    ));
                }
                factor = Some(q / (total / pot_diff));
            }
        }
        if let Some(s) = factor {
            ctx.info(caller, &format!("Control Scaling: {s:12.3E}"), 4);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, spec.scaling_key, s);
            if let Some(p) = ctx.primary_mut() {
                p.values.iter_mut().for_each(|v| *v *= s);
            }
            for (f, _, acc) in active.iter_mut() {
                let k = if f.field_type == 1 { s * s } else { s };
                acc.iter_mut().for_each(|v| *v *= k);
            }
        }
    }

    // Into each field through its own permutation (`Var % Perm`): a field
    // RefineMesh recreated on a new mesh has the identity one, the solver
    // the bandwidth-optimised one.
    let primary_perm: Option<Vec<u32>> = ctx.primary().and_then(|p| p.perm.map(|q| q.to_vec()));
    let n_nodes = ctx.mesh.n_nodes();
    for (f, vdofs, acc) in active {
        let v = ctx.sim.vars.get_mut(f.name).expect("the field exists");
        let same = match (&primary_perm, v.perm.as_deref()) {
            (Some(a), Some(b)) => a.as_slice() == b,
            (None, None) => true,
            _ => false,
        };
        if same {
            v.values.copy_from_slice(&acc);
        } else {
            v.values.iter_mut().for_each(|x| *x = 0.0);
            for n in 0..n_nodes {
                let s = primary_perm.as_ref().map_or(n as u32, |p| p[n]);
                let t = v.perm.as_deref().map_or(n as u32, |p| p[n]);
                if s == NO_DOF || t == NO_DOF {
                    continue;
                }
                for m in 0..vdofs {
                    v.values[t as usize * vdofs + m] = acc[s as usize * vdofs + m];
                }
            }
        }
        v.values_changed = true;
    }

    if calc_ave {
        if parallel {
            ctx.comm.sum_f64(&mut pot_vol);
            ctx.comm.sum_f64(&mut pot_int);
        }
        for i in 0..n_bodies {
            if pot_vol[i] < f64::EPSILON {
                continue;
            }
            let ave = pot_int[i] / pot_vol[i];
            ctx.info(
                caller,
                &format!("Average body{} potential: {ave:12.5E}", i + 1),
                7,
            );
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, &format!("res: Average body{} potential", i + 1), ave);
        }
    }
    Ok(())
}
