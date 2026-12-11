//! Staged construction: `Update Reference Displacement` in a body force, shared
//! by `StressSolver` and `ElasticSolver` (StressSolve delegates to
//! ElasticSolve).

use elmer_core::{ElemId, LocalSystem, Params};
use elmer_solver::{SolverCtx, SolverError};

const CALLER: &str = "ElasticSolver";

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m.into())
}

/// `UpdatePresent` and `UpdateActive`, per body.
pub type Staged = (Vec<bool>, Vec<bool>);

/// ElasticSolve.F90:1302-1327: whether each body's force carries the keyword,
/// and `UpdateActive`, which the assembly decides; `None` without the keyword.
pub fn setup(ctx: &SolverCtx<'_>, large_deflection: bool) -> Result<Option<Staged>, SolverError> {
    let m = &ctx.sim.model;
    let key = "update reference displacement";
    if !m.body_forces.iter().any(|bf| bf.get(key).is_some()) {
        return Ok(None);
    }
    if ctx.sim.vars.get("reference displacement").is_none() {
        return Err(fatal(
            "\"Update Reference Displacement\" needs a variable named \"Reference Displacement\" to store the reference in: export one from this solver",
        ));
    }
    if large_deflection {
        return Err(fatal(
            "\"Update Reference Displacement\" needs \"Large Deflection = False\": the reference is subtracted through the linear stiffness, which is not the tangent of a geometrically nonlinear step",
        ));
    }
    let present: Vec<bool> = m
        .bodies
        .iter()
        .map(|b| {
            b.integer("body force")
                .and_then(|j| m.body_forces.get((j as usize).wrapping_sub(1)))
                .is_some_and(|bf| bf.get(key).is_some())
        })
        .collect();
    let active = vec![false; present.len()];
    Ok(present.iter().any(|&x| x).then_some((present, active)))
}

/// `AddReferenceDisplacement` (ElasticSolve.F90:2815-2861): from the sign of
/// the body's nodal `Update Reference Displacement`, a majority vote, either
/// mark the body to take this step's solution as its reference (non-negative)
/// or add `K u_ref` of the nodal block to the load.
pub fn add_reference_displacement(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    present: &[bool],
    active: &mut [bool],
    local: &mut LocalSystem,
) -> Result<(), SolverError> {
    let el = ctx.mesh.element(e);
    let Some(body) = ctx.sim.model.body_of_tag(el.tag) else { return Ok(()) };
    if body < 1 || body > present.len() || !present[body - 1] {
        return Ok(());
    }
    let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force).cloned() else { return Ok(()) };
    let Some(upd) = ctx.real_at_nodes(&bf, "update reference displacement", e)? else { return Ok(()) };
    let neg = upd.iter().filter(|&&x| x < 0.0).count();
    if neg <= upd.len() - neg {
        active[body - 1] = true;
        return Ok(());
    }
    active[body - 1] = false;
    let r = ctx.sim.vars.get("reference displacement").expect("checked in solve");
    let rd = r.dofs;
    let n = el.nodes.len();
    let nref = rd * n;
    let mut refd = vec![0.0; nref];
    for (i, &node) in el.nodes.iter().enumerate() {
        let k = match &r.perm {
            Some(p) => p.get(node as usize).copied().unwrap_or(elmer_core::NO_DOF),
            None => node,
        };
        if k != elmer_core::NO_DOF {
            refd[rd * i..rd * (i + 1)].copy_from_slice(&r.values[rd * k as usize..rd * (k as usize + 1)]);
        }
    }
    if nref > local.n {
        return Err(fatal("\"Reference Displacement\" has more components than the displacement"));
    }
    let m = local.n;
    for i in 0..nref {
        local.force[i] += (0..nref).fold(0.0, |a, j| a + local.stiff[i * m + j] * refd[j]);
    }
    Ok(())
}

/// PostProcess (ElasticSolve.F90:2693-2706): the bodies marked active take
/// this step's displacement as their reference.
pub fn update_reference(ctx: &mut SolverCtx<'_>, active: &[bool]) -> Result<(), SolverError> {
    let (disp, dperm) = {
        let f = ctx.primary().ok_or_else(|| fatal("solver has no displacement variable"))?;
        (f.values.to_vec(), f.perm.map(<[u32]>::to_vec))
    };
    let elems: Vec<ElemId> = ctx.active_elements().collect();
    let mut writes: Vec<(usize, usize)> = Vec::new();
    let rd = ctx.sim.vars.get("reference displacement").expect("checked in solve").dofs;
    let rperm = ctx.sim.vars.get("reference displacement").and_then(|r| r.perm.as_deref().map(<[u32]>::to_vec));
    for e in elems {
        let el = ctx.mesh.element(e);
        let Some(body) = ctx.sim.model.body_of_tag(el.tag) else { continue };
        if !active.get(body.wrapping_sub(1)).copied().unwrap_or(false) {
            continue;
        }
        for &node in el.nodes {
            let slot = |p: &Option<Vec<u32>>| match p {
                Some(p) => p.get(node as usize).copied().filter(|&s| s != elmer_core::NO_DOF).map(|s| s as usize),
                None => Some(node as usize),
            };
            if let (Some(k), Some(i)) = (slot(&rperm), slot(&dperm)) {
                writes.push((k, i));
            }
        }
    }
    let r = ctx.sim.vars.get_mut("reference displacement").expect("checked in solve");
    for (k, i) in writes {
        r.values[rd * k..rd * (k + 1)].copy_from_slice(&disp[rd * i..rd * (i + 1)]);
    }
    r.values_changed = true;
    Ok(())
}
