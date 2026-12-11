//! `PoissonSolver` of the library module `Poisson` (fem/src/modules/
//! Poisson.F90), `Procedure = "Poisson" "PoissonSolver"`: `-div grad u =
//! Source` on the active elements, with the body force `Source` at the
//! element nodes. The circuit cases solve it first for the coil direction
//! field (`Alpha`).
//!
//! The boundary loop adds the electrode loads (`Positive Electrode` 1,
//! `Negative Electrode` -1) when the variable is named `w`; for any other
//! variable it adds nothing.
//!
//! A case that ships its own `Poisson.f90` loads that one instead (Load.c
//! searches the case directory first); `elmer-fixtures` ports those per
//! case. On p elements (`Element = p:N`) the basis is the scalar
//! `ElementInfo`'s and the source is interpolated by the nodal functions
//! alone; their bubbles are global dofs. Refused: local bubbles (the
//! `CondensateP` path).

use elmer_core::{BasisEval, ElemId, ElementBasis, LocalSystem, ParamMap, Params, QuadPoint, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

/// `Procedure = "Poisson" "PoissonSolver"`.
pub const PROCEDURE: (&str, &str) = ("Poisson", "PoissonSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

fn factory(params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    if params.logical("bubbles") == Some(true) {
        return Err(SolverError::Unsupported("Poisson PoissonSolver: Bubbles (CondensateP)".into()));
    }
    Ok(Box::new(PoissonSolver))
}

struct PoissonSolver;

impl Solver for PoissonSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if ctx.primary().is_some_and(|v| v.dofs != 1) {
            return Err(SolverError::Unsupported("Poisson PoissonSolver: a variable of more than one dof".into()));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        // IF (.NOT.ASSOCIATED(Solver % Matrix)) RETURN
        if ctx.primary().is_none() {
            return Ok(());
        }
        ctx.default_initialize()?;
        let active: Vec<ElemId> = ctx.active_elements().collect();
        let mut ev = BasisEval::default();
        let mut slots = Vec::new();
        for e in active {
            // The p basis and rule of a solver with p dofs, else the nodal
            // ones; `nd` dofs on `n` nodes.
            let etype = ctx.mesh.element(e).etype;
            let p_basis;
            let (basis, rule, nodes): (&dyn ElementBasis, Vec<QuadPoint>, Vec<u32>) = match ctx.solver_dofs() {
                Some(d) => {
                    if d.local_bubbles(e) > 0 {
                        return Err(SolverError::Unsupported("Poisson PoissonSolver: local bubbles (CondensateP)".into()));
                    }
                    d.element_slots(e, &mut slots);
                    p_basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                    (&*p_basis, rule, d.element_nodes(e))
                }
                None => {
                    ctx.element_slots(e, &mut slots);
                    let fe = ctx
                        .sim
                        .backends
                        .fe
                        .as_ref()
                        .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
                    (&*fe.basis, fe.quadrature.gauss_points(etype, None), ctx.mesh.element(e).nodes.to_vec())
                }
            };
            let (n, nd) = (nodes.len(), slots.len());
            if nd < n {
                return Err(SolverError::Unsupported(format!(
                    "Poisson PoissonSolver: element {} with {nd} dofs on {n} nodes",
                    e.0
                )));
            }
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            // LOAD = 0; Load(1:n) = GetReal(BodyForce, 'Source', Found)
            let load = match ctx.body_params(e).and_then(|b| b.body_force) {
                Some(bf) => ctx.real_at_nodes(bf, "source", e)?.unwrap_or_else(|| vec![0.0; n]),
                None => vec![0.0; n],
            };
            // LocalMatrix: STIFF += s*DetJ * MATMUL(dBasisdx, TRANSPOSE(dBasisdx)),
            // FORCE += s*DetJ * LoadAtIP * Basis.
            let mut local = LocalSystem::zeros(nd);
            for qp in rule {
                basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                if ev.basis.len() < nd {
                    return Err(SolverError::fatal(
                        "PoissonSolver",
                        format!("element {} has {} basis functions, {nd} dofs", e.0, ev.basis.len()),
                    ));
                }
                let load_at_ip = ev.basis[..n].iter().zip(&load).fold(0.0, |s, (b, l)| s + b * l);
                let w = qp.weight * ev.det_j;
                let g = &ev.dbasis_dx;
                for p in 0..nd {
                    for q in 0..nd {
                        local.stiff[p * nd + q] += w * (g[p][0] * g[q][0] + g[p][1] * g[q][1] + g[p][2] * g[q][2]);
                    }
                    local.force[p] += w * load_at_ip * ev.basis[p];
                }
            }
            ctx.default_update(&local, e)?;
        }

        // The boundary loop: the electrode load of the variable `w`; the
        // zero matrix and force of any other variable add nothing.
        if ctx.variable_name() == Some("w") {
            if ctx.solver_dofs().is_some() {
                return Err(SolverError::Unsupported("Poisson PoissonSolver: the electrode load of w on p elements".into()));
            }
            let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
            for e in bnd {
                // ActiveBoundaryElement; point elements are skipped.
                ctx.element_slots(e, &mut slots);
                if slots.is_empty() || slots.contains(&NO_DOF) {
                    continue;
                }
                let el = ctx.mesh.element(e);
                let (etype, n) = (el.etype, el.nodes.len());
                if etype.0 / 100 == 1 {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary elements carry a condition");
                let pos = bc.logical("positive electrode") == Some(true);
                let neg = bc.logical("negative electrode") == Some(true);
                let value = if neg {
                    -1.0
                } else if pos {
                    1.0
                } else {
                    0.0
                };
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let mut local = LocalSystem::zeros(n);
                let fe = ctx
                    .sim
                    .backends
                    .fe
                    .as_ref()
                    .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
                for qp in fe.quadrature.gauss_points(etype, None) {
                    fe.basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let load_at_ip = ev.basis[..n].iter().fold(0.0, |s, b| s + b * value);
                    for j in 0..n {
                        local.force[j] += qp.weight * ev.det_j * load_at_ip * ev.basis[j];
                    }
                }
                ctx.default_update(&local, e)?;
            }
        }

        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        ctx.default_dirichlet()?;
        ctx.default_solve()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Value;

    /// `CondensateP` is not ported; p elements are.
    #[test]
    fn bubbles_are_refused() {
        let mut p = ParamMap::default();
        assert!(factory(&p).is_ok());
        p.insert("Element", Value::Str("p:2".into()));
        assert!(factory(&p).is_ok());
        let mut p = ParamMap::default();
        p.insert("Bubbles", Value::Logical(true));
        assert!(factory(&p).is_err());
    }
}
