//! `KeywordCompare/KeywordCompare.F90` and `KeywordCompare4/
//! KeywordCompareBC.F90`: both time the keyword fetch of `ListGet*`
//! against the handle-based `ListGetElement*` over `Timer Sweeps` sweeps,
//! counting what each finds, and store `SUM(NewCounter) / SUM(OldCounter)`
//! as the variable's value and norm.
//!
//! The two fetches read the same sections of the same element (the body's
//! Material and Body Force, or the boundary element's BC), so the counts
//! here come from one lookup run twice; the timings and the speed-up prints
//! are left out.

use elmer_core::{ElemId, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "KeywordCompare";

/// Which of the two plugins.
#[derive(Clone, Copy)]
enum Kind {
    /// Logical, integer and string keywords of the bulk elements' Material
    /// and Body Force (`KeywordCompare.F90`).
    Body,
    /// Logical, integer, real and string keywords of the boundary
    /// elements' BC (`KeywordCompareBC.F90`).
    Bc,
}

pub struct KeywordCompare {
    kind: Kind,
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for `KeywordCompare.F90`.
pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KeywordCompare { kind: Kind::Body }))
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for `KeywordCompareBC.F90`.
pub fn bc_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KeywordCompare { kind: Kind::Bc }))
}

fn logical(p: Option<&ParamMap>, key: &str) -> bool {
    p.and_then(|p| p.logical(key)).unwrap_or(false)
}

fn integer(p: Option<&ParamMap>, key: &str) -> f64 {
    p.and_then(|p| p.integer(key)).map_or(0.0, f64::from)
}

/// `ListGetString(...) == target`.
fn same(p: Option<&ParamMap>, key: &str, target: &str) -> bool {
    p.and_then(|p| p.string(key)).is_some_and(|s| s == target)
}

/// One sweep of `KeywordCompare.F90` over the active elements: the counters
/// of its logical, integer, string and string-comparison passes.
fn body_counts(ctx: &SolverCtx<'_>, elems: &[ElemId], c: &mut [f64; 4]) {
    for &e in elems {
        let bp = ctx.body_params(e);
        let (mat, bf) = (bp.as_ref().and_then(|b| b.material), bp.as_ref().and_then(|b| b.body_force));
        for (p, k) in [(mat, "logical value a"), (mat, "logical value b"), (mat, "logical value c"), (bf, "logical value d")] {
            if logical(p, k) {
                c[0] += 1.0;
            }
        }
        for (p, k) in [(mat, "integer value a"), (mat, "integer value b"), (mat, "integer value c"), (bf, "integer value d")] {
            c[1] += integer(p, k);
        }
        let strings = [(mat, "string value a", "str target a"), (mat, "string value b", "str target b")];
        for (p, k, t) in strings {
            if same(p, k, t) {
                c[2] += 1.0;
                // ListCompareElementString's pass counts the same matches.
                c[3] += 1.0;
            }
        }
    }
}

/// One sweep of `KeywordCompareBC.F90` over the boundary elements the solver
/// is active on (all their nodes in its permutation).
fn bc_counts(ctx: &SolverCtx<'_>, elems: &[ElemId], c: &mut [f64; 4]) {
    for &e in elems {
        let bc = ctx.bc_params(e);
        if logical(bc, "logical value a") {
            c[0] += 1.0;
        }
        c[1] += integer(bc, "integer value b");
        c[2] += bc.and_then(|p| p.real("float value c")).unwrap_or(0.0);
        if same(bc, "string value d", "string target d") {
            c[3] += 1.0;
        }
    }
}

impl Solver for KeywordCompare {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "", 4);
        ctx.info(CALLER, "----------------------------------------------------------", 4);
        let sweeps = ctx.params().integer("timer sweeps").unwrap_or(0).max(0);
        let elems: Vec<ElemId> = match self.kind {
            Kind::Body => {
                ctx.info(CALLER, "Comparing keyword strategies", 4);
                ctx.active_elements().collect()
            }
            Kind::Bc => {
                ctx.info(CALLER, "Comparing keyword strategies for BCs", 4);
                // GetBoundaryElement over all of them, ActiveBoundaryElement.
                let nb = ctx.mesh.n_bulk() as u32;
                let mut dofs = Vec::new();
                (nb..nb + ctx.mesh.n_boundary() as u32)
                    .map(ElemId)
                    .filter(|&e| {
                        ctx.element_dofs(e, &mut dofs);
                        !dofs.is_empty() && !dofs.contains(&NO_DOF)
                    })
                    .collect()
            }
        };
        let count = |c: &mut [f64; 4]| {
            for _ in 0..sweeps {
                match self.kind {
                    Kind::Body => body_counts(ctx, &elems, c),
                    Kind::Bc => bc_counts(ctx, &elems, c),
                }
            }
        };
        let (mut old, mut new) = ([0.0; 4], [0.0; 4]);
        count(&mut old);
        count(&mut new);
        let pseudo_norm = new.iter().sum::<f64>() / old.iter().sum::<f64>();
        ctx.info(CALLER, &format!("PseudoNorm: {pseudo_norm}"), 4);

        let sid = ctx.solver_id();
        let id = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.id == sid)
            .and_then(|s| s.variable)
            .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        let v = ctx.sim.vars.by_id_mut(id);
        v.values.iter_mut().for_each(|x| *x = pseudo_norm);
        v.conv.norm = pseudo_norm;
        ctx.info(CALLER, "Add done", 4);
        ctx.info(CALLER, "----------------------------------------------------------", 4);
        Ok(())
    }
}
