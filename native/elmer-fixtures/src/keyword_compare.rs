//! The `KeywordCompare*` test plugins: each times the keyword fetch of
//! `ListGet*` against the handle-based `ListGetElement*` over `Timer
//! Sweeps` sweeps, counting or integrating what each finds, and stores
//! `SUM(NewCounter) / SUM(OldCounter)` as the variable's value and norm.
//! The timings and the speed-up prints are left out.
//!
//! - `KeywordCompare.F90` and `KeywordCompareBC.F90`: logical, integer,
//!   real and string keywords of the body's Material and Body Force, or the
//!   boundary element's BC. Both fetches read the same sections of the
//!   same element, so the counts come from one lookup run twice.
//! - `KeywordCompareReal.F90`, `KeywordCompareRealVec.F90` and
//!   `KeywordCompareTensor.F90`: `Float Value 1..10` of the Material,
//!   `SUM(value * IP % s)` over the Gauss points (no `detJ`). The old fetch
//!   is `ListGetReal` / `ListGetRealArray` at the nodes, interpolated; the
//!   new one `ListGetElementReal` ([`SolverCtx::element_real`]), which
//!   evaluates a `<key> At IP` keyword at the point itself. The Vec
//!   variant's `ListGetElementRealVec` gives the same per-point values.

use std::sync::Arc;

use elmer_core::{BasisEval, ElemId, ParamMap, Params, NO_DOF};
use elmer_expr::NodeFn;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::ModelView;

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
    /// Scalar `Float Value n` integrals (`KeywordCompareReal.F90`,
    /// `KeywordCompareRealVec.F90`).
    Real,
    /// Tensor `Float Value n` integrals (`KeywordCompareTensor.F90`).
    Tensor,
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

/// [`SolverFactory`](elmer_solver::SolverFactory) for
/// `KeywordCompareReal.F90` and `KeywordCompareRealVec.F90`.
pub fn real_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KeywordCompare { kind: Kind::Real }))
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for `KeywordCompareTensor.F90`.
pub fn tensor_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KeywordCompare { kind: Kind::Tensor }))
}

/// `FunB` of the `RealFunctionTests`: `Model % Nodes % x(n) + y(n)` of the
/// node the keyword is evaluated at.
pub fn node_x_plus_y(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        let c = model.coord(node);
        c[0] + c[1]
    })
}

/// The integrals of `Float Value 1..10` over the active elements, old
/// fetch and new: `([old; 10], [new; 10])`.
fn float_integrals(ctx: &SolverCtx<'_>, elems: &[ElemId], sweeps: i32, tensor: bool) -> Result<([f64; 10], [f64; 10]), SolverError> {
    let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no FE backend"))?;
    let (mut old, mut new) = ([0.0; 10], [0.0; 10]);
    let mut ev = BasisEval::default();
    for key in 0..10 {
        let name = format!("float value {}", key + 1);
        for _ in 0..sweeps {
            for &e in elems {
                let Some(mat) = ctx.body_params(e).and_then(|b| b.material) else { continue };
                let el = ctx.mesh.element(e);
                let (etype, n) = (el.etype, el.nodes.len());
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let rule = fe.quadrature.gauss_points(etype, None);
                if tensor {
                    // ListGetRealArray at the nodes; CYCLE when not found.
                    // ListGetElementReal(..., Rdim, Rtensor) of a tensor is
                    // the nodal values interpolated per component as well.
                    let Some((rows, cols, vals)) = ctx.real_array_at_nodes(mat, &name, e)? else { continue };
                    let m = rows * cols;
                    for qp in &rule {
                        fe.basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let mut sum = 0.0;
                        for c in 0..m {
                            sum += (0..n).fold(0.0, |a, k| a + ev.basis[k] * vals[k * m + c]);
                        }
                        old[key] += sum * qp.weight;
                        new[key] += sum * qp.weight;
                    }
                } else {
                    let nodal = ctx.real_at_nodes(mat, &name, e)?.unwrap_or_else(|| vec![0.0; n]);
                    for qp in &rule {
                        fe.basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let b = &ev.basis[..n];
                        old[key] += b.iter().zip(&nodal).fold(0.0, |a, (b, f)| a + b * f) * qp.weight;
                        new[key] += ctx.element_real(mat, &name, e, b)?.unwrap_or(0.0) * qp.weight;
                    }
                }
            }
        }
        let msg = format!("Compare integrals: {} {} {}", old[key], new[key], new[key] / old[key]);
        ctx.info(CALLER, &msg, 6);
    }
    Ok((old, new))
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
            Kind::Real | Kind::Tensor => {
                ctx.info(CALLER, "Comparing keyword strategies for real values", 4);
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
        let pseudo_norm = match self.kind {
            Kind::Body | Kind::Bc => {
                let count = |c: &mut [f64; 4]| {
                    for _ in 0..sweeps {
                        if matches!(self.kind, Kind::Body) {
                            body_counts(ctx, &elems, c);
                        } else {
                            bc_counts(ctx, &elems, c);
                        }
                    }
                };
                let (mut old, mut new) = ([0.0; 4], [0.0; 4]);
                count(&mut old);
                count(&mut new);
                new.iter().sum::<f64>() / old.iter().sum::<f64>()
            }
            Kind::Real | Kind::Tensor => {
                let (old, new) = float_integrals(ctx, &elems, sweeps, matches!(self.kind, Kind::Tensor))?;
                new.iter().sum::<f64>() / old.iter().sum::<f64>()
            }
        };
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
