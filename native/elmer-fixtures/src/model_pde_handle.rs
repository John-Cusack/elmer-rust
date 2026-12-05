//! `ModelPDEhandle/ModelPDEhandle.F90`: `SUBROUTINE AdvDiffSolver`, the
//! ModelPDE advection-diffusion-reaction equation with its properties read
//! through keyword handles (`ListInitElementKeyword` /
//! `ListGetElementReal`) at the integration points.
//!
//! A handle gives a constant keyword as it is and interpolates any other
//! value from the element's nodes with the basis (`SUM(Basis * values)`),
//! and an absent keyword is zero. Bulk: `D grad.grad + C (a.grad u) v + R u v`
//! and the source; boundary: `Robin Coefficient` and `Field Flux +
//! Robin Coefficient * External Field`. The nonlinear loop stops on
//! `NonlinConverged`. Bubbles (`LCondensate`) are not on the `n:1` path and
//! are refused.
//!
//! The library's `src/ModelPDEhandle.F90` ([`library_factory`]) is the same
//! solver with the bulk rule of `GaussPointsAdapt(Element)`, boundary
//! elements without a BC skipped, and `Integ Test` (or `CutFEM`) leaving
//! `res: integ total area / len / src`, the sums of the bulk weights, the
//! boundary weights and the source. A handle of `<key> At IP`, or of a
//! keyword depending on an integration-point variable, is evaluated at each
//! point (`ListGetElementReal`'s `EvaluateAtIp`). `CutFEM` itself
//! (`DefaultCutFEM`) is refused.

use elmer_core::{BasisEval, ElemId, ElementBasis, FieldKind, LocalSystem, ParamMap, Params, QuadPoint, Quadrature, Value, NO_DOF};
use elmer_fe::ElmerQuadrature;
use elmer_solver::results::add_result;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::hooks::{element_nodes, lagrange_basis};

const CALLER: &str = "AdvDiffSolver";

/// One handle's value on an element.
enum Prop<'a> {
    Absent,
    Const(f64),
    Nodal(Vec<f64>),
    /// Evaluated at each point (`EvaluateAtIp`): `(section, key)`.
    AtIp(&'a ParamMap, &'static str),
}

impl<'a> Prop<'a> {
    fn read(ctx: &SolverCtx<'_>, list: Option<&'a ParamMap>, key: &'static str, e: ElemId) -> Result<Self, SolverError> {
        let Some(list) = list else { return Ok(Prop::Absent) };
        let at_ip = |v: &Value| {
            list.logical(&format!("{key} at ip")) == Some(true)
                || matches!(v, Value::Dependent(d) if d.variables.iter().flat_map(|v| v.split(','))
                    .any(|v| ctx.sim.vars.get(&elmer_core::normalize_key(v)).is_some_and(|x| x.kind == FieldKind::Ip)))
        };
        match list.get(key) {
            None => Ok(Prop::Absent),
            Some(Value::Real { rows: 1, cols: 1, data }) => Ok(Prop::Const(data[0])),
            Some(v) if at_ip(v) => Ok(Prop::AtIp(list, key)),
            Some(_) => Ok(ctx.real_at_nodes(list, key, e)?.map_or(Prop::Absent, Prop::Nodal)),
        }
    }

    /// `ListGetElementReal(handle, Basis, Element, Found)`.
    fn at(&self, ctx: &SolverCtx<'_>, e: ElemId, basis: &[f64]) -> Result<f64, SolverError> {
        Ok(match self {
            Prop::Absent => 0.0,
            Prop::Const(c) => *c,
            Prop::Nodal(v) => basis.iter().zip(v).fold(0.0, |s, (b, x)| s + b * x),
            Prop::AtIp(list, key) => ctx.element_real(list, key, e, basis)?.unwrap_or(0.0),
        })
    }
}

pub struct ModelPdeHandle {
    local: LocalSystem,
    /// `src/ModelPDEhandle.F90` rather than the test's own copy.
    library: bool,
}

fn check(params: &ParamMap) -> Result<(), SolverError> {
    if params.string("element").is_some_and(|e| elmer_core::normalize_key(e) != "n:1")
        || params.logical("bubbles") == Some(true)
    {
        return Err(SolverError::Unsupported("ModelPDEhandle AdvDiffSolver: bubbles or p-elements (LCondensate)".into()));
    }
    Ok(())
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`ModelPdeHandle`].
pub fn factory(params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    check(params)?;
    Ok(Box::new(ModelPdeHandle { local: LocalSystem::zeros(0), library: false }))
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for the library's
/// `ModelPDEhandle` `AdvDiffSolver`.
pub fn library_factory(params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    check(params)?;
    if params.logical("cutfem") == Some(true) {
        return Err(SolverError::Unsupported("ModelPDEhandle AdvDiffSolver: CutFEM (DefaultCutFEM)".into()));
    }
    Ok(Box::new(ModelPdeHandle { local: LocalSystem::zeros(0), library: true }))
}

/// The bulk properties of one element.
struct Bulk<'a> {
    load: Prop<'a>,
    rho: Prop<'a>,
    velo: [Prop<'a>; 3],
    d: Prop<'a>,
    c: Prop<'a>,
    r: Prop<'a>,
}

/// `TotArea`, `TotLen` and `TotSrc` of the library solver.
#[derive(Default)]
struct Totals {
    area: f64,
    len: f64,
    src: f64,
}

/// `LocalMatrix`: stiffness, mass and force over the points `qps`, in the
/// Fortran's order of accumulation.
#[allow(clippy::too_many_arguments)]
fn local_matrix(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    qps: &[QuadPoint],
    xyz: &[[f64; 3]],
    props: &Bulk,
    dim: usize,
    basis: &dyn ElementBasis,
    local: &mut LocalSystem,
    tot: &mut Totals,
) -> Result<(), SolverError> {
    let etype = ctx.mesh.element(e).etype;
    let nd = xyz.len();
    *local = LocalSystem::zeros(nd);
    let mut mass = vec![0.0; nd * nd];
    let mut ev = BasisEval::default();
    for qp in qps {
        basis.eval(etype, xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
        let (b, g) = (&ev.basis[..nd], &ev.dbasis_dx);
        let load = props.load.at(ctx, e, b)?;
        let rho = props.rho.at(ctx, e, b)?;
        let mut a = [0.0; 3];
        a[0] = props.velo[0].at(ctx, e, b)?;
        a[1] = props.velo[1].at(ctx, e, b)?;
        if dim == 3 {
            a[2] = props.velo[2].at(ctx, e, b)?;
        }
        let (d, c, r) = (props.d.at(ctx, e, b)?, props.c.at(ctx, e, b)?, props.r.at(ctx, e, b)?);
        let w = qp.weight * ev.det_j;
        for p in 0..nd {
            for q in 0..nd {
                let m = g[p][0] * g[q][0] + g[p][1] * g[q][1] + g[p][2] * g[q][2];
                local.stiff[p * nd + q] += w * d * m;
            }
        }
        for p in 0..nd {
            for q in 0..nd {
                let adv = (0..dim).fold(0.0, |s, k| s + a[k] * g[q][k]);
                local.stiff[p * nd + q] += w * c * adv * b[p];
                local.stiff[p * nd + q] += w * r * b[q] * b[p];
                mass[p * nd + q] += w * rho * b[q] * b[p];
            }
        }
        for (f, bp) in local.force.iter_mut().zip(b) {
            *f += w * load * bp;
        }
        tot.area += w;
        tot.src += w * load;
    }
    local.mass = Some(mass);
    Ok(())
}

/// `LocalMatrixBC`.
fn local_matrix_bc(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    xyz: &[[f64; 3]],
    (flux, coeff, ext): (&Prop, &Prop, &Prop),
    basis: &dyn ElementBasis,
    local: &mut LocalSystem,
    tot: &mut Totals,
) -> Result<(), SolverError> {
    let etype = ctx.mesh.element(e).etype;
    let nd = xyz.len();
    *local = LocalSystem::zeros(nd);
    let mut ev = BasisEval::default();
    for qp in ElmerQuadrature.gauss_points(etype, None) {
        basis.eval(etype, xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
        let b = &ev.basis[..nd];
        let w = qp.weight * ev.det_j;
        let (f, c, x) = (flux.at(ctx, e, b)?, coeff.at(ctx, e, b)?, ext.at(ctx, e, b)?);
        for p in 0..nd {
            for q in 0..nd {
                local.stiff[p * nd + q] += w * c * b[q] * b[p];
            }
        }
        for (fp, bp) in local.force.iter_mut().zip(b) {
            *fp += w * (f + c * x) * bp;
        }
        tot.len += w;
    }
    Ok(())
}

impl Solver for ModelPdeHandle {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if ctx.primary().is_none_or(|v| v.dofs != 1) {
            return Err(SolverError::Unsupported("ModelPDEhandle AdvDiffSolver: a scalar Variable".into()));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let basis = lagrange_basis(ctx)?;
        let dim = basis.cdim;
        let maxiter = ctx.params().integer("nonlinear system max iterations").map_or(1, |n| n.max(1));
        let bulk: Vec<ElemId> = ctx.active_elements().collect();
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut dofs = Vec::new();
        let mut tot = Totals::default();
        for _ in 0..maxiter {
            ctx.default_initialize()?;
            tot = Totals::default();
            for &e in &bulk {
                let etype = ctx.mesh.element(e).etype;
                let xyz = element_nodes(ctx.mesh, e);
                // GaussPointsAdapt(Element) in the library, GaussPoints in the test's copy.
                let qps = if self.library {
                    ctx.sim.gauss_points_adapt(ctx.mesh, ctx.params(), e)?
                } else {
                    ElmerQuadrature.gauss_points(etype, None)
                };
                let (m, bf) = ctx.body_params(e).map_or((None, None), |b| (b.material, b.body_force));
                let props = Bulk {
                    load: Prop::read(ctx, bf, "field source", e)?,
                    rho: Prop::read(ctx, m, "time derivative coefficient", e)?,
                    velo: [
                        Prop::read(ctx, m, "convection velocity 1", e)?,
                        Prop::read(ctx, m, "convection velocity 2", e)?,
                        Prop::read(ctx, m, "convection velocity 3", e)?,
                    ],
                    d: Prop::read(ctx, m, "diffusion coefficient", e)?,
                    c: Prop::read(ctx, m, "convection coefficient", e)?,
                    r: Prop::read(ctx, m, "reaction coefficient", e)?,
                };
                local_matrix(ctx, e, &qps, &xyz, &props, dim, &basis, &mut self.local, &mut tot)?;
                if transient {
                    ctx.default_first_order_time(&mut self.local, e, dt)?;
                }
                ctx.default_update(&self.local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            for &e in &boundary {
                // ActiveBoundaryElement: every node in the solver's system.
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let xyz = element_nodes(ctx.mesh, e);
                let bc = ctx.bc_params(e);
                // LocalMatrixBC: `IF (.NOT.ASSOCIATED(BC)) RETURN` in the library.
                if self.library && bc.is_none() {
                    continue;
                }
                let flux = Prop::read(ctx, bc, "field flux", e)?;
                let coeff = Prop::read(ctx, bc, "robin coefficient", e)?;
                let ext = Prop::read(ctx, bc, "external field", e)?;
                local_matrix_bc(ctx, e, &xyz, (&flux, &coeff, &ext), &basis, &mut self.local, &mut tot)?;
                ctx.default_update(&self.local, e)?;
            }
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        let p = ctx.params();
        if self.library && (p.logical("cutfem") == Some(true) || p.logical("integ test") == Some(true)) {
            let sim = &mut ctx.sim.model.simulation;
            add_result(sim, "res: integ total area", tot.area);
            add_result(sim, "res: integ total len", tot.len);
            add_result(sim, "res: integ total src", tot.src);
        }
        Ok(())
    }
}
