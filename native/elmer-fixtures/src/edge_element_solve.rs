//! `EdgeElementInterpolation/EdgeElementSolve.f90`: `EdgeElementSolver`,
//! the L2 best approximation of `U = (1+z-y, 1-z+x, 1-x+y)` in the
//! lowest-order Piola edge element space (`PiolaVersion = .TRUE.`), and with
//! `Error Computation` the relative error printed as `Error Norm = ...`.
//!
//! `Tabulate Basis` (LocalMatrix, EdgeElementSolve.f90:197-310): the
//! reference basis of the first element of a family is tabulated at the
//! integration points with its `ReorderingAndSignReversionsData` reverted;
//! each element then gets it permuted and signed back and Piola-transformed
//! (`EdgeElementInfo( ..., ReadyEdgeBasis =, ReadyRotBasis = )`).
//! `MyComputeError` sums `(...) * detJ` without the integration weight, as
//! the Fortran does. The rule is `GaussPoints( Element, EdgeBasis=.TRUE.,
//! PReferenceElement=.TRUE. )` (`EdgeElementGaussPoints`):
//! `GaussPointsWedge2(6,3)` on prisms, `GaussPointsPBrick(3,3,3)` on bricks.
//! Ported: prisms (706) and bricks (808). Refused: other element types.

// Index loops mirror the Fortran's.
#![allow(clippy::needless_range_loop)]

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_fe_hp::edge::{edge_basis_reference, edge_element_info_nodal, edge_element_info_ready, reordering_and_sign_reversions, EdgeEval};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "EdgeElementSolver";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(EdgeElementSolve { tables: Vec::new() }))
}

/// `PrismBasis`, `PrismCurlBasis` (`BrickBasis`, ...): per integration
/// point the reference basis and its curl in the default orientation.
type Table = Vec<(Vec<[f64; 3]>, Vec<[f64; 3]>)>;

struct EdgeElementSolve {
    /// `PrismsVisited`, `BricksVisited` with their tables, by element
    /// family (SAVEd across calls).
    tables: Vec<(u16, Table)>,
}

fn fatal(m: impl ToString) -> SolverError {
    SolverError::fatal(CALLER, m.to_string())
}

/// `SUM(a(1:n) * b(1:n))`.
fn sum(a: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for x in a {
        s += x;
    }
    s
}

/// The element's nodes, global indices and `GaussPoints( Element,
/// EdgeBasis=.TRUE., PReferenceElement=.TRUE. )`.
/// The element's coordinates, global node numbers and Gauss rule.
type ElementData = (Vec<[f64; 3]>, Vec<i64>, elmer_fe::quadrature::GaussRule);

fn element(ctx: &SolverCtx<'_>, e: ElemId) -> Result<ElementData, SolverError> {
    let el = ctx.mesh.element(e);
    let rule = match el.etype.0 {
        706 => elmer_pdofs::quadrature::gauss_points_wedge2_p(6, 3).map_err(fatal)?,
        808 => p_brick_27()?,
        c => return Err(SolverError::Unsupported(format!("{CALLER} (EdgeElementSolve.f90) on element type {c}"))),
    };
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    Ok((xyz, gindex, rule))
}

/// `GaussPointsPBrick(3,3,3)` (Integration.F90): the 3-point Gauss rule in
/// each direction, `u` outermost, `s = (W_i W_j) W_k`.
fn p_brick_27() -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let g = elmer_fe::quadrature::gauss_points(ElementType(202), Some(3)).map_err(fatal)?;
    let mut r = elmer_fe::quadrature::GaussRule { u: Vec::new(), v: Vec::new(), w: Vec::new(), s: Vec::new() };
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                r.u.push(g.u[i]);
                r.v.push(g.u[j]);
                r.w.push(g.u[k]);
                r.s.push(g.s[i] * g.s[j] * g.s[k]);
            }
        }
    }
    Ok(r)
}

impl EdgeElementSolve {
    /// `LocalMatrix` (EdgeElementSolve.f90:183-386) with `np = 0`.
    fn local_matrix(&mut self, ctx: &SolverCtx<'_>, e: ElemId, nd: usize, dim: usize, tabulated: bool) -> Result<LocalSystem, SolverError> {
        let (xyz, gindex, rule) = element(ctx, e)?;
        let n = xyz.len();
        let etype = ctx.mesh.element(e).etype;
        let fam = etype.0 / 100;
        let cdim = ctx.mesh.dim();
        let mut stiff = vec![0.0; nd * nd];
        let mut force = vec![0.0; nd];
        let mut reorder = None;
        if tabulated {
            let (perm, sign) = reordering_and_sign_reversions(etype, &gindex).map_err(fatal)?;
            if !self.tables.iter().any(|(f, _)| *f == fam) {
                let mut table = Table::new();
                for t in 0..rule.len() {
                    let ev = edge_basis_reference(etype, 1, &gindex, [rule.u[t], rule.v[t], rule.w[t]]).map_err(fatal)?;
                    if ev.dofs != nd {
                        return Err(fatal(format!("{} edge basis functions for {nd} element dofs", ev.dofs)));
                    }
                    let eb: Vec<[f64; 3]> = (0..nd).map(|i| ev.edge[i].map(|x| sign[i] * x)).collect();
                    let cb: Vec<[f64; 3]> = (0..nd).map(|i| ev.curl[i].map(|x| sign[i] * x)).collect();
                    table.push(((0..nd).map(|i| eb[perm[i]]).collect(), (0..nd).map(|i| cb[perm[i]]).collect()));
                }
                self.tables.push((fam, table));
                let what = if fam == 7 { "PRISM" } else { "BRICK" };
                ctx.info("EdgeElementSolve", &format!("{what} BASIS FUNCTIONS WERE TABULATED"), 10);
                ctx.info(CALLER, &format!("Integration points {:>2}", rule.len()), 10);
            }
            reorder = Some((perm, sign));
        }
        for t in 0..rule.len() {
            let uvw = [rule.u[t], rule.v[t], rule.w[t]];
            let table = self.tables.iter().find(|(f, _)| *f == fam).map(|(_, t)| t);
            let (ev, basis, _) = match (&reorder, table) {
                (Some((perm, sign)), Some(table)) => {
                    let (tb, tc) = &table[t];
                    let mut eb = vec![[0.0; 3]; nd];
                    let mut cb = vec![[0.0; 3]; nd];
                    for i in 0..nd {
                        eb[perm[i]] = tb[i];
                        cb[perm[i]] = tc[i];
                    }
                    for i in 0..nd {
                        eb[i] = eb[i].map(|x| sign[i] * x);
                        cb[i] = cb[i].map(|x| sign[i] * x);
                    }
                    edge_element_info_ready(etype, &xyz, uvw, cdim, EdgeEval { dofs: nd, det: 1.0, edge: eb, curl: cb }).map_err(fatal)?
                }
                _ => edge_element_info_nodal(etype, &xyz, &gindex, uvw, 1, cdim).map_err(fatal)?,
            };
            if ev.dofs != nd {
                return Err(fatal(format!("{} edge basis functions for {nd} element dofs", ev.dofs)));
            }
            let (dj, s) = (ev.det, rule.s[t]);
            let xq = sum((0..n).map(|i| xyz[i][0] * basis[i]));
            let yq = sum((0..n).map(|i| xyz[i][1] * basis[i]));
            let zq = sum((0..n).map(|i| xyz[i][2] * basis[i]));
            let eb = &ev.edge;
            for p in 0..nd {
                for q in 0..nd {
                    stiff[p * nd + q] += 1.0 * sum((0..dim).map(|k| eb[q][k] * eb[p][k])) * dj * s;
                }
                force[p] = force[p]
                    + 1.0 * eb[p][0] * dj * s
                    + 1.0 * eb[p][1] * dj * s
                    + 1.0 * eb[p][2] * dj * s
                    + (zq * eb[p][0] - xq * eb[p][2]) * dj * s
                    + (yq * eb[p][2] - zq * eb[p][1]) * dj * s
                    + (-yq * eb[p][0] + xq * eb[p][1]) * dj * s;
            }
        }
        Ok(LocalSystem { n: nd, stiff, mass: None, damp: None, force })
    }
}

impl Solver for EdgeElementSolve {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if ctx.solver_dofs().is_none() {
            return Err(fatal("the edge element dofs (no DofsBackend)"));
        }
        let p = ctx.params();
        let error_estimation = p.logical("error computation").unwrap_or(false);
        let energy_norm = p.logical("use energy norm").unwrap_or(false);
        let tabulated = p.logical("tabulate basis").unwrap_or(false);
        let dim = ctx.mesh.dim();
        ctx.default_initialize()?;
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let mut slots = Vec::new();
        for &e in &active {
            ctx.element_slots(e, &mut slots);
            if slots.contains(&NO_DOF) {
                return Err(fatal(format!("element {} lacks dofs", e.0)));
            }
            let nd = slots.len();
            let wanted = match ctx.mesh.element(e).etype.family() {
                5 => Some((6, "Indices for a tetrahedron erratic")),
                6 => Some((10, "Indices for a pyramid erratic")),
                7 => Some((15, "Indices for a prism erratic")),
                8 => Some((27, "Indices for a brick erratic")),
                _ => None,
            };
            if let Some((k, m)) = wanted {
                if nd != k {
                    return Err(fatal(m));
                }
            }
            let ls = self.local_matrix(ctx, e, nd, dim, tabulated)?;
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        ctx.default_dirichlet()?;
        ctx.default_solve()?;

        if error_estimation {
            // MyComputeError (EdgeElementSolve.f90:393-474).
            let vals = ctx.primary().ok_or_else(|| fatal("no variable"))?.values.to_vec();
            let cdim = ctx.mesh.dim();
            let mut err = 0.0;
            let mut sol_norm = 0.0;
            for &e in &active {
                ctx.element_slots(e, &mut slots);
                let nd = slots.len();
                let load: Vec<f64> = slots.iter().map(|&s| vals[s as usize]).collect();
                let (xyz, gindex, rule) = element(ctx, e)?;
                let n = xyz.len();
                for t in 0..rule.len() {
                    let uvw = [rule.u[t], rule.v[t], rule.w[t]];
                    let etype = ctx.mesh.element(e).etype;
                    let (ev, basis, _) = edge_element_info_nodal(etype, &xyz, &gindex, uvw, 1, cdim).map_err(fatal)?;
                    let dj = ev.det;
                    let xq = sum((0..n).map(|i| xyz[i][0] * basis[i]));
                    let yq = sum((0..n).map(|i| xyz[i][1] * basis[i]));
                    let zq = sum((0..n).map(|i| xyz[i][2] * basis[i]));
                    let u: [f64; 3] = std::array::from_fn(|c| sum((0..nd).map(|j| load[j] * ev.edge[j][c])));
                    let rotu: [f64; 3] = std::array::from_fn(|c| sum((0..nd).map(|j| load[j] * ev.curl[j][c])));
                    let sol = [1.0 + zq - yq, 1.0 - zq + xq, 1.0 - xq + yq];
                    let rotsol = [2.0; 3];
                    let e3: [f64; 3] = std::array::from_fn(|k| sol[k] - u[k]);
                    let rote: [f64; 3] = std::array::from_fn(|k| rotsol[k] - rotu[k]);
                    let ss = |v: &[f64; 3]| sum(v.iter().map(|x| x * x));
                    if energy_norm {
                        sol_norm += (ss(&sol) + ss(&rotsol)) * dj;
                        err += (ss(&e3) + ss(&rote)) * dj;
                    } else {
                        sol_norm += ss(&sol) * dj;
                        err += ss(&e3) * dj;
                    }
                }
            }
            let msg = format!("Error Norm = {}", crate::poisson_ml::fortran_e(err.sqrt() / sol_norm.sqrt(), 16, 8));
            ctx.info(CALLER, &msg, 1);
        }
        Ok(())
    }
}
