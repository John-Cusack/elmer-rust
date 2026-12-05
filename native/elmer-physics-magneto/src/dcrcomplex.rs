//! `DCRComplexSolve.F90` (fem/src/modules), the complex
//! diffusion-convection-reaction solver `Procedure = "DCRComplexSolve"
//! "DCRComplexSolver"`, in its use as the scalar (gradient) part of the
//! auxiliary-space preconditioner of a VectorHelmholtz solve
//! (`Preconditioning Solver`, a `Prec Solvers` slave).
//!
//! Bulk (`LocalMatrix`, DCRComplexSolve.F90:487-601): `A2 grad u . grad v +
//! (A1r + i A1i) . grad u v + (A0r + i A0i) u v` with the material's
//! `Amatrix`, `Avector 1|2` and `Ascalar 1|2`, the load `Pressure Source
//! 1|2` of the body force. The right-hand side is then replaced by the
//! transposed gradient projection of the `Edge Residual Name` field
//! (`NodalGradientToNedelecInterpolation_GlobalMatrix`, created on the
//! first visit). Boundary (`LocalMatrixBoundary`, 606-717, the
//! preconditioner branch): `(B0r + i B0i) grad u . grad v` with `Bscalar
//! 1|2`. After Dirichlet conditions and the solve, the gradient of the
//! solution is projected into the `Edge Update Name` field.
//!
//! Refused: the use outside the preconditioner (the full boundary
//! condition with `Bvector` and `Wave Flux`), `Bubbles`, other than
//! Cartesian coordinates, adaptive mesh refinement, a transient run, and
//! edge bases other than the lowest-order first-kind Piola one.

use num_complex::Complex64 as C;

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "DCRComplexSolve";

pub const PROC: (&str, &str) = ("DCRComplexSolve", "DCRComplexSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROC.0, PROC.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(DcrComplex::default()))
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

/// The solver; `Proj` is the SAVEd gradient projection.
#[derive(Default)]
struct DcrComplex {
    proj: Option<elmer_core::CsrMatrix<f64>>,
}

/// `InputTensor(Tensor, IsScalar, Name, Material, n, NodeIndexes)`
/// (DCRComplexSolve.F90:388-439): `t[i][j][node]`, a scalar on the
/// diagonal, a row or a column of a 1-by-k array on the diagonal, else
/// the leading 3x3 block; zero without the keyword.
fn input_tensor(ctx: &SolverCtx<'_>, section: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<[[Vec<f64>; 3]; 3], SolverError> {
    let mut t: [[Vec<f64>; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| vec![0.0; n]));
    let Some((rows, cols, v)) = (match section {
        Some(s) => ctx.real_array_at_nodes(s, key, e)?,
        None => None,
    }) else {
        return Ok(t);
    };
    let at = |i: usize, j: usize, k: usize| v[k * rows * cols + i * cols + j];
    let (n1, n2) = (rows.min(3), cols.min(3));
    for k in 0..n {
        if n1 == 1 && n2 == 1 {
            for (i, ti) in t.iter_mut().enumerate() {
                ti[i][k] = at(0, 0, k);
            }
        } else if n1 == 1 {
            for (i, ti) in t.iter_mut().enumerate().take(n2) {
                ti[i][k] = at(0, i, k);
            }
        } else if n2 == 1 {
            for (i, ti) in t.iter_mut().enumerate().take(n1) {
                ti[i][k] = at(i, 0, k);
            }
        } else {
            for (i, ti) in t.iter_mut().enumerate().take(n1) {
                for (j, tij) in ti.iter_mut().enumerate().take(n2) {
                    tij[k] = at(i, j, k);
                }
            }
        }
    }
    Ok(t)
}

/// `InputVector(Tensor, IsScalar, Name, Material, n, NodeIndexes)`
/// (DCRComplexSolve.F90:444-482): `v[i][node]` from a row or column.
fn input_vector(ctx: &SolverCtx<'_>, section: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<[Vec<f64>; 3], SolverError> {
    let mut t: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0; n]);
    let Some((rows, cols, v)) = (match section {
        Some(s) => ctx.real_array_at_nodes(s, key, e)?,
        None => None,
    }) else {
        return Ok(t);
    };
    let (n1, n2) = (rows.min(3), cols.min(3));
    for k in 0..n {
        if n1 == 1 {
            for (i, ti) in t.iter_mut().enumerate().take(n2) {
                ti[k] = v[k * rows * cols + i];
            }
        } else {
            for (i, ti) in t.iter_mut().enumerate().take(n1) {
                ti[k] = v[k * rows * cols + i * cols];
            }
        }
    }
    Ok(t)
}

/// `ListGetReal(section, key, n, NodeIndexes)`: zeros without the keyword.
fn nodal(ctx: &SolverCtx<'_>, section: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    Ok(match section {
        Some(s) => ctx.real_at_nodes(s, key, e)?.unwrap_or_else(|| vec![0.0; n]),
        None => vec![0.0; n],
    })
}

/// `SUM(v(1:n) * Basis(1:n))`.
fn sum_basis(v: &[f64], basis: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, b) in v.iter().zip(basis) {
        s += x * b;
    }
    s
}

/// The element's coefficients at its nodes.
struct BulkCoeffs {
    a2: [[Vec<f64>; 3]; 3],
    a1r: [Vec<f64>; 3],
    a1i: [Vec<f64>; 3],
    a0r: Vec<f64>,
    a0i: Vec<f64>,
    load: [Vec<f64>; 2],
}

/// `LocalMatrix` at one point (DCRComplexSolve.F90:536-576), `s` the
/// weight times the element metric, into the complex `stiff(n, n)` and
/// `force(n)`; Cartesian (`Metric` the identity), no bubbles.
fn bulk_point(stiff: &mut [C], force: &mut [C], c: &BulkCoeffs, basis: &[f64], db: &[[f64; 3]], s: f64, dim: usize) {
    let n = basis.len();
    let metric = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
    let l1 = sum_basis(&c.load[0], basis);
    let l2 = sum_basis(&c.load[1], basis);
    let a0r = sum_basis(&c.a0r, basis);
    let a0i = sum_basis(&c.a0i, basis);
    let mut a1r = [0.0; 3];
    let mut a1i = [0.0; 3];
    let mut a2 = [[0.0; 3]; 3];
    for i in 0..dim {
        a1r[i] += sum_basis(&c.a1r[i], basis);
        a1i[i] += sum_basis(&c.a1i[i], basis);
        for j in 0..dim {
            a2[i][j] += sum_basis(&c.a2[i][j], basis);
        }
    }
    for p in 0..n {
        for q in 0..n {
            let mut a = C::new(a0r, a0i) * basis[q] * basis[p];
            for i in 0..dim {
                a += C::new(a1r[i], a1i[i]) * db[q][i] * basis[p];
                for j in 0..dim {
                    for k in 0..dim {
                        a += metric(i, j) * a2[i][k] * db[q][k] * db[p][j];
                    }
                }
            }
            stiff[p * n + q] += a * s;
        }
        force[p] += C::new(l1, l2) * (s * basis[p]);
    }
}

/// `LocalMatrixBoundary`'s preconditioner branch at one point
/// (DCRComplexSolve.F90:645-664): `(B0r + i B0i) SUM(dBasisdx(p,:) *
/// dBasisdx(q,:)) s`.
fn boundary_point(stiff: &mut [C], b0: C, db: &[[f64; 3]], s: f64) {
    let n = db.len();
    for p in 0..n {
        for q in 0..n {
            let mut g = 0.0;
            for k in 0..3 {
                g += db[p][k] * db[q][k];
            }
            stiff[p * n + q] += b0 * g * s;
        }
    }
}

/// The complex local system as the interleaved real one.
fn to_real(n: usize, stiff: &[C], force: &[C]) -> LocalSystem {
    let m = 2 * n;
    let mut ls = LocalSystem { n: m, stiff: vec![0.0; m * m], mass: None, damp: None, force: vec![0.0; m] };
    for p in 0..n {
        for q in 0..n {
            let a = stiff[p * n + q];
            ls.stiff[2 * p * m + 2 * q] = a.re;
            ls.stiff[2 * p * m + 2 * q + 1] = -a.im;
            ls.stiff[(2 * p + 1) * m + 2 * q] = a.im;
            ls.stiff[(2 * p + 1) * m + 2 * q + 1] = a.re;
        }
        ls.force[2 * p] = force[p].re;
        ls.force[2 * p + 1] = force[p].im;
    }
    ls
}

fn eval(code: u16, xyz: &[[f64; 3]], uvw: [f64; 3], status: &mut MetricStatus) -> Result<BasisEval, SolverError> {
    let def = elmer_fe::element_type(code).map_err(|e| SolverError::fatal("ElementInfo", e.to_string()))?;
    let mut be = BasisEval::default();
    elmer_fe::info::element_info(def, xyz, uvw, 3, status, &mut be).map_err(|e| SolverError::fatal("ElementInfo", e.to_string()))?;
    Ok(be)
}

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    if sp.logical("preconditioning solver") != Some(true) {
        return Err(unsupported("the use outside the auxiliary-space preconditioner"));
    }
    for k in ["bubbles", "adaptive mesh refinement"] {
        if sp.logical(k) == Some(true) {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    let cs = ctx.sim.model.simulation.string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
    if !cs.trim().starts_with("cartesian") {
        return Err(unsupported("a non-Cartesian coordinate system"));
    }
    Ok(())
}

impl Solver for DcrComplex {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        if transient {
            return Err(unsupported("a transient run"));
        }
        let sp = ctx.params().clone();
        check(ctx, &sp)?;
        let Some(var) = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.variable) else { return Ok(()) };
        // LocalNodes = COUNT(PressurePerm > 0).
        if ctx.sim.vars.by_id(var).perm.as_deref().is_some_and(|p| p.iter().all(|&s| s == NO_DOF)) {
            return Ok(());
        }
        let dim = ctx.mesh.dim();
        let upd = sp
            .string("edge update name")
            .map(str::to_string)
            .ok_or_else(|| SolverError::fatal(CALLER, "Give Edge Update Name to enable the use as a preconditioner"))?;
        let upd_id = ctx.sim.vars.id(&upd).ok_or_else(|| SolverError::fatal("VariableGet", format!("Could not find variable: {upd}")))?;
        let res = sp
            .string("edge residual name")
            .map(str::to_string)
            .ok_or_else(|| SolverError::fatal(CALLER, "Give Edge Residual Name to enable the use as a preconditioner"))?;
        let res_id = ctx.sim.vars.id(&res).ok_or_else(|| SolverError::fatal("VariableGet", format!("Could not find variable: {res}")))?;
        let edge_solver = ctx.sim.exporting_solver(&res).ok_or_else(|| unsupported(format!("the edge residual '{res}' is no exported variable")))?;
        let edge_params = &ctx.sim.slots.iter().find(|s| s.id == edge_solver).ok_or_else(|| SolverError::fatal(CALLER, "no edge solver"))?.params;
        let (piola, second, degree) = crate::vectorhelmholtz::style(edge_params);
        if degree != 1 {
            return Err(SolverError::fatal(CALLER, "The lowest-order edge basis assumed"));
        }
        if !piola || second {
            return Err(unsupported("an edge basis other than the first-kind Piola one"));
        }
        let nonlinear_iter = sp.integer("nonlinear system max iterations").unwrap_or(1);

        let nbulk = ctx.mesh.n_bulk();
        if self.proj.is_none() {
            ctx.info(CALLER, "Creating projection matrix to map a nodal solution into vector element space", 6);
            let dofs = ctx.solver_dofs_of(edge_solver).ok_or_else(|| SolverError::fatal(CALLER, "the edge solver has no DOFs"))?;
            let mesh = ctx.mesh;
            let layout = crate::nedelec::hcurl_layout(nbulk, &|i| mesh.element(ElemId(i as u32)).etype.0, dofs).map_err(|m| SolverError::fatal(CALLER, m))?;
            let (nv, ev) = (ctx.sim.vars.by_id(var), ctx.sim.vars.by_id(res_id));
            let perm = nv.perm.as_deref().ok_or_else(|| SolverError::fatal(CALLER, "the solver variable has no permutation"))?;
            let proj = crate::nedelec::nodal_gradient_to_nedelec(&layout, &|k| mesh.coord(k), perm, ev.dofs, nv.dofs, ev.values.len(), nv.values.len())
                .map_err(|m| SolverError::fatal("NodalGradientToNedelecInterpolation_GlobalMatrix", m))?;
            self.proj = Some(proj);
        }
        let proj = self.proj.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no projection matrix"))?;

        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut slots = Vec::new();
        let mut status = MetricStatus::default();
        for iter in 1..=nonlinear_iter.max(1) {
            ctx.info(CALLER, " ", 4);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, &format!(" DCRComplex iteration{iter:>12}"), 4);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, " ", 4);
            ctx.info(CALLER, "Starting Assembly", 4);
            ctx.default_initialize()?;
            for &e in &active {
                let el = ctx.mesh.element(e);
                let (code, n) = (el.etype.0, el.nodes.len());
                ctx.element_slots(e, &mut slots);
                if slots.len() != n || slots.contains(&NO_DOF) {
                    return Err(unsupported("elements with other than nodal DOFs"));
                }
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let bp = ctx.body_params(e);
                let (material, body_force) = (bp.as_ref().and_then(|b| b.material).cloned(), bp.as_ref().and_then(|b| b.body_force).cloned());
                let c = BulkCoeffs {
                    a2: input_tensor(ctx, material.as_ref(), "amatrix", e, n)?,
                    a1r: input_vector(ctx, material.as_ref(), "avector 1", e, n)?,
                    a1i: input_vector(ctx, material.as_ref(), "avector 2", e, n)?,
                    a0r: nodal(ctx, material.as_ref(), "ascalar 1", e, n)?,
                    a0i: nodal(ctx, material.as_ref(), "ascalar 2", e, n)?,
                    load: [nodal(ctx, body_force.as_ref(), "pressure source 1", e, n)?, nodal(ctx, body_force.as_ref(), "pressure source 2", e, n)?],
                };
                let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let mut stiff = vec![C::new(0.0, 0.0); n * n];
                let mut force = vec![C::new(0.0, 0.0); n];
                for t in 0..rule.len() {
                    let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                    let s = rule.s[t] * be.det_j;
                    bulk_point(&mut stiff, &mut force, &c, &be.basis[..n], &be.dbasis_dx[..n], s, dim);
                }
                ctx.default_update(&to_real(n, &stiff, &force), e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            let r = ctx.sim.vars.by_id(res_id).values.clone();
            if r.len() != proj.nrows {
                return Err(SolverError::fatal(CALLER, "the edge residual does not match the projection matrix"));
            }
            let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
            elmer_sparse::spmv_transpose(proj, &r, &mut sys.rhs);

            for &e in &boundary {
                let el = ctx.mesh.element(e);
                if el.etype.0 == 101 {
                    continue;
                }
                let Some(bc) = ctx.bc_params(e).cloned() else { continue };
                ctx.element_slots(e, &mut slots);
                if slots.is_empty() || slots.contains(&NO_DOF) {
                    continue;
                }
                let (code, n) = (el.etype.0, el.nodes.len());
                if slots.len() != n {
                    return Err(unsupported("boundary elements with other than nodal DOFs"));
                }
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let b0r = nodal(ctx, Some(&bc), "bscalar 1", e, n)?;
                let b0i = nodal(ctx, Some(&bc), "bscalar 2", e, n)?;
                let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let mut stiff = vec![C::new(0.0, 0.0); n * n];
                for t in 0..rule.len() {
                    let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                    let basis = &be.basis[..n];
                    let s = rule.s[t] * be.det_j;
                    let b0 = C::new(sum_basis(&b0r, basis), sum_basis(&b0i, basis));
                    boundary_point(&mut stiff, b0, &be.dbasis_dx[..n], s);
                }
                ctx.default_update(&to_real(n, &stiff, &vec![C::new(0.0, 0.0); n]), e)?;
            }
            ctx.default_finish_boundary_assembly()?;
            ctx.info(CALLER, "Assembly done", 4);
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        ctx.default_finish()?;
        ctx.info(CALLER, "Projecting nodal solution to vector element space", 6);
        let x = ctx.sim.vars.by_id(var).values.clone();
        let u = ctx.sim.vars.by_id_mut(upd_id);
        elmer_sparse::spmv(proj, &x, &mut u.values);
        u.values_changed = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// With only `Amatrix = a` the bulk point is `a s grad u . grad v`
    /// (the constant interpolated through the basis); a constant field
    /// is in its kernel.
    #[test]
    fn the_bulk_point_is_the_scaled_laplacian() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.1, 0.0], [0.2, 1.3, 0.1], [0.1, 0.3, 0.9]];
        let mut status = MetricStatus::default();
        let be = eval(504, &xyz, [0.2, 0.3, 0.1], &mut status).unwrap();
        let (basis, db) = (&be.basis[..4], &be.dbasis_dx[..4]);
        let z = || vec![0.0; 4];
        let a = -20.25;
        let mut a2: [[Vec<f64>; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| z()));
        for (i, r) in a2.iter_mut().enumerate() {
            r[i] = vec![a; 4];
        }
        let c = BulkCoeffs { a2, a1r: [z(), z(), z()], a1i: [z(), z(), z()], a0r: z(), a0i: z(), load: [z(), z()] };
        let mut stiff = vec![C::new(0.0, 0.0); 16];
        let mut force = vec![C::new(0.0, 0.0); 4];
        bulk_point(&mut stiff, &mut force, &c, basis, db, 0.5, 3);
        let ai = sum_basis(&[a; 4], basis);
        for p in 0..4 {
            let row: C = (0..4).map(|q| stiff[p * 4 + q]).sum();
            assert!(row.norm() < 1e-12);
            for q in 0..4 {
                let g: f64 = (0..3).map(|k| db[q][k] * db[p][k]).sum();
                assert!((stiff[p * 4 + q] - C::new(ai * g * 0.5, 0.0)).norm() < 1e-12);
            }
            assert_eq!(force[p], C::new(0.0, 0.0));
        }
    }
}
