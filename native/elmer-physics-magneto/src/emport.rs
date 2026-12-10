//! `EMPort.F90` (fem/src/modules) `EMPortSolver`: the eigenmodes of a 2D
//! waveguide port cross-section with the scalar potential (`Use Potential
//! = True`), their power normalization, the non-homogeneous (unit voltage)
//! solution, the port impedance and the nodal field `EF2D`
//! (`Calculate Nodal Field`).
//!
//! [`init_section`] is `EMPortSolver_Init0`: the complex `Eport` variable
//! of `Element = "n:2 e:1 ..."` (`Ez` and `V` per node, the transverse
//! field on the edges), the eigen analysis keywords and, on `Port Ground` /
//! `Unit Voltage` boundaries, the `Eport re|im {n} 1|2` and `{e}` values.
//!
//! The solve:
//! - `LocalMatrix_With_Potentials` on `GaussPoints(EdgeBasis, PReference
//!   =Piola)` with the Piola basis; complex `Nu`, `Eps`.
//! - `DefaultDirichletBCs` with the `{n}` construct and the `{e}` zeros.
//! - `Eigen System Shift Automatic`: `-(Omega SQRT(maxeps maxmu))**2`, then
//!   `DefaultSolve` (the complex shifted eigen system of elmer-solver).
//! - `Beta = SQRT(-lambda)`, normalization by the port power, the
//!   non-homogeneous mode (`K - lambda M` solved and made orthogonal to the
//!   eigenvector), the impedance, `EMPortPost`.
//!
//! Without `Use Potential` the nodal DOF is the scaled `E_z` alone
//! (`LocalMatrix`, element `n:1 e:1 ...`); its power uses `grad E_z / (i
//! Beta)`.
//!
//! In 3D the port surfaces are boundary elements made active by a BC
//! `Body Id`; `Port Index` (or `Constraint Mode` of an `eigenmode` port)
//! splits them into ports (EMPort.F90:259-341). With several ports
//! each gets its own matrix (`CreateMatrix(..., "Port Label k", BcMode)`),
//! eigen solve, `Beta` (also set as the BCs' `Port Beta`), power
//! normalization and `EMPortPost` share; the eigenvectors are copied back
//! to the solver's numbering (`SaveEigenVectors`). A material key missing
//! on the port body comes from a parent (`ListGetElementRealParent`).
//!
//! Ported: first-order Piola triangles and quadrilaterals (with their two
//! bubbles), in 2D without port indices, in 3D without the potential, the
//! impedance BCs or a parallel run; `Calculate Nodal Field` (on triangles
//! in 3D); in 2D without the potential also the second-order basis
//! (`Quadratic Approximation`, `n:1 e:2 -tri b:2`) on 6-node triangles
//! with its two DOFs per boundary edge. Refused otherwise.

// Index loops mirror the Fortran's.
#![allow(clippy::needless_range_loop)]

use num_complex::Complex64 as C;

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_itermethods::IterScalar;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::case::has_prefix;

const CALLER: &str = "EMPortSolver";

pub const PROC: (&str, &str) = ("EMPort", "EMPortSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROC.0, PROC.1, |_| Ok(Box::new(EmPort)));
}

pub fn is_section(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p)
        .is_some_and(|(l, e)| l.trim_start_matches("./").eq_ignore_ascii_case(PROC.0) && e.eq_ignore_ascii_case(PROC.1))
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `EMPortSolver_Init0` (no primary `VectorHelmholtzSolver` keywords are
/// copied: a section with one is refused at the solve).
pub fn init_section(p: &mut ParamMap, bcs: &mut [ParamMap]) {
    let use_v = p.logical("use potential") == Some(true);
    add_new(p, "Linear System Complex", Value::Logical(true));
    add_new(p, "Variable DOFs", Value::Integer(vec![2]));
    add_new(p, "Eigen Analysis", Value::Logical(true));
    add_new(p, "Nonlinear System Max Iterations", Value::Integer(vec![1]));
    if p.get("element").is_none() {
        let quadratic = p.logical("quadratic approximation") == Some(true);
        let second = p.logical("second kind basis") == Some(true);
        let piola = p.logical("use piola transform") == Some(true) || quadratic || second;
        let e = if use_v {
            if piola {
                "n:2 e:1 -quad_face b:2 -quad b:2 -brick b:3"
            } else {
                "n:2 e:1"
            }
        } else if quadratic && second {
            "n:1 e:3 -tri b:3 -tri_face b:3"
        } else if quadratic {
            "n:1 e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2"
        } else if second {
            "n:1 e:2"
        } else if piola {
            "n:1 e:1 -quad_face b:2 -quad b:2 -brick b:3"
        } else {
            "n:1 e:1"
        };
        p.insert("Element", Value::Str(e.into()));
    }
    for bc in bcs.iter_mut() {
        let ground = bc.logical("port ground") == Some(true);
        let unit = bc.logical("unit voltage") == Some(true);
        if !(ground || unit) {
            continue;
        }
        let c = if ground { 0.0 } else { 1.0 };
        if use_v {
            bc.insert("Eport re {n} 1", Value::real(0.0));
            bc.insert("Eport re {n} 2", Value::real(c));
            bc.insert("Eport im {n} 1", Value::real(0.0));
            bc.insert("Eport im {n} 2", Value::real(0.0));
        } else {
            bc.insert("Eport re", Value::real(0.0));
            bc.insert("Eport im", Value::real(0.0));
        }
        bc.insert("Eport re {e}", Value::real(0.0));
        bc.insert("Eport im {e}", Value::real(0.0));
    }
    add_new(p, "Variable", Value::Str("Eport[Eport re:1 Eport im:1]".into()));
    p.insert("Linear System Refactorize", Value::Logical(true));
    add_new(p, "Skip Compute Nonlinear Change", Value::Logical(true));
    add_new(p, "Skip Compute Steady State Change", Value::Logical(true));
    add_new(p, "Variable Output", Value::Logical(false));
    add_new(p, "post: Skip Compute Nonlinear Change", Value::Logical(true));
    add_new(p, "post: Linear System Complex", Value::Logical(false));
    add_new(p, "post: Variable Output", Value::Logical(false));
    add_new(p, "Eigen System Sorting", Value::Str("smallest real part".into()));
    add_new(p, "Eigenvector Normalization by Power", Value::Logical(true));
    if p.get("eigen system shift").is_none() {
        add_new(p, "Eigen System Shift Automatic", Value::Logical(true));
    }
    add_new(p, "Linear System Nullify Guess", Value::Logical(true));
}

#[inline]
fn mul(a: C, b: C) -> C {
    C::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}

/// A real times a complex, componentwise (gfortran's lowering).
#[inline]
fn rmul(a: f64, z: C) -> C {
    C::new(a * z.re, a * z.im)
}

#[inline]
fn div(a: C, b: C) -> C {
    a.fortran_div(b)
}

/// glibc `csqrt` for finite, moderately sized arguments.
fn csqrt(z: C) -> C {
    let (re, im) = (z.re, z.im);
    if im == 0.0 {
        return if re < 0.0 { C::new(0.0, (-re).sqrt().copysign(im)) } else { C::new(re.sqrt().abs(), im) };
    }
    if re == 0.0 {
        let r = if im.abs() >= 2.0 * f64::MIN_POSITIVE { (0.5 * im.abs()).sqrt() } else { 0.5 * (2.0 * im.abs()).sqrt() };
        return C::new(r, r.copysign(im));
    }
    let d = re.hypot(im);
    let (r, s);
    if re > 0.0 {
        r = (0.5 * (d + re)).sqrt();
        s = 0.5 * (im / r);
    } else {
        s = (0.5 * (d - re)).sqrt();
        r = (0.5 * (im / s)).abs();
    }
    C::new(r, s.copysign(im))
}

/// `SUM(a(1:3) * b(1:3))`.
fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]
}

/// `EdgeElementGaussPoints` of the Piola basis of `degree` 1 or 2:
/// `GaussPointsTriangle(3 or 6, PReferenceElement=.TRUE.)`,
/// `GaussPointsQuad(9)`.
fn rule(code: u16, degree: u8) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    if code / 100 == 4 {
        return elmer_fe::quadrature::gauss_points(ElementType(404), Some(9)).map_err(|e| SolverError::fatal(CALLER, e.to_string()));
    }
    let np = if degree == 2 { 6 } else { 3 };
    let mut p = elmer_fe::quadrature::gauss_points(ElementType(303), Some(np)).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let sqrt3 = 3.0f64.sqrt();
    for i in 0..p.len() {
        let (u, v, s) = (p.u[i], p.v[i], p.s[i]);
        p.u[i] = -1.0 + 2.0 * u + v;
        p.v[i] = sqrt3 * v;
        p.s[i] = sqrt3 * 2.0 * s;
    }
    Ok(p)
}

/// A real material keyword at element `e`'s nodes, interpolated with
/// `basis` (a constant directly); `None` when absent.
pub(crate) fn real_coeff(ctx: &SolverCtx<'_>, m: &ParamMap, k: &str, e: ElemId, basis: &[f64]) -> Result<Option<f64>, SolverError> {
    Ok(match m.get(k) {
        None => None,
        Some(Value::Real { data, .. }) if data.len() == 1 => Some(data[0]),
        Some(_) => {
            let v = ctx.real_at_nodes(m, k, e)?.unwrap_or_default();
            let mut s = 0.0;
            for (b, x) in basis.iter().zip(&v) {
                s += b * x;
            }
            Some(s)
        }
    })
}

/// `ListGetElementComplex(h, Basis, Element)` of a material keyword (and
/// its `im`): `None` when neither is given.
pub(crate) fn complex_coeff(ctx: &SolverCtx<'_>, m: Option<&ParamMap>, key: &str, e: ElemId, basis: &[f64]) -> Result<Option<C>, SolverError> {
    let Some(m) = m else { return Ok(None) };
    let re = real_coeff(ctx, m, key, e, basis)?;
    let im = real_coeff(ctx, m, &format!("{key} im"), e, basis)?;
    if re.is_none() && im.is_none() {
        return Ok(None);
    }
    Ok(Some(C::new(re.unwrap_or(0.0), im.unwrap_or(0.0))))
}

thread_local! {
    /// `ListGetElementRealParent`'s SAVEd `lefttest`: which parent is tried
    /// first; it flips whenever only the other one has the keyword.
    static LEFT_TEST: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

/// `ListGetElementRealParent(h, Basis, Element)` (Lists.F90): the real
/// keyword of a boundary element's parent's material, at the element's own
/// nodes; `None` when neither parent has it.
fn parent_real(ctx: &SolverCtx<'_>, key: &str, e: ElemId, basis: &[f64]) -> Result<Option<f64>, SolverError> {
    let [left, right] = ctx.mesh.element(e).parents;
    let left_first = LEFT_TEST.with(|c| c.get());
    let (first, second) = if left_first { (left, right) } else { (right, left) };
    let at = |p: Option<ElemId>| -> Result<Option<f64>, SolverError> {
        let Some(m) = p.and_then(|p| ctx.body_params(p)).and_then(|b| b.material) else { return Ok(None) };
        real_coeff(ctx, m, key, e, basis)
    };
    if let Some(v) = at(first)? {
        return Ok(Some(v));
    }
    let v = at(second)?;
    if v.is_some() {
        LEFT_TEST.with(|c| c.set(!left_first));
    }
    Ok(v)
}

/// `Nu` / `Eps` of LocalMatrix and CalculatePortPower: the element's own
/// (complex) material value, else `ListGetElementRealParent`'s, times
/// `c0`; `c0` alone when neither is found.
fn coeff(ctx: &SolverCtx<'_>, material: Option<&ParamMap>, key: &str, e: ElemId, basis: &[f64], c0: f64) -> Result<C, SolverError> {
    if let Some(v) = complex_coeff(ctx, material, key, e, basis)? {
        return Ok(rmul(c0, v));
    }
    Ok(match parent_real(ctx, key, e, basis)? {
        Some(v) => rmul(c0, C::new(v, 0.0)),
        None => C::new(c0, 0.0),
    })
}

struct Pt {
    weight: f64,
    basis: Vec<f64>,
    db: Vec<[f64; 3]>,
    w: Vec<[f64; 3]>,
    curl: Vec<[f64; 3]>,
}

/// `EdgeBasisDegree` of `EdgeElementStyle`: 2 with `Quadratic
/// Approximation` (the second kind basis is refused).
fn degree(ctx: &SolverCtx<'_>) -> u8 {
    if ctx.params().logical("quadratic approximation") == Some(true) {
        2
    } else {
        1
    }
}

fn points(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Vec<Pt>, SolverError> {
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let degree = degree(ctx);
    let r = rule(el.etype.0, degree)?;
    let mut out = Vec::with_capacity(r.len());
    for t in 0..r.len() {
        let (ev, basis, db) = crate::piola::edge_info_cdim(el.etype, &xyz, &gindex, [r.u[t], r.v[t], r.w[t]], degree, ctx.mesh.dim())?;
        out.push(Pt { weight: r.s[t] * ev.det, basis, db, w: ev.edge, curl: ev.curl });
    }
    Ok(out)
}

/// The (complex) eigenvector `mode` at element `e`'s DOFs
/// (`GetScalarLocalEigenmode`, real and imaginary parts).
/// With `port`, the solver's numbering is that port's (`EMVar % Perm` of
/// its own matrix): `port[s]` for the global slot `s`, [`NO_DOF`] outside.
fn local_mode(ctx: &SolverCtx<'_>, e: ElemId, mode: usize, port: Option<&[u32]>) -> Result<Vec<C>, SolverError> {
    let mut slots = Vec::new();
    ctx.element_slots(e, &mut slots);
    let id = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.variable).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
    let ev = &ctx.sim.vars.by_id(id).eigen_vectors;
    let vec = ev.get(mode).ok_or_else(|| SolverError::fatal(CALLER, "no such eigenmode"))?;
    Ok(slots
        .iter()
        .map(|&s| {
            let s = match (s, port) {
                (NO_DOF, _) => NO_DOF,
                (s, Some(m)) => m[s as usize],
                (s, None) => s,
            };
            if s == NO_DOF { C::new(0.0, 0.0) } else { vec[s as usize] }
        })
        .collect())
}

/// One Gauss point of `LocalMatrix` into the `nd x nd` (`nd = n + vdofs`)
/// `stiff` and `mass`.
#[allow(clippy::too_many_arguments)]
fn plain_point(pt: &Pt, n: usize, weight: f64, nu: C, eps: C, om2: f64, stiff: &mut [C], mass: &mut [C]) {
    let vdofs = pt.w.len();
    let nd = n + vdofs;
    let (b, db, w, cw) = (&pt.basis, &pt.db, &pt.w, &pt.curl);
    let ix = |i: usize, j: usize| i * nd + j;
    for p in 0..n {
        for q in 0..n {
            // `- weight * Eps * Basis(p) * Basis(q)`.
            stiff[ix(p, q)] -= rmul(b[q], rmul(b[p], rmul(weight, eps)));
        }
        for q in 0..vdofs {
            let j = n + q;
            let s = dot3(&w[q], &db[p]);
            stiff[ix(p, j)] += rmul(weight, rmul(s, eps));
            stiff[ix(j, p)] += rmul(weight, rmul(s, nu));
        }
    }
    for p in 0..vdofs {
        let i = n + p;
        for q in 0..vdofs {
            let j = n + q;
            let t = rmul(dot3(&cw[q], &cw[p]), nu) - rmul(dot3(&w[q], &w[p]), rmul(om2, eps));
            stiff[ix(i, j)] += rmul(weight, t);
            mass[ix(i, j)] += rmul(dot3(&w[q], &w[p]), rmul(weight, nu));
        }
    }
}

struct EmPort;

impl EmPort {
    /// `LocalMatrix_With_Potentials`.
    #[allow(clippy::too_many_arguments)]
    fn local(
        ctx: &SolverCtx<'_>,
        e: ElemId,
        nd: usize,
        mu0inv: f64,
        eps0: f64,
        omega: f64,
        maxmu: &mut f64,
        maxeps: &mut f64,
    ) -> Result<(Vec<C>, Vec<C>), SolverError> {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let ndofs = 2;
        let np = n * ndofs;
        let vdofs = nd - np;
        let material = ctx.body_params(e).and_then(|b| b.material);
        let mut stiff = vec![C::new(0.0, 0.0); nd * nd];
        let mut mass = vec![C::new(0.0, 0.0); nd * nd];
        let om2 = omega * omega;
        for pt in points(ctx, e)? {
            if pt.w.len() != vdofs {
                return Err(SolverError::fatal(CALLER, "edge basis and element DOFs differ"));
            }
            let weight = pt.weight;
            let nu = coeff(ctx, material, "relative reluctivity", e, &pt.basis, mu0inv)?;
            let eps = coeff(ctx, material, "relative permittivity", e, &pt.basis, eps0)?;
            *maxmu = maxmu.max(div(C::new(1.0, 0.0), nu).re);
            *maxeps = maxeps.max(eps.re);
            let (b, db, w, cw) = (&pt.basis, &pt.db, &pt.w, &pt.curl);
            let ix = |i: usize, j: usize| i * nd + j;
            for p in 0..n {
                let i = p * ndofs;
                for q in 0..n {
                    let j = q * ndofs;
                    let t = rmul(dot3(&db[q], &db[p]), nu) - rmul(b[p], rmul(b[q], rmul(om2, eps)));
                    stiff[ix(i, j)] += rmul(weight, t);
                }
                for q in 0..vdofs {
                    let j = np + q;
                    stiff[ix(i, j)] -= rmul(weight, rmul(dot3(&w[q], &db[p]), nu));
                }
                for q in 0..n {
                    let j = q * ndofs + 1;
                    stiff[ix(i, j)] += rmul(weight, rmul(dot3(&db[q], &db[p]), nu));
                }
                let i = p * ndofs + 1;
                for q in 0..n {
                    let j = q * ndofs + 1;
                    let t = div(rmul(weight * om2, eps), nu);
                    stiff[ix(i, j)] -= rmul(b[q], rmul(b[p], t));
                }
                for q in 0..vdofs {
                    let j = np + q;
                    let x = dot3(&w[q], &db[p]) * weight;
                    stiff[ix(i, j)] += C::new(x, 0.0);
                }
            }
            for p in 0..vdofs {
                let i = np + p;
                for q in 0..vdofs {
                    let j = np + q;
                    let t = rmul(dot3(&cw[q], &cw[p]), nu) - rmul(dot3(&w[q], &w[p]), rmul(om2, eps));
                    stiff[ix(i, j)] += rmul(weight, t);
                    mass[ix(i, j)] += rmul(dot3(&w[q], &w[p]), rmul(weight, nu));
                }
                for q in 0..n {
                    let j = q * ndofs;
                    let s = dot3(&db[q], &w[p]);
                    mass[ix(i, j)] -= rmul(s, rmul(weight, nu));
                    let j = q * ndofs + 1;
                    stiff[ix(i, j)] += rmul(s, rmul(weight * om2, eps));
                    mass[ix(i, j)] -= rmul(s, rmul(weight, nu));
                }
            }
        }
        Ok((stiff, mass))
    }

    /// `LocalMatrix` (no potentials): `-eps` on the nodal `E_z`, its
    /// coupling `eps (W, grad phi)` / `nu (W, grad phi)` with the edges, and
    /// the vector wave operator and mass of `LocalMatrix_With_Potentials`.
    #[allow(clippy::too_many_arguments)]
    fn local_plain(
        ctx: &SolverCtx<'_>,
        e: ElemId,
        nd: usize,
        mu0inv: f64,
        eps0: f64,
        omega: f64,
        maxmu: &mut f64,
        maxeps: &mut f64,
    ) -> Result<(Vec<C>, Vec<C>), SolverError> {
        let n = ctx.mesh.element(e).nodes.len();
        let vdofs = nd - n;
        let material = ctx.body_params(e).and_then(|b| b.material);
        let mut stiff = vec![C::new(0.0, 0.0); nd * nd];
        let mut mass = vec![C::new(0.0, 0.0); nd * nd];
        let om2 = omega * omega;
        for pt in points(ctx, e)? {
            if pt.w.len() != vdofs {
                return Err(SolverError::fatal(CALLER, "edge basis and element DOFs differ"));
            }
            let weight = pt.weight;
            let nu = coeff(ctx, material, "relative reluctivity", e, &pt.basis, mu0inv)?;
            let eps = coeff(ctx, material, "relative permittivity", e, &pt.basis, eps0)?;
            *maxmu = maxmu.max(div(C::new(1.0, 0.0), nu).re);
            *maxeps = maxeps.max(eps.re);
            plain_point(&pt, n, weight, nu, eps, om2, &mut stiff, &mut mass);
        }
        Ok((stiff, mass))
    }

    /// `CalculatePortPower`: `P += Nu/Omega (Beta (EF, EF*) - i (EF,
    /// gradEz*)) weight` and `E2 += (EF, EF*) weight`; with `UseV` the
    /// field takes `-grad V` and `gradEz` is `i Beta grad E_z`, without it
    /// `grad E_z / (i Beta)`.
    #[allow(clippy::too_many_arguments)]
    fn port_power(ctx: &SolverCtx<'_>, e: ElemId, mode: usize, beta: C, mu0inv: f64, omega: f64, use_v: bool, port: Option<&[u32]>, p: &mut C, e2: &mut C) -> Result<(), SolverError> {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let ndofs = if use_v { 2 } else { 1 };
        let np = ndofs * n;
        let f = local_mode(ctx, e, mode, port)?;
        let vdofs = f.len() - np;
        let material = ctx.body_params(e).and_then(|b| b.material);
        let im = C::new(0.0, 1.0);
        for pt in points(ctx, e)? {
            let weight = pt.weight;
            let nu = coeff(ctx, material, "relative reluctivity", e, &pt.basis, mu0inv)?;
            let mut ef = [C::new(0.0, 0.0); 3];
            for i in 0..vdofs {
                for c in 0..3 {
                    ef[c] += rmul(pt.w[i][c], f[np + i]);
                }
            }
            let mut grad = [C::new(0.0, 0.0); 3];
            if use_v {
                for c in 0..3 {
                    let (mut sr, mut si) = (0.0, 0.0);
                    for k in 0..n {
                        sr += f[k * ndofs + 1].re * pt.db[k][c];
                        si += f[k * ndofs + 1].im * pt.db[k][c];
                    }
                    ef[c] -= C::new(sr, si);
                }
                for c in 0..3 {
                    let (mut sr, mut si) = (0.0, 0.0);
                    for k in 0..n {
                        sr += f[k * ndofs].re * pt.db[k][c];
                        si += f[k * ndofs].im * pt.db[k][c];
                    }
                    grad[c] += C::new(sr, si);
                }
                for c in 0..3 {
                    grad[c] = mul(mul(grad[c], im), beta);
                }
            } else {
                // `gradEz = gradEz + CMPLX(re, im) * dBasisdx(i,:)`, then
                // `/ (im * Beta)`.
                for k in 0..n {
                    for c in 0..3 {
                        grad[c] += rmul(pt.db[k][c], f[k]);
                    }
                }
                let ib = mul(im, beta);
                for c in 0..3 {
                    grad[c] = div(grad[c], ib);
                }
            }
            let mut ee = C::new(0.0, 0.0);
            let mut eg = C::new(0.0, 0.0);
            for c in 0..3 {
                ee += mul(ef[c], ef[c].conj());
                eg += mul(ef[c], grad[c].conj());
            }
            let t = mul(beta, ee) - mul(im, eg);
            *p += rmul(weight, mul(div(nu, C::new(omega, 0.0)), t));
            *e2 += rmul(weight, ee);
        }
        Ok(())
    }
}

/// `Port Index` of the BC of element `e` (`ListGetInteger(GetBC(Element),
/// 'Port Index')`), 0 without.
fn port_of(ctx: &SolverCtx<'_>, e: ElemId) -> i32 {
    ctx.bc_params(e).and_then(|bc| bc.integer("port index")).unwrap_or(0)
}

/// The ports (EMPort.F90:261-276): an `eigenmode` BC without `Port
/// Index` takes its `Constraint Mode`; each BC with a positive index gets
/// `Port Label <index>`. Returns `MaxPort`.
fn mark_ports(ctx: &mut SolverCtx<'_>) -> usize {
    let mut max_port = 0i32;
    for bc in ctx.sim.model.boundary_conditions.iter_mut() {
        let mut j = bc.integer("port index").unwrap_or(0);
        if bc.get("port index").is_none() && bc.string("port type").is_some_and(|t| t.trim() == "eigenmode") {
            j = bc.integer("constraint mode").unwrap_or(0);
            if j > 0 {
                bc.insert("Port Index", Value::Integer(vec![j]));
            }
        }
        if j > 0 {
            bc.insert(&format!("Port Label {j}"), Value::Logical(true));
            max_port = max_port.max(j);
        }
    }
    max_port as usize
}

/// `CreateMatrix(..., "Port Label <k>", BcMode = .TRUE.)` without bandwidth
/// optimization: the port's own numbering of the global slots, in
/// `InitialPermutation`'s first-visit order over the port's elements, and
/// its zero-valued complex (2 dofs) system with the mass matrix.
fn port_system(ctx: &SolverCtx<'_>, elems: &[ElemId], n_global: usize) -> (Vec<u32>, elmer_solver::LinearSystem) {
    let mut map = vec![NO_DOF; n_global];
    let mut k = 0u32;
    let mut slots = Vec::new();
    for &e in elems {
        ctx.element_slots(e, &mut slots);
        for &s in &slots {
            if s != NO_DOF && map[s as usize] == NO_DOF {
                map[s as usize] = k;
                k += 1;
            }
        }
    }
    let mut rows: Vec<std::collections::BTreeSet<u32>> = vec![Default::default(); k as usize];
    for &e in elems {
        ctx.element_slots(e, &mut slots);
        let local: Vec<u32> = slots.iter().filter(|&&s| s != NO_DOF).map(|&s| map[s as usize]).collect();
        for &a in &local {
            rows[a as usize].extend(local.iter().copied());
        }
    }
    let list = elmer_assembly::list::ListMatrix::from_rows(rows.into_iter().map(|r| r.into_iter().collect()).collect());
    let matrix = elmer_assembly::perm::initialize_matrix(&list, None, 2);
    let n = matrix.nrows;
    let sys = elmer_solver::LinearSystem { mass: Some(matrix.clone()), matrix, rhs: vec![0.0; n], damp: None };
    (map, sys)
}

/// `DefaultUpdateEquations` / `DefaultUpdateMass` of a complex local system
/// into a port's matrix (each complex entry as its real 2x2 block).
fn add_port_local(sys: &mut elmer_solver::LinearSystem, rows: &[u32], stiff: &[C], mass: &[C]) -> Result<(), SolverError> {
    let nd = rows.len();
    let at = |m: &elmer_core::CsrMatrix<f64>, r: usize, c: u32| -> Result<usize, SolverError> {
        let span = m.row_ptr[r]..m.row_ptr[r + 1];
        m.col_idx[span.clone()].binary_search(&c).map(|j| span.start + j).map_err(|_| SolverError::fatal(CALLER, "entry outside the port matrix"))
    };
    let pmass = sys.mass.as_mut().ok_or_else(|| SolverError::fatal(CALLER, "no mass matrix"))?;
    for p in 0..nd {
        if rows[p] == NO_DOF {
            continue;
        }
        for q in 0..nd {
            if rows[q] == NO_DOF {
                continue;
            }
            let (k, m) = (stiff[p * nd + q], mass[p * nd + q]);
            for a in 0..2 {
                let r = 2 * rows[p] as usize + a;
                for b in 0..2 {
                    let c = 2 * rows[q] + b as u32;
                    let pick = |z: C| match (a, b) {
                        (0, 0) | (1, 1) => z.re,
                        (0, _) => -z.im,
                        _ => z.im,
                    };
                    let j = at(&sys.matrix, r, c)?;
                    sys.matrix.values[j] += pick(k);
                    pmass.values[j] += pick(m);
                }
            }
        }
    }
    Ok(())
}

/// The nodal field `EF2D` of `EMPortPost` as it accumulates over the ports:
/// the post solver's perm (`NodalPerm`, `CreateMatrix(..., NodalDofsOnly)`
/// over the solver's elements without bandwidth optimization; the node's
/// index is `MaxNDOFs * (node - 1) + 1`), its mass matrix and the loads.
struct PostAcc {
    nodal_perm: Vec<u32>,
    stride: usize,
    mat: elmer_core::CsrMatrix<f64>,
    gforce: Vec<Vec<f64>>,
}

impl Solver for EmPort {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let sp = ctx.params().clone();
        if ctx.solver_dofs().is_none() {
            return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
        }
        let cs = ctx.simulation_params().string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
        if !cs.trim().starts_with("cartesian") {
            return Err(SolverError::fatal(CALLER, "Implemented only for Cartesian problems!"));
        }
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(CALLER, "Complex field, specify two DOFs"));
        }
        let use_v = sp.logical("use potential") == Some(true);
        let dim = ctx.mesh.dim();
        if dim == 3 && use_v {
            return Err(unsupported("Use Potential on a 3D mesh"));
        }
        // The first-order Piola basis, and the second-order one (`Quadratic
        // Approximation`, `n:1 e:2 -tri b:2`) on 6-node triangles without
        // the potential.
        let quadratic = sp.logical("quadratic approximation") == Some(true);
        if sp.logical("second kind basis") == Some(true) || (!quadratic && sp.logical("use piola transform") != Some(true)) {
            return Err(unsupported("other than the first- or second-order Piola basis of the first kind"));
        }
        if quadratic && use_v {
            return Err(unsupported("Quadratic Approximation with Use Potential"));
        }
        if quadratic && dim == 3 {
            return Err(unsupported("Quadratic Approximation on a 3D mesh"));
        }
        for bc in &ctx.sim.model.boundary_conditions {
            if has_prefix(bc, "calculate impedance") {
                return Err(unsupported("boundary condition 'calculate impedance'"));
            }
        }
        let max_port = mark_ports(ctx);
        if max_port > 0 && dim == 2 {
            return Err(unsupported("port indices on a 2D mesh"));
        }
        if dim == 3 && ctx.comm.size() > 1 {
            return Err(unsupported("a 3D port in a parallel run (ParallelActiveSubset, the power reductions)"));
        }
        if max_port > 1 {
            // The bulk system kept for these is the port's in Fortran too, but
            // the framework's copy would outlive the port matrices.
            for k in ["calculate loads", "constant bulk system", "constant bulk matrix", "save bulk system", "control use loads", "constraint modes analysis"] {
                if sp.logical(k) == Some(true) {
                    return Err(unsupported(format!("'{k}' with several ports")));
                }
            }
        }
        let info = |ctx: &SolverCtx<'_>, m: &str, l: u8| ctx.info(CALLER, m, l);
        info(ctx, "", 6);
        info(ctx, "-----------------------------------------------------", 6);
        info(ctx, "Solving electromagnetic port equations over a surface", 4);
        info(ctx, "-----------------------------------------------------", 6);
        // InitStuff.
        let c = ctx.constants();
        let mu0inv = c.real("permeability of vacuum").map_or(1.0 / (std::f64::consts::PI * 4.0e-7), |m| 1.0 / m);
        let eps0 = c.real("permittivity of vacuum").unwrap_or(8.854187817e-12);
        // GetActiveElement with `EFamily > 4` cycled.
        let active: Vec<ElemId> = ctx.active_elements().filter(|&e| ctx.mesh.element(e).etype.0 / 100 <= 4).collect();
        let first = *active.first().ok_or_else(|| SolverError::fatal(CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, &sp, first)?.ok_or_else(|| SolverError::fatal(CALLER, "Angular frequency required"))?;

        // `Variable Output = False` (EMPortSolver_Init0).
        if sp.logical("variable output") == Some(false) {
            let ix = ctx.sim.slots.iter().position(|s| s.id == ctx.solver_id());
            if let Some(id) = ix.and_then(|i| ctx.sim.slots[i].variable) {
                ctx.sim.vars.by_id_mut(id).output = false;
            }
        }
        let ix = ctx.sim.slots.iter().position(|s| s.id == ctx.solver_id()).ok_or_else(|| SolverError::fatal(CALLER, "solver slot"))?;
        let id = ctx.sim.slots[ix].variable.ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
        let n_global = ctx.solver_dofs().map_or(0, |d| d.perm().n_slots);
        // Separate matrices (and the SAVEd perm and eigenvectors) per port.
        let mut save: Option<(Option<elmer_solver::LinearSystem>, Vec<Vec<C>>)> = None;
        if max_port > 1 {
            info(ctx, &format!("Creating separate matrices for each of {max_port} ports!"), 5);
            let nev = ctx.sim.vars.by_id(id).eigen_vectors.len().max(ctx.sim.slots[ix].nof_eigen);
            save = Some((ctx.sim.slots[ix].system.take(), vec![vec![C::new(0.0, 0.0); n_global]; nev]));
        }
        let mut beta_sum = 0.0;
        let mut post_acc: Option<PostAcc> = None;
        for port in 1..=max_port.max(1) {
            let elems: Vec<ElemId> = if max_port > 0 { active.iter().copied().filter(|&e| port_of(ctx, e) == port as i32).collect() } else { active.clone() };
            let map = if max_port > 1 {
                let (map, sys) = port_system(ctx, &elems, n_global);
                ctx.sim.slots[ix].system = Some(sys);
                Some(map)
            } else {
                ctx.default_initialize()?;
                None
            };
            let mut mode = if max_port == 0 { sp.integer("eigenfunction index").unwrap_or(1) } else { 1 };
            let (mut maxmu, mut maxeps) = (0.0f64, 0.0f64);
            let mut slots = Vec::new();
            for &e in &elems {
                if max_port > 0 {
                    mode = ctx.bc_params(e).and_then(|bc| bc.integer("eigenfunction index")).unwrap_or(1);
                }
                let el = ctx.mesh.element(e);
                // The second-order basis on the 6-node triangle only (the
                // one its tests reach).
                let ok = if quadratic { el.etype.0 == 306 } else { matches!(el.etype.0, 303 | 404) };
                if !ok {
                    return Err(unsupported(format!("element type {}", el.etype.0)));
                }
                ctx.element_slots(e, &mut slots);
                let nd = slots.len();
                let (stiff, mass) = if use_v {
                    Self::local(ctx, e, nd, mu0inv, eps0, omega, &mut maxmu, &mut maxeps)?
                } else {
                    Self::local_plain(ctx, e, nd, mu0inv, eps0, omega, &mut maxmu, &mut maxeps)?
                };
                if let Some(m) = &map {
                    let rows: Vec<u32> = slots.iter().map(|&s| if s == NO_DOF { NO_DOF } else { m[s as usize] }).collect();
                    let sys = ctx.sim.slots[ix].system.as_mut().ok_or_else(|| SolverError::fatal(CALLER, "no port system"))?;
                    add_port_local(sys, &rows, &stiff, &mass)?;
                    continue;
                }
                let to_real = |a: &[C]| {
                    let m = 2 * nd;
                    let mut r = vec![0.0; m * m];
                    for p in 0..nd {
                        for q in 0..nd {
                            let z = a[p * nd + q];
                            r[2 * p * m + 2 * q] = z.re;
                            r[2 * p * m + 2 * q + 1] = -z.im;
                            r[(2 * p + 1) * m + 2 * q] = z.im;
                            r[(2 * p + 1) * m + 2 * q + 1] = z.re;
                        }
                    }
                    r
                };
                let ls = LocalSystem { n: 2 * nd, stiff: to_real(&stiff), mass: None, damp: None, force: vec![0.0; 2 * nd] };
                ctx.default_update(&ls, e)?;
                ctx.default_update_mass(&to_real(&mass), e)?;
            }
            let mode = mode.max(1) as usize - 1;
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            if dim == 2 {
                let fixed = self.dirichlet(ctx, use_v)?;
                ctx.default_dirichlet_after(&fixed)?;
            } else {
                let fixed = self.dirichlet_3d(ctx, map.as_deref())?;
                ctx.apply_dirichlet_values(&fixed)?;
            }
            if sp.logical("eigen system shift automatic") == Some(true) {
                let betalim = omega * (maxeps * maxmu).sqrt();
                let shift = -(betalim * betalim);
                ctx.sim.slots[ix].params.insert("Eigen System Shift", Value::real(shift));
                info(ctx, &format!("Eigen System Shift set to {}", elmer_solver::fortran_fmt::es(shift, 15, 6)), 7);
            }
            ctx.default_solve()?;
            let lambda = *ctx.sim.vars.by_id(id).eigen_values.get(mode).ok_or_else(|| SolverError::fatal(CALLER, "no eigenvalue"))?;
            let beta = csqrt(-lambda);
            let es = |x: f64| elmer_solver::fortran_fmt::es(x, 15, 6);
            info(ctx, &format!("Propagation constant beta: {}{}", es(beta.re), es(beta.im)), 5);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, &format!("res: Port Beta {port}"), beta.re);
            beta_sum += beta.re;
            for bc in ctx.sim.model.boundary_conditions.iter_mut() {
                if bc.string("port type").is_some_and(|t| t.trim() == "eigenmode") {
                    let j = bc.integer("port index").unwrap_or(0);
                    if j == port as i32 || max_port == 0 {
                        bc.insert("Port Beta", Value::real(beta.re));
                        bc.insert("Port Beta Im", Value::real(beta.im));
                    }
                }
                if bc.integer("port beta parent") == Some(port as i32) {
                    bc.insert("Port Beta", Value::real(beta.re));
                    bc.insert("Port Beta Im", Value::real(beta.im));
                }
            }

            if sp.logical("eigenvector normalization by power") == Some(true) {
                // In 2D every active element, in 3D the port's.
                let norm_elems = if dim == 2 { &active } else { &elems };
                let (mut power, mut e2) = (C::new(0.0, 0.0), C::new(0.0, 0.0));
                for &e in norm_elems {
                    Self::port_power(ctx, e, mode, beta, mu0inv, omega, use_v, map.as_deref(), &mut power, &mut e2)?;
                }
                info(ctx, &format!("Scaling by (average) port power: {}", es(0.5 * power.re)), 5);
                let d = C::new((power.re / 2.0).sqrt(), 0.0);
                let v = &mut ctx.sim.vars.by_id_mut(id).eigen_vectors[mode];
                for x in v.iter_mut() {
                    *x = div(*x, d);
                }
            }

            let nonhom = sp.integer("number of nonhomogeneous modes").unwrap_or(0).max(0) as usize;
            if nonhom > 0 && map.is_some() {
                return Err(unsupported("Number of Nonhomogeneous Modes with several ports"));
            }
            if nonhom > 0 {
                ctx.sim.slots[ix].params.insert("Eigen Analysis", Value::Logical(false));
                for j in 0..nonhom {
                    let lj = ctx.sim.vars.by_id(id).eigen_values[j];
                    {
                        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no system"))?;
                        let m = sys.mass.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no mass matrix"))?.values.clone();
                        for (v, mv) in sys.matrix.values.iter_mut().zip(&m) {
                            *v -= lj.re * mv;
                        }
                    }
                    if let Some(v) = ctx.primary_mut() {
                        v.values.fill(0.0);
                    }
                    ctx.default_solve()?;
                    let vals = ctx.primary().map(|v| v.values.to_vec()).unwrap_or_default();
                    let m = vals.len() / 2;
                    let cv: Vec<C> = (0..m).map(|k| C::new(vals[2 * k], vals[2 * k + 1])).collect();
                    let var = ctx.sim.vars.by_id_mut(id);
                    let ev = &mut var.eigen_vectors[j];
                    let (mut udotv, mut udotu) = (C::new(0.0, 0.0), C::new(0.0, 0.0));
                    for k in 0..m {
                        udotv += mul(ev[k].conj(), cv[k]);
                        udotu += mul(ev[k].conj(), ev[k]);
                    }
                    let r = div(udotv, udotu);
                    for k in 0..m {
                        ev[k] = cv[k] - mul(r, ev[k]);
                    }
                    let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no system"))?;
                    let mm = sys.mass.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no mass matrix"))?.values.clone();
                    for (v, mv) in sys.matrix.values.iter_mut().zip(&mm) {
                        *v += lj.re * mv;
                    }
                }
                ctx.sim.slots[ix].params.insert("Eigen Analysis", Value::Logical(true));
            }

            if dim == 2 && sp.logical("calculate impedance") == Some(true) {
                let (mut power, mut e2) = (C::new(0.0, 0.0), C::new(0.0, 0.0));
                for &e in &active {
                    Self::port_power(ctx, e, mode, beta, mu0inv, omega, use_v, None, &mut power, &mut e2)?;
                }
                let z = div(C::new(1.0, 0.0), power.conj());
                let s = &mut ctx.sim.model.simulation;
                elmer_solver::results::add_result(s, "res: Port Power 1", 0.5 * power.re);
                elmer_solver::results::add_result(s, "res: Port Power Im 1", 0.5 * power.im);
                elmer_solver::results::add_result(s, "res: Port Impedance 1", z.re);
                elmer_solver::results::add_result(s, "res: Port Impedance Im 1", z.im);
            }
            if sp.logical("calculate nodal field") == Some(true) {
                let acc = match post_acc.as_mut() {
                    Some(a) => a,
                    None => post_acc.insert(Self::post_init(ctx, &active, use_v)),
                };
                Self::post_assemble(ctx, &elems, mode, beta, use_v, map.as_deref(), acc)?;
                if port >= max_port {
                    let acc = post_acc.take().expect("set above");
                    Self::post_solve(ctx, &sp, use_v, acc)?;
                }
            }
            // SaveEigenVectors(:, SavePerm(i)) = EigenVectors(:, Perm(i)).
            if let (Some(m), Some((_, sv))) = (&map, save.as_mut()) {
                let ev = &ctx.sim.vars.by_id(id).eigen_vectors;
                for (k, v) in ev.iter().enumerate().take(sv.len()) {
                    for (g, &l) in m.iter().enumerate() {
                        if l != NO_DOF {
                            sv[k][g] = v[l as usize];
                        }
                    }
                }
            }
        }
        if let Some((sys, sv)) = save {
            ctx.sim.slots[ix].system = sys;
            ctx.sim.vars.by_id_mut(id).eigen_vectors = sv;
        }
        ctx.sim.vars.by_id_mut(id).conv.norm = beta_sum;
        Ok(())
    }
}

impl EmPort {
    /// `DefaultDirichletBCs` on a 2D mesh: with the potential the `{n}` construct
    /// (`Eport re|im {n} m` at nodal DOF `m` of the boundary nodes), without
    /// it `Eport re|im` at the boundary nodes, and the `{e}` values (zero) of
    /// the boundary edges, for both components.
    fn dirichlet(&self, ctx: &SolverCtx<'_>, use_v: bool) -> Result<Vec<(u32, f64)>, SolverError> {
        let ndofs = if use_v { 2 } else { 1 };
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut fixed = Vec::new();
        let mut bslots = Vec::new();
        let mut pslots = Vec::new();
        let nb = ctx.mesh.n_bulk();
        // The DOFs of an edge: two for the second-order basis.
        let edofs = degree(ctx) as usize;
        // {e}: the parent's edge DOFs (VectorElementEdgeDOFs of a zero load).
        for (dof, comp) in ["eport re", "eport im"].iter().enumerate() {
            let key = format!("{comp} {{e}}");
            for &b in &boundary {
                let Some(bc) = ctx.bc_params(b) else { continue };
                if !has_prefix(bc, &key) {
                    continue;
                }
                for (k, _) in bc.0.iter().filter(|(k, _)| k.starts_with(&key)) {
                    if crate::material::const_real(bc, k).map_err(SolverError::from)? != Some(0.0) {
                        return Err(unsupported(format!("a nonzero '{k}'")));
                    }
                }
                let el = ctx.mesh.element(b);
                if el.etype.0 / 100 != 2 {
                    continue;
                }
                let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb) else { continue };
                let pel = ctx.mesh.element(parent);
                let emap = crate::topology::edge_map(pel.etype.0 / 100);
                let Some(l) = emap.iter().position(|&[i, j]| el.nodes.contains(&pel.nodes[i]) && el.nodes.contains(&pel.nodes[j])) else { continue };
                ctx.element_slots(parent, &mut pslots);
                let np = ndofs * pel.nodes.len();
                for k in 0..edofs {
                    let s = pslots[np + edofs * l + k];
                    if s != NO_DOF {
                        fixed.push((2 * s + dof as u32, 0.0));
                    }
                }
            }
        }
        // {n} (with the potential), or the plain nodal value.
        for (dof, comp) in ["eport re", "eport im"].iter().enumerate() {
            for m in 0..ndofs {
                let key = if use_v { format!("{comp} {{n}} {}", m + 1) } else { comp.to_string() };
                for &b in &boundary {
                    let Some(bc) = ctx.bc_params(b) else { continue };
                    if bc.get(&key).is_none() {
                        continue;
                    }
                    let el = ctx.mesh.element(b);
                    let n = el.nodes.len();
                    let work = ctx.real_at_nodes(bc, &key, b)?.unwrap_or_else(|| vec![0.0; n]);
                    ctx.element_slots(b, &mut bslots);
                    for j in 0..n {
                        let k = j * ndofs + m;
                        let Some(&s) = bslots.get(k) else { continue };
                        if s == NO_DOF {
                            continue;
                        }
                        fixed.push((2 * s + dof as u32, work[j]));
                    }
                }
            }
        }
        Ok(fixed)
    }

    /// `DefaultDirichletBCs` of a port on a 3D mesh (no potential): per
    /// component, `SetDirichletBoundaries` of `Eport re|im` at the nodes of
    /// the BC's boundary elements, then the `{e}` edges of each such face
    /// (`BCMode = 3`, a face the solver does not hold whole), through the
    /// port's numbering when there is one. The edge values must be zero
    /// (`VectorElementEdgeDOFs` is not ported here).
    fn dirichlet_3d(&self, ctx: &SolverCtx<'_>, port: Option<&[u32]>) -> Result<Vec<(u32, f64)>, SolverError> {
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut fixed: std::collections::BTreeMap<u32, f64> = std::collections::BTreeMap::new();
        let mut slots = Vec::new();
        let row = |s: u32| -> u32 {
            match (s, port) {
                (NO_DOF, _) => NO_DOF,
                (s, Some(m)) => m[s as usize],
                (s, None) => s,
            }
        };
        let edges_of = |b: ElemId| ctx.solver_dofs().and_then(|d| d.element_edges(b)).map_or(0, |v| v.len());
        for (dof, comp) in ["eport re", "eport im"].iter().enumerate() {
            for &b in &boundary {
                let Some(bc) = ctx.bc_params(b) else { continue };
                if bc.get(comp).is_none() {
                    continue;
                }
                let n = ctx.mesh.element(b).nodes.len();
                let work = ctx.real_at_nodes(bc, comp, b)?.unwrap_or_else(|| vec![0.0; n]);
                ctx.element_slots(b, &mut slots);
                for j in 0..n {
                    let s = row(slots[j]);
                    if s != NO_DOF {
                        fixed.insert(2 * s + dof as u32, work[j]);
                    }
                }
            }
            let key = format!("{comp} {{e}}");
            for &b in &boundary {
                let Some(bc) = ctx.bc_params(b) else { continue };
                if !has_prefix(bc, &key) {
                    continue;
                }
                for (k, _) in bc.0.iter().filter(|(k, _)| k.starts_with(&key)) {
                    if crate::material::const_real(bc, k).map_err(SolverError::from)? != Some(0.0) {
                        return Err(unsupported(format!("a nonzero '{k}'")));
                    }
                }
                let el = ctx.mesh.element(b);
                if !matches!(el.etype.0 / 100, 3 | 4) {
                    return Err(unsupported(format!("'{key}' on element type {}", el.etype.0)));
                }
                let n = el.nodes.len();
                ctx.element_slots(b, &mut slots);
                if slots.iter().all(|&s| row(s) != NO_DOF) {
                    return Err(unsupported(format!("'{key}' on a face the port holds whole")));
                }
                let ne = edges_of(b);
                if slots.len() < n + ne {
                    return Err(SolverError::fatal(CALLER, "boundary element without its edge DOFs"));
                }
                for &s in &slots[n..n + ne] {
                    let s = row(s);
                    if s != NO_DOF {
                        fixed.insert(2 * s + dof as u32, 0.0);
                    }
                }
            }
        }
        Ok(fixed.into_iter().collect())
    }

    /// `EMPortPost`'s first call: `NodalPerm` over the solver's elements
    /// (the node at `MaxNDOFs * node`, `MaxNDOFs = 2` with the potential),
    /// numbered in element order, and its matrix pattern.
    fn post_init(ctx: &SolverCtx<'_>, active: &[ElemId], use_v: bool) -> PostAcc {
        let stride = if use_v { 2 } else { 1 };
        let nnodes = ctx.mesh.n_nodes();
        let perm_len = ctx.primary().and_then(|v| v.perm.map(|p| p.len())).unwrap_or(stride * nnodes);
        let mut nodal_perm = vec![0u32; perm_len];
        let mut k = 0u32;
        for &e in active {
            for &nd in ctx.mesh.element(e).nodes {
                let idx = stride * nd as usize;
                if nodal_perm[idx] == 0 {
                    k += 1;
                    nodal_perm[idx] = k;
                }
            }
        }
        let n = k as usize;
        let mut rows: Vec<std::collections::BTreeSet<u32>> = vec![Default::default(); n];
        let pidx = |nd: u32| nodal_perm[stride * nd as usize] - 1;
        for &e in active {
            let nodes = ctx.mesh.element(e).nodes.to_vec();
            for &a in &nodes {
                for &b in &nodes {
                    rows[pidx(a) as usize].insert(pidx(b));
                }
            }
        }
        let mut mat = elmer_core::CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        let mut diag = Vec::with_capacity(n);
        for (i, r) in rows.iter().enumerate() {
            for &c in r {
                if c as usize == i {
                    diag.push(Some(mat.col_idx.len()));
                }
                mat.col_idx.push(c);
                mat.values.push(0.0);
            }
            mat.row_ptr.push(mat.col_idx.len());
        }
        mat.diag = diag.into_iter().collect();
        let dofs = if use_v { 8 } else { 6 };
        PostAcc { nodal_perm, stride, mat, gforce: vec![vec![0.0; n]; dofs] }
    }

    /// `EMPortPost`'s element loop for one port (all elements without
    /// ports): the mass matrix and the loads of the nodal field `E_t + n
    /// E_z` (`E_z` as `i Beta Ez` with the potential, `Ez / (i Beta)`
    /// without), and `V` with the potential.
    #[allow(clippy::too_many_arguments)]
    fn post_assemble(ctx: &SolverCtx<'_>, elems: &[ElemId], mode: usize, beta: C, use_v: bool, port: Option<&[u32]>, acc: &mut PostAcc) -> Result<(), SolverError> {
        let im = C::new(0.0, 1.0);
        let ndofs = if use_v { 2 } else { 1 };
        let dofs = acc.gforce.len();
        for &e in elems {
            let el = ctx.mesh.element(e);
            if ctx.mesh.dim() == 3 && el.etype.0 != 303 {
                // NormalVector of a quadrilateral face is taken at its centre.
                return Err(unsupported(format!("Calculate Nodal Field on element type {} in 3D", el.etype.0)));
            }
            let nodes = el.nodes.to_vec();
            let nn = nodes.len();
            let np = ndofs * nn;
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let mut normal = tri_normal(&xyz);
            let mut mi = 0;
            for c in 1..3 {
                if normal[c].abs() > normal[mi].abs() {
                    mi = c;
                }
            }
            if normal[mi] < 0.0 {
                normal = normal.map(|x| -x);
            }
            let f = local_mode(ctx, e, mode, port)?;
            let vdofs = f.len() - np;
            let mut mass = vec![0.0; nn * nn];
            let mut lf = vec![[0.0f64; 8]; nn];
            for pt in points(ctx, e)? {
                let s = pt.weight;
                let (mut rez, mut imz) = (0.0, 0.0);
                for q in 0..nn {
                    rez += f[q * ndofs].re * pt.basis[q];
                    imz += f[q * ndofs].im * pt.basis[q];
                }
                let ez = if use_v { mul(mul(C::new(rez, imz), im), beta) } else { div(C::new(rez, imz), mul(im, beta)) };
                let (rez, imz) = (ez.re, ez.im);
                let (mut re_e, mut im_e) = ([0.0f64; 3], [0.0f64; 3]);
                for p in 0..vdofs {
                    for c in 0..3 {
                        re_e[c] += f[np + p].re * pt.w[p][c];
                        im_e[c] += f[np + p].im * pt.w[p][c];
                    }
                }
                let (mut rev, mut imv) = (0.0, 0.0);
                if use_v {
                    for c in 0..3 {
                        let (mut sr, mut si) = (0.0, 0.0);
                        for q in 0..nn {
                            sr += f[q * ndofs + 1].re * pt.db[q][c];
                            si += f[q * ndofs + 1].im * pt.db[q][c];
                        }
                        re_e[c] -= sr;
                        im_e[c] -= si;
                    }
                    for q in 0..nn {
                        rev += f[q * ndofs + 1].re * pt.basis[q];
                        imv += f[q * ndofs + 1].im * pt.basis[q];
                    }
                }
                let rel: [f64; 3] = std::array::from_fn(|c| re_e[c] + normal[c] * rez);
                let iml: [f64; 3] = std::array::from_fn(|c| im_e[c] + normal[c] * imz);
                for p in 0..nn {
                    for q in 0..nn {
                        mass[p * nn + q] += s * pt.basis[p] * pt.basis[q];
                    }
                    for c in 0..3 {
                        lf[p][c] += s * rel[c] * pt.basis[p];
                        lf[p][3 + c] += s * iml[c] * pt.basis[p];
                    }
                    if use_v {
                        lf[p][6] += s * rev * pt.basis[p];
                        lf[p][7] += s * imv * pt.basis[p];
                    }
                }
            }
            let idx: Vec<usize> = nodes.iter().map(|&nd| acc.nodal_perm[acc.stride * nd as usize] as usize - 1).collect();
            let mat = &mut acc.mat;
            for p in 0..nn {
                let r = idx[p];
                for q in 0..nn {
                    let c = idx[q] as u32;
                    let j = (mat.row_ptr[r]..mat.row_ptr[r + 1]).find(|&j| mat.col_idx[j] == c).expect("pattern");
                    mat.values[j] += mass[p * nn + q];
                }
                for d in 0..dofs {
                    acc.gforce[d][r] += lf[p][d];
                }
            }
        }
        Ok(())
    }

    /// `EMPortPost` after the last port: each component solved with the
    /// `post:` keywords into `EF2D[EF2D Re:3 EF2D Im:3 (Re V:1 Im V:1)]`.
    fn post_solve(ctx: &mut SolverCtx<'_>, sp: &ParamMap, use_v: bool, acc: PostAcc) -> Result<(), SolverError> {
        let dofs = acc.gforce.len();
        let n = acc.mat.nrows;
        let mut post = ParamMap::new();
        for (k, v) in &sp.0 {
            if let Some(rest) = k.strip_prefix("post:") {
                post.insert(rest.trim(), v.clone());
            }
        }
        let ef_perm: Vec<u32> = acc.nodal_perm.iter().map(|&p| if p == 0 { NO_DOF } else { p - 1 }).collect();
        let mut ef_vals = vec![0.0; dofs * n];
        for (d, mut b) in acc.gforce.into_iter().enumerate() {
            let mut x = vec![0.0; n];
            let mut a = acc.mat.clone();
            elmer_solver::solver::solve_other_matrix(&ctx.sim.backends.linear, &ctx.sim.model.simulation, &post, &mut a, &mut b, &mut x, None, ctx.log, ctx.comm)?;
            for i in 0..n {
                ef_vals[dofs * i + d] = x[i];
            }
        }
        match ctx.sim.vars.id("ef2d") {
            Some(id) => {
                let v = ctx.sim.vars.by_id_mut(id);
                v.values = ef_vals;
                v.perm = Some(std::sync::Arc::from(ef_perm));
                v.values_changed = true;
            }
            None => {
                // VariableAddVector(..., Perm = NodalPerm, Secondary, Output).
                let name = if use_v { "EF2D[EF2D Re:3 EF2D Im:3 Re V:1 Im V:1]" } else { "EF2D[EF2D Re:3 EF2D Im:3]" };
                let spec = elmer_solver::sim::parse_variable_spec(name, Some(dofs as i32))?;
                let mut v = elmer_solver::Variable::new(&spec.name, elmer_core::FieldKind::Nodal, dofs, Some(std::sync::Arc::from(ef_perm)), ef_vals);
                v.output = true;
                v.values_changed = true;
                ctx.sim.vars.add_with_components(v, &spec.components)?;
            }
        }
        Ok(())
    }
}

/// `NormalVector` of a linear triangle (no direction check).
fn tri_normal(x: &[[f64; 3]]) -> [f64; 3] {
    let du = [-1.0, 1.0, 0.0];
    let dv = [-1.0, 0.0, 1.0];
    let dot = |d: &[f64; 3], a: usize| (0..3).fold(0.0, |s, i| s + d[i] * x[i][a]);
    let (xu, yu, zu) = (dot(&du, 0), dot(&du, 1), dot(&du, 2));
    let (xv, yv, zv) = (dot(&dv, 0), dot(&dv, 1), dot(&dv, 2));
    let auu = xu * xu + yu * yu + zu * zu;
    let auv = xu * xv + yu * yv + zu * zv;
    let avv = xv * xv + yv * yv + zv * zv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    [(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One node and one edge: the nodal block is `-w eps b^2`, the
    /// couplings `w eps (W, grad b)` above and `w nu (W, grad b)` below the
    /// diagonal, the edge block `w (nu |curl W|^2 - om2 eps |W|^2)` with the
    /// mass `w nu |W|^2`; the nodal rows have no mass.
    #[test]
    fn the_plain_local_matrix_couples_the_field_and_the_edges() {
        let pt = Pt { weight: 0.5, basis: vec![0.5], db: vec![[1.0, 2.0, 0.0]], w: vec![[3.0, 1.0, 0.0]], curl: vec![[0.0, 0.0, 2.0]] };
        let (nu, eps, om2) = (C::new(2.0, 0.5), C::new(3.0, -1.0), 4.0);
        let (mut k, mut m) = (vec![C::new(0.0, 0.0); 4], vec![C::new(0.0, 0.0); 4]);
        plain_point(&pt, 1, 0.5, nu, eps, om2, &mut k, &mut m);
        let close = |a: C, b: C| (a - b).norm() < 1e-14;
        assert!(close(k[0], -eps * 0.5 * 0.25), "{:?}", k[0]);
        assert!(close(k[1], eps * 5.0 * 0.5) && close(k[2], nu * 5.0 * 0.5));
        assert!(close(k[3], (nu * 4.0 - eps * om2 * 10.0) * 0.5));
        assert!(close(m[3], nu * 10.0 * 0.5) && m[0] == C::new(0.0, 0.0) && m[1] == C::new(0.0, 0.0));
    }

    /// A local system goes into the port's rows as real 2x2 blocks
    /// `[re -im; im re]`; a dof outside the port (`NO_DOF`) is skipped.
    #[test]
    fn a_port_local_goes_into_its_rows_as_complex_blocks() {
        let list = elmer_assembly::list::ListMatrix::from_rows(vec![vec![0, 1], vec![0, 1]]);
        let matrix = elmer_assembly::perm::initialize_matrix(&list, None, 2);
        let mut sys = elmer_solver::LinearSystem { mass: Some(matrix.clone()), rhs: vec![0.0; 4], matrix, damp: None };
        let z = |re: f64, im: f64| C::new(re, im);
        // Local dofs (port row 1, outside, port row 0).
        let stiff: Vec<C> = (0..9).map(|k| z(k as f64, 10.0 + k as f64)).collect();
        let mass: Vec<C> = (0..9).map(|k| z(-(k as f64), 0.5)).collect();
        add_port_local(&mut sys, &[1, NO_DOF, 0], &stiff, &mass).unwrap();
        let at = |m: &elmer_core::CsrMatrix<f64>, r: usize, c: u32| {
            let j = (m.row_ptr[r]..m.row_ptr[r + 1]).find(|&j| m.col_idx[j] == c).unwrap();
            m.values[j]
        };
        // Local (0, 2) = 2 + 12i at port (1, 0).
        assert_eq!([at(&sys.matrix, 2, 0), at(&sys.matrix, 2, 1), at(&sys.matrix, 3, 0), at(&sys.matrix, 3, 1)], [2.0, -12.0, 12.0, 2.0]);
        // Local (2, 2) = 8 + 18i at port (0, 0); its mass -8 + 0.5i.
        assert_eq!([at(&sys.matrix, 0, 0), at(&sys.matrix, 1, 0)], [8.0, 18.0]);
        let m = sys.mass.as_ref().unwrap();
        assert_eq!([at(m, 0, 0), at(m, 0, 1), at(m, 1, 1)], [-8.0, -0.5, -8.0]);
        // Nothing of the outside dof (local 1, 3, 4, 5, 7) lands anywhere.
        let total: f64 = sys.matrix.values.iter().sum();
        assert_eq!(total, 2.0 * (0.0 + 2.0 + 6.0 + 8.0));
    }
}
