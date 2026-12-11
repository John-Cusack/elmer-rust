//! `VectorHelmholtzNodal.F90` (fem/src/modules), the nodal solver of the
//! time-harmonic electric field: `Procedure = "VectorHelmholtzNodal"
//! "VectorHelmholtzNodal"`.
//!
//! [`init_section`] is `VectorHelmholtzNodal_Init`: the segregated solver's
//! complex scalar variable `Etmp` (not saved) with the exported field
//! `Elfield` (`EX re ... EZ im`); the monolithic one's (`Monolithic
//! Solver`, implied by `curl-curl Form`) variable is the field itself,
//! `Prec Elfield` (`PEX re ... PEZ im`) with `Preconditioning Solver`;
//! `Linear System Complex`.
//!
//! The segregated solver solves one complex scalar system per component
//! `i` of the field. Bulk: `(1/mu) grad u . grad v - kappa omega^2 eps u
//! v`. Boundary: `Electric Robin Coefficient` (+ `im`) or, with `Absorbing
//! BC`, `i omega sqrt(eps0 mu0)`, scaled by `sqrt(1 - n_i^2)`; and
//! `Magnetic Boundary Load i` (+ `im`) on the right-hand side. The starting
//! guess is that component of `Elfield`, and the solution is written back
//! to it. The variable norm is `SQRT(SUM(Norm(1:dim)**2)/dim)` of the
//! component solves.
//!
//! The curl-curl form as the nodal auxiliary-space preconditioner of a
//! VectorHelmholtz solve (a `Prec Solvers` slave): the vector system
//! `(1/mu) curl u . curl v - kappa omega^2 eps u . v` with `kappa = 1 -
//! Linear System Preconditioning Damp Coefficient (+ im)`, the right-hand
//! side the transposed H1 -> H(curl) projection of the `Edge Residual
//! Name` field (NodalToNedelecInterpolation_GlobalMatrix, created on the
//! first visit), the boundary term `- (1/mu) B (u x n) . (v x n)` with `B`
//! of an absorbing condition, an eigenmode port (`i Port Beta`) or the
//! Robin coefficient, Dirichlet conditions on the field's components, and
//! the solution projected into the `Edge Update Name` field.
//!
//! Refused: the monolithic diagonal form, the curl-curl form outside the
//! preconditioner use, other ports, good-conductor / layer / TEM /
//! normal-tangential conditions, conductivity, current densities,
//! `Relative Integration Order`; in the segregated form also `Relative
//! Reluctivity` and Dirichlet conditions on the field; in the curl-curl
//! form a non-constant `Relative Reluctivity`, a
//! boundary term on other than linear triangles and edge bases other than
//! the lowest-order first-kind Piola one.

use num_complex::Complex64 as C;

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::case::has_prefix;

const CALLER: &str = "VectorHelmholtzNodal";

pub const PROC: (&str, &str) = ("VectorHelmholtzNodal", "VectorHelmholtzNodal");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROC.0, PROC.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(VhNodal::default()))
}

pub fn is_section(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p)
        .is_some_and(|(l, e)| l.trim_start_matches("./").eq_ignore_ascii_case(PROC.0) && e.eq_ignore_ascii_case(PROC.1))
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

/// `VectorHelmholtzNodal_Init` (VectorHelmholtzNodal.F90:52-162): `curl-curl
/// Form` implies `Monolithic Solver`; the monolithic solver's variable is
/// the field itself (`Prec Elfield` with `Preconditioning Solver`), the
/// segregated one's a temporary scalar with the field exported.
/// `Eigensolver Index` is looked up by the solve where it is needed.
pub fn init_section(p: &mut ParamMap) {
    let on = |p: &ParamMap, k: &str| p.logical(k) == Some(true);
    let prec = on(p, "preconditioning solver");
    let mut monolithic = on(p, "monolithic solver");
    if on(p, "curl-curl form") && !monolithic {
        p.insert("Monolithic Solver", Value::Logical(true));
        monolithic = true;
    }
    let field = if prec { PREC_FIELD } else { FIELD };
    if monolithic {
        if p.get("variable").is_none() {
            p.insert("Variable", Value::Str(field.into()));
        }
    } else {
        if p.get("variable output").is_none() {
            p.insert("Variable Output", Value::Logical(false));
        }
        if p.get("variable").is_none() {
            p.insert("Variable", Value::Str("Etmp[Etmp re:1 Etmp im:1]".into()));
        }
        let mut k = 1;
        while p.get(&format!("exported variable {k}")).is_some() {
            k += 1;
        }
        p.insert(&format!("Exported Variable {k}"), Value::Str(field.into()));
    }
    if p.get("linear system complex").is_none() {
        p.insert("Linear System Complex", Value::Logical(true));
    }
    p.insert("Time Derivative Order", Value::Integer(vec![0]));
}

const FIELD: &str = "Elfield[EX re:1 EX im:1 EY re:1 EY im:1 EZ re:1 EZ im:1]";
const PREC_FIELD: &str = "Prec Elfield[PEX re:1 PEX im:1 PEY re:1 PEY im:1 PEZ re:1 PEZ im:1]";

/// The solver; `Proj` is the SAVEd H1 -> H(curl) projection of the
/// preconditioner use, created on the first visit.
#[derive(Default)]
struct VhNodal {
    proj: Option<elmer_core::CsrMatrix<f64>>,
}

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    for k in ["monolithic solver", "curl-curl form", "preconditioning solver", "follow p curvature"] {
        if sp.logical(k) == Some(true) {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    if sp.get("relative integration order").is_some() {
        return Err(unsupported("'Relative Integration Order'"));
    }
    let model = &ctx.sim.model;
    let cs = model.simulation.string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
    if !cs.trim().starts_with("cartesian") {
        return Err(SolverError::fatal(CALLER, "Only implemented for Cartesian problems!"));
    }
    for m in &model.materials {
        for k in ["electric conductivity", "relative reluctivity"] {
            if has_prefix(m, k) {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
    }
    for bf in &model.body_forces {
        if has_prefix(bf, "current density") {
            return Err(unsupported("body force 'Current Density'"));
        }
    }
    const BC_KEYS: &[&str] = &[
        "port type",
        "good conductor bc",
        "tem potential",
        "layer electric conductivity",
        "layer relative reluctivity",
        "normal-tangential",
        "eigenfunction",
        "ex re",
        "ex im",
        "ey re",
        "ey im",
        "ez re",
        "ez im",
        "elfield",
        "etmp",
    ];
    for bc in &model.boundary_conditions {
        for k in BC_KEYS {
            if has_prefix(bc, k) {
                return Err(unsupported(format!("boundary condition '{k}'")));
            }
        }
        for key in bc.0.keys().filter(|k| k.starts_with("magnetic boundary load")) {
            let ok = (1..=3).any(|c| *key == format!("magnetic boundary load {c}") || *key == format!("magnetic boundary load im {c}"));
            if !ok {
                return Err(unsupported(format!("boundary condition '{key}'")));
            }
        }
    }
    Ok(())
}

/// `ListGetElementComplex(h, Basis, Element)` of `key` (and `key im`):
/// `None` when neither is given. A constant comes back as it is
/// (ListGetElementReal's `ConstantEverywhere` / `GlobalInList` returns,
/// Lists.F90), only a varying entry is interpolated from the nodes.
fn complex_at_ip(ctx: &SolverCtx<'_>, p: &ParamMap, key: &str, im_key: &str, e: ElemId, basis: &[f64]) -> Result<Option<C>, SolverError> {
    let re = crate::emport::real_coeff(ctx, p, key, e, basis)?;
    let im = crate::emport::real_coeff(ctx, p, im_key, e, basis)?;
    if re.is_none() && im.is_none() {
        return Ok(None);
    }
    Ok(Some(C::new(re.unwrap_or(0.0), im.unwrap_or(0.0))))
}

/// `NormalVector(Element, Nodes)` of a linear triangle or quadrilateral
/// at its centre (unturned).
pub(crate) fn normal(xyz: &[[f64; 3]], code: u16) -> Result<[f64; 3], SolverError> {
    let (du, dv): (Vec<f64>, Vec<f64>) = match code {
        303 => (vec![-1.0, 1.0, 0.0], vec![-1.0, 0.0, 1.0]),
        404 => (vec![-0.25, 0.25, 0.25, -0.25], vec![-0.25, -0.25, 0.25, 0.25]),
        c => return Err(unsupported(format!("boundary elements of type {c}"))),
    };
    let dot = |d: &[f64], a: usize| d.iter().zip(xyz).fold(0.0, |s, (di, xi)| s + di * xi[a]);
    let (xu, yu, zu) = (dot(&du, 0), dot(&du, 1), dot(&du, 2));
    let (xv, yv, zv) = (dot(&dv, 0), dot(&dv, 1), dot(&dv, 2));
    let auu = xu * xu + yu * yu + zu * zu;
    let auv = xu * xv + yu * yv + zu * zv;
    let avv = xv * xv + yv * yv + zv * zv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    Ok([(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det])
}

/// The complex local system as the interleaved real one (`[re -im; im re]`
/// blocks).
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

impl Solver for VhNodal {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        if transient {
            return Err(unsupported("a transient run"));
        }
        let sp = ctx.params().clone();
        let dim = ctx.mesh.dim();
        let dofs = ctx.primary().map_or(0, |v| v.dofs) / 2;
        let monolithic = sp.logical("monolithic solver") == Some(true);
        // VectorHelmholtzNodal.F90:215-230.
        if dofs == 1 && monolithic {
            return Err(SolverError::fatal(CALLER, "Variable DOFs incompatible with the segregated solution"));
        }
        if dofs == dim && dofs != 1 && !monolithic {
            return Err(SolverError::fatal(CALLER, "Variable DOFs incompatible with the monolithic solution"));
        }
        if dofs != 1 && dofs != dim {
            return Err(SolverError::fatal(CALLER, format!("Invalid number of dofs for the solver variable: {dofs}")));
        }
        if monolithic {
            return self.solve_monolithic(ctx, &sp);
        }
        check(ctx, &sp)?;
        let ef_name = "elfield";
        let ef_id = ctx.sim.vars.id(ef_name).ok_or_else(|| SolverError::fatal(CALLER, "Variable for Electric field not found!"))?;
        if ctx.sim.vars.by_id(ef_id).dofs != 2 * dim {
            return Err(SolverError::fatal(CALLER, "the electric field has the wrong number of components"));
        }

        // InitStuff.
        let mu0 = ctx.constants().real("permeability of vacuum");
        let mu0inv = 1.0 / mu0.unwrap_or(std::f64::consts::PI * 4.0e-7);
        let eps0 = ctx.constants().real("permittivity of vacuum").unwrap_or(8.854187817e-12);
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let first = *active.first().ok_or_else(|| SolverError::fatal(CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, &sp, first)?
            .ok_or_else(|| SolverError::fatal(CALLER, "We should have Omega!"))?;
        let rob0 = omega * (eps0 / mu0inv).sqrt();
        let kappa = C::new(1.0, 0.0);
        let mu = C::new(mu0inv, 0.0);

        // VectorHelmholtzNodal.F90:282.
        ctx.default_start()?;
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut norms = vec![0.0f64; dim];
        let mut slots = Vec::new();
        let mut status = MetricStatus::default();
        for (compi, norm_i) in norms.iter_mut().enumerate() {
            ctx.default_initialize()?;
            for &e in &active {
                ctx.element_slots(e, &mut slots);
                if slots.contains(&NO_DOF) {
                    return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
                }
                let el = ctx.mesh.element(e);
                let (code, n) = (el.etype.0, el.nodes.len());
                let nd = slots.len();
                if nd != n {
                    return Err(unsupported("elements with other than nodal DOFs"));
                }
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let material = ctx.body_params(e).and_then(|b| b.material).cloned();
                let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let mut stiff = vec![C::new(0.0, 0.0); nd * nd];
                let force = vec![C::new(0.0, 0.0); nd];
                for t in 0..rule.len() {
                    let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                    let (basis, db) = (&be.basis[..n], &be.dbasis_dx[..n]);
                    let weight = rule.s[t] * be.det_j;
                    let eps = match &material {
                        Some(m) => complex_at_ip(ctx, m, "relative permittivity", "relative permittivity im", e, basis)?,
                        None => None,
                    };
                    let eps = match eps {
                        Some(x) => x * eps0,
                        None => C::new(eps0, 0.0),
                    };
                    // Weight * MuinvAtIp * MATMUL(dBasisdx, TRANSPOSE(dBasisdx)).
                    let wm = mu * weight;
                    for p in 0..nd {
                        for q in 0..nd {
                            let mut g = 0.0;
                            for k in 0..3 {
                                g += db[p][k] * db[q][k];
                            }
                            stiff[p * nd + q] += wm * g;
                        }
                    }
                    // - Weight * kappa * Omega**2 * epsAtIP * Basis(p) * Basis(1:nd).
                    let c = kappa * weight * (omega * omega) * eps;
                    for p in 0..nd {
                        let cp = c * basis[p];
                        for q in 0..nd {
                            stiff[p * nd + q] -= cp * basis[q];
                        }
                    }
                }
                let ls = to_real(nd, &stiff, &force);
                ctx.default_update(&ls, e)?;
            }
            ctx.default_finish_bulk_assembly()?;

            for &e in &boundary {
                let Some(bc) = ctx.bc_params(e).cloned() else { continue };
                ctx.element_slots(e, &mut slots);
                if slots.is_empty() || slots.contains(&NO_DOF) {
                    continue;
                }
                let el = ctx.mesh.element(e);
                let (code, n) = (el.etype.0, el.nodes.len());
                let nd = slots.len();
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let nrm = normal(&xyz, code)?;
                let absorb = bc.logical("absorbing bc") == Some(true);
                let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let mut stiff = vec![C::new(0.0, 0.0); nd * nd];
                let mut force = vec![C::new(0.0, 0.0); nd];
                for t in 0..rule.len() {
                    let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                    let basis = &be.basis[..n];
                    let weight = rule.s[t] * be.det_j;
                    let mut l = [C::new(0.0, 0.0); 3];
                    let b = if absorb {
                        Some(C::new(0.0, rob0))
                    } else {
                        for (c, lc) in l.iter_mut().enumerate() {
                            let k = format!("magnetic boundary load {}", c + 1);
                            let ki = format!("magnetic boundary load im {}", c + 1);
                            *lc = complex_at_ip(ctx, &bc, &k, &ki, e, basis)?.unwrap_or(C::new(0.0, 0.0));
                        }
                        complex_at_ip(ctx, &bc, "electric robin coefficient", "electric robin coefficient im", e, basis)?
                    };
                    let Some(b) = b else { continue };
                    // FORCE(1:nd,i) - muinvAtIp * L(i) * Basis(1:nd) * Weight.
                    let ml = mu * l[compi];
                    for p in 0..nd {
                        force[p] -= ml * basis[p] * weight;
                    }
                    let c2 = 1.0 - nrm[compi] * nrm[compi];
                    let coeff = if c2 <= 0.0 { 0.0 } else { c2.sqrt() };
                    // STIFF(p,1:nd,i) - coeff * muinvAtIp * B * Basis(p) * Basis(1:nd) * Weight.
                    let cb = mu * coeff * b;
                    for p in 0..nd {
                        let cp = cb * basis[p];
                        for q in 0..nd {
                            stiff[p * nd + q] -= cp * basis[q] * weight;
                        }
                    }
                }
                let ls = to_real(nd, &stiff, &force);
                ctx.default_update(&ls, e)?;
            }
            ctx.default_finish_boundary_assembly()?;

            // EiVar % Values = this component of the field.
            let ef = ctx.sim.vars.by_id(ef_id);
            let (ef_vals, ef_perm) = (ef.values.clone(), ef.perm.clone());
            let ei = ctx.primary_mut().ok_or_else(|| SolverError::fatal(CALLER, "no solver variable"))?;
            let ei_perm: Option<Vec<u32>> = ei.perm.map(|p| p.to_vec());
            copy_component(&ef_vals, ef_perm.as_deref(), 2 * dim, 2 * compi, ei.values, ei_perm.as_deref(), 2, 0)?;
            *norm_i = ctx.default_solve()?;
            let ei = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no solver variable"))?;
            let (ei_vals, ei_perm) = (ei.values.to_vec(), ei.perm.map(|p| p.to_vec()));
            let ef = ctx.sim.vars.by_id_mut(ef_id);
            let ef_perm = ef.perm.clone();
            copy_component(&ei_vals, ei_perm.as_deref(), 2, 0, &mut ef.values, ef_perm.as_deref(), 2 * dim, 2 * compi)?;
            ef.values_changed = true;
        }
        ctx.default_finish()?;
        let mut s = 0.0;
        for x in &norms {
            s += x * x;
        }
        let id = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.variable);
        if let Some(id) = id {
            ctx.sim.vars.by_id_mut(id).conv.norm = (s / dim as f64).sqrt();
        }
        Ok(())
    }
}

/// Copies the complex component starting at `from_off` of `from` (`from_dofs`
/// values per node) into the one at `to_off` of `to`, node by node through
/// the two permutations.
#[allow(clippy::too_many_arguments)]
fn copy_component(
    from: &[f64],
    from_perm: Option<&[u32]>,
    from_dofs: usize,
    from_off: usize,
    to: &mut [f64],
    to_perm: Option<&[u32]>,
    to_dofs: usize,
    to_off: usize,
) -> Result<(), SolverError> {
    match (from_perm, to_perm) {
        (Some(fp), Some(tp)) if fp.len() == tp.len() => {
            for (&a, &b) in fp.iter().zip(tp) {
                if a == NO_DOF || b == NO_DOF {
                    continue;
                }
                for k in 0..2 {
                    to[to_dofs * b as usize + to_off + k] = from[from_dofs * a as usize + from_off + k];
                }
            }
            Ok(())
        }
        (None, None) => {
            let n = from.len() / from_dofs;
            for i in 0..n {
                for k in 0..2 {
                    to[to_dofs * i + to_off + k] = from[from_dofs * i + from_off + k];
                }
            }
            Ok(())
        }
        _ => Err(SolverError::fatal(CALLER, "the electric field and the solver variable have different permutations")),
    }
}

/// What `ElectricPortModel` and the Robin keywords give a boundary element
/// of the monolithic preconditioner (`LocalMatrixBC`'s `B`, constant over
/// the element): `None` without a condition (`GotSome = .FALSE.`).
enum BcCoeff {
    Constant(C),
    Robin,
}

/// The monolithic forms' checks (VectorHelmholtzNodal.F90:169-300): the
/// curl-curl form as the nodal auxiliary-space preconditioner alone.
fn check_monolithic(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    if sp.logical("curl-curl form") != Some(true) {
        return Err(unsupported("the monolithic form other than curl-curl (DefaultUpdateEquations of a diagonal STIFF)"));
    }
    if sp.logical("preconditioning solver") != Some(true) {
        return Err(unsupported("the curl-curl form outside the preconditioner use"));
    }
    if sp.logical("follow p curvature") == Some(true) {
        return Err(unsupported("'Follow P Curvature'"));
    }
    if sp.get("relative integration order").is_some() {
        return Err(unsupported("'Relative Integration Order'"));
    }
    let model = &ctx.sim.model;
    let cs = model.simulation.string("coordinate system").unwrap_or("cartesian").to_ascii_lowercase();
    if !cs.trim().starts_with("cartesian") {
        return Err(SolverError::fatal(CALLER, "Only implemented for Cartesian problems!"));
    }
    for m in &model.materials {
        if has_prefix(m, "electric conductivity") {
            return Err(unsupported("material 'electric conductivity'"));
        }
        // The boundary term reads it from the parent with the boundary
        // basis; a constant is the same either way.
        for k in ["relative reluctivity", "relative reluctivity im"] {
            if m.get(k).is_some_and(|v| !matches!(v, Value::Real { data, .. } if data.len() == 1)) {
                return Err(unsupported(format!("a non-constant material '{k}'")));
            }
        }
        for k in m.0.keys().filter(|k| k.starts_with("relative reluctivity")) {
            if k != "relative reluctivity" && k != "relative reluctivity im" {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
    }
    // DefinePortParameters (VectorHelmholtzSolver_Init) sets the `Port
    // Type Index` ElectricPortModel reads.
    let vh = model
        .solvers
        .iter()
        .any(|p| elmer_solver::solver::procedure_of(p).is_some_and(|(_, e)| e.eq_ignore_ascii_case("VectorHelmholtzSolver")));
    let eigen = model.solvers.iter().any(|p| elmer_solver::solver::procedure_of(p).is_some_and(|(_, e)| e.contains("EMPortSolver")));
    for bc in &model.boundary_conditions {
        for k in ["good conductor bc", "normal-tangential", "layer electric conductivity"] {
            if has_prefix(bc, k) {
                return Err(unsupported(format!("boundary condition '{k}'")));
            }
        }
        let port_type = bc.string("port type").map(|t| t.trim().to_ascii_lowercase());
        if port_type.is_none() && bc.get("port impedance").is_none() {
            continue;
        }
        if !vh {
            return Err(unsupported("a port without VectorHelmholtzSolver (no Port Type Index)"));
        }
        if port_type.as_deref() != Some("eigenmode") {
            return Err(unsupported(format!("port type '{}'", port_type.as_deref().unwrap_or("rectangular"))));
        }
        if !eigen {
            return Err(SolverError::fatal("VectorHelmholtzNodal_Init", "Eigenfunction BC given without solving a port model"));
        }
    }
    Ok(())
}

/// `CrossProduct(a, b)` (GeneralUtils).
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// `LocalMatrix`'s curl-curl form at one point (VectorHelmholtzNodal.F90:
/// 510-547) into the complex `STIFF(dim*nd, dim*nd)` (row-major), row
/// `dim*p+j` node `p` component `j`: the mass term `Weight kappa Omega^2
/// eps Basis(q) Basis(p)` on the diagonal blocks, then the curl-curl
/// terms of row component `j`, in the Fortran's order.
#[allow(clippy::too_many_arguments)]
fn curl_curl_point(stiff: &mut [C], nd: usize, basis: &[f64], db: &[[f64; 3]], weight: f64, kappa: C, omega: f64, eps: C, muinv: C) {
    let dim = 3;
    let m = dim * nd;
    let wm = muinv * weight;
    for p in 0..nd {
        for j in 0..dim {
            let r = (dim * p + j) * m;
            for q in 0..nd {
                let c = dim * q;
                stiff[r + c + j] -= kappa * weight * (omega * omega) * eps * basis[q] * basis[p];
                let (dq, dp) = (&db[q], &db[p]);
                match j {
                    0 => {
                        stiff[r + c] += wm * (dq[2] * dp[2] + dq[1] * dp[1]);
                        stiff[r + c + 1] -= wm * dq[0] * dp[1];
                        stiff[r + c + 2] -= wm * dq[0] * dp[2];
                    }
                    1 => {
                        stiff[r + c] -= wm * dq[1] * dp[0];
                        stiff[r + c + 1] += wm * (dq[2] * dp[2] + dq[0] * dp[0]);
                        stiff[r + c + 2] -= wm * dq[1] * dp[2];
                    }
                    _ => {
                        stiff[r + c] -= wm * dq[2] * dp[0];
                        stiff[r + c + 1] -= wm * dq[2] * dp[1];
                        stiff[r + c + 2] += wm * (dq[1] * dp[1] + dq[0] * dp[0]);
                    }
                }
            }
        }
    }
}

/// `LocalMatrixBC`'s curl-curl form at one point (VectorHelmholtzNodal.F90:
/// 739-756): `- muinv B SUM((Basis(p) e_j x n) . (Basis(q) e_i x n)) Weight`.
fn curl_curl_bc_point(stiff: &mut [C], nd: usize, basis: &[f64], normal: [f64; 3], weight: f64, muinv: C, b: C) {
    let dim = 3;
    let m = dim * nd;
    let mb = muinv * b;
    for p in 0..nd {
        for j in 0..dim {
            let mut test = [0.0; 3];
            test[j] = basis[p];
            let test = cross(test, normal);
            for q in 0..nd {
                for i in 0..dim {
                    let mut trial = [0.0; 3];
                    trial[i] = basis[q];
                    let trial = cross(trial, normal);
                    let mut sum = 0.0;
                    for k in 0..3 {
                        sum += test[k] * trial[k];
                    }
                    stiff[(dim * p + j) * m + dim * q + i] -= mb * sum * weight;
                }
            }
        }
    }
}

impl VhNodal {
    /// `VectorHelmholtzNodal` with `Monolithic Solver` (curl-curl form) and
    /// `Preconditioning Solver` (VectorHelmholtzNodal.F90:169-396): the
    /// nodal system on `Prec Elfield` whose right-hand side is the
    /// transposed projection of the edge residual, solved, and projected
    /// back into the edge update.
    fn solve_monolithic(&mut self, ctx: &mut SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
        ctx.info(CALLER, "", 8);
        ctx.info(CALLER, "------------------------------------------------", 6);
        ctx.info(CALLER, "Solving harmonic electric waves using nodal basis!", 4);
        ctx.info(CALLER, "Treating the equation in monolithic manner!", 4);
        check_monolithic(ctx, sp)?;
        let dim = ctx.mesh.dim();
        if dim != 3 {
            return Err(unsupported("the curl-curl form in 2D"));
        }
        // PrecUse: the field is the solver's own `Prec ElField`; the edge
        // update and residual are the master's exported variables.
        let ef_id = ctx.sim.vars.id("prec elfield").ok_or_else(|| SolverError::fatal(CALLER, "Variable for Electric field not found!"))?;
        if ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.variable) != Some(ef_id) {
            return Err(unsupported("a solver variable other than 'Prec ElField'"));
        }
        let (Some(upd), Some(res)) = (sp.string("edge update name").map(str::to_string), sp.string("edge residual name").map(str::to_string)) else {
            // The Warn path (PrecUse = .FALSE.) is the curl-curl form
            // outside the preconditioner use.
            return Err(unsupported("the curl-curl form without 'Edge Update Name' and 'Edge Residual Name'"));
        };
        let upd_id = ctx.sim.vars.id(&upd).ok_or_else(|| SolverError::fatal(CALLER, format!("Could not found field: {upd}")))?;
        let res_id = ctx.sim.vars.id(&res).ok_or_else(|| SolverError::fatal(CALLER, format!("Could not find field: {res}")))?;
        let edge_solver = ctx.sim.exporting_solver(&res).ok_or_else(|| unsupported(format!("the edge residual '{res}' is no exported variable")))?;
        let edge_params = &ctx.sim.slots.iter().find(|s| s.id == edge_solver).ok_or_else(|| SolverError::fatal(CALLER, "no edge solver"))?.params;
        let (piola, second, degree) = crate::vectorhelmholtz::style(edge_params);
        if degree != 1 {
            return Err(SolverError::fatal(CALLER, "The lowest-order edge basis assumed"));
        }
        if !piola || second {
            return Err(unsupported("an edge basis other than the first-kind Piola one"));
        }
        // Linear System Preconditioning Damp Coefficient (+ im).
        let damp_re = ctx.creal(sp, "linear system preconditioning damp coefficient")?;
        let damp_im = ctx.creal(sp, "linear system preconditioning damp coefficient im")?;
        let kappa = if damp_re.is_some() || damp_im.is_some() {
            C::new(1.0, 0.0) - C::new(damp_re.unwrap_or(0.0), damp_im.unwrap_or(0.0))
        } else {
            C::new(1.0, 0.0)
        };
        ctx.default_start()?;

        // InitStuff.
        let mu0 = ctx.constants().real("permeability of vacuum");
        let mu0inv = 1.0 / mu0.unwrap_or(std::f64::consts::PI * 4.0e-7);
        let eps0 = ctx.constants().real("permittivity of vacuum").unwrap_or(8.854187817e-12);
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let first = *active.first().ok_or_else(|| SolverError::fatal(CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, sp, first)?.ok_or_else(|| SolverError::fatal(CALLER, "We should have Omega!"))?;
        let rob0 = omega * (eps0 / mu0inv).sqrt();

        if self.proj.is_none() {
            ctx.info(CALLER, "Creating projection matrix to map a nodal solution into vector element space", 6);
            let dofs = ctx.solver_dofs_of(edge_solver).ok_or_else(|| SolverError::fatal(CALLER, "the edge solver has no DOFs"))?;
            let mesh = ctx.mesh;
            let layout = crate::nedelec::hcurl_layout(nbulk, &|i| mesh.element(ElemId(i as u32)).etype.0, dofs).map_err(|m| SolverError::fatal(CALLER, m))?;
            let (ef, ev) = (ctx.sim.vars.by_id(ef_id), ctx.sim.vars.by_id(upd_id));
            if ev.dofs != 2 {
                return Err(unsupported("a real edge update"));
            }
            let perm = ef.perm.as_deref().ok_or_else(|| SolverError::fatal(CALLER, "the field has no permutation"))?;
            let proj = crate::nedelec::nodal_to_nedelec(&layout, &|k| mesh.coord(k), perm, ev.dofs, ev.values.len(), ef.values.len())
                .map_err(|m| SolverError::fatal("NodalToNedelecInterpolation_GlobalMatrix", m))?;
            self.proj = Some(proj);
        }

        ctx.default_initialize()?;
        let mut slots = Vec::new();
        let mut status = MetricStatus::default();
        for &e in &active {
            ctx.element_slots(e, &mut slots);
            if slots.contains(&NO_DOF) {
                return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
            }
            let el = ctx.mesh.element(e);
            let (code, n) = (el.etype.0, el.nodes.len());
            if slots.len() != n {
                return Err(unsupported("elements with other than nodal DOFs"));
            }
            let nd = n;
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let material = ctx.body_params(e).and_then(|b| b.material).cloned();
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let mut stiff = vec![C::new(0.0, 0.0); 9 * nd * nd];
            for t in 0..rule.len() {
                let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                let (basis, db) = (&be.basis[..n], &be.dbasis_dx[..n]);
                let weight = rule.s[t] * be.det_j;
                let eps = match crate::emport::complex_coeff(ctx, material.as_ref(), "relative permittivity", e, basis)? {
                    Some(x) => x * eps0,
                    None => C::new(eps0, 0.0),
                };
                let muinv = match crate::emport::complex_coeff(ctx, material.as_ref(), "relative reluctivity", e, basis)? {
                    Some(x) => x * mu0inv,
                    None => C::new(mu0inv, 0.0),
                };
                curl_curl_point(&mut stiff, nd, basis, db, weight, kappa, omega, eps, muinv);
            }
            let ls = to_real(3 * nd, &stiff, &vec![C::new(0.0, 0.0); 3 * nd]);
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        // VectorHelmholtzNodal.F90:320-327.
        ctx.info(CALLER, "Using Transposed Projection Matrix: H(curl) -> H1", 6);
        let proj = self.proj.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no projection matrix"))?;
        let r = ctx.sim.vars.by_id(res_id).values.clone();
        if r.len() != proj.nrows {
            return Err(SolverError::fatal(CALLER, "the edge residual does not match the projection matrix"));
        }
        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
        elmer_sparse::spmv_transpose(proj, &r, &mut sys.rhs);

        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        for &e in &boundary {
            let Some(bc) = ctx.bc_params(e).cloned() else { continue };
            ctx.element_slots(e, &mut slots);
            if slots.is_empty() || slots.contains(&NO_DOF) {
                continue;
            }
            let coeff = if bc.logical("absorbing bc") == Some(true) {
                BcCoeff::Constant(C::new(0.0, rob0))
            } else if bc.string("port type").is_some() || bc.get("port impedance").is_some() {
                // ElectricPortModel(3) of an eigenmode port: B = im * PortBeta.
                let beta = match bc.get("port beta") {
                    None => 0.0,
                    Some(Value::Real { data, .. }) if data.len() == 1 => data[0],
                    Some(_) => return Err(unsupported("a non-constant 'Port Beta'")),
                };
                BcCoeff::Constant(C::new(0.0, 1.0) * C::new(beta, 0.0))
            } else {
                BcCoeff::Robin
            };
            let el = ctx.mesh.element(e);
            let (code, n) = (el.etype.0, el.nodes.len());
            let nd = slots.len();
            if nd != n {
                return Err(unsupported("boundary elements with other than nodal DOFs"));
            }
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            // GetBulkElementAtBoundary: the left parent, else the right.
            let parent = el.parents[0].or(el.parents[1]);
            let parent_material = parent.and_then(|p| ctx.body_params(p)).and_then(|b| b.material).cloned();
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let mut stiff = vec![C::new(0.0, 0.0); 9 * nd * nd];
            for t in 0..rule.len() {
                let be = eval(code, &xyz, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
                let basis = &be.basis[..n];
                let weight = rule.s[t] * be.det_j;
                let b = match coeff {
                    BcCoeff::Constant(b) => b,
                    BcCoeff::Robin => match crate::emport::complex_coeff(ctx, Some(&bc), "electric robin coefficient", e, basis)? {
                        Some(b) => b,
                        None => continue,
                    },
                };
                // NormalVector(Element, Nodes, u, v, .TRUE.): only products
                // of two of its components enter, so its sign does not.
                if code != 303 {
                    return Err(unsupported(format!("a curl-curl boundary term on elements of type {code}")));
                }
                let normal = normal(&xyz, code)?;
                let muinv = match crate::emport::complex_coeff(ctx, parent_material.as_ref(), "relative reluctivity", e, basis)? {
                    Some(x) => x * mu0inv,
                    None => C::new(mu0inv, 0.0),
                };
                curl_curl_bc_point(&mut stiff, nd, basis, normal, weight, muinv, b);
            }
            let ls = to_real(3 * nd, &stiff, &vec![C::new(0.0, 0.0); 3 * nd]);
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_boundary_assembly()?;
        ctx.default_dirichlet()?;
        ctx.default_solve()?;

        ctx.info(CALLER, "Projecting nodal solution to vector element space", 6);
        ctx.info(CALLER, "Using Projection Matrix: H1 -> H(curl)", 6);
        let ef = ctx.sim.vars.by_id(ef_id).values.clone();
        let upd_var = ctx.sim.vars.by_id_mut(upd_id);
        elmer_sparse::spmv(proj, &ef, &mut upd_var.values);
        upd_var.values_changed = true;
        ctx.default_finish()?;
        ctx.info(CALLER, "All done", 12);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A linear tetrahedron's curl-curl matrix without the mass term is
    /// symmetric and annihilates a constant field (its nodal values all
    /// equal), whose curl vanishes; the mass term alone gives `kappa omega^2
    /// eps` times the scalar mass on each diagonal block.
    #[test]
    fn the_curl_curl_point_is_symmetric_and_kills_constants() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.1, 0.0], [0.2, 1.3, 0.1], [0.1, 0.3, 0.9]];
        let mut status = MetricStatus::default();
        let be = eval(504, &xyz, [0.2, 0.3, 0.1], &mut status).unwrap();
        let (basis, db) = (&be.basis[..4], &be.dbasis_dx[..4]);
        let nd = 4;
        let m = 3 * nd;
        let mut a = vec![C::new(0.0, 0.0); m * m];
        let mu = C::new(0.7, 0.2);
        curl_curl_point(&mut a, nd, basis, db, 0.5, C::new(1.0, 1.0), 0.0, C::new(2.0, 0.0), mu);
        for r in 0..m {
            for c in 0..m {
                assert!((a[r * m + c] - a[c * m + r]).norm() < 1e-14);
            }
        }
        let field = [0.3, -1.1, 2.0];
        for r in 0..m {
            let s: C = (0..m).map(|c| a[r * m + c] * field[c % 3]).sum();
            assert!(s.norm() < 1e-13, "{s}");
        }
        let mut b = vec![C::new(0.0, 0.0); m * m];
        let (kappa, omega, eps) = (C::new(1.0, 1.0), 2.0, C::new(2.25, 0.0));
        curl_curl_point(&mut b, nd, basis, db, 0.5, kappa, omega, eps, C::new(0.0, 0.0));
        for p in 0..nd {
            for q in 0..nd {
                for (j, i) in [(0, 0), (1, 1), (2, 2), (0, 1), (2, 0)] {
                    let want = if i == j { -(kappa * 0.5 * (omega * omega) * eps * basis[q] * basis[p]) } else { C::new(0.0, 0.0) };
                    assert_eq!(b[(3 * p + j) * m + 3 * q + i], want);
                }
            }
        }
    }

    /// `(Basis(p) e_j x n) . (Basis(q) e_i x n) = Basis(p) Basis(q)
    /// (delta_ij - n_i n_j)` for a unit normal.
    #[test]
    fn the_curl_curl_boundary_term_is_the_tangential_mass() {
        let n = {
            let v = [1.0f64, 2.0, -2.0];
            let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            [v[0] / l, v[1] / l, v[2] / l]
        };
        let basis = [0.2, 0.5, 0.3];
        let (b, mu, w) = (C::new(0.0, 2.9), C::new(1.0, 0.0), 0.25);
        let mut a = vec![C::new(0.0, 0.0); 81];
        curl_curl_bc_point(&mut a, 3, &basis, n, w, mu, b);
        for p in 0..3 {
            for q in 0..3 {
                for j in 0..3 {
                    for i in 0..3 {
                        let d = if i == j { 1.0 } else { 0.0 };
                        let want = -(mu * b) * (basis[p] * basis[q] * (d - n[i] * n[j])) * w;
                        assert!((a[(3 * p + j) * 9 + 3 * q + i] - want).norm() < 1e-14);
                    }
                }
            }
        }
    }
}
