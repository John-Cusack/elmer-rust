//! `MagnetoDynamics2DHarmonic` (MagnetoDynamics2D.F90:1723): the
//! time-harmonic equation for the out-of-plane (or azimuthal, in axial
//! symmetry) magnetic vector potential on nodal elements,
//!
//! ```text
//!   -div(nu grad A) + i omega sigma A = J      (+ A/r terms in axial symmetry)
//! ```
//!
//! assembled through `elmer-solver`'s [`SolverCtx`] as an interleaved
//! complex system (`Potential[Potential re:1 Potential im:1]`, `Linear
//! System Complex`). Ported: `LocalMatrix` for linear isotropic materials
//! (reluctivity from `Relative Permeability`, `Permeability` or
//! `Reluctivity`, inverted as `Get2x2CMPLXTensorInverse` does), conductivity,
//! current density and magnetization loads; `LocalMatrixBC` (air gap,
//! surface current) and `LocalMatrixSkinBC`; Dirichlet conditions on the
//! two components by name; `SetMagneticFluxDensityBC` (a `Magnetic Flux
//! Density` BC fixes `A = y Bx - x By` at its nodes, before the
//! components' own values); a diagonal reluctivity tensor (`Relative
//! Permeability(2)`, say) through `GetCMPLXTensor`; `LocalMatrixInfinityBC`
//! on linear boundary lines; coil bodies (a stranded coil drops the `i
//! omega sigma` term; the circuit couplings come from
//! `crate::circuits` as the slot's `AddMatrix`); the London term
//! `(a/LondonLambda, a')`; the stranded homogenization model (the
//! component's complex `nu 11`, `nu 22`); the body-force Dirichlet
//! values; `CalculateLumpedHarmonic` (potentials, air gap torque, inertial
//! moment as `res:` values). Refused: H-B curves, velocities,
//! electrodynamics, foil in-plane proximity, full reluctivity
//! tensors, imaginary material values and transient restarts.

use std::sync::Arc;

use elmer_core::{BasisEval, ElemId, ElementType, FieldKind, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::sim::node_order_perm;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, Variable};
use num_complex::Complex64;

const CALLER: &str = "MagnetoDynamics2DHarmonic";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("MagnetoDynamics2D", "MagnetoDynamics2DHarmonic");

/// The component names of the default variable
/// (`MagnetoDynamics2DHarmonic_Init`).
const COMPONENTS: [&str; 2] = ["potential re", "potential im"];

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(MagnetoDynamics2DHarmonic::default()))
}

/// Whether `params` runs `MagnetoDynamics2DHarmonic`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

/// What `MagnetoDynamics2DHarmonic_Init0` and `_Init` (MagnetoDynamics2D.F90:
/// 1674-1715) give the section before the mesh and the variables are made:
/// `Variable Dofs = 2` for a `Variable` without its own components, and
/// `Apply Mortar BCs = True` unless given. The default variable and `Linear
/// System Complex` come from [`Solver::init`].
pub fn init_section(p: &mut ParamMap) {
    if p.string("variable").is_some_and(|v| !v.contains('[')) {
        p.insert("Variable Dofs", Value::Integer(vec![2]));
    }
    if p.get("apply mortar bcs").is_none() {
        p.insert("Apply Mortar BCs", Value::Logical(true));
    }
}

#[derive(Default)]
pub struct MagnetoDynamics2DHarmonic {
    /// `CalculateLumpedHarmonic`'s `SAVE`d state: `Visited`, the elements
    /// of the torque integral and the air gap correction `Ctorq`.
    visited: bool,
    torque_elem: Vec<bool>,
    ctorq: f64,
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

fn slot_index(ctx: &SolverCtx<'_>) -> usize {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().position(|s| s.id == id).expect("the running solver has a slot")
}

fn has_prefix(p: &ParamMap, prefix: &str) -> bool {
    let prefix = elmer_core::normalize_key(prefix);
    p.0.keys().any(|k| k.starts_with(&prefix))
}

fn check_supported(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let p = ctx.params();
    for k in ["electrodynamics model", "transient restart"] {
        if p.logical(k) == Some(true) {
            return Err(unsupported(format!("solver option '{k}'")));
        }
    }
    let m = &ctx.sim.model;
    for mat in &m.materials {
        for k in ["h-b curve", "permittivity"] {
            if mat.get(k).is_some() {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
        if mat.0.keys().any(|k| k.ends_with(" im")) {
            return Err(unsupported("imaginary material values"));
        }
    }
    for bf in &m.body_forces {
        for k in ["lorentz velocity", "angular velocity"] {
            if has_prefix(bf, k) {
                return Err(unsupported(format!("body force '{k}'")));
            }
        }
    }
    Ok(())
}

/// What `CalculateLumpedTransient` and `CalculateLumpedHarmonic` take the
/// air gap torque over: `R Inner`/`R Outer` of a body (`ListGetCRealAnyBody`),
/// or the elements at the Simulation's `Rotor Radius`.
pub(crate) struct TorqueRange {
    inner: f64,
    outer: f64,
    /// `rmean` and `rdiff`.
    pub(crate) mean: f64,
    pub(crate) width: f64,
    have_range: bool,
}

/// The torque's range, `None` without a torque (MagnetoDynamics2D.F90:
/// 492-504, 1937-1956). `Rotor Radius` is reduced by its maximum
/// (`ParallelReduction(rmean, 2)`), since a rotational projector sets it only
/// on the partitions that have a part of the interface; the transient
/// routine has no such reduction, and its partitions would disagree on the
/// sums that follow.
pub(crate) fn torque_range(ctx: &SolverCtx<'_>, caller: &str) -> Result<Option<TorqueRange>, SolverError> {
    let any_body = |k: &str| -> Result<Option<f64>, SolverError> {
        for b in &ctx.sim.model.bodies {
            if let Some(v) = ctx.creal(b, k)? {
                return Ok(Some(v));
            }
        }
        Ok(None)
    };
    if let Some(inner) = any_body("r inner")? {
        let outer = any_body("r outer")?
            .ok_or_else(|| SolverError::fatal(caller, "Requested property > r outer < not found in any body"))?;
        return Ok(Some(TorqueRange { inner, outer, mean: (inner + outer) / 2.0, width: outer - inner, have_range: true }));
    }
    let own = ctx.creal(ctx.simulation_params(), "rotor radius")?;
    let mut r = [own.unwrap_or(0.0)];
    ctx.comm.max_f64(&mut r);
    if own.is_none() && r[0] <= f64::EPSILON {
        return Ok(None);
    }
    let mean = r[0];
    let width = ctx.creal(ctx.simulation_params(), "rotor air gap width")?.unwrap_or(1.0e-3 * mean);
    Ok(Some(TorqueRange { inner: 0.0, outer: 0.0, mean, width, have_range: false }))
}

/// `Rotor Periods`, the largest of the partitions' (`ParallelReduction(i,
/// 2)`, MagnetoDynamics2D.F90:749-750, 2171-2172).
pub(crate) fn rotor_periods(ctx: &SolverCtx<'_>) -> i32 {
    let mut p = [f64::from(ctx.sim.model.simulation.integer("rotor periods").unwrap_or(0))];
    ctx.comm.max_f64(&mut p);
    p[0] as i32
}

impl TorqueRange {
    /// `TorqueElem` of an element with these nodes: its centre within the
    /// range (Arkkio), or any node at the rotor radius.
    pub(crate) fn takes(&self, xyz: &[[f64; 3]]) -> bool {
        if self.have_range {
            let n = xyz.len() as f64;
            let x = xyz.iter().map(|c| c[0]).sum::<f64>() / n;
            let y = xyz.iter().map(|c| c[1]).sum::<f64>() / n;
            let r = (x * x + y * y).sqrt();
            r >= self.inner && r <= self.outer
        } else {
            xyz.iter().any(|c| ((c[0] * c[0] + c[1] * c[1]).sqrt() - self.mean).abs() < self.width / 2.0)
        }
    }
}

/// `GetLocalSolution` (DefUtils.F90:588): component `k` of `var` at the
/// element's nodes, of the previous step `back` (`tStep = -back`; the current
/// values where that many are not kept), a flipped node's value negated while
/// the variable's solver has `PeriodicFlipActive`.
pub(crate) fn local_solution(ctx: &SolverCtx<'_>, var: elmer_solver::VarId, e: ElemId, k: usize, back: usize) -> Vec<f64> {
    let v = ctx.sim.vars.by_id(var);
    let values = match back {
        0 => &v.values,
        b => v.prev_values.get(b - 1).unwrap_or(&v.values),
    };
    let flip = ctx.sim.slots.iter().position(|s| s.variable == Some(var)).is_some_and(|ix| ctx.sim.slot_flip_active(ix));
    let map = if flip { ctx.sim.backends.conforming.as_ref() } else { None };
    ctx.mesh
        .element(e)
        .nodes
        .iter()
        .map(|&n| {
            let x = v.slot(n).map_or(0.0, |s| values[s * v.dofs + k]);
            if map.is_some_and(|m| m.flipped(n)) { -x } else { x }
        })
        .collect()
}

/// `LocalMatrix`'s coil branch (MagnetoDynamics2D.F90:2279-2332): whether
/// the element is in a stranded coil (`GetComponentParams`, a `Coil Type`
/// of the component its body names), and `LondonEquations`, which starts
/// `.TRUE.` and a massive coil replaces with its component's `London
/// Equations` (GetLogical: `.FALSE.` when absent), and the
/// `foilthickness` (`Coil Thickness / Number Of Turns`) of a foil winding
/// with `Foil In Plane Proximity`.
fn stranded_coil(ctx: &SolverCtx<'_>, e: ElemId) -> Result<(bool, bool, Option<f64>), SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok((false, true, None)) };
    let Some(k) = bp.body.integer("component") else { return Ok((false, true, None)) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok((false, true, None)) };
    let Some(coil) = cp.string("coil type") else { return Ok((false, true, None)) };
    match elmer_core::normalize_key(coil).as_str() {
        "stranded" => Ok((true, true, None)),
        "massive" => Ok((false, cp.logical("london equations") == Some(true), None)),
        "foil winding" => {
            if cp.logical("foil in plane proximity") != Some(true) {
                return Ok((false, true, None));
            }
            let thickness = ctx
                .creal(cp, "coil thickness")?
                .ok_or_else(|| SolverError::fatal("LocalMatrix", "Coil Thickness not found!"))?;
            let turns = ctx
                .creal(cp, "number of turns")?
                .ok_or_else(|| SolverError::fatal("LocalMatrix", "Number of Turns not found!"))?;
            Ok((false, true, Some(thickness / turns)))
        }
        other => {
            ctx.info(CALLER, &format!("Coil Type: {other}"), 4);
            Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen 3!"))
        }
    }
}

/// `StrandedHomogenization` of a stranded coil (MagnetoDynamics2D.F90:
/// 2298-2311): the component's `nu 11` + i `nu 11 im` and `nu 22` + i `nu
/// 22 im` at the element's nodes, which replace `GetReluctivity`.
#[allow(clippy::type_complexity)]
fn homogenization_nu(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<(Vec<Complex64>, Vec<Complex64>)>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    let Some(k) = bp.body.integer("component") else { return Ok(None) };
    let Some(cp) = ctx.sim.model.components.get((k as usize).wrapping_sub(1)) else { return Ok(None) };
    let Some(coil) = cp.string("coil type") else { return Ok(None) };
    if elmer_core::normalize_key(coil) != "stranded" || cp.logical("homogenization model") != Some(true) {
        return Ok(None);
    }
    let n = ctx.mesh.element(e).nodes.len();
    let mut nu = Vec::with_capacity(2);
    for key in ["nu 11", "nu 22"] {
        let re = ctx.real_at_nodes(cp, key, e)?;
        let imv = ctx.real_at_nodes(cp, &format!("{key} im"), e)?;
        if re.is_none() && imv.is_none() {
            return Err(SolverError::fatal("LocalMatrix", format!("Homogenization Model {key} not found!")));
        }
        let re = re.unwrap_or_else(|| vec![0.0; n]);
        let imv = imv.unwrap_or_else(|| vec![0.0; n]);
        nu.push((0..n).map(|j| Complex64::new(re[j], imv[j])).collect::<Vec<_>>());
    }
    let nu22 = nu.pop().expect("nu 22");
    let nu11 = nu.pop().expect("nu 11");
    Ok(Some((nu11, nu22)))
}

/// `GetAngularFrequency(UElement=Element)`: `Frequency` (times 2 pi) or
/// `Angular Frequency` from the element's equation, material, then the
/// simulation and the solver section (Lists.F90:10543).
fn angular_frequency(ctx: &SolverCtx<'_>, e: ElemId) -> Result<f64, SolverError> {
    let bp = ctx.body_params(e);
    let lists = [
        bp.and_then(|b| b.equation),
        bp.and_then(|b| b.material),
        Some(ctx.simulation_params()),
        Some(ctx.params()),
    ];
    for p in lists.into_iter().flatten() {
        if let Some(f) = ctx.creal(p, "frequency")? {
            return Ok(2.0 * std::f64::consts::PI * f);
        }
        if let Some(w) = ctx.creal(p, "angular frequency")? {
            return Ok(w);
        }
    }
    Err(SolverError::fatal(CALLER, "Harmonic solution requires frequency!"))
}

/// `GetAngularFrequency()` without an element (`ListGetAngularFrequency`,
/// Lists.F90:10543-10641): `Frequency` (times 2 pi) or `Angular Frequency`
/// from the simulation, the solver section, then the equation and the
/// material of the solver's first active element; `None` when none has it
/// (Elmer warns and goes on with zero).
pub(crate) fn solver_angular_frequency(ctx: &SolverCtx<'_>) -> Result<Option<f64>, SolverError> {
    let first = ctx.active_elements().next().and_then(|e| ctx.body_params(e));
    let lists = [
        Some(ctx.simulation_params()),
        Some(ctx.params()),
        first.and_then(|b| b.equation),
        first.and_then(|b| b.material),
    ];
    for p in lists.into_iter().flatten() {
        if let Some(f) = ctx.creal(p, "frequency")? {
            return Ok(Some(2.0 * std::f64::consts::PI * f));
        }
        if let Some(w) = ctx.creal(p, "angular frequency")? {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

/// [`reluctivity`] as MagnetoDynamics2DHarmonic's `GetReluctivity` reads
/// it: through `GetCMPLXTensor` (MagnetoDynamicsUtils.F90), whose
/// `CMPLX(REAL(TRe), TIm, KIND=dp)` takes the real part through a
/// default-kind `REAL`, i.e. rounded to single precision.
pub(crate) fn harmonic_reluctivity(ctx: &SolverCtx<'_>, material: &ParamMap, e: ElemId, mu0: f64) -> Result<Vec<f64>, SolverError> {
    let single = |v: Vec<f64>| -> Vec<f64> { v.into_iter().map(|x| f64::from(x as f32)).collect() };
    let inv = |a: f64| {
        let det = a * a - 0.0 * 0.0;
        1.0 / det * a
    };
    if let Some(mr) = ctx.real_at_nodes(material, "relative permeability", e)? {
        return Ok(single(mr).iter().map(|m| inv(mu0 * m)).collect());
    }
    if let Some(mu) = ctx.real_at_nodes(material, "permeability", e)? {
        return Ok(single(mu).iter().map(|&m| inv(m)).collect());
    }
    if let Some(nu) = ctx.real_at_nodes(material, "reluctivity", e)? {
        return Ok(single(nu));
    }
    Err(SolverError::fatal(
        "GetReluctivity",
        "Could not get either > Reluctivity > or > Relative Permeability < !",
    ))
}

/// `GetReluctivity` (MagnetoDynamics2DHarmonic, MagnetoDynamics2D.F90:2790)
/// when the keyword it finds first (`Relative Permeability`, else
/// `Permeability`, else `Reluctivity`) is a two-vector, which
/// `GetCMPLXTensor` puts on the diagonal (its real part rounded to single
/// precision, as [`harmonic_reluctivity`]); the permeabilities are then
/// inverted as `Get2x2CMPLXTensorInverse` does, `1/det * a22` and `1/det *
/// a11` with `det = a11 a22 - a12 a21`. Returns the 2x2 tensor per node, or
/// `None` when the keyword is a scalar. A full tensor is refused.
pub(crate) fn harmonic_reluctivity_tensor(
    ctx: &SolverCtx<'_>,
    material: &ParamMap,
    e: ElemId,
    mu0: f64,
) -> Result<Option<Vec<[[f64; 2]; 2]>>, SolverError> {
    let Some(key) = ["relative permeability", "permeability", "reluctivity"].into_iter().find(|k| material.get(k).is_some())
    else {
        return Ok(None);
    };
    if !matches!(material.get(key), Some(Value::Real { rows, cols, .. }) if rows * cols > 1) {
        return Ok(None);
    }
    let Some((rows, cols, vals)) = ctx.real_array_at_nodes(material, key, e)? else {
        return Ok(None);
    };
    if rows != 2 || cols != 1 {
        return Err(unsupported(format!("a {rows}x{cols} '{key}' tensor (only a diagonal two-vector is ported)")));
    }
    let n = ctx.mesh.element(e).nodes.len();
    Ok(Some((0..n).map(|j| diagonal_reluctivity(key, [vals[j * rows], vals[j * rows + 1]], mu0)).collect()))
}

/// One node of [`harmonic_reluctivity_tensor`]: the diagonal `d` of `key`
/// (rounded to single precision) as the reluctivity tensor.
fn diagonal_reluctivity(key: &str, d: [f64; 2], mu0: f64) -> [[f64; 2]; 2] {
    let d = d.map(|x| f64::from(x as f32));
    if key == "reluctivity" {
        return [[d[0], 0.0], [0.0, d[1]]];
    }
    let scale = if key == "relative permeability" { mu0 } else { 1.0 };
    let (a11, a22) = (scale * d[0], scale * d[1]);
    let det = a11 * a22 - 0.0 * 0.0;
    [[1.0 / det * a22, 0.0], [0.0, 1.0 / det * a11]]
}

/// `GetReluctivity` (MagnetoDynamics2D.F90:2790) for an isotropic scalar:
/// `Get2x2CMPLXTensorInverse` of `mu0 mu_r` (or `Permeability`) on the
/// diagonal, else `Reluctivity`. Returns the diagonal entry per node.
pub(crate) fn reluctivity(ctx: &SolverCtx<'_>, material: &ParamMap, e: ElemId, mu0: f64) -> Result<Vec<f64>, SolverError> {
    let inv = |a: f64| {
        // det = a*d - b*c with b = c = 0, then 1/det * d.
        let det = a * a - 0.0 * 0.0;
        1.0 / det * a
    };
    if let Some(mr) = ctx.real_at_nodes(material, "relative permeability", e)? {
        return Ok(mr.iter().map(|m| inv(mu0 * m)).collect());
    }
    if let Some(mu) = ctx.real_at_nodes(material, "permeability", e)? {
        return Ok(mu.iter().map(|&m| inv(m)).collect());
    }
    if let Some(nu) = ctx.real_at_nodes(material, "reluctivity", e)? {
        return Ok(nu);
    }
    Err(SolverError::fatal(
        "GetReluctivity",
        "Could not get either > Reluctivity > or > Relative Permeability < !",
    ))
}

pub(crate) fn interp(basis: &[f64], v: &[f64]) -> f64 {
    let mut s = 0.0;
    for (b, x) in basis.iter().zip(v) {
        s += b * x;
    }
    s
}

/// Complex `nd x nd` matrix and vector into Elmer's interleaved real local
/// system (`(2p, 2q) = re`, `(2p, 2q+1) = -im`, `(2p+1, 2q) = im`,
/// `(2p+1, 2q+1) = re`).
pub(crate) fn interleave(stiff: &[Complex64], force: &[Complex64], nd: usize, out: &mut LocalSystem) {
    let n = 2 * nd;
    *out = LocalSystem::zeros(n);
    for p in 0..nd {
        for q in 0..nd {
            let z = stiff[p * nd + q];
            out.stiff[(2 * p) * n + 2 * q] = z.re;
            out.stiff[(2 * p) * n + 2 * q + 1] = -z.im;
            out.stiff[(2 * p + 1) * n + 2 * q] = z.im;
            out.stiff[(2 * p + 1) * n + 2 * q + 1] = z.re;
        }
        out.force[2 * p] = force[p].re;
        out.force[2 * p + 1] = force[p].im;
    }
}

pub(crate) struct Point {
    pub(crate) s_detj: f64,
    /// `IP % s(t)` and `detJ` (times `x` in axial symmetry) apart, for the
    /// products that take them in another order.
    pub(crate) s: f64,
    pub(crate) det_j: f64,
    pub(crate) basis: Vec<f64>,
    pub(crate) dbasis: Vec<[f64; 3]>,
    pub(crate) x: f64,
}

/// The Gauss points of `GaussPoints(Element)` with `ElementInfo` and the
/// axisymmetric `detJ * x`.
pub(crate) fn points(etype: ElementType, xyz: &[[f64; 3]], axi: bool) -> Result<Vec<Point>, SolverError> {
    let def = elmer_fe::element_type(etype.0).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let n = xyz.len();
    let mut status = MetricStatus::default();
    let mut out = Vec::with_capacity(rule.len());
    for t in 0..rule.len() {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, xyz, [rule.u[t], rule.v[t], rule.w[t]], 2, &mut status, &mut be)
            .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        let mut det_j = be.det_j;
        let mut x = 0.0;
        if axi {
            x = interp(&be.basis[..n], &xyz.iter().map(|c| c[0]).collect::<Vec<_>>());
            det_j *= x;
        }
        out.push(Point {
            s_detj: rule.s[t] * det_j,
            s: rule.s[t],
            det_j,
            basis: be.basis,
            dbasis: be.dbasis_dx,
            x,
        });
    }
    Ok(out)
}

/// Nodal coefficients of one bulk element.
struct Bulk {
    nu: Vec<f64>,
    /// A diagonal reluctivity tensor per node, which replaces `nu`.
    nu_tensor: Option<Vec<[[f64; 2]; 2]>>,
    sigma: Vec<f64>,
    m1: Vec<f64>,
    m2: Vec<f64>,
    load: Vec<f64>,
    omega: f64,
    /// A stranded coil element: no `i omega sigma` term.
    stranded: bool,
    /// `London Lambda` per node where `LondonEquations` holds.
    london: Option<Vec<f64>>,
    /// The complex `nu 11` and `nu 22` of a stranded homogenization model.
    homogenization: Option<(Vec<Complex64>, Vec<Complex64>)>,
    /// `foilthickness` of a foil winding with `Foil In Plane Proximity`.
    proximity: Option<f64>,
}

/// `LocalMatrix` (MagnetoDynamics2D.F90:2230), linear isotropic case.
fn bulk_local(etype: ElementType, xyz: &[[f64; 3]], axi: bool, c: &Bulk) -> Result<(Vec<Complex64>, Vec<Complex64>), SolverError> {
    let nd = xyz.len();
    let mut stiff = vec![Complex64::new(0.0, 0.0); nd * nd];
    let mut force = vec![Complex64::new(0.0, 0.0); nd];
    let im = Complex64::new(0.0, 1.0);
    for pt in points(etype, xyz, axi)? {
        let (b, db, x) = (&pt.basis[..nd], &pt.dbasis[..nd], pt.x);
        let load = interp(b, &c.load);
        let nu = interp(b, &c.nu);
        let sigma = interp(b, &c.sigma);
        let m = [interp(b, &c.m1), interp(b, &c.m2)];
        // i omega sigma <A, v>: IP%s*detJ*im*omega*C_ip*Basis(q)*Basis(p).
        if !c.stranded {
            let w = pt.s_detj * im * c.omega * sigma;
            for p in 0..nd {
                for q in 0..nd {
                    stiff[p * nd + q] += w * b[q] * b[p];
                }
            }
        }
        if let Some(l) = &c.london {
            // (LondonLambda a, a'): IP%s*detJ/LondonLambda_ip*Basis(q)*Basis(p).
            let l_ip = interp(b, l);
            for p in 0..nd {
                for q in 0..nd {
                    stiff[p * nd + q] += pt.s_detj / l_ip * b[q] * b[p];
                }
            }
        }
        // Bt = curl of the basis (with the 1/r term), Ht = nu Bt.
        let bt: Vec<[f64; 2]> = (0..nd)
            .map(|p| {
                let mut v = [-db[p][1], db[p][0]];
                if axi {
                    v[1] += b[p] / x;
                }
                v
            })
            .collect();
        if let Some((n11, n22)) = &c.homogenization {
            // nu_tensor(1,1) = CMPLX(SUM(Basis*nu_11), SUM(Basis*nuim_11)),
            // nu_tensor(2,2) likewise, Ht(p,:) = MATMUL(nu_tensor, Bt(p,:)).
            let interp_c = |v: &[Complex64]| {
                let re: Vec<f64> = v.iter().map(|z| z.re).collect();
                let imv: Vec<f64> = v.iter().map(|z| z.im).collect();
                Complex64::new(interp(b, &re), interp(b, &imv))
            };
            let (t11, t22) = (interp_c(n11), interp_c(n22));
            let zero = Complex64::new(0.0, 0.0);
            for p in 0..nd {
                let ht = [t11 * bt[p][0] + zero * bt[p][1], zero * bt[p][0] + t22 * bt[p][1]];
                for q in 0..nd {
                    let k = ht[0] * bt[q][0] + ht[1] * bt[q][1];
                    stiff[p * nd + q] += pt.s_detj * k;
                }
            }
        } else if let Some(ft) = c.proximity {
            // The in-plane proximity reluctivity (MagnetoDynamics2D.F90:
            // 2464-2473): FR added to nu_tensor(1,1) and (2,2) less 1/mu0,
            // in complex arithmetic with the complex C_ip.
            let mut t = [[Complex64::new(0.0, 0.0); 2]; 2];
            match &c.nu_tensor {
                Some(r) => {
                    for (i, ti) in t.iter_mut().enumerate() {
                        for (j, tij) in ti.iter_mut().enumerate() {
                            let comp: Vec<f64> = r.iter().map(|m| m[i][j]).collect();
                            *tij = Complex64::new(interp(b, &comp), 0.0);
                        }
                    }
                }
                None => {
                    t[0][0] = Complex64::new(nu, 0.0);
                    t[1][1] = Complex64::new(nu, 0.0);
                }
            }
            let mu0 = 4.0e-7 * std::f64::consts::PI;
            let c_ip = Complex64::new(sigma, 0.0);
            let skindepth = elmer_itermethods::IterScalar::fortran_div(Complex64::new(2.0, 0.0), c_ip * c.omega * mu0).sqrt().re;
            let one_im = Complex64::new(1.0, 1.0);
            let mut fr = c_ip * ft * skindepth * c.omega * one_im / 8.0;
            let arg = im * one_im * ft / skindepth;
            fr = fr * (-im) * arg.sin();
            let den = (-im * (arg / 2.0).sin()).powc(Complex64::new(2.0, 0.0));
            fr = elmer_itermethods::IterScalar::fortran_div(fr, den);
            t[0][0] = t[0][0] + fr - 1.0 / mu0;
            t[1][1] = t[1][1] + fr - 1.0 / mu0;
            for p in 0..nd {
                let ht = [t[0][0] * bt[p][0] + t[0][1] * bt[p][1], t[1][0] * bt[p][0] + t[1][1] * bt[p][1]];
                for q in 0..nd {
                    let k = ht[0] * bt[q][0] + ht[1] * bt[q][1];
                    stiff[p * nd + q] += pt.s_detj * k;
                }
            }
        } else if let Some(r) = &c.nu_tensor {
            // nu_tensor(p,q) = SUM(Basis * R(p,q,:)), Ht(p,:) = MATMUL(nu_tensor, Bt(p,:)).
            let mut t = [[0.0f64; 2]; 2];
            for (i, ti) in t.iter_mut().enumerate() {
                for (j, tij) in ti.iter_mut().enumerate() {
                    let comp: Vec<f64> = r.iter().map(|m| m[i][j]).collect();
                    *tij = interp(b, &comp);
                }
            }
            for p in 0..nd {
                let ht = [t[0][0] * bt[p][0] + t[0][1] * bt[p][1], t[1][0] * bt[p][0] + t[1][1] * bt[p][1]];
                for q in 0..nd {
                    let k = ht[0] * bt[q][0] + ht[1] * bt[q][1];
                    stiff[p * nd + q] += Complex64::new(pt.s_detj * k, 0.0);
                }
            }
        } else {
            for p in 0..nd {
                let ht = [nu * bt[p][0], nu * bt[p][1]];
                for q in 0..nd {
                    let k = ht[0] * bt[q][0] + ht[1] * bt[q][1];
                    stiff[p * nd + q] += Complex64::new(pt.s_detj * k, 0.0);
                }
            }
        }
        for p in 0..nd {
            let f = if axi {
                load * b[p] - m[0] * db[p][1] + m[1] * (db[p][0] + b[p] / x)
            } else {
                load * b[p] + m[0] * db[p][1] - m[1] * db[p][0]
            };
            force[p] += pt.s_detj * f;
        }
    }
    Ok((stiff, force))
}

impl Solver for MagnetoDynamics2DHarmonic {
    /// `MagnetoDynamics2DHarmonic_Init0/_Init`: a complex two-component
    /// variable, `Potential[Potential re:1 Potential im:1]` unless the
    /// section names one, and `Linear System Complex`.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let ix = slot_index(ctx);
        if ctx.sim.slots[ix].variable.is_none() {
            let mesh = ctx.mesh;
            let sim = &mut *ctx.sim;
            let slot = &sim.slots[ix];
            let perm = match &sim.backends.assembly {
                Some(b) => b.build_perm_for(mesh, &slot.active, &slot.params)?,
                None => node_order_perm(mesh, &slot.active),
            };
            let perm: Arc<[u32]> = perm.perm.into();
            let n = perm.iter().filter(|&&s| s != NO_DOF).count();
            let v = Variable::new("potential", FieldKind::Nodal, 2, Some(perm.clone()), vec![0.0; 2 * n]);
            let comps: Vec<String> = COMPONENTS.iter().map(|s| s.to_string()).collect();
            let id = sim.vars.add_with_components(v, &comps)?;
            let slot = &mut sim.slots[ix];
            slot.variable = Some(id);
            slot.perm = Some(perm);
        } else if ctx.primary().is_some_and(|v| v.dofs != 2) {
            return Err(SolverError::fatal(
                CALLER,
                "Variable is not properly defined for time harmonic solver, use Potential[Potential re:1 Potential im:1]",
            ));
        }
        let params = &mut ctx.sim.slots[ix].params;
        if params.get("linear system complex").is_none() {
            params.insert("Linear System Complex", Value::Logical(true));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        // `TransientSolverInd` (MagnetoDynamics2D.F90:1775-1796, 1890): with
        // another solver of the module the `harmonic:` keywords stand for
        // the plain ones during the visit.
        let other = ctx.sim.model.solvers.iter().position(shares_the_module);
        let Some(i) = other else { return self.run(ctx, transient) };
        ctx.info(CALLER, &format!("Transient solver index found: {}", i + 1), 8);
        let saved = ctx.sim.push_namespace("harmonic:", ctx.log);
        let done = self.run(ctx, transient);
        ctx.sim.pop_namespace(saved);
        done
    }
}

/// Whether `Procedure` names `MagnetoDynamics2D` but not
/// `MagnetoDynamics2DHarmonic` (`INDEX` over the whole value, so any other
/// routine of the module counts, bSolver too).
fn shares_the_module(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p).is_some_and(|(l, e)| {
        let has = |name: &str| l.contains(name) || e.contains(name);
        has("MagnetoDynamics2D") && !has("MagnetoDynamics2DHarmonic")
    })
}

impl MagnetoDynamics2DHarmonic {
    fn run(&mut self, ctx: &mut SolverCtx<'_>, transient: bool) -> Result<(), SolverError> {
        if transient {
            return Err(unsupported("a transient simulation"));
        }
        ctx.info(CALLER, "------------------------------------------------", 4);
        ctx.info(CALLER, "Solving equation for magnetic vector potential", 4);
        ctx.info(CALLER, "------------------------------------------------", 4);
        check_supported(ctx)?;
        let axi = match ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key) {
            None => false,
            Some(s) if s == "cartesian" || s == "cartesian 2d" => false,
            Some(s) if s == "axi symmetric" || s == "cylindric symmetric" => true,
            Some(s) => return Err(unsupported(format!("Coordinate System = {s}"))),
        };
        if ctx.mesh.dim() != 2 {
            return Err(unsupported("a mesh that is not 2D"));
        }
        let mu0 = ctx.constants().real("permeability of vacuum").unwrap_or(std::f64::consts::PI * 4.0e-7);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let maxiter = ctx.params().integer("nonlinear system max iterations").map_or(1, |n| n.max(1));
        // `Omega = GetAngularFrequency()` (:1798), which LocalMatrixSkinBC
        // takes; LocalMatrix has one of its own per element.
        let solver_omega = solver_angular_frequency(ctx)?;
        let mut local = LocalSystem::zeros(0);
        let mut dofs = Vec::new();
        // The `Pre Solvers` (the circuit solver bound to this one, say).
        ctx.default_start()?;
        for _ in 0..maxiter {
            ctx.default_initialize()?;
            for &e in &elems {
                let el = ctx.mesh.element(e);
                let etype = el.etype;
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                let n = xyz.len();
                let bp = ctx
                    .body_params(e)
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let (material, body_force) = (
                    bp.material
                        .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?,
                    bp.body_force,
                );
                let omega = angular_frequency(ctx, e)?;
                let zero = || vec![0.0; n];
                let at = |p: Option<&ParamMap>, k: &str| -> Result<Vec<f64>, SolverError> {
                    Ok(match p {
                        Some(p) => ctx.real_at_nodes(p, k, e)?.unwrap_or_else(zero),
                        None => zero(),
                    })
                };
                let (stranded, london_eq, proximity) = stranded_coil(ctx, e)?;
                let homogenization = homogenization_nu(ctx, e)?;
                // GetReluctivity is skipped under the homogenization model.
                let nu_tensor = match homogenization {
                    Some(_) => None,
                    None => harmonic_reluctivity_tensor(ctx, material, e, mu0)?,
                };
                // IF (LondonEquations) LondonLambda(:) = GetReal(Material,
                // 'London Lambda', LondonEquations, Element).
                let london = if london_eq && material.get("london lambda").is_some() {
                    Some(at(Some(material), "london lambda")?)
                } else {
                    None
                };
                let c = Bulk {
                    nu: match (&nu_tensor, &homogenization) {
                        (None, None) => harmonic_reluctivity(ctx, material, e, mu0)?,
                        _ => vec![0.0; n],
                    },
                    nu_tensor,
                    sigma: at(Some(material), "electric conductivity")?,
                    m1: at(Some(material), "magnetization 1")?,
                    m2: at(Some(material), "magnetization 2")?,
                    load: at(body_force, "current density")?,
                    omega,
                    stranded,
                    london,
                    homogenization,
                    proximity,
                };
                if body_force.is_some_and(|b| b.get("current density im").is_some()) {
                    return Err(unsupported("Current Density im"));
                }
                let (s, f) = bulk_local(etype, &xyz, axi, &c)?;
                interleave(&s, &f, n, &mut local);
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            for &e in &bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let Some(bc) = ctx.bc_params(e) else { continue };
                let el = ctx.mesh.element(e);
                let etype = el.etype;
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                let nd = xyz.len();
                let mut stiff = vec![Complex64::new(0.0, 0.0); nd * nd];
                let mut force = vec![Complex64::new(0.0, 0.0); nd];
                if bc.logical("infinity bc") == Some(true) {
                    // LocalMatrixInfinityBC (:2544).
                    let nb = ctx.mesh.n_bulk();
                    let Some(parent) = el.parents.iter().flatten().find(|p| (p.0 as usize) < nb).copied() else { continue };
                    if etype != ElementType(202) {
                        return Err(unsupported(format!("Infinity BC on element type {}", etype.0)));
                    }
                    let pmat = ctx
                        .body_params(parent)
                        .and_then(|b| b.material)
                        .ok_or_else(|| SolverError::fatal(CALLER, "Infinity BC parent without a material"))?;
                    // GetReluctivity(Material, R, n, Parent): R(1,1,:) at
                    // the first n of the parent's nodes, its real part.
                    let r: Vec<f64> = match harmonic_reluctivity_tensor(ctx, pmat, parent, mu0)? {
                        Some(t) => t.iter().map(|m| m[0][0]).collect(),
                        None => harmonic_reluctivity(ctx, pmat, parent, mu0)?,
                    };
                    let pxyz: Vec<[f64; 3]> = ctx.mesh.element(parent).nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                    let normal = crate::mgdyn2d_steady::outward_normal_line(&xyz, &pxyz);
                    for pt in points(etype, &xyz, axi)? {
                        let b = &pt.basis[..nd];
                        let mu = interp(b, &r[..nd]);
                        let coord: [f64; 3] = std::array::from_fn(|a| interp(b, &xyz.iter().map(|c| c[a]).collect::<Vec<_>>()));
                        let mut cn = 0.0;
                        let mut cc = 0.0;
                        for a in 0..3 {
                            cn += coord[a] * normal[a];
                        }
                        for c in &coord {
                            cc += c * c;
                        }
                        let inf_ip = mu * cn / cc;
                        for p in 0..nd {
                            for q in 0..nd {
                                stiff[p * nd + q] += Complex64::new(pt.s_detj * inf_ip * b[q] * b[p], 0.0);
                            }
                        }
                    }
                } else if let Some(cond) = ctx.real_at_nodes(bc, "layer electric conductivity", e)? {
                    // LocalMatrixSkinBC (:2675).
                    let omega = solver_omega
                        .ok_or_else(|| SolverError::fatal(CALLER, "Layer Electric Conductivity requires a frequency!"))?;
                    let mu = ctx.real_at_nodes(bc, "layer relative permeability", e)?.unwrap_or_else(|| vec![0.0; nd]);
                    let mu_vacuum = 4.0 * std::f64::consts::PI * 1e-7;
                    let imu = Complex64::new(0.0, 1.0);
                    for pt in points(etype, &xyz, axi)? {
                        let b = &pt.basis[..nd];
                        let mu_ip = mu_vacuum * interp(b, &mu);
                        let cond_ip = interp(b, &cond);
                        let delta = (2.0 / (cond_ip * omega * mu_ip)).sqrt();
                        let inv_zs = Complex64::new(cond_ip * delta, 0.0) / (1.0 + imu);
                        for p in 0..nd {
                            for q in 0..nd {
                                stiff[p * nd + q] += pt.s_detj * (imu * omega * inv_zs) * b[p] * b[q];
                            }
                        }
                    }
                } else {
                    // LocalMatrixBC (:2607): air gap and surface current.
                    let air_gap = bc.logical("air gap") == Some(true);
                    let sc = ctx.real_at_nodes(bc, "surface current", e)?;
                    let sc_im = ctx.real_at_nodes(bc, "surface current im", e)?;
                    if !(air_gap || sc.is_some() || sc_im.is_some()) {
                        continue;
                    }
                    let len = if air_gap {
                        ctx.real_at_nodes(bc, "air gap length", e)?
                            .ok_or_else(|| SolverError::fatal("LocalMatrixBC", "\"Air Gap Length\" not found!"))?
                    } else {
                        vec![0.0; nd]
                    };
                    let gap_mu = ctx.real_at_nodes(bc, "air gap relative permeability", e)?.unwrap_or_else(|| vec![1.0; nd]);
                    let sc = sc.unwrap_or_else(|| vec![0.0; nd]);
                    let sc_im = sc_im.unwrap_or_else(|| vec![0.0; nd]);
                    for pt in points(etype, &xyz, axi)? {
                        let (b, db) = (&pt.basis[..nd], &pt.dbasis[..nd]);
                        if air_gap {
                            let mu = 4.0 * std::f64::consts::PI * 1e-7 * interp(b, &gap_mu);
                            let l = interp(b, &len);
                            for p in 0..nd {
                                for q in 0..nd {
                                    let g = db[p][0] * db[q][0] + db[p][1] * db[q][1] + db[p][2] * db[q][2];
                                    stiff[p * nd + q] += Complex64::new(pt.s_detj * (l / mu * g), 0.0);
                                }
                            }
                        }
                        let surf = Complex64::new(interp(b, &sc), interp(b, &sc_im));
                        for p in 0..nd {
                            force[p] += pt.s_detj * surf * b[p];
                        }
                    }
                }
                interleave(&stiff, &force, nd, &mut local);
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_boundary_assembly()?;
            apply_dirichlet(ctx)?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        // MagnetoDynamics2D.F90:1853-1855.
        if !axi {
            self.calculate_lumped(ctx)?;
        }
        // The `Coordinates` exported variable, if any (:1856-1864).
        if let Some(id) = ctx.sim.vars.id("coordinates") {
            let coords: Vec<[f64; 3]> = (0..ctx.mesh.n_nodes() as u32).map(|k| ctx.mesh.coord(k)).collect();
            let v = ctx.sim.vars.by_id_mut(id);
            if v.dofs == 3 {
                if let Some(perm) = v.perm.clone() {
                    for (i, c) in coords.iter().enumerate() {
                        let s = perm[i];
                        if s != NO_DOF {
                            v.values[3 * s as usize..3 * s as usize + 3].copy_from_slice(c);
                        }
                    }
                    v.values_changed = true;
                }
            }
        }
        ctx.default_finish()?;
        Ok(())
    }

    /// `CalculateLumpedHarmonic()` (MagnetoDynamics2D.F90:1906-2224), its
    /// sums over the partitions: per body force
    /// with `Calculate Potential` its area and mean `i omega A`, the air gap
    /// torque (`R Inner`/`R Outer` of a body, or the Simulation's `Rotor
    /// Radius`, which a rotational projector sets) of the time-averaged
    /// field, and, on the first call with a torque, the inertial volume and
    /// moment of the bodies with `Calculate Inertial Moment` inside the
    /// rotor radius; stored as `res:` values of the simulation.
    fn calculate_lumped(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        use std::f64::consts::PI;
        ctx.info(CALLER, "Calculating lumped parameters", 8);
        let m = &ctx.sim.model;
        let slice_average = m.simulation.get("number of slices").is_some();
        if m.simulation.integer("number of times").unwrap_or(0) > 1 {
            return Err(unsupported("'Number Of Times' (ParallelSlicesComm)"));
        }
        let range = torque_range(ctx, CALLER)?;
        let calc_torque = range.is_some();
        let (rmean, rdiff) = range.as_ref().map_or((0.0, 0.0), |r| (r.mean, r.width));
        let calc_pot = m.body_forces.iter().any(|b| b.logical("calculate potential") == Some(true));
        let calc_inert = calc_torque && !self.visited;
        if !(calc_torque || calc_pot || calc_inert) {
            return Ok(());
        }
        let nbf = m.body_forces.len();
        let nb = ctx.mesh.n_bulk();
        let elems: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nb).collect();
        let xyz_of = |ctx: &SolverCtx<'_>, e: ElemId| -> Vec<[f64; 3]> {
            ctx.mesh.element(e).nodes.iter().map(|&k| ctx.mesh.coord(k)).collect()
        };
        if let Some(range) = range.as_ref().filter(|_| !self.visited) {
            let sel: Vec<bool> = elems.iter().map(|&e| range.takes(&xyz_of(ctx, e))).collect();
            let count = sel.iter().filter(|&&b| b).count();
            ctx.info(CALLER, &format!("Number of elements to compute torque: {count}"), 4);
            self.torque_elem = sel;
        }
        let (mut torq, mut torq_area) = (0.0f64, 0.0f64);
        let (mut ia, mut imoment) = (0.0f64, 0.0f64);
        let mut a = vec![0.0f64; nbf];
        let mut u = vec![Complex64::new(0.0, 0.0); nbf];
        let pvar = ctx.sim.slots[slot_index(ctx)]
            .variable
            .ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
        let im = Complex64::new(0.0, 1.0);
        for (i, &e) in elems.iter().enumerate() {
            let el = ctx.mesh.element(e);
            let bp = ctx.body_params(e);
            let mut bfid = None;
            if calc_pot {
                if let Some(b) = bp.as_ref().filter(|b| b.body_force.is_some_and(|bf| bf.logical("calculate potential") == Some(true))) {
                    // GetBodyForceId(Element).
                    bfid = b.body.integer("body force").map(|i| i as usize - 1);
                }
            }
            let mut this_inert = false;
            let mut density = Vec::new();
            if calc_inert {
                this_inert = bp.as_ref().and_then(|b| b.body.logical("calculate inertial moment")) == Some(true);
                // Density(1:n) = GetReal(GetMaterial(), 'Density', Found):
                // zero when not found.
                density = match bp.as_ref().and_then(|b| b.material) {
                    Some(mat) => ctx.real_at_nodes(mat, "density", e)?.unwrap_or_else(|| vec![0.0; el.nodes.len()]),
                    None => vec![0.0; el.nodes.len()],
                };
            }
            let this_torque = calc_torque && self.torque_elem.get(i).copied().unwrap_or(false);
            if bfid.is_none() && !this_inert && !this_torque {
                continue;
            }
            let xyz = xyz_of(ctx, e);
            let n = xyz.len();
            // POTC = POT(1,:) + im POT(2,:) by GetLocalSolution.
            let (re, imv) = (local_solution(ctx, pvar, e, 0, 0), local_solution(ctx, pvar, e, 1, 0));
            let potc: Vec<Complex64> = re.iter().zip(&imv).map(|(&a, &b)| Complex64::new(a, b)).collect();
            let omega = if bfid.is_some() { angular_frequency(ctx, e)? } else { 0.0 };
            for pt in points(el.etype, &xyz, false)? {
                let weight = pt.s_detj;
                let basis = &pt.basis[..n];
                let x: f64 = (0..n).map(|k| xyz[k][0] * basis[k]).sum();
                let y: f64 = (0..n).map(|k| xyz[k][1] * basis[k]).sum();
                let r = (x * x + y * y).sqrt();
                if let Some(b) = bfid {
                    a[b] += weight;
                    let v: Complex64 = (0..n).map(|k| potc[k] * basis[k]).sum();
                    u[b] += weight * im * omega * v;
                }
                if this_torque {
                    let bx: Complex64 = (0..n).map(|k| potc[k] * pt.dbasis[k][1]).sum();
                    let by: Complex64 = -(0..n).map(|k| potc[k] * pt.dbasis[k][0]).sum::<Complex64>();
                    let br = x / r * bx + y / r * by;
                    let bpp = -y / r * bx + x / r * by;
                    torq += weight * r * (br.re * bpp.re + br.im * bpp.im) / (2.0 * PI * 4.0e-7 * rdiff);
                    torq_area += weight;
                }
                if this_inert && r < rmean {
                    let rho: f64 = (0..n).map(|k| density[k] * basis[k]).sum();
                    if rho > f64::EPSILON {
                        ia += weight;
                        imoment += weight * r * rho;
                    }
                }
            }
        }
        // ParallelReduction of each sum (MagnetoDynamics2D.F90:2131-2132,
        // 2160, 2199, 2208-2209).
        if ctx.comm.size() > 1 {
            let mut t = [torq, torq_area, ia, imoment];
            ctx.comm.sum_f64(&mut t);
            [torq, torq_area, ia, imoment] = t;
            ctx.comm.sum_f64(&mut a);
            let mut parts: Vec<f64> = u.iter().flat_map(|z| [z.re, z.im]).collect();
            ctx.comm.sum_f64(&mut parts);
            for (z, p) in u.iter_mut().zip(parts.as_chunks::<2>().0) {
                *z = Complex64::new(p[0], p[1]);
            }
        }
        if calc_pot {
            for i in 0..nbf {
                if a[i] > 0.0 {
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: Potential re / bodyforce {}", i + 1), u[i].re / a[i]);
                    elmer_solver::results::add_result(sim, &format!("res: Potential im / bodyforce {}", i + 1), u[i].im / a[i]);
                    elmer_solver::results::add_result(sim, &format!("res: area / bodyforce {}", i + 1), a[i]);
                }
            }
        }
        let es = |v: f64| elmer_solver::fortran_fmt::es(v, 15, 4);
        if calc_torque {
            // Arkkio's formula assumes the range is aligned with the
            // elements: the first time, a geometric correction.
            if !self.visited {
                ctx.info(CALLER, &format!("Air gap initial torque:{}", es(torq)), 6);
                let mut ctorq = 1.0;
                if torq_area > f64::EPSILON {
                    ctorq = 2.0 * PI * rmean * rdiff / torq_area;
                    ctx.info(CALLER, &format!("Air gap correction initial:{ctorq:8.4}"), 4);
                    let periods = rotor_periods(ctx);
                    if periods > 1 {
                        ctx.info(CALLER, &format!("Air gap correction rotor periods: {periods}"), 4);
                        ctorq /= periods as f64;
                    }
                }
                ctx.info(CALLER, &format!("Air gap correction:{ctorq:8.4}"), 4);
                self.ctorq = ctorq;
            }
            torq *= self.ctorq;
            if slice_average {
                ctx.info(CALLER, &format!("Air gap torque for slice0:{}", es(torq)), 5);
                elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: air gap torque for slice", torq);
            }
            ctx.info(CALLER, &format!("Air gap torque:{}", es(torq)), 5);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: air gap torque", torq);
        }
        if calc_inert {
            if imoment > f64::EPSILON {
                ctx.info(CALLER, &format!("Inertial volume:{}", es(ia)), 7);
                ctx.info(CALLER, &format!("Inertial moment:{}", es(imoment)), 7);
            }
            let sim = &mut ctx.sim.model.simulation;
            elmer_solver::results::add_result(sim, "res: inertial volume", ia);
            elmer_solver::results::add_result(sim, "res: inertial moment", imoment);
        }
        self.visited = true;
        Ok(())
    }
}

/// `SetMagneticFluxDensityBC` (MagnetoDynamics2D.F90:2733): on every
/// boundary element whose BC has a `Magnetic Flux Density` keyword,
/// `UpdateDirichletDof` of `y Bx - x By` (and the `im` values) at each node,
/// before `DefaultDirichletBCs`, whose values win where both set a dof.
fn set_magnetic_flux_density_bc(
    ctx: &SolverCtx<'_>,
    perm: &[u32],
    fixed: &mut std::collections::BTreeMap<u32, f64>,
) -> Result<(), SolverError> {
    let nb = ctx.mesh.n_bulk();
    for t in nb..nb + ctx.mesh.n_boundary() {
        let e = ElemId(t as u32);
        let Some(bc) = ctx.bc_params(e) else { continue };
        if !has_prefix(bc, "magnetic flux density") {
            continue;
        }
        let n = ctx.mesh.element(e).nodes.len();
        let get = |k: &str| -> Result<Vec<f64>, SolverError> { Ok(ctx.real_at_nodes(bc, k, e)?.unwrap_or_else(|| vec![0.0; n])) };
        let bx = get("magnetic flux density 1")?;
        let bxim = get("magnetic flux density 1 im")?;
        let by = get("magnetic flux density 2")?;
        let byim = get("magnetic flux density 2 im")?;
        for (j, &node) in ctx.mesh.element(e).nodes.iter().enumerate() {
            let [x, y, _] = ctx.mesh.coord(node);
            let s = perm[node as usize];
            if s == NO_DOF {
                return Err(unsupported("a Magnetic Flux Density BC on a node outside the solver (Perm = 0)"));
            }
            fixed.insert(2 * s, y * bx[j] - x * by[j]);
            fixed.insert(2 * s + 1, y * bxim[j] - x * byim[j]);
        }
    }
    Ok(())
}

/// `SetMagneticFluxDensityBC` and `DefaultDirichletBCs` (MagnetoDynamics2D.F90:
/// 1843-1844): the framework's conditions on the two components, whose
/// values win where both set a dof. They include the point conditions
/// (`Target Nodes`, `Target Coordinates`, `<name> Single Node`), the soft
/// limiter, the passive elements and the body-force values.
fn apply_dirichlet(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let perm = ctx.sim.slots[slot_index(ctx)].perm.clone().ok_or_else(|| SolverError::fatal(CALLER, "no perm"))?;
    let mut fixed = std::collections::BTreeMap::new();
    set_magnetic_flux_density_bc(ctx, &perm, &mut fixed)?;
    let fixed: Vec<(u32, f64)> = fixed.into_iter().collect();
    ctx.default_dirichlet_after(&fixed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A diagonal `Relative Permeability(2)` inverts entry by entry, and a
    /// `Reluctivity(2)` is taken as it is.
    #[test]
    fn diagonal_permeability_inverts_per_axis() {
        let mu0 = std::f64::consts::PI * 4.0e-7;
        let t = diagonal_reluctivity("relative permeability", [2000.0, 1.0], mu0);
        assert!((t[0][0] - 1.0 / (2000.0 * mu0)).abs() <= 1e-12 * t[0][0]);
        assert!((t[1][1] - 1.0 / mu0).abs() <= 1e-12 * t[1][1]);
        assert_eq!((t[0][1], t[1][0]), (0.0, 0.0));
        let r = diagonal_reluctivity("reluctivity", [3.0, 5.0], mu0);
        assert_eq!(r, [[3.0, 0.0], [0.0, 5.0]]);
        // The real part is read in single precision.
        let p = diagonal_reluctivity("permeability", [0.1, 0.1], mu0);
        let a = f64::from(0.1f32);
        assert_eq!(p[0][0], 1.0 / (a * a) * a);
    }

    use crate::test2d::{body1_integral, close, model, run, with_ctx, Twin};

    /// The unit squares with a current in body 1, conducting, the potential
    /// zero on the bottom.
    fn harmonic() -> elmer_solver::Model {
        let mut m = model(PROCEDURE, &[]);
        m.simulation.insert("Frequency", Value::real(50.0));
        for mat in &mut m.materials {
            mat.insert("Electric Conductivity", Value::real(1.0e4));
        }
        m.body_forces[0].insert("Current Density", Value::real(1.0e6));
        m.boundary_conditions[0].insert("Potential re", Value::real(0.0));
        m.boundary_conditions[0].insert("Potential im", Value::real(0.0));
        m
    }

    /// `CalculateLumpedHarmonic`: the mean of `i omega A`, its area, the
    /// inertia inside the rotor radius, and their sums over two partitions,
    /// whose second one alone knows the rotor radius.
    #[test]
    fn harmonic_lumped_sums() {
        let mut m = harmonic();
        m.body_forces[0].insert("Calculate Potential", Value::Logical(true));
        m.materials[0].insert("Density", Value::real(3.0));
        m.bodies[0].insert("Calculate Inertial Moment", Value::Logical(true));
        let (mesh, mut sim) = run(m).unwrap();
        let v = sim.vars.get("potential").unwrap();
        let omega = 100.0 * std::f64::consts::PI;
        let mean = |k: usize| body1_integral(&mesh, |n| v.values[2 * v.slot(n).unwrap() + k]);
        let (re, im) = (-omega * mean(1), omega * mean(0));
        assert!(re != 0.0 && im != 0.0);
        let mut solver = MagnetoDynamics2DHarmonic::default();
        for ranks in [1.0, 2.0] {
            if ranks > 1.0 {
                with_ctx(&mesh, &mut sim, &Twin { max: 10.0 }, |ctx| solver.calculate_lumped(ctx)).unwrap();
            }
            let res = |k: &str| sim.model.simulation.real(k).unwrap();
            close(res("res: area / bodyforce 1"), ranks, 1e-12);
            close(res("res: potential re / bodyforce 1"), re, 1e-10);
            close(res("res: potential im / bodyforce 1"), im, 1e-10);
            if ranks > 1.0 {
                close(res("res: inertial volume"), 2.0, 1e-12);
                close(res("res: inertial moment"), 2.0 * 3.0 * 0.765_195_716, 1e-3);
            } else {
                assert!(sim.model.simulation.get("res: inertial volume").is_none());
            }
        }
    }

    /// The air gap torque of two equal halves is that of the whole: the sum
    /// doubles and the area correction halves.
    #[test]
    fn harmonic_torque_over_the_partitions() {
        let mut m = harmonic();
        m.simulation.insert("Rotor Radius", Value::real(0.5));
        m.simulation.insert("Rotor Air Gap Width", Value::real(0.3));
        let (mesh, mut sim) = run(m).unwrap();
        let torque = |sim: &elmer_solver::Simulation| sim.model.simulation.real("res: air gap torque").unwrap();
        let want = torque(&sim);
        assert!(want != 0.0);
        let mut solver = MagnetoDynamics2DHarmonic::default();
        with_ctx(&mesh, &mut sim, &Twin { max: 0.0 }, |ctx| solver.calculate_lumped(ctx)).unwrap();
        close(torque(&sim), want, 1e-12);
        // Four rotor periods, known to the other partition only.
        let mut solver = MagnetoDynamics2DHarmonic::default();
        with_ctx(&mesh, &mut sim, &Twin { max: 4.0 }, |ctx| {
            ctx.sim.model.simulation.insert("Rotor Radius", Value::real(4.0));
            ctx.sim.model.simulation.insert("Rotor Air Gap Width", Value::real(8.0));
            solver.calculate_lumped(ctx)
        })
        .unwrap();
        close(solver.ctorq, 2.0 * std::f64::consts::PI * 32.0 / 4.0 / 4.0, 1e-12);
    }

    fn potential(m: elmer_solver::Model) -> Vec<f64> {
        run(m).unwrap().1.vars.get("potential").unwrap().values.to_vec()
    }

    /// `LocalMatrixSkinBC` takes the frequency of the solver (here its first
    /// active element's material), not the last bulk element's.
    #[test]
    fn the_skin_condition_takes_the_solvers_frequency() {
        let with = |first: f64, last: f64| {
            let mut m = harmonic();
            m.simulation.0.remove("frequency");
            m.materials[0].insert("Frequency", Value::real(first));
            m.materials[1].insert("Frequency", Value::real(last));
            // Only the skin condition sees the second body's frequency.
            m.materials[1].insert("Electric Conductivity", Value::real(0.0));
            m.boundary_conditions[1].insert("Layer Electric Conductivity", Value::real(1.0e6));
            m.boundary_conditions[1].insert("Layer Relative Permeability", Value::real(1.0));
            potential(m)
        };
        let want = with(50.0, 50.0);
        assert_eq!(with(50.0, 5000.0), want);
        assert_ne!(with(5000.0, 5000.0), want);
    }

    /// With a MagnetoDynamics2D solver in the model the `harmonic:` keywords
    /// replace the plain ones, for the harmonic solver only; without one
    /// they are not read.
    #[test]
    fn the_harmonic_namespace() {
        let mut twice = harmonic();
        twice.body_forces[0].insert("Current Density", Value::real(2.0e6));
        let scoped = |other: Option<(&str, &str)>| {
            let mut m = harmonic();
            m.body_forces[0].insert("harmonic: Current Density", Value::real(2.0e6));
            if let Some((l, e)) = other {
                let mut s = ParamMap::new();
                s.insert("Equation", Value::Str("other".into()));
                s.insert("Procedure", Value::Str(format!("\"{l}\" \"{e}\"")));
                s.insert("Exec Solver", Value::Str("Never".into()));
                s.insert("Variable", Value::Str("A".into()));
                m.solvers.push(s);
            }
            let (_, sim) = run(m).unwrap();
            assert_eq!(sim.model.body_forces[0].real("current density"), Some(1.0e6));
            sim.vars.get("potential").unwrap().values.to_vec()
        };
        assert_eq!(scoped(None), potential(harmonic()));
        assert_eq!(scoped(Some(("MagnetoDynamics2D", "MagnetoDynamics2D"))), potential(twice));
        let of = |l: &str, e: &str| {
            let mut s = ParamMap::new();
            s.insert("Procedure", Value::Str(format!("\"{l}\" \"{e}\"")));
            shares_the_module(&s)
        };
        assert!(of("MagnetoDynamics2D", "bSolver"));
        assert!(!of("MagnetoDynamics2D", "MagnetoDynamics2DHarmonic") && !of("MagnetoDynamics", "WhitneyAVSolver"));
    }

    /// `DefaultDirichletBCs`' point conditions on the two components: by
    /// node number, by coordinates, and a single node of a boundary.
    #[test]
    fn point_conditions_on_the_components() {
        let grid = crate::test2d::mesh();
        let node = grid.nodes.iter().position(|x| x[0] == 1.0 && x[1] == 0.5).unwrap();
        let at = |m: elmer_solver::Model, k: usize| {
            let (_, sim) = run(m).unwrap();
            let v = sim.vars.get("potential").unwrap();
            v.values[2 * v.slot(node as u32).unwrap() + k]
        };
        assert_ne!(at(harmonic(), 0), 0.25);
        let target = |key: &str, value: Value| {
            let mut m = harmonic();
            let mut bc = ParamMap::new();
            bc.insert(key, value);
            bc.insert("Potential re", Value::real(0.25));
            bc.insert("Potential im", Value::real(-0.5));
            m.boundary_conditions.push(bc);
            m
        };
        let nodes = target("Target Nodes", Value::Integer(vec![node as i32 + 1]));
        close(at(nodes.clone(), 0), 0.25, 1e-12);
        close(at(nodes, 1), -0.5, 1e-12);
        let coords = target("Target Coordinates", Value::Real { rows: 1, cols: 2, data: vec![1.0, 0.5] });
        close(at(coords, 1), -0.5, 1e-12);
    }

    /// The boundary values win over `Magnetic Flux Density`, which sets `y
    /// Bx - x By` elsewhere.
    #[test]
    fn flux_density_conditions_come_first() {
        let mut m = harmonic();
        m.boundary_conditions[1].insert("Magnetic Flux Density 1", Value::real(3.0));
        m.boundary_conditions[1].insert("Magnetic Flux Density 2", Value::real(0.5));
        let (mesh, sim) = run(m).unwrap();
        let v = sim.vars.get("potential").unwrap();
        for (n, x) in mesh.nodes.iter().enumerate().filter(|(_, x)| x[0] == 2.0) {
            let want = if x[1] == 0.0 { 0.0 } else { x[1] * 3.0 - 2.0 * 0.5 };
            assert!((v.values[2 * v.slot(n as u32).unwrap()] - want).abs() < 1e-12);
        }
    }

    /// `MagnetoDynamics2DHarmonic_Init0` and `_Init`: the defaults leave
    /// given values alone.
    #[test]
    fn harmonic_init_defaults() {
        let mut p = ParamMap::new();
        p.insert("Variable", Value::Str("A".into()));
        init_section(&mut p);
        assert_eq!((p.integer("variable dofs"), p.logical("apply mortar bcs")), (Some(2), Some(true)));
        let mut p = ParamMap::new();
        p.insert("Apply Mortar BCs", Value::Logical(false));
        init_section(&mut p);
        assert_eq!(p.logical("apply mortar bcs"), Some(false));
    }
}
