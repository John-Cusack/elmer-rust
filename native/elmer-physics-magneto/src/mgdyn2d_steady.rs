//! `MagnetoDynamics2D` (MagnetoDynamics2D.F90:122), steady state: the real
//! out-of-plane (or azimuthal) vector potential on nodal elements,
//!
//! ```text
//!   -div(nu grad A) = J + curl M      (+ A/r terms in axial symmetry)
//! ```
//!
//! with `LocalMatrix` for linear materials (`GetReluctivity`: `Relative
//! Permeability`, `Permeability` or `Reluctivity`), the current density and
//! magnetisation loads, `LocalMatrixInfinityBC` (`Infinity BC`, with the
//! oriented `NormalVector`), `LocalMatrixBC` (air gap, surface current),
//! `DefaultDirichletBCs` and the nonlinear iteration loop, and the
//! `Coordinates` exported variable filled at the end.
//!
//! In a transient run (time order 1) the `sigma dA/dt` mass term of the
//! conducting elements other than stranded coils goes to the global mass
//! matrix (`Default1stOrderTime`), and the coil components of the circuits
//! (`Component` of a body) are taken; the circuit rows come as the
//! `AddMatrix` of `CircuitsAndDynamics`.
//!
//! Zirka hysteresis materials (`Zirka Material`) take `nu = dH/dB` of the
//! cached curves and the load `-H . curl N + STIFF POT` at each nonlinear
//! iteration, after `InitHysteresis`, and drive the hysteresis state at the
//! end (`DriveHysteresis`, [`crate::zirka`]).
//!
//! `Handle Assembly` (steady state, Cartesian) assembles the bulk with
//! `LocalMatrixHandles` instead: the reluctivity at each integration point,
//! and a `Reluctivity Function` of `B` (a 2x2 tensor) with its Newton
//! linearization after the first iteration.
//!
//! [`init_section`] is `MagnetoDynamics2D_Init` (one DOF, default variable
//! `Potential`). Refused: H-B curves, reluctivity functions without `Handle
//! Assembly`, London equations in a steady-state run, velocities, coils in
//! a steady-state run, handle assembly in a transient run or with other
//! integration rules (`GaussPointsAdapt`),
//! `Magnetic Flux Density` BCs and torque control.

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::mgdyn2d::{interp, local_solution, points, reluctivity, rotor_periods, torque_range};

const CALLER: &str = "MagnetoDynamics2D";

pub const PROCEDURE: (&str, &str) = ("MagnetoDynamics2D", "MagnetoDynamics2D");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(MagnetoDynamics2DSteady::default()))
}

/// Whether `params` runs `MagnetoDynamics2D` (the steady/transient solver).
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

/// `MagnetoDynamics2D_Init`: `Variable Dofs = 1`, `Variable = Potential`
/// unless given, `Apply Mortar BCs` and `Use Global Mass Matrix` unless given.
pub fn init_section(p: &mut ParamMap) {
    p.insert("Variable Dofs", Value::Integer(vec![1]));
    for (k, v) in [
        ("variable", Value::Str("Potential".into())),
        ("apply mortar bcs", Value::Logical(true)),
        ("use global mass matrix", Value::Logical(true)),
    ] {
        if p.get(k).is_none() {
            p.insert(k, v);
        }
    }
}

#[derive(Default)]
struct MagnetoDynamics2DSteady {
    /// `CalculateLumpedTransient`'s `SAVE`d state: `Visited`, the elements
    /// of the torque integral and the air gap correction `Ctorq`.
    visited: bool,
    torque_elem: Vec<bool>,
    ctorq: f64,
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

fn has_prefix(p: &ParamMap, prefix: &str) -> bool {
    p.0.keys().any(|k| k.starts_with(prefix))
}

fn check_supported(ctx: &SolverCtx<'_>, transient: bool) -> Result<(), SolverError> {
    let p = ctx.params();
    for k in [
        "electrodynamics model",
        "skip degenerate elements",
        "constant mass matrix",
        "store basis functions",
        "solve adjoint equation",
        // DefaultStart would cut the mesh, which this assembly does not see.
        "cutfem",
    ] {
        if p.logical(k) == Some(true) {
            return Err(unsupported(format!("solver option '{k}'")));
        }
    }
    if p.get("nonlinear system torque tolerance").is_some() {
        return Err(unsupported("'Nonlinear System Torque Tolerance'"));
    }
    let handle = p.logical("handle assembly") == Some(true);
    if handle {
        if transient {
            return Err(unsupported("solver option 'handle assembly' in a transient run"));
        }
        // GaussPointsAdapt (SolverBasics.F90): only its plain GaussPoints.
        for k in [
            "relative integration order",
            "boundary relative integration order",
            "bulk relative integration order",
            "element relative integration order",
            "number of integration points",
            "element integration points",
            "adaptive integration variable",
        ] {
            if p.get(k).is_some() {
                return Err(unsupported(format!("'{k}' with Handle Assembly (GaussPointsAdapt)")));
            }
        }
        if p.0.keys().any(|k| k.starts_with("bulk gauss:") || k.starts_with("bc gauss:")) {
            return Err(unsupported("gauss: namespaces with Handle Assembly (GaussPointsAdapt)"));
        }
    }
    let m = &ctx.sim.model;
    for mat in &m.materials {
        for k in ["h-b curve", "london lambda", "reluctivity function"] {
            // London Lambda is ported in a transient run only, the
            // reluctivity function with Handle Assembly only.
            if mat.get(k).is_some() && !(transient && k == "london lambda") && !(handle && k == "reluctivity function") {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
    }
    for bf in &m.body_forces {
        for k in ["lorentz velocity", "angular velocity"] {
            if has_prefix(bf, k) {
                return Err(unsupported(format!("body force '{k}'")));
            }
        }
    }
    if m.simulation.get("number of times").is_some() || m.simulation.get("number of slices").is_some() {
        return Err(unsupported("slices or times (CalculateLumpedTransient)"));
    }
    if !transient && m.components.iter().any(|c| c.get("coil type").is_some()) {
        return Err(unsupported("coil components"));
    }
    if transient {
        for mat in &m.materials {
            for k in ["permittivity", "electric conductivity"] {
                if matches!(mat.get(k), Some(Value::Real { rows, cols, .. }) if rows * cols > 1) {
                    return Err(unsupported(format!("a tensor '{k}'")));
                }
            }
        }
    }
    for bc in &m.boundary_conditions {
        if has_prefix(bc, "magnetic flux density") {
            return Err(unsupported("Magnetic Flux Density BC (SetMagneticFluxDensityBC)"));
        }
    }
    Ok(())
}

/// `dPot` of `CalculateLumpedTransient` (MagnetoDynamics2D.F90:594-601): the
/// rate of the nodal potential from the last step, or from the last two for
/// a solver of time order 2 or more from the third step on.
fn potential_rate(pot: &[f64], prev: &[f64], prev2: Option<&[f64]>, dt: f64) -> Vec<f64> {
    match prev2 {
        None => pot.iter().zip(prev).map(|(p, q)| (p - q) / dt).collect(),
        Some(prev2) => (0..pot.len()).map(|i| ((1.5 * pot[i] - 2.0 * prev[i]) + 0.5 * prev2[i]) / dt).collect(),
    }
}

impl MagnetoDynamics2DSteady {
    /// `CalculateLumpedTransient()` (MagnetoDynamics2D.F90:456): the area
    /// and mean `dA/dt` of each body force with `Calculate Potential` (zero
    /// in steady state), the air gap torque (`R Inner`/`R Outer` of a body,
    /// or `Rotor Radius`) and, on the first call with a torque, the inertial
    /// volume and moment of the bodies with `Calculate Inertial Moment`
    /// inside the rotor radius; stored as `res:` values of the simulation.
    fn calculate_lumped(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Calculating lumped parameters", 8);
        let m = &ctx.sim.model;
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
        let (mut a, mut u) = (vec![0.0f64; nbf], vec![0.0f64; nbf]);
        let (mut ia, mut imoment) = (0.0f64, 0.0f64);
        let slot = &ctx.sim.slots[slot_index(ctx)];
        let pvar = slot.variable.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
        let bdf2 = slot.order >= 2 && ctx.scalar("timestep").unwrap_or(1.0) > 2.0;
        for (i, &e) in elems.iter().enumerate() {
            let el = ctx.mesh.element(e);
            let mut bfid = None;
            if calc_pot {
                let body = ctx.sim.model.body_of_tag(el.tag);
                if let Some(b) = body.and_then(|b| ctx.sim.model.bodies[b - 1].integer("body force")) {
                    let b = b as usize;
                    if b >= 1 && b <= nbf && ctx.sim.model.body_forces[b - 1].logical("calculate potential") == Some(true) {
                        bfid = Some(b - 1);
                    }
                }
            }
            let mut density = None;
            if calc_inert {
                let bp = ctx.body_params(e);
                if bp.as_ref().and_then(|b| b.body.logical("calculate inertial moment")) == Some(true) {
                    density = Some(match bp.as_ref().and_then(|b| b.material) {
                        Some(mat) => ctx.real_at_nodes(mat, "density", e)?.unwrap_or_else(|| vec![0.0; el.nodes.len()]),
                        None => vec![0.0; el.nodes.len()],
                    });
                }
            }
            let this_torque = calc_torque && self.torque_elem.get(i).copied().unwrap_or(false);
            if bfid.is_none() && !this_torque && density.is_none() {
                continue;
            }
            let xyz = xyz_of(ctx, e);
            let n = xyz.len();
            let sol = local_solution(ctx, pvar, e, 0, 0);
            let dpot = if bfid.is_some() && transient {
                let prev = local_solution(ctx, pvar, e, 0, 1);
                let prev2 = bdf2.then(|| local_solution(ctx, pvar, e, 0, 2));
                potential_rate(&sol, &prev, prev2.as_deref(), dt)
            } else {
                vec![0.0; n]
            };
            for pt in points(el.etype, &xyz, false)? {
                let weight = pt.s_detj;
                let basis = &pt.basis[..n];
                let x: f64 = (0..n).map(|k| xyz[k][0] * basis[k]).sum();
                let y: f64 = (0..n).map(|k| xyz[k][1] * basis[k]).sum();
                let r = (x * x + y * y).sqrt();
                if let Some(b) = bfid {
                    a[b] += weight;
                    u[b] += weight * (0..n).map(|k| dpot[k] * basis[k]).sum::<f64>();
                }
                if this_torque {
                    let wtorq = weight * r / (std::f64::consts::PI * 4.0e-7 * rdiff);
                    let bx: f64 = (0..n).map(|k| sol[k] * pt.dbasis[k][1]).sum();
                    let by: f64 = -(0..n).map(|k| sol[k] * pt.dbasis[k][0]).sum::<f64>();
                    let br = x / r * bx + y / r * by;
                    let bp = -(y / r * bx) + x / r * by;
                    torq += wtorq * br * bp;
                    torq_area += weight;
                }
                if let Some(density) = density.as_ref().filter(|_| r < rmean) {
                    let rho: f64 = (0..n).map(|k| density[k] * basis[k]).sum();
                    if rho > f64::EPSILON {
                        ia += weight;
                        imoment += weight * r * rho;
                    }
                }
            }
        }
        // ParallelReduction of each sum (MagnetoDynamics2D.F90:718-719, 739,
        // 776, 786-787).
        if ctx.comm.size() > 1 {
            let mut t = [torq, torq_area, ia, imoment];
            ctx.comm.sum_f64(&mut t);
            [torq, torq_area, ia, imoment] = t;
            ctx.comm.sum_f64(&mut a);
            ctx.comm.sum_f64(&mut u);
        }
        if calc_pot {
            for i in 0..nbf {
                if a[i] > 0.0 {
                    let sim = &mut ctx.sim.model.simulation;
                    elmer_solver::results::add_result(sim, &format!("res: Potential / bodyforce {}", i + 1), u[i] / a[i]);
                    elmer_solver::results::add_result(sim, &format!("res: area / bodyforce {}", i + 1), a[i]);
                }
            }
        }
        if calc_torque {
            let es = |v: f64| elmer_solver::fortran_fmt::es(v, 15, 4);
            if !self.visited {
                ctx.info(CALLER, &format!("Air gap initial torque:{}", es(torq)), 6);
                let mut ctorq = 1.0;
                if torq_area > f64::EPSILON {
                    ctorq = 2.0 * std::f64::consts::PI * rmean * rdiff / torq_area;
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
            ctx.info(CALLER, &format!("Air gap torque:{}", es(torq)), 5);
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: air gap torque", torq);
        }
        if calc_inert {
            let sim = &mut ctx.sim.model.simulation;
            elmer_solver::results::add_result(sim, "res: inertial volume", ia);
            elmer_solver::results::add_result(sim, "res: inertial moment", imoment);
        }
        self.visited = true;
        Ok(())
    }
}

/// `NormalVector(Element, Nodes, u, v, .TRUE.)` of a linear boundary line
/// (elmer-physics-flow `boundary::outward_normal`): the unit normal of the
/// segment, turned away from the parent element's node centre.
pub(crate) fn outward_normal_line(xyz: &[[f64; 3]], parent: &[[f64; 3]]) -> [f64; 3] {
    let du: [f64; 3] = std::array::from_fn(|a| (xyz[1][a] - xyz[0][a]) / 2.0);
    let nrm = [-du[1], du[0], 0.0];
    let len = nrm.iter().map(|x| x * x).sum::<f64>().sqrt();
    if len <= 0.0 {
        return [0.0; 3];
    }
    let nrm = nrm.map(|x| x / len);
    let center = |p: &[[f64; 3]]| -> [f64; 3] {
        let n = p.len() as f64;
        std::array::from_fn(|a| p.iter().map(|x| x[a]).sum::<f64>() / n)
    };
    let (c, pc) = (center(xyz), center(parent));
    let d: f64 = (0..3).map(|a| (pc[a] - c[a]) * nrm[a]).sum();
    if d > 0.0 {
        nrm.map(|x| -x)
    } else {
        nrm
    }
}

/// `MagnetoDynamics2D_Init`'s `HandleAsm` checks (MagnetoDynamics2D.F90:
/// 70-92): the handle version is not available in axial symmetry, with
/// Zirka materials or with `Lorentz velocity` or `Angular Velocity` body
/// forces, and the solver reverts to the legacy assembly.
fn handle_init(ctx: &mut SolverCtx<'_>) {
    const INIT: &str = "MagnetoDynamics2D_Init";
    if ctx.params().logical("handle assembly") != Some(true) {
        return;
    }
    let axi = ctx
        .simulation_params()
        .string("coordinate system")
        .map(elmer_core::normalize_key)
        .is_some_and(|s| s == "axi symmetric" || s == "cylindric symmetric");
    let m = &ctx.sim.model;
    let zirka = m.materials.iter().any(|mt| mt.logical("zirka material") == Some(true));
    let body_force = |k: &str| m.body_forces.iter().any(|b| has_prefix(b, k));
    let (lorentz, angular) = (body_force("lorentz velocity"), body_force("angular velocity"));
    let mut handle = true;
    if axi {
        ctx.warn(INIT, "Handle assembly not yet available in axisymmetric case!");
        handle = false;
    }
    if zirka {
        ctx.warn(INIT, "Handle assembly not yet available for Zirka material!");
        handle = false;
    }
    if lorentz {
        ctx.warn(INIT, "Handle assembly not yet available for \"Lorentz velocity\"!");
        handle = false;
    }
    if angular {
        ctx.warn(INIT, "Handle assembly not yet available for \"Angular Velocity\"!");
        handle = false;
    }
    if !handle {
        ctx.info(INIT, "Reverting to old bulk assembly routine!", 4);
        let slot = slot_index(ctx);
        ctx.sim.slots[slot].params.insert("Handle Assembly", Value::Logical(false));
    }
}

/// `LocalMatrixHandles` (MagnetoDynamics2D.F90:1133-1412), steady state:
/// at each integration point of `GaussPoints(Element)` the reluctivity of
/// `Relative Permeability` (`1/(Nu0 Nu)`), `Permeability` (`1/Nu`) or
/// `Reluctivity`, each interpolated to the point, or with a `Reluctivity
/// Function` the 2x2 tensor of `B_ip` (from the current solution `pot`),
/// with Newton the central difference of the tensor and its Jacobian (the
/// tensor used is then the one of `(1-eps) B_ip`, as the handle leaves it);
/// the current density and magnetisation loads.
#[allow(clippy::too_many_arguments)]
fn local_matrix_handles(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    material: &ParamMap,
    body_force: Option<&ParamMap>,
    nu0: f64,
    pot: Option<&[f64]>,
    newton: Option<f64>,
) -> Result<LocalSystem, SolverError> {
    let el = ctx.mesh.element(e);
    let etype = el.etype;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let n = xyz.len();
    let at = |p: &ParamMap, k: &str| ctx.real_at_nodes(p, k, e);
    let scalar = |k: &str| -> Result<Option<Vec<f64>>, SolverError> {
        if matches!(material.get(k), Some(Value::Real { rows, cols, .. }) if rows * cols > 1) {
            return Err(unsupported(format!("a tensor '{k}' with Handle Assembly")));
        }
        at(material, k)
    };
    let has_function = crate::reluct::has_function(material);
    // The reluctivity keyword the handles find first, and how it gives mu.
    let linear = if has_function {
        None
    } else if let Some(v) = scalar("relative permeability")? {
        Some((v, 0))
    } else if let Some(v) = scalar("permeability")? {
        Some((v, 1))
    } else if let Some(v) = scalar("reluctivity")? {
        Some((v, 2))
    } else {
        let body = ctx.body_params(e).map_or(0, |b| b.body_id);
        return Err(SolverError::fatal(CALLER, format!("Could not define reluctivity in any way in Body: {body}")));
    };
    let source = match body_force {
        Some(bf) => at(bf, "current density")?,
        None => None,
    };
    let m1 = at(material, "magnetization 1")?;
    let m2 = at(material, "magnetization 2")?;
    let mut stiff = vec![0.0; n * n];
    let mut force = vec![0.0; n];
    let mut jac = vec![0.0; n * n];
    for (t, pt) in points(etype, &xyz, false)?.iter().enumerate() {
        let (b, db) = (&pt.basis[..n], &pt.dbasis[..n]);
        let weight = pt.s_detj;
        let bt: Vec<[f64; 2]> = (0..n).map(|p| [db[p][1], -db[p][0]]).collect();
        let ht: Vec<[f64; 2]> = if has_function {
            let pot = pot.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
            let mut agrad = [0.0; 2];
            for p in 0..n {
                agrad[0] += pot[p] * db[p][0];
                agrad[1] += pot[p] * db[p][1];
            }
            let b_ip = [agrad[1], -agrad[0]];
            let babs = (b_ip[0] * b_ip[0] + b_ip[1] * b_ip[1]).sqrt().max(1.0e-8);
            let eval = |x: [f64; 2]| -> Result<[[f64; 2]; 2], SolverError> {
                let (rows, cols, v) = ctx
                    .element_array_at_ip_dummies(material, "reluctivity function", e, b, t + 1, &x)?
                    .ok_or_else(|| SolverError::fatal(CALLER, "no Reluctivity Function"))?;
                if rows * cols == 1 {
                    return Err(SolverError::fatal(CALLER, "Specify Reluctivity Function as a full (2x2)-tensor"));
                }
                // A row or column vector: its `Rdim` is not ported.
                if rows < 2 || cols < 2 {
                    return Err(unsupported(format!("a {rows}x{cols} Reluctivity Function")));
                }
                Ok([[v[0], v[1]], [v[cols], v[cols + 1]]])
            };
            let mut nu_t = eval(b_ip)?;
            if let Some(eps) = newton {
                let plus = eval(b_ip.map(|x| (1.0 + eps) * x))?;
                let minus = eval(b_ip.map(|x| (1.0 - eps) * x))?;
                let mut der = [[0.0; 2]; 2];
                for i in 0..2 {
                    for j in 0..2 {
                        der[i][j] = (plus[i][j] - minus[i][j]) / (2.0 * eps * babs);
                    }
                }
                nu_t = minus;
                for p in 0..n {
                    let bp = b_ip[0] * bt[p][0] + b_ip[1] * bt[p][1];
                    for q in 0..n {
                        for k in 0..2 {
                            let s: f64 = (0..2).map(|j| der[k][j] * b_ip[k] * bt[q][j]).sum();
                            jac[p * n + q] += pt.det_j * pt.s * s * bp / babs;
                        }
                    }
                }
            }
            bt.iter().map(|v| [nu_t[0][0] * v[0] + nu_t[0][1] * v[1], nu_t[1][0] * v[0] + nu_t[1][1] * v[1]]).collect()
        } else {
            let (v, kind) = linear.as_ref().expect("a linear reluctivity");
            let nu = interp(b, v);
            let mu = match kind {
                0 => 1.0 / (nu0 * nu),
                1 => 1.0 / nu,
                _ => nu,
            };
            bt.iter().map(|v| [mu * v[0], mu * v[1]]).collect()
        };
        for p in 0..n {
            for q in 0..n {
                stiff[p * n + q] += weight * (ht[p][0] * bt[q][0] + ht[p][1] * bt[q][1]);
            }
        }
        if let Some(src) = &source {
            let s = interp(b, src);
            for p in 0..n {
                force[p] += weight * s * b[p];
            }
        }
        if let Some(m) = &m1 {
            let s = interp(b, m);
            for p in 0..n {
                force[p] += weight * s * db[p][1];
            }
        }
        if let Some(m) = &m2 {
            let s = interp(b, m);
            for p in 0..n {
                force[p] -= weight * s * db[p][0];
            }
        }
    }
    if has_function && newton.is_some() {
        let pot = pot.expect("checked above");
        for p in 0..n {
            for q in 0..n {
                stiff[p * n + q] += jac[p * n + q];
            }
        }
        for p in 0..n {
            let mut v = 0.0;
            for q in 0..n {
                v += jac[p * n + q] * pot[q];
            }
            force[p] += v;
        }
    }
    Ok(LocalSystem { n, stiff, mass: None, damp: None, force })
}

impl Solver for MagnetoDynamics2DSteady {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        handle_init(ctx);
        check_supported(ctx, transient)?;
        if transient && ctx.sim.slots[slot_index(ctx)].time_order != 1 {
            return Err(unsupported("a transient run of time order other than 1"));
        }
        ctx.info(CALLER, "------------------------------------------------", 4);
        ctx.info(CALLER, "Solving equation for magnetic vector potential", 4);
        ctx.info(CALLER, "------------------------------------------------", 4);
        // MagnetoDynamics2D.F90:178.
        ctx.default_start()?;
        if ctx.primary().map(|v| v.dofs) != Some(1) {
            return Err(SolverError::fatal(CALLER, "the solver variable must have one component"));
        }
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
        let nb = ctx.mesh.n_bulk();
        let elems: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nb).collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let max_iter = ctx.params().integer("nonlinear system max iterations").unwrap_or(1).max(1);
        // `Newton-Raphson Iteration` changes only the H-B curve terms (refused).
        let has_zirka = crate::zirka::any_zirka(ctx);
        let pvar = ctx.sim.slots[slot_index(ctx)].variable;
        if has_zirka {
            // InitHysteresis (MagnetoDynamics2D.F90:227-229).
            crate::zirka::init_hysteresis(ctx, &elems)?;
        }
        let mut dofs = Vec::new();
        let handle = ctx.params().logical("handle assembly") == Some(true);
        if handle {
            ctx.info(CALLER, "Performing handle version of bulk element assembly", 7);
        } else {
            ctx.info(CALLER, "Performing legacy version of bulk element assembly", 7);
        }
        let newton_eps = ctx.creal(&ctx.params().clone(), "newton epsilon")?.unwrap_or(1.0e-3);
        let mut newton = ctx.params().logical("newton-raphson iteration") == Some(true)
            || ctx.scalar("coupled iter").is_some_and(|c| c > 1.0);
        for iter in 1..=max_iter {
            if iter > 1 {
                newton = true;
            }
            ctx.default_initialize()?;
            if handle {
                for &e in &elems {
                    let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                    let material = bp.material.ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?;
                    let pot = match (crate::reluct::has_function(material), pvar) {
                        (true, Some(v)) => Some(local_solution(ctx, v, e, 0, 0)),
                        _ => None,
                    };
                    let ls = local_matrix_handles(ctx, e, material, bp.body_force, mu0, pot.as_deref(), newton.then_some(newton_eps))?;
                    ctx.default_update(&ls, e)?;
                }
                // What the reluctivity functions wrote into variables.
                ctx.apply_assignments()?;
            }
            for &e in elems.iter().filter(|_| !handle) {
                let el = ctx.mesh.element(e);
                let etype = el.etype;
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let n = xyz.len();
                let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let material = bp.material.ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?;
                let body_force = bp.body_force;
                let zero = || vec![0.0; n];
                let at = |p: Option<&ParamMap>, k: &str| -> Result<Vec<f64>, SolverError> {
                    Ok(match p {
                        Some(p) => ctx.real_at_nodes(p, k, e)?.unwrap_or_else(zero),
                        None => zero(),
                    })
                };
                // A Zirka element: POT and its curves, instead of
                // GetReluctivity.
                let zirka_pot = match (crate::zirka::is_zirka(material), pvar) {
                    (true, Some(v)) => Some(local_solution(ctx, v, e, 0, 0)),
                    (true, None) => return Err(SolverError::fatal(CALLER, "the solver has no variable")),
                    (false, _) => None,
                };
                let nu = if zirka_pot.is_some() { vec![0.0; n] } else { reluctivity(ctx, material, e, mu0)? };
                let m1 = at(Some(material), "magnetization 1")?;
                let m2 = at(Some(material), "magnetization 2")?;
                let load = at(body_force, "current density")?;
                // Transient: C (`Electric Conductivity`) and the coil type
                // of the element's component (GetComponentParams).
                // LondonEquations starts .TRUE.; a massive coil takes its
                // component's `London Equations` (GetLogical: .FALSE. when
                // absent); then `London Lambda` must be found
                // (MagnetoDynamics2D.F90:907-941).
                let (cond, stranded, london) = if transient {
                    let comp = match bp.body.integer("component") {
                        Some(i) if i >= 1 => ctx.sim.model.components.get(i as usize - 1),
                        _ => None,
                    };
                    let mut london_eq = true;
                    let stranded = match comp.and_then(|c| c.string("coil type").map(|t| (c, elmer_core::normalize_key(t)))) {
                        None => false,
                        Some((_, t)) if t == "stranded" => true,
                        Some((c, t)) if t == "massive" => {
                            london_eq = c.logical("london equations") == Some(true);
                            false
                        }
                        Some((_, t)) if t == "foil winding" => false,
                        Some((_, t)) => {
                            return Err(SolverError::fatal(CALLER, format!("Non existent Coil Type Chosen 1! ({t})")));
                        }
                    };
                    let london = if london_eq && material.get("london lambda").is_some() {
                        Some(at(Some(material), "london lambda")?)
                    } else {
                        None
                    };
                    (at(Some(material), "electric conductivity")?, stranded, london)
                } else {
                    (Vec::new(), false, None)
                };
                let mut mass = if transient { vec![0.0; n * n] } else { Vec::new() };
                let mut stiff = vec![0.0; n * n];
                let mut force = vec![0.0; n];
                for (t, pt) in points(etype, &xyz, axi)?.iter().enumerate() {
                    let (b, db, x) = (&pt.basis[..n], &pt.dbasis[..n], pt.x);
                    let load_ip = interp(b, &load);
                    // nu_tensor: diag(nu), or GetZirkaHBAtIP's dH/dB with H.
                    let (nu_t, zirka_h) = match &zirka_pot {
                        None => {
                            let nu_ip = interp(b, &nu);
                            ([[nu_ip, 0.0], [0.0, nu_ip]], None)
                        }
                        Some(pot) => {
                            let mut ag = [0.0; 3];
                            for (j, g) in ag.iter_mut().enumerate() {
                                for p in 0..n {
                                    *g += pot[p] * db[p][j];
                                }
                            }
                            let mut b_ip = [ag[1], -ag[0]];
                            if axi {
                                let alocal = interp(b, pot);
                                b_ip = [-b_ip[0], -b_ip[1]];
                                b_ip[1] += alocal / x;
                            }
                            let (h, dhdb) = crate::zirka::hb_at_ip(ctx, e, t, b_ip)?;
                            (dhdb, Some(h))
                        }
                    };
                    let m_ip = [interp(b, &m1), interp(b, &m2)];
                    if transient {
                        let c_ip = interp(b, &cond);
                        if c_ip != 0.0 && !stranded {
                            for p in 0..n {
                                for q in 0..n {
                                    mass[p * n + q] += pt.s_detj * c_ip * b[q] * b[p];
                                }
                            }
                        }
                        // (1/LondonLambda a, a').
                        if let Some(lambda) = &london {
                            let l_ip = interp(b, lambda);
                            for p in 0..n {
                                for q in 0..n {
                                    stiff[p * n + q] += pt.s_detj / l_ip * b[q] * b[p];
                                }
                            }
                        }
                    }
                    // Bt = curl of the basis, Ht = nu_tensor Bt (diagonal).
                    let bt: Vec<[f64; 2]> = (0..n)
                        .map(|p| {
                            let mut v = [db[p][1], -db[p][0]];
                            if axi {
                                v = [-v[0], -v[1]];
                                v[1] += b[p] / x;
                            }
                            v
                        })
                        .collect();
                    for p in 0..n {
                        let ht = [nu_t[0][0] * bt[p][0] + nu_t[0][1] * bt[p][1], nu_t[1][0] * bt[p][0] + nu_t[1][1] * bt[p][1]];
                        for q in 0..n {
                            // MATMUL(Ht, TRANSPOSE(Bt))(p, q).
                            let k = ht[0] * bt[q][0] + ht[1] * bt[q][1];
                            stiff[p * n + q] += pt.s_detj * k;
                        }
                    }
                    for p in 0..n {
                        let f = if axi {
                            load_ip * b[p] - m_ip[0] * db[p][1] + m_ip[1] * (db[p][0] + b[p] / x)
                        } else {
                            load_ip * b[p] + m_ip[0] * db[p][1] - m_ip[1] * db[p][0]
                        };
                        force[p] += pt.s_detj * f;
                    }
                    // FORCE - (H . Bt) s detJ.
                    if let Some(h) = zirka_h {
                        for p in 0..n {
                            force[p] -= (h[0] * bt[p][0] + h[1] * bt[p][1]) * pt.s * pt.det_j;
                        }
                    }
                }
                // FORCE + MATMUL(STIFF, POT).
                if let Some(pot) = &zirka_pot {
                    for p in 0..n {
                        let mut v = 0.0;
                        for q in 0..n {
                            v += stiff[p * n + q] * pot[q];
                        }
                        force[p] += v;
                    }
                }
                let mut ls = LocalSystem { n, stiff, mass: None, damp: None, force };
                if transient {
                    // Default1stOrderTime (the global mass matrix).
                    ls.mass = Some(mass);
                    ctx.default_first_order_time(&mut ls, e, dt)?;
                }
                ctx.default_update(&ls, e)?;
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
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let n = xyz.len();
                let mut stiff = vec![0.0; n * n];
                let mut force = vec![0.0; n];
                if bc.logical("infinity bc") == Some(true) {
                    // LocalMatrixInfinityBC.
                    let parent = el.parents.iter().flatten().find(|p| (p.0 as usize) < nb).copied();
                    let Some(parent) = parent else { continue };
                    if etype != ElementType(202) {
                        return Err(unsupported(format!("Infinity BC on element type {}", etype.0)));
                    }
                    let pmat = ctx
                        .body_params(parent)
                        .and_then(|b| b.material)
                        .ok_or_else(|| SolverError::fatal(CALLER, "Infinity BC parent without a material"))?;
                    // GetReluctivity(Material, R, n, Parent): the first n of
                    // the parent's nodal values.
                    let r = reluctivity(ctx, pmat, parent, mu0)?;
                    let pxyz: Vec<[f64; 3]> = ctx.mesh.element(parent).nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                    let normal = outward_normal_line(&xyz, &pxyz);
                    for pt in points(etype, &xyz, axi)? {
                        let b = &pt.basis[..n];
                        let mu = interp(b, &r[..n]);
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
                        for p in 0..n {
                            for q in 0..n {
                                stiff[p * n + q] += pt.s_detj * inf_ip * b[q] * b[p];
                            }
                        }
                    }
                } else {
                    // LocalMatrixBC: air gap and surface current.
                    let air_gap = bc.logical("air gap") == Some(true);
                    let sc = ctx.real_at_nodes(bc, "surface current", e)?;
                    if !(air_gap || sc.is_some()) {
                        continue;
                    }
                    let (len, gap_mu) = if air_gap {
                        let len = ctx
                            .real_at_nodes(bc, "air gap length", e)?
                            .ok_or_else(|| SolverError::fatal("LocalMatrixBC", "\"Air Gap Length\" not found!"))?;
                        (len, ctx.real_at_nodes(bc, "air gap relative permeability", e)?.unwrap_or_else(|| vec![1.0; n]))
                    } else {
                        (vec![0.0; n], vec![1.0; n])
                    };
                    for pt in points(etype, &xyz, axi)? {
                        let (b, db) = (&pt.basis[..n], &pt.dbasis[..n]);
                        if air_gap {
                            let mu = 4.0 * std::f64::consts::PI * 1e-7 * interp(b, &gap_mu);
                            let l = interp(b, &len);
                            for p in 0..n {
                                for q in 0..n {
                                    let g = db[p][0] * db[q][0] + db[p][1] * db[q][1] + db[p][2] * db[q][2];
                                    stiff[p * n + q] += pt.s_detj * l / mu * g;
                                }
                            }
                        }
                        if let Some(sc) = &sc {
                            let s = interp(b, sc);
                            for p in 0..n {
                                force[p] += pt.s_detj * s * b[p];
                            }
                        }
                    }
                }
                let ls = LocalSystem { n, stiff, mass: None, damp: None, force };
                ctx.default_update(&ls, e)?;
            }
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        // MagnetoDynamics2D.F90:359-363.
        if !axi {
            self.calculate_lumped(ctx, dt, transient)?;
        }
        if has_zirka {
            if let Some(v) = pvar {
                crate::zirka::drive_hysteresis(ctx, v, &elems)?;
            }
        }
        // The `Coordinates` exported variable, if any.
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
        // MagnetoDynamics2D.F90:379.
        ctx.default_finish()
    }
}

/// The slot of the running solver.
fn slot_index(ctx: &SolverCtx<'_>) -> usize {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().position(|s| s.id == id).expect("every solver has a slot")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test2d::{body1_integral, close, int, model, run, with_ctx, Twin};
    use elmer_core::Params;

    /// Three steps of a conducting square with a current in body 1, the
    /// potential zero on the bottom.
    fn transient(bdf: i32) -> elmer_solver::Model {
        let mut m = model(PROCEDURE, &[("Variable", Value::Str("Potential".into())), ("Time Derivative Order", int(bdf))]);
        for (k, v) in [
            ("Simulation Type", Value::Str("Transient".into())),
            ("Timestep Intervals", int(3)),
            ("Timestep Sizes", Value::real(0.1)),
            ("Timestepping Method", Value::Str("BDF".into())),
            ("BDF Order", int(1)),
        ] {
            m.simulation.insert(k, v);
        }
        for mat in &mut m.materials {
            mat.insert("Electric Conductivity", Value::real(1.0e6));
        }
        m.body_forces[0].insert("Current Density", Value::real(1.0e6));
        m.body_forces[0].insert("Calculate Potential", Value::Logical(true));
        m.boundary_conditions[0].insert("Potential", Value::real(0.0));
        m
    }

    /// `Calculate Potential` in a transient run: the area and the mean rate
    /// of the potential over the body force's bodies.
    #[test]
    fn transient_potential_is_the_mean_rate() {
        let (mesh, sim) = run(transient(1)).unwrap();
        let v = sim.vars.get("potential").unwrap();
        let prev = &v.prev_values[0];
        let want = body1_integral(&mesh, |n| {
            let s = v.slot(n).unwrap();
            (v.values[s] - prev[s]) / 0.1
        });
        assert!(want != 0.0);
        let res = |k: &str| sim.model.simulation.real(k).unwrap();
        close(res("res: area / bodyforce 1"), 1.0, 1e-12);
        close(res("res: potential / bodyforce 1"), want, 1e-10);
        assert!(sim.model.simulation.get("res: area / bodyforce 2").is_none());
    }

    /// A steady run calls DefaultStart and DefaultFinish: the `Pre
    /// Solvers` and `Post Solvers` run, here two that never run themselves.
    #[test]
    fn steady_start_and_finish_run_the_bound_solvers() {
        let mut m = model(PROCEDURE, &[("Variable", Value::Str("Potential".into()))]);
        m.body_forces[0].insert("Current Density", Value::real(1.0e6));
        for (i, (key, var)) in [("Pre Solvers", "Before"), ("Post Solvers", "After")].into_iter().enumerate() {
            let mut s = m.solvers[0].clone();
            s.0.remove("pre solvers");
            s.insert("Variable", Value::Str(var.into()));
            s.insert("Exec Solver", Value::Str("Never".into()));
            m.solvers.push(s);
            m.solvers[0].insert(key, int(i as i32 + 2));
        }
        m.equations[0].insert("Active Solvers", Value::Integer(vec![1, 2, 3]));
        for var in ["Potential", "Before", "After"] {
            m.boundary_conditions[0].insert(var, Value::real(0.0));
        }
        let (_, sim) = run(m).unwrap();
        let of = |v: &str| sim.vars.get(v).unwrap().values.to_vec();
        assert!(of("potential").iter().any(|&x| x != 0.0));
        assert_eq!(of("before"), of("potential"));
        assert_eq!(of("after"), of("potential"));
    }

    #[test]
    fn cutfem_is_refused() {
        let m = model(PROCEDURE, &[("Variable", Value::Str("Potential".into())), ("CutFEM", Value::Logical(true))]);
        assert!(run(m).err().unwrap().to_string().contains("cutfem"));
    }

    /// The second-order rate is exact for a quadratic in time.
    #[test]
    fn potential_rate_of_a_quadratic() {
        let f = |t: f64| 3.0 * t * t - t + 2.0;
        let (t, dt) = (0.7, 0.1);
        let d = potential_rate(&[f(t)], &[f(t - dt)], Some(&[f(t - 2.0 * dt)]), dt);
        close(d[0], 6.0 * t - 1.0, 1e-12);
        let d = potential_rate(&[f(t)], &[f(t - dt)], None, dt);
        close(d[0], (f(t) - f(t - dt)) / dt, 1e-14);
    }

    /// `CalculateLumpedTransient` on two partitions: the sums are added up
    /// (the mean is not), and a partition without a `Rotor Radius` takes the
    /// other's, with its share of the inertia.
    #[test]
    fn lumped_sums_over_the_partitions() {
        let mut m = transient(1);
        m.materials[0].insert("Density", Value::real(3.0));
        m.bodies[0].insert("Calculate Inertial Moment", Value::Logical(true));
        let (mesh, mut sim) = run(m).unwrap();
        let old = sim.model.simulation.real("res: potential / bodyforce 1").unwrap();
        assert!(sim.model.simulation.get("res: inertial moment").is_none());
        let mut solver = MagnetoDynamics2DSteady::default();
        with_ctx(&mesh, &mut sim, &Twin { max: 10.0 }, |ctx| solver.calculate_lumped(ctx, 0.1, true)).unwrap();
        let res = |k: &str| sim.model.simulation.real(k).unwrap();
        close(res("res: area / bodyforce 1"), 2.0, 1e-12);
        close(res("res: potential / bodyforce 1"), old, 1e-12);
        close(res("res: inertial volume"), 2.0, 1e-12);
        // 3 INT r over the unit square, twice.
        close(res("res: inertial moment"), 2.0 * 3.0 * 0.765_195_716, 1e-3);
        assert_eq!(res("res: air gap torque"), 0.0);
        // The inertia is computed once.
        sim.model.simulation.insert("res: inertial moment", Value::real(0.0));
        with_ctx(&mesh, &mut sim, &Twin { max: 10.0 }, |ctx| solver.calculate_lumped(ctx, 0.1, true)).unwrap();
        assert_eq!(sim.model.simulation.real("res: inertial moment"), Some(0.0));
    }
}
