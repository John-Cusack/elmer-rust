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
//! [`init_section`] is `MagnetoDynamics2D_Init` (one DOF, default variable
//! `Potential`). Refused: H-B curves, reluctivity functions, London
//! equations in a steady-state run, velocities, coils in a steady-state run, handle assembly, mortar BCs,
//! `Magnetic Flux Density` BCs, torque control and the lumped quantities of
//! `CalculateLumpedTransient` (`R Inner`, `Rotor Radius`, `Calculate
//! Potential`).

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::mgdyn2d::{interp, points, reluctivity};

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
        "handle assembly",
        "skip degenerate elements",
        "constant mass matrix",
        "store basis functions",
        "solve adjoint equation",
    ] {
        if p.logical(k) == Some(true) {
            return Err(unsupported(format!("solver option '{k}'")));
        }
    }
    if p.get("nonlinear system torque tolerance").is_some() {
        return Err(unsupported("'Nonlinear System Torque Tolerance'"));
    }
    let m = &ctx.sim.model;
    for mat in &m.materials {
        for k in ["h-b curve", "london lambda", "reluctivity function"] {
            // London Lambda is ported in a transient run only.
            if mat.get(k).is_some() && !(transient && k == "london lambda") {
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
    if m.bodies.iter().any(|b| b.logical("calculate inertial moment") == Some(true)) {
        return Err(unsupported("'Calculate Inertial Moment' (CalculateLumpedTransient)"));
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
        if m.body_forces.iter().any(|b| b.logical("calculate potential") == Some(true)) {
            return Err(unsupported("'Calculate Potential' in a transient run (CalculateLumpedTransient)"));
        }
    }
    for bc in &m.boundary_conditions {
        if has_prefix(bc, "magnetic flux density") {
            return Err(unsupported("Magnetic Flux Density BC (SetMagneticFluxDensityBC)"));
        }
    }
    Ok(())
}

impl MagnetoDynamics2DSteady {
    /// `CalculateLumpedTransient()` (MagnetoDynamics2D.F90:456), steady
    /// state: the area and mean `dA/dt` (zero) of each body force with
    /// `Calculate Potential`, the air gap torque (`R Inner`/`R Outer` of a
    /// body, or `Rotor Radius`) and, on the first call with a torque, the
    /// (zero) inertial volume and moment; stored as `res:` values of the
    /// simulation.
    fn calculate_lumped(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        ctx.info(CALLER, "Calculating lumped parameters", 8);
        let m = &ctx.sim.model;
        let any_body = |k: &str| m.bodies.iter().find_map(|b| b.real(k));
        let (rinner, router, rmean, rdiff, have_range, calc_torque) = match any_body("r inner") {
            Some(ri) => {
                let ro = any_body("r outer")
                    .ok_or_else(|| SolverError::fatal(CALLER, "Requested property > r outer < not found in any body"))?;
                (ri, ro, (ri + ro) / 2.0, ro - ri, true, true)
            }
            None => match m.simulation.real("rotor radius") {
                Some(rm) => {
                    let rd = m.simulation.real("rotor air gap width").unwrap_or(1.0e-3 * rm);
                    (0.0, 0.0, rm, rd, false, true)
                }
                None => (0.0, 0.0, 0.0, 0.0, false, false),
            },
        };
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
        if !self.visited && calc_torque {
            let mut sel = vec![false; elems.len()];
            for (i, &e) in elems.iter().enumerate() {
                let xyz = xyz_of(ctx, e);
                let n = xyz.len() as f64;
                if have_range {
                    let x = xyz.iter().map(|c| c[0]).sum::<f64>() / n;
                    let y = xyz.iter().map(|c| c[1]).sum::<f64>() / n;
                    let r = (x * x + y * y).sqrt();
                    sel[i] = r >= rinner && r <= router;
                } else {
                    sel[i] = xyz.iter().any(|c| ((c[0] * c[0] + c[1] * c[1]).sqrt() - rmean).abs() < rdiff / 2.0);
                }
            }
            let count = sel.iter().filter(|&&b| b).count();
            ctx.info(CALLER, &format!("Number of elements to compute torque: {count}"), 4);
            self.torque_elem = sel;
        }
        let (mut torq, mut torq_area) = (0.0f64, 0.0f64);
        let (mut a, mut u) = (vec![0.0f64; nbf], vec![0.0f64; nbf]);
        let pot = {
            let f = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
            let perm = f.perm.ok_or_else(|| SolverError::fatal(CALLER, "the solver variable has no permutation"))?.to_vec();
            (perm, f.values.to_vec())
        };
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
            let this_torque = calc_torque && self.torque_elem.get(i).copied().unwrap_or(false);
            if bfid.is_none() && !this_torque {
                continue;
            }
            let xyz = xyz_of(ctx, e);
            let n = xyz.len();
            let sol: Vec<f64> =
                el.nodes.iter().map(|&k| pot.0.get(k as usize).filter(|&&s| s != NO_DOF).map_or(0.0, |&s| pot.1[s as usize])).collect();
            for pt in points(el.etype, &xyz, false)? {
                let weight = pt.s_detj;
                let basis = &pt.basis[..n];
                let x: f64 = (0..n).map(|k| xyz[k][0] * basis[k]).sum();
                let y: f64 = (0..n).map(|k| xyz[k][1] * basis[k]).sum();
                let r = (x * x + y * y).sqrt();
                if let Some(b) = bfid {
                    // dPot = (POT - pPOT)/dt: zero in steady state.
                    a[b] += weight;
                    u[b] += weight * (0..n).map(|k| 0.0 * basis[k]).sum::<f64>();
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
            }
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
                    let periods = ctx.sim.model.simulation.integer("rotor periods").unwrap_or(0);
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
            elmer_solver::results::add_result(sim, "res: inertial volume", 0.0);
            elmer_solver::results::add_result(sim, "res: inertial moment", 0.0);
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

impl Solver for MagnetoDynamics2DSteady {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        check_supported(ctx, transient)?;
        if transient && ctx.sim.slots[slot_index(ctx)].time_order != 1 {
            return Err(unsupported("a transient run of time order other than 1"));
        }
        // DefaultStart, in a transient run (the steady-state path is kept
        // as it was).
        if transient {
            ctx.info(CALLER, "------------------------------------------------", 4);
            ctx.info(CALLER, "Solving equation for magnetic vector potential", 4);
            ctx.info(CALLER, "------------------------------------------------", 4);
            ctx.default_start()?;
        }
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
        for _ in 0..max_iter {
            ctx.default_initialize()?;
            for &e in &elems {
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
                    (true, Some(v)) => Some(crate::zirka::local_solution(ctx, v, e)),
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
            self.calculate_lumped(ctx)?;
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
        if transient {
            ctx.default_finish()?;
        }
        Ok(())
    }
}

/// The slot of the running solver.
fn slot_index(ctx: &SolverCtx<'_>) -> usize {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().position(|s| s.id == id).expect("every solver has a slot")
}
