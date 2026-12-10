// SPDX-License-Identifier: LGPL-2.1-or-later
//! The lumped values the 3D AV solvers leave in the Simulation section for
//! SaveScalars: `CalculateLumpedParameters` and `CalculateLumpedSurface` of
//! `WhitneyAVSolver` (WhitneyAVSolver.F90:1457-1949) and `CalculateLumped`
//! of `WhitneyAVHarmonicSolver` (WhitneyAVHarmonicSolver.F90:845-1228).
//!
//! The steady one follows the 2D solver: a torque from `r inner` / `r
//! outer` of a body or the Simulation's `Rotor Radius`, corrected by the
//! cylinder's volume over the integrated one, and the inertia of the
//! rotor with it at the first call. The harmonic one sums Arkkio's formula
//! over the bodies' own radii, without a correction, and takes the moment
//! of inertia on its own.

use std::collections::HashMap;

use elmer_core::{ElemId, ElementType, ParamMap, Params, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_fe::quadrature::GaussRule;
use elmer_solver::fortran_fmt::es;
use elmer_solver::results::add_result;
use elmer_solver::{SolverCtx, SolverError};

use crate::material::PI;

/// `PI*4.0d-7`.
const MU0: f64 = PI * 4.0e-7;

/// What `CalculateLumpedParameters` SAVEs between its calls.
#[derive(Default)]
pub struct SteadyLumped {
    visited: bool,
    torque_elem: Vec<bool>,
    /// `zmin` and `zmax` of the torque elements.
    z: (f64, f64),
    ctorq: f64,
}

fn any_body(ctx: &SolverCtx<'_>, key: &str) -> Result<Option<f64>, SolverError> {
    for b in &ctx.sim.model.bodies {
        if let Some(v) = ctx.creal(b, key)? {
            return Ok(Some(v));
        }
    }
    Ok(None)
}

fn any_true(sections: &[ParamMap], key: &str) -> bool {
    sections.iter().any(|s| s.logical(key) == Some(true))
}

/// `GetLocalSolution` of the solver's own variable: the DOFs of an element
/// in the framework layout, or in the solver's own ([`crate::layout`])
/// where the simulation has none.
struct Potential {
    own: Option<HashMap<u32, Vec<u32>>>,
    degree: u8,
    caller: &'static str,
}

/// An element with its DOFs.
struct Elem {
    etype: ElementType,
    xyz: Vec<[f64; 3]>,
    gindex: Vec<i64>,
    slots: Vec<u32>,
    flips: Vec<bool>,
}

/// `ElementInfo` with the edge basis at one point: `np` is the number of
/// nodal DOFs before the edge ones.
struct Point {
    np: usize,
    weight: f64,
    basis: Vec<f64>,
    dbasis: Vec<[f64; 3]>,
    w: Vec<[f64; 3]>,
    curl: Vec<[f64; 3]>,
}

impl Potential {
    fn new(ctx: &SolverCtx<'_>, harmonic: bool, caller: &'static str) -> Result<Self, SolverError> {
        let sp = ctx.params();
        let own = if ctx.solver_dofs().is_some() {
            None
        } else {
            let case = crate::Case::from_view(ctx.mesh, &ctx.sim.model);
            let with_v = harmonic || crate::steady::scalar_potential(&case, sp);
            let lay = crate::layout::AvLayout::build(&case, ctx.solver_id(), with_v)?;
            Some(lay.active.iter().map(|&e| e as u32).zip(lay.elem_dofs).collect())
        };
        Ok(Self { own, degree: crate::piola::degree(sp), caller })
    }

    fn elem(&self, ctx: &SolverCtx<'_>, e: ElemId) -> Elem {
        let el = ctx.mesh.element(e);
        let mut slots = Vec::new();
        match &self.own {
            Some(m) => slots.extend(m.get(&e.0).into_iter().flatten()),
            None => ctx.element_slots(e, &mut slots),
        }
        Elem {
            etype: el.etype,
            xyz: el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect(),
            gindex: el.nodes.iter().map(|&k| k as i64 + 1).collect(),
            slots,
            flips: ctx.conforming_flips(e).unwrap_or_default(),
        }
    }

    /// Component `k` of `dofs` in `values` at the element's DOFs.
    fn local(&self, el: &Elem, values: &[f64], dofs: usize, k: usize) -> Vec<f64> {
        el.slots
            .iter()
            .enumerate()
            .map(|(i, &s)| {
                let v = if s == NO_DOF { 0.0 } else { values.get(s as usize * dofs + k).copied().unwrap_or(0.0) };
                if el.flips.get(i).copied().unwrap_or(false) {
                    -v
                } else {
                    v
                }
            })
            .collect()
    }

    /// `EdgeElementGaussPoints` (Integration.F90:3358), which `GaussPoints`
    /// takes wherever `EdgeBasisDegree` is given.
    fn rule(&self, code: u16) -> Result<GaussRule, SolverError> {
        if self.degree == 0 {
            Ok(crate::local::edge_rule(code)?)
        } else {
            crate::calcfields2d::piola_rule(code, self.degree)
        }
    }

    fn point(&self, el: &Elem, uvw: [f64; 3], s: f64) -> Result<Point, SolverError> {
        let (ev, basis, dbasis) = crate::piola::edge_info(el.etype, &el.xyz, &el.gindex, uvw, self.degree)?;
        let np = match el.slots.len().checked_sub(ev.dofs) {
            Some(p) if p == 0 || p == el.xyz.len() => p,
            _ => return Err(SolverError::fatal(self.caller, "the element DOFs do not match its edge basis")),
        };
        Ok(Point { np, weight: s * ev.det, basis, dbasis, w: ev.edge, curl: ev.curl })
    }
}

/// `SUM(x * M(:,c))`.
fn col(x: &[f64], m: &[[f64; 3]], c: usize) -> f64 {
    let mut s = 0.0;
    for (x, m) in x.iter().zip(m) {
        s += x * m[c];
    }
    s
}

fn sum_prod(a: &[f64], b: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for (a, b) in a.iter().zip(b) {
        s += a * b;
    }
    s
}

/// `x`, `y` and `r` at a point of the element.
fn radius(xyz: &[[f64; 3]], basis: &[f64]) -> (f64, f64, f64) {
    let x = sum_prod(basis, xyz.iter().map(|p| p[0]));
    let y = sum_prod(basis, xyz.iter().map(|p| p[1]));
    (x, y, (x * x + y * y).sqrt())
}

/// The distance of the element's centre from the z axis.
fn centre_radius(xyz: &[[f64; 3]]) -> f64 {
    let n = xyz.len() as f64;
    let x = xyz.iter().map(|p| p[0]).sum::<f64>() / n;
    let y = xyz.iter().map(|p| p[1]).sum::<f64>() / n;
    (x * x + y * y).sqrt()
}

/// `W` at a point: `[0, 0, 1]`, or `MATMUL(Wpot(1:n), dBasisdx(1:n,:))`.
fn direction(wpot: Option<&[f64]>, dbasis: &[[f64; 3]]) -> [f64; 3] {
    wpot.map_or([0.0, 0.0, 1.0], |p| std::array::from_fn(|c| col(p, dbasis, c)))
}

/// `SUM(x(np+1:nd) * MATMUL(WBasis(1:nd-np,:), w))`.
fn along(x: &[f64], w_basis: &[[f64; 3]], w: &[f64; 3]) -> f64 {
    sum_prod(x, w_basis.iter().map(|b| b[0] * w[0] + b[1] * w[1] + b[2] * w[2]))
}

/// `GetLocalSolution(Wpot, 'W', UElement=Element)`; `None` without a value
/// `above` at a node (`WbaseFound`).
fn w_potential(ctx: &SolverCtx<'_>, caller: &str, e: ElemId, above: f64) -> Result<Option<Vec<f64>>, SolverError> {
    let Some(id) = ctx.sim.vars.id("w") else { return Ok(None) };
    if ctx.sim.vars.by_id(id).dofs != 1 {
        return Err(SolverError::Unsupported(format!("{caller}: 'Calculate Potential' with a 'W' of several components")));
    }
    let w = crate::wsolve::local_field_of(ctx, id, e)?;
    Ok(w.iter().any(|v| v.abs() > above).then_some(w))
}

/// The body force of `e` (0-based) when it asks for its potential.
fn potential_force(ctx: &SolverCtx<'_>, e: ElemId) -> Option<usize> {
    let bp = ctx.body_params(e)?;
    let on = bp.body_force?.logical("calculate potential") == Some(true);
    let id = bp.body.integer("body force")?;
    on.then_some(usize::try_from(id).ok()?.checked_sub(1)?)
}

fn sum(ctx: &SolverCtx<'_>, v: &mut [f64]) {
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(v);
    }
}

/// Bulk elements of `GetActiveElement`.
fn active(ctx: &SolverCtx<'_>) -> Vec<ElemId> {
    let nb = ctx.mesh.n_bulk();
    ctx.active_elements().filter(|e| (e.0 as usize) < nb).collect()
}

/// `ParEnv % ActiveComm = ParallelSlicesComm()`: the sums of a run split
/// in time go over another communicator.
fn refuse_time_slices(ctx: &SolverCtx<'_>, caller: &str) -> Result<(), SolverError> {
    if ctx.comm.size() > 1 && ctx.sim.model.simulation.integer("number of times").unwrap_or(0) > 1 {
        return Err(SolverError::Unsupported(format!("{caller}: lumped parameters with 'Number Of Times' (ParallelSlicesComm)")));
    }
    Ok(())
}

/// `AxialForceSurf` (WhitneyAVSolver.F90:1898, WhitneyAVHarmonicSolver.F90:
/// 1124) over the boundary elements with `Calculate Axial Force`, one
/// value per component of the solution: `SUM(Bx Bz x/r + By Bz y/r) / mu0`
/// with `B` of the parent element. The edge values are `POT(n+1:nd)` with
/// the parent's node count, also where the solver has no nodal DOFs.
fn axial_force_surface(ctx: &SolverCtx<'_>, pot: &Potential, values: &[f64], dofs: usize) -> Result<Vec<f64>, SolverError> {
    let mut u = vec![0.0f64; dofs];
    let fe = |m: String| SolverError::fatal(pot.caller, m);
    let mut status = MetricStatus::default();
    for b in ctx.boundary_elements() {
        if ctx.bc_params(b).and_then(|bc| bc.logical("calculate axial force")) != Some(true) {
            continue;
        }
        let el = ctx.mesh.element(b);
        let code = el.etype.0;
        let parent = el.parents[0].or(el.parents[1]).ok_or_else(|| fe("'Calculate Axial Force' on a boundary element without a parent".into()))?;
        let pel = pot.elem(ctx, parent);
        // With the p-reference rule ElementInfo and GetParentUVW read the
        // points as standard ones; the two agree only for a brick's face.
        let same_reference = pot.degree == 0 || (code == 404 && pel.etype.0 == 808);
        if !matches!(code, 303 | 404) || !same_reference {
            return Err(SolverError::Unsupported(format!(
                "{}: 'Calculate Axial Force' on element type {code} of a parent {} with this basis",
                pot.caller, pel.etype.0
            )));
        }
        let rule = if pot.degree == 0 {
            crate::local::edge_rule(code)?
        } else {
            elmer_fe::quadrature::gauss_points(el.etype, Some(9)).map_err(|e| fe(e.to_string()))?
        };
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let def = elmer_fe::element_type(code).map_err(|e| fe(e.to_string()))?;
        let pdef = elmer_fe::element_type(pel.etype.0).map_err(|e| fe(e.to_string()))?;
        let pnodes = ctx.mesh.element(parent).nodes;
        let n = pnodes.len();
        let sol: Vec<Vec<f64>> = (0..dofs).map(|k| pot.local(&pel, values, dofs, k)).collect();
        for t in 0..rule.len() {
            let mut be = elmer_core::BasisEval::default();
            elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be)
                .map_err(|e| fe(e.to_string()))?;
            let uvw = crate::bsolver::parent_uvw(el.nodes, pnodes, pdef, &be.basis)?;
            let pt = pot.point(&pel, uvw, 1.0)?;
            let (x, y, r) = radius(&pel.xyz, &pt.basis[..n]);
            let (x, y) = (x / r, y / r);
            for (u, sol) in u.iter_mut().zip(&sol) {
                let a = sol.get(n..).unwrap_or(&[]);
                let [bx, by, bz] = [0, 1, 2].map(|c| col(a, &pt.curl, c));
                *u += rule.s[t] * be.det_j * (bx * bz * x + by * bz * y) / MU0;
            }
        }
    }
    sum(ctx, &mut u);
    Ok(u)
}

/// `CalculateLumpedParameters()` (WhitneyAVSolver.F90:1493-1890), with the
/// step size `dt` of `dA/dt`.
pub fn steady(ctx: &mut SolverCtx<'_>, st: &mut SteadyLumped, dt: f64) -> Result<(), SolverError> {
    const CALLER: &str = "WhitneyAVSolver";
    let sim = &ctx.sim.model.simulation;
    let (rinner, router, rmean, rdiff, have_range, calc_torque) = match any_body(ctx, "r inner")? {
        Some(ri) => {
            let ro = any_body(ctx, "r outer")?.unwrap_or(0.0);
            (ri, ro, (ri + ro) / 2.0, ro - ri, true, true)
        }
        None => match ctx.creal(sim, "rotor radius")? {
            Some(rm) => (0.0, 0.0, rm, ctx.creal(sim, "rotor air gap width")?.unwrap_or(f64::from(1.0e-3f32) * rm), false, true),
            None => (0.0, 0.0, 0.0, 0.0, false, false),
        },
    };
    let calc_pot = any_true(&ctx.sim.model.body_forces, "calculate potential");
    let calc_inert = calc_torque && !st.visited;
    if !(calc_torque || calc_pot) {
        return Ok(());
    }
    refuse_time_slices(ctx, CALLER)?;
    let nbf = ctx.sim.model.body_forces.len();
    let pot = Potential::new(ctx, false, CALLER)?;
    let elems = active(ctx);

    if !st.visited && calc_torque {
        let (mut zmin, mut zmax) = (f64::MAX, -f64::MAX);
        st.torque_elem = vec![false; elems.len()];
        for (sel, &e) in st.torque_elem.iter_mut().zip(&elems) {
            let xyz = pot.elem(ctx, e).xyz;
            *sel = if have_range {
                let r = centre_radius(&xyz);
                r >= rinner && r <= router
            } else {
                xyz.iter().any(|p| ((p[0] * p[0] + p[1] * p[1]).sqrt() - rmean).abs() < rdiff / 2.0)
            };
            if *sel {
                for p in &xyz {
                    zmin = zmin.min(p[2]);
                    zmax = zmax.max(p[2]);
                }
            }
        }
        let mut count = [st.torque_elem.iter().filter(|&&s| s).count() as f64];
        sum(ctx, &mut count);
        ctx.info(CALLER, &format!("Number of elements to compute torque: {}", count[0] as i64), 4);
        let mut z = [-zmin, zmax];
        if ctx.comm.size() > 1 {
            ctx.comm.max_f64(&mut z);
        }
        st.z = (-z[0], z[1]);
        ctx.info(CALLER, &format!("Torque compute range in z-direction{}{}", es(st.z.0, 12, 3), es(st.z.1, 12, 3)), 4);
    }

    let (mut torq, mut torq_area, mut axial) = (0.0f64, 0.0f64, 0.0f64);
    let (mut imoment, mut ia) = (0.0f64, 0.0f64);
    let (mut a, mut u) = (vec![0.0f64; nbf], vec![0.0f64; nbf]);
    let surface = calc_torque && any_true(&ctx.sim.model.boundary_conditions, "calculate axial force");
    let mut axial_surf = 0.0;
    {
        let ctx: &SolverCtx<'_> = ctx;
        let id = ctx.solver_id();
        let slot = ctx.sim.slots.iter().find(|s| s.id == id).ok_or_else(|| SolverError::fatal(CALLER, "solver slot not found"))?;
        let var = slot.variable.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
        let var = ctx.sim.vars.by_id(var);
        // `GetLocalSolution(..., tstep=-k)`: the current values without
        // that time level.
        let prev = |k: usize| var.prev_values.get(k - 1).map_or(&var.values[..], |v| &v[..]);
        let first_order = slot.order < 2 || ctx.scalar("timestep").unwrap_or(0.0).round() as i64 <= 2;
        for (i, &e) in elems.iter().enumerate() {
            let bfid = if calc_pot { potential_force(ctx, e) } else { None };
            let this_inert = calc_inert && ctx.body_params(e).and_then(|b| b.body.logical("calculate inertial moment")) == Some(true);
            let this_torque = calc_torque && st.torque_elem.get(i).copied().unwrap_or(false);
            if bfid.is_none() && !this_inert && !this_torque {
                continue;
            }
            let el = pot.elem(ctx, e);
            let n = el.xyz.len();
            let sol = pot.local(&el, &var.values, 1, 0);
            let mut wpot = None;
            let mut dpot = Vec::new();
            if bfid.is_some() {
                let p1 = pot.local(&el, prev(1), 1, 0);
                dpot = if first_order {
                    sol.iter().zip(&p1).map(|(s, p)| (s - p) / dt).collect()
                } else {
                    let p2 = pot.local(&el, prev(2), 1, 0);
                    (0..sol.len()).map(|k| (1.5 * sol[k] - 2.0 * p1[k] + 0.5 * p2[k]) / dt).collect()
                };
                wpot = w_potential(ctx, CALLER, e, 1.0e-20)?;
            }
            let density = match ctx.body_params(e).and_then(|b| b.material) {
                Some(m) if this_inert => ctx.real_at_nodes(m, "density", e)?.unwrap_or_else(|| vec![0.0; n]),
                _ => vec![0.0; n],
            };
            let rule = pot.rule(el.etype.0)?;
            for t in 0..rule.len() {
                let pt = pot.point(&el, [rule.u[t], rule.v[t], rule.w[t]], rule.s[t])?;
                let (np, weight) = (pt.np, pt.weight);
                let (x, y, r) = radius(&el.xyz, &pt.basis[..n]);
                if let Some(b) = bfid {
                    let w = direction(wpot.as_deref(), &pt.dbasis[..n]);
                    a[b] += weight;
                    u[b] += weight * along(&dpot[np..], &pt.w, &w);
                }
                if this_torque {
                    let [bx, by, bz] = [0, 1, 2].map(|c| col(&sol[np..], &pt.curl, c));
                    let br = x / r * bx + y / r * by;
                    let bp = -(y / r * bx) + x / r * by;
                    torq += weight * r * br * bp / (MU0 * rdiff);
                    torq_area += weight;
                    axial += weight * (bx * bz * x / r + by * bz * y / r) / (MU0 * rdiff);
                }
                if this_inert && r < rmean {
                    let rho = sum_prod(&density, pt.basis.iter().copied());
                    if rho > f64::EPSILON {
                        ia += weight;
                        imoment += weight * r * rho;
                    }
                }
            }
        }
        if surface {
            axial_surf = axial_force_surface(ctx, &pot, &var.values, 1)?[0];
        }
        sum(ctx, &mut a);
        sum(ctx, &mut u);
    }

    if calc_pot {
        potentials(&mut ctx.sim.model.simulation, &a, &[("Potential", &u)]);
    }
    if calc_torque {
        if !st.visited {
            ctx.info(CALLER, &format!("Air gap initial torque:{}", es(torq, 15, 4)), 6);
            let mut area = [torq_area];
            sum(ctx, &mut area);
            st.ctorq = 1.0;
            if area[0] > f64::EPSILON {
                st.ctorq = 2.0 * PI * rmean * rdiff * (st.z.1 - st.z.0) / area[0];
                ctx.info(CALLER, &format!("Air gap correction initial:{:8.4}", st.ctorq), 4);
                let periods = ctx.sim.model.simulation.integer("rotor periods").unwrap_or(0);
                if periods > 1 {
                    ctx.info(CALLER, &format!("Air gap correction rotor periods: {periods}"), 4);
                    st.ctorq /= f64::from(periods);
                }
            }
            ctx.info(CALLER, &format!("Air gap correction:{:8.4}", st.ctorq), 4);
        }
        let mut f = [st.ctorq * torq, st.ctorq * axial];
        sum(ctx, &mut f);
        ctx.info(CALLER, &format!("Air gap torque:{}", es(f[0], 15, 4)), 5);
        let sim = &mut ctx.sim.model.simulation;
        add_result(sim, "res: air gap torque", f[0]);
        add_result(sim, "res: Axial Force(vol)", f[1]);
        if surface {
            add_result(sim, "res: Axial force(surf)", axial_surf);
        }
    }
    if calc_inert {
        let mut v = [imoment, ia];
        sum(ctx, &mut v);
        if v[0] > f64::EPSILON {
            ctx.info(CALLER, &format!("Inertial volume:{}", es(v[1], 15, 4)), 7);
            ctx.info(CALLER, &format!("Inertial moment:{}", es(v[0], 15, 4)), 7);
        }
        let sim = &mut ctx.sim.model.simulation;
        add_result(sim, "res: inertial volume", v[1]);
        add_result(sim, "res: inertial moment", v[0]);
    }
    st.visited = true;
    Ok(())
}

/// The mean potentials and the area of each body force with one.
fn potentials(sim: &mut ParamMap, area: &[f64], u: &[(&str, &[f64])]) {
    for (i, &a) in area.iter().enumerate() {
        if a > 0.0 {
            for (name, u) in u {
                add_result(sim, &format!("res: {name} / bodyforce {}", i + 1), u[i] / a);
            }
            add_result(sim, &format!("res: area / bodyforce {}", i + 1), a);
        }
    }
}

/// `CalculateLumped(Model % NumberOfBodyForces)`
/// (WhitneyAVHarmonicSolver.F90:845-964).
pub fn harmonic(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "WhitneyAVHarmonicSolver";
    let m = &ctx.sim.model;
    let calc_torque = m.bodies.iter().any(|b| b.get("r inner").is_some());
    let calc_pot = any_true(&m.body_forces, "calculate potential");
    let calc_inertia = any_true(&m.bodies, "calculate inertial moment");
    if !(calc_torque || calc_pot || calc_inertia) {
        return Ok(());
    }
    let surface = any_true(&m.boundary_conditions, "calculate axial force");
    let nbf = m.body_forces.len();
    let pot = Potential::new(ctx, true, CALLER)?;
    let (mut torq, mut zforce, mut zzforce) = ([0.0f64; 2], [0.0f64; 2], Vec::new());
    let (mut imoment, mut ia) = (0.0f64, 0.0f64);
    let (mut a, mut u_re, mut u_im) = (vec![0.0f64; nbf], vec![0.0f64; nbf], vec![0.0f64; nbf]);
    {
        let ctx: &SolverCtx<'_> = ctx;
        let values = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?.values;
        let mut status = MetricStatus::default();
        for e in active(ctx) {
            let Some(bp) = ctx.body_params(e) else { continue };
            let el = pot.elem(ctx, e);
            let n = el.xyz.len();
            // Torque and AxialForce: an element whose centre is between the
            // radii of its own body.
            let mut gap = None;
            if calc_torque {
                let r0 = ctx.creal(bp.body, "r inner")?.unwrap_or(0.0);
                if let Some(r1) = ctx.creal(bp.body, "r outer")? {
                    let r = centre_radius(&el.xyz);
                    if !(r < r0 || r > r1) {
                        gap = Some(MU0 * (r1 - r0));
                    }
                }
            }
            let bfid = if calc_pot { potential_force(ctx, e) } else { None };
            if gap.is_some() || bfid.is_some() {
                let sol = [0, 1].map(|k| pot.local(&el, values, 2, k));
                let (omega, wpot) = match bfid {
                    Some(_) => (crate::avharmonic::angular_frequency(ctx, e)?, w_potential(ctx, CALLER, e, 0.0)?),
                    None => (0.0, None),
                };
                let rule = pot.rule(el.etype.0)?;
                for t in 0..rule.len() {
                    let pt = pot.point(&el, [rule.u[t], rule.v[t], rule.w[t]], rule.s[t])?;
                    let sol = sol.each_ref().map(|s| &s[pt.np..]);
                    if let Some(c) = gap {
                        let (x, y, r) = radius(&el.xyz, &pt.basis[..n]);
                        for k in 0..2 {
                            let [bx, by, bz] = [0, 1, 2].map(|c| col(sol[k], &pt.curl, c));
                            let br = x / r * bx + y / r * by;
                            let bp = -(y / r * bx) + x / r * by;
                            torq[k] += pt.weight * r * (br * bp) / c;
                            zforce[k] += pt.weight * (bx * bz * (x / r) + by * bz * (y / r)) / c;
                        }
                    }
                    if let Some(b) = bfid {
                        // `POTC = im*Omega*CMPLX(POT(1,:), POT(2,:))`.
                        let w = direction(wpot.as_deref(), &pt.dbasis[..n]);
                        a[b] += pt.weight;
                        u_re[b] += pt.weight * (-omega * along(sol[1], &pt.w, &w));
                        u_im[b] += pt.weight * (omega * along(sol[0], &pt.w, &w));
                    }
                }
            }
            // InertialMoment: the nodal rule of the element.
            if calc_inertia && bp.body.logical("calculate inertial moment") == Some(true) {
                let Some(density) = bp.material.map(|m| ctx.real_at_nodes(m, "density", e)).transpose()?.flatten() else { continue };
                let fe = |e: elmer_fe::FeError| SolverError::fatal(CALLER, e.to_string());
                let def = elmer_fe::element_type(el.etype.0).map_err(fe)?;
                let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(fe)?;
                for t in 0..rule.len() {
                    let mut be = elmer_core::BasisEval::default();
                    elmer_fe::info::element_info(def, &el.xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be).map_err(fe)?;
                    let (_, _, r) = radius(&el.xyz, &be.basis[..n]);
                    ia += rule.s[t] * be.det_j;
                    imoment += rule.s[t] * be.det_j * r * sum_prod(&density, be.basis.iter().copied());
                }
            }
        }
        if surface {
            zzforce = axial_force_surface(ctx, &pot, values, 2)?;
        }
        for v in [&mut a[..], &mut u_re, &mut u_im, &mut torq, &mut zforce] {
            sum(ctx, v);
        }
    }
    let mut inertia = [ia, imoment];
    sum(ctx, &mut inertia);
    let sim = &mut ctx.sim.model.simulation;
    if calc_pot {
        potentials(sim, &a, &[("Potential re", &u_re), ("Potential im", &u_im)]);
    }
    if calc_torque {
        add_result(sim, "res: Air Gap Torque re", torq[0]);
        add_result(sim, "res: Air Gap Torque im", torq[1]);
        add_result(sim, "res: Axial force(vol) re", zforce[0]);
        add_result(sim, "res: Axial force(vol) im", zforce[1]);
    }
    if surface {
        add_result(sim, "res: Axial force(surf) re", zzforce[0]);
        add_result(sim, "res: Axial force(surf) im", zzforce[1]);
    }
    if calc_inertia {
        add_result(sim, "res: Inertial Volume", inertia[0]);
        add_result(sim, "res: Inertial Moment", inertia[1]);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{NullLogger, SerialComm, Value};
    use elmer_solver::{Model, Simulation, Solver, SolverRegistry};

    /// The fields of the test: `A = B x X / 2`, which the Whitney basis
    /// holds exactly; the imaginary part has its own `B`.
    const B: [[f64; 3]; 2] = [[0.7, -1.3, 2.0], [0.4, 0.9, -0.6]];
    const DT: f64 = 2.0;
    const OMEGA: f64 = 3.0;

    fn a_of(b: &[f64; 3], x: &[f64; 3]) -> [f64; 3] {
        crate::local::cross(b, x).map(|v| 0.5 * v)
    }

    /// Stores the exact edge values of `A`, then lumps.
    struct Exact {
        dofs: usize,
        st: SteadyLumped,
    }

    impl Solver for Exact {
        fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
            let case = crate::Case::from_view(ctx.mesh, &ctx.sim.model);
            let with_v = self.dofs == 2 || crate::steady::scalar_potential(&case, ctx.params());
            let lay = crate::layout::AvLayout::build(&case, ctx.solver_id(), with_v)?;
            let mut v = vec![0.0; lay.n() * self.dofs];
            for (&e, dofs) in lay.active.iter().zip(&lay.elem_dofs) {
                let el = &case.mesh.bulk[e];
                let np = if with_v { el.nodes.len() } else { 0 };
                for (&[i, j], &s) in crate::topology::edge_map(el.code / 100).iter().zip(&dofs[np..]) {
                    let (p, q) = (el.nodes[i].min(el.nodes[j]), el.nodes[i].max(el.nodes[j]));
                    let (p, q) = (case.mesh.nodes[p as usize], case.mesh.nodes[q as usize]);
                    let mid = std::array::from_fn(|c| 0.5 * (p[c] + q[c]));
                    for k in 0..self.dofs {
                        let a = a_of(&B[k], &mid);
                        v[self.dofs * s as usize + k] = (0..3).map(|c| a[c] * (q[c] - p[c])).sum();
                    }
                }
            }
            let n = v.len();
            crate::solver::store_solution(ctx, self.dofs == 2, None, v, &lay.node_slot, (lay.n_nodal, false), lay.edges.n, self.dofs)?;
            if self.dofs == 2 {
                return harmonic(ctx);
            }
            let id = ctx.solver_id();
            let var = ctx.sim.slots.iter().find(|s| s.id == id).and_then(|s| s.variable).unwrap();
            ctx.sim.vars.by_id_mut(var).prev_values = vec![vec![0.0; n]];
            steady(ctx, &mut self.st, DT)
        }
    }

    fn section(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    fn mesh(code: u16) -> elmer_mesh::Mesh {
        let nodes: Vec<[f64; 3]> = if code == 808 {
            vec![
                [1.0, 0.5, 0.0],
                [2.0, 0.5, 0.0],
                [2.0, 1.5, 0.0],
                [1.0, 1.5, 0.0],
                [1.0, 0.5, 2.0],
                [2.0, 0.5, 2.0],
                [2.0, 1.5, 2.0],
                [1.0, 1.5, 2.0],
            ]
        } else {
            vec![[1.0, 0.5, 0.0], [2.0, 0.6, 0.1], [1.2, 1.5, 0.0], [1.1, 0.7, 2.0]]
        };
        let face: Vec<u32> = if code == 808 { vec![0, 1, 2, 3] } else { vec![0, 1, 2] };
        elmer_mesh::Mesh {
            dim: 3,
            max_dim: 3,
            node_tags: (1..=nodes.len() as i32).collect(),
            bulk: vec![elmer_mesh::Elem { code, body: 1, nodes: (0..nodes.len() as u32).collect(), tag: 1, edges: Vec::new() }],
            boundary: vec![elmer_mesh::BoundElem {
                code: if code == 808 { 404 } else { 303 },
                constraint: 1,
                parents: [Some(0), None],
                nodes: face,
                tag: 1,
                edges: Vec::new(),
            }],
            nodes,
            edges: None,
        }
    }

    /// The `res:` values of a run over one element.
    fn run(code: u16, harmonic: bool, body: &[(&str, Value)], sim: &[(&str, Value)]) -> impl Fn(&str) -> Option<f64> {
        let yes = || Value::Logical(true);
        let mut solver = vec![("Equation", Value::Str("av".into())), ("Procedure", Value::Str("Test Exact".into()))];
        solver.push(("Variable", Value::Str(if harmonic { "P[Pre:1 Pim:1]" } else { "P" }.into())));
        let mut b = vec![("Equation", Value::Integer(vec![1])), ("Material", Value::Integer(vec![1])), ("Body Force", Value::Integer(vec![1]))];
        b.extend(body.iter().cloned());
        let mut s = vec![("Simulation Type", Value::Str("Steady".into())), ("Angular Frequency", Value::real(OMEGA))];
        s.extend(sim.iter().cloned());
        let model = Model {
            simulation: section(&s),
            solvers: vec![section(&solver)],
            equations: vec![section(&[("Active Solvers", Value::Integer(vec![1]))])],
            bodies: vec![section(&b)],
            materials: vec![section(&[("Density", Value::real(5.0))])],
            body_forces: vec![section(&[("Calculate Potential", yes())])],
            boundary_conditions: vec![section(&[("Target Boundaries", Value::Integer(vec![1])), ("Calculate Axial Force", yes())])],
            ..Default::default()
        };
        let mut registry = SolverRegistry::new();
        registry.register(
            "Test",
            "Exact",
            if harmonic { |_| Ok(Box::new(Exact { dofs: 2, st: Default::default() })) } else { |_| Ok(Box::new(Exact { dofs: 1, st: Default::default() })) },
        );
        let mesh = mesh(code);
        let mut sim = Simulation::new(model);
        sim.setup(&mesh, &registry, &NullLogger, &SerialComm).unwrap();
        sim.run(&mesh, &NullLogger, &SerialComm).unwrap();
        move |k| sim.model.simulation.real(&format!("res: {k}"))
    }

    /// `sum s f(x)` with the element's rule, or the one of its face.
    fn integral(code: u16, np: Option<usize>, f: impl Fn(&[f64; 3]) -> f64) -> f64 {
        let nodes = mesh(if matches!(code, 404 | 808) { 808 } else { 504 }).nodes;
        let xyz = &nodes[..usize::from(code % 100)];
        let rule = elmer_fe::quadrature::gauss_points(ElementType(code), np).unwrap();
        let def = elmer_fe::element_type(code).unwrap();
        let mut status = MetricStatus::default();
        (0..rule.len())
            .map(|t| {
                let mut be = elmer_core::BasisEval::default();
                elmer_fe::info::element_info(def, xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be).unwrap();
                let x = std::array::from_fn(|c| (0..xyz.len()).map(|k| be.basis[k] * xyz[k][c]).sum());
                rule.s[t] * be.det_j * f(&x)
            })
            .sum()
    }

    fn r_of(x: &[f64; 3]) -> f64 {
        (x[0] * x[0] + x[1] * x[1]).sqrt()
    }

    /// `r Br Bphi`.
    fn torque(b: &[f64; 3], x: &[f64; 3]) -> f64 {
        (x[0] * b[0] + x[1] * b[1]) * (x[0] * b[1] - x[1] * b[0]) / r_of(x)
    }

    /// `(Bx x + By y) Bz / r`.
    fn axial(b: &[f64; 3], x: &[f64; 3]) -> f64 {
        (b[0] * x[0] + b[1] * x[1]) * b[2] / r_of(x)
    }

    fn close(got: Option<f64>, want: f64) {
        let got = got.expect("a res: value");
        assert!((got - want).abs() <= 1e-12 * want.abs(), "{got} {want}");
    }

    fn ring() -> Vec<(&'static str, Value)> {
        vec![("R Inner", Value::real(0.5)), ("R Outer", Value::real(3.0)), ("Calculate Inertial Moment", Value::Logical(true))]
    }

    #[test]
    fn harmonic_lumped_values_of_a_constant_field() {
        for (code, face, np) in [(808, 404, 8), (504, 303, 4)] {
            let res = run(code, true, &ring(), &[]);
            let fnp = if code == 808 { 4 } else { 3 };
            for (k, part) in ["re", "im"].iter().enumerate() {
                let b = &B[k];
                close(res(&format!("air gap torque {part}")), integral(code, Some(np), |x| torque(b, x)) / (MU0 * 2.5));
                close(res(&format!("axial force(vol) {part}")), integral(code, Some(np), |x| axial(b, x)) / (MU0 * 2.5));
                close(res(&format!("axial force(surf) {part}")), integral(face, Some(fnp), |x| axial(b, x)) / MU0);
            }
            let volume = integral(code, Some(np), |_| 1.0);
            close(res("area / bodyforce 1"), volume);
            // i omega A_z, its mean over the volume.
            let mean = |b: &[f64; 3]| integral(code, Some(np), |x| a_of(b, x)[2]) / volume;
            close(res("potential re / bodyforce 1"), -OMEGA * mean(&B[1]));
            close(res("potential im / bodyforce 1"), OMEGA * mean(&B[0]));
            close(res("inertial volume"), volume);
            close(res("inertial moment"), integral(code, None, |x| 5.0 * r_of(x)));
        }
    }

    #[test]
    fn steady_lumped_values_are_corrected_to_the_cylinder() {
        for (code, face, np) in [(808, 404, 8), (504, 303, 4)] {
            let volume = integral(code, Some(np), |_| 1.0);
            let fnp = if code == 808 { 4 } else { 3 };
            // Static Conductivity is off: no nodal DOFs, and AxialForceSurf
            // still starts at the edge DOF n+1.
            let res = run(code, false, &ring(), &[("Rotor Periods", Value::Integer(vec![4]))]);
            let c = 2.0 * PI * 1.75 * 2.5 * 2.0 / volume / 4.0;
            close(res("air gap torque"), c * integral(code, Some(np), |x| torque(&B[0], x)) / (MU0 * 2.5));
            close(res("axial force(vol)"), c * integral(code, Some(np), |x| axial(&B[0], x)) / (MU0 * 2.5));
            assert!((res("axial force(surf)").unwrap() - integral(face, Some(fnp), |x| axial(&B[0], x)) / MU0).abs() > 1.0);
            close(res("potential / bodyforce 1"), integral(code, Some(np), |x| a_of(&B[0], x)[2]) / volume / DT);
            // The rotor: the points inside the mean radius.
            let inside = |x: &[f64; 3]| if r_of(x) < 1.75 { 1.0 } else { 0.0 };
            close(res("inertial volume"), integral(code, Some(np), inside));
            close(res("inertial moment"), integral(code, Some(np), |x| 5.0 * r_of(x) * inside(x)));
        }
    }

    #[test]
    fn a_rotor_radius_selects_the_elements_with_a_node_there() {
        // Node 1 of the brick is at r = sqrt(1.25).
        let r = 1.25f64.sqrt();
        let res = run(808, false, &[], &[("Rotor Radius", Value::real(r)), ("Rotor Air Gap Width", Value::real(0.01))]);
        let c = 2.0 * PI * r * 0.01 * 2.0 / 2.0;
        close(res("air gap torque"), c * integral(808, Some(8), |x| torque(&B[0], x)) / (MU0 * 0.01));
        assert_eq!(res("inertial moment"), Some(0.0));
        let res = run(808, false, &[], &[("Rotor Radius", Value::real(0.2))]);
        assert_eq!(res("air gap torque"), Some(0.0));
        // Neither asks for a torque: only the potential.
        let res = run(808, false, &[], &[]);
        assert!(res("potential / bodyforce 1").is_some() && res("air gap torque").is_none() && res("axial force(surf)").is_none());
    }
}
