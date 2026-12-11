//! `FreeSurfaceReduced` (fem/src/modules/FreeSurfaceReduced.F90): the
//! free surface of a 2-D (or axisymmetric) coating flow from the mass
//! balance of the flux through vertical lines. On the first visit the
//! nodes of the `Free Surface Reduced` boundaries are numbered by `Free
//! Surface Number`, the draw direction is taken from the extent of the
//! surface and the flow there, the neighbours across it come from
//! `FindNeighbourNodes` (MeshBasics.F90) and the upwind node of each
//! surface is found. Each visit then integrates the flux `a x + b x^2`
//! (`x` weighted in the axisymmetric case) from the bottom of each line up
//! to the surface and moves the surface node by the flux error of its line
//! against the first one's, relaxed by `Nonlinear System Relaxation Factor`,
//! into the solver variable (the displacement for `Mesh Update`). The
//! results go to the Simulation as `res: Free surface flux`, ...
//!
//! Refused: `Perform Mapping` (the default, moving the mesh nodes of each
//! line), and the warned states the Fortran goes on from with undefined
//! values (a line without a flow solution or a start).

use elmer_core::{ElemId, MeshView, Params};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "FreeSurfaceReduced";
const PROCEDURE: (&str, &str) = ("FreeSurfaceReduced", "FreeSurfaceReduced");

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(FreeSurfaceReduced::default())));
}

/// The `SAVE`d state, nodes 1-based as in the Fortran (0 for none).
#[derive(Default)]
struct FreeSurfaceReduced {
    visited: bool,
    points: Vec<i64>,
    left: Vec<usize>,
    right: Vec<usize>,
    draw: i32,
    orig: Vec<f64>,
    surfaces: i64,
    upwind: Vec<usize>,
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m.into())
}

/// `FindNeighbourNodes( Mesh, Direction, Neighbours )` (MeshBasics.F90):
/// for each node the closest node of a bulk element sharing it within 45
/// degrees of `direction`, 1-based (0 for none).
fn find_neighbour_nodes(mesh: &dyn MeshView, dim: usize, direction: [f64; 3]) -> Vec<usize> {
    let nn = mesh.n_nodes();
    let mut neighbours = vec![0usize; nn];
    let mut distances = vec![f64::MAX; nn];
    let mut rn = direction;
    let mut ss = 0.0;
    for x in &rn[..dim] {
        ss += x * x;
    }
    let ss = ss.sqrt();
    for x in rn.iter_mut() {
        *x /= ss;
    }
    for t in 0..mesh.n_bulk() {
        let el = mesh.element(ElemId(t as u32));
        let idx = el.nodes;
        let n = idx.len();
        let x: Vec<[f64; 3]> = idx.iter().map(|&k| mesh.coord(k)).collect();
        for i in 0..n {
            for j in i + 1..n {
                let rs: [f64; 3] = std::array::from_fn(|c| x[j][c] - x[i][c]);
                let (mut s2, mut sn) = (0.0, 0.0);
                for r in &rs[..dim] {
                    s2 += r * r;
                }
                for (r, d) in rs[..dim].iter().zip(&rn[..dim]) {
                    sn += r * d;
                }
                let ss = s2.sqrt();
                if ss < 2.0f64.sqrt() * sn.abs() {
                    let (a, b) = if sn > 0.0 { (idx[i], idx[j]) } else { (idx[j], idx[i]) };
                    if ss < distances[a as usize] {
                        distances[a as usize] = ss;
                        neighbours[a as usize] = b as usize + 1;
                    }
                }
            }
        }
    }
    neighbours
}

impl Solver for FreeSurfaceReduced {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "2D Free Surface Solver:  ", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let p = ctx.params().clone();
        if p.logical("perform mapping").unwrap_or(true) {
            return Err(unsupported("Perform Mapping = True (the mesh lines mapped to the surface)"));
        }
        let cs = crate::compose::coordinate_system(&ctx.sim.model, ctx.mesh)?;
        let axisymmetric = cs.is_axisymmetric();
        let relax = ctx.creal(&p, "nonlinear system relaxation factor")?.unwrap_or(1.0);
        let flow = ctx
            .sim
            .vars
            .get("flow solution")
            .ok_or_else(|| fatal("no Flow Solution"))?;
        let (fperm, fvals, fdofs) = (flow.perm.clone(), flow.values.clone(), flow.dofs);
        // Var % Perm(t), 0 for none.
        let fslot = |t: usize| -> usize {
            match &fperm {
                Some(p) => p.get(t - 1).copied().filter(|&s| s != elmer_core::NO_DOF).map_or(0, |s| s as usize + 1),
                None => t,
            }
        };
        let fval = |k: usize, c: usize| fvals[fdofs * (k - 1) + c - 1];
        let mesh = ctx.mesh;
        let nn = mesh.n_nodes();
        let coord = |t: usize| mesh.coord(t as u32 - 1);

        if !self.visited {
            self.points = vec![0; nn];
            self.surfaces = 0;
            let nb = mesh.n_bulk();
            for t in nb..nb + mesh.n_boundary() {
                let el = mesh.element(ElemId(t as u32));
                if el.etype.0 == 101 {
                    continue;
                }
                let Some(k) = ctx.sim.model.bc_of_tag(el.tag) else { continue };
                let bc = &ctx.sim.model.boundary_conditions[k - 1];
                if bc.logical("free surface reduced") == Some(true) {
                    let surface = i64::from(bc.integer("free surface number").unwrap_or(1));
                    for &q in el.nodes {
                        self.points[q as usize] = surface;
                    }
                    self.surfaces = self.surfaces.max(surface);
                }
                if bc.logical("free surface bottom") == Some(true) {
                    for &q in el.nodes {
                        self.points[q as usize] = -1;
                    }
                }
            }
            ctx.info(CALLER, &format!("Separate Free surfaces found {}", self.surfaces), 5);
            self.upwind = vec![0; self.surfaces.max(0) as usize];
            let surf: Vec<usize> = (1..=nn).filter(|&t| self.points[t - 1] > 0).collect();
            let Some(&t0) = surf.first() else {
                return Err(fatal("no Free Surface Reduced nodes"));
            };
            let (mut x1, mut y1) = (coord(t0)[0], coord(t0)[1]);
            let (mut x2, mut y2) = (x1, y1);
            for &t in &surf[1..] {
                let c = coord(t);
                x1 = x1.max(c[0]);
                x2 = x2.min(c[0]);
                y1 = y1.max(c[1]);
                y2 = y2.min(c[1]);
            }
            self.draw = if x1 - x2 > y1 - y2 { 1 } else { 2 };
            let dd = self.draw as usize;
            let at = |t: usize| -> Result<f64, SolverError> {
                match fslot(t) {
                    0 => Err(fatal("no flow solution for given point")),
                    k => Ok(fval(k, dd)),
                }
            };
            let mut v1 = at(t0)?;
            let mut v2 = v1;
            for &t in &surf[1..] {
                v1 = v1.max(at(t)?);
                v2 = v2.min(at(t)?);
            }
            if -v2 > v1 {
                self.draw = -self.draw;
            }
            ctx.info(CALLER, &format!("DrawDirection was found to be{:>3}", self.draw), 5);
            let mut rnorm = [0.0f64; 3];
            if self.draw.abs() == 2 {
                rnorm[0] = -1.0;
            } else {
                rnorm[1] = -1.0;
            }
            self.left = find_neighbour_nodes(mesh, cs.dim, rnorm);
            self.right = find_neighbour_nodes(mesh, cs.dim, rnorm.map(|x| -x));
            let ci = if self.draw.abs() == 2 { 0 } else { 1 };
            self.orig = (1..=nn).map(|t| coord(t)[ci]).collect();
            for surface in 1..=self.surfaces {
                let mut got = false;
                let mut x1 = 0.0;
                for t in 1..=nn {
                    if self.points[t - 1] != surface {
                        continue;
                    }
                    let x2 = if self.draw.abs() == 2 { coord(t)[1] } else { coord(t)[0] };
                    if !got {
                        x1 = x2;
                        got = true;
                    }
                    if x2 * (self.draw as f64) < x1 * (self.draw as f64) {
                        x1 = x2;
                        self.upwind[surface as usize - 1] = t;
                    }
                }
                ctx.info(CALLER, &format!("First upwinds node for surface is{:>6}", self.upwind[surface as usize - 1]), 5);
            }
            if let Some(v) = ctx.primary_mut() {
                v.values.iter_mut().for_each(|x| *x = 0.0);
            }
            self.visited = true;
        }

        // coords => Mesh % Nodes % x (draw along y) or y, coords2 the other.
        let (ci, ci2) = if self.draw.abs() == 2 { (0, 1) } else { (1, 0) };
        let coords = |t: usize| mesh.coord(t as u32 - 1)[ci];
        let coords2 = |t: usize| mesh.coord(t as u32 - 1)[ci2];
        let mperm: Vec<usize> = {
            let v = ctx.primary().ok_or_else(|| fatal("no variable"))?;
            (1..=nn)
                .map(|t| match v.perm {
                    Some(p) => p.get(t - 1).copied().filter(|&s| s != elmer_core::NO_DOF).map_or(0, |s| s as usize + 1),
                    None => t,
                })
                .collect()
        };
        let dd = self.draw.unsigned_abs() as usize;
        let flow_at = |k: usize| -> Result<(f64, f64), SolverError> {
            if k == 0 {
                return Err(unsupported("a free-surface line without a flow solution (warned: no flow solution for given point)"));
            }
            Ok((fval(k, dd), fval(k, 3 - dd)))
        };
        let mut norm = 1.0;
        let (mut fsum0, mut maxerror, mut thickmin, mut thickmax) = (0.0, 0.0, f64::MAX, -f64::MAX);
        let mut values: Vec<f64> = ctx.primary().ok_or_else(|| fatal("no variable"))?.values.to_vec();
        for surface in 1..=self.surfaces {
            let mut done = 0usize;
            let (mut negerror, mut poserror) = (0.0f64, 0.0f64);
            thickmin = f64::MAX;
            thickmax = -f64::MAX;
            let tfirst = self.upwind[surface as usize - 1];
            if tfirst == 0 {
                return Err(unsupported("a free surface without an upwind node"));
            }
            let mut istart: Option<usize> = None;
            for t in tfirst..nn + tfirst {
                let iend = if t > nn { t - nn } else { t };
                if self.points[iend - 1] != surface {
                    continue;
                }
                let mut x1 = coords(iend);
                let mut j = iend;
                loop {
                    j = self.left[j - 1];
                    if j == 0 {
                        break;
                    }
                    let x2 = x1;
                    x1 = coords(j);
                    if x1 > x2 {
                        break;
                    }
                    if mperm[j - 1] == 0 {
                        ctx.warn(CALLER, "Problems as Perm(i) < 0");
                        break;
                    }
                    istart = Some(j);
                    if self.points[j - 1] != 0 {
                        break;
                    }
                }
                let Some(istart) = istart else {
                    return Err(unsupported("a free-surface line without a start (warned: Invalid integration limits)"));
                };
                let (mut v2x, mut v2y) = flow_at(fslot(istart))?;
                let mut x2 = coords(istart);
                let mut y2 = coords2(istart);
                let mut fsum = 0.0;
                let mut i = istart;
                let mut v2;
                loop {
                    let (v1x, v1y) = (v2x, v2y);
                    let (x1, y1) = (x2, y2);
                    let j = self.right[i - 1];
                    if j == 0 {
                        return Err(unsupported("a free-surface line that ends before its surface node"));
                    }
                    (v2x, v2y) = flow_at(fslot(j))?;
                    x2 = coords(j);
                    y2 = coords2(j);
                    if (x2 - x1).abs() < 1.0e-10 {
                        ctx.warn(CALLER, "Integration path has dx=0");
                    }
                    let v1 = v1x - v1y * (y2 - y1) / (x2 - x1);
                    v2 = v2x - v2y * (y2 - y1) / (x2 - x1);
                    let a = (v1 * x2 - v2 * x1) / (x2 - x1);
                    let b = (v2 - v1) / (x2 - x1);
                    let df = if axisymmetric {
                        a * (x2.powi(2) - x1.powi(2)) / 2.0 + b * (x2.powi(3) - x1.powi(3)) / 3.0
                    } else {
                        a * (x2 - x1) + b * (x2.powi(2) - x1.powi(2)) / 2.0
                    };
                    fsum += df.abs();
                    if j == iend {
                        break;
                    }
                    if done > 0 && fsum > fsum0 {
                        break;
                    }
                    i = j;
                }
                let x0 = coords(istart);
                if done == 0 {
                    fsum0 = fsum;
                    let xnew = x2;
                    if thickmin > xnew - x0 {
                        thickmin = xnew - x0;
                    }
                    if thickmax < xnew - x0 {
                        thickmax = xnew - x0;
                    }
                } else {
                    let dx = if axisymmetric { (fsum0 - fsum) / (v2 * x2).abs() } else { (fsum0 - fsum) / v2.abs() };
                    let xnew = x2 + dx;
                    if dx / (xnew - x0) > poserror {
                        poserror = dx / (xnew - x0);
                    }
                    if dx / (xnew - x0) < negerror {
                        negerror = dx / (xnew - x0);
                    }
                    if thickmin > xnew - x0 {
                        thickmin = xnew - x0;
                    }
                    if thickmax < xnew - x0 {
                        thickmax = xnew - x0;
                    }
                    let j = mperm[iend - 1];
                    if j == 0 {
                        return Err(unsupported("a free-surface node without a dof"));
                    }
                    values[j - 1] = (1.0 - relax) * values[j - 1] + relax * (xnew - self.orig[iend - 1]);
                }
                done += 1;
            }
            maxerror = (-negerror).max(poserror);
            if self.surfaces > 1 {
                ctx.info(CALLER, &format!("Free surface number {surface}"), 4);
            }
            let es = |v: f64| elmer_solver::fortran_fmt::es(v, 17, 6);
            ctx.info(CALLER, &format!("{:<29}{}", "Free surface flux:", es(fsum0)), 4);
            ctx.info(CALLER, &format!("{:<29}{}", "Free surface error:", es(maxerror)), 4);
            ctx.info(CALLER, &format!("{:<29}{}", "Minimum thickness:", es(thickmin)), 4);
            ctx.info(CALLER, &format!("{:<29}{}", "Maximum thickness:", es(thickmax)), 4);
            norm = if surface == 1 { 1.0 + maxerror } else { f64::max(norm, 1.0 + maxerror) };
        }
        let _ = norm;
        {
            let sid = ctx.solver_id();
            let id = ctx
                .sim
                .slots
                .iter()
                .find(|s| s.id == sid)
                .and_then(|s| s.variable)
                .ok_or_else(|| fatal("solver has no variable"))?;
            let v = ctx.sim.vars.by_id_mut(id);
            v.values.copy_from_slice(&values);
            v.values_changed = true;
        }
        let sim = &mut ctx.sim.model.simulation;
        elmer_solver::results::add_result(sim, "res: Free surface flux", fsum0);
        elmer_solver::results::add_result(sim, "res: Free surface max. error", maxerror);
        elmer_solver::results::add_result(sim, "res: Free thickness min", thickmin);
        elmer_solver::results::add_result(sim, "res: Free thickness max", thickmax);
        Ok(())
    }
}
