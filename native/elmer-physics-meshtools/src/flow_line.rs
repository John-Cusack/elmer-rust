//! `StructuredFlowLine` (StructuredFlowLine.F90): for a mesh that could have
//! been extruded along one coordinate axis, the displacement that makes the
//! columns of nodes follow the streamlines of the velocity field. Each column
//! of the `Flow Line` mask is walked from its top node down; the step between
//! two nodes is projected on the mean velocity and the sideways drift summed
//! into `FlowLineDisp` (a `No Matrix` variable a mesh solver then applies).
//!
//! [`flow_line_defaults`] is `StructuredFlowLine_init`.
//!
//! Refused: `Displacement Mode = True` (its node loop tests the mask at a
//! stale index), `Averaging Method = 1` (its velocity correction reads
//! gradient entries `ComputeVeloAtPoint` never sets in 2D), and the octree
//! element search of a 3D mesh in the true flow line iterations.

use elmer_core::{normalize_key, BasisEval, ElemId, ParamMap, Params, Value, NO_DOF};
use elmer_solver::elmer_interp::geom::{point_in_element, PointTol};
use elmer_solver::elmer_interp::shape::Shape;
use elmer_solver::elmer_saveio::fortran::list_real;
use elmer_solver::fortran_fmt::list_int;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::structure::make_perm_using_mask;

const CALLER: &str = "StructuredFlowLine";

/// `Procedure = "StructuredFlowLine" "StructuredFlowLine"`.
pub const PROCEDURE: (&str, &str) = ("StructuredFlowLine", "StructuredFlowLine");

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

fn fatal(msg: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, msg)
}

/// `StructuredFlowLine_init` (StructuredFlowLine.F90:700-725): `No Matrix`,
/// and the variable `Flow Line Displacement Name` (`FlowLineDisp`) with
/// `dim` dofs.
pub fn flow_line_defaults(params: &mut ParamMap, dim: usize) {
    params.insert("No Matrix", Value::Logical(true));
    let name = params.string("flow line displacement name").unwrap_or("FlowLineDisp").to_string();
    params.insert("Variable", Value::Str(name));
    params.insert("Variable Dofs", Value::Integer(vec![dim as i32]));
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(StructuredFlowLine::default()))
}

/// The pointers of the first visit (`Initialized`), node indexes 0-based.
struct Pointers {
    /// `ActiveDirection - 1`.
    active: usize,
    /// `MaskPerm > 0` of the `Flow Line` mask, `None` without one.
    mask: Option<Vec<bool>>,
    top: Vec<usize>,
    bot: Vec<usize>,
    down: Vec<usize>,
}

impl Pointers {
    fn masked(&self, i: usize) -> bool {
        self.mask.as_ref().is_none_or(|m| m[i])
    }
}

#[derive(Default)]
pub struct StructuredFlowLine {
    /// `VisitedTimes`.
    visited: i64,
    pointers: Option<Pointers>,
    /// `ComputeVeloAtPoint`'s `Elements(node)`: the element the node's last
    /// probe hit (kept between visits).
    last_hit: Vec<Option<ElemId>>,
}

/// The initialization block (StructuredFlowLine.F90:88-255): the mask, then
/// up and down pointers from the element edges nearly parallel to the
/// active axis, then the top and bottom of each column.
fn init_pointers(ctx: &SolverCtx<'_>, p: &ParamMap) -> Result<Pointers, SolverError> {
    let active = p.integer("active coordinate").unwrap_or(0);
    if !(1..=3).contains(&active) {
        return Err(fatal("Invalid value for Active Coordinate"));
    }
    let a = active as usize - 1;
    let mut unit = [0.0; 3];
    unit[a] = 1.0;

    let m = make_perm_using_mask(ctx.mesh, &ctx.sim.model, "flow line");
    let mask = if m.size == 0 {
        None
    } else {
        ctx.info(CALLER, &format!("Number of nodes on Flow Line{:>6}", m.size), 4);
        Some(m.perm.iter().map(|&s| s != NO_DOF).collect::<Vec<bool>>())
    };
    let masked = |i: usize| mask.as_ref().is_none_or(|m| m[i]);

    let nsize = ctx.mesh.n_nodes();
    let ident: Vec<usize> = (0..nsize).collect();
    let (mut top, mut up, mut bot, mut down) = (ident.clone(), ident.clone(), ident.clone(), ident);
    let eps = p.real("dot product tolerance").unwrap_or(1.0e-4);
    for e in 0..ctx.mesh.n_bulk() {
        let el = ctx.mesh.element(ElemId(e as u32));
        if mask.is_some() && el.nodes.iter().all(|&k| !masked(k as usize)) {
            continue;
        }
        let x: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let n = el.nodes.len();
        for i in 0..n {
            let ii = el.nodes[i] as usize;
            if !masked(ii) {
                continue;
            }
            for j in i + 1..n {
                let jj = el.nodes[j] as usize;
                if !masked(jj) {
                    continue;
                }
                let ev: [f64; 3] = std::array::from_fn(|c| x[j][c] - x[i][c]);
                let length = ((ev[0] * ev[0] + ev[1] * ev[1]) + ev[2] * ev[2]).sqrt();
                let dot = ((ev[0] * unit[0] + ev[1] * unit[1]) + ev[2] * unit[2]) / length;
                if dot > 1.0 - eps {
                    up[ii] = jj;
                    down[jj] = ii;
                } else if dot < eps - 1.0 {
                    down[ii] = jj;
                    up[jj] = ii;
                }
            }
        }
    }
    let mut rounds = 0;
    let mut found = true;
    while found {
        found = false;
        for i in 0..nsize {
            if !masked(i) {
                continue;
            }
            let j = up[i];
            if top[i] != top[j] {
                found = true;
                top[i] = top[j];
            }
            let j = down[i];
            if bot[i] != bot[j] {
                found = true;
                bot[i] = bot[j];
            }
        }
        if found {
            rounds += 1;
        }
    }
    ctx.info(CALLER, &format!(" Top and bottom pointer init rounds: {}", list_int(rounds)), 4);
    Ok(Pointers { active: a, mask, top, bot, down })
}

/// A nodal field copied out of the variable store: values, node -> slot
/// map and dofs.
struct Field {
    values: Vec<f64>,
    perm: Option<Vec<u32>>,
    dofs: usize,
}

impl Field {
    fn get(ctx: &SolverCtx<'_>, name: &str) -> Option<Self> {
        let v = ctx.sim.vars.get(&normalize_key(name))?;
        Some(Field { values: v.values.clone(), perm: v.perm.as_deref().map(<[u32]>::to_vec), dofs: v.dofs })
    }

    /// `Perm(node)`, 0-based, `None` for 0.
    fn slot(&self, node: usize) -> Option<usize> {
        match &self.perm {
            Some(p) => p.get(node).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
            None => Some(node),
        }
    }

    /// The first `dim` components at `node` (zero beyond).
    fn vector(&self, node: usize, dim: usize) -> Result<[f64; 3], SolverError> {
        let s = self.slot(node).ok_or_else(|| fatal(format!("no velocity at node {}", node + 1)))?;
        let mut v = [0.0; 3];
        for (c, x) in v.iter_mut().enumerate().take(dim) {
            *x = self.values[self.dofs * s + c];
        }
        Ok(v)
    }
}

impl StructuredFlowLine {
    /// `ComputeVeloAtPoint` (StructuredFlowLine.F90:531-690) without the
    /// gradient: the velocity at `point`, `None` when no bulk element holds
    /// it. The element the node hit last is tried first, then (2D) every
    /// bulk element in order.
    fn velo_at_point(&mut self, ctx: &SolverCtx<'_>, flow: &Field, point: [f64; 3], node: usize) -> Result<Option<[f64; 3]>, SolverError> {
        let dim = ctx.mesh.dim();
        if self.last_hit.is_empty() {
            self.last_hit = vec![None; ctx.mesh.n_nodes()];
        }
        let probe = |e: ElemId| -> Result<Option<[f64; 3]>, SolverError> {
            let el = ctx.mesh.element(e);
            let shape = Shape::get(el.etype.0).ok_or_else(|| unsupported(&format!("PointInElement on element type {}", el.etype.0)))?;
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let pr = point_in_element(shape, &xyz, point, PointTol::default(), false, dim);
            Ok(pr.inside.then_some(pr.uvw))
        };
        let mut hit = None;
        if let Some(e) = self.last_hit[node] {
            hit = probe(e)?.map(|uvw| (e, uvw));
        }
        if hit.is_none() {
            if dim != 2 {
                return Err(unsupported("the octree element search of a 3D mesh (True Flow Line Iterations)"));
            }
            for e in (0..ctx.mesh.n_bulk() as u32).map(ElemId) {
                if let Some(uvw) = probe(e)? {
                    hit = Some((e, uvw));
                    break;
                }
            }
        }
        let Some((e, uvw)) = hit else { return Ok(None) };
        self.last_hit[node] = Some(e);
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let mut be = BasisEval::default();
        fe.basis.eval(el.etype, &xyz, uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
        let mut velo = [0.0; 3];
        let slots: Option<Vec<usize>> = el.nodes.iter().map(|&k| flow.slot(k as usize)).collect();
        if let Some(slots) = slots {
            for (c, v) in velo.iter_mut().enumerate().take(dim) {
                *v = (0..n).fold(0.0, |s, i| s + be.basis[i] * flow.values[flow.dofs * slots[i] + c]);
            }
        }
        Ok(Some(velo))
    }
}

impl Solver for StructuredFlowLine {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "---------------------------------------", 4);
        ctx.info(CALLER, "Setting edges to follow the streamlines ", 4);
        ctx.info(CALLER, "---------------------------------------", 4);
        let p = ctx.params().clone();
        let true_lines = i64::from(p.integer("true flow line iterations").unwrap_or(0)) > self.visited;
        let mut ave_order = p.integer("averaging order").unwrap_or(0);
        if true_lines {
            ave_order = ave_order.max(1);
        }
        if true_lines && p.integer("averaging method") == Some(1) {
            return Err(unsupported("Averaging Method = 1 (the 2D gradient correction reads unset entries)"));
        }
        let dim = ctx.mesh.dim();
        if self.pointers.is_none() {
            self.pointers = Some(init_pointers(ctx, &p)?);
        }

        let vname = p.string("velocity variable name").unwrap_or("Flow Solution").to_string();
        let flow = Field::get(ctx, &vname).ok_or_else(|| fatal(format!("Velocity variable is missing: {vname}")))?;
        let dname = normalize_key(p.string("flow line displacement name").unwrap_or("FlowLineDisp"));
        let mut disp = Field::get(ctx, &dname).ok_or_else(|| fatal("Flow line displacement variable does not exist!"))?;
        if disp.dofs != dim {
            return Err(fatal("Displacement variable of wrong size"));
        }
        let hname = normalize_key(p.string("hit style name").unwrap_or("HitStyle"));
        let mut hit_style = Field::get(ctx, &hname);
        if p.logical("displacement mode") == Some(true) {
            return Err(unsupported("Displacement Mode = True"));
        }

        let alpha = 0.5;
        let cmin = p.real("min coordinate").unwrap_or(-f64::MAX);
        let cmax = p.real("max coordinate").unwrap_or(f64::MAX);
        let nsize = ctx.mesh.n_nodes();
        let (mut shots, mut hits) = (0, 0);
        let ptr = self.pointers.take().expect("initialized above");
        let a = ptr.active;
        let mut v1 = [0.0; 3];
        let mut v2 = [0.0; 3];
        let result = (|| -> Result<(), SolverError> {
            for i in 0..nsize {
                if disp.slot(i).is_none() || !ptr.masked(i) || i != ptr.top[i] {
                    continue;
                }
                // First node of the streamline.
                let mut k = i;
                let v = flow.vector(k, dim)?;
                v1[..dim].copy_from_slice(&v[..dim]);
                let mut r1 = ctx.mesh.coord(k as u32);
                let mut sumdr = [0.0; 3];
                for _ in 0..nsize {
                    k = ptr.down[k];
                    let Some(ks) = disp.slot(k) else { continue };
                    let r2 = ctx.mesh.coord(k as u32);
                    let dr: [f64; 3] = std::array::from_fn(|c| r2[c] - r1[c]);
                    r1 = r2;
                    let v = flow.vector(k, dim)?;
                    v2[..dim].copy_from_slice(&v[..dim]);
                    // The passive regions; with no-slip the surface stays.
                    if r2[a] > cmax || r2[a] < cmin || v2[a].abs() < f64::MIN_POSITIVE {
                        v1 = v2;
                        continue;
                    }
                    let mean = |v2: &[f64; 3], v1: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|c| alpha * v2[c] + (1.0 - alpha) * v1[c]) };
                    let mut vave = mean(&v2, &v1);
                    let project = |vave: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|c| vave[c] * dr[a].abs() / vave[a].abs() - dr[c]) };
                    let norm = |x: [f64; 3]| ((x[0] * x[0] + x[1] * x[1]) + x[2] * x[2]).sqrt();
                    let drproj = if true_lines {
                        let mut drproj = [0.0; 3];
                        let mut sumds = norm(sumdr);
                        for l in 1..=ave_order {
                            if sumds > 1.0e-20 {
                                let point: [f64; 3] = std::array::from_fn(|c| r2[c] + sumdr[c] + drproj[c]);
                                let velo = self.velo_at_point(ctx, &flow, point, k)?;
                                shots += 1;
                                match velo {
                                    None => {
                                        // The second probe is at the same point.
                                        if self.velo_at_point(ctx, &flow, point, k)?.is_some() {
                                            return Err(unsupported("a second velocity probe that hits"));
                                        }
                                    }
                                    Some(velo) => {
                                        if let Some(h) = hit_style.as_mut() {
                                            if let Some(s) = h.slot(k) {
                                                h.values[s] = f64::from(l);
                                            }
                                        }
                                        hits += 1;
                                        v2 = velo;
                                        vave = mean(&v2, &v1);
                                    }
                                }
                            }
                            drproj = project(&vave);
                            sumds = norm(std::array::from_fn(|c| sumdr[c] + drproj[c]));
                        }
                        drproj
                    } else {
                        project(&vave)
                    };
                    for c in 0..3 {
                        sumdr[c] += drproj[c];
                    }
                    sumdr[a] = 0.0;
                    for (l, &s) in sumdr.iter().enumerate().take(dim) {
                        disp.values[disp.dofs * ks + l] = s;
                    }
                    v1 = v2;
                    // The bottom: done.
                    if k == ptr.bot[k] {
                        break;
                    }
                }
            }
            Ok(())
        })();
        self.pointers = Some(ptr);
        result?;

        let nslots = match &disp.perm {
            Some(pm) => pm.iter().filter(|&&s| s != NO_DOF).map(|&s| s as usize + 1).max().unwrap_or(0),
            None => nsize,
        };
        let sum = disp.values.iter().fold(0.0, |s, x| s + x * x);
        let norm = (sum / nslots as f64).sqrt();
        ctx.info(CALLER, &format!(" Result Norm: {}", list_real(norm)), 4);
        if let Some(relax) = ctx.creal(&p, "nonlinear system relaxation factor")? {
            if (relax - 1.0).abs() > f64::MIN_POSITIVE {
                disp.values.iter_mut().for_each(|x| *x *= relax);
            }
        }
        if let Some(f) = ctx.variable_mut(&dname) {
            f.values.copy_from_slice(&disp.values);
        }
        if let Some(h) = hit_style {
            if let Some(f) = ctx.variable_mut(&hname) {
                f.values.copy_from_slice(&h.values);
            }
        }
        if true_lines {
            ctx.info(CALLER, &format!(" Velocity estimations, total: {}", list_int(shots)), 4);
            ctx.info(CALLER, &format!(" Velocity estimations, inside: {}", list_int(hits)), 4);
        }
        self.visited += 1;
        Ok(())
    }
}
