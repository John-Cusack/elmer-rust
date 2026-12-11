//! `ArteryOutlet.F90` (fem/src/modules): the 1D characteristics model of
//! the flow out of an elastic artery, coupled to the 2D (axisymmetric)
//! Navier-Stokes outlet.
//!
//! - [`create_line_meshes`] is `OutletCompute_Init` (ArteryOutlet.F90:45-78)
//!   with `CreateLineMesh` (MeshBasics.F90:7307-7424): a solver with `1D
//!   Mesh Create` gets a generated 1D mesh of its own, named `1D Mesh Name`.
//! - [`OutletCompute`] is `OutletCompute` (ArteryOutlet.F90:86-653) with
//!   its `LocalMatrix` (:658-725) and `LumpedFluidicForce` (:875-1115).
//! - [`install_udfs`] registers the user functions `OutletInit` (:1127-1155),
//!   `OutletdX` (:1162-1239) and `OutletPres` (:1322-1343).
//!
//! Refused: Cartesian (and the other non-axisymmetric) coordinate systems,
//! which need `SurfaceCenterPoints` (:731-869) and the center-point branch of
//! `OutletdX`; `OutletdY`; `Consider Viscous Force` (the flow mesh's
//! `Viscosity` from a solver of another mesh); more than one 1D coupling;
//! the fractional step (`Timestepping Method = fs`) and the
//! time schemes `FinishAssembly` adds `Matrix % Force` terms for; exported
//! `Lnodal`, `Anodal`, `Pnodal` or `Qnodal` variables; `1D Mesh Density`
//! functions that are not constant.

#![allow(clippy::needless_range_loop)]

use std::f64::consts::PI;
use std::sync::Arc;

use elmer_core::{BasisEval, ElemId, ElementBasis, LocalSystem, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_expr::{Udf, UdfRegistry};
use elmer_fe::{CoordinateSystem, LagrangeBasis};
use elmer_solver::{Model, Simulation, Solver, SolverCtx, SolverError, SolverRegistry};

const LIBRARY: &str = "ArteryOutlet";
const PROCEDURE: (&str, &str) = (LIBRARY, "OutletCompute");
const CALLER: &str = "OutletCompute";

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(OutletCompute::default())));
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

fn is_outlet_compute(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p).is_some_and(|(lib, entry)| {
        elmer_expr::udf::normalize_library(&lib).eq_ignore_ascii_case(PROCEDURE.0) && entry.eq_ignore_ascii_case(PROCEDURE.1)
    })
}

/// `Ew.d` (`E11.4` in the messages here).
fn e_fmt(x: f64, w: usize, d: usize) -> String {
    elmer_solver::fortran_fmt::e(x, w, d)
}

/// `OutletCompute_Init` (ArteryOutlet.F90:59-76): each `OutletCompute`
/// solver with `1D Mesh Create` gets the mesh `CreateLineMesh` makes as its
/// own (`Solver % Mesh`, appended to `Model % Meshes`); the solver section
/// names it under `Mesh` so the run puts the solver on it.
pub(crate) fn create_line_meshes(model: &mut Model, out: &mut Vec<(String, Box<dyn MeshView>)>) -> Result<(), String> {
    for i in 0..model.solvers.len() {
        let s = &model.solvers[i];
        if !is_outlet_compute(s) || s.logical("1d mesh create") != Some(true) {
            continue;
        }
        if s.get("mesh").is_some() {
            return Err(format!("Solver {}: 1D Mesh Create with a Mesh of its own", i + 1));
        }
        let (name, mesh) = create_line_mesh(s)?;
        // Element % BodyId is the body itself; the run maps element tags
        // through `Target Bodies`.
        let body = mesh.bulk.first().map_or(1, |e| e.body);
        if model.body_of_tag(body) != Some(body as usize) {
            return Err(format!("CreateLineMesh: 1D Body Id {body} with bodies mapped by Target Bodies"));
        }
        if out.iter().any(|(n, _)| *n == name) {
            return Err(format!("CreateLineMesh: a second mesh named {name}"));
        }
        model.solvers[i].insert("Mesh", Value::Str(name.clone()));
        out.push((name, Box::new(mesh)));
    }
    Ok(())
}

/// `ListGetInteger` / `ListGetConstReal` of a plain constant.
fn int_key(p: &ParamMap, key: &str) -> Result<Option<i32>, String> {
    match p.get(key) {
        None => Ok(None),
        Some(Value::Integer(v)) if v.len() == 1 => Ok(Some(v[0])),
        Some(Value::Real { data, .. }) if data.len() == 1 => Ok(Some(data[0] as i32)),
        Some(_) => Err(format!("CreateLineMesh: {key} that is not a constant integer")),
    }
}

fn real_key(p: &ParamMap, key: &str) -> Result<Option<f64>, String> {
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { data, .. }) if data.len() == 1 => Ok(Some(data[0])),
        Some(Value::Integer(v)) if v.len() == 1 => Ok(Some(f64::from(v[0]))),
        Some(_) => Err(format!("CreateLineMesh: {key} that is not a constant real")),
    }
}

/// `CreateLineMesh` (MeshBasics.F90:7307-7424): `1D Number Of Elements`
/// line elements of `1D Element Order` (202 or 203) along `1D Active
/// Direction` (sign allowed), `1D Mesh Length` long, of body `1D Body Id`,
/// with the division of `UnitSegmentDivision` (MeshBasics.F90:9102-9146)
/// and no boundary elements.
fn create_line_mesh(p: &ParamMap) -> Result<(String, elmer_mesh::Mesh), String> {
    let order = match int_key(p, "1d element order")? {
        Some(o @ 1..=2) => o as usize,
        Some(o) => return Err(format!("CreateLineMesh: 1D Element Order {o} is outside 1..2")),
        None => return Err("CreateLineMesh: no 1D Element Order (the element would be of type 201)".into()),
    };
    let ne_count = match int_key(p, "1d number of elements")? {
        Some(n) if n >= 1 => n as usize,
        _ => return Err("CreateLineMesh: 1D Number Of Elements must be at least 1".into()),
    };
    let length = real_key(p, "1d mesh length")?.unwrap_or(1.0);
    let dir = int_key(p, "1d active direction")?.unwrap_or(1);
    if !(-3..=3).contains(&dir) || dir == 0 {
        return Err(format!("CreateLineMesh: 1D Active Direction {dir}"));
    }
    let body = int_key(p, "1d body id")?.unwrap_or(1);
    if body < 1 {
        return Err(format!("CreateLineMesh: 1D Body Id {body}"));
    }
    let name = p.string("1d mesh name").unwrap_or("1d_mesh").trim().to_string();
    let ne = order + 1;
    let n_nodes = ne_count + 1 + ne_count * (order - 1);
    let mut vector = [0.0f64; 3];
    vector[dir.unsigned_abs() as usize - 1] = 1.0;
    if dir < 0 {
        vector = vector.map(|x| -x);
    }
    let vector = vector.map(|x| x * length);
    // UnitSegmentDivision: a mesh density function first, else the ratio.
    let n = n_nodes - 1;
    let w = match ["extruded mesh density", "1d mesh density"].iter().find_map(|k| p.get(k)) {
        Some(Value::Real { data, .. }) if data.len() == 1 => {
            let h = data[0];
            elmer_mesh_levels::division::function(n, &mut |_| Ok(h)).map_err(|e| format!("CreateLineMesh: {e}"))?
        }
        Some(_) => return Err("CreateLineMesh: a 1D Mesh Density that is not a constant".into()),
        None => {
            let q = match real_key(p, "extruded mesh ratio")? {
                Some(q) => q,
                None => real_key(p, "1d mesh ratio")?.unwrap_or(1.0),
            };
            elmer_mesh_levels::division::geometric(n, q).map_err(|e| format!("CreateLineMesh: {e}"))?
        }
    };
    let nodes: Vec<[f64; 3]> = w.iter().map(|&wi| vector.map(|v| v * wi)).collect();
    let bulk = (1..=ne_count)
        .map(|i| {
            let mut idx = vec![((i - 1) * order) as u32, (i * order) as u32];
            for j in 3..=ne {
                idx.push(((i - 1) * order + j - 2) as u32);
            }
            elmer_mesh::Elem { code: (200 + ne) as u16, body, nodes: idx, tag: i as i32, edges: Vec::new() }
        })
        .collect();
    let mesh = elmer_mesh::Mesh {
        dim: 1,
        max_dim: 1,
        node_tags: (1..=n_nodes as i32).collect(),
        nodes,
        bulk,
        boundary: Vec::new(),
        edges: None,
    };
    Ok((name, mesh))
}

/// The artery material constants of a `Material` section
/// (ArteryOutlet.F90:464-474, 1140-1151).
#[derive(Clone, Copy, Debug, Default)]
struct Artery {
    density: f64,
    radius: f64,
    aref: f64,
    beta: f64,
}

impl Artery {
    fn new(density: f64, youngs: f64, radius: f64, thickness: f64, nu: f64) -> Self {
        let aref = PI * radius.powi(2);
        let beta = (1.0 / (1.0 - nu.powi(2))) * (PI.sqrt() * thickness * youngs) / aref;
        Artery { density, radius, aref, beta }
    }

    /// `ListGetConstReal`s of the section (0 when missing).
    fn of(ctx: &SolverCtx<'_>, m: &ParamMap) -> Result<Self, SolverError> {
        let get = |k: &str| -> Result<f64, SolverError> { Ok(ctx.creal(m, k)?.unwrap_or(0.0)) };
        Ok(Artery::new(
            get("density")?,
            get("artery wall youngs modulus")?,
            get("artery radius")?,
            get("artery wall thickness")?,
            get("artery poisson ratio")?,
        ))
    }

    /// `W20 = -4 sqrt( (Beta/(2 rho)) sqrt(Aref) )`.
    fn w20(&self) -> f64 {
        -4.0 * ((self.beta / (2.0 * self.density)) * self.aref.sqrt()).sqrt()
    }

    /// The characteristic speed at rest, `sqrt( (Beta/(2 rho)) sqrt(Aref) )`.
    fn c0(&self) -> f64 {
        ((self.beta / (2.0 * self.density)) * self.aref.sqrt()).sqrt()
    }
}

/// `OutletCompute`'s SAVEd state (ArteryOutlet.F90:146-152): the dependent
/// nodal fields and `FirstTime`.
#[derive(Default)]
pub(crate) struct OutletCompute {
    allocated: bool,
    first_time: bool,
    cnodal: Vec<f64>,
    unodal: Vec<f64>,
    lnodal: Vec<f64>,
    anodal: Vec<f64>,
    pnodal: Vec<f64>,
    qnodal: Vec<f64>,
    center_points_done: bool,
}

/// `LumpedFluidicForce`'s results per BC, and the host's loop index `l`
/// as it leaves the integration loop of the last element (`IntegStuff % n
/// + 1`): `LocalMatrix` adds `L * Basis(p) * S` to the force, and Fortran's
/// `L` is that host `l` (ArteryOutlet.F90:701, 926).
struct Lumped {
    forces: Vec<f64>,
    areas: Vec<f64>,
    fluxes: Vec<f64>,
    l: Option<usize>,
}

impl Solver for OutletCompute {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Starting", 4);
        let params = ctx.params().clone();
        let csys = ctx.simulation_params().string("coordinate system").map(str::to_string);
        let first = ctx.first_mesh().ok_or_else(|| unsupported("the flow mesh is not reachable from this solver"))?;
        let cs = CoordinateSystem::from_keyword(csys.as_deref(), first.dim())
            .ok_or_else(|| SolverError::fatal("SetCoordinateSystem", "Unknown Coordinate System"))?;
        if !cs.is_axisymmetric() {
            return Err(unsupported(
                "coordinate systems other than the axisymmetric ones (SurfaceCenterPoints and OutletdX's center points)",
            ));
        }
        let dim = cs.dim;
        for k in ["slave solvers", "nonlinear pre solvers"] {
            if params.get(k).is_some() {
                return Err(unsupported(format!("{k} (InitializeToZero runs none)")));
            }
        }
        if params.logical("apply explicit control") == Some(true) {
            return Err(unsupported("Apply Explicit Control (InitializeToZero applies none)"));
        }
        if params.logical("consider viscous force") == Some(true) {
            return Err(unsupported("Consider Viscous Force (the flow mesh's Viscosity from a solver of another mesh)"));
        }
        let internal = params.logical("1d mesh create") == Some(true);
        if internal && params.get("mesh").is_none() {
            return Err(unsupported("1D Mesh Create without the generated mesh"));
        }
        let method = params
            .string("timestepping method")
            .or_else(|| ctx.simulation_params().string("timestepping method"))
            .map(elmer_core::normalize_key);
        if method.as_deref() == Some("fs") {
            return Err(unsupported("the fractional step (Timestepping Method = fs)"));
        }
        if transient && !matches!(method.as_deref(), None | Some("bdf") | Some("implicit euler")) {
            return Err(unsupported(format!(
                "Timestepping Method {} (FinishAssembly's Matrix % Force terms)",
                method.as_deref().unwrap_or("")
            )));
        }
        if transient && params.logical("use global mass matrix") == Some(true) {
            return Err(unsupported("Use Global Mass Matrix (Add1stOrderTime is called directly)"));
        }

        let (n_local, wperm) = {
            let w = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "No active variables"))?;
            (w.values.len(), w.perm.map(<[u32]>::to_vec))
        };
        if n_local == 0 {
            return Err(SolverError::fatal(CALLER, "No active variables"));
        }
        let slot_of = |node: u32| -> Option<usize> {
            match &wperm {
                Some(p) => p.get(node as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
                None => Some(node as usize),
            }
        };

        // The flow solver (ArteryOutlet.F90:190-198): its mesh is the flow
        // mesh, the run's first unless it has one of its own.
        let flow_eq = params.string("flow solution equation").unwrap_or("navier-stokes");
        let flow_eq = elmer_core::normalize_key(flow_eq);
        let flow = ctx
            .sim
            .model
            .solvers
            .iter()
            .find(|s| s.string("equation").is_some_and(|e| elmer_core::normalize_key(e) == flow_eq))
            .ok_or_else(|| unsupported(format!("no solver of Equation {flow_eq} (Fortran takes the last solver)")))?;
        if flow.get("mesh").is_some() {
            return Err(unsupported("a flow solver on a mesh of its own"));
        }

        // AllocationsDone (ArteryOutlet.F90:203-273).
        if !self.allocated {
            for v in ["lnodal", "anodal", "pnodal", "qnodal"] {
                if ctx.sim.vars.get(v).is_some() {
                    return Err(unsupported(format!("an exported variable {v}")));
                }
            }
            self.cnodal = vec![0.0; n_local];
            self.unodal = vec![0.0; n_local];
            self.lnodal = vec![0.0; n_local];
            self.anodal = vec![0.0; n_local];
            self.pnodal = vec![0.0; n_local];
            self.qnodal = vec![0.0; n_local];
            self.first_time = true;
            self.allocated = true;
        }

        // The lumped boundaries (ArteryOutlet.F90:279-349): BC index ->
        // 0-based 1D dof.
        let nbc = ctx.sim.model.boundary_conditions.len();
        let mut lumped: Vec<Option<usize>> = vec![None; nbc];
        // The obsolete coupling: a one-node boundary element of the 1D mesh
        // in BC `bc` couples it to BC `Fluid Coupling With Boundary`.
        for bc in 0..nbc {
            let bcp = &ctx.sim.model.boundary_conditions[bc];
            let Some(jf) = bcp.integer("fluid coupling with boundary") else { continue };
            let nb = ctx.mesh.n_bulk();
            for t in nb..nb + ctx.mesh.n_boundary() {
                let el = ctx.mesh.element(ElemId(t as u32));
                if ctx.sim.model.bc_of_tag(el.tag) != Some(bc + 1) {
                    continue;
                }
                if el.nodes.len() != 1 {
                    continue;
                }
                let jf = usize::try_from(jf).ok().filter(|&j| (1..=nbc).contains(&j));
                let jf = jf.ok_or_else(|| SolverError::fatal(CALLER, "Fluid Coupling With Boundary is not a boundary condition"))?;
                lumped[jf - 1] = slot_of(el.nodes[0]);
                break;
            }
        }
        // `Connections` (:300) is counted before the solver-section fallback
        // and not again after it, so a coupling found by the fallback leaves
        // it 0 and the results are named `res: pout<bc>` (:638-649).
        let connections = lumped.iter().filter(|k| k.is_some()).count();
        if connections == 0 {
            let mut jf = params.integer("fluid coupling with boundary").unwrap_or(0);
            if jf == 0 {
                if let Some(b) = ctx.sim.model.boundary_conditions.iter().position(|b| b.logical("1d fluid coupling") == Some(true)) {
                    jf = b as i32 + 1;
                }
            }
            if jf == 0 {
                return Err(SolverError::fatal(CALLER, "1D boundary not connected!"));
            }
            let jf = usize::try_from(jf).ok().filter(|&j| (1..=nbc).contains(&j));
            let jf = jf.ok_or_else(|| SolverError::fatal(CALLER, "Fluid Coupling With Boundary is not a boundary condition"))?;
            // `mindisti = WPerm(t)` of the node of least x + y + z, then
            // `k = WPerm(mindisti)`: the permutation applied twice.
            let mut mindisti: Option<usize> = None;
            let mut mindist = f64::MAX;
            for t in 0..ctx.mesh.n_nodes() as u32 {
                let c = ctx.mesh.coord(t);
                let dist = c[0] + c[1] + c[2];
                if dist < mindist {
                    mindisti = slot_of(t);
                    mindist = dist;
                }
            }
            let mindisti = mindisti.ok_or_else(|| SolverError::fatal(CALLER, "1D boundary not defined!"))?;
            lumped[jf - 1] = slot_of(mindisti as u32);
        }
        if connections > 1 {
            return Err(unsupported("more than one 1D coupling"));
        }

        let lf = lumped_fluidic_force(ctx, first, &lumped, dim, &params)?;
        for bc in 0..nbc {
            if lumped[bc].is_none() {
                continue;
            }
            ctx.info(CALLER, &format!("Lumping Boundary:{:>3}", bc + 1), 4);
            ctx.info(CALLER, &format!("Force:{}", e_fmt(lf.forces[bc], 11, 4)), 4);
            ctx.info(CALLER, &format!("Area:{}", e_fmt(lf.areas[bc], 11, 4)), 4);
            ctx.info(CALLER, &format!("Flux:{}", e_fmt(lf.fluxes[bc], 11, 4)), 4);
        }
        if !self.center_points_done {
            ctx.info(CALLER, " Coordinate System is not Cartesian.", 4);
            ctx.info(CALLER, " No center points of the outlets are computed.", 4);
            self.center_points_done = true;
        }

        let tol = ctx.creal(&params, "nonlinear system convergence tolerance")?.unwrap_or(0.0);
        let max_iter = params.integer("nonlinear system max iterations").unwrap_or(0);
        if max_iter < 1 {
            return Err(unsupported("Nonlinear System Max Iterations below 1 (the material constants stay undefined)"));
        }
        let l_force = lf.l.ok_or_else(|| {
            unsupported("LocalMatrix's L is undefined: no lumped boundary element was integrated")
        })? as f64;

        let elements: Vec<ElemId> = if internal {
            (0..ctx.mesh.n_bulk() as u32).map(ElemId).collect()
        } else {
            ctx.active_elements().collect()
        };
        let basis = LagrangeBasis::new(dim);
        let mut ev = BasisEval::default();
        let mut art = Artery::default();
        for iter in 1..=max_iter {
            // InitializeToZero.
            ctx.default_initialize()?;
            ctx.info(CALLER, &format!("Nonlinear iteration: {iter}"), 4);
            let mut prev_mat: Option<i32> = None;
            for &e in &elements {
                let el = ctx.mesh.element(e);
                let nodes = el.nodes.to_vec();
                let etype = el.etype;
                let n = nodes.len();
                // `Element % BodyId`, which `Target Bodies` may give another
                // number than a 1D mesh's file (MeshLoad.F90:311-323).
                let body = ctx.sim.model.body_of_tag(el.tag);
                let body = body.ok_or_else(|| SolverError::fatal(CALLER, format!("element body {} has no Body section", el.tag)))?;
                let mat_id = ctx.sim.model.bodies[body - 1].integer("material").unwrap_or(0);
                if prev_mat != Some(mat_id) {
                    let m = usize::try_from(mat_id).ok().filter(|&m| (1..=ctx.sim.model.materials.len()).contains(&m));
                    let m = m.ok_or_else(|| SolverError::fatal(CALLER, format!("body {body} has no Material")))?;
                    let mat = ctx.sim.model.materials[m - 1].clone();
                    art = Artery::of(ctx, &mat)?;
                    prev_mat = Some(mat_id);
                }
                let slots: Vec<usize> = nodes
                    .iter()
                    .map(|&q| slot_of(q).ok_or_else(|| SolverError::fatal(CALLER, "an element node outside the variable")))
                    .collect::<Result<_, _>>()?;
                if self.first_time {
                    for &s in &slots {
                        self.anodal[s] = art.aref;
                        self.unodal[s] = 0.0;
                        self.cnodal[s] = art.c0();
                        self.lnodal[s] = art.c0();
                        self.pnodal[s] = 0.0;
                    }
                }
                let lelem: Vec<f64> = slots.iter().map(|&s| self.lnodal[s]).collect();
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&q| ctx.mesh.coord(q)).collect();
                let mut local = local_matrix(&basis, &mut ev, etype, &xyz, &lelem, l_force, dim)?;
                if transient {
                    ctx.default_first_order_time(&mut local, e, dt)?;
                }
                let idx: Vec<u32> = slots.iter().map(|&s| s as u32).collect();
                ctx.update_global_equations(&local, &idx)?;
                debug_assert_eq!(n, idx.len());
            }
            // FinishAssembly: nothing for BDF (and implicit Euler).
            self.first_time = false;

            // The Dirichlet values of the lumped nodes (ArteryOutlet.F90:
            // 542-563): the general branch, `ForceVector(k) = W`, `ZeroRow`
            // and a unit diagonal.
            for bc in 0..nbc {
                let Some(k) = lumped[bc] else { continue };
                let psi = lf.forces[bc] / lf.areas[bc];
                let (a2, q2) = (lf.areas[bc], lf.fluxes[bc]);
                let w = (q2 / a2) + 2.0 * (2.0 / art.density).sqrt() * (psi + art.beta * art.aref.sqrt()).sqrt();
                let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "StiffMatrix does not exist"))?;
                sys.rhs[k] = w;
                let m = &mut sys.matrix;
                let mut diag = None;
                for p in m.row_ptr[k]..m.row_ptr[k + 1] {
                    m.values[p] = 0.0;
                    if m.col_idx[p] as usize == k {
                        diag = Some(p);
                    }
                }
                let p = diag.ok_or_else(|| SolverError::fatal("SetMatrixElement", "no diagonal entry"))?;
                m.values[p] = 1.0;
            }

            let lprev = self.lnodal.clone();
            ctx.default_solve()?;
            let w = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "No active variables"))?.values.to_vec();
            // The dependent fields (ArteryOutlet.F90:579-584), with the
            // last element's material.
            let w20 = art.w20();
            for i in 0..n_local {
                self.anodal[i] = (art.density / art.beta).powi(2) * (w[i] - w20).powi(4) / 4f64.powi(5);
                self.unodal[i] = (w[i] + w20) / 2.0;
                self.qnodal[i] = self.anodal[i] * self.unodal[i];
                self.cnodal[i] = (art.beta / (2.0 * art.density)).sqrt() * self.anodal[i].powf(0.25);
                self.lnodal[i] = self.unodal[i] + self.cnodal[i];
                self.pnodal[i] = art.beta * (self.anodal[i].sqrt() - art.aref.sqrt());
            }
            let diff: f64 = (0..n_local).map(|i| (self.lnodal[i] - lprev[i]).abs()).sum();
            let sum: f64 = self.lnodal.iter().map(|x| x.abs()).sum();
            let psum: f64 = lprev.iter().map(|x| x.abs()).sum();
            let werror = if sum + psum > f64::MIN_POSITIVE { 2.0 * diff / (sum + psum) } else { 0.0 };
            ctx.info(CALLER, &format!("Relative Change:{}", e_fmt(werror, 11, 4)), 4);
            if werror < tol {
                break;
            }
        }

        // `res: pout` and `res: dRout` for the outlet (ArteryOutlet.F90:620-651).
        for bc in 0..nbc {
            let Some(j) = lumped[bc] else { continue };
            let pres = self.pnodal[j];
            let radius = (self.anodal[j] / PI).sqrt();
            let dr = radius - art.radius;
            let sim = &mut ctx.sim.model.simulation;
            // `WRITE(Name,'(A,I0)') 'res: pout',bc` unless Connections is 1.
            let (pout, drout) =
                if connections == 1 { ("res: pout".to_string(), "res: dRout".to_string()) } else { (format!("res: pout{}", bc + 1), format!("res: dRout{}", bc + 1)) };
            elmer_solver::results::add_result(sim, &pout, pres);
            elmer_solver::results::add_result(sim, &drout, dr);
        }
        Ok(())
    }
}

/// `LocalMatrix` (ArteryOutlet.F90:658-725): with `Lambda = sum(Lelem *
/// Basis)` at `n+1` Gauss points, `Mass = Basis Basis`, `Stiff = Lambda
/// Basis sum_i dBasisdx(:,i)` (`i` up to `CoordinateSystemDimension`) and
/// the force `L Basis` (the host's `l`, see [`Lumped`]); no radius weight.
fn local_matrix(
    basis: &LagrangeBasis,
    ev: &mut BasisEval,
    etype: elmer_core::ElementType,
    xyz: &[[f64; 3]],
    lelem: &[f64],
    l: f64,
    dim: usize,
) -> Result<LocalSystem, SolverError> {
    let n = xyz.len();
    let rule = elmer_fe::quadrature::gauss_points(etype, Some(n + 1)).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
    let mut stiff = vec![0.0; n * n];
    let mut mass = vec![0.0; n * n];
    let mut force = vec![0.0; n];
    for t in 0..rule.len() {
        basis
            .eval(etype, xyz, [rule.u[t], rule.v[t], rule.w[t]], ev)
            .map_err(|m| SolverError::fatal("ElementInfo", m))?;
        let s = rule.s[t] * ev.det_j;
        let b = &ev.basis[..n];
        let lambda = (0..n).fold(0.0, |a, i| a + lelem[i] * b[i]);
        for p in 0..n {
            force[p] += l * b[p] * s;
        }
        for p in 0..n {
            for q in 0..n {
                // `Basis(p) * Basis(q) * s`: Fortran's `s` is `S`, the
                // weight times the metric.
                mass[p * n + q] += b[p] * b[q] * s;
            }
        }
        for p in 0..n {
            for q in 0..n {
                for i in 0..dim {
                    stiff[p * n + q] += lambda * b[p] * ev.dbasis_dx[q][i] * s;
                }
            }
        }
    }
    Ok(LocalSystem { n, stiff, mass: Some(mass), damp: None, force })
}

/// `Element % TYPE % NodeU/V/W` of node `k`.
fn node_uvw(code: u16, k: usize) -> Result<[f64; 3], SolverError> {
    let d = elmer_fe::element_type(code).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let at = |v: &Vec<f64>| v.get(k).copied().unwrap_or(0.0);
    Ok([at(&d.node_u), at(&d.node_v), at(&d.node_w)])
}

/// `LumpedFluidicForce` (ArteryOutlet.F90:875-1115) without the viscous
/// stress: over the flow mesh's boundary elements of each lumped BC, the
/// pressure force `p n`, the flux `u . n` and the normal, weighted with
/// `2 pi r` off Cartesian; then `Area = |sum n|`, `Force = (F . sum n) /
/// Area`.
fn lumped_fluidic_force(
    ctx: &SolverCtx<'_>,
    mesh: &dyn MeshView,
    lumped: &[Option<usize>],
    dim: usize,
    params: &ParamMap,
) -> Result<Lumped, SolverError> {
    ctx.info("LumpedForceCompute", "-------------------------------------", 4);
    ctx.info("LumpedForceCompute", "Computing Lumped Boundary:  ", 4);
    ctx.info("LumpedForceCompute", "-------------------------------------", 4);
    let nbc = lumped.len();
    let mut out = Lumped { forces: vec![0.0; nbc], areas: vec![0.0; nbc], fluxes: vec![0.0; nbc], l: None };
    let name = params.string("velocity field name").unwrap_or("flow solution");
    let vars = ctx.first_mesh_vars().ok_or_else(|| unsupported("the flow mesh's variables are not reachable"))?;
    let var = vars
        .get(&elmer_core::normalize_key(name))
        .ok_or_else(|| SolverError::fatal("VariableGet", format!("variable not found: {name}")))?;
    let (perm, values, dofs) = (var.perm.clone(), &var.values, var.dofs);
    let slot = |k: u32| -> Option<usize> {
        match &perm {
            Some(p) => p.get(k as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
            None => Some(k as usize),
        }
    };
    let basis = LagrangeBasis::new(dim);
    let (mut ev, mut pev) = (BasisEval::default(), BasisEval::default());
    let nb = mesh.n_bulk();
    for k in 0..nbc {
        if lumped[k].is_none() {
            continue;
        }
        let mut force = [0.0f64; 3];
        let mut sum_normal = [0.0f64; 3];
        let mut flux = 0.0f64;
        for t in nb..nb + mesh.n_boundary() {
            let e = ElemId(t as u32);
            let el = mesh.element(e);
            if el.etype.0 == 101 || ctx.sim.model.bc_of_tag(el.tag) != Some(k + 1) {
                continue;
            }
            let nodes = el.nodes.to_vec();
            let n = nodes.len();
            // `ALL(Var % Perm(Parent % NodeIndexes(1:n)) > 0)`: the parent's
            // first n nodes.
            let covers = |p: ElemId| mesh.element(p).nodes.iter().take(n).all(|&q| slot(q).is_some());
            let [left, right] = el.parents;
            let parent = match (left.filter(|&p| covers(p)), right.filter(|&p| covers(p))) {
                (Some(p), _) | (None, Some(p)) => p,
                _ => {
                    ctx.warn("LumpedForceCompute", "No flow solution available for specified boundary");
                    continue;
                }
            };
            let pel = mesh.element(parent);
            let pnodes = pel.nodes.to_vec();
            let pn = pnodes.len();
            let mut velocity = vec![[0.0f64; 3]; pn];
            let mut pressure = vec![0.0f64; pn];
            for (i, &q) in pnodes.iter().enumerate() {
                let s = slot(q).ok_or_else(|| SolverError::fatal(CALLER, "a parent node outside the flow solution"))?;
                for j in 0..dim {
                    velocity[i][j] = values[dofs * s + j];
                }
                pressure[i] = values[dofs * s + dofs - 1];
            }
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&q| mesh.coord(q)).collect();
            let pxyz: Vec<[f64; 3]> = pnodes.iter().map(|&q| mesh.coord(q)).collect();
            let mut loc = vec![[0.0f64; 3]; n];
            for (i, &q) in nodes.iter().enumerate() {
                if let Some(j) = pnodes.iter().position(|&r| r == q) {
                    loc[i] = node_uvw(pel.etype.0, j)?;
                }
            }
            let def = elmer_fe::element_type(el.etype.0).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(el.etype, Some(def.gauss_points))
                .map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            for l in 0..rule.len() {
                let uvw = [rule.u[l], rule.v[l], rule.w[l]];
                basis.eval(el.etype, &xyz, uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let b = ev.basis[..n].to_vec();
                // Off Cartesian (all that is ported): s * 2 pi xpos.
                let xpos = (0..n).fold(0.0, |a, i| a + xyz[i][0] * b[i]);
                let s = rule.s[l] * ev.det_j * 2.0 * PI * xpos;
                let normal = elmer_solver::boundary_normal(mesh, &ctx.sim.model, e, [uvw[0], uvw[1]])?;
                let puvw: [f64; 3] = std::array::from_fn(|c| (0..n).fold(0.0, |a, i| a + b[i] * loc[i][c]));
                basis.eval(pel.etype, &pxyz, puvw, &mut pev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let pb = &pev.basis[..pn];
                let mut normal_velo = 0.0;
                for j in 0..dim {
                    normal_velo += normal[j] * (0..pn).fold(0.0, |a, q| a + pb[q] * velocity[q][j]);
                }
                let p = (0..pn).fold(0.0, |a, q| a + pressure[q] * pb[q]);
                let mut stress = [[0.0f64; 3]; 3];
                for i in 0..dim {
                    stress[i][i] -= p;
                }
                let lforce: [f64; 3] = std::array::from_fn(|i| -(0..3).fold(0.0, |a, j| a + stress[i][j] * normal[j]));
                for i in 0..3 {
                    force[i] += s * lforce[i];
                    sum_normal[i] += s * normal[i];
                }
                flux += s * normal_velo;
            }
            out.l = Some(rule.len() + 1);
        }
        let area = (sum_normal[0].powi(2) + sum_normal[1].powi(2) + sum_normal[2].powi(2)).sqrt();
        out.areas[k] = area;
        out.forces[k] = (force[0] * sum_normal[0] + force[1] * sum_normal[1] + force[2] * sum_normal[2]) / area;
        out.fluxes[k] = flux;
    }
    Ok(out)
}

/// Whether a section names `entry` of this library as a procedure.
fn names_entry(p: &ParamMap, entry: &str) -> bool {
    p.0.values().any(|v| match v {
        Value::Dependent(d) => match &d.kind {
            elmer_core::DependentKind::Procedure { library, entry: e } => {
                elmer_expr::udf::normalize_library(library).eq_ignore_ascii_case(LIBRARY) && e.eq_ignore_ascii_case(entry)
            }
            _ => false,
        },
        _ => false,
    })
}

/// The user functions of `ArteryOutlet`, when a section names them:
///
/// - `OutletInit`: `4 sqrt( (Beta/(2 rho)) sqrt(Aref) )` of the material of
///   `Model % CurrentElement`'s body. Named in initial conditions only, and
///   the bodies of those initial conditions sharing one material, it is that
///   material's.
/// - `OutletPres`: `-res: pout` (0 before OutletCompute adds it).
/// - `OutletdX`: `res: dRout` (0 before), the axisymmetric branch.
///
/// Both are 0 when OutletCompute found its coupling through the solver
/// section or `1D Fluid Coupling` (the ArteryOutlet test): it then names
/// the results `res: pout<bc>` and `res: dRout<bc>`, and the functions'
/// fallbacks read `res: pout <bc>` and `res: dRout <bc>`, with a space,
/// which nothing adds. Those fallbacks are refused when the Simulation
/// section has such a key; `OutletdY` and the Cartesian `OutletdX` are
/// refused.
pub(crate) fn install_udfs(sim: &mut Simulation, mesh: &dyn MeshView) -> Result<(), SolverError> {
    let m = &sim.model;
    let sections = || {
        std::iter::once(&m.simulation)
            .chain(&m.boundary_conditions)
            .chain(&m.materials)
            .chain(&m.body_forces)
            .chain(&m.initial_conditions)
            .chain(&m.bodies)
            .chain(&m.equations)
            .chain(&m.solvers)
    };
    let named = |entry: &str| sections().any(|p| names_entry(p, entry));
    let (init, pres, dx, dy) = (named("OutletInit"), named("OutletPres"), named("OutletdX"), named("OutletdY"));
    if !(init || pres || dx || dy) {
        return Ok(());
    }
    let refuse = |m: &str| Err(SolverError::Unsupported(format!("{LIBRARY}: {m}")));
    if dy {
        return refuse("OutletdY (Fatal in axisymmetric coordinates; Cartesian needs SurfaceCenterPoints)");
    }
    let csys = m.simulation.string("coordinate system").map(str::to_string);
    let cs = CoordinateSystem::from_keyword(csys.as_deref(), mesh.dim())
        .ok_or_else(|| SolverError::fatal("SetCoordinateSystem", "Unknown Coordinate System"))?;
    if dx && cs.kind == elmer_fe::CoordinateKind::Cartesian {
        return refuse("OutletdX in Cartesian coordinates (the outlet center points of SurfaceCenterPoints)");
    }
    if m.simulation.0.keys().any(|k| k.starts_with("res: pout ") || k.starts_with("res: drout ")) {
        return refuse("a res: pout <bc> or res: dRout <bc> in the Simulation section (OutletPres's and OutletdX's fallbacks)");
    }
    let mut winit = None;
    if init {
        let elsewhere = std::iter::once(&m.simulation)
            .chain(&m.boundary_conditions)
            .chain(&m.materials)
            .chain(&m.body_forces)
            .chain(&m.bodies)
            .chain(&m.equations)
            .chain(&m.solvers)
            .any(|p| names_entry(p, "OutletInit"));
        if elsewhere {
            return refuse("OutletInit outside initial conditions (the material of the current element's body)");
        }
        let mut mats = Vec::new();
        for (k, ic) in m.initial_conditions.iter().enumerate() {
            if !names_entry(ic, "OutletInit") {
                continue;
            }
            for b in &m.bodies {
                if b.integer("initial condition") == Some(k as i32 + 1) {
                    mats.push(b.integer("material").unwrap_or(0));
                }
            }
        }
        mats.dedup();
        let [mat] = mats.as_slice() else {
            return refuse("OutletInit for bodies of different materials");
        };
        let mat = usize::try_from(*mat).ok().filter(|&k| (1..=m.materials.len()).contains(&k));
        let mat = mat.ok_or_else(|| SolverError::fatal("OutletInit", "the body has no Material"))?;
        let p = &m.materials[mat - 1];
        let get = |k: &str| -> Result<f64, SolverError> {
            match p.get(k) {
                None => Ok(0.0),
                Some(Value::Real { data, .. }) if data.len() == 1 => Ok(data[0]),
                Some(Value::Integer(v)) if v.len() == 1 => Ok(f64::from(v[0])),
                Some(_) => Err(SolverError::Unsupported(format!("OutletInit: {k} that is not a constant"))),
            }
        };
        let a = Artery::new(
            get("density")?,
            get("artery wall youngs modulus")?,
            get("artery radius")?,
            get("artery wall thickness")?,
            get("artery poisson ratio")?,
        );
        winit = Some(4.0 * a.c0());
    }
    let live = sim.live_model(mesh);
    for into in [&*sim.backends.udfs, UdfRegistry::global()] {
        if let Some(w) = winit {
            into.register_fortran(LIBRARY, "OutletInit", Udf::Node(Arc::new(move |_, _| w)));
        }
        let l = Arc::clone(&live);
        into.register_fortran(
            LIBRARY,
            "OutletPres",
            Udf::Node(Arc::new(move |_, _| -l.simulation_real("res: pout").unwrap_or(0.0))),
        );
        let l = Arc::clone(&live);
        into.register_fortran(
            LIBRARY,
            "OutletdX",
            Udf::Node(Arc::new(move |_, _| l.simulation_real("res: dRout").unwrap_or(0.0))),
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_mesh_numbers_nodes_as_create_line_mesh() {
        let mut p = ParamMap::new();
        p.insert("1D Element Order", Value::Integer(vec![2]));
        p.insert("1D Number Of Elements", Value::Integer(vec![2]));
        p.insert("1D Mesh Length", Value::real(0.1));
        p.insert("1D Active Direction", Value::Integer(vec![-2]));
        p.insert("1D Body Id", Value::Integer(vec![5]));
        let (name, m) = create_line_mesh(&p).unwrap();
        assert_eq!(name, "1d_mesh");
        assert_eq!(m.nodes.len(), 5);
        assert_eq!(m.nodes[4], [0.0, -0.1, 0.0]);
        assert_eq!(m.bulk[0].nodes, vec![0, 2, 1]);
        assert_eq!(m.bulk[1].nodes, vec![2, 4, 3]);
        assert!(m.bulk.iter().all(|e| e.code == 203 && e.body == 5));
    }
}
