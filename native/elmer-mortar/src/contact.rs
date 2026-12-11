//! Mortar contact (`Apply Contact BCs`): `DetermineContact`
//! (ContactUtils.F90) with the projectors it works on and the constraint
//! matrix they give, as the [`elmer_solver::ContactBackend`] the library
//! calls during a solver's nonlinear iteration.
//!
//! Per iteration (DefUtils.F90):
//! 1. `DefaultInitialize`: the `Mortar BC Nonlinear` projectors are generated
//!    on the mesh displaced by the current solution (`Displace Mesh At Init`).
//! 2. `DefaultFinishBoundaryAssembly`: `DetermineContact` on the assembled
//!    system, before the Dirichlet conditions: the contact load `A x - b`, the
//!    contact pressure, the mortar distance, the normal and tangent active
//!    sets, and their transfer to the master side.
//! 3. `DefaultSolve`: `GenerateConstraintMatrix` from the projectors with
//!    `MortarBC % Active`, `Rhs` and `Perm`.
//!
//! Ported: Cartesian and normal-tangential slip, stick and tie contact, also
//! in residual mode, on a flat or plane projector of nodal dofs; the initial
//! contact types (`Nonlinear System | Transient System Initial Tie|Stick|Slip
//! Contact`), `Contact Active|Passive Condition`, the contact velocity
//! (`Apply Contact Velocity`, by default in a transient run), the slide
//! friction of a slip contact (`Dynamic Friction Coefficient`,
//! `SetSlideFriction`), `Debug Normals`, the normal projector, the
//! rotational ones with a given `Normal Sign`, `Use Nodal Normal`. Refused:
//! friction contact, the stick coefficient, p-elements with
//! dofs beyond the nodes, conservative active sets, `Contact Active Set
//! Minimum`, linear gaps and loads,
//! Lagrange-multiplier based contact, dual projectors.

use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

use elmer_core::{normalize_key, BasisEval, ElemId, ElementRef, FieldKind, MeshView, NullLogger, ParamMap, Params, Value, NO_DOF};
use elmer_fe::{element_info, element_type, gauss_points, MetricStatus};
use elmer_solver::{SolverCtx, SolverError, Variable};

use crate::constraint::{generate_constraint_matrix, ConstraintTarget};
use crate::interface::{create_interface_meshes, map_interface_coordinate};
use crate::projector::{generate_mortar_projectors, projector_section, Projector, ProjectorEnv};

const CALLER: &str = "DetermineContact";

fn flag(p: &dyn Params, k: &str) -> bool {
    p.logical(k).unwrap_or(false)
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

fn fatal(msg: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, msg)
}

fn mortar_err(e: crate::MortarError) -> SolverError {
    SolverError::from(e)
}

/// Replaces the mesh's node coordinates (the runner's movable mesh).
pub type NodeMover = Arc<dyn Fn(&[[f64; 3]]) + Send + Sync>;

thread_local! {
    static MOVER: std::cell::RefCell<Option<NodeMover>> = const { std::cell::RefCell::new(None) };
}

/// Installs the runner's node mover for the solvers run on this thread,
/// returning the previous one. Without one the projectors are generated on
/// a displaced view of the mesh, which leaves the coordinates untouched.
pub fn install_node_mover(m: Option<NodeMover>) -> Option<NodeMover> {
    MOVER.with(|c| std::mem::replace(&mut *c.borrow_mut(), m))
}

fn mover() -> Option<NodeMover> {
    MOVER.with(|c| c.borrow().clone())
}

/// `DisplaceMesh( Mesh, Update, sgn, Perm, DOFs )` without `UpdateDirs`
/// on a copy of the coordinates.
fn displaced(coords: &[[f64; 3]], update: &[f64], sgn: f64, perm: &[u32], dofs: usize) -> Vec<[f64; 3]> {
    let mut out = coords.to_vec();
    for (i, x) in out.iter_mut().enumerate().take(perm.len()) {
        let k = perm[i];
        if k == NO_DOF {
            continue;
        }
        let k = dofs * k as usize;
        for d in 0..dofs.min(3) {
            x[d] += sgn * update[k + d];
        }
    }
    out
}

/// The mesh with the solution added to its coordinates (`DisplaceMesh(+1,
/// Values, Perm, Dofs)` without `UpdateDirs`: the first `min(dofs, 3)`
/// components).
struct DisplacedMesh<'a> {
    mesh: &'a dyn MeshView,
    values: &'a [f64],
    perm: &'a [u32],
    dofs: usize,
}

impl MeshView for DisplacedMesh<'_> {
    fn dim(&self) -> usize {
        self.mesh.dim()
    }
    fn n_nodes(&self) -> usize {
        self.mesh.n_nodes()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        let mut x = self.mesh.coord(node);
        if let Some(&s) = self.perm.get(node as usize) {
            if s != NO_DOF {
                for (d, xd) in x.iter_mut().enumerate().take(self.dofs.min(3)) {
                    *xd += self.values[self.dofs * s as usize + d];
                }
            }
        }
        x
    }
    fn n_bulk(&self) -> usize {
        self.mesh.n_bulk()
    }
    fn n_boundary(&self) -> usize {
        self.mesh.n_boundary()
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        self.mesh.element(e)
    }
}

/// `Model % Solver % MortarBCs(bc)` of a contact boundary.
#[derive(Default)]
struct MortarBc {
    /// `Active`, `cdofs` per projector row.
    active: Vec<bool>,
    /// `Rhs`, `cdofs` per projector row.
    rhs: Vec<f64>,
    /// `Perm`: parent node -> projector row + 1 (0 when absent).
    perm: Vec<u32>,
    master_scale: f64,
}

/// One contact solver's state.
#[derive(Default)]
struct SolverContact {
    /// `MortarBCs(i) % Projector`, regenerated at each `DefaultInitialize`.
    projectors: Vec<Option<Projector>>,
    /// `Flat Projector Coordinate` as `FlatInterfaceMeshes` stores it.
    flat_dim: Vec<usize>,
    /// `Plane Projector Normal` as `PlaneInterfaceMeshes` stores it.
    plane_normal: Vec<Option<[f64; 3]>>,
    bcs: HashMap<usize, MortarBc>,
    /// The mesh as `begin_initialize` moved it, with the move to undo.
    moved: Option<Moved>,
    /// The static projectors (no `Mortar BC Nonlinear`: tie contacts),
    /// generated once per solver activation as SolverActivate does
    /// (MainUtils.F90:5475), with their interface data, and the
    /// (timestep, coupled iteration) of that activation.
    statics: Option<Generated>,
    static_key: Option<(i64, i64)>,
}

/// Projectors with their `Flat Projector Coordinate` and `Plane Projector
/// Normal`.
#[derive(Clone)]
struct Generated {
    projectors: Vec<Option<Projector>>,
    flat_dim: Vec<usize>,
    plane_normal: Vec<Option<[f64; 3]>>,
}

/// FlatInterfaceMeshes and PlaneInterfaceMeshes store what they detect in
/// the boundary condition, `ListAddInteger( BParams, 'Flat Projector
/// Coordinate', FlatDim )` and `ListAddConstRealArray( BParams, 'Plane
/// Projector Normal', 3, 1, PlaneNormal )` (MortarUtils.F90:7955 and 8092).
/// The plane normal is determined only when the boundary condition does
/// not have it (8016-8019): every later generation, the nonlinear ones on
/// the displaced mesh included, reads it back. The flat coordinate is
/// detected, and stored over the previous one, whenever `Flat Projector
/// Reduce Dimension` is not given: its `ListGetLogical` (7915) overwrites
/// the `Found` of the coordinate's `ListGetInteger` (7914) that guards the
/// detection (7917).
fn store_detected(bcs: &mut [ParamMap], g: &Generated) {
    for (i, bc) in bcs.iter_mut().enumerate() {
        if let Some(d) = g.flat_dim.get(i).copied().filter(|&d| d > 0) {
            if bc.get("flat projector reduce dimension").is_none() {
                bc.insert("Flat Projector Coordinate", Value::Integer(vec![d as i32]));
            }
        }
        if let Some(n) = g.plane_normal.get(i).copied().flatten() {
            if bc.get("plane projector normal").is_none() {
                bc.insert("Plane Projector Normal", Value::Real { rows: 3, cols: 1, data: n.to_vec() });
            }
        }
    }
}

/// (moved coordinates, solution, perm, dofs) of a `DisplaceMesh(+1)`.
type Moved = (Vec<[f64; 3]>, Vec<f64>, Vec<u32>, usize);

/// The contact backend: the state of every contact solver, by solver id.
pub struct MortarContact {
    /// Where `Save Projector` files go.
    pub case_dir: PathBuf,
    /// `CoordinateSystemDimension()`.
    pub coord_dim: usize,
    state: Mutex<HashMap<usize, SolverContact>>,
    /// `DetermineContact`'s `FirstTime` (a `SAVE`d local): true until its
    /// first call returns.
    first_time: Mutex<bool>,
}

impl MortarContact {
    pub fn new(case_dir: PathBuf, coord_dim: usize) -> Arc<Self> {
        Arc::new(Self {
            case_dir,
            coord_dim,
            state: Mutex::new(HashMap::new()),
            first_time: Mutex::new(true),
        })
    }
}

/// Solver-level keywords whose code is not ported.
fn check_solver(p: &dyn Params, simulation: &dyn Params) -> Result<(), SolverError> {
    for k in [
        "apply mortar bcs",
        "apply integral bcs",
        "use lagrange multiplier for contact",
        "contact linear basis",
    ] {
        if flag(p, k) {
            return Err(unsupported(&format!("'{k}' with Apply Contact BCs")));
        }
    }
    for k in [
        "apply limiter conservative add after iterations",
        "apply limiter conservative remove after iterations",
        "mortar bc master solver",
    ] {
        if p.get(k).is_some() {
            return Err(unsupported(&format!("'{k}' with Apply Contact BCs")));
        }
    }
    for k in ["contact bcs linear gap", "contact bcs linear loads"] {
        if flag(simulation, k) {
            return Err(unsupported(k));
        }
    }
    Ok(())
}

/// `RotationalProjector` (CU:252-253).
fn rotational_projector(bc: &dyn Params) -> bool {
    flag(bc, "rotational projector") || flag(bc, "cylindrical projector")
}

/// `DistSign` as `Normal Sign Negative` / `Normal Sign Positive` enforce it
/// (CU:1660-1661), the positive one last.
fn normal_sign(bc: &dyn Params) -> Option<i32> {
    if flag(bc, "normal sign positive") {
        Some(1)
    } else if flag(bc, "normal sign negative") {
        Some(-1)
    } else {
        None
    }
}

/// CU:1074-1106, `Use Nodal Normal`: the row's normal and tangents as the
/// average of its columns' n-t frames (`(coefficient, frame)`), weighted by
/// the projector and normalised. The second tangent is divided by the length
/// of the first one, already 1 then, as the Fortran has it.
fn nodal_normal(cols: impl Iterator<Item = (f64, [[f64; 3]; 3])>, cdofs: usize) -> [[f64; 3]; 3] {
    let mut v = [[0.0f64; 3]; 3];
    for (coeff, a) in cols {
        for (c, vc) in v.iter_mut().enumerate().take(cdofs) {
            for (d, vd) in vc.iter_mut().enumerate() {
                *vd += coeff * a[d][c];
            }
        }
    }
    let len = |a: [f64; 3]| (a[0].powi(2) + a[1].powi(2) + a[2].powi(2)).sqrt();
    for c in 0..cdofs {
        let l = len(v[c.min(1)]);
        v[c].iter_mut().for_each(|x| *x /= l);
    }
    v
}

/// Boundary-level keywords of a contact boundary whose code is not ported.
fn check_bc(bc: &dyn Params) -> Result<(), SolverError> {
    if flag(bc, "create dual projector") {
        return Err(unsupported("'create dual projector' on a contact boundary"));
    }
    // CU:1646-1661: CalculateContactPressure finds no sign of the distance
    // for a rotational projector; without `Normal Sign` the Fortran uses an
    // unset variable.
    let found_sign = ["flat projector", "plane projector", "normal projector"].iter().any(|k| flag(bc, k));
    if !found_sign && rotational_projector(bc) && normal_sign(bc).is_none() {
        return Err(unsupported("a rotational contact projector without Normal Sign Negative or Normal Sign Positive"));
    }
    for k in [
        "stick contact coefficient",
        "contact active set minimum",
    ] {
        if bc.get(k).is_some() {
            return Err(unsupported(&format!("'{k}'")));
        }
    }
    Ok(())
}

/// The contact type of a boundary (CU:344-373).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ContactType {
    Slip,
    Tie,
    Stick,
    Friction,
    /// The first of the type keywords is there and false: CU:364-373 looks
    /// no further, and no type is set.
    None,
}

impl ContactType {
    fn name(self) -> &'static str {
        match self {
            ContactType::Slip => "Slip Contact",
            ContactType::Tie => "Tie Contact",
            ContactType::Stick => "Stick Contact",
            ContactType::Friction => "Friction Contact",
            ContactType::None => "No Contact Type",
        }
    }
}

fn contact_type(bc: &dyn Params, warn: &dyn Fn()) -> Result<ContactType, SolverError> {
    if let Some(t) = bc.string("contact type") {
        return match t.to_ascii_lowercase().as_str() {
            "slip" | "slide" => Ok(ContactType::Slip),
            "tie" => Ok(ContactType::Tie),
            "stick" => Ok(ContactType::Stick),
            "friction" => Ok(ContactType::Friction),
            other => Err(fatal(format!("Unknown contact type: {other}"))),
        };
    }
    for (k, t) in [
        ("stick contact", ContactType::Stick),
        ("tie contact", ContactType::Tie),
        ("friction contact", ContactType::Friction),
    ] {
        if let Some(v) = bc.logical(k) {
            return Ok(if v { t } else { ContactType::None });
        }
    }
    for k in ["slip contact", "slide contact"] {
        if let Some(v) = bc.logical(k) {
            return Ok(if v { ContactType::Slip } else { ContactType::None });
        }
    }
    warn();
    Ok(ContactType::Slip)
}

/// CU:384-427: at the start of the nonlinear (`NonlinIter <= EasyIters`) or
/// transient (`Timestep == 1`) iteration, or of both, `[Nonlinear System |
/// Transient System] Initial Tie|Stick|Slip Contact` replace the contact
/// type, tie before stick before slip. Returns the type and `SkipFriction`
/// (true when replaced).
///
/// The third round of the loop, meant for the plain `Initial Tie|Stick|Slip
/// Contact`, asks for `TRIM('')//' Initial Tie Contact'`: ListFind
/// (Lists.F90:2284) keeps the leading blank, so no keyword of a sif matches
/// and the plain forms never act ([`warn_plain_initial`]).
fn initial_contact(
    bc: &dyn Params,
    ctype: ContactType,
    nonlin_iter: i64,
    timestep: i64,
    easy_iters: i64,
) -> (ContactType, bool) {
    let (mut tie, mut stick, mut slip) = (false, false, false);
    for (prefix, skip) in [
        ("nonlinear system ", nonlin_iter > easy_iters),
        ("transient system ", timestep > 1),
    ] {
        if skip {
            continue;
        }
        tie |= flag(bc, &format!("{prefix}initial tie contact"));
        stick |= flag(bc, &format!("{prefix}initial stick contact"));
        slip |= flag(bc, &format!("{prefix}initial slip contact"));
    }
    if tie {
        (ContactType::Tie, true)
    } else if stick {
        (ContactType::Stick, true)
    } else if slip {
        (ContactType::Slip, true)
    } else {
        (ctype, false)
    }
}

/// The plain `Initial Tie|Stick|Slip Contact` has no effect in Elmer (see
/// [`initial_contact`]), nor here.
fn warn_plain_initial(bc: &dyn Params, ctx: &SolverCtx<'_>) {
    for k in ["Initial Tie Contact", "Initial Stick Contact", "Initial Slip Contact"] {
        if flag(bc, &k.to_ascii_lowercase()) {
            ctx.warn(CALLER, &format!("> {k} < has no effect: use its Nonlinear System or Transient System form"));
        }
    }
}

impl MortarContact {
    /// `GenerateProjectors( Model, Solver, Nonlinear )` on `view`, with the
    /// interface data FlatInterfaceMeshes and PlaneInterfaceMeshes detect
    /// (CU:260 and CU:263 read them back); [`store_detected`] puts them in
    /// the boundary condition as they do.
    fn generate(&self, ctx: &SolverCtx<'_>, view: &DisplacedMesh<'_>, nonlinear: bool) -> Result<Generated, SolverError> {
        let model = &ctx.sim.model;
        let resolved = model.boundary_conditions.iter().map(|b| projector_section(ctx, b)).collect::<Result<Vec<_>, _>>()?;
        let (simulation, solver) = (projector_section(ctx, &model.simulation)?, projector_section(ctx, ctx.params())?);
        let bcs: Vec<&dyn Params> = resolved.iter().map(|b| &**b as &dyn Params).collect();
        let bc_of = |tag: i32| model.bc_of_tag(tag);
        let env = ProjectorEnv {
            mesh: view,
            bcs: &bcs,
            bc_of: &bc_of,
            simulation: &*simulation,
            solver: Some(&*solver),
            coord_dim: self.coord_dim,
            log: ctx.log,
            discont_perm: None,
            edges: None,
            halo: None,
            rotor: None,
            bc_values: None,
        };
        let timestep = ctx.sim.vars.scalar("timestep").map_or(0, |t| t.round() as i32);
        let projectors = match generate_mortar_projectors(&env, &[], nonlinear, &self.case_dir, timestep).map_err(mortar_err)? {
            Some((p, false)) => p,
            Some((_, true)) => return Err(unsupported("Save Projector And Stop")),
            None => vec![None; bcs.len()],
        };
        // FlatInterfaceMeshes detects the coordinate at each generation
        // unless Flat Projector Reduce Dimension is given (MortarUtils.F90:
        // 7914-7917) and stores it (CU:260 reads it back).
        // PlaneInterfaceMeshes determines the plane normal unless the
        // boundary condition has it, and stores it there (CU:263).
        let mut flat_dim = vec![0usize; bcs.len()];
        let mut plane_normal = vec![None; bcs.len()];
        for (i, p) in projectors.iter().enumerate() {
            let (flat, plane) = (flag(bcs[i], "flat projector"), flag(bcs[i], "plane projector"));
            if p.is_none() || !(flat || plane) {
                continue;
            }
            let target = bcs[i].integer("mortar bc").or_else(|| bcs[i].integer("contact bc")).unwrap_or(0).max(0) as usize;
            let split = model.simulation.logical("mortar bcs split quadratic").unwrap_or(false);
            if let Some((mut b1, mut b2)) =
                create_interface_meshes(view, &bc_of, bcs.len(), i + 1, target, split).map_err(mortar_err)?
            {
                let map: Option<Vec<i32>> = match bcs[i].get("projector coordinate mapping") {
                    Some(elmer_core::Value::Integer(v)) => Some(v.clone()),
                    _ => None,
                };
                map_interface_coordinate(&mut b1, &mut b2, map.as_deref()).map_err(mortar_err)?;
                if flat {
                    flat_dim[i] = crate::level::flat_interface_meshes(&mut b1, &mut b2, bcs[i], self.coord_dim, &NullLogger);
                } else {
                    plane_normal[i] = Some(
                        crate::level::plane_interface_meshes(&mut b1, &mut b2, bcs[i], self.coord_dim, self.coord_dim, &NullLogger)
                            .map_err(mortar_err)?,
                    );
                }
            }
        }
        Ok(Generated { projectors, flat_dim, plane_normal })
    }

    /// The static projectors of this activation of the solver: generated
    /// on the undisplaced mesh when the (timestep, coupled iteration) is
    /// new, kept through its nonlinear iterations.
    fn activate_statics(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let it = |k: &str| ctx.sim.vars.scalar(k).map_or(0, |v| v.round() as i64);
        let key = (it("timestep"), it("coupled iter"));
        let id = ctx.solver_id();
        if self.state.lock().expect("contact state").get(&id).is_some_and(|s| s.static_key == Some(key)) {
            return Ok(());
        }
        let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
        let perm = f.perm.ok_or_else(|| fatal("solver variable has no permutation"))?.to_vec();
        let zeros = vec![0.0; f.values.len()];
        let view = DisplacedMesh { mesh: ctx.mesh, values: &zeros, perm: &perm, dofs: f.dofs };
        let g = self.generate(ctx, &view, false)?;
        store_detected(&mut ctx.sim.model.boundary_conditions, &g);
        let mut state = self.state.lock().expect("contact state");
        let s = state.entry(id).or_default();
        s.statics = Some(g);
        s.static_key = Some(key);
        Ok(())
    }
}

impl elmer_solver::ContactBackend for MortarContact {
    fn begin_initialize(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        self.activate_statics(ctx)?;
        // DefUtils.F90:3916-3928: with an n-t boundary or a nonlinear
        // projector, `Displace Mesh At Init` (ElasticSolver_Init's default)
        // moves the mesh by the solution for the n-t setup and the
        // projectors; `initialize` moves it back.
        let name = ctx.variable_name().ok_or_else(|| fatal("solver has no variable"))?.to_string();
        let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
        let perm = f.perm.ok_or_else(|| fatal("solver variable has no permutation"))?.to_vec();
        let (values, dofs) = (f.values.to_vec(), f.dofs);
        let bcs = &ctx.sim.model.boundary_conditions;
        let any_nt = bcs.iter().any(|b| flag(b, &format!("normal-tangential {name}")));
        let any_proj = bcs.iter().any(|b| flag(b, "mortar bc nonlinear"));
        let do_displace = dofs > 1 && (any_nt || any_proj) && ctx.params().logical("displace mesh at init").unwrap_or(true);
        let Some(m) = mover().filter(|_| do_displace) else { return Ok(()) };
        let base: Vec<[f64; 3]> = (0..ctx.mesh.n_nodes() as u32).map(|n| ctx.mesh.coord(n)).collect();
        let moved = displaced(&base, &values, 1.0, &perm, dofs);
        ctx.info("DefaultInitialize", "Displacing mesh for nonlinear projectors", 8);
        m(&moved);
        // DisplaceMesh(.., 1, ..) recomputes Element % hK.
        ctx.stab_after_displace(Some(&perm));
        let id = ctx.solver_id();
        self.state.lock().expect("contact state").entry(id).or_default().moved = Some((moved, values, perm, dofs));
        Ok(())
    }

    fn initialize(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        check_solver(ctx.params(), ctx.simulation_params())?;
        // The projectors act on the nodal dofs: a p element's global dofs
        // must all be its nodes' (bubbles condensed or dropped, p = 1).
        if ctx.solver_dofs().is_some() {
            let nn = ctx.mesh.n_nodes();
            let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
            if f.perm.is_some_and(|p| p.iter().skip(nn).any(|&s| s != NO_DOF)) {
                return Err(unsupported("contact on p-elements with dofs beyond the nodes"));
            }
        }
        let name = ctx.variable_name().ok_or_else(|| fatal("solver has no variable"))?.to_string();
        // `<var> Contact Load` (MainUtils.F90:2437-2466): the solver
        // variable's dofs and perm.
        let load = format!("{name} contact load");
        if ctx.sim.vars.id(&load).is_none() {
            let v = ctx.sim.vars.get(&name).ok_or_else(|| fatal("no solver variable"))?;
            let dofs = v.dofs;
            let var = Variable::new(&load, FieldKind::Nodal, dofs, v.perm.clone(), vec![0.0; v.values.len()]);
            if dofs > 1 {
                ctx.sim.vars.add_with_components(var, &component_names(&load, dofs))?;
            } else {
                ctx.sim.vars.add(var)?;
            }
        }
        for (i, bc) in ctx.sim.model.boundary_conditions.iter().enumerate() {
            if bc.get("mortar bc").is_some() || bc.get("contact bc").is_some() {
                check_bc(bc).map_err(|e| match e {
                    SolverError::Unsupported(m) => SolverError::Unsupported(format!("{m} (boundary condition {})", i + 1)),
                    e => e,
                })?;
            }
        }
        // DefaultInitialize (DefUtils.F90:3916-3952): `Displace Mesh At Init`
        // (ElasticSolver_Init's default) moves the mesh by the solution, the
        // nonlinear projectors are generated, and the mesh is moved back:
        // the round trip is what the rest of the iteration sees.
        let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
        let perm = f.perm.ok_or_else(|| fatal("solver variable has no permutation"))?.to_vec();
        let (values, dofs) = (f.values.to_vec(), f.dofs);
        let any_proj = ctx.sim.model.boundary_conditions.iter().any(|b| flag(b, "mortar bc nonlinear"));
        let do_displace = dofs > 1 && any_proj && ctx.params().logical("displace mesh at init").unwrap_or(true);
        let id = ctx.solver_id();
        let moved = self.state.lock().expect("contact state").entry(id).or_default().moved.take();
        // Without the runner's mover, a displaced view of the mesh instead.
        let view_values = if do_displace && moved.is_none() { values.clone() } else { vec![0.0; values.len()] };
        let disp = DisplacedMesh { mesh: ctx.mesh, values: &view_values, perm: &perm, dofs };
        let generated = if any_proj {
            Some(self.generate(ctx, &disp, true)?)
        } else {
            None
        };
        if let (Some(m), Some((x, u, p, d))) = (mover(), &moved) {
            m(&displaced(x, u, -1.0, p, *d));
        }
        if let Some(g) = &generated {
            store_detected(&mut ctx.sim.model.boundary_conditions, g);
        }
        let n_bcs = ctx.sim.model.boundary_conditions.len();
        let mut state = self.state.lock().expect("contact state");
        let s = state.entry(id).or_default();
        // A boundary's projector is its static one or its nonlinear one.
        let mut all = s.statics.clone().unwrap_or_else(|| Generated {
            projectors: vec![None; n_bcs],
            flat_dim: vec![0; n_bcs],
            plane_normal: vec![None; n_bcs],
        });
        if let Some(g) = generated {
            for (i, p) in g.projectors.into_iter().enumerate() {
                if p.is_some() {
                    all.projectors[i] = p;
                    all.flat_dim[i] = g.flat_dim[i];
                    all.plane_normal[i] = g.plane_normal[i];
                }
            }
        }
        s.projectors = all.projectors;
        s.flat_dim = all.flat_dim;
        s.plane_normal = all.plane_normal;
        Ok(())
    }

    fn finish_boundary(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let id = ctx.solver_id();
        let mut state = self.state.lock().expect("contact state");
        let s = state.get_mut(&id).ok_or_else(|| fatal("Cannot apply contact without projectors!"))?;
        let mut first = self.first_time.lock().expect("first time");
        determine_contact(ctx, s, *first)?;
        *first = false;
        Ok(())
    }

    fn before_solve(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let id = ctx.solver_id();
        let state = self.state.lock().expect("contact state");
        let Some(s) = state.get(&id) else { return Ok(()) };
        let projectors: Vec<Option<Projector>> = s
            .projectors
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let mut p = p.clone()?;
                let m = s.bcs.get(&(i + 1))?;
                p.active = Some(m.active.clone());
                p.rhs = Some(m.rhs.clone());
                p.mortar_perm = true;
                p.master_scale = m.master_scale;
                Some(p)
            })
            .collect();
        let model = &ctx.sim.model;
        let bcs: Vec<&dyn Params> = model.boundary_conditions.iter().map(|b| b as &dyn Params).collect();
        let name = ctx.variable_name().ok_or_else(|| fatal("solver has no variable"))?;
        let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
        let perm = f.perm.ok_or_else(|| fatal("solver variable has no permutation"))?;
        let components = ctx.component_names();
        let target = ConstraintTarget {
            solver: ctx.params(),
            name,
            components: &components,
            dofs: f.dofs,
            dim: self.coord_dim,
            perm,
            n_rows: f.values.len(),
            flip: None,
        };
        let c = generate_constraint_matrix(&bcs, &projectors, &target, ctx.log).map_err(mortar_err)?;
        // `Save Constraint Matrix`: the last generation's.
        if let (Some(c), true) = (&c, flag(ctx.params(), "save constraint matrix")) {
            crate::save::save_constraint_matrix(c, &self.case_dir.join("cm"))
                .map_err(|e| fatal(format!("Save Constraint Matrix: {e}")))?;
        }
        let n_cols = target.n_rows;
        drop(state);
        let c = c.map(|c| {
            let n = c.n_rows();
            elmer_solver::ConstraintMatrix {
                matrix: elmer_core::CsrMatrix {
                    nrows: n,
                    ncols: n_cols + n,
                    row_ptr: c.rows,
                    col_idx: c.cols,
                    values: c.values,
                    diag: None,
                },
                rhs: c.rhs,
                inv_perm: c.inv_perm.into_iter().map(|i| i as u32).collect(),
                tvalues: c.tvalues,
            }
        });
        // ProjectorUtils.F90:956-984: the multipliers of the previous set
        // follow their dofs to the new rows, as the next initial guess.
        let mult = multiplier_name(ctx.params());
        if let (Some(prev), Some(new)) = (ctx.generated_constraints().map(|p| p.inv_perm.clone()), &c) {
            if let Some(v) = ctx.sim.vars.get_mut(&mult) {
                let k = carry_multipliers(&prev, &new.inv_perm, &mut v.values);
                ctx.info(
                    "GenerateConstraintMatrix",
                    &format!("Previous Lagrange multipliers utilized: {k} out of {}", new.inv_perm.len()),
                    8,
                );
            }
        }
        ctx.set_generated_constraints(c);
        Ok(())
    }
}

/// `ComponentName( name, k )` of a field with several dofs.
fn component_names(name: &str, dofs: usize) -> Vec<String> {
    (1..=dofs).map(|k| format!("{name} {k}")).collect()
}

/// `LagrangeMultiplierName` (SolverBasics.F90:1329-1347).
fn multiplier_name(p: &dyn Params) -> String {
    match p.string("lagrange multiplier name") {
        Some(n) => normalize_key(n),
        None => normalize_key(&format!("lagrange multiplier {}", p.string("equation").unwrap_or(""))),
    }
}

/// The redistribution of the multipliers when the constraint rows change
/// (ProjectorUtils.F90:966-979): row `i` takes the value of the first
/// previous row of the same dof, 0 without one. The number of rows found.
fn carry_multipliers(prev: &[u32], new: &[u32], values: &mut Vec<f64>) -> usize {
    let mut first: HashMap<u32, usize> = HashMap::new();
    for (j, &d) in prev.iter().enumerate() {
        first.entry(d).or_insert(j);
    }
    let old = std::mem::take(values);
    values.resize(old.len().max(new.len()), 0.0);
    let mut k = 0;
    for (v, d) in values.iter_mut().zip(new) {
        if let Some(&x) = first.get(d).and_then(|&j| old.get(j)) {
            *v = x;
            k += 1;
        }
    }
    k
}

/// The loop of PickLagrangeMultiplier (CU:644-656): the multipliers of the
/// rows of the first component, into `out` over the contact nodes
/// (`bperm`). The Fortran takes the row's place in the matrix, not its
/// node, as the index of `Perm`; the two are the same only for a solver
/// without bandwidth optimization. That is kept.
fn pick_multipliers(inv_perm: &[u32], dofs: usize, bperm: &[u32], lin: &[f64], out: &mut [f64]) {
    out.iter_mut().for_each(|v| *v = 0.0);
    for (&j, &x) in inv_perm.iter().zip(lin) {
        if j == NO_DOF || !(j as usize).is_multiple_of(dofs) {
            continue;
        }
        if let Some(&k) = bperm.get(j as usize / dofs).filter(|&&k| k != NO_DOF) {
            out[k as usize] = x;
        }
    }
}

/// PickLagrangeMultiplier (CU:594-664): `<var> Lagrange Multiplier` from the
/// multipliers of the last solve (`Export Lagrange Multiplier`), whose rows
/// are those of the constraint matrix it was solved with.
fn pick_lagrange_multiplier(ctx: &mut SolverCtx<'_>, name: &str, dofs: usize) -> Result<(), SolverError> {
    ctx.info(CALLER, "Pick lagrange coefficient from the active set to whole set", 10);
    let Some(lin) = ctx.sim.vars.get(&multiplier_name(ctx.params())).map(|v| v.values.clone()) else {
        ctx.info(CALLER, &format!("No Lagrange multiplier field to pick from, skipping: {name}"), 8);
        return Ok(());
    };
    let inv_perm = ctx.generated_constraints().map(|c| c.inv_perm.clone());
    let v = ctx
        .sim
        .vars
        .get_mut(&format!("{name} lagrange multiplier"))
        .ok_or_else(|| fatal(format!("No Lagrange multiplier field associated with: {name}")))?;
    let inv_perm = inv_perm.ok_or_else(|| fatal(format!("No constraint matrix associated with: {name}")))?;
    let bperm = v.perm.clone().ok_or_else(|| fatal("contact fields have no permutation"))?;
    pick_multipliers(&inv_perm, dofs, &bperm, &lin, &mut v.values);
    v.values_changed = true;
    Ok(())
}

/// What `SetSlideFriction` takes from `DetermineContact`'s boundary loop.
struct SlideFriction {
    bc_ind: usize,
    master_ind: usize,
    rotated: bool,
    cdofs: usize,
    dof_n: usize,
    dof_t1: usize,
    dof_t2: usize,
    t1: [f64; 3],
    t2: [f64; 3],
    timestep: i64,
}

/// `ListGetConstRealArray(list, key)` as the 3-vector `VeloDir(1:3,1)`.
fn const_vector(p: &dyn Params, key: &str) -> Result<Option<[f64; 3]>, SolverError> {
    match p.get(key) {
        None => Ok(None),
        Some(elmer_core::Value::Real { rows, cols, data }) if *rows >= 3 => Ok(Some([data[0], data[*cols], data[2 * cols]])),
        Some(_) => Err(unsupported(&format!("'{key}' other than a constant 3-vector"))),
    }
}

/// `SetSlideFriction` (CU:2432-2611): at each contact node of the slave and
/// master sides off the stick set, the tangent rows of the system less the
/// normal row times the dynamic friction coefficient and the direction of
/// the `Contact Velocity` (or, at the first timestep, `Initial Contact
/// Velocity`) in the node's tangents, else of the computed contact
/// velocity `velo` (`Apply Contact Velocity`).
fn set_slide_friction(
    ctx: &mut SolverCtx<'_>,
    f: &SlideFriction,
    field_perm: &[u32],
    bperm: &[u32],
    nact: &[f64],
    stick: &[f64],
    velo: Option<&[f64]>,
) -> Result<(), SolverError> {
    const KEY: &str = "dynamic friction coefficient";
    let bcs = &ctx.sim.model.boundary_conditions;
    let bc = &bcs[f.bc_ind - 1];
    if bc.get(KEY).is_none() {
        return Ok(());
    }
    ctx.info(CALLER, "Setting contact friction for boundary", 10);
    let mut velo_name = "contact velocity";
    let mut given = bc.get(velo_name).is_some();
    if !given && f.timestep == 1 {
        velo_name = "initial contact velocity";
        given = bc.get(velo_name).is_some();
    }
    if !given && velo.is_none() {
        ctx.info(CALLER, "Contact velocity not defined: Give \"Contact Velocity\" or", 3);
        ctx.info(CALLER, "\"Initial Contact Velocity\" or use e.g. \"Initial Stick Model = True\"", 4);
        return Err(fatal("Cannot continue with friction without direction!"));
    }
    let master_bc = bcs.get(f.master_ind.wrapping_sub(1)).ok_or_else(|| fatal("no master boundary"))?;
    let active_limit = 0.0f64;
    let cdofs = f.cdofs;
    let mut node_done = vec![false; field_perm.len()];
    let mut ops: Vec<(usize, [f64; 3])> = Vec::new();
    let nb = ctx.mesh.n_bulk() as u32;
    for e in (nb..nb + ctx.mesh.n_boundary() as u32).map(ElemId) {
        let b = ctx.bc_id(e);
        let slave = b == Some(f.bc_ind);
        let master = b == Some(f.master_ind);
        if !(slave || master) {
            continue;
        }
        ctx.set_current_element(e);
        for &j in ctx.mesh.element(e).nodes {
            let ju = j as usize;
            if node_done[ju] || field_perm[ju] == NO_DOF {
                continue;
            }
            // Skipping the nodes not in the boundary, not in contact, and
            // in tangent stick.
            let k = bperm[ju];
            if k == NO_DOF {
                continue;
            }
            let k = k as usize;
            if nact[k] <= -active_limit || stick[k] >= active_limit {
                continue;
            }
            node_done[ju] = true;
            let at = |p: &elmer_core::ParamMap| ctx.real_at_node_list(p, KEY, &[j]);
            let coeff = if slave {
                at(bc)?.map_or(0.0, |v| v[0])
            } else {
                // The slave's coefficient when the master has none.
                match at(master_bc)? {
                    Some(v) => v[0],
                    None => at(bc)?.map_or(0.0, |v| v[0]),
                }
            };
            if coeff.abs() < 1.0e-10 {
                continue;
            }
            let rot = if f.rotated { ctx.nt_solution_rotation(j) } else { None };
            let (lt1, lt2) = if f.rotated {
                let a = rot.unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
                ([a[0][1], a[1][1], a[2][1]], [a[0][2], a[1][2], a[2][2]])
            } else {
                (f.t1, f.t2)
            };
            let mut velo_sign = 1.0f64;
            let mut vc = [0.0f64; 3];
            if given {
                let dir = if slave {
                    const_vector(bc, velo_name)?
                } else {
                    match const_vector(master_bc, velo_name)? {
                        Some(d) => Some(d),
                        None => {
                            // The opposite of the slave's velocity.
                            velo_sign = -1.0;
                            const_vector(bc, velo_name)?
                        }
                    }
                }
                .ok_or_else(|| fatal(format!("'{velo_name}' not found")))?;
                let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                vc[f.dof_t1 - 1] = dot(dir, lt1);
                if cdofs == 3 {
                    vc[f.dof_t2 - 1] = dot(dir, lt2);
                }
            } else if let Some(velo) = velo {
                vc[f.dof_t1 - 1] = velo[cdofs * k + f.dof_t1 - 1];
                if cdofs == 3 {
                    vc[f.dof_t2 - 1] = velo[cdofs * k + f.dof_t2 - 1];
                }
                // `Rotated` of GetSolutionRotation: an n-t node.
                if !slave && rot.is_none() {
                    velo_sign = -1.0;
                }
            }
            // Normalised to unity so that it only gives the direction.
            let abs = (vc[0].powi(2) + vc[1].powi(2) + vc[2].powi(2)).sqrt();
            if abs > f64::MIN_POSITIVE {
                for v in vc.iter_mut() {
                    *v = velo_sign * *v / abs;
                }
            } else {
                continue;
            }
            for v in vc.iter_mut() {
                *v *= coeff;
            }
            ops.push((field_perm[ju] as usize, vc));
        }
    }
    let n_done = node_done.iter().filter(|&&d| d).count();
    let sys = ctx.system_mut().ok_or_else(|| fatal("no assembled system"))?;
    let (a, rhs) = (&mut sys.matrix, &mut sys.rhs);
    let mut tangents = vec![f.dof_t1];
    if cdofs == 3 {
        tangents.push(f.dof_t2);
    }
    for (j, vc) in ops {
        let k = cdofs * j + f.dof_n - 1;
        for &t in &tangents {
            let k2 = cdofs * j + t - 1;
            rhs[k2] -= vc[t - 1] * rhs[k];
        }
        for l in a.row_ptr[k]..a.row_ptr[k + 1] {
            let col = a.col_idx[l];
            for &t in &tangents {
                let k2 = cdofs * j + t - 1;
                let l2 = (a.row_ptr[k2]..a.row_ptr[k2 + 1])
                    .find(|&l2| a.col_idx[l2] == col)
                    .ok_or_else(|| fatal("SetSlideFriction: normal and tangent rows of different patterns"))?;
                a.values[l2] -= vc[t - 1] * a.values[l];
            }
        }
    }
    ctx.info(CALLER, &format!("Number of friction nodes: {n_done}"), 10);
    Ok(())
}

/// The contact field names (`GetContactFields`, CU:729-748), in the order
/// they are created.
const FIELDS: [&str; 8] = [
    "contact distance",
    "contact gap",
    "contact normalload",
    "contact slipload",
    "contact weight",
    "contact active",
    "contact stick",
    "lagrange multiplier",
];

/// `DistOffset` of `NormalContactSet` (ContactUtils.F90:1694-1702): the
/// initial depths at the first call, else `Contact Depth Offset`, each a
/// `ListGetCReal`, so it may follow the time or another variable.
fn contact_depth_offset(
    first_time: bool,
    creal: &dyn Fn(&str) -> Result<Option<f64>, SolverError>,
) -> Result<f64, SolverError> {
    let initial = ["mortar bc initial contact depth", "contact depth offset initial"];
    for key in initial.iter().filter(|_| first_time).chain(&["contact depth offset"]) {
        if let Some(x) = creal(key)? {
            return Ok(x);
        }
    }
    Ok(0.0)
}

/// `DetermineContact( Solver )` for the ported subset. The loops index the
/// projector rows and several fields together, as the Fortran does.
#[allow(clippy::needless_range_loop)]
fn determine_contact(ctx: &mut SolverCtx<'_>, s: &mut SolverContact, first_time: bool) -> Result<(), SolverError> {
    ctx.info(CALLER, "Setting up contact conditions", 8);
    let name = ctx.variable_name().ok_or_else(|| fatal("solver has no variable"))?.to_string();
    let (dofs, field_perm, values) = {
        let f = ctx.primary().ok_or_else(|| fatal("solver has no variable"))?;
        (f.dofs, f.perm.ok_or_else(|| fatal("solver variable has no permutation"))?.to_vec(), f.values.to_vec())
    };
    let dim = ctx.mesh.dim();
    let cdofs = if dofs == dim {
        dim
    } else if dofs == dim + 1 {
        ctx.info(CALLER, "We seem to have mixed formulation, ignoring pressure!", 7);
        dim
    } else {
        return Err(fatal(format!("Invalid number of dofs for contact problem: {dofs}")));
    };
    let residual = ctx.params().logical("linear system residual mode") == Some(true);
    let load_eps = ctx.params().real("limiter load tolerance").unwrap_or(f64::EPSILON);
    let val_eps = ctx.params().real("limiter value tolerance").unwrap_or(f64::EPSILON);
    let n_nodes = ctx.mesh.n_nodes();
    let global = |k: &str| ctx.sim.vars.scalar(k).map_or(0, |v| v.round() as i64);
    let (nonlin_iter, timestep) = (global("nonlin iter"), global("timestep"));
    let easy_iters = ctx.params().integer("nonlinear system initial friction iterations").map_or(1, i64::from);
    let debug_normals = flag(ctx.params(), "debug normals");
    let use_nodal_normal = flag(ctx.params(), "use nodal normal");
    // CU:194-199: `Apply Contact Velocity`, by default in a transient run.
    let calculate_velocity = ctx.params().logical("apply contact velocity").unwrap_or_else(|| {
        ctx.simulation_params().string("simulation type").is_some_and(|t| t.eq_ignore_ascii_case("transient"))
    });
    let velo_name = format!("{name} contact velocity");
    // CU:971-982: the displacement of the previous timestep,
    // `PrevValues(:,1)` of a first-order solver, `PrevValues(:,3)` else.
    let prev_disp: Option<Vec<f64>> = if calculate_velocity {
        let id = ctx.solver_id();
        let time_order = ctx.sim.slots.iter().find(|sl| sl.id == id).map_or(0, |sl| sl.time_order);
        let col = if time_order == 1 { 0 } else { 2 };
        let prev = ctx.sim.vars.get(&name).and_then(|v| v.prev_values.get(col)).filter(|p| p.len() == values.len());
        Some(prev.ok_or_else(|| SolverError::fatal("CalculateMortarDistance", "Previous displacement field required!"))?.clone())
    } else {
        None
    };

    pick_lagrange_multiplier(ctx, &name, dofs)?;

    // GetContactFields: on the first call the fields over the nodes of the
    // mortar boundaries and their targets.
    if ctx.sim.vars.id(&format!("{name} {}", FIELDS[0])).is_none() {
        ctx.info(CALLER, "Creating contact fields", 8);
        let model = &ctx.sim.model;
        let mut active_bcs = vec![false; model.boundary_conditions.len() + 1];
        for (i, bc) in model.boundary_conditions.iter().enumerate() {
            let j = bc.integer("mortar bc").or_else(|| bc.integer("contact bc")).unwrap_or(0);
            if j > 0 {
                active_bcs[i + 1] = true;
                if (j as usize) < active_bcs.len() {
                    active_bcs[j as usize] = true;
                }
            }
        }
        let mut bperm = vec![0u32; field_perm.len()];
        let nb = ctx.mesh.n_bulk() as u32;
        for e in (nb..nb + ctx.mesh.n_boundary() as u32).map(ElemId) {
            if ctx.bc_id(e).is_some_and(|b| active_bcs[b]) {
                for &n in ctx.mesh.element(e).nodes {
                    bperm[n as usize] = 1;
                }
            }
        }
        let mut j = 0u32;
        for p in bperm.iter_mut() {
            if *p > 0 {
                j += 1;
                *p = j - 1;
            } else {
                *p = NO_DOF;
            }
        }
        let perm: Arc<[u32]> = bperm.into();
        for f in FIELDS {
            // `Contact Velocity` (cDofs components) comes before the
            // multiplier.
            if f == "lagrange multiplier" && calculate_velocity {
                let n = cdofs * j as usize;
                let var = Variable::new(&velo_name, FieldKind::Nodal, cdofs, Some(perm.clone()), vec![0.0; n]);
                ctx.sim.vars.add_with_components(var, &component_names(&velo_name, cdofs))?;
            }
            let var = Variable::new(&format!("{name} {f}"), FieldKind::Nodal, 1, Some(perm.clone()), vec![0.0; j as usize]);
            ctx.sim.vars.add(var)?;
        }
    }
    let bperm: Vec<u32> = ctx
        .sim
        .vars
        .get(&format!("{name} {}", FIELDS[0]))
        .and_then(|v| v.perm.as_deref().map(<[u32]>::to_vec))
        .ok_or_else(|| fatal("contact fields have no permutation"))?;
    let mut fields: Vec<Vec<f64>> = FIELDS
        .iter()
        .map(|f| ctx.sim.vars.get(&format!("{name} {f}")).map(|v| v.values.clone()).unwrap_or_default())
        .collect();
    let [dist_v, gap_v, nload_v, sload_v, weight_v, nact_v, stick_v, _lag_v] = &mut fields[..] else { unreachable!() };
    nact_v.iter_mut().for_each(|v| *v = -1.0);
    stick_v.iter_mut().for_each(|v| *v = -1.0);
    // VeloVar, when it was created.
    let mut velo_v: Option<Vec<f64>> =
        if calculate_velocity { ctx.sim.vars.get(&velo_name).map(|v| v.values.clone()) } else { None };

    // RotatedDisplacementField: the solution in the n-t components of the
    // n-t nodes, which the assembled system is written in.
    let any_rotated = (0..field_perm.len() as u32).any(|i| ctx.nt_solution_rotation(i).is_some());
    let mut x = values.clone();
    if any_rotated {
        ctx.info(CALLER, "Rotating displacement field", 8);
        for (i, &j) in field_perm.iter().enumerate() {
            if j == NO_DOF || ctx.nt_solution_rotation(i as u32).is_none() {
                continue;
            }
            let j = j as usize;
            let mut v = [0.0; 3];
            v[..cdofs].copy_from_slice(&x[dofs * j..dofs * j + cdofs]);
            let r = ctx.nt_rotate(v, i as u32);
            x[dofs * j..dofs * j + cdofs].copy_from_slice(&r[..cdofs]);
        }
    }
    // CalculateContactLoad: CalculateLoads' A x - b of the assembled system,
    // in parallel summed to every copy of a shared dof.
    let load = ctx.system_loads(&x)?.ok_or_else(|| fatal("no assembled system"))?;
    if let Some(v) = ctx.sim.vars.get_mut(&format!("{name} contact load")) {
        let m = v.values.len().min(load.len());
        v.values[..m].copy_from_slice(&load[..m]);
        v.values_changed = true;
    }

    let n_bcs = ctx.sim.model.boundary_conditions.len();
    for bc_ind in 1..=n_bcs {
        let Some(projector) = s.projectors.get(bc_ind - 1).and_then(Option::as_ref) else { continue };
        ctx.info(CALLER, &format!("Set contact for boundary: {bc_ind}"), 8);
        let bc = &ctx.sim.model.boundary_conditions[bc_ind - 1];
        let rotated = flag(bc, &format!("normal-tangential {name}"));
        // CU:258-282: ActiveDirection from the stored flat coordinate, or the
        // largest component of the plane normal.
        let plane = if flag(bc, "flat projector") {
            None
        } else if flag(bc, "plane projector") {
            Some(
                s.plane_normal
                    .get(bc_ind - 1)
                    .copied()
                    .flatten()
                    .ok_or_else(|| fatal("Plane Projector Normal not set"))?,
            )
        } else if rotational_projector(bc) || flag(bc, "normal projector") {
            None
        } else {
            return Err(fatal("Projector must be current either flat, plane, cylindrical or rotational!"));
        };
        // CU:275-279 and 1274-1280: the rotational and normal projectors, the
        // active direction the normal of the n-t system.
        let (flat_bc, rotational) = (flag(bc, "flat projector"), rotational_projector(bc));
        let normal_proj = flag(bc, "normal projector");
        let active_dir = match plane {
            None if !flat_bc => {
                if !rotated {
                    ctx.warn(CALLER, "Rotational and normal projectors should only work with N-T coordinates!");
                }
                1
            }
            None => match s.flat_dim.get(bc_ind - 1).copied().filter(|&d| d > 0) {
                Some(d) => d,
                None => bc.integer("flat projector coordinate").map_or(cdofs, |d| d as usize),
            },
            Some(_) if rotated => 1,
            Some(pn) => {
                let mut a = 1;
                for i in 2..=3 {
                    if pn[i - 1].abs() > pn[a - 1].abs() {
                        a = i;
                    }
                }
                ctx.info(CALLER, &format!("Active direction set to: {a}"), 6);
                a
            }
        };
        let ctype = contact_type(bc, &|| ctx.warn(CALLER, "No contact type given, assuming > Slip Contact <"))?;
        ctx.info(CALLER, &format!("Using \"{}\" for displacement", ctype.name()), 10);
        if nonlin_iter <= 1 && timestep <= 1 {
            warn_plain_initial(bc, ctx);
        }
        let (ctype, skip_friction) = initial_contact(bc, ctype, nonlin_iter, timestep, easy_iters);
        if skip_friction {
            ctx.info(CALLER, &format!("Reverting to \"{}\" for the start", ctype.name()), 10);
        }
        // Both go through the stick set of TangentContactSet (CU:1944-2030),
        // whose tangent rows `indT1 = ind - DofN + DofT1` come from a local
        // `ind` that is never set (CU:1886, 1959): no result to reproduce.
        if ctype == ContactType::Friction {
            return Err(unsupported(&format!("{} (boundary condition {bc_ind})", ctype.name())));
        }
        if ctype == ContactType::None {
            return Err(unsupported(&format!("a contact type keyword that is False, which leaves no contact type (boundary condition {bc_ind})")));
        }
        // CU:299-310: an n-t contact boundary works in the n-t components,
        // the normal first, and its master side enters with -1.
        let master_ind = bc.integer("mortar bc").or_else(|| bc.integer("contact bc")).unwrap_or(0).max(0) as usize;
        if rotated {
            let master_nt = master_ind > 0
                && ctx.sim.model.boundary_conditions.get(master_ind - 1).is_some_and(|m| flag(m, &format!("normal-tangential {name}")));
            if master_ind > 0 && !master_nt {
                return Err(fatal(format!("Master boundary {master_ind} should also have N-T coordinates!")));
            }
            ctx.info(CALLER, "We have a normal-tangential system", 6);
        }
        let dof_n = if rotated { 1 } else { active_dir };
        let dof_t1 = (1..=cdofs).find(|&i| i != dof_n).unwrap_or(0);
        let dof_t2 = (1..=cdofs).find(|&i| i != dof_n && i != dof_t1).unwrap_or(0);
        // ContactNormal: the plane normal, or the active direction.
        let normal = plane.unwrap_or_else(|| {
            let mut v = [0.0; 3];
            v[active_dir - 1] = 1.0;
            v
        });
        let unit = |d: usize| {
            let mut v = [0.0; 3];
            if d > 0 {
                v[d - 1] = 1.0;
            }
            v
        };
        let (contact_t1, contact_t2) = (unit(dof_t1), unit(dof_t2));

        // InitializeMortarVectors.
        let rows = projector.n_rows();
        let totsize = cdofs * rows;
        let mut perm = vec![0u32; field_perm.len()];
        for (i, &j) in projector.inv_perm.iter().enumerate() {
            if j != NO_DOF {
                perm[j as usize] = i as u32 + 1;
            }
        }
        let m = s.bcs.entry(bc_ind).or_insert_with(|| {
            ctx.info(CALLER, &format!("Allocating projector mortar vectors of size: {totsize}"), 10);
            MortarBc { active: vec![false; totsize], rhs: vec![0.0; totsize], perm: perm.clone(), master_scale: 1.0 }
        });
        if m.perm != perm {
            if m.rhs.len() != totsize {
                m.rhs = vec![0.0; totsize];
            }
            let mut active = vec![false; totsize];
            for (i, &j) in perm.iter().enumerate() {
                let k = m.perm[i];
                if j == 0 || k == 0 {
                    continue;
                }
                for l in 0..cdofs {
                    active[cdofs * (j as usize - 1) + l] = m.active[cdofs * (k as usize - 1) + l];
                }
            }
            m.active = active;
            m.perm = perm;
            ctx.info(CALLER, "Copied > Active < flag to changed projector", 8);
        }
        m.master_scale = if rotated { -1.0 } else { 1.0 };

        // CalculateContactPressure: the slave side's normal and slip loads.
        let mut node_done = vec![false; field_perm.len()];
        let (mut sign0, mut sign, mut count) = (0i32, 0i32, 0usize);
        let mut st = MetricStatus::default();
        let mut be = BasisEval::default();
        let nb = ctx.mesh.n_bulk() as u32;
        let cartesian = !ctx
            .simulation_params()
            .string("coordinate system")
            .is_some_and(|c| c.to_ascii_lowercase().contains("symmetric") || c.to_ascii_lowercase().contains("cylindric"));
        if !cartesian {
            return Err(unsupported("contact in non-Cartesian coordinates"));
        }
        for e in (nb..nb + ctx.mesh.n_boundary() as u32).map(ElemId) {
            if ctx.bc_id(e) != Some(bc_ind) {
                continue;
            }
            let el = ctx.mesh.element(e);
            let def = element_type(el.etype.0).map_err(|x| fatal(x.to_string()))?;
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
            let rule = gauss_points(el.etype, None).map_err(|x| fatal(x.to_string()))?;
            for t in 0..rule.s.len() {
                let uvw = [rule.u[t], rule.v[t], rule.w[t]];
                element_info(def, &xyz, uvw, ctx.mesh.dim(), &mut st, &mut be).map_err(|x| fatal(x.to_string()))?;
                let sw = be.det_j * rule.s[t];
                let nrm = elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [uvw[0], uvw[1]])?;
                let dot = nrm[0] * normal[0] + nrm[1] * normal[1] + nrm[2] * normal[2];
                sign = if dot < 0.0 { 1 } else { -1 };
                if sign0 == 0 {
                    sign0 = sign;
                } else if sign0 != sign {
                    count += 1;
                }
                for (i, &node) in el.nodes.iter().enumerate() {
                    let j = bperm[node as usize];
                    if j == NO_DOF {
                        continue;
                    }
                    let j = j as usize;
                    if !node_done[node as usize] {
                        node_done[node as usize] = true;
                        weight_v[j] = 0.0;
                        nload_v[j] = 0.0;
                        sload_v[j] = 0.0;
                    }
                    let k = field_perm[node as usize];
                    if k == NO_DOF {
                        continue;
                    }
                    let mut force = [0.0; 3];
                    for (l, fl) in force.iter_mut().enumerate().take(cdofs) {
                        *fl = load[dofs * k as usize + l];
                    }
                    let nf = if rotated { force[0] } else { force[0] * nrm[0] + force[1] * nrm[1] + force[2] * nrm[2] };
                    let sf = (force[0].powi(2) + force[1].powi(2) + force[2].powi(2) - nf.powi(2)).max(0.0).sqrt();
                    nload_v[j] -= sw * be.basis[i] * nf;
                    sload_v[j] += sw * be.basis[i] * sf;
                    weight_v[j] += sw * be.basis[i];
                }
            }
        }
        for (node, done) in node_done.iter().enumerate() {
            if !done {
                continue;
            }
            let j = bperm[node];
            if j == NO_DOF {
                continue;
            }
            let w = weight_v[j as usize];
            if w.is_nan() {
                continue;
            }
            if w.abs() > f64::EPSILON {
                sload_v[j as usize] /= w.powi(2);
                nload_v[j as usize] /= w.powi(2);
            }
        }
        // CU:1646-1661.
        let mut dist_sign = 0;
        if flat_bc || plane.is_some() || normal_proj {
            dist_sign = if count == 0 {
                ctx.info(CALLER, "All normals are consistently signed", 10);
                sign
            } else {
                ctx.warn(CALLER, &format!("There are normals with conflicting signs: {count}"));
                1
            };
            ctx.info(CALLER, &format!("Normal direction for distance measure: {dist_sign}"), 8);
        }
        let dist_sign = normal_sign(&ctx.sim.model.boundary_conditions[bc_ind - 1]).unwrap_or(dist_sign);

        // CalculateMortarDistance (one pass: no dual projector).
        // CU:1030-1034: `Debug Normals` prints the flags; its other checks
        // (column indices beyond FieldPerm, and normals no one prints) leave
        // the results alone.
        if debug_normals {
            let l = |b: bool| if b { 'T' } else { 'F' };
            println!(
                " Flags: {} {} {} {} {} {}",
                l(ctype == ContactType::Tie),
                l(residual),
                l(rotated),
                l(use_nodal_normal),
                l(ctype == ContactType::Stick),
                l(rotational)
            );
        }
        let mut slave = vec![false; field_perm.len()];
        for e in (nb..nb + ctx.mesh.n_boundary() as u32).map(ElemId) {
            if ctx.bc_id(e) == Some(bc_ind) {
                for &n in ctx.mesh.element(e).nodes {
                    slave[n as usize] = true;
                }
            }
        }
        for i in 0..rows {
            let j = projector.inv_perm[i];
            if j == NO_DOF {
                continue;
            }
            // LocalNormal: the row node's n-t normal (GetSolutionRotation), the
            // contact normal on a Cartesian boundary.
            let (gap_normal, t1, t2) = if rotated {
                // GetSolutionRotation: the identity off the n-t boundary.
                let a = ctx.nt_solution_rotation(j).unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
                ([a[0][0], a[1][0], a[2][0]], [a[0][1], a[1][1], a[2][1]], [a[0][2], a[1][2], a[2][2]])
            } else {
                (normal, contact_t1, contact_t2)
            };
            // LocalNormal, LocalT1, LocalT2. On a Cartesian boundary
            // ContactVec keeps the contact normal and tangents (CU:1213-1267)
            // and only the velocity and a normal projector's distance take
            // the local ones.
            let (gap_normal, t1, t2, local) = if use_nodal_normal && (ctype != ContactType::Tie || residual) {
                let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                let cols = projector.row(i).filter(|&(k, _)| field_perm[k as usize] != NO_DOF);
                let v = nodal_normal(cols.map(|(k, c)| (c, ctx.nt_solution_rotation(k).unwrap_or(id))), cdofs);
                if rotated {
                    (v[0], v[1], v[2], v)
                } else {
                    (gap_normal, t1, t2, v)
                }
            } else {
                (gap_normal, t1, t2, [gap_normal, t1, t2])
            };
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let (mut wsum, mut wsum_m) = (0.0f64, 0.0f64);
            let mut dist = 0.0f64;
            // ContactVec and ContactVelo.
            let mut cv = [0.0f64; 3];
            let mut cvelo = [0.0f64; 3];
            // CU:1058: tie contact outside residual mode has nothing to measure.
            if ctype != ContactType::Tie || residual {
                for (k, coeff) in projector.row(i) {
                    if field_perm[k as usize] == NO_DOF {
                        continue;
                    }
                    if slave[k as usize] {
                        wsum += coeff;
                    } else {
                        wsum_m += coeff;
                    }
                }
                if wsum.abs() <= f64::MIN_POSITIVE {
                    return Err(SolverError::fatal("CalculateMortarDistance", "wsum seems to be almost zero!"));
                }
                if wsum_m.abs() <= f64::MIN_POSITIVE {
                    return Err(SolverError::fatal("CalculateMortarDistance", "wsumM seems to be almost zero!"));
                }
                let mult = (wsum / wsum_m).abs();
                for (k, coeff) in projector.row(i) {
                    let l = field_perm[k as usize];
                    if l == NO_DOF {
                        continue;
                    }
                    let coeff = if slave[k as usize] { coeff } else { mult * coeff };
                    let l = l as usize;
                    let disp = [values[dofs * l], values[dofs * l + 1], if cdofs == 2 { 0.0 } else { values[dofs * l + 2] }];
                    // CU:1212-1223: in residual mode a tie cancels the gap the
                    // displacements opened.
                    if ctype == ContactType::Tie {
                        cv[0] += coeff * dot(gap_normal, disp);
                        cv[1] += coeff * dot(t1, disp);
                        if cdofs == 3 {
                            cv[2] += coeff * dot(t2, disp);
                        }
                        continue;
                    }
                    let mut c = ctx.mesh.coord(k);
                    let prev = match &prev_disp {
                        Some(p) => [p[dofs * l], p[dofs * l + 1], if cdofs == 2 { 0.0 } else { p[dofs * l + 2] }],
                        None => [0.0; 3],
                    };
                    // CU:1242-1245: residual mode measures the current position.
                    if residual {
                        for d in 0..3 {
                            c[d] += disp[d];
                        }
                    }
                    cv[0] += coeff * dot(gap_normal, c);
                    // CU:1256-1267: stick keeps the tangential slip of the
                    // timestep zero.
                    if ctype == ContactType::Stick {
                        let mut slip = [-prev[0], -prev[1], -prev[2]];
                        if residual {
                            for d in 0..3 {
                                slip[d] += disp[d];
                            }
                        }
                        cv[1] += coeff * dot(t1, slip);
                        if cdofs == 3 {
                            cv[2] += coeff * dot(t2, slip);
                        }
                    }
                    if !residual {
                        for d in 0..3 {
                            c[d] += disp[d];
                        }
                    }
                    dist += if rotational {
                        coeff * (c[0].powi(2) + c[1].powi(2) + c[2].powi(2)).sqrt()
                    } else if normal_proj {
                        coeff * dot(local[0], c)
                    } else {
                        coeff * dot(normal, c)
                    };
                    if prev_disp.is_some() {
                        let velo = [disp[0] - prev[0], disp[1] - prev[1], disp[2] - prev[2]];
                        cvelo[0] += coeff * dot(velo, local[0]);
                        cvelo[1] += coeff * dot(velo, local[1]);
                        cvelo[2] += coeff * dot(velo, local[2]);
                    }
                }
                for v in cv.iter_mut() {
                    *v /= wsum;
                }
                dist = dist_sign as f64 * dist / wsum;
                if prev_disp.is_some() {
                    for v in cvelo.iter_mut() {
                        *v /= wsum;
                    }
                }
            }
            let gap = cv[0];
            // Label 200.
            m.rhs[cdofs * i + dof_n - 1] = -cv[0];
            if matches!(ctype, ContactType::Tie | ContactType::Stick) {
                m.rhs[cdofs * i + dof_t1 - 1] = -cv[1];
                if cdofs == 3 {
                    m.rhs[cdofs * i + dof_t2 - 1] = -cv[2];
                }
            }
            let jj = bperm[j as usize] as usize;
            dist_v[jj] = dist;
            gap_v[jj] = gap;
            if let Some(vv) = velo_v.as_mut() {
                vv[cdofs * jj..cdofs * jj + cdofs].copy_from_slice(&cvelo[..cdofs]);
            }
        }

        // NormalContactSet.
        let bc = &ctx.sim.model.boundary_conditions[bc_ind - 1];
        let offset = contact_depth_offset(first_time, &|key| ctx.creal(bc, key))?;
        let (mut added, mut removed) = (0usize, 0usize);
        for i in 0..rows {
            let j = projector.inv_perm[i];
            if j == NO_DOF || field_perm[j as usize] == NO_DOF {
                continue;
            }
            let k = bperm[j as usize] as usize;
            let ind = cdofs * i + dof_n - 1;
            if ctype == ContactType::Tie {
                m.active[ind] = true;
                continue;
            }
            // CU:1724-1738: `Contact Active Condition` enforces contact,
            // `Contact Passive Condition` its absence, where positive at
            // the node (ListGetRealAtNode).
            if ctx.real_at_node_list(bc, "contact active condition", &[j])?.is_some_and(|c| c[0] > 0.0) {
                m.active[ind] = true;
                continue;
            }
            if ctx.real_at_node_list(bc, "contact passive condition", &[j])?.is_some_and(|c| c[0] > 0.0) {
                m.active[ind] = false;
                continue;
            }
            if m.active[ind] {
                if -nload_v[k] > -load_eps {
                    removed += 1;
                    m.active[ind] = false;
                }
            } else if dist_v[k] < -val_eps + offset {
                added += 1;
                m.active[ind] = true;
            }
        }
        if added > 0 {
            ctx.info(CALLER, &format!("Added {added} nodes to the set"), 6);
        }
        if removed > 0 {
            ctx.info(CALLER, &format!("Removed {removed} nodes from the set"), 6);
        }

        // TangentContactSet: slip frees the tangent, stick and tie follow
        // the normal.
        let follow = matches!(ctype, ContactType::Tie | ContactType::Stick);
        for i in 0..rows {
            let n_active = m.active[cdofs * i + dof_n - 1];
            for t in (1..=cdofs).filter(|&t| t != dof_n) {
                m.active[cdofs * i + t - 1] = follow && n_active;
            }
        }
        for i in 0..rows {
            let j = projector.inv_perm[i];
            if j == NO_DOF {
                continue;
            }
            let k = bperm[j as usize] as usize;
            nact_v[k] = if m.active[cdofs * i + dof_n - 1] { 1.0 } else { -1.0 };
            stick_v[k] = if m.active[cdofs * i + dof_t1 - 1] { 1.0 } else { -1.0 };
        }

        // ProjectFromSlaveToMaster.
        let mut coeff_table = vec![0.0f64; dist_v.len()];
        let mut done = vec![false; dist_v.len()];
        for i in 0..rows {
            let ip = projector.inv_perm[i];
            if ip == NO_DOF {
                continue;
            }
            let l = bperm[ip as usize] as usize;
            if l >= n_nodes {
                continue;
            }
            for (k, coeff) in projector.row(i) {
                if k as usize >= n_nodes || field_perm[k as usize] == NO_DOF || slave[k as usize] {
                    continue;
                }
                let l2 = bperm[k as usize] as usize;
                if !done[l2] {
                    dist_v[l2] = 0.0;
                    gap_v[l2] = 0.0;
                    nact_v[l2] = 0.0;
                    stick_v[l2] = 0.0;
                    nload_v[l2] = 0.0;
                    sload_v[l2] = 0.0;
                    if let Some(vv) = velo_v.as_mut() {
                        vv[cdofs * l2..cdofs * l2 + cdofs].iter_mut().for_each(|v| *v = 0.0);
                    }
                    done[l2] = true;
                }
                coeff_table[l2] += coeff;
                dist_v[l2] += coeff * dist_v[l];
                gap_v[l2] += coeff * gap_v[l];
                nact_v[l2] += coeff * nact_v[l];
                stick_v[l2] += coeff * stick_v[l];
                nload_v[l2] += coeff * nload_v[l];
                sload_v[l2] += coeff * sload_v[l];
                if let Some(vv) = velo_v.as_mut() {
                    for d in 0..cdofs {
                        vv[cdofs * l2 + d] += coeff * vv[cdofs * l + d];
                    }
                }
            }
        }
        let eps = 1.0e-8 * coeff_table.iter().fold(0.0f64, |a, &c| a.max(c.abs()));
        for i in 0..coeff_table.len() {
            if done[i] && coeff_table[i].abs() > eps {
                let c = coeff_table[i];
                dist_v[i] /= c;
                gap_v[i] /= c;
                nact_v[i] /= c;
                stick_v[i] /= c;
                if nact_v[i] >= 0.0 {
                    nload_v[i] /= c;
                    sload_v[i] /= c;
                    if let Some(vv) = velo_v.as_mut() {
                        vv[cdofs * i..cdofs * i + cdofs].iter_mut().for_each(|v| *v /= c);
                    }
                } else {
                    nload_v[i] = 0.0;
                    sload_v[i] = 0.0;
                    if let Some(vv) = velo_v.as_mut() {
                        vv[cdofs * i..cdofs * i + cdofs].iter_mut().for_each(|v| *v = 0.0);
                    }
                }
            }
        }
        // CU:2396-2413: no velocity at the slave nodes out of contact.
        if let Some(vv) = velo_v.as_mut() {
            for i in 0..rows {
                let j = projector.inv_perm[i];
                if j == NO_DOF || j as usize >= n_nodes {
                    continue;
                }
                let k = bperm[j as usize] as usize;
                if nact_v[k] < 0.0 {
                    vv[cdofs * k..cdofs * k + cdofs].iter_mut().for_each(|v| *v = 0.0);
                }
            }
        }

        // SetSlideFriction (CU:486-489, 2432-2611).
        if !skip_friction && ctype == ContactType::Slip {
            let friction = SlideFriction {
                bc_ind,
                master_ind,
                rotated,
                cdofs,
                dof_n,
                dof_t1,
                dof_t2,
                t1: contact_t1,
                t2: contact_t2,
                timestep,
            };
            set_slide_friction(ctx, &friction, &field_perm, &bperm, nact_v, stick_v, velo_v.as_deref())?;
        }
    }

    for (f, vals) in FIELDS.iter().zip(fields) {
        if let Some(v) = ctx.sim.vars.get_mut(&format!("{name} {f}")) {
            v.values = vals;
            v.values_changed = true;
        }
    }
    if let (Some(vals), Some(v)) = (velo_v, ctx.sim.vars.get_mut(&velo_name)) {
        v.values = vals;
        v.values_changed = true;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The contact depths are evaluated (`ListGetCReal`), the initial ones
    /// at the first call only, and a failing evaluation is not a zero.
    #[test]
    fn contact_depth_offset_evaluates_its_keywords() {
        let time = std::cell::Cell::new(2.0);
        let get = |key: &str| match key {
            "contact depth offset initial" => Ok(Some(5.0)),
            "contact depth offset" => Ok(Some(0.5 * time.get())),
            _ => Ok(None),
        };
        assert_eq!(contact_depth_offset(true, &get).unwrap(), 5.0);
        assert_eq!(contact_depth_offset(false, &get).unwrap(), 1.0);
        time.set(3.0);
        assert_eq!(contact_depth_offset(false, &get).unwrap(), 1.5);
        assert_eq!(contact_depth_offset(true, &|_| Ok(None)).unwrap(), 0.0);
        assert!(contact_depth_offset(false, &|_| Err(fatal("no such variable"))).is_err());
    }

    /// MortarUtils.F90:7955 and 8092: a detected plane normal goes into the
    /// boundary condition once and a stored one is kept; the flat coordinate
    /// is stored over the previous one unless Flat Projector Reduce
    /// Dimension is given (7914-7917).
    #[test]
    fn detected_interface_data_is_stored_once() {
        let mut bcs = vec![ParamMap::new(), ParamMap::new(), ParamMap::new()];
        bcs[2].insert("Plane Projector Normal", Value::Real { rows: 3, cols: 1, data: vec![0.0, 0.0, 1.0] });
        let g = Generated {
            projectors: vec![None; 3],
            flat_dim: vec![2, 0, 0],
            plane_normal: vec![None, Some([0.0, -1.0, 0.0]), Some([0.0, 0.6, 0.8])],
        };
        store_detected(&mut bcs, &g);
        assert_eq!(bcs[0].integer("flat projector coordinate"), Some(2));
        assert!(bcs[0].get("plane projector normal").is_none());
        assert_eq!(
            bcs[1].get("plane projector normal"),
            Some(&Value::Real { rows: 3, cols: 1, data: vec![0.0, -1.0, 0.0] })
        );
        assert!(bcs[1].get("flat projector coordinate").is_none());
        // A later generation's (here different) plane normal does not
        // replace the stored one; its flat coordinate does.
        let later = Generated {
            projectors: vec![None; 3],
            flat_dim: vec![3, 0, 0],
            plane_normal: vec![None, Some([0.0003, -1.0, 0.0]), None],
        };
        store_detected(&mut bcs, &later);
        assert_eq!(bcs[0].integer("flat projector coordinate"), Some(3));
        assert_eq!(
            bcs[1].get("plane projector normal"),
            Some(&Value::Real { rows: 3, cols: 1, data: vec![0.0, -1.0, 0.0] })
        );
        assert_eq!(
            bcs[2].get("plane projector normal"),
            Some(&Value::Real { rows: 3, cols: 1, data: vec![0.0, 0.0, 1.0] })
        );
        // With Flat Projector Reduce Dimension nothing is detected or stored.
        let mut reduced = vec![ParamMap::new()];
        reduced[0].insert("Flat Projector Reduce Dimension", Value::Logical(true));
        let g = Generated { projectors: vec![None], flat_dim: vec![2], plane_normal: vec![None] };
        store_detected(&mut reduced, &g);
        assert!(reduced[0].get("flat projector coordinate").is_none());
    }

    /// CU:364-373: the first type keyword given decides, also when False:
    /// then no type is set (and the stick set of a friction contact runs).
    #[test]
    fn a_false_type_keyword_leaves_no_type() {
        let t = |k: &[(&str, bool)]| {
            let mut p = ParamMap::new();
            for (k, v) in k {
                p.insert(k, Value::Logical(*v));
            }
            contact_type(&p, &|| ()).unwrap()
        };
        assert_eq!(t(&[("stick contact", false), ("tie contact", true)]), ContactType::None);
        assert_eq!(t(&[("slip contact", false)]), ContactType::None);
        assert_eq!(t(&[("slide contact", true)]), ContactType::Slip);
        assert_eq!(t(&[]), ContactType::Slip);
    }

    fn bc(keys: &[&str]) -> ParamMap {
        let mut p = ParamMap::new();
        for k in keys {
            p.insert(k, Value::Logical(true));
        }
        p
    }

    /// `Transient System Initial Slip Contact` turns a stick contact into
    /// a slip one at the first timestep only, with friction skipped.
    #[test]
    fn transient_initial_slip_only_at_the_first_timestep() {
        let p = bc(&["transient system initial slip contact"]);
        assert_eq!(initial_contact(&p, ContactType::Stick, 3, 1, 1), (ContactType::Slip, true));
        assert_eq!(initial_contact(&p, ContactType::Stick, 1, 2, 1), (ContactType::Stick, false));
    }

    /// The plain keyword never acts (ContactUtils.F90:397 asks for it with a
    /// leading blank), the `Nonlinear System` one for `EasyIters` iterations
    /// of every timestep; tie wins over stick and slip.
    #[test]
    fn initial_contact_prefixes_and_precedence() {
        let p = bc(&["initial tie contact"]);
        assert_eq!(initial_contact(&p, ContactType::Slip, 1, 1, 1), (ContactType::Slip, false));
        let p = bc(&["nonlinear system initial stick contact"]);
        assert_eq!(initial_contact(&p, ContactType::Friction, 2, 5, 2), (ContactType::Stick, true));
        assert_eq!(initial_contact(&p, ContactType::Friction, 3, 5, 2), (ContactType::Friction, false));
        let p = bc(&[
            "nonlinear system initial slip contact",
            "nonlinear system initial tie contact",
            "nonlinear system initial stick contact",
        ]);
        assert_eq!(initial_contact(&p, ContactType::Slip, 1, 1, 1), (ContactType::Tie, true));
    }

    /// CU:1660-1661: `Normal Sign Positive` is read last.
    #[test]
    fn normal_sign_keywords() {
        assert_eq!(normal_sign(&bc(&[])), None);
        assert_eq!(normal_sign(&bc(&["normal sign negative"])), Some(-1));
        assert_eq!(normal_sign(&bc(&["normal sign negative", "normal sign positive"])), Some(1));
    }

    /// A rotational projector has no distance sign of its own (CU:1646);
    /// flat, plane and normal ones do.
    #[test]
    fn rotational_contact_needs_its_sign() {
        assert!(matches!(check_bc(&bc(&["rotational projector"])), Err(SolverError::Unsupported(_))));
        assert!(check_bc(&bc(&["rotational projector", "normal sign positive"])).is_ok());
        assert!(check_bc(&bc(&["normal projector"])).is_ok());
    }

    /// CU:1074-1106 by hand: frames (3,4)/5 and (1,0) with weights 5 and -2
    /// sum to the normal (1, 4) and the tangent (-4, 1), both over sqrt(17).
    /// Rows of the dofs (slot 2, x), (slot 2, y) and (slot 0, x) of a
    /// 2-dof field; contact nodes 0 and 2. Only the x rows are picked.
    #[test]
    fn the_first_components_multipliers_are_picked() {
        let mut out = vec![9.0; 2];
        pick_multipliers(&[4, 5, 0, NO_DOF], 2, &[0, NO_DOF, 1], &[3.0, 4.0, 5.0, 6.0], &mut out);
        assert_eq!(out, vec![5.0, 3.0]);
        // Slot 1 is no contact node.
        pick_multipliers(&[2], 2, &[0, NO_DOF, 1], &[7.0], &mut out);
        assert_eq!(out, vec![0.0, 0.0]);
    }

    /// Dof 4 moves from row 0 to row 1, dof 8 leaves and dof 6 is new.
    #[test]
    fn multipliers_follow_their_dofs() {
        let mut v = vec![1.0, 2.0];
        assert_eq!(carry_multipliers(&[4, 8], &[6, 4, 10], &mut v), 1);
        assert_eq!(v, vec![0.0, 1.0, 0.0]);
        // A smaller set leaves zeros behind.
        assert_eq!(carry_multipliers(&[6, 4, 10], &[4], &mut v), 1);
        assert_eq!(v, vec![1.0, 0.0, 0.0]);
    }

    #[test]
    fn multiplier_and_component_names() {
        let mut p = ParamMap::new();
        p.insert("Equation", Value::Str("Elast Solver".into()));
        assert_eq!(multiplier_name(&p), "lagrange multiplier elast solver");
        p.insert("Lagrange Multiplier Name", Value::Str("LM".into()));
        assert_eq!(multiplier_name(&p), "lm");
        assert_eq!(component_names("disp contact load", 2), ["disp contact load 1", "disp contact load 2"]);
    }

    #[test]
    fn nodal_normal_averages_the_frames() {
        let frame = |c: f64, s: f64| [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let v = nodal_normal([(5.0, frame(0.6, 0.8)), (-2.0, frame(1.0, 0.0))].into_iter(), 2);
        let l = 17.0f64.sqrt();
        for (got, want) in v[0].iter().zip([1.0 / l, 4.0 / l, 0.0]).chain(v[1].iter().zip([-4.0 / l, 1.0 / l, 0.0])) {
            assert!((got - want).abs() < 1e-15, "{v:?}");
        }
        assert_eq!(v[2], [0.0; 3]);
    }

    /// `VeloDir(1:3,1)` of a column vector, the first column of a matrix.
    #[test]
    fn const_vector_takes_the_first_column() {
        let mut p = ParamMap::new();
        p.insert("contact velocity", Value::Real { rows: 3, cols: 1, data: vec![1.0, 2.0, 3.0] });
        p.insert("m", Value::Real { rows: 3, cols: 2, data: vec![1.0, 9.0, 2.0, 9.0, 3.0, 9.0] });
        p.insert("short", Value::Real { rows: 2, cols: 1, data: vec![1.0, 2.0] });
        assert_eq!(const_vector(&p, "contact velocity").unwrap(), Some([1.0, 2.0, 3.0]));
        assert_eq!(const_vector(&p, "m").unwrap(), Some([1.0, 2.0, 3.0]));
        assert_eq!(const_vector(&p, "missing").unwrap(), None);
        assert!(matches!(const_vector(&p, "short"), Err(SolverError::Unsupported(_))));
    }
}
