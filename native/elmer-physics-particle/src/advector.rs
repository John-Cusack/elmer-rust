//! `ParticleAdvector` (ParticleAdvector.F90), Elmer's semi-Lagrangian
//! advection: one passive particle per node (or per DG node or Gauss point
//! of the `AdvectorData` field that `Advect DG` / `Advect Ip` export) is
//! traced backwards in time through the velocity field, and the fields
//! taken at the particles' end points become the advected (`adv <name>`,
//! or `Result Variable i`) fields.
//!
//! The ParticleUtils.F90 routines of its loop: `InitializeParticles` (the
//! `advector nodal`, `advector dg` and `advector ip` branches),
//! `GetParticleTimeStep` (a constant step, or one per particle, by `Timestep
//! Courant Number` through `CharacteristicElementTime` among others),
//! `ParticleAdvanceTimestep` (Runge-Kutta 2 with the previous velocities),
//! `LocateParticles` (`Particle Accurate At Face`, the `Particle Outlet`,
//! `Particle Wall` and `Particle Reflect` boundaries), `ParticlePathIntegral`
//! (`Source Gradient Correction`) and `ParticleVariableInitialize`; and the
//! solver's own `SetParticleVelocities` (`Velocity Gradient Correction`),
//! `SetFixedParticles`, `SetRetiredParticles` and `SetAdvectedField`
//! (`Operator i` = `difference`, `derivative`, `cumulative`; the DG field
//! expanded from its shrunk nodes).
//!
//! Refused: `Particle Time Reverse`, `Fix Tangent Velocity`, `Advect
//! Elemental`, release schedules, initialisation masks, `Particle Speed
//! Constant`, `Source Time Correction`, unisotropic Courant numbers, a
//! constant step set by `Timestep Distance` or `Timestep Courant Number`,
//! `Particle Interact` boundaries, dummy arguments of
//! the path integral sources, `Interface Nodes`, 3-D meshes and more than
//! one partition. `ParticleInformation` and `ParticleStatusCount` only print
//! and are not ported.

use std::sync::Arc;

use elmer_core::{normalize_key, BasisEval, ElemId, FieldKind, ParamMap, Params, Value, NO_DOF};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::shape::Shape;
use elmer_solver::fortran_fmt::g;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, VarHandle, VarId, Variable};

use crate::faces::{boundary_of_faces, element_nodes, Faces, V3};
use crate::particles::*;
use crate::solver::{basis_at, flag, int_of, particle_element_info, sum_basis};

pub const ADVECTOR_PROCEDURE: (&str, &str) = ("ParticleAdvector", "ParticleAdvector");

const CALLER: &str = "ParticleAdvector";

pub fn register(registry: &mut SolverRegistry) {
    registry.register(ADVECTOR_PROCEDURE.0, ADVECTOR_PROCEDURE.1, advector_factory);
}

pub fn advector_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(ParticleAdvector::default()))
}

/// `ParticleAdvector_Init`: the `AdvectorData` export of `Advect Elemental`
/// / `Advect DG` / `Advect Ip`, `Time Order = 0`, `Particle Accurate At
/// Face` off unless given, the global pseudo variable and `No Matrix`.
pub fn advector_defaults(p: &mut ParamMap) {
    let export = if flag(p, "advect elemental") {
        Some("-elem AdvectorData")
    } else if flag(p, "advect dg") {
        Some("-dg AdvectorData")
    } else if flag(p, "advect ip") {
        Some("-ip AdvectorData")
    } else {
        None
    };
    if let Some(def) = export {
        let k = (1..)
            .find(|k| p.get(&format!("exported variable {k}")).is_none())
            .expect("a free index");
        p.insert(&format!("Exported Variable {k}"), Value::Str(def.into()));
    }
    p.insert("Time Order", Value::Integer(vec![0]));
    if p.get("particle accurate at face").is_none() {
        p.insert("Particle Accurate At Face", Value::Logical(false));
    }
    if p.get("variable").is_none() {
        p.insert(
            "Variable",
            Value::Str("-nooutput -global particleadvector_var".into()),
        );
    }
    if p.get("no matrix").is_none() {
        p.insert("No Matrix", Value::Logical(true));
    }
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("ParticleAdvector: {what}"))
}

/// `MIN(a, b)` as gfortran compiles it in `GetParticleTimeStep`: a NaN `a`
/// (a particle without element and speed) gives `b`.
fn fmin(a: f64, b: f64) -> f64 {
    if b < a || a.is_nan() {
        b
    } else {
        a
    }
}

/// `MAX(a, b)`, likewise.
fn fmax(a: f64, b: f64) -> f64 {
    if b > a || a.is_nan() {
        b
    } else {
        a
    }
}

/// `Velocity Variable Name`, `Flow Solution` by default.
fn velocity_name(p: &ParamMap) -> String {
    p.string("velocity variable name")
        .map(normalize_key)
        .unwrap_or_else(|| "flow solution".into())
}

/// The step of one particle (`GetParticleTimeStep`, variable steps): `dt`
/// limited to `[dtmin, dtmax]` and to what is left of `tfin` after the
/// particle's own time `tprev`.
fn limit_step(dt: f64, dtmax: f64, dtmin: f64, tprev: f64, tfin: Option<f64>) -> f64 {
    let mut dt = fmax(fmin(dt, dtmax), dtmin);
    if let Some(tfin) = tfin {
        if dt + tprev > tfin {
            dt = tfin - tprev;
        }
    }
    dt
}

/// `GetVectorFieldInMesh` of a nodal variable without `Interface Nodes`:
/// the first `MIN(3, dofs)` components and their gradients at the point;
/// zero where some node of the element has no dof.
fn vector_field(
    var: &Variable,
    nodes: &[u32],
    ev: &BasisEval,
    dim: usize,
    grad: bool,
) -> Result<(V3, [[f64; 3]; 3]), SolverError> {
    if var.kind != FieldKind::Nodal {
        return Err(unsupported(&format!(
            "a velocity field of kind {:?} ({})",
            var.kind, var.name
        )));
    }
    let perm = var
        .perm
        .as_deref()
        .ok_or_else(|| unsupported(&format!("a velocity field without a permutation ({})", var.name)))?;
    let n = nodes.len();
    let mut velo = [0.0f64; 3];
    let mut gv = [[0.0f64; 3]; 3];
    let slots: Vec<u32> = nodes.iter().map(|&k| perm[k as usize]).collect();
    if slots.contains(&NO_DOF) {
        return Ok((velo, gv));
    }
    let dofs = var.dofs.min(3);
    for i in 0..dofs {
        let f: Vec<f64> = slots
            .iter()
            .map(|&s| var.values[var.dofs * s as usize + i])
            .collect();
        velo[i] = sum_basis(&ev.basis[..n], &f);
        if grad {
            for j in 0..dim {
                let mut s = 0.0;
                for (db, x) in ev.dbasis_dx[..n].iter().zip(&f) {
                    s += db[j] * x;
                }
                gv[i][j] = s;
            }
        }
    }
    Ok((velo, gv))
}

/// A field being advected (`Variable i` of the section that is not a
/// particle quantity): a mesh variable, one component of one, or a node
/// coordinate.
struct Target {
    name: String,
    dofs: usize,
    kind: FieldKind,
    perm: Option<Arc<[u32]>>,
    slots: usize,
    coord: Option<usize>,
}

fn target_of(ctx: &SolverCtx<'_>, name: &str) -> Option<Target> {
    let vars = &ctx.sim.vars;
    match vars.resolve(name) {
        Some(VarHandle::Primary(id)) => {
            let v = vars.by_id(id);
            Some(Target {
                name: name.to_string(),
                dofs: v.dofs,
                kind: v.kind,
                perm: v.perm.clone(),
                slots: v.values.len() / v.dofs.max(1),
                coord: None,
            })
        }
        Some(VarHandle::Component { parent, .. }) => {
            let v = vars.by_id(parent);
            Some(Target {
                name: name.to_string(),
                dofs: 1,
                kind: v.kind,
                perm: v.perm.clone(),
                slots: v.values.len() / v.dofs.max(1),
                coord: None,
            })
        }
        None => {
            let c: usize = name.strip_prefix("coordinate ")?.parse().ok()?;
            (1..=3).contains(&c).then(|| Target {
                name: name.to_string(),
                dofs: 1,
                kind: FieldKind::Nodal,
                perm: None,
                slots: ctx.mesh.n_nodes(),
                coord: Some(c - 1),
            })
        }
    }
}

/// The values of a target at its slots (`TargetVar % Values`).
fn target_values(ctx: &SolverCtx<'_>, t: &Target) -> Vec<f64> {
    match t.coord {
        Some(c) => (0..t.slots as u32).map(|k| ctx.mesh.coord(k)[c]).collect(),
        None => {
            let s = ctx.sim.vars.strided(&t.name).expect("resolved");
            (0..t.slots).map(|k| s.get(k)).collect()
        }
    }
}

/// `GetScalarFieldInMesh`: the target at the point of the element with
/// nodes `nodes`, zero when a node has no dof.
fn target_at(ctx: &SolverCtx<'_>, t: &Target, nodes: &[u32], basis: &[f64]) -> f64 {
    let n = nodes.len();
    let mut f = Vec::with_capacity(n);
    match t.coord {
        Some(c) => f.extend(nodes.iter().map(|&k| ctx.mesh.coord(k)[c])),
        None => {
            let s = ctx.sim.vars.strided(&t.name).expect("resolved");
            match s.perm {
                Some(perm) => {
                    for &k in nodes {
                        let j = perm[k as usize];
                        if j == NO_DOF {
                            return 0.0;
                        }
                        f.push(s.get(j as usize));
                    }
                }
                None => f.extend(nodes.iter().map(|&k| s.get(k as usize))),
            }
        }
    }
    sum_basis(&basis[..n], &f)
}

/// Where a result variable's values are: the primary variable `id`, or
/// its component (`offset`, `stride` of the parent).
struct ResultRef {
    id: VarId,
    offset: usize,
    stride: usize,
    dofs: usize,
    /// `SIZE( ResultVar % Values )` over `dofs`.
    count: usize,
    kind: FieldKind,
}

impl ResultRef {
    fn of(ctx: &SolverCtx<'_>, h: VarHandle) -> ResultRef {
        match h {
            VarHandle::Primary(id) => {
                let v = ctx.sim.vars.by_id(id);
                ResultRef {
                    id,
                    offset: 0,
                    stride: v.dofs.max(1),
                    dofs: v.dofs.max(1),
                    count: v.values.len() / v.dofs.max(1),
                    kind: v.kind,
                }
            }
            VarHandle::Component { parent, component } => {
                let v = ctx.sim.vars.by_id(parent);
                ResultRef {
                    id: parent,
                    offset: component,
                    stride: v.dofs.max(1),
                    dofs: 1,
                    count: v.values.len() / v.dofs.max(1),
                    kind: v.kind,
                }
            }
        }
    }

    /// The position of flat index `idx` (`ResultVar % Values(idx+1)`).
    fn pos(&self, idx: usize) -> usize {
        (idx / self.dofs) * self.stride + self.offset + idx % self.dofs
    }
}

/// `Operator i` of `SetAdvectedField`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Oper {
    Adv,
    Difference,
    Derivative,
    Cumulative,
}

/// One new value of the result (`NodeValues`) with the operator: the
/// difference to the target's value, the sum with the result's old value,
/// or the value itself (the derivative divides later).
fn apply_oper(oper: Oper, new: f64, old: f64, target: f64) -> f64 {
    match oper {
        Oper::Difference | Oper::Derivative => new - target,
        Oper::Cumulative => new + old,
        Oper::Adv => new,
    }
}

/// The expansion of a DG field whose nodes were shrunk towards the element
/// centre by `scale` (`DG Nodes Scale`): each element's values (at the
/// positions `local`) are moved away from their mean by `1 / scale`.
fn expand_dg(values: &mut [f64], local: &[usize], scale: f64) {
    let n = local.len();
    let mut s = 0.0;
    for &j in local {
        s += values[j];
    }
    let cval = s / n as f64;
    for &j in local {
        values[j] = cval + (values[j] - cval) * (1.0 / scale);
    }
}

/// The settings `GetParticleTimeStep` reads at the first step of a visit.
#[derive(Default)]
struct StepParams {
    dt0: Option<f64>,
    dsgoal: Option<f64>,
    hgoal: Option<f64>,
    nstep: i64,
    dtmax: f64,
    dtmin: f64,
    tfin: Option<f64>,
    tprev: f64,
}

/// The solver's `SAVE`d state and its particles (`GlobalParticles`).
pub struct ParticleAdvector {
    visited: usize,
    nstep: usize,
    pt: Particles,
    /// `MaxNumberOfParticles`.
    max_particles: usize,
    /// `Particles % NodeIndex` (1-based, `SaveParticleOrigin`).
    node_index: Vec<usize>,
    /// `Particles % PrevVelocity` (Runge-Kutta).
    prev_velo: Option<Vec<V3>>,
    rk2: bool,
    dt_constant: bool,
    dt_sign: f64,
    moving: usize,
    faces: Option<Faces>,
    face_bcs: Vec<FaceBc>,
    dertime: f64,
    tottime: f64,
    prev_norm: f64,
    unit_perm: Option<Arc<[u32]>>,
    step: StepParams,
    /// `CharacteristicElementSize`: the element sizes once computed.
    sizes: Option<Vec<f64>>,
}

impl Default for ParticleAdvector {
    fn default() -> Self {
        ParticleAdvector {
            visited: 0,
            nstep: 1,
            pt: Particles::default(),
            max_particles: 0,
            node_index: Vec::new(),
            prev_velo: None,
            rk2: false,
            dt_constant: true,
            dt_sign: 1.0,
            moving: 0,
            faces: None,
            face_bcs: Vec::new(),
            dertime: 0.0,
            tottime: 0.0,
            prev_norm: 0.0,
            unit_perm: None,
            step: StepParams::default(),
            sizes: None,
        }
    }
}

impl Solver for ParticleAdvector {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        for k in [
            "particle time reverse",
            "fix tangent velocity",
            "advect elemental",
            "source time correction",
            "particle integral dummy argument",
            "interface nodes",
            "initial coordinate search",
        ] {
            if flag(&p, k) {
                return Err(unsupported(k));
            }
        }
        for k in [
            "particle release number",
            "particle release fraction",
            "initialization condition variable",
            "initialization mask variable",
            "particle speed constant",
            "timestep unisotropic courant number",
            "advector variable name",
        ] {
            if p.get(k).is_some() {
                return Err(unsupported(k));
            }
        }
        if p.logical("particle locate robust") == Some(false) {
            return Err(unsupported("Particle Locate Robust = False"));
        }
        if int_of(&p, "time order").unwrap_or(0) != 0 {
            return Err(unsupported("Time Order other than 0"));
        }
        // A constant step from `Timestep Distance` or `Timestep Courant
        // Number` averages the speed of all particles with an
        // uninitialised sum (`CharacteristicSpeed`).
        if p.logical("particle dt constant") != Some(false)
            && p.get("timestep size").is_none()
            && (p.get("timestep distance").is_some() || p.get("timestep courant number").is_some())
        {
            return Err(unsupported(
                "a constant particle step from Timestep Distance or Timestep Courant Number",
            ));
        }
        for no in 1.. {
            let Some(name) = p.string(&format!("variable {no}")) else {
                break;
            };
            let name = normalize_key(name);
            if name == "particle disp" || name == "particle disp abs" {
                return Err(unsupported(&format!("{name} without time reversal")));
            }
        }
        let model = &ctx.sim.model;
        for bc in &model.boundary_conditions {
            if flag(bc, "particle interact") {
                return Err(unsupported("the boundary condition particle interact"));
            }
        }
        let fixed = model
            .boundary_conditions
            .iter()
            .chain(&model.body_forces)
            .any(|s| s.get("particle fixed condition").is_some());
        if fixed && (flag(&p, "advect dg") || flag(&p, "advect ip")) {
            return Err(unsupported("Particle Fixed Condition with Advect DG or Advect Ip"));
        }
        if ctx.mesh.dim() != 2 {
            return Err(unsupported("three-dimensional meshes (2-D face march only)"));
        }
        if ctx.comm.size() > 1 {
            return Err(unsupported("more than one partition (ParticleAdvectParallel)"));
        }
        Ok(())
    }

    fn solve(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        dt: f64,
        _transient: bool,
    ) -> Result<(), SolverError> {
        ctx.info(CALLER, "-----------------------------------------", 4);
        ctx.info(CALLER, "Advecting fields using particle tracking", 4);
        self.visited += 1;
        let p = ctx.params().clone();
        let reinitialize = flag(&p, "reinitialize particles");
        if self.visited == 1 {
            let time_order = int_of(&p, "time order").unwrap_or(0) as i32;
            self.set_preliminaries(ctx, time_order)?;
            self.nstep = int_of(&p, "max timestep intervals").unwrap_or(1).max(0) as usize;
        }
        let mut init_all_velo = true;
        if self.visited == 1 || reinitialize {
            self.initialize_particles(ctx, &p)?;
            // ReleaseWaitingParticles has nothing to release.
            for s in self.pt.status.iter_mut() {
                *s = PARTICLE_LOCATED;
            }
        } else {
            // The velocity field may have changed since the last visit.
            self.set_particle_velocities(ctx, &p, init_all_velo)?;
            init_all_velo = false;
        }
        if self.visited == 1 {
            self.pt.var_create("particle time");
            self.pt.var_create("particle distance");
        }
        for name in ["particle time", "particle distance"] {
            if let Some(i) = self.pt.var(name) {
                self.pt.vars[i].values.iter_mut().for_each(|x| *x = 0.0);
            }
        }
        self.set_fixed_particles(ctx, &p)?;
        let iorder = if self.rk2 { 2 } else { 1 };
        // Advecting backwards in time.
        self.dt_sign = -1.0;
        let mut init_step = true;
        for i in 1..=self.nstep {
            let maxdt = self.time_step(ctx, &p, init_step, dt)?;
            if maxdt.abs() < f64::MIN_POSITIVE {
                ctx.info(CALLER, &format!("Number of steps used: {}", i - 1), 6);
                break;
            }
            self.dertime += maxdt;
            self.tottime += maxdt;
            for istep in 1..=iorder {
                self.advance(istep)?;
                self.locate(ctx, &p);
                self.set_particle_velocities(ctx, &p, init_all_velo)?;
                init_all_velo = false;
                self.path_integral(ctx, &p, istep)?;
                init_step = false;
            }
            ctx.info(
                CALLER,
                &format!("Timestep {i} with {} moving particles", self.moving),
                6,
            );
            self.set_retired_particles(ctx, &p)?;
        }
        self.set_advected_field(ctx, &p)?;
        ctx.info(CALLER, "All done", 4);
        ctx.info(CALLER, "-----------------------------------------", 4);
        Ok(())
    }
}

impl ParticleAdvector {
    /// `SetParticlePreliminaries`: the dimension, the time order and the
    /// mesh edges with their boundaries.
    fn set_preliminaries(&mut self, ctx: &SolverCtx<'_>, time_order: i32) -> Result<(), SolverError> {
        self.pt.time_order = time_order;
        self.pt.dim = ctx.mesh.dim();
        let faces = Faces::build(ctx.mesh).map_err(|m| unsupported(&m))?;
        self.face_bcs = boundary_of_faces(ctx.mesh, &faces)
            .into_iter()
            .map(|b| {
                Ok(match b.and_then(|e| Some((e, ctx.bc_params(e)?))) {
                    Some((_, bc)) if flag(bc, "particle outlet") => FaceBc::Outlet,
                    Some((_, bc)) if flag(bc, "particle wall") => FaceBc::Wall,
                    Some((_, bc)) if flag(bc, "particle reflect") => FaceBc::Reflect,
                    // The normal of the boundary line, turned away from its
                    // parent as the face's `NormalVector( ..., Check=.TRUE. )`.
                    Some((e, bc)) if flag(bc, "particle tangent") => {
                        FaceBc::Tangent(elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [0.0, 0.0])?)
                    }
                    _ => FaceBc::None,
                })
            })
            .collect::<Result<_, SolverError>>()?;
        self.faces = Some(faces);
        self.dt_sign = 1.0;
        Ok(())
    }

    /// `InitializeParticles( Particles, IsAdvector = .TRUE. )`: a particle
    /// at each node (`advector nodal`), at each DG node pulled towards the
    /// element centre by `DG Nodes Scale` (`advector dg`), or at each Gauss
    /// point (`advector ip`), with the velocity there. A later call
    /// reinitialises the same particles (`AllocateParticles` keeps them).
    fn initialize_particles(&mut self, ctx: &SolverCtx<'_>, p: &ParamMap) -> Result<(), SolverError> {
        const C: &str = "InitializeParticles";
        let dim = self.pt.dim;
        let vname = velocity_name(p);
        let velo = ctx
            .sim
            .vars
            .get(&vname)
            .ok_or_else(|| SolverError::fatal(C, "Velocity variable needed to initialize advector"))?;
        let vdofs = velo.dofs;
        let vperm = velo.perm.as_deref().ok_or_else(|| {
            SolverError::fatal(C, "Velocity variable should be a field with Permutation!")
        })?;
        if vdofs < dim {
            return Err(SolverError::fatal(
                C,
                format!("Dimension of velocity variable is too small: {vdofs}"),
            ));
        }
        if velo.kind != FieldKind::Nodal {
            return Err(unsupported(&format!("a velocity field of kind {:?}", velo.kind)));
        }
        // The velocity at node `k`, component `l` (no dof: zero).
        let vval = |k: u32, l: usize| -> f64 {
            match vperm[k as usize] {
                NO_DOF => 0.0,
                s => velo.values[vdofs * s as usize + l],
            }
        };
        let adv = ctx.sim.vars.get("advectordata");
        let kind = adv.map(|v| v.kind);
        if kind == Some(FieldKind::Elemental) {
            return Err(unsupported("Advect Elemental"));
        }
        self.rk2 = flag(p, "runge kutta");
        self.dt_constant = p.logical("particle dt constant").unwrap_or(true);
        let new = match adv {
            Some(v) => v.values.len(),
            None => ctx.mesh.n_nodes(),
        };
        if new == 0 {
            return Err(SolverError::fatal(C, "No Particles to Initialize"));
        }
        ctx.info(
            C,
            &format!("Using ParticleData variable of size {new} to define particles!"),
            1,
        );
        ctx.info(C, &format!("Number of Particles: {new}"), 6);
        // AllocateParticles returns at once when there are enough.
        if new > self.max_particles {
            if self.pt.number > 0 {
                return Err(unsupported("more particles on a later visit"));
            }
            self.pt.allocate(new);
            for v in &mut self.pt.vars {
                v.values.resize(new, 0.0);
            }
            if let Some(pv) = &mut self.prev_velo {
                *pv = vec![[0.0; 3]; new];
            }
            self.max_particles = new;
        }
        if self.node_index.is_empty() {
            self.node_index = vec![0; new];
        }
        self.pt.number = new;
        let nb = ctx.mesh.n_bulk();
        let pt = &mut self.pt;
        match kind {
            Some(FieldKind::Dg) => {
                let adv = adv.expect("a DG kind");
                let aperm = adv.perm.as_deref().ok_or_else(|| unsupported("AdvectorData without a permutation"))?;
                let dg = ctx
                    .sim
                    .dg_indexes
                    .as_ref()
                    .ok_or_else(|| unsupported("Advect DG without the mesh's DG indexes"))?;
                let scale = ctx.creal(p, "dg nodes scale")?.unwrap_or(1.0 / 3.0f64.sqrt());
                let got_scale = (scale - 1.0).abs() > f64::MIN_POSITIVE;
                for t in 0..nb {
                    let nodes = ctx.mesh.element(ElemId(t as u32)).nodes;
                    let n = nodes.len();
                    let mut center = [0.0f64; 3];
                    let mut cvelo = [0.0f64; 3];
                    if got_scale {
                        for d in 0..dim {
                            let mut s = 0.0;
                            for &k in nodes {
                                s += ctx.mesh.coord(k)[d];
                            }
                            center[d] = s / n as f64;
                        }
                        for d in 0..dim {
                            let mut s = 0.0;
                            for &k in nodes {
                                s += vval(k, d);
                            }
                            cvelo[d] = s / n as f64;
                        }
                    }
                    for (j, &k) in nodes.iter().enumerate() {
                        let slot = aperm[dg.index[t][j] as usize];
                        if slot == NO_DOF {
                            continue;
                        }
                        let no = slot as usize;
                        let x = ctx.mesh.coord(k);
                        for d in 0..dim {
                            pt.coord[no][d] = if got_scale {
                                center[d] + (x[d] - center[d]) * scale
                            } else {
                                x[d]
                            };
                            let v = vval(k, d);
                            pt.velo[no][d] = if got_scale {
                                cvelo[d] + (v - cvelo[d]) * scale
                            } else {
                                v
                            };
                        }
                        pt.element[no] = t + 1;
                        self.node_index[no] = no + 1;
                    }
                }
            }
            Some(FieldKind::Ip) => {
                let adv = adv.expect("an IP kind");
                let offsets = adv.perm.as_deref().ok_or_else(|| unsupported("AdvectorData without a permutation"))?;
                let fe = ctx
                    .sim
                    .backends
                    .fe
                    .as_ref()
                    .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
                for t in 0..nb {
                    // `No = AdvVar % Perm(i); IF( No == 0 ) CYCLE`: the first
                    // element, at offset 0, gets no particles.
                    let off = offsets[t] as usize;
                    if off == 0 {
                        continue;
                    }
                    let el = ctx.mesh.element(ElemId(t as u32));
                    let x = element_nodes(ctx.mesh, t + 1);
                    let m = (offsets[t + 1] - offsets[t]) as usize;
                    if m == 0 {
                        continue;
                    }
                    let ips = fe.quadrature.gauss_points(el.etype, Some(m));
                    for (j, ip) in ips.iter().enumerate() {
                        // `ElementInfo( Element, Nodes, IP % v(j), IP % u(j), ... )`:
                        // u and v swapped, as in the Fortran.
                        let ev = basis_at(ctx, t + 1, &x, [ip.uvw[1], ip.uvw[0], ip.uvw[2]])?;
                        let n = el.nodes.len();
                        let basis = &ev.basis[..n];
                        let no = off + j;
                        for d in 0..dim {
                            let f: Vec<f64> = x.iter().map(|c| c[d]).collect();
                            pt.coord[no][d] = sum_basis(basis, &f);
                        }
                        for d in 0..dim {
                            let f: Vec<f64> = el.nodes.iter().map(|&k| vval(k, d)).collect();
                            pt.velo[no][d] = sum_basis(basis, &f);
                        }
                        pt.element[no] = t + 1;
                        self.node_index[no] = no + 1;
                    }
                }
            }
            _ => {
                // `advector nodal`, through a nodal AdvectorData's
                // permutation when there is one.
                let aperm = adv.and_then(|v| v.perm.as_deref());
                let slot = |i: usize| -> Option<usize> {
                    match aperm {
                        Some(pm) => (pm[i] != NO_DOF).then_some(pm[i] as usize),
                        None => Some(i),
                    }
                };
                for i in 0..ctx.mesh.n_nodes() {
                    let Some(j) = slot(i) else {
                        continue;
                    };
                    let x = ctx.mesh.coord(i as u32);
                    pt.coord[j][..dim].copy_from_slice(&x[..dim]);
                    for k in 0..dim {
                        pt.velo[j][k] = vval(i as u32, k);
                    }
                }
                for t in 0..nb {
                    for &k in ctx.mesh.element(ElemId(t as u32)).nodes {
                        let Some(j) = slot(k as usize) else {
                            continue;
                        };
                        pt.element[j] = t + 1;
                        self.node_index[j] = k as usize + 1;
                    }
                }
            }
        }
        for s in pt.status[..new].iter_mut() {
            *s = PARTICLE_INITIATED;
        }
        pt.prev_coord = pt.coord.clone();
        if let Some(pv) = &mut self.prev_velo {
            *pv = pt.velo.clone();
        }
        let model = &ctx.sim.model;
        for name in ["particle distance integral", "particle time integral"] {
            let src = format!("{name} source");
            if model.body_forces.iter().any(|b| b.get(&src).is_some()) {
                self.pt.var_create(name);
                self.variable_initialize(ctx, name)?;
            }
        }
        Ok(())
    }

    /// `ParticleVariableInitialize` from the `Initial Condition` keyword of
    /// the same name (`ListGetElementReal` at the particle).
    fn variable_initialize(&mut self, ctx: &SolverCtx<'_>, name: &str) -> Result<(), SolverError> {
        let np = self.pt.number;
        if self.pt.element[..np].contains(&0) {
            return Err(unsupported(&format!(
                "initialising {name} of particles without an element (LocateParticles)"
            )));
        }
        if ctx.sim.vars.get(name).is_some() {
            return Err(unsupported(&format!("{name} initialised from a mesh variable")));
        }
        if !ctx
            .sim
            .model
            .initial_conditions
            .iter()
            .any(|ic| ic.get(name).is_some())
        {
            return Ok(());
        }
        ctx.info(
            "ParticleVariableInitialize",
            &format!("Initializing variable from initial section: {name}"),
            6,
        );
        let iv = self.pt.var(name).expect("created");
        for i in 0..np {
            let e1 = self.pt.element[i];
            let Some(ev) = particle_element_info(ctx, e1, self.pt.coord[i])? else {
                continue;
            };
            let e = ElemId((e1 - 1) as u32);
            let n = ctx.mesh.element(e).nodes.len();
            let ic = ctx.body_params(e).and_then(|b| b.initial_condition);
            let val = match ic {
                Some(ic) => ctx.element_real(ic, name, e, &ev.basis[..n])?.unwrap_or(0.0),
                None => 0.0,
            };
            self.pt.vars[iv].values[i] = val;
        }
        Ok(())
    }

    /// `SetFixedParticles`: the nodes where a boundary condition or body
    /// force sets `Particle Fixed Condition` (not negative) do not move;
    /// their time is `Particle Time` there, else `Fixed Particle Time`.
    fn set_fixed_particles(&mut self, ctx: &SolverCtx<'_>, p: &ParamMap) -> Result<(), SolverError> {
        const KEY: &str = "particle fixed condition";
        let model = &ctx.sim.model;
        let some_bc = model.boundary_conditions.iter().any(|b| b.get(KEY).is_some());
        let some_bf = model.body_forces.iter().any(|b| b.get(KEY).is_some());
        if !(some_bc || some_bf) {
            return Ok(());
        }
        let tv = self.pt.var("particle time");
        let ptime_const = ctx.creal(p, "fixed particle time")?.unwrap_or(0.0);
        let nb = ctx.mesh.n_bulk();
        let mut elements: Vec<(ElemId, &ParamMap)> = Vec::new();
        if some_bc {
            for t in nb..nb + ctx.mesh.n_boundary() {
                let e = ElemId(t as u32);
                if let Some(bc) = ctx.bc_params(e) {
                    elements.push((e, bc));
                }
            }
        }
        if some_bf {
            for t in 0..nb {
                let e = ElemId(t as u32);
                if let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force) {
                    elements.push((e, bf));
                }
            }
        }
        let mut fixed = 0;
        for (e, sec) in elements {
            let Some(cond) = ctx.real_at_nodes(sec, KEY, e)? else {
                continue;
            };
            let ptime = ctx.real_at_nodes(sec, "particle time", e)?;
            for (i, &k) in ctx.mesh.element(e).nodes.iter().enumerate() {
                let k = k as usize;
                if cond[i] < 0.0 || k >= self.pt.number {
                    continue;
                }
                if self.pt.status[k] == PARTICLE_FIXEDCOORD {
                    continue;
                }
                self.pt.status[k] = PARTICLE_FIXEDCOORD;
                fixed += 1;
                if let Some(tv) = tv {
                    self.pt.vars[tv].values[k] = match &ptime {
                        Some(t) => t[i],
                        None => ptime_const,
                    };
                }
            }
        }
        ctx.info("SetFixedParticles", &format!("Number of new fixed particles: {fixed}"), 7);
        Ok(())
    }

    /// `SetRetiredParticles`: particles older than `Max Integration Time`
    /// stop.
    fn set_retired_particles(&mut self, ctx: &SolverCtx<'_>, p: &ParamMap) -> Result<(), SolverError> {
        let Some(max_time) = ctx.creal(p, "max integration time")? else {
            return Ok(());
        };
        let tv = self.pt.var("particle time").ok_or_else(|| {
            SolverError::fatal("SetRetiredParticles", "Cannot retire particles without time!")
        })?;
        let mut fixed = 0;
        for k in 0..self.pt.vars[tv].values.len() {
            if self.pt.status[k] == PARTICLE_FIXEDCOORD {
                continue;
            }
            if self.pt.vars[tv].values[k] >= max_time {
                fixed += 1;
                self.pt.status[k] = PARTICLE_FIXEDCOORD;
            }
        }
        if fixed > 0 {
            ctx.info(
                "SetRetiredParticles",
                &format!("Number of new retired particles: {fixed}"),
                7,
            );
        }
        Ok(())
    }

    /// `CharacteristicElementSize( Particles, No )`: the size of the
    /// particle's element (`detJ ** (1/dim)` at the mean Gauss point), the
    /// sizes computed on the first call, which (as the Fortran) returns
    /// the size of the element numbered as the particle. The sizes also go
    /// to an `Element Size` variable of one value per bulk element.
    fn element_size(&mut self, ctx: &mut SolverCtx<'_>, no: usize) -> Result<f64, SolverError> {
        if let Some(s) = &self.sizes {
            let e = self.pt.element[no];
            return Ok(if e > 0 { s[e - 1] } else { 0.0 });
        }
        let fe = ctx
            .sim
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let nb = ctx.mesh.n_bulk();
        let dim = ctx.mesh.dim();
        let mut sizes = vec![0.0; nb];
        let (mut hmin, mut hmax, mut hsum) = (f64::MAX, 0.0f64, 0.0);
        for t in 0..nb {
            let el = ctx.mesh.element(ElemId(t as u32));
            let x = element_nodes(ctx.mesh, t + 1);
            let ips = fe.quadrature.gauss_points(el.etype, None);
            let mut uvw = [0.0f64; 3];
            for (d, u) in uvw.iter_mut().enumerate() {
                let mut s = 0.0;
                for ip in &ips {
                    s += ip.uvw[d];
                }
                *u = s / ips.len() as f64;
            }
            let ev = basis_at(ctx, t + 1, &x, uvw)?;
            let h = ev.det_j.powf(1.0 / dim as f64);
            hmin = hmin.min(h);
            hmax = hmax.max(h);
            hsum += h;
            sizes[t] = h;
        }
        ctx.info(
            "CharacteristicElementSize",
            &format!("Average element size: {}", hsum / nb as f64),
            12,
        );
        let _ = (hmin, hmax);
        if let Some(v) = ctx.sim.vars.get_mut("element size") {
            if v.values.len() == nb {
                v.values.copy_from_slice(&sizes);
            }
        }
        let h = sizes.get(no).copied().unwrap_or(0.0);
        self.sizes = Some(sizes);
        Ok(h)
    }

    /// `CharacteristicSpeed( Particles, No )`.
    fn speed(&self, no: usize) -> f64 {
        let mut s = 0.0;
        for d in 0..self.pt.dim {
            s += self.pt.velo[no][d].powi(2);
        }
        s.sqrt()
    }

    /// `GetParticleTimeStep`: the constant step (`Particles % dtime`), or
    /// each particle's (`particle dt`) and their maximum. Runge-Kutta
    /// halves the steps taken.
    fn time_step(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        p: &ParamMap,
        init: bool,
        sim_dt: f64,
    ) -> Result<f64, SolverError> {
        const C: &str = "GetParticleTimeStep";
        if init {
            let s = &mut self.step;
            s.dt0 = ctx.creal(p, "timestep size")?;
            s.dsgoal = ctx.creal(p, "timestep distance")?;
            s.hgoal = ctx.creal(p, "timestep courant number")?;
            s.nstep = int_of(p, "max timestep intervals").unwrap_or(1);
            s.dtmax = ctx.creal(p, "max timestep size")?.unwrap_or(f64::MAX);
            s.dtmin = ctx.creal(p, "min timestep size")?.unwrap_or(0.0);
            s.tfin = if flag(p, "simulation timestep sizes") {
                Some(sim_dt)
            } else {
                ctx.creal(p, "max cumulative time")?
            };
            if !self.dt_constant {
                self.pt.var_create("particle dt");
                if self.pt.var("particle time").is_none() {
                    return Err(SolverError::fatal(C, "Variable > Particle time < does not exist!"));
                }
            }
            self.step.tprev = 0.0;
        }
        let dtout = if self.dt_constant {
            let s = &self.step;
            let mut dt = if let Some(d) = s.dt0 {
                d
            } else if s.dsgoal.is_some() || s.hgoal.is_some() {
                return Err(unsupported("a constant particle step from the speed of all particles"));
            } else if let Some(tfin) = s.tfin {
                tfin / s.nstep as f64
            } else {
                return Err(SolverError::fatal(C, "Cannot determine timestep size!"));
            };
            if let Some(tfin) = s.tfin {
                if dt + s.tprev > tfin {
                    dt = tfin - s.tprev;
                }
            }
            self.step.tprev += dt;
            self.pt.dtime = dt;
            dt
        } else {
            let dv = self.pt.var("particle dt").expect("created at the first step");
            let tv = self.pt.var("particle time").expect("checked at the first step");
            self.pt.vars[dv].values.iter_mut().for_each(|x| *x = 0.0);
            let mut nset = 0usize;
            let mut dtmax2 = -f64::MAX;
            for no in 0..self.pt.number {
                let status = self.pt.status[no];
                if status >= PARTICLE_LOST
                    || status <= PARTICLE_INITIATED
                    || status == PARTICLE_WALLBOUNDARY
                    || status == PARTICLE_FIXEDCOORD
                {
                    continue;
                }
                let tprev = self.pt.vars[tv].values[no];
                self.step.tprev = tprev;
                let dt = if let Some(d) = self.step.dt0 {
                    d
                } else if let Some(ds) = self.step.dsgoal {
                    ds / self.speed(no)
                } else if let Some(h) = self.step.hgoal {
                    // CharacteristicElementTime.
                    let speed = self.speed(no);
                    let size = self.element_size(ctx, no)?;
                    h * (size / speed)
                } else if let Some(tfin) = self.step.tfin {
                    tfin / self.step.nstep as f64
                } else {
                    return Err(SolverError::fatal(C, "Cannot determine timestep size!"));
                };
                let s = &self.step;
                let dt = limit_step(dt, s.dtmax, s.dtmin, tprev, s.tfin);
                self.pt.vars[dv].values[no] = dt;
                nset += 1;
                dtmax2 = fmax(dtmax2, dt);
            }
            ctx.info(C, &format!("Timestep set for particles: {nset}"), 12);
            if nset == 0 {
                0.0
            } else {
                dtmax2
            }
        };
        if self.rk2 {
            if self.dt_constant {
                self.pt.dtime *= 0.5;
            } else {
                let dv = self.pt.var("particle dt").expect("created");
                self.pt.vars[dv].values.iter_mut().for_each(|x| *x *= 0.5);
            }
        }
        Ok(dtout)
    }

    /// `ParticleAdvanceTimestep` with `Time Order = 0`: `r = r0 + dt v`,
    /// at the second Runge-Kutta step with `2 v - v_prev`; the particle's
    /// time and distance grow.
    fn advance(&mut self, rk_step: usize) -> Result<(), SolverError> {
        let pt = &mut self.pt;
        let dim = pt.dim;
        if self.rk2 && self.prev_velo.is_none() {
            self.prev_velo = Some(pt.velo.clone());
        }
        let tv = pt.var("particle time");
        let distv = pt.var("particle distance");
        let dv = if self.dt_constant {
            None
        } else {
            Some(pt.var("particle dt").ok_or_else(|| {
                SolverError::fatal(
                    "ParticleAdvanceTimestep",
                    "Variable timestep, > particle dt < should exist!",
                )
            })?)
        };
        let dtime_c = self.dt_sign * pt.dtime;
        let mut moving = 0;
        for no in 0..pt.number {
            let status = pt.status[no];
            if status >= PARTICLE_LOST
                || status <= PARTICLE_INITIATED
                || status == PARTICLE_WALLBOUNDARY
            {
                continue;
            }
            let dtime = match dv {
                Some(dv) => {
                    let d = pt.vars[dv].values[no];
                    if let Some(tv) = tv {
                        pt.vars[tv].values[no] += d;
                    }
                    let dtime = self.dt_sign * d;
                    if dtime.abs() < f64::MIN_POSITIVE {
                        continue;
                    }
                    dtime
                }
                None => {
                    if let Some(tv) = tv {
                        pt.vars[tv].values[no] += pt.dtime;
                    }
                    dtime_c
                }
            };
            if status == PARTICLE_FIXEDCOORD {
                pt.velo[no] = [0.0; 3];
                continue;
            }
            // PARTICLE_FIXEDVELO and Time Order 0: the velocity stays.
            let mut velo = [0.0f64; 3];
            for d in 0..dim {
                velo[d] = match (&self.prev_velo, self.rk2 && rk_step == 2) {
                    (Some(pv), true) => 2.0 * pt.velo[no][d] - pv[no][d],
                    _ => pt.velo[no][d],
                };
            }
            let mut dc = [0.0f64; 3];
            for d in 0..dim {
                dc[d] = dtime * velo[d];
            }
            pt.prev_coord[no] = pt.coord[no];
            if let Some(pv) = &mut self.prev_velo {
                pv[no] = pt.velo[no];
            }
            pt.force[no] = [0.0; 3];
            moving += 1;
            pt.status[no] = PARTICLE_READY;
            for d in 0..dim {
                pt.coord[no][d] += dc[d];
            }
            if let Some(distv) = distv {
                let mut s = 0.0;
                for x in &dc[..dim] {
                    s += x.powi(2);
                }
                pt.vars[distv].values[no] += s.sqrt();
            }
        }
        if self.dt_constant {
            pt.time += pt.dtime;
        }
        self.moving = moving;
        Ok(())
    }

    /// `LocateParticles`.
    fn locate(&mut self, ctx: &SolverCtx<'_>, p: &ParamMap) {
        let mp = MarchParams {
            stop_at_face: flag(p, "particle stop at face"),
            max_trials: int_of(p, "max particle search trials")
                .map_or(ctx.mesh.n_bulk(), |v| v.max(0) as usize),
            eps: p.real("particle hit tolerance").unwrap_or(1.0e-8),
        };
        let dt_var = if self.dt_constant {
            None
        } else {
            self.pt.var("particle dt")
        };
        let opts = Locate {
            accurate_always: flag(p, "particle accurate always"),
            accurate_at_face: flag(p, "particle accurate at face"),
            dt_var,
            bcs: &self.face_bcs,
        };
        let faces = self.faces.as_ref().expect("set up on the first visit");
        locate_particles(ctx.mesh, faces, &mp, &mut self.pt, &opts);
    }

    /// `SetParticleVelocities`: the velocity field at the particles, with
    /// `Velocity Gradient Correction` the midpoint estimate `v + dt/2 (grad
    /// v) v` (`dt` negative backwards); a particle slower than `Particle Min
    /// Speed` stops. `first_step` also updates the particles that took no
    /// step.
    fn set_particle_velocities(
        &mut self,
        ctx: &SolverCtx<'_>,
        p: &ParamMap,
        first_step: bool,
    ) -> Result<(), SolverError> {
        let name = velocity_name(p);
        let var = ctx.sim.vars.get(&name).ok_or_else(|| {
            SolverError::fatal(
                "ParticleFieldInteraction",
                format!("Velocity field variable does not exist: {name}"),
            )
        })?;
        let mut use_grad = flag(p, "velocity gradient correction");
        if use_grad && self.rk2 {
            use_grad = false;
        }
        let dv = if self.dt_constant {
            None
        } else {
            Some(self.pt.var("particle dt").ok_or_else(|| {
                SolverError::fatal(
                    "SetParticleVelocities",
                    "Required field > particle dt < not present!",
                )
            })?)
        };
        let speed_min = ctx.creal(p, "particle min speed")?.unwrap_or(f64::EPSILON);
        let dim = self.pt.dim;
        let dtime_c = self.dt_sign * self.pt.dtime;
        let skip_zero_time = !(self.dt_constant || first_step);
        for no in 0..self.pt.number {
            let status = self.pt.status[no];
            if status >= PARTICLE_LOST
                || status <= PARTICLE_INITIATED
                || status == PARTICLE_FIXEDCOORD
                || status == PARTICLE_WALLBOUNDARY
            {
                continue;
            }
            let e1 = self.pt.element[no];
            if e1 == 0 {
                self.pt.status[no] = PARTICLE_LOST;
                continue;
            }
            if let (true, Some(dv)) = (skip_zero_time, dv) {
                if self.pt.vars[dv].values[no].abs() < f64::MIN_POSITIVE {
                    continue;
                }
            }
            let mut coord = [0.0f64; 3];
            coord[..dim].copy_from_slice(&self.pt.coord[no][..dim]);
            let Some(ev) = particle_element_info(ctx, e1, coord)? else {
                self.pt.status[no] = PARTICLE_LOST;
                continue;
            };
            let nodes = ctx.mesh.element(ElemId((e1 - 1) as u32)).nodes;
            let (va, gv) = vector_field(var, nodes, &ev, ctx.mesh.dim(), use_grad)?;
            let mut velo = [0.0f64; 3];
            if use_grad {
                let dtime = match dv {
                    Some(dv) => self.dt_sign * self.pt.vars[dv].values[no],
                    None => dtime_c,
                };
                for i in 0..dim {
                    let mut s = 0.0;
                    for j in 0..dim {
                        s += gv[i][j] * va[j];
                    }
                    velo[i] = va[i] + 0.5 * s * dtime;
                }
            } else {
                velo[..dim].copy_from_slice(&va[..dim]);
            }
            let mut s = 0.0;
            for v in &velo[..dim] {
                s += v.powi(2);
            }
            if s.sqrt() < speed_min {
                self.pt.status[no] = PARTICLE_FIXEDCOORD;
                for d in 0..dim {
                    self.pt.velo[no][d] = 0.0;
                }
            } else {
                self.pt.velo[no][..dim].copy_from_slice(&velo[..dim]);
            }
        }
        Ok(())
    }

    /// `ParticlePathIntegral`: the time and distance integrals of their
    /// body-force sources along the path, at the particle's new position
    /// in the element it was located in; `Source Gradient Correction` adds
    /// half the source's change back to the previous position.
    fn path_integral(&mut self, ctx: &SolverCtx<'_>, p: &ParamMap, rk_step: usize) -> Result<(), SolverError> {
        const C: &str = "ParticlePathIntegral";
        const TKEY: &str = "particle time integral source";
        const DKEY: &str = "particle distance integral source";
        if rk_step > 1 {
            return Ok(());
        }
        let tv = self.pt.var("particle time integral");
        let dv = self.pt.var("particle distance integral");
        if tv.is_none() && dv.is_none() {
            return Ok(());
        }
        let use_grad = flag(p, "source gradient correction");
        if use_grad && self.rk2 {
            return Err(SolverError::fatal(
                C,
                "Quadratic source correction incompatibe with Runge-Kutta",
            ));
        }
        let dtv = if self.dt_constant {
            None
        } else {
            Some(self.pt.var("particle dt").ok_or_else(|| {
                SolverError::fatal(C, "Variable timestep, > particle dt < should exist!")
            })?)
        };
        let rk_coeff = if self.rk2 { 2.0 } else { 1.0 };
        let dtime_c = rk_coeff * self.pt.dtime;
        let dim = self.pt.dim;
        for no in 0..self.pt.number {
            let status = self.pt.status[no];
            if status >= PARTICLE_LOST
                || status <= PARTICLE_INITIATED
                || status == PARTICLE_WALLBOUNDARY
                || status == PARTICLE_FIXEDCOORD
            {
                continue;
            }
            let dtime = match dtv {
                Some(d) => rk_coeff * self.pt.vars[d].values[no],
                None => dtime_c,
            };
            let e1 = self.pt.element[no];
            if e1 == 0 {
                continue;
            }
            let e = ElemId((e1 - 1) as u32);
            let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force) else {
                continue;
            };
            let el = ctx.mesh.element(e);
            let x = element_nodes(ctx.mesh, e1);
            let shape = Shape::get(el.etype.0).ok_or_else(|| unsupported("element type"))?;
            let mut coord = [0.0f64; 3];
            coord[..dim].copy_from_slice(&self.pt.coord[no][..dim]);
            let probe = point_in_element(shape, &x, coord, PointTol::default(), false, ctx.mesh.dim());
            if !probe.inside {
                continue;
            }
            let ev = basis_at(ctx, e1, &x, probe.uvw)?;
            let n = el.nodes.len();
            let basis = &ev.basis[..n];
            let prev = self.pt.prev_coord[no];
            // `ListGetElementReal`, with `ListGetElementRealGrad` from the
            // source at the nodes.
            let source = |key: &str| -> Result<Option<f64>, SolverError> {
                let Some(mut s) = ctx.element_real(bf, key, e, basis)? else {
                    return Ok(None);
                };
                if use_grad {
                    let f = ctx.real_at_nodes(bf, key, e)?.expect("present");
                    let mut corr = 0.0;
                    for d in 0..dim {
                        let mut gd = 0.0;
                        for (db, fk) in ev.dbasis_dx[..n].iter().zip(&f) {
                            gd += db[d] * fk;
                        }
                        corr += gd * (prev[d] - coord[d]);
                    }
                    s += 0.5 * corr;
                }
                Ok(Some(s))
            };
            if let Some(tv) = tv {
                if let Some(s) = source(TKEY)? {
                    self.pt.vars[tv].values[no] += dtime * s;
                }
            }
            if let Some(dv) = dv {
                let mut s2 = 0.0;
                if self.rk2 {
                    for d in 0..dim {
                        s2 += self.pt.velo[no][d].powi(2);
                    }
                } else {
                    for d in 0..dim {
                        s2 += (prev[d] - coord[d]).powi(2);
                    }
                }
                let ds = if self.rk2 { dtime * s2.sqrt() } else { s2.sqrt() };
                if let Some(s) = source(DKEY)? {
                    self.pt.vars[dv].values[no] += ds * s;
                }
            }
        }
        Ok(())
    }

    /// The particle quantity `name` (`particle ...`, internal to the
    /// solver) into `nv`, as `SetAdvectedField` takes it.
    fn internal_values(&self, ctx: &SolverCtx<'_>, name: &str, rdofs: usize, nv: &mut [f64]) -> Result<(), SolverError> {
        let pt = &self.pt;
        let np = pt.number;
        let dim = pt.dim;
        let need_dim = || -> Result<(), SolverError> {
            if rdofs != dim {
                return Err(SolverError::fatal(
                    CALLER,
                    format!("Variable should have dim dofs: {name}"),
                ));
            }
            Ok(())
        };
        let vector = |nv: &mut [f64], f: &[V3]| {
            for j in 0..dim {
                for i in 0..np {
                    nv[dim * i + j] = f[i][j];
                }
            }
        };
        let abs = |nv: &mut [f64], f: &[V3]| {
            for i in 0..np {
                let mut v = 0.0;
                for j in 0..dim {
                    v += f[i][j].powi(2);
                }
                nv[i] = v.sqrt();
            }
        };
        match name {
            "particle coordinate" => {
                need_dim()?;
                vector(nv, &pt.coord);
            }
            "particle coordinate_abs" => abs(nv, &pt.coord),
            "particle velocity" => {
                need_dim()?;
                vector(nv, &pt.velo);
            }
            "particle velocity_abs" => abs(nv, &pt.velo),
            "particle force" => {
                need_dim()?;
                vector(nv, &pt.force);
            }
            "particle status" => {
                for i in 0..np {
                    nv[i] = 1.0 * pt.status[i] as f64;
                }
            }
            // Only parallel particles have partitions.
            "particle partition" => {}
            "particle number" => {
                for i in 0..np {
                    nv[i] = 1.0 * (i + 1) as f64;
                }
            }
            "particle index" => {
                for i in 0..np {
                    nv[i] = 1.0 * self.node_index[i] as f64;
                }
            }
            _ => match pt.var(name) {
                Some(iv) => nv[..np].copy_from_slice(&pt.vars[iv].values[..np]),
                None => ctx.warn(CALLER, &format!("Field does not exist: {name}")),
            },
        }
        Ok(())
    }

    /// `SetAdvectedField`: each `Variable i` taken at the particles (a
    /// field at their end points, or a particle quantity), with `Operator
    /// i`, into `Result Variable i` (`<operator> <name>`, created with the
    /// permutation of `AdvectorData` or of the target), the shrunk DG nodes
    /// expanded; `Norm Variable Index` gives the solver's norm. As in the
    /// Fortran the new values are not reset between the variables: a
    /// particle that is lost keeps the previous variable's value.
    fn set_advected_field(&mut self, ctx: &mut SolverCtx<'_>, p: &ParamMap) -> Result<(), SolverError> {
        ctx.info(CALLER, "Setting the advected fields", 10);
        let dim = self.pt.dim;
        let np = self.pt.number;
        let no_norm = int_of(p, "norm variable index").unwrap_or(0);
        let data_id = ctx.sim.vars.id("advectordata");
        let nsize = match data_id {
            Some(id) => {
                let v = ctx.sim.vars.by_id_mut(id);
                v.output = false;
                v.values.len()
            }
            None => ctx.mesh.n_nodes(),
        };
        // The first pass: the targets and the largest dofs.
        struct Entry {
            no: usize,
            name: String,
            oper: Option<String>,
            internal: bool,
            dofs: usize,
        }
        let mut list = Vec::new();
        let mut maxdim = dim;
        for no in 1.. {
            let Some(name) = p.string(&format!("variable {no}")) else {
                break;
            };
            let name = normalize_key(name);
            let oper = p.string(&format!("operator {no}")).map(normalize_key);
            let (internal, dofs) = if matches!(
                name.as_str(),
                "particle coordinate" | "particle velocity" | "particle force" | "particle disp"
            ) {
                (true, dim)
            } else if name.starts_with("particle") {
                (true, 1)
            } else {
                let Some(t) = target_of(ctx, &name) else {
                    return Err(SolverError::fatal(
                        CALLER,
                        format!("Could not obtain target variable:{name}"),
                    ));
                };
                if t.dofs > 1 {
                    return Err(SolverError::fatal(
                        CALLER,
                        "Advection implemented so far only for scalars",
                    ));
                }
                maxdim = maxdim.max(t.dofs);
                (false, t.dofs)
            };
            list.push(Entry {
                no,
                name,
                oper,
                internal,
                dofs,
            });
        }
        if list.is_empty() {
            return Err(SolverError::fatal(CALLER, "No target and result variables exist!"));
        }
        let mut nv = vec![0.0f64; maxdim * np];
        for en in &list {
            let oper = match en.oper.as_deref() {
                None => Oper::Adv,
                Some("difference") => Oper::Difference,
                Some("derivative") => Oper::Derivative,
                Some("cumulative") | Some("age") => Oper::Cumulative,
                Some(o) => {
                    return Err(SolverError::fatal(
                        "SetAdvectedField",
                        format!("Unknown operator: {o}"),
                    ))
                }
            };
            let oper_name = en.oper.clone().unwrap_or_else(|| "adv".into());
            let result_name = p
                .string(&format!("result variable {}", en.no))
                .map(normalize_key)
                .unwrap_or_else(|| format!("{oper_name} {}", en.name));
            let target = if en.internal {
                None
            } else {
                target_of(ctx, &en.name)
            };
            if let Some(t) = &target {
                if t.kind != FieldKind::Nodal {
                    return Err(unsupported(&format!(
                        "advecting the {:?} field {}",
                        t.kind, t.name
                    )));
                }
            }
            let differ = matches!(oper, Oper::Difference | Oper::Derivative);
            if differ && (target.is_none() || data_id.is_some()) {
                return Err(unsupported(&format!(
                    "Operator {} of {} (a particle quantity or non-nodal data)",
                    en.no, en.name
                )));
            }
            // The result variable, created if need be.
            let res = match ctx.sim.vars.resolve(&result_name) {
                Some(h) => {
                    let r = ResultRef::of(ctx, h);
                    if let Some(d) = data_id {
                        let dv = ctx.sim.vars.by_id(d);
                        if dv.kind != r.kind {
                            return Err(SolverError::fatal(
                                CALLER,
                                "ResultVar is of wrong type, use new name for result variable!",
                            ));
                        }
                        if dv.values.len() != r.count * r.dofs {
                            return Err(SolverError::fatal(
                                CALLER,
                                "ResultVar is of wrong size, use new name for result variable!",
                            ));
                        }
                    }
                    r
                }
                None => {
                    let (perm, kind, slots) = if let Some(d) = data_id {
                        let dv = ctx.sim.vars.by_id(d);
                        (dv.perm.clone(), dv.kind, dv.values.len() / dv.dofs.max(1))
                    } else if let Some(t) = target.as_ref().filter(|t| t.perm.is_some()) {
                        (t.perm.clone(), t.kind, t.slots)
                    } else {
                        let unit = self
                            .unit_perm
                            .get_or_insert_with(|| (0..nsize as u32).collect::<Vec<u32>>().into());
                        (Some(unit.clone()), FieldKind::Nodal, nsize)
                    };
                    let v = Variable::new(&result_name, kind, en.dofs, perm, vec![0.0; slots * en.dofs]);
                    let id = ctx.sim.vars.add(v)?;
                    let what = if en.dofs == 1 { "scalar" } else { "vector" };
                    ctx.info(CALLER, &format!("Created a {what} variable: {result_name}"), 1);
                    ResultRef {
                        id,
                        offset: 0,
                        stride: en.dofs,
                        dofs: en.dofs,
                        count: slots,
                        kind,
                    }
                }
            };
            if data_id.is_none() && res.kind != FieldKind::Nodal {
                return Err(unsupported(&format!(
                    "the {:?} result variable {result_name} without AdvectorData",
                    res.kind
                )));
            }
            // The values at the particles.
            if en.internal {
                self.internal_values(ctx, &en.name, res.dofs, &mut nv)?;
            } else {
                let t = target.as_ref().expect("a target");
                for i in 0..np {
                    let status = self.pt.status[i];
                    if status >= PARTICLE_LOST || status <= PARTICLE_INITIATED {
                        continue;
                    }
                    let e1 = self.pt.element[i];
                    if e1 == 0 {
                        continue;
                    }
                    let mut coord = [0.0f64; 3];
                    coord[..dim].copy_from_slice(&self.pt.coord[i][..dim]);
                    let Some(ev) = particle_element_info(ctx, e1, coord)? else {
                        continue;
                    };
                    let nodes = ctx.mesh.element(ElemId((e1 - 1) as u32)).nodes;
                    nv[i] = target_at(ctx, t, nodes, &ev.basis);
                }
            }
            let tvals = match (&target, differ) {
                (Some(t), true) => target_values(ctx, t),
                _ => Vec::new(),
            };
            let dg_scale = if res.kind == FieldKind::Dg {
                Some(ctx.creal(p, "dg nodes scale")?.unwrap_or(1.0 / 3.0f64.sqrt()))
            } else {
                None
            };
            // The values into the result variable.
            let sim = &mut *ctx.sim;
            let rv = sim.vars.by_id_mut(res.id);
            let n = res.count * res.dofs;
            if data_id.is_some() {
                if nv.len() < n {
                    return Err(unsupported(&format!("{result_name} larger than the particle data")));
                }
                for idx in 0..n {
                    let q = res.pos(idx);
                    rv.values[q] = apply_oper(oper, nv[idx], rv.values[q], 0.0);
                }
            } else {
                let perm = rv.perm.clone();
                for i in 0..nsize {
                    let k = match &perm {
                        Some(pm) => match pm.get(i) {
                            Some(&s) if s != NO_DOF => s as usize,
                            _ => continue,
                        },
                        None => i,
                    };
                    for j in 0..res.dofs {
                        let q = k * res.stride + res.offset + j;
                        let x = nv.get(res.dofs * i + j).copied().ok_or_else(|| {
                            unsupported(&format!("{result_name} with more nodes than particles"))
                        })?;
                        let t = tvals.get(res.dofs * k + j).copied().unwrap_or(0.0);
                        rv.values[q] = apply_oper(oper, x, rv.values[q], t);
                    }
                }
            }
            if oper == Oper::Derivative {
                for idx in 0..n {
                    rv.values[res.pos(idx)] /= self.dertime;
                }
            }
            if let Some(scale) = dg_scale {
                if (scale - 1.0).abs() > f64::MIN_POSITIVE {
                    let dg = sim
                        .dg_indexes
                        .as_ref()
                        .ok_or_else(|| unsupported("a DG result without the mesh's DG indexes"))?;
                    let perm = rv.perm.clone().ok_or_else(|| unsupported("a DG result without a permutation"))?;
                    for t in 0..ctx.mesh.n_bulk() {
                        let mut local = Vec::with_capacity(dg.index[t].len());
                        for &d in &dg.index[t] {
                            match perm.get(d as usize) {
                                Some(&s) if s != NO_DOF => local.push(res.pos(s as usize)),
                                _ => break,
                            }
                        }
                        if local.len() != dg.index[t].len() {
                            continue;
                        }
                        expand_dg(&mut rv.values, &local, scale);
                    }
                }
            }
            if en.no as i64 == no_norm {
                let mut s = 0.0;
                for idx in 0..n {
                    let v = rv.values[res.pos(idx)];
                    s += v * v;
                }
                let norm = (s / n as f64).sqrt();
                let change = 2.0 * (norm - self.prev_norm).abs() / (norm + self.prev_norm);
                self.prev_norm = norm;
                if let Some(name) = ctx.variable_name().map(str::to_string) {
                    if let Some(var) = ctx.sim.vars.get_mut(&name) {
                        var.conv.norm = norm;
                        var.conv.nonlin_change = change;
                        var.values.iter_mut().for_each(|x| *x = norm);
                    }
                }
                ctx.info(
                    "ComputeChange",
                    &format!(
                        "SS (ITER=1) (NRM,RELC): ({}{} ) :: {result_name}",
                        g(norm, 15, 8),
                        g(change, 15, 8)
                    ),
                    3,
                );
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// gfortran's `MAX( MIN( dt, dtmax ), dtmin )` of a particle without
    /// element and speed (`0/0`): the largest step.
    #[test]
    fn step_of_a_nan_particle_is_the_largest() {
        let nan = f64::NAN;
        assert_eq!(limit_step(0.5 * nan, 1.0, 0.0, 0.0, None), 1.0);
        assert_eq!(limit_step(f64::INFINITY, 1.0, 0.0, 0.0, None), 1.0);
        assert_eq!(limit_step(0.25, 1.0, 0.5, 0.0, None), 0.5);
        assert_eq!(fmax(-f64::MAX, 0.3), 0.3);
    }

    /// The step stops at what is left of the interval (`Simulation
    /// Timestep Sizes`).
    #[test]
    fn step_is_cut_at_the_end_of_the_interval() {
        assert_eq!(limit_step(0.3, f64::MAX, 0.0, 0.0, Some(1.0)), 0.3);
        assert_eq!(limit_step(0.3, f64::MAX, 0.0, 0.8, Some(1.0)), 1.0 - 0.8);
        assert_eq!(limit_step(f64::MAX, f64::MAX, 0.0, 0.0, Some(0.2)), 0.2);
    }

    /// Two midpoint (Runge-Kutta 2) half steps backwards: the first with
    /// the velocity at the start, the second with `2 v - v_prev`, so the
    /// particle moves by the full step times the midpoint velocity.
    #[test]
    fn runge_kutta_half_steps() {
        let mut a = ParticleAdvector::default();
        a.pt.dim = 2;
        a.pt.allocate(1);
        a.pt.number = 1;
        a.pt.status[0] = PARTICLE_LOCATED;
        a.pt.velo[0] = [1.0, 2.0, 0.0];
        a.pt.var_create("particle time");
        a.pt.var_create("particle distance");
        a.rk2 = true;
        a.dt_constant = true;
        a.dt_sign = -1.0;
        a.pt.dtime = 0.5 * 0.2;
        a.advance(1).unwrap();
        assert_eq!(a.pt.coord[0], [-0.1, -0.2, 0.0]);
        assert_eq!(a.pt.status[0], PARTICLE_READY);
        // The velocity at the midpoint.
        a.pt.velo[0] = [3.0, 2.0, 0.0];
        a.advance(2).unwrap();
        let c = a.pt.coord[0];
        assert_eq!(c[0], -0.1 + -0.1 * (2.0 * 3.0 - 1.0));
        assert_eq!(c[1], -0.2 + -0.1 * (2.0 * 2.0 - 2.0));
        assert_eq!(a.pt.prev_coord[0], [-0.1, -0.2, 0.0]);
        let tv = a.pt.var("particle time").unwrap();
        assert_eq!(a.pt.vars[tv].values[0], 0.1 + 0.1);
        assert_eq!(a.prev_velo.as_ref().unwrap()[0], [3.0, 2.0, 0.0]);
    }

    /// Variable steps: a particle whose step is zero keeps its place but
    /// its time grows by it; one with a step moves backwards.
    #[test]
    fn variable_steps_move_each_particle_by_its_own() {
        let mut a = ParticleAdvector::default();
        a.pt.dim = 2;
        a.pt.allocate(2);
        a.pt.number = 2;
        a.pt.status = vec![PARTICLE_LOCATED; 2];
        a.pt.velo = vec![[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        a.pt.var_create("particle time");
        let dv = a.pt.var_create("particle dt");
        a.pt.vars[dv].values = vec![0.0, 0.25];
        a.dt_constant = false;
        a.dt_sign = -1.0;
        a.advance(1).unwrap();
        assert_eq!(a.pt.coord[0], [0.0, 0.0, 0.0]);
        assert_eq!(a.pt.status[0], PARTICLE_LOCATED);
        assert_eq!(a.pt.coord[1], [0.0, -0.5, 0.0]);
        assert_eq!(a.moving, 1);
    }

    #[test]
    fn operators_of_the_advected_field() {
        assert_eq!(apply_oper(Oper::Adv, 2.0, 5.0, 7.0), 2.0);
        assert_eq!(apply_oper(Oper::Cumulative, 2.0, 5.0, 7.0), 7.0);
        assert_eq!(apply_oper(Oper::Difference, 2.0, 5.0, 7.0), -5.0);
        assert_eq!(apply_oper(Oper::Derivative, 2.0, 5.0, 7.0), -5.0);
    }

    /// The shrunk DG nodes are moved back out from the element mean.
    #[test]
    fn dg_field_is_expanded_from_its_mean() {
        let scale = 0.5;
        let mut v = vec![9.0, 1.0, 2.0, 3.0];
        expand_dg(&mut v, &[1, 2, 3], scale);
        assert_eq!(v, vec![9.0, 0.0, 2.0, 4.0]);
    }

    /// `ParticleAdvector_Init`: the DG data export after the given ones,
    /// the pseudo variable unless the section names one.
    #[test]
    fn init_defaults() {
        let mut p = ParamMap::default();
        p.insert("advect dg", Value::Logical(true));
        p.insert("exported variable 1", Value::Str("-dofs 2 velo".into()));
        p.insert("time order", Value::Integer(vec![2]));
        advector_defaults(&mut p);
        assert_eq!(p.string("exported variable 2"), Some("-dg AdvectorData"));
        assert_eq!(int_of(&p, "time order"), Some(0));
        assert_eq!(p.logical("particle accurate at face"), Some(false));
        assert_eq!(p.logical("no matrix"), Some(true));
        assert!(p.string("variable").unwrap().contains("-global"));
        let mut q = ParamMap::default();
        q.insert("variable", Value::Str("surface".into()));
        q.insert("particle accurate at face", Value::Logical(true));
        advector_defaults(&mut q);
        assert_eq!(q.string("variable"), Some("surface"));
        assert_eq!(q.logical("particle accurate at face"), Some(true));
        assert!(q.get("exported variable 1").is_none());
    }
}
