//! The k-epsilon, V2-F and Spalart-Allmaras turbulence solvers
//! (fem/src/modules/TurbulenceModels): `KESolver` (KESolver.F90,
//! `Procedure = "KESolver" "KESolver"`), `V2F_LDM` (V2FSolver.F90,
//! `Procedure = "V2FSolver" "V2F_LDM"`) and `SpalartAllmaras`
//! (Spalart-Allmaras.F90, `Procedure = "Spalart-Allmaras"
//! "SpalartAllmaras"`), driving the kernels of [`crate::turbulence`] the way
//! their drivers call `LocalMatrixVec`, with KESolver's `EpsilonWall` and
//! the positivity clips, and their `_Init0` / `_Init` keywords
//! ([`ke_solver_defaults`], [`v2f_solver_defaults`], [`sa_solver_defaults`]).
//!
//! SpalartAllmaras: Cartesian coordinates, the p-element bubbles of
//! `_Init0` (as KESolver's) and its SUPG path (`Stabilize`: the `n:1`
//! element, `Element % hK` and `StabilizationMK`), `Noslip Wall BC`.
//! Refused: `Legacy Assembly` and the axisymmetric / cylindric branches
//! (the `AxiSymmetric` weights of `LocalMatrixVec`, `LocalMatrixScalar`).
//!
//! Ported: Cartesian coordinates, `KE Model = standard` and `v2-f`, the
//! p-element bubbles `_Init0` adds without stabilization (condensed with
//! `CondensateP`, or in a transient run by `Default1stOrderTime`'s `Nb`
//! path with the bubble history), nodal elements, `Noslip Wall BC` and
//! `Epsilon Wall BC` and KESolver's `Wall Law` (`KEWall`, Walls.F90).
//! Refused: `Legacy Assembly`, the SUPG path (`Stabilize` / `Stabilization
//! Method = Stabilized`) and the scalar fallback (`LocalMatrixScalar`:
//! non-Cartesian coordinates, a `Compressibility Model`, `KE Model = rng`).
//!
//! `SSTKomega` (SSTKomega.F90, `Procedure = "SSTKomega" "SSTKomega"`):
//! Cartesian coordinates, the p-element bubbles of `SSTKOmega_Init0`
//! (condensed as KESolver's) or its SUPG path, and the `Wall Law` boundary
//! (`KomegaWallLaw`: `KEWall`'s K and omega as Dirichlet values).
//! Refused: `Legacy Assembly`, the scalar fallback (`LocalMatrixScalar`:
//! non-Cartesian coordinates, a `Compressibility Model`), the axisymmetric
//! weights of `LocalMatrixVec`, and `OmegaWall` (`Omega Wall BC`, `Noslip
//! Wall BC`).
//!
//! `KOmega` (Komega.F90, `Procedure = "Komega" "KOmega"`): Cartesian
//! coordinates, the p-element bubbles of `KOmega_Init0` (condensed as
//! KESolver's) or its SUPG path, and `OmegaWall` (`Omega Wall BC`, `Noslip
//! Wall BC`). Refused: `Legacy Assembly` and the axisymmetric and
//! cylindric branches (the `AxiSymmetric` weights of `LocalMatrixVec`,
//! `LocalMatrixScalar`).

use std::collections::BTreeMap;

use elmer_core::{ElemId, ElementBasis, LocalSystem, ParamMap, Params, QuadPoint, Quadrature, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::condense::{condensate_p, condensate_p_transient};
use elmer_fe::ElementInfoVec;
use crate::turbulence::{
    ke_bulk_local_vec, ko_bulk_local_vec, sa_bulk_local_vec, sst_bulk_local_vec, v2f_bulk_local_vec, KeBulkInput,
    KoBulkInput, SaBulkInput, SstBulkInput, V2fBulkInput,
};

/// `Procedure = "KESolver" "KESolver"`.
pub const KE_PROCEDURE: (&str, &str) = ("KESolver", "KESolver");
/// `Procedure = "V2FSolver" "V2F_LDM"`.
pub const V2F_PROCEDURE: (&str, &str) = ("V2FSolver", "V2F_LDM");
/// `Procedure = "Spalart-Allmaras" "SpalartAllmaras"`.
pub const SA_PROCEDURE: (&str, &str) = ("Spalart-Allmaras", "SpalartAllmaras");
/// `Procedure = "SSTKomega" "SSTKomega"`.
pub const SST_PROCEDURE: (&str, &str) = ("SSTKomega", "SSTKomega");
/// `Procedure = "Komega" "KOmega"`.
pub const KO_PROCEDURE: (&str, &str) = ("Komega", "KOmega");

fn unsupported(caller: &str, what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{caller}: {what}"))
}

fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key).unwrap_or(false)
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `GetStabilizeFlag`: `Stabilize`, overridden by `Stabilization Method`.
fn stabilize_flag(p: &ParamMap) -> bool {
    let mut s = flag(p, "stabilize");
    if let Some(m) = p.string("stabilization method") {
        match elmer_core::normalize_key(m).as_str() {
            "stabilized" => s = true,
            "bubbles" | "none" => s = false,
            _ => {}
        }
    }
    s
}

/// `KESolver_Init0` / `V2F_LDM_Init0`: without an `Element`, `n:1` for
/// SUPG, else the p bubble element (`Serendipity P Elements` picks the
/// quadrilateral and brick bubble counts) with its bubbles condensed.
fn init0(p: &mut ParamMap, serendipity: bool) {
    if flag(p, "legacy assembly") || p.get("element").is_some() {
        return;
    }
    if stabilize_flag(p) {
        add_new(p, "Element", Value::Str("n:1".into()));
    } else {
        let e = if serendipity {
            "p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:4 -prism b:4 -pyramid b:4"
        } else {
            "p:1 -tri b:1 -tetra b:1 -quad b:4 -brick b:8 -prism b:4 -pyramid b:4"
        };
        p.insert("Element", Value::Str(e.into()));
        add_new(p, "Bubbles in Global System", Value::Logical(false));
    }
}

/// The bubble part of `KESolver_Init` / `V2F_LDM_Init`: a `b:` element
/// condenses its bubbles unless told otherwise, and a transient run with
/// condensed (or legacy) bubbles takes two nonlinear iterations.
fn init_bubbles(p: &mut ParamMap, transient: bool, legacy_bubbles: bool) {
    let pbubble = p.string("element").is_some_and(|e| e.contains("b:"));
    let two = |p: &mut ParamMap| {
        add_new(p, "Nonlinear System Min Iterations", Value::Integer(vec![2]));
        add_new(p, "Nonlinear System Max Iterations", Value::Integer(vec![2]));
    };
    if pbubble {
        add_new(p, "Bubbles in Global System", Value::Logical(false));
        if transient && !flag(p, "bubbles in global system") {
            two(p);
        }
    } else if transient && legacy_bubbles {
        two(p);
    }
}

/// `KESolver_Init0` and `KESolver_Init` (KESolver.F90): the element, the
/// `K-eps[Kinetic Energy:1 Kinetic Dissipation:1]` variable and the
/// bubble keywords. Call before the variables and dofs are set up.
pub fn ke_solver_defaults(p: &mut ParamMap, serendipity: bool, transient: bool) {
    if flag(p, "legacy assembly") {
        return;
    }
    init0(p, serendipity);
    let var = p.string("variable").unwrap_or("K-eps").to_string();
    if !var.contains('[') {
        p.insert("Variable", Value::Str(format!("{var}[Kinetic Energy:1 Kinetic Dissipation:1]")));
    }
    // `Bubbles`, else `Stabilization method == bubbles`, else true.
    let legacy = match p.logical("bubbles") {
        Some(b) => b,
        None => p.string("stabilization method").is_none_or(|m| elmer_core::normalize_key(m) == "bubbles"),
    };
    init_bubbles(p, transient, legacy);
}

/// `V2F_LDM_Init0` and `V2F_LDM_Init` (V2FSolver.F90): the element and the
/// bubble keywords.
pub fn v2f_solver_defaults(p: &mut ParamMap, serendipity: bool, transient: bool) {
    if flag(p, "legacy assembly") {
        return;
    }
    init0(p, serendipity);
    let legacy = p.logical("bubbles").unwrap_or(true);
    init_bubbles(p, transient, legacy);
}

/// `SpalartAllmaras_Init0` and `SpalartAllmaras_Init` (Spalart-Allmaras.F90):
/// the element (`n:1` for SUPG, else the p bubble element) and the bubble
/// keywords: a `b:` element condenses its bubbles unless told otherwise,
/// and in a transient run then takes at least two nonlinear iterations.
pub fn sa_solver_defaults(p: &mut ParamMap, serendipity: bool, transient: bool) {
    if flag(p, "legacy assembly") {
        return;
    }
    init0(p, serendipity);
    init_bubbles(p, transient, false);
}

/// `SSTKOmega_Init0` and `SSTKOmega_Init` (SSTKomega.F90): as
/// SpalartAllmaras's, the element (`n:1` for SUPG, else the p bubble
/// element) and the bubble keywords.
pub fn sst_solver_defaults(p: &mut ParamMap, serendipity: bool, transient: bool) {
    sa_solver_defaults(p, serendipity, transient);
}

/// `KOmega_Init0` and `KOmega_Init` (Komega.F90:885-976): as
/// SpalartAllmaras's, the element (`n:1` for SUPG, else the p bubble
/// element) and the bubble keywords. `Bubbles = True` is only warned about
/// there.
pub fn ko_solver_defaults(p: &mut ParamMap, serendipity: bool, transient: bool) {
    sa_solver_defaults(p, serendipity, transient);
}

pub fn ko_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KoSolver::default()))
}

pub fn sst_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(SstSolver::default()))
}

pub fn sa_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(SaSolver::default()))
}

pub fn ke_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(KeSolver::default()))
}

pub fn v2f_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(V2fSolver::default()))
}

/// One element's integration rule as a [`Quadrature`].
struct FixedRule(Vec<QuadPoint>);

impl Quadrature for FixedRule {
    fn gauss_points(&self, _: elmer_core::ElementType, _: Option<usize>) -> Vec<QuadPoint> {
        self.0.clone()
    }
}

/// `ElementInfoVec`'s basis and `GaussPointsAdapt`'s rule of a bulk
/// element, `GetElementNOFDOFs` and `GetElementNOFBDOFs`.
struct BulkFe {
    basis: Box<dyn ElementBasis + Send + Sync>,
    rule: Vec<QuadPoint>,
    nd: usize,
    nb: usize,
}

fn bulk_fe(ctx: &SolverCtx<'_>, caller: &str, e: ElemId) -> Result<BulkFe, SolverError> {
    let el = ctx.mesh.element(e);
    let Some(d) = ctx.solver_dofs() else {
        let n = el.nodes.len();
        return Ok(BulkFe {
            basis: Box::new(ElementInfoVec { cdim: ctx.mesh.dim() }),
            rule: elmer_fe::ElmerQuadrature.gauss_points(el.etype, None),
            nd: n,
            nb: 0,
        });
    };
    if d.dg_layout().is_some() {
        return Err(unsupported(caller, "a discontinuous Galerkin layout"));
    }
    if d.element_nodes(e) != el.nodes {
        return Err(unsupported(caller, "a p element whose basis reorders its nodes"));
    }
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    if slots.len() != el.nodes.len() {
        return Err(unsupported(caller, "p elements beyond p:1 (edge or face dofs)"));
    }
    Ok(BulkFe {
        basis: d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfoVec", m))?,
        rule: d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?,
        nd: slots.len(),
        nb: d.local_bubbles(e),
    })
}

/// `GetScalarLocalSolution(x, name, UElement)` at the element's nodes: zero
/// for a missing variable and at nodes outside its permutation.
fn local_solution(ctx: &SolverCtx<'_>, name: &str, nodes: &[u32]) -> Vec<f64> {
    let Some(v) = ctx.component(name) else {
        return vec![0.0; nodes.len()];
    };
    nodes
        .iter()
        .map(|&k| {
            let slot = match v.perm {
                Some(p) => p.get(k as usize).copied().unwrap_or(NO_DOF),
                None => k,
            };
            if slot == NO_DOF {
                0.0
            } else {
                v.get(slot as usize)
            }
        })
        .collect()
}

fn velocity_at(ctx: &SolverCtx<'_>, nodes: &[u32], dim: usize) -> Vec<[f64; 3]> {
    let mut v = vec![[0.0; 3]; nodes.len()];
    for i in 0..dim {
        for (x, y) in v.iter_mut().zip(local_solution(ctx, &format!("velocity {}", i + 1), nodes)) {
            x[i] = y;
        }
    }
    v
}

fn opt_nodal(ctx: &SolverCtx<'_>, m: Option<&ParamMap>, key: &str, e: ElemId) -> Result<Option<Vec<f64>>, SolverError> {
    match m {
        Some(m) => ctx.real_at_nodes(m, key, e),
        None => Ok(None),
    }
}

fn creal(ctx: &SolverCtx<'_>, m: Option<&ParamMap>, key: &str) -> Result<Option<f64>, SolverError> {
    match m {
        Some(m) => ctx.creal(m, key),
        None => Ok(None),
    }
}

/// `KE Model` of a material (lower case), `standard` when missing.
fn ke_model(m: Option<&ParamMap>) -> String {
    m.and_then(|m| m.string("ke model")).map_or_else(|| "standard".into(), elmer_core::normalize_key)
}

/// `Legacy Assembly` and the coordinate system: the drivers port the
/// Cartesian `LocalMatrixVec` only.
fn check_cartesian(ctx: &SolverCtx<'_>, caller: &str) -> Result<(), SolverError> {
    if flag(ctx.params(), "legacy assembly") {
        return Err(unsupported(caller, "Legacy Assembly (the legacy solver is not ported)"));
    }
    if let Some(c) = ctx.simulation_params().string("coordinate system") {
        if !elmer_core::normalize_key(c).starts_with("cartesian") {
            return Err(unsupported(caller, format!("Coordinate System = {c} (LocalMatrixScalar / axisymmetric weights)")));
        }
    }
    Ok(())
}

/// The checks the drivers make before assembling: the coordinate system,
/// `Legacy Assembly`, SUPG.
fn check_common(ctx: &SolverCtx<'_>, caller: &str) -> Result<(), SolverError> {
    check_cartesian(ctx, caller)?;
    if stabilize_flag(ctx.params()) {
        return Err(unsupported(caller, "SUPG stabilization (Stabilize / Stabilization Method = Stabilized)"));
    }
    Ok(())
}

/// The condensed bubbles of a transient run: `BubbleValues`,
/// `BubblePrevValues` and the timestep they were shifted at
/// (`DefaultBubbleHistoryUpdate`).
#[derive(Default)]
struct BubbleHistory {
    cur: BTreeMap<u32, Vec<f64>>,
    prev: BTreeMap<u32, Vec<f64>>,
    step: Option<i64>,
}

impl BubbleHistory {
    /// `DefaultBubbleHistoryUpdate`: once per timestep the last bubbles
    /// become the previous ones.
    fn update(&mut self, ctx: &SolverCtx<'_>) {
        let step = ctx.scalar("timestep").map_or(-1, |t| t.round() as i64);
        if self.step != Some(step) {
            self.prev = self.cur.clone();
            self.step = Some(step);
        }
    }
}

/// `Default1stOrderTimeBubble`: a condensed bubble's history is BDF(1).
fn check_bubble_time_integration(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let method = ctx
        .params()
        .string("timestepping method")
        .or_else(|| ctx.simulation_params().string("timestepping method"))
        .map(elmer_core::normalize_key);
    let order = ctx
        .params()
        .integer("bdf order")
        .or_else(|| ctx.simulation_params().integer("bdf order"))
        .unwrap_or(1);
    if order != 1 || !method.as_deref().is_none_or(|m| m == "implicit euler" || m == "bdf") {
        return Err(SolverError::fatal(
            "Default1stOrderTime",
            "a locally condensed bubble only supports Implicit Euler / BDF order 1",
        ));
    }
    Ok(())
}

/// The time discretization and p-bubble condensation of `LocalMatrixVec`
/// (`nb > 0`: `Default1stOrderTime(.., Nb=nb)` in a transient run, else
/// `CondensateP(fields*nd, fields*nb)`), then `DefaultUpdateEquations`;
/// `fields` unknowns per basis function.
#[allow(clippy::too_many_arguments)]
fn finish_element(
    ctx: &mut SolverCtx<'_>,
    caller: &str,
    local: &mut LocalSystem,
    e: ElemId,
    nd: usize,
    nb: usize,
    fields: usize,
    dt: f64,
    transient: bool,
    bubbles: &mut BubbleHistory,
) -> Result<(), SolverError> {
    if nb > 0 && transient {
        check_bubble_time_integration(ctx)?;
        let mut dofs = Vec::new();
        ctx.element_dofs(e, &mut dofs);
        let var = ctx.primary().ok_or_else(|| SolverError::fatal(caller, "the solver variable is missing"))?;
        let name = var.name.to_string();
        let x: Vec<f64> = dofs.iter().map(|&d| var.values[d as usize]).collect();
        let prev = ctx
            .sim
            .vars
            .get(&name)
            .and_then(|v| v.prev_values.first())
            .ok_or_else(|| SolverError::fatal(caller, "transient run without a previous timestep"))?;
        let xprev: Vec<f64> = dofs.iter().map(|&d| prev[d as usize]).collect();
        let zero = vec![0.0; fields * nb];
        let bprev = bubbles.prev.get(&e.0).unwrap_or(&zero);
        let cur = condensate_p_transient(local, fields * nd, fields * nb, dt, &xprev, &x, bprev)?;
        bubbles.cur.insert(e.0, cur);
    } else {
        if transient {
            ctx.default_first_order_time(local, e, dt)?;
        }
        condensate_p(local, fields * nd, fields * nb)?;
    }
    ctx.default_update(local, e)
}

/// `Noslip wall BC`: `ListAddConstReal(BC, name, 0)` for each name.
fn noslip_zero(ctx: &mut SolverCtx<'_>, names: &[&str]) {
    for bc in ctx.sim.model.boundary_conditions.iter_mut() {
        if flag(bc, "noslip wall bc") {
            for key in names {
                bc.insert(key, Value::real(0.0));
            }
        }
    }
}

fn nonlinear_iterations(ctx: &SolverCtx<'_>) -> i32 {
    ctx.params().integer("nonlinear system max iterations").unwrap_or(1)
}

/// `GetParentMatProp(key, Element)`: `key` of the first parent's material
/// that has it, at the boundary element's nodes; zero without one.
fn parent_mat_prop(ctx: &SolverCtx<'_>, e: ElemId, key: &str) -> Result<Vec<f64>, SolverError> {
    let el = ctx.mesh.element(e);
    let n = el.nodes.len();
    for parent in el.parents.into_iter().flatten() {
        if let Some(m) = ctx.body_params(parent).and_then(|b| b.material) {
            if m.get(key).is_some() {
                return Ok(ctx.real_at_nodes(m, key, e)?.unwrap_or_else(|| vec![0.0; n]));
            }
        }
    }
    Ok(vec![0.0; n])
}

/// A boundary element's nodes, its basis, its rule, the parent's basis and
/// `GetElementNOFDOFs(Parent)`.
type WallFe = (Vec<u32>, Box<dyn ElementBasis>, Vec<QuadPoint>, Box<dyn ElementBasis>, usize);

/// `KESolver`.
pub struct KeSolver {
    local: LocalSystem,
    /// The SAVEd `NodalDensity`, `NodalViscosity` and `NodalCmu` of the
    /// positivity clip.
    nodal: Vec<[f64; 3]>,
    bubbles: BubbleHistory,
}

impl Default for KeSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), nodal: Vec::new(), bubbles: BubbleHistory::default() }
    }
}

const KE: &str = "KESolver";
const V2F: &str = "V2F_LDM";

impl KeSolver {
    /// `KESolver`'s refusals of the scalar fallback (`UseScalarFallback`)
    /// and of the wall law.
    fn check(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
        check_common(ctx, KE)?;
        let m = &ctx.sim.model;
        if m.materials.iter().any(|p| p.get("compressibility model").is_some()) {
            return Err(unsupported(KE, "a Compressibility Model (LocalMatrixScalar)"));
        }
        for p in &m.materials {
            let model = ke_model(Some(p));
            if model != "standard" && model != "v2-f" {
                return Err(unsupported(KE, format!("KE Model = {model} (LocalMatrixScalar)")));
            }
        }
        Ok(())
    }

    fn assemble_bulk(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<f64, SolverError> {
        let dim = ctx.mesh.dim();
        let n_nodes = ctx.mesh.n_nodes();
        if self.nodal.len() != n_nodes {
            self.nodal = vec![[0.0; 3]; n_nodes];
        }
        let mut clip = 1.0e-6;
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut dofs = Vec::new();
        for e in elems {
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                return Err(SolverError::fatal(KE, format!("active element {} has nodes outside the system", e.0)));
            }
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let fe = bulk_fe(ctx, KE, e)?;
            let mat = ctx.body_params(e).and_then(|b| b.material);
            let v2f = ke_model(mat) == "v2-f";
            let at = |key: &str| opt_nodal(ctx, mat, key, e);
            let (density, viscosity) = (at("density")?, at("viscosity")?);
            let (sigma_k, sigma_e, cmu) = (at("ke sigmak")?, at("ke sigmae")?, at("ke cmu")?);
            let (c1, c2) = (at("ke c1")?, at("ke c2")?);
            let ct = if v2f { at("v2-f ct")? } else { None };
            let cp = if v2f { creal(ctx, mat, "v2-f cp")?.unwrap_or(0.05) } else { 0.05 };
            let velocity = velocity_at(ctx, &nodes, dim);
            let k = local_solution(ctx, "kinetic energy", &nodes);
            let eps = local_solution(ctx, "kinetic dissipation", &nodes);
            let pressure = local_solution(ctx, "pressure", &nodes);
            let v2 = if v2f { local_solution(ctx, "v2", &nodes) } else { Vec::new() };
            let inp = KeBulkInput {
                dim,
                nd: fe.nd,
                nb: fe.nb,
                v2f,
                want_mass: transient,
                velocity: &velocity,
                kinetic_energy: &k,
                dissipation: &eps,
                pressure: &pressure,
                v2: &v2,
                density: density.as_deref(),
                viscosity: viscosity.as_deref(),
                sigma_k: sigma_k.as_deref(),
                sigma_e: sigma_e.as_deref(),
                cmu: cmu.as_deref(),
                c1: c1.as_deref(),
                c2: c2.as_deref(),
                ct: ct.as_deref(),
                cp,
                specific_heat_ratio: creal(ctx, mat, "specific heat ratio")?.unwrap_or(0.0),
                reference_pressure: creal(ctx, mat, "reference pressure")?.unwrap_or(0.0),
            };
            ke_bulk_local_vec(&*fe.basis, &FixedRule(fe.rule), el.etype, &xyz, &inp, &mut self.local)?;

            // RecordNodalMatProps: `KE Clip`, and the nodal Density,
            // Viscosity and Cmu of the clip, the last element's at a node.
            clip = creal(ctx, mat, "ke clip")?.unwrap_or(1.0e-6);
            let n = nodes.len();
            let density = density.unwrap_or_else(|| vec![0.0; n]);
            let viscosity = viscosity.unwrap_or_else(|| vec![0.0; n]);
            let cmu = match creal(ctx, mat, "ke cmu")? {
                Some(c) => c,
                None => match ke_model(mat).as_str() {
                    "v2-f" => 0.22,
                    "rng" => 0.0845,
                    _ => 0.09,
                },
            };
            for (j, &node) in nodes.iter().enumerate() {
                self.nodal[node as usize] = [density[j], viscosity[j], cmu];
            }
            finish_element(ctx, KE, &mut self.local, e, fe.nd, fe.nb, 2, dt, transient, &mut self.bubbles)?;
        }
        Ok(clip)
    }

    /// The `Epsilon Wall BC` / `Noslip Wall BC` rows: the epsilon row of
    /// each node of such a boundary is zeroed (`ZeroRow`, its RHS too).
    fn zero_wall_rows(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let any = ctx
            .sim
            .model
            .boundary_conditions
            .iter()
            .any(|b| flag(b, "epsilon wall bc") || flag(b, "noslip wall bc"));
        if !any {
            return Ok(());
        }
        let perm: Option<Vec<u32>> = ctx.primary().and_then(|v| v.perm.map(|p| p.to_vec()));
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut rows = Vec::new();
        for e in bnd {
            let Some(bc) = ctx.bc_params(e) else { continue };
            if !(flag(bc, "epsilon wall bc") || flag(bc, "noslip wall bc")) {
                continue;
            }
            for &node in ctx.mesh.element(e).nodes {
                let k = match &perm {
                    Some(p) => p.get(node as usize).copied().unwrap_or(NO_DOF),
                    None => node,
                };
                if k != NO_DOF {
                    rows.push(2 * k as usize + 1);
                }
            }
        }
        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal("ZeroRow", "no linear system"))?;
        for r in rows {
            let a = &mut sys.matrix;
            for l in a.row_ptr[r]..a.row_ptr[r + 1] {
                a.values[l] = 0.0;
            }
            sys.rhs[r] = 0.0;
        }
        Ok(())
    }

    /// KESolver's `Wall Law` branch: `KEWall` (Walls.F90) at each node of
    /// boundary element `e` from the speed of `Flow Solution` there, the
    /// BC's `Boundary Layer Thickness` and the parent's `Density` and
    /// `Viscosity` (`GetParentMatProp`); K and epsilon fixed to its values
    /// (`UpdateDirichletDof`, in `wall`).
    fn wall_law(ctx: &SolverCtx<'_>, e: ElemId, wall: &mut Vec<(u32, f64)>) -> Result<(), SolverError> {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
        let thickness = ctx.real_at_nodes(bc, "boundary layer thickness", e)?.unwrap_or_else(|| vec![0.0; n]);
        let parent_prop = |key: &str| parent_mat_prop(ctx, e, key);
        let (density, viscosity) = (parent_prop("density")?, parent_prop("viscosity")?);
        // FlowSolution(NSDOFs*FlowPerm(node) - ...): U, V (and W with four
        // dofs), zero outside the flow.
        let flow = ctx.variable("flow solution");
        let kin = ctx.primary().and_then(|v| v.perm.map(|p| p.to_vec()));
        for (j, &node) in el.nodes.iter().enumerate() {
            let mut u = [0.0; 3];
            if let Some(f) = &flow {
                let k = match f.perm {
                    Some(p) => p.get(node as usize).copied().unwrap_or(NO_DOF),
                    None => node,
                };
                if k != NO_DOF {
                    let k = k as usize;
                    match f.dofs {
                        3 => u = [f.values[3 * k], f.values[3 * k + 1], 0.0],
                        4 => u = [f.values[4 * k], f.values[4 * k + 1], f.values[4 * k + 2]],
                        _ => {}
                    }
                }
            }
            let speed = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
            let [tk, teps, _] = crate::walls::kewall(speed, thickness[j], viscosity[j], density[j])
                .map_err(|m| SolverError::fatal("KEWall", m))?;
            let k = match &kin {
                Some(p) => p.get(node as usize).copied().unwrap_or(NO_DOF),
                None => node,
            };
            if k != NO_DOF {
                wall.push((2 * k, tk));
                wall.push((2 * k + 1, teps));
            }
        }
        Ok(())
    }

    /// `EpsilonWall` (KESolver.F90): the weak near-wall epsilon condition of
    /// boundary element `e`, assembled on its parent.
    fn epsilon_wall(&mut self, ctx: &mut SolverCtx<'_>, e: ElemId, dt: f64, transient: bool) -> Result<(), SolverError> {
        const AEPS: f64 = 10.0 * f64::EPSILON;
        let el = ctx.mesh.element(e);
        let Some(parent) = el.parents[0].or(el.parents[1]) else {
            return Ok(());
        };
        let bc = ctx.bc_params(e).expect("boundary_elements filters on BC").clone();
        let relax = ctx.creal(&bc, "epsilon relax")?.unwrap_or(1.0);
        let pel = ctx.mesh.element(parent);
        let pnodes = pel.nodes.to_vec();
        let pxyz: Vec<[f64; 3]> = pnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        // The boundary element's and the parent's basis and the boundary rule
        // (ElementInfo, GaussPoints(Element)), and `np = GetElementNOFDOFs(Parent)`.
        let (bnodes, bbasis, rule, pbasis, np): WallFe = match ctx.solver_dofs() {
            Some(d) => {
                if ![4, 8].contains(&pel.etype.family()) {
                    return Err(unsupported(KE, "EpsilonWall on p elements other than quadrilaterals and bricks"));
                }
                if d.element_nodes(parent) != pnodes {
                    return Err(unsupported(KE, "EpsilonWall on a p element whose basis reorders its nodes"));
                }
                let mut slots = Vec::new();
                d.element_slots(parent, &mut slots);
                (
                    d.element_nodes(e),
                    d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?,
                    d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?,
                    d.element_basis_scalar(parent).map_err(|m| SolverError::fatal("ElementInfo", m))?,
                    slots.len(),
                )
            }
            None => {
                let dim = ctx.mesh.dim();
                (
                    el.nodes.to_vec(),
                    Box::new(elmer_fe::LagrangeBasis::new(dim)),
                    elmer_fe::ElmerQuadrature.gauss_points(el.etype, None),
                    Box::new(elmer_fe::LagrangeBasis::new(dim)),
                    pnodes.len(),
                )
            }
        };
        if np != pnodes.len() {
            return Err(unsupported(KE, "EpsilonWall on a parent with dofs beyond its nodes"));
        }
        let bxyz: Vec<[f64; 3]> = bnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let pmat = ctx.body_params(parent).and_then(|b| b.material);
        let density = opt_nodal(ctx, pmat, "density", parent)?.unwrap_or_else(|| vec![0.0; np]);
        let viscosity = opt_nodal(ctx, pmat, "viscosity", parent)?.unwrap_or_else(|| vec![0.0; np]);
        let mut kvals = local_solution(ctx, "kinetic energy", &pnodes);
        let evals = local_solution(ctx, "kinetic dissipation", &pnodes);
        let pdef = elmer_fe::element_type(pel.etype.0).map_err(|m| SolverError::fatal("GetParentUVW", m.to_string()))?;
        // GetParentUVW: the parent's local coordinates of the boundary nodes.
        let mut lp = Vec::with_capacity(bnodes.len());
        for b in &bnodes {
            let j = pnodes
                .iter()
                .position(|p| p == b)
                .ok_or_else(|| SolverError::fatal("GetParentUVW", "a boundary node is not in the parent"))?;
            lp.push([pdef.node_u[j], pdef.node_v[j], pdef.node_w[j]]);
        }

        let m = 2 * np;
        let mut local = LocalSystem::zeros(m);
        let mut bb = elmer_core::BasisEval::default();
        let mut pb = elmer_core::BasisEval::default();
        let mut kb = elmer_core::BasisEval::default();
        for qp in &rule {
            let [u, v, _] = qp.uvw;
            bbasis.eval(el.etype, &bxyz, qp.uvw, &mut bb).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let s = bb.det_j * qp.weight;
            let normal = elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [u, v])?;
            let mut puvw = [0.0f64; 3];
            for (b, l) in bb.basis.iter().zip(&lp) {
                for a in 0..3 {
                    puvw[a] += b * l[a];
                }
            }
            pbasis.eval(pel.etype, &pxyz, puvw, &mut pb).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let mut kuvw = puvw;
            if kuvw[0].abs() > 0.999 {
                kuvw[0] = -kuvw[0];
            } else if kuvw[1].abs() > 0.999 {
                kuvw[1] = -kuvw[1];
            } else if kuvw[2].abs() > 0.999 {
                kuvw[2] = -kuvw[2];
            }
            pbasis.eval(pel.etype, &pxyz, kuvw, &mut kb).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let basis = &pb.basis[..np];
            let basis_k = &kb.basis[..np];
            let sum = |a: &[f64], b: &[f64]| a.iter().zip(b).fold(0.0, |acc, (x, y)| acc + x * y);
            let rho = sum(basis, &density);
            let mu = sum(basis, &viscosity);
            let ev = sum(basis, &evals);
            let kv = sum(basis_k, &kvals);
            // KVals = SQRT(KVals), kept for the following points.
            for x in kvals.iter_mut() {
                *x = x.sqrt();
            }
            let mut kder = 0.0;
            for i in 0..3 {
                let mut g = 0.0;
                for (d, x) in pb.dbasis_dx[..np].iter().zip(&kvals) {
                    g += d[i] * x;
                }
                kder += g * normal[i];
            }
            for p in 0..np {
                for q in 0..np {
                    local.stiff[(2 * p + 1) * m + 2 * q + 1] += s * basis[q] * basis[p];
                    local.stiff[(2 * p + 1) * m + 2 * q] -=
                        s * relax * 2.0 * mu / rho * (kder * kder) * basis_k[q] / kv.max(AEPS) * basis[p];
                }
                local.force[2 * p + 1] += s * (1.0 - relax) * ev * basis[p];
            }
        }
        if transient {
            local.mass = Some(vec![0.0; m * m]);
            ctx.default_first_order_time(&mut local, parent, dt)?;
        }
        ctx.default_update(&local, parent)
    }

    /// The positivity clip after the solve: K at least `Clip * Kmax`, epsilon
    /// at least `Clip * Emax` (else the viscous-sublayer bound of the node's
    /// material), both at least 1e-10.
    fn clip(&self, ctx: &mut SolverCtx<'_>, clip: f64) -> Result<(), SolverError> {
        let var = ctx.primary_mut().ok_or_else(|| SolverError::fatal(KE, "solver has no variable"))?;
        let perm = var.perm.map(|p| p.to_vec());
        let vals = var.values;
        let kmax = vals.iter().step_by(2).fold(f64::MIN, |a, &b| a.max(b));
        let emax = vals.iter().skip(1).step_by(2).fold(f64::MIN, |a, &b| a.max(b));
        // `nodal` has a slot per mesh node (`assemble_bulk`).
        for (i, &[rho, mu, cmu]) in self.nodal.iter().enumerate() {
            let k = match &perm {
                Some(p) => p.get(i).copied().unwrap_or(NO_DOF),
                None => i as u32,
            };
            if k == NO_DOF {
                continue;
            }
            let k = k as usize;
            let mut kval = vals[2 * k];
            let mut eval = vals[2 * k + 1];
            if kval < clip * kmax {
                kval = clip * kmax;
            }
            if eval < clip * emax {
                eval = (rho * cmu * (kval * kval) / mu).max(clip * emax);
            }
            vals[2 * k] = kval.max(1.0e-10);
            vals[2 * k + 1] = eval.max(1.0e-10);
        }
        Ok(())
    }
}

impl Solver for KeSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Self::check(ctx)?;
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(KE, "the solver variable must have two components (K and epsilon)"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        Self::check(ctx)?;
        if transient {
            self.bubbles.update(ctx);
        }
        noslip_zero(ctx, &["kinetic energy"]);
        for iter in 1..=nonlinear_iterations(ctx) {
            ctx.info(KE, " ", 4);
            ctx.info(KE, " ", 4);
            ctx.info(KE, "-------------------------------------", 4);
            ctx.info(KE, &format!("KEpsilon iteration: {iter}"), 4);
            ctx.info(KE, "-------------------------------------", 4);
            ctx.default_initialize()?;
            let clip = self.assemble_bulk(ctx, dt, transient)?;
            ctx.default_finish_bulk_assembly()?;
            Self::zero_wall_rows(ctx)?;
            let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
            let mut dofs = Vec::new();
            // UpdateDirichletDof of the wall law, before DefaultDirichletBCs.
            let mut wall = Vec::new();
            for e in bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                if flag(bc, "wall law") {
                    Self::wall_law(ctx, e, &mut wall)?;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                if flag(bc, "epsilon wall bc") || flag(bc, "noslip wall bc") {
                    self.epsilon_wall(ctx, e, dt, transient)?;
                }
            }
            ctx.default_dirichlet_after(&wall)?;
            ctx.default_solve()?;
            self.clip(ctx, clip)?;
            if ctx.default_converged() {
                break;
            }
        }
        Ok(())
    }
}

/// `V2F_LDM`.
pub struct V2fSolver {
    local: LocalSystem,
    bubbles: BubbleHistory,
}

impl Default for V2fSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), bubbles: BubbleHistory::default() }
    }
}

impl Solver for V2fSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        check_common(ctx, V2F)?;
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(V2F, "the solver variable must have two components (V2 and F)"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        check_common(ctx, V2F)?;
        if transient {
            self.bubbles.update(ctx);
        }
        noslip_zero(ctx, &["f", "v2"]);
        let dim = ctx.mesh.dim();
        for iter in 1..=nonlinear_iterations(ctx) {
            ctx.info(V2F, " ", 4);
            ctx.info(V2F, " ", 4);
            ctx.info(V2F, "-------------------------------------", 4);
            ctx.info(V2F, &format!("V2-F iteration: {iter}"), 4);
            ctx.info(V2F, "-------------------------------------", 4);
            ctx.default_initialize()?;
            let elems: Vec<ElemId> = ctx.active_elements().collect();
            let mut dofs = Vec::new();
            for e in elems {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    return Err(SolverError::fatal(V2F, format!("active element {} has nodes outside the system", e.0)));
                }
                let el = ctx.mesh.element(e);
                let nodes = el.nodes.to_vec();
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let fe = bulk_fe(ctx, V2F, e)?;
                let mat = ctx.body_params(e).and_then(|b| b.material);
                let at = |key: &str| opt_nodal(ctx, mat, key, e);
                let (density, viscosity, sigma) = (at("density")?, at("viscosity")?, at("v2-f sigma")?);
                let (cmu, c1, c2) = (at("ke cmu")?, at("v2-f c1")?, at("v2-f c2")?);
                let (ct, cl, cnu) = (at("v2-f ct")?, at("v2-f cl")?, at("v2-f cnu")?);
                let velocity = velocity_at(ctx, &nodes, dim);
                let k = local_solution(ctx, "kinetic energy", &nodes);
                let eps = local_solution(ctx, "kinetic dissipation", &nodes);
                let v2 = local_solution(ctx, "v2", &nodes);
                let inp = V2fBulkInput {
                    dim,
                    nd: fe.nd,
                    nb: fe.nb,
                    want_mass: transient,
                    velocity: &velocity,
                    kinetic_energy: &k,
                    dissipation: &eps,
                    v2: &v2,
                    density: density.as_deref(),
                    viscosity: viscosity.as_deref(),
                    sigma: sigma.as_deref(),
                    cmu: cmu.as_deref(),
                    c1: c1.as_deref(),
                    c2: c2.as_deref(),
                    ct: ct.as_deref(),
                    cl: cl.as_deref(),
                    cnu: cnu.as_deref(),
                };
                v2f_bulk_local_vec(&*fe.basis, &FixedRule(fe.rule), el.etype, &xyz, &inp, &mut self.local)?;
                finish_element(ctx, V2F, &mut self.local, e, fe.nd, fe.nb, 2, dt, transient, &mut self.bubbles)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            // V2 positive; F is left alone.
            if let Some(var) = ctx.primary_mut() {
                for x in var.values.iter_mut().step_by(2) {
                    *x = x.max(1.0e-9);
                }
            }
            if ctx.default_converged() {
                break;
            }
        }
        Ok(())
    }
}

/// `SpalartAllmaras` (Spalart-Allmaras.F90).
pub struct SaSolver {
    local: LocalSystem,
    bubbles: BubbleHistory,
}

impl Default for SaSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), bubbles: BubbleHistory::default() }
    }
}

const SA: &str = "SpalartAllmaras";

impl SaSolver {
    /// The bulk elements of one nonlinear iteration: `LocalMatrixVec`, the
    /// time discretization and condensation, `DefaultUpdateEquations`.
    fn assemble_bulk(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let dim = ctx.mesh.dim();
        let stabilize = stabilize_flag(ctx.params());
        // `Element % hK` and `StabilizationMK`, which `MeshStabParams` fills
        // at mesh load (`StabParam`).
        let long_edge = ctx.simulation_params().logical("stabilization use longest element edge").unwrap_or(false);
        let var = ctx.variable_name().unwrap_or_default().to_string();
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut dofs = Vec::new();
        for e in elems {
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                return Err(SolverError::fatal(SA, format!("active element {} has nodes outside the system", e.0)));
            }
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let fe = bulk_fe(ctx, SA, e)?;
            let mat = ctx.body_params(e).and_then(|b| b.material);
            let density = opt_nodal(ctx, mat, "density", e)?;
            let viscosity = opt_nodal(ctx, mat, "viscosity", e)?;
            let velocity = velocity_at(ctx, &nodes, dim);
            let tmu = local_solution(ctx, &var, &nodes);
            let dist = local_solution(ctx, "wall distance", &nodes);
            let supg = if stabilize {
                let (m_k, h_k) =
                    { let st = ctx.stab_element(e, dim); elmer_fe::stab_param(st.etype, &st.xyz, st.cdim, long_edge) }.map_err(|m| SolverError::fatal(SA, m.to_string()))?;
                Some((h_k, m_k))
            } else {
                None
            };
            let inp = SaBulkInput {
                dim,
                nd: fe.nd,
                nb: fe.nb,
                want_mass: transient,
                velocity: &velocity,
                turbulent_viscosity: &tmu,
                wall_distance: &dist,
                density: density.as_deref(),
                viscosity: viscosity.as_deref(),
                supg,
            };
            sa_bulk_local_vec(&*fe.basis, &FixedRule(fe.rule), el.etype, &xyz, &inp, &mut self.local)?;
            finish_element(ctx, SA, &mut self.local, e, fe.nd, fe.nb, 1, dt, transient, &mut self.bubbles)?;
        }
        Ok(())
    }
}

impl Solver for SaSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        check_cartesian(ctx, SA)?;
        if ctx.primary().map(|v| v.dofs) != Some(1) {
            return Err(SolverError::fatal(SA, "the solver variable must be a scalar (the turbulent viscosity)"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        check_cartesian(ctx, SA)?;
        // DefaultBubbleHistoryUpdate(Dofs=1).
        if transient {
            self.bubbles.update(ctx);
        }
        let iters = nonlinear_iterations(ctx);
        noslip_zero(ctx, &["turbulent viscosity"]);
        for iter in 1..=iters {
            ctx.info(SA, " ", 4);
            ctx.info(SA, " ", 4);
            ctx.info(SA, "-------------------------------------", 4);
            ctx.info(SA, &format!("Spalart-Allmaras iteration: {iter}"), 4);
            ctx.info(SA, "-------------------------------------", 4);
            ctx.default_initialize()?;
            self.assemble_bulk(ctx, dt, transient)?;
            // DefaultFinishAssembly, DefaultDirichletBCs.
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            // The turbulent viscosity stays positive: every value the
            // permutation reaches.
            if let Some(var) = ctx.primary_mut() {
                for x in var.values.iter_mut() {
                    *x = x.max(1.0e-12);
                }
            }
            if ctx.default_converged() {
                break;
            }
        }
        Ok(())
    }
}

/// `SSTKOmega` (SSTKomega.F90).
pub struct SstSolver {
    local: LocalSystem,
    bubbles: BubbleHistory,
}

impl Default for SstSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), bubbles: BubbleHistory::default() }
    }
}

const SST: &str = "SSTKomega";

impl SstSolver {
    /// `Legacy Assembly`, `UseScalarFallback` (`LocalMatrixScalar`), the
    /// axisymmetric weights and `OmegaWall`, which are not ported.
    fn check(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
        check_cartesian(ctx, SST)?;
        let m = &ctx.sim.model;
        if m.materials.iter().any(|p| p.get("compressibility model").is_some()) {
            return Err(unsupported(SST, "a Compressibility Model (LocalMatrixScalar)"));
        }
        if m.boundary_conditions.iter().any(|b| flag(b, "omega wall bc") || flag(b, "noslip wall bc")) {
            return Err(unsupported(SST, "Omega Wall BC / Noslip Wall BC (OmegaWall)"));
        }
        Ok(())
    }

    /// The bulk elements of one nonlinear iteration: `LocalMatrixVec`, the
    /// time discretization and condensation, `DefaultUpdateEquations`.
    fn assemble_bulk(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let dim = ctx.mesh.dim();
        let stabilize = stabilize_flag(ctx.params());
        // `Element % hK` and `StabilizationMK`, which `MeshStabParams` fills
        // at mesh load (`StabParam`).
        let long_edge = ctx.simulation_params().logical("stabilization use longest element edge").unwrap_or(false);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut dofs = Vec::new();
        for e in elems {
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                return Err(SolverError::fatal(SST, format!("active element {} has nodes outside the system", e.0)));
            }
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let fe = bulk_fe(ctx, SST, e)?;
            let mat = ctx.body_params(e).and_then(|b| b.material);
            let density = opt_nodal(ctx, mat, "density", e)?;
            let viscosity = opt_nodal(ctx, mat, "viscosity", e)?;
            let velocity = velocity_at(ctx, &nodes, dim);
            let k = local_solution(ctx, "kinetic energy", &nodes);
            let omega = local_solution(ctx, "kinetic dissipation", &nodes);
            let dist = local_solution(ctx, "wall distance", &nodes);
            let pressure = local_solution(ctx, "pressure", &nodes);
            let supg = if stabilize {
                let (m_k, h_k) =
                    { let st = ctx.stab_element(e, dim); elmer_fe::stab_param(st.etype, &st.xyz, st.cdim, long_edge) }.map_err(|m| SolverError::fatal(SST, m.to_string()))?;
                Some((h_k, m_k))
            } else {
                None
            };
            let inp = SstBulkInput {
                dim,
                nd: fe.nd,
                nb: fe.nb,
                want_mass: transient,
                velocity: &velocity,
                kinetic_energy: &k,
                dissipation: &omega,
                wall_distance: &dist,
                pressure: &pressure,
                density: density.as_deref(),
                viscosity: viscosity.as_deref(),
                specific_heat_ratio: creal(ctx, mat, "specific heat ratio")?.unwrap_or(0.0),
                reference_pressure: creal(ctx, mat, "reference pressure")?.unwrap_or(0.0),
                supg,
            };
            sst_bulk_local_vec(&*fe.basis, &FixedRule(fe.rule), el.etype, &xyz, &inp, &mut self.local)?;
            finish_element(ctx, SST, &mut self.local, e, fe.nd, fe.nb, 2, dt, transient, &mut self.bubbles)?;
        }
        Ok(())
    }

    /// `KomegaWallLaw`: `KEWall` (Walls.F90) at each node of boundary
    /// element `e` from the speed of `Velocity 1..3` there, the BC's
    /// `Boundary Layer Thickness` and the parent's `Density` and `Viscosity`
    /// (`GetParentMatProp`); K and omega fixed to its values
    /// (`UpdateDirichletDof`, in `wall`). `Surface Roughness` is passed
    /// there but not used.
    fn wall_law(ctx: &SolverCtx<'_>, e: ElemId, wall: &mut Vec<(u32, f64)>) -> Result<(), SolverError> {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
        let density = parent_mat_prop(ctx, e, "density")?;
        let viscosity = parent_mat_prop(ctx, e, "viscosity")?;
        let thickness = ctx.real_at_nodes(bc, "boundary layer thickness", e)?.unwrap_or_else(|| vec![0.0; n]);
        let u = local_solution(ctx, "velocity 1", el.nodes);
        let v = local_solution(ctx, "velocity 2", el.nodes);
        let w = local_solution(ctx, "velocity 3", el.nodes);
        let perm = ctx.primary().and_then(|v| v.perm.map(|p| p.to_vec()));
        for (j, &node) in el.nodes.iter().enumerate() {
            let speed = (u[j] * u[j] + v[j] * v[j] + w[j] * w[j]).sqrt();
            let [tk, _, tomega] = crate::walls::kewall(speed, thickness[j], viscosity[j], density[j])
                .map_err(|m| SolverError::fatal("KEWall", m))?;
            let k = match &perm {
                Some(p) => p.get(node as usize).copied().unwrap_or(NO_DOF),
                None => node,
            };
            if k != NO_DOF {
                wall.push((2 * k, tk));
                wall.push((2 * k + 1, tomega));
            }
        }
        Ok(())
    }
}

impl Solver for SstSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Self::check(ctx)?;
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(SST, "the solver variable must have two components (K and omega)"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        Self::check(ctx)?;
        // DefaultBubbleHistoryUpdate(Dofs=2).
        if transient {
            self.bubbles.update(ctx);
        }
        let iters = nonlinear_iterations(ctx);
        for iter in 1..=iters {
            ctx.info(SST, " ", 4);
            ctx.info(SST, " ", 4);
            ctx.info(SST, "-------------------------------------", 4);
            ctx.info(SST, &format!("SSTKomega iteration: {iter}"), 4);
            ctx.info(SST, "-------------------------------------", 4);
            ctx.default_initialize()?;
            self.assemble_bulk(ctx, dt, transient)?;
            ctx.default_finish_bulk_assembly()?;
            // UpdateDirichletDof of the wall law, before DefaultDirichletBCs.
            let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
            let mut dofs = Vec::new();
            let mut wall = Vec::new();
            for e in bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                if flag(bc, "wall law") {
                    Self::wall_law(ctx, e, &mut wall)?;
                }
            }
            ctx.default_dirichlet_after(&wall)?;
            ctx.default_solve()?;
            // K and omega stay positive: every value the permutation reaches.
            if let Some(var) = ctx.primary_mut() {
                for x in var.values.iter_mut() {
                    *x = x.max(1.0e-12);
                }
            }
            if ctx.default_converged() {
                break;
            }
        }
        Ok(())
    }
}

/// `KOmega` (Komega.F90).
pub struct KoSolver {
    local: LocalSystem,
    bubbles: BubbleHistory,
}

impl Default for KoSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), bubbles: BubbleHistory::default() }
    }
}

const KO: &str = "KOmega";

impl KoSolver {
    /// The bulk elements of one nonlinear iteration (Komega.F90:801-829):
    /// `LocalMatrixVec`, the time discretization and condensation,
    /// `DefaultUpdateEquations`.
    fn assemble_bulk(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let dim = ctx.mesh.dim();
        let stabilize = stabilize_flag(ctx.params());
        let long_edge = ctx.simulation_params().logical("stabilization use longest element edge").unwrap_or(false);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut dofs = Vec::new();
        for e in elems {
            ctx.element_dofs(e, &mut dofs);
            if dofs.contains(&NO_DOF) {
                return Err(SolverError::fatal(KO, format!("active element {} has nodes outside the system", e.0)));
            }
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let fe = bulk_fe(ctx, KO, e)?;
            let mat = ctx.body_params(e).and_then(|b| b.material);
            let density = opt_nodal(ctx, mat, "density", e)?;
            let viscosity = opt_nodal(ctx, mat, "viscosity", e)?;
            let velocity = velocity_at(ctx, &nodes, dim);
            let k = local_solution(ctx, "kinetic energy", &nodes);
            let omega = local_solution(ctx, "kinetic dissipation", &nodes);
            let supg = if stabilize {
                let (m_k, h_k) =
                    { let st = ctx.stab_element(e, dim); elmer_fe::stab_param(st.etype, &st.xyz, st.cdim, long_edge) }.map_err(|m| SolverError::fatal(KO, m.to_string()))?;
                Some((h_k, m_k))
            } else {
                None
            };
            let inp = KoBulkInput {
                dim,
                nd: fe.nd,
                nb: fe.nb,
                want_mass: transient,
                velocity: &velocity,
                kinetic_energy: &k,
                dissipation: &omega,
                density: density.as_deref(),
                viscosity: viscosity.as_deref(),
                supg,
            };
            ko_bulk_local_vec(&*fe.basis, &FixedRule(fe.rule), el.etype, &xyz, &inp, &mut self.local)?;
            finish_element(ctx, KO, &mut self.local, e, fe.nd, fe.nb, 2, dt, transient, &mut self.bubbles)?;
        }
        Ok(())
    }

    /// `OmegaWall` (Komega.F90:677-711): at each node of the parent (the
    /// left one, else the right) of boundary element `e` off the boundary,
    /// omega is fixed to `6 mu / rho / 0.075 / d2` (`UpdateDirichletDof`,
    /// in `wall`), `d2` the least squared distance to the boundary
    /// element's nodes (skipped below `AEPS`), `mu` and `rho` the parent
    /// material's `Viscosity` and `Density` at that node.
    fn omega_wall(ctx: &SolverCtx<'_>, e: ElemId, wall: &mut Vec<(u32, f64)>) -> Result<(), SolverError> {
        const AEPS: f64 = 10.0 * f64::EPSILON;
        let el = ctx.mesh.element(e);
        let Some(parent) = el.parents[0].or(el.parents[1]) else { return Ok(()) };
        let pnodes = ctx.mesh.element(parent).nodes.to_vec();
        let mat = ctx.body_params(parent).and_then(|b| b.material);
        let np = pnodes.len();
        let rho = opt_nodal(ctx, mat, "density", parent)?.unwrap_or_else(|| vec![0.0; np]);
        let mu = opt_nodal(ctx, mat, "viscosity", parent)?.unwrap_or_else(|| vec![0.0; np]);
        let x0: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let perm = ctx.primary().and_then(|v| v.perm.map(|p| p.to_vec()));
        for (i, &j) in pnodes.iter().enumerate() {
            if el.nodes.contains(&j) {
                continue;
            }
            let [x, y, z] = ctx.mesh.coord(j);
            let dist = x0
                .iter()
                .map(|c| (x - c[0]).powi(2) + (y - c[1]).powi(2) + (z - c[2]).powi(2))
                .fold(f64::INFINITY, f64::min);
            if dist < AEPS {
                continue;
            }
            let omega_wall = 6.0 * mu[i] / rho[i] / 0.075 / dist;
            let k = match &perm {
                Some(p) => p.get(j as usize).copied().unwrap_or(NO_DOF),
                None => j,
            };
            if k == NO_DOF {
                return Err(unsupported(KO, format!("OmegaWall at node {j} outside the solver's permutation")));
            }
            wall.push((2 * k + 1, omega_wall));
        }
        Ok(())
    }
}

impl Solver for KoSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        check_cartesian(ctx, KO)?;
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(KO, "the solver variable must have two components (K and omega)"));
        }
        Ok(())
    }

    /// Komega.F90:731-878, Cartesian coordinates (`LocalMatrixVec`).
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        check_cartesian(ctx, KO)?;
        if ctx.primary().is_none_or(|v| v.perm.is_some_and(|p| p.iter().all(|&k| k == NO_DOF))) {
            return Ok(());
        }
        // DefaultBubbleHistoryUpdate(Dofs=2).
        if transient {
            self.bubbles.update(ctx);
        }
        let iters = nonlinear_iterations(ctx);
        noslip_zero(ctx, &["kinetic energy"]);
        for iter in 1..=iters {
            ctx.info(KO, " ", 4);
            ctx.info(KO, " ", 4);
            ctx.info(KO, "-------------------------------------", 4);
            ctx.info(KO, &format!("Komega iteration: {iter}"), 4);
            ctx.info(KO, "-------------------------------------", 4);
            ctx.default_initialize()?;
            self.assemble_bulk(ctx, dt, transient)?;
            ctx.default_finish_bulk_assembly()?;
            // OmegaWall's UpdateDirichletDof, before DefaultDirichletBCs.
            let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
            let mut dofs = Vec::new();
            let mut wall = Vec::new();
            for e in bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                if flag(bc, "omega wall bc") || flag(bc, "noslip wall bc") {
                    Self::omega_wall(ctx, e, &mut wall)?;
                }
            }
            ctx.default_dirichlet_after(&wall)?;
            ctx.default_solve()?;
            // K and omega stay positive: every value the permutation reaches.
            if let Some(var) = ctx.primary_mut() {
                for x in var.values.iter_mut() {
                    *x = x.max(1.0e-12);
                }
            }
            if ctx.default_converged() {
                break;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sa_defaults_pick_supg_or_the_condensed_bubble() {
        // Stabilize: the equal-order nodal element, no bubble keywords.
        let mut p = ParamMap::new();
        p.insert("Stabilize", Value::Logical(true));
        sa_solver_defaults(&mut p, true, true);
        assert_eq!(p.string("element"), Some("n:1"));
        assert_eq!(p.get("bubbles in global system"), None);
        assert_eq!(p.integer("nonlinear system min iterations"), None);

        // Neither: the serendipity bubble element, condensed.
        let mut p = ParamMap::new();
        sa_solver_defaults(&mut p, true, false);
        assert_eq!(p.string("element"), Some("p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:4 -prism b:4 -pyramid b:4"));
        assert_eq!(p.logical("bubbles in global system"), Some(false));
        assert_eq!(p.integer("nonlinear system max iterations"), None);

        // A given bubble element in a transient run: two iterations at
        // least, an explicit maximum kept.
        let mut p = ParamMap::new();
        p.insert("Element", Value::Str("p:1 b:3".into()));
        p.insert("Nonlinear System Max Iterations", Value::Integer(vec![5]));
        sa_solver_defaults(&mut p, true, true);
        assert_eq!(p.string("element"), Some("p:1 b:3"));
        assert_eq!(p.logical("bubbles in global system"), Some(false));
        assert_eq!(p.integer("nonlinear system min iterations"), Some(2));
        assert_eq!(p.integer("nonlinear system max iterations"), Some(5));

        // Legacy Assembly: untouched.
        let mut p = ParamMap::new();
        p.insert("Legacy Assembly", Value::Logical(true));
        sa_solver_defaults(&mut p, true, true);
        assert_eq!(p.get("element"), None);
    }

    #[test]
    fn ke_defaults_add_the_bubble_element_and_variable() {
        let mut p = ParamMap::new();
        p.insert("Stabilization Method", Value::Str("Bubbles".into()));
        ke_solver_defaults(&mut p, true, false);
        assert_eq!(p.string("element"), Some("p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:4 -prism b:4 -pyramid b:4"));
        assert_eq!(p.logical("bubbles in global system"), Some(false));
        assert_eq!(p.string("variable"), Some("K-eps[Kinetic Energy:1 Kinetic Dissipation:1]"));
        assert_eq!(p.integer("nonlinear system max iterations"), None);

        let mut p = ParamMap::new();
        p.insert("Variable", Value::Str("KEpsilon[Kinetic Energy:1 Kinetic Dissipation:1]".into()));
        p.insert("Nonlinear System Max Iterations", Value::Integer(vec![5]));
        ke_solver_defaults(&mut p, false, true);
        assert_eq!(p.string("element"), Some("p:1 -tri b:1 -tetra b:1 -quad b:4 -brick b:8 -prism b:4 -pyramid b:4"));
        assert_eq!(p.string("variable"), Some("KEpsilon[Kinetic Energy:1 Kinetic Dissipation:1]"));
        assert_eq!(p.integer("nonlinear system min iterations"), Some(2));
        assert_eq!(p.integer("nonlinear system max iterations"), Some(5));
    }

    #[test]
    fn v2f_defaults_keep_a_given_element() {
        let mut p = ParamMap::new();
        p.insert("Element", Value::Str("p:1 b:3".into()));
        p.insert("Bubbles in Global System", Value::Logical(true));
        v2f_solver_defaults(&mut p, true, true);
        assert_eq!(p.string("element"), Some("p:1 b:3"));
        assert_eq!(p.integer("nonlinear system min iterations"), None);

        let mut p = ParamMap::new();
        p.insert("Stabilize", Value::Logical(true));
        v2f_solver_defaults(&mut p, true, false);
        assert_eq!(p.string("element"), Some("n:1"));
        assert_eq!(p.get("bubbles in global system"), None);
    }
}
