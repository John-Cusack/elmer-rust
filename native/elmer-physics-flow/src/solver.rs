//! `FlowSolver`: the `Procedure = "FlowSolve" "FlowSolver"` solver, driving
//! the element kernels through [`SolverCtx`] the way `FlowSolver`
//! (FlowSolve.F90:117) drives `NavierStokesCompose` and
//! `NavierStokesBoundary`, with its Picard/Newton switching.

use std::sync::OnceLock;

use elmer_core::{ElemId, ElementBasis, LocalSystem, MeshView, ParamMap, Params, Quadrature, Value, NO_DOF};
use elmer_solver::sim::parse_variable_spec;
use elmer_solver::stab::StabOrigin;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::boundary::{element_center, flow_boundary_local, FlowBoundaryInput};
use crate::walls::{navier_stokes_wall_law, WallLawInput};
use crate::bulk::{flow_bulk_local, Discretization, FlowBulkInput, KeViscosity, PowerLaw, PressureDependent, PseudoCompressible, SstViscosity};
use crate::error::FlowError;
use crate::bulk::StabParams;
use crate::cylindric::{
    cylindric_boundary_local, cylindric_bulk_local, ns_condensate, ns_condensate_transient, CylindricBoundaryInput,
    CylindricBulkInput,
};

const CALLER: &str = "FlowSolver";

/// Builds the element basis and quadrature the solver integrates with, in
/// place of the `elmer-fe` defaults ([`elmer_fe::LagrangeBasis`] for the
/// mesh dimension and [`elmer_fe::ElmerQuadrature`]).
pub type FeProvider = fn() -> (Box<dyn ElementBasis + Send>, Box<dyn Quadrature + Send>);

static FE: OnceLock<FeProvider> = OnceLock::new();

/// Installs a basis and quadrature provider for [`factory`]-built solvers.
/// Returns `false` if one is already installed.
pub fn install_fe(provider: FeProvider) -> bool {
    FE.set(provider).is_ok()
}

/// Registers `("FlowSolve", "FlowSolver")` and `("FixTangentVelo", "FixTangentVelo")`.
pub fn register(registry: &mut SolverRegistry) {
    let (lib, entry) = crate::REGISTRY_ENTRY;
    registry.register(lib, entry, factory);
    registry.register("Stokes", "StokesSolver", crate::stokes::factory);
    registry.register("CompressibleNS", "CompressibleNS", crate::compressible_ns::factory);
    registry.register("StreamSolver", "StreamSolver", crate::stream::factory);
    registry.register("FixTangentVelo", "FixTangentVelo", crate::fix_tangent::factory);
    registry.register("AdvectionReaction", "AdvectionReactionSolver", crate::adv_react::factory);
    registry.register("PoissonDG", "PoissonSolver", crate::poisson_dg::factory);
    registry.register("ParStokes", "StokesSolver", crate::parstokes::factory);
    registry.register("FreeSurfaceSolver", "FreeSurfaceSolver", crate::fs_solver::factory);
    registry.register("ReynoldsSolver", "ReynoldsSolver", crate::reynolds::solver_factory);
    registry.register("MagneticSolve", "MagneticSolver", crate::magnetic::factory);
    registry.register("ShallowWaterNS", "ShallowWaterNSSolver", crate::shallow_water::factory);
    registry.register("ReynoldsSolver", "ReynoldsPostprocess", crate::reynolds::post_factory);
    registry.register("RichardsSolver", "RichardsSolver", crate::richards::solver_factory);
    registry.register("RichardsSolver", "RichardsPostprocess", crate::richards::post_factory);
    registry.register("VelocityPrecond", "VelocityPrecond", crate::parstokes::velocity_precond_factory);
    registry.register("PressurePrecond", "PressurePrecond", crate::parstokes::pressure_precond_factory);
    let (lib, entry) = crate::acoustics::PROCEDURE;
    registry.register(lib, entry, crate::acoustics::factory);
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`FlowSolver`]: the
/// installed provider's basis and quadrature, else the `elmer-fe` ones.
pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(match FE.get() {
        Some(provider) => {
            let (basis, quad) = provider();
            FlowSolver::new(basis, quad)
        }
        None => FlowSolver::default(),
    }))
}

impl From<FlowError> for SolverError {
    fn from(e: FlowError) -> Self {
        match e {
            FlowError::Unsupported(_) => SolverError::Unsupported(format!("{CALLER}: {e}")),
            e => SolverError::fatal(CALLER, e.to_string()),
        }
    }
}

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

fn flag(p: Option<&ParamMap>, key: &str) -> bool {
    p.and_then(|p| p.logical(key)).unwrap_or(false)
}

/// The incompressible stabilized P1/P1 solver.
pub struct FlowSolver {
    /// `None` until `init` picks the `elmer-fe` defaults.
    basis: Option<Box<dyn ElementBasis + Send>>,
    quad: Option<Box<dyn Quadrature + Send>>,
    local: LocalSystem,
    /// FlowSolve's `NewtonLinearization` and `RecheckNewton`: initialized
    /// locals, so Fortran keeps them across calls (and, unlike here, across
    /// every FlowSolve instance).
    newton: bool,
    recheck_newton: bool,
    /// FlowSolve's SAVEd `ComputeFree`: free surfaces move from the first
    /// iteration past `Free Surface After Iterations` / `Tolerance` on.
    compute_free: bool,
    /// FlowSolve's SAVEd `PotentialForce`, `PotentialField` and
    /// `PotentialCoefficient`: set from each element's Body Force, kept from
    /// the previous element when its body has none.
    potential: Option<(Vec<f64>, Vec<f64>)>,
    /// FlowSolve's SAVEd `MagneticForce` (FlowSolve.F90:735): `Lorentz
    /// Force` of each element's Body Force, kept from the previous element
    /// when its body has none.
    magnetic: bool,
    /// The per-element bubble history of a transient run with condensed
    /// bubbles (`BubbleValues` / `BubblePrevValues` of the flow variable).
    bubble_history: Option<BubbleHistory>,
    /// `Constant-Viscosity Start`: the `Newtonian Viscosity Condition` of 1
    /// the first call adds (FlowSolve.F90:352-356), removed after the first
    /// solve (:1466-1468). `None` before the first call.
    constant_start: Option<bool>,
}

/// `BubbleHistoryUpdate` (MatrixAssembly.F90:1117-1137): by bulk element,
/// the velocity bubble dofs last recovered (`cur`) and those of the previous
/// timestep (`prev`), empty until an element writes them (zeros), and the
/// timestep `prev` was shifted at.
#[derive(Default)]
struct BubbleHistory {
    cur: Vec<Vec<f64>>,
    prev: Vec<Vec<f64>>,
    timestep: i64,
}

impl Default for FlowSolver {
    /// A solver on the `elmer-fe` basis and Gauss rules.
    fn default() -> Self {
        Self {
            basis: None,
            quad: None,
            local: LocalSystem::zeros(0),
            newton: false,
            recheck_newton: false,
            compute_free: false,
            potential: None,
            magnetic: false,
            bubble_history: None,
            constant_start: None,
        }
    }
}

impl FlowSolver {
    pub fn new(basis: Box<dyn ElementBasis + Send>, quad: Box<dyn Quadrature + Send>) -> Self {
        Self {
            basis: Some(basis),
            quad: Some(quad),
            ..Self::default()
        }
    }
}

/// The `Stabilization Method` FlowSolver resolves (FlowSolve.F90:505-547).
/// Only `stabilized` is ported.
/// `StabilizeFlag` of FlowSolve.F90:509-524.
fn stabilization_method(p: &ParamMap) -> String {
    match p.string("stabilization method") {
        Some(m) => elmer_core::normalize_key(m),
        None if flag(Some(p), "stabilize") => "stabilized".into(),
        None if flag(Some(p), "bubbles") || p.get("element").is_some() => "bubbles".into(),
        None => "stabilized".into(),
    }
}

fn check_stabilization(p: &ParamMap) -> Result<(), SolverError> {
    let method = stabilization_method(p);
    match method.as_str() {
        "stabilized" => {
            if flag(Some(p), "bubbles") {
                return Err(SolverError::fatal(CALLER, "You cant have stabilization and bubbles both!"));
            }
            Ok(())
        }
        // NavierStokesCylindricalCompose's p bubbles; the solver checks the
        // coordinates and the elements.
        "pbubbles" => Ok(()),
        // Legacy bubbles; the solver checks the coordinates and elements.
        "bubbles" => Ok(()),
        // P2/P1 on second-order elements (NavierStokesCompose's P2P1);
        // the solver checks the elements.
        "p2/p1" | "p2p1" => Ok(()),
        "vms" => Err(unsupported(format!("Stabilization Method = {method}"))),
        other => Err(SolverError::fatal(CALLER, format!("Unknown \"stabilization method\": {other}"))),
    }
}

/// Solver-section options this crate does not port. `Adaptive Mesh
/// Refinement` is elmer-run's wrapper around this solver (`RefineMesh` after
/// the solve, with elmer-adaptive's FlowSolve estimators).
fn check_solver_params(p: &ParamMap) -> Result<(), SolverError> {
    check_stabilization(p)?;
    if p.get("solver coordinate system").is_some() {
        return Err(unsupported("Solver Coordinate System"));
    }
    for (key, what) in [
        ("out of plane flow", "out of plane flow"),
        ("nonlinear system linesearch", "nonlinear line search"),
    ] {
        if flag(Some(p), key) {
            return Err(unsupported(what));
        }
    }
    if p.get("implicit friction direction vector").is_some() {
        return Err(unsupported("implicit friction"));
    }
    Ok(())
}

/// `Compressibility Model = Artificial Compressible` (FlowSolve.F90:
/// 722-725): incompressible with `PseudoCompressible`.
fn pseudo_compressible(mat: Option<&ParamMap>) -> bool {
    mat.and_then(|m| m.string("compressibility model"))
        .is_some_and(|c| elmer_core::normalize_key(c) == "artificial compressible")
}

/// Material, body force and equation options this crate does not port.
fn check_body(eq: Option<&ParamMap>, mat: Option<&ParamMap>, bf: Option<&ParamMap>) -> Result<(), SolverError> {
    if let Some(m) = mat {
        if let Some(c) = m.string("compressibility model") {
            let c = elmer_core::normalize_key(c);
            if matches!(
                c.as_str(),
                "perfect gas" | "perfect gas equation 1" | "user defined"
            ) {
                return Err(unsupported(format!("Compressibility Model = {c}")));
            }
        }
        if m.get("viscosity model").is_some() {
            match m.string("viscosity model").map(elmer_core::normalize_key).as_deref() {
                Some("power law") => {}
                Some("ke") | Some("k-epsilon") | Some("spalart-allmaras") | Some("sst k-omega") => {
                    if m.get("viscosity temp exp").is_some() {
                        return Err(unsupported("Viscosity Temp Exp with a turbulence model viscosity"));
                    }
                }
                _ => {
                    return Err(unsupported(
                        "Viscosity Model other than power law, ke, spalart-allmaras and sst k-omega (non-newtonian, other turbulence models or anisotropic viscosity)",
                    ))
                }
            }
        }
    }
    let _ = (eq, bf);
    Ok(())
}

/// FlowSolve.F90:1279-1302: `Alpha`, the `Surface Tension Coefficient`, and
/// `Beta`, zero without a `Temperature` variable, else the coefficient times
/// `1 - Surface Tension Expansion Coefficient * Temperature` (the expansion
/// coefficient alone at a node outside the temperature's perm), or the
/// coefficient when no expansion coefficient is given.
fn surface_tension(ctx: &SolverCtx<'_>, bc: &ParamMap, e: ElemId, n: usize) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let coeff = ctx.real_at_nodes(bc, "surface tension coefficient", e)?;
    let alpha = coeff.clone().unwrap_or_else(|| vec![0.0; n]);
    let Some(temp) = ctx.variable("temperature") else {
        return Ok((alpha, vec![0.0; n]));
    };
    let beta = match ctx.real_at_nodes(bc, "surface tension expansion coefficient", e)? {
        Some(mut b) => {
            for (j, &node) in ctx.mesh.element(e).nodes.iter().enumerate() {
                let k = temp.perm.map_or(node, |p| p[node as usize]);
                if k != NO_DOF {
                    b[j] = 1.0 - b[j] * temp.values[k as usize * temp.dofs];
                }
            }
            let c = coeff.unwrap_or_else(|| vec![0.0; n]);
            b.iter().zip(&c).map(|(b, c)| b * c).collect()
        }
        None => alpha.clone(),
    };
    Ok((alpha, beta))
}

/// FlowSolve.F90:916-932: `Density * (1 - Heat Expansion Coefficient *
/// (T - Reference Temperature))`, `T` the `Temperature` at the nodes when
/// all of them have one, else zero.
fn thermal_density(ctx: &SolverCtx<'_>, mat: Option<&ParamMap>, e: ElemId, n: usize, density: &mut [f64]) -> Result<(), SolverError> {
    let beta = nodal(ctx, mat, "heat expansion coefficient", e, n)?;
    let t0 = nodal(ctx, mat, "reference temperature", e, n)?;
    let mut temp = vec![0.0; n];
    if let Some(v) = ctx.variable("temperature") {
        let nodes = ctx.mesh.element(e).nodes;
        let slot = |k: u32| v.perm.map_or(Some(k), |p| (p[k as usize] != NO_DOF).then(|| p[k as usize]));
        if nodes.iter().all(|&k| slot(k).is_some()) {
            for (t, &k) in temp.iter_mut().zip(nodes) {
                *t = v.values[slot(k).expect("checked") as usize * v.dofs];
            }
        }
    }
    for k in 0..n {
        density[k] *= 1.0 - beta[k] * (temp[k] - t0[k]);
    }
    Ok(())
}

/// FlowSolve.F90:976-1005: the `Boussinesq` body force at each node in the
/// `Temperature` variable's perm, `Gravity * Tdiff` in place of the
/// hydrostatic gravity: `Tdiff = 1 - beta (T - T0)` with `Hydrostatic
/// Pressure`, else `-beta (T - T0)`, the material's `Heat Expansion
/// Coefficient` and `Reference Temperature` (zero when absent). The other
/// nodes keep no gravity. Without a `Temperature` variable the Fortran
/// indexes an unset perm; that is refused.
fn boussinesq(
    ctx: &SolverCtx<'_>,
    mat: Option<&ParamMap>,
    e: ElemId,
    hydrostatic: bool,
    grav: [f64; 3],
    vdim: usize,
    load: &mut [[f64; 4]],
) -> Result<(), SolverError> {
    let n = load.len();
    let beta = nodal(ctx, mat, "heat expansion coefficient", e, n)?;
    let t0 = nodal(ctx, mat, "reference temperature", e, n)?;
    let v = ctx.variable("temperature").ok_or_else(|| unsupported("Boussinesq body force without a Temperature variable"))?;
    let nodes = ctx.mesh.element(e).nodes;
    for (i, l) in load.iter_mut().enumerate() {
        let k = nodes[i] as usize;
        let slot = match v.perm {
            None => Some(k),
            Some(p) => p.get(k).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
        };
        let Some(s) = slot else {
            l[..vdim].fill(0.0);
            continue;
        };
        let tdiff = if hydrostatic {
            let t = 1.0 - beta[i] * (v.values[s * v.dofs] - t0[i]);
            if t <= 0.0 {
                ctx.warn("FlowSolve", "Zero or negative density.");
            }
            t
        } else {
            -beta[i] * (v.values[s * v.dofs] - t0[i])
        };
        for c in 0..vdim {
            l[c] = grav[c] * tdiff;
        }
    }
    Ok(())
}

/// FlowSolve.F90:940-958: with `Porous Media`, `Porous Resistivity` at the
/// nodes: a constant array (one value for every component, else one per
/// component), or `Porous Resistivity 1..dim`.
fn porous_resistivity(
    ctx: &SolverCtx<'_>,
    mat: Option<&ParamMap>,
    e: ElemId,
    n: usize,
    vdim: usize,
) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    let Some(m) = mat.filter(|m| flag(Some(m), "porous media")) else {
        return Ok(None);
    };
    let mut drag = vec![[0.0; 3]; n];
    match m.get("porous resistivity") {
        Some(Value::Real { rows, cols: 1, data }) => {
            for d in drag.iter_mut() {
                for (i, x) in d.iter_mut().enumerate().take(vdim) {
                    *x = if *rows == 1 { data[0] } else if i < *rows { data[i] } else { 0.0 };
                }
            }
        }
        Some(_) => return Err(unsupported("a non-constant Porous Resistivity array")),
        None => {
            for i in 0..vdim {
                let v = nodal(ctx, Some(m), &format!("porous resistivity {}", i + 1), e, n)?;
                for (d, x) in drag.iter_mut().zip(v) {
                    d[i] = x;
                }
            }
        }
    }
    Ok(Some(drag))
}

/// Boundary-condition options this crate does not port.
fn check_bc(bc: &ParamMap, _var_name: &str) -> Result<(), SolverError> {
    // `Wall Law` comes first in FlowSolve: `VMS Wall` is its ELSE branch.
    if flag(Some(bc), "vms wall") && !flag(Some(bc), "wall law") {
        return Err(unsupported("VMS wall"));
    }
    Ok(())
}

/// The coordinate system FlowSolve assembles in: `None` for cartesian,
/// `Some(swirl)` for NavierStokesCylindricalCompose, `true` in `Cylindric
/// Symmetric` (a swirl velocity as the third component), `false` in `Axi
/// Symmetric`.
fn cylindric(ctx: &SolverCtx<'_>) -> Result<Option<bool>, SolverError> {
    match ctx.simulation_params().string("coordinate system") {
        None => Ok(None),
        Some(s) if elmer_core::normalize_key(s).starts_with("cartesian") => Ok(None),
        Some(s) if elmer_core::normalize_key(s) == "cylindric symmetric" => Ok(Some(true)),
        Some(s) if elmer_core::normalize_key(s) == "axi symmetric" => Ok(Some(false)),
        Some(s) => Err(unsupported(format!("Coordinate System = {s}"))),
    }
}

/// `(Element % hK, Element % StabilizationMK)` of element `e`, as the
/// framework keeps them ([`elmer_solver::stab`]): `StabParam` with `Mesh %
/// Stabilize`, else `ElementDiameter` and a zero `StabilizationMK`, at the
/// coordinates and with the `UseLongEdge` of their last computation; zero
/// both under `Skip Mesh Stabilization` (`AllocateElement`).
fn element_stab(ctx: &SolverCtx<'_>, e: ElemId) -> Result<(f64, f64), SolverError> {
    let el = ctx.mesh.element(e);
    let StabOrigin::Computed { coords, long_edge, stabilize } = ctx.element_stab_source(e)? else {
        return Ok((0.0, 0.0));
    };
    // A copy made by MeshExtrude keeps the input element's values.
    let (etype, xyz, cdim) = match ctx.copied_stab(e) {
        Some(s) => (s.etype, s.xyz.clone(), s.cdim),
        None => (el.etype, el.nodes.iter().map(|&k| coords[k as usize]).collect::<Vec<_>>(), ctx.mesh.dim()),
    };
    if stabilize {
        let (mk, hk) =
            elmer_fe::stab_param(etype, &xyz, cdim, long_edge).map_err(|m| SolverError::fatal("StabParam", m.to_string()))?;
        Ok((hk, mk))
    } else {
        Ok((elmer_fe::element_diameter(etype, &xyz, long_edge), 0.0))
    }
}

/// The component names of the solver variable (`velocity 1`, ...,
/// `pressure`), as DefaultDirichletBCs looks them up with `ComponentName`.
fn component_names(ctx: &SolverCtx<'_>) -> Result<Vec<String>, SolverError> {
    let spec = ctx
        .params()
        .string("variable")
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no 'Variable'"))?;
    Ok(parse_variable_spec(spec, ctx.params().integer("variable dofs"))?.components)
}

/// The bubble part of this Elmer's `FlowSolver_init` (FlowSolve.F90:61-108),
/// for the solver section `p` before its variables and dofs are set up
/// (`SetGlobalBubblesFlag` reads `Bubbles in Global System`). Whether the
/// run condenses a velocity bubble follows `Bubbles`, `Stabilize`,
/// `Stabilization Method` and `Element`; a `b:` element's bubbles are
/// condensed locally, and a transient condensed bubble takes two nonlinear
/// iterations (`Nonlinear System Min/Max Iterations` 2). All ListAddNew: an
/// explicit setting wins.
pub fn solver_defaults(p: &mut ParamMap, transient: bool) {
    let stabilize = flag(Some(p), "stabilize");
    let bubbles = match p.string("stabilization method").map(elmer_core::normalize_key) {
        None => flag(Some(p), "bubbles") || (!stabilize && p.get("element").is_some()),
        Some(m) => flag(Some(p), "bubbles") || matches!(m.as_str(), "bubbles" | "pbubbles"),
    };
    if p.string("element").is_some_and(|e| e.contains("b:")) && p.get("bubbles in global system").is_none() {
        p.insert("bubbles in global system", Value::Logical(false));
    }
    if transient && bubbles && !stabilize {
        for k in ["nonlinear system min iterations", "nonlinear system max iterations"] {
            if p.get(k).is_none() {
                p.insert(k, Value::Integer(vec![2]));
            }
        }
    }
}

fn slot_params_mut<'b>(ctx: &'b mut SolverCtx<'_>) -> &'b mut ParamMap {
    let id = ctx.solver_id();
    &mut ctx
        .sim
        .slots
        .iter_mut()
        .find(|s| s.id == id)
        .expect("the running solver has a slot")
        .params
}

/// Parent of a boundary element whose centre orients the outward normal
/// (`CheckNormalDirection`, ElementGeometry.F90): the only parent, or, at a
/// body-body boundary, the one with the higher body id.
fn normal_parent(ctx: &SolverCtx<'_>, e: ElemId) -> Option<ElemId> {
    let [left, right] = ctx.mesh.element(e).parents;
    match (left, right) {
        (Some(l), Some(r)) => {
            let body = |x: ElemId| ctx.sim.model.body_of_tag(ctx.mesh.element(x).tag);
            match body(l).cmp(&body(r)) {
                std::cmp::Ordering::Greater => Some(l),
                std::cmp::Ordering::Less => Some(r),
                std::cmp::Ordering::Equal => None,
            }
        }
        (Some(l), None) => Some(l),
        (None, r) => r,
    }
}

fn node_xyz(mesh: &dyn MeshView, nodes: &[u32]) -> Vec<[f64; 3]> {
    nodes.iter().map(|&n| mesh.coord(n)).collect()
}

/// Topological dimension of an element (`GetElementDim`).
fn element_dim(family: u16) -> usize {
    match family {
        1 => 0,
        2 => 1,
        3 | 4 => 2,
        _ => 3,
    }
}

/// FlowSolve's noslip wall code (FlowSolve.F90:1416-1433): after the
/// boundary assembly a `Noslip Wall BC` boundary gets `Velocity i = 0`
/// (the velocity components of the flow variable) in its section, which
/// `DefaultDirichletBCs` then applies like any other Dirichlet value.
fn noslip_walls(ctx: &mut SolverCtx<'_>, comps: &[String], dim: usize) {
    for bc in ctx.sim.model.boundary_conditions.iter_mut() {
        if flag(Some(bc), "noslip wall bc") {
            for key in comps.iter().take(dim) {
                bc.insert(key, Value::real(0.0));
            }
        }
    }
}

/// `AddEquationBasics` (MainUtils.F90:1241, 1827) creates the variable of
/// an `Equation = Navier-Stokes` solver filled with 1e-6, which initial
/// conditions then overwrite. elmer-solver creates it zeroed, so the values
/// no `Initial Condition` sets (the same element walk as its
/// `apply_initial_conditions`) get Elmer's start value here. With `Restart
/// Before Initial Conditions` the initial conditions come later, over the
/// values the restart leaves (`initial_conditions_after_restart`), so every
/// value starts at 1e-6, as Elmer's do.
fn navier_stokes_init_value(ctx: &mut SolverCtx<'_>, comps: &[String]) -> Result<(), SolverError> {
    const INIT_VALUE: f64 = 1.0e-6;
    let is_ns = ctx
        .params()
        .string("equation")
        .is_some_and(|e| elmer_core::normalize_key(e) == "navier-stokes");
    if !is_ns {
        return Ok(());
    }
    let dofs = comps.len();
    let n = ctx.primary().map_or(0, |f| f.values.len());
    let perm = ctx.primary().and_then(|f| f.perm.map(|p| p.to_vec()));
    let mut set = vec![false; n];
    let mut slots = Vec::new();
    let ics_later = ctx.sim.model.simulation.logical("restart before initial conditions") == Some(true);
    let elems: Vec<ElemId> = if ics_later { Vec::new() } else { ctx.active_elements().collect() };
    for e in elems {
        let Some(ic) = ctx.body_params(e).and_then(|b| b.initial_condition) else { continue };
        // Initial conditions set the nodes only; the edge, face and bubble
        // dofs of a p element keep the start value.
        slots.clear();
        let nodes = ctx.mesh.element(e).nodes;
        match &perm {
            Some(p) => slots.extend(nodes.iter().map(|&nn| p.get(nn as usize).copied().unwrap_or(NO_DOF))),
            None => slots.extend_from_slice(nodes),
        }
        for (k, key) in comps.iter().enumerate() {
            if ic.get(key).is_some() {
                for &s in &slots {
                    if s != NO_DOF {
                        set[s as usize * dofs + k] = true;
                    }
                }
            }
        }
    }
    let var = ctx
        .primary_mut()
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    for (x, done) in var.values.iter_mut().zip(set) {
        if !done {
            *x = INIT_VALUE;
        }
    }
    Ok(())
}


/// `GetParentMatProp(Name)` at the boundary element `e`'s nodes: from the
/// material of the left parent, else the right one, that has the keyword;
/// zeros when neither has.
fn parent_mat_prop(ctx: &SolverCtx<'_>, e: ElemId, key: &str) -> Result<Vec<f64>, SolverError> {
    let el = ctx.mesh.element(e);
    for parent in el.parents.into_iter().flatten() {
        if let Some(m) = ctx.body_params(parent).and_then(|b| b.material) {
            if m.get(key).is_some() {
                return nodal(ctx, Some(m), key, e, el.nodes.len());
            }
        }
    }
    Ok(vec![0.0; el.nodes.len()])
}

fn nodal(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    Ok(match p {
        Some(p) => ctx.real_at_nodes(p, key, e)?.unwrap_or_else(|| vec![0.0; n]),
        None => vec![0.0; n],
    })
}

/// What `TurbulentViscosityVec` (MaterialModels.F90) reads for `ke`:
/// `Kinetic Energy`, `Kinetic Dissipation` and, with `KE Model = v2-f`,
/// `V2` at the element nodes (`Values(Perm(NodeIndexes))`), `KE Cmu` and
/// `V2-F CT`.
struct KeFields {
    k: Vec<f64>,
    e: Vec<f64>,
    v2f: Option<(Vec<f64>, f64)>,
    cmu: f64,
}

/// `InterpVar` of `TurbulentViscosityVec`: a variable at the element's
/// nodes (`Values(Perm(NodeIndexes))`).
fn turbulent_nodal(ctx: &SolverCtx<'_>, e: ElemId, name: &str) -> Result<Vec<f64>, SolverError> {
    const CALLER: &str = "TurbulentViscosityVec";
    let nodes = ctx.mesh.element(e).nodes;
    let v = ctx
        .component(name)
        .ok_or_else(|| SolverError::fatal(CALLER, format!("Variable not defined: {name}")))?;
    nodes
        .iter()
        .map(|&k| {
            let slot = match v.perm {
                Some(p) => p.get(k as usize).copied().unwrap_or(NO_DOF),
                None => k,
            };
            if slot == NO_DOF {
                Err(SolverError::fatal(CALLER, format!("element {} has a node outside {name}", e.0)))
            } else {
                Ok(v.get(slot as usize))
            }
        })
        .collect()
}

fn ke_fields(ctx: &SolverCtx<'_>, m: &ParamMap, e: ElemId) -> Result<KeFields, SolverError> {
    let at = |name: &str| turbulent_nodal(ctx, e, name);
    let k = at("kinetic energy")?;
    let dissipation = at("kinetic dissipation")?;
    if m.string("ke model").is_some_and(|s| elmer_core::normalize_key(s) == "v2-f") {
        let v2 = at("v2")?;
        let ct = ctx.creal(m, "v2-f ct")?.unwrap_or(6.0);
        let cmu = ctx.creal(m, "ke cmu")?.unwrap_or(0.22);
        Ok(KeFields { k, e: dissipation, v2f: Some((v2, ct)), cmu })
    } else {
        let cmu = ctx.creal(m, "ke cmu")?.unwrap_or(0.09);
        Ok(KeFields { k, e: dissipation, v2f: None, cmu })
    }
}

/// `Gravity` from the Constants section as direction times magnitude, or
/// FlowSolve's default (0, -9.81, 0).
fn gravity(ctx: &SolverCtx<'_>) -> [f64; 3] {
    match ctx.constants().get("gravity") {
        Some(Value::Real { data, .. }) if data.len() >= 4 => [data[0] * data[3], data[1] * data[3], data[2] * data[3]],
        _ => [0.0, -9.81, 0.0],
    }
}

impl Solver for FlowSolver {
    /// Refuses up front every option of the sections this solver reads that
    /// the kernels would otherwise ignore.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let coords = cylindric(ctx)?;
        check_solver_params(ctx.params())?;
        let dim = ctx.mesh.dim();
        let dofs = ctx.primary().map(|f| f.dofs);
        if dofs != Some(dim + 1 + usize::from(coords == Some(true))) {
            return Err(unsupported(format!(
                "a flow variable with {dofs:?} dofs in {dim}D (expected velocity components and pressure)"
            )));
        }
        if ctx.variable("mesh velocity").is_some() && ctx.solver_dofs().is_some() {
            return Err(unsupported("Mesh Velocity on p elements"));
        }
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut bodies = Vec::new();
        for e in elems {
            let b = ctx
                .body_params(e)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
            if !bodies.contains(&b.body_id) {
                bodies.push(b.body_id);
                if b.material.is_none() {
                    return Err(SolverError::fatal(CALLER, format!("body {} has no material", b.body_id)));
                }
                check_body(b.equation, b.material, b.body_force)?;
            }
        }
        let var_name = ctx.variable_name().unwrap_or_default().to_string();
        for bc in &ctx.sim.model.boundary_conditions {
            check_bc(bc, &var_name)?;
        }
        let comps = component_names(ctx)?;
        navier_stokes_init_value(ctx, &comps)?;
        if self.basis.is_none() {
            self.basis = Some(Box::new(elmer_fe::LagrangeBasis::new(dim)));
        }
        if self.quad.is_none() {
            self.quad = Some(Box::new(elmer_fe::ElmerQuadrature));
        }
        // FlowSolver_init.
        slot_params_mut(ctx).insert("time derivative order", Value::Integer(vec![1]));
        // The bubble defaults, applied before the dofs by the driver
        // (elmer-run's case setup); again here, as ListAddNew, for others.
        let transient = ctx.sim.is_transient();
        solver_defaults(slot_params_mut(ctx), transient);
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let coords = cylindric(ctx)?;
        let cyl = coords.is_some();
        let swirl = coords == Some(true);
        check_solver_params(ctx.params())?;
        let p = ctx.params().clone();
        let (convect_model, transient) = match p.string("flow model").map(elmer_core::normalize_key).as_deref() {
            Some("no convection") => (false, transient),
            Some("stokes") => (false, false),
            _ => (true, transient),
        };
        let dim = ctx.mesh.dim();
        let comps = component_names(ctx)?;
        let nsdofs = comps.len();
        if nsdofs != dim + 1 + usize::from(swirl) {
            return Err(unsupported(format!("{nsdofs} flow dofs in {dim}D")));
        }
        // The velocity components: `dim`, and the swirl in cylindric symmetry.
        let vdim = nsdofs - 1;
        if !cyl && stabilization_method(&p) == "pbubbles" {
            return Err(unsupported("Stabilization Method = pbubbles in cartesian coordinates"));
        }
        if cyl {
            match (stabilization_method(&p).as_str(), swirl) {
                ("pbubbles", true) | ("stabilized", _) => {}
                (m, _) => {
                    return Err(unsupported(format!(
                        "{} FlowSolve with Stabilization Method = {m}",
                        if swirl { "Cylindric Symmetric" } else { "Axi Symmetric" }
                    )))
                }
            }
            if ctx.sim.model.boundary_conditions.iter().any(|bc| bc.get("implicit friction coefficient").is_some()) {
                return Err(unsupported("Implicit Friction Coefficient in Cylindric Symmetric or Axi Symmetric coordinates"));
            }
        }

        let disc = Discretization {
            div: flag(Some(&p), "div discretization"),
            gradp: flag(Some(&p), "gradp discretization"),
            laplace: flag(Some(&p), "laplace discretization"),
        };
        let h_scale = p.real("h scale").unwrap_or(1.0);
        let stabilize_flag = stabilization_method(&p);
        let nonlinear_tol = p.real("nonlinear system convergence tolerance").unwrap_or(0.0);
        let newton_tol = p.real("nonlinear system newton after tolerance").unwrap_or(0.0);
        let newton_ubound = p.real("nonlinear system newton max tolerance");
        if newton_ubound.is_some() {
            self.recheck_newton = true;
        }
        let newton_ubound = newton_ubound.unwrap_or(0.0);
        let newton_iter = p.integer("nonlinear system newton after iterations").unwrap_or(0);
        if newton_iter == 0 {
            self.newton = true;
        }
        let newton_max_iter = p.integer("nonlinear system newton max iterations");
        self.recheck_newton |= newton_max_iter.is_some();
        let newton_max_iter = newton_max_iter.unwrap_or(0);
        if flag(Some(&p), "nonlinear system reset newton") {
            self.newton = false;
        }
        // ListGetInteger without a default: an absent keyword is 0 iterations.
        let nonlinear_iter = p.integer("nonlinear system max iterations").unwrap_or(0);
        let max_norm = p.real("nonlinear system max norm return").unwrap_or(f64::MAX);
        let free_tol = p.real("free surface after tolerance").unwrap_or(f64::MAX);
        let free_iter = p.integer("free surface after iterations").unwrap_or(0);
        let free_surface = crate::free_surface::any_free_surface(ctx);

        // "Enforcing relative pressure relaxation" when no material of the
        // model names a compressibility model other than incompressible.
        let all_incompressible = ctx.sim.model.materials.iter().all(|m| {
            m.string("compressibility model")
                .is_none_or(|c| elmer_core::normalize_key(c) == "incompressible")
        });
        {
            let sp = slot_params_mut(ctx);
            if sp.get("nonlinear system norm dofs").is_none() {
                sp.insert("nonlinear system norm dofs", Value::Integer(vec![nsdofs as i32 - 1]));
            }
            if all_incompressible && sp.get("relative pressure relaxation").is_none() {
                sp.insert("relative pressure relaxation", Value::Logical(true));
            }
        }

        // The pressure of artificial compressibility (FlowSolve.F90:420-445,
        // 620-643): PseudoPressure, the flow solution's pressure as the call
        // starts (each iteration with `Pseudo Pressure Update`), and the
        // compressibility scale, `Artificial Compressibility Scaling` / dt.
        let pseudo_exists = ctx.sim.model.materials.iter().any(|m| pseudo_compressible(Some(m)));
        let mut pseudo_pressure: Vec<f64> = Vec::new();
        let (mut pseudo_scale, mut pseudo_update) = (1.0, false);
        if pseudo_exists {
            let values = ctx.primary().expect("checked in init").values;
            let np = values.len() / nsdofs;
            pseudo_pressure = values.to_vec();
            let mean = (0..np).map(|k| values[nsdofs * k + nsdofs - 1]).sum::<f64>() / np as f64;
            ctx.info("FlowSolve", &format!("{:<24}{}", "PseudoPressure mean: ", elmer_solver::fortran_fmt::e(mean, 15, 4)), 5);
            let sim = ctx.simulation_params().clone();
            pseudo_scale = ctx.creal(&sim, "artificial compressibility scaling")?.unwrap_or(1.0);
            if transient {
                pseudo_scale /= dt;
            }
            pseudo_update = sim.logical("pseudo pressure update") == Some(true);
        }

        let grav = gravity(ctx);
        // DefaultBubbleHistoryUpdate( Dofs=NSDOFs-1 ) (FlowSolve.F90:477):
        // once per call, the recovered bubbles become the previous ones
        // when the timestep has changed.
        let mut prev_solution: Vec<f64> = Vec::new();
        if transient {
            let timestep = ctx.sim.vars.scalar("timestep").map_or(0, |t| t.round() as i64);
            let nb = ctx.mesh.n_bulk();
            let h = self.bubble_history.get_or_insert_with(|| BubbleHistory {
                cur: vec![Vec::new(); nb],
                prev: vec![Vec::new(); nb],
                timestep: 0,
            });
            if timestep != h.timestep {
                h.prev.clone_from(&h.cur);
                h.timestep = timestep;
            }
            // PrevValues(:,1) of the flow variable.
            let id = ctx.solver_id();
            if let Some(v) = ctx.sim.slots.iter().find(|s| s.id == id).and_then(|s| s.variable) {
                prev_solution = ctx.sim.vars.by_id(v).prev_values.first().cloned().unwrap_or_default();
            }
        }
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let var_name = ctx.variable_name().unwrap_or_default().to_string();
        let mut dofs = Vec::new();
        let (Some(basis), Some(quad)) = (self.basis.as_deref(), self.quad.as_deref()) else {
            return Err(SolverError::fatal(CALLER, "solve before init"));
        };

        let constant_start = flag(Some(&p), "constant-viscosity start");
        if self.constant_start.is_none() {
            self.constant_start = Some(constant_start);
        }
        for iter in 1..=nonlinear_iter {
            // NavierStokesCompose: a positive `Newtonian Viscosity Condition`
            // turns a non-newtonian viscosity model off for this assembly;
            // `Constant-Viscosity Start` replaces the keyword by its own.
            let newtonian = match constant_start {
                true => self.constant_start == Some(true),
                false => ctx.creal(&p, "newtonian viscosity condition")?.is_some_and(|c| c > 0.0),
            };
            if pseudo_exists && pseudo_update && iter > 1 {
                pseudo_pressure = ctx.primary().expect("checked in init").values.to_vec();
            }
            ctx.info("FlowSolve", "-------------------------------------", 4);
            ctx.info("FlowSolve", &format!(" NAVIER-STOKES ITERATION {iter:>11}"), 4);
            ctx.info("FlowSolve", "-------------------------------------", 4);
            ctx.default_initialize()?;

            for &e in &elems {
                let el = ctx.mesh.element(e);
                let n = el.nodes.len();
                let xyz = node_xyz(ctx.mesh, el.nodes);
                let bp = ctx
                    .body_params(e)
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let (eq, mat, bf) = (bp.equation, bp.material, bp.body_force);
                check_body(eq, mat, bf)?;
                let convect = convect_model && eq.and_then(|q| q.logical("ns convect")).unwrap_or(true);

                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    return Err(SolverError::fatal(CALLER, format!("active element {} has nodes outside the system", e.0)));
                }
                // A p element: NavierStokesCompose(..., Element, n, ...) takes
                // its n vertex functions, on its own rule; the other dofs get
                // no bulk contribution.
                let pe = match ctx.solver_dofs() {
                    Some(d) if !cyl => Some(p_parts(d, e, el.etype, el.nodes, &stabilize_flag, true)?),
                    _ => None,
                };
                let values = ctx.primary().expect("checked in init").values;
                let velocity: Vec<[f64; 3]> = (0..n)
                    .map(|k| std::array::from_fn(|i| if i < vdim { values[dofs[k * nsdofs + i] as usize] } else { 0.0 }))
                    .collect();

                // FlowSolve.F90:789-806: MU, MV, MW from `Mesh Velocity` of 2
                // or 3 components when it covers the element's nodes, else 0.
                let mesh_velocity: Option<Vec<[f64; 3]>> = ctx.variable("mesh velocity").map(|mv| {
                    let mut m = vec![[0.0f64; 3]; n];
                    let slot = |k: u32| match mv.perm {
                        Some(p) => p.get(k as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
                        None => Some(k as usize),
                    };
                    let slots: Option<Vec<usize>> = el.nodes.iter().map(|&k| slot(k)).collect();
                    if let (2 | 3, Some(slots)) = (mv.dofs, slots) {
                        for (mk, &s) in m.iter_mut().zip(&slots) {
                            for (i, x) in mk.iter_mut().enumerate().take(mv.dofs) {
                                *x = mv.values[mv.dofs * s + i];
                            }
                        }
                    }
                    m
                });
                let thermal = mat
                    .and_then(|m| m.string("compressibility model"))
                    .is_some_and(|c| elmer_core::normalize_key(c) == "thermal");
                // UserDefined2: Density, the flow solution's pressure and
                // NavierStokesCompose's `drho/dp`.
                let pressure_dependent = mat
                    .and_then(|m| m.string("compressibility model"))
                    .is_some_and(|c| elmer_core::normalize_key(c) == "pressure dependent");
                if pressure_dependent && cyl {
                    return Err(SolverError::fatal("FlowSolver", "Missing compressibility model in cylindrical coordinates"));
                }
                let mut density = nodal(ctx, mat, "density", e, n)?;
                if thermal {
                    if cyl {
                        return Err(unsupported("Compressibility Model = thermal in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if transient {
                        return Err(unsupported("transient Compressibility Model = thermal (PrevDensity)"));
                    }
                    thermal_density(ctx, mat, e, n, &mut density)?;
                }
                let viscosity = nodal(ctx, mat, "viscosity", e, n)?;
                let porous = porous_resistivity(ctx, mat, e, n, vdim)?;
                if porous.is_some() && cyl {
                    return Err(unsupported("porous media in Cylindric Symmetric or Axi Symmetric coordinates"));
                }
                // NavierStokesCompose takes bubbles on a linear element of a
                // compressible model whatever the method (and FlowSolve.F90:1128
                // condenses them).
                // A p element's bubbles (nb = GetElementNOFBDOFs()) take the
                // PBubbles basis instead.
                let p_nb = pe.as_ref().map_or(0, |p| p.nb);
                let bubbles = !cyl && (stabilize_flag == "bubbles" || thermal || pressure_dependent) && p_nb == 0;
                if p_nb > 0 && (thermal || pressure_dependent) {
                    return Err(unsupported("a compressible model on p elements with bubbles"));
                }
                // FlowSolve.F90:1140 turns a P2/P1 solve into bubbles from the
                // first linear element on (StabilizeFlag stays 'bubbles').
                let p2p1 = matches!(stabilize_flag.as_str(), "p2/p1" | "p2p1");
                if p2p1 {
                    if cyl || thermal || pe.is_some() {
                        return Err(unsupported(
                            "P2/P1 in Cylindric Symmetric coordinates, with a thermal compressibility or on p elements",
                        ));
                    }
                    if transient {
                        return Err(unsupported("transient P2/P1"));
                    }
                    if !matches!(el.etype.0, 306 | 408 | 409) {
                        return Err(unsupported(format!(
                            "P2/P1 on element type {} (the linear ones switch to bubbles; 3D midface pressures)",
                            el.etype.0
                        )));
                    }
                }
                if bubbles && pe.is_some() {
                    return Err(unsupported("Bubbles on p elements (element bubbles)"));
                }
                // The pressure at the nodes (ReferencePressure + Pressure,
                // the reference zero for UserDefined2).
                let nodal_pressure: Vec<f64> = (0..n).map(|k| values[dofs[k * nsdofs + vdim] as usize]).collect();
                let drhodp = if pressure_dependent { nodal(ctx, mat, "drho/dp", e, n)? } else { Vec::new() };
                // ViscNonnewtonian: a `Viscosity Model`, unless the `Newtonian
                // Viscosity Condition` holds, which only NavierStokesCompose
                // reads (NavierStokes.F90:269-272).
                let nonnewtonian = mat.is_some_and(|m| m.get("viscosity model").is_some()) && (cyl || !newtonian);
                let model = mat.and_then(|m| m.string("viscosity model")).map(elmer_core::normalize_key);
                let turbulent = nonnewtonian && matches!(model.as_deref(), Some("ke") | Some("k-epsilon"));
                let spalart = nonnewtonian && model.as_deref() == Some("spalart-allmaras");
                let sst = nonnewtonian && model.as_deref() == Some("sst k-omega");
                let power_law = nonnewtonian && !turbulent && !spalart && !sst;
                let ke = if turbulent {
                    if cyl {
                        return Err(unsupported("Viscosity Model = ke in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if pe.is_some() {
                        return Err(unsupported("Viscosity Model = ke on p elements"));
                    }
                    Some(ke_fields(ctx, mat.expect("checked above"), e)?)
                } else {
                    None
                };
                // TurbulentViscosityVec's `Turbulent Viscosity` at the nodes.
                let sa_tv = if spalart {
                    if cyl {
                        return Err(unsupported("Viscosity Model = spalart-allmaras in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if pe.is_some() {
                        return Err(unsupported("Viscosity Model = spalart-allmaras on p elements"));
                    }
                    Some(turbulent_nodal(ctx, e, "turbulent viscosity")?)
                } else {
                    None
                };
                // TurbulentViscosityVec's K, omega and wall distance at the nodes.
                let sst_fields = if sst {
                    if cyl {
                        return Err(unsupported("Viscosity Model = sst k-omega in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if pe.is_some() {
                        return Err(unsupported("Viscosity Model = sst k-omega on p elements"));
                    }
                    let at = |name: &str| turbulent_nodal(ctx, e, name);
                    Some([at("kinetic energy")?, at("kinetic dissipation")?, at("wall distance")?])
                } else {
                    None
                };
                let (exponent, critical, nominal) = if power_law {
                    if cyl {
                        return Err(unsupported("Viscosity Model = power law in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if pe.is_some() {
                        return Err(unsupported("Viscosity Model = power law on p elements"));
                    }
                    let m = mat.expect("checked above");
                    let opt = |key: &str| ctx.real_at_nodes(m, key, e);
                    (opt("viscosity exponent")?.unwrap_or_else(|| vec![0.0; n]), opt("critical shear rate")?, opt("nominal shear rate")?)
                } else {
                    (Vec::new(), None, None)
                };
                let mut load = vec![[0.0; 4]; n];
                if let Some(b) = bf {
                    let hydrostatic = b
                        .logical("hydrostatic pressure")
                        .or_else(|| eq.and_then(|q| q.logical("hydrostatic pressure")))
                        .unwrap_or(false);
                    // Under adaptive refinement, elmer-adaptive refuses it
                    // (the residual estimator's buoyancy).
                    if b.logical("boussinesq") == Some(true) {
                        boussinesq(ctx, mat, e, hydrostatic, grav, vdim, &mut load)?;
                    } else if hydrostatic {
                        for l in load.iter_mut() {
                            l[..vdim].copy_from_slice(&grav[..vdim]);
                        }
                    }
                    for i in 0..vdim {
                        if let Some(f) = ctx.real_at_nodes(b, &format!("flow bodyforce {}", i + 1), e)? {
                            for (l, v) in load.iter_mut().zip(f) {
                                l[i] += v;
                            }
                        }
                    }
                    // FlowSolve.F90:735.
                    self.magnetic = b.logical("lorentz force") == Some(true);
                    // FlowSolve.F90:1027-1033.
                    self.potential = if b.logical("potential force") == Some(true) {
                        let at = |key: &str| -> Result<Vec<f64>, SolverError> {
                            Ok(ctx.real_at_nodes(b, key, e)?.unwrap_or_else(|| vec![0.0; n]))
                        };
                        Some((at("potential field")?, at("potential coefficient")?))
                    } else {
                        None
                    };
                }
                if self.potential.as_ref().is_some_and(|(f, _)| f.len() != n) {
                    return Err(unsupported("Potential Force kept from an element with another node count"));
                }

                if self.magnetic && (pe.is_some() || bubbles || (cyl && stabilize_flag != "stabilized")) {
                    return Err(unsupported("Lorentz Force on p elements, with bubbles or with cylindric pbubbles"));
                }
                // LorentzForce (Differentials.F90:61): the magnetic field and
                // the material's applied field and permeability at the nodes.
                let lorentz_data = if self.magnetic {
                    let field = crate::magnetic::magnetic_field_at(ctx, el.nodes)?;
                    let (applied, permeability) = crate::magnetic::lorentz_inputs(ctx, mat, e, n)?;
                    Some((field, applied, permeability))
                } else {
                    None
                };
                if cyl {
                    if self.potential.is_some() {
                        return Err(unsupported("Potential Force in Cylindric Symmetric or Axi Symmetric coordinates"));
                    }
                    if angular_velocity(bf)?.is_some() {
                        return Err(SolverError::fatal(
                            "FlowSolve",
                            "Rotating coordinate implemented only for cartesian coordinates",
                        ));
                    }
                    let lorentz = lorentz_data
                        .as_ref()
                        .map(|(f, a, m)| crate::lorentz::LorentzNodal { field: f, applied: a, permeability: m });
                    // PseudoCompressible (FlowSolve.F90:831-841): the
                    // material's `Artificial Pressure`, else PseudoPressure,
                    // and `Artificial Compressibility` times the scale.
                    let pseudo_nodal = if pseudo_compressible(mat) {
                        let pressure = match mat.map(|m| ctx.real_at_nodes(m, "artificial pressure", e)).transpose()?.flatten() {
                            Some(pr) => pr,
                            None => (0..n).map(|k| pseudo_pressure[dofs[k * nsdofs + vdim] as usize]).collect(),
                        };
                        let comp: Vec<f64> = nodal(ctx, mat, "artificial compressibility", e, n)?
                            .iter()
                            .map(|c| pseudo_scale * c)
                            .collect();
                        Some((pressure, comp))
                    } else {
                        None
                    };
                    let pseudo = pseudo_nodal
                        .as_ref()
                        .map(|(pr, c)| PseudoCompressible { pressure: pr, compressibility: c });
                    // NavierStokesCylindricalCompose with `Stabilize`: the
                    // nodal basis on the element's default rule
                    // (GaussPointsAdapt(Element)), `Element % hK` and
                    // `StabilizationMK` (no `H scale`).
                    if stabilize_flag == "stabilized" {
                        if ctx.solver_dofs().is_some() {
                            return Err(unsupported("stabilized cylindrical FlowSolve on p elements"));
                        }
                        // Element % hK and StabilizationMK, unscaled
                        // (NavierStokesCylindrical.F90:233-234).
                        let (hk, mk) = element_stab(ctx, e)?;
                        let stab = StabParams { hk, mk };
                        let rule = quad.gauss_points(el.etype, None);
                        let inp = CylindricBulkInput {
                            etype: el.etype,
                            xyz: &xyz,
                            density: &density,
                            viscosity: &viscosity,
                            velocity: &velocity,
                            mesh_velocity: mesh_velocity.as_deref(),
                            swirl,
                            load: &load,
                            convect,
                            newton: self.newton,
                            gradp: disc.gradp,
                            bubbles: 0,
                            stab: Some(stab),
                            lorentz,
                            want_mass: transient,
                            pseudo,
                        };
                        cylindric_bulk_local(basis, &rule, &inp, &mut self.local)?;
                        // FlowSolve.F90:1213-1219: no bubbles, so
                        // Default1stOrderTime.
                        if transient {
                            ctx.default_first_order_time(&mut self.local, e, dt)?;
                        }
                        ctx.default_update(&self.local, e)?;
                        continue;
                    }
                    if transient {
                        // FlowSolve.F90:1166-1210: NSCondensateTransientH.
                        return Err(unsupported("transient Cylindric Symmetric pbubbles (NSCondensateTransientH)"));
                    }
                    let d = ctx
                        .solver_dofs()
                        .ok_or_else(|| unsupported("Cylindric Symmetric pbubbles without p elements (legacy bubbles)"))?;
                    let nb = d.local_bubbles(e);
                    if nb == 0 {
                        return Err(unsupported("Cylindric Symmetric pbubbles on an element without local bubbles"));
                    }
                    if dofs.len() != n * nsdofs || d.element_nodes(e) != el.nodes {
                        return Err(unsupported("Cylindric Symmetric pbubbles on p elements with edge or face dofs"));
                    }
                    let pbasis = d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                    let inp = CylindricBulkInput {
                        etype: el.etype,
                        xyz: &xyz,
                        density: &density,
                        viscosity: &viscosity,
                        velocity: &velocity,
                        mesh_velocity: mesh_velocity.as_deref(),
                        swirl,
                        load: &load,
                        convect,
                        newton: self.newton,
                        gradp: disc.gradp,
                        bubbles: nb,
                        stab: None,
                        lorentz: None,
                        want_mass: false,
                        pseudo,
                    };
                    cylindric_bulk_local(&*pbasis, &rule, &inp, &mut self.local)?;
                    ns_condensate(n, nb, vdim, &mut self.local)?;
                    ctx.default_update(&self.local, e)?;
                    continue;
                }

                // Element % hK * hScale and Element % StabilizationMK
                // (NavierStokes.F90:323-324).
                let (hk, mk) = element_stab(ctx, e)?;
                let stab = StabParams { hk: hk * h_scale, mk };
                // FlowSolve.F90:831-841: `Artificial Pressure` of the
                // material or PseudoPressure, and the scaled compressibility.
                let pseudo_nodal = if pseudo_compressible(mat) {
                    let pressure = match ctx.real_at_nodes(mat.expect("has a model"), "artificial pressure", e)? {
                        Some(pr) => pr,
                        None => (0..n).map(|k| pseudo_pressure[dofs[k * nsdofs + vdim] as usize]).collect(),
                    };
                    let comp: Vec<f64> =
                        nodal(ctx, mat, "artificial compressibility", e, n)?.iter().map(|c| pseudo_scale * c).collect();
                    Some((pressure, comp))
                } else {
                    None
                };
                let inp = FlowBulkInput {
                    etype: el.etype,
                    xyz: &xyz,
                    dim,
                    density: &density,
                    viscosity: &viscosity,
                    velocity: &velocity,
                    mesh_velocity: mesh_velocity.as_deref(),
                    load: &load,
                    convect,
                    newton: self.newton,
                    stab,
                    discretization: disc,
                    want_mass: transient,
                    np: None,
                    omega: angular_velocity(bf)?,
                    bubbles,
                    p_bubbles: p_nb,
                    porous: porous.as_deref(),
                    potential: self.potential.as_ref().map(|(f, k)| (f.as_slice(), k.as_slice())),
                    thermal,
                    lorentz: lorentz_data
                        .as_ref()
                        .map(|(f, a, m)| crate::lorentz::LorentzNodal { field: f, applied: a, permeability: m }),
                    pressure_dependent: pressure_dependent.then_some(PressureDependent {
                        pressure: &nodal_pressure,
                        drhodp: &drhodp,
                    }),
                    p2p1,
                    power_law: power_law.then_some(PowerLaw {
                        exponent: &exponent,
                        critical: critical.as_deref(),
                        nominal: nominal.as_deref(),
                    }),
                    ke: ke.as_ref().map(|f| KeViscosity {
                        kinetic_energy: &f.k,
                        dissipation: &f.e,
                        v2f: f.v2f.as_ref().map(|(v, ct)| (v.as_slice(), *ct)),
                        cmu: f.cmu,
                    }),
                    spalart_allmaras: sa_tv.as_deref(),
                    sst: sst_fields.as_ref().map(|[k, w, d]| SstViscosity { kinetic_energy: k, dissipation: w, wall_distance: d }),
                    pseudo: pseudo_nodal
                        .as_ref()
                        .map(|(pr, c)| PseudoCompressible { pressure: pr, compressibility: c }),
                };
                match &pe {
                    None if bubbles && transient => {
                        flow_bulk_local(basis, quad, &inp, &mut self.local)?;
                        // FlowSolve.F90:1166-1206: nb = n,
                        // NSCondensateTransientH with this element's bubble
                        // history, in place of Default1stOrderTime. xloc is
                        // the current iterate, xprevloc PrevValues(:,1),
                        // velocity and pressure.
                        let mut x = vec![0.0; n * nsdofs];
                        let mut xprev = vec![0.0; n * nsdofs];
                        for k in 0..n {
                            for i in 0..nsdofs {
                                let d = dofs[k * nsdofs + i] as usize;
                                x[k * nsdofs + i] = values[d];
                                xprev[k * nsdofs + i] = prev_solution.get(d).copied().unwrap_or(0.0);
                            }
                        }
                        let h = self.bubble_history.as_mut().expect("set up for a transient run");
                        let t = e.0 as usize;
                        let bprev = match h.prev.get(t) {
                            Some(b) if !b.is_empty() => b.clone(),
                            _ => vec![0.0; n * vdim],
                        };
                        let mut bcur = vec![0.0; n * vdim];
                        ns_condensate_transient(n, n, vdim, dt, &mut self.local, &xprev, &x, &bprev, &mut bcur)?;
                        h.cur[t] = bcur;
                    }
                    None if bubbles => {
                        flow_bulk_local(basis, quad, &inp, &mut self.local)?;
                        // FlowSolve.F90:1159, 1222: nb = n, NSCondensate.
                        ns_condensate(n, n, vdim, &mut self.local)?;
                    }
                    None => flow_bulk_local(basis, quad, &inp, &mut self.local)?,
                    Some(p) if p.nb > 0 => {
                        flow_bulk_local(&*p.basis, &FixedRule(p.rule.clone()), &inp, &mut self.local)?;
                        if transient {
                            // FlowSolve.F90:1166-1211: the bubble's previous
                            // value is not in the solution vector, so
                            // NSCondensateTransientH forms the implicit Euler
                            // terms of the whole element (in place of
                            // Default1stOrderTime) from the element's own
                            // bubble history, then condenses.
                            let var = ctx
                                .sim
                                .vars
                                .get(&var_name)
                                .ok_or_else(|| SolverError::fatal(CALLER, "the flow variable is missing"))?;
                            let Some(prev) = var.prev_values.first() else {
                                return Err(SolverError::fatal(CALLER, "transient run without a previous timestep"));
                            };
                            let xprev: Vec<f64> = dofs.iter().map(|&d| prev[d as usize]).collect();
                            let x: Vec<f64> = dofs.iter().map(|&d| var.values[d as usize]).collect();
                            let h = self.bubble_history.as_mut().expect("set up for a transient run");
                            let t = e.0 as usize;
                            let bprev = match h.prev.get(t) {
                                Some(b) if !b.is_empty() => b.clone(),
                                _ => vec![0.0; p.nb * vdim],
                            };
                            let mut bcur = vec![0.0; p.nb * vdim];
                            ns_condensate_transient(n, p.nb, vdim, dt, &mut self.local, &xprev, &x, &bprev, &mut bcur)?;
                            h.cur[t] = bcur;
                            ctx.default_update(&self.local, e)?;
                            continue;
                        }
                        // FlowSolve.F90:1221-1223: NSCondensate.
                        ns_condensate(n, p.nb, vdim, &mut self.local)?;
                    }
                    Some(p) => {
                        flow_bulk_local(&*p.basis, &FixedRule(p.rule.clone()), &inp, &mut self.local)?;
                        widen(&mut self.local, p.nd * nsdofs);
                    }
                }
                if transient && !bubbles {
                    ctx.default_first_order_time(&mut self.local, e, dt)?;
                }
                ctx.default_update(&self.local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;

            for &e in &bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let el = ctx.mesh.element(e);
                if dim - element_dim(el.etype.family()).min(dim) > 1 {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                check_bc(bc, &var_name)?;
                if bc.logical("flow force bc") == Some(false) {
                    continue;
                }
                let n = el.nodes.len();
                let bc_nt = bc;
                let bc = Some(bc);
                let mut ext = nodal(ctx, bc, "external pressure", e, n)?;
                if bc.is_some_and(|b| b.get("external pressure").is_none()) {
                    ext = nodal(ctx, bc, "normal pressure", e, n)?;
                }
                let mut traction = vec![[0.0; 3]; n];
                let mut slip = vec![[0.0; 3]; n];
                for i in 0..3 {
                    let t = nodal(ctx, bc, &format!("pressure {}", i + 1), e, n)?;
                    let s = nodal(ctx, bc, &format!("slip coefficient {}", i + 1), e, n)?;
                    for k in 0..n {
                        traction[k][i] = t[k];
                        slip[k][i] = s[k];
                    }
                }
                let mass_flux = nodal(ctx, bc, "mass flux", e, n)?;
                let (alpha, beta) = surface_tension(ctx, bc_nt, e, n)?;
                let any = |v: &[f64]| v.iter().any(|&x| x != 0.0);
                let wall_law = flag(bc, "wall law");
                if !wall_law
                    && !any(&ext)
                    && !any(&mass_flux)
                    && !any(&alpha)
                    && !any(&beta)
                    && !traction.iter().any(|t| any(t))
                    && !slip.iter().any(|s| any(s))
                {
                    continue;
                }
                if cyl && (wall_law || ctx.solver_dofs().is_some()) {
                    return Err(unsupported(
                        "Wall Law or p elements at boundaries in Cylindric Symmetric or Axi Symmetric coordinates",
                    ));
                }
                if cyl {
                    // NavierStokesCylindricalBoundary; Mass Flux is not
                    // assembled there.
                    let parent_center =
                        normal_parent(ctx, e).map(|pe| element_center(&node_xyz(ctx.mesh, ctx.mesh.element(pe).nodes)));
                    let xyz = node_xyz(ctx.mesh, el.nodes);
                    let inp = CylindricBoundaryInput {
                        etype: el.etype,
                        xyz: &xyz,
                        swirl,
                        traction: &traction,
                        ext_pressure: &ext,
                        alpha: &alpha,
                        beta: &beta,
                        slip: &slip,
                        normal_tangential: normal_tangential(bc_nt, &var_name),
                        parent_center,
                    };
                    let rule = quad.gauss_points(el.etype, None);
                    cylindric_boundary_local(basis, &rule, &inp, &mut self.local)?;
                    if transient {
                        boundary_time_terms(ctx, &mut self.local, e, dt)?;
                    }
                    ctx.default_update(&self.local, e)?;
                    continue;
                }
                if wall_law && ctx.solver_dofs().is_some() {
                    return Err(unsupported("Wall Law on p elements"));
                }
                let parent_center = normal_parent(ctx, e).map(|pe| element_center(&node_xyz(ctx.mesh, ctx.mesh.element(pe).nodes)));
                let xyz = node_xyz(ctx.mesh, el.nodes);
                let inp = FlowBoundaryInput {
                    etype: el.etype,
                    xyz: &xyz,
                    dim,
                    traction: &traction,
                    ext_pressure: &ext,
                    mass_flux: &mass_flux,
                    slip: &slip,
                    parent_center,
                    np: None,
                    normal_tangential: normal_tangential(bc_nt, &var_name),
                    surface_tension: (any(&alpha) || any(&beta)).then_some((&alpha[..], &beta[..])),
                };
                match ctx.solver_dofs() {
                    None => flow_boundary_local(basis, quad, &inp, &mut self.local)?,
                    Some(d) => {
                        // NavierStokesBoundary: GaussPoints(Element) and the n
                        // vertex functions of the p boundary element.
                        let p = p_parts(d, e, el.etype, el.nodes, &stabilize_flag, false)?;
                        flow_boundary_local(&*p.basis, &FixedRule(p.rule.clone()), &inp, &mut self.local)?;
                        widen(&mut self.local, p.nd * nsdofs);
                    }
                }
                // FlowSolve.F90:1351: the wall law adds to the same STIFF and
                // FORCE, with the parent's material at the boundary nodes.
                if wall_law {
                    let density = parent_mat_prop(ctx, e, "density")?;
                    let viscosity = parent_mat_prop(ctx, e, "viscosity")?;
                    let thickness = nodal(ctx, bc, "boundary layer thickness", e, n)?;
                    let values = ctx.primary().expect("checked in init").values;
                    let velocity: Vec<[f64; 3]> = (0..n)
                        .map(|k| std::array::from_fn(|i| if i < vdim { values[dofs[k * nsdofs + i] as usize] } else { 0.0 }))
                        .collect();
                    let inp = WallLawInput {
                        etype: el.etype,
                        xyz: &xyz,
                        dim,
                        density: &density,
                        viscosity: &viscosity,
                        thickness: &thickness,
                        velocity: &velocity,
                    };
                    navier_stokes_wall_law(basis, quad, &inp, &mut self.local)?;
                }
                if transient {
                    boundary_time_terms(ctx, &mut self.local, e, dt)?;
                }
                ctx.default_update(&self.local, e)?;
            }

            ctx.default_finish_boundary_assembly()?;
            // Implicit friction boundaries, on the matrix level.
            set_implicit_friction(ctx, dim)?;

            noslip_walls(ctx, &comps, vdim);
            // DefaultDirichletBCs: element values (in BC order with `Set
            // Dirichlet BCs by BC Numbering`), zero on p edge dofs, then the
            // point values of `Target Nodes` / `Target Coordinates`.
            let (fixed, rows) = ctx.dirichlet_values_with_rows()?;
            ctx.apply_dirichlet_values_with_rows(&fixed, &rows)?;
            let norm = ctx.default_solve()?;
            self.constant_start = Some(false);

            let change = nonlin_change(ctx);
            ctx.info("FlowSolve", &format!(" Result Norm     : {norm:>25.17E}"), 4);
            ctx.info("FlowSolve", &format!(" Relative Change : {change:>25.17E}"), 4);

            if change < newton_tol || iter > newton_iter {
                self.newton = true;
            }
            if self.recheck_newton && self.newton {
                if change > newton_ubound {
                    self.newton = false;
                    ctx.info("FlowSolve", "Newton tolerance exceeded, switching back to picard", 6);
                }
                if iter >= newton_max_iter {
                    self.newton = false;
                    ctx.info("FlowSolve", "Newton iteration limit exceeded, switching back to picard", 6);
                }
            }
            if change < nonlinear_tol && iter < nonlinear_iter {
                break;
            }
            if norm > max_norm {
                ctx.warn("FlowSolve", "Exiting as nonlinear norm is above allowed maximum!");
                break;
            }
            // FlowSolve.F90:1517-1529: move the free surfaces.
            if free_surface {
                if change < free_tol || iter > free_iter {
                    self.compute_free = true;
                }
                if self.compute_free && p.logical("internal move boundary").unwrap_or(true) {
                    let relax = ctx.creal(&p, "free surface relaxation factor")?.unwrap_or(1.0);
                    crate::free_surface::move_boundary(ctx, relax, basis, quad)?;
                }
            }
        }
        if !cyl && matches!(stabilize_flag.as_str(), "p2/p1" | "p2p1") {
            p2p1_pressures(ctx, &elems, dim)?;
        }
        Ok(())
    }
}

/// FlowSolve.F90:1404-1407: a boundary element's system goes through
/// `Default1stOrderTime` with a zero mass matrix, which weights its matrix
/// and adds the previous step's part under Crank-Nicolson, a `Newmark Beta`
/// below 1 and the other schemes that are not fully implicit.
fn boundary_time_terms(ctx: &mut SolverCtx<'_>, local: &mut LocalSystem, e: ElemId, dt: f64) -> Result<(), SolverError> {
    local.mass = Some(vec![0.0; local.stiff.len()]);
    ctx.default_first_order_time(local, e, dt)
}

/// FlowSolve.F90:1533-1610: the pressures left at zero at the nodes the
/// linear pressure does not use are interpolated, for visualization: the
/// mid-edge nodes from the ends of their edge, the centre of a 409 element
/// from its corners. Elements are checked by the assembly (306, 408, 409).
fn p2p1_pressures(ctx: &mut SolverCtx<'_>, elems: &[ElemId], dim: usize) -> Result<(), SolverError> {
    let c = dim + 1;
    for &e in elems {
        let el = ctx.mesh.element(e);
        let nodes = el.nodes.to_vec();
        let fam = el.etype.family();
        // GetEdgeMap and MidEdgeNodes.
        let (edges, mids): (&[[usize; 2]], &[usize]) = match fam {
            3 => (&[[0, 1], [1, 2], [2, 0]], &[3, 4, 5]),
            4 => (&[[0, 1], [1, 2], [2, 3], [3, 0]], &[4, 5, 6, 7]),
            f => return Err(unsupported(format!("P2/P1 pressure interpolation on family {f}"))),
        };
        let v = ctx.primary_mut().ok_or_else(|| SolverError::fatal(CALLER, "no flow variable"))?;
        let perm = v.perm.ok_or_else(|| SolverError::fatal(CALLER, "no flow permutation"))?;
        let idx = |k: usize| c * perm[nodes[k] as usize] as usize + dim;
        let (mid_idx, end_idx): (Vec<usize>, Vec<[usize; 2]>) =
            (mids.iter().map(|&m| idx(m)).collect(), edges.iter().map(|ed| [idx(ed[0]), idx(ed[1])]).collect());
        let centre = (fam == 4 && nodes.len() == 9).then(|| ((0..4).map(idx).collect::<Vec<_>>(), idx(8)));
        for (m, [i, j]) in mid_idx.into_iter().zip(end_idx) {
            v.values[m] = 0.5 * (v.values[i] + v.values[j]);
        }
        if let Some((corners, m)) = centre {
            let mut res = 0.0;
            for i in corners {
                res += v.values[i];
            }
            v.values[m] = 0.25 * res;
        }
    }
    Ok(())
}

/// `SetImplicitFriction(Model, Solver, 'Implicit Friction Coefficient')`
/// (SolverBasics.F90:10074): at each node of a boundary with an `Implicit
/// Friction Coefficient` c (once per node, in boundary-element order), the
/// row of the velocity component normal to the boundary (the component the
/// element normal points along most) is added, times c times the unit
/// direction of the current tangential velocity, to the tangential rows:
/// the tangential traction becomes c times the normal one. `Implicit
/// Friction Exclude Pressure` leaves the pressure columns out. Not ported:
/// `Implicit Friction Direction Vector` (refused) and normal-tangential
/// systems (FlowSolve refuses them).
fn set_implicit_friction(ctx: &mut SolverCtx<'_>, dim: usize) -> Result<(), SolverError> {
    const KEY: &str = "implicit friction coefficient";
    if !ctx.sim.model.boundary_conditions.iter().any(|bc| bc.get(KEY).is_some()) {
        return Ok(());
    }
    ctx.info("SetImplicitFriction", "Setting fluid friction for boundaries on matrix level!", 7);
    let exclude_pressure = flag(Some(ctx.params()), "implicit friction exclude pressure");
    let (dofs, perm, values) = {
        let f = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        (f.dofs, f.perm.map(|p| p.to_vec()), f.values.to_vec())
    };
    let perm = perm.ok_or_else(|| SolverError::fatal("SetImplicitFriction", "flow variable has no permutation"))?;
    let mut done = vec![false; perm.len()];
    let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
    for e in bnd {
        let Some(bc) = ctx.bc_params(e) else { continue };
        if bc.get(KEY).is_none() {
            continue;
        }
        let bc = bc.clone();
        let el = ctx.mesh.element(e);
        let nodes = el.nodes.to_vec();
        let normal = element_normal(ctx.mesh, el.etype, &nodes)?;
        let coeff = ctx
            .real_at_nodes(&bc, KEY, e)?
            .ok_or_else(|| SolverError::fatal("SetImplicitFriction", "Implicit Friction Coefficient not found"))?;
        for (i, &j) in nodes.iter().enumerate() {
            let j = j as usize;
            if done[j] || perm[j] == NO_DOF {
                continue;
            }
            done[j] = true;
            let c = coeff[i];
            if c.abs() < 1.0e-10 {
                continue;
            }
            // The Cartesian component the normal is associated to.
            let mut dof_n = 0;
            for k in 1..dim {
                if normal[k].abs() > normal[dof_n].abs() {
                    dof_n = k;
                }
            }
            if normal[dof_n].abs() < 0.99 {
                ctx.warn("SetImplicitFriction", "No normal-tangential system for implicit friction!");
            }
            let dof_t1 = if dof_n == 0 { 1 } else { 0 };
            let dof_t2 = 3 - dof_t1 - dof_n;
            let slot = perm[j] as usize;
            let mut velo = [0.0f64; 3];
            velo[dof_t1] = values[dofs * slot + dof_t1];
            if dim == 3 {
                velo[dof_t2] = values[dofs * slot + dof_t2];
            }
            let abs = velo.iter().map(|v| v * v).sum::<f64>().sqrt();
            if abs <= f64::MIN_POSITIVE {
                continue;
            }
            for v in velo.iter_mut() {
                *v /= abs;
            }
            for v in velo.iter_mut() {
                *v *= c;
            }
            let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal("SetImplicitFriction", "no linear system"))?;
            let a = &mut sys.matrix;
            let k = dofs * slot + dof_n;
            let k2 = dofs * slot + dof_t1;
            let k3 = dofs * slot + dof_t2;
            sys.rhs[k2] += velo[dof_t1] * sys.rhs[k];
            if dim == 3 {
                sys.rhs[k3] += velo[dof_t2] * sys.rhs[k];
            }
            for l in a.row_ptr[k]..a.row_ptr[k + 1] {
                let col = a.col_idx[l] as usize;
                if dofs > dim && exclude_pressure && col % dofs == dofs - 1 {
                    continue;
                }
                let find = |row: usize| (a.row_ptr[row]..a.row_ptr[row + 1]).find(|&m| a.col_idx[m] as usize == col);
                let v = a.values[l];
                let l2 = find(k2).ok_or_else(|| SolverError::fatal("SetImplicitFriction", "matrix pattern"))?;
                a.values[l2] += velo[dof_t1] * v;
                if dim == 3 {
                    let l3 = find(k3).ok_or_else(|| SolverError::fatal("SetImplicitFriction", "matrix pattern"))?;
                    a.values[l3] += velo[dof_t2] * v;
                }
            }
        }
    }
    let n = done.iter().filter(|&&d| d).count();
    ctx.info("SetImplicitFriction", &format!("Number of friction nodes set: {n}"), 10);
    Ok(())
}

/// `NormalVector(Element, Nodes)` at the element centre without the
/// orientation check, for the direction it is associated to only: a line's
/// `(dy, -dx)`, a face's `dx/du x dx/dv` of its first three nodes.
fn element_normal(mesh: &dyn MeshView, etype: elmer_core::ElementType, nodes: &[u32]) -> Result<[f64; 3], SolverError> {
    let x: Vec<[f64; 3]> = nodes.iter().map(|&n| mesh.coord(n)).collect();
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let n = match etype.family() {
        2 => {
            let t = sub(x[1], x[0]);
            [t[1], -t[0], 0.0]
        }
        3 | 4 => {
            let (u, v) = (sub(x[1], x[0]), sub(x[2], x[0]));
            [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        }
        f => return Err(unsupported(format!("Implicit Friction on boundary elements of family {f}"))),
    };
    let s = n.iter().map(|v| v * v).sum::<f64>().sqrt();
    Ok(n.map(|v| v / s))
}

/// `Angular Velocity(3)` of the element's body force (FlowSolve.F90:745):
/// a rotating frame, Cartesian coordinates only (FlowSolve's own Fatal
/// otherwise; FlowSolve here refuses other coordinate systems anyway).
fn angular_velocity(bf: Option<&ParamMap>) -> Result<Option<[f64; 3]>, SolverError> {
    let Some(v) = bf.and_then(|b| b.get("angular velocity")) else { return Ok(None) };
    match v {
        Value::Real { data, .. } if data.len() >= 3 => Ok(Some([data[0], data[1], data[2]])),
        _ => Err(unsupported("Angular Velocity other than three constant reals")),
    }
}

/// FlowSolve.F90:1322-1328: `Normal-Tangential Velocity`, else
/// `Normal-Tangential <variable>`.
fn normal_tangential(bc: &ParamMap, var_name: &str) -> bool {
    match bc.logical("normal-tangential velocity") {
        Some(v) => v,
        None => flag(Some(bc), &format!("normal-tangential {var_name}")),
    }
}

/// A p element's basis, rule, dof count and locally condensed bubbles.
struct PParts {
    basis: Box<dyn ElementBasis + Send + Sync>,
    rule: Vec<elmer_core::QuadPoint>,
    nd: usize,
    /// `nb = GetElementNOFBDOFs()` (FlowSolve.F90:766) under `Stabilization
    /// Method = Bubbles`, 0 when stabilized.
    nb: usize,
}

/// The p dofs of element `e` as FlowSolve's `Stabilization Method =
/// Stabilized` or `Bubbles` uses them: only the quadrilateral and brick
/// families (and their boundary lines and quadrilaterals), whose p vertex
/// functions are the nodal ones on the same reference element, with the
/// nodes in mesh order. With bubbles, NavierStokesCompose takes `n +
/// Element % BDOFs` functions, the vertex ones and the bubbles, so the
/// element has no edge or face dofs, and its bubbles are condensed locally.
/// `bulk` is false for a boundary element, which has no bubbles.
fn p_parts(
    d: &dyn elmer_solver::SolverDofs,
    e: ElemId,
    etype: elmer_core::ElementType,
    nodes: &[u32],
    method: &str,
    bulk: bool,
) -> Result<PParts, SolverError> {
    let bubbles = match method {
        "stabilized" => false,
        "bubbles" => bulk,
        _ => return Err(unsupported(format!("p elements with Stabilization Method = {method}"))),
    };
    if ![2, 4, 8].contains(&etype.family()) {
        return Err(unsupported(format!("p elements of type {} (only line, quadrilateral, brick)", etype.0)));
    }
    if d.element_nodes(e) != nodes {
        return Err(unsupported("p elements whose dofs reorder the nodes"));
    }
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let nb = if bubbles { d.local_bubbles(e) } else { 0 };
    if bubbles {
        // nb == 0 on a p element: NavierStokesCompose would take the legacy
        // 2n bubble basis that FlowSolve then does not condense.
        if nb == 0 {
            return Err(unsupported("p elements with Stabilization Method = bubbles and no locally condensed bubble"));
        }
        if slots.len() != nodes.len() {
            return Err(unsupported("p element bubbles on elements with edge or face dofs"));
        }
    }
    Ok(PParts {
        basis: d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?,
        rule: d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?,
        nd: slots.len(),
        nb,
    })
}

/// A fixed integration rule (`GaussPoints(Element)` of a p element).
struct FixedRule(Vec<elmer_core::QuadPoint>);

impl Quadrature for FixedRule {
    fn gauss_points(&self, _etype: elmer_core::ElementType, _np: Option<usize>) -> Vec<elmer_core::QuadPoint> {
        self.0.clone()
    }
}

/// The local system of the first `local.n` rows widened to `m` with zero
/// rows and columns (the element's other dofs).
fn widen(local: &mut LocalSystem, m: usize) {
    let n = local.n;
    if m == n {
        return;
    }
    fn grow(a: &[f64], n: usize, m: usize) -> Vec<f64> {
        let mut out = vec![0.0; m * m];
        for r in 0..n {
            out[r * m..r * m + n].copy_from_slice(&a[r * n..r * n + n]);
        }
        out
    }
    local.stiff = grow(&local.stiff, n, m);
    local.mass = local.mass.as_deref().map(|a| grow(a, n, m));
    local.damp = local.damp.as_deref().map(|a| grow(a, n, m));
    local.force.resize(m, 0.0);
    local.n = m;
}

/// `Solver % Variable % NonlinChange` after the last solve.
fn nonlin_change(ctx: &SolverCtx<'_>) -> f64 {
    let id = ctx.solver_id();
    ctx.sim
        .slots
        .iter()
        .find(|s| s.id == id)
        .and_then(|s| s.variable)
        .map_or(0.0, |v| ctx.sim.vars.by_id(v).conv.nonlin_change)
}
