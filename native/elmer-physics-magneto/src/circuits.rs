//! The circuit coupling of Elmer's `CircuitsAndDynamics` module
//! (CircuitsAndDynamics.F90, CircuitUtils.F90). `CircuitsAndDynamicsHarmonic`
//! and, in a transient run, `CircuitsAndDynamics` build the circuit model
//! of its definitions (MATC `C.<p>.*` symbols and the `Component`
//! sections), create the circuit matrix structure (`Circuits_MatrixInit`,
//! complex 2x2 blocks or real entries) and assemble the circuit equations
//! with the coil couplings into the FEM solver's `AddMatrix`, which the FEM
//! solve merges into its system; `CircuitsOutput` reports the circuit
//! unknowns the FEM solve left in its `Lagrange Multiplier` variable.
//!
//! The model state is `elmer_solver::circuits` (one per circuit solver);
//! the coil element terms (`Add_massive`, `Add_stranded`,
//! `Add_foil_winding`) are here. Ported for 2D (Cartesian or axially
//! symmetric) nodal `MagnetoDynamics2DHarmonic` and first-order
//! `MagnetoDynamics2D` systems: the basic circuit equations (backward Euler
//! on the circuit's `A` in a transient run), resistors, massive, stranded
//! and foil winding coils, and in a transient run the London equations of
//! a massive coil (`phi_component`). In 3D, on the lowest-order Whitney
//! edge dofs of `WhitneyAVHarmonicSolver` and the first-order transient
//! `WhitneyAVSolver`: massive and foil winding coils (harmonic and
//! transient) and transient stranded coils, with the wire direction of
//! `Wsolve` (`HasSupport`, `Coil Use W Vector`) and the coil frame `RotM`.
//! Refused: 3D harmonic stranded coils, electrodynamics (time order
//! 2), rotating machines, skin (`Layer Electric Conductivity`) boundaries,
//! components on boundary elements, eigen analysis, `Export Circuit
//! Variables`, `EEC Frequency`, `Save Circuit Matrix`, periodic meshes and
//! rebuilding the model when the FEM system changes size. In a partitioned
//! run, 2D harmonic circuits only: the owner of each circuit row
//! (`SetCircuitsParallelInfo`) assembles its basic and component
//! equations, every partition its elements' couplings, and the element
//! integrals (areas, resistance, conductance) are summed over the
//! partitions; transient and 3D circuits and halo elements are refused.

use std::collections::BTreeSet;

use elmer_core::{normalize_key, ElemId, Logger, ParamMap, Params, Value, NO_DOF};
use elmer_solver::circuits::{Circuit, CircuitMatrix, CircuitModel, CircuitVariable, Component};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};
use num_complex::Complex64;

use crate::mgdyn2d::points;

pub const LIBRARY: &str = "CircuitsAndDynamics";
const HARMONIC: &str = "CircuitsAndDynamicsHarmonic";
const TRANSIENT: &str = "CircuitsAndDynamics";
const OUTPUT: &str = "CircuitsOutput";

pub fn register(registry: &mut SolverRegistry) {
    registry.register(LIBRARY, HARMONIC, |_| Ok(Box::new(CircuitsHarmonic)));
    registry.register(LIBRARY, TRANSIENT, |_| Ok(Box::new(CircuitsTransient::default())));
    registry.register(LIBRARY, OUTPUT, |_| Ok(Box::new(CircuitsOutput)));
}

fn is_proc(p: &ParamMap, entry: &str) -> bool {
    elmer_solver::solver::procedure_of(p).is_some_and(|(l, e)| l.eq_ignore_ascii_case(LIBRARY) && e.eq_ignore_ascii_case(entry))
}

/// Whether `params` runs a circuit solver that claims a circuit model in
/// its `_init` (`GetCircuitModel`): `CircuitsAndDynamics` or
/// `CircuitsAndDynamicsHarmonic`.
fn claims_model(p: &ParamMap) -> bool {
    is_proc(p, HARMONIC) || is_proc(p, TRANSIENT)
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{LIBRARY}: {}", what.into()))
}

/// The slave solver slots a host runs (`FindSlaveSolverHost`).
const SLOTS: [&str; 6] = [
    "pre solvers",
    "post solvers",
    "slave solvers",
    "nonlinear pre solvers",
    "nonlinear post solvers",
    "assembly solvers",
];

fn int_list(p: &ParamMap, key: &str) -> Option<Vec<i32>> {
    match p.get(key) {
        Some(Value::Integer(v)) => Some(v.clone()),
        _ => None,
    }
}

/// `FindSlaveSolverHost`: the (0-based) solver whose slave solver slot
/// lists solver `me` (0-based).
fn find_slave_solver_host(solvers: &[ParamMap], me: usize) -> Option<usize> {
    for (i, s) in solvers.iter().enumerate() {
        if i == me {
            continue;
        }
        for slot in SLOTS {
            if int_list(s, slot).is_some_and(|l| l.contains(&(me as i32 + 1))) {
                return Some(i);
            }
        }
    }
    None
}

/// `FindCircuitHost` (CircuitUtils.F90:1117): the host of circuit solver
/// `me` (0-based) by its `Master Solver`, by a host's `Circuit Solver`
/// list (both explicit, and they have to agree), else by a slave solver
/// slot.
fn find_circuit_host(solvers: &[ParamMap], me: usize, caller: &str) -> Result<(Option<usize>, bool), SolverError> {
    let mut host = None;
    if let Some(i) = solvers[me].integer("master solver") {
        if i < 1 || i as usize > solvers.len() {
            return Err(SolverError::fatal(caller, format!("Invalid \"Master Solver\" index: {i}")));
        }
        host = Some(i as usize - 1);
    }
    let owner = solvers
        .iter()
        .enumerate()
        .find(|(i, s)| *i != me && int_list(s, "circuit solver").is_some_and(|l| l.contains(&(me as i32 + 1))))
        .map(|(i, _)| i);
    if let Some(o) = owner {
        if let Some(h) = host {
            if h != o {
                return Err(SolverError::fatal(
                    caller,
                    format!("\"Master Solver\" says {} but solver {} claims this one in \"Circuit Solver\"", h + 1, o + 1),
                ));
            }
        }
        host = Some(o);
    }
    if host.is_some() {
        return Ok((host, true));
    }
    Ok((find_slave_solver_host(solvers, me), false))
}

/// `CircuitSolverBind` (CircuitUtils.F90:1393): with no `Exec Solver`, a
/// declared host runs circuit solver `me` from its `slot` (added there
/// unless some slot names it already), and the solver leaves the solver
/// list.
fn bind(solvers: &mut [ParamMap], me: usize, slot: &str, caller: &str, log: &dyn Logger) -> Result<(), SolverError> {
    if solvers[me].get("exec solver").is_some() {
        return Ok(());
    }
    let (host, explicit) = find_circuit_host(solvers, me, caller)?;
    let Some(h) = host else { return Ok(()) };
    if explicit && find_slave_solver_host(solvers, me).is_none() {
        let mut list = int_list(&solvers[h], slot).unwrap_or_default();
        list.push(me as i32 + 1);
        solvers[h].insert(slot, Value::Integer(list));
        log.info(caller, &format!("Added to the \"{slot}\" slot of solver {}", h + 1), 5);
    }
    log.info(caller, &format!("Solver is run by solver {}, taking it out of the solver list", h + 1), 5);
    solvers[me].insert("Exec Solver", Value::Str("never".into()));
    Ok(())
}

/// The `_init` routines of the circuit solvers, in solver order:
/// `CircuitsAndDynamicsHarmonic_init` (bound to its host's `Pre Solvers`;
/// `Variable = -global cmplxckt`, `Variable Output = False` and `No Matrix
/// = True` unless given) and `CircuitsOutput_init` (bound to `Post
/// Solvers`).
pub fn init_sections(solvers: &mut [ParamMap], log: &dyn Logger) -> Result<(), SolverError> {
    for i in 0..solvers.len() {
        if is_proc(&solvers[i], HARMONIC) {
            bind(solvers, i, "Pre Solvers", "CircuitsAndDynamicsHarmonic_init", log)?;
            let p = &mut solvers[i];
            for (k, v) in [
                ("Variable", Value::Str("-global cmplxckt".into())),
                ("Variable Output", Value::Logical(false)),
                ("No Matrix", Value::Logical(true)),
            ] {
                if p.get(k).is_none() {
                    p.insert(k, v);
                }
            }
        } else if is_proc(&solvers[i], TRANSIENT) {
            // CircuitsAndDynamics_init (CircuitsAndDynamics.F90:46); the
            // rotating machine variables are refused when the solver runs.
            bind(solvers, i, "Pre Solvers", "CircuitsAndDynamics_init", log)?;
            let p = &mut solvers[i];
            for (k, v) in [
                ("Variable", Value::Str("-global ckt".into())),
                ("Variable Output", Value::Logical(false)),
                ("Time Derivative Order", Value::Integer(vec![1])),
                ("No Matrix", Value::Logical(true)),
            ] {
                if p.get(k).is_none() {
                    p.insert(k, v);
                }
            }
        } else if is_proc(&solvers[i], OUTPUT) {
            bind(solvers, i, "Post Solvers", "CircuitsOutput_init", log)?;
        }
    }
    Ok(())
}

fn slot_of(ctx: &SolverCtx<'_>, id: usize) -> usize {
    ctx.sim.slots.iter().position(|s| s.id == id).expect("every solver has a slot")
}

/// `Matc(cmd, res)` (Load.c, not in the ported files): the printed result;
/// with a leading `nc:` an error gives the empty string, otherwise it is
/// fatal.
fn matc(cmd: &str) -> Result<String, SolverError> {
    match cmd.strip_prefix("nc:") {
        Some(body) => Ok(elmer_sif::matc::matc_eval(body).unwrap_or_default()),
        None => elmer_sif::matc::matc_eval(cmd).map_err(|e| SolverError::fatal("MATC", e)),
    }
}

/// `GetMatcReal(cmd)`: the first printed number.
fn matc_real(cmd: &str) -> Result<f64, SolverError> {
    let s = matc(cmd)?;
    s.split_whitespace()
        .next()
        .and_then(|t| t.parse::<f64>().ok())
        .ok_or_else(|| SolverError::fatal("GetMatcReal", format!("MATC result of {cmd} is not a number: {s:?}")))
}

/// `matc_get_array(name, A, n, n)`: the `n x n` MATC matrix `name`,
/// row-major (`A(i,j)` is the MATC element `(i-1, j-1)`).
/// `var_copy_transpose` (matc/src/variable.c) returns without a word when
/// `var_check` finds no such variable, so the array keeps the zeros it was
/// allocated with (CircuitUtils.F90:1716): a circuit file without
/// `C.n.Mre`/`C.n.Mim` has zero multipliers.
fn matc_array(name: &str, n: usize) -> Result<Vec<f64>, SolverError> {
    if matc_real(&format!("exists(\"{name}\")"))? == 0.0 {
        return Ok(vec![0.0; n * n]);
    }
    let s = matc(name)?;
    let v: Vec<f64> = s
        .split_whitespace()
        .map(|t| t.parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| SolverError::fatal("matc_get_array", format!("{name} is not a numeric matrix")))?;
    if v.len() != n * n {
        return Err(SolverError::fatal(
            "matc_get_array",
            format!("{name} has {} values, expected {n} x {n}", v.len()),
        ));
    }
    Ok(v)
}

/// `CktSym(CId, Suffix)`.
fn ckt_sym(prefix: &str, p: usize, suffix: &str) -> String {
    format!("{prefix}C.{p}.{suffix}")
}

/// Whether the simulation is axially (or cylindrically) symmetric.
fn csymmetry(ctx: &SolverCtx<'_>) -> Result<bool, SolverError> {
    match ctx.simulation_params().string("coordinate system").map(normalize_key) {
        None => Ok(false),
        Some(s) if s == "cartesian" || s == "cartesian 2d" || s == "cartesian 3d" => Ok(false),
        Some(s) if s == "axi symmetric" || s == "cylindric symmetric" => Ok(true),
        Some(s) => Err(unsupported(format!("Coordinate System = {s}"))),
    }
}

/// `GetCircuitModelDepth` (CircuitUtils.F90:515): `Circuit Model Depth`,
/// else 1 (2 pi in axial symmetry). A given depth is divided by `Number of
/// Slices` when the solver is parallel (`Solver % Parallel`, a partitioned
/// run): every partition then holds its own slice.
pub(crate) fn circuit_model_depth(ctx: &SolverCtx<'_>) -> Result<f64, SolverError> {
    if let Some(d) = ctx.creal(ctx.simulation_params(), "circuit model depth")? {
        let slices = ctx.simulation_params().integer("number of slices").unwrap_or(0);
        return Ok(if slices > 1 && ctx.comm.size() > 1 { d / f64::from(slices) } else { d });
    }
    Ok(if csymmetry(ctx)? { 2.0 * std::f64::consts::PI } else { 1.0 })
}

/// The harmonic foil winding's `-i_multiplier * REAL(nofturns) / REAL(j) *
/// coilthickness**(j-1)` (CircuitsAndDynamics.F90:1697): `REAL()` without a
/// kind rounds the number of turns to single precision; the complex rest is
/// double.
fn foil_dof_factor(i_multiplier: Complex64, nofturns: f64, thickness: f64, j: usize) -> Complex64 {
    -i_multiplier * f64::from(nofturns as f32) / j as f64 * thickness.powi(j as i32 - 1)
}

/// The transient foil winding's `-REAL(nofturns) / REAL(j) *
/// coilthickness**(j-1)` (CircuitsAndDynamics.F90:502): here the quotient
/// is a single precision one too.
fn foil_dof_factor_transient(nofturns: f64, thickness: f64, j: usize) -> f64 {
    f64::from(-(nofturns as f32) / j as f32) * thickness.powi(j as i32 - 1)
}

/// `LagrangeMultiplierName(Solver)`: `Lagrange Multiplier Name`, else
/// `Lagrange Multiplier <equation>`, as the FEM solve names it.
pub(crate) fn lagrange_multiplier_name(p: &ParamMap) -> String {
    match p.string("lagrange multiplier name") {
        Some(n) => normalize_key(n),
        None => normalize_key(&format!("lagrange multiplier {}", p.string("equation").unwrap_or(""))),
    }
}

/// The 1-based body of an element (`Element % BodyId`): a bulk element's
/// body, a boundary element's `Body Id` of its BC, else 0.
fn element_body_id(ctx: &SolverCtx<'_>, e: ElemId) -> i32 {
    let tag = ctx.mesh.element(e).tag;
    let b = if (e.0 as usize) < ctx.mesh.n_bulk() {
        ctx.sim.model.body_of_tag(tag)
    } else {
        ctx.sim.model.boundary_body(tag)
    };
    b.map_or(0, |b| b as i32)
}

/// `ElAssocToComp` (CircuitUtils.F90:2402): the element's BC `Component`,
/// else its body among the component's bodies.
fn el_assoc_to_comp(ctx: &SolverCtx<'_>, e: ElemId, comp: &Component) -> bool {
    let bc = if (e.0 as usize) >= ctx.mesh.n_bulk() { ctx.bc_params(e) } else { None };
    if let Some(k) = bc.and_then(|b| b.integer("component")) {
        return k as usize == comp.component_id;
    }
    match &comp.body_ids {
        Some(ids) => ids.contains(&element_body_id(ctx, e)),
        None => false,
    }
}

/// `GetComponentParams(Element)`: the `Component` its BC (else its body)
/// names.
pub(crate) fn component_params<'a>(ctx: &'a SolverCtx<'_>, e: ElemId) -> Result<Option<&'a ParamMap>, SolverError> {
    let entity = if (e.0 as usize) >= ctx.mesh.n_bulk() { ctx.bc_params(e) } else { None };
    let entity = match entity {
        Some(bc) => bc,
        None => ctx.body_params(e).map(|b| b.body).ok_or_else(|| SolverError::fatal("GetCompParams", "Body Parameters not found"))?,
    };
    Ok(match entity.integer("component") {
        Some(i) if i >= 1 => ctx.sim.model.components.get(i as usize - 1),
        _ => None,
    })
}

/// `ElementAreaNoAxisTreatment` (CircuitUtils.F90:2066): the element's
/// measure without the `2 pi r` of axial symmetry.
fn element_area(ctx: &SolverCtx<'_>, e: ElemId) -> Result<f64, SolverError> {
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let mut a = 0.0;
    if ctx.mesh.dim() == 3 {
        let def = elmer_fe::element_type(el.etype.0).map_err(|x| SolverError::fatal("ElementArea", x.to_string()))?;
        let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal("ElementArea", x.to_string()))?;
        let mut status = elmer_fe::metric::MetricStatus::default();
        for t in 0..rule.len() {
            let mut be = elmer_core::BasisEval::default();
            elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be)
                .map_err(|x| SolverError::fatal("ElementArea", x.to_string()))?;
            a += be.det_j * rule.s[t];
        }
        return Ok(a);
    }
    for pt in points(el.etype, &xyz, false)? {
        a += pt.s_detj;
    }
    Ok(a)
}

/// `GetAngularFrequency()` of the circuit procedures (no element): see
/// `bsolver::angular_frequency`.
fn angular_frequency(ctx: &SolverCtx<'_>) -> Result<f64, SolverError> {
    crate::bsolver::angular_frequency(ctx)
}

/// `AddComponentsToBodyLists` (CircuitUtils.F90:815): each active
/// component's `Body` (else `Master Bodies`) gets `Component = <id>`, or
/// its `Master BCs` do.
pub(crate) fn add_components_to_body_lists(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "AddComponentsToBodyList";
    let model = &mut ctx.sim.model;
    for i in 0..model.components.len() {
        let cp = &model.components[i];
        if cp.logical("passive component") == Some(true) {
            continue;
        }
        // `Master Bodies Name` / `Master Boundaries Name` became the integer
        // lists when the model was read (CompleteModelKeywords, elmer-sif).
        let bodies = int_list(cp, "body").or_else(|| int_list(cp, "master bodies"));
        let bcs = if bodies.is_none() { int_list(cp, "master bcs") } else { None };
        let id = i as i32 + 1;
        for (list, sections, what) in [
            (bodies, &mut model.bodies, "Body"),
            (bcs, &mut model.boundary_conditions, "Boundary Condition"),
        ] {
            for b in list.unwrap_or_default() {
                let p = sections
                    .get_mut((b as usize).wrapping_sub(1))
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("{what} parameters not found!")))?;
                match p.integer("component") {
                    Some(k) if k != id => {
                        return Err(SolverError::fatal(CALLER, format!("{what} {b} associated to two components!")));
                    }
                    Some(_) => {}
                    None => {
                        p.insert("Component", Value::Integer(vec![id]));
                    }
                }
            }
        }
    }
    let model = &ctx.sim.model;
    let mut msgs = Vec::new();
    for (i, b) in model.bodies.iter().enumerate() {
        if let Some(j) = b.integer("component") {
            msgs.push(format!("\"Body {}\" associated to \"Component {j}\"", i + 1));
        }
    }
    for (i, b) in model.boundary_conditions.iter().enumerate() {
        if let Some(j) = b.integer("component") {
            msgs.push(format!("\"Boundary Condition {}\" associated to \"Component {j}\"", i + 1));
        }
    }
    for m in msgs {
        ctx.info(CALLER, &m, 5);
    }
    Ok(())
}

/// `SetBoundaryAreasToValueLists` (CircuitUtils.F90:1724): every BC gets
/// its `Boundary Id` and the `Area` of its boundary elements.
fn set_boundary_areas(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let nb = ctx.mesh.n_bulk();
    let nbnd = ctx.mesh.n_boundary();
    let nbcs = ctx.sim.model.boundary_conditions.len();
    if ctx.sim.model.bodies.iter().any(|b| b.get("extruded child bcs").is_some()) {
        return Err(unsupported("Extruded Child BCs"));
    }
    for (i, bc) in ctx.sim.model.boundary_conditions.iter_mut().enumerate() {
        bc.insert("Boundary Id", Value::Integer(vec![i as i32 + 1]));
    }
    let mut nbc = nbcs;
    for t in nb..nb + nbnd {
        nbc = nbc.max(ctx.mesh.element(ElemId(t as u32)).tag.max(0) as usize);
    }
    // `ParallelReduction(nBC, 2)` (CircuitUtils.F90:1755).
    let mut g = [nbc as f64];
    ctx.comm.max_f64(&mut g);
    let nbc = g[0] as usize;
    let mut areas = vec![0.0; nbc];
    for t in nb..nb + nbnd {
        let e = ElemId(t as u32);
        let id = match ctx.bc_params(e) {
            Some(bc) => bc.integer("boundary id").unwrap_or(0),
            None => ctx.mesh.element(e).tag,
        };
        if id > 0 {
            areas[id as usize - 1] += element_area(ctx, e)?;
        }
    }
    // Partial sums over the partition's elements (CircuitUtils.F90:1783-
    // 1787, `CircuitsPartitionedMesh`).
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(&mut areas);
    }
    for bc in ctx.sim.model.boundary_conditions.iter_mut() {
        let id = bc.integer("boundary id").unwrap_or(0);
        bc.insert("Area", Value::real(areas[id as usize - 1]));
    }
    Ok(())
}

/// `FindCircuitASolver` (CircuitUtils.F90:1184), harmonic: the declared
/// host, else the first `MagnetoDynamics2DHarmonic` or
/// `WhitneyAVHarmonicSolver` procedure, else the first solver with
/// `Export Lagrange Multiplier`. Returns its 0-based index.
fn find_circuit_asolver(ctx: &SolverCtx<'_>, me: usize, harmonic: bool, caller: &str) -> Result<usize, SolverError> {
    let solvers = &ctx.sim.model.solvers;
    if let (Some(h), _) = find_circuit_host(solvers, me, caller)? {
        ctx.info(caller, &format!("Circuit equations attached to solver {}", h + 1), 6);
        return Ok(h);
    }
    for (i, s) in solvers.iter().enumerate() {
        let Some((l, e)) = elmer_solver::solver::procedure_of(s) else { continue };
        let sname = format!("{l} {e}");
        let hit = if harmonic {
            sname.contains("MagnetoDynamics2DHarmonic") || sname.contains("WhitneyAVHarmonicSolver")
        } else if sname.contains("MagnetoDynamics2D") {
            // The harmonic solver's name contains the transient one's.
            !sname.contains("MagnetoDynamics2DHarmonic")
        } else {
            sname.contains("WhitneyAVSolver")
        };
        if hit {
            ctx.info(
                caller,
                &format!("Circuit equations attached to solver {} found by its \"Procedure\". Give \"Master Solver\" to be explicit.", i + 1),
                6,
            );
            return Ok(i);
        }
    }
    match solvers.iter().position(|s| s.get("export lagrange multiplier").is_some()) {
        Some(i) => {
            ctx.info(caller, &format!("Circuit equations attached to solver {}, found by \"Export Lagrange Multiplier\"", i + 1), 6);
            Ok(i)
        }
        None => Err(SolverError::fatal("FindSolverWithKey", "Export Lagrange Multiplier keyword not found in any of the solvers!")),
    }
}

/// `isComponentName`.
fn is_component_name(name: &str) -> bool {
    name.starts_with("i_component(") || name.starts_with("v_component(") || name.starts_with("phi_component(")
}

/// The component id between the brackets of a component variable name
/// (`READ(name(ibracket+1:j-1),*) CompId`).
fn component_id_of(name: &str) -> Result<usize, SolverError> {
    let open = name.find('(').unwrap_or(name.len());
    let rest = &name[(open + 1).min(name.len())..];
    let close = rest.find(')').unwrap_or(rest.len());
    rest[..close]
        .trim()
        .parse::<usize>()
        .ok()
        .filter(|&k| k >= 1)
        .ok_or_else(|| SolverError::fatal("Circuits_Init()", format!("Cannot read the component of circuit variable {name}")))
}

/// `AddVariableToCircuit` (CircuitUtils.F90:2138).
fn add_variable_to_circuit(circuit: &mut Circuit, v: usize, tot_n: &mut usize, k: usize, npes: usize) -> Result<(), SolverError> {
    let harmonic = circuit.harmonic;
    let cv = &mut circuit.variables[v];
    // Partition 0 for the first circuit, the last for the others
    // (CircuitUtils.F90:2167-2171): 0 in a serial run.
    cv.owner = if k == 1 { 0 } else { npes as i32 - 1 };
    if circuit.use_perm {
        let id = *circuit
            .perm
            .get(*tot_n)
            .ok_or_else(|| SolverError::fatal("AddVariableToCircuit", "circuit permutation vector too short"))?;
        cv.value_id = id as usize;
        if harmonic {
            cv.im_value_id = cv.value_id + 1;
        }
    } else {
        cv.value_id = *tot_n + 1;
        if harmonic {
            cv.im_value_id = *tot_n + 2;
        }
    }
    *tot_n += if harmonic { 2 * cv.dofs } else { cv.dofs };
    Ok(())
}

/// The circuit solver's build (the `BuiltNm < 0` block of
/// CircuitsAndDynamicsHarmonic, or of CircuitsAndDynamics in a transient
/// run).
fn build(ctx: &mut SolverCtx<'_>, sid: usize, harmonic: bool) -> Result<(), SolverError> {
    let caller = if harmonic { HARMONIC } else { TRANSIENT };
    if harmonic {
        ctx.info(caller, "Initializing electric circuits for harmonic simulation", 6);
    } else {
        ctx.info(caller, "Initializing electric circuits for transient simulation", 6);
    }
    // `Solver % Parallel`: a partitioned run (a `Single Mesh` run reaches
    // here with a serial communicator).
    let parallel = ctx.comm.size() > 1;
    let dim = ctx.mesh.dim();
    if parallel {
        if !harmonic {
            return Err(unsupported("transient circuits in parallel"));
        }
        if dim != 2 {
            return Err(unsupported(format!("circuits on a {dim}D mesh in parallel")));
        }
        if ctx.sim.halo_elements().is_some() {
            return Err(unsupported("circuits with halo elements in parallel"));
        }
        ctx.info(caller, "Assuming parallel electric circuits", 12);
    } else {
        ctx.info(caller, "Assuming serial electric circuits", 12);
    }
    if dim != 2 && dim != 3 {
        return Err(unsupported(format!("circuits on a {dim}D mesh")));
    }
    if ctx.sim.model.boundary_conditions.iter().any(|bc| bc.0.keys().any(|k| k.starts_with("periodic bc") || k.starts_with("anti periodic bc"))) {
        return Err(unsupported("circuits with periodic boundaries"));
    }
    if ctx.params().logical("extruded child bc electrode") == Some(true) {
        return Err(unsupported("Extruded Child BC Electrode"));
    }
    add_components_to_body_lists(ctx)?;
    let me = sid - 1;
    let a = find_circuit_asolver(ctx, me, harmonic, caller)?;
    let a_params = &ctx.sim.model.solvers[a];
    let (a_lib, a_entry) = match (dim, harmonic) {
        (3, true) => ("MagnetoDynamics", "WhitneyAVHarmonicSolver"),
        (3, false) => ("MagnetoDynamics", "WhitneyAVSolver"),
        (_, true) => ("MagnetoDynamics2D", "MagnetoDynamics2DHarmonic"),
        _ => ("MagnetoDynamics2D", "MagnetoDynamics2D"),
    };
    if !elmer_solver::solver::procedure_of(a_params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(a_lib) && e.eq_ignore_ascii_case(a_entry))
    {
        return Err(unsupported(format!("circuits on a solver other than {a_entry}")));
    }
    if dim == 3 {
        for k in ["use piola transform", "quadratic approximation"] {
            if a_params.logical(k) == Some(true) {
                return Err(unsupported(format!("3D circuits with '{k}'")));
            }
        }
    }
    for k in ["eigen analysis", "electrodynamics model"] {
        if ctx.sim.slots[slot_of(ctx, a + 1)].params.logical(k) == Some(true) {
            return Err(unsupported(format!("circuits with '{k}'")));
        }
    }
    let mult_name = lagrange_multiplier_name(&ctx.sim.slots[slot_of(ctx, a + 1)].params);
    // CheckCircuitMultiplierUnique.
    for other in ctx.sim.circuits.models.values() {
        if other.solver_id == sid || other.asolver_id.is_none() || other.mult_name != mult_name {
            continue;
        }
        if other.asolver_id == Some(a + 1) {
            return Err(SolverError::fatal(
                caller,
                format!("Solvers {} and {sid} both put circuits on solver {}", other.solver_id, a + 1),
            ));
        }
        return Err(SolverError::fatal(
            caller,
            format!(
                "Circuit solvers {} and {sid} share the Lagrange multiplier \"{mult_name}\". Give the A solvers distinct \"Lagrange Multiplier Name\".",
                other.solver_id
            ),
        ));
    }
    // SetCircuitMatcPrefix.
    let prefix = match ctx.params().string("circuit namespace").map(|s| s.trim().to_string()) {
        Some(ns) if !ns.is_empty() => {
            let p = if ns.ends_with('.') { ns } else { format!("{ns}.") };
            ctx.info(caller, &format!("Reading circuit definitions from MATC namespace: {p}"), 5);
            p
        }
        _ => String::new(),
    };
    let n_circuits = matc_real(&format!("{prefix}Circuits"))?.round();
    if n_circuits < 0.0 {
        return Err(SolverError::fatal("AllocateCircuitList", "negative number of circuits"));
    }
    set_boundary_areas(ctx)?;

    let mut model = CircuitModel {
        solver_id: sid,
        asolver_id: Some(a + 1),
        harmonic,
        parallel,
        mult_name,
        matc_prefix: prefix.clone(),
        ..Default::default()
    };
    let mut tot_n = 0;
    for p in 1..=n_circuits as usize {
        let n = matc_real(&ckt_sym(&prefix, p, "variables"))?.round().max(0.0) as usize;
        let mut c = Circuit {
            n,
            names: vec![String::new(); n],
            source: vec![String::new(); n],
            perm: vec![0; n],
            harmonic,
            parallel,
            a: vec![0.0; n * n],
            b: vec![0.0; n * n],
            mre: vec![0.0; n * n],
            mim: vec![0.0; n * n],
            variables: vec![CircuitVariable::default(); n],
            ..Default::default()
        };
        // CountNofCircComponents, then ReadCircuitVariables.
        for (i, name) in c.names.iter_mut().enumerate() {
            *name = matc(&ckt_sym(&prefix, p, &format!("name.{}", i + 1)))?;
        }
        let mut ids = Vec::new();
        for name in &c.names {
            if is_component_name(name) {
                let id = component_id_of(name)?;
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        c.components = vec![Component::default(); ids.len()];
        read_circuit_variables(ctx, &mut c)?;
        read_components(ctx, &mut c, p, &mut tot_n)?;
        add_component_values_to_lists(ctx, &c)?;
        for i in 0..n {
            if !(c.variables[i].is_ivar || c.variables[i].is_vvar) {
                add_variable_to_circuit(&mut c, i, &mut tot_n, p, ctx.comm.size())?;
            }
        }
        // ReadCoefficientMatrices.
        c.a = matc_array(&ckt_sym(&prefix, p, "A"), n)?;
        c.b = matc_array(&ckt_sym(&prefix, p, "B"), n)?;
        if harmonic {
            c.mre = matc_array(&ckt_sym(&prefix, p, "Mre"), n)?;
            c.mim = matc_array(&ckt_sym(&prefix, p, "Mim"), n)?;
        }
        // ReadPermutationVector.
        for (i, k) in c.perm.iter_mut().enumerate() {
            *k = matc_real(&ckt_sym(&prefix, p, &format!("perm({i})")))?.round() as i64;
        }
        if c.perm.iter().any(|&k| k != 0) {
            c.use_perm = true;
            ctx.info("ReadPermutationVector", &format!("Found Permutation vector for circuit {p}"), 4);
        }
        // ReadCircuitSources.
        for (i, src) in c.source.iter_mut().enumerate() {
            *src = matc(&format!("nc:{}", ckt_sym(&prefix, p, &format!("source.{}", i + 1))))?;
        }
        model.circuits.push(c);
    }
    model.circuit_tot_n = tot_n;
    check_component_variables(ctx)?;
    check_circuit_sources(ctx, &model)?;
    build_component_element_lists(ctx, &mut model);
    circuits_summary(ctx, &model);
    if !harmonic {
        check_transient_components(ctx, &model)?;
    }
    matrix_init(ctx, &mut model, a)?;
    ctx.sim.circuits.models.insert(sid, model);
    Ok(())
}

/// `ReadCircuitVariables` (CircuitUtils.F90:1575).
fn read_circuit_variables(ctx: &SolverCtx<'_>, c: &mut Circuit) -> Result<(), SolverError> {
    let mut comp_ind = 0;
    for i in 0..c.n {
        let name = c.names[i].clone();
        let cv = &mut c.variables[i];
        cv.is_ivar = false;
        cv.is_vvar = false;
        cv.component = None;
        if !is_component_name(&name) {
            cv.dofs = 1;
            cv.pdofs = 0;
            cv.body_id = 0;
            continue;
        }
        let id = component_id_of(&name)?;
        cv.body_id = id as i32;
        let k = match c.components.iter().position(|comp| comp.component_id == id) {
            Some(k) => k,
            None => {
                comp_ind += 1;
                comp_ind - 1
            }
        };
        c.components[k].component_id = id;
        if name.starts_with("i_component(") {
            cv.is_ivar = true;
            cv.component = Some(k);
            c.components[k].ivar = Some(i);
        } else if name.starts_with("v_component(") {
            // With London Equations the component's phi_component takes the
            // place of its v_component, which is then a plain circuit
            // variable.
            let london = ctx.sim.model.components.get(id - 1).and_then(|p| p.logical("london equations")) == Some(true);
            if london {
                cv.dofs = 1;
                cv.pdofs = 0;
                cv.body_id = 0;
            } else {
                cv.is_vvar = true;
                cv.component = Some(k);
                c.components[k].vvar = Some(i);
            }
        } else {
            // phi_component(: the node flux drives the a-formulation,
            // (beta a, phi') + phi (beta grad phi_0, grad phi') = i.
            cv.is_vvar = true;
            cv.component = Some(k);
            c.components[k].vvar = Some(i);
        }
    }
    Ok(())
}

/// `ReadComponents` (CircuitUtils.F90:1818) with `AddVariableToCircuit`
/// of each component's current and voltage.
fn read_components(ctx: &mut SolverCtx<'_>, c: &mut Circuit, p: usize, tot_n: &mut usize) -> Result<(), SolverError> {
    const CALLER: &str = "Circuits_Init";
    ctx.info("ReadComponents", &format!("Reading component: {p}"), 20);
    for k in 0..c.components.len() {
        let id = c.components[k].component_id;
        let cp = ctx
            .sim
            .model
            .components
            .get(id.wrapping_sub(1))
            .cloned()
            .ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found!"))?;
        let comp = &mut c.components[k];
        comp.body_ids = int_list(&cp, "body").or_else(|| int_list(&cp, "master bodies"));
        let (Some(iv), Some(vv)) = (comp.ivar, comp.vvar) else {
            let what = if comp.ivar.is_none() { "Current" } else { "Voltage" };
            return Err(SolverError::fatal(CALLER, format!("{what} Circuit Variable is not found for Component {id}")));
        };
        match cp.string("coil type") {
            Some(t) => {
                comp.coil_type = normalize_key(t);
                comp.component_type = "coil".into();
            }
            None => {
                ctx.info(CALLER, &format!("Component {id} is not a coil. Checking if it has a component type."), 7);
                let comp = &mut c.components[k];
                comp.component_type = normalize_key(
                    cp.string("component type").ok_or_else(|| SolverError::fatal(CALLER, "Component Type not found!"))?,
                );
            }
        }
        let creal = |key: &str| ctx.creal(&cp, key);
        let i_re = creal("current multiplier re")?.unwrap_or(0.0);
        let i_im = creal("current multiplier im")?.unwrap_or(0.0);
        let vf = creal("circuit equation voltage factor")?.unwrap_or(1.0);
        let comp = &mut c.components[k];
        comp.i_multiplier_re = i_re;
        comp.i_multiplier_im = i_im;
        comp.voltage_factor = vf;
        comp.el_boundaries = int_list(&cp, "electrode boundaries");
        let coil_type = comp.coil_type.clone();
        let (idofs, vdofs, ipdofs, vpdofs) = if comp.component_type == "resistor" {
            (1, 1, 0, 0)
        } else {
            match coil_type.as_str() {
                "stranded" => {
                    let turns = ctx
                        .creal(&cp, "number of turns")?
                        .ok_or_else(|| SolverError::fatal(CALLER, "Number of Turns not found!"))?;
                    let el_area = electrode_area(ctx, &cp, &c.components[k], k)?;
                    let thickness = ctx.creal(&cp, "coil thickness")?.unwrap_or(1.0);
                    let symmetry = ctx.creal(&cp, "symmetry coefficient")?.unwrap_or(1.0);
                    let comp = &mut c.components[k];
                    comp.nofturns = turns;
                    comp.el_area = el_area;
                    comp.coil_thickness = thickness;
                    comp.symmetry_coeff = symmetry;
                    comp.n_j = comp.coil_thickness * comp.nofturns / comp.el_area;
                    (1, 1, 0, 0)
                }
                "massive" => (1, 1, 0, 0),
                "foil winding" => {
                    let polord = cp.integer("foil winding voltage polynomial order").unwrap_or(2);
                    if polord < 0 {
                        return Err(SolverError::fatal(CALLER, "negative Foil Winding Voltage Polynomial Order"));
                    }
                    let thickness = ctx
                        .creal(&cp, "coil thickness")?
                        .ok_or_else(|| SolverError::fatal(CALLER, "Coil Thickness not found!"))?;
                    let turns = ctx
                        .creal(&cp, "number of turns")?
                        .ok_or_else(|| SolverError::fatal(CALLER, "Number of Turns not found!"))?;
                    let el_area = electrode_area(ctx, &cp, &c.components[k], k)?;
                    let comp = &mut c.components[k];
                    comp.polord = polord;
                    comp.coil_thickness = thickness;
                    comp.nofturns = turns;
                    comp.el_area = el_area;
                    comp.n_j = comp.nofturns / comp.el_area;
                    let polord = polord as usize;
                    (1, polord + 2, 0, polord + 1)
                }
                // ReadComponents sets no dofs for another coil type, which
                // the assembly later finds fatal.
                t => return Err(unsupported(format!("Coil Type '{t}'"))),
            }
        };
        c.variables[iv].dofs = idofs;
        c.variables[iv].pdofs = ipdofs;
        c.variables[vv].dofs = vdofs;
        c.variables[vv].pdofs = vpdofs;
        add_variable_to_circuit(c, iv, tot_n, p, ctx.comm.size())?;
        add_variable_to_circuit(c, vv, tot_n, p, ctx.comm.size())?;
    }
    Ok(())
}

/// `Electrode Area` of a stranded or foil winding component, else
/// `ComputeElectrodeArea` (CircuitUtils.F90:1995) in 2D: the area of the
/// circuit solver's active elements of the component, without the axial
/// `2 pi r`, which is then written to the component as `Electrode Area`.
fn electrode_area(ctx: &mut SolverCtx<'_>, cp: &ParamMap, comp: &Component, k: usize) -> Result<f64, SolverError> {
    if let Some(a) = ctx.creal(cp, "electrode area")? {
        return Ok(a);
    }
    if ctx.mesh.dim() == 3 {
        // The `Area` of the first `Electrode Boundaries` BC
        // (SetBoundaryAreasToValueLists).
        const WHO: &str = "ComputeElectrodeArea";
        let bcs = comp.el_boundaries.as_ref().ok_or_else(|| SolverError::fatal(WHO, "Electrode Boundaries not found"))?;
        let id = bcs.first().copied().unwrap_or(0);
        let bc = (id >= 1)
            .then(|| ctx.sim.model.boundary_conditions.get(id as usize - 1))
            .flatten()
            .ok_or_else(|| SolverError::fatal(WHO, format!("BCid is beyond range: {id}")))?;
        let area = bc.real("area").ok_or_else(|| SolverError::fatal(WHO, "\"Area\" not found!"))?;
        ctx.info(
            "Circuits_Init",
            &format!("Component {} \"Electrode Area\" is {}", k + 1, elmer_solver::fortran_fmt::es(area, 12, 5)),
            10,
        );
        return Ok(area);
    }
    let elems: Vec<ElemId> = ctx.active_elements().collect();
    let mut area = 0.0;
    for e in elems {
        if el_assoc_to_comp(ctx, e, comp) {
            area += element_area(ctx, e)?;
        }
    }
    // `ParallelReduction(Comp % ElArea)` (CircuitUtils.F90:2026-2028).
    if ctx.comm.size() > 1 {
        let mut a = [area];
        ctx.comm.sum_f64(&mut a);
        area = a[0];
    }
    if let Some(p) = ctx.sim.model.components.get_mut(comp.component_id - 1) {
        p.insert("Electrode Area", Value::real(area));
    }
    ctx.info(
        "Circuits_Init",
        &format!("Component {} \"Electrode Area\" is {}", k + 1, elmer_solver::fortran_fmt::es(area, 12, 5)),
        10,
    );
    Ok(area)
}

/// `AddComponentValuesToLists` (CircuitUtils.F90:2197): the circuit
/// variable ids and dofs (and `Stranded Coil N_j`) into the components.
fn add_component_values_to_lists(ctx: &mut SolverCtx<'_>, c: &Circuit) -> Result<(), SolverError> {
    for comp in &c.components {
        let (iv, vv) = (&c.variables[comp.ivar.expect("ivar")], &c.variables[comp.vvar.expect("vvar")]);
        let cp = ctx
            .sim
            .model
            .components
            .get_mut(comp.component_id - 1)
            .ok_or_else(|| SolverError::fatal("Circuits_Init", "Component Parameters not found!"))?;
        cp.insert("Circuit Voltage Variable Id", Value::Integer(vec![vv.value_id as i32]));
        cp.insert("Circuit Voltage Variable dofs", Value::Integer(vec![vv.dofs as i32]));
        cp.insert("Circuit Current Variable Id", Value::Integer(vec![iv.value_id as i32]));
        cp.insert("Circuit Current Variable dofs", Value::Integer(vec![iv.dofs as i32]));
        if comp.coil_type == "stranded" || comp.coil_type == "foil winding" {
            cp.insert("Stranded Coil N_j", Value::real(comp.n_j));
        }
    }
    Ok(())
}

/// `CheckComponentVariables` (CircuitUtils.F90:920).
fn check_component_variables(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "CheckComponentVariables";
    let mut missing = 0;
    for (i, cp) in ctx.sim.model.components.iter().enumerate() {
        if cp.logical("passive component") == Some(true) {
            continue;
        }
        let Some(t) = cp.string("coil type") else { continue };
        let key = match normalize_key(t).as_str() {
            "stranded" => "Circuit Current Variable Id",
            "massive" | "foil winding" => "Circuit Voltage Variable Id",
            _ => continue,
        };
        if cp.get(key).is_none() {
            ctx.warn(
                CALLER,
                &format!("Component {} has a coil type but is not used by any circuit, so it has no: {key}", i + 1),
            );
            missing += 1;
        }
    }
    if missing > 0 {
        ctx.warn(CALLER, &format!("Could not find variables for {missing} coils!"));
        let count = ctx.sim.model.solvers.iter().filter(|s| claims_model(s)).count();
        if count > 1 {
            ctx.warn(CALLER, &format!("This run has {count} circuit solvers, so these may yet be picked up by another one"));
        } else {
            return Err(SolverError::fatal(CALLER, "Check your circuit settings!"));
        }
    }
    Ok(())
}

/// `CheckCircuitSources` (CircuitUtils.F90:2772).
fn check_circuit_sources(ctx: &SolverCtx<'_>, model: &CircuitModel) -> Result<(), SolverError> {
    const CALLER: &str = "CheckCircuitSources";
    let params = ctx.params();
    let bf = ctx.sim.model.body_forces.first();
    let present = |k: &str| params.get(k).is_some() || bf.is_some_and(|b| b.get(k).is_some());
    let mut missing = 0;
    for (p, c) in model.circuits.iter().enumerate() {
        for s in &c.source {
            if s.trim().is_empty() {
                continue;
            }
            // Harmonic: either part is enough.
            let found = if c.harmonic { present(&format!("{s} re")) || present(&format!("{s} im")) } else { present(s) };
            if found {
                ctx.info(CALLER, &format!("Circuit {} source \"{s}\" found", p + 1), 8);
            } else {
                missing += 1;
                ctx.warn(
                    CALLER,
                    &format!("Circuit {} names a source \"{s}\" that is in neither the circuit solver section nor \"Body Force 1\"!", p + 1),
                );
            }
        }
    }
    if missing > 0 {
        ctx.warn(CALLER, &format!("{missing} circuit source(s) will be taken as zero."));
    }
    Ok(())
}

/// `BuildComponentElementLists` (CircuitUtils.F90:2694): each component's
/// active and boundary elements, ascending.
fn build_component_element_lists(ctx: &SolverCtx<'_>, model: &mut CircuitModel) {
    let active: Vec<ElemId> = ctx.active_elements().collect();
    let nb = ctx.mesh.n_bulk();
    let bnd: Vec<ElemId> = (nb..nb + ctx.mesh.n_boundary()).map(|t| ElemId(t as u32)).collect();
    let (mut tot_a, mut tot_b) = (0, 0);
    for c in &mut model.circuits {
        for comp in &mut c.components {
            comp.elem_idx = active.iter().copied().filter(|&e| el_assoc_to_comp(ctx, e, comp)).collect();
            comp.bc_elem_idx = bnd.iter().copied().filter(|&e| el_assoc_to_comp(ctx, e, comp)).collect();
            tot_a += comp.elem_idx.len();
            tot_b += comp.bc_elem_idx.len();
        }
    }
    ctx.info(
        "BuildComponentElementLists",
        &format!(
            "Element lists built for the components: {tot_a} bulk and {tot_b} boundary elements out of {} and {}",
            active.len(),
            bnd.len()
        ),
        8,
    );
}

/// `CircuitsSummary` (CircuitUtils.F90:2887), 2D: a table of the
/// components at output level 5. `InfoActive(5)` is taken from `Max Output
/// Level` (10 when not given).
fn circuits_summary(ctx: &SolverCtx<'_>, model: &CircuitModel) {
    const CALLER: &str = "CircuitsSummary";
    if ctx.simulation_params().integer("max output level").unwrap_or(10) < 5 {
        return;
    }
    let a = |s: &str, w: usize| -> String {
        let s: String = s.chars().take(w).collect();
        format!("{s:>w$}")
    };
    // `A` of a CHARACTER(LEN=w) variable: padded on the right.
    let field = |s: &str, w: usize| -> String {
        let s: String = s.chars().take(w).collect();
        format!("{s:<w$}")
    };
    ctx.info(CALLER, "Resolved circuit model:", 5);
    for (p, c) in model.circuits.iter().enumerate() {
        ctx.info(CALLER, &format!("Circuit {}: {} variables, {} components", p + 1, c.n, c.components.len()), 5);
        if c.components.is_empty() {
            continue;
        }
        let hdr = format!(
            "{}  {}{}{}{}{}{}{}  {}{}",
            a("comp", 6),
            a("type            ", 16),
            a("elems", 7),
            a("bcs", 7),
            a("Wsupp", 8),
            a("ElArea", 14),
            a("N_j", 14),
            a("turns", 14),
            a("resistance  ", 12),
            a("  owner i/v", 11)
        );
        ctx.info(CALLER, &hdr, 5);
        for comp in &c.components {
            let ctype = if comp.coil_type.is_empty() { &comp.component_type } else { &comp.coil_type };
            let (mut n_elem, mut n_bc) = (comp.elem_idx.len(), comp.bc_elem_idx.len());
            // Partial counts on a partitioned mesh (CircuitUtils.F90:2964-
            // 2968); the 3D support count is not reached in parallel.
            if ctx.comm.size() > 1 {
                let mut v = [n_elem as f64, n_bc as f64];
                ctx.comm.sum_f64(&mut v);
                (n_elem, n_bc) = (v[0].round() as usize, v[1].round() as usize);
            }
            let cp = ctx.sim.model.components.get(comp.component_id - 1);
            let cres = if cp.is_some_and(|p| p.get("resistance").is_some()) {
                "keyword"
            } else if comp.coil_type == "massive" {
                "conductance"
            } else {
                "integrated"
            };
            // Only massive and foil winding coils are gated by HasSupport,
            // and only in 3D.
            let check_support = ctx.mesh.dim() == 3 && (comp.coil_type == "massive" || comp.coil_type == "foil winding");
            let have_w = crate::wsolve::w_potential_var(ctx).is_some();
            let csupp = if !check_support || n_elem == 0 {
                "       -".to_string()
            } else if !have_w {
                "     n/a".to_string()
            } else {
                let mut n_supp = 0;
                for &e in &comp.elem_idx {
                    if has_support(ctx, e).unwrap_or(false) {
                        n_supp += 1;
                    }
                }
                format!("{n_supp:>8}")
            };
            let owner = format!("{:>5}/{}", c.variables[comp.ivar.expect("ivar")].owner, c.variables[comp.vvar.expect("vvar")].owner);
            let es = |v: f64| elmer_solver::fortran_fmt::es(v, 14, 4);
            let row = format!(
                "{:>6}  {}{:>7}{:>7}{}{}{}{}  {}{}",
                comp.component_id,
                field(ctype, 16),
                n_elem,
                n_bc,
                csupp,
                es(comp.el_area),
                es(comp.n_j),
                es(comp.nofturns),
                field(cres, 12),
                field(&owner, 11)
            );
            ctx.info(CALLER, row.trim_end(), 5);
            if n_elem + n_bc == 0 && (comp.body_ids.is_some() || comp.el_boundaries.is_some()) {
                ctx.warn(
                    CALLER,
                    &format!("Component {} is associated to bodies or boundaries but matches no element!", comp.component_id),
                );
            }
            if comp.component_type != "resistor" && n_bc > 0 && !model.harmonic {
                ctx.warn(
                    CALLER,
                    &format!(
                        "Component {} has boundary elements, but the transient assembly only visits bulk elements!",
                        comp.component_id
                    ),
                );
            }
        }
    }
}

/// `CheckTransientComponents` (CircuitUtils.F90:2845): a component given
/// only by `Master BCs` is fatal in a transient run.
fn check_transient_components(ctx: &SolverCtx<'_>, model: &CircuitModel) -> Result<(), SolverError> {
    const CALLER: &str = "CheckTransientComponents";
    for c in &model.circuits {
        for comp in &c.components {
            let Some(cp) = ctx.sim.model.components.get(comp.component_id - 1) else { continue };
            if cp.get("body").is_some() || cp.get("master bodies").is_some() || cp.get("master bcs").is_none() {
                continue;
            }
            let id = comp.component_id;
            ctx.warn(
                CALLER,
                &format!("Component {id} is defined through \"Master BCs\", which only the harmonic circuit solver assembles."),
            );
            return Err(SolverError::fatal(CALLER, format!("Transient circuits do not support \"Master BCs\" for component {id}!")));
        }
    }
    Ok(())
}

/// The FEM solver's 1-based equation indices of an element's nodes
/// (`PS(Indexes(p))`), 0 where the node is outside the solver.
fn element_ps(ctx: &SolverCtx<'_>, perm: &[u32], e: ElemId) -> Vec<usize> {
    ctx.mesh
        .element(e)
        .nodes
        .iter()
        .map(|&n| match perm.get(n as usize) {
            Some(&s) if s != NO_DOF => s as usize + 1,
            _ => 0,
        })
        .collect()
}

/// 3D: the FEM solver's 1-based equation indices of an element's dofs
/// (`PS(Indexes(1:nd))` of `GetElementDOFs(Indexes, Element, ASolver)`),
/// its `nn` nodal ones first, 0 where a dof is outside the solver.
fn element_dof_ps(ctx: &SolverCtx<'_>, a_ix: usize, e: ElemId) -> Result<Vec<usize>, SolverError> {
    let d = ctx.sim.slots[a_ix]
        .solver_dofs()
        .ok_or_else(|| SolverError::fatal("CircuitsAndDynamics", "the ASolver has no edge dofs"))?;
    let mut out = Vec::new();
    d.element_slots(e, &mut out);
    Ok(out.iter().map(|&s| if s == NO_DOF { 0 } else { s as usize + 1 }).collect())
}

/// `HasSupport` (CircuitUtils.F90:2511), 3D: whether the wire direction
/// potential (`GetWPotentialVar`) is nonzero at a node of the element;
/// true without one.
fn has_support(ctx: &SolverCtx<'_>, e: ElemId) -> Result<bool, SolverError> {
    match crate::wsolve::w_potential_var(ctx) {
        None => Ok(true),
        Some(id) => Ok(crate::wsolve::local_field_of(ctx, id, e)?.iter().any(|&w| w != 0.0)),
    }
}

/// `nm`, the FEM solver's matrix rows, and its permutation.
fn asolver_system(ctx: &SolverCtx<'_>, a_ix: usize, harmonic: bool) -> Result<(usize, std::sync::Arc<[u32]>), SolverError> {
    let slot = &ctx.sim.slots[a_ix];
    if slot.solver_dofs().is_some() && ctx.mesh.dim() != 3 {
        return Err(unsupported("circuits on a solver with non-nodal dofs"));
    }
    let perm = slot.perm.clone().ok_or_else(|| SolverError::fatal("Circuits_MatrixInit", "ASolver not found!"))?;
    let dofs = slot.variable.map(|v| ctx.sim.vars.by_id(v).dofs).unwrap_or(0);
    if let Some(d) = slot.solver_dofs() {
        // The edge layout: `Matrix % NumberOfRows` over all its dofs.
        if harmonic && dofs != 2 {
            return Err(unsupported("circuits on a solver that is not complex two-component"));
        }
        if !harmonic && dofs != 1 {
            return Err(unsupported("transient circuits on a solver that is not one-component"));
        }
        return Ok((d.perm().n_slots * dofs, perm));
    }
    if harmonic && dofs != 2 {
        return Err(unsupported("circuits on a solver that is not complex two-component"));
    }
    if !harmonic && dofs != 1 {
        return Err(unsupported("transient circuits on a solver that is not one-component"));
    }
    let n = perm.iter().filter(|&&s| s != NO_DOF).count();
    Ok((n * dofs, perm))
}

/// `Circuits_MatrixInit` (CircuitUtils.F90:3779): the structure of the
/// circuit matrix, `CreateBasicCircuitEquations` and
/// `CreateComponentEquations` with `CreateComponentElements`.
fn matrix_init(ctx: &SolverCtx<'_>, model: &mut CircuitModel, a: usize) -> Result<(), SolverError> {
    let a_ix = slot_of(ctx, a + 1);
    let harm = model.harmonic;
    let (nm, perm) = asolver_system(ctx, a_ix, harm)?;
    let n = nm + model.circuit_tot_n;
    let mut rows: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); n];
    // CreateMatElement at 1-based (row, col): the 2x2 block when harmonic.
    let mut create = |r: usize, c: usize| -> Result<(), SolverError> {
        let w = if harm { 1 } else { 0 };
        if r == 0 || c == 0 || r + w > n || c + w > n {
            return Err(SolverError::fatal("Circuits_MatrixInit", "circuit matrix index out of range"));
        }
        if harm {
            for (dr, dc) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                rows[r - 1 + dr].insert((c - 1 + dc) as u32);
            }
        } else {
            rows[r - 1].insert((c - 1) as u32);
        }
        Ok(())
    };
    // AddIndex and ReIndex.
    let add_index = |j: usize| if harm { 2 * j } else { j };
    let re_index = |j: usize| if harm { 2 * j - 1 } else { j };
    let me = ctx.comm.rank() as i32;
    for c in &model.circuits {
        for (i, cv) in c.variables.iter().enumerate() {
            // Only the owner holds a basic circuit row in parallel
            // (CreateBasicCircuitEquations, CircuitUtils.F90:3316-3318).
            if model.parallel && cv.owner != me {
                continue;
            }
            let row = cv.value_id + nm;
            for (j, cw) in c.variables.iter().enumerate() {
                if c.a[i * c.n + j] != 0.0 || c.b[i * c.n + j] != 0.0 {
                    create(row, cw.value_id + nm)?;
                }
            }
        }
    }
    // CreateComponentEquations.
    for c in &model.circuits {
        for comp in &c.components {
            let cvar = &c.variables[comp.vvar.expect("vvar")];
            let vvar = cvar.value_id + nm;
            let ivar = c.variables[comp.ivar.expect("ivar")].value_id + nm;
            if comp.component_type == "resistor" {
                create(vvar, ivar)?;
                create(vvar, vvar)?;
                continue;
            }
            match comp.coil_type.as_str() {
                "stranded" | "massive" => {
                    create(vvar, ivar)?;
                    create(vvar, vvar)?;
                }
                "foil winding" => {
                    for j in 0..=cvar.pdofs {
                        // V = V0 + V1*alpha + V2*alpha^2 + ...
                        create(vvar, vvar + add_index(j))?;
                        if j != 0 {
                            // The pdof rows: I(Vi) - I = 0.
                            create(vvar + add_index(j), ivar)?;
                            for jj in 1..=cvar.pdofs {
                                create(vvar + add_index(j), vvar + add_index(jj))?;
                            }
                        }
                    }
                }
                _ => {}
            }
            // CreateComponentElements, over ElemIdx and then BCElemIdx
            // backwards; HasSupport is true in 2D.
            if ctx.mesh.dim() == 3 {
                // The edge dofs `p = nn+1..nd` of each element; `Done` by
                // dof.
                let mut done = vec![false; nm / if harm { 2 } else { 1 } + 1];
                for &e in comp.elem_idx.iter().rev().chain(comp.bc_elem_idx.iter().rev()) {
                    let nn = ctx.mesh.element(e).nodes.len();
                    let ps = element_dof_ps(ctx, a_ix, e)?;
                    if ps.contains(&0) {
                        return Err(unsupported("a coil dof outside the FEM solver (Perm = 0)"));
                    }
                    match comp.coil_type.as_str() {
                        "stranded" | "massive" => {
                            if comp.coil_type == "massive" && !has_support(ctx, e)? {
                                continue;
                            }
                            for &k in &ps[nn..] {
                                if done[k] {
                                    continue;
                                }
                                done[k] = true;
                                let j = re_index(k);
                                if comp.coil_type == "stranded" {
                                    create(vvar, j)?;
                                    create(j, ivar)?;
                                } else {
                                    create(vvar, j)?;
                                    create(j, vvar)?;
                                }
                            }
                        }
                        "foil winding" => {
                            if !has_support(ctx, e)? {
                                continue;
                            }
                            let tot = cvar.pdofs - 1;
                            for t in 0..=tot {
                                let test = add_index(t + 1) + cvar.value_id;
                                for v in 0..=tot {
                                    create(test + nm, add_index(v + 1) + cvar.value_id + nm)?;
                                }
                                for &q in &ps[nn..] {
                                    create(test + nm, re_index(q))?;
                                }
                            }
                            for v in 0..=tot {
                                for &q in &ps[nn..] {
                                    create(re_index(q), add_index(v + 1) + cvar.value_id + nm)?;
                                }
                            }
                        }
                        t => return Err(unsupported(format!("Coil Type '{t}'"))),
                    }
                }
                continue;
            }
            let mut done = vec![false; ctx.mesh.n_nodes()];
            for &e in comp.elem_idx.iter().rev().chain(comp.bc_elem_idx.iter().rev()) {
                let nodes = ctx.mesh.element(e).nodes;
                let ps = element_ps(ctx, &perm, e);
                if ps.contains(&0) {
                    return Err(unsupported("a coil node outside the FEM solver (Perm = 0)"));
                }
                match comp.coil_type.as_str() {
                    // CountAndCreateStranded / CountAndCreateMassive.
                    "stranded" | "massive" => {
                        for (k, &node) in nodes.iter().enumerate() {
                            if done[node as usize] {
                                continue;
                            }
                            done[node as usize] = true;
                            // ReIndex(PS(j)).
                            let j = re_index(ps[k]);
                            if comp.coil_type == "stranded" {
                                create(vvar, j)?;
                                create(j, ivar)?;
                            } else {
                                create(vvar, j)?;
                                create(j, vvar)?;
                            }
                        }
                    }
                    // CountAndCreateFoilWinding.
                    "foil winding" => {
                        let tot = cvar.pdofs - 1;
                        for t in 0..=tot {
                            let test = add_index(t + 1) + cvar.value_id;
                            for v in 0..=tot {
                                create(test + nm, add_index(v + 1) + cvar.value_id + nm)?;
                            }
                            for &q in &ps {
                                create(test + nm, re_index(q))?;
                            }
                        }
                        for v in 0..=tot {
                            for &q in &ps {
                                create(re_index(q), add_index(v + 1) + cvar.value_id + nm)?;
                            }
                        }
                    }
                    t => return Err(unsupported(format!("Coil Type '{t}'"))),
                }
            }
        }
    }
    let total: usize = rows.iter().map(|r| r.len()).sum();
    model.built_nm = Some(nm);
    model.pattern = (total > 0).then(|| rows.into_iter().map(|r| r.into_iter().collect()).collect());
    ctx.info(
        "CircuitsRecordBuild",
        &format!("Circuit structures built for {nm} matrix rows and {} circuit dofs", model.circuit_tot_n),
        8,
    );
    Ok(())
}

/// `AddBasicCircuitEquations` (CircuitsAndDynamics.F90:1526).
fn add_basic_circuit_equations(
    ctx: &SolverCtx<'_>,
    c: &mut Circuit,
    nm: usize,
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let params = ctx.params();
    let bf = ctx.sim.model.body_forces.first();
    let im = Complex64::new(0.0, 1.0);
    let me = ctx.comm.rank() as i32;
    for i in 0..c.n {
        // CircuitsAndDynamics.F90:1553-1555.
        if c.parallel && c.variables[i].owner != me {
            continue;
        }
        let row = c.variables[i].value_id + nm;
        let src = c.source[i].trim().to_string();
        if !src.is_empty() {
            for (suffix, re) in [(" re", true), (" im", false)] {
                let key = format!("{src}{suffix}");
                let mut v = ctx.creal(params, &key)?;
                if v.is_none() {
                    if let Some(bf) = bf {
                        v = ctx.creal(bf, &key)?;
                    }
                }
                if let Some(v) = v {
                    if re {
                        c.variables[i].source_re = v;
                    } else {
                        c.variables[i].source_im = v;
                    }
                }
            }
        }
        cm.rhs[row - 1] = c.variables[i].source_re;
        cm.rhs[row] = c.variables[i].source_im;
        for j in 0..c.n {
            let col = c.variables[j].value_id + nm;
            let a = c.a[i * c.n + j];
            if a != 0.0 {
                // AddMatrixEntry(CM, RowId, ColId, 0, im*Omega*A(j)).
                let v = Complex64::new(0.0, 0.0) + im * omega * a;
                cm.add_cmplx(row, col, v.re, v.im)?;
            }
            let b = c.b[i * c.n + j];
            if b != 0.0 {
                let (mre, mim) = (c.mre[i * c.n + j], c.mim[i * c.n + j]);
                let v = if mre != 0.0 || mim != 0.0 {
                    (Complex64::new(mre, 0.0) + im * mim) * b
                } else {
                    Complex64::new(b, 0.0)
                };
                cm.add_cmplx(row, col, v.re, v.im)?;
            }
        }
    }
    Ok(())
}

/// `AddComponentEquationsAndCouplings` (CircuitsAndDynamics.F90:1607).
fn add_component_equations_and_couplings(
    ctx: &SolverCtx<'_>,
    c: &mut Circuit,
    nm: usize,
    perm: &[u32],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const CALLER: &str = "AddComponentEquationsAndCouplings";
    let im = Complex64::new(0.0, 1.0);
    for k in 0..c.components.len() {
        let comp = &mut c.components[k];
        comp.resistance = 0.0;
        comp.conductance = 0.0;
        let cvar = &c.variables[comp.vvar.expect("vvar")];
        let vvar = cvar.value_id + nm;
        let ivar = c.variables[comp.ivar.expect("ivar")].value_id + nm;
        let pdofs = cvar.pdofs;
        let cp = ctx
            .sim
            .model
            .components
            .get(comp.component_id - 1)
            .ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found"))?;
        if comp.coil_type == "stranded" || comp.component_type == "resistor" {
            match ctx.creal(cp, "resistance")? {
                Some(r) => {
                    comp.resistance = r;
                    comp.use_coil_resistance = true;
                }
                None => comp.use_coil_resistance = false,
            }
        }
        // The component's own equation on the owner of its voltage only
        // (CircuitsAndDynamics.F90:1654).
        let owns = !c.parallel || cvar.owner == ctx.comm.rank() as i32;
        if comp.component_type == "resistor" {
            if owns {
                ctx.info(CALLER, &format!("Writing resistor equation, component {}", k + 1), 7);
                cm.add_cmplx(vvar, ivar, comp.resistance, 0.0)?;
                cm.add_cmplx(vvar, vvar, -1.0, 0.0)?;
            }
            continue;
        }
        match comp.coil_type.as_str() {
            _ if !owns => {}
            "stranded" => {
                if comp.use_coil_resistance {
                    ctx.info(CALLER, &format!("Using coil resistance for component {}", k + 1), 7);
                    cm.add_cmplx(vvar, ivar, comp.resistance, 0.0)?;
                } else {
                    comp.resistance = 0.0;
                }
                cm.add_cmplx(vvar, vvar, -1.0, 0.0)?;
            }
            "massive" => {
                let m = Complex64::new(comp.i_multiplier_re, 0.0) + im * comp.i_multiplier_im;
                if m != Complex64::new(0.0, 0.0) {
                    cm.add_cmplx(vvar, ivar, -m.re, -m.im)?;
                } else {
                    cm.add_cmplx(vvar, ivar, -1.0, 0.0)?;
                }
            }
            "foil winding" => {
                // V - Nf * (V_0 + V_1/2 Lalpha + V_2/3 Lalpha^2 + ...) = 0, and
                // the pdof rows - Nf/Lalpha I int_0^1 Vi'(alpha) + ... = 0.
                let mut m = Complex64::new(comp.i_multiplier_re, 0.0) + im * comp.i_multiplier_im;
                cm.add_cmplx(vvar, vvar, 1.0, 0.0)?;
                if m == Complex64::new(0.0, 0.0) {
                    m = Complex64::new(1.0, 0.0);
                }
                for j in 1..=pdofs {
                    let v = foil_dof_factor(m, comp.nofturns, comp.coil_thickness, j);
                    cm.add_cmplx(vvar, 2 * j + vvar, v.re, v.im)?;
                    cm.add_cmplx(2 * j + vvar, ivar, v.re, v.im)?;
                }
            }
            _ => {}
        }
        let mut comp = c.components[k].clone();
        for &e in comp.elem_idx.clone().iter().rev() {
            add_component_element_contributions(ctx, e, &mut comp, &c.variables, nm, perm, omega, cm)?;
        }
        // The `Master BCs` elements, also backwards (:1723-1727).
        for &e in comp.bc_elem_idx.clone().iter().rev() {
            add_component_element_contributions(ctx, e, &mut comp, &c.variables, nm, perm, omega, cm)?;
        }
        c.components[k] = comp;
    }
    // An integrated resistance and the conductance are partial sums on a
    // partitioned mesh; a `Resistance` keyword is the whole value
    // (CircuitsAndDynamics.F90:1730-1745).
    if ctx.comm.size() > 1 {
        let mut v: Vec<f64> = c.components.iter().flat_map(|comp| [comp.resistance, comp.conductance]).collect();
        ctx.comm.sum_f64(&mut v);
        for (comp, rc) in c.components.iter_mut().zip(v.chunks(2)) {
            if !comp.use_coil_resistance {
                comp.resistance = rc[0];
            }
            comp.conductance = rc[1];
        }
    }
    Ok(())
}

/// `GetCMPLXElectricConductivityTensor(Element, n, .TRUE., CoilType)`
/// (MagnetoDynamicsUtils.F90:103) of a scalar `Electric Conductivity`
/// (and `im`): the diagonal per node, `Tcoef(1,1)` zeroed in a foil
/// winding. A tensor-valued conductivity is refused. Returns `(Tcoef(1,1),
/// Tcoef(3,3))` per node.
fn conductivity_tensor(ctx: &SolverCtx<'_>, e: ElemId, coil_type: &str) -> Result<Vec<(Complex64, Complex64)>, SolverError> {
    let nn = ctx.mesh.element(e).nodes.len();
    let material = ctx.body_params(e).and_then(|b| b.material);
    let part = |key: &str| -> Result<Vec<f64>, SolverError> {
        let Some(m) = material else { return Ok(vec![0.0; nn]) };
        if matches!(m.get(key), Some(Value::Real { rows, cols, .. }) if rows * cols > 1) {
            return Err(unsupported(format!("a tensor '{key}' in a coil")));
        }
        Ok(ctx.real_at_nodes(m, key, e)?.unwrap_or_else(|| vec![0.0; nn]))
    };
    let re = part("electric conductivity")?;
    let imv = part("electric conductivity im")?;
    Ok((0..nn)
        .map(|j| {
            let t = Complex64::new(re[j], imv[j]);
            let t11 = if coil_type == "foil winding" { Complex64::new(0.0, 0.0) } else { t };
            (t11, t)
        })
        .collect())
}

/// `AddComponentElementContributions` with a stranded `Homogenization
/// Model` (CircuitsAndDynamics.F90:1803-1814): `Tcoef(3,3) = CMPLX(sigma
/// 33, sigma 33 im)` of the component at the element's nodes, the rest
/// zero.
fn homogenization_tcoef(ctx: &SolverCtx<'_>, cp: &ParamMap, e: ElemId) -> Result<Vec<(Complex64, Complex64)>, SolverError> {
    let nn = ctx.mesh.element(e).nodes.len();
    let re = ctx.real_at_nodes(cp, "sigma 33", e)?;
    let imv = ctx.real_at_nodes(cp, "sigma 33 im", e)?;
    if re.is_none() && imv.is_none() {
        return Err(SolverError::fatal("LocalMatrix", "Homogenization Model sigma 33 not found!"));
    }
    let re = re.unwrap_or_else(|| vec![0.0; nn]);
    let imv = imv.unwrap_or_else(|| vec![0.0; nn]);
    Ok((0..nn).map(|j| (Complex64::new(0.0, 0.0), Complex64::new(re[j], imv[j]))).collect())
}

/// Complex division as gfortran compiles it (`-fcx-fortran-rules`, GCC's
/// `expand_complex_div_wide`, Smith's algorithm).
pub(crate) fn cdiv(a: Complex64, b: Complex64) -> Complex64 {
    let (ar, ai, br, bi) = (a.re, a.im, b.re, b.im);
    if br.abs() < bi.abs() {
        let ratio = br / bi;
        let div = br * ratio + bi;
        Complex64::new((ar * ratio + ai) / div, (ai * ratio - ar) / div)
    } else {
        let ratio = bi / br;
        let div = bi * ratio + br;
        Complex64::new((ai * ratio + ar) / div, (ai - ar * ratio) / div)
    }
}

/// The values at an element's nodes of the nodal field `name`
/// (`GetLocalSolution`): 0 where the field is missing.
fn local_solution(ctx: &SolverCtx<'_>, name: &str, e: ElemId) -> Vec<f64> {
    let nodes = ctx.mesh.element(e).nodes;
    let Some(id) = ctx.sim.vars.id(name) else { return vec![0.0; nodes.len()] };
    let v = ctx.sim.vars.by_id(id);
    nodes.iter().map(|&n| v.slot(n).and_then(|s| v.values.get(v.dofs * s).copied()).unwrap_or(0.0)).collect()
}

/// `AddComponentElementContributions` (CircuitsAndDynamics.F90:1756) of a
/// bulk element, or of a boundary element of a component's `Master BCs`
/// (3D massive coils with a `Layer Electric Conductivity` only).
#[allow(clippy::too_many_arguments)]
fn add_component_element_contributions(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    comp: &mut Component,
    variables: &[CircuitVariable],
    nm: usize,
    perm: &[u32],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const CALLER: &str = "AddComponentEquationsAndCouplings";
    if !el_assoc_to_comp(ctx, e, comp) {
        return Ok(());
    }
    let cp = component_params(ctx, e)?.ok_or_else(|| SolverError::fatal("AddComponentElementContributions", "Component parameters not found"))?;
    let coil_type = cp.string("coil type").map(normalize_key).unwrap_or_default();
    let vvar = variables[comp.vvar.expect("vvar")].value_id + nm;
    let ivar = variables[comp.ivar.expect("ivar")].value_id + nm;
    if ctx.mesh.dim() == 3 {
        let a = ctx
            .sim
            .circuits
            .active
            .and_then(|sid| ctx.sim.circuits.models.get(&sid))
            .and_then(|m| m.asolver_id)
            .ok_or_else(|| SolverError::fatal("AddComponentEquationsAndCouplings", "ASolver not found!"))?;
        let ps = element_dof_ps(ctx, slot_of(ctx, a), e)?;
        if ps.contains(&0) {
            return Err(unsupported("a coil dof outside the FEM solver (Perm = 0)"));
        }
        let boundary = (e.0 as usize) >= ctx.mesh.n_bulk();
        if boundary && coil_type != "massive" {
            return Err(unsupported(format!("a {coil_type} coil on boundary elements (Master BCs)")));
        }
        return match coil_type.as_str() {
            "massive" => {
                if !has_support(ctx, e)? {
                    return Ok(());
                }
                // A boundary element has no body (`GetMaterial` finds
                // none): its conductivity is zero.
                let tcoef = if boundary {
                    vec![Complex64::new(0.0, 0.0); ctx.mesh.element(e).nodes.len()]
                } else {
                    cmplx_conductivity_3d(ctx, e, &coil_type)?
                };
                add_massive_3d(ctx, e, &tcoef, comp, vvar, &ps, omega, cm)
            }
            "foil winding" => {
                if !has_support(ctx, e)? {
                    return Ok(());
                }
                let re = crate::wsolve::conductivity_tensor(ctx, e, false, Some(&coil_type))?;
                let im = crate::wsolve::conductivity_tensor(ctx, e, true, Some(&coil_type))?;
                let value_id = variables[comp.vvar.expect("vvar")].value_id;
                let pdofs = variables[comp.vvar.expect("vvar")].pdofs;
                add_foil_winding_3d(ctx, e, cp, (&re, &im), comp, value_id, pdofs, nm, &ps, omega, cm)
            }
            "stranded" => Err(unsupported(format!("3D {coil_type} coils"))),
            _ => Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
        };
    }
    let ps = element_ps(ctx, perm, e);
    if ps.contains(&0) {
        return Err(unsupported("a coil node outside the FEM solver (Perm = 0)"));
    }
    match coil_type.as_str() {
        "stranded" => {
            let tcoef = if cp.logical("homogenization model") == Some(true) {
                homogenization_tcoef(ctx, cp, e)?
            } else {
                conductivity_tensor(ctx, e, &coil_type)?
            };
            add_stranded(ctx, e, &tcoef, comp, vvar, ivar, &ps, omega, cm)
        }
        "massive" => {
            let tcoef = conductivity_tensor(ctx, e, &coil_type)?;
            add_massive(ctx, e, &tcoef, comp, vvar, &ps, omega, cm)
        }
        "foil winding" => {
            let tcoef = conductivity_tensor(ctx, e, &coil_type)?;
            let value_id = variables[comp.vvar.expect("vvar")].value_id;
            let pdofs = variables[comp.vvar.expect("vvar")].pdofs;
            add_foil_winding(ctx, e, &tcoef, comp, value_id, pdofs, nm, &ps, omega, cm)
        }
        _ => Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
    }
}

/// `Add_stranded` (CircuitsAndDynamics.F90:1838), 2D: the coil
/// resistance (unless given), the induced voltage `(i omega N_j a, w)` and
/// the source current `-N_j I` of a stranded coil, `w = e_z`.
#[allow(clippy::too_many_arguments)]
fn add_stranded(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(Complex64, Complex64)],
    comp: &mut Component,
    vvar: usize,
    ivar: usize,
    ps: &[usize],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    let im = Complex64::new(0.0, 1.0);
    let i_multiplier = Complex64::new(comp.i_multiplier_re, 0.0) + im * comp.i_multiplier_im;
    let model_depth = circuit_model_depth(ctx)?;
    let t33: Vec<Complex64> = tcoef.iter().map(|t| t.1).collect();
    let w3 = 1.0;
    let ww = 0.0 * 0.0 + 0.0 * 0.0 + 1.0 * 1.0;
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let circ_eq_coeff = model_depth;
        let local_c = csum(&t33, b);
        if !comp.use_coil_resistance {
            // I * R, R = (1/sigma js, js).
            let num = comp.n_j * comp.n_j * pt.s * pt.det_j * ww;
            let v = cdiv(Complex64::new(num, 0.0), local_c) * circ_eq_coeff / comp.voltage_factor;
            comp.resistance += v.re;
            cm.add_cmplx(vvar, ivar, v.re, v.im)?;
        }
        for j in 0..nn {
            if comp.n_j != 0.0 {
                let col = 2 * ps[j] - 1;
                // (i omega a, w).
                let v = im * omega * comp.n_j * pt.s * pt.det_j * b[j] * circ_eq_coeff * w3;
                let v = v / comp.voltage_factor;
                cm.add_cmplx(vvar, col, v.re, v.im)?;
                let mut v = Complex64::new(-(comp.n_j * pt.s * pt.det_j * b[j] * w3), 0.0);
                if i_multiplier != Complex64::new(0.0, 0.0) {
                    v = i_multiplier * v;
                }
                let v = v * comp.symmetry_coeff;
                cm.add_cmplx(col, ivar, v.re, v.im)?;
            }
        }
    }
    Ok(())
}

/// `SUM(T(1:n) * Basis(1:n))` of complex nodal values.
fn csum(t: &[Complex64], b: &[f64]) -> Complex64 {
    let mut s = Complex64::new(0.0, 0.0);
    for (tj, bj) in t.iter().zip(b) {
        s += tj * bj;
    }
    s
}

/// `Add_massive` (CircuitsAndDynamics.F90:2039), 2D: the coupling of a
/// massive coil's voltage to the vector potential of its element, with
/// the London terms (CircuitsAndDynamics.F90:2212-2245) where the material
/// has a `London Lambda`.
#[allow(clippy::too_many_arguments)]
fn add_massive(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(Complex64, Complex64)],
    comp: &mut Component,
    vvar: usize,
    ps: &[usize],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    // LondonLambda(:) = GetReal(Material, 'London Lambda', LondonEquations).
    let london = match ctx.body_params(e).and_then(|b| b.material) {
        Some(m) if m.get("london lambda").is_some() => {
            Some(ctx.real_at_nodes(m, "london lambda", e)?.unwrap_or_else(|| vec![0.0; nn]))
        }
        _ => None,
    };
    if ctx.bc_params(e).is_some_and(|bc| bc.get("layer electric conductivity").is_some()) {
        return Err(unsupported("Layer Electric Conductivity on a massive coil"));
    }
    let t11: Vec<Complex64> = tcoef.iter().map(|t| t.0).collect();
    let model_depth = circuit_model_depth(ctx)?;
    let im = Complex64::new(0.0, 1.0);
    let zero = Complex64::new(0.0, 0.0);
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let mut grads_coeff = -1.0;
        if axi {
            grads_coeff /= pt.x;
        }
        let circ_eq_coeff = model_depth;
        grads_coeff /= model_depth;
        let local_c = csum(&t11, b);
        let local_p = zero;
        // Vi (sigma grad v0, grad v0).
        let cv = pt.s_detj * (grads_coeff * grads_coeff) * circ_eq_coeff * comp.voltage_factor;
        let cv = Complex64::new(cv, 0.0);
        let v = cv * local_c + im * omega * cv * local_p;
        cm.add_cmplx(vvar, vvar, v.re, v.im)?;
        comp.conductance += (cv * local_c).norm();
        let lambda_ip = london.as_ref().map(|l| crate::mgdyn2d::interp(b, l));
        if let Some(l_ip) = lambda_ip {
            // Phi (beta grad phi_0, grad phi'): Phi takes the place of Vi.
            let val = pt.s_detj / l_ip * (grads_coeff * grads_coeff) * circ_eq_coeff;
            cm.add_cmplx(vvar, vvar, val * comp.voltage_factor, 0.0)?;
        }
        for j in 0..nn {
            let col = 2 * ps[j] - 1;
            if let Some(l_ip) = lambda_ip {
                // Phi (beta grad phi, a'), phi the node flux scalar
                // potential.
                let val = pt.s_detj / l_ip * b[j] * grads_coeff * circ_eq_coeff;
                cm.add_cmplx(vvar, col, val, 0.0)?;
                let val = pt.s_detj / l_ip * b[j] * grads_coeff;
                cm.add_cmplx(col, vvar, val * comp.voltage_factor, 0.0)?;
            }
            // (sigma i omega a, grad v0).
            let cv = Complex64::new(pt.s_detj * b[j] * grads_coeff * circ_eq_coeff, 0.0);
            let cv = im * omega * cv * local_c - (omega * omega) * cv * local_p;
            let v = zero + cv;
            cm.add_cmplx(vvar, col, v.re, v.im)?;
            // Vi (sigma grad v0, a').
            let cv = Complex64::new(pt.s_detj * b[j] * grads_coeff * comp.voltage_factor, 0.0);
            let v = cv * local_c + im * omega * cv * local_p;
            cm.add_cmplx(col, vvar, v.re, v.im)?;
        }
    }
    Ok(())
}

/// `GetCMPLXElectricConductivityTensor(Element, nn, .TRUE., CoilType)`
/// (MagnetoDynamicsUtils.F90:103): `Tcoef(1,1)` per node, the only entry
/// the 3D coil terms read.
fn cmplx_conductivity_3d(ctx: &SolverCtx<'_>, e: ElemId, coil_type: &str) -> Result<Vec<Complex64>, SolverError> {
    let re = crate::wsolve::conductivity_tensor(ctx, e, false, Some(coil_type))?;
    let im = crate::wsolve::conductivity_tensor(ctx, e, true, Some(coil_type))?;
    Ok(re.iter().zip(&im).map(|(r, i)| Complex64::new(r[0][0], i[0][0])).collect())
}

/// `Add_massive` (CircuitsAndDynamics.F90:2039-2301), 3D: with `gradv =
/// grad W` of the wire direction potential (`GetWPotentialVar`) at
/// `GaussPoints(Element)` and the Whitney basis `W_j` of the element's
/// edges, `Vi (sigma gradv, gradv)`, `(sigma i omega a, gradv)` and
/// `Vi (sigma gradv, a')` (the last two times the voltage factor where
/// Elmer has it). On a boundary element with a `Layer Electric
/// Conductivity` (`SkinBc`) the conductivity is the layer's `1/Z_s =
/// cond delta / (1+i)`, `delta = sqrt(2 / (cond omega mu))`: `Vi/Z (grad
/// v0, grad v0)`, `(i omega a / Z, grad v')` and `Vi/Z (grad v, a')`.
#[allow(clippy::too_many_arguments)]
fn add_massive_3d(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    t11: &[Complex64],
    comp: &mut Component,
    vvar: usize,
    ps: &[usize],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const WHO: &str = "Add_massive";
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    let material = ctx.body_params(e).and_then(|b| b.material);
    if material.is_some_and(|m| m.get("london lambda").is_some()) {
        return Err(unsupported("London Lambda in a massive coil"));
    }
    // SkinCond = GetConstReal(BC, 'Layer Electric Conductivity', SkinBc),
    // SkinMu = GetConstReal(BC, 'Layer Relative Permeability') (0 when
    // absent).
    let skin = match ctx.bc_params(e).filter(|_| (e.0 as usize) >= ctx.mesh.n_bulk()) {
        Some(bc) => match ctx.creal(bc, "layer electric conductivity")? {
            Some(c) => Some((c, ctx.creal(bc, "layer relative permeability")?.unwrap_or(0.0))),
            None => None,
        },
        None => None,
    };
    if (e.0 as usize) >= ctx.mesh.n_bulk() && skin.is_none() {
        return Err(unsupported("a massive coil on boundary elements without a Layer Electric Conductivity"));
    }
    let wid = crate::wsolve::w_potential_var(ctx).ok_or_else(|| unsupported("a 3D massive coil without a W Potential or W field"))?;
    let wbase = crate::wsolve::local_field_of(ctx, wid, e)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal(WHO, x.to_string()))?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let im = Complex64::new(0.0, 1.0);
    let zero = Complex64::new(0.0, 0.0);
    let local_p = zero;
    let mu_vacuum = 4.0 * std::f64::consts::PI * 1.0e-7;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.etype.0, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        if pt.w.len() + nn != ps.len() {
            return Err(unsupported("an element whose dofs are not its nodes and edges"));
        }
        let b = &pt.basis[..nn];
        // gradv = MATMUL(WBase(1:nn), dBasisdx(1:nn,:)).
        let mut gradv = [0.0; 3];
        for (c, g) in gradv.iter_mut().enumerate() {
            for k in 0..nn {
                *g += wbase[k] * pt.dbasis[k][c];
            }
        }
        let local_c = csum(t11, b);
        let sdet = rule.s[t] * pt.det_j;
        let gg = gradv[0] * gradv[0] + gradv[1] * gradv[1] + gradv[2] * gradv[2];
        if let Some((sc, smu)) = skin {
            // cond = SUM(Basis*SkinCond), mu = muVacuum*SUM(Basis*SkinMu).
            let mut cond = 0.0;
            let mut mus = 0.0;
            for &bk in b {
                cond += bk * sc;
                mus += bk * smu;
            }
            let mu = mu_vacuum * mus;
            let delta = (2.0 / (cond * omega * mu)).sqrt();
            let inv_zs = cdiv(Complex64::new(cond * delta, 0.0), Complex64::new(1.0, 1.0));
            // Vi/Z (grad v0, grad v0).
            let cv = sdet * inv_zs * gg * comp.voltage_factor;
            cm.add_cmplx(vvar, vvar, cv.re, cv.im)?;
            comp.conductance += (cv * local_c).norm();
            for (j, wj) in pt.w.iter().enumerate() {
                let col = 2 * ps[nn + j] - 1;
                // (1/Z i omega a, grad v').
                let wg = wj[0] * gradv[0] + wj[1] * gradv[1] + wj[2] * gradv[2];
                let cv = sdet * inv_zs * im * omega * wg;
                cm.add_cmplx(vvar, col, cv.re, cv.im)?;
                // 1/Z (grad v, a').
                let gw = gradv[0] * wj[0] + gradv[1] * wj[1] + gradv[2] * wj[2];
                let cv = sdet * inv_zs * gw * comp.voltage_factor;
                cm.add_cmplx(col, vvar, cv.re, cv.im)?;
            }
            continue;
        }
        let cv = Complex64::new(sdet * gg * comp.voltage_factor, 0.0);
        let v = cv * local_c + im * omega * cv * local_p;
        cm.add_cmplx(vvar, vvar, v.re, v.im)?;
        comp.conductance += (cv * local_c).norm();
        for (j, wj) in pt.w.iter().enumerate() {
            let col = 2 * ps[nn + j] - 1;
            let wg = wj[0] * gradv[0] + wj[1] * gradv[1] + wj[2] * gradv[2];
            // (sigma i omega a, grad v0).
            let cv = Complex64::new(sdet * wg, 0.0);
            let cv = im * omega * cv * local_c - (omega * omega) * cv * local_p;
            let v = zero + cv;
            cm.add_cmplx(vvar, col, v.re, v.im)?;
            // Vi (sigma grad v0, a').
            let gw = gradv[0] * wj[0] + gradv[1] * wj[1] + gradv[2] * wj[2];
            let cv = Complex64::new(sdet * gw * comp.voltage_factor, 0.0);
            let v = cv * local_c + im * omega * cv * local_p;
            cm.add_cmplx(col, vvar, v.re, v.im)?;
        }
    }
    Ok(())
}

/// A 3x3 tensor at one node.
type Tensor3 = [[f64; 3]; 3];

/// `Add_foil_winding` (CircuitsAndDynamics.F90:2305-2569), 3D: as the
/// transient [`add_foil_winding_transient_3d`] with the complex
/// conductivity and `i omega a`, `gradv` the W vector with `Coil Use W
/// Vector`. Refused: `Foil Winding Use J Vector`.
#[allow(clippy::too_many_arguments)]
fn add_foil_winding_3d(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    cp: &ParamMap,
    tcoef: (&[Tensor3], &[Tensor3]),
    comp: &mut Component,
    value_id: usize,
    pdofs: usize,
    nm: usize,
    ps: &[usize],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const WHO: &str = "Add_foil_winding";
    if cp.logical("foil winding use j vector") == Some(true) {
        return Err(unsupported("'Foil Winding Use J Vector'"));
    }
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    let alpha = local_solution(ctx, "alpha", e);
    let (wvec0, wname) = coil_wvec_default(ctx, "foil winding");
    let use_wvec = cp.logical("coil use w vector").unwrap_or(wvec0);
    let (wvec_nodes, wbase) = if use_wvec {
        let name = wname.ok_or_else(|| unsupported("'Coil Use W Vector' without a defined W Vector Variable Name"))?;
        let id = ctx.sim.vars.id(&name).ok_or_else(|| unsupported(format!("the W vector field '{name}' that does not exist")))?;
        (Some(crate::wsolve::local_vector_of(ctx, id, e)?), Vec::new())
    } else {
        let wid = crate::wsolve::w_potential_var(ctx).ok_or_else(|| unsupported("a 3D foil winding without a W Potential or W field"))?;
        (None, crate::wsolve::local_field_of(ctx, wid, e)?)
    };
    let rotm = crate::wsolve::element_rotm(ctx, e, cp)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal(WHO, x.to_string()))?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let im = Complex64::new(0.0, 1.0);
    let tot = pdofs - 1;
    // MATMUL(C, x) of the complex C (as its two real parts) and a real x.
    let cmv = |c: &([[f64; 3]; 3], [[f64; 3]; 3]), x: &[f64; 3]| -> [Complex64; 3] {
        let (r, i) = (crate::local::matvec(&c.0, x), crate::local::matvec(&c.1, x));
        [Complex64::new(r[0], i[0]), Complex64::new(r[1], i[1]), Complex64::new(r[2], i[2])]
    };
    // SUM(z * x).
    let zsum = |z: &[Complex64; 3], x: &[f64; 3]| -> Complex64 {
        let mut s = Complex64::new(0.0, 0.0);
        for k in 0..3 {
            s += z[k] * x[k];
        }
        s
    };
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.etype.0, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        if pt.w.len() + nn != ps.len() {
            return Err(unsupported("an element whose dofs are not its nodes and edges"));
        }
        let b = &pt.basis[..nn];
        let mut gradv = [0.0; 3];
        match &wvec_nodes {
            Some(Some(v)) => {
                for (c, g) in gradv.iter_mut().enumerate() {
                    for k in 0..nn {
                        *g += b[k] * v[k][c];
                    }
                }
            }
            Some(None) => {}
            None => {
                // gradv = MATMUL(WBase(1:nn), dBasisdx(1:nn,:)).
                for (c, g) in gradv.iter_mut().enumerate() {
                    for k in 0..nn {
                        *g += wbase[k] * pt.dbasis[k][c];
                    }
                }
            }
        }
        let interp = |tn: &[[[f64; 3]; 3]]| {
            let mut c = [[0.0; 3]; 3];
            for (i, ci) in c.iter_mut().enumerate() {
                for (j, cij) in ci.iter_mut().enumerate() {
                    let mut v = 0.0;
                    for k in 0..nn {
                        v += tn[k][i][j] * b[k];
                    }
                    *cij = v;
                }
            }
            c
        };
        let (c_re, c_im) = (interp(tcoef.0), interp(tcoef.1));
        // I * R, R = (1/sigma js, js).
        let num = comp.n_j * comp.n_j * rule.s[t] * pt.det_j;
        let local_r = (cdiv(Complex64::new(num, 0.0), Complex64::new(c_re[2][2], c_im[2][2])) / comp.voltage_factor).re;
        let c = (crate::local::rotate_tensor(&c_re, &rotm, b), crate::local::rotate_tensor(&c_im, &rotm, b));
        let jvec = cmv(&c, &gradv);
        let local_alpha = crate::mgdyn2d::interp(b, &alpha) * comp.coil_thickness;
        comp.resistance += local_r;
        let sdet = rule.s[t] * pt.det_j;
        for vt in 0..=tot {
            let local_vtest = local_alpha.powi(vt as i32);
            let test = 2 * (vt + 1) + value_id;
            for vp in 0..=tot {
                let local_v = local_alpha.powi(vp as i32);
                let dof = 2 * (vp + 1) + value_id;
                // (sigma V(alpha) grad v0, V'(alpha) grad si).
                let v = sdet * local_v * local_vtest * zsum(&jvec, &gradv);
                let v = v * comp.voltage_factor;
                cm.add_cmplx(test + nm, dof + nm, v.re, v.im)?;
            }
            for (j, wj) in pt.w.iter().enumerate() {
                // (sigma i omega a, V'(alpha) grad si).
                let v = im * omega * rule.s[t] * pt.det_j * local_vtest * zsum(&cmv(&c, wj), &gradv);
                cm.add_cmplx(test + nm, 2 * ps[nn + j] - 1, v.re, v.im)?;
            }
        }
        for vp in 0..=tot {
            let local_v = local_alpha.powi(vp as i32);
            let dof = 2 * (vp + 1) + value_id;
            for (j, wj) in pt.w.iter().enumerate() {
                let v = sdet * local_v * zsum(&jvec, wj);
                let v = v * comp.voltage_factor;
                cm.add_cmplx(2 * ps[nn + j] - 1, dof + nm, v.re, v.im)?;
            }
        }
    }
    Ok(())
}

/// `Add_foil_winding` (CircuitsAndDynamics.F90:2305), 2D: the foil voltage
/// polynomial `V(alpha) = V0 + V1 alpha + ...` (alpha the `Alpha` field
/// times the coil thickness) coupled to the vector potential.
#[allow(clippy::too_many_arguments)]
fn add_foil_winding(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(Complex64, Complex64)],
    comp: &mut Component,
    value_id: usize,
    pdofs: usize,
    nm: usize,
    ps: &[usize],
    omega: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    let alpha = local_solution(ctx, "alpha", e);
    let t33: Vec<Complex64> = tcoef.iter().map(|t| t.1).collect();
    let model_depth = circuit_model_depth(ctx)?;
    let im = Complex64::new(0.0, 1.0);
    let tot = pdofs - 1;
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let mut grads_coeff = -1.0;
        if axi {
            grads_coeff /= pt.x;
        }
        let circ_eq_coeff = model_depth;
        grads_coeff /= circ_eq_coeff;
        let c11 = csum(&t33, b);
        // I * R, R = (1/sigma js, js).
        let num = comp.n_j * comp.n_j * pt.s * pt.det_j;
        let local_r = (cdiv(Complex64::new(num, 0.0), c11) * circ_eq_coeff / comp.voltage_factor).re;
        let mut local_alpha = 0.0;
        for (a, bj) in alpha.iter().zip(b) {
            local_alpha += a * bj;
        }
        let local_alpha = local_alpha * comp.coil_thickness;
        comp.resistance += local_r;
        for vt in 0..=tot {
            let local_vtest = local_alpha.powi(vt as i32);
            let test = 2 * (vt + 1) + value_id;
            for vp in 0..=tot {
                let local_v = local_alpha.powi(vp as i32);
                let dof = 2 * (vp + 1) + value_id;
                // (sigma V(alpha) grad v0, V'(alpha) grad si).
                let v = pt.s * pt.det_j * local_v * local_vtest * c11 * (grads_coeff * grads_coeff) * circ_eq_coeff;
                let v = v * comp.voltage_factor;
                cm.add_cmplx(test + nm, dof + nm, v.re, v.im)?;
            }
            for j in 0..nn {
                // (sigma i omega a, V'(alpha) grad si).
                let v = im * omega * pt.s * pt.det_j * local_vtest * c11 * b[j] * grads_coeff * circ_eq_coeff;
                cm.add_cmplx(test + nm, 2 * ps[j] - 1, v.re, v.im)?;
            }
        }
        for vp in 0..=tot {
            let local_v = local_alpha.powi(vp as i32);
            let dof = 2 * (vp + 1) + value_id;
            for j in 0..nn {
                let v = pt.s * pt.det_j * local_v * c11 * b[j] * grads_coeff;
                let v = v * comp.voltage_factor;
                cm.add_cmplx(2 * ps[j] - 1, dof + nm, v.re, v.im)?;
            }
        }
    }
    Ok(())
}

/// `CircuitsCheckStale`: a model built for another FEM system size is
/// rebuilt in Elmer (`FreeCircuits`); not ported.
fn check_stale(ctx: &SolverCtx<'_>, sid: usize) -> Result<(), SolverError> {
    let Some(m) = ctx.sim.circuits.models.get(&sid) else { return Ok(()) };
    let (Some(built), Some(a)) = (m.built_nm, m.asolver_id) else { return Ok(()) };
    let (nm, _) = asolver_system(ctx, slot_of(ctx, a), m.harmonic)?;
    if nm != built {
        return Err(unsupported("rebuilding the circuits for a changed FEM system"));
    }
    Ok(())
}

/// `SetCircuitsParallelInfo` (CircuitUtils.F90:3037), harmonic: the
/// owner of each circuit row, the `Owner` of its variable (`RowOwner` of
/// the rows `ValueId + AddIndex(j-1)` and `+ AddImIndex(j-1)`). Every
/// partition is a neighbour of every circuit row, the owner first, which
/// the partitioned solve takes as every rank holding a copy.
fn set_circuits_parallel_info(ctx: &SolverCtx<'_>, model: &CircuitModel) -> Result<Vec<usize>, SolverError> {
    let np = ctx.comm.size();
    let owner = circuit_row_owners(model, np)?;
    if ctx.comm.rank() == 0 {
        for i in 0..np {
            ctx.info("SetCircuitsParallelInfo", &format!("owners: {} {}", i + 1, owner.iter().filter(|&&o| o == i).count()), 9);
        }
    }
    Ok(owner)
}

/// `CM % RowOwner` of the circuit rows (see [`set_circuits_parallel_info`]).
fn circuit_row_owners(model: &CircuitModel, np: usize) -> Result<Vec<usize>, SolverError> {
    const CALLER: &str = "SetCircuitsParallelInfo";
    let mut owner: Vec<Option<usize>> = vec![None; model.circuit_tot_n];
    for c in &model.circuits {
        for cv in &c.variables {
            let o = usize::try_from(cv.owner).ok().filter(|&o| o < np).ok_or_else(|| SolverError::fatal(CALLER, "circuit variable owner out of range"))?;
            for j in 0..cv.dofs {
                for r in [cv.value_id - 1 + 2 * j, cv.value_id + 2 * j] {
                    *owner.get_mut(r).ok_or_else(|| SolverError::fatal(CALLER, "circuit row out of range"))? = Some(o);
                }
            }
        }
    }
    owner
        .into_iter()
        .collect::<Option<_>>()
        .ok_or_else(|| unsupported("circuit rows without a circuit variable in parallel"))
}

/// `CircuitsAndDynamicsHarmonic`.
pub struct CircuitsHarmonic;

impl Solver for CircuitsHarmonic {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = HARMONIC;
        if transient {
            return Err(unsupported("CircuitsAndDynamicsHarmonic in a transient simulation"));
        }
        if ctx.params().logical("save circuit matrix") == Some(true) {
            return Err(unsupported("Save Circuit Matrix"));
        }
        ctx.default_start()?;
        let sid = ctx.solver_id();
        ctx.sim.circuits.get_or_create(sid);
        ctx.sim.circuits.active = Some(sid);
        check_stale(ctx, sid)?;
        if ctx.sim.circuits.models[&sid].built_nm.is_none() {
            build(ctx, sid, true)?;
        }
        let mut model = ctx.sim.circuits.models[&sid].clone();
        let a_ix = slot_of(ctx, model.asolver_id.expect("built"));
        if ctx.sim.slots[a_ix].params.logical("eigen analysis") == Some(true) {
            return Err(unsupported("circuits with Eigen Analysis"));
        }
        if let Some(pattern) = model.pattern.clone() {
            let (nm, perm) = asolver_system(ctx, a_ix, true)?;
            let omega = angular_frequency(ctx)?;
            ctx.info(
                CALLER,
                &format!("Angular frequency for circuit equations: {}", elmer_solver::fortran_fmt::es(omega, 12, 3)),
                6,
            );
            let mut cm = CircuitMatrix::zeroed(&pattern);
            for c in &mut model.circuits {
                add_basic_circuit_equations(ctx, c, nm, omega, &mut cm)?;
                add_component_equations_and_couplings(ctx, c, nm, &perm, omega, &mut cm)?;
            }
            let mut add = cm.into_add_matrix();
            if model.parallel {
                add.row_owner = set_circuits_parallel_info(ctx, &model)?;
            }
            ctx.sim.slots[a_ix].add_matrix = Some(add);
            ctx.sim.circuits.models.insert(sid, model);
        } else {
            // No circuit matrix: Elmer returns before DefaultFinish.
            return Ok(());
        }
        ctx.default_finish()?;
        ctx.info(CALLER, "Finished assembly of circuit matrix", 12);
        Ok(())
    }
}

/// `GetElectricConductivityTensor(Element, n, 're', .TRUE., CoilType)`
/// (MagnetoDynamicsUtils.F90:37) of a scalar `Electric Conductivity`:
/// `(Tcoef(1,1), Tcoef(3,3))` per node, `Tcoef(1,1)` zeroed in a foil
/// winding. A tensor-valued conductivity is refused.
fn conductivity_real(ctx: &SolverCtx<'_>, e: ElemId, coil_type: &str) -> Result<Vec<(f64, f64)>, SolverError> {
    let nn = ctx.mesh.element(e).nodes.len();
    let material = ctx.body_params(e).and_then(|b| b.material);
    let key = "electric conductivity";
    let c = match material {
        None => vec![0.0; nn],
        Some(m) => {
            if matches!(m.get(key), Some(Value::Real { rows, cols, .. }) if rows * cols > 1) {
                return Err(unsupported(format!("a tensor '{key}' in a coil")));
            }
            ctx.real_at_nodes(m, key, e)?.unwrap_or_else(|| vec![0.0; nn])
        }
    };
    Ok(c.into_iter().map(|t| (if coil_type == "foil winding" { 0.0 } else { t }, t)).collect())
}

/// `AddBasicCircuitEquations` (CircuitsAndDynamics.F90:343), transient:
/// the sources, `A d/dt(x)` with backward Euler on the previous circuit
/// values `crt`, and `B x`.
fn add_basic_circuit_equations_transient(
    ctx: &SolverCtx<'_>,
    c: &mut Circuit,
    nm: usize,
    crt: &[f64],
    dt: f64,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let params = ctx.params();
    let bf = ctx.sim.model.body_forces.first();
    for i in 0..c.n {
        let row = c.variables[i].value_id + nm;
        let src = c.source[i].trim().to_string();
        let vphi = if !src.is_empty() {
            match ctx.creal(params, &src)? {
                Some(v) => v,
                None => match bf {
                    Some(bf) => ctx.creal(bf, &src)?.unwrap_or(0.0),
                    None => 0.0,
                },
            }
        } else {
            0.0
        };
        c.variables[i].source_re = vphi;
        cm.rhs[row - 1] = vphi;
        for j in 0..c.n {
            let col = c.variables[j].value_id + nm;
            let a = c.a[i * c.n + j];
            if a != 0.0 {
                cm.add(row, col, a / dt)?;
                cm.rhs[row - 1] += a * crt[col - nm - 1] / dt;
            }
            let b = c.b[i * c.n + j];
            if b != 0.0 {
                cm.add(row, col, b)?;
            }
        }
    }
    Ok(())
}

/// The previous values of the FEM solver's (one-component) variable at an
/// element's equations: `GetLocalSolution(.., tstep=-k)`, `PrevValues(:,k)`.
fn asolver_prev(ctx: &SolverCtx<'_>, a_ix: usize, ps: &[usize], k: usize) -> Result<Vec<f64>, SolverError> {
    let id = ctx.sim.slots[a_ix].variable.ok_or_else(|| SolverError::fatal("GetLocalSolution", "ASolver has no variable"))?;
    let v = ctx.sim.vars.by_id(id);
    let col = v
        .prev_values
        .get(k - 1)
        .ok_or_else(|| SolverError::fatal("GetLocalSolution", format!("no time history {k} of the ASolver variable")))?;
    Ok(ps.iter().map(|&p| col[p - 1]).collect())
}

/// What the transient coil terms share: the previous potential (BDF2
/// extrapolated, `tscl` 1.5, from the third step of a second-order run).
struct TransientState {
    dt: f64,
    order: usize,
    timestep: i64,
    a_ix: usize,
}

impl TransientState {
    fn previous(&self, ctx: &SolverCtx<'_>, ps: &[usize]) -> Result<(f64, Vec<f64>), SolverError> {
        let p1 = asolver_prev(ctx, self.a_ix, ps, 1)?;
        if self.order < 2 || self.timestep <= 2 {
            return Ok((1.0, p1));
        }
        let p2 = asolver_prev(ctx, self.a_ix, ps, 2)?;
        Ok((1.5, p1.iter().zip(&p2).map(|(a, b)| 2.0 * a - 0.5 * b).collect()))
    }
}

/// `AddComponentEquationsAndCouplings` (CircuitsAndDynamics.F90:413),
/// transient.
fn add_component_equations_transient(
    ctx: &SolverCtx<'_>,
    c: &mut Circuit,
    nm: usize,
    perm: &[u32],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const CALLER: &str = "AddComponentEquationsAndCouplings";
    for k in 0..c.components.len() {
        let comp = &mut c.components[k];
        comp.resistance = 0.0;
        comp.conductance = 0.0;
        let cvar = &c.variables[comp.vvar.expect("vvar")];
        let vvar = cvar.value_id + nm;
        let ivar = c.variables[comp.ivar.expect("ivar")].value_id + nm;
        let (value_id, pdofs) = (cvar.value_id, cvar.pdofs);
        let cp = ctx
            .sim
            .model
            .components
            .get(comp.component_id - 1)
            .ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found"))?;
        if comp.coil_type == "stranded" || comp.component_type == "resistor" {
            match ctx.creal(cp, "resistance")? {
                Some(r) => {
                    comp.resistance = r;
                    comp.use_coil_resistance = true;
                }
                None => comp.use_coil_resistance = false,
            }
        }
        if comp.component_type == "resistor" {
            ctx.info(CALLER, &format!("Writing resistor equation, component {}", k + 1), 7);
            cm.add(vvar, ivar, comp.resistance)?;
            cm.add(vvar, vvar, -1.0)?;
            continue;
        }
        match comp.coil_type.as_str() {
            "stranded" => {
                if comp.use_coil_resistance {
                    ctx.info(CALLER, &format!("Using coil resistance for component {}", k + 1), 7);
                    cm.add(vvar, ivar, comp.resistance)?;
                } else {
                    comp.resistance = 0.0;
                }
                cm.add(vvar, vvar, -1.0)?;
            }
            "massive" => cm.add(vvar, ivar, -1.0)?,
            "foil winding" => {
                // V - Nf (V_0 + V_1/2 Lalpha + V_2/3 Lalpha^2 + ...) = 0 and
                // the pdof rows.
                cm.add(vvar, vvar, 1.0)?;
                for j in 1..=pdofs {
                    let val = foil_dof_factor_transient(comp.nofturns, comp.coil_thickness, j);
                    cm.add(vvar, j + vvar, val)?;
                    cm.add(j + vvar, ivar, val)?;
                }
            }
            _ => {}
        }
        let mut comp = c.components[k].clone();
        for &e in comp.elem_idx.clone().iter().rev() {
            let cp = component_params(ctx, e)?.ok_or_else(|| SolverError::fatal(CALLER, "Component parameters not found"))?;
            let coil_type = cp
                .string("coil type")
                .map(normalize_key)
                .ok_or_else(|| SolverError::fatal(CALLER, "Coil Type not found"))?;
            if ctx.mesh.dim() == 3 {
                let ps = element_dof_ps(ctx, ts.a_ix, e)?;
                if ps.contains(&0) {
                    return Err(unsupported("a coil dof outside the FEM solver (Perm = 0)"));
                }
                // Tcoef = GetElectricConductivityTensor(Element, nn, 're', .TRUE., CoilType).
                let tcoef = crate::wsolve::conductivity_tensor(ctx, e, false, Some(&coil_type))?;
                let t11: Vec<f64> = tcoef.iter().map(|t| t[0][0]).collect();
                match coil_type.as_str() {
                    "stranded" => {
                        if cp.logical("homogenization model") == Some(true) {
                            return Err(unsupported("the stranded coil Homogenization Model"));
                        }
                        add_stranded_transient_3d(ctx, e, cp, &t11, &mut comp, vvar, ivar, &ps, ts, cm)?;
                    }
                    "massive" => {
                        if has_support(ctx, e)? {
                            add_massive_transient_3d(ctx, e, &t11, &mut comp, vvar, &ps, ts, cm)?;
                        }
                    }
                    "foil winding" => {
                        if has_support(ctx, e)? {
                            add_foil_winding_transient_3d(ctx, e, cp, &tcoef, &mut comp, value_id, pdofs, nm, &ps, ts, cm)?;
                        }
                    }
                    _ => return Err(SolverError::fatal(CALLER, "Non-existent Coil Type Chosen!")),
                }
                continue;
            }
            let ps = element_ps(ctx, perm, e);
            if ps.contains(&0) {
                return Err(unsupported("a coil node outside the FEM solver (Perm = 0)"));
            }
            let tcoef = conductivity_real(ctx, e, &coil_type)?;
            match coil_type.as_str() {
                "stranded" => {
                    if cp.logical("homogenization model") == Some(true) {
                        return Err(unsupported("the stranded coil Homogenization Model"));
                    }
                    add_stranded_transient(ctx, e, &tcoef, &mut comp, vvar, ivar, &ps, ts, cm)?
                }
                // HasSupport is true in 2D.
                "massive" => add_massive_transient(ctx, e, &tcoef, &mut comp, vvar, &ps, ts, cm)?,
                "foil winding" => add_foil_winding_transient(ctx, e, &tcoef, &mut comp, value_id, pdofs, nm, &ps, ts, cm)?,
                _ => return Err(SolverError::fatal(CALLER, "Non-existent Coil Type Chosen!")),
            }
        }
        c.components[k] = comp;
    }
    Ok(())
}

/// `Add_stranded` (CircuitsAndDynamics.F90:580), transient 2D: the coil
/// resistance (unless given), the induced voltage `(N_j d/dt a, w)` and
/// the source current `-N_j I`, `w = e_z`.
#[allow(clippy::too_many_arguments)]
fn add_stranded_transient(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(f64, f64)],
    comp: &mut Component,
    vvar: usize,
    ivar: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let model_depth = circuit_model_depth(ctx)?;
    let t11: Vec<f64> = tcoef.iter().map(|t| t.0).collect();
    let w3 = 1.0;
    let ww = 0.0 * 0.0 + 0.0 * 0.0 + 1.0 * 1.0;
    let dt = ts.dt;
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let circ_eq_coeff = model_depth;
        let local_c = crate::mgdyn2d::interp(b, &t11);
        if !comp.use_coil_resistance {
            // I * R, R = (1/sigma js, js).
            let local_r = comp.n_j * comp.n_j * pt.s * pt.det_j * ww / local_c * circ_eq_coeff / comp.voltage_factor;
            comp.resistance += local_r;
            cm.add(vvar, ivar, local_r)?;
        }
        for j in 0..nn {
            if comp.n_j != 0.0 {
                // (d/dt a, w).
                let val = comp.n_j * pt.s * pt.det_j * b[j] * circ_eq_coeff / dt * w3;
                let val = val / comp.voltage_factor;
                cm.add(vvar, ps[j], tscl * val)?;
                cm.rhs[vvar - 1] += ppot[j] * val;
                // I (w, rot a').
                let val = -(comp.n_j * pt.s * pt.det_j * b[j] * w3);
                let val = val * comp.symmetry_coeff;
                cm.add(ps[j], ivar, val)?;
            }
        }
    }
    Ok(())
}

/// `Add_massive` (CircuitsAndDynamics.F90:790), transient 2D with a
/// first-order FEM solver.
#[allow(clippy::too_many_arguments)]
fn add_massive_transient(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(f64, f64)],
    comp: &mut Component,
    vvar: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    // LondonLambda(:) = GetReal(Material, 'London Lambda', LondonEquations).
    let london = match ctx.body_params(e).and_then(|b| b.material) {
        Some(m) if m.get("london lambda").is_some() => {
            Some(ctx.real_at_nodes(m, "london lambda", e)?.unwrap_or_else(|| vec![0.0; nn]))
        }
        _ => None,
    };
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let t11: Vec<f64> = tcoef.iter().map(|t| t.0).collect();
    let model_depth = circuit_model_depth(ctx)?;
    let dt = ts.dt;
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let mut grads_coeff = -1.0;
        if axi {
            grads_coeff /= pt.x;
        }
        let circ_eq_coeff = model_depth;
        grads_coeff /= circ_eq_coeff;
        let local_c = crate::mgdyn2d::interp(b, &t11);
        // Vi (sigma grad v0, grad si).
        let val = pt.s * pt.det_j * local_c * (grads_coeff * grads_coeff) * circ_eq_coeff;
        let val = val * comp.voltage_factor;
        comp.conductance += val.abs();
        cm.add(vvar, vvar, val)?;
        let lambda_ip = london.as_ref().map(|l| crate::mgdyn2d::interp(b, l));
        if let Some(l_ip) = lambda_ip {
            // Phi (beta grad phi_0, grad phi').
            let val = pt.s * pt.det_j / l_ip * (grads_coeff * grads_coeff) * circ_eq_coeff;
            cm.add(vvar, vvar, val * comp.voltage_factor)?;
        }
        for j in 0..nn {
            if let Some(l_ip) = lambda_ip {
                // Phi (beta grad phi, a').
                let val = pt.s * pt.det_j / l_ip * b[j] * grads_coeff * circ_eq_coeff;
                cm.add(vvar, ps[j], val)?;
                let val = pt.s * pt.det_j / l_ip * b[j] * grads_coeff;
                cm.add(ps[j], vvar, val * comp.voltage_factor)?;
            }
            // (sigma d/dt a, grad si).
            let val = pt.s * pt.det_j * b[j] * grads_coeff * circ_eq_coeff;
            cm.add(vvar, ps[j], tscl * val * local_c / dt)?;
            cm.rhs[vvar - 1] += ppot[j] * val * local_c / dt;
            // Vi (sigma grad v0, a').
            let val = pt.s * pt.det_j * local_c * b[j] * grads_coeff;
            let val = val * comp.voltage_factor;
            cm.add(ps[j], vvar, val)?;
        }
    }
    Ok(())
}

/// `CoilUseWvec0` and `CoilWVecVarname` of `Add_stranded` and the
/// harmonic `Add_foil_winding` (CircuitsAndDynamics.F90:633-660,
/// 2353-2380): the circuit solver's `Coil Use W
/// Vector`, the first `kind` component's `W Vector Variable Name`, else
/// the solver's (or `CoilCurrent` / `CoilCurrent e` of `Use Nodal /
/// Elemental CoilCurrent`), which also turns the W vector on when the
/// solver does not say; `W Vector E` without a name. `None` for the name
/// Elmer leaves undefined (a massive or foil component last in the list).
fn coil_wvec_default(ctx: &SolverCtx<'_>, kind: &str) -> (bool, Option<String>) {
    let sp = ctx.params();
    let found2 = sp.logical("coil use w vector");
    let mut wvec0 = found2.unwrap_or(false);
    let mut found = false;
    let mut name = None;
    for cp in &ctx.sim.model.components {
        let Some(ct) = cp.string("coil type") else {
            found = false;
            continue;
        };
        found = true;
        if normalize_key(ct) == kind {
            match cp.string("w vector variable name") {
                Some(n) => {
                    name = Some(n.to_string());
                    break;
                }
                None => found = false,
            }
        }
    }
    if name.is_none() && !found {
        name = sp.string("w vector variable name").map(str::to_string);
        found = name.is_some();
        if !found && sp.logical("use nodal coilcurrent") == Some(true) {
            name = Some("CoilCurrent".into());
        }
        if !found {
            found = sp.logical("use nodal coilcurrent").is_some();
        }
        if !found && sp.logical("use elemental coilcurrent") == Some(true) {
            name = Some("CoilCurrent e".into());
        }
        if !found {
            found = sp.logical("use elemental coilcurrent").is_some();
        }
        if found2.is_none() {
            wvec0 = found;
        }
        if !found {
            name = Some("W Vector E".into());
        }
    }
    (wvec0, name)
}

/// `Add_stranded` (CircuitsAndDynamics.F90:580-786), transient 3D with a
/// first-order FEM solver: the coil direction `w` (`-grad W` of the wire
/// direction potential, or the W vector field with `Coil Use W Vector`)
/// at `GaussPoints(Element)`, the coil resistance `(N_j^2/sigma w, w)`
/// unless given, `(N_j d/dt a, w)` by backward differences and the source
/// current `-N_j I (w, a')` on the edge dofs.
#[allow(clippy::too_many_arguments)]
fn add_stranded_transient_3d(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    cp: &ParamMap,
    t11: &[f64],
    comp: &mut Component,
    vvar: usize,
    ivar: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const WHO: &str = "Add_stranded";
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    let (wvec0, wname) = coil_wvec_default(ctx, "stranded");
    let use_wvec = cp.logical("coil use w vector").unwrap_or(wvec0);
    // w at the nodes: the W vector field (`ListGetElementVectorSolution`,
    // zero where the element has no value), else `Wbase`.
    let (wvec_nodes, wbase) = if use_wvec {
        let name = wname.ok_or_else(|| unsupported("'Coil Use W Vector' without a defined W Vector Variable Name"))?;
        let id = ctx.sim.vars.id(&name).ok_or_else(|| unsupported(format!("the W vector field '{name}' that does not exist")))?;
        (Some(crate::wsolve::local_vector_of(ctx, id, e)?), Vec::new())
    } else {
        let wbase = match crate::wsolve::w_potential_var(ctx) {
            Some(id) => crate::wsolve::local_field_of(ctx, id, e)?,
            None => return Err(unsupported("a 3D stranded coil without a W Potential or W field")),
        };
        (None, wbase)
    };
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal(WHO, x.to_string()))?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let dt = ts.dt;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.etype.0, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        if pt.w.len() + nn != ps.len() {
            return Err(unsupported("an element whose dofs are not its nodes and edges"));
        }
        let b = &pt.basis[..nn];
        let mut w = [0.0; 3];
        match &wvec_nodes {
            Some(Some(v)) => {
                for (c, wc) in w.iter_mut().enumerate() {
                    for k in 0..nn {
                        *wc += b[k] * v[k][c];
                    }
                }
            }
            Some(None) => {}
            None => {
                // w = -MATMUL(WBase(1:nn), dBasisdx(1:nn,:)).
                for (c, wc) in w.iter_mut().enumerate() {
                    let mut g = 0.0;
                    for k in 0..nn {
                        g += wbase[k] * pt.dbasis[k][c];
                    }
                    *wc = -g;
                }
            }
        }
        let local_c = crate::mgdyn2d::interp(b, t11);
        if !comp.use_coil_resistance {
            // I * R, R = (1/sigma js, js).
            let ww = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
            let local_r = comp.n_j * comp.n_j * rule.s[t] * pt.det_j * ww / local_c * 1.0 / comp.voltage_factor;
            comp.resistance += local_r;
            cm.add(vvar, ivar, local_r)?;
        }
        for (j, wj) in pt.w.iter().enumerate() {
            let q = nn + j;
            if comp.n_j != 0.0 {
                let wdot = wj[0] * w[0] + wj[1] * w[1] + wj[2] * w[2];
                // (d/dt a, w).
                let val = comp.n_j * rule.s[t] * pt.det_j * wdot / dt;
                let val = val / comp.voltage_factor;
                cm.add(vvar, ps[q], tscl * val)?;
                cm.rhs[vvar - 1] += ppot[q] * val;
                // I (w, rot a').
                let val = -comp.n_j * rule.s[t] * pt.det_j * wdot;
                let val = val * comp.symmetry_coeff;
                cm.add(ps[q], ivar, val)?;
            }
        }
    }
    Ok(())
}

/// `Add_foil_winding` (CircuitsAndDynamics.F90:1032-1226), transient 3D:
/// the voltage polynomial `V(alpha)` (alpha the `Alpha` field times the
/// coil thickness) with `gradv = grad W`, the conductivity tensor turned
/// by the element's `RotM` at each point (the resistance from its
/// unturned `C(3,3)`), `(C V(alpha) gradv, V'(alpha) gradv)`, `(C d/dt a,
/// V'(alpha) gradv)` by backward differences and `(C V(alpha) gradv, a')`.
#[allow(clippy::too_many_arguments)]
fn add_foil_winding_transient_3d(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    cp: &ParamMap,
    tcoef: &[[[f64; 3]; 3]],
    comp: &mut Component,
    value_id: usize,
    pdofs: usize,
    nm: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const WHO: &str = "Add_foil_winding";
    use crate::local::{dot, matvec};
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    let alpha = local_solution(ctx, "alpha", e);
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let wid = crate::wsolve::w_potential_var(ctx).ok_or_else(|| unsupported("a 3D foil winding without a W Potential or W field"))?;
    let wbase = crate::wsolve::local_field_of(ctx, wid, e)?;
    let rotm = crate::wsolve::element_rotm(ctx, e, cp)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal(WHO, x.to_string()))?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let dt = ts.dt;
    let tot = pdofs - 1;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.etype.0, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        if pt.w.len() + nn != ps.len() {
            return Err(unsupported("an element whose dofs are not its nodes and edges"));
        }
        let b = &pt.basis[..nn];
        let sdet = rule.s[t] * pt.det_j;
        // gradv = MATMUL(WBase(1:nn), dBasisdx(1:nn,:)).
        let mut gradv = [0.0; 3];
        for (c, g) in gradv.iter_mut().enumerate() {
            for k in 0..nn {
                *g += wbase[k] * pt.dbasis[k][c];
            }
        }
        let mut c = [[0.0; 3]; 3];
        for (i, ci) in c.iter_mut().enumerate() {
            for (j, cij) in ci.iter_mut().enumerate() {
                let mut v = 0.0;
                for k in 0..nn {
                    v += tcoef[k][i][j] * b[k];
                }
                *cij = v;
            }
        }
        // I * R, R = (1/sigma js, js).
        let local_r = comp.n_j * comp.n_j * rule.s[t] * pt.det_j / c[2][2] / comp.voltage_factor;
        let c = crate::local::rotate_tensor(&c, &rotm, b);
        let local_alpha = crate::mgdyn2d::interp(b, &alpha) * comp.coil_thickness;
        comp.resistance += local_r;
        let cg = matvec(&c, &gradv);
        for vt in 0..=tot {
            let local_vtest = local_alpha.powi(vt as i32);
            let test = vt + 1 + value_id;
            for vp in 0..=tot {
                let local_v = local_alpha.powi(vp as i32);
                let dof = vp + 1 + value_id;
                // (sigma V(alpha) grad v0, V'(alpha) grad si).
                let val = sdet * local_v * local_vtest * dot(&cg, &gradv);
                let val = val * comp.voltage_factor;
                cm.add(test + nm, dof + nm, val)?;
            }
            for (j, wj) in pt.w.iter().enumerate() {
                let q = nn + j;
                // (sigma d/dt a, V'(alpha) grad si).
                let val = sdet * local_vtest * dot(&matvec(&c, wj), &gradv) / dt;
                cm.add(test + nm, ps[q], tscl * val)?;
                cm.rhs[test + nm - 1] += ppot[q] * val;
            }
        }
        for vp in 0..=tot {
            let local_v = local_alpha.powi(vp as i32);
            let dof = vp + 1 + value_id;
            for (j, wj) in pt.w.iter().enumerate() {
                let val = sdet * local_v * dot(&cg, wj);
                let val = val * comp.voltage_factor;
                cm.add(ps[nn + j], dof + nm, val)?;
            }
        }
    }
    Ok(())
}

/// `Add_massive` (CircuitsAndDynamics.F90:790-1028), transient 3D with a
/// first-order FEM solver: with `gradv = grad W` of the wire direction
/// potential at `GaussPoints(Element)` and the Whitney basis `W_j` of the
/// element's edges (dofs `nn+1..nd`), `Vi (sigma gradv, gradv)`, `(sigma
/// d/dt a, gradv)` by backward differences and `Vi (sigma gradv, a')`.
#[allow(clippy::too_many_arguments)]
fn add_massive_transient_3d(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    t11: &[f64],
    comp: &mut Component,
    vvar: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    const WHO: &str = "Add_massive";
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    if ctx.body_params(e).and_then(|b| b.material).is_some_and(|m| m.get("london lambda").is_some()) {
        return Err(unsupported("London Lambda in a massive coil"));
    }
    let wid = crate::wsolve::w_potential_var(ctx).ok_or_else(|| unsupported("a 3D massive coil without a W Potential or W field"))?;
    let wbase = crate::wsolve::local_field_of(ctx, wid, e)?;
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| SolverError::fatal(WHO, x.to_string()))?;
    let mut status = elmer_fe::metric::MetricStatus::default();
    let dt = ts.dt;
    for t in 0..rule.len() {
        let pt = crate::local::eval_point(el.etype.0, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        if pt.w.len() + nn != ps.len() {
            return Err(unsupported("an element whose dofs are not its nodes and edges"));
        }
        let b = &pt.basis[..nn];
        // gradv = MATMUL(WBase(1:nn), dBasisdx(1:nn,:)).
        let mut gradv = [0.0; 3];
        for (c, g) in gradv.iter_mut().enumerate() {
            for k in 0..nn {
                *g += wbase[k] * pt.dbasis[k][c];
            }
        }
        let local_c = crate::mgdyn2d::interp(b, t11);
        // Vi (sigma grad v0, grad si).
        let gg = gradv[0] * gradv[0] + gradv[1] * gradv[1] + gradv[2] * gradv[2];
        let val = rule.s[t] * pt.det_j * local_c * gg;
        let val = val * comp.voltage_factor;
        comp.conductance += val.abs();
        cm.add(vvar, vvar, val)?;
        for (j, wj) in pt.w.iter().enumerate() {
            let q = nn + j;
            // (sigma d/dt a, grad si).
            let val = rule.s[t] * pt.det_j * (wj[0] * gradv[0] + wj[1] * gradv[1] + wj[2] * gradv[2]);
            cm.add(vvar, ps[q], tscl * val * local_c / dt)?;
            cm.rhs[vvar - 1] += ppot[q] * val * local_c / dt;
            // Vi (sigma grad v0, a').
            let val = rule.s[t] * pt.det_j * local_c * (gradv[0] * wj[0] + gradv[1] * wj[1] + gradv[2] * wj[2]);
            let val = val * comp.voltage_factor;
            cm.add(ps[q], vvar, val)?;
        }
    }
    Ok(())
}

/// `Add_foil_winding` (CircuitsAndDynamics.F90:1032), transient 2D.
#[allow(clippy::too_many_arguments)]
fn add_foil_winding_transient(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    tcoef: &[(f64, f64)],
    comp: &mut Component,
    value_id: usize,
    pdofs: usize,
    nm: usize,
    ps: &[usize],
    ts: &TransientState,
    cm: &mut CircuitMatrix,
) -> Result<(), SolverError> {
    let axi = csymmetry(ctx)?;
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let nn = xyz.len();
    let alpha = local_solution(ctx, "alpha", e);
    let (tscl, ppot) = ts.previous(ctx, ps)?;
    let t33: Vec<f64> = tcoef.iter().map(|t| t.1).collect();
    let model_depth = circuit_model_depth(ctx)?;
    let dt = ts.dt;
    let tot = pdofs - 1;
    for pt in points(el.etype, &xyz, axi)? {
        let b = &pt.basis[..nn];
        let mut grads_coeff = -1.0;
        if axi {
            grads_coeff /= pt.x;
        }
        let circ_eq_coeff = model_depth;
        grads_coeff /= circ_eq_coeff;
        let c11 = crate::mgdyn2d::interp(b, &t33);
        // I * R, R = (1/sigma js, js).
        let local_r = comp.n_j * comp.n_j * pt.s * pt.det_j / c11 * circ_eq_coeff / comp.voltage_factor;
        let local_alpha = crate::mgdyn2d::interp(b, &alpha) * comp.coil_thickness;
        comp.resistance += local_r;
        for vt in 0..=tot {
            let local_vtest = local_alpha.powi(vt as i32);
            let test = vt + 1 + value_id;
            for vp in 0..=tot {
                let local_v = local_alpha.powi(vp as i32);
                let dof = vp + 1 + value_id;
                // (sigma V(alpha) grad v0, V'(alpha) grad si).
                let val = pt.s * pt.det_j * local_v * local_vtest * c11 * (grads_coeff * grads_coeff) * circ_eq_coeff;
                let val = val * comp.voltage_factor;
                cm.add(test + nm, dof + nm, val)?;
            }
            for j in 0..nn {
                // (sigma d/dt a, V'(alpha) grad si).
                let val = pt.s * pt.det_j * local_vtest * c11 * b[j] * grads_coeff * circ_eq_coeff / dt;
                cm.add(test + nm, ps[j], tscl * val)?;
                cm.rhs[test + nm - 1] += ppot[j] * val;
            }
        }
        for vp in 0..=tot {
            let local_v = local_alpha.powi(vp as i32);
            let dof = vp + 1 + value_id;
            for j in 0..nn {
                let val = pt.s * pt.det_j * local_v * c11 * b[j] * grads_coeff;
                let val = val * comp.voltage_factor;
                cm.add(ps[j], dof + nm, val)?;
            }
        }
    }
    Ok(())
}

/// `CircuitsAndDynamics` (CircuitsAndDynamics.F90:107) in a transient run:
/// builds the circuit model once, takes the circuit values of the last
/// step from the FEM solver's Lagrange multiplier at each new timestep,
/// and assembles the circuit equations with the coil couplings into the
/// FEM solver's `AddMatrix`. Refused: a steady-state run, rotating
/// machines (`SetDynamicAngle`), a second-order FEM solver and `Export
/// Circuit Variables`.
#[derive(Default)]
pub struct CircuitsTransient {
    /// `Ckt % Tstep` and `Ckt % Crt`.
    tstep: Option<i64>,
    crt: Vec<f64>,
}

impl Solver for CircuitsTransient {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = TRANSIENT;
        if !transient {
            return Err(unsupported("CircuitsAndDynamics in a steady-state simulation"));
        }
        for k in ["save circuit matrix", "export circuit variables"] {
            if ctx.params().logical(k) == Some(true) {
                return Err(unsupported(format!("'{k}'")));
            }
        }
        if ctx.simulation_params().get("rotor angle").is_none() {
            let rot = match ctx.params().logical("rotating machine") {
                Some(r) => r,
                None => ctx.sim.model.boundary_conditions.iter().any(|bc| {
                    bc.logical("rotational projector") == Some(true) || bc.logical("anti rotational projector") == Some(true)
                }),
            };
            if rot {
                return Err(unsupported("a rotating machine (Rotor Angle, SetDynamicAngle)"));
            }
        }
        let sid = ctx.solver_id();
        ctx.sim.circuits.get_or_create(sid);
        ctx.sim.circuits.active = Some(sid);
        check_stale(ctx, sid)?;
        if ctx.sim.circuits.models[&sid].built_nm.is_none() {
            build(ctx, sid, false)?;
        }
        let mut model = ctx.sim.circuits.models[&sid].clone();
        let a_ix = slot_of(ctx, model.asolver_id.expect("built"));
        if ctx.sim.slots[a_ix].time_order == 2 {
            return Err(unsupported("circuits on a second-order (Electrodynamics) FEM solver"));
        }
        let step = ctx.scalar("timestep").map_or(0, |t| t.round() as i64);
        if self.tstep != Some(step) {
            self.tstep = Some(step);
            // The circuit values of the previous timestep.
            let tot_n = model.circuit_tot_n;
            self.crt = vec![0.0; tot_n];
            if let Some(id) = ctx.sim.vars.id(&model.mult_name) {
                let v = &ctx.sim.vars.by_id(id).values;
                if v.len() < tot_n {
                    return Err(SolverError::fatal(CALLER, "Lagrange multiplier is too small for circuits!"));
                }
                self.crt.copy_from_slice(&v[..tot_n]);
                // Solver % Variable => LagrangeVar (CircuitsAndDynamics.F90:271-276):
                // this solver's norm and convergence are then those of the
                // Lagrange multiplier. Its PrevValues(:,1), set here in
                // Elmer, is what `crt` keeps.
                let own = slot_of(ctx, sid);
                if ctx.sim.slots[own].variable != Some(id) {
                    ctx.info(CALLER, "Associating circuit variable to Lagrange values!", 8);
                    ctx.sim.slots[own].variable = Some(id);
                }
            }
        }
        let Some(pattern) = model.pattern.clone() else { return Ok(()) };
        let (nm, perm) = asolver_system(ctx, a_ix, false)?;
        let own = slot_of(ctx, sid);
        let ts = TransientState { dt, order: ctx.sim.slots[own].order, timestep: step, a_ix };
        let mut cm = CircuitMatrix::zeroed(&pattern);
        for c in &mut model.circuits {
            add_basic_circuit_equations_transient(ctx, c, nm, &self.crt, dt, &mut cm)?;
            add_component_equations_transient(ctx, c, nm, &perm, &ts, &mut cm)?;
        }
        ctx.sim.slots[a_ix].add_matrix = Some(cm.into_add_matrix());
        ctx.sim.circuits.models.insert(sid, model);
        ctx.info(CALLER, "Finished assembly of circuit matrix", 12);
        Ok(())
    }
}

/// `ResolveCircuitModel` (CircuitUtils.F90:205): the model built on the
/// declared host, else the only one, else the active one.
fn resolve_circuit_model(ctx: &SolverCtx<'_>, caller: &str) -> Result<usize, SolverError> {
    let me = ctx.solver_id() - 1;
    let (host, explicit) = find_circuit_host(&ctx.sim.model.solvers, me, caller)?;
    if let Some(h) = host {
        if let Some(m) = ctx.sim.circuits.of_asolver(h + 1) {
            return Ok(m.solver_id);
        }
        if explicit {
            return Err(SolverError::fatal(caller, format!("No circuits have been built on solver {}", h + 1)));
        }
    }
    let built: Vec<usize> = ctx.sim.circuits.models.keys().copied().collect();
    if built.len() == 1 {
        return Ok(built[0]);
    }
    if built.len() > 1 {
        ctx.info(caller, "Several circuit solvers exist, using the one that ran last. Give \"Master Solver\" to be explicit.", 5);
    }
    ctx.sim.circuits.active.ok_or_else(|| SolverError::fatal(caller, "No circuit model to work on!"))
}

/// `CircuitsOutput` (CircuitsAndDynamics.F90:2635).
pub struct CircuitsOutput;

impl Solver for CircuitsOutput {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = OUTPUT;
        ctx.default_start()?;
        let sid = resolve_circuit_model(ctx, CALLER)?;
        ctx.sim.circuits.active = Some(sid);
        let mut model = ctx.sim.circuits.models[&sid].clone();
        if model.asolver_id.is_none() {
            return Err(SolverError::fatal(CALLER, "ASolver not found!"));
        }
        if ctx.params().get("eec frequency").is_some() {
            return Err(unsupported("EEC Frequency"));
        }
        if ctx.params().logical("export circuit variables") == Some(true) {
            return Err(unsupported("Export Circuit Variables"));
        }
        let prefix = ctx.params().string("scalars prefix").unwrap_or("res:").to_string();
        let tot_n = model.circuit_tot_n;
        let mut crt = vec![0.0; tot_n];
        if let Some(id) = ctx.sim.vars.id(&model.mult_name) {
            let v = &ctx.sim.vars.by_id(id).values;
            ctx.info(CALLER, &format!("Initializing Lagrange multipliers of size: {}", v.len()), 8);
            if v.len() < tot_n {
                return Err(SolverError::fatal(CALLER, "Lagrange multiplier shorter than the circuit unknowns"));
            }
            crt.copy_from_slice(&v[..tot_n]);
            // Each circuit unknown from its owner, summed over the
            // partitions (CircuitsAndDynamics.F90:2797-2804).
            if model.parallel {
                let owner = circuit_row_owners(&model, ctx.comm.size())?;
                let me = ctx.comm.rank();
                for (x, &o) in crt.iter_mut().zip(&owner) {
                    if o != me {
                        *x = 0.0;
                    }
                }
                ctx.comm.sum_f64(&mut crt);
            }
        }
        let time = ctx.sim.vars.scalar("time").unwrap_or(0.0);
        let mut results: Vec<(String, f64, u8)> = Vec::new();
        results.push((format!("{prefix} time"), time, 0));
        ctx.info(CALLER, "Writing Circuit Results", 5);
        let out = |name: String, v: f64, level: u8, results: &mut Vec<(String, f64, u8)>| {
            results.push((format!("{prefix} {name}"), v, level));
        };
        for (p, c) in model.circuits.iter_mut().enumerate() {
            ctx.info(CALLER, &format!("Writing Circuit Variables for Circuit {}", p + 1), 8);
            ctx.info(CALLER, &format!("There are {} Circuit Variables", c.n), 8);
            for (i, cv) in c.variables.iter().enumerate() {
                if c.harmonic {
                    out(format!("{} re", c.names[i]), crt[cv.value_id - 1], 10, &mut results);
                    out(format!("{} im", c.names[i]), crt[cv.im_value_id - 1], 10, &mut results);
                    for jj in 1..=cv.pdofs {
                        out(format!("{} re dof {jj}", c.names[i]), crt[cv.value_id + 2 * jj - 1], 10, &mut results);
                        out(format!("{} im dof {jj}", c.names[i]), crt[cv.value_id + 2 * jj], 10, &mut results);
                    }
                } else {
                    out(c.names[i].clone(), crt[cv.value_id - 1], 10, &mut results);
                    for jj in 1..=cv.pdofs {
                        out(format!("{} dof {jj}", c.names[i]), crt[cv.value_id + jj - 1], 10, &mut results);
                    }
                }
            }
            ctx.info(CALLER, &format!("Writing Component Variables for Circuit {}", p + 1), 8);
            for comp in &mut c.components {
                if comp.resistance.abs() < f64::MIN_POSITIVE && comp.conductance.abs() > f64::MIN_POSITIVE {
                    comp.resistance = 1.0 / comp.conductance;
                }
                let id = comp.component_id;
                out(format!("r_component({id})"), comp.resistance, 8, &mut results);
                let iv = &c.variables[comp.ivar.expect("ivar")];
                let im = if c.harmonic { crt[iv.im_value_id - 1] } else { 0.0 };
                let current = Complex64::new(crt[iv.value_id - 1], im);
                let a = current.norm();
                let p_dc = a * a * comp.resistance;
                out(format!("p_dc_component({id})"), p_dc, 8, &mut results);
                let key = format!("{prefix} Power re in Component {id}");
                if let Some(power) = ctx.creal(ctx.simulation_params(), &key)? {
                    if a > f64::MIN_POSITIVE {
                        out(format!("p_ac_component({id})"), power, 8, &mut results);
                        out(format!("r_ac_component({id})"), power / (a * a), 8, &mut results);
                        out(format!("AC to DC of component {id}"), power / p_dc, 8, &mut results);
                    }
                }
            }
        }
        for (k, v, level) in results {
            if level > 0 {
                // '(A,T34,ES15.4)': the name in the first 33 columns.
                let name = k.strip_prefix(&format!("{prefix} ")).unwrap_or(&k);
                let shown: String = name.chars().take(33).collect();
                ctx.info(CALLER, &format!("{shown:<33}{}", elmer_solver::fortran_fmt::es(v, 15, 4)), level);
            }
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, &k, v);
        }
        ctx.sim.circuits.models.insert(sid, model);
        ctx.default_finish()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `SetCircuitsParallelInfo`'s `RowOwner`: the re and im rows of each
    /// circuit dof go to its variable's owner, the first circuit's to
    /// partition 0 and a later one's to the last (AddVariableToCircuit);
    /// a row no variable claims is refused.
    #[test]
    fn circuit_rows_take_their_variables_owner() {
        let mut first = Circuit { n: 2, harmonic: true, variables: vec![CircuitVariable { dofs: 1, ..Default::default() }; 2], ..Default::default() };
        let mut second = Circuit { n: 1, harmonic: true, variables: vec![CircuitVariable { dofs: 1, ..Default::default() }], ..Default::default() };
        let mut tot_n = 0;
        for v in 0..2 {
            add_variable_to_circuit(&mut first, v, &mut tot_n, 1, 3).unwrap();
        }
        add_variable_to_circuit(&mut second, 0, &mut tot_n, 2, 3).unwrap();
        let mut model = CircuitModel { circuit_tot_n: tot_n, circuits: vec![first, second], ..Default::default() };
        assert_eq!(circuit_row_owners(&model, 3).unwrap(), vec![0, 0, 0, 0, 2, 2]);
        model.circuit_tot_n += 2;
        assert!(circuit_row_owners(&model, 3).is_err());
    }

    /// The transient values are those of a gfortran -O3 build of the
    /// expression: the default-kind `REAL()`s are single precision.
    #[test]
    fn foil_dof_factors_round_to_single() {
        assert_eq!(foil_dof_factor_transient(100.0, 0.01, 3), -3.333_333_206_176_758e-3);
        assert_eq!(foil_dof_factor_transient(32.3, 0.01, 1), -3.229_999_923_706_055e1);
        let one = Complex64::new(1.0, 0.0);
        assert_eq!(foil_dof_factor(one, 32.3, 0.01, 1).re, -3.229_999_923_706_055e1);
        // The harmonic quotient is a double one.
        assert_eq!(foil_dof_factor(one, 100.0, 0.01, 3).re, -100.0 / 3.0 * (0.01 * 0.01));
    }

    fn section(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    /// `GetCircuitModelDepth`: only a given depth, and only a parallel
    /// solver's, is shared by the slices.
    #[test]
    fn the_model_depth_is_shared_by_the_slices() {
        use crate::test2d::{model, run, with_ctx, Twin};
        let depth = |given: bool, parallel: bool| {
            let mut m = model(crate::statmag::PROCEDURE, &[("Variable", Value::Str("A".into()))]);
            m.simulation.insert("Number of Slices", Value::Integer(vec![4]));
            m.boundary_conditions[0].insert("A", Value::real(0.0));
            if given {
                m.simulation.insert("Circuit Model Depth", Value::real(0.2));
            }
            let (mesh, mut sim) = run(m).unwrap();
            let get = |ctx: &mut SolverCtx<'_>| circuit_model_depth(ctx).unwrap();
            if parallel {
                with_ctx(&mesh, &mut sim, &Twin { max: 0.0 }, get)
            } else {
                with_ctx(&mesh, &mut sim, &elmer_core::SerialComm, get)
            }
        };
        assert_eq!(depth(true, false), 0.2);
        assert_eq!(depth(true, true), 0.2 / 4.0);
        assert_eq!(depth(false, true), 1.0);
    }

    /// The harmonic circuit solver's `_init` defaults, and the binding of
    /// a circuit solver without `Exec Solver` to its `Master Solver`.
    #[test]
    fn init_defaults_and_binding() {
        let proc = |e: &str| Value::Str(format!("CircuitsAndDynamics {e}"));
        let mut solvers = vec![
            section(&[("Procedure", proc(HARMONIC)), ("Exec Solver", Value::Str("Always".into())), ("Variable", Value::Str("X".into()))]),
            section(&[("Procedure", Value::Str("MagnetoDynamics2D MagnetoDynamics2DHarmonic".into()))]),
            section(&[("Procedure", proc(HARMONIC)), ("Master Solver", Value::Integer(vec![2]))]),
            section(&[("Procedure", proc(OUTPUT)), ("Master Solver", Value::Integer(vec![2]))]),
        ];
        init_sections(&mut solvers, &elmer_core::NullLogger).unwrap();
        assert_eq!(solvers[0].string("variable"), Some("X"));
        assert_eq!(solvers[0].logical("no matrix"), Some(true));
        assert_eq!(solvers[0].logical("variable output"), Some(false));
        assert_eq!(solvers[2].string("variable"), Some("-global cmplxckt"));
        assert_eq!(solvers[2].string("exec solver"), Some("never"));
        assert_eq!(int_list(&solvers[1], "pre solvers"), Some(vec![3]));
        assert_eq!(int_list(&solvers[1], "post solvers"), Some(vec![4]));
        assert_eq!(solvers[3].string("exec solver"), Some("never"));
    }

    /// gfortran's complex division: a real quotient stays the exact real
    /// division (the naive `(a c + b d) / (c^2 + d^2)` does not), and both
    /// branches of Smith's algorithm give the quotient.
    #[test]
    fn complex_division_as_gfortran() {
        let (a, c) = (0.1, 3.0);
        let q = cdiv(Complex64::new(a, 0.0), Complex64::new(c, 0.0));
        assert_eq!(q.re.to_bits(), (a / c).to_bits());
        assert_eq!(q.im, 0.0);
        for (num, den) in [((1.0, 2.0), (3.0, -4.0)), ((1.0, 2.0), (-0.5, 7.0))] {
            let q = cdiv(Complex64::new(num.0, num.1), Complex64::new(den.0, den.1));
            let r = Complex64::new(num.0, num.1) / Complex64::new(den.0, den.1);
            assert!((q - r).norm() < 1e-15 * r.norm());
        }
    }

    #[test]
    fn component_variable_names() {
        assert!(is_component_name("i_component(12)"));
        assert!(is_component_name("v_component(1)"));
        assert!(!is_component_name("i_testsource"));
        assert_eq!(component_id_of("v_component( 7 )").unwrap(), 7);
        assert!(component_id_of("v_component(x)").is_err());
    }
}
