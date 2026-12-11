//! Steady-state `WhitneyAVSolver` with the Piola-transformed edge basis
//! of the first kind (`Use Piola Transform = True`, and of degree 2 with
//! `Quadratic Approximation`): `DoSolve` through the
//! solver framework, whose `elmer-pdofs` layout of the `Element`
//! definition (`n:1 e:1 -brick b:3 -quad_face b:2`, or the `n:0` one
//! without the scalar potential) numbers the nodal, edge, face and bubble
//! DOFs as Elmer's `GetElementDOFs` does.
//!
//! `LocalMatrix` is the lowest-order kernel ([`crate::local::add_bulk_point`])
//! with `ElementInfo(..., EdgeBasis, RotBasis, USolver)` taking the Piola
//! branch: `EdgeElementInfo(ApplyPiolaTransform=.TRUE.)`, whose nodal
//! `Basis` / `dBasisdx` are the p-reference element's. The rule is
//! `GaussPointsAdapt(EdgeBasis=.TRUE.)`: `ElementalNp = [1,2,3,9,11,27,18,27]`
//! on the p-reference element.
//!
//! `DefaultDirichletBCs` sets the nodal values (`P`) and, for `P {e}`, the
//! DOFs of the boundary face's edges and of the face itself
//! (`VectorElementEdgeDOFs` / `SolveLocalFaceDOFs`); only zero `{e}` values
//! are ported, for which both give zero. `ConstrainUnused` follows.
//!
//! `Fix Input Current Density` (by default, in steady state, whether a body
//! force gives a `Current Density`): `LocalMatrix` adds `(L, grad v)` and
//! `L v` of each point to the fixing potential's sources ([`crate::jfix`]),
//! which is solved after `DefaultFinishBulkAssembly`; `LocalFixMatrix` then
//! adds `(-grad Jfix, eta)` of the Piola functions at the same points.
//! Serial, with one nonlinear iteration.
//!
//! The reluctivity is a scalar, a tensor `Reluctivity(3,3)` given at the
//! nodes, or a `Reluctivity Function` of `B` at each point
//! ([`crate::reluct`]); with a function `DoSolve` runs in the nonlinear
//! iteration (WhitneyAVSolver.F90:649-686), Newton's derivative by central
//! differences. The material `Magnetization` is used where the body force
//! gives none.
//!
//! Bricks only: the 8-node one, and the 27-node one whose geometry and
//! nodal (scalar potential) basis are its own 27-node functions.
//!
//! Coil components (WhitneyAVSolver.F90:895-916) on the transient
//! lowest-order Whitney basis: the conductivity of
//! `GetElectricConductivityTensor(CoilBody)`, turned by the element's
//! `RotM` in a foil winding (and by the zero `RotM` of a stranded coil),
//! without the nodal conductor terms unless `Activate Constraint`, without
//! `<C A, eta>` in a stranded coil. The circuit matrix of
//! `CircuitsAndDynamics` is merged by `DefaultSolve`.
//!
//! Refused: the second-kind basis, other element types, the boundary terms of
//! `LocalMatrixBC` / air gaps / thin lines, coils of a steady or Piola
//! solve, `Activate Constraint`, velocities, `Fix Input
//! Current Density` over more than one nonlinear iteration and the options
//! [`crate::steady`] refuses.

use std::collections::HashMap;
use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe_hp::edge::{edge_element_info_geometry, edge_element_info_nodal};
use elmer_fe_hp::face::{BRICK_FACE_MAP, TETRA_FACE_MAP};
use elmer_solver::{SolverCtx, SolverError};

use crate::case::has_prefix;
use crate::local::{add_bulk_point_ext, BulkCoeffs, Local, PointExtra};
use crate::material::{conductivity, const_real, const_vector, reluctivity};
use crate::topology::edge_map;

const CALLER: &str = "WhitneyAVSolver";

/// Whether the section asks for a Piola-transformed basis
/// (`EdgeElementStyle`).
pub fn is_piola(sp: &ParamMap) -> bool {
    ["use piola transform", "quadratic approximation", "second kind basis"]
        .iter()
        .any(|k| sp.logical(k) == Some(true))
}

/// `WhitneyAVSolver_Init0`'s `Element` for the Piola basis of the first
/// kind (`second_order`: `Quadratic Approximation`) in steady state.
pub fn init_element(static_cond: bool, second_order: bool) -> &'static str {
    match (static_cond, second_order) {
        (true, false) => "n:1 e:1 -brick b:3 -quad_face b:2",
        (false, false) => "n:0 e:1 -brick b:3 -quad_face b:2",
        (true, true) => "n:1 e:2 -brick b:6 -prism b:2 -pyramid b:3 -quad_face b:4 -tri_face b:2",
        (false, true) => "n:0 e:2 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2",
    }
}

/// `EdgeBasisDegree`: 2 with `Quadratic Approximation`, else 1; 0 stands
/// for the lowest-order Whitney basis without the Piola transform, which
/// the transient `WhitneyAVSolver` runs through this module too.
pub(crate) fn degree(sp: &ParamMap) -> u8 {
    if !is_piola(sp) {
        0
    } else if sp.logical("quadratic approximation") == Some(true) {
        2
    } else {
        1
    }
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER} (Piola): {}", m.into()))
}

fn magneto(e: crate::error::MagnetoError) -> SolverError {
    e.into()
}

const BC_TERMS: &[&str] = &[
    "magnetic field strength",
    "magnetic transfer coefficient",
    "electric current density",
    "electric transfer coefficient",
    "perfect electric conductor",
    "outflow bc",
    "thin line crossection area",
    "air gap length",
    "thin sheet thickness",
    "layer thickness",
];

/// `Fix Input Current Density`; without it, whether any body force gives a
/// `Current Density`, in steady state only (WhitneyAVSolver.F90:627-631).
fn jfix_on(ctx: &SolverCtx<'_>, sp: &ParamMap) -> bool {
    let model = &ctx.sim.model;
    let transient = model
        .simulation
        .string("simulation type")
        .is_some_and(|t| t.trim().eq_ignore_ascii_case("transient"));
    sp.logical("fix input current density")
        .unwrap_or_else(|| !transient && model.body_forces.iter().any(|bf| has_prefix(bf, "current density")))
}

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    for k in crate::steady::REFUSED_SOLVER_KEYS {
        if matches!(
            *k,
            "use piola transform"
                | "quadratic approximation"
                | "constant system"
                | "current density name"
                | "use nodal coilcurrent"
                | "use elemental coilcurrent"
                | "calculate magnetic norm"
        ) {
            continue;
        }
        match sp.get(k) {
            None | Some(Value::Logical(false)) => {}
            Some(v) if crate::steady::inert(k, v) => {}
            Some(_) => return Err(unsupported(format!("option '{k}'"))),
        }
    }
    if sp.logical("bubbles in global system") == Some(false) {
        return Err(unsupported("Bubbles in Global System = False"));
    }
    let model = &ctx.sim.model;
    let sim_type = model.simulation.string("simulation type").unwrap_or("steady state");
    let st = sim_type.trim().to_ascii_lowercase();
    if !st.starts_with("steady") && st != "transient" {
        return Err(unsupported(format!("Simulation Type = {sim_type}")));
    }
    // `SteadyGauge` (WhitneyAVSolver.F90:444): of the lowest-order basis on
    // `n:1 e:1`, as the own steady assembly has it; `TransientGauge` (the
    // collected constraint) is not ported.
    if sp.logical("use lagrange gauge") == Some(true) {
        if st == "transient" || degree(sp) != 0 {
            return Err(unsupported("'Use Lagrange Gauge' in a transient run or with the Piola basis"));
        }
        if sp.logical("static conductivity") == Some(true) {
            return Err(unsupported("the Lagrange gauge with Static Conductivity"));
        }
    }
    if st == "transient" {
        if sp.logical("use global mass matrix") != Some(true) {
            return Err(SolverError::fatal(CALLER, "a transient run without the global mass matrix of WhitneyAVSolver_Init0"));
        }
        if ctx.params().integer("time derivative order").is_some_and(|o| o != 1) {
            return Err(unsupported("a second-order time derivative"));
        }
        if degree(sp) == 2 {
            return Err(unsupported("a transient second-order basis"));
        }
    }
    match sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() {
        Some("direct") | Some("block") => return Err(unsupported("a direct or block linear solver")),
        _ => {}
    }
    if jfix_on(ctx, sp) {
        // JfixBulkAssembly skips the halo elements (`PartIndex /= MyPe`),
        // MarkOuterNodes their faces: not ported.
        if ctx.comm.size() > 1 && ctx.sim.halo_elements().is_some() {
            return Err(unsupported("Fix Input Current Density (JFixPotentialSolver) with halo elements"));
        }
    }
    if !model.components.is_empty() {
        if st != "transient" || degree(sp) != 0 {
            return Err(unsupported("Component sections (coils) outside a transient lowest-order Whitney solve"));
        }
        for cp in &model.components {
            if cp.logical("activate constraint") == Some(true) {
                return Err(unsupported("'Activate Constraint' (the automatic electrode BC)"));
            }
        }
        for bf in &model.body_forces {
            if has_prefix(bf, "electric potential") {
                return Err(unsupported("body force 'electric potential' with coil components"));
            }
        }
    }
    for bf in &model.body_forces {
        for k in ["angular velocity", "lorentz velocity", "local lagrange gauge", "current density multiplier"] {
            // The steady motion terms (HasVelocity, WhitneyAVSolver.F90:
            // 2131-2135, 2354-2391); the transient ones are not ported.
            if st != "transient" && matches!(k, "angular velocity" | "lorentz velocity") {
                continue;
            }
            if has_prefix(bf, k) {
                return Err(unsupported(format!("body force '{k}'")));
            }
        }
    }
    for m in &model.materials {
        if has_prefix(m, "electric permittivity") {
            return Err(unsupported("material 'electric permittivity'"));
        }
        // The steady branch drops the conductor terms of a laminate stack
        // (WhitneyAVSolver.F90:2330): only the transient MASS term is ported.
        if m.get("laminate stack model").is_some() && st != "transient" {
            return Err(unsupported("a steady 'Laminate Stack Model'"));
        }
    }
    let var = ctx.variable_name().unwrap_or("av").to_ascii_lowercase();
    let path = crate::avdirichlet::Path::Framework;
    if let Some(k) = crate::avdirichlet::refused(model.boundary_conditions.iter(), model.body_forces.iter(), &var, path) {
        return Err(unsupported(k));
    }
    if ctx.comm.size() > 1 && model.body_forces.iter().any(|bf| bf.get(&format!("{var} passive")).is_some()) {
        // Their node tags are communicated (BoundaryConditionUtils.F90:983).
        return Err(unsupported(format!("body force '{var} passive' in parallel")));
    }
    // `Apply Mortar BCs`: the framework's mortar constraints (elmer-run's
    // MortarSolver) take the `Mortar BC` boundaries. With an explicit False
    // this solver leaves them to others (the auxiliary space solvers).
    let mortar = sp.logical("apply mortar bcs").is_some();
    for bc in &model.boundary_conditions {
        for k in crate::steady::REFUSED_BC_PREFIXES.iter().chain(BC_TERMS) {
            if mortar && *k == "mortar bc" {
                continue;
            }
            // Thin lines: LocalMatrixThinLine in the boundary loop
            // ([`thin_lines`]).
            if *k == "thin line crossection area" {
                continue;
            }
            // The steady stiffness matrix takes neither transfer
            // coefficient (see `edge_mass_coefficient` of
            // [`crate::steady`]).
            if st != "transient" && matches!(*k, "magnetic transfer coefficient" | "electric transfer coefficient") {
                continue;
            }
            // `Electric Current Density = 0` alone: LocalMatrixBC's
            // matrices and vector are zero (see [`zero_current_density`]).
            if *k == "electric current density" && zero_current_density(bc) {
                continue;
            }
            if has_prefix(bc, k) {
                return Err(unsupported(format!("boundary condition '{k}'")));
            }
        }
    }
    Ok(())
}

/// Whether the BC's `Electric Current Density` keywords are the scalar
/// alone, a constant zero. With no other term of the boundary loop
/// (WhitneyAVSolver.F90:1078-1095; the others are refused) `LocalMatrixBC`
/// (WhitneyAVSolver.F90:2691-2788) then builds zero `STIFF`, `MASS` and
/// `FORCE`, whose `DefaultUpdateEquations` / `DefaultUpdateMass` leave the
/// system as it is.
fn zero_current_density(bc: &ParamMap) -> bool {
    let prefix = elmer_core::normalize_key("electric current density");
    bc.0.keys()
        .filter(|k| k.starts_with(&prefix))
        .all(|k| *k == prefix && const_real(bc, k).ok().flatten() == Some(0.0))
}

/// `GaussPointsAdapt(EdgeBasis=.TRUE.)` of the Piola basis: 27 points on
/// the brick for either degree (the p-reference brick is the standard
/// one), 11 on the p-reference tetrahedron (first order), and 18 on the
/// p-reference wedge (first order): `GaussPoints(Element, Np=18,
/// PReferenceElement=.TRUE.)` takes `GaussPointsWedge2(6, 3)`
/// (Integration.F90, `CASE (7)`), the 6-point p-reference triangle times
/// the 3-point segment, the triangle's points outer. Other element types
/// are refused.
pub(crate) fn rule(code: u16, degree: u8) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let fatal = |e: elmer_fe::FeError| SolverError::fatal(CALLER, e.to_string());
    if degree == 0 {
        // `GaussPointsAdapt(EdgeBasis=.TRUE.)` of the non-Piola basis: the
        // steady solver's rule.
        return crate::local::edge_rule(code).map_err(magneto);
    }
    match code {
        808 | 827 => elmer_fe::quadrature::gauss_points(ElementType(808), Some(27)).map_err(fatal),
        504 if degree == 1 => {
            // GaussPointsTetra(11, PReferenceElement=.TRUE.).
            let mut p = elmer_fe::quadrature::gauss_points_tetra(11).map_err(fatal)?;
            for i in 0..p.len() {
                let (uq, vq, wq, sq) = (p.u[i], p.v[i], p.w[i], p.s[i]);
                p.u[i] = -1.0 + 2.0 * uq + vq + wq;
                p.v[i] = 3.0f64.sqrt() * vq + 1.0 / 3.0f64.sqrt() * wq;
                p.w[i] = 8.0f64.sqrt() / 3.0f64.sqrt() * wq;
                p.s[i] = 8.0f64.sqrt() * 2.0 * sq;
            }
            Ok(p)
        }
        706 if degree == 1 => {
            let mut t = elmer_fe::quadrature::gauss_points_triangle(6).map_err(fatal)?;
            let sqrt3 = 3.0f64.sqrt();
            for i in 0..t.len() {
                let (uq, vq, sq) = (t.u[i], t.v[i], t.s[i]);
                t.u[i] = -1.0 + 2.0 * uq + vq;
                t.v[i] = sqrt3 * vq;
                t.s[i] = sqrt3 * 2.0 * sq;
            }
            let seg = elmer_fe::quadrature::gauss_points(ElementType(202), Some(3)).map_err(fatal)?;
            let mut p = elmer_fe::quadrature::GaussRule { u: Vec::new(), v: Vec::new(), w: Vec::new(), s: Vec::new() };
            for i in 0..t.len() {
                for j in 0..seg.len() {
                    p.u.push(t.u[i]);
                    p.v.push(t.v[i]);
                    p.w.push(seg.u[j]);
                    p.s.push(t.s[i] * seg.s[j]);
                }
            }
            Ok(p)
        }
        c => Err(unsupported(format!("element type {c}"))),
    }
}

/// `VectorElementEdgeDOFs(List, Edge, 2, Parent, np, Name, Integral)` of the
/// lowest-order basis (DefUtils.F90): the integral over the edge of `L +
/// V . e`, `L` the scalar `Name` and `V` the components `Name 1..3` at the
/// edge's nodes, `e` the unit tangent from node `a` to node `b` (the
/// parent's edge map), negated when `b`'s global id is the smaller. The
/// Gauss points run along `nodes`, the mesh edge's own `NodeIndexes`, which
/// may list `b` first ([`edge_nodes`]).
pub(crate) fn edge_dof_value(ctx: &SolverCtx<'_>, list: &ParamMap, name: &str, a: u32, b: u32, nodes: [u32; 2]) -> Result<f64, SolverError> {
    let zero = || vec![0.0; 2];
    let load = ctx.real_at_node_list(list, name, &nodes)?.unwrap_or_else(zero);
    let mut vload = [zero(), zero(), zero()];
    for (c, v) in vload.iter_mut().enumerate() {
        if let Some(x) = ctx.real_at_node_list(list, &format!("{name} {}", c + 1), &nodes)? {
            *v = x;
        }
    }
    let xyz = nodes.map(|n| ctx.mesh.coord(n));
    let (pa, pb) = (ctx.mesh.coord(a), ctx.mesh.coord(b));
    let mut e = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
    let len = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt();
    for x in e.iter_mut() {
        *x /= len;
    }
    let fatal = |m: String| SolverError::fatal("VectorElementEdgeDOFs", m);
    let def = elmer_fe::element_type(202).map_err(|x| fatal(x.to_string()))?;
    let ip = elmer_fe::quadrature::gauss_points(ElementType(202), None).map_err(|x| fatal(x.to_string()))?;
    let mut st = elmer_fe::MetricStatus::default();
    let mut be = elmer_core::BasisEval::default();
    let mut integral = 0.0;
    for p in 0..ip.len() {
        elmer_fe::element_info(def, &xyz, [ip.u[p], ip.v[p], ip.w[p]], 3, &mut st, &mut be).map_err(|x| fatal(x.to_string()))?;
        let s = ip.s[p] * be.det_j;
        let l = load[0] * be.basis[0] + load[1] * be.basis[1];
        let vl: [f64; 3] = std::array::from_fn(|c| vload[c][0] * be.basis[0] + vload[c][1] * be.basis[1]);
        integral += s * (l + (vl[0] * e[0] + vl[1] * e[1] + vl[2] * e[2]));
    }
    if b < a {
        integral = -integral;
    }
    Ok(integral)
}

/// `Mesh % Edges(k) % NodeIndexes` of the edge between `a` and `b` of
/// element `parent`: the order of the element that created the edge.
pub(crate) fn edge_nodes(ctx: &SolverCtx<'_>, parent: ElemId, a: u32, b: u32) -> [u32; 2] {
    ctx.solver_dofs()
        .and_then(|d| d.element_edges(parent))
        .and_then(|es| es.into_iter().map(|(_, n)| n).find(|&n| n == [a, b] || n == [b, a]))
        .unwrap_or([a, b])
}

/// `InitCond` for `<var> {e}` (ElmerSolver.F90:2332-2347): each active bulk
/// element with a body `Initial Condition` giving it sets its edges' DOFs
/// with [`edge_dof_value`], element by element. First-order basis only.
pub(crate) fn edge_initial_conditions(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let var = ctx.variable_name().unwrap_or("av").to_ascii_lowercase();
    let key = format!("{var} {{e}}");
    if !ctx.sim.model.initial_conditions.iter().any(|ic| has_prefix(ic, &key)) {
        return Ok(());
    }
    if degree(ctx.params()) == 2 {
        return Err(unsupported("'{e}' initial conditions of the second-order basis"));
    }
    if ctx.solver_dofs().is_none() {
        return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
    }
    if ctx.periodic_flip().is_some() {
        return Err(unsupported("'{e}' initial conditions with antiperiodic conforming dofs"));
    }
    let nb = ctx.mesh.n_bulk();
    let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nb).collect();
    let mut slots = Vec::new();
    let mut set: Vec<(u32, f64)> = Vec::new();
    for &e in &active {
        let Some(ic) = ctx.body_params(e).and_then(|b| b.initial_condition).cloned() else { continue };
        if !has_prefix(&ic, &key) {
            continue;
        }
        let el = ctx.mesh.element(e);
        let (code, nodes) = (el.etype.0, el.nodes.to_vec());
        let emap = edge_map(code / 100);
        ctx.element_slots(e, &mut slots);
        let np = slots.len() - emap.len();
        for (l, &[i, j]) in emap.iter().enumerate() {
            let slot = slots[np + l];
            if slot == NO_DOF {
                continue;
            }
            set.push((slot, edge_dof_value(ctx, &ic, &key, nodes[i], nodes[j], edge_nodes(ctx, e, nodes[i], nodes[j]))?));
        }
    }
    let id = ctx.solver_id();
    let var_id = ctx
        .sim
        .slots
        .iter()
        .find(|s| s.id == id)
        .and_then(|s| s.variable)
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let v = ctx.sim.vars.by_id_mut(var_id);
    for (s, x) in set {
        v.values[s as usize] = x;
    }
    v.values_changed = true;
    Ok(())
}

/// The material `Magnetization` at the nodes of `e` where the body force
/// gives none (`GetRealVector(Material, Load(4:6,1:n), 'Magnetization')`,
/// WhitneyAVSolver.F90:890): a constant array, else the components `1..3`
/// evaluated at the nodes. `None` when the material gives none.
pub(crate) fn material_magnetization(ctx: &SolverCtx<'_>, material: &ParamMap, e: ElemId) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    nodal_vector(ctx, material, "magnetization", e)
}

/// `GetRealVector(list, Load(:,1:n), name)` at the nodes of `e`: a
/// constant `name` array, else the components `name 1..3` evaluated at the
/// nodes (with their dependencies, `time` included). `None` when the
/// section gives none.
pub fn nodal_vector(ctx: &SolverCtx<'_>, section: &ParamMap, name: &str, e: ElemId) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    if section.get(name).is_some() {
        return Ok(const_vector(section, name).map_err(magneto)?.map(|m| vec![m; n]));
    }
    let mut m = vec![[0.0f64; 3]; n];
    let mut found = false;
    for c in 0..3 {
        if let Some(v) = ctx.real_at_nodes(section, &format!("{name} {}", c + 1), e)? {
            found = true;
            for (row, x) in m.iter_mut().zip(v) {
                row[c] = x;
            }
        }
    }
    Ok(found.then_some(m))
}

/// `LamThick(1:n)` and `LamCond(1:n)`.
type LaminateNodal = (Vec<f64>, Vec<f64>);

/// `Laminate Stack Model = Low-Frequency Model` of a material
/// (WhitneyAVSolver.F90:945-963): `Laminate Thickness` and `Laminate Stack
/// Conductivity` at the `n` nodes. Elmer only warns on another model and
/// adds nothing; that is refused.
fn laminate_low_frequency(material: &ParamMap, n: usize) -> Result<Option<LaminateNodal>, SolverError> {
    if material.get("laminate stack model").is_none() {
        return Ok(None);
    }
    let model = material.string("laminate stack model").map(elmer_core::normalize_key);
    if model.as_deref() != Some("low-frequency model") {
        return Err(unsupported(format!("a transient 'Laminate Stack Model' {model:?}")));
    }
    let thick = const_real(material, "laminate thickness").map_err(magneto)?.ok_or_else(|| SolverError::fatal(CALLER, "Laminate Thickness not found!"))?;
    let cond = const_real(material, "laminate stack conductivity")
        .map_err(magneto)?
        .ok_or_else(|| SolverError::fatal(CALLER, "Laminate Stack Conductivity not found!"))?;
    Ok(Some((vec![thick; n], vec![cond; n])))
}

/// The nonlinear state of one `DoSolve` for a material with a `Reluctivity
/// Function`: `Aloc` (`GetScalarLocalSolution`) and Newton's `newton_eps`.
struct Nonlin<'a> {
    aloc: &'a [f64],
    newton_eps: Option<f64>,
}

/// What a steady `LocalMatrix` takes beyond the element: the
/// `SteadyGauge` and, after the first nonlinear iteration, the solved
/// fixing potential (`L = L - grad JFixPot`, WhitneyAVSolver.F90:2124,
/// 2267-2268).
#[derive(Default)]
struct SteadyTerms<'a> {
    gauge: Option<crate::local::Gauge>,
    jfix: Option<&'a crate::jfix::Jfix>,
}

/// The bulk element's local system.
#[allow(clippy::too_many_arguments)]
fn local_matrix(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    nd: usize,
    degree: u8,
    transient: bool,
    fix: Option<&mut crate::jfix::Jfix>,
    nl: Option<&Nonlin<'_>>,
    steady: &SteadyTerms<'_>,
    mut aux: Option<&mut crate::amsprec::AuxLocal>,
) -> Result<(Local, usize, Option<Vec<f64>>), SolverError> {
    let el = ctx.mesh.element(e);
    let code = el.etype.0;
    let n = el.nodes.len();
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
    let material = bp.material.ok_or_else(|| SolverError::fatal(CALLER, format!("body {} has no material", bp.body_id)))?;
    // `HasReluctivityFunction`, else `GetReluctivity(..., HasTensorReluctivity)`
    // (WhitneyAVSolver.F90:921-939).
    let has_function = crate::reluct::has_function(material);
    // `HasHBCurve` (WhitneyAVSolver.F90:886).
    let hb = if has_function { None } else { crate::material::hb_curve(material).map_err(magneto)? };
    let tensor = if has_function || hb.is_some() { None } else { crate::reluct::nodal_tensor(ctx, material, e, CALLER)? };
    let nu = if has_function || hb.is_some() || tensor.is_some() {
        0.0
    } else {
        reluctivity(material, &ctx.sim.model.constants).map_err(magneto)?
    };
    // CoilBody, CoilType, RotM and ConstraintActive (WhitneyAVSolver.F90:
    // 895-916): a stranded coil's RotM stays zero.
    let coil = match crate::avharmonic::element_coil(ctx, e)? {
        Some((ct, constraint, rotm)) if !ct.is_empty() => {
            let rotm = if ct == "stranded" { Some(vec![[[0.0; 3]; 3]; n]) } else { rotm };
            Some((ct, constraint, rotm))
        }
        _ => None,
    };
    let sigma = conductivity(material).map_err(magneto)?;
    let mut load = [0.0; 7];
    let mut found_mag = false;
    // `GetRealVector( BodyForce, Load(1:3,1:n), 'Current Density' )`
    // (WhitneyAVSolver.F90:872).
    let current: Option<Vec<[f64; 3]>>;
    let mut motion: Option<crate::local::Motion> = None;
    let mut potential: Option<Vec<f64>> = None;
    if let Some(bf) = bp.body_force {
        // HasAngularVelocity / HasLorentzVelocity (WhitneyAVSolver.F90:
        // 2131-2135), steady only (`check`), constant over the element as
        // the own steady assembly reads them.
        let omega = const_vector(bf, "angular velocity").map_err(magneto)?;
        let lorentz = const_vector(bf, "lorentz velocity").map_err(magneto)?;
        if omega.is_some() || lorentz.is_some() {
            let at_nodes = |v: [f64; 3]| [vec![v[0]; n], vec![v[1]; n], vec![v[2]; n]];
            motion = Some(crate::local::Motion { omega: omega.map(at_nodes), lorentz: lorentz.map(at_nodes) });
        }
        current = match coil_current(ctx, e, true)? {
            Some(j) => Some(j),
            None => nodal_vector(ctx, bf, "current density", e)?,
        };
        if let Some(m) = const_vector(bf, "magnetization").map_err(magneto)? {
            load[3..6].copy_from_slice(&m);
            found_mag = true;
        }
        // `Load(7,1:n) = GetReal( BodyForce, 'Electric Potential' )`
        // (WhitneyAVSolver.F90:880).
        potential = ctx.real_at_nodes(bf, "electric potential", e)?;
    } else {
        current = coil_current(ctx, e, false)?;
    }
    let mut loads = vec![load; n];
    if let Some(v) = potential {
        for (l, v) in loads.iter_mut().zip(v) {
            l[6] = v;
        }
    }
    if let Some(j) = current {
        for (l, jv) in loads.iter_mut().zip(j) {
            l[..3].copy_from_slice(&jv);
        }
    }
    if !found_mag {
        if let Some(m) = material_magnetization(ctx, material, e)? {
            for (l, mv) in loads.iter_mut().zip(m) {
                l[3..6].copy_from_slice(&mv);
            }
        }
    }
    let sigma = match &coil {
        Some((ct, ..)) => crate::wsolve::conductivity_tensor(ctx, e, false, Some(ct))?,
        None => vec![sigma; n],
    };
    let co = BulkCoeffs { nu: vec![nu; n], sigma, load: loads };
    let coil_terms = coil.as_ref().map(|(ct, constraint, rotm)| crate::local::CoilTerms {
        constraint_active: *constraint,
        stranded: ct == "stranded",
        rotm: rotm.as_deref(),
    });
    let lam = laminate_low_frequency(material, n)?;
    let nl = if has_function || hb.is_some() {
        Some(nl.ok_or_else(|| SolverError::fatal(CALLER, "a Reluctivity Function or H-B Curve without the local solution"))?)
    } else {
        None
    };
    // `JFixPot(1:n)` once solved.
    let jfix_pot = steady.jfix.and_then(|f| f.nodal_potential(el.nodes));
    let mut jac = nl.and_then(|s| s.newton_eps).map(|_| vec![0.0; nd * nd]);
    let rule = rule(code, degree)?;
    let mut loc = Local::new(nd);
    let mut mass = transient.then(|| vec![0.0; nd * nd]);
    let mut np = usize::MAX;
    // `JFixFORCE` and `JFixVec` while the fixing potential is unsolved
    // (WhitneyAVSolver.F90:2258-2265).
    let mut jforce = fix.is_some().then(|| (vec![0.0; n], vec![[0.0; 3]; n]));
    for t in 0..rule.len() {
        let uvw = [rule.u[t], rule.v[t], rule.w[t]];
        let (ev, basis, dbasis) = edge_info(el.etype, &xyz, &gindex, uvw, degree)?;
        // np = n * Def_Dofs(family, body, 1).
        np = match nd.checked_sub(ev.dofs) {
            Some(p) if p == 0 || p == n => p,
            _ => return Err(SolverError::fatal(CALLER, format!("{nd} element DOFs for {} edge basis functions", ev.dofs))),
        };
        let a_t = match (nl.filter(|_| has_function), &tensor) {
            (Some(state), _) => {
                let curl = &ev.curl[..ev.dofs];
                let mut eval = |b: &[f64; 3]| crate::reluct::function_at(ctx, material, e, &basis, t + 1, b, CALLER);
                let (a_t, newton) = crate::reluct::function_point(&mut eval, &state.aloc[np..], curl, state.newton_eps)?;
                if let (Some(jac), Some(d)) = (jac.as_mut(), newton) {
                    crate::local::add_newton_point(jac, nd, np, curl, &d.a_t_der, &d.b_ip, d.babs, ev.det, rule.s[t]);
                }
                Some(a_t)
            }
            (None, Some(tn)) => Some(crate::reluct::interp_tensor(&basis[..n], tn)),
            (None, None) => None,
        };
        // HasHBCurve (WhitneyAVSolver.F90:2157-2166): `mu = H(babs)/babs`
        // and, Newton, `muder = (dH/dB - mu)/babs`.
        let mu = match (&hb, nl) {
            (Some(c), Some(state)) => {
                let curl = &ev.curl[..ev.dofs];
                let (b_ip, babs) = crate::local::b_at_point(&state.aloc[np..], curl);
                let mu = c.h(babs) / babs;
                if let Some(jac) = jac.as_mut() {
                    let muder = (c.dh(babs) - mu) / babs;
                    crate::local::add_hb_newton_point(jac, nd, np, curl, muder, &b_ip, babs, ev.det, rule.s[t]);
                }
                Some(mu)
            }
            _ => None,
        };
        let velo = motion.as_ref().map(|m| m.velocity(&basis[..n], &xyz));
        let extra = PointExtra {
            a_t,
            jfix_pot: jfix_pot.as_deref(),
            mu,
            gauge: steady.gauge,
            velo,
            coil: coil_terms.as_ref(),
        };
        add_bulk_point_ext(&mut loc, &basis, &dbasis, &ev.edge, &ev.curl, ev.det, rule.s[t], np, &co, &extra);
        if let Some(l) = aux.as_deref_mut() {
            if a_t.is_some() {
                return Err(unsupported("the AMS matrices with a tensor reluctivity or a Reluctivity Function"));
            }
            let mu = mu.unwrap_or_else(|| basis.iter().zip(&co.nu).fold(0.0, |s, (b, a)| s + b * a));
            l.add_point(&dbasis[..n], mu, ev.det * rule.s[t]);
        }
        if let Some((force, vec)) = jforce.as_mut() {
            let l = crate::local::sources(&basis[..n], &dbasis[..n], &co).1;
            for i in 0..n {
                let d = dbasis[i];
                force[i] += (l[0] * d[0] + l[1] * d[1] + l[2] * d[2]) * ev.det * rule.s[t];
                for c in 0..3 {
                    vec[i][c] += l[c] * basis[i] * ev.det * rule.s[t];
                }
            }
        }
        if let Some(m) = mass.as_mut() {
            crate::local::add_mass_point(m, nd, &basis, &dbasis, &ev.edge, ev.det, rule.s[t], np, &co, coil_terms.as_ref());
            if let Some((thick, cond)) = &lam {
                crate::local::add_laminate_mass_point(m, nd, np, &basis[..n], &ev.curl[..ev.dofs], ev.det, rule.s[t], thick, cond);
            }
        }
    }
    if let (Some(f), Some((force, vec))) = (fix, jforce) {
        f.add_local(el.nodes, &force, &vec);
    }
    if let (Some(jac), Some(state)) = (jac, nl) {
        crate::local::add_newton(&mut loc, &jac, state.aloc);
    }
    Ok((loc, np, mass))
}

/// `LocalFixMatrix` (WhitneyAVSolver.F90:2636): `(-grad Jfix, eta_i)` of the
/// element's `nd - np` edge-type functions at the bulk rule's points, added
/// to the right-hand side (`DefaultUpdateForce`).
fn add_fix_force(
    ctx: &mut SolverCtx<'_>,
    fix: &crate::jfix::Jfix,
    e: ElemId,
    np: usize,
    degree: u8,
    slots: &[u32],
) -> Result<(), SolverError> {
    let el = ctx.mesh.element(e);
    let Some(pot) = fix.nodal_potential(el.nodes) else {
        return Ok(());
    };
    let n = el.nodes.len();
    let etype = el.etype;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let rule = rule(etype.0, degree)?;
    let mut force = vec![0.0; slots.len() - np];
    for t in 0..rule.len() {
        let (ev, _, dbasis) = edge_info(etype, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], degree)?;
        let mut l = [0.0; 3];
        for (c, lc) in l.iter_mut().enumerate() {
            for i in 0..n {
                *lc += -pot[i] * dbasis[i][c];
            }
        }
        for (i, f) in force.iter_mut().enumerate() {
            let w = ev.edge[i];
            *f += (l[0] * w[0] + l[1] * w[1] + l[2] * w[2]) * ev.det * rule.s[t];
        }
    }
    // DefaultUpdateForce negates a flipped dof's entry (`PeriodicFlipActive`).
    let flips = ctx.conforming_flips(e).unwrap_or_default();
    let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
    for (i, v) in force.iter().enumerate() {
        let v = if flips.get(np + i).copied().unwrap_or(false) { -v } else { *v };
        sys.rhs[slots[np + i] as usize] += v;
    }
    Ok(())
}

/// `ElementInfo( Face, Nodes, u, v, w, detJ, Basis, EdgeBasis = WBasis,
/// USolver )` of the lowest-order Piola basis on a boundary face, at a
/// p-reference point (the mortar projector's `AddProjectorWeakGeneric`):
/// the edge basis and the nodal basis. `cdim` is 3.
pub fn face_edge_basis(
    code: u16,
    nodes: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
) -> Result<(Vec<[f64; 3]>, Vec<f64>), String> {
    let (ev, basis, _) = edge_element_info_nodal(ElementType(code), nodes, gindex, uvw, 1, 3)?;
    Ok((ev.edge[..ev.dofs].to_vec(), basis))
}

/// `ElementInfo( Face, Nodes, u, v, w, detJ, Basis, dBasisdx )` and
/// `GetEdgeBasis( Face, WBasis, RotWBasis, Basis, dBasisdx )` of a linear
/// triangle or quadrilateral face at a point of its standard element, in
/// a 3D coordinate system (the mortar level projector of the Whitney
/// basis): the edge basis, oriented by `gindex`. The nodal basis is not
/// returned.
pub fn whitney_face_edge_basis(
    code: u16,
    nodes: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
) -> Result<(Vec<[f64; 3]>, Vec<f64>), String> {
    let ev = elmer_fe_hp::edge::get_edge_basis(ElementType(code), nodes, gindex, uvw, 3)?;
    Ok((ev.edge[..ev.dofs].to_vec(), Vec::new()))
}

/// The edge basis, nodal `Basis` and `dBasisdx` at a point.
pub(crate) type EdgeInfo = (elmer_fe_hp::edge::EdgeEval, Vec<f64>, Vec<[f64; 3]>);

/// `ElementInfo(..., EdgeBasis, RotBasis, dBasisdx, USolver)` with the Piola
/// basis: `EdgeElementInfo`, whose nodal basis is the p-reference brick's
/// for 8 nodes and `NodalBasisFunctions3D` / `NodalFirstDerivatives` for
/// the 27-node brick (`n > 8`).
pub(crate) fn edge_info(
    etype: ElementType,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
    degree: u8,
) -> Result<EdgeInfo, SolverError> {
    edge_info_cdim(etype, xyz, gindex, uvw, degree, 3)
}

/// [`edge_info`] in a `cdim`-dimensional coordinate system
/// (`CoordinateSystemDimension()`): a 2D mesh's elements take
/// `EdgeElementInfo`'s `cdim == dim` branch.
pub(crate) fn edge_info_cdim(
    etype: ElementType,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
    degree: u8,
    cdim: usize,
) -> Result<EdgeInfo, SolverError> {
    let fatal = |m: String| SolverError::fatal(CALLER, m);
    if degree == 0 {
        // `ElementInfo(..., EdgeBasis, RotBasis)` of the lowest-order
        // Whitney basis on the standard reference element.
        let mut status = elmer_fe::metric::MetricStatus::default();
        let pt = crate::local::eval_point(etype.0, xyz, gindex, uvw, &mut status).map_err(magneto)?;
        let ev = elmer_fe_hp::edge::EdgeEval { dofs: pt.w.len(), det: pt.det_j, edge: pt.w, curl: pt.curl };
        return Ok((ev, pt.basis, pt.dbasis));
    }
    match etype.0 {
        827 => {
            let def = elmer_fe::element_type(827).map_err(|e| fatal(e.to_string()))?;
            let mut b = vec![0.0; 27];
            let mut d = vec![[0.0; 3]; 27];
            elmer_fe::basis::nodal_basis(def, uvw[0], uvw[1], uvw[2], &mut b);
            elmer_fe::basis::nodal_first_derivatives(def, uvw[0], uvw[1], uvw[2], &mut d);
            edge_element_info_geometry(ElementType(808), xyz, &gindex[..8], uvw, degree, cdim, b, d).map_err(fatal)
        }
        // A 6-node background triangle of the second-order basis
        // (ElementDescription.F90 EdgeElementInfo, `n == 6`): the Lagrange
        // interpolation basis on the p-approximation reference element.
        306 if degree == 2 => {
            let (b, d) = triangle6_p_basis(uvw[0], uvw[1]);
            edge_element_info_geometry(ElementType(303), xyz, &gindex[..3], uvw, degree, cdim, b, d).map_err(fatal)
        }
        _ => edge_element_info_nodal(etype, xyz, gindex, uvw, degree, cdim).map_err(fatal),
    }
}

/// `Basis(1:6)` and `dLBasisdx(1:6,1:2)` of a 306 element on the
/// p-reference triangle, as EdgeElementInfo writes them out.
fn triangle6_p_basis(u: f64, v: f64) -> (Vec<f64>, Vec<[f64; 3]>) {
    let s3 = 3.0f64.sqrt();
    let b = vec![
        (3.0 * (u * u) + v * (-s3 + v) + u * (-3.0 + 2.0 * s3 * v)) / 6.0,
        (3.0 * (u * u) + v * (-s3 + v) + u * (3.0 - 2.0 * s3 * v)) / 6.0,
        (v * (-s3 + 2.0 * v)) / 3.0,
        (3.0 - 3.0 * (u * u) - 2.0 * s3 * v + v * v) / 3.0,
        (2.0 * (s3 + s3 * u - v) * v) / 3.0,
        (-2.0 * v * (-s3 + s3 * u + v)) / 3.0,
    ];
    let d = vec![
        [-0.5 + u + v / s3, (-s3 + 2.0 * s3 * u + 2.0 * v) / 6.0, 0.0],
        [0.5 + u - v / s3, (-s3 - 2.0 * s3 * u + 2.0 * v) / 6.0, 0.0],
        [0.0, -(1.0 / s3) + (4.0 * v) / 3.0, 0.0],
        [-2.0 * u, (-2.0 * (s3 - v)) / 3.0, 0.0],
        [(2.0 * v) / s3, (2.0 * (s3 + s3 * u - 2.0 * v)) / 3.0, 0.0],
        [(-2.0 * v) / s3, (-2.0 * (-s3 + s3 * u + 2.0 * v)) / 3.0, 0.0],
    ];
    (b, d)
}

/// The nodes of the mesh face on the corners `corners` of a boundary
/// element, in the order `FindMeshFaces3D` (MeshBasics.F90:4135) stores
/// them: its face map on the first bulk element holding the face.
fn mesh_square_face(ctx: &SolverCtx<'_>, parents: &[Option<ElemId>; 2], corners: &[u32]) -> Option<[u32; 4]> {
    const WEDGE: [[usize; 4]; 3] = [[0, 1, 4, 3], [2, 1, 4, 5], [2, 0, 3, 5]];
    const BRICK: [[usize; 4]; 6] = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];
    let n_bulk = ctx.mesh.n_bulk();
    let first = parents.iter().flatten().filter(|p| (p.0 as usize) < n_bulk).min_by_key(|p| p.0)?;
    let p = ctx.mesh.element(*first);
    let maps: &[[usize; 4]] = match p.etype.0 {
        706 => &WEDGE,
        808 => &BRICK,
        _ => return None,
    };
    maps.iter().map(|m| m.map(|k| p.nodes[k])).find(|f| f.iter().all(|n| corners.contains(n)))
}

/// `SolveLocalFaceDOFs` (DefUtils.F90:7395-7471) on the square mesh face
/// `face`, first-order basis: the best approximation in L2 of `g x n` by the
/// traces of the two face functions, `edge` the values of the DOFs of the
/// face's edges `(k, k+1)` already set. `g` are the components `Name 1..3`
/// at the face's nodes.
fn solve_local_face_dofs(
    xyz: &[[f64; 3]; 4],
    gindex: &[i64; 4],
    vload: &[[f64; 4]; 3],
    edge: &[f64; 4],
) -> Result<[f64; 2], String> {
    const E: usize = 4;
    const F: usize = 2;
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    // EdgeElementGaussPoints(4, .TRUE., 1): GaussPointsQuad(9).
    let ip = elmer_fe::quadrature::gauss_points(ElementType(404), Some(9)).map_err(|e| e.to_string())?;
    let mut mass = [0.0; F * F];
    let mut force = [0.0; F];
    for p in 0..ip.len() {
        let ev = elmer_fe_hp::edge::trace_edge_element_info(ElementType(404), xyz, gindex, [ip.u[p], ip.v[p]], 1)?;
        let vl: [f64; 3] = std::array::from_fn(|c| {
            let mut s = 0.0;
            for q in 0..4 {
                s += vload[c][q] * ev.basis[q];
            }
            s
        });
        let n = ev.normal;
        let g = [vl[1] * n[2] - vl[2] * n[1], -vl[0] * n[2] + vl[2] * n[0], vl[0] * n[1] - vl[1] * n[0]];
        let s = ip.s[p] * ev.det;
        for i in 0..F {
            for j in 0..F {
                mass[i + j * F] += dot(&ev.edge[E + i], &ev.edge[E + j]) * s;
            }
            force[i] += dot(&g, &ev.edge[E + i]) * s;
            for (j, ej) in edge.iter().enumerate() {
                force[i] -= ej * dot(&ev.edge[j], &ev.edge[E + i]) * s;
            }
        }
    }
    let mut pivot = [0usize; F];
    elmer_fe::lu_decomp(&mut mass, F, &mut pivot).ok_or("LU-decomposition fails")?;
    elmer_fe::lu_solve_pivot(&mass, F, &mut force, &pivot);
    Ok(force)
}

/// The values of a square face's two DOFs for a boundary element of section
/// `bc` ([`solve_local_face_dofs`] on the mesh face).
fn face_dof_values(ctx: &SolverCtx<'_>, bc: &ParamMap, name: &str, b: ElemId) -> Result<[f64; 2], SolverError> {
    let el = ctx.mesh.element(b);
    if el.etype.0 != 404 {
        return Err(unsupported(format!("a nonzero edge Dirichlet value on element type {}", el.etype.0)));
    }
    let face = mesh_square_face(ctx, &el.parents, el.nodes)
        .ok_or_else(|| unsupported("a nonzero edge Dirichlet value on a square face of another element than a linear brick or wedge"))?;
    let mut vload = [[0.0; 4]; 3];
    for (c, v) in vload.iter_mut().enumerate() {
        if let Some(x) = ctx.real_at_node_list(bc, &format!("{name} {}", c + 1), &face)? {
            v.copy_from_slice(&x[..4]);
        }
    }
    let n_bulk = ctx.mesh.n_bulk();
    let parent = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < n_bulk);
    let mut edge = [0.0; 4];
    for (k, v) in edge.iter_mut().enumerate() {
        let (a, b) = (face[k], face[(k + 1) % 4]);
        *v = edge_dof_value(ctx, bc, name, a, b, parent.map_or([a, b], |p| edge_nodes(ctx, p, a, b)))?;
    }
    let xyz = face.map(|n| ctx.mesh.coord(n));
    let gindex = face.map(|n| ctx.node_gid(n) as i64);
    solve_local_face_dofs(&xyz, &gindex, &vload, &edge).map_err(|m| SolverError::fatal("SolveLocalFaceDOFs", m))
}

/// `GetVectorLocalSolution( Load, UVariable=CoilCurrentVar )`
/// (WhitneyAVSolver.F90:453-478, 857-866): the source current from the
/// field `Current Density Name`, or `CoilCurrent` / `CoilCurrent e` of `Use
/// Nodal / Elemental CoilCurrent`. An elemental field counts in every
/// element that has it, a nodal one only under a body force. `None` without
/// such a field or where the element has no value of it.
fn coil_current(ctx: &SolverCtx<'_>, e: ElemId, has_body_force: bool) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    let sp = ctx.params();
    let name = match sp.string("current density name") {
        Some(n) => n,
        None if sp.logical("use nodal coilcurrent") == Some(true) => "CoilCurrent",
        None if sp.logical("use elemental coilcurrent") == Some(true) => "CoilCurrent e",
        None => return Ok(None),
    };
    let id = ctx
        .sim
        .vars
        .id(name)
        .ok_or_else(|| SolverError::fatal(CALLER, format!("Elemental current requested but not found:{name}")))?;
    if !has_body_force && ctx.sim.vars.by_id(id).kind != elmer_core::FieldKind::Dg {
        return Ok(None);
    }
    crate::wsolve::local_vector_of(ctx, id, e)
}

/// `ReleaseDir` (DefUtils.F90:6662-6726): the edge DOFs of the boundary
/// faces with `release <var> {e}`, which no Dirichlet condition then sets.
/// The face's own DOFs are not released. The parent is the left one, where
/// there is one, as Fortran takes it.
fn released_edges(
    ctx: &SolverCtx<'_>,
    var: &str,
    degree: u8,
    n_parent_nodal: &dyn Fn(ElemId) -> usize,
) -> Result<std::collections::HashSet<u32>, SolverError> {
    let edofs = if degree == 2 { 2 } else { 1 };
    let key = format!("release {var} {{e}}");
    let mut out = std::collections::HashSet::new();
    if !ctx.sim.model.boundary_conditions.iter().any(|bc| has_prefix(bc, &key)) {
        return Ok(out);
    }
    let nb = ctx.mesh.n_bulk();
    let active: std::collections::HashSet<u32> = ctx.active_elements().map(|e| e.0).collect();
    let mut slots = Vec::new();
    for b in ctx.boundary_elements() {
        if ctx.bc_params(b).and_then(|bc| bc.logical(&key)) != Some(true) {
            continue;
        }
        let el = ctx.mesh.element(b);
        if !matches!(el.etype.0 / 100, 3 | 4) {
            continue;
        }
        let Some(parent) = el.parents.iter().flatten().copied().next() else { continue };
        if parent.0 as usize >= nb || !active.contains(&parent.0) {
            continue;
        }
        let pel = ctx.mesh.element(parent);
        let np = n_parent_nodal(parent);
        ctx.element_slots(parent, &mut slots);
        for (l, &[i, j]) in edge_map(pel.etype.0 / 100).iter().enumerate() {
            if el.nodes.contains(&pel.nodes[i]) && el.nodes.contains(&pel.nodes[j]) {
                out.extend(slots[np + edofs * l..np + edofs * (l + 1)].iter().copied().filter(|&s| s != NO_DOF));
            }
        }
    }
    Ok(out)
}

/// Whether `DefaultDirichletBCs` skips the `{e}` values of `bc` on boundary
/// element `b`: `Cond = SUM(GetReal(BC, GetVarName(Solver % Variable)//'
/// Condition'))/n`, `IF(Cond>0) CYCLE` (DefUtils.F90:6759-6760). The name is
/// the whole variable's, also for a component's values.
pub(crate) fn edge_bc_skipped(ctx: &SolverCtx<'_>, bc: &ParamMap, b: ElemId) -> Result<bool, SolverError> {
    let Some(var) = ctx.variable_name() else { return Ok(false) };
    let cond = ctx.real_at_nodes(bc, &format!("{} condition", var.to_ascii_lowercase()), b)?;
    Ok(cond.is_some_and(|c| skips(&c)))
}

fn skips(cond: &[f64]) -> bool {
    cond.iter().sum::<f64>() > 0.0
}

/// The DOFs past the nodal ones of the passive elements of `active`, with
/// the variable's values, which they keep (BoundaryConditionUtils.F90:
/// 994-1030). `PassPerm` spares only nodes, so an edge shared with an
/// element that is not passive is fixed too. The nodal DOFs are the
/// framework's (`default_dirichlet`).
fn passive_edges(
    ctx: &SolverCtx<'_>,
    active: &[ElemId],
    nodal: &std::collections::HashMap<u32, usize>,
) -> Result<Vec<(u32, f64)>, SolverError> {
    let mut out = Vec::new();
    let key = format!("{} passive", ctx.variable_name().unwrap_or("av").to_ascii_lowercase());
    if !ctx.sim.model.body_forces.iter().any(|bf| bf.get(&key).is_some()) {
        return Ok(out);
    }
    let values = ctx.primary().map(|v| v.values).ok_or_else(|| SolverError::fatal(CALLER, "no solver variable"))?;
    let mut slots = Vec::new();
    for &e in active {
        if !ctx.is_passive(e)? {
            continue;
        }
        ctx.element_slots(e, &mut slots);
        let np = nodal.get(&e.0).copied().unwrap_or(0);
        out.extend(slots[np..].iter().filter(|&&s| s != NO_DOF).map(|&s| (s, values[s as usize])));
    }
    Ok(out)
}

/// `DefaultDirichletBCs` for `<var> {e}` (DefUtils.F90:6700-6915): the
/// slots and values of the boundary face's edges and square-face DOFs.
pub(crate) fn edge_dirichlet(
    ctx: &SolverCtx<'_>,
    var: &str,
    degree: u8,
    n_parent_nodal: &dyn Fn(ElemId) -> usize,
) -> Result<Vec<(u32, f64)>, SolverError> {
    // DOFs per edge and per square face of the first-kind Piola basis.
    let (edofs, fdofs) = match degree {
        2 => (2, 4),
        1 => (1, 2),
        _ => (1, 0),
    };
    let prefix = format!("{var} {{e}}");
    let whole = ctx.variable_name().unwrap_or(var);
    let cond = format!("{} condition", elmer_core::normalize_key(whole.split('[').next().unwrap_or(whole)));
    let nb = ctx.mesh.n_bulk();
    let active: std::collections::HashSet<u32> = ctx.active_elements().map(|e| e.0).collect();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut fixed: Vec<(u32, f64)> = Vec::new();
    let mut slots = Vec::new();
    let all_zero = ctx.sim.model.boundary_conditions.iter().all(|bc| {
        bc.0.iter().filter(|(k, _)| k.starts_with(&prefix)).all(|(k, _)| const_real(bc, k).ok().flatten() == Some(0.0))
    });
    for &b in &boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        if !has_prefix(bc, &prefix) {
            continue;
        }
        // `SUM(GetReal(BC, GetVarName(Solver % Variable)//' Condition'))/n > 0`
        // skips the element (DefUtils.F90:6759-6760).
        if let Some(c) = ctx.real_at_nodes(bc, &cond, b)? {
            if skips(&c) {
                continue;
            }
        }
        // Nonzero values: VectorElementEdgeDOFs, first-order basis only.
        let mut nonzero = false;
        for (k, _) in bc.0.iter().filter(|(k, _)| k.starts_with(&prefix)) {
            if const_real(bc, k).ok().flatten() != Some(0.0) {
                nonzero = true;
            }
        }
        if nonzero && degree == 2 {
            return Err(unsupported("a nonzero edge Dirichlet value of the second-order basis"));
        }
        if nonzero && ctx.periodic_flip().is_some() {
            return Err(unsupported("a nonzero edge Dirichlet value with antiperiodic conforming dofs"));
        }
        let el = ctx.mesh.element(b);
        let fam = el.etype.0 / 100;
        // A point element: DefaultDirichletBCs (DefUtils.F90) takes
        // `BCMode = 0` with the face and edge counts SAVEd from the last
        // element it treated, so it sets that face's DOFs again. With every
        // `{e}` value a constant zero (checked below) those are zeros
        // already set, or none.
        if fam == 1 && all_zero {
            continue;
        }
        if fam != 3 && fam != 4 {
            return Err(unsupported(format!("'{prefix}' on element type {}", el.etype.0)));
        }
        let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb && active.contains(&p.0)) else {
            continue;
        };
        let pel = ctx.mesh.element(parent);
        let pnodes = pel.nodes;
        let bnodes = el.nodes;
        let faces: Vec<Vec<usize>> = match pel.etype.0 {
            504 => TETRA_FACE_MAP.iter().map(|f| f.iter().map(|&k| k - 1).collect()).collect(),
            808 | 827 => BRICK_FACE_MAP.iter().map(|f| f.iter().map(|&k| k - 1).collect()).collect(),
            // The corners of the wedge's faces (`WedgeFaceMap`, any order)
            // locate the boundary face in its parent. The lowest-order
            // basis (`degree 0`) has edge DOFs only; the first-order Piola
            // one adds its square faces' DOFs.
            706 if degree <= 1 => vec![vec![0, 1, 2], vec![3, 4, 5], vec![0, 1, 4, 3], vec![1, 2, 5, 4], vec![2, 0, 3, 5]],
            c => return Err(unsupported(format!("'{prefix}' on a parent of type {c}"))),
        };
        // The face map holds corners; a quadratic boundary element lists its
        // corners first.
        let Some(q) = faces.iter().position(|f| bnodes.len() >= f.len() && f.iter().all(|&i| bnodes[..f.len()].contains(&pnodes[i]))) else {
            continue;
        };
        let emap = edge_map(pel.etype.0 / 100);
        let np = n_parent_nodal(parent);
        ctx.element_slots(parent, &mut slots);
        for (l, &[i, j]) in emap.iter().enumerate() {
            if bnodes.contains(&pnodes[i]) && bnodes.contains(&pnodes[j]) {
                if nonzero {
                    let (a, b) = (pnodes[i], pnodes[j]);
                    let v = edge_dof_value(ctx, bc, &prefix, a, b, edge_nodes(ctx, parent, a, b))?;
                    fixed.push((slots[np + l], v));
                } else {
                    fixed.extend(slots[np + edofs * l..np + edofs * (l + 1)].iter().map(|&s| (s, 0.0)));
                }
            }
        }
        // The square face's own DOFs (a tetrahedron's faces have none in
        // the first-order basis, nor a wedge's triangles, which come first).
        if pel.etype.0 / 100 == 8 && degree > 0 {
            let first = np + edofs * emap.len() + fdofs * q;
            if nonzero {
                let v = face_dof_values(ctx, bc, &prefix, b)?;
                fixed.extend(slots[first..first + fdofs].iter().copied().zip(v));
            } else {
                fixed.extend(slots[first..first + fdofs].iter().map(|&s| (s, 0.0)));
            }
        } else if pel.etype.0 == 706 && degree == 1 {
            if q >= 2 {
                let first = np + edofs * emap.len() + fdofs * (q - 2);
                if nonzero {
                    let v = face_dof_values(ctx, bc, &prefix, b)?;
                    fixed.extend(slots[first..first + fdofs].iter().copied().zip(v));
                } else {
                    fixed.extend(slots[first..first + fdofs].iter().map(|&s| (s, 0.0)));
                }
            }
        } else if degree == 2 {
            return Err(unsupported("second-order '{e}' conditions on tetrahedra"));
        }
    }
    Ok(fixed.into_iter().filter(|&(s, _)| s != NO_DOF).collect())
}

/// `LocalMatrixThinLine` (WhitneyAVSolver.F90:2885-2973) of the lowest-order
/// basis: the `Area * C` weighted `(grad V, grad v)`, `(A, grad v)`,
/// `(grad V, eta)` and `(A, eta)` along the line, at
/// `GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=.TRUE.)`
/// (`EdgeElementGaussPoints`: GaussPoints1D(2), Integration.F90:3358).
/// `xyz` and the nodal `area` and `cond` follow the line's nodes; `nd` is
/// its DOF count, `np = nd - 1` of them nodal. Returns `(STIFF, MASS)`,
/// row-major.
fn thin_line_matrix(
    xyz: &[[f64; 3]; 2],
    reverse: bool,
    area: &[f64],
    cond: &[f64],
    nd: usize,
) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let fatal = |m: String| SolverError::fatal(CALLER, m);
    let mut stiff = vec![0.0; nd * nd];
    let mut mass = vec![0.0; nd * nd];
    let ip = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| fatal(e.to_string()))?;
    // np = n*MAXVAL(Solver % Def_Dofs(2,:,1)): the line's nodes when the
    // scalar potential is on (`n:1`), else none.
    let np = nd - 1;
    for t in 0..ip.len() {
        let ev = elmer_fe_hp::edge::line_edge_element_info(xyz, ip.u[t], reverse).map_err(fatal)?;
        let (basis, db, w, det_j) = (ev.basis, ev.dbasis, [ev.edge], ev.det);
        let c = basis[0] * cond[0] + basis[1] * cond[1];
        let a = basis[0] * area[0] + basis[1] * area[1];
        if c.abs() > elmer_sparse::AEPS {
            let s = ip.s[t];
            let dot = |x: &[f64; 3], y: &[f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            for p in 0..np {
                for q in 0..np {
                    stiff[p * nd + q] += a * c * dot(&db[q], &db[p]) * det_j * s;
                }
                for (j, wj) in w.iter().enumerate().take(nd - np) {
                    let q = j + np;
                    mass[p * nd + q] += a * c * dot(wj, &db[p]) * det_j * s;
                    stiff[q * nd + p] += a * c * dot(&db[p], wj) * det_j * s;
                }
            }
            for (i, wi) in w.iter().enumerate().take(nd - np) {
                let p = i + np;
                for (j, wj) in w.iter().enumerate().take(nd - np) {
                    let q = j + np;
                    mass[p * nd + q] += a * c * dot(wi, wj) * det_j * s;
                }
            }
        }
    }
    Ok((stiff, mass))
}

/// The thin lines of the boundary loop (WhitneyAVSolver.F90:1097-1118): a
/// boundary element of a BC with `Thin Line Crossection Area` is replaced by
/// the mesh edge it lies on (`GetBoundaryEdgeIndex`), whose DOFs are its
/// nodes' and the edge's: the boundary element's own slots, its nodes
/// followed by its parent's matching edge. `LocalMatrixThinLine` goes to
/// `DefaultUpdateEquations` and, transient, `DefaultUpdateMass`.
///
/// The basis's sign is [`thin_line_orientation`]'s.
fn thin_lines(ctx: &mut SolverCtx<'_>, degree: u8, transient: bool) -> Result<(), SolverError> {
    let key = "thin line crossection area";
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut slots = Vec::new();
    let mut lines = Vec::new();
    for &b in &boundary {
        let el = ctx.mesh.element(b);
        if el.etype.0 == 202 && ctx.bc_params(b).is_some_and(|bc| bc.get(key).is_some()) {
            lines.push([el.nodes[0], el.nodes[1]]);
        }
    }
    if !lines.is_empty() && ctx.periodic_flip().is_some() {
        return Err(unsupported("thin lines with antiperiodic conforming dofs"));
    }
    let orientation = if lines.is_empty() { HashMap::new() } else { thin_line_orientation(ctx, &lines)? };
    for b in boundary {
        let Some(bc) = ctx.bc_params(b).cloned() else { continue };
        if bc.get(key).is_none() {
            continue;
        }
        let el = ctx.mesh.element(b);
        match el.etype.0 / 100 {
            1 => continue,
            2 => {}
            c => return Err(unsupported(format!("'Thin Line Crossection Area' on element family {c}"))),
        }
        if el.etype.0 != 202 {
            return Err(unsupported(format!("a thin line of element type {}", el.etype.0)));
        }
        if degree != 1 {
            return Err(unsupported("thin lines of the second-order or the non-Piola basis"));
        }
        let nodes = [el.nodes[0], el.nodes[1]];
        // ActiveBoundaryElement(Edge): all its DOFs in the system.
        ctx.element_slots(b, &mut slots);
        let nd = slots.len();
        if slots.contains(&NO_DOF) || !(nd == 1 || nd == 3) {
            continue;
        }
        ctx.info(CALLER, "Found a Thin Line Element", 10);
        let area = ctx.real_at_nodes(&bc, key, b)?.unwrap_or_else(|| vec![0.0; 2]);
        let Some(cond) = ctx.real_at_nodes(&bc, "thin line conductivity", b)? else {
            return Err(SolverError::fatal("DoSolve", "Thin Line Conductivity not found!"));
        };
        let xyz = [ctx.mesh.coord(nodes[0]), ctx.mesh.coord(nodes[1])];
        let key2 = (nodes[0].min(nodes[1]), nodes[0].max(nodes[1]));
        let Some(&(first, rev)) = orientation.get(&key2) else {
            return Err(unsupported("a thin line on no edge of a bulk element"));
        };
        // EdgeBasis(1,1) = -/+0.5 along the mesh edge's own node order.
        let reverse = rev ^ (first != nodes[0]);
        let (stiff, mass) = thin_line_matrix(&xyz, reverse, &area, &cond, nd)?;
        let ls = LocalSystem { n: nd, stiff, mass: None, damp: None, force: vec![0.0; nd] };
        ctx.default_update(&ls, b)?;
        if transient {
            ctx.default_update_mass(&mass, b)?;
        }
    }
    Ok(())
}

/// A thin line's mesh edge, keyed by its sorted nodes: the edge's first
/// stored node and the parent face's `ReverseSign`.
type LineOrientation = HashMap<(u32, u32), (u32, bool)>;

/// The orientation `EdgeElementInfo` gives the trace basis of a thin line
/// (ElemInfo.F90:4714-4747), keyed by the line's sorted nodes: the mesh
/// edge's first stored node and `ReverseSign(ActiveFaceId)`. The edge
/// function is `-/+0.5` along the edge's node order in its reference
/// element, the sign taken from the edge's `BoundaryInfo % Left`.
///
/// `FindMeshEdges3D` (MeshBasics.F90:4558) creates an edge at the first
/// element (bulk first) whose edge map holds it, storing its nodes in that
/// element's `TetraEdgeMap` order; with `Mesh % Faces` found first
/// (`FindMeshEdges`), the same element's first face holding the edge in
/// `TetraFaceEdgeMap` order becomes `Left`. That face was created by the
/// same element (`FindMeshFaces3D`, MeshBasics.F90:4135), nodes in its
/// `TetraFaceMap` order, and `FixFaceEdges` puts the edge of face nodes
/// `(k, k+1)` at `EdgeIndexes(k)`, so `PickActiveFace` returns that `k` and
/// `FaceElementOrientation` (ElemInfo.F90:3720, triangle and
/// quadrilateral) reverses where node `k+1` has the smaller global index.
/// Linear tetrahedra, wedges and bricks as the creating element are ported.
fn thin_line_orientation(ctx: &SolverCtx<'_>, lines: &[[u32; 2]]) -> Result<LineOrientation, SolverError> {
    let mut want: HashMap<(u32, u32), Option<(u32, bool)>> =
        lines.iter().map(|&[a, b]| ((a.min(b), a.max(b)), None)).collect();
    let mut left = want.len();
    for i in 0..ctx.mesh.n_bulk() {
        if left == 0 {
            break;
        }
        let p = ctx.mesh.element(ElemId(i as u32));
        let fam = p.etype.0 / 100;
        for (k, m) in edge_map(fam).iter().enumerate() {
            if m[1] >= p.nodes.len() {
                continue;
            }
            let (n1, n2) = (p.nodes[m[0]], p.nodes[m[1]]);
            let Some(slot) = want.get_mut(&(n1.min(n2), n1.max(n2))) else { continue };
            if slot.is_some() {
                continue;
            }
            let Some((first, f)) = creating_face(p.etype.0, k) else {
                return Err(unsupported(format!("a thin line whose mesh edge is created by element type {}", p.etype.0)));
            };
            let f: Vec<u32> = f.iter().map(|&j| p.nodes[j]).collect();
            let j = (0..f.len())
                .find(|&j| {
                    let (u, v) = (f[j], f[(j + 1) % f.len()]);
                    (u, v) == (n1, n2) || (v, u) == (n1, n2)
                })
                .ok_or_else(|| SolverError::fatal(CALLER, "thin line edge not on its parent face"))?;
            let rev = ctx.node_gid(f[(j + 1) % f.len()]) < ctx.node_gid(f[j]);
            *slot = Some((p.nodes[first], rev));
            left -= 1;
        }
    }
    Ok(want.into_iter().filter_map(|(k, v)| v.map(|v| (k, v))).collect())
}

/// For edge `k` of an element that creates it: the local node its
/// `FindMeshEdges3D` edge map starts the edge with (`WedgeEdgeMap(3,:)` is
/// `[1,3]`), and the local nodes of the first face whose row of
/// `TetraFaceEdgeMap`, `WedgeFaceEdgeMap` or `BrickFaceEdgeMap` holds it,
/// in `FindMeshFaces3D`'s face map order (MeshBasics.F90:4175-4197,
/// 4612-4673).
fn creating_face(code: u16, k: usize) -> Option<(usize, &'static [usize])> {
    let (first, faces, face): (&[usize], &'static [&'static [usize]], &[usize]) = match code {
        504 => (&[0, 1, 2, 0, 1, 2], &[&[0, 1, 2], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]], &[0, 0, 0, 1, 1, 2]),
        706 => (
            &[0, 1, 0, 3, 4, 5, 0, 1, 2],
            &[&[0, 1, 2], &[3, 4, 5], &[0, 1, 4, 3], &[2, 1, 4, 5], &[2, 0, 3, 5]],
            &[0, 0, 0, 1, 1, 1, 2, 2, 3],
        ),
        808 => (
            &[0, 1, 3, 0, 4, 5, 7, 4, 0, 1, 2, 3],
            &[&[0, 1, 2, 3], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]],
            &[0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 4],
        ),
        _ => return None,
    };
    Some((*first.get(k)?, faces[*face.get(k)?]))
}

/// `ConstrainUnused`: rows with a zero diagonal (summed over the partitions
/// in parallel) become identity rows. With coil components they are also marked `ConstrainedDOF`, which the
/// circuit matrix merge of `DefaultSolve` reads.
fn constrain_unused(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let mark = !ctx.sim.model.components.is_empty();
    // In parallel the diagonal is summed over the partitions first
    // (`ParallelSumVector`).
    let mut d = {
        let a = &ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?.matrix;
        let diag = a.diag.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "matrix without a diagonal"))?;
        let d: Vec<f64> = diag.iter().map(|&k| a.values[k]).collect();
        d
    };
    if ctx.comm.size() > 1 {
        let mv = ctx.sim.backends.matvec.as_deref().ok_or_else(|| SolverError::NotWired("ParallelSumVector".into()))?;
        let a = &ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?.matrix;
        mv.sum_shared(a, &mut d)?;
    }
    let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
    let a = &mut sys.matrix;
    let diag = a.diag.clone().ok_or_else(|| SolverError::fatal(CALLER, "matrix without a diagonal"))?;
    let mut rows = Vec::new();
    for r in 0..a.nrows {
        if d[r] == 0.0 {
            a.values[a.row_ptr[r]..a.row_ptr[r + 1]].fill(0.0);
            a.values[diag[r]] = 1.0;
            sys.rhs[r] = 0.0;
            rows.push(r as u32);
        }
    }
    if mark {
        ctx.mark_constrained(&rows);
    }
    Ok(())
}

/// The system `Constant System` keeps (WhitneyAVSolver.F90:622-625,
/// 808-820, 1144): `A % BulkValues` and `A % BulkRHS` as
/// `DefaultFinishBoundaryAssembly(BulkUpdate=.TRUE.)` copies them, the
/// mass matrix `DefaultInitialize` is not called again to clear, and each
/// element's nodal DOF count.
pub struct ConstantSystem {
    values: Vec<f64>,
    rhs: Vec<f64>,
    mass: Option<Vec<f64>>,
    nodal: std::collections::HashMap<u32, usize>,
}

/// `CreateEdgeSkipMask` (SolveCore.F90:1054-1135) of the lowest-order basis:
/// the edge dofs of the boundary elements whose BC sets `Edge Skip Mask`.
fn edge_skip_mask(ctx: &SolverCtx<'_>, ix: usize, degree: u8) -> Result<Vec<bool>, SolverError> {
    let model = &ctx.sim.model;
    if degree != 0 || model.solvers.iter().any(|s| s.logical("use piola transform") == Some(true)) {
        return Err(unsupported("'Linear System Skip Mask' with the Piola transform"));
    }
    if !ctx.params().string("linear system preconditioning").is_some_and(|s| elmer_core::normalize_key(s) == "auxiliary space solver") {
        return Err(unsupported("'Linear System Skip Mask' without the auxiliary space preconditioner"));
    }
    // The mask is numbered by the first solver with `Edge Basis`.
    let first = model.solvers.iter().position(|s| s.logical("edge basis") == Some(true)).map(|k| k + 1);
    if first != Some(ctx.sim.slots[ix].id) {
        return Err(unsupported("'Linear System Skip Mask' of another solver than the first with 'Edge Basis'"));
    }
    let n = ctx.primary().map_or(0, |v| v.values.len());
    let mut mask = vec![false; n];
    let nb = ctx.mesh.n_bulk();
    let mut slots = Vec::new();
    for b in ctx.boundary_elements() {
        if ctx.bc_params(b).and_then(|bc| bc.logical("edge skip mask")) != Some(true) {
            continue;
        }
        let el = ctx.mesh.element(b);
        let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb) else { continue };
        let pel = ctx.mesh.element(parent);
        let map = edge_map(pel.etype.0 / 100);
        ctx.element_slots(parent, &mut slots);
        let np = slots.len().saturating_sub(map.len());
        for (l, &[i, j]) in map.iter().enumerate() {
            if el.nodes.contains(&pel.nodes[i]) && el.nodes.contains(&pel.nodes[j]) {
                if let Some(m) = slots.get(np + l).and_then(|&s| mask.get_mut(s as usize)) {
                    *m = true;
                }
            }
        }
    }
    let count = mask.iter().filter(|&&m| m).count();
    ctx.info("CreateEdgeSkipMask", &format!("Mask includes edges on BC: {count}"), 7);
    Ok(mask)
}

/// `Calculate Magnetic Norm` (WhitneyAVSolver.F90:1349-1401, AddLocalBNorm
/// :3344-3388): the volume average of `|B|^2`, its root stored as
/// `res: magnetic norm`.
fn magnetic_norm(ctx: &mut SolverCtx<'_>, active: &[ElemId], degree: u8, nodal: &std::collections::HashMap<u32, usize>) -> Result<(), SolverError> {
    let values = ctx.primary().map(|v| v.values.to_vec()).ok_or_else(|| SolverError::fatal(CALLER, "no solution"))?;
    let (mut binteg, mut vinteg, mut bmin, mut bmax) = (0.0f64, 0.0f64, f64::MAX, -f64::MAX);
    let mut slots = Vec::new();
    for &e in active {
        ctx.element_slots(e, &mut slots);
        let flips = ctx.conforming_flips(e).unwrap_or_default();
        let aloc: Vec<f64> = slots
            .iter()
            .enumerate()
            .map(|(i, &k)| if flips.get(i).copied().unwrap_or(false) { -values[k as usize] } else { values[k as usize] })
            .collect();
        let np = nodal.get(&e.0).copied().unwrap_or(0);
        let el = ctx.mesh.element(e);
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
        let rule = rule(el.etype.0, degree)?;
        for t in 0..rule.len() {
            let (ev, _, _) = edge_info(el.etype, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], degree)?;
            let (b, _) = crate::local::b_at_point(&aloc[np..], &ev.curl[..ev.dofs]);
            let b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
            bmin = bmin.min(b2);
            bmax = bmax.max(b2);
            binteg += b2 * ev.det * rule.s[t];
            vinteg += ev.det * rule.s[t];
        }
    }
    if ctx.comm.size() > 1 {
        let (mut s, mut m) = ([binteg, vinteg], [-bmin, bmax]);
        ctx.comm.sum_f64(&mut s);
        ctx.comm.max_f64(&mut m);
        [binteg, vinteg] = s;
        (bmin, bmax) = (-m[0], m[1]);
    }
    let bnorm = (binteg / vinteg).sqrt();
    ctx.info(CALLER, &format!("Magnetic field norm: {bnorm:.6E}"), 4);
    ctx.info(CALLER, &format!("Magnetic field minimum value: {:.6E}", bmin.sqrt()), 8);
    ctx.info(CALLER, &format!("Magnetic field maximum value: {:.6E}", bmax.sqrt()), 8);
    elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: magnetic norm", bnorm);
    Ok(())
}

/// The Piola `WhitneyAVSolver`, steady or (first order) transient.
pub fn solve(ctx: &mut SolverCtx<'_>, transient: bool, kept: &mut Option<ConstantSystem>) -> Result<(), SolverError> {
    let sp = ctx.params().clone();
    if sp.logical("second kind basis") == Some(true) {
        return Err(unsupported("the second-kind basis"));
    }
    elmer_solver::edge_style::check_edge_style(&sp, false, CALLER)?;
    let degree = degree(&sp);
    check(ctx, &sp)?;
    if !ctx.sim.model.components.is_empty() {
        // GetComponentParams reads the bodies' `Component`.
        crate::circuits::add_components_to_body_lists(ctx)?;
    }
    if ctx.solver_dofs().is_none() {
        return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
    }
    if ctx.mesh.dim() != 3 {
        return Err(SolverError::fatal(CALLER, "Solver requires 3D mesh!"));
    }
    let var = ctx.variable_name().unwrap_or("av").to_ascii_lowercase();
    let n_nodes = ctx.mesh.n_nodes();
    let id = ctx.solver_id();
    let ix = ctx
        .sim
        .slots
        .iter()
        .position(|s| s.id == id)
        .ok_or_else(|| SolverError::fatal(CALLER, "solver slot not found"))?;
    ctx.sim.slots[ix].params.insert("Norm Permutation", Value::Integer(vec![n_nodes as i32 + 1]));

    let nbulk = ctx.mesh.n_bulk();
    let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
    let mut slots = Vec::new();
    let mut nodal = std::collections::HashMap::new();
    // `JfixPotentialSolver` phase 1 (WhitneyAVSolver.F90:634): its own
    // nodal permutation, sized like the AV variable's.
    let mut fix = if jfix_on(ctx, &sp) {
        let case = crate::case::Case::from_view(ctx.mesh, &ctx.sim.model);
        let ndeg = ctx.primary().and_then(|v| v.perm.map(|p| p.len())).unwrap_or(n_nodes + 1);
        let act: Vec<usize> = active.iter().map(|e| e.0 as usize).collect();
        let interface = if ctx.comm.size() > 1 {
            Some(ctx.sim.interface_faces().ok_or_else(|| {
                unsupported("Fix Input Current Density in parallel without the face numbering (SParFaceNumbering)")
            })?)
        } else {
            None
        };
        let mut f = crate::jfix::Jfix::setup(&case, &sp, &act, ndeg, interface).map_err(magneto)?;
        if let Some(v) = ctx.sim.vars.id("jfix").map(|j| ctx.sim.vars.by_id(j)) {
            if let Some(p) = &v.perm {
                f.start_from(p, &v.values);
            }
        }
        // ParallelInitMatrix of the potential's nodal matrix.
        if ctx.comm.size() > 1 {
            let perm = elmer_solver::Perm { perm: f.perm.clone(), n_slots: f.matrix().nrows };
            let asm = ctx.sim.backends.assembly.as_deref().ok_or_else(|| SolverError::NotWired("assembly backend".into()))?;
            asm.pattern_changed(&perm, 1, f.matrix());
        }
        Some((f, case))
    } else {
        None
    };
    // The nonlinear iteration (WhitneyAVSolver.F90:649-686) where a
    // material has a `Reluctivity Function` or an `H-B Curve`; one
    // `DoSolve` otherwise.
    let nonlinear = ctx.sim.model.materials.iter().any(|m| crate::reluct::has_function(m) || m.get("h-b curve").is_some());
    // `SteadyGauge` (WhitneyAVSolver.F90:444, 520-529).
    let gauge = if sp.logical("use lagrange gauge") == Some(true) && !transient {
        let pc = ctx.creal(&sp, "lagrange gauge penalization coefficient")?;
        let pm = ctx.creal(&sp, "lagrange gauge penalization coefficient mass")?;
        Some(crate::local::Gauge {
            coeff: ctx.creal(&sp, "lagrange gauge coefficient")?.unwrap_or(1.0),
            penalize: (pc.is_some() || pm.is_some()).then(|| (pc.unwrap_or(0.0), pm.unwrap_or(0.0))),
        })
    } else {
        None
    };
    // The loop runs for `Nonlinear Post Solvers` too, which change the
    // solution between the iterations (the Helmholtz projection of
    // mgdyn_faraday_wheel).
    let (max_iter, min_iter) = if nonlinear || sp.get("nonlinear post solvers").is_some() {
        (
            sp.integer("nonlinear system max iterations").unwrap_or(1),
            sp.integer("nonlinear system min iterations").unwrap_or(1),
        )
    } else {
        (1, 1)
    };
    // `SkipAssembly = DoneAssembly .AND. ConstantSystem`.
    let constant = sp.logical("constant system") == Some(true);
    if constant {
        if fix.is_some() {
            return Err(unsupported("Constant System with Fix Input Current Density"));
        }
        // What DefaultInitialize does besides clearing the system, which the
        // skipped assembly does not call.
        for k in ["slave solvers", "nonlinear pre solvers", "assembly solvers"] {
            if sp.get(k).is_some() {
                return Err(unsupported(format!("Constant System with '{k}'")));
            }
        }
        for k in ["apply explicit control", "apply contact bcs"] {
            if sp.logical(k) == Some(true) {
                return Err(unsupported(format!("Constant System with '{k}'")));
            }
        }
    }
    let newton_iter = sp.integer("nonlinear system newton after iterations").unwrap_or(max_iter);
    let newton_tol = ctx.creal(&sp, "nonlinear system newton after tolerance")?.unwrap_or(0.0);
    // `newton_eps = 1.0e-3`, a default-kind literal.
    let newton_eps = ctx.creal(&sp, "newton epsilon")?.unwrap_or(1.0e-3_f32 as f64);
    // `Edge Basis`: `Linear System Refactorize = False` after the first
    // iteration (WhitneyAVSolver.F90:702). With linear materials every
    // iteration assembles the same matrix, so that the kept preconditioner
    // is the one computed afresh (checked below).
    let mut keeps_prec = false;
    if max_iter > 1 && sp.get("linear system refactorize").is_none() && sp.logical("edge basis") == Some(true) {
        let pre = sp.string("linear system preconditioning").map(elmer_core::normalize_key);
        keeps_prec = pre.as_deref() != Some("none");
        if keeps_prec && nonlinear {
            return Err(unsupported("'Edge Basis' with a preconditioner kept over the nonlinear iterations (Linear System Refactorize = False)"));
        }
    }
    // `AmsMat` and `AmsScalMat`.
    let aux = crate::amsprec::Aux::find(ctx)?;
    if aux.is_some() && constant {
        return Err(unsupported("Constant System with the AMS matrices of the 'Prec Solvers'"));
    }
    let mut first_matrix: Option<Vec<f64>> = None;
    if sp.logical("linear system skip mask") == Some(true) && ctx.sim.slots[ix].skip_mask.is_none() {
        let mask = edge_skip_mask(ctx, ix, degree)?;
        ctx.sim.slots[ix].skip_mask = Some(mask);
    }
    for i in 1..=max_iter {
        let newton = match sp.logical("newton-raphson iteration") {
            Some(b) => b,
            None => i > newton_iter || ctx.convergence().map_or(0.0, |c| c.nonlin_change) < newton_tol,
        };
        if max_iter > 1 {
            ctx.info(CALLER, &format!("Nonlinear iteration: {i}"), 8);
        }
        ctx.default_initialize()?;
        if let (true, Some(k)) = (constant, kept.as_ref()) {
            // `A % Values = A % BulkValues`, `A % RHS = A % BulkRHS`, GOTO 200.
            let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
            sys.matrix.values.copy_from_slice(&k.values);
            sys.rhs.copy_from_slice(&k.rhs);
            if let (Some(m), Some(kv)) = (sys.mass.as_mut(), k.mass.as_ref()) {
                m.values.copy_from_slice(kv);
            }
            nodal.clone_from(&k.nodal);
            ctx.default_finish_bulk_assembly()?;
        } else {
            // `GetScalarLocalSolution(Aloc)`.
            let sol: Option<Vec<f64>> = if nonlinear { ctx.primary().map(|v| v.values.to_vec()) } else { None };
            if let Some(a) = &aux {
                a.begin(ctx)?;
            }
            for &e in &active {
                ctx.element_slots(e, &mut slots);
                if slots.contains(&NO_DOF) {
                    return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
                }
                let nd = slots.len();
                // A flipped dof's value is its partner's negated
                // (`PeriodicFlipActive`, DefUtils.F90:737-745).
                let flips = ctx.conforming_flips(e).unwrap_or_default();
                let aloc: Option<Vec<f64>> = sol.as_ref().map(|v| {
                    slots
                        .iter()
                        .enumerate()
                        .map(|(i, &k)| if flips.get(i).copied().unwrap_or(false) { -v[k as usize] } else { v[k as usize] })
                        .collect()
                });
                let state = aloc.as_deref().map(|a| Nonlin { aloc: a, newton_eps: newton.then_some(newton_eps) });
                // `JFixSolve` on the first iteration only; the solved
                // potential in the source after it (WhitneyAVSolver.F90:704).
                let (fix_now, jfix) = match fix.as_mut() {
                    Some((f, _)) if i == 1 => (Some(f), None),
                    Some((f, _)) => (None, Some(&*f)),
                    None => (None, None),
                };
                let steady = SteadyTerms { gauge, jfix };
                let mut ams = aux.as_ref().map(|_| crate::amsprec::AuxLocal::new(ctx.mesh.element(e).nodes.len()));
                let (loc, np, mass) = local_matrix(ctx, e, nd, degree, transient, fix_now, state.as_ref(), &steady, ams.as_mut())?;
                if let (Some(a), Some(l)) = (&aux, ams) {
                    a.update(ctx, e, l)?;
                }
                nodal.insert(e.0, np);
                // DefaultUpdateMass: the global mass matrix (`Use Global Mass
                // Matrix`), whose time terms DefaultFinishAssembly adds.
                if let Some(m) = mass {
                    ctx.default_update_mass(&m, e)?;
                }
                let ls = LocalSystem { n: nd, stiff: loc.stiff, mass: None, damp: None, force: loc.force };
                ctx.default_update(&ls, e)?;
            }
            if nonlinear {
                // What the reluctivity functions wrote into variables.
                ctx.apply_assignments()?;
            }
            ctx.default_finish_bulk_assembly()?;
            // Phase 2 and `LocalFixMatrix` (WhitneyAVSolver.F90:1020-1046).
            if i == 1 {
                if let Some((f, case)) = fix.as_mut() {
                    if ctx.comm.size() > 1 {
                        let comm = ctx.comm;
                        let sim = &*ctx.sim;
                        let log = ctx.log;
                        let max = |v: f64| {
                            let mut x = [v];
                            comm.max_f64(&mut x);
                            x[0]
                        };
                        let dirichlet = |a: &mut elmer_core::CsrMatrix<f64>, b: &mut [f64], fixed: &[(u32, f64)], p: &ParamMap| {
                            let asm = sim.backends.assembly.as_deref().ok_or_else(|| SolverError::NotWired("assembly backend".into()))?;
                            asm.try_apply_dirichlet(a, b, fixed, p).map_err(crate::error::MagnetoError::from)
                        };
                        let solve = |p: &ParamMap, a: &mut elmer_core::CsrMatrix<f64>, b: &mut [f64], x: &mut [f64]| {
                            elmer_solver::solve_other_matrix(&sim.backends.linear, &sim.model.simulation, p, a, b, x, None, log, comm)
                                .map(|_| ())
                                .map_err(crate::error::MagnetoError::from)
                        };
                        let par = crate::jfix::JfixPar { max: &max, dirichlet: &dirichlet, solve: &solve };
                        f.solve(case, Some(&par)).map_err(magneto)?;
                    } else {
                        f.solve(case, None).map_err(magneto)?;
                    }
                    for &e in &active {
                        ctx.element_slots(e, &mut slots);
                        let np = nodal.get(&e.0).copied().unwrap_or(0);
                        add_fix_force(ctx, f, e, np, degree, &slots)?;
                    }
                }
            }
            thin_lines(ctx, degree, transient)?;
            if constant {
                let sys = ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                *kept = Some(ConstantSystem {
                    values: sys.matrix.values.clone(),
                    rhs: sys.rhs.clone(),
                    mass: sys.mass.as_ref().map(|m| m.values.clone()),
                    nodal: nodal.clone(),
                });
            }
        }
        ctx.default_finish_boundary_assembly()?;
        // SetDirichletBoundaries' passive elements, then the `{e}` values.
        let mut fixed = passive_edges(ctx, &active, &nodal)?;
        fixed.extend(edge_dirichlet(ctx, &var, degree, &|p| nodal.get(&p.0).copied().unwrap_or(0))?);
        let released = released_edges(ctx, &var, degree, &|p| nodal.get(&p.0).copied().unwrap_or(0))?;
        ctx.default_dirichlet_released(&fixed, &released)?;
        constrain_unused(ctx)?;
        if keeps_prec {
            let a = &ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?.matrix.values;
            // Every rank learns of a change on one of them, so that none
            // goes on into the solve alone.
            let mut changed = [f64::from(u8::from(first_matrix.as_ref().is_some_and(|f| f != a)))];
            if first_matrix.is_none() {
                first_matrix = Some(a.clone());
            }
            ctx.comm.max_f64(&mut changed);
            if changed[0] != 0.0 {
                return Err(unsupported(
                    "'Edge Basis' with a preconditioner kept over iterations whose matrix changes (Linear System Refactorize = False)",
                ));
            }
        }
        ctx.default_solve()?;
        if sp.logical("calculate magnetic norm") == Some(true) {
            magnetic_norm(ctx, &active, degree, &nodal)?;
        }
        if ctx.default_converged() && i >= min_iter {
            break;
        }
    }
    if let Some((f, _)) = fix {
        crate::solver::store_jfix(ctx, "Jfix", f.perm, f.values)?;
    }
    if !transient && sp.get("variable output").is_none() && nodal.values().all(|&np| np == 0) {
        // WhitneyAVSolver_Init0: `Variable Output = False` without the
        // scalar potential in steady state.
        if let Some(var_id) = ctx.sim.slots[ix].variable {
            ctx.sim.vars.by_id_mut(var_id).output = false;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A constant field `g` is in the first-order space on a parallelogram:
    /// the face DOFs found from the edge integrals reproduce `g x n`.
    #[test]
    fn face_dofs_reproduce_a_constant_field() {
        let xyz = [[0.0, 0.0, 0.3], [2.0, 0.5, 0.3], [2.5, 1.5, 0.3], [0.5, 1.0, 0.3]];
        let g = [0.7, -1.3, 0.0];
        for gindex in [[1i64, 2, 3, 4], [7, 3, 9, 1], [4, 8, 2, 6]] {
            let vload = std::array::from_fn(|c| [g[c]; 4]);
            let edge: [f64; 4] = std::array::from_fn(|k| {
                let l = (k + 1) % 4;
                let v: f64 = (0..3).map(|c| g[c] * (xyz[l][c] - xyz[k][c])).sum();
                if gindex[l] < gindex[k] {
                    -v
                } else {
                    v
                }
            });
            let f = solve_local_face_dofs(&xyz, &gindex, &vload, &edge).unwrap();
            for uv in [[0.1, -0.4], [0.8, 0.6]] {
                let ev = elmer_fe_hp::edge::trace_edge_element_info(ElementType(404), &xyz, &gindex, uv, 1).unwrap();
                let mut t = [0.0; 3];
                for (d, b) in edge.iter().chain(&f).zip(&ev.edge) {
                    for c in 0..3 {
                        t[c] += d * b[c];
                    }
                }
                let n = ev.normal;
                let want = [g[1] * n[2] - g[2] * n[1], g[2] * n[0] - g[0] * n[2], g[0] * n[1] - g[1] * n[0]];
                for c in 0..3 {
                    assert!((t[c] - want[c]).abs() < 1e-13, "{gindex:?} {t:?} {want:?}");
                }
            }
        }
    }

    /// The first face of an edge holds the edge as two successive nodes, and
    /// the edge map's start is one of them.
    #[test]
    fn creating_face_holds_its_edge() {
        for code in [504u16, 706, 808] {
            for (k, m) in edge_map(code / 100).iter().enumerate() {
                let (first, f) = creating_face(code, k).unwrap();
                assert!(m.contains(&first));
                assert!((0..f.len()).any(|j| {
                    let (u, v) = (f[j], f[(j + 1) % f.len()]);
                    [u, v] == *m || [v, u] == *m
                }));
            }
        }
        assert!(creating_face(605, 0).is_none());
    }

    /// DefUtils.F90:6759-6760: only a positive mean skips the BC.
    #[test]
    fn a_positive_condition_skips_the_edge_values() {
        assert!(skips(&[1.0, -0.5, 0.0]));
        assert!(!skips(&[-1.0, 0.5, 0.0]));
        assert!(!skips(&[0.0; 3]));
    }
}
