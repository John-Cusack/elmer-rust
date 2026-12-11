//! The steady-state `WhitneyAVSolver` driver: `DoSolve` (WhitneyAVSolver.F90:781)
//! for one nonlinear iteration of a linear material, with the Elmer linear
//! solve (`SolveLinearSystem` scaling and the `Linear System *` solver
//! choice of `elmer-solver`) and the `Norm Permutation` norm.
//!
//! A linear material converges in one solve: further nonlinear iterations
//! start from the solution and stop at once, so one solve is what Elmer
//! reports.
//!
//! A material with a `Reluctivity Function` is nonlinear: the adapter in
//! [`crate::solver`] runs the nonlinear iteration and calls
//! [`solve_steady_ext`] once per `DoSolve`, with the function, the previous
//! solution (`Aloc`), Newton's `newton_eps` and, after the first
//! iteration, the fixing potential solved then ([`SteadyInputs`]).

use elmer_core::{CsrMatrix, NullLogger, ParamMap, Params, SerialComm};

use crate::case::{has_prefix, Case};
use crate::error::MagnetoError;
use crate::layout::{geometry, glue, AvLayout};
use crate::local::{self, BcCoeffs, BulkCoeffs};
use crate::material::{conductivity, const_real, const_vector, reluctivity};

/// A solved steady AV system.
pub struct AvSolution {
    /// Nodal DOFs (scalar potential), 0 without `Static Conductivity`.
    pub n_nodal: usize,
    /// Edge DOFs (vector potential).
    pub n_edges: usize,
    /// `[V (nodal slots, node order) | A (edge slots, first-use order)]`.
    pub values: Vec<f64>,
    /// Slot of each mesh node (`u32::MAX` when not in the system).
    pub node_slot: Vec<u32>,
    /// The edge numbering behind the edge slots.
    pub edges: crate::topology::Edges,
    /// `ComputeNorm` with `Norm Permutation = nNodes+1`: the RMS of the
    /// edge DOFs.
    pub norm: f64,
    /// `Jfix`: its permutation (node to slot) and values, with `Fix Input
    /// Current Density`.
    pub jfix: Option<(Vec<u32>, Vec<f64>)>,
    /// Edges of the `Magnetic Flux Density` faces, and the gauge tree's
    /// among them.
    pub flux_edges: Option<(usize, usize)>,
}

/// Keywords whose behaviour is not ported, refused when set in the solver
/// section (true logicals or any value).
pub(crate) const REFUSED_SOLVER_KEYS: &[&str] = &[
    "electrodynamics model",
    "darwin model",
    "eigen analysis",
    "use tree gauge",
    "mass regularize epsilon",
    "current density name",
    "use nodal coilcurrent",
    "use elemental coilcurrent",
    "precomputed source term",
    "precomputed fixing term",
    "use piola transform",
    "quadratic approximation",
    "second kind basis",
    "calculate magnetic norm",
    "use magnetic norm",
    "nonlinear system torque tolerance",
    "linear system adaptive tolerance",
    "constant system",
    "constant bulk system",
    "linear system residual mode",
    "nonlinear system relaxation factor",
    // DefaultSolve (DefUtils.F90:4510) and IterSolver (IterSolve.F90:741),
    // which elmer-solver does not read.
    "linear system remove zeros",
    "linear system pseudo complex",
];

/// `Precomputed Source Term` and `Precomputed Fixing Term`
/// (WhitneyAVSolver.F90:1027, 1047): the plain steady solve takes `g` and
/// `g fix` from [`SteadyInputs`]; the other solves refuse them.
const PRECOMPUTED: [&str; 2] = ["precomputed source term", "precomputed fixing term"];

pub(crate) const REFUSED_BC_PREFIXES: &[&str] = &[
    "perfect electric conductor",
    "outflow bc",
    "thin line crossection area",
    "magnetic flux density",
    "mortar bc",
    "periodic bc",
    "normal-tangential",
];

/// The boundary terms [`edge_mass_coefficient`] takes.
const EDGE_MASS_BCS: [&str; 2] = ["perfect electric conductor", "outflow bc"];

/// The coefficient of `<A, eta>` a steady state's stiffness matrix gets from
/// `LocalMatrixBC`. The call (WhitneyAVSolver.F90:1130) passes `STIFF, MASS`
/// where the routine (2691) declares `MASS, STIFF`, so the routine's `MASS`
/// terms, `1d5` of `Perfect Electric Conductor` and `1 / Wave speed` of
/// `Outflow BC`, are assembled as stiffness, and its `STIFF` terms, the
/// magnetic and electric transfer coefficients and the conductor's
/// `<grad V, eta>`, go to DefaultUpdateMass, which a steady state does not
/// use.
fn edge_mass_coefficient(bc: &ParamMap) -> Result<f64, MagnetoError> {
    let mut c = 0.0;
    if bc.logical(EDGE_MASS_BCS[0]) == Some(true) {
        c += 1.0e5;
    }
    if bc.logical(EDGE_MASS_BCS[1]) == Some(true) {
        let speed = const_real(bc, "wave speed")?
            .ok_or_else(|| MagnetoError::Input("'Outflow BC' without 'Wave speed'".into()))?;
        c += 1.0 / speed;
    }
    Ok(c)
}

/// `Nonlinear System Relaxation Factor = 1`: ComputeChange relaxes only
/// when the factor differs from one, so the keyword is then inert.
pub(crate) fn inert(k: &str, v: &elmer_core::Value) -> bool {
    k == "nonlinear system relaxation factor" && matches!(v, elmer_core::Value::Real { rows: 1, cols: 1, data } if data[0] == 1.0)
}

fn check_solver(case: &Case, sp: &ParamMap, flux: bool) -> Result<(), MagnetoError> {
    for k in REFUSED_SOLVER_KEYS {
        // Taken from [`SteadyInputs`], whose absence is refused below.
        if PRECOMPUTED.contains(k) {
            continue;
        }
        match sp.get(k) {
            None | Some(elmer_core::Value::Logical(false)) => {}
            Some(v) if inert(k, v) => {}
            Some(_) => return Err(MagnetoError::unsupported(format!("WhitneyAVSolver option '{k}'"))),
        }
    }
    // `_Init0`'s own `n:1 e:1` / `n:0 e:1` (elmer-run sets it) for the
    // layout `Static Conductivity` picks.
    let element = sp.string("element").map(|e| e.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase());
    // A sif's own `n:1 e:1` or `n:0 e:1` is taken as it is.
    if element.is_some_and(|e| e != "n:1 e:1" && e != "n:0 e:1") {
        return Err(MagnetoError::unsupported("an explicit 'Element' definition"));
    }
    if sp.logical("use lagrange gauge") == Some(true) && static_conductivity(case, sp) {
        // `b_Gauge + b_StaticCond`: no element type in WhitneyAVSolver_Init0.
        return Err(MagnetoError::unsupported("the Lagrange gauge with Static Conductivity"));
    }
    let sim_type = case.simulation.string("simulation type").unwrap_or("steady state");
    if !sim_type.trim().to_ascii_lowercase().starts_with("steady") {
        return Err(MagnetoError::unsupported(format!("Simulation Type = {sim_type}")));
    }
    if sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() == Some("direct") {
        // Elmer then defaults to a tree gauge (WhitneyAVSolver.F90:534).
        return Err(MagnetoError::unsupported("the tree gauge of a direct solve"));
    }
    if case.components.iter().any(Option::is_some) {
        return Err(MagnetoError::unsupported("Component sections (coils)"));
    }
    for bf in case.body_forces.iter().flatten() {
        for k in ["local lagrange gauge", "current density multiplier"] {
            if has_prefix(bf, k) {
                return Err(MagnetoError::unsupported(format!("body force '{k}'")));
            }
        }
    }
    for m in case.materials.iter().flatten() {
        if has_prefix(m, "laminate stack model") {
            return Err(MagnetoError::unsupported("material laminate stack"));
        }
    }
    for bc in case.bcs.iter().flatten() {
        for k in REFUSED_BC_PREFIXES {
            // The flux density is taken from [`SteadyInputs`], the other two
            // are boundary terms of this assembly ([`edge_mass_coefficient`]).
            if has_prefix(bc, k) && !(flux && *k == crate::fluxbc::KEY) && !EDGE_MASS_BCS.contains(k) {
                return Err(MagnetoError::unsupported(format!("boundary condition '{k}'")));
            }
        }
    }
    Ok(())
}

/// Whether the layout carries the nodal scalar potential: the `n:1` of the
/// solver's `Element`, which `_Init0` sets from `Static Conductivity` unless
/// the sif gives one, as `LocalMatrix` takes `np = n*MAXVAL(Def_Dofs(..,1))`.
pub(crate) fn scalar_potential(case: &Case, sp: &ParamMap) -> bool {
    let element = sp.string("element").map(|e| e.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase());
    match element.as_deref() {
        Some("n:1 e:1") => true,
        Some("n:0 e:1") => false,
        _ => static_conductivity(case, sp),
    }
}

/// `Static Conductivity`, or implied by a moving material (an `Angular` or
/// `Lorentz Velocity` body force) or a boundary `Electric Current Density`
/// (WhitneyAVSolver_Init0, WhitneyAVSolver.F90:73-85).
pub(crate) fn static_conductivity(case: &Case, sp: &ParamMap) -> bool {
    sp.logical("static conductivity")
        .unwrap_or_else(|| {
            case.body_forces.iter().flatten().any(|bf| has_prefix(bf, "angular velocity") || has_prefix(bf, "lorentz velocity"))
                || case.bcs.iter().flatten().any(|bc| has_prefix(bc, "electric current density"))
        })
}

/// `Fix Input Current Density`; in steady state it defaults to whether any
/// body force gives a `Current Density` (WhitneyAVSolver.F90:608).
pub(crate) fn jfix(case: &Case, sp: &ParamMap) -> bool {
    sp.logical("fix input current density")
        .unwrap_or_else(|| case.body_forces.iter().flatten().any(|bf| has_prefix(bf, "current density")))
}

/// Steady-state `WhitneyAVSolver` for solver section `solver_id`.
pub fn solve_steady(case: &Case, solver_id: usize) -> Result<AvSolution, MagnetoError> {
    solve_steady_ordered(case, solver_id, None)
}

/// [`solve_steady`] solved in Elmer's slot order (see
/// [`crate::harmonic::solve_harmonic_ordered`]); values in layout order.
pub fn solve_steady_ordered(case: &Case, solver_id: usize, order: Option<&[u32]>) -> Result<AvSolution, MagnetoError> {
    solve_steady_with(case, solver_id, order, &[])
}

/// The solve of the assembled system `(A, b, x)` in place of
/// [`solve_linear`]: the caller's `Linear System Block Mode` (BlockSolveExt
/// from DefaultSolve's SolveSystem), on the system in Elmer's slot order.
pub type SystemSolve<'a> = &'a dyn Fn(&CsrMatrix<f64>, &[f64], &mut [f64]) -> Result<(), MagnetoError>;

/// [`solve_steady_ordered`] with the material `Magnetization` of each bulk
/// element at its nodes (`material_mag[e]`, evaluated by the caller where
/// it depends on fields), used where the body force gives none
/// (WhitneyAVSolver.F90:891).
pub fn solve_steady_with(
    case: &Case,
    solver_id: usize,
    order: Option<&[u32]>,
    material_mag: &[Option<Vec<[f64; 3]>>],
) -> Result<AvSolution, MagnetoError> {
    solve_steady_ext(case, solver_id, order, &SteadyInputs { material_mag, ..Default::default() })
}

/// A `Reluctivity Function` of bulk element `e` (an index into
/// `case.mesh.bulk`) at point `t` (1-based) with the nodal basis there and
/// `B`: the 3x3 tensor (`ListGetElementReal(mu_h, ..., DummyVals = B)`).
pub type RelFun<'a> = dyn Fn(usize, usize, &[f64], &[f64; 3]) -> Result<[[f64; 3]; 3], MagnetoError> + 'a;

/// What [`solve_steady_ext`] takes beyond the case: keyword values that
/// depend on fields, evaluated by the caller, and the state of one
/// nonlinear iteration.
#[derive(Default)]
pub struct SteadyInputs<'a> {
    /// The material `Magnetization` of each bulk element at its nodes, used
    /// where the body force gives none (WhitneyAVSolver.F90:891).
    pub material_mag: &'a [Option<Vec<[f64; 3]>>],
    /// The body force `Current Density` of each bulk element at its nodes
    /// (`GetRealVector(BodyForce, Load(1:3,1:n), 'Current Density')`), for
    /// the elements whose components are not constants.
    pub current_density: &'a [Option<Vec<[f64; 3]>>],
    /// The `Reluctivity Function` of the materials that have one.
    pub relfun: Option<&'a RelFun<'a>>,
    /// The solution before this iteration, layout order: `Aloc` of a
    /// `Reluctivity Function` and the iterative solver's initial guess.
    pub prev: Option<&'a [f64]>,
    /// Newton's `newton_eps` when this iteration is a Newton one.
    pub newton_eps: Option<f64>,
    /// The fixing potential solved at the first iteration (perm, values):
    /// later ones subtract its gradient from the source (`JFixSolve =
    /// .FALSE.`, WhitneyAVSolver.F90:2266-2268).
    pub jfix_pot: Option<(&'a [u32], &'a [f64])>,
    /// `VectorElementEdgeDOFs` of the `<var> {e}` values that are not a
    /// constant zero, by the edge's sorted node pair: the integral of the
    /// tangential component from the smaller to the larger global node.
    pub edge_values: Option<&'a std::collections::HashMap<(u32, u32), f64>>,
    /// The block solve of the assembled system (`Linear System Block Mode`
    /// or `Linear System Solver = Block`).
    pub system_solve: Option<SystemSolve<'a>>,
    /// `Precomputed Source Term`: `g % Values` in Elmer's slot order (the
    /// `order` of the solve), added to the right-hand side.
    pub source_term: Option<&'a [f64]>,
    /// `Precomputed Fixing Term`: the `Perm` (mesh node to slot) and values
    /// of `g fix`, added to the fixing potential's right-hand side.
    pub fixing_term: Option<(&'a [u32], &'a [f64])>,
    /// The `Magnetic Flux Density` conditions' values (`DirichletAfromB`).
    pub flux_density: Option<&'a crate::fluxbc::FluxLoads>,
}

/// SetDirichletBoundaries' pointwise conditions (BoundaryConditionUtils.F90:
/// 803-834), set after those of the boundary elements: a condition with
/// `name` and `Target Nodes` (or `Target Coordinates`) fixes `name` at those
/// nodes. The 0-based nodes and the constant values, in the order set.
pub(crate) fn point_values(case: &Case, name: &str) -> Result<Vec<(u32, f64)>, MagnetoError> {
    let mut out = Vec::new();
    for bc in case.bcs.iter().flatten() {
        if bc.get(name).is_none() {
            continue;
        }
        let Some(nodes) = elmer_solver::solver::target_nodes_of(&case.mesh, bc) else { continue };
        if bc.get(&format!("{name} condition")).is_some() {
            return Err(MagnetoError::unsupported(format!("'{name} Condition' on target nodes")));
        }
        if let Some(v) = const_real(bc, name)? {
            out.extend(nodes.into_iter().map(|i| (i, v)));
        }
    }
    Ok(out)
}

/// What `SetDirichletBoundaries` sets for `name` after the boundary
/// elements, in its order, at the nodes of the system: the body force
/// values, the target nodes and the single nodes.
pub(crate) fn nodal_values(case: &Case, lay: &AvLayout, name: &str) -> Result<Vec<(u32, f64)>, MagnetoError> {
    let in_system = |i: u32| lay.node_slot.get(i as usize).is_some_and(|&s| s != u32::MAX);
    let mut out = crate::avdirichlet::body_values(case, name)?;
    out.extend(point_values(case, name)?);
    out.extend(crate::avdirichlet::single_nodes(case, name, &in_system)?);
    out.retain(|&(i, _)| in_system(i));
    Ok(out)
}

/// [`solve_steady_ordered`] with [`SteadyInputs`]: one `DoSolve`.
pub fn solve_steady_ext(
    case: &Case,
    solver_id: usize,
    order: Option<&[u32]>,
    inputs: &SteadyInputs<'_>,
) -> Result<AvSolution, MagnetoError> {
    let material_mag = inputs.material_mag;
    let sp = case
        .solver(solver_id)
        .ok_or_else(|| MagnetoError::Input(format!("no Solver {solver_id}")))?;
    check_solver(case, sp, inputs.flux_density.is_some())?;
    if inputs.system_solve.is_none() && sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() == Some("block") {
        return Err(MagnetoError::unsupported("Linear System Solver = block"));
    }
    let set = |k: &str| sp.get(k).is_some_and(|v| *v != elmer_core::Value::Logical(false));
    if set(PRECOMPUTED[0]) && (inputs.source_term.is_none() || order.is_none()) {
        return Err(MagnetoError::unsupported("WhitneyAVSolver option 'precomputed source term' here"));
    }
    // Read only while the fixing potential is solved (`JFixSolve`).
    if set(PRECOMPUTED[1]) && jfix(case, sp) && inputs.jfix_pot.is_none() && inputs.fixing_term.is_none() {
        return Err(MagnetoError::unsupported("WhitneyAVSolver option 'precomputed fixing term' here"));
    }
    if case.mesh.dim != 3 {
        return Err(MagnetoError::Input("Solver requires 3D mesh!".into()));
    }
    let with_v = scalar_potential(case, sp);
    let var = elmer_core::normalize_key(sp.string("variable").unwrap_or("AV"));
    let var = var.split_whitespace().next().unwrap_or("av").to_string();

    let lay = AvLayout::build(case, solver_id, with_v)?;
    let (n, n_nodal) = (lay.n(), lay.n_nodal);
    let mut a = lay.matrix::<f64>();
    let mut rhs = vec![0.0; n];
    // `JfixPotentialSolver` phase 1 (WhitneyAVSolver.F90:634).
    let mut fix = if jfix(case, sp) && inputs.jfix_pot.is_none() { Some(crate::jfix::Jfix::setup(case, sp, &lay.active, case.mesh.nodes.len() + lay.edges.n, None)?) } else { None };

    // `SteadyGauge` (WhitneyAVSolver.F90:444, 520-529) on the nodal DOFs.
    let gauge = if sp.logical("use lagrange gauge") == Some(true) {
        let pc = const_real(sp, "lagrange gauge penalization coefficient")?;
        let pm = const_real(sp, "lagrange gauge penalization coefficient mass")?;
        Some(local::Gauge {
            coeff: const_real(sp, "lagrange gauge coefficient")?.unwrap_or(1.0),
            penalize: (pc.is_some() || pm.is_some()).then(|| (pc.unwrap_or(0.0), pm.unwrap_or(0.0))),
        })
    } else {
        None
    };
    if gauge.is_some() && !with_v {
        return Err(MagnetoError::unsupported("the Lagrange gauge without nodal DOFs"));
    }

    // Bulk assembly.
    for (k, &e) in lay.active.iter().enumerate() {
        let el = &case.mesh.bulk[e];
        let nn = el.nodes.len();
        let material = case
            .material(el.body)
            .ok_or_else(|| MagnetoError::Input(format!("body {} has no material", el.body)))?;
        // `HasReluctivityFunction` (WhitneyAVSolver.F90:887).
        let has_function = crate::reluct::has_function(material);
        // `HasHBCurve` (WhitneyAVSolver.F90:886).
        let hb = crate::material::hb_curve(material)?;
        let nu = if has_function || hb.is_some() { 0.0 } else { reluctivity(material, &case.constants)? };
        let sigma = conductivity(material)?;
        let mut load = [0.0; 7];
        let mut found_mag = false;
        let mut motion: Option<local::Motion> = None;
        let current = inputs.current_density.get(e).and_then(|c| c.as_ref());
        if let Some(bf) = case.body_force(el.body) {
            if current.is_some() {
                // Given at the nodes below.
            } else if let Some(j) = const_vector(bf, "current density")? {
                load[..3].copy_from_slice(&j);
            }
            if let Some(m) = const_vector(bf, "magnetization")? {
                load[3..6].copy_from_slice(&m);
                found_mag = true;
            }
            if let Some(v) = const_real(bf, "electric potential")? {
                load[6] = v;
            }
            // HasAngularVelocity / HasLorentzVelocity (WhitneyAVSolver.F90:
            // 2131-2135), constant over the element.
            let omega = const_vector(bf, "angular velocity")?;
            let lorentz = const_vector(bf, "lorentz velocity")?;
            if omega.is_some() || lorentz.is_some() {
                let at_nodes = |v: [f64; 3]| [vec![v[0]; nn], vec![v[1]; nn], vec![v[2]; nn]];
                motion = Some(local::Motion { omega: omega.map(at_nodes), lorentz: lorentz.map(at_nodes) });
            }
        }
        let mut loads = vec![load; nn];
        if let Some(j) = current {
            for (l, jv) in loads.iter_mut().zip(j) {
                l[..3].copy_from_slice(jv);
            }
        }
        // `IF(.NOT.FoundMagnetization) GetRealVector(Material, ...)`.
        if !found_mag {
            if let Some(Some(m)) = material_mag.get(e) {
                for (l, mv) in loads.iter_mut().zip(m) {
                    l[3..6].copy_from_slice(mv);
                }
            } else if let Some(m) = const_vector(material, "magnetization")? {
                for l in loads.iter_mut() {
                    l[3..6].copy_from_slice(&m);
                }
            }
        }
        let co = BulkCoeffs {
            nu: vec![nu; nn],
            sigma: vec![sigma; nn],
            load: loads,
        };
        let (xyz, gindex) = geometry(case, &el.nodes);
        let np = if with_v { nn } else { 0 };
        // `JFixPot(1:n) = JFixVar % Values(JFixVar % Perm(Element % NodeIndexes))`.
        let jfix_pot: Option<Vec<f64>> = inputs.jfix_pot.map(|(perm, v)| {
            el.nodes
                .iter()
                .map(|&i| match perm.get(i as usize) {
                    Some(&slot) if slot != u32::MAX => v[slot as usize],
                    _ => 0.0,
                })
                .collect()
        });
        let loc = if has_function || hb.is_some() || jfix_pot.is_some() || gauge.is_some() || motion.is_some() {
            // `GetScalarLocalSolution(Aloc)`.
            let aloc: Vec<f64> = match inputs.prev {
                Some(p) => lay.elem_dofs[k].iter().map(|&d| p[d as usize]).collect(),
                None => vec![0.0; lay.elem_dofs[k].len()],
            };
            let mut point = |t: usize, basis: &[f64], b: &[f64; 3]| -> Result<[[f64; 3]; 3], MagnetoError> {
                let f = inputs.relfun.ok_or_else(|| MagnetoError::Input("a Reluctivity Function without its evaluation".into()))?;
                f(e, t, basis, b)
            };
            let relfun: Option<&mut local::PointFunction<'_>> = if has_function { Some(&mut point) } else { None };
            let ext = local::ElemExtras { hb: hb.as_ref(), gauge, motion: motion.as_ref() };
            local::bulk_matrix_ext(el.code, &xyz, &gindex, np, &co, relfun, &aloc, inputs.newton_eps, jfix_pot.as_deref(), &ext)?
        } else {
            local::bulk_matrix(el.code, &xyz, &gindex, np, &co)?
        };
        glue(&mut a, &mut rhs, &lay.elem_dofs[k], &loc.stiff, &loc.force);
        if let Some(f) = fix.as_mut() {
            f.add_element(el.code, &el.nodes, &xyz, &gindex, &|b, d| local::sources(b, d, &co).1)?;
        }
    }

    // Phase 2 and `LocalFixMatrix`: the fixing potential's gradient on
    // the right-hand side (WhitneyAVSolver.F90:1020-1046).
    if let Some(f) = fix.as_mut() {
        // `JFixRhs = JfixRhs + Var % Values` of `g fix`
        // (WhitneyAVSolver.F90:1027-1031).
        if let Some((perm, values)) = inputs.fixing_term.filter(|_| set(PRECOMPUTED[1])) {
            f.add_precomputed(perm, values)?;
        }
        f.solve(case, None)?;
        for (k, &e) in lay.active.iter().enumerate() {
            let el = &case.mesh.bulk[e];
            let np = if with_v { el.nodes.len() } else { 0 };
            let dofs = &lay.elem_dofs[k];
            let (xyz, gindex) = geometry(case, &el.nodes);
            if let Some(force) = f.fix_force(el.code, &el.nodes, &xyz, &gindex, dofs.len() - np)? {
                for (i, v) in force.iter().enumerate() {
                    let r = dofs[np + i] as usize;
                    rhs[r] += v;
                }
            }
        }
    }

    // `Solver % Matrix % Rhs + Var % Values` of `g`, before the boundary
    // terms (WhitneyAVSolver.F90:1047-1051); `g` is in Elmer's slot order.
    if let (Some(g), Some(order)) = (inputs.source_term.filter(|_| set(PRECOMPUTED[0])), order) {
        if g.len() != n {
            return Err(MagnetoError::Input(format!("g has {} values, the system {n}", g.len())));
        }
        for (r, &o) in rhs.iter_mut().zip(order) {
            *r += g[o as usize];
        }
    }

    // Boundary terms (Robin type in H, current density, air gap).
    let is_active = |p: Option<usize>| p.is_some_and(|p| case.solver_active_in(solver_id, case.mesh.bulk[p].body));
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        if b.code / 100 == 1 {
            continue;
        }
        let h = const_vector(bc, "magnetic field strength")?;
        // The transfer coefficients have no effect in a steady state.
        let edge_mass = edge_mass_coefficient(bc)?;
        let jn = const_real(bc, "electric current density")?;
        let gap = const_real(bc, "air gap length")?;
        let any = h.is_some() || jn.is_some() || edge_mass != 0.0;
        if gap.is_none() && !any {
            continue;
        }
        if b.code / 100 == 2 {
            return Err(MagnetoError::unsupported("boundary conditions on line elements"));
        }
        if !is_active(b.parents[0]) && !is_active(b.parents[1]) {
            continue;
        }
        // `Mesh % Faces(k)`: the mesh face's node order.
        let fnodes = crate::layout::face_nodes(case, b);
        let eids = lay
            .edges
            .of_element(b.code, &fnodes)
            .ok_or_else(|| MagnetoError::Input("boundary element outside the active elements".into()))?;
        let nn = fnodes.len();
        let np = if with_v { nn } else { 0 };
        let (xyz, gindex) = geometry(case, &fnodes);
        let loc = if let Some(gap) = gap {
            let mu = const_real(bc, "air gap relative permeability")?.unwrap_or(1.0);
            local::air_gap_matrix(b.code, &xyz, &gindex, np, &vec![gap; nn], &vec![mu; nn])?
        } else {
            let h = h.unwrap_or([0.0; 3]);
            let co = BcCoeffs {
                transfer: vec![edge_mass; nn],
                load: vec![[h[0], h[1], h[2], jn.unwrap_or(0.0), 0.0]; nn],
            };
            local::bc_matrix(b.code, &xyz, &gindex, np, &co)?
        };
        glue(&mut a, &mut rhs, &lay.dofs_of(&fnodes, &eids), &loc.stiff, &loc.force);
    }

    // DefaultDirichletBCs: nodal `V` values and `V {e}` edge values.
    let mut fixed: Vec<Option<f64>> = vec![None; n];
    let edge_key = format!("{var} {{e}}");
    crate::avdirichlet::check_own(case, &var)?;
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        if bc.get(&format!("{var} condition")).is_some() {
            return Err(MagnetoError::unsupported(format!("'{var} Condition'")));
        }
        if with_v {
            if let Some(v) = const_real(bc, &var)? {
                for &i in &b.nodes {
                    let s = lay.node_slot[i as usize];
                    if s != u32::MAX {
                        fixed[s as usize] = Some(v);
                    }
                }
            }
        }
        if has_prefix(bc, &edge_key) {
            let mut zero = true;
            for (k, v) in bc.0.iter().filter(|(k, _)| k.starts_with(&edge_key)) {
                if !matches!(v, elmer_core::Value::Real { rows: 1, cols: 1, data } if data[0] == 0.0) {
                    zero = false;
                }
                if !zero && inputs.edge_values.is_none() {
                    return Err(MagnetoError::unsupported(format!("a nonzero edge Dirichlet value '{k}'")));
                }
            }
            if !is_active(b.parents[0]) && !is_active(b.parents[1]) {
                continue;
            }
            if !zero && b.code / 100 != 3 {
                return Err(MagnetoError::unsupported(format!("a nonzero '{edge_key}' on element type {}", b.code)));
            }
            if let Some(eids) = lay.edges.of_element(b.code, &b.nodes) {
                let pairs = crate::topology::edge_map(b.code / 100);
                for (e, &[i, j]) in eids.into_iter().zip(pairs) {
                    let v = if zero {
                        0.0
                    } else {
                        let key = (b.nodes[i].min(b.nodes[j]), b.nodes[i].max(b.nodes[j]));
                        *inputs
                            .edge_values
                            .and_then(|m| m.get(&key))
                            .ok_or_else(|| MagnetoError::Input(format!("no '{edge_key}' value of an edge")))?
                    };
                    fixed[n_nodal + e as usize] = Some(v);
                }
            }
        }
    }

    if with_v {
        for (i, v) in nodal_values(case, &lay, &var)? {
            fixed[lay.node_slot[i as usize] as usize] = Some(v);
        }
    }
    for s in crate::avdirichlet::released(case, &lay, solver_id, &var, &var) {
        fixed[s] = None;
    }

    if let Some(order) = order {
        a = crate::layout::permute_matrix(&a, order);
        rhs = crate::layout::to_order(&rhs, order);
        fixed = crate::layout::to_order(&fixed, order);
    }

    // `CALL DirichletAfromB()` (WhitneyAVSolver.F90:1276): it reads and sets
    // the system's rows at once, after DefaultDirichletBCs has enforced the
    // values above (EnforceDirichletConditions, DefUtils.F90:7137).
    let mode = elmer_solver::assembly::dirichlet_mode(sp)?;
    let mut flux_edges = None;
    if let Some(loads) = inputs.flux_density {
        let list: Vec<(u32, f64)> = fixed.iter().enumerate().filter_map(|(r, v)| v.map(|v| (r as u32, v))).collect();
        elmer_assembly::apply_dirichlet(&mut a, &mut rhs, &list, mode)?;
        // `Perm(nNodes + edge)`.
        let slot: Vec<usize> = (n_nodal..n).map(|i| order.map_or(i, |o| o[i] as usize)).collect();
        flux_edges = Some(crate::fluxbc::dirichlet_a_from_b(case, &lay, &slot, &edge_key, loads, &mut a, &mut rhs)?);
    }

    // ConstrainUnused: rows with a zero diagonal (e.g. the potential
    // outside conductors) become identity rows.
    let diag = a.diag.clone().expect("diagonal");
    for r in 0..n {
        if a.values[diag[r]] == 0.0 {
            a.values[a.row_ptr[r]..a.row_ptr[r + 1]].fill(0.0);
            a.values[diag[r]] = 1.0;
            rhs[r] = 0.0;
            fixed[r].get_or_insert(0.0);
        }
    }

    // EnforceDirichletConditions; done above already before DirichletAfromB.
    let list: Vec<(u32, f64)> = fixed
        .iter()
        .enumerate()
        .filter_map(|(r, v)| v.map(|v| (r as u32, v)))
        .collect();
    if flux_edges.is_none() {
        elmer_assembly::apply_dirichlet(&mut a, &mut rhs, &list, mode)?;
    }

    let mut x = match (inputs.prev, order) {
        (Some(p), Some(order)) => crate::layout::to_order(p, order),
        (Some(p), None) => p.to_vec(),
        (None, _) => vec![0.0; n],
    };
    // The initial guess is the variable as it stands: Elmer stores the
    // Dirichlet values in `A % Dvalues` only (DefUtils.F90:6878,
    // BoundaryConditionUtils.F90:163), not in the solution vector.
    match inputs.system_solve {
        Some(f) => {
            if order.is_none() {
                return Err(MagnetoError::unsupported("a block linear system without Elmer's DOF layout"));
            }
            f(&a, &rhs, &mut x)?;
        }
        None => solve_linear(sp, &mut a, &mut rhs, &mut x)?,
    }
    if let Some(order) = order {
        x = crate::layout::from_order(&x, order);
    }

    let edge_vals = &x[n_nodal..];
    let norm = if edge_vals.is_empty() {
        0.0
    } else {
        let s = edge_vals.iter().fold(0.0, |s, v| s + v * v);
        (s / edge_vals.len() as f64).sqrt()
    };
    Ok(AvSolution {
        n_nodal,
        n_edges: lay.edges.n,
        values: x,
        node_slot: lay.node_slot,
        edges: lay.edges,
        norm,
        jfix: fix.map(|f| (f.perm, f.values)),
        flux_edges,
    })
}

/// `SolveLinearSystem` (SolveCore.F90:1186) for a real system this crate
/// assembles itself: `elmer-solver`'s solve, so that the zero right-hand side
/// shortcut, the scaling, the solver choice and the Krylov methods' product
/// (`CRS_MatrixVectorMultiply`, CRSMatrix.F90:1648, rows unrolled by four)
/// are Elmer's.
pub fn solve_linear(sp: &ParamMap, a: &mut CsrMatrix<f64>, b: &mut [f64], x: &mut [f64]) -> Result<(), MagnetoError> {
    if sp.logical("linear system complex") == Some(true) {
        return Err(MagnetoError::unsupported("a complex linear system"));
    }
    let registry = elmer_solver::linsys::elmer_registry();
    elmer_solver::solve_given_matrix(&registry, &ParamMap::default(), sp, a, b, x, None, &NullLogger, &SerialComm)
        .map(|_| ())
        .map_err(MagnetoError::Solver)
}

#[cfg(test)]
mod point_tests {
    use super::*;
    use elmer_core::Value;

    #[test]
    fn target_nodes_give_point_values() {
        let real = |v: f64| Value::Real { data: vec![v], rows: 1, cols: 1 };
        let section = |kv: &[(&str, Value)]| {
            let mut p = ParamMap::new();
            for (k, v) in kv {
                p.insert(k, v.clone());
            }
            Some(p)
        };
        let mut case = Case {
            mesh: elmer_mesh::Mesh { nodes: vec![[0.0; 3]; 3], ..Default::default() },
            simulation: ParamMap::new(),
            constants: ParamMap::new(),
            bodies: Vec::new(),
            materials: Vec::new(),
            body_forces: Vec::new(),
            equations: Vec::new(),
            bcs: vec![
                section(&[("P", real(2.0))]),
                section(&[("Target Nodes", Value::Integer(vec![3, 1])), ("P", real(0.5))]),
                section(&[("Target Nodes", Value::Integer(vec![2]))]),
            ],
            solvers: Vec::new(),
            components: Vec::new(),
        };
        assert_eq!(point_values(&case, "p").unwrap(), vec![(2, 0.5), (0, 0.5)]);
        case.bcs[1].as_mut().unwrap().insert("P Condition", real(1.0));
        assert!(point_values(&case, "p").is_err());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Value;

    /// One CG step from zero with `b = 1` is `x = 8 / SUM(A b)`, so it
    /// shows how `A b` was summed: the first row gives 3 in four partial
    /// sums, as `CRS_MatrixVectorMultiply` adds it, and 0 left to right
    /// (`SUM(A b)` 10 and 7).
    #[test]
    fn solve_linear_sums_a_row_in_four_parts() {
        let n = 8usize;
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0, n], col_idx: vec![], values: vec![], diag: None };
        a.col_idx.extend(0..n as u32);
        a.values.extend([1e16, 1.0, 1.0, 1.0, -1e16, 0.0, 0.0, 0.0]);
        for i in 1..n {
            a.col_idx.push(i as u32);
            a.values.push(1.0);
            a.row_ptr.push(a.values.len());
        }
        a.diag = Some((0..n).map(|i| if i == 0 { 0 } else { n + i - 1 }).collect());
        let mut sp = ParamMap::default();
        sp.insert("linear system solver", Value::Str("Iterative".into()));
        sp.insert("linear system iterative method", Value::Str("CG".into()));
        sp.insert("linear system preconditioning", Value::Str("none".into()));
        sp.insert("linear system max iterations", Value::Integer(vec![1]));
        sp.insert("linear system convergence tolerance", Value::real(1.0e-30));
        sp.insert("linear system abort not converged", Value::Logical(false));
        sp.insert("linear system scaling", Value::Logical(false));
        let mut x = vec![0.0; n];
        solve_linear(&sp, &mut a, &mut vec![1.0; n], &mut x).unwrap();
        assert_eq!(x, vec![0.8; n]);
    }
}
