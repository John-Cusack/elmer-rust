//! `WhitneyAVHarmonicSolver`'s `DoSolve` (WhitneyAVHarmonicSolver.F90:400-790)
//! through the solver framework, for a model with coil `Component`s: the
//! elements are assembled with `DefaultUpdateEquations` into the
//! framework's `n:1 e:1` layout (each complex dof two interleaved rows),
//! so that the circuit matrix of `CircuitsAndDynamicsHarmonic`
//! (`slot.add_matrix`) is merged by `DefaultSolve` as Elmer's
//! `SolveWithLinearRestriction` does, the circuit preconditioner and the
//! Lagrange multiplier export included.
//!
//! `LocalMatrix` is [`crate::local::harmonic_bulk_matrix`] with the coil
//! terms ([`crate::local::CoilTerms`]): `ConstraintActive` from `Activate
//! Constraint` (off by default), no `<i omega C A, eta>` in a stranded
//! coil, the conductivity turned by `RotM` in a foil winding. Then
//! `DefaultDirichletBCs` (the `<re> {e}` / `<im> {e}` edge values on the
//! even / odd rows) and `ConstrainUnused` of the complex diagonal.
//!
//! Harmonic models without components keep the standalone solve of
//! [`crate::harmonic`].
//!
//! The boundary loop (:600-676) takes the skin condition
//! (`LocalMatrixSkinBC`, :1941-2047) of a BC that is a coil component's
//! `Master BCs` (`CircuitDrivenBC`).
//!
//! Refused: the other boundary terms (`LocalMatrixBC`, air gap, thin
//! sheet conditions) and a skin condition without a component, sources (`Current Density`, `Magnetization`,
//! `Electric Potential`, velocities) and with them `Fix Input Current
//! Density`, laminate stacks, H-B curves, complex or tensor material
//! values other than the conductivity, `Activate Constraint` (the
//! automatic electrode BC), the stranded `Homogenization Model`, nodal
//! Dirichlet values of the potential, nonlinear iterations, and the
//! options [`crate::steady::REFUSED_SOLVER_KEYS`] lists.

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{SolverCtx, SolverError};
use num_complex::Complex64;

use crate::case::has_prefix;
use crate::local::{self, BulkCoeffs, CoilTerms, HarmonicSources};
use crate::material::{const_real, reluctivity, PI};
use crate::steady::{inert, REFUSED_BC_PREFIXES, REFUSED_SOLVER_KEYS};

const CALLER: &str = "WhitneyAVHarmonicSolver";

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER} with coil components: {}", what.into()))
}

fn magneto(e: crate::error::MagnetoError) -> SolverError {
    e.into()
}

/// Whether the framework path takes the solve: a model with components.
pub fn applies(ctx: &SolverCtx<'_>) -> bool {
    !ctx.sim.model.components.is_empty()
}

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    for k in REFUSED_SOLVER_KEYS.iter().chain(&["h-b curve variable", "use lagrange gauge", "fix input current density"]) {
        match sp.get(k) {
            None | Some(elmer_core::Value::Logical(false)) => {}
            Some(v) if inert(k, v) => {}
            Some(_) => return Err(unsupported(format!("option '{k}'"))),
        }
    }
    let element = sp.string("element").map(|e| e.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase());
    if element.is_some_and(|e| e != "n:1 e:1") {
        return Err(unsupported("an explicit 'Element' definition"));
    }
    // `Linear System Complex` (set True by _Init0 unless given) only picks
    // the real or the complex iteration, scaling and preconditioner of the
    // same interleaved system.
    if sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() != Some("iterative") {
        // A direct solve defaults to the tree gauge (:679).
        return Err(unsupported("a non-iterative linear solver"));
    }
    if sp.integer("nonlinear system max iterations").unwrap_or(1) > 1 {
        return Err(unsupported("nonlinear iterations"));
    }
    let model = &ctx.sim.model;
    for bf in &model.body_forces {
        for k in ["current density", "magnetization", "electric potential", "angular velocity", "lorentz velocity"] {
            if has_prefix(bf, k) {
                return Err(unsupported(format!("body force '{k}'")));
            }
        }
    }
    for m in &model.materials {
        for k in ["magnetization", "h-b curve", "reluctivity function", "laminate stack model", "electric permittivity"] {
            if has_prefix(m, k) {
                return Err(unsupported(format!("material '{k}'")));
            }
        }
        if m.0.keys().any(|k| k.ends_with(" im") || k.contains(" im ")) {
            return Err(unsupported("complex material values"));
        }
    }
    let (re, im) = crate::harmonic::components(sp).map_err(magneto)?;
    for bc in &model.boundary_conditions {
        for k in REFUSED_BC_PREFIXES.iter().chain(&[
            "magnetic field strength",
            "electric current density",
            "electric flux",
            "electric transfer coefficient",
            "magnetic transfer coefficient",
            "air gap length",
            "thin sheet thickness",
        ]) {
            if crate::harmonic::UNREAD_BCS.contains(k) {
                continue;
            }
            if has_prefix(bc, k) {
                return Err(unsupported(format!("boundary condition '{k}'")));
            }
        }
        for name in [&re, &im] {
            if bc.get(name).is_some() || bc.get(&format!("{name} condition")).is_some() {
                return Err(unsupported(format!("a nodal Dirichlet value '{name}'")));
            }
        }
    }
    let passive = format!("{} passive", crate::harmonic::base_name(sp));
    if model.body_forces.iter().any(|bf| bf.get(&passive).is_some()) {
        return Err(unsupported(format!("body force '{passive}'")));
    }
    for name in [&re, &im] {
        let path = crate::avdirichlet::Path::Framework;
        if let Some(k) = crate::avdirichlet::refused(model.boundary_conditions.iter(), model.body_forces.iter(), name, path) {
            return Err(unsupported(k));
        }
    }
    for cp in &model.components {
        let ct = cp.string("coil type").map(elmer_core::normalize_key).unwrap_or_default();
        if cp.logical("activate constraint") == Some(true) {
            return Err(unsupported("'Activate Constraint' (the automatic electrode BC)"));
        }
        if ct == "stranded" && cp.logical("homogenization model") == Some(true) {
            return Err(unsupported("the stranded Homogenization Model"));
        }
    }
    Ok(())
}

/// `GetAngularFrequency(UElement=Element)` (`ListGetAngularFrequency`,
/// Lists.F90:10543): `Frequency` (times 2 pi) or `Angular Frequency` of
/// the body's equation, its material, the simulation, the solver.
pub(crate) fn angular_frequency(ctx: &SolverCtx<'_>, e: ElemId) -> Result<f64, SolverError> {
    let bp = ctx.body_params(e);
    let lists = [
        bp.as_ref().and_then(|b| b.equation),
        bp.as_ref().and_then(|b| b.material),
        Some(ctx.simulation_params()),
        Some(ctx.params()),
    ];
    for p in lists.into_iter().flatten() {
        if let Some(f) = const_real(p, "frequency").map_err(magneto)? {
            return Ok(2.0 * PI * f);
        }
        if let Some(w) = const_real(p, "angular frequency").map_err(magneto)? {
            return Ok(w);
        }
    }
    Err(SolverError::fatal(CALLER, "Harmonic solution requires frequency!"))
}

/// `GetAngularFrequency(Found=Found)` at the start of the solver (:329),
/// without an element: the simulation's, else the solver's; `None` when
/// neither has one.
fn angular_frequency_solver(ctx: &SolverCtx<'_>) -> Result<Option<f64>, SolverError> {
    for p in [ctx.simulation_params(), ctx.params()] {
        if let Some(f) = const_real(p, "frequency").map_err(magneto)? {
            return Ok(Some(2.0 * PI * f));
        }
        if let Some(w) = const_real(p, "angular frequency").map_err(magneto)? {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

/// `AEPS = 10 * EPSILON(1.0_dp)`.
const AEPS: f64 = 10.0 * f64::EPSILON;

/// The skin condition of the boundary loop (:600-676): each boundary
/// element whose BC has a `Layer Electric Conductivity` above `AEPS`
/// (`ANY(ABS(SkinCond) > AEPS)`) is replaced by its mesh face
/// (`GetBoundaryFaceIndex`, the face's node and edge order), and
/// `LocalMatrixSkinBC` (:1941-2047) adds `i omega/Z_s <W_i, W_j>` over the
/// face's edges, `1/Z_s = cond delta / (1+i)`, `delta = sqrt(2 / (cond
/// omega mu))`, `mu = 4 pi 1e-7 Layer Relative Permeability` (default 1),
/// with `GaussPoints(Face, EdgeBasis=.TRUE.)` and `ElementInfo`'s edge
/// basis (`GetEdgeBasis`) on the face. Refused: a BC without a `Component` (its `1/Z_s <grad V, v>`
/// and `<grad V, grad V'>` terms), and skin BCs on other than 3D faces.
fn skin_boundaries(ctx: &mut SolverCtx<'_>, omega: f64) -> Result<(), SolverError> {
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mu_vacuum = 4.0 * PI * 1.0e-7;
    let mut bslots = Vec::new();
    let mut local = LocalSystem::zeros(0);
    let zero = Complex64::new(0.0, 0.0);
    for b in boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        let el = ctx.mesh.element(b);
        let code = el.etype.0;
        match code / 100 {
            1 => continue,
            3 | 4 => {}
            _ => {
                if bc.get("layer electric conductivity").is_some() {
                    return Err(unsupported(format!("a skin boundary condition on element type {code}")));
                }
                continue;
            }
        }
        // SkinCond = GetConstReal(BC, 'Layer Electric Conductivity').
        let cond = ctx.creal(bc, "layer electric conductivity")?.unwrap_or(0.0);
        if cond.abs() <= AEPS {
            continue;
        }
        let mu_r = ctx.creal(bc, "layer relative permeability")?.unwrap_or(1.0);
        // CircuitDrivenBC: the BC has a `Component`.
        if bc.integer("component").is_none() {
            return Err(unsupported("a skin boundary condition without a circuit Component (its grad V terms)"));
        }
        let d = ctx.solver_dofs().ok_or_else(|| SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"))?;
        // ActiveBoundaryElement: every dof in the solver.
        let Some((fnodes, slots)) = face_dofs(d, ctx.mesh.element(b).nodes, b, &mut bslots)? else { continue };
        let nn = fnodes.len();
        let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = fnodes.iter().map(|&k| k as i64 + 1).collect();
        let nd = slots.len();
        // np = n * MAXVAL(Solver % Def_Dofs(family, :, 1)), one nodal dof.
        let np = nn;
        let rule = local::edge_rule(code).map_err(magneto)?;
        let mut status = elmer_fe::metric::MetricStatus::default();
        let mut damp = vec![zero; nd * nd];
        for t in 0..rule.len() {
            let pt = local::eval_point(code, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status).map_err(magneto)?;
            let (mut c, mut m) = (0.0, 0.0);
            for &bk in &pt.basis[..nn] {
                c += bk * cond;
            }
            for &bk in &pt.basis[..nn] {
                m += bk * mu_r;
            }
            let mu = mu_vacuum * m;
            let delta = (2.0 / (c * omega * mu)).sqrt();
            let inv_zs = crate::circuits::cdiv(Complex64::new(c * delta, 0.0), Complex64::new(1.0, 1.0));
            for i in 0..nd - np {
                for j in 0..nd - np {
                    let v = inv_zs * local::dot(&pt.w[i], &pt.w[j]) * pt.det_j * rule.s[t];
                    damp[(i + np) * nd + j + np] += v;
                }
            }
        }
        // STIFF = -omega^2 MASS + i Omega DAMP + STIFF, MASS = STIFF = 0.
        let iw = Complex64::new(0.0, omega);
        let stiff: Vec<Complex64> = damp.iter().map(|&x| iw * x).collect();
        let force = vec![zero; nd];
        crate::mgdyn2d::interleave(&stiff, &force, nd, &mut local);
        ctx.update_global_equations(&local, &slots)?;
    }
    Ok(())
}

/// A mesh face's nodes and its dof slots.
pub(crate) type FaceDofs = (Vec<u32>, Vec<u32>);

/// `GetBoundaryFaceIndex` of boundary element `b` and `GetElementDOFs` of
/// that mesh face in layout `d`: the face's nodes (`Mesh % Faces` order)
/// and its dof slots, the nodes' then the edges' (`Face % EdgeIndexes`);
/// `None` when a dof is outside the layout (`ActiveBoundaryElement`).
/// Refused: other than one dof per node and per edge.
pub(crate) fn face_dofs(
    d: &dyn elmer_solver::SolverDofs,
    nodes: &[u32],
    b: ElemId,
    bslots: &mut Vec<u32>,
) -> Result<Option<FaceDofs>, SolverError> {
    let (fnodes, fedges) = d.boundary_face(b).ok_or_else(|| SolverError::fatal(CALLER, "a boundary element without a mesh face"))?;
    let bedges = d.element_edges(b).ok_or_else(|| SolverError::fatal(CALLER, "a boundary element without edges"))?;
    d.element_slots(b, bslots);
    if bslots.contains(&NO_DOF) {
        return Ok(None);
    }
    let nn = nodes.len();
    if bslots.len() != nn + bedges.len() || fnodes.len() != nn || fedges.len() != bedges.len() {
        return Err(unsupported("a boundary face whose dofs are not its nodes and edges"));
    }
    let mut slots = Vec::with_capacity(bslots.len());
    for n in &fnodes {
        let k = nodes.iter().position(|m| m == n).ok_or_else(|| SolverError::fatal(CALLER, "a mesh face that is not its boundary element"))?;
        slots.push(bslots[k]);
    }
    for g in &fedges {
        let k = bedges.iter().position(|(h, _)| h == g).ok_or_else(|| SolverError::fatal(CALLER, "a mesh face that is not its boundary element"))?;
        slots.push(bslots[nn + k]);
    }
    Ok(Some((fnodes, slots)))
}

/// `(CoilType, ConstraintActive, RotM)` of a component's element.
pub(crate) type ElementCoil = (String, bool, Option<Vec<[[f64; 3]; 3]>>);

/// The coil of an element (:472-499).
pub(crate) fn element_coil(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<ElementCoil>, SolverError> {
    let Some(cp) = crate::circuits::component_params(ctx, e)? else { return Ok(None) };
    let constraint = cp.logical("activate constraint").unwrap_or(false);
    let Some(ct) = cp.string("coil type").map(elmer_core::normalize_key) else {
        return Ok(Some((String::new(), constraint, None)));
    };
    let rotm = match ct.as_str() {
        "stranded" | "massive" => None,
        "foil winding" => Some(crate::wsolve::element_rotm(ctx, e, cp)?),
        _ => return Err(SolverError::fatal(CALLER, "Non existent Coil Type Chosen!")),
    };
    Ok(Some((ct, constraint, rotm)))
}

/// One `DoSolve`.
pub fn solve(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let sp = ctx.params().clone();
    check(ctx, &sp)?;
    if ctx.mesh.dim() != 3 {
        return Err(SolverError::fatal(CALLER, "Solver requires 3D mesh!"));
    }
    if ctx.solver_dofs().is_none() {
        return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
    }
    let (name_re, name_im) = crate::harmonic::components(&sp).map_err(magneto)?;
    // AddComponentsToBodyLists ran in the circuit solver; GetComponentParams
    // reads the bodies' `Component`.
    crate::circuits::add_components_to_body_lists(ctx)?;
    let constants = ctx.sim.model.constants.clone();
    let nbulk = ctx.mesh.n_bulk();
    let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
    let mut slots = Vec::new();
    let mut local = LocalSystem::zeros(0);
    // `Omega` of the last bulk element (:553) is what the boundary loop
    // uses; before it, the solver's (:329).
    let mut omega_last = angular_frequency_solver(ctx)?.unwrap_or(0.0);
    ctx.default_initialize()?;
    for &e in &active {
        ctx.element_slots(e, &mut slots);
        if slots.contains(&NO_DOF) {
            return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
        }
        let el = ctx.mesh.element(e);
        let code = el.etype.0;
        let nn = el.nodes.len();
        let ne = crate::topology::edge_map(code / 100).len();
        if slots.len() != nn + ne {
            return Err(unsupported(format!("an element of {} DOFs, not n:1 e:1", slots.len())));
        }
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
        let material = ctx
            .body_params(e)
            .and_then(|b| b.material)
            .ok_or_else(|| SolverError::fatal(CALLER, "an element without a material"))?;
        let nu = reluctivity(material, &constants).map_err(magneto)?;
        let coil = element_coil(ctx, e)?;
        let coil_type = coil.as_ref().map(|c| c.0.as_str()).filter(|t| !t.is_empty());
        let sigma = crate::wsolve::conductivity_tensor(ctx, e, false, coil_type)?;
        let omega = angular_frequency(ctx, e)?;
        omega_last = omega;
        let co = BulkCoeffs { nu: vec![nu; nn], sigma, load: vec![[0.0; 7]; nn] };
        let src = HarmonicSources {
            coil: coil.as_ref().map(|(ct, constraint, rotm)| CoilTerms {
                constraint_active: *constraint,
                stranded: ct == "stranded",
                rotm: rotm.as_deref(),
            }),
            ..Default::default()
        };
        let h = local::harmonic_bulk_matrix(code, &xyz, &gindex, nn, &co, None, &src).map_err(magneto)?;
        // STIFF = -omega^2 MASS + i omega DAMP + STIFF, MASS = 0.
        let stiff: Vec<Complex64> = h
            .loc
            .stiff
            .iter()
            .zip(&h.damp)
            .zip(&h.stiff_im)
            .map(|((&k, &d), &ki)| Complex64::new(k, omega * d + ki))
            .collect();
        let force: Vec<Complex64> = h.loc.force.iter().zip(&h.force_im).map(|(&f, &fi)| Complex64::new(f, fi)).collect();
        crate::mgdyn2d::interleave(&stiff, &force, slots.len(), &mut local);
        ctx.default_update(&local, e)?;
    }
    ctx.default_finish_bulk_assembly()?;
    // The boundary loop: the skin condition; `LocalMatrixBC` of the other
    // BCs adds nothing without its keywords (refused above).
    skin_boundaries(ctx, omega_last)?;
    ctx.default_finish_boundary_assembly()?;
    // DefaultDirichletBCs: `<re> {e}` on the even rows, `<im> {e}` on the
    // odd ones.
    let mut fixed: Vec<(u32, f64)> = Vec::new();
    for (k, name) in [(0, &name_re), (1, &name_im)] {
        let var = elmer_core::normalize_key(name);
        let f = crate::piola::edge_dirichlet(ctx, &var, 0, &|p| ctx.mesh.element(p).nodes.len())?;
        fixed.extend(f.into_iter().map(|(s, v)| (2 * s + k, v)));
    }
    ctx.default_dirichlet_after(&fixed)?;
    constrain_unused(ctx)?;
    ctx.default_solve()?;
    Ok(())
}

/// `ConstrainUnused` (:795-840): a dof whose complex diagonal
/// `(A(2j-1,2j-1), -A(2j-1,2j))` is zero gets identity rows, zero
/// right-hand sides and `ConstrainedDOF`.
fn constrain_unused(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let mut dd = {
        let a = &ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?.matrix;
        let diag = a.diag.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "matrix without a diagonal"))?;
        let mut dd = vec![0.0; a.nrows];
        for r in (0..a.nrows).step_by(2) {
            let d = diag[r];
            dd[r] = a.values[d];
            dd[r + 1] = if d + 1 < a.row_ptr[r + 1] { -a.values[d + 1] } else { 0.0 };
        }
        dd
    };
    // `ParallelSumVector(A, dDiag)` (WhitneyAVHarmonicSolver.F90:814): a
    // node in a conductor on another partition only stays free here.
    if ctx.comm.size() > 1 {
        let mv = ctx.sim.backends.matvec.as_deref().ok_or_else(|| SolverError::NotWired("ParallelSumVector".into()))?;
        let a = &ctx.system().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?.matrix;
        mv.sum_shared(a, &mut dd)?;
    }
    let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
    let a = &mut sys.matrix;
    let diag = a.diag.clone().ok_or_else(|| SolverError::fatal(CALLER, "matrix without a diagonal"))?;
    let mut rows = Vec::new();
    for r in (0..a.nrows).step_by(2) {
        if Complex64::new(dd[r], dd[r + 1]).norm() == 0.0 {
            for k in [r, r + 1] {
                a.values[a.row_ptr[k]..a.row_ptr[k + 1]].fill(0.0);
                a.values[diag[k]] = 1.0;
                sys.rhs[k] = 0.0;
                rows.push(k as u32);
            }
        }
    }
    ctx.mark_constrained(&rows);
    Ok(())
}
