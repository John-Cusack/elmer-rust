//! The `elmer-solver` [`Solver`] adapter: `Procedure = "MagnetoDynamics"
//! "WhitneyAVSolver"` and `"MagnetoDynamics" "WhitneyAVHarmonicSolver"`.
//!
//! The simulation creates the primary variable over the nodes; Elmer's
//! edge solver has a `Perm` over nodes and edges (`Element = "n:1 e:1"`),
//! so the adapter replaces the variable's perm and values with the
//! layout of [`AvLayout`](crate::layout::AvLayout) after each solve: perm
//! entries `0..n_nodes` are the nodal slots, entry `n_nodes + e` is edge
//! `e`'s slot. The steady solver then sets `Norm Permutation = nNodes+1`
//! as `WhitneyAVSolver` does, and the change is computed by
//! `elmer-solver` (`ComputeChange`).

use std::sync::Arc;

use elmer_core::{ElemId, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::case::Case;
use crate::error::MagnetoError;

/// The steady solver's `(library, entry)`.
pub const STEADY: (&str, &str) = ("MagnetoDynamics", "WhitneyAVSolver");
/// The time-harmonic solver's `(library, entry)`.
pub const HARMONIC: (&str, &str) = ("MagnetoDynamics", "WhitneyAVHarmonicSolver");

/// `MagnetoDynamicsCalcFields`' `(library, entry)`.
pub const CALC_FIELDS: (&str, &str) = ("MagnetoDynamics", "MagnetoDynamicsCalcFields");

/// Registers the procedures of this crate.
pub fn register(registry: &mut SolverRegistry) {
    registry.register(STEADY.0, STEADY.1, steady_factory);
    registry.register(HARMONIC.0, HARMONIC.1, harmonic_factory);
    registry.register(CALC_FIELDS.0, CALC_FIELDS.1, calc_fields_factory);
    crate::mgdyn2d::register(registry);
    crate::bsolver::register(registry);
    crate::fourierloss::register(registry);
    crate::circuits::register(registry);
    crate::direction::register(registry);
    crate::coordinate_transform::register(registry);
    crate::wsolve::register(registry);
    crate::mgdyn2d_steady::register(registry);
    crate::statmag::register(registry);
    crate::emwave::register(registry);
    crate::emport::register(registry);
    crate::helmholtz_bem::register(registry);
    crate::poisson_bem::register(registry);
    crate::vectorhelmholtz::register(registry);
    crate::vhnodal::register(registry);
    crate::dcrcomplex::register(registry);
    crate::amsprec::register(registry);
    crate::helmproj::register(registry);
}

pub fn calc_fields_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(CalcFields))
}

/// Whether `params` runs `WhitneyAVSolver` (`Some(false)`) or
/// `WhitneyAVHarmonicSolver` (`Some(true)`).
pub fn whitney_kind(params: &ParamMap) -> Option<bool> {
    let (lib, entry) = elmer_solver::solver::procedure_of(params)?;
    if !lib.eq_ignore_ascii_case(STEADY.0) {
        return None;
    }
    if entry.eq_ignore_ascii_case(HARMONIC.1) {
        Some(true)
    } else if entry.eq_ignore_ascii_case(STEADY.1) {
        Some(false)
    } else {
        None
    }
}

/// The `Element` of `WhitneyAVSolver_Init0` / `WhitneyAVHarmonicSolver_Init0`
/// for the lowest-order (non-Piola) Whitney basis when the section gives
/// none: `n:1 e:1`, or `n:0 e:1` in steady state without `Static
/// Conductivity` (explicit, else set by a velocity body force or an
/// `Electric Current Density` BC). With `Use Piola Transform` or
/// `Quadratic Approximation` (steady state, no Lagrange gauge) the Piola
/// one of [`crate::piola::init_element`]. Sections with the options that pick
/// other bases are left alone (the solvers refuse them).
pub fn whitney_init_section(params: &mut ParamMap, body_forces: &[ParamMap], bcs: &[ParamMap], transient: bool) {
    let Some(harmonic) = whitney_kind(params) else { return };
    // `ListAddLogical('Hcurl Basis', .TRUE.)`, which the mortar projectors
    // read (`DoEdges`).
    params.insert("Hcurl Basis", Value::Logical(true));
    // `ListAddLogical('Use Global Mass Matrix', .TRUE.)`: only a transient
    // run assembles the mass.
    if !harmonic && transient {
        params.insert("Use Global Mass Matrix", Value::Logical(true));
    }
    // `ListAddNewString(SolverParams, 'Variable', 'AV')`, or the complex one
    // (WhitneyAVHarmonicSolver.F90:77-82).
    if params.get("variable").is_none() {
        let v = if harmonic { "AV[AV re:1 AV im:1]" } else { "AV" };
        params.insert("Variable", Value::Str(v.into()));
    }
    if !harmonic {
        crate::amsprec::whitney_init(params);
    }
    if params.get("element").is_some() {
        return;
    }
    // With the solver's own `Element` (WhitneyAVSolver.F90:158-160).
    if !harmonic && params.string("linear system solver").map(elmer_core::normalize_key).as_deref() == Some("block") {
        params.insert("Optimize Bandwidth", Value::Logical(false));
    }
    let prefix = |s: &ParamMap, p: &str| s.0.keys().any(|k| k.starts_with(p));
    let static_cond = params.logical("static conductivity").unwrap_or_else(|| {
        body_forces.iter().any(|b| prefix(b, "angular velocity") || prefix(b, "lorentz velocity"))
            || bcs.iter().any(|b| prefix(b, "electric current density"))
    });
    let on = |k: &str| params.logical(k) == Some(true);
    if on("use tree gauge") || on("second kind basis") {
        return;
    }
    if on("use piola transform") || on("quadratic approximation") {
        if !harmonic && !on("use lagrange gauge") {
            let e = crate::piola::init_element(static_cond || transient, on("quadratic approximation"));
            params.insert("Element", Value::Str(e.into()));
        }
        return;
    }
    // `b_Gauge`, `b_StaticCond` or `b_Transient` give `n:1 e:1`
    // (WhitneyAVSolver.F90:120-140).
    let e = if harmonic || static_cond || transient || on("use lagrange gauge") { "n:1 e:1" } else { "n:0 e:1" };
    params.insert("Element", Value::Str(e.into()));
}

pub fn steady_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(WhitneyAv { harmonic: false, kept: None, lumped: Default::default() }))
}

pub fn harmonic_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(WhitneyAv { harmonic: true, kept: None, lumped: Default::default() }))
}

impl From<MagnetoError> for SolverError {
    fn from(e: MagnetoError) -> Self {
        match e {
            MagnetoError::Unsupported(m) => SolverError::Unsupported(m),
            MagnetoError::Input(m) => SolverError::fatal("WhitneyAVSolver", m),
            MagnetoError::Solver(e) => e,
            MagnetoError::Linalg(e) => SolverError::Linalg(e),
        }
    }
}

/// Layout slot -> Elmer slot: each active element's `AvLayout` DOFs (nodal
/// V, then its edges) against `GetElementDOFs` of the framework layout.
fn elmer_order(case: &Case, id: usize, harmonic: bool, d: &dyn elmer_solver::SolverDofs) -> Result<Vec<u32>, SolverError> {
    let sp = case.solver(id).ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "no solver section"))?;
    let with_v = harmonic || crate::steady::scalar_potential(case, sp);
    let lay = crate::layout::AvLayout::build(case, id, with_v)?;
    let refuse = |what: &str| SolverError::Unsupported(format!("WhitneyAVSolver: Elmer's DOF layout {what}"));
    if d.perm().n_slots != lay.n() {
        return Err(refuse("has another number of DOFs"));
    }
    let mut order = vec![u32::MAX; lay.n()];
    let mut slots = Vec::new();
    for (k, &e) in lay.active.iter().enumerate() {
        d.element_slots(ElemId(e as u32), &mut slots);
        let own = &lay.elem_dofs[k];
        if slots.len() != own.len() {
            return Err(refuse("has another element DOF count"));
        }
        for (&a, &f) in own.iter().zip(&slots) {
            if f == NO_DOF {
                return Err(refuse("lacks an element DOF"));
            }
            let o = &mut order[a as usize];
            if *o == u32::MAX {
                *o = f;
            } else if *o != f {
                return Err(refuse("numbers the element DOFs differently"));
            }
        }
    }
    if order.contains(&u32::MAX) {
        return Err(refuse("leaves a DOF unnumbered"));
    }
    Ok(order)
}

pub struct WhitneyAv {
    harmonic: bool,
    /// The system kept by `Constant System`.
    kept: Option<crate::piola::ConstantSystem>,
    lumped: crate::lumped3d::SteadyLumped,
}

impl Case {
    /// The case a solver context describes: bulk elements carry their body
    /// id and boundary elements their boundary condition id, mapped from
    /// the mesh tags through `Target Bodies` / `Target Boundaries` as
    /// `elmer-solver` does.
    pub fn from_view(mesh: &dyn MeshView, model: &elmer_solver::Model) -> Self {
        let n_bulk = mesh.n_bulk();
        let bulk = (0..n_bulk)
            .map(|e| {
                let r = mesh.element(ElemId(e as u32));
                elmer_mesh::Elem {
                    code: r.etype.0,
                    body: model.body_of_tag(r.tag).map_or(0, |b| b as i32),
                    nodes: r.nodes.to_vec(),
                    tag: r.tag,
                    edges: Vec::new(),
                }
            })
            .collect();
        let boundary = (n_bulk..n_bulk + mesh.n_boundary())
            .map(|e| {
                let r = mesh.element(ElemId(e as u32));
                elmer_mesh::BoundElem {
                    code: r.etype.0,
                    constraint: model.bc_of_tag(r.tag).map_or(0, |b| b as i32),
                    parents: r.parents.map(|p| p.map(|p| p.0 as usize).filter(|&p| p < n_bulk)),
                    nodes: r.nodes.to_vec(),
                    tag: r.tag,
                    edges: Vec::new(),
                }
            })
            .collect();
        let m = elmer_mesh::Mesh {
            dim: mesh.dim(),
            max_dim: mesh.dim(),
            nodes: (0..mesh.n_nodes() as u32).map(|i| mesh.coord(i)).collect(),
            node_tags: (1..=mesh.n_nodes() as i32).collect(),
            bulk,
            boundary,
            edges: None,
        };
        let some = |v: &[ParamMap]| v.iter().cloned().map(Some).collect();
        Self {
            mesh: m,
            simulation: model.simulation.clone(),
            constants: model.constants.clone(),
            bodies: some(&model.bodies),
            materials: some(&model.materials),
            body_forces: some(&model.body_forces),
            equations: some(&model.equations),
            bcs: some(&model.boundary_conditions),
            solvers: some(&model.solvers),
            components: Vec::new(),
        }
    }
}

impl Solver for WhitneyAv {
    /// `InitCond`'s `<var> {e}` initial conditions of the Piola basis and of
    /// a transient run.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if !self.harmonic && (crate::piola::is_piola(ctx.params()) || ctx.sim.is_transient()) {
            crate::piola::edge_initial_conditions(ctx)?;
        }
        Ok(())
    }

    /// `DefaultStart`, the nonlinear loop, `CalculateLumpedParameters` /
    /// `CalculateLumped`, `DefaultFinish` (WhitneyAVSolver.F90:685, 713, 725;
    /// WhitneyAVHarmonicSolver.F90:387, 401, 403).
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        // WhitneyAVSolver.F90:1291 (the harmonic solver has no line search).
        if !self.harmonic && elmer_solver::linesearch_requested(ctx.params()) {
            return Err(SolverError::Unsupported("WhitneyAVSolver: Nonlinear System Linesearch".into()));
        }
        ctx.default_start()?;
        self.iterate(ctx, transient)?;
        if self.harmonic {
            crate::lumped3d::harmonic(ctx)?;
        } else {
            crate::lumped3d::steady(ctx, &mut self.lumped, dt)?;
        }
        ctx.default_finish()
    }
}

impl WhitneyAv {
    fn iterate(&mut self, ctx: &mut SolverCtx<'_>, transient: bool) -> Result<(), SolverError> {
        // Coil components: the framework-assembled DoSolve, which takes the
        // circuit matrix.
        if self.harmonic && crate::avharmonic::applies(ctx) {
            return crate::avharmonic::solve(ctx);
        }
        elmer_solver::edge_style::check_edge_style(ctx.params(), false, "WhitneyAVSolver")?;
        if !self.harmonic && crate::piola::is_piola(ctx.params()) {
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        // The transient non-Piola solver: the framework-assembled DoSolve
        // of [`crate::piola`] on the lowest-order Whitney basis.
        if transient && !self.harmonic {
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        // `auxiliary space solver`: DefaultSolve runs the `Prec Solvers`
        // inside the Krylov method (SlavePrec), their matrices assembled
        // along with the framework's bulk loop.
        let aux = |s: &str| elmer_core::normalize_key(s) == "auxiliary space solver";
        if !self.harmonic && ctx.params().string("linear system preconditioning").is_some_and(aux) {
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        // `Apply Conforming BCs`: the conformed layout (mapped edge dofs
        // share their partner's slot) is assembled by the framework too,
        // DefaultUpdateEquations applying the flips. So is `Apply Mortar
        // BCs`, whose constraints the framework's SolveWithLinearRestriction
        // adds to the assembled system.
        let framework_bcs = ["apply conforming bcs", "apply mortar bcs"];
        if !self.harmonic && framework_bcs.iter().any(|k| ctx.params().logical(k) == Some(true)) {
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        // `Apply Mortar BCs`: the `Mortar BC` projectors are the framework's
        // linear constraints (DefaultSolve -> SolveWithLinearRestriction),
        // so the steady solve is the framework-assembled one too.
        if !self.harmonic && ctx.params().logical("apply mortar bcs") == Some(true) {
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        // A partitioned run: Elmer's DefaultSolve is a distributed solve, so
        // the steady solve is the framework-assembled one too. The own
        // assemblies below solve serially, each rank its partition alone.
        if ctx.comm.size() > 1 {
            if self.harmonic {
                return Err(SolverError::Unsupported(
                    "WhitneyAVHarmonicSolver without coil components in parallel (its own assembly is solved serially)".into(),
                ));
            }
            return crate::piola::solve(ctx, transient, &mut self.kept);
        }
        if !self.harmonic {
            // `<var> Passive`: the framework leaves the passive elements out
            // and keeps their DOFs' values.
            let var = ctx.variable_name().unwrap_or("AV").to_ascii_lowercase();
            let passive = format!("{var} passive");
            if ctx.sim.model.body_forces.iter().any(|bf| bf.get(&passive).is_some()) {
                return crate::piola::solve(ctx, transient, &mut self.kept);
            }
            // What DefaultInitialize and DefaultSolve do besides the solve.
            if let Some(k) = default_solve_keyword(ctx.params()) {
                if ctx.block_mode() || ctx.block_linear_solver() {
                    return Err(SolverError::Unsupported(format!("WhitneyAVSolver: '{k}' with a block linear system")));
                }
                return crate::piola::solve(ctx, transient, &mut self.kept);
            }
            // The coil terms of DoSolve (WhitneyAVSolver.F90:897-916). A
            // Component without a coil adds nothing.
            if ctx.sim.model.components.iter().any(|c| c.get("coil type").is_some()) {
                return Err(SolverError::Unsupported("WhitneyAVSolver: a Component with 'Coil Type' in steady state".into()));
            }
        }
        let case = Case::from_view(ctx.mesh, &ctx.sim.model);
        let id = ctx.solver_id();
        // With `Element = n:1 e:1` (or `n:0 e:1`) from elmer-run, the
        // framework holds Elmer's Perm of the solver (InitialPermutation +
        // OptimizeBandwidth over nodes and mesh edges): the system is solved
        // and stored in that slot order.
        let order = match ctx.solver_dofs() {
            Some(d) => Some(elmer_order(&case, id, self.harmonic, d)?),
            None => None,
        };
        let block_mode = ctx.block_mode();
        if !self.harmonic && ctx.block_linear_solver() {
            add_block_variables(ctx)?;
        }
        if self.harmonic {
            if block_mode {
                return Err(SolverError::Unsupported("Linear System Block Mode of the harmonic WhitneyAVSolver".into()));
            }
            return solve_harmonic(ctx, &case, order.as_deref());
        }
        let mag = material_magnetization(ctx)?;
        let current = body_force_current(ctx)?;
        if ctx.sim.model.materials.iter().any(|m| crate::reluct::has_function(m) || m.get("h-b curve").is_some()) {
            if block_mode {
                return Err(SolverError::Unsupported("Linear System Block Mode of the nonlinear WhitneyAVSolver".into()));
            }
            return solve_nonlinear(ctx, &case, order.as_deref(), &mag, &current);
        }
        let ev = edge_dirichlet_values(ctx)?;
        // `Linear System Block Mode`: DefaultSolve's SolveSystem calls
        // BlockSolveExt on the assembled system.
        let block = |a: &elmer_core::CsrMatrix<f64>, b: &[f64], x: &mut [f64]| -> Result<(), MagnetoError> {
            Ok(ctx.block_solve_own_system(a, b, x)?)
        };
        let block_solver = ctx.block_linear_solver();
        let system_solve: Option<crate::steady::SystemSolve<'_>> = if block_mode || block_solver { Some(&block) } else { None };
        let (source_term, fixing_term) = precomputed_terms(ctx, &case)?;
        let flux = flux_density_loads(ctx)?;
        // The variable as it stands (`GetScalarLocalSolution(Aloc)` and the
        // iterative solver's initial guess `x % Values`): before the first
        // solve it holds what `SetInitialConditions` wrote, the Dirichlet
        // values included (ElmerSolver.F90:1862-2052).
        let prev = {
            let sp = case.solver(id).ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "no solver section"))?;
            let with_v = crate::steady::scalar_potential(&case, sp);
            let n = crate::layout::AvLayout::build(&case, id, with_v)?.n();
            layout_values(ctx, order.as_deref(), n)
        };
        let inputs = crate::steady::SteadyInputs {
            material_mag: &mag,
            current_density: &current,
            edge_values: ev.as_ref(),
            system_solve,
            source_term: source_term.as_deref(),
            fixing_term: fixing_term.as_ref().map(|(p, v)| (&p[..], &v[..])),
            prev: Some(&prev),
            flux_density: flux.as_ref(),
            ..Default::default()
        };
        let s = crate::steady::solve_steady_ext(&case, id, order.as_deref(), &inputs)?;
        if let Some((total, tree)) = s.flux_edges {
            ctx.info("WhitneyAVSolver", &format!("Boundary tree edges: {tree} of total: {total}"), 5);
        }
        let off = output_off(&case, id);
        store_solution(ctx, false, order.as_deref(), s.values, &s.node_slot, (s.n_nodal, off), s.n_edges, 1)?;
        if let Some((jperm, jvalues)) = s.jfix {
            store_jfix(ctx, "Jfix", jperm, jvalues)?;
        }
        if block_mode || block_solver {
            ctx.block_solve_own_done();
        }
        // SolveSystem's block mode does no ComputeChange.
        if !block_mode {
            ctx.nonlinear_change()?;
        }
        Ok(())
    }
}

/// The first keyword of the section that makes `DefaultInitialize`
/// (DefUtils.F90:3890-3960), `DefaultDirichletBCs` (:6289, 7125) or
/// `DefaultSolve` (DefUtils.F90:4470-4660; SolveSystem and
/// SolveLinearSystem, SolveCore.F90:1186-1780, 3092-3330) do what this
/// crate's own assemblies leave out.
fn default_solve_keyword(sp: &ParamMap) -> Option<&'static str> {
    const ON: &[&str] = &[
        "apply explicit control",
        "apply limiter",
        "apply nonlinear control",
        "apply source control",
        "calculate loads",
        "calculate residual",
        "constraint modes analysis",
        "harmonic mode",
        "linear system normalize guess",
        "linear system nullify guess",
        "linear system nullify first guess",
        "linear system solver disabled",
        "linear system trialing",
        "monolithic slave",
        "nonlinear system acceleration",
        "nonlinear system aitken relaxation",
        "nonlinear system compute change in scaled system",
    ];
    const GIVEN: &[&str] = &[
        "after linsolve",
        "assembly solvers",
        "before linsolve",
        "linear system namespace number",
        "nonlinear post solvers",
        "nonlinear pre solvers",
        "slave solvers",
    ];
    if let Some(k) = ON.iter().find(|k| sp.logical(k) == Some(true)) {
        return Some(k);
    }
    if let Some(k) = GIVEN.iter().find(|k| sp.get(k).is_some()) {
        return Some(k);
    }
    // `residual` and `solution` need the system or the previous iterate.
    let measure = "nonlinear system convergence measure";
    sp.get(measure).filter(|_| sp.string(measure).map(elmer_core::normalize_key).as_deref() != Some("norm")).map(|_| measure)
}

/// As [`default_solve_keyword`], what the real solve handles or refuses
/// itself and [`crate::harmonic`]'s complex one does not: the complex flags
/// (SolveCore.F90:1243-1251, IterSolve.F90:733-742), the skip mask
/// (SolveCore.F90:1580), the ILU's diagonal factor (IterSolve.F90:1126) and
/// no preconditioner at all (:1108).
fn complex_solve_keyword(sp: &ParamMap) -> Option<&'static str> {
    const ON: &[&str] = &["linear system skip complex", "linear system skip mask", "no precondition recompute"];
    if let Some(k) = ON.iter().find(|k| sp.logical(k) == Some(true)) {
        return Some(k);
    }
    let factor = "linear system ilu factor";
    sp.get(factor).filter(|_| sp.real(factor).is_none_or(|f| f > f64::EPSILON)).map(|_| factor)
}

/// The nonlinear iteration of `WhitneyAVHarmonicSolver`
/// (WhitneyAVHarmonicSolver.F90:366-395): `DoSolve` until the nonlinear
/// change converges (at least `Nonlinear System Min Iterations`, at most
/// `Nonlinear System Max Iterations`), each solve starting from the
/// previous one. The fixing potential is solved at the first iteration
/// (`JFixSolve`) and then enters the source term. The Newton switch only
/// matters for H-B curves, which are refused.
fn solve_harmonic(ctx: &mut SolverCtx<'_>, case: &Case, order: Option<&[u32]>) -> Result<(), SolverError> {
    const CALLER: &str = "WhitneyAVHarmonicSolver";
    let id = ctx.solver_id();
    let sp = ctx.params().clone();
    if let Some(k) = default_solve_keyword(&sp).or_else(|| complex_solve_keyword(&sp)) {
        return Err(SolverError::Unsupported(format!("{CALLER}: solver option '{k}'")));
    }
    let max_iter = sp.integer("nonlinear system max iterations").unwrap_or(1);
    let min_iter = sp.integer("nonlinear system min iterations").unwrap_or(1);
    // A preconditioner kept from an earlier solve (IterSolve.F90:1108-1118);
    // the first solve computes it whatever `Refactorize` says.
    let visited = ctx.sim.slots.iter().find(|s| s.id == id).is_some_and(|s| s.times_visited > 0);
    if (visited || max_iter > 1) && elmer_solver::linsys::precond_reuse(&sp) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: a preconditioner kept over several solves (Linear System Refactorize, Linear System Precondition Recompute)"
        )));
    }
    // `EdgeBasis`: `Linear System Refactorize = False` after the first
    // iteration (:384-385), a preconditioner kept over the iterations.
    if max_iter > 1 && sp.get("linear system refactorize").is_none() && sp.logical("edge basis") == Some(true) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: 'Edge Basis' with a preconditioner kept over the nonlinear iterations (Linear System Refactorize = False)"
        )));
    }
    if ctx.comm.size() > 1 {
        if let Some(sp) = case.solver(id) {
            if crate::harmonic::jfix(case, sp) {
                return Err(SolverError::Unsupported("Fix Input Current Density (JFixPotentialSolver) in parallel".into()));
            }
        }
    }
    let current = body_force_current(ctx)?;
    let current_im = body_force_current_im(ctx)?;
    // The first solve starts from the variable as it stands, as the steady
    // one does: what `SetInitialConditions` wrote (ElmerSolver.F90:1862-2052,
    // nodal boundary values but no `{e}` ones) or the last time or steady
    // state iteration. `DefaultDirichletBCs` leaves it alone (`A % Dvalues`).
    let mut prev: Option<Vec<num_complex::Complex64>> = Some(complex_layout_values(ctx, order));
    let mut fixpot: Option<(Vec<u32>, Vec<f64>, Vec<f64>)> = None;
    // The lowest-order basis: triangle and quadrilateral faces carry edge
    // DOFs only.
    let (re, im) = crate::harmonic::components(&sp)?;
    let ev_re = edge_values_of(ctx, &re, &[3, 4])?;
    let ev_im = edge_values_of(ctx, &im, &[3, 4])?;
    // `Solver % Matrix % COMPLEX`, the solver slot's (see
    // [`crate::harmonic::HarmonicInputs::complex_matrix`]).
    let ix = ctx.sim.slots.iter().position(|s| s.id == id).expect("running solver has a slot");
    for i in 1..=max_iter {
        let inputs = crate::harmonic::HarmonicInputs {
            current: &current,
            current_im: &current_im,
            prev: prev.as_deref(),
            jfix_pot: fixpot.as_ref().map(|(p, re, im)| (&p[..], &re[..], &im[..])),
            edge_values: [ev_re.as_ref(), ev_im.as_ref()],
            complex_matrix: ctx.sim.slots[ix].matrix_complex,
        };
        let s = crate::harmonic::solve_harmonic_ext(case, id, order, &inputs)?;
        check_converged(ctx, &s.stats.status)?;
        // SolveLinearSystem (SolveCore.F90:1254-1261) with `Linear System
        // Complex` True, which `_Init` adds (WhitneyAVHarmonicSolver.F90:77;
        // False is refused): set unless `Linear System Skip Complex`.
        ctx.sim.slots[ix].matrix_complex = sp.logical("linear system skip complex") != Some(true);
        let v = s.values.iter().flat_map(|z| [z.re, z.im]).collect();
        store_solution(ctx, true, order, v, &s.node_slot, (s.n_nodal, false), s.n_edges, 2)?;
        if let Some((perm, re, im)) = s.jfix {
            // `VariableAddVector(..., 'Jfix', ...)` and `'Jfix Im'`
            // (JfixPotentialSolver.F90:150, 168).
            store_jfix(ctx, "Jfix", perm.clone(), re.clone())?;
            store_jfix(ctx, "Jfix Im", perm.clone(), im.clone())?;
            fixpot = Some((perm, re, im));
        }
        ctx.nonlinear_change()?;
        prev = Some(s.values);
        if ctx.default_converged() && i >= min_iter {
            break;
        }
    }
    Ok(())
}

/// Edge DOF values by sorted node pair.
type EdgeValues = std::collections::HashMap<(u32, u32), f64>;

/// The `<var> {e}` Dirichlet values that are not a constant zero
/// (`DefaultDirichletBCs` -> `VectorElementEdgeDOFs`, DefUtils.F90:6856,
/// 7154), for each edge of a boundary face carrying one, by its sorted node
/// pair: the lowest-order integral, taken from the smaller to the larger
/// node, which is the sign `VectorElementEdgeDOFs` ends with. `None`
/// without any.
fn edge_dirichlet_values(ctx: &SolverCtx<'_>) -> Result<Option<EdgeValues>, SolverError> {
    let var = elmer_core::normalize_key(ctx.variable_name().unwrap_or("AV"));
    let var = var.split_whitespace().next().unwrap_or("av").to_string();
    edge_values_of(ctx, &var, &[3])
}

/// [`edge_dirichlet_values`] of the component `var` (`<var> {e}`) on
/// boundary faces of the element `families`.
fn edge_values_of(ctx: &SolverCtx<'_>, var: &str, families: &[u16]) -> Result<Option<EdgeValues>, SolverError> {
    let prefix = format!("{var} {{e}}");
    let zero = |bc: &ParamMap| {
        bc.0.iter()
            .filter(|(k, _)| k.starts_with(&prefix))
            .all(|(_, v)| matches!(v, Value::Real { rows: 1, cols: 1, data } if data[0] == 0.0))
    };
    if ctx.sim.model.boundary_conditions.iter().all(zero) {
        return Ok(None);
    }
    let mut map = std::collections::HashMap::new();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    for b in boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        if !bc.0.keys().any(|k| k.starts_with(&prefix)) || zero(bc) {
            continue;
        }
        let el = ctx.mesh.element(b);
        let fam = el.etype.0 / 100;
        if !families.contains(&fam) {
            continue;
        }
        for &[i, j] in crate::topology::edge_map(fam) {
            let (lo, hi) = (el.nodes[i].min(el.nodes[j]), el.nodes[i].max(el.nodes[j]));
            let v = crate::piola::edge_dof_value(ctx, bc, &prefix, lo, hi, [lo, hi])?;
            map.insert((lo, hi), v);
        }
    }
    Ok(Some(map))
}

/// `Magnetic Flux Density 1..3` and `Magnetic Flux Density {n}` at the nodes
/// of the boundary elements of a BC giving one (`DirichletAfromB`,
/// WhitneyAVSolver.F90:3079-3100). `None` without any.
fn flux_density_loads(ctx: &SolverCtx<'_>) -> Result<Option<crate::fluxbc::FluxLoads>, SolverError> {
    use crate::fluxbc::KEY;
    if !ctx.sim.model.boundary_conditions.iter().any(|bc| crate::case::has_prefix(bc, KEY)) {
        return Ok(None);
    }
    // `TreeEdges` is SAVEd: from the second visit on GaugeTreeFluxBC returns
    // at once and the tree edges are not set to zero again.
    if ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).is_some_and(|s| s.times_visited > 0) {
        return Err(SolverError::Unsupported(format!("boundary condition '{KEY}' at a later visit of the solver")));
    }
    // So does the second DoSolve of the nonlinear iteration, which a linear
    // material reaches too (WhitneyAVSolver.F90:687-707): its tree edges are
    // left free, where one solve is all this path does.
    if ctx.params().integer("nonlinear system max iterations").unwrap_or(1) > 1 {
        return Err(SolverError::Unsupported(format!("boundary condition '{KEY}' with Nonlinear System Max Iterations > 1")));
    }
    let nb = ctx.mesh.n_bulk() as u32;
    let mut map = crate::fluxbc::FluxLoads::new();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let normal = format!("{KEY} {{n}}");
    for b in boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        if !crate::case::has_prefix(bc, KEY) || matches!(ctx.mesh.element(b).etype.0 / 100, 1 | 2) {
            continue;
        }
        let known = |k: &str| k == KEY || k == normal || (1..=3).any(|c| k == format!("{KEY} {c}"));
        if let Some(k) = bc.0.keys().find(|k| k.starts_with(KEY) && !known(k)) {
            return Err(SolverError::Unsupported(format!("boundary condition '{k}'")));
        }
        let v = crate::piola::nodal_vector(ctx, bc, KEY, b)?;
        let n = ctx.real_at_nodes(bc, &normal, b)?;
        let nn = ctx.mesh.element(b).nodes.len();
        let load = (0..nn)
            .map(|k| {
                let l = v.as_ref().map_or([0.0; 3], |v| v[k]);
                [l[0], l[1], l[2], n.as_ref().map_or(0.0, |n| n[k])]
            })
            .collect();
        map.insert((b.0 - nb) as usize, load);
    }
    Ok(Some(map))
}

/// `WhitneyAVSolver_Init0` (WhitneyAVSolver.F90:163): steady without
/// `Static Conductivity` (or the Lagrange gauge), `Variable Output = False`
/// unless the sif gives it (`ListAddNewLogical`).
/// `g fix` and `g` of `Precomputed Fixing Term` and `Precomputed Source
/// Term` (WhitneyAVSolver.F90:1027-1051, `VariableGet( Mesh % Variables,
/// 'g fix' )` and `'g'`), with their messages; `g` must share the solver's
/// `Perm`, as `Solver % Matrix % Rhs + Var % Values` takes it to.
#[allow(clippy::type_complexity)]
fn precomputed_terms(ctx: &SolverCtx<'_>, case: &Case) -> Result<(Option<Vec<f64>>, Option<(Vec<u32>, Vec<f64>)>), SolverError> {
    const CALLER: &str = "WhitneyAVSolver";
    let p = ctx.params();
    // Inside `IF( JFixSolve )`: with `Fix Input Current Density`.
    let fix = if p.logical("precomputed fixing term") == Some(true) && crate::steady::jfix(case, p) {
        ctx.log.info(CALLER, "Adding precomputed source term: g fix", 4);
        let v = ctx.sim.vars.get("g fix").ok_or_else(|| SolverError::fatal(CALLER, "no variable 'g fix'"))?;
        let perm = v.perm.as_deref().ok_or_else(|| SolverError::Unsupported("a 'g fix' without a Perm".into()))?;
        if v.dofs != 1 {
            return Err(SolverError::Unsupported(format!("a 'g fix' of {} components", v.dofs)));
        }
        Some((perm.to_vec(), v.values.clone()))
    } else {
        None
    };
    let source = if p.logical("precomputed source term") == Some(true) {
        ctx.log.info(CALLER, "Adding precomputed source term: g", 4);
        let v = ctx.sim.vars.get("g").ok_or_else(|| SolverError::fatal(CALLER, "no variable 'g'"))?;
        let id = ctx.solver_id();
        let own = ctx.sim.slots.iter().find(|s| s.id == id).and_then(|s| s.perm.as_deref());
        if v.dofs != 1 || v.perm.as_deref() != own {
            return Err(SolverError::Unsupported("a 'g' that does not share the solver's Perm".into()));
        }
        Some(v.values.clone())
    } else {
        None
    };
    Ok((source, fix))
}

fn output_off(case: &Case, id: usize) -> bool {
    case.solver(id).is_some_and(|sp| {
        sp.get("variable output").is_none() && !crate::steady::static_conductivity(case, sp) && sp.logical("use lagrange gauge") != Some(true)
    })
}

/// The solved values into the solver's variable: Elmer's slot order with
/// the framework layout (`order`), else the `AvLayout` order with its own
/// perm; then `Norm Permutation` (steady) and, with `nodal.1`, `Variable
/// Output = False` ([`output_off`]). `nodal.0` is the nodal DOF count.
#[allow(clippy::too_many_arguments)]
pub(crate) fn store_solution(
    ctx: &mut SolverCtx<'_>,
    harmonic: bool,
    order: Option<&[u32]>,
    values: Vec<f64>,
    node_slot: &[u32],
    (n_nodal, off): (usize, bool),
    n_edges: usize,
    dofs: usize,
) -> Result<(), SolverError> {
    let id = ctx.solver_id();
    let n_nodes = node_slot.len();
    let (values, perm): (Vec<f64>, Option<Arc<[u32]>>) = match order {
        Some(order) => {
            let mut v = vec![0.0; values.len()];
            for (i, &o) in order.iter().enumerate() {
                for k in 0..dofs {
                    v[dofs * o as usize + k] = values[dofs * i + k];
                }
            }
            (v, None)
        }
        None => (
            values,
            Some(
                node_slot
                    .iter()
                    .copied()
                    .chain((0..n_edges as u32).map(|e| n_nodal as u32 + e))
                    .collect(),
            ),
        ),
    };
    let ix = ctx
        .sim
        .slots
        .iter()
        .position(|s| s.id == id)
        .ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "solver slot not found"))?;
    let var_id = ctx.sim.slots[ix]
        .variable
        .ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "solver has no variable"))?;
    let var = ctx.sim.vars.by_id_mut(var_id);
    if var.dofs != dofs {
        return Err(SolverError::fatal(
            "WhitneyAVSolver",
            format!("variable '{}' has {} components, the solver needs {dofs}", var.name, var.dofs),
        ));
    }
    if let Some(p) = &perm {
        var.perm = Some(p.clone());
    }
    var.values = values;
    var.values_changed = true;
    if !harmonic && off {
        var.output = false;
    }
    let slot = &mut ctx.sim.slots[ix];
    if let Some(p) = perm {
        slot.perm = Some(p);
    }
    if !harmonic {
        slot.params.insert("Norm Permutation", Value::Integer(vec![n_nodes as i32 + 1]));
    }
    debug_assert!(node_slot.iter().all(|&s| s == NO_DOF || (s as usize) < n_nodal));
    Ok(())
}

/// The solver's current values in `AvLayout` order (`GetScalarLocalSolution`
/// reads them): through `order` from Elmer's slots, else as stored; zeros
/// before the first solve.
fn layout_values(ctx: &SolverCtx<'_>, order: Option<&[u32]>, n: usize) -> Vec<f64> {
    let Some(v) = ctx.primary() else { return vec![0.0; n] };
    match order {
        Some(order) if v.values.len() == n => crate::layout::from_order(v.values, order),
        None if v.values.len() == n => v.values.to_vec(),
        _ => vec![0.0; n],
    }
}

/// [`layout_values`] of the harmonic solver's interleaved variable, complex;
/// empty where the variable is not in the solver's numbering yet.
fn complex_layout_values(ctx: &SolverCtx<'_>, order: Option<&[u32]>) -> Vec<num_complex::Complex64> {
    let Some(v) = ctx.primary() else { return Vec::new() };
    let z: Vec<_> = v.values.as_chunks::<2>().0.iter().map(|c| num_complex::Complex64::new(c[0], c[1])).collect();
    match order {
        Some(order) if z.len() == order.len() => crate::layout::from_order(&z, order),
        Some(_) => Vec::new(),
        None => z,
    }
}

/// The nonlinear iteration of `WhitneyAVSolver` (WhitneyAVSolver.F90:
/// 649-686) where a material has a `Reluctivity Function`: `DoSolve` until
/// the nonlinear change converges (at least `Nonlinear System Min
/// Iterations`, at most `Nonlinear System Max Iterations`), Newton when
/// `Newton-Raphson Iteration` says so (else after `Nonlinear System Newton
/// After Iterations` or below `... Newton After Tolerance`). The fixing
/// potential is solved at the first iteration only (`JFixSolve`).
fn solve_nonlinear(
    ctx: &mut SolverCtx<'_>,
    case: &Case,
    order: Option<&[u32]>,
    mag: &[Option<Vec<[f64; 3]>>],
    current: &[Option<Vec<[f64; 3]>>],
) -> Result<(), SolverError> {
    const CALLER: &str = "WhitneyAVSolver";
    let id = ctx.solver_id();
    let sp = ctx.params().clone();
    let max_iter = sp.integer("nonlinear system max iterations").unwrap_or(1);
    let min_iter = sp.integer("nonlinear system min iterations").unwrap_or(1);
    let newton_iter = sp.integer("nonlinear system newton after iterations").unwrap_or(max_iter);
    let newton_tol = ctx.creal(&sp, "nonlinear system newton after tolerance")?.unwrap_or(0.0);
    // `newton_eps = 1.0e-3`, a default-kind literal.
    let newton_eps = ctx.creal(&sp, "newton epsilon")?.unwrap_or(1.0e-3_f32 as f64);
    if max_iter > 1 && sp.get("linear system refactorize").is_none() && sp.logical("edge basis") == Some(true) {
        let pre = sp.string("linear system preconditioning").map(elmer_core::normalize_key);
        if pre.as_deref() != Some("none") {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: 'Edge Basis' with a preconditioner kept over the nonlinear iterations (Linear System Refactorize = False)"
            )));
        }
    }
    let n = {
        let with_v = crate::steady::scalar_potential(case, &sp);
        crate::layout::AvLayout::build(case, id, with_v)?.n()
    };
    let mut prev = layout_values(ctx, order, n);
    let ev = edge_dirichlet_values(ctx)?;
    let block_solver = ctx.block_linear_solver();
    let mut fixpot: Option<(Vec<u32>, Vec<f64>)> = None;
    for i in 1..=max_iter {
        let newton = match sp.logical("newton-raphson iteration") {
            Some(b) => b,
            None => i > newton_iter || ctx.convergence().map_or(0.0, |c| c.nonlin_change) < newton_tol,
        };
        if max_iter > 1 {
            ctx.info(CALLER, &format!("Nonlinear iteration: {i}"), 8);
        }
        let s = {
            let view: &SolverCtx<'_> = ctx;
            let relfun = |e: usize, t: usize, basis: &[f64], b: &[f64; 3]| -> Result<[[f64; 3]; 3], MagnetoError> {
                let el = ElemId(e as u32);
                let bp = view.body_params(el).ok_or_else(|| MagnetoError::Input(format!("element {} has no body", e + 1)))?;
                let m = bp.material.ok_or_else(|| MagnetoError::Input(format!("body {} has no material", bp.body_id)))?;
                Ok(crate::reluct::function_at(view, m, el, basis, t, b, CALLER)?)
            };
            // `Linear System Solver = Block`: SolveLinearSystem's
            // BlockSolveExt on the assembled system.
            let block = |a: &elmer_core::CsrMatrix<f64>, b: &[f64], x: &mut [f64]| -> Result<(), MagnetoError> {
                Ok(view.block_solve_own_system(a, b, x)?)
            };
            let inputs = crate::steady::SteadyInputs {
                edge_values: ev.as_ref(),
                material_mag: mag,
                current_density: current,
                relfun: Some(&relfun),
                prev: Some(&prev),
                newton_eps: newton.then_some(newton_eps),
                jfix_pot: fixpot.as_ref().map(|(p, v)| (&p[..], &v[..])),
                system_solve: if block_solver { Some(&block) } else { None },
                // The precomputed terms are refused in the nonlinear solve.
                source_term: None,
                fixing_term: None,
                // `TreeEdges` is SAVEd, so a second `DoSolve` sets other
                // values: refused in the nonlinear solve.
                flux_density: None,
            };
            crate::steady::solve_steady_ext(case, id, order, &inputs)?
        };
        // What the reluctivity functions wrote into variables.
        ctx.apply_assignments()?;
        let off = output_off(case, id);
        store_solution(ctx, false, order, s.values.clone(), &s.node_slot, (s.n_nodal, off), s.n_edges, 1)?;
        if let Some((jperm, jvalues)) = s.jfix {
            store_jfix(ctx, "Jfix", jperm.clone(), jvalues.clone())?;
            fixpot = Some((jperm, jvalues));
        }
        if block_solver {
            ctx.block_solve_own_done();
        }
        ctx.nonlinear_change()?;
        prev = s.values;
        if ctx.default_converged() && i >= min_iter {
            break;
        }
    }
    Ok(())
}

/// `MagnetoDynamicsCalcFields` through the simulation: the potential is
/// the target solver's variable (perm over nodes then edges, as
/// [`WhitneyAv`] leaves it); the projected fields become exported nodal
/// variables (`Magnetic Flux Density` with components `... 1..3`, ...)
/// and the solver variable `hr_dummy` (`-nooutput`) holds the last
/// component solved, whose norm `ComputeChange` then reports.
pub struct CalcFields;

impl Solver for CalcFields {
    /// `MagnetoDynamicsCalcFields` (`calcfields2d`): the target solver as
    /// `_Init0` finds it, nodal 2D or edge-element 3D.
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let t = crate::calcfields2d::target(&ctx.sim.model.solvers, ctx.params())?;
        crate::calcfields2d::solve(ctx, t, dt, transient)
    }
}

/// The material `Magnetization 1..3` of each bulk element at its nodes
/// (`GetRealVector(Material, Load(4:6,1:n), 'Magnetization')`), evaluated
/// with the current fields; `None` for an element whose material gives no
/// components (a constant `Magnetization` array is read by the driver).
fn material_magnetization(ctx: &SolverCtx<'_>) -> Result<Vec<Option<Vec<[f64; 3]>>>, SolverError> {
    let nb = ctx.mesh.n_bulk();
    let mut out = vec![None; nb];
    if !ctx.sim.model.materials.iter().any(|m| m.0.keys().any(|k| k.starts_with("magnetization "))) {
        return Ok(out);
    }
    for (e, slot) in out.iter_mut().enumerate() {
        let id = elmer_core::ElemId(e as u32);
        let Some(bp) = ctx.body_params(id) else { continue };
        let Some(material) = bp.material else { continue };
        let n = ctx.mesh.element(id).nodes.len();
        let mut m = vec![[0.0f64; 3]; n];
        let mut found = false;
        for c in 0..3 {
            if let Some(v) = ctx.real_at_nodes(material, &format!("magnetization {}", c + 1), id)? {
                found = true;
                for (row, x) in m.iter_mut().zip(v) {
                    row[c] = x;
                }
            }
        }
        if found {
            *slot = Some(m);
        }
    }
    Ok(out)
}

/// The body force `Current Density 1..3` at the nodes of each bulk element
/// whose components are not all constants (`GetRealVector(BodyForce,
/// Load(1:3,1:n), 'Current Density')`, WhitneyAVSolver.F90:869): `None` for
/// the others, whose constants the driver reads.
fn body_force_current(ctx: &SolverCtx<'_>) -> Result<Vec<Option<Vec<[f64; 3]>>>, SolverError> {
    let nb = ctx.mesh.n_bulk();
    let mut out = vec![None; nb];
    let varying = |bf: &ParamMap| {
        bf.get("current density").is_none()
            && (1..=3).any(|c| bf.get(&format!("current density {c}")).is_some_and(|v| !matches!(v, Value::Real { .. })))
    };
    if !ctx.sim.model.body_forces.iter().any(varying) {
        return Ok(out);
    }
    for (e, slot) in out.iter_mut().enumerate() {
        let id = ElemId(e as u32);
        let Some(bp) = ctx.body_params(id) else { continue };
        let Some(bf) = bp.body_force else { continue };
        if !varying(bf) {
            continue;
        }
        let n = ctx.mesh.element(id).nodes.len();
        let mut j = vec![[0.0f64; 3]; n];
        for c in 0..3 {
            if let Some(v) = ctx.real_at_nodes(bf, &format!("current density {}", c + 1), id)? {
                for (row, x) in j.iter_mut().zip(v) {
                    row[c] = x;
                }
            }
        }
        *slot = Some(j);
    }
    Ok(out)
}

/// The `Current Density im 1..3` of each bulk element at its nodes (the
/// imaginary half of `GetComplexVector(BodyForce, Load(1:3,1:n), 'Current
/// Density')`, DefUtils.F90:1774); `None` where the body force gives none.
fn body_force_current_im(ctx: &SolverCtx<'_>) -> Result<Vec<Option<Vec<[f64; 3]>>>, SolverError> {
    let nb = ctx.mesh.n_bulk();
    let mut out = vec![None; nb];
    let has = |bf: &ParamMap| bf.0.keys().any(|k| crate::harmonic::is_current_im(k));
    if !ctx.sim.model.body_forces.iter().any(has) {
        return Ok(out);
    }
    for (e, slot) in out.iter_mut().enumerate() {
        let id = ElemId(e as u32);
        let Some(bp) = ctx.body_params(id) else { continue };
        let Some(bf) = bp.body_force else { continue };
        if !has(bf) {
            continue;
        }
        let n = ctx.mesh.element(id).nodes.len();
        let mut j = vec![[0.0f64; 3]; n];
        for c in 0..3 {
            if let Some(v) = ctx.real_at_nodes(bf, &format!("current density im {}", c + 1), id)? {
                for (row, x) in j.iter_mut().zip(v) {
                    row[c] = x;
                }
            }
        }
        *slot = Some(j);
    }
    Ok(out)
}

/// `Linear System Solver = Block`: at its first call the solver adds
/// `<variable> 1` and `<variable> 2`, copies of the nodal and of the edge
/// values as they then stand, which nothing updates later
/// (WhitneyAVSolver.F90:587-609).
fn add_block_variables(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    let parts = {
        let v = ctx.primary().ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "the solver has no variable"))?;
        let perm = v.perm.ok_or_else(|| SolverError::fatal("WhitneyAVSolver", "the solver's variable has no Perm"))?;
        let names = [format!("{} 1", v.name), format!("{} 2", v.name)];
        if ctx.sim.vars.id(&names[0]).is_some() {
            return Ok(());
        }
        let [nodal, edge] = block_parts(perm, v.values, ctx.mesh.n_nodes());
        names.into_iter().zip([nodal, edge])
    };
    for (name, (perm, values)) in parts {
        let v = elmer_solver::Variable::new(&name, elmer_core::FieldKind::Nodal, 1, Some(perm.into()), values);
        ctx.sim.vars.add(v)?;
    }
    Ok(())
}

/// `Vperm, Vvals` and `Aperm, Avals` of WhitneyAVSolver.F90:589-602: the
/// leading `n_n` values and the rest, numbered in turn from the first node
/// and the first edge on.
fn block_parts(perm: &[u32], values: &[f64], n_nodes: usize) -> [(Vec<u32>, Vec<f64>); 2] {
    let n = n_nodes.min(perm.len());
    let nodal = perm[..n].iter().filter(|&&s| s != elmer_core::NO_DOF).count();
    let numbered = |first: usize, count: usize| -> Vec<u32> {
        let mut p = vec![elmer_core::NO_DOF; perm.len()];
        for (i, s) in p[first..first + count].iter_mut().enumerate() {
            *s = i as u32;
        }
        p
    };
    let (v, a) = values.split_at(nodal);
    [(numbered(0, nodal), v.to_vec()), (numbered(n, perm[n..].iter().filter(|&&s| s != elmer_core::NO_DOF).count()), a.to_vec())]
}

/// `VariableAddVector(..., name, 1, fixpot, Perm)` at the first solve,
/// then its values.
pub(crate) fn store_jfix(ctx: &mut SolverCtx<'_>, name: &str, perm: Vec<u32>, values: Vec<f64>) -> Result<(), SolverError> {
    match ctx.sim.vars.id(&elmer_core::normalize_key(name)) {
        Some(j) => {
            let v = ctx.sim.vars.by_id_mut(j);
            v.values = values;
            v.values_changed = true;
        }
        None => {
            let perm: Arc<[u32]> = perm.into();
            let v = elmer_solver::Variable::new(name, elmer_core::FieldKind::Nodal, 1, Some(perm), values);
            ctx.sim.vars.add_with_components(v, &[])?;
        }
    }
    Ok(())
}

/// The end of `IterSolver` (IterSolve.F90:1650-1662): a diverged solve is a
/// NumericalError, one that ran out of iterations too unless `Linear System
/// Abort Not Converged = False`; a halted one goes on with a warning.
fn check_converged(ctx: &SolverCtx<'_>, status: &elmer_core::SolveStatus) -> Result<(), SolverError> {
    use elmer_core::SolveStatus;
    let msg = match status {
        SolveStatus::Converged => return Ok(()),
        SolveStatus::Breakdown(_) => {
            ctx.warn("IterSolve", "Iteration halted due to problem in algorithm, trying to continue");
            return Ok(());
        }
        SolveStatus::Diverged => "System diverged over maximum tolerance.",
        SolveStatus::MaxIterations => {
            if ctx.params().logical("linear system abort not converged") == Some(false) {
                ctx.info("IterSolve", "Linear iteration did not converge to tolerance", 6);
                return Ok(());
            }
            "Too many iterations were needed."
        }
    };
    elmer_solver::change::numerical_error(&ctx.sim.model.simulation, "IterSolve", msg, None, ctx.log)
}

#[cfg(test)]
mod init_tests {
    use super::*;

    #[test]
    fn the_block_variables_split_nodes_and_edges() {
        let none = elmer_core::NO_DOF;
        let [v, a] = block_parts(&[0, 1, 2, 3, 4], &[1.0, 2.0, 3.0, 4.0, 5.0], 3);
        assert_eq!(v, (vec![0, 1, 2, none, none], vec![1.0, 2.0, 3.0]));
        assert_eq!(a, (vec![none, none, none, 0, 1], vec![4.0, 5.0]));
    }

    #[test]
    fn the_harmonic_variable_has_a_default() {
        let section = |entry: &str, var: Option<&str>| {
            let mut p = ParamMap::new();
            p.insert("Procedure", Value::Str(format!("MagnetoDynamics {entry}")));
            if let Some(v) = var {
                p.insert("Variable", Value::Str(v.into()));
            }
            whitney_init_section(&mut p, &[], &[], false);
            p.string("variable").unwrap().to_string()
        };
        assert_eq!(section("WhitneyAVHarmonicSolver", None), "AV[AV re:1 AV im:1]");
        assert_eq!(section("WhitneyAVHarmonicSolver", Some("P[P re:1 P im:1]")), "P[P re:1 P im:1]");
        assert_eq!(section("WhitneyAVSolver", None), "AV");
    }

    #[test]
    fn keywords_of_default_solve_are_found() {
        let one = |k: &str, v: Value| {
            let mut p = ParamMap::new();
            p.insert(k, v);
            p
        };
        assert_eq!(default_solve_keyword(&ParamMap::new()), None);
        for k in ["Calculate Loads", "Apply Limiter", "Linear System Nullify Guess", "Linear System Solver Disabled"] {
            assert_eq!(default_solve_keyword(&one(k, Value::Logical(true))), Some(elmer_core::normalize_key(k).as_str()));
            assert_eq!(default_solve_keyword(&one(k, Value::Logical(false))), None);
        }
        assert!(default_solve_keyword(&one("Nonlinear Post Solvers", Value::Integer(vec![2]))).is_some());
        let measure = |m: &str| default_solve_keyword(&one("Nonlinear System Convergence Measure", Value::Str(m.into())));
        assert_eq!(measure("Norm"), None);
        assert!(measure("solution").is_some());
        assert!(complex_solve_keyword(&one("Linear System Skip Complex", Value::Logical(true))).is_some());
        assert!(complex_solve_keyword(&one("Linear System ILU Factor", Value::real(0.1))).is_some());
        assert!(complex_solve_keyword(&one("Linear System ILU Factor", Value::real(0.0))).is_none());
    }

    #[test]
    fn a_block_solver_keeps_the_initial_numbering() {
        let section = |solver: &str, element: bool| {
            let mut p = ParamMap::new();
            p.insert("Procedure", Value::Str("MagnetoDynamics WhitneyAVSolver".into()));
            p.insert("Linear System Solver", Value::Str(solver.into()));
            p.insert("Use Lagrange Gauge", Value::Logical(true));
            if element {
                p.insert("Element", Value::Str("n:1 e:1".into()));
            }
            whitney_init_section(&mut p, &[], &[], false);
            assert_eq!(p.string("element"), Some("n:1 e:1"));
            p.logical("optimize bandwidth")
        };
        assert_eq!(section("Block", false), Some(false));
        assert_eq!(section("Iterative", false), None);
        // Init0 sets it only along with the Element it chooses.
        assert_eq!(section("Block", true), None);
    }
}
