//! The Helmholtz projection `P(A) = A - grad phi` of a curl-conforming
//! field, as the pairs of solvers Elmer has for it:
//!
//! * `HelmholtzProjection` (HelmholtzProjection.F90): `HelmholtzProjector`
//!   (:69-283) solves `(grad phi, grad v) = (A, grad v)` and
//!   `RemoveKernelComponent` (:331-583) fits `W` in the edge basis to
//!   `grad phi` and takes `A := A - W`. Real potentials.
//! * the harmonic pair of `MagnetoDynamics` (WhitneyAVHarmonicSolver.F90:
//!   2500-3140), which `WhitneyAVHarmonicSolver` adds with `Helmholtz
//!   Projection = True` (`_Init0`, :84-135), and its earlier copy
//!   `HelmholtzProjectionHarmonic` of the test `mgdyn_harmonic_wire_Cgauge`:
//!   one real matrix solved for the two right-hand sides of the real and
//!   the imaginary part, and `V := V + i omega P` besides.
//! * the real pair of `MagnetoDynamics`, `HelmholtzProjectorT` and
//!   `RemoveKernelComponentT` (WhitneyAVSolver.F90:3420-4060), which
//!   `WhitneyAVSolver` adds (:204-258); steady state only here.
//!
//! [`init_model`] is the `_Init0` / `_Init` part.
//!
//! Refused: partitioned runs, the second-order and the second-kind basis,
//! `Constant Bulk Matrix`, a transient `HelmholtzProjectorT` (its `V`
//! update needs `P`'s previous values).

use elmer_core::{ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::case::has_prefix;
use crate::vectorhelmholtz::style;

/// What one procedure computes.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    /// `HelmholtzProjection`'s: the variable is solved from zero.
    Real,
    /// `MagnetoDynamics`' `...T`.
    RealT,
    /// The complex potential's, two right-hand sides.
    Harmonic,
}

const LIBS: [(&str, &str, &str, Kind); 4] = [
    ("HelmholtzProjection", "HelmholtzProjector", "RemoveKernelComponent", Kind::Real),
    ("HelmholtzProjectionHarmonic", "HelmholtzProjector", "RemoveKernelComponent", Kind::Harmonic),
    ("MagnetoDynamics", "HelmholtzProjector", "RemoveKernelComponent", Kind::Harmonic),
    ("MagnetoDynamics", "HelmholtzProjectorT", "RemoveKernelComponentT", Kind::RealT),
];

pub fn register(registry: &mut SolverRegistry) {
    for (lib, project, remove, kind) in LIBS {
        registry.register(
            lib,
            project,
            match kind {
                Kind::Real => |_| Ok(Box::new(Projector(Kind::Real))),
                Kind::RealT => |_| Ok(Box::new(Projector(Kind::RealT))),
                Kind::Harmonic => |_| Ok(Box::new(Projector(Kind::Harmonic))),
            },
        );
        registry.register(
            lib,
            remove,
            match kind {
                Kind::Real => |_| Ok(Box::new(Remover(Kind::Real))),
                Kind::RealT => |_| Ok(Box::new(Remover(Kind::RealT))),
                Kind::Harmonic => |_| Ok(Box::new(Remover(Kind::Harmonic))),
            },
        );
    }
}

/// `(library, whether it is the projector)` of a section of these solvers.
fn section(p: &ParamMap) -> Option<(&'static str, bool, Kind)> {
    let (lib, entry) = elmer_solver::solver::procedure_of(p)?;
    LIBS.iter().find(|(l, _, _, _)| l.eq_ignore_ascii_case(&lib)).and_then(|_| {
        LIBS.iter().filter(|(l, _, _, _)| l.eq_ignore_ascii_case(&lib)).find_map(|&(l, pr, rm, k)| {
            if pr.eq_ignore_ascii_case(&entry) {
                Some((l, true, k))
            } else if rm.eq_ignore_ascii_case(&entry) {
                Some((l, false, k))
            } else {
                None
            }
        })
    })
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

fn text(s: &str) -> Value {
    Value::Str(s.into())
}

/// `GetVarName`: the variable's name without options and components.
fn var_name(spec: &str) -> String {
    let name: Vec<&str> = spec.split('[').next().unwrap_or(spec).split_whitespace().filter(|t| !t.starts_with('-')).collect();
    name.join(" ")
}

/// AddEquationBasics (MainUtils.F90:1529): the variable of a section with
/// `Variable Output = False` stays out of the saved fields.
fn no_output(p: &mut ParamMap) {
    if p.logical("variable output") != Some(false) {
        return;
    }
    if let Some(v) = p.string("variable").filter(|v| !v.contains("-nooutput")).map(|v| format!("-nooutput {v}")) {
        p.insert("Variable", text(&v));
    }
}

/// `Element` of `RemoveKernelComponent_Init0`: the edge part of the
/// potential's definition (`style`'s section).
fn edge_element(style_of: &ParamMap) -> &'static str {
    let (piola, second, degree) = style(style_of);
    if degree == 2 {
        "n:0 e:2 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2"
    } else if second {
        "n:0 e:2"
    } else if piola {
        "n:0 e:1 -brick b:3 -quad_face b:2"
    } else {
        "n:0 e:1"
    }
}

/// `ListCopyPrefixedKeywords`.
fn copy_prefixed(from: &ParamMap, to: &mut ParamMap, prefix: &str) {
    for (k, v) in from.0.iter() {
        if let Some(rest) = k.strip_prefix(prefix) {
            to.insert(rest.trim(), v.clone());
        }
    }
}

/// The linear system both added solvers get.
fn cg_ilu(p: &mut ParamMap) {
    p.insert("Linear System Symmetric", Value::Logical(true));
    p.insert("Linear System Solver", text("Iterative"));
    p.insert("Linear System Preconditioning", text("ILU"));
    p.insert("Linear System Residual Output", Value::Integer(vec![25]));
    p.insert("Linear System Max Iterations", Value::Integer(vec![2000]));
    p.insert("Linear System Iterative Method", text("CG"));
    p.insert("Linear System Convergence Tolerance", Value::Real { rows: 1, cols: 1, data: vec![1.0e-9] });
}

/// The `_Init0` and `_Init` of the projection: the two solvers a WhitneyAV
/// section with `Helmholtz Projection = True` adds as its `Post Solvers`,
/// and the defaults of the sections that name the procedures themselves.
pub fn init_model(model: &mut elmer_solver::Model) {
    for i in 0..model.solvers.len() {
        match section(&model.solvers[i]) {
            Some((_, true, kind)) => {
                let p = &mut model.solvers[i];
                match kind {
                    Kind::Real => {
                        p.insert("Linear System Refactorize", Value::Logical(false));
                    }
                    Kind::Harmonic => {
                        add_new(p, "Linear System Refactorize", Value::Logical(false));
                        add_new(p, "Variable Output", Value::Logical(false));
                    }
                    Kind::RealT => {}
                }
                no_output(p);
            }
            Some((_, false, kind)) => {
                let p = &mut model.solvers[i];
                if kind != Kind::RealT {
                    p.insert("Linear System Refactorize", Value::Logical(false));
                }
                if p.get("element").is_none() {
                    let e = edge_element(p);
                    p.insert("Element", text(e));
                }
                if kind == Kind::Harmonic {
                    add_new(p, "Hcurl Basis", Value::Logical(true));
                    add_new(p, "Variable Output", Value::Logical(false));
                }
                no_output(p);
            }
            None => {}
        }
    }
    for i in 0..model.solvers.len() {
        let Some(harmonic) = crate::solver::whitney_kind(&model.solvers[i]) else { continue };
        if model.solvers[i].logical("helmholtz projection") == Some(true) {
            add_solvers(model, i, harmonic);
        }
    }
}

fn add_solvers(model: &mut elmer_solver::Model, i: usize, harmonic: bool) {
    let n = model.solvers.len() as i32;
    let host = model.solvers[i].clone();
    let av = var_name(host.string("variable").unwrap_or("AV"));
    model.solvers[i].insert("Post Solvers", Value::Integer(vec![n + 1, n + 2]));
    for eq in model.equations.iter_mut() {
        let named = host.string("equation").is_some_and(|e| eq.logical(e) == Some(true));
        let listed = matches!(eq.get("active solvers"), Some(Value::Integer(v)) if v.contains(&(i as i32 + 1)));
        if named || listed {
            eq.insert("HP", Value::Logical(true));
            eq.insert("RMC", Value::Logical(true));
        }
    }
    let t = if harmonic { "" } else { "T" };
    let never = |proc: &str, eq: &str| {
        let mut p = ParamMap::default();
        p.insert("Procedure", Value::Str(format!("\"MagnetoDynamics\" \"{proc}{t}\"")));
        p.insert("Equation", text(eq));
        p.insert("Exec Solver", text("Never"));
        if let Some(m) = host.get("mesh") {
            p.insert("Mesh", m.clone());
        }
        p
    };
    let mut hp = never("HelmholtzProjector", "HP");
    copy_prefixed(&host, &mut hp, "helmholtzprojector:");
    let p_var = if harmonic { "pd" } else { "P" };
    hp.insert("Variable", text(p_var));
    if harmonic {
        add_new(&mut hp, "Linear System Refactorize", Value::Logical(false));
        hp.insert("Variable Output", Value::Logical(false));
        hp.insert("Exported Variable 1", text("P[P re:1 P im:1]"));
    } else {
        add_new(&mut hp, "Mortar BC Master Solver", Value::Integer(vec![i as i32 + 1]));
    }
    hp.insert("Potential Variable", text(&av));
    cg_ilu(&mut hp);
    let key = if harmonic { format!("{av} re {{e}}") } else { format!("{av} {{e}}") }.to_ascii_lowercase();
    for bc in &mut model.boundary_conditions {
        if has_prefix(bc, &key) {
            bc.insert(p_var, Value::Real { rows: 1, cols: 1, data: vec![0.0] });
        }
    }
    let mut rmc = never("RemoveKernelComponent", "RMC");
    if harmonic {
        rmc.insert("Linear System Refactorize", Value::Logical(false));
    } else {
        add_new(&mut rmc, "Mortar BC Master Solver", Value::Integer(vec![i as i32 + 1]));
        let (piola, second, degree) = style(&host);
        for (on, key) in [(piola, "Use Piola Transform"), (degree == 2, "Quadratic Approximation"), (second, "Second Kind Basis")] {
            if on {
                rmc.insert(key, Value::Logical(true));
            }
        }
    }
    rmc.insert("Variable", text("avm"));
    rmc.insert("Variable Output", Value::Logical(false));
    rmc.insert("Potential Variable", text(&av));
    rmc.insert("Element", text(edge_element(&host)));
    rmc.insert("Kernel Variable", text("P"));
    cg_ilu(&mut rmc);
    rmc.insert("Hcurl Basis", Value::Logical(true));
    copy_prefixed(&host, &mut rmc, "removekernelcomponent:");
    no_output(&mut hp);
    no_output(&mut rmc);
    model.solvers.push(hp);
    model.solvers.push(rmc);
}

/// The potential's solver: its slot index, and its basis (the Piola one or
/// the lowest-order Whitney one).
struct Potential {
    ix: usize,
    id: usize,
    piola: bool,
    dofs: usize,
}

fn unsupported(caller: &str, m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{caller}: {}", m.into()))
}

fn potential(ctx: &SolverCtx<'_>, caller: &str, kind: Kind) -> Result<Potential, SolverError> {
    if ctx.comm.size() > 1 {
        return Err(unsupported(caller, "a partitioned run"));
    }
    if ctx.params().logical("constant bulk matrix") == Some(true) {
        return Err(unsupported(caller, "'Constant Bulk Matrix'"));
    }
    // `_Init` of MagnetoDynamics' own procedures looks up the solver with
    // `Helmholtz Projection`, which added these two sections.
    let own = elmer_solver::solver::procedure_of(ctx.params()).is_some_and(|(lib, _)| lib.eq_ignore_ascii_case("MagnetoDynamics"));
    if own && !matches!(ctx.params().string("equation"), Some("HP" | "RMC")) {
        return Err(unsupported(caller, "a section naming MagnetoDynamics' procedure itself, without 'Helmholtz Projection'"));
    }
    let name = elmer_core::normalize_key(&var_name(ctx.params().string("potential variable").unwrap_or("av")));
    let found = ctx.sim.slots.iter().position(|s| s.variable.is_some_and(|v| elmer_core::normalize_key(&ctx.sim.vars.by_id(v).name) == name));
    let ix = found.ok_or_else(|| SolverError::fatal(caller, format!("Solver associated with potential variable > {name} < not found!")))?;
    let slot = &ctx.sim.slots[ix];
    let dofs = ctx.sim.vars.by_id(slot.variable.expect("found by it")).dofs;
    if kind == Kind::Harmonic && dofs != 2 {
        return Err(SolverError::fatal(caller, "A complex-valued potential expected"));
    }
    if kind != Kind::Harmonic && dofs != 1 {
        return Err(SolverError::fatal(caller, "A real-valued potential expected"));
    }
    elmer_solver::edge_style::check_edge_style(&slot.params, false, caller)?;
    let (piola, second, degree) = style(&slot.params);
    if second || degree == 2 {
        return Err(unsupported(caller, "a potential of the second-order or second-kind basis"));
    }
    if ctx.mesh.dim() == 2 && !piola {
        return Err(SolverError::fatal(caller, "\"Use Piola Transform = True\" needed in 2D"));
    }
    if ctx.mesh.dim() != 3 {
        return Err(unsupported(caller, "a 2D mesh"));
    }
    if ctx.solver_dofs_of(slot.id).is_none() {
        return Err(SolverError::fatal(caller, "the potential has no edge DOFs"));
    }
    if slot.variable.is_some_and(|v| ctx.sim.vars.by_id(v).perm.is_none()) {
        return Err(SolverError::fatal(caller, "the potential has no permutation"));
    }
    Ok(Potential { ix, id: slot.id, piola, dofs })
}

/// `ElementInfo(..., EdgeBasis, USolver = SolverPtr)` of an element at
/// `GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=Piola)`:
/// `(s, dBasisdx, EdgeBasis)` per point.
type Points = Vec<(f64, Vec<[f64; 3]>, Vec<[f64; 3]>)>;

fn points(ctx: &SolverCtx<'_>, e: ElemId, piola: bool) -> Result<Points, SolverError> {
    let el = ctx.mesh.element(e);
    let code = el.etype;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
    let degree = u8::from(piola);
    // `EdgeElementGaussPoints`: fewer points on a Piola tetrahedron than the
    // potential's own solver takes.
    let rule = match code.0 {
        808 if piola => crate::piola::rule(808, 1)?,
        c if piola => crate::vectorhelmholtz::rule(c, 1)?,
        c => crate::local::edge_rule(c).map_err(SolverError::from)?,
    };
    (0..rule.len())
        .map(|t| {
            let (ev, _, db) = crate::piola::edge_info(code, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], degree)?;
            Ok((ev.det * rule.s[t], db, ev.edge[..ev.dofs].to_vec()))
        })
        .collect()
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `MATMUL(c, v(:,1:3))`.
fn combine(c: &[f64], v: &[[f64; 3]]) -> [f64; 3] {
    let mut a = [0.0; 3];
    for (c, v) in c.iter().zip(v) {
        for k in 0..3 {
            a[k] += c * v[k];
        }
    }
    a
}

/// Solves the assembled matrix for each of `rhs`, with the Dirichlet
/// conditions `fixed` and the framework's nodal ones: the harmonic pair's
/// `Solver % Matrix % RHS => F(:,k)`, `DefaultDirichletBCs`,
/// `DefaultSolve`. Returns the solutions.
///
/// Each `DefaultDirichletBCs` writes `1/d^2`, `d = 1/sqrt(a)`, over the
/// diagonal `a` of the Dirichlet rows, so their count matters to the bits:
/// the matrix is the one the last solve left, and `first` is the extra call
/// the harmonic projector makes on the plain right-hand side (:2699).
fn solve_each(ctx: &mut SolverCtx<'_>, caller: &str, rhs: &[Vec<f64>], fixed: &[(u32, f64)], kind: Kind, first: bool) -> Result<Vec<Vec<f64>>, SolverError> {
    let zero = kind == Kind::Real;
    if first {
        ctx.default_dirichlet_after(fixed)?;
    }
    let mut out = Vec::new();
    for b in rhs {
        ctx.system_mut().ok_or_else(|| SolverError::fatal(caller, "no linear system"))?.rhs.copy_from_slice(b);
        ctx.default_dirichlet_after(fixed)?;
        if zero {
            if let Some(v) = ctx.primary_mut() {
                v.values.fill(0.0);
            }
        }
        ctx.default_solve()?;
        out.push(ctx.primary().ok_or_else(|| SolverError::fatal(caller, "no variable"))?.values.to_vec());
    }
    Ok(out)
}

/// Adds an element's force to a right-hand side (`UpdateGlobalForce`).
fn add_force(b: &mut [f64], slots: &[u32], f: &[f64]) {
    for (&s, f) in slots.iter().zip(f) {
        if s != NO_DOF {
            b[s as usize] += f;
        }
    }
}

struct Projector(Kind);

impl Solver for Projector {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "HelmholtzProjector";
        let kind = self.0;
        ctx.default_start()?;
        let pot = potential(ctx, CALLER, kind)?;
        if kind == Kind::RealT && transient {
            return Err(unsupported(CALLER, "a transient run"));
        }
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        ctx.default_initialize()?;
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut rhs = vec![vec![0.0; n_rows]; pot.dofs];
        let (mut slots, mut pslots) = (Vec::new(), Vec::new());
        for &e in &active {
            let n = ctx.mesh.element(e).nodes.len();
            ctx.element_slots(e, &mut slots);
            let (stiff, force) = {
                let pts = points(ctx, e, pot.piola)?;
                let ne = pts.first().map_or(0, |p| p.2.len());
                let sol = potential_edges(ctx, &pot, e, ne, &mut pslots, CALLER)?;
                let mut stiff = vec![0.0; n * n];
                let mut force = vec![vec![0.0; n]; pot.dofs];
                for (s, db, w) in &pts {
                    let a: Vec<[f64; 3]> = sol.iter().map(|c| combine(c, w)).collect();
                    for p in 0..n {
                        for q in 0..n {
                            stiff[p * n + q] += dot(&db[q], &db[p]) * s;
                        }
                    }
                    for p in 0..n {
                        for (f, a) in force.iter_mut().zip(&a) {
                            f[p] += dot(a, &db[p]) * s;
                        }
                    }
                }
                (stiff, force)
            };
            for (b, f) in rhs.iter_mut().zip(&force) {
                add_force(b, &slots, f);
            }
            let ls = LocalSystem { n, stiff, mass: None, damp: None, force: vec![0.0; n] };
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        let sol = solve_each(ctx, CALLER, &rhs, &[], kind, kind == Kind::Harmonic)?;
        if kind != Kind::Harmonic {
            return Ok(());
        }
        // `P`, and `V := V + i omega P` (:2815-2835).
        {
            let p = ctx.variable_mut("p").ok_or_else(|| SolverError::fatal(CALLER, "the variable 'P' is not found"))?;
            if p.values.len() != 2 * n_rows {
                return Err(SolverError::fatal(CALLER, "the variable 'P' is not of the solver's size"));
            }
            for (k, s) in sol.iter().enumerate() {
                for (j, v) in s.iter().enumerate() {
                    p.values[2 * j + k] = *v;
                }
            }
        }
        let sp = ctx.params().clone();
        let first = active.first().copied().ok_or_else(|| SolverError::fatal(CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, &sp, first)?
            .ok_or_else(|| SolverError::fatal(CALLER, "the angular frequency is not found"))?;
        let own = ctx.sim.slots[own_slot(ctx)].perm.clone();
        let vid = ctx.sim.slots[pot.ix].variable.expect("checked");
        let pperm = ctx.sim.vars.by_id(vid).perm.clone().expect("checked");
        let n_nodes = ctx.mesh.n_nodes();
        let var = ctx.sim.vars.by_id_mut(vid);
        for i in 0..n_nodes {
            let j = match own.as_ref().and_then(|p| p.get(i)) {
                Some(&NO_DOF) => continue,
                Some(&j) => j as usize,
                None => i,
            };
            let k = pperm[i];
            if k == NO_DOF {
                return Err(SolverError::fatal(CALLER, "The variable and potential permutations are nonmatching?"));
            }
            let k = k as usize;
            var.values[2 * k] -= omega * sol[1][j];
            var.values[2 * k + 1] += omega * sol[0][j];
        }
        var.values_changed = true;
        Ok(())
    }
}

fn own_slot(ctx: &SolverCtx<'_>) -> usize {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().position(|s| s.id == id).expect("running solver has a slot")
}

/// The potential's last `ne` element DOFs (`PotSol(:, n_pot+1:nd_pot)`)
/// per component; `pslots` keeps their slots.
fn potential_edges(ctx: &SolverCtx<'_>, pot: &Potential, e: ElemId, ne: usize, pslots: &mut Vec<u32>, caller: &str) -> Result<Vec<Vec<f64>>, SolverError> {
    edge_slots(ctx, pot, e, ne, pslots, caller)?;
    let v = ctx.sim.vars.by_id(ctx.sim.slots[pot.ix].variable.expect("checked"));
    Ok((0..pot.dofs).map(|c| pslots.iter().map(|&s| v.values[pot.dofs * s as usize + c]).collect()).collect())
}

fn edge_slots(ctx: &SolverCtx<'_>, pot: &Potential, e: ElemId, ne: usize, pslots: &mut Vec<u32>, caller: &str) -> Result<(), SolverError> {
    ctx.solver_dofs_of(pot.id).expect("checked").element_slots(e, pslots);
    if pslots.len() < ne {
        return Err(SolverError::fatal(caller, "the potential lacks edge DOFs"));
    }
    pslots.drain(..pslots.len() - ne);
    if pslots.contains(&NO_DOF) {
        return Err(SolverError::fatal(caller, format!("the potential is not on element {}", e.0)));
    }
    Ok(())
}

struct Remover(Kind);

impl Solver for Remover {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALLER: &str = "RemoveKernelComponent";
        let kind = self.0;
        ctx.default_start()?;
        let pot = potential(ctx, CALLER, kind)?;
        if ctx.solver_dofs().is_none() {
            return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
        }
        let kernel = var_name(ctx.params().string("kernel variable").unwrap_or("phi"));
        let kid = ctx
            .sim
            .vars
            .id(&elmer_core::normalize_key(&kernel))
            .ok_or_else(|| SolverError::fatal(CALLER, format!("Solver associated with kernel variable > {kernel} < not found!")))?;
        if ctx.sim.vars.by_id(kid).dofs != pot.dofs {
            return Err(SolverError::fatal(CALLER, "the kernel variable's components are not the potential's"));
        }
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        ctx.default_initialize()?;
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut rhs = vec![vec![0.0; n_rows]; pot.dofs];
        let (mut slots, mut pslots) = (Vec::new(), Vec::new());
        // The solver's DOF and the potential's of the same basis function.
        let mut pair = vec![NO_DOF; n_rows];
        for &e in &active {
            ctx.element_slots(e, &mut slots);
            let nd = slots.len();
            let pts = points(ctx, e, pot.piola)?;
            if pts.iter().any(|p| p.2.len() != nd) {
                return Err(SolverError::fatal(CALLER, "Potential variable DOFs count /= the solver DOFs count"));
            }
            if slots.contains(&NO_DOF) {
                return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
            }
            edge_slots(ctx, &pot, e, nd, &mut pslots, CALLER)?;
            for (&s, &p) in slots.iter().zip(&pslots) {
                pair[s as usize] = p;
            }
            let nodes = ctx.mesh.element(e).nodes;
            let phi: Vec<Vec<f64>> = {
                let v = ctx.sim.vars.by_id(kid);
                (0..pot.dofs).map(|c| nodes.iter().map(|&k| v.slot(k).map_or(0.0, |s| v.values[v.dofs * s + c])).collect()).collect()
            };
            let mut stiff = vec![0.0; nd * nd];
            let mut force = vec![vec![0.0; nd]; pot.dofs];
            for (s, db, w) in &pts {
                for p in 0..nd {
                    for q in 0..nd {
                        stiff[p * nd + q] += s * dot(&w[q], &w[p]);
                    }
                }
                for (f, c) in force.iter_mut().zip(&phi) {
                    let a = combine(c, db);
                    for q in 0..nd {
                        f[q] += s * dot(&a, &w[q]);
                    }
                }
            }
            for (b, f) in rhs.iter_mut().zip(&force) {
                add_force(b, &slots, f);
            }
            let ls = LocalSystem { n: nd, stiff, mass: None, damp: None, force: vec![0.0; nd] };
            ctx.default_update(&ls, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        let name = ctx.variable_name().unwrap_or("avm").to_ascii_lowercase();
        let fixed = crate::piola::edge_dirichlet(ctx, &var_name(&name), u8::from(pot.piola), &|_| 0)?;
        let sol = solve_each(ctx, CALLER, &rhs, &fixed, kind, false)?;
        let vid = ctx.sim.slots[pot.ix].variable.expect("checked");
        let var = ctx.sim.vars.by_id_mut(vid);
        for (j, &k) in pair.iter().enumerate().filter(|&(_, &k)| k != NO_DOF) {
            for (c, s) in sol.iter().enumerate() {
                var.values[pot.dofs * k as usize + c] -= s[j];
            }
        }
        var.values_changed = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn section(pairs: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::default();
        for (k, v) in pairs {
            p.insert(k, v.clone());
        }
        p
    }

    fn model(entry: &str) -> elmer_solver::Model {
        let zero = Value::Real { rows: 1, cols: 1, data: vec![0.0] };
        elmer_solver::Model {
            solvers: vec![
                section(&[
                    ("Equation", text("MGDynamics")),
                    ("Procedure", Value::Str(format!("\"MagnetoDynamics\" \"{entry}\""))),
                    ("Variable", text("AV[AV re:1 AV im:1]")),
                    ("Helmholtz Projection", Value::Logical(true)),
                    ("HelmholtzProjector: Linear System Save", Value::Logical(true)),
                    ("RemoveKernelComponent: Linear System Max Iterations", Value::Integer(vec![7])),
                ]),
                section(&[("Equation", text("other"))]),
            ],
            equations: vec![section(&[("Active Solvers", Value::Integer(vec![1, 2]))]), section(&[("Active Solvers", Value::Integer(vec![2]))])],
            boundary_conditions: vec![section(&[("AV re {e}", zero.clone())]), section(&[("AV {e}", zero)])],
            ..Default::default()
        }
    }

    /// `_Init0` of the two WhitneyAV solvers: two sections at the end, run
    /// as the host's `Post Solvers`, and the projector's zero conditions.
    #[test]
    fn helmholtz_projection_adds_its_two_solvers() {
        for (entry, t, var, with_zero) in [("WhitneyAVHarmonicSolver", "", "pd", 0), ("WhitneyAVSolver", "T", "p", 1)] {
            let mut m = model(entry);
            init_model(&mut m);
            assert_eq!(m.solvers.len(), 4);
            assert_eq!(m.solvers[0].get("post solvers"), Some(&Value::Integer(vec![3, 4])));
            let procedure = |i: usize| elmer_solver::solver::procedure_of(&m.solvers[i]).unwrap().1;
            assert_eq!(procedure(2), format!("HelmholtzProjector{t}"));
            assert_eq!(procedure(3), format!("RemoveKernelComponent{t}"));
            assert_eq!(m.solvers[2].logical("linear system save"), Some(true));
            // `RemoveKernelComponent:` keywords come after the defaults.
            assert_eq!(m.solvers[3].integer("linear system max iterations"), Some(7));
            assert_eq!(m.solvers[3].string("element"), Some("n:0 e:1"));
            assert_eq!(m.solvers[3].string("potential variable"), Some("AV"));
            assert_eq!(m.equations[0].logical("hp"), Some(true));
            assert_eq!(m.equations[1].logical("hp"), None);
            for (i, bc) in m.boundary_conditions.iter().enumerate() {
                assert_eq!(bc.get(var).is_some(), i == with_zero, "{entry} {i}");
            }
        }
    }
}
