//! `DirectionSolver` (DirectionSolver.F90:145-409): the coil direction
//! field of the circuits' foil windings, a Poisson problem
//! `(grad u, grad w) = (Source, w)` on the bodies of the solver with the
//! Dirichlet conditions of its variable (and, for a variable named `w`, the
//! `Positive Electrode` / `Negative Electrode` boundary loads `+-1`). It is
//! assembled and solved once per body (`NofNameSpaces = Model %
//! NumberOfBodies`), each solve starting from the last one, and the solution
//! of each body's elements is copied to the elemental `<var> Direction`.
//!
//! `DirectionSolver_Init0` (:42-126) gives `<var> Direction` to an extra
//! DG solver (`elementaladd<var>`, `Exec Solver = Never`) on the solver's
//! bodies; [`init_section`] makes it a `-dg` exported variable of the
//! solver itself: the same DG field over the same elements, without the
//! extra solver section.
//!
//! A boundary condition's `body i: <var>` sets the namespace `body i:` for
//! that body's round (`ListSetNameSpace`). Refused: a DG solver (Elmer then finds no direction field), elements with bubble
//! dofs (`CondensateP`), and transient terms (there are none).

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "DirectionSolver";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("DirectionSolver", "DirectionSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(DirectionSolver)));
}

/// Whether `params` runs `DirectionSolver`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

/// The variable name of `Variable = [options] name`.
fn var_name(p: &ParamMap) -> Option<String> {
    let v = p.string("variable")?;
    let name: Vec<&str> = v.split_whitespace().filter(|t| !t.starts_with('-')).collect();
    Some(elmer_core::normalize_key(&name.join(" ")))
}

/// `DirectionSolver_Init0`: the elemental `<var> Direction`, here a `-dg`
/// exported variable of the solver (see the module doc). Nothing for a
/// solver with `Discontinuous Galerkin` (Init0 returns at once).
pub fn init_section(p: &mut ParamMap) {
    if p.logical("discontinuous galerkin") == Some(true) {
        return;
    }
    let Some(name) = var_name(p) else { return };
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    p.insert(&format!("Exported Variable {k}"), Value::Str(format!("-nooutput -dg {name} Direction")));
}

pub struct DirectionSolver;

impl Solver for DirectionSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let Some(varname) = var_name(ctx.params()) else { return Ok(()) };
        // IF (.NOT.ASSOCIATED(Solver % Matrix)) RETURN: a solver without a
        // variable or with `No Matrix` (the system itself is made by
        // DefaultInitialize here).
        if ctx.variable_name().is_none() || ctx.params().logical("no matrix") == Some(true) {
            return Ok(());
        }
        if ctx.params().logical("discontinuous galerkin") == Some(true) {
            return Err(SolverError::fatal("SaveElementSolution()", "Direction variable not found"));
        }
        let n_bodies = ctx.sim.model.bodies.len();
        let dir_name = format!("{varname} direction");
        let dir_id = ctx
            .sim
            .vars
            .id(&dir_name)
            .ok_or_else(|| SolverError::fatal("SaveElementSolution()", "Direction variable not found"))?;
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        for ns_iter in 1..=n_bodies {
            // IF (ListCheckPresentAnyBC(Model, 'body i: <var>'))
            // CALL ListSetNameSpace('body i:'), cleared after the solve.
            let key = format!("body {ns_iter}: {varname}");
            let namespace = ctx
                .sim
                .model
                .boundary_conditions
                .iter()
                .any(|bc| bc.get(&key).is_some())
                .then(|| ctx.sim.push_namespace(&format!("body {ns_iter}:"), ctx.log));
            let r = solve_body(ctx, ns_iter, &varname, dir_id, &elems, &bnd);
            if let Some(saved) = namespace {
                ctx.sim.pop_namespace(saved);
            }
            r?;
        }
        Ok(())
    }
}

/// One namespace round of DirectionSolver (DirectionSolver.F90:208-262):
/// assembly, solve, and the copy of body `ns_iter`'s solution.
fn solve_body(
    ctx: &mut SolverCtx<'_>,
    ns_iter: usize,
    varname: &str,
    dir_id: elmer_solver::VarId,
    elems: &[ElemId],
    bnd: &[ElemId],
) -> Result<(), SolverError> {
    let mut slots = Vec::new();
    ctx.default_initialize()?;
    for &e in elems {
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        ctx.element_slots(e, &mut slots);
        if slots.len() != n {
            return Err(unsupported("elements with other than nodal dofs (CondensateP)"));
        }
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let bf = ctx.body_params(e).and_then(|b| b.body_force);
        let load = match bf {
            Some(b) => ctx.real_at_nodes(b, "source", e)?.unwrap_or_else(|| vec![0.0; n]),
            None => vec![0.0; n],
        };
        let ls = local_matrix(el.etype, &xyz, &load, ctx.mesh.dim())?;
        ctx.default_update(&ls, e)?;
    }
    for &e in bnd {
        // ActiveBoundaryElement(): every node in the solver.
        ctx.element_slots(e, &mut slots);
        if slots.contains(&NO_DOF) {
            continue;
        }
        let el = ctx.mesh.element(e);
        // No evaluation of Neumann BCs on points.
        if el.etype.0 / 100 == 1 {
            continue;
        }
        let n = el.nodes.len();
        let Some(bc) = ctx.bc_params(e) else { continue };
        let pos = bc.logical("positive electrode") == Some(true);
        let neg = bc.logical("negative electrode") == Some(true);
        let l = if neg {
            -1.0
        } else if pos {
            1.0
        } else {
            0.0
        };
        let mut force = vec![0.0; n];
        if varname == "w" {
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            force = boundary_condition(el.etype, &xyz, l, ctx.mesh.dim())?;
        }
        let ls = LocalSystem { n, stiff: vec![0.0; n * n], mass: None, damp: None, force };
        ctx.default_update(&ls, e)?;
    }
    ctx.default_dirichlet()?;
    ctx.default_solve()?;
    save_solution_with_body_method(ctx, ns_iter, elems, varname, dir_id)?;
    Ok(())
}

/// `LocalMatrix` (DirectionSolver.F90:327-365).
fn local_matrix(etype: elmer_core::ElementType, xyz: &[[f64; 3]], load: &[f64], dim: usize) -> Result<LocalSystem, SolverError> {
    let n = xyz.len();
    let def = elmer_fe::element_type(etype.0).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let mut status = MetricStatus::default();
    let mut ls = LocalSystem { n, stiff: vec![0.0; n * n], mass: None, damp: None, force: vec![0.0; n] };
    for t in 0..rule.len() {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, xyz, [rule.u[t], rule.v[t], rule.w[t]], dim, &mut status, &mut be)
            .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        let (b, g) = (&be.basis[..n], &be.dbasis_dx[..n]);
        let s = rule.s[t] * be.det_j;
        let load_at_ip: f64 = b.iter().zip(load).map(|(x, y)| x * y).sum();
        for p in 0..n {
            for q in 0..n {
                // MATMUL(dBasisdx, TRANSPOSE(dBasisdx)) over the 3 columns.
                let m = g[p][0] * g[q][0] + g[p][1] * g[q][1] + g[p][2] * g[q][2];
                ls.stiff[p * n + q] += s * m;
            }
        }
        for (p, f) in ls.force.iter_mut().enumerate() {
            *f += s * load_at_ip * b[p];
        }
    }
    Ok(ls)
}

/// `BoundaryCondition` (DirectionSolver.F90:369-406): the constant load
/// `l` of an electrode.
fn boundary_condition(etype: elmer_core::ElementType, xyz: &[[f64; 3]], l: f64, dim: usize) -> Result<Vec<f64>, SolverError> {
    let n = xyz.len();
    let def = elmer_fe::element_type(etype.0).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let mut status = MetricStatus::default();
    let mut force = vec![0.0; n];
    for t in 0..rule.len() {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, xyz, [rule.u[t], rule.v[t], rule.w[t]], dim, &mut status, &mut be)
            .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        let b = &be.basis[..n];
        let load_at_ip: f64 = b.iter().map(|x| x * l).sum();
        for (j, f) in force.iter_mut().enumerate() {
            *f += rule.s[t] * be.det_j * load_at_ip * b[j];
        }
    }
    Ok(force)
}

/// `SaveSolutionWithBodyMethod` and `SaveElementSolution`
/// (DirectionSolver.F90:271-323): the nodal solution of body `ns_iter`'s
/// elements into the DG `<var> Direction`.
fn save_solution_with_body_method(
    ctx: &mut SolverCtx<'_>,
    ns_iter: usize,
    elems: &[ElemId],
    varname: &str,
    dir_id: elmer_solver::VarId,
) -> Result<(), SolverError> {
    let src = ctx.sim.vars.id(varname).ok_or_else(|| SolverError::fatal(CALLER, format!("no variable {varname}")))?;
    let mut writes: Vec<(usize, f64)> = Vec::new();
    {
        let dg = ctx
            .sim
            .dg_indexes
            .as_ref()
            .ok_or_else(|| SolverError::fatal("SaveElementSolution()", "Direction variable not found"))?;
        let sv = ctx.sim.vars.by_id(src);
        let dv = ctx.sim.vars.by_id(dir_id);
        let dperm = dv.perm.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "the direction field has no permutation"))?;
        for &e in elems {
            if ctx.body_params(e).map(|b| b.body_id) != Some(ns_iter) {
                continue;
            }
            let el = ctx.mesh.element(e);
            for (j, &node) in el.nodes.iter().enumerate() {
                // GetLocalSolution: 0 at a node outside the variable.
                let d = sv.slot(node).map_or(0.0, |s| sv.values[s]);
                let ix = dg.index[e.0 as usize][j];
                let r = dperm[ix as usize];
                if r == NO_DOF {
                    return Err(SolverError::fatal("SaveElementSolution()", "an element outside the direction field"));
                }
                for k in 0..dv.dofs {
                    writes.push((dv.dofs * r as usize + k, d));
                }
            }
        }
    }
    let dv = ctx.sim.vars.by_id_mut(dir_id);
    for (i, d) in writes {
        dv.values[i] = d;
    }
    dv.values_changed = true;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Init0's direction field: the next free exported variable, a DG field
    /// named after the variable; nothing for a DG solver.
    #[test]
    fn init_adds_the_dg_direction_field() {
        let mut p = ParamMap::new();
        p.insert("Variable", Value::Str("Alpha".into()));
        p.insert("Exported Variable 1", Value::Str("x".into()));
        init_section(&mut p);
        assert_eq!(p.string("exported variable 2"), Some("-nooutput -dg alpha Direction"));
        let mut q = ParamMap::new();
        q.insert("Variable", Value::Str("Alpha".into()));
        q.insert("Discontinuous Galerkin", Value::Logical(true));
        init_section(&mut q);
        assert!(q.get("exported variable 1").is_none());
    }

    /// LocalMatrix of a unit right triangle: the P1 Laplacian and the
    /// source `f |T| / 3` per node.
    #[test]
    fn local_matrix_is_the_p1_laplacian() {
        let xyz = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let ls = local_matrix(elmer_core::ElementType(303), &xyz, &[3.0; 3], 2).unwrap();
        let want = [1.0, -0.5, -0.5, -0.5, 0.5, 0.0, -0.5, 0.0, 0.5];
        assert!(ls.stiff.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-14));
        assert!(ls.force.iter().all(|f| (f - 0.5).abs() < 1e-14));
    }
}
