//! `MeshSolver` of NonphysicalMeshSolve.F90: a linear elastic mesh update
//! (`Mesh Elastic Modulus`, `Mesh Poisson Ratio`, `Mass Coefficient`) whose
//! solution is added to the node coordinates at every visit; with `Moving
//! Mesh` (from the second visit) only its change since the previous visit.
//! Without `Cumulative Displacement` the system is assembled on the
//! original coordinates.
//!
//! Refused: the boundary terms (`Mesh Coefficient i`, `Mesh Force i`, `Mesh
//! Normal Force`, `Mesh Penalty Factor`: `MeshBoundary`), `Target Field` and
//! `Target Surface` (with `NodalDisplacementPenalty`), p elements, and a
//! variable whose dofs differ from the coordinate dimension.

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::util::{apply_coords, coords_of, has_prefix};

const CALLER: &str = "NonPhysicalMeshSolve";

/// `Procedure = "NonphysicalMeshSolve" "MeshSolver"`.
pub const PROCEDURE: (&str, &str) = ("NonphysicalMeshSolve", "MeshSolver");

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

pub fn factory(p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    for key in ["target field", "target surface"] {
        if p.get(key).is_some() {
            return Err(unsupported(&format!("{key} (MeshBoundary / NodalDisplacementPenalty)")));
        }
    }
    Ok(Box::new(NonphysicalMeshSolve::default()))
}

#[derive(Default)]
pub struct NonphysicalMeshSolve {
    /// `VisitedTimes`.
    visited: usize,
    /// `AllocationsDone`.
    allocated: bool,
    /// `OrigX/Y/Z` without `Cumulative Displacement`.
    orig: Option<Vec<[f64; 3]>>,
    /// `PrevMeshUpdate` of `Moving Mesh`.
    prev: Option<Vec<f64>>,
}

impl Solver for NonphysicalMeshSolve {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Nonphysical Mesh Solver:", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        if ctx.solver_dofs().is_some() {
            return Err(unsupported("p elements"));
        }
        let Some(f) = ctx.primary() else { return Ok(()) };
        self.visited += 1;
        let dim = ctx.mesh.dim();
        let stdofs = f.dofs;
        if f.perm.is_some_and(|p| p.iter().all(|&s| s == NO_DOF)) {
            return Ok(());
        }
        if stdofs != dim {
            return Err(unsupported("a mesh update whose dofs differ from the coordinate dimension"));
        }
        let p = ctx.params().clone();
        if ctx.sim.model.boundary_conditions.iter().any(|b| {
            has_prefix(b, "mesh coefficient")
                || has_prefix(b, "mesh force")
                || b.get("mesh normal force").is_some()
                || b.get("mesh penalty factor").is_some()
        }) {
            return Err(unsupported("Mesh Coefficient / Mesh Force / Mesh Normal Force / Mesh Penalty Factor (MeshBoundary)"));
        }
        let cumulative = p.logical("cumulative displacement") == Some(true);
        if !self.allocated {
            if !cumulative {
                self.orig = Some(coords_of(ctx.mesh));
            }
            self.allocated = true;
        }
        // Without `Cumulative Displacement` the mesh is the original one
        // until the update (`Mesh % Nodes => OrigX`).
        let truec = coords_of(ctx.mesh);
        if !cumulative {
            let orig = self.orig.as_ref().expect("stored at the first visit");
            apply_coords(CALLER, &truec, orig)?;
        }
        let moving = p.logical("moving mesh").unwrap_or(true) && self.visited > 1;
        if moving {
            let values = ctx.primary().expect("checked above").values.to_vec();
            self.prev = Some(values);
        }

        ctx.default_initialize()?;
        ctx.info("NonphysicalMeshSolve", "Assembly: ", 5);
        let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let _ = fe;
        let coeff = p.real("mass coefficient").unwrap_or(0.0);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for &e in &elems {
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let mat = ctx.body_params(e).and_then(|b| b.material).cloned().unwrap_or_default();
            let nodal = |ctx: &SolverCtx<'_>, keys: [&str; 2], default: f64| -> Result<Vec<f64>, SolverError> {
                for k in keys {
                    if let Some(v) = ctx.real_at_nodes(&mat, k, e)? {
                        return Ok(v);
                    }
                }
                Ok(vec![default; n])
            };
            let young = nodal(ctx, ["Mesh Elastic Modulus", "Youngs Modulus"], 1.0)?;
            let poisson = nodal(ctx, ["Mesh Poisson Ratio", "Poisson Ratio"], 0.25)?;
            // LocalMatrix (NonphysicalMeshSolve.F90), not plane stress.
            let lame1: Vec<f64> =
                young.iter().zip(&poisson).map(|(&y, &nu)| y * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))).collect();
            let lame2: Vec<f64> = young.iter().zip(&poisson).map(|(&y, &nu)| y / (2.0 * (1.0 + nu))).collect();
            let m = dim * n;
            let mut local = LocalSystem::zeros(m);
            let fe = ctx.sim.backends.fe.as_ref().expect("checked above");
            let mut be = BasisEval::default();
            for qp in fe.quadrature.gauss_points(el.etype, None) {
                fe.basis.eval(el.etype, &xyz, qp.uvw, &mut be).map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
                let s = be.det_j * qp.weight;
                let b = &be.basis[..n];
                let db = &be.dbasis_dx[..n];
                let interp = |v: &[f64]| v.iter().zip(b).fold(0.0, |a, (&x, &bi)| a + x * bi);
                let (l1, l2) = (interp(&lame1), interp(&lame2));
                for pp in 0..n {
                    for qq in pp..n {
                        let at = |r: usize, c: usize| (dim * pp + r) * m + dim * qq + c;
                        for i in 0..dim {
                            for j in 0..dim {
                                local.stiff[at(i, j)] += s * l1 * db[qq][j] * db[pp][i];
                                local.stiff[at(i, i)] += s * l2 * db[qq][j] * db[pp][j];
                                local.stiff[at(i, j)] += s * l2 * db[qq][i] * db[pp][j];
                            }
                            local.stiff[at(i, i)] += s * coeff * db[qq][i] * db[pp][i];
                        }
                    }
                }
            }
            // The lower triangle from the upper one.
            for r in 0..m {
                for c in 0..r {
                    local.stiff[r * m + c] = local.stiff[c * m + r];
                }
            }
            ctx.default_update(&local, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        ctx.info(CALLER, "Assembly done", 4);
        ctx.default_dirichlet()?;
        ctx.info(CALLER, "Set boundaries done", 4);
        ctx.default_solve()?;

        if let Some(relax) = p.real("nonlinear system relaxation factor") {
            if let Some(f) = ctx.primary_mut() {
                f.values.iter_mut().for_each(|x| *x *= relax);
            }
        }
        let relax = p.real("mesh relaxation factor").unwrap_or(1.0);
        let f = ctx.primary().expect("checked above");
        let prev = if moving { self.prev.as_deref() } else { None };
        let mut new = truec.clone();
        for (i, c) in new.iter_mut().enumerate() {
            let j = match f.perm {
                Some(pm) => match pm.get(i) {
                    Some(&s) if s != NO_DOF => s as usize,
                    _ => continue,
                },
                None => i,
            };
            for d in 0..dim {
                let u = f.values[dim * j + d];
                c[d] += relax * prev.map_or(u, |pv| u - pv[dim * j + d]);
            }
        }
        let now = coords_of(ctx.mesh);
        apply_coords(CALLER, &now, &new)
    }
}
