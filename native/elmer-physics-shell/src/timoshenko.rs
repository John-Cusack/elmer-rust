//! `TimoshenkoSolver` of BeamSolver3D.F90: the one-dimensional Timoshenko
//! beam equations in 3-D on two-node elements (`Element = p:1 b:1`, the
//! bubble condensed by `BeamStiffnessMatrix`), with six dofs per node: the
//! displacement `U` and the rotation `Theta` in global components.
//!
//! Ported: the static path and the eigen analysis (the mass matrix of
//! `BeamStiffnessMatrix`), `Body Force 1..3`, `Displace Mesh` and the
//! nonlinear iteration loop of the driver. Refused: transient runs
//! (`Default2ndOrderTime` with Bossak), `Harmonic Mode` / harmonic
//! analysis and more than one partition.

use elmer_core::{ElemId, ParamMap, Params, Value};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::beam::{beam_input, beam_stiffness, BeamOpts};
use crate::geom::V3;
use crate::ShellError;

/// `Procedure = "BeamSolver3D" "TimoshenkoSolver"`.
pub const TIMOSHENKO_PROCEDURE: (&str, &str) = ("BeamSolver3D", "TimoshenkoSolver");

const CALLER: &str = "TimoshenkoSolver";
const DOFS: usize = 6;

pub fn register_timoshenko(registry: &mut SolverRegistry) {
    registry.register(TIMOSHENKO_PROCEDURE.0, TIMOSHENKO_PROCEDURE.1, timoshenko_factory);
}

pub fn timoshenko_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TimoshenkoSolver))
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("TimoshenkoSolver: {what}"))
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `TimoshenkoSolver_Init0` (BeamSolver3D.F90:62): `Variable DOFs = 6`,
/// `Deflection[U:3 Theta:3]`, `Element = p:1 b:1` with the bubbles out of
/// the global system, the global mass matrix, and with `Displace Mesh` the
/// Simulation's `Initialize Dirichlet Conditions = False`. Call it before
/// the variables are created. (The transient keywords are not set: the
/// solver refuses transient runs.)
pub fn timoshenko_defaults(p: &mut ParamMap, simulation: &mut ParamMap) {
    p.insert("Variable DOFs", Value::Integer(vec![6]));
    add_new(p, "Variable", Value::Str("Deflection[U:3 Theta:3]".into()));
    add_new(p, "Element", Value::Str("p:1 b:1".into()));
    add_new(p, "Bubbles in Global System", Value::Logical(false));
    add_new(p, "Use Global Mass Matrix", Value::Logical(true));
    if p.logical("displace mesh") == Some(true) {
        simulation.insert("Initialize Dirichlet Conditions", Value::Logical(false));
    }
    p.insert("Beam Solver", Value::Logical(true));
}

pub struct TimoshenkoSolver;

/// `DisplaceMesh( Mesh, Values, sgn, Perm, 6, .FALSE., 3 )`.
fn displace(ctx: &SolverCtx<'_>, sgn: f64) {
    let Some(v) = ctx.primary() else { return };
    let Some(perm) = v.perm else { return };
    let coords: Vec<V3> = (0..ctx.mesh.n_nodes() as u32).map(|i| ctx.mesh.coord(i)).collect();
    let n = coords.len().min(perm.len());
    let _ = crate::motion::displace_mesh(&coords, v.values, sgn, &perm[..n], DOFS);
}

impl Solver for TimoshenkoSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params();
        for k in ["harmonic mode", "harmonic analysis"] {
            if p.logical(k) == Some(true) {
                return Err(unsupported(k));
            }
        }
        if p.integer("variable dofs").unwrap_or(6) != 6 {
            return Err(unsupported("Variable DOFs other than 6"));
        }
        if ctx.comm.size() > 1 {
            return Err(unsupported("more than one partition"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        if transient {
            return Err(unsupported("transient runs (Default2ndOrderTime with Bossak)"));
        }
        ctx.default_start()?;
        let materials = &ctx.sim.model.materials;
        if !materials.iter().any(|m| m.get("principal direction 2").is_some())
            && !materials.iter().any(|m| m.get("director").is_some())
        {
            ctx.warn(CALLER, "Principal axes unspecified, assuming a circular cross section");
        }
        let p = ctx.params().clone();
        let maxiter = p.integer("nonlinear system max iterations").unwrap_or(1).max(1);
        // HarmonicAssembly = EigenOrHarmonicAnalysis(); MassAssembly the same
        // in a steady run.
        let mass_assembly = p.logical("eigen analysis") == Some(true);
        let displace_on = p.logical("displace mesh") == Some(true);
        if displace_on {
            ctx.info(CALLER, "Returning the mesh to its reference position", 4);
            displace(ctx, -1.0);
        }
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for _ in 0..maxiter {
            ctx.default_initialize()?;
            for &e in &elems {
                if ctx.mesh.element(e).etype.0 / 100 != 2 {
                    continue;
                }
                let (stiff, force, mass) = element_matrix(ctx, e, mass_assembly)?;
                let n = stiff.len().isqrt();
                let ls = elmer_core::LocalSystem {
                    n,
                    stiff,
                    mass: None,
                    damp: None,
                    force,
                };
                ctx.default_update(&ls, e)?;
                if let Some(m) = mass {
                    ctx.default_update_mass(&m, e)?;
                }
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        ctx.default_finish()?;
        if displace_on {
            ctx.info(CALLER, "Displacing the mesh with computed displacement field", 4);
            displace(ctx, 1.0);
        }
        Ok(())
    }
}

/// `BeamStiffnessMatrix( Element, n, nd+nb, nb, ..., MassAssembly,
/// HarmonicAssembly )` on an active p element: the p basis with its line
/// bubble (`LineBubblePBasis`) on `LocalNodes = (0, L)` and `GaussPoints(
/// Element )`.
fn element_matrix(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    mass: bool,
) -> Result<(Vec<f64>, Vec<f64>, Option<Vec<f64>>), SolverError> {
    let el = ctx.mesh.element(e);
    if el.nodes.len() > 2 {
        return Err(SolverError::fatal(
            "BeamStiffnessMatrix",
            "Only 2-node background meshes supported currently",
        ));
    }
    let d = ctx
        .solver_dofs()
        .ok_or_else(|| unsupported("an element definition other than p:1 b:1"))?;
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let nb = d.local_bubbles(e);
    if slots.len() != 2 || nb != 1 || d.element_nodes(e) != el.nodes {
        return Err(unsupported("an element definition other than p:1 b:1"));
    }
    let bp = ctx.body_params(e);
    let mat = bp
        .and_then(|b| b.material)
        .ok_or_else(|| SolverError::fatal("BeamStiffnessMatrix", "no material"))?;
    if mass && mat.get("rayleigh damping beta").is_some() {
        ctx.warn(
            "BeamStiffnessMatrix",
            "Only mass-proportional damping, neglecting Rayleigh Damping Beta = ...",
        );
    }
    let inp = beam_input(ctx, e, mat, bp.and_then(|b| b.body_force), mass)?;
    let basis_fn = d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
    let points: Vec<(f64, f64)> = d
        .element_rule(e)
        .map_err(|m| SolverError::fatal("GaussPoints", m))?
        .iter()
        .map(|q| (q.uvw[0], q.weight))
        .collect();
    let etype = el.etype;
    let basis = |u: f64, l: f64| -> Result<([f64; 3], [f64; 3], f64), ShellError> {
        let mut ev = elmer_core::BasisEval::default();
        basis_fn
            .eval(etype, &[[0.0, 0.0, 0.0], [l, 0.0, 0.0]], [u, 0.0, 0.0], &mut ev)
            .map_err(ShellError::Fatal)?;
        if ev.basis.len() < 3 {
            return Err(ShellError::Fatal("ElementInfo: the line bubble is missing".into()));
        }
        Ok((
            [ev.basis[0], ev.basis[1], ev.basis[2]],
            [ev.dbasis_dx[0][0], ev.dbasis_dx[1][0], ev.dbasis_dx[2][0]],
            ev.det_j,
        ))
    };
    let xyz = [ctx.mesh.coord(el.nodes[0]), ctx.mesh.coord(el.nodes[1])];
    let opts = BeamOpts {
        combine_with_shell: false,
        large_deflection: false,
    };
    let out = beam_stiffness(xyz, &inp, &points, &basis, &opts, &[])?;
    Ok((out.stiff, out.force, out.mass))
}
