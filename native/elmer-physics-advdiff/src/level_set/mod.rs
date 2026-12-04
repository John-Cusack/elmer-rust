// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! Elmer's level-set module (`fem/src/modules/LevelSet/`):
//!
//! * [`solver`]: `LevelSetSolver` (LevelSetSolver.F90), the stabilized
//!   advection of the level-set function by `Levelset Velocity i` and the
//!   normal speed `Levelset Flux`;
//! * [`distance`]: `LevelSetDistance` (LevelSetDistance.F90), the zero
//!   level extracted as line segments of the elements' triangles (saved to
//!   `Filename`) and the function reinitialised to the signed distance;
//! * [`integrate`]: `LevelSetIntegrate` (LevelSetIntegrate.F90), the
//!   inside area, interface length and centre by smoothed Heaviside and
//!   delta functions, and the `Conserve Volume` correction;
//! * [`curvature`]: `LevelSetCurvature` (LevelSetCurvature.F90), the
//!   curvature as the L2 projection of the divergence of the unit normal;
//! * [`timestep`]: `LevelSetTimestep` (LevelSetTimestep.F90), the
//!   `Real Procedure` for `Timestep Size` that keeps the Courant number of
//!   the interface below `LevelSet Courant Number`.
//!
//! Refused: the residual-free bubbles of `LevelSetSolver` (`Stabilize =
//! False`), `Levelset Convect` of LevelSetDistance, coordinate systems
//! other than Cartesian, and partitioned runs of LevelSetDistance (which the
//! Fortran only runs when compiled without its `#if 0` MPI block) and
//! LevelSetIntegrate.

pub mod curvature;
pub mod distance;
pub mod integrate;
pub mod solver;
pub mod timestep;

use elmer_core::{normalize_key, ElemId, ElementType, ParamMap, Params, Value, NO_DOF};
use elmer_fe::{CoordinateKind, CoordinateSystem};
use elmer_solver::{SolverCtx, SolverError, SolverRegistry, Variable};

/// The library of the procedures.
pub const LIBRARY: &str = "LevelSet";
pub const SOLVER_PROCEDURE: (&str, &str) = (LIBRARY, "LevelSetSolver");
pub const DISTANCE_PROCEDURE: (&str, &str) = (LIBRARY, "LevelSetDistance");
pub const INTEGRATE_PROCEDURE: (&str, &str) = (LIBRARY, "LevelSetIntegrate");
pub const CURVATURE_PROCEDURE: (&str, &str) = (LIBRARY, "LevelSetCurvature");
/// The `Real Procedure` of `Timestep Size` (or the obsolete `Timestep
/// Function`).
pub const TIMESTEP_FUNCTION: (&str, &str) = (LIBRARY, "LevelSetTimestep");

/// `AEPS` of Types.F90.
pub(crate) const AEPS: f64 = 10.0 * f64::EPSILON;

/// Registers the four solver procedures of the module.
pub fn register(registry: &mut SolverRegistry) {
    registry.register(SOLVER_PROCEDURE.0, SOLVER_PROCEDURE.1, solver::factory);
    registry.register(DISTANCE_PROCEDURE.0, DISTANCE_PROCEDURE.1, distance::factory);
    registry.register(INTEGRATE_PROCEDURE.0, INTEGRATE_PROCEDURE.1, integrate::factory);
    registry.register(CURVATURE_PROCEDURE.0, CURVATURE_PROCEDURE.1, curvature::factory);
}

/// Whether `p` is a `LevelSetIntegrate` section.
pub fn is_integrate_section(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p).is_some_and(|(lib, entry)| {
        let lib = lib.rsplit('/').next().unwrap_or(&lib).to_string();
        let lib = lib.strip_suffix(".so").unwrap_or(&lib);
        lib.eq_ignore_ascii_case(INTEGRATE_PROCEDURE.0) && entry.eq_ignore_ascii_case(INTEGRATE_PROCEDURE.1)
    })
}

/// `LevelSetIntegrate_init`: `ListAddNewString(Params, 'Variable',
/// '-nooutput LevelsetIntegVar')`.
pub fn integrate_defaults(p: &mut ParamMap) {
    if p.get("variable").is_none() {
        p.insert("Variable", Value::Str("-nooutput LevelsetIntegVar".into()));
    }
}

/// `CoordinateSystemDimension()`, refusing the coordinate systems whose
/// branches (`Coordinates == AxisSymmetric`, `CurrentCoordinateSystem() /=
/// Cartesian`) are not ported.
pub(crate) fn cartesian_dim(ctx: &SolverCtx<'_>, caller: &str) -> Result<usize, SolverError> {
    let keyword = ctx.simulation_params().string("coordinate system");
    let cs = CoordinateSystem::from_keyword(keyword, ctx.mesh.dim()).ok_or_else(|| {
        SolverError::fatal(caller, format!("Unknown Coordinate System: {}", keyword.unwrap_or("")))
    })?;
    if cs.kind != CoordinateKind::Cartesian {
        return Err(SolverError::Unsupported(format!(
            "{caller}: Coordinate System = {} (only Cartesian coordinates are ported)",
            keyword.unwrap_or("")
        )));
    }
    Ok(cs.dim)
}

/// An element's type, nodes and node coordinates.
pub(crate) fn element_geometry(ctx: &SolverCtx<'_>, e: ElemId) -> (ElementType, Vec<u32>, Vec<[f64; 3]>) {
    let el = ctx.mesh.element(e);
    let nodes = el.nodes.to_vec();
    let xyz = nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    (el.etype, nodes, xyz)
}

/// `Var % Perm(node)` as a 0-based slot, `None` where it is zero.
pub(crate) fn slot_of(perm: Option<&[u32]>, node: u32) -> Option<usize> {
    match perm {
        Some(p) => p.get(node as usize).copied().filter(|&s| s != NO_DOF).map(|s| s as usize),
        None => Some(node as usize),
    }
}

/// `Values( Perm(NodeIndexes) )` of a scalar variable. The Fortran reads
/// `Values(0)` at a node without a slot; that is refused here.
pub(crate) fn values_at(
    values: &[f64],
    perm: Option<&[u32]>,
    nodes: &[u32],
    caller: &str,
    name: &str,
) -> Result<Vec<f64>, SolverError> {
    nodes
        .iter()
        .map(|&n| {
            slot_of(perm, n).and_then(|s| values.get(s).copied()).ok_or_else(|| {
                SolverError::fatal(caller, format!("variable {name} has no value at node {}", n + 1))
            })
        })
        .collect()
}

/// The level-set variable named by `key` of the solver section (`Surface`
/// by default), with a copy of its permutation.
pub(crate) fn level_set_variable<'a>(ctx: &'a SolverCtx<'_>, key: &str) -> (String, Option<&'a Variable>) {
    let name = ctx
        .params()
        .string(key)
        .map(normalize_key)
        .unwrap_or_else(|| "surface".to_string());
    let v = ctx.sim.vars.get(&name);
    (name, v)
}

/// `SUM( a(1:n) * b(1:n) )`, summed from the first element.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b) {
        s += x * y;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integrate_init_adds_its_variable_once() {
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("\"LevelSet\" \"LevelSetIntegrate\"".into()));
        assert!(is_integrate_section(&p));
        integrate_defaults(&mut p);
        assert_eq!(p.string("variable"), Some("-nooutput LevelsetIntegVar"));
        p.insert("Variable", Value::Str("Mine".into()));
        integrate_defaults(&mut p);
        assert_eq!(p.string("variable"), Some("Mine"));
    }

    #[test]
    fn values_at_refuses_a_missing_slot() {
        let perm = [1u32, NO_DOF, 0];
        let v = [10.0, 20.0];
        assert_eq!(values_at(&v, Some(&perm), &[0, 2], "t", "x").unwrap(), vec![20.0, 10.0]);
        assert!(values_at(&v, Some(&perm), &[1], "t", "x").is_err());
    }
}
