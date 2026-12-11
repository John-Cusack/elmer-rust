//! `VorticitySolver` (VorticitySolver.F90): the Galerkin projection of the
//! curl of a vector field `v` onto the nodal basis, `M w_i = (N, (curl v)_i)`.
//! In 2D the solver's own variable is the z component; in 3D the three
//! components are solved one by one with the same mass matrix into the
//! exported `F[Vorticity:3]` (`Vorticity Result Variable`).
//!
//! Ported: `Vorticity Variable` / `Target Variable` (default `Velocity`),
//! `Vorticity Result Variable`, `Calculate Abs` (the variable only, as the
//! Fortran never fills it) and the axisymmetric weighting. Refused:
//! `Constant Bulk Matrix`, and a solver element with dofs beyond the nodes.

use elmer_core::{normalize_key, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::divergence::{local_component, sum_prod, sum_prod_d};

/// `Procedure = "VorticitySolver" "VorticitySolver"`.
pub const VORTICITY_PROCEDURE: (&str, &str) = ("VorticitySolver", "VorticitySolver");

const CALLER: &str = "VorticitySolver";

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(VORTICITY_PROCEDURE.0, VORTICITY_PROCEDURE.1, vorticity_factory);
}

pub fn vorticity_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(VorticitySolver))
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `NextFreeKeyword('Exported Variable', SolverParams)`.
fn next_exported(p: &ParamMap) -> String {
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    format!("Exported Variable {k}")
}

/// `VorticitySolver_Init` (VorticitySolver.F90:298-345): without a
/// `Variable`, the 2D `Vorticity` (or `Curl <var>`) variable, or in 3D the
/// exported `F[<name>:3]` with the scratch `-nooutput vorticity_temp`;
/// `Calculate Abs` exports `<name>_abs`; time derivative order 0 and the
/// default linear system (CG, ILU0, 500 iterations, 1e-8). `dim` is
/// `CoordinateSystemDimension()`; for another dimension the section is left
/// without a variable and the solve stops with the Fortran's fatal. Call it
/// on the solver section before the variables are created.
pub fn vorticity_defaults(p: &mut ParamMap, dim: usize) {
    let vor_name = match p.string("vorticity variable") {
        Some(v) => format!("Curl {}", v.trim()),
        None => "Vorticity".to_string(),
    };
    if p.get("variable").is_none() {
        p.insert("Variable DOFs", Value::Integer(vec![1]));
        match dim {
            2 => {
                p.insert("Variable", Value::Str(vor_name.clone()));
            }
            3 => {
                p.insert("Exported Variable 1", Value::Str(format!("F[{vor_name}:3]")));
                p.insert("Vorticity Result Variable", Value::Str("F".into()));
                p.insert("Variable", Value::Str("-nooutput vorticity_temp".into()));
            }
            _ => return,
        }
    }
    if p.logical("calculate abs") == Some(true) {
        let key = next_exported(p);
        p.insert(&key, Value::Str(format!("{vor_name}_abs")));
    }
    p.insert("Time derivative order", Value::Integer(vec![0]));
    add_new(p, "Linear System Solver", Value::Str("Iterative".into()));
    add_new(p, "Linear System Iterative Method", Value::Str("cg".into()));
    add_new(p, "Linear System Preconditioning", Value::Str("ILU0".into()));
    add_new(p, "Linear System Max Iterations", Value::Integer(vec![500]));
    add_new(p, "Linear System Convergence Tolerance", Value::real(1.0e-8));
}

/// `CoordinateSystemDimension()` from the Simulation section, with whether
/// the system is axi- or cylindric symmetric.
pub(crate) fn coordinate_dimension(sim: &dyn Params, mesh_dim: usize) -> (usize, bool) {
    let cs = sim
        .string("coordinate system")
        .map(normalize_key)
        .unwrap_or_else(|| "cartesian".into());
    let csymmetry = cs.starts_with("axi") || cs.starts_with("cylindric symmetric");
    let dim = if csymmetry || cs.contains("2d") {
        2
    } else if cs.contains("3d") {
        3
    } else {
        mesh_dim
    };
    (dim, csymmetry)
}

pub struct VorticitySolver;

impl Solver for VorticitySolver {
    fn init(&mut self, _ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Computing the vorticity field", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let (dim, csymmetry) = coordinate_dimension(ctx.simulation_params(), ctx.mesh.dim());
        if dim != 2 && dim != 3 {
            // VorticitySolver_Init's fatal.
            return Err(SolverError::fatal(
                "VortictySolver_init",
                "Vorticity computation makes sense only in 2D and 3D",
            ));
        }
        // VorticitySolver.F90:80-81.
        let Some(var) = ctx.primary() else {
            return Ok(());
        };
        if var.perm.is_some_and(|p| p.iter().all(|&s| s == NO_DOF)) {
            return Ok(());
        }
        let primary_dofs = var.dofs;
        let p = ctx.params().clone();
        // VorticitySolver.F90:85-104: the result variable and its size.
        let (dofs, result) = match dim {
            2 => {
                if primary_dofs != 1 {
                    return Err(SolverError::fatal(CALLER, "Vorticity should have 1 component in 2D"));
                }
                (1, None)
            }
            3 => {
                let name = p.string("vorticity result variable").unwrap_or("Vorticity").trim().to_string();
                let v = ctx.sim.vars.get(&name).ok_or_else(|| {
                    SolverError::fatal(CALLER, format!("Vorticity Result Variable is missing: {name}"))
                })?;
                if v.dofs != 3 {
                    return Err(SolverError::fatal(CALLER, "Vorticity should have 3 components in 3D"));
                }
                (3, Some(name))
            }
            _ => unreachable!("checked above"),
        };
        let var_name = p
            .string("vorticity variable")
            .or_else(|| p.string("target variable"))
            .unwrap_or("Velocity")
            .trim()
            .to_string();
        if p.logical("constant bulk matrix") == Some(true) {
            return Err(SolverError::Unsupported("VorticitySolver: Constant Bulk Matrix".into()));
        }

        let t0 = std::time::Instant::now();
        ctx.default_initialize()?;
        if ctx.sim.backends.fe.is_none() {
            return Err(SolverError::NotWired("basis and quadrature (elmer-fe)".into()));
        }
        // ForceVectors(:, 1:Dofs-1): the 2nd and 3rd right-hand sides.
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut forces: Vec<Vec<f64>> = vec![vec![0.0; n_rows]; dofs - 1];

        // BulkAssembly (VorticitySolver.F90:192-283).
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut ev = elmer_core::BasisEval::default();
        let mut slots = Vec::new();
        for &e in &elems {
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let etype = el.etype;
            let n = nodes.len();
            ctx.element_slots(e, &mut slots);
            if slots.len() != n {
                return Err(SolverError::Unsupported(
                    "VorticitySolver: a solver element with dofs beyond its nodes".into(),
                ));
            }
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let comp = |k: usize| format!("{var_name} {k}");
            let vx = local_component(ctx, &comp(1), &nodes);
            let vy = local_component(ctx, &comp(2), &nodes);
            let vz = local_component(ctx, &comp(3), &nodes);
            let mut ls = LocalSystem::zeros(n);
            let mut force = vec![vec![0.0f64; n]; dofs];
            let fe = ctx.sim.backends.fe.as_ref().expect("checked above");
            for qp in fe.quadrature.gauss_points(etype, None) {
                fe.basis
                    .eval(etype, &xyz, qp.uvw, &mut ev)
                    .map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let mut weight = qp.weight * ev.det_j;
                if csymmetry {
                    weight *= sum_prod(&ev.basis, xyz.iter().map(|c| c[0]));
                }
                for p in 0..n {
                    for q in 0..n {
                        ls.stiff[p * n + q] += weight * ev.basis[q] * ev.basis[p];
                    }
                }
                // GradV(1:dim) = MATMUL( V(1:nd), dBasisdx(1:nd,1:dim) ).
                let grad = |v: &[f64]| {
                    let mut g = [0.0f64; 3];
                    for (i, gi) in g.iter_mut().enumerate().take(dim) {
                        *gi = sum_prod_d(&ev.dbasis_dx, i, v);
                    }
                    g
                };
                let (gx, gy, gz) = (grad(&vx), grad(&vy), grad(&vz));
                let curl = if dofs == 1 {
                    vec![gy[0] - gx[1]]
                } else {
                    vec![gz[1] - gy[2], gx[2] - gz[0], gy[0] - gx[1]]
                };
                for (f, c) in force.iter_mut().zip(&curl) {
                    for p in 0..n {
                        f[p] += ev.basis[p] * weight * c;
                    }
                }
            }
            ls.force.copy_from_slice(&force[0]);
            ctx.default_update(&ls, e)?;
            // DefaultUpdateForce of the 2nd and 3rd components.
            for (g, f) in forces.iter_mut().zip(&force[1..]) {
                for (p, &s) in slots.iter().enumerate() {
                    if s != NO_DOF {
                        g[s as usize] += f[p];
                    }
                }
            }
        }
        ctx.default_finish_bulk_assembly()?;
        // No flux BCs.
        ctx.default_finish_boundary_assembly()?;
        ctx.info(CALLER, &format!(" Assembly Time: {}", t0.elapsed().as_secs_f64()), 5);

        let t1 = std::time::Instant::now();
        let tot_norm = match result {
            None => ctx.default_solve()?,
            Some(name) => {
                // VorticitySolver.F90:141-158: one component at a time, each
                // solve starting from the previous component's solution.
                let save_rhs = ctx.system().map(|s| s.rhs.clone());
                let mut tot = 0.0;
                for i in 0..dofs {
                    if i > 0 {
                        if let Some(s) = ctx.system_mut() {
                            s.rhs = std::mem::take(&mut forces[i - 1]);
                        }
                    }
                    let u = ctx.default_solve()?;
                    tot += u * u;
                    let sol = ctx.primary().map(|v| v.values.to_vec()).unwrap_or_default();
                    let rows = n_rows.min(sol.len());
                    let out = ctx
                        .sim
                        .vars
                        .get_mut(&name)
                        .ok_or_else(|| SolverError::fatal(CALLER, format!("Vorticity Result Variable is missing: {name}")))?;
                    for (j, &x) in sol.iter().enumerate().take(rows) {
                        if let Some(o) = out.values.get_mut(dofs * j + i) {
                            *o = x;
                        }
                    }
                    out.values_changed = true;
                }
                if let (Some(s), Some(r)) = (ctx.system_mut(), save_rhs) {
                    s.rhs = r;
                }
                let tot = tot.sqrt();
                // Solver % Variable % Norm = TotNorm.
                let primary = ctx.variable_name().unwrap_or_default().to_string();
                if let Some(id) = ctx.sim.vars.id(&primary) {
                    ctx.sim.vars.by_id_mut(id).conv.norm = tot;
                }
                tot
            }
        };
        ctx.info(CALLER, &format!(" Solution Time: {}", t1.elapsed().as_secs_f64()), 5);
        ctx.info(CALLER, &format!(" Result Norm: {tot_norm}"), 4);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn init_in_3d_exports_the_three_components() {
        let mut p = ParamMap::new();
        p.insert("Calculate Abs", Value::Logical(true));
        p.insert("Linear System Iterative Method", Value::Str("BiCGStab".into()));
        vorticity_defaults(&mut p, 3);
        assert_eq!(p.string("variable"), Some("-nooutput vorticity_temp"));
        assert_eq!(p.integer("variable dofs"), Some(1));
        assert_eq!(p.string("exported variable 1"), Some("F[Vorticity:3]"));
        assert_eq!(p.string("exported variable 2"), Some("Vorticity_abs"));
        assert_eq!(p.string("vorticity result variable"), Some("F"));
        assert_eq!(p.integer("time derivative order"), Some(0));
        // ListAddNew: the section's own choice stays.
        assert_eq!(p.string("linear system iterative method"), Some("BiCGStab"));
        assert_eq!(p.string("linear system preconditioning"), Some("ILU0"));
        assert_eq!(p.real("linear system convergence tolerance"), Some(1.0e-8));
    }

    #[test]
    fn init_in_2d_names_the_variable() {
        let mut p = ParamMap::new();
        p.insert("Vorticity Variable", Value::Str("Flow".into()));
        vorticity_defaults(&mut p, 2);
        assert_eq!(p.string("variable"), Some("Curl Flow"));
        assert!(p.get("exported variable 1").is_none());
        let mut q = ParamMap::new();
        q.insert("Variable", Value::Str("W".into()));
        vorticity_defaults(&mut q, 3);
        assert_eq!(q.string("variable"), Some("W"));
        assert!(q.get("exported variable 1").is_none());
        let mut r = ParamMap::new();
        vorticity_defaults(&mut r, 1);
        assert!(r.get("variable").is_none());
    }

    #[test]
    fn coordinate_dimension_follows_the_system() {
        let mut s = ParamMap::new();
        s.insert("Coordinate System", Value::Str("Cartesian 3D".into()));
        assert_eq!(coordinate_dimension(&s, 2), (3, false));
        s.insert("Coordinate System", Value::Str("Axi Symmetric".into()));
        assert_eq!(coordinate_dimension(&s, 3), (2, true));
        assert_eq!(coordinate_dimension(&ParamMap::new(), 2), (2, false));
    }
}
