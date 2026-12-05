//! `Shell_With_NormalSolver/CylinderNormalSolver.F90`: `NormalSolver`, the
//! modified copy of fem/src/modules/NormalSolver.F90 that projects the
//! normal of the cylinder `x^2 + (z - 1)^2 = 1` instead of the elements'
//! `NormalVector`: `Normal = (x, 0, z - 1) / |.|` at each integration
//! point (CylinderNormalSolver.F90:212-217), L2-projected on the nodes one
//! component at a time on the same mass matrix, then scaled to unit length
//! at each node into `Normals Result Variable`.
//!
//! [`init_section`] is `NormalSolver_Init`.
//! Refused: `Constant Bulk Matrix`, `Set Dirichlet Conditions`, a
//! `Normals Result Variable` the case does not export, and the
//! axisymmetric coordinate systems.

use elmer_core::{BasisEval, ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "NormalSolver";

/// `NormalSolver_Init` (CylinderNormalSolver.F90:283-309).
pub fn init_section(p: &mut ParamMap) {
    if p.get("variable").is_none() {
        p.insert("Variable", Value::Str("-nooutput nrm_temp".into()));
    }
    if p.get("normals result variable").is_none() {
        p.insert("Normals Result Variable", Value::Str("Normals".into()));
        p.insert("Exported Variable 1", Value::Str("Normals[Normals:2]".into()));
    }
    p.insert("Time derivative order", Value::Integer(vec![0]));
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(CylinderNormal))
}

struct CylinderNormal;

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER} (CylinderNormalSolver): {}", m.into()))
}

impl Solver for CylinderNormal {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Computing the normals", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let p = ctx.params().clone();
        for k in ["constant bulk matrix", "set dirichlet conditions"] {
            if p.logical(k) == Some(true) {
                return Err(unsupported(format!("'{k}'")));
            }
        }
        let coord = ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key).unwrap_or_default();
        if coord.contains("symmetric") {
            return Err(unsupported("the axisymmetric coordinate systems"));
        }
        // CoordinateSystemDimension().
        let dim = match coord.as_str() {
            "cartesian 1d" => 1,
            "cartesian 2d" => 2,
            "cartesian 3d" => 3,
            _ => ctx.mesh.dim(),
        };
        let Some(prim) = ctx.primary() else { return Ok(()) };
        let Some(perm) = prim.perm.map(|p| p.to_vec()) else { return Ok(()) };
        if perm.iter().all(|&k| k == NO_DOF) {
            return Ok(());
        }
        let n_rows = prim.values.len();
        let var_name = p
            .string("normals result variable")
            .ok_or_else(|| SolverError::fatal(CALLER, "> Normals Result Variable < not found!"))?
            .to_string();
        let dofs = match ctx.variable(&var_name) {
            Some(v) if v.dofs != dim => return Err(SolverError::fatal(CALLER, "The normals should have DOFs equal to DIM")),
            Some(v) => v.dofs,
            None => return Err(unsupported(format!("Normals Result Variable \"{var_name}\" not exported (DefaultVariableAdd)"))),
        };

        ctx.default_initialize()?;
        let mut forces = vec![vec![0.0f64; n_rows]; dim];
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let cdim = ctx.mesh.dim().max(dim);
        let mut st = elmer_fe::MetricStatus::default();
        let mut be = BasisEval::default();
        let mut idx = Vec::new();
        for &e in &elems {
            let el = ctx.mesh.element(e);
            let etype = el.etype;
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let n = xyz.len();
            let def = elmer_fe::element_type(etype.0).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(ElementType(etype.0), None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let mut local = LocalSystem::zeros(n);
            let mut force = vec![vec![0.0f64; n]; dim];
            for t in 0..rule.len() {
                elmer_fe::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], cdim, &mut st, &mut be)
                    .map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?;
                let b = &be.basis[..n];
                let weight = rule.s[t] * be.det_j;
                for p in 0..n {
                    for q in 0..n {
                        local.stiff[p * n + q] += weight * b[q] * b[p];
                    }
                }
                // Normal = (SUM(x Basis), 0, SUM(z Basis) - 1), normalised.
                let mut sx = 0.0;
                let mut sz = 0.0;
                for (x, bi) in xyz.iter().zip(b) {
                    sx += x[0] * bi;
                }
                for (x, bi) in xyz.iter().zip(b) {
                    sz += x[2] * bi;
                }
                let mut normal = [sx, 0.0, sz - 1.0];
                let len = (normal[0].powi(2) + normal[1].powi(2) + normal[2].powi(2)).sqrt();
                for c in normal.iter_mut() {
                    *c /= len;
                }
                for i in 0..dim {
                    for q in 0..n {
                        force[i][q] += weight * normal[i] * b[q];
                    }
                }
            }
            local.force.copy_from_slice(&force[0]);
            ctx.default_update(&local, e)?;
            // DefaultUpdateForce( FORCE(i,1:nd) ) into ForceVector(:,i).
            ctx.element_dofs(e, &mut idx);
            for i in 0..dim {
                for (q, &d) in idx.iter().enumerate() {
                    if d != NO_DOF {
                        forces[i][d as usize] += force[i][q];
                    }
                }
            }
        }
        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;

        let mut result = vec![0.0f64; n_rows * dofs];
        for (i, f) in forces.iter().enumerate() {
            let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
            sys.rhs.copy_from_slice(f);
            ctx.default_dirichlet()?;
            if let Some(v) = ctx.primary_mut() {
                v.values.iter_mut().for_each(|x| *x = 0.0);
            }
            ctx.default_solve()?;
            let v = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
            for (r, x) in v.values.iter().enumerate() {
                result[dofs * r + i] = *x;
            }
        }
        for r in 0..n_rows {
            let mut nrm = 0.0;
            for j in 0..dim {
                nrm += result[dofs * r + j].powi(2);
            }
            if nrm > 0.0 {
                let nrm = 1.0 / nrm.sqrt();
                for j in 0..dim {
                    result[dofs * r + j] *= nrm;
                }
            }
        }
        let nv = ctx.variable_mut(&var_name).ok_or_else(|| SolverError::fatal(CALLER, "no normals variable"))?;
        if nv.perm.map(|q| q.to_vec()) != Some(perm) || nv.values.len() != result.len() {
            return Err(unsupported("Normals Result Variable on another permutation"));
        }
        nv.values.copy_from_slice(&result);
        Ok(())
    }
}
