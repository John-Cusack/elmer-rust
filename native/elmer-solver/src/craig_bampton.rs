//! `CraigBamptonSolver` (fem/src/modules/CraigBamptonSolver.F90): the
//! Craig-Bampton reduction of an elasticity solver (`Elasticity Solver
//! Name`, its `Equation`) that ran an eigen analysis together with a
//! constraint modes analysis. The component modes are the eigenvectors
//! (their real parts) followed by the constraint modes; the reduced
//! stiffness and mass are `Ahat(l,k) = x_l . (A x_k)` with `A` the bulk
//! stiffness (`A % BulkValues`) and the bulk mass (`A % BulkMassValues`),
//! written list-directed to `ReducedStiff.dat` and `ReducedMass.dat`.
//! `ReductionHeader.dat` gets the numbers of modes and
//! `ReductionIndeces.dat` the rows of the constraint dofs; with `Save
//! Reduction Basis` the modes go to `ReductionModes.dat`. `Calculate Matrix
//! Norm` stores the Frobenius norm of the reduced stiffness in the solver's
//! global variable (`<equation>_var`, made by `_init`).
//!
//! As in the Fortran, the products run through the elasticity solver's
//! variable (`x => EVar % Values`), which is left holding the last mode.
//! Refused: `Save Reduction Matrix = False`, where the Fortran deallocates
//! a matrix it never allocated.

use std::fmt::Write as _;

use elmer_core::{normalize_key, ParamMap, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::{es, i2s};
use crate::solver::{Solver, SolverCtx, SolverRegistry};

const CALLER: &str = "CraigBamptonSolver";

/// `Procedure = "CraigBamptonSolver" "CraigBamptonSolver"`.
pub const PROCEDURE: (&str, &str) = ("CraigBamptonSolver", "CraigBamptonSolver");

pub fn register(reg: &mut SolverRegistry) {
    reg.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(CraigBampton)));
}

/// `CraigBamptonSolver_init`: with `Calculate Matrix Norm`, the variable
/// `-nooutput -global <equation>_var` unless the section names one.
pub fn solver_defaults(p: &mut ParamMap) {
    if p.logical("calculate matrix norm") == Some(true) && p.get("variable").is_none() {
        let name = p.string("equation").unwrap_or("").trim().to_string();
        p.insert("Variable", Value::Str(format!("-nooutput -global {name}_var")));
    }
}

struct CraigBampton;

/// `FrobeniusNorm( A, n )`: row by row.
fn frobenius(a: &[Vec<f64>]) -> f64 {
    let mut norm = 0.0;
    for row in a {
        for &v in row {
            norm += v.powi(2);
        }
    }
    norm.sqrt()
}

impl Solver for CraigBampton {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Performing Craig-Bampton model reduction", 4);
        let params = ctx.params().clone();
        let name = params
            .string("elasticity solver name")
            .map(normalize_key)
            .ok_or_else(|| SolverError::fatal(CALLER, "> Elasticity Solver Name < not given!"))?;
        let six = ctx
            .sim
            .slots
            .iter()
            .position(|s| s.params.string("equation").map(normalize_key).as_deref() == Some(name.as_str()))
            .ok_or_else(|| SolverError::fatal(CALLER, format!("No solver with Equation name: {name}")))?;
        let es_slot = &ctx.sim.slots[six];
        let sys = es_slot.system.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "Matrix not associated!"))?;
        let (bulk, _) = es_slot
            .saved_bulk
            .as_ref()
            .ok_or_else(|| SolverError::fatal(CALLER, "Bulk values of matrix not associated!"))?;
        let mut stiff = sys.matrix.clone();
        stiff.values.clone_from(bulk);
        let mass = es_slot.saved_bulk_mass.as_ref().map(|m| {
            let mut a = sys.matrix.clone();
            a.values.clone_from(m);
            a
        });
        let nrows = sys.matrix.nrows;
        let index: Vec<i32> = es_slot.cmodes.as_ref().map(|m| m.index.clone()).unwrap_or_default();
        let id = es_slot.variable.ok_or_else(|| SolverError::fatal(CALLER, "the elasticity solver has no variable"))?;
        let (dofs, perm, n_eigen, eigen, constraint) = {
            let v = ctx.sim.vars.by_id(id);
            let eigen: Vec<Vec<f64>> = v.eigen_vectors.iter().map(|e| e.iter().map(|c| c.re).collect()).collect();
            (v.dofs.max(1), v.perm.clone(), v.eigen_values.len(), eigen, v.constraint_modes.clone())
        };
        if n_eigen == 0 {
            return Err(SolverError::fatal(CALLER, "Number of eigenmodes is zero!"));
        }
        ctx.info(CALLER, &format!("Number of eigen modes: {}", i2s(n_eigen as i64)), 7);
        let n_constraint = ctx.sim.slots[six].cmodes.as_ref().map_or(0, |m| m.count);
        ctx.info(CALLER, &format!("Number of constraint modes: {}", i2s(n_constraint as i64)), 7);
        let n_comp = n_eigen + n_constraint;
        let mode = |k: usize| -> Result<&[f64], SolverError> {
            let v = if k < n_eigen { eigen.get(k) } else { constraint.get(k - n_eigen) };
            v.map(Vec::as_slice).ok_or_else(|| SolverError::fatal(CALLER, format!("component mode {} missing", k + 1)))
        };
        let write = |ctx: &SolverCtx<'_>, file: &str, text: String| {
            if let Err(e) = std::fs::write(file, text) {
                ctx.warn(CALLER, &format!("could not write {file}: {e}"));
            }
        };

        // SaveReductionDofs.
        ctx.info(CALLER, "Saving information on the reduction basis to: ReductionHeader.dat", 7);
        write(ctx, "ReductionHeader.dat", format!("{n_eigen}\n{n_constraint}\n"));
        ctx.info(CALLER, "Saving Constraint Modes Indeces to: ReductionIndeces.dat", 7);
        let mut text = String::new();
        for (i, &j) in index.iter().enumerate().take(nrows) {
            if j != 0 {
                let _ = writeln!(text, "{}", i + 1);
            }
        }
        write(ctx, "ReductionIndeces.dat", text);

        if params.logical("save reduction basis") == Some(true) {
            // SaveReductionBasis: per node, its index once per mode followed
            // by the mode's components.
            ctx.info(CALLER, "Saving the actual component modes to: ReductionModes.dat", 7);
            let mut text = String::new();
            for i in 0..ctx.mesh.n_nodes() {
                let j = match &perm {
                    Some(p) => match p.get(i) {
                        Some(&j) if j != elmer_core::NO_DOF => j as usize,
                        _ => continue,
                    },
                    None => i,
                };
                for k in 0..n_comp {
                    let _ = write!(text, "{}", i + 1);
                    let m = mode(k)?;
                    for l in 0..dofs {
                        text.push_str(&es(m[dofs * j + l], 16, 7));
                    }
                }
                text.push_str(" \n");
            }
            write(ctx, "ReductionModes.dat", text);
        }

        if params.logical("save reduction matrix") == Some(false) {
            return Err(SolverError::Unsupported(
                "Save Reduction Matrix = False (CraigBamptonSolver deallocates an unallocated Ahat)".into(),
            ));
        }
        let mut last: Option<Vec<f64>> = None;
        let mut ax = vec![0.0; nrows];
        for matrix_no in 1..=2 {
            let (a, file) = if matrix_no == 1 {
                ctx.info(CALLER, "Generating the reduced stiffness matrix", 5);
                (&stiff, "ReducedStiff.dat")
            } else {
                let Some(m) = mass.as_ref() else {
                    ctx.warn(CALLER, "Bulk mass values not present!");
                    continue;
                };
                ctx.info(CALLER, "Generating the reduced mass matrix", 5);
                (m, "ReducedMass.dat")
            };
            let mut ahat = vec![vec![0.0; n_comp]; n_comp];
            for k in 0..n_comp {
                let x = mode(k)?;
                crate::matvec::crs_matrix_vector_multiply(a, dofs, x, &mut ax);
                for (l, row) in ahat.iter_mut().enumerate() {
                    let x = mode(l)?;
                    // `SUM( x * Ax )`.
                    let mut s = 0.0;
                    for (xi, ai) in x.iter().zip(&ax) {
                        s += xi * ai;
                    }
                    row[k] = s;
                }
            }
            last = Some(mode(n_comp - 1)?.to_vec());
            // SaveReductionMatrix: one row per record, list-directed.
            ctx.info(CALLER, &format!("Saving the reduction matrix to: {file}"), 7);
            let text: String = ahat
                .iter()
                .map(|row| row.iter().map(|&v| elmer_saveio::fortran::list_real(v)).collect::<String>() + "\n")
                .collect();
            write(ctx, file, text);
            if params.logical("calculate matrix norm") == Some(true) {
                let norm = frobenius(&ahat);
                let what = if matrix_no == 1 {
                    if let Some(v) = ctx.primary_mut() {
                        v.values.fill(norm);
                    }
                    let own = ctx.sim.slots[ctx.slot].variable;
                    if let Some(own) = own {
                        ctx.sim.vars.by_id_mut(own).conv.norm = norm;
                    }
                    "stiffness"
                } else {
                    "mass"
                };
                ctx.info(CALLER, &format!("Matrix norm for reduced {what} matrix: {}", es(norm, 15, 6)), 5);
            }
        }
        // `x => EVar % Values`: the variable keeps the last mode multiplied.
        if let Some(x) = last {
            let v = ctx.sim.vars.by_id_mut(id);
            v.values = x;
            v.values_changed = true;
        }
        ctx.info(CALLER, "All done for now", 5);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn init_adds_the_global_norm_variable() {
        let mut p = ParamMap::new();
        p.insert("Equation", Value::Str("CB".into()));
        p.insert("Calculate Matrix Norm", Value::Logical(true));
        solver_defaults(&mut p);
        assert_eq!(p.string("variable"), Some("-nooutput -global CB_var"));
        // A given variable stays.
        let mut q = ParamMap::new();
        q.insert("Variable", Value::Str("x".into()));
        q.insert("Calculate Matrix Norm", Value::Logical(true));
        solver_defaults(&mut q);
        assert_eq!(q.string("variable"), Some("x"));
    }

    #[test]
    fn frobenius_norm_of_a_small_matrix() {
        let a = vec![vec![3.0, 0.0], vec![0.0, 4.0]];
        assert_eq!(frobenius(&a), 5.0);
    }
}
