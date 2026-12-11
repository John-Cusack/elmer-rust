//! `SaveBoundaryValues` (fem/src/modules/SaveData/SaveBoundaryValues.F90):
//! boundary condition keywords as nodal fields.
//!
//! On every visit, for each `Parameter i`:
//! - unless a variable of that name exists, one is created over the nodes
//!   of the boundary elements whose boundary condition has the keyword,
//!   numbered in node order (:120-176);
//! - its values are set boundary element by boundary element, in mesh
//!   order, from the keyword at the element's nodes (`ListGetReal`), so a
//!   node shared by two boundaries keeps the later element's value
//!   (:182-216).

use std::sync::Arc;

use elmer_core::{ElemId, FieldKind, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, Variable};

const CALLER: &str = "SaveBoundaryValues";

pub struct SaveBoundaryValues {
    names: Vec<String>,
}

impl SaveBoundaryValues {
    pub fn from_params(params: &ParamMap) -> Result<Self, SolverError> {
        let names = (1..)
            .map_while(|i| params.string(&format!("parameter {i}")).map(str::to_string))
            .collect();
        Ok(SaveBoundaryValues { names })
    }
}

impl Solver for SaveBoundaryValues {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Creating selected boundary values as fields", 4);
        if self.names.is_empty() {
            ctx.log.warn(CALLER, "No parameters found: No fields will be created");
            return Ok(());
        }
        let nb = ctx.mesh.n_bulk();
        let boundary = || (nb..nb + ctx.mesh.n_boundary()).map(|e| ElemId(e as u32));
        let n_nodes = ctx.mesh.n_nodes();
        // `Valid`: a parameter no boundary has is skipped from then on.
        let mut valid = vec![true; self.names.len()];
        for (no, name) in self.names.iter().enumerate() {
            if ctx.sim.vars.resolve(name).is_some() {
                continue;
            }
            let mut perm = vec![NO_DOF; n_nodes];
            for e in boundary() {
                if ctx.bc_params(e).is_some_and(|p| p.get(name).is_some()) {
                    for &node in ctx.mesh.element(e).nodes {
                        perm[node as usize] = 0;
                    }
                }
            }
            let mut j = 0u32;
            for p in perm.iter_mut().filter(|p| **p != NO_DOF) {
                *p = j;
                j += 1;
            }
            if j == 0 {
                ctx.log.warn(CALLER, &format!("Parameter {name} not present in any material"));
                valid[no] = false;
                continue;
            }
            ctx.info(CALLER, &format!("Parameter > {name} < defined with {j} dofs"), 4);
            let var = Variable::new(name, FieldKind::Nodal, 1, Some(Arc::from(perm)), vec![0.0; j as usize]);
            ctx.sim.vars.add(var)?;
        }
        for (no, name) in self.names.iter().enumerate() {
            if !valid[no] {
                continue;
            }
            let Some(id) = ctx.sim.vars.id(name) else { continue };
            let perm = ctx.sim.vars.by_id(id).perm.clone();
            for e in boundary() {
                let nodes = ctx.mesh.element(e).nodes.to_vec();
                if let Some(perm) = &perm {
                    if nodes.iter().any(|&n| perm[n as usize] == NO_DOF) {
                        continue;
                    }
                }
                let Some(p) = ctx.bc_params(e) else { continue };
                let Some(values) = ctx.real_at_nodes(p, name, e)? else { continue };
                let var = ctx.sim.vars.by_id_mut(id);
                for (&n, v) in nodes.iter().zip(values) {
                    let k = match &perm {
                        Some(perm) => perm[n as usize] as usize,
                        None => n as usize,
                    };
                    var.values[k] = v;
                }
                var.values_changed = true;
            }
        }
        Ok(())
    }
}
