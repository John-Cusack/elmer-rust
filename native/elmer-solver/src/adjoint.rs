//! `Solve Adjoint Equation` (DefaultFinish, DefUtils.F90:4160-4228): the
//! solver's last matrix is solved once more with another right-hand side,
//! `Matrix % RhsAdjoint`, into `<var> adjoint`. The source is the `Adjoint
//! Source Name` of the body forces (or boundary conditions), integrated by
//! `AssembleAdjointRhs` (SolverBasics.F90:7176-7282); the constrained dofs
//! get no source, and `<var> adjoint rhs` keeps the right-hand side.
//!
//! The source of a boundary element comes from the body force of its BC's
//! `Body Id`, else from its BC: the first boundary element never takes its
//! BC's (`t > NumberOfBulkElements + 1`), as in the Fortran.

use elmer_core::{ElemId, MeshView, ParamMap, Params, Value};

use crate::error::SolverError;
use crate::solver::SolverCtx;

const CALLER: &str = "AssembleAdjointRhs";

/// `AssembleAdjointRhs( Solver, AdjointRhsName )`: the integrated source,
/// one entry per row of the solver's variable.
fn assemble_adjoint_rhs(ctx: &SolverCtx<'_>, name: &str, n: usize) -> Result<Vec<f64>, SolverError> {
    ctx.info(CALLER, &format!("Integrating source by name: {name}"), 10);
    let model = &ctx.sim.model;
    let has_prefix = |p: &ParamMap| p.0.keys().any(|k| k.starts_with(name));
    if !(model.boundary_conditions.iter().any(has_prefix) || model.body_forces.iter().any(has_prefix)) {
        return Err(SolverError::fatal(CALLER, format!("Could not find any source with name: {name}")));
    }
    let var = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let dofs = var.dofs.max(1);
    let perm: Option<Vec<u32>> = var.perm.map(<[u32]>::to_vec);
    let fe = ctx
        .sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
    let mesh: &dyn MeshView = ctx.mesh;
    let nb = mesh.n_bulk();
    let mut rhs = vec![0.0; n];
    let mut be = elmer_core::BasisEval::default();
    for t in 0..nb + mesh.n_boundary() {
        let e = ElemId(t as u32);
        let el = mesh.element(e);
        // `Element % BodyId`: a boundary element's is its BC's `Body Id`.
        let bc = if t >= nb { model.bc_of_tag(el.tag) } else { None };
        let body_id = if t < nb {
            model.body_of_tag(el.tag).unwrap_or(0)
        } else {
            bc.and_then(|b| model.boundary_conditions[b - 1].integer("body id")).map_or(0, |b| b.max(0) as usize)
        };
        let mut vlist: Option<&ParamMap> = None;
        if body_id > 0 {
            let bf = model.bodies.get(body_id - 1).and_then(|b| b.integer("body force")).unwrap_or(0);
            if bf > 0 {
                vlist = model.body_forces.get(bf as usize - 1);
            }
        }
        if vlist.is_none() {
            // SolverBasics.F90:7228: `t > NumberOfBulkElements + 1`.
            if t > nb {
                vlist = bc.map(|b| &model.boundary_conditions[b - 1]);
            }
            if vlist.is_none() {
                continue;
            }
        }
        let vlist = vlist.expect("checked");
        let nn = el.nodes.len();
        let mut load = vec![0.0; dofs * nn];
        let mut found = false;
        if dofs == 1 {
            if let Some(v) = ctx.real_at_nodes(vlist, name, e)? {
                load.copy_from_slice(&v);
                found = true;
            }
        } else {
            for i in 0..dofs {
                if let Some(v) = ctx.real_at_nodes(vlist, &format!("{name} {}", i + 1), e)? {
                    for (j, x) in v.into_iter().enumerate() {
                        load[dofs * j + i] = x;
                    }
                    found = true;
                }
            }
        }
        if !found {
            continue;
        }
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
        let mut force = vec![0.0; dofs * nn];
        for qp in &fe.quadrature.gauss_points(el.etype, None) {
            fe.basis.eval(el.etype, &xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let s = qp.weight * be.det_j;
            for i in 0..dofs {
                let mut val = 0.0;
                for j in 0..nn {
                    val += be.basis[j] * load[dofs * j + i];
                }
                for j in 0..nn {
                    force[dofs * j + i] += val * s * be.basis[j];
                }
            }
        }
        // UpdateGlobalForce( RhsAdjoint, Force, n, dofs, Perm(Indexes) ).
        for (j, &k) in el.nodes.iter().enumerate() {
            let slot = match &perm {
                Some(p) => match p.get(k as usize) {
                    Some(&s) if s != elmer_core::NO_DOF => s as usize,
                    _ => continue,
                },
                None => k as usize,
            };
            for i in 0..dofs {
                rhs[dofs * slot + i] += force[dofs * j + i];
            }
        }
    }
    Ok(rhs)
}

/// DefaultFinish's `Solve Adjoint Equation` (DefUtils.F90:4160-4228).
pub(crate) fn solve_adjoint(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const FINISH: &str = "DefaultFinish";
    let slot_ix = ctx.slot;
    let id = ctx.sim.slots[slot_ix].variable.ok_or_else(|| SolverError::fatal(FINISH, "solver has no variable"))?;
    let n = ctx.sim.slots[slot_ix]
        .system
        .as_ref()
        .map(|s| s.rhs.len())
        .ok_or_else(|| SolverError::fatal(FINISH, "no assembled system"))?;
    // `Linear System Refacrtorize` (sic): never found, so True.
    let lfact = ctx.params().logical("linear system refacrtorize").unwrap_or(true);
    let free_fact = ctx.params().logical("linear system free factorization").unwrap_or(false);
    {
        let p = &mut ctx.sim.slots[slot_ix].params;
        p.insert("Skip Compute Nonlinear Change", Value::Logical(true));
        p.insert("Skip Advance Nonlinear iter", Value::Logical(true));
        p.insert("Linear System Constant Matrix", Value::Logical(true));
        p.insert("Linear System Refactorize", Value::Logical(false));
    }
    let mut rhs = vec![0.0; n];
    if let Some(name) = ctx.params().string("adjoint source name").map(elmer_core::normalize_key) {
        ctx.info(FINISH, &format!("Creating adjoint solution with source: {name}"), 4);
        rhs = assemble_adjoint_rhs(ctx, &name, n)?;
    }
    let (name, dofs, perm, kind) = {
        let v = ctx.sim.vars.by_id(id);
        (v.name.clone(), v.dofs, v.perm.clone(), v.kind)
    };
    let adj_name = format!("{name} adjoint");
    let rhs_name = format!("{name} adjoint rhs");
    if ctx.sim.vars.get(&adj_name).is_none() {
        let mut v = crate::Variable::new(&adj_name, kind, dofs, perm.clone(), vec![0.0; n]);
        v.output = true;
        v.secondary = true;
        ctx.sim.vars.add(v)?;
        let mut v = crate::Variable::new(&rhs_name, kind, dofs, perm, vec![0.0; n]);
        v.output = true;
        v.secondary = true;
        ctx.sim.vars.add(v)?;
    }
    // Dirichlet conditions are not sensitive because they are constant.
    for &(r, _) in &ctx.sim.slots[slot_ix].asm.constrained {
        if let Some(x) = rhs.get_mut(r as usize) {
            *x = 0.0;
        }
    }
    // SolveSystem( A, ParMatrix, RhsAdjoint, AdjSol, ... ): the variable's
    // values and the system's right-hand side stand in for AdjSol (zero)
    // and RhsAdjoint, which `<var> adjoint rhs` shares.
    let saved_x = std::mem::replace(&mut ctx.sim.vars.by_id_mut(id).values, vec![0.0; n]);
    let saved_b = {
        let sys = ctx.sim.slots[slot_ix].system.as_mut().expect("checked above");
        std::mem::replace(&mut sys.rhs, rhs)
    };
    let r = ctx.solve_system();
    let adj = std::mem::replace(&mut ctx.sim.vars.by_id_mut(id).values, saved_x);
    let rhs = {
        let sys = ctx.sim.slots[slot_ix].system.as_mut().expect("checked above");
        std::mem::replace(&mut sys.rhs, saved_b)
    };
    {
        let p = &mut ctx.sim.slots[slot_ix].params;
        p.insert("Skip Compute Nonlinear Change", Value::Logical(false));
        p.insert("Skip Advance Nonlinear iter", Value::Logical(false));
        p.insert("Linear System Constant Matrix", Value::Logical(false));
        p.insert("Linear System Refactorize", Value::Logical(lfact));
        p.insert("Linear System Free Factorization", Value::Logical(free_fact));
    }
    r?;
    for (key, values) in [(adj_name, adj), (rhs_name, rhs)] {
        let v = ctx.sim.vars.get_mut(&key).expect("added above");
        v.values = values;
        v.values_changed = true;
    }
    Ok(())
}
