//! `Apply Mortar BCs`: the solver's Galerkin mortar constraints.
//!
//! Elmer's `DefaultSolve` builds the boundary projectors
//! (`GenerateProjectors`) and the constraint matrix
//! (`GenerateConstraintMatrix`) and solves the system restricted by it.
//! `elmer-mortar` builds the two; `elmer-solver` solves with a solver's own
//! constraint rows (`SolverCtx::set_constraint_matrix`). [`MortarSolver`]
//! wraps the slot's solver and hands the rows over before its first solve.

use std::path::PathBuf;
use std::sync::Arc;

use elmer_core::{CsrMatrix, NullLogger, ParamMap, Params};
use elmer_mortar::{
    generate_constraint_matrix, generate_mortar_projectors, periodic_active, periodic_projector, periodic_scale,
    ConstraintTarget, Projector, ProjectorEnv,
};
use elmer_solver::{ConstraintMatrix, Solver, SolverCtx, SolverError};

/// Whether the section asks for mortar constraints.
pub(crate) fn applies(params: &ParamMap) -> bool {
    params.logical("apply mortar bcs") == Some(true)
}

/// Whether a boundary condition constrains the section's variable with
/// `Periodic BC Use Lagrange Coefficient`, which `SetPeriodicBoundariesPass1`
/// turns into a mortar constraint of the solver.
pub(crate) fn lagrange_periodic(params: &ParamMap, bcs: &[ParamMap]) -> bool {
    let Some(spec) = params.string("variable") else { return false };
    let Ok(v) = elmer_solver::sim::parse_variable_spec(spec, params.integer("variable dofs")) else {
        return false;
    };
    bcs.iter().any(|bc| is_lagrange(bc, &v.name))
}

fn is_lagrange(bc: &dyn Params, name: &str) -> bool {
    bc.logical("periodic bc use lagrange coefficient") == Some(true) && periodic_active(bc, name)
}

/// Puts each slot whose section has `Apply Mortar BCs`, or a `Periodic
/// BC Use Lagrange Coefficient` of its variable, behind its mortar
/// constraints. Sections `skip` names keep their solver.
pub fn wrap(
    sim: &mut elmer_solver::Simulation,
    registry: &elmer_solver::SolverRegistry,
    coord_dim: usize,
    case_dir: &std::path::Path,
    discont_perm: Option<Arc<Vec<u32>>>,
    skip: &dyn Fn(&ParamMap) -> bool,
) -> Result<(), SolverError> {
    for slot in &mut sim.slots {
        let params = &sim.model.solvers[slot.id - 1];
        if skip(params) || !applies(params) && !lagrange_periodic(params, &sim.model.boundary_conditions) {
            continue;
        }
        let factory = elmer_solver::solver::procedure_of(params)
            .and_then(|(lib, entry)| registry.get(&lib, &entry))
            .ok_or_else(|| SolverError::Unsupported(format!("Solver {}: Apply Mortar BCs without a registered Procedure", slot.id)))?;
        let inner = factory(params)?;
        slot.set_instance(Box::new(MortarSolver {
            inner,
            coord_dim,
            case_dir: case_dir.to_path_buf(),
            ready: false,
            discont_perm: discont_perm.clone(),
            jump: Default::default(),
            static_projectors: Default::default(),
            rotor: Default::default(),
        }));
    }
    Ok(())
}

/// `inner` with its mortar constraint matrix installed before the first
/// solve. `inner` was built from the registry after setup, so its `init`
/// runs then too.
pub(crate) struct MortarSolver {
    pub inner: Box<dyn Solver>,
    pub coord_dim: usize,
    /// Where `Save Projector` / `Save Constraint Matrix` files go.
    pub case_dir: PathBuf,
    pub ready: bool,
    /// `Mesh % DiscontPerm` of a split discontinuous mesh.
    pub discont_perm: Option<Arc<Vec<u32>>>,
    /// A mortar jump was set: the constraints are rebuilt before each solve
    /// (`MortarBCsChanged`).
    pub jump: std::cell::Cell<bool>,
    /// `Solver % MortarBCs(i) % Projector` of the `Mortar BC Static`
    /// boundaries, as first generated: GenerateProjectors keeps them
    /// (ProjectorUtils.F90:169-173) while it regenerates the others.
    pub static_projectors: std::cell::RefCell<Vec<Option<Projector>>>,
    /// `Rotor Radius` and `Rotor Periods` from the last rotational
    /// interface the projectors were built on.
    pub rotor: std::cell::Cell<Option<(f64, Option<i32>)>>,
}

impl MortarSolver {
    fn constraint_matrix(&self, ctx: &mut SolverCtx<'_>) -> Result<Option<ConstraintMatrix>, SolverError> {
        // CalculateNodalWeights for a `Periodic BC Coefficient` jump.
        let weights = ctx.periodic_jump_weights()?;
        let ctx = &*ctx;
        let model = &ctx.sim.model;
        let bcs: Vec<&dyn Params> = model.boundary_conditions.iter().map(|b| b as &dyn Params).collect();
        let bc_of = |tag: i32| model.bc_of_tag(tag);
        // A solver with edge dofs: the mesh's faces and edges for the
        // projectors (`Mesh % Faces`, `DoEdges`).
        let sp = ctx.params();
        let on = |k: &str| sp.logical(k) == Some(true);
        let dofs = ctx.solver_dofs().filter(|d| d.n_edges() > 0);
        let face_of = |e: elmer_core::ElemId| dofs.and_then(|d| d.boundary_face(e));
        // The global dof index of a boundary face's first face dof:
        // `MaxNDOFs*NumberOfNodes + MaxEdgeDOFs*NumberOfEdges +
        // MaxFaceDOFs*(face-1)`, with the one nodal dof per node the edge
        // rows assume (`NumberOfNodes + edge`).
        let face_dof0 = |e: elmer_core::ElemId| {
            let d = dofs?;
            let (fnodes, _) = d.boundary_face(e)?;
            let el = ctx.mesh.element(e);
            let parent = el.parents[0].or(el.parents[1])?;
            let mut want = fnodes;
            want.sort_unstable();
            let face = d.element_faces(parent)?.into_iter().find_map(|(f, mut nodes)| {
                nodes.sort_unstable();
                (nodes == want).then_some(f)
            })?;
            let (max_edge, max_face) = d.max_edge_face_dofs();
            Some(ctx.mesh.n_nodes() + max_edge * d.n_edges() + max_face * face as usize)
        };
        let edges = dofs.map(|d| elmer_mortar::EdgeEnv {
            face_of: &face_of,
            n_edges: d.n_edges(),
            // The edge dofs of the first-kind basis per edge.
            max_edge_dofs: if on("quadratic approximation") { 2 } else { 1 },
            piola: on("use piola transform") || on("quadratic approximation") || on("second kind basis"),
            second_order: on("quadratic approximation"),
            p_elements: ctx.mesh.n_bulk() > 0 && d.is_p_element(elmer_core::ElemId(0)),
            basis: if on("use piola transform") || on("quadratic approximation") || on("second kind basis") {
                &elmer_physics_magneto::piola::face_edge_basis
            } else {
                &elmer_physics_magneto::piola::whitney_face_edge_basis
            },
            face_dof0: &face_dof0,
        });
        let env = ProjectorEnv {
            mesh: ctx.mesh,
            bcs: &bcs,
            bc_of: &bc_of,
            simulation: &model.simulation,
            solver: Some(ctx.params()),
            coord_dim: self.coord_dim,
            log: &NullLogger,
            discont_perm: self.discont_perm.as_deref().map(Vec::as_slice),
            edges,
            halo: ctx.sim.halo_elements(),
            rotor: Some(&self.rotor),
        };
        let name = ctx.variable_name().ok_or_else(|| SolverError::fatal("GenerateConstraintMatrix", "no variable"))?;
        // `Save Projector Timestep Numbering` names the files by the
        // `timestep` variable (MortarUtils.F90:8574-8579).
        let timestep = ctx.sim.vars.scalar("timestep").map_or(0, |t| t.round() as i32);
        let mut projectors: Vec<Option<Projector>> =
            match generate_mortar_projectors(&env, &[], false, &self.case_dir, timestep)? {
                Some((p, false)) => p,
                Some((_, true)) => return Err(SolverError::Unsupported("Save Projector And Stop".into())),
                None => vec![None; bcs.len()],
            };
        {
            let mut kept = self.static_projectors.borrow_mut();
            kept.resize(projectors.len(), None);
            for (i, p) in projectors.iter_mut().enumerate() {
                if model.boundary_conditions[i].logical("mortar bc static") != Some(true) {
                    continue;
                }
                match &kept[i] {
                    Some(k) => *p = Some(k.clone()),
                    None => kept[i] = p.clone(),
                }
            }
        }
        // SetPeriodicBoundariesPass1: a Lagrange periodic boundary becomes a
        // constraint, SlaveScale = -Scale and MasterScale = -1.
        for (i, bc) in bcs.iter().enumerate() {
            if !is_lagrange(*bc, name) {
                continue;
            }
            if projectors[i].is_some() {
                return Err(SolverError::Unsupported(format!(
                    "Boundary {}: both a mortar and a Lagrange periodic projector",
                    i + 1
                )));
            }
            let target = bc.integer("periodic bc").unwrap_or(0).max(0) as usize;
            let Some(mut p) = periodic_projector(&env, i + 1, target, None)? else { continue };
            let scale = periodic_scale(*bc, name).unwrap_or(-1.0);
            p.slave_scale = -scale;
            p.master_scale = -1.0;
            p.mortar_perm = true;
            // `Periodic BC Coefficient`: Diag = 1 / (weight * coeff) at the
            // row's node.
            let key = format!("periodic bc coefficient {name}");
            if bc.get(&key).is_some() {
                let coeff = bc
                    .real(&key)
                    .ok_or_else(|| SolverError::Unsupported("a non-constant Periodic BC Coefficient".into()))?;
                let w = weights.as_deref().ok_or_else(|| {
                    SolverError::fatal("SetPeriodicBoundariesPass1", "Nodal weights needed for setting jumps!")
                })?;
                let var = ctx.variable(name).ok_or_else(|| SolverError::fatal("SetPeriodicBoundariesPass1", "no variable"))?;
                let perm = var.perm.ok_or_else(|| SolverError::Unsupported("mortar BCs on a variable without Perm".into()))?;
                let diag = p
                    .inv_perm
                    .iter()
                    .map(|&k| match k {
                        elmer_core::NO_DOF => 0.0,
                        k => match perm[k as usize] {
                            elmer_core::NO_DOF => 0.0,
                            s => 1.0 / (w[s as usize] * coeff),
                        },
                    })
                    .collect();
                p.diag = Some(diag);
            }
            projectors[i] = Some(p);
        }
        // SetWeightedProjectorJump (BoundaryConditionUtils.F90:2551): at the
        // nodes of the boundary's elements, by projector row, `Mortar BC
        // Coefficient` (Diag = 1/coeff) or `Mortar BC Resistivity` (Diag =
        // res) in MortarBC % Diag, which GenerateConstraintMatrix adds as the
        // lumped `-Diag * wsum` on the row's multiplier, and `Mortar BC
        // Offset` in MortarBC % Rhs. The Fortran sets them with the Dirichlet
        // conditions, so they are redone before every solve.
        let mut jump = false;
        let key = format!("mortar bc offset {name}");
        let key_coeff = format!("mortar bc coefficient {name}");
        let key_res = format!("mortar bc resistivity {name}");
        for (i, p) in projectors.iter_mut().enumerate() {
            let Some(p) = p else { continue };
            let bc = &model.boundary_conditions[i];
            let (add_coeff, add_res, add_rhs) =
                (bc.get(&key_coeff).is_some(), bc.get(&key_res).is_some(), bc.get(&key).is_some());
            if !(add_coeff || add_res || add_rhs) {
                continue;
            }
            jump = true;
            let var = ctx.variable(name).ok_or_else(|| SolverError::fatal("SetWeightedProjectorJump", "no variable"))?;
            let perm = var.perm.ok_or_else(|| SolverError::Unsupported("mortar BCs on a variable without Perm".into()))?;
            let mut row_of = std::collections::HashMap::new();
            for (r, &k) in p.inv_perm.iter().enumerate() {
                if k != elmer_core::NO_DOF {
                    row_of.insert(k, r);
                }
            }
            let target_bc = bc.integer("mortar bc").unwrap_or(0);
            let mut rhs = vec![0.0; p.n_rows()];
            let mut diag = vec![0.0; p.n_rows()];
            let mut done = vec![false; p.n_rows()];
            let mesh = ctx.mesh;
            for t in 0..mesh.n_boundary() {
                let e = elmer_core::ElemId((mesh.n_bulk() + t) as u32);
                let el = mesh.element(e);
                if model.bc_of_tag(el.tag) != Some(i + 1) {
                    continue;
                }
                let [left, right] = el.parents;
                if if target_bc > 0 { left.is_none() } else { left.is_none() || right.is_none() } {
                    continue;
                }
                // In parallel, with a target boundary, the elements whose
                // Left parent is another partition's are skipped.
                let halo = ctx.sim.halo_elements();
                if target_bc > 0 && left.is_some_and(|l| halo.is_some_and(|h| h[l.0 as usize])) {
                    continue;
                }
                let coeff = if add_coeff { ctx.real_at_nodes(bc, &key_coeff, e)? } else { None };
                let res = if add_res { ctx.real_at_nodes(bc, &key_res, e)? } else { None };
                let voff = if add_rhs { ctx.real_at_nodes(bc, &key, e)? } else { None };
                for (u, &node) in el.nodes.iter().enumerate() {
                    if perm[node as usize] == elmer_core::NO_DOF {
                        continue;
                    }
                    let Some(&r) = row_of.get(&node) else { continue };
                    if done[r] {
                        continue;
                    }
                    done[r] = true;
                    let mut d = None;
                    if let Some(c) = &coeff {
                        d = Some(1.0 / c[u]);
                    }
                    if let Some(rv) = &res {
                        d = Some(rv[u]);
                    }
                    if let Some(d) = d {
                        diag[r] = d;
                    }
                    if let Some(v) = &voff {
                        rhs[r] = v[u];
                    }
                }
            }
            p.mortar_perm = true;
            if add_coeff || add_res {
                p.diag = Some(diag);
            }
            if add_rhs {
                p.rhs = Some(rhs);
            }
        }
        self.jump.set(jump);
        let var = ctx.variable(name).ok_or_else(|| SolverError::fatal("GenerateConstraintMatrix", "no variable"))?;
        let perm = var.perm.ok_or_else(|| SolverError::Unsupported("mortar BCs on a variable without Perm".into()))?;
        let components = ctx.component_names();
        let flips = ctx.periodic_flip();
        let target = ConstraintTarget {
            solver: ctx.params(),
            name,
            components: &components,
            dofs: var.dofs,
            dim: self.coord_dim,
            perm,
            n_rows: var.values.len(),
            flip: flips.as_deref(),
        };
        let Some(c) = generate_constraint_matrix(&bcs, &projectors, &target, &NullLogger)? else {
            return Ok(None);
        };
        let n = c.n_rows();
        let ncols = target.n_rows + n;
        Ok(Some(ConstraintMatrix {
            matrix: CsrMatrix { nrows: n, ncols, row_ptr: c.rows, col_idx: c.cols, values: c.values, diag: None },
            rhs: c.rhs,
            inv_perm: c.inv_perm.into_iter().map(|i| i as u32).collect(),
        }))
    }
}

impl Solver for MortarSolver {
    fn init(&mut self, _ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        if !self.ready {
            self.inner.init(ctx)?;
        }
        // SolverActivate (MainUtils.F90:5473-5476) regenerates the projectors
        // at each activation, a moving mesh's included, unless `Mortar BCs
        // Fixed`; GenerateProjectors keeps a `Mortar BC Static` boundary's
        // (`static_projectors`), so with all of them static nothing changes.
        let regenerate = ctx.params().logical("mortar bcs fixed") != Some(true)
            && !ctx
                .sim
                .model
                .boundary_conditions
                .iter()
                .filter(|bc| bc.get("mortar bc").is_some())
                .all(|bc| bc.logical("mortar bc static") == Some(true));
        if !self.ready || self.jump.get() || regenerate {
            let c = self.constraint_matrix(ctx)?;
            // RotationalInterfaceMeshes' ListAddConstReal / ListAddInteger
            // on the Simulation section (MortarUtils.F90:7546, 7620), which
            // CalculateLumped* read for the air gap torque.
            if let Some((radius, periods)) = self.rotor.get() {
                let sim = &mut ctx.sim.model.simulation;
                sim.insert("Rotor Radius", elmer_core::Value::real(radius));
                if let Some(i) = periods {
                    sim.insert("Rotor Periods", elmer_core::Value::Integer(vec![i]));
                }
            }
            ctx.set_constraint_matrix(c);
            self.ready = true;
        }
        self.inner.solve(ctx, dt, transient)
    }
}
