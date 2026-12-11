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
    generate_constraint_matrix, generate_mortar_projectors, periodic_active, periodic_projector, periodic_scale, projector_section,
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
    let names = if v.components.is_empty() { vec![v.name] } else { v.components };
    bcs.iter().any(|bc| is_lagrange(bc, &names))
}

/// Whether `bc` is a Lagrange periodic boundary of one of the components
/// `names` (the variable's name for a scalar). `Periodic BC Explicit` goes
/// first in SetPeriodicBoundariesPass1 (BoundaryConditionUtils.F90:2160,
/// 2186).
fn is_lagrange(bc: &dyn Params, names: &[String]) -> bool {
    bc.logical("periodic bc use lagrange coefficient") == Some(true)
        && bc.logical("periodic bc explicit") != Some(true)
        && names.iter().any(|n| periodic_active(bc, n))
}

/// The `SlaveScale` of a Lagrange periodic boundary: `-Scale` of the last
/// component SetPeriodicBoundariesPass1 visits. The boundary has one
/// projector and scale for all its components (BoundaryConditionUtils.F90:
/// 2262).
fn lagrange_slave_scale(bc: &dyn Params, names: &[String]) -> Result<f64, SolverError> {
    if let Some(n) = names.iter().rev().find(|n| periodic_active(bc, n)) {
        return match periodic_scale(bc, n) {
            Some(s) => Ok(-s),
            None => Err(SolverError::fatal("ListGetConstReal", format!("Constant cannot depend on variables: periodic bc scale {n}"))),
        };
    }
    Ok(1.0)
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
    // DetectMortarPairs (ModelDescription.F90:3565-3582) would add the
    // `Mortar BC` pairs.
    for k in ["mortar bcs rotational", "mortar bcs radial", "mortar bcs axial"] {
        if sim.model.simulation.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("Simulation {k} (DetectMortarPairs)")));
        }
    }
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
            nitsche: false,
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
    /// The solver's AddMatrix is this one's (Nitsche projectors).
    pub nitsche: bool,
}

/// `GenerateAddMatrix` (ProjectorUtils.F90:1773-2135) of a scalar field:
/// the Nitsche projectors' rows (parent mesh nodes) added to an `n` by `n`
/// list matrix at `perm`, from the last boundary condition to the first;
/// entries below `Minimum Projector Value` (default 1e-8) times the row's
/// absolute sum are dropped, and a periodic flip turns an entry's sign.
fn nitsche_add_matrix(
    bcs: &[&dyn Params],
    projectors: &[Option<Projector>],
    t: &ConstraintTarget<'_>,
) -> Result<elmer_solver::circuits::AddMatrix, SolverError> {
    const CALLER: &str = "GenerateAddMatrix";
    let s = t.solver;
    if s.logical("skip already constrained dofs") == Some(true) {
        return Err(SolverError::Unsupported("Skip Already Constrained Dofs with a Nitsche projector".into()));
    }
    if t.dofs != 1 {
        return Err(SolverError::Unsupported(format!("{CALLER}: Nitsche projectors on a {}-component field", t.dofs)));
    }
    let eps = s.real("minimum projector value").unwrap_or(1.0e-8);
    let n = t.n_rows;
    let mut rows: Vec<std::collections::BTreeMap<u32, f64>> = vec![Default::default(); n];
    // AddToMatrixElement( Btmp, arows, arows, 0 ): the matrix's size.
    if n > 0 {
        rows[n - 1].entry((n - 1) as u32).or_insert(0.0);
    }
    for (bc, p) in bcs.iter().zip(projectors).rev() {
        let Some(p) = p.as_ref().filter(|p| p.nitsche) else { continue };
        if p.active.is_some() {
            return Err(SolverError::Unsupported(format!("{CALLER}: an active set on a Nitsche projector")));
        }
        if bc.logical(&format!("mortar bc {}", t.name)) == Some(false) {
            continue;
        }
        let flipped = |i: u32| t.flip.and_then(|f| f.get(i as usize).copied()).unwrap_or(false);
        for i in 0..p.n_rows() {
            let r = p.rows[i]..p.rows[i + 1];
            if r.is_empty() {
                continue;
            }
            let kk = match t.perm.get(i) {
                Some(&k) if k != elmer_core::NO_DOF => k as usize,
                _ => continue,
            };
            let valsum: f64 = p.values[r.clone()].iter().map(|v| v.abs()).sum();
            for l in r {
                let (col, val) = (p.cols[l], p.values[l]);
                if val.abs() < eps * valsum {
                    continue;
                }
                let col2 = *t.perm.get(col as usize).ok_or_else(|| {
                    SolverError::fatal(CALLER, format!("col index too large: {} vs {}", col + 1, t.perm.len()))
                })?;
                if col2 == elmer_core::NO_DOF {
                    continue;
                }
                let scale = if t.flip.is_some() && flipped(col) != flipped(i as u32) { -1.0 } else { 1.0 };
                *rows[kk].entry(col2).or_insert(0.0) += scale * val;
            }
        }
    }
    let mut m = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for r in rows {
        for (c, v) in r {
            m.col_idx.push(c);
            m.values.push(v);
        }
        m.row_ptr.push(m.values.len());
    }
    Ok(elmer_solver::circuits::AddMatrix { matrix: m, rhs: vec![0.0; n], row_owner: Vec::new() })
}

/// Refuses an edge projector where `GlobalDOFs` would orient an edge other
/// than the local node numbers do: `GetEdgeBasis` (ElemInfo.F90:9224-9229)
/// and `EdgeElementInfo` (:3752-3756, 3951-3955) compare the global numbers
/// in a partitioned run, the projector here, as the assembly of the edge
/// elements, the local ones. They agree on a partition that lists its nodes
/// in ascending global order, as ElmerGrid writes them.
fn check_edge_orientation(gids: Option<&[u64]>) -> Result<(), SolverError> {
    if gids.is_some_and(|g| g.windows(2).any(|w| w[0] >= w[1])) {
        return Err(SolverError::Unsupported(
            "a mortar projector of edge dofs on a partition whose nodes are not in ascending global order".into(),
        ));
    }
    Ok(())
}

/// The rank's part in the solve with Nitsche projectors: `HaveRestrictionMatrix`
/// (SolveCore.F90:3064-3087) sums over the ranks whether one has an
/// AddMatrix, and then all of them go through `SolveWithLinearRestriction`.
/// A rank whose partition has no interface element (`row == 0` in
/// `GenerateAddMatrix`, ProjectorUtils.F90:1824) takes an AddMatrix without
/// entries for its `n` rows, so that it reaches the same collective calls as
/// the others. Collective.
fn join_nitsche(
    add: Option<elmer_solver::circuits::AddMatrix>,
    n: usize,
    comm: &dyn elmer_core::Communicator,
) -> Option<elmer_solver::circuits::AddMatrix> {
    let mut any = [if add.is_some() { 1.0 } else { 0.0 }];
    comm.max_f64(&mut any);
    if any[0] == 0.0 {
        return None;
    }
    add.or_else(|| {
        Some(elmer_solver::circuits::AddMatrix {
            matrix: CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0; n + 1], col_idx: Vec::new(), values: Vec::new(), diag: None },
            rhs: vec![0.0; n],
            row_owner: Vec::new(),
        })
    })
}

impl MortarSolver {
    /// The constraint rows of the solver's mortar projectors and the
    /// AddMatrix of its Nitsche projectors.
    #[allow(clippy::type_complexity)]
    fn constraint_matrix(
        &self,
        ctx: &mut SolverCtx<'_>,
    ) -> Result<(Option<ConstraintMatrix>, Option<elmer_solver::circuits::AddMatrix>), SolverError> {
        // CalculateNodalWeights for a `Periodic BC Coefficient` jump.
        let weights = ctx.periodic_jump_weights()?;
        let ctx = &*ctx;
        let model = &ctx.sim.model;
        // The projector keywords at this activation's time.
        let resolved = model.boundary_conditions.iter().map(|b| projector_section(ctx, b)).collect::<Result<Vec<_>, _>>()?;
        let (simulation, solver) = (projector_section(ctx, &model.simulation)?, projector_section(ctx, ctx.params())?);
        let bcs: Vec<&dyn Params> = resolved.iter().map(|b| &**b as &dyn Params).collect();
        let bc_of = |tag: i32| model.bc_of_tag(tag);
        // A solver with edge dofs: the mesh's faces and edges for the
        // projectors (`Mesh % Faces`, `DoEdges`).
        let sp = ctx.params();
        let on = |k: &str| sp.logical(k) == Some(true);
        let dofs = ctx.solver_dofs().filter(|d| d.n_edges() > 0);
        if dofs.is_some() && on("hcurl basis") {
            check_edge_orientation(ctx.sim.node_gids())?;
        }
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
        let p_face = |e: elmer_core::ElemId| dofs.ok_or("no dof layout")?.p_face(e);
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
            p_face: &p_face,
            n_dofs: d.perm().perm.len(),
        });
        let bc_values = |bc: usize, key: &str, e: elmer_core::ElemId| -> Result<Option<Vec<(u32, f64)>>, String> {
            let section = model.boundary_conditions.get(bc.wrapping_sub(1)).ok_or_else(|| format!("no boundary condition {bc}"))?;
            let vals = ctx.real_at_nodes(section, key, e).map_err(|e| e.to_string())?;
            Ok(vals.map(|v| ctx.mesh.element(e).nodes.iter().copied().zip(v).collect()))
        };
        let env = ProjectorEnv {
            mesh: ctx.mesh,
            bcs: &bcs,
            bc_of: &bc_of,
            simulation: &*simulation,
            solver: Some(&*solver),
            coord_dim: self.coord_dim,
            log: &NullLogger,
            discont_perm: self.discont_perm.as_deref().map(Vec::as_slice),
            edges,
            halo: ctx.sim.halo_elements(),
            rotor: Some(&self.rotor),
            bc_values: Some(&bc_values),
        };
        let name = ctx.variable_name().ok_or_else(|| SolverError::fatal("GenerateConstraintMatrix", "no variable"))?;
        // The names SetDirichletBoundaries is called with: the variable's,
        // or each component's of a vector field (DefUtils.F90:6484-6489).
        let names: Vec<String> = match ctx.variable(name) {
            Some(v) if v.dofs > 1 => ctx.component_names(),
            _ => vec![name.to_string()],
        };
        // `Save Projector Timestep Numbering` names the files by the
        // `timestep` variable (MortarUtils.F90:8574-8579).
        let timestep = ctx.sim.vars.scalar("timestep").map_or(0, |t| t.round() as i32);
        let mut projectors: Vec<Option<Projector>> =
            match generate_mortar_projectors(&env, &[], false, &self.case_dir, timestep)? {
                Some((p, false)) => p,
                Some((_, true)) => return Err(SolverError::Unsupported("Save Projector And Stop".into())),
                None => vec![None; bcs.len()],
            };
        // DefaultInitialize generates the `Mortar BC Nonlinear` projectors
        // of a vector field in every nonlinear iteration (DefUtils.F90:
        // 3921-3952; a scalar field never gets them). Only a mesh displaced
        // for them makes them differ between the iterations.
        if names.len() > 1 && bcs.iter().any(|b| b.get("mortar bc").is_some() && b.logical("mortar bc nonlinear") == Some(true)) {
            if on("displace mesh at init") {
                return Err(SolverError::Unsupported("Mortar BC Nonlinear with Displace Mesh At Init".into()));
            }
            match generate_mortar_projectors(&env, &[], true, &self.case_dir, timestep)? {
                Some((p, false)) => {
                    for (i, p) in p.into_iter().enumerate().filter(|(i, _)| bcs[*i].get("mortar bc").is_some()) {
                        projectors[i] = projectors[i].take().or(p);
                    }
                }
                Some((_, true)) => return Err(SolverError::Unsupported("Save Projector And Stop".into())),
                None => {}
            }
        }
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
            if !is_lagrange(*bc, &names) {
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
            p.slave_scale = lagrange_slave_scale(*bc, &names)?;
            p.master_scale = -1.0;
            p.mortar_perm = true;
            // `Periodic BC Coefficient`: Diag = 1 / (weight * coeff) at the
            // row's node.
            let key = format!("periodic bc coefficient {name}");
            if names.len() > 1 && names.iter().any(|n| bc.get(&format!("periodic bc coefficient {n}")).is_some()) {
                return Err(SolverError::Unsupported("Periodic BC Coefficient on a multi-component field".into()));
            }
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
        let key_of = |what: &str, n: &str| format!("mortar bc {what} {n}");
        let ndofs = names.len();
        for (i, p) in projectors.iter_mut().enumerate() {
            let Some(p) = p else { continue };
            let bc = &model.boundary_conditions[i];
            let given = |what: &str| names.iter().any(|n| bc.get(&key_of(what, n)).is_some());
            let (any_diag, any_rhs) = (given("coefficient") || given("resistivity"), given("offset"));
            if !(any_diag || any_rhs) {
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
            // `NDOFs*(i-1)+DOF`: by row and component.
            let mut rhs = vec![0.0; ndofs * p.n_rows()];
            let mut diag = vec![0.0; ndofs * p.n_rows()];
            let mesh = ctx.mesh;
            for (c, n) in names.iter().enumerate() {
                let (key, key_coeff, key_res) = (key_of("offset", n), key_of("coefficient", n), key_of("resistivity", n));
                let (add_coeff, add_res, add_rhs) =
                    (bc.get(&key_coeff).is_some(), bc.get(&key_res).is_some(), bc.get(&key).is_some());
                if !(add_coeff || add_res || add_rhs) {
                    continue;
                }
                let mut done = vec![false; p.n_rows()];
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
                            diag[ndofs * r + c] = d;
                        }
                        if let Some(v) = &voff {
                            rhs[ndofs * r + c] = v[u];
                        }
                    }
                }
            }
            p.mortar_perm = true;
            if any_diag {
                p.diag = Some(diag);
            }
            if any_rhs {
                p.rhs = Some(rhs);
            }
        }
        self.jump.set(jump);
        let var = ctx.variable(name).ok_or_else(|| SolverError::fatal("GenerateConstraintMatrix", "no variable"))?;
        let perm = var.perm.ok_or_else(|| SolverError::Unsupported("mortar BCs on a variable without Perm".into()))?;
        // `Solver % DG` (ProjectorUtils.F90:601-615): a node's dof is
        // `Perm(DgSome(node))`, DgSome the DG index of the node in the last
        // bulk element that has it (one suffices with a reduced basis).
        let dg_perm: Option<Vec<u32>> = if ctx.params().logical("discontinuous galerkin") == Some(true) {
            if var.dofs != 1 {
                return Err(SolverError::fatal("GenerateConstraintMatrix", "DG not implemented for vector systems!"));
            }
            let dg = ctx
                .solver_dofs()
                .and_then(|d| d.dg_layout())
                .ok_or_else(|| SolverError::Unsupported("mortar BCs on a DG solver without DG indexes".into()))?;
            let mut some = vec![elmer_core::NO_DOF; ctx.mesh.n_nodes()];
            for (e, idx) in dg.index.iter().enumerate().take(ctx.mesh.n_bulk()) {
                for (&k, &d) in ctx.mesh.element(elmer_core::ElemId(e as u32)).nodes.iter().zip(idx) {
                    some[k as usize] = d;
                }
            }
            Some(some.iter().map(|&d| if d == elmer_core::NO_DOF { d } else { perm.get(d as usize).copied().unwrap_or(elmer_core::NO_DOF) }).collect())
        } else {
            None
        };
        let perm = dg_perm.as_deref().unwrap_or(perm);
        let components = ctx.component_names();
        let flips = ctx.periodic_flip();
        let target = ConstraintTarget {
            solver: ctx.params(),
            name,
            components: &components,
            dofs: var.dofs,
            dim: ctx.mesh.dim(),
            perm,
            n_rows: var.values.len(),
            flip: flips.as_deref(),
        };
        // GenerateConstraintMatrix skips the Nitsche projectors; they make
        // the AddMatrix.
        let add = if projectors.iter().flatten().any(|p| p.nitsche) {
            let add = nitsche_add_matrix(&bcs, &projectors, &target)?;
            for p in projectors.iter_mut().filter(|p| p.as_ref().is_some_and(|p| p.nitsche)) {
                *p = None;
            }
            Some(add)
        } else {
            None
        };
        let Some(c) = generate_constraint_matrix(&bcs, &projectors, &target, &NullLogger)? else {
            return Ok((None, add));
        };
        let n = c.n_rows();
        let ncols = target.n_rows + n;
        Ok((
            Some(ConstraintMatrix {
                matrix: CsrMatrix { nrows: n, ncols, row_ptr: c.rows, col_idx: c.cols, values: c.values, diag: None },
                rhs: c.rhs,
                inv_perm: c.inv_perm.into_iter().map(|i| i as u32).collect(),
                tvalues: c.tvalues,
            }),
            add,
        ))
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
        // A partitioned run with a Nitsche projector: the ranks agree on the
        // AddMatrix below, so all of them come there together, also when only
        // some have a boundary with a jump.
        let joined = ctx.comm.size() > 1
            && ctx.sim.model.boundary_conditions.iter().any(|bc| bc.logical("nitsche projector") == Some(true));
        let mut rebuild = !self.ready || self.jump.get() || regenerate;
        if joined {
            let mut any = [if rebuild { 1.0 } else { 0.0 }];
            ctx.comm.max_f64(&mut any);
            rebuild = any[0] != 0.0;
        }
        if rebuild {
            let (c, mut add) = self.constraint_matrix(ctx)?;
            if joined {
                let n = ctx.variable_name().and_then(|v| ctx.variable(v)).map_or(0, |v| v.values.len());
                add = join_nitsche(add, n, ctx.comm);
            }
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
            // `Solver % Matrix % AddMatrix`, released and made anew.
            if add.is_some() || self.nitsche {
                self.nitsche = add.is_some();
                ctx.set_add_matrix(add);
            }
            self.ready = true;
        }
        self.inner.solve(ctx, dt, transient)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Value;
    use std::sync::{Barrier, Mutex};

    /// Two ranks on two threads, whose maxima meet at a barrier.
    struct TwoRanks<'a> {
        rank: usize,
        barrier: &'a Barrier,
        bufs: &'a [Mutex<Vec<f64>>; 2],
    }

    impl elmer_core::Communicator for TwoRanks<'_> {
        fn rank(&self) -> usize {
            self.rank
        }
        fn size(&self) -> usize {
            2
        }
        fn sum_f64(&self, _: &mut [f64]) {
            unimplemented!("only maxima here")
        }
        fn max_f64(&self, buf: &mut [f64]) {
            *self.bufs[self.rank].lock().unwrap() = buf.to_vec();
            self.barrier.wait();
            for (b, o) in buf.iter_mut().zip(self.bufs[1 - self.rank].lock().unwrap().iter()) {
                *b = b.max(*o);
            }
            self.barrier.wait();
        }
        fn barrier(&self) {
            self.barrier.wait();
        }
    }

    /// A rank without interface elements takes an AddMatrix without entries
    /// when another rank has one, so that both solve the collection system;
    /// no rank takes one when none has.
    #[test]
    fn every_rank_joins_the_nitsche_solve() {
        let own = || elmer_solver::circuits::AddMatrix {
            matrix: CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 1, 2], col_idx: vec![0, 1], values: vec![3.0, 4.0], diag: None },
            rhs: vec![0.0; 2],
            row_owner: Vec::new(),
        };
        let run = |first: Option<elmer_solver::circuits::AddMatrix>| {
            let (barrier, bufs) = (Barrier::new(2), [Mutex::new(Vec::new()), Mutex::new(Vec::new())]);
            let comm = |rank| TwoRanks { rank, barrier: &barrier, bufs: &bufs };
            let (c0, c1) = (comm(0), comm(1));
            std::thread::scope(|s| {
                let other = s.spawn(|| join_nitsche(None, 3, &c1));
                let mine = join_nitsche(first, 2, &c0);
                (mine, other.join().unwrap())
            })
        };
        let (a, b) = run(Some(own()));
        assert_eq!(a.unwrap().matrix.values, vec![3.0, 4.0]);
        let b = b.unwrap();
        assert_eq!((b.matrix.nrows, b.matrix.row_ptr, b.rhs), (3, vec![0; 4], vec![0.0; 3]));
        assert!(b.matrix.values.is_empty() && b.row_owner.is_empty());
        let (a, b) = run(None);
        assert!(a.is_none() && b.is_none());
    }

    /// Edge projectors need the local node order to be the global one.
    #[test]
    fn edge_projectors_need_ascending_global_numbers() {
        assert!(check_edge_orientation(None).is_ok());
        assert!(check_edge_orientation(Some(&[3, 7, 8, 20])).is_ok());
        assert!(matches!(check_edge_orientation(Some(&[3, 8, 7, 20])), Err(SolverError::Unsupported(_))));
    }

    /// A vector field's `Periodic BC <component>` makes a Lagrange periodic
    /// boundary, with the scale of the last component given;
    /// `Periodic BC Explicit` goes first.
    #[test]
    fn lagrange_periodic_reads_the_components() {
        let mut solver = ParamMap::new();
        solver.insert("variable", Value::Str("displacement".into()));
        solver.insert("variable dofs", Value::Integer(vec![2]));
        let mut bc = ParamMap::new();
        bc.insert("periodic bc use lagrange coefficient", Value::Logical(true));
        assert!(!lagrange_periodic(&solver, &[bc.clone()]));
        bc.insert("periodic bc displacement 1", Value::Logical(true));
        assert!(lagrange_periodic(&solver, &[bc.clone()]));
        let names = ["displacement 1".to_string(), "displacement 2".to_string()];
        assert_eq!(lagrange_slave_scale(&bc, &names).unwrap(), 1.0);
        bc.insert("anti periodic bc displacement 2", Value::Logical(true));
        assert_eq!(lagrange_slave_scale(&bc, &names).unwrap(), -1.0);
        bc.insert("periodic bc explicit", Value::Logical(true));
        assert!(!lagrange_periodic(&solver, &[bc]));
    }

    /// `GenerateAddMatrix`: Nitsche rows by mesh node go to the node's dof,
    /// entries under `Minimum Projector Value` times the row's absolute sum
    /// are dropped, a periodic flip turns a sign, and the last diagonal
    /// entry fixes the size.
    #[test]
    fn nitsche_add_matrix_by_dof() {
        let p = Projector {
            rows: vec![0, 3, 3, 5],
            cols: vec![0, 2, 1, 2, 0],
            values: vec![1.0, -1.0, 1.0e-9, 2.0, 0.5],
            inv_perm: vec![0, 1, 2],
            projector_bc: 0,
            galerkin: true,
            slave_scale: 1.0,
            master_scale: 1.0,
            mortar_perm: false,
            rhs: None,
            diag: None,
            active: None,
            child: None,
            nitsche: true,
        };
        let solver = ParamMap::new();
        let bc = ParamMap::new();
        let perm = [2u32, elmer_core::NO_DOF, 0];
        let components = vec!["temperature".to_string()];
        let flip = [false, false, true];
        let mut t = ConstraintTarget {
            solver: &solver,
            name: "temperature",
            components: &components,
            dofs: 1,
            dim: 2,
            perm: &perm,
            n_rows: 4,
            flip: None,
        };
        let projectors = [Some(p)];
        let a = nitsche_add_matrix(&[&bc], &projectors, &t).unwrap();
        let m = &a.matrix;
        assert_eq!((m.nrows, m.row_ptr.clone()), (4, vec![0, 2, 2, 4, 5]));
        // Mesh node 2 -> dof 0; node 0 -> dof 2; node 1 has no dof.
        assert_eq!(m.col_idx, vec![0, 2, 0, 2, 3]);
        assert_eq!(m.values, vec![2.0, 0.5, -1.0, 1.0, 0.0]);
        assert_eq!(a.rhs, vec![0.0; 4]);
        t.flip = Some(&flip);
        let a = nitsche_add_matrix(&[&bc], &projectors, &t).unwrap();
        assert_eq!(a.matrix.values, vec![2.0, -0.5, 1.0, 1.0, 0.0]);
        let mut s = ParamMap::new();
        s.insert("minimum projector value", Value::Real { rows: 1, cols: 1, data: vec![0.3] });
        t.solver = &s;
        let a = nitsche_add_matrix(&[&bc], &projectors, &t).unwrap();
        assert_eq!(a.matrix.values, vec![2.0, 1.0, 1.0, 0.0]);
    }
}
