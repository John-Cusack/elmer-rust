//! One case on every rank: front end, parallel preflight, `Simulation` with
//! the parallel backends, then `CompareToReferenceSolution`.

use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::{Arc, Mutex};

use elmer_cli::driver::{Engine, EngineOutcome, RunRequest};
use elmer_cli::{ElmerLogger, ExitCode};
use elmer_core::{normalize_key, Communicator, ElemId, LinalgError, Logger, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_dist::Exchange;
use elmer_run::{Frontend, SifFrontend, SifMatc};
use elmer_solver::{finalize_reference, solver::procedure_of, Model, RunReport, Simulation, SolverError};

use crate::backend::{dist_options, linear_registry, method_of, prepare_slot, ParAssembly, ITERMETHODS, PARALLEL_METHODS};
use crate::context::RankContext;
use crate::mesh::ParMesh;

/// What a finished partitioned run produced, on every rank.
#[derive(Clone, Debug, PartialEq)]
pub struct ParOutcome {
    pub report: RunReport,
    /// `(solver id, ComputeNorm)` of every solver with a primary variable;
    /// the same on all ranks.
    pub norms: Vec<(usize, f64)>,
    /// The `TEST.PASSED_<np>` verdict, on rank 0 only.
    pub passed: Option<bool>,
}

/// The serial front end reads the `.sif`; the mesh is read per rank later.
struct NoMesh;

impl MeshView for NoMesh {
    fn dim(&self) -> usize {
        0
    }
    fn n_nodes(&self) -> usize {
        0
    }
    fn coord(&self, _: u32) -> [f64; 3] {
        unreachable!("placeholder mesh")
    }
    fn n_bulk(&self) -> usize {
        0
    }
    fn n_boundary(&self) -> usize {
        0
    }
    fn element(&self, _: elmer_core::ElemId) -> elmer_core::ElementRef<'_> {
        unreachable!("placeholder mesh")
    }
}

fn no_mesh(_: &Path, _: &ParamMap) -> Result<Box<dyn MeshView>, String> {
    Ok(Box::new(NoMesh))
}

fn unsupported(msg: impl Into<String>) -> SolverError {
    SolverError::Unsupported(msg.into())
}

fn runs_never(params: &ParamMap) -> bool {
    params.string("exec solver").is_some_and(|s| s.eq_ignore_ascii_case("never"))
}

/// Solvers that run serially only: their `_Init` is not called by the
/// partitioned run, nor are their own parallel parts ported.
fn unported_in_parallel(p: &ParamMap) -> Result<(), &'static str> {
    // Its sums of the weights are `ParallelReduction`s (DataToFieldSolver.F90:511).
    if elmer_run::elmer_physics_datatofield::is_section(p) {
        return Err("DataToFieldSolver");
    }
    // The dofs on the cut edges have no global numbers here.
    if p.logical("cutfem") == Some(true) || p.logical("cutfem solver") == Some(true) {
        return Err("CutFEM");
    }
    Ok(())
}

/// What this composition cannot run in parallel, refused before any rank
/// reads its partition. The serial checks of `elmer-run` that are public
/// ([`elmer_run::unported::check`]) apply too.
fn preflight(model: &Model, registry: &elmer_solver::SolverRegistry, np: usize) -> Result<(), SolverError> {
    let sim = &model.simulation;
    // The solver sections go to the Simulation as given; the parallel
    // switches are applied once the variables exist (`prepare_slot`).
    crate::levels::splits(sim)?;
    if !model.distributed.is_empty() {
        return Err(unsupported("-distribute keywords in parallel (the entity weights' reduction)"));
    }
    // `Post File` is a ResultOutputSolver section by now (`prepare_vtu_output`).
    for key in ["post file", "coordinate transformation"] {
        if sim.get(key).is_some() {
            return Err(unsupported(format!("Simulation {key} in parallel")));
        }
    }
    match sim.get("coordinate mapping") {
        None => {}
        Some(Value::Integer(v)) if v[..] == [1, 2, 3] => {}
        Some(v) => return Err(unsupported(format!("Simulation: Coordinate Mapping {v:?}"))),
    }
    if sim.get("coordinate scaling").is_some() && sim.real("coordinate scaling").is_none() {
        return Err(unsupported("Coordinate Scaling that is not a constant"));
    }
    // The partitioned mesh is scaled by one factor; `MapCoordinates` scales
    // each axis by its own entry of a vector.
    if let Some(Value::Real { data, .. }) = sim.get("coordinate scaling") {
        if data.iter().any(|&f| f != data[0]) {
            return Err(unsupported("Coordinate Scaling with a different factor per axis"));
        }
    }
    for (i, p) in model.equations.iter().enumerate() {
        if p.string("element").is_some_and(|e| normalize_key(e) != "n:1" && p_degree(e).is_none()) {
            return Err(unsupported(format!("Equation {}: Element (p-, bubble, edge or DG elements)", i + 1)));
        }
    }
    for (i, p) in model.solvers.iter().enumerate() {
        let id = i + 1;
        if p.0.is_empty() || runs_never(p) {
            continue;
        }
        // A legacy `Equation` without `Procedure` gets one from
        // `legacy_solvers` once the mesh is read (AddEquationBasics).
        let legacy = || {
            let eq = p.string("equation")?;
            elmer_run::case::legacy_procedure(eq).map(|(l, e)| (l.to_string(), e.to_string()))
        };
        let Some((lib, entry)) = procedure_of(p).or_else(legacy) else {
            return Err(unsupported(format!("Solver {id}: no Procedure")));
        };
        // VTU output, one piece per partition: checked by `prepare_vtu_output`.
        if elmer_run::output::is_result_output(p) {
            continue;
        }
        unported_in_parallel(p).map_err(|what| unsupported(format!("Solver {id}: {what} in parallel")))?;
        if registry.get(&lib, &entry).is_none() {
            return Err(unsupported(format!("Solver {id}: Procedure \"{lib}\" \"{entry}\"")));
        }
        // Edge elements, with face and bubble dofs or not: numbered by
        // register_edge_matrices.
        if !edge_solver(p) && p.string("element").is_some_and(|e| normalize_key(e) != "n:1" && p_degree(e).is_none()) {
            return Err(unsupported(format!("Solver {id}: Element (bubble, edge or DG elements)")));
        }
        for key in ["coupled solver", "block solver", "monolithic slave"] {
            if p.logical(key) == Some(true) {
                return Err(unsupported(format!("Solver {id}: {key} in parallel")));
            }
        }
        let Some(kind) = p.string("linear system solver").map(normalize_key) else { continue };
        if kind == "feti" {
            crate::feti::check(model, id, p, np)?;
            continue;
        }
        if kind != "iterative" {
            return Err(unsupported(format!("Solver {id}: Linear System Solver = {kind} in parallel")));
        }
        let method = method_of(p);
        if !PARALLEL_METHODS.contains(&method.as_str()) && !ITERMETHODS.contains(&method.as_str()) {
            return Err(unsupported(format!("Solver {id}: Linear System Iterative Method = {method} in parallel")));
        }
        // The Circuit preconditioner of a complex system is the complex
        // solve's ([`crate::complex`]); the real one is refused there.
        let circuit = p.string("linear system preconditioning").is_some_and(|s| normalize_key(s) == "circuit");
        // A complex system's p-multigrid preconditioner is the complex
        // solve's own ([`crate::complex::complex_solve`]), which checks it.
        let complex_pmg = p.logical("linear system complex") == Some(true)
            && p.string("linear system preconditioning").is_some_and(|s| normalize_key(s) == "multigrid")
            && p.string("mg method").map_or(p.logical("mg pelement") == Some(true), |s| normalize_key(s) == "p");
        let complex_circuit = circuit && p.logical("linear system complex") == Some(true);
        if complex_circuit || complex_pmg {
            let mut q = p.clone();
            q.insert("Linear System Preconditioning", Value::Str("none".into()));
            dist_options(&q)?;
        } else {
            dist_options(p)?;
        }
        if ITERMETHODS.contains(&method.as_str()) {
            elmer_itermethods::IterMethodsConfig::from_params(p)?;
        }
    }
    elmer_run::unported::check(model)
}

/// Rank-local errors become an error on every rank, so no rank waits in a
/// collective another one never reaches.
fn agree<T>(comm: &dyn Communicator, local: Result<T, SolverError>) -> Result<T, SolverError> {
    let mut flag = [if local.is_err() { 1.0 } else { 0.0 }];
    comm.max_f64(&mut flag);
    match local {
        Err(e) => Err(e),
        Ok(_) if flag[0] != 0.0 => Err(SolverError::fatal("LoadMesh", "another rank could not load its partition")),
        Ok(v) => Ok(v),
    }
}

/// `Partition Mesh` (ModelDescription.F90:2985-3005): the serial mesh
/// partitioned by `PartitionMeshSerial` with the Simulation section's
/// keywords, and this rank's piece as `ReDistributeMesh` makes it
/// ([`ParMesh::redistributed`]). Rank 0 loads and partitions the mesh there
/// and sends the pieces; here every rank does the same deterministic work
/// and keeps its own.
fn partition_mesh(model: &Model, mesh_dir: &Path, rank: usize, np: usize, scale: f64, log: &dyn Logger) -> Result<ParMesh, SolverError> {
    if np == 1 {
        return Err(unsupported("Partition Mesh in a run of one rank"));
    }
    let serial = load_mesh(mesh_dir, 0, 1, scale)?;
    // ListGetCReal of a constant; an expression would need the simulation.
    let creal = |p: &ParamMap, k: &str| match p.get(k) {
        None => Ok(None),
        Some(_) => p.real(k).map(Some).ok_or_else(|| unsupported(format!("PartitionMeshSerial: {k} that is not a constant"))),
    };
    let env = elmer_run::mesh_partition::SerialEnv { mesh: &serial, model, log, pes: np as i32, creal: &creal };
    let dg = model.solvers.iter().any(|s| s.logical("discontinuous galerkin") == Some(true));
    let part = elmer_run::mesh_partition::partition_mesh_serial(&env, &model.simulation, dg)?;
    serial.redistributed(&part, rank, np).map_err(|e| SolverError::fatal("RedistributeMesh", e))
}

/// This rank's mesh, refusing element types `elmer-fe` does not define.
fn load_mesh(mesh_dir: &Path, rank: usize, np: usize, scale: f64) -> Result<ParMesh, SolverError> {
    let mesh = if np == 1 { ParMesh::read_serial(mesh_dir, scale) } else { ParMesh::read(mesh_dir, rank, np, scale) }
        .map_err(|e| SolverError::fatal("LoadMesh", e))?;
    if let Some(t) = mesh.element_types().into_iter().find(|&t| elmer_fe::element_type(t).is_err()) {
        return Err(unsupported(format!("element type {t} is not an elmer-fe Lagrange type")));
    }
    Ok(mesh)
}

/// [`elmer_solver::NodeInterface`] over the thread's [`RankContext`].
struct ParNodes;

impl elmer_solver::NodeInterface for ParNodes {
    fn sum_shared(&self, v: &mut [f64]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a nodal exchange outside a partitioned run"))?;
        ctx.sum_shared_nodes(v).map_err(|e| SolverError::Unsupported(e.to_string()))
    }

    fn min_shared(&self, v: &mut [f64]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a nodal exchange outside a partitioned run"))?;
        ctx.pick_shared_nodes(v, f64::min).map_err(|e| SolverError::Unsupported(e.to_string()))
    }

    fn max_shared(&self, v: &mut [f64]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a nodal exchange outside a partitioned run"))?;
        ctx.pick_shared_nodes(v, f64::max).map_err(|e| SolverError::Unsupported(e.to_string()))
    }
}

/// [`elmer_solver::ParCollection`] over the thread's [`RankContext`]:
/// `SetupExtraDOFs` (ParallelUtils.F90) for constraint rows that each
/// constrain a dof of the base system. A row's global number is that dof's
/// `GlobalDOFs` plus its block past the base's numbers ([`extra_gids`]), its
/// owner that dof's, unless the owner has no such row: then the least rank
/// that has it.
struct ParCollect;

impl elmer_solver::ParCollection for ParCollect {
    fn register(&self, base: &elmer_core::CsrMatrix<f64>, coll: &elmer_core::CsrMatrix<f64>, inv_perm: &[u32]) -> Result<(), SolverError> {
        const CALLER: &str = "SetupExtraDOFs";
        let ctx = RankContext::current().ok_or_else(|| unsupported("a collection matrix outside a partitioned run"))?;
        let ex = &*ctx.ex;
        let (me, np) = (ex.rank(), ex.size());
        let found = ctx.rows_of(base);
        let n = base.nrows;
        // Every row must stand for a dof of the base system.
        let local_ok = found.is_some() && inv_perm.len() == coll.nrows - n && inv_perm.iter().all(|&k| k != NO_DOF && n > 0);
        let mut bad = [if local_ok { 0.0 } else { 1.0 }];
        ex.max_f64(&mut bad);
        let Some((mut gid, mut owner, dirichlet)) = found.filter(|_| bad[0] == 0.0) else {
            return Err(unsupported("linear constraints in a partitioned run whose rows are not each a dof's (SetupExtraDOFs' own rows)"));
        };
        for (&k, g) in inv_perm.iter().zip(extra_gids(ex, &gid, inv_perm)) {
            gid.push(g);
            owner.push(owner[k as usize % n]);
        }
        // Which ranks have each constraint row: every rank's list to all.
        let extra: Vec<u64> = gid[n..].to_vec();
        let lists = ex.all_to_all_u64(&(0..np).map(|r| if r == me { Vec::new() } else { extra.clone() }).collect::<Vec<_>>());
        let mut has: std::collections::HashMap<u64, Vec<usize>> = std::collections::HashMap::new();
        for (r, l) in lists.iter().enumerate() {
            for &x in l {
                has.entry(x).or_default().push(r);
            }
        }
        for (i, &x) in extra.iter().enumerate() {
            let o = owner[n + i];
            if o == me {
                continue;
            }
            let holders = has.get(&x).map_or(&[][..], Vec::as_slice);
            if !holders.contains(&o) {
                owner[n + i] = holders.iter().copied().chain([me]).min().unwrap_or(me);
            }
        }
        if gid[n..].iter().collect::<std::collections::HashSet<_>>().len() != extra.len() {
            return Err(SolverError::fatal(CALLER, "two constraint rows of a dof on one rank"));
        }
        ctx.register_rows(gid, owner, coll);
        ctx.set_dirichlet_rows(coll, dirichlet);
        Ok(())
    }

    /// `SetupExtraDOFs`' `Global_dof` rows with the AddMatrix's neighbour
    /// lists (ParallelUtils.F90:767-784, 829): global number `j + g_beg`
    /// for the `j`-th row past the base, `g_beg` the greatest global number
    /// of the base over the ranks; the owner the AddMatrix's `RowOwner`
    /// (the neighbour list's first entry), every rank holding the row.
    fn register_global(&self, base: &elmer_core::CsrMatrix<f64>, coll: &elmer_core::CsrMatrix<f64>, row_owner: &[usize]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a collection matrix outside a partitioned run"))?;
        let ex = &*ctx.ex;
        let found = ctx.rows_of(base);
        let n = base.nrows;
        let local_ok = found.is_some() && coll.nrows == n + row_owner.len() && row_owner.iter().all(|&o| o < ex.size());
        let mut bad = [if local_ok { 0.0 } else { 1.0 }];
        ex.max_f64(&mut bad);
        let Some((mut gid, mut owner, dirichlet)) = found.filter(|_| bad[0] == 0.0) else {
            return Err(unsupported("global (circuit) rows in a partitioned run whose base system is not registered"));
        };
        let mut g = [gid.iter().copied().max().unwrap_or(0) as f64];
        ex.max_f64(&mut g);
        let g_beg = g[0] as u64;
        for (j, &o) in row_owner.iter().enumerate() {
            gid.push(g_beg + j as u64 + 1);
            owner.push(o);
        }
        ctx.register_global_rows(gid, owner, coll, row_owner.len());
        ctx.set_dirichlet_rows(coll, dirichlet);
        Ok(())
    }
}

/// The global numbers of constraint rows (`SetupExtraDOFs`,
/// ParallelUtils.F90:738 and 813-846): the row constraining base dof
/// `k = InvPerm mod n` in block `b = InvPerm / n` is `GlobalDOFs(k) +
/// (b+1)*g_beg`, `g_beg` the greatest base `GlobalDOFs` of all ranks.
/// Elmer's numbers start at 1, so `g_beg` is the count of base dofs and each
/// block follows the last; ours start at 0, so the stride is the greatest
/// plus one (with the greatest itself, block 0's row on dof 0 took the last
/// base dof's number). `pardofs_all` is 0: no global (AddMatrix) rows here.
/// Collective.
fn extra_gids(ex: &dyn Exchange, base_gid: &[u64], inv_perm: &[u32]) -> Vec<u64> {
    let mut g = [base_gid.iter().copied().max().unwrap_or(0) as f64];
    ex.max_f64(&mut g);
    let g_beg = g[0] as u64 + 1;
    let n = base_gid.len();
    inv_perm.iter().map(|&k| base_gid[k as usize % n] + (k as u64 / n as u64 + 1) * g_beg).collect()
}

/// [`elmer_solver::ParMatrixVector`] over the thread's [`RankContext`]:
/// the matrix's split form ([`elmer_dist::DistCsr`], with the dofs per node
/// it was registered with) times the owned part of `x`, less the rhs summed
/// to the owners ([`elmer_dist::DofLayout::sum_to_owned`]).
struct ParMatVec;

impl elmer_solver::ParMatrixVector for ParMatVec {
    fn owned_residual(&self, a: &elmer_core::CsrMatrix<f64>, x: &[f64], b: &[f64]) -> Result<Vec<f64>, SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a parallel matrix product outside a partitioned run"))?;
        let layout = ctx.layout_of(a).map_err(crate::backend::dist_err)?;
        let m = elmer_dist::DistCsr::from_local(&*ctx.ex, &layout, a).map_err(crate::backend::dist_err)?;
        let m = m.with_ndeg(ctx.dofs_of(a));
        let b_own = layout.sum_to_owned(&*ctx.ex, b);
        let x_own = layout.gather_owned(x);
        let mut y = vec![0.0; x_own.len()];
        m.matvec(&*ctx.ex, &x_own, &mut y);
        let mut r = vec![0.0; layout.n_local()];
        for ((&i, yi), bi) in layout.owned().iter().zip(&y).zip(&b_own) {
            r[i as usize] = yi - bi;
        }
        Ok(r)
    }

    fn sum_shared(&self, a: &elmer_core::CsrMatrix<f64>, v: &mut [f64]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("ParallelSumVector outside a partitioned run"))?;
        let layout = ctx.layout_of(a).map_err(crate::backend::dist_err)?;
        layout.sum_shared(&*ctx.ex, v);
        Ok(())
    }

    fn reduce_sum(&self, s: f64) -> Result<f64, SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("ParallelReduction outside a partitioned run"))?;
        let mut v = [s];
        ctx.ex.sum_f64(&mut v);
        Ok(v[0])
    }
}

/// [`elmer_solver::PointExchange`] over the thread's [`RankContext`]: the
/// bounding boxes to every rank, each rank's unfound points to the ranks
/// whose box holds them, the values found back (InterpolateMeshToMesh.F90).
struct ParPoints;

impl elmer_solver::PointExchange for ParPoints {
    fn exchange(
        &self,
        bbox: Option<[f64; 6]>,
        points: &[[f64; 3]],
        eval: &mut dyn FnMut(&[[f64; 3]]) -> Vec<Option<f64>>,
    ) -> Result<Vec<Option<f64>>, SolverError> {
        let ctx = RankContext::current().ok_or_else(|| unsupported("a point exchange outside a partitioned run"))?;
        let ex = &*ctx.ex;
        let (me, np) = (ex.rank(), ex.size());
        let mut out = vec![None; points.len()];
        let mut total = [points.len() as f64];
        ex.sum_f64(&mut total);
        if total[0] == 0.0 {
            return Ok(out);
        }
        let mine: Vec<u64> = match bbox {
            Some(b) => std::iter::once(1).chain(b.iter().map(|x| x.to_bits())).collect(),
            None => vec![0],
        };
        let boxes = ex.all_to_all_u64(&vec![mine; np]);
        let mut sent: Vec<Vec<usize>> = vec![Vec::new(); np];
        let mut send: Vec<Vec<u64>> = vec![Vec::new(); np];
        for r in (0..np).filter(|&r| r != me) {
            let b = &boxes[r];
            if b.first() != Some(&1) || b.len() < 7 {
                continue;
            }
            let bb: Vec<f64> = b[1..7].iter().map(|&x| f64::from_bits(x)).collect();
            for (j, p) in points.iter().enumerate() {
                if (0..3).any(|a| p[a] < bb[a] || p[a] > bb[a + 3]) {
                    continue;
                }
                sent[r].push(j);
                send[r].extend(p.iter().map(|x| x.to_bits()));
            }
        }
        let got = ex.all_to_all_u64(&send);
        let mut reply: Vec<Vec<u64>> = vec![Vec::new(); np];
        for (r, msg) in got.iter().enumerate() {
            if msg.is_empty() {
                continue;
            }
            let pts: Vec<[f64; 3]> = msg.as_chunks::<3>().0.iter().map(|c| c.map(f64::from_bits)).collect();
            for (k, v) in eval(&pts).into_iter().enumerate() {
                if let Some(v) = v {
                    reply[r].extend([k as u64, v.to_bits()]);
                }
            }
        }
        let back = ex.all_to_all_u64(&reply);
        for (r, msg) in back.iter().enumerate() {
            for pair in msg.as_chunks::<2>().0 {
                out[sent[r][pair[0] as usize]] = Some(f64::from_bits(pair[1]));
            }
        }
        Ok(out)
    }
}

/// The degree of an `Element = "p:N"` definition (a constant `N`, no other
/// tokens).
fn p_degree(e: &str) -> Option<usize> {
    let e = normalize_key(e);
    let mut it = e.split_whitespace();
    let d = it.next()?.strip_prefix("p:")?.parse::<usize>().ok()?;
    it.next().is_none().then_some(d)
}

/// Whether a solver section defines p elements (`Element = "p:N"`).
fn p_solver(p: &ParamMap) -> Option<usize> {
    if p.logical("discontinuous galerkin") == Some(true) {
        return None;
    }
    p.string("element").and_then(p_degree)
}

/// `MatrixParallelInfoDefault` for a p-element solver: nodal dofs
/// `DOFs*(GlobalDOFs(node)-1)+j`, the node's owner; edge dofs
/// `DOFs*(maxnode+maxedofs*(GElementIndex(edge)-1)+j-1)+m`, the first of
/// the edge's `EdgeNeighbourList`; the global bubbles
/// `DOFs*(maxnode+maxedge*maxedofs+maxbdofs*(GElementIndex-1)+l-1)+j`, this
/// rank's (Elmer's 1-based numbers less one). 2D meshes (no faces), or
/// 3D ones whose p elements have only the nodal dofs.
fn register_p_matrices(
    sim: &mut Simulation,
    mesh: &ParMesh,
    ctx: &RankContext,
    edges: &std::collections::HashMap<(u64, u64), (u64, Vec<usize>)>,
) -> Result<(), SolverError> {
    let rank = ctx.ex.rank();
    let node_gid = mesh.node_gids();
    let node_owner = mesh.node_owners();
    let maxv = |v: f64| {
        let mut x = [v];
        ctx.ex.max_f64(&mut x);
        x[0] as u64
    };
    let maxnode = maxv(node_gid.iter().copied().max().unwrap_or(0) as f64);
    let maxedge = maxv(edges.values().map(|e| e.0).max().unwrap_or(0) as f64);
    let mut slots = Vec::new();
    for ix in 0..sim.slots.len() {
        let Some(p) = p_solver(&sim.slots[ix].params) else { continue };
        let slot = &sim.slots[ix];
        let (Some(d), Some(id)) = (slot.solver_dofs(), slot.variable) else { continue };
        let dofs = sim.vars.by_id(id).dofs as u64;
        let edofs = p.saturating_sub(1) as u64;
        // Mesh % MaxBDOFs over the ranks.
        let mut local_b = 0usize;
        for t in 0..mesh.n_bulk() {
            let el = mesh.element(ElemId(t as u32));
            let ne = edge_count(el.etype.0);
            d.element_slots(ElemId(t as u32), &mut slots);
            local_b = local_b.max(slots.len().saturating_sub(el.nodes.len() + ne * edofs as usize));
        }
        let maxbdofs = maxv(local_b as f64);
        let a = d.create_matrix(dofs as usize);
        let mut gid = vec![u64::MAX; a.nrows];
        let mut owner = vec![rank; a.nrows];
        let mut set = |row: usize, g: u64, o: usize| {
            if row < gid.len() {
                gid[row] = g;
                owner[row] = o;
            }
        };
        // The nodal dofs through the permutation, whose first entries are
        // the mesh nodes': a p tetrahedron's element slots follow its
        // ConvertToACTetra order, not its node list.
        let perm = sim.slots[ix].perm.clone().ok_or_else(|| SolverError::fatal("MatrixParallelInfoDefault", "a p-element solver without a permutation"))?;
        for (node, &s) in perm.iter().enumerate().take(node_gid.len()) {
            if s == NO_DOF {
                continue;
            }
            for k in 0..dofs {
                set(s as usize * dofs as usize + k as usize, dofs * (node_gid[node] - 1) + k, node_owner[node]);
            }
        }
        for t in 0..mesh.n_bulk() {
            let e = ElemId(t as u32);
            let el = mesh.element(e);
            let n = el.nodes.len();
            d.element_slots(e, &mut slots);
            // Only the edge and bubble dofs need the element's edges.
            let emap = if slots.len() > n {
                edge_map_2d(el.etype.0).ok_or_else(|| unsupported(format!("p elements of type {} with edge, face or bubble dofs in a partitioned run", el.etype.0)))?
            } else {
                &[]
            };
            for (j, &s) in slots.iter().enumerate() {
                if s == NO_DOF || j < n {
                    continue;
                }
                let base = s as usize * dofs as usize;
                if j < n + emap.len() * edofs as usize {
                    let (l, jj) = ((j - n) / edofs as usize, (j - n) as u64 % edofs);
                    let [a0, b0] = emap[l];
                    let (ga, gb) = (node_gid[el.nodes[a0] as usize], node_gid[el.nodes[b0] as usize]);
                    let key = if ga < gb { (ga, gb) } else { (gb, ga) };
                    let (egid, holders) = edges.get(&key).ok_or_else(|| SolverError::fatal("MatrixParallelInfoDefault", "an edge without a global number"))?;
                    for k in 0..dofs {
                        set(base + k as usize, dofs * (maxnode + edofs * (egid - 1) + jj) + k, holders[0]);
                    }
                } else {
                    let l = (j - n - emap.len() * edofs as usize) as u64;
                    let g = mesh.element_gids()[t];
                    for k in 0..dofs {
                        set(base + k as usize, dofs * (maxnode + maxedge * edofs + maxbdofs * (g - 1) + l) + k, rank);
                    }
                }
            }
        }
        if gid.contains(&u64::MAX) {
            return Err(SolverError::fatal("MatrixParallelInfoDefault", "a p-element row without a global number"));
        }
        let owned: std::sync::Arc<[bool]> = owner.iter().map(|&o| o == rank).collect();
        ctx.register_rows(gid, owner, &a);
        sim.slots[ix].owned_rows = Some(owned);
    }
    Ok(())
}

/// Whether a solver section defines edge elements (`Element` with `e:N`,
/// `N > 0`), neither p nor DG.
fn edge_solver(p: &ParamMap) -> bool {
    p.logical("discontinuous galerkin") != Some(true)
        && p_solver(p).is_none()
        && p.string("element").is_some_and(|e| {
            normalize_key(e).split_whitespace().any(|t| t.strip_prefix("e:").and_then(|d| d.parse::<u32>().ok()).is_some_and(|d| d > 0))
        })
}

/// `MatrixParallelInfoDefault` (ParallelUtils.F90:520-684) for an edge
/// element solver on a 3D mesh: nodal dofs `DOFs*(GlobalDOFs(node)-1)+j`,
/// the node's owner; edge `i`'s dof `j` `DOFs*(maxnode+maxedofs*
/// (GElementIndex(i)-1)+j-1)+m`, the first of its `EdgeNeighbourList`;
/// face `i`'s dof `j` (`j < BDOFs`) after all edges, `DOFs*(maxnode+
/// maxedofs*maxedge+maxfdofs*(GElementIndex(i)-1)+j-1)+m`, the first of
/// its `FaceNeighbourList`; with `Bubbles in Global System` bulk element
/// `i`'s bubble `l` after all faces, `DOFs*(g_beg+maxbdofs*
/// (GElementIndex-1)+l-1)+j`, private to this rank (Elmer's 1-based
/// numbers less one). `edges` are the global numbers and holders, `faces`
/// SParFaceNumbering's, in the order of the sorted edge and face tables.
fn register_edge_matrices(
    sim: &mut Simulation,
    mesh: &ParMesh,
    ctx: &RankContext,
    edges: &[(u64, Vec<usize>)],
    faces: &crate::faces::FaceNumbering,
) -> Result<(), SolverError> {
    const CALLER: &str = "MatrixParallelInfoDefault";
    let rank = ctx.ex.rank();
    let node_gid = mesh.node_gids();
    let node_owner = mesh.node_owners();
    let n_nodes = node_gid.len();
    let maxv = |v: f64| {
        let mut x = [v];
        ctx.ex.max_f64(&mut x);
        x[0] as u64
    };
    let maxnode = maxv(node_gid.iter().copied().max().unwrap_or(0) as f64);
    // maxedge, maxface: the greatest global edge and face numbers.
    let maxedge = maxv(edges.iter().map(|e| e.0).max().unwrap_or(0) as f64);
    let maxface = maxv(faces.numbers.iter().copied().max().unwrap_or(0) as f64);
    let elem_gid = mesh.element_gids();
    for ix in 0..sim.slots.len() {
        if !edge_solver(&sim.slots[ix].params) {
            continue;
        }
        let slot = &sim.slots[ix];
        let (Some(d), Some(id)) = (slot.solver_dofs(), slot.variable) else { continue };
        let dofs = sim.vars.by_id(id).dofs;
        let (offset, edofs) = d.edge_layout();
        let (f_offset, fdofs) = d.face_layout();
        let bubbles = d.bubble_layout();
        let (_, edge_face) = d.ndeg_parts();
        let n_bulk = mesh.n_bulk();
        // Every rank takes the same branch: the checks are agreed on first.
        let local = if d.n_edges() != edges.len() {
            Some(format!("{} edges in the dof layout, {} numbered", d.n_edges(), edges.len()))
        } else if offset != n_nodes {
            Some("edge dofs after other than one slot per node (MaxNDOFs /= 1) in a partitioned run".to_string())
        } else if fdofs > 0 && d.n_faces() != faces.numbers.len() {
            Some(format!("{} faces in the dof layout, {} numbered", d.n_faces(), faces.numbers.len()))
        } else if fdofs > 0 && f_offset != offset + edofs * edges.len() {
            Some("face dofs other than after the edge dofs".to_string())
        } else if edge_face != edofs * edges.len() + fdofs * d.n_faces() {
            Some("edge and face dofs other than MaxEdgeDOFs and MaxFaceDOFs per entity".to_string())
        } else if bubbles.is_some_and(|(_, b)| b > 0) && elem_gid.len() < n_bulk {
            Some("bubble dofs without global element numbers (GElementIndex)".to_string())
        } else {
            None
        };
        let mut bad = [if local.is_some() { 1.0 } else { 0.0 }];
        ctx.ex.max_f64(&mut bad);
        if let Some(m) = local {
            return Err(unsupported(format!("{CALLER}: {m}")));
        }
        if bad[0] != 0.0 {
            return Err(unsupported(format!("{CALLER}: refused on another rank")));
        }
        if fdofs > 0 {
            crate::faces::check_face_bdofs(&*ctx.ex, faces, &|f| d.face_bdofs(f)).map_err(SolverError::Unsupported)?;
        }
        let maxedofs = maxv(edofs as f64);
        let maxfdofs = maxv(fdofs as f64);
        let perm = slot.perm.clone().ok_or_else(|| SolverError::fatal(CALLER, "an edge element solver without a permutation"))?;
        let a = d.create_matrix(dofs);
        let mut gid = vec![u64::MAX; a.nrows];
        let mut owner = vec![rank; a.nrows];
        let dofs = dofs as u64;
        let mut set = |s: u32, g: u64, o: usize| {
            for k in 0..dofs {
                let row = s as usize * dofs as usize + k as usize;
                if row < gid.len() {
                    gid[row] = dofs * g + k;
                    owner[row] = o;
                }
            }
        };
        for (node, &s) in perm.iter().enumerate().take(n_nodes) {
            if s != NO_DOF {
                set(s, node_gid[node] - 1, node_owner[node]);
            }
        }
        for (i, (g, holders)) in edges.iter().enumerate() {
            for j in 0..edofs {
                let s = perm.get(offset + edofs * i + j).copied().unwrap_or(NO_DOF);
                if s != NO_DOF {
                    set(s, maxnode + maxedofs * (g - 1) + j as u64, holders[0]);
                }
            }
        }
        if fdofs > 0 {
            let g_beg = maxnode + maxedofs * maxedge;
            for (i, (&g, holders)) in faces.numbers.iter().zip(&faces.neighbours).enumerate() {
                for j in 0..d.face_bdofs(i) {
                    let s = perm.get(f_offset + fdofs * i + j).copied().unwrap_or(NO_DOF);
                    if s != NO_DOF {
                        set(s, g_beg + maxfdofs * (g - 1) + j as u64, holders[0]);
                    }
                }
            }
        }
        if let Some((b_offset, bdofs)) = bubbles {
            let g_beg = maxnode + maxedge * maxedofs + maxface * maxfdofs;
            let maxbdofs = maxv(bdofs as f64);
            for (i, &g) in elem_gid.iter().enumerate().take(n_bulk) {
                // `Def_Dofs(family, body, 5)`, else the element's own
                // `BDOFs`: `BubbleIndexes(l)` is `MaxBDOFs*(i-1)+l`.
                for l in 0..d.element_bdofs(ElemId(i as u32)) {
                    let s = perm.get(b_offset + bdofs * i + l).copied().unwrap_or(NO_DOF);
                    if s != NO_DOF {
                        set(s, g_beg + maxbdofs * (g - 1) + l as u64, rank);
                    }
                }
            }
        }
        if gid.contains(&u64::MAX) {
            return Err(SolverError::fatal(CALLER, "an edge element row without a global number"));
        }
        let owned: std::sync::Arc<[bool]> = owner.iter().map(|&o| o == rank).collect();
        ctx.register_rows(gid, owner, &a);
        ctx.set_ginterface(&a, edge_ginterface(mesh, &perm, dofs as usize, a.nrows, (offset, edofs, edges), (f_offset, fdofs, faces), |f| d.face_bdofs(f)));
        sim.slots[ix].owned_rows = Some(owned);
    }
    Ok(())
}

/// `GInterface` of the rows of an edge element matrix
/// (MatrixParallelInfoDefault, ParallelUtils.F90:561, 604, 639, 673): a
/// node's row is interface when the node is on more than one partition, an
/// edge's when the edge is (`EdgeInterface`: [`crate::edges::edge_numbers_3d`]
/// lists the partitions of an interface edge, only this one otherwise), a
/// face's by `FaceInterface`, a bubble's never.
fn edge_ginterface(
    mesh: &ParMesh,
    perm: &[u32],
    dofs: usize,
    nrows: usize,
    (offset, edofs, edges): (usize, usize, &[(u64, Vec<usize>)]),
    (f_offset, fdofs, faces): (usize, usize, &crate::faces::FaceNumbering),
    face_bdofs: impl Fn(usize) -> usize,
) -> Vec<bool> {
    let mut g = vec![false; nrows];
    let mut set = |s: u32, v: bool| {
        if s != NO_DOF {
            for k in 0..dofs {
                if let Some(x) = g.get_mut(s as usize * dofs + k) {
                    *x = v;
                }
            }
        }
    };
    for (node, h) in mesh.node_parts().iter().enumerate() {
        set(perm.get(node).copied().unwrap_or(NO_DOF), h.len() > 1);
    }
    for (i, (_, holders)) in edges.iter().enumerate() {
        for j in 0..edofs {
            set(perm.get(offset + edofs * i + j).copied().unwrap_or(NO_DOF), holders.len() > 1);
        }
    }
    if fdofs > 0 {
        for (i, &iface) in faces.interface.iter().enumerate() {
            for j in 0..face_bdofs(i) {
                set(perm.get(f_offset + fdofs * i + j).copied().unwrap_or(NO_DOF), iface);
            }
        }
    }
    g
}

/// The edges of a 2D element type as 0-based node pairs (`GetEdgeMap`).
pub(crate) fn edge_map_2d(code: u16) -> Option<&'static [[usize; 2]]> {
    match code / 100 {
        3 => Some(&[[0, 1], [1, 2], [2, 0]]),
        4 => Some(&[[0, 1], [1, 2], [2, 3], [3, 0]]),
        _ => None,
    }
}

pub(crate) fn edge_count(code: u16) -> usize {
    edge_map_2d(code).map_or(0, <[[usize; 2]]>::len)
}

/// `MatrixParallelInfoDG` (ParallelUtils.F90:341-511) for every DG solver:
/// the global id and owner of each row. Without `DG Reduced Basis` index
/// `j` of an element is `8 (GElementIndex - 1) + j`; with it, a row is the
/// node's `GlobalDOFs` offset by its body group times the largest node id.
/// A row of an element whose nodes are all interface nodes is shared with
/// the partitions of its node (the element's own first when not reduced);
/// any other row is private to this rank. Collective.
fn register_dg_matrices(sim: &mut Simulation, mesh: &ParMesh, ctx: &RankContext) -> Result<(), SolverError> {
    if mesh.element_gids().is_empty() {
        return Ok(());
    }
    let mut slots = Vec::new();
    let rank = ctx.ex.rank();
    let parts = mesh.node_parts();
    let node_gid = mesh.node_gids();
    let mut maxnode = [node_gid.iter().copied().max().unwrap_or(0) as f64];
    ctx.ex.max_f64(&mut maxnode);
    let maxnode = maxnode[0] as u64;
    for ix in 0..sim.slots.len() {
        let slot = &sim.slots[ix];
        if slot.params.logical("discontinuous galerkin") != Some(true) {
            continue;
        }
        let (Some(d), Some(id)) = (slot.solver_dofs(), slot.variable) else { continue };
        let reduced = slot.params.logical("dg reduced basis") == Some(true);
        let ints = |key: &str| match slot.params.get(key) {
            Some(elmer_core::Value::Integer(v)) => Some(v.clone()),
            _ => None,
        };
        let (map, master) = (ints("dg reduced basis mapping"), ints("dg reduced basis master bodies"));
        if reduced && master.is_some() && ints("dg reduced basis slave bodies").is_some() {
            return Err(unsupported("DG Reduced Basis Master and Slave Bodies in a partitioned run"));
        }
        let dofs = sim.vars.by_id(id).dofs;
        let a = d.create_matrix(dofs);
        let mut gid = vec![0u64; a.nrows];
        let mut owner = vec![rank; a.nrows];
        for t in 0..mesh.n_bulk() {
            let el = mesh.element(ElemId(t as u32));
            let all_interface = el.nodes.iter().all(|&n| parts[n as usize].len() > 1);
            let group = if reduced {
                let body = sim.model.body_of_tag(el.tag).unwrap_or(0) as i32;
                (match (&master, &map) {
                    (Some(m), _) => if m.contains(&body) { 1 } else { 2 },
                    (None, Some(m)) => m.get((body - 1).max(0) as usize).copied().unwrap_or(0),
                    (None, None) => body,
                } - 1) as u64
            } else {
                0
            };
            d.element_slots(ElemId(t as u32), &mut slots);
            for (j, &s) in slots.iter().enumerate() {
                if s == NO_DOF {
                    continue;
                }
                let node = el.nodes[j] as usize;
                let base = if reduced {
                    group * maxnode + node_gid[node]
                } else {
                    8 * (mesh.element_gids()[t] - 1) + j as u64 + 1
                };
                for k in 0..dofs {
                    let row = s as usize * dofs + k;
                    if row >= a.nrows {
                        continue;
                    }
                    gid[row] = dofs as u64 * (base - 1) + k as u64;
                    if all_interface {
                        let nl = &parts[node];
                        let own = mesh.element_owners()[t];
                        owner[row] = if !reduced && nl.contains(&own) { own } else { nl[0] };
                    }
                }
            }
        }
        let owned: std::sync::Arc<[bool]> = owner.iter().map(|&o| o == rank).collect();
        ctx.register_rows(gid, owner, &a);
        sim.slots[ix].owned_rows = Some(owned);
    }
    Ok(())
}

/// Runs the case `sif` on the ranks of `ex`, each reading
/// `<Mesh DB>/partitioning.<np>/part.<rank+1>.*` (the mesh DB itself at
/// np=1). Collective. Unsupported input comes back as
/// [`SolverError::Unsupported`] before any file is written. Setup and run
/// errors are not yet agreed between ranks: one that only some ranks hit
/// leaves the others waiting, and the binary's `mpirun` then needs a kill.
pub fn run_partitioned(sif: &Path, ex: Box<dyn Exchange>, log: &dyn Logger) -> Result<ParOutcome, SolverError> {
    let (rank, np) = (ex.rank(), ex.size());
    // ElmerSolver_mpi runs in its working directory wherever the `.sif` is
    // (`sif/case.sif`): the case directory is the empty path.
    let loaded = SifFrontend { mesh: no_mesh }.load_in(sif, Path::new("")).map_err(SolverError::Unsupported)?;
    // The control loop (ElmerSolver.F90:640-735) runs in `elmer-run`'s serial
    // composition only.
    if loaded.control.is_some() {
        return Err(unsupported("a Run Control section in a parallel run"));
    }
    // `Extruded Mesh Slices` turns a Single Mesh job into a partitioned run
    // of the ranks' slices (MeshExtrudeSlices: `Mesh_out % SingleMesh =
    // .FALSE.`).
    let slices = np > 1 && loaded.model.simulation.logical("extruded mesh slices") == Some(true);
    if loaded.model.simulation.logical("single mesh") == Some(true) && !slices {
        return run_single_mesh(loaded, &*ex, log);
    }
    if slices && loaded.model.simulation.logical("single mesh") != Some(true) {
        return Err(SolverError::fatal("MeshExtrudeSlices", "This routine expects either Mesh Modulo or Single Mesh!"));
    }
    let reloads = loaded.reloads;
    let mut model = loaded.model;
    let case_dir: PathBuf = loaded.case_dir;
    // The case's test-local plugin ports, as elmer-run's serial path.
    let fixture_case = elmer_run::fixture_case(&case_dir);
    let registry = elmer_run::solver_registry_for(&fixture_case);
    // VTU output (`Post File` and ResultOutputSolver sections): each rank
    // writes the piece of its partition, `<base>_<np>np<rank+1>`, and rank 0
    // the `.pvtu` (VtuOutputSolver.F90:622-633), into the mesh directory.
    let mut outputs = elmer_run::output::prepare_vtu_output(&mut model, &case_dir, &loaded.mesh_dir, np > 1)?;
    preflight(&model, &registry, np)?;
    // Later `RUN` blocks, as the serial run composes them.
    elmer_run::case::check_reloads(&model, &reloads, &registry)?;
    // A solver that never runs and owns no variable is left out, as a gap in
    // the numbering, unless its procedure is ported: built at setup, it
    // creates its variables (FluxSolver's `<name> Flux`), which the results
    // save, as in a serial run.
    for p in &mut model.solvers {
        let ported = || {
            procedure_of(p)
                .or_else(|| {
                    let eq = p.string("equation")?;
                    elmer_run::case::legacy_procedure(eq).map(|(l, e)| (l.to_string(), e.to_string()))
                })
                .is_some_and(|(lib, entry)| registry.get(&lib, &entry).is_some())
        };
        // A SaveData section is blanked, as serially (`drop_never_savedata`):
        // some of its operators refuse when built.
        let savedata = procedure_of(p).is_some_and(|(lib, _)| lib.eq_ignore_ascii_case("savedata"));
        if runs_never(p) && p.get("variable").is_none() && (savedata || !ported()) {
            p.0.clear();
        }
    }

    let scale = model.simulation.real("coordinate scaling").unwrap_or(1.0);
    let mut mesh = if slices {
        let local = load_mesh(&loaded.mesh_dir, 0, 1, scale).and_then(|base| {
            let slice = elmer_run::case::extrude_slice(&mut model, &base, rank, np)?;
            Ok(ParMesh::from_slice(&slice, rank, np))
        });
        agree(&*ex, local)?
    } else if model.simulation.logical("partition mesh") == Some(true) {
        agree(&*ex, partition_mesh(&model, &loaded.mesh_dir, rank, np, scale, log))?
    } else {
        agree(&*ex, load_mesh(&loaded.mesh_dir, rank, np, scale))?
    };
    elmer_run::case::target_names(&mut model, &loaded.mesh_dir)?;
    // CreateExtrudedMesh (ElmerSolver.F90:897): MeshExtrude of this rank's
    // piece. A first pass on a copy of the model finds the rank's maxima,
    // which the second takes reduced over the ranks.
    let mut maxima = Vec::new();
    let first = if slices {
        Ok(None)
    } else {
        elmer_run::case::extrude_partition(&mut model.clone(), &mesh, &mut |x| {
            maxima.push(x);
            x
        })
    };
    if agree(&*ex, first)?.is_some() {
        // LoadMesh2 makes the discontinuous boundaries and the mesh levels
        // of the mesh before it is extruded.
        if model.simulation.integer("mesh levels").unwrap_or(1) > 1
            || elmer_run::follow::any_follow(&model.boundary_conditions)
            || model.boundary_conditions.iter().any(|bc| bc.logical("discontinuous boundary") == Some(true))
        {
            return Err(unsupported("an extruded partitioned mesh with Mesh Levels, Discontinuous Boundary or Follow * Boundary"));
        }
        let mut g: Vec<f64> = maxima.iter().map(|&x| f64::from(x)).collect();
        ex.max_f64(&mut g);
        let mut g = g.into_iter();
        let ext = elmer_run::case::extrude_partition(&mut model, &mesh, &mut |x| g.next().map_or(x, |v| v as i32))?
            .ok_or_else(|| unsupported("an extrusion the first pass did not make"))?;
        let local = mesh.extruded(&*ex, &ext.mesh, ext.layers, &ext.kept).map_err(|e| SolverError::fatal("MeshExtrude", e));
        mesh = agree(&*ex, local)?;
    }
    // `Solver i :: Mesh = "<name>"`: this rank's piece of each solver mesh
    // under the Mesh DB directory (LoadModel's solver meshes).
    // `Mesh = -single <name>` is read whole by every rank (`Mesh %
    // SingleMesh`, ModelDescription.F90:3189-3196, 3328-3340).
    let mut solver_meshes: Vec<(String, ParMesh, bool)> = Vec::new();
    for s in &model.solvers {
        let Some(text) = s.string("mesh").map(str::trim) else { continue };
        let single = text.starts_with("-single ");
        let name = elmer_solver::multimesh::solver_mesh_name(text).unwrap_or(text);
        if name.split_whitespace().count() != 1 || solver_meshes.iter().any(|(n, _, _)| n == name) {
            continue;
        }
        let db = loaded.mesh_dir.parent().unwrap_or(&loaded.mesh_dir);
        let m = if single { load_mesh(&db.join(name), 0, 1, scale) } else { load_mesh(&db.join(name), rank, np, scale) };
        let m = agree(&*ex, m)?;
        solver_meshes.push((name.to_string(), m, single));
    }
    // CreateDiscontMesh (LoadMesh2) on the loaded piece.
    let n_splits = crate::levels::splits(&model.simulation)?;
    if n_splits > 0 && model.boundary_conditions.iter().any(|bc| bc.logical("discontinuous boundary") == Some(true)) {
        return Err(unsupported("Discontinuous Boundary with Mesh Levels in a partitioned run"));
    }
    let mut discont_perm = None;
    if let Some((m, perm)) = crate::levels::discont(&mesh, &mut model, &*ex)? {
        mesh = m;
        discont_perm = perm.map(Arc::new);
    }
    // PrepareMesh and each SplitMeshEqual follow the curved boundaries.
    crate::levels::follow(&mut mesh, &mut model, &*ex)?;
    for _ in 0..n_splits {
        mesh = crate::levels::split(&mesh, &*ex)?;
        crate::levels::follow(&mut mesh, &mut model, &*ex)?;
    }
    // LoadMesh (MeshLoad.F90:221): RadiationParallelMeshDistribute.
    let radiating = |tag: i32| {
        model.bc_of_tag(tag).and_then(|b| model.boundary_conditions.get(b.checked_sub(1)?)).is_some_and(|bc| {
            bc.string("radiation").is_some_and(|r| normalize_key(r) == "diffuse gray") || bc.logical("radiator bc") == Some(true)
        })
    };
    let foreign = mesh.radiation_distribute(&*ex, &radiating);
    let coords = elmer_run::coordinate_system(&model, &mesh)?;
    elmer_run::case::legacy_solvers(&mut model, coords);
    elmer_run::case::radiation_factor_mesh(&mut model, &loaded.mesh_dir);
    elmer_run::install_fe(coords.dim)?;
    // The electromagnetic solvers' _Init0 / _Init, as the serial run: the
    // edge solvers' `Element`, the circuit solvers' host slots,
    // MagnetoDynamics2D's `Apply Mortar BCs`.
    elmer_run::case::magneto_init_sections(&mut model, coords.dim, log)?;
    let node_shared = mesh.node_parts().iter().map(|h| h.len() > 1).collect();
    let (ctx, _guard) = RankContext::install(ex, mesh.node_gids().to_vec(), mesh.node_owners().to_vec(), node_shared);
    let comm: &dyn Communicator = &*ctx.ex;
    let any_p = model.solvers.iter().any(|p| !runs_never(p) && p_solver(p).is_some());
    let mut p_edges = std::collections::HashMap::new();
    let any_dg = model.solvers.iter().any(|p| p.logical("discontinuous galerkin") == Some(true));
    // Linear p elements (`Element = "p:1"`) have only the nodal dofs, so a
    // 3D mesh needs neither SParEdgeNumbering's nor SParFaceNumbering's
    // global numbers; register_p_matrices refuses an element with more.
    let linear_p = !any_dg && model.solvers.iter().filter(|p| !runs_never(p)).filter_map(p_solver).all(|d| d == 1);
    // A DG solver that never runs (VectorHelmholtzCalcFields' holder of the
    // elemental fields) has no matrix whose dofs need the global edges.
    let dg_runs = model.solvers.iter().any(|p| !runs_never(p) && p.logical("discontinuous galerkin") == Some(true));
    let numbered_3d = mesh.dim() != 2 && (linear_p || (!any_p && !dg_runs));
    if np > 1 && (any_p || any_dg) && !numbered_3d {
        if mesh.dim() != 2 {
            return Err(unsupported("Discontinuous Galerkin or p elements above p:1 on a partitioned 3D mesh (SParFaceNumbering)"));
        }
        let edges = elmer_solver::dg_edges(&mesh)?;
        let (keys, holders) = crate::edges::edge_numbers_with_holders(&*ctx.ex, &mesh, &edges).map_err(SolverError::Unsupported)?;
        let gid = mesh.node_gids();
        for ((_, _, nodes), (&k, h)) in edges.iter().zip(keys.iter().zip(holders)) {
            let (a, b) = (gid[nodes[0] as usize], gid[nodes[1] as usize]);
            p_edges.insert(if a < b { (a, b) } else { (b, a) }, (k, h));
        }
        mesh.set_edge_order(keys);
    }
    // SParEdgeNumbering of a 3D mesh for the edge element solvers: the
    // global numbers and holders of the edges, in ascending global order
    // (the order the edge table is sorted in).
    let any_edge = model.solvers.iter().any(|p| !runs_never(p) && edge_solver(p));
    let mut edges_3d: Vec<(u64, Vec<usize>)> = Vec::new();
    let mut faces_3d = crate::faces::FaceNumbering::default();
    let mut interface_faces = std::collections::HashSet::new();
    if any_edge {
        if mesh.dim() != 3 {
            return Err(unsupported("edge elements on a partitioned 2D mesh"));
        }
        if any_p || dg_runs {
            return Err(unsupported("edge elements beside p or DG solvers on a partitioned 3D mesh"));
        }
        let list = elmer_run::elmer_pdofs::pmesh::first_visit_edges_3d(&mesh).map_err(|e| unsupported(e.to_string()))?;
        let (keys, holders) = crate::edges::edge_numbers_3d(&*ctx.ex, &mesh, &list).map_err(SolverError::Unsupported)?;
        edges_3d = keys.iter().copied().zip(holders).collect();
        edges_3d.sort_by_key(|e| e.0);
        mesh.set_edge_order(keys);
        // SParFaceNumbering (ParallelNonNodalElements): the faces in
        // ascending global order, as the face table is sorted.
        let list = elmer_run::elmer_pdofs::pmesh::first_visit_faces_3d(&mesh).map_err(|e| unsupported(e.to_string()))?;
        let numbered = crate::faces::face_numbers_3d(&*ctx.ex, &mesh, &list).map_err(SolverError::Unsupported)?;
        let mut order: Vec<usize> = (0..list.len()).collect();
        order.sort_by_key(|&i| numbered.numbers[i]);
        faces_3d = crate::faces::FaceNumbering {
            numbers: order.iter().map(|&i| numbered.numbers[i]).collect(),
            interface: order.iter().map(|&i| numbered.interface[i]).collect(),
            neighbours: order.iter().map(|&i| numbered.neighbours[i].clone()).collect(),
        };
        interface_faces = list
            .iter()
            .zip(&numbered.interface)
            .filter(|&(_, &i)| i)
            .map(|(f, _)| {
                let mut k = f.nodes.clone();
                k.sort_unstable();
                k
            })
            .collect();
        mesh.set_face_order(numbered.numbers);
    }

    // The partition's node coordinates, movable by the solvers that assign
    // `Mesh % Nodes` (mesh mappers, SunAngle's heights), as the serial run's.
    let moving = elmer_run::MovableMesh::new(&mesh);
    let _motion = moving.install();
    elmer_run::elmer_fixtures::registry::init_sections(&fixture_case, &mut model);
    elmer_run::case::isosurface_init_sections(&mut model);
    elmer_run::case::scanned_field_init_sections(&mut model)?;
    // The lumped-matrix flags' `_init` expansion (constraint modes, `Optimize
    // Bandwidth = False`) before the permutations exist.
    elmer_run::lumped_matrix_inits(&mut model);
    let mut sim = Simulation::new(model);
    let mesh_names: Vec<String> = solver_meshes.iter().map(|(n, _, _)| n.clone()).collect();
    for (name, m, single) in solver_meshes {
        let ix = sim.add_solver_mesh(&name, Arc::new(m));
        if single {
            sim.set_solver_mesh_single(ix);
        }
    }
    sim.backends.points = Some(Box::new(ParPoints));
    sim.backends.matvec = Some(Box::new(ParMatVec));
    sim.backends.collection = Some(Box::new(ParCollect));
    sim.set_matc(Rc::new(SifMatc));
    sim.backends.assembly = Some(Box::new(ParAssembly));
    sim.backends.linear = linear_registry();
    // Basis and quadrature for the simulation's own integrals (component
    // reductions), as the serial run installs them.
    sim.backends.fe = Some(elmer_run::fe_backend(coords.dim));
    // The p and DG dofs, as the serial composition installs them.
    let degree: Arc<elmer_run::elmer_pdofs::solver::MatcFn> = Arc::new(|f: &str, cx: [f64; 4]| {
        use elmer_solver::elmer_expr::MatcEngine;
        elmer_run::SifMatc.eval_with("cx", f, &cx)?.first().copied().ok_or_else(|| format!("MATC {f}: no value"))
    });
    sim.backends.dofs = Some(Box::new(elmer_run::elmer_pdofs::PDofsBackend::new().with_matc(degree)));
    sim.backends.nodes = Some(Box::new(ParNodes));
    sim.backends.eigen = Some(Arc::new(crate::eigen::ParEigen));
    elmer_run::elmer_fixtures::registry::install_live(&fixture_case, &mut sim, &moving);
    if let Some(h) = mesh.halo_elements() {
        sim.set_halo_elements(h.into());
    }
    if !mesh.element_gids().is_empty() {
        sim.set_element_gids(mesh.element_gids().into());
    }
    sim.set_node_gids(mesh.node_gids().into());
    sim.set_node_parts(mesh.node_parts().into());
    if any_edge {
        sim.set_interface_faces(Arc::new(interface_faces));
    }
    if foreign.iter().any(|&f| f) {
        sim.set_foreign_boundary(foreign.into());
    }
    // `Apply Conforming BCs`: each rank's ConformingNodePerm /
    // ConformingEdgePerm of its own partition, as PeriodicPermutation
    // makes them.
    sim.backends.conforming = elmer_run::conforming_map(&sim.model, &mesh, coords.dim, log)?.map(Arc::new);
    if let Some(map) = &sim.backends.conforming {
        ctx.set_conformed(&map.partner);
    }
    // `SetInitialConditions`: the initial conditions (in `setup`), the
    // solvers' and the Simulation's `Restart File`, then the Dirichlet
    // initialisation (in the restart), as the serial run composes them.
    let restarts = sim.model.simulation.get("restart file").is_some()
        || sim.model.simulation.get("start time").is_some()
        || sim.model.simulation.logical("restart before initial conditions") == Some(true)
        || sim.model.solvers.iter().any(|p| p.get("restart file").is_some());
    sim.restart_follows = restarts;
    sim.setup(&moving, &registry, log, comm)?;
    if restarts {
        elmer_solver::restart_partitioned(&mut sim, &moving, &loaded.mesh_dir, &case_dir, log, comm)?;
    }
    register_dg_matrices(&mut sim, &mesh, &ctx)?;
    if np > 1 {
        register_p_matrices(&mut sim, &mesh, &ctx, &p_edges)?;
    }
    if any_edge {
        register_edge_matrices(&mut sim, &mesh, &ctx, &edges_3d, &faces_3d)?;
    }
    if let Some(writer) = elmer_run::result_file::writer(&sim.model, &loaded.mesh_dir, rank, np, log) {
        sim.set_save_current(Box::new(writer));
    }
    // Each solver mesh saves its own `<mesh name>/<Output File>.<rank>`.
    for (k, name) in mesh_names.iter().enumerate() {
        if let Some(writer) = elmer_run::result_file::writer(&sim.model, &case_dir.join(name), rank, np, log) {
            sim.set_solver_mesh_writer(k + 1, Box::new(writer));
        }
    }
    sim.set_node_owned(mesh.owned_nodes().into());
    let halo: Option<Arc<[bool]>> = (np > 1).then(|| match mesh.halo_elements() {
        Some(h) => h.into(),
        None => vec![false; mesh.n_bulk() + mesh.n_boundary()].into(),
    });
    for out in &mut outputs {
        out.select_fields(&sim, mesh.dim())?;
        if let Some(h) = &halo {
            out.set_partition_halo(h.clone());
        }
    }
    let written = Arc::new(Mutex::new(Vec::new()));
    for out in outputs {
        let id = out.index + 1;
        let slot = sim
            .slots
            .iter_mut()
            .find(|s| s.id == id)
            .ok_or_else(|| SolverError::fatal("ResultOutputSolver", format!("no slot for Solver {id}")))?;
        slot.set_instance(Box::new(out.into_solver(Arc::clone(&written)).in_job(rank, np)));
    }
    // `Apply Mortar BCs`: each rank's constraint rows from its own boundary
    // elements, numbered by SetupExtraDOFs ([`ParCollect`]).
    elmer_run::mortar::wrap(&mut sim, &registry, coords.dim, &case_dir, discont_perm, &|_| false)?;
    // `Apply Contact BCs`: each rank's contact projectors from its own
    // boundary elements (MortarUtils.F90:1938-1942, 3529-3531).
    elmer_run::case::install_contact(&mut sim, &case_dir, coords.dim);
    for slot in &mut sim.slots {
        if slot.variable.is_some() {
            prepare_slot(&mut slot.params);
        }
    }
    let mut report = sim.run(&moving, log, comm)?;
    // Each further `RUN` block (`ReloadInputFile`), as elmer-run's serial
    // composition runs it; a block's `Linear System Scaling` goes through
    // the parallel switch again.
    for block in &reloads {
        sim.reload(block, &moving, &registry, log, comm)?;
        elmer_run::case::rebuild_changed(&mut sim, block, &registry)?;
        if let Some(assembly) = sim.backends.assembly.as_mut() {
            assembly.reload_boundary_conditions(&sim.model.boundary_conditions);
        }
        for slot in &mut sim.slots {
            let rescaled = block.solvers.get(slot.id - 1).is_some_and(|b| b.get("linear system scaling").is_some());
            if slot.variable.is_some() && rescaled {
                prepare_slot(&mut slot.params);
            }
        }
        if let Some(writer) = elmer_run::result_file::writer(&sim.model, &loaded.mesh_dir, rank, np, log) {
            sim.set_save_current(Box::new(writer));
        }
        report = sim.run(&moving, log, comm)?;
    }
    let passed = finalize_reference(&sim.reference, &case_dir, log, comm)?;
    let norms = sim
        .slots
        .iter()
        .filter_map(|s| Some((s.id, sim.vars.by_id(s.variable?).conv.norm)))
        .collect();
    Ok(ParOutcome { report, norms, passed })
}

/// `Single Mesh = True`: every rank reads the whole mesh DB and runs the
/// case serially through `elmer-run` (`Mesh % SingleMesh` turns Elmer's
/// parallel paths off), as one rank of the job: rank 0 writes
/// `TEST.PASSED_<np>`, VTU pieces are named per rank, and `Parallel Slices`
/// gives each rank its own slice. Not reproduced: the maximum of the
/// nonlinear change over slices (`ComputeChange` with `Number Of Slices >
/// 1`), which only matters when a slice would otherwise stop iterating
/// earlier than another.
fn run_single_mesh(loaded: elmer_run::LoadedCase, job: &dyn Exchange, log: &dyn Logger) -> Result<ParOutcome, SolverError> {
    let scale = loaded.model.simulation.real("coordinate scaling").unwrap_or(1.0);
    let mesh = agree(job, ParMesh::read_serial(&loaded.mesh_dir, scale).map_err(|e| SolverError::fatal("LoadMesh", e)))?;
    let case = elmer_run::Case {
        model: loaded.model,
        reloads: loaded.reloads,
        mesh: &mesh,
        case_dir: loaded.case_dir,
        mesh_dir: loaded.mesh_dir,
    };
    let job: &dyn Communicator = job;
    let out = elmer_run::run_case_with(case, log, &elmer_run::RunEnv { job, globals: Vec::new() })?;
    Ok(ParOutcome { report: out.report, norms: out.norms, passed: out.passed })
}

/// The partitioned run behind `elmer-cli`'s [`Engine`]: one run per process
/// over the transport it was built with.
///
/// `elmer-cli`'s driver still refuses native runs under more than one MPI
/// rank before it asks the engine; until it gains a way to ask the engine
/// first, the `elmer-mpi-run` binary is the entry point.
pub struct MpiEngine {
    ex: Mutex<Option<Box<dyn Exchange>>>,
}

impl MpiEngine {
    pub fn new(ex: Box<dyn Exchange>) -> Self {
        MpiEngine { ex: Mutex::new(Some(ex)) }
    }

    /// Runs `sif` and maps the result to the process outcome, printing a
    /// fatal error the way `elmer-cli` does.
    pub fn run_sif(&self, sif: &Path, log: &dyn Logger, fatal: &dyn Fn(&str, &str)) -> EngineOutcome {
        let Some(ex) = self.ex.lock().unwrap_or_else(|e| e.into_inner()).take() else {
            return EngineOutcome::Refused(vec!["one partitioned run per process".into()]);
        };
        match run_partitioned(sif, ex, log) {
            Ok(_) => EngineOutcome::Done(ExitCode::Pass),
            Err(
                e @ (SolverError::Unsupported(_)
                | SolverError::NotWired(_)
                | SolverError::Linalg(LinalgError::Unsupported(_))),
            ) => EngineOutcome::Refused(vec![e.to_string()]),
            Err(e) => {
                let (caller, msg) = match &e {
                    SolverError::Fatal { caller, msg } | SolverError::Numerical { caller, msg } => (caller.as_str(), msg.clone()),
                    other => ("MAIN", other.to_string()),
                };
                fatal(caller, &msg);
                EngineOutcome::Done(ExitCode::Fail)
            }
        }
    }
}

impl Engine for MpiEngine {
    fn run(&self, req: &RunRequest<'_>, log: &ElmerLogger) -> EngineOutcome {
        self.run_sif(req.sif, log, &|caller, msg| log.fatal(caller, msg))
    }
}

/// How one rank's process ends after [`MpiEngine::run_sif`].
#[derive(Debug, PartialEq, Eq)]
pub struct Ending {
    pub code: ExitCode,
    /// For stderr: `elmer-mpi-run: rank R: refused: <reason>`, one per reason.
    pub lines: Vec<String>,
    /// End the job with `MPI_Abort` instead of `MPI_Finalize`.
    pub abort: bool,
}

/// A refusal or a fatal error on one rank ends the whole job, as Fortran's
/// `Fatal` (Messages.F90) ends the run. An error here need not be
/// collective: a rank that refuses alone leaves the others in their next
/// collective, where `MPI_Finalize` would wait for it forever, so any rank
/// that does not pass aborts the job (`ParallelFinalize`,
/// ParallelUtils.F90:74-83, is the orderly end of a run that passed).
/// Every rank reports its own reasons, so the one that refused is named
/// even when it is not rank 0.
pub fn ending(outcome: EngineOutcome, rank: usize, size: usize) -> Ending {
    let (code, reasons) = match outcome {
        EngineOutcome::Done(c) => (c, Vec::new()),
        EngineOutcome::Refused(r) => (ExitCode::Refuse, r),
    };
    let lines = reasons.iter().map(|r| format!("elmer-mpi-run: rank {rank}: refused: {r}")).collect();
    Ending { code, lines, abort: size > 1 && code != ExitCode::Pass }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_dist::ThreadComm;
    use std::collections::HashMap;

    /// Two ranks: rank 0 holds base dofs 0 1 2 and constrains dof 0 in
    /// blocks 0 and 1; rank 1 holds 2 3 and constrains dof 3 in block 0.
    /// Numbered with the greatest dof (3) as the stride, block 0's row on
    /// dof 0 was 3, base dof 3's own number, and block 1's row on dof 0 and
    /// block 0's on dof 3 were both 6. Elmer's 1-based numbers, less one,
    /// are 4, 8 and 7.
    #[test]
    fn constraint_rows_number_apart_from_base_and_other_blocks() {
        let out = ThreadComm::run(2, |ex| {
            let (gid, inv_perm): (Vec<u64>, Vec<u32>) =
                if elmer_core::Communicator::rank(ex) == 0 { (vec![0, 1, 2], vec![0, 3]) } else { (vec![2, 3], vec![1]) };
            let extra = extra_gids(ex, &gid, &inv_perm);
            let n = gid.len();
            let rows: Vec<(u64, (u64, u64))> = inv_perm.iter().zip(&extra).map(|(&k, &g)| (g, (gid[k as usize % n], k as u64 / n as u64 + 1))).collect();
            (gid, rows)
        });
        assert_eq!(out[0].1.iter().map(|r| r.0).collect::<Vec<_>>(), [4, 8]);
        assert_eq!(out[1].1.iter().map(|r| r.0).collect::<Vec<_>>(), [7]);
        // One meaning per global number: (dof, 0) for a base row, (dof, b+1)
        // for block b's constraint row.
        let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
        for (gid, rows) in &out {
            for (g, what) in gid.iter().map(|&g| (g, (g, 0))).chain(rows.iter().copied()) {
                assert_eq!(*seen.entry(g).or_insert(what), what, "global number {g}");
            }
        }
    }

    #[test]
    fn a_refusal_on_one_rank_aborts_the_job() {
        // Two ranks: rank 1 refuses, rank 0 passes (or would wait in a
        // collective for rank 1). Rank 1 aborts with its own reason.
        let e = ending(EngineOutcome::Refused(vec!["unsupported: anti axial projector".into()]), 1, 2);
        assert_eq!(e.code, ExitCode::Refuse);
        assert_eq!(e.lines, vec!["elmer-mpi-run: rank 1: refused: unsupported: anti axial projector"]);
        assert!(e.abort);
        let e = ending(EngineOutcome::Done(ExitCode::Pass), 0, 2);
        assert_eq!(e, Ending { code: ExitCode::Pass, lines: vec![], abort: false });
    }

    #[test]
    fn a_fatal_error_aborts_but_one_rank_exits() {
        assert!(ending(EngineOutcome::Done(ExitCode::Fail), 3, 4).abort);
        let e = ending(EngineOutcome::Refused(vec!["x".into()]), 0, 1);
        assert_eq!((e.code, e.abort), (ExitCode::Refuse, false));
    }

    #[test]
    fn serial_only_solvers_are_refused_by_name() {
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("DataToFieldSolver DataToFieldSolver".into()));
        assert_eq!(unported_in_parallel(&p), Err("DataToFieldSolver"));
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("ModelPDE AdvDiffSolver".into()));
        assert_eq!(unported_in_parallel(&p), Ok(()));
        p.insert("CutFEM", Value::Logical(true));
        assert_eq!(unported_in_parallel(&p), Err("CutFEM"));
    }
}
