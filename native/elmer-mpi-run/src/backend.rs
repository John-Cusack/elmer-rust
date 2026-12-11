//! The `elmer-solver` backends of a partitioned run.
//!
//! * [`ParAssembly`]: `elmer-solver`'s default assembly, plus
//!   `EnforceDirichletConditions`' parallel branch: Dirichlet rows are
//!   communicated to every rank holding a copy (`CommunicateDirichletBCs`)
//!   and scaled by the diagonal summed over ranks.
//! * [`linear_registry`]: the HUTI methods as distributed solves
//!   (`elmer_dist::dist_solve`: split matrix, block-local preconditioner,
//!   parallel diagonal scaling).
//! * [`prepare_slot`]: the per-solver keywords that route `elmer-solver`'s
//!   serial steps to the parallel ones.

use elmer_core::{
    normalize_key, CsrMatrix, ElemId, IterativeSolver, LinalgError, LinearOperator, LocalSystem, MeshView, ParamMap,
    Params, Preconditioner, SolveStats, SolveStatus, Value,
};
use elmer_dist::{
    dist_solve_kept, rhs_round_trip, row_equilibrate, row_round_trip, scaling_round_trip, DistCsr, DistError, DistPrecond, DistSolveOptions, DofLayout, Exchange,
    KeptPrecond,
};
use elmer_krylov::Huti;
use elmer_itermethods::IterMethodsConfig;
use elmer_sparse::Ilu;
use elmer_solver::{AssemblyBackend, ElmerAssembly, LinearSolverRegistry, Perm, SolverError};

use crate::context::RankContext;

/// Where [`prepare_slot`] keeps the section's own `Linear System Scaling`
/// once it has switched `elmer-solver`'s serial scaling off.
pub const SCALING_KEY: &str = "mpi run: linear system scaling";

/// The HUTI methods `elmer_dist::dist_solve` runs (IterSolve's names).
pub const PARALLEL_METHODS: [&str; 6] = ["bicgstab", "bicgstab2", "tfqmr", "cgs", "cg", "gmres"];

/// The IterativeMethods.F90 Krylov methods (`elmer-itermethods`), run on
/// the same split matrix: their inner products already reduce through the
/// communicator.
pub const ITERMETHODS: [&str; 3] = ["bicgstabl", "gcr", "idrs"];

/// The section's linear solver method, IterSolve's default `bicgstab` when
/// absent.
pub fn method_of(p: &ParamMap) -> String {
    p.string("linear system iterative method").map_or_else(|| "bicgstab".into(), normalize_key)
}

/// Preconditioner, scaling and HUTI settings of a parallel solve. For the
/// [`ITERMETHODS`] the HUTI part is read as for CG, which shares the
/// tolerance, iteration and abort keywords; only the preconditioner, the
/// scaling and the abort flag are used.
pub fn dist_options(p: &ParamMap) -> Result<DistSolveOptions, SolverError> {
    let mut opts = if ITERMETHODS.contains(&method_of(p).as_str()) {
        let mut q = p.clone();
        q.insert("Linear System Iterative Method", Value::Str("cg".into()));
        DistSolveOptions::from_params(&q)?
    } else {
        DistSolveOptions::from_params(p)?
    };
    if opts.null_edges.is_some() {
        opts.null_edges = Some(p.integer(elmer_solver::linsys::EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize));
    }
    // ScaleLinearSystem (MatrixScaling.F90:84-108): `Linear System Row
    // Equilibration` before the scaling method.
    opts.row_equilibration = scaling_of(p) && row_equilibration_of(p);
    // The row sums of the assembled matrix instead of the partitions' own
    // parts (MatrixScaling.F90:542-551).
    if opts.row_equilibration && p.logical("row equilibration use m-v") == Some(true) {
        return Err(SolverError::Unsupported("Row Equilibration Use M-V in parallel".into()));
    }
    // IterSolve.F90:1126-1133 relaxes the diagonal for the factorization.
    if p.real("linear system ilu factor").is_some_and(|f| f > f64::EPSILON) && !matches!(opts.precond, DistPrecond::None | DistPrecond::Diagonal) {
        return Err(SolverError::Unsupported("Linear System ILU Factor in parallel".into()));
    }
    let diagonal = match p.string("linear system scaling method").map(normalize_key).as_deref() {
        None | Some("diagonal") => true,
        Some(m) if scaling_of(p) && !opts.row_equilibration && m != "none" => {
            return Err(SolverError::Unsupported(format!("Linear System Scaling Method = {m} in parallel")));
        }
        _ => false,
    };
    opts.scaling = opts.row_equilibration || (scaling_of(p) && diagonal);
    Ok(opts)
}

/// Whether `ScaleLinearSystem` picks the row equilibration
/// (MatrixScaling.F90:84-98): `Linear System Row Equilibration`, else the
/// scaling method `row equilibration` or `rowsum`.
pub(crate) fn row_equilibration_of(p: &ParamMap) -> bool {
    p.logical("linear system row equilibration") == Some(true)
        || matches!(p.string("linear system scaling method").map(normalize_key).as_deref(), Some("row equilibration" | "rowsum"))
}

pub(crate) fn dist_err(e: DistError) -> SolverError {
    match e {
        DistError::Linalg(l) => SolverError::Linalg(l),
        other => SolverError::fatal("ParallelIter", other.to_string()),
    }
}

fn no_context() -> SolverError {
    SolverError::NotWired("parallel backend used outside a partitioned run".into())
}

/// Switches a solver section to the parallel path: `Linear System
/// Scaling` is moved to [`SCALING_KEY`] and set false, so `elmer-solver`
/// does not scale with the unsummed local diagonal; the distributed solve
/// scales with the summed one, as `ScaleLinearSystem` does in parallel.
/// (`Nonlinear System Consistent Norm` needs nothing here: the run gives
/// `elmer-solver` the node ownership, [`elmer_solver::Simulation::set_node_owned`].)
pub fn prepare_slot(params: &mut ParamMap) {
    let scaling = params.logical("linear system scaling").unwrap_or(true);
    params.insert(SCALING_KEY, Value::Logical(scaling));
    params.insert("Linear System Scaling", Value::Logical(false));
}

/// The section's `Linear System Scaling` as it was before [`prepare_slot`].
pub(crate) fn scaling_of(params: &ParamMap) -> bool {
    params.logical(SCALING_KEY).or_else(|| params.logical("linear system scaling")).unwrap_or(true)
}

/// [`ElmerAssembly`] with the parallel Dirichlet conditions. Every matrix it
/// creates is recorded in the [`RankContext`] with its dof layout.
pub struct ParAssembly;

impl AssemblyBackend for ParAssembly {
    fn build_perm(&self, mesh: &dyn MeshView, active: &[ElemId], optimize_bandwidth: bool) -> Perm {
        ElmerAssembly.build_perm(mesh, active, optimize_bandwidth)
    }

    fn build_perm_for(&self, mesh: &dyn MeshView, active: &[ElemId], params: &ParamMap) -> Result<Perm, SolverError> {
        ElmerAssembly.build_perm_for(mesh, active, params)
    }

    /// InitialPermutation over a permutation of `Ndeg` entries (the other
    /// solvers' edge and face dofs on the mesh), as the serial run numbers
    /// a nodal solver beside an edge element one.
    fn build_perm_ndeg(&self, mesh: &dyn MeshView, active: &[ElemId], params: &ParamMap, ndeg: usize) -> Result<Perm, SolverError> {
        ElmerAssembly.build_perm_ndeg(mesh, active, params, ndeg)
    }

    fn build_perm_coupled(
        &self,
        mesh: &dyn MeshView,
        active: &[ElemId],
        params: &ParamMap,
        extra: &[(u32, Vec<u32>)],
    ) -> Result<Option<Perm>, SolverError> {
        ElmerAssembly.build_perm_coupled(mesh, active, params, extra)
    }

    fn create_matrix(&self, mesh: &dyn MeshView, active: &[ElemId], perm: &Perm, dofs: usize) -> CsrMatrix<f64> {
        let a = ElmerAssembly.create_matrix(mesh, active, perm, dofs);
        if let Some(ctx) = RankContext::current() {
            ctx.register(&perm.perm, dofs, &a);
        }
        a
    }

    fn pattern_changed(&self, perm: &Perm, dofs: usize, a: &CsrMatrix<f64>) {
        if let Some(ctx) = RankContext::current() {
            ctx.register(&perm.perm, dofs, a);
        }
    }

    fn register_other(&self, perm: &Perm, dofs: usize, a: &CsrMatrix<f64>) {
        if let Some(ctx) = RankContext::current() {
            if !ctx.is_registered(a) {
                ctx.register(&perm.perm, dofs, a);
            }
        }
    }

    fn add_local(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], slots: &[u32], local: &LocalSystem) {
        ElmerAssembly.add_local(a, rhs, slots, local);
    }

    fn apply_dirichlet(&self, a: &mut CsrMatrix<f64>, rhs: &mut [f64], fixed: &[(u32, f64)], params: &ParamMap) {
        if let Err(e) = self.try_apply_dirichlet(a, rhs, fixed, params) {
            panic!("apply_dirichlet: {e}");
        }
    }

    fn rows_owned(&self, a: &CsrMatrix<f64>) -> Option<Vec<bool>> {
        RankContext::current()?.rows_owned(a)
    }

    fn total_feti_conditions(&self, a: &CsrMatrix<f64>, conditions: &[(u32, f64)]) -> Result<(), SolverError> {
        let ctx = RankContext::current().ok_or_else(no_context)?;
        if !ctx.set_feti_conditions(a, conditions) {
            return Err(SolverError::fatal("FetiAddDtoB", "a matrix the parallel assembly did not create"));
        }
        Ok(())
    }

    /// `EnforceDirichletConditions` (BoundaryConditionUtils.F90:3269) in
    /// parallel. Collective.
    fn try_apply_dirichlet(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) -> Result<(), SolverError> {
        if elmer_solver::solver::total_feti(params) {
            return Err(SolverError::Unsupported("Total Feti with Dirichlet conditions the solver applies itself".into()));
        }
        let ctx = RankContext::current().ok_or_else(no_context)?;
        let layout = ctx.layout_of(a).map_err(dist_err)?;
        let ex = &*ctx.ex;
        let n = a.nrows;

        // CommunicateDirichletBCs (BoundaryConditionUtils.F90:3182): a
        // shared dof constrained on any rank is constrained on all its
        // holders. A holder that constrains it keeps its own value; the
        // others take the value of the lowest-rank holder that does (the
        // first one received). NaN marks an unconstrained copy.
        let mut value = vec![f64::NAN; n];
        for &(row, v) in fixed {
            let r = row as usize;
            if r >= n {
                return Err(SolverError::Linalg(LinalgError::Dim(format!("Dirichlet row {r} >= {n}"))));
            }
            // A repeated row keeps its last value, as in the serial path.
            value[r] = v;
        }
        layout.reduce_shared(ex, &mut value, |h, me| {
            match h.iter().find(|&&(r, _)| r == me) {
                Some(&(_, v)) if !v.is_nan() => v,
                _ => h.iter().find(|&&(r, v)| r != me && !v.is_nan()).map_or(f64::NAN, |&(_, v)| v),
            }
        });
        let all: Vec<(u32, f64)> = (0..n).filter(|&r| !value[r].is_nan()).map(|r| (r as u32, value[r])).collect();
        // For the mass rows of an eigen system (CRS_ZeroRow /
        // CRS_SetSymmDirichlet zero them for every constrained copy).
        ctx.set_dirichlet_rows(a, all.iter().map(|&(r, _)| r).collect());
        let mut total = [all.iter().filter(|&&(r, _)| layout.owned_pos()[r as usize] != elmer_core::NO_DOF).count() as f64];
        ex.sum_f64(&mut total);
        if total[0] == 0.0 {
            return Ok(());
        }

        // ScaleLinearSystem(ApplyScaling=.FALSE.) before any row changes.
        // Its complex branch once `A % COMPLEX` is set (MatrixScaling.F90:
        // 138-182; elmer_solver::assembly::MATRIX_COMPLEX).
        let scaled = params.logical("linear system dirichlet scaling").unwrap_or_else(|| scaling_of(params));
        let complex = params.logical(elmer_solver::assembly::MATRIX_COMPLEX) == Some(true);
        let row_sum = scaled && row_equilibration_of(params);
        let s = if !scaled {
            None
        } else if row_sum {
            if params.logical("row equilibration use m-v") == Some(true) {
                return Err(SolverError::Unsupported("Row Equilibration Use M-V in parallel".into()));
            }
            Some(if complex { summed_complex_row_scaling(ex, &layout, a)? } else { summed_row_scaling(ex, &layout, a) })
        } else {
            match params.string("linear system scaling method").map(normalize_key).as_deref() {
                None | Some("diagonal") if complex => Some(summed_complex_diagonal_scaling(ex, &layout, a)?),
                None | Some("diagonal") => Some(summed_diagonal_scaling(ex, &layout, a)),
                Some("none") => None,
                Some(m) => return Err(SolverError::Unsupported(format!("Linear System Scaling Method = {m} in parallel"))),
            }
        };

        let mode = elmer_assembly::DirichletMode {
            symmetric: params.logical("linear system symmetric").unwrap_or(false),
            scaling: elmer_assembly::DirichletScaling::None,
        };
        elmer_assembly::apply_dirichlet(a, rhs, &all, mode)?;
        if let Some(d) = s {
            // The rows are now e_k with rhs v_k; scale them by 1/d_k^2, or by
            // 1/d_k, the absolute row sum, with row equilibration
            // (BoundaryConditionUtils.F90:3364-3376).
            for &(row, _) in &all {
                let k = row as usize;
                let mut dk = d[k];
                if dk.abs() <= f64::MIN_POSITIVE {
                    dk = 1.0;
                }
                let s = if row_sum { 1.0 / d[k] } else { 1.0 / (dk * dk) };
                for v in &mut a.values[a.row_ptr[k]..a.row_ptr[k + 1]] {
                    *v *= s;
                }
                rhs[k] *= s;
            }
        }
        Ok(())
    }
}

/// `ScaleLinearSystem` diagonal factors `1/sqrt|a_ii|` from the diagonal
/// summed over the ranks holding the dof (`ParallelSumVector`), with the
/// absolute row sum, summed likewise, standing in for a zero diagonal
/// (MatrixScaling.F90:122-200). Collective.
pub(crate) fn summed_diagonal_scaling(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Vec<f64> {
    let tiny = f64::MIN_POSITIVE;
    let diag_of = |i: usize| {
        (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i).map_or(0.0, |k| a.values[k])
    };
    let n = a.nrows;
    let mut d: Vec<f64> = (0..n).map(diag_of).collect();
    layout.sum_shared(ex, &mut d);
    let mut zero = [if d.iter().any(|v| v.abs() <= tiny) { 1.0 } else { 0.0 }];
    ex.max_f64(&mut zero);
    if zero[0] > 0.0 {
        for (i, di) in d.iter_mut().enumerate() {
            *di = if di.abs() <= tiny {
                a.values[a.row_ptr[i]..a.row_ptr[i + 1]].iter().fold(0.0, |s, v| s + v.abs())
            } else {
                diag_of(i)
            };
        }
        layout.sum_shared(ex, &mut d);
    }
    d.iter().map(|&di| if di.abs() > tiny { 1.0 / di.abs().sqrt() } else { 1.0 }).collect()
}

/// `RowEquilibration(ApplyScaling=.FALSE.)` of a rank's piece
/// (MatrixScaling.F90:552-601): the inverse of each row's absolute sum over
/// the local values, summed over the ranks holding the row
/// (`ParallelSUMVector`); 1 for a sum not above `TINY`. Collective.
pub(crate) fn summed_row_scaling(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Vec<f64> {
    let mut d: Vec<f64> =
        (0..a.nrows).map(|i| a.values[a.row_ptr[i]..a.row_ptr[i + 1]].iter().fold(0.0, |s, v| s + v.abs())).collect();
    layout.sum_shared(ex, &mut d);
    d.iter().map(|&di| if di > f64::MIN_POSITIVE { 1.0 / di } else { 1.0 }).collect()
}

/// [`summed_row_scaling`] of a matrix with `A % COMPLEX` set
/// (MatrixScaling.F90:527-539, 584-592): the moduli of the odd row's pairs,
/// for both rows of a pair. Collective; every rank refuses when one does.
pub(crate) fn summed_complex_row_scaling(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Result<Vec<f64>, SolverError> {
    let n = a.nrows;
    let pairs = n.is_multiple_of(2) && (0..n).step_by(2).all(|i| (a.row_ptr[i + 1] - a.row_ptr[i]).is_multiple_of(2));
    let mut bad = [if pairs { 0.0 } else { 1.0 }];
    ex.max_f64(&mut bad);
    if bad[0] != 0.0 {
        return Err(SolverError::Unsupported("complex row equilibration of a matrix whose rows are not made of pairs".into()));
    }
    let mut d = vec![0.0; n];
    for i in (0..n).step_by(2) {
        let sum = a.values[a.row_ptr[i]..a.row_ptr[i + 1]].as_chunks::<2>().0.iter().fold(0.0, |s, p| s + p[0].hypot(p[1]));
        d[i] = sum;
        d[i + 1] = sum;
    }
    layout.sum_shared(ex, &mut d);
    for i in (0..n).step_by(2) {
        d[i] = if d[i] > f64::MIN_POSITIVE { 1.0 / d[i] } else { 1.0 };
        d[i + 1] = d[i];
    }
    Ok(d)
}

/// The complex branch of `ScaleLinearSystem`'s diagonal factors
/// (MatrixScaling.F90:138-182): `Diag(2k-1)` and `Diag(2k)` are the
/// diagonal entry of row `2k-1` and the entry after it, summed over the
/// ranks holding the dof (`ParallelSumVector`), and both rows take
/// `1/SQRT(ABS(CMPLX(Diag(2k-1), -Diag(2k))))` (1 at most `TINY`).
/// Collective. Refuses what [`elmer_assembly::apply_dirichlet`] refuses: an
/// odd row count, a diagonal entry ending its row.
pub(crate) fn summed_complex_diagonal_scaling(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Result<Vec<f64>, SolverError> {
    let tiny = f64::MIN_POSITIVE;
    let n = a.nrows;
    if !n.is_multiple_of(2) {
        return Err(SolverError::Unsupported(format!("complex diagonal scaling of a matrix with an odd number of rows ({n})")));
    }
    let mut d = vec![0.0; n];
    for i in (0..n).step_by(2) {
        if let Some(j) = (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i) {
            if j + 1 >= a.row_ptr[i + 1] {
                return Err(SolverError::Unsupported(format!("complex diagonal scaling: row {i} has no entry after its diagonal")));
            }
            d[i] = a.values[j];
            d[i + 1] = a.values[j + 1];
        }
    }
    layout.sum_shared(ex, &mut d);
    for i in (0..n).step_by(2) {
        let s = d[i].hypot(d[i + 1]).sqrt();
        let v = if s > tiny { 1.0 / s } else { 1.0 };
        d[i] = v;
        d[i + 1] = v;
    }
    Ok(d)
}

/// The linear solvers of a partitioned run: [`PARALLEL_METHODS`] and
/// [`ITERMETHODS`] as distributed solves. Direct and stationary methods
/// (Jacobi, Richardson, SGS) are not registered, so selecting them is an error (the run refuses them
/// up front).
pub fn linear_registry() -> LinearSolverRegistry {
    let mut r = LinearSolverRegistry::new();
    for m in PARALLEL_METHODS.into_iter().chain(ITERMETHODS) {
        r.register_iterative_with_matrix(m, dist_iterative);
        r.register_iterative(m, needs_matrix);
    }
    // The preconditioner is built per rank inside the distributed solve;
    // these entries only keep the registry from warning about the name.
    r.register_precond("diagonal", unused_precond);
    r.register_precond("ilut", unused_precond);
    r.register_precond("ilu", unused_precond);
    for k in 0..=9 {
        r.register_precond(&format!("ilu{k}"), unused_precond);
    }
    r.set_complex_parallel(crate::complex::complex_solve);
    r.register_solver("feti", crate::feti::solver);
    r
}

fn needs_matrix(p: &ParamMap) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Err(SolverError::NotWired(format!(
        "parallel iterative method {} (built from the assembled matrix)",
        p.string("linear system iterative method").unwrap_or("")
    )))
}

fn unused_precond(_: &ParamMap, _: &CsrMatrix<f64>) -> Result<Box<dyn Preconditioner<f64> + Send>, SolverError> {
    Ok(Box::new(elmer_core::IdentityPrecond))
}

fn dist_iterative(p: &ParamMap, a: &CsrMatrix<f64>, _ndeg: usize) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Ok(Box::new(DistIterative::new(p, a)?))
}

impl DistIterative {
    fn new(p: &ParamMap, a: &CsrMatrix<f64>) -> Result<Self, SolverError> {
        let opts = dist_options(p)?;
        let itermethod = if ITERMETHODS.contains(&method_of(p).as_str()) {
            refuse_backward_error(p)?;
            Some(IterMethodsConfig::from_params(p)?)
        } else {
            None
        };
        let reuse = IluReuse::of(p, &opts.precond);
        let collection = p.logical(elmer_solver::linsys::COLLECTION_KEY) == Some(true);
        Ok(DistIterative { opts, itermethod, a: a.clone(), reuse, collection, diag: None })
    }

    /// The `A % ndeg` the split inside matrix inherits (SParIterSolver.F90:857,
    /// SolveCore.F90:1630): the variable's dofs, as in the serial product
    /// (`BlockEnv::ndeg`), but none for a collection matrix.
    fn ndeg(&self, ctx: &RankContext) -> usize {
        if self.collection {
            0
        } else {
            ctx.dofs_of(&self.a)
        }
    }
}

/// GCR and IDR(s) take a backward error as their stop criterion
/// (IterSolve.F90:889-923, IterativeMethods.F90:1315, 1643); the distributed
/// ones stop on `||r|| / ||b||` only. `RealBiCGStabl` never calls `stopcfun`,
/// and the HUTI methods have the componentwise one (`elmer-dist`).
fn refuse_backward_error(p: &ParamMap) -> Result<(), SolverError> {
    let method = method_of(p);
    if method == "bicgstabl" {
        return Ok(());
    }
    for kind in ["Componentwise", "Normwise"] {
        if p.logical(&normalize_key(&format!("Linear System {kind} Backward Error"))) == Some(true) {
            return Err(SolverError::Unsupported(format!("Linear System {kind} Backward Error with {method} in parallel")));
        }
    }
    Ok(())
}

/// Which solves of a matrix apply the ILU an earlier one left
/// (IterSolve.F90:1108-1118).
#[derive(Clone, Copy, Debug, PartialEq)]
enum IluReuse {
    /// `No Precondition Recompute` or `Linear System Refactorize = False`.
    Always,
    /// All but every `n`-th (`Linear System Precondition Recompute`, 1 when
    /// not given; `MOD(A % SolveCount, n) == 0` factorizes).
    Between(usize),
}

impl IluReuse {
    /// Only an ILU is kept: the diagonal preconditioner reads the current
    /// matrix at every application (`CRS_DiagPrecondition`).
    fn of(p: &ParamMap, precond: &DistPrecond) -> Self {
        if matches!(precond, DistPrecond::None | DistPrecond::Diagonal) {
            return IluReuse::Between(1);
        }
        if p.logical("no precondition recompute") == Some(true) || p.logical("linear system refactorize") == Some(false) {
            return IluReuse::Always;
        }
        IluReuse::Between(p.integer("linear system precondition recompute").map_or(1, |n| n.max(1) as usize))
    }

    /// For the solve after `solves` earlier ones of the matrix.
    fn applies(self, solves: usize) -> bool {
        match self {
            IluReuse::Always => true,
            IluReuse::Between(n) => !solves.is_multiple_of(n),
        }
    }
}

/// One distributed solve of the matrix it was built from: HUTI through
/// `elmer_dist::dist_solve_kept`, or an IterativeMethods.F90 method.
struct DistIterative {
    opts: DistSolveOptions,
    itermethod: Option<IterMethodsConfig>,
    a: CsrMatrix<f64>,
    /// When a solve applies the ILU kept from an earlier one.
    reuse: IluReuse,
    /// The matrix is a collection matrix, which has no `ndeg`.
    collection: bool,
    /// The diagonal and rhs scaling the solve applied, for
    /// [`after_solve`](IterativeSolver::after_solve).
    diag: Option<(Vec<f64>, f64)>,
}

pub(crate) fn to_linalg(e: DistError) -> LinalgError {
    match e {
        DistError::Linalg(l) => l,
        other => LinalgError::Unsupported(other.to_string()),
    }
}

impl IterativeSolver<f64> for DistIterative {
    fn solve(
        &mut self,
        _a: &dyn LinearOperator<f64>,
        _m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        _comm: &dyn elmer_core::Communicator,
    ) -> Result<SolveStats, LinalgError> {
        let ctx = RankContext::current()
            .ok_or_else(|| LinalgError::Unsupported("parallel solve outside a partitioned run".into()))?;
        let layout = ctx.layout_of(&self.a).map_err(to_linalg)?;
        let mut opts = self.opts.clone();
        opts.ndeg = self.ndeg(&ctx);
        let reuse = self.reuse.applies(ctx.solve_count(&self.a));
        // A zero rhs never gets to IterSolver (SolveCore.F90:1514-1520).
        let mut bb = [b.iter().map(|v| v * v).sum::<f64>()];
        ctx.ex.sum_f64(&mut bb);
        if bb[0].sqrt() > f64::MIN_POSITIVE {
            ctx.count_solve(&self.a);
        }
        // SolveCore.F90:1644-1647: with nothing shared, IterSolver runs on
        // each rank's own system.
        if ctx.nothing_shared(&self.a) {
            let mut kept = ctx.take_kept(&self.a);
            let r = unshared_solve(&*ctx.ex, &layout, &self.a, b, x, &opts, self.itermethod.as_ref(), &mut kept, reuse);
            ctx.put_kept(&self.a, kept);
            let (stats, diag) = r?;
            self.diag = diag;
            return Ok(stats);
        }
        let stats = match &self.itermethod {
            None => {
                let mut kept = ctx.take_kept(&self.a);
                let r = dist_solve_kept(&*ctx.ex, &layout, &self.a, b, x, &opts, None, &mut kept, reuse);
                ctx.put_kept(&self.a, kept);
                let (stats, diag) = r.map_err(to_linalg)?;
                self.diag = diag;
                stats
            }
            Some(cfg) => {
                let mut kept = ctx.take_kept(&self.a);
                let r = itermethod_solve(&*ctx.ex, &layout, &self.a, b, x, &opts, cfg, &mut kept, reuse);
                ctx.put_kept(&self.a, kept);
                let (stats, diag) = r?;
                self.diag = diag;
                stats
            }
        };
        // What a status other than converged means is `lin_converged`'s.
        Ok(stats)
    }

    /// `ScaleLinearSystem` scales the system in place and
    /// `BackScaleLinearSystem` restores it by division: the system's own
    /// matrix and rhs take that round trip (its later solves, the constraint
    /// modes say, and `CalculateLoads` see them).
    fn after_solve(&mut self, a: &mut CsrMatrix<f64>, b: &mut [f64]) {
        if let Some((d, rhs_scaling)) = self.diag.take() {
            if self.opts.row_equilibration {
                row_round_trip(a, b, &d);
                return;
            }
            if d.len() == a.nrows {
                scaling_round_trip(a, &d);
            }
            if d.len() == b.len() {
                rhs_round_trip(b, &d, rhs_scaling);
            }
        }
    }
}

/// `dist_solve` with an IterativeMethods.F90 method in place of HUTI: the
/// zero-rhs shortcut, `ScaleLinearSystem` with the summed diagonal and rhs
/// scaling, the split matrix and block-local preconditioner, the method on
/// owned dofs, then back-scaling and the ghost update. The preconditioner
/// stays in `kept`; with `reuse` the one already there is applied
/// (IterSolve.F90:1108-1118). Also returns the scaling for the round trip,
/// as `dist_solve_kept`. Collective.
#[allow(clippy::too_many_arguments)]
pub(crate) fn itermethod_solve(
    ex: &dyn Exchange,
    layout: &DofLayout,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &DistSolveOptions,
    cfg: &IterMethodsConfig,
    kept: &mut KeptPrecond,
    reuse: bool,
) -> Result<(SolveStats, Option<elmer_dist::solve::Scaling>), LinalgError> {
    let n = layout.n_local();
    if b.len() != n || x.len() != n || a.nrows != n {
        return Err(LinalgError::Dim(format!("rhs {}, x {}, matrix {} for {n} local dofs", b.len(), x.len(), a.nrows)));
    }
    // SolveCore.F90:1514-1520: the norm of the unsummed local pieces.
    let mut bb = [b.iter().map(|v| v * v).sum::<f64>()];
    ex.sum_f64(&mut bb);
    if bb[0].sqrt() <= f64::MIN_POSITIVE {
        x.fill(0.0);
        return Ok((SolveStats { iterations: 0, residual: 0.0, status: SolveStatus::Converged }, None));
    }

    let mut a = a.clone();
    let mut b = b.to_vec();
    let (d, rhs_scaling) = if opts.scaling && opts.row_equilibration {
        (row_equilibrate(ex, layout, &mut a, &mut b), 1.0)
    } else if opts.scaling {
        scale_system(ex, layout, &mut a, &mut b, x)
    } else {
        (vec![1.0; n], 1.0)
    };

    let m = DistCsr::from_local(ex, layout, &a).map_err(to_linalg)?.with_ndeg(opts.ndeg);
    let b_own = layout.sum_to_owned(ex, &b);
    let mut x_own = layout.gather_owned(x);
    if !(reuse && kept.is_some()) {
        let prec: Box<dyn Preconditioner<f64>> = match &opts.precond {
            DistPrecond::None => Box::new(elmer_core::IdentityPrecond),
            DistPrecond::Diagonal => Box::new(Ilu::diagonal(m.inside())),
            DistPrecond::Ilu(k) => Box::new(agreed(ex, Ilu::ilu_n(&opts.ilu_matrix(layout, m.inside()), *k))?),
            DistPrecond::Ilut(tol) => Box::new(agreed(ex, Ilu::ilut(m.inside(), *tol))?),
        };
        *kept = Some(prec);
    }
    let prec = kept.as_deref().expect("set above");
    let mut solver = cfg.build_real(m.inside())?;
    let comm: &dyn elmer_core::Communicator = ex;
    let stats = solver.solve(&m.operator(ex), prec, &b_own, &mut x_own, comm)?;
    layout.owned_to_local(ex, &x_own, x);
    // ReverseRowEquilibration leaves x as it is.
    if !opts.row_equilibration {
        for (xi, di) in x.iter_mut().zip(&d) {
            // BackScaleLinearSystem: x * Diag * RhsScaling, left to right.
            *xi = *xi * di * rhs_scaling;
        }
    }
    Ok((stats, opts.scaling.then_some((d, rhs_scaling))))
}

/// `ScaleLinearSystem` (MatrixScaling.F90:84-350) of a rank's piece:
/// `A <- D A D` with the summed diagonal, `b <- D b / |D b|` with the norm
/// of the summed owned rhs over all ranks, `x <- x / (D |D b|)`. Returns
/// `D` per local dof and the rhs scaling. Collective.
fn scale_system(ex: &dyn Exchange, layout: &DofLayout, a: &mut CsrMatrix<f64>, b: &mut [f64], x: &mut [f64]) -> (Vec<f64>, f64) {
    let d = summed_diagonal_scaling(ex, layout, a);
    for i in 0..a.nrows {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            a.values[k] *= d[i] * d[a.col_idx[k] as usize];
        }
    }
    for (bi, di) in b.iter_mut().zip(&d) {
        *bi *= di;
    }
    let summed = layout.sum_to_owned(ex, b);
    let mut s = [summed.iter().map(|v| v * v).sum::<f64>()];
    ex.sum_f64(&mut s);
    let bnorm = s[0].sqrt();
    let rhs_scaling = if bnorm < f64::MIN_POSITIVE.sqrt() {
        1.0
    } else {
        b.iter_mut().for_each(|bi| *bi /= bnorm);
        bnorm
    };
    for (xi, di) in x.iter_mut().zip(&d) {
        *xi /= di * rhs_scaling;
    }
    (d, rhs_scaling)
}

/// One rank on its own: `IterSolver`'s communicator when nothing is
/// shared (the serial branch of SolveCore.F90:1644-1660), its inner
/// products and norms this rank's alone. It keeps the rank's number, so
/// that only rank 0 prints residuals, as in the distributed solve.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RankAlone(pub usize);

impl elmer_core::Communicator for RankAlone {
    fn rank(&self) -> usize {
        self.0
    }
    fn size(&self) -> usize {
        1
    }
    fn sum_f64(&self, _buf: &mut [f64]) {}
    fn max_f64(&self, _buf: &mut [f64]) {}
    fn barrier(&self) {}
}

/// `CRS_MatrixVectorProd` of a rank's own matrix (the serial IterSolver's
/// product, with the matrix's `ndeg`).
struct LocalMatvec<'a> {
    a: &'a CsrMatrix<f64>,
    ndeg: usize,
}

impl LinearOperator<f64> for LocalMatvec<'_> {
    fn nrows(&self) -> usize {
        self.a.nrows
    }
    fn ncols(&self) -> usize {
        self.a.ncols
    }
    fn apply(&self, x: &[f64], y: &mut [f64]) {
        elmer_solver::crs_matrix_vector_multiply(self.a, self.ndeg, x, y);
    }
}

/// `SolveLinearSystem` of a matrix with `NothingShared` (no rank has a
/// row on the partition interface). The zero-rhs check and
/// `ScaleLinearSystem` still reduce over the ranks (`Solver % Parallel`,
/// SolveCore.F90:1507-1511, MatrixScaling.F90:336-344), so each rank's
/// rhs is normalised by the norm of the whole system; then
/// SolveCore.F90:1644-1660 calls the serial `IterSolver` instead of
/// `ParallelIter`: the method, its preconditioner and its norms run on
/// the rank's own system, each rank to its own convergence. Returns the
/// rank's statistics and the scaling for the round trip. Collective
/// before and after the method, not inside it.
#[allow(clippy::too_many_arguments)]
fn unshared_solve(
    ex: &dyn Exchange,
    layout: &DofLayout,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &DistSolveOptions,
    cfg: Option<&IterMethodsConfig>,
    kept: &mut KeptPrecond,
    reuse: bool,
) -> Result<(SolveStats, Option<elmer_dist::solve::Scaling>), LinalgError> {
    let n = layout.n_local();
    let dims = if b.len() != n || x.len() != n || a.nrows != n {
        Err(LinalgError::Dim(format!("rhs {}, x {}, matrix {} for {n} local dofs", b.len(), x.len(), a.nrows)))
    } else {
        Ok(())
    };
    agreed(ex, dims)?;
    let mut bb = [b.iter().map(|v| v * v).sum::<f64>()];
    ex.sum_f64(&mut bb);
    if bb[0].sqrt() <= f64::MIN_POSITIVE {
        x.fill(0.0);
        return Ok((SolveStats { iterations: 0, residual: 0.0, status: SolveStatus::Converged }, None));
    }
    let mut a = a.clone();
    let mut b = b.to_vec();
    let (d, rhs_scaling) = if opts.scaling && opts.row_equilibration {
        (row_equilibrate(ex, layout, &mut a, &mut b), 1.0)
    } else if opts.scaling {
        scale_system(ex, layout, &mut a, &mut b, x)
    } else {
        (vec![1.0; n], 1.0)
    };
    let local = (|| {
        if !(reuse && kept.is_some()) {
            let prec: Box<dyn Preconditioner<f64>> = match &opts.precond {
                DistPrecond::None => Box::new(elmer_core::IdentityPrecond),
                DistPrecond::Diagonal => Box::new(Ilu::diagonal(&a)),
                DistPrecond::Ilu(k) => Box::new(Ilu::ilu_n(&opts.ilu_matrix(layout, &a), *k)?),
                DistPrecond::Ilut(tol) => Box::new(Ilu::ilut(&a, *tol)?),
            };
            *kept = Some(prec);
        }
        let prec = kept.as_deref().expect("set above");
        let op = LocalMatvec { a: &a, ndeg: opts.ndeg };
        let comm = RankAlone(ex.rank());
        match cfg {
            None => Huti::<f64>::new(opts.huti.clone()).solve(&op, prec, &b, x, &comm),
            Some(cfg) => cfg.build_real(&a)?.solve(&op, prec, &b, x, &comm),
        }
    })();
    let stats = agreed(ex, local)?;
    // ReverseRowEquilibration leaves x as it is.
    if !opts.row_equilibration {
        for (xi, di) in x.iter_mut().zip(&d) {
            // BackScaleLinearSystem: x * Diag * RhsScaling, left to right.
            *xi = *xi * di * rhs_scaling;
        }
    }
    Ok((stats, opts.scaling.then_some((d, rhs_scaling))))
}

/// A rank-local factorisation result that every rank agrees on.
fn agreed<T>(ex: &dyn Exchange, local: Result<T, LinalgError>) -> Result<T, LinalgError> {
    let mut flag = [if local.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut flag);
    match local {
        Err(e) => Err(e),
        Ok(_) if flag[0] != 0.0 => Err(LinalgError::Unsupported("preconditioner failed on another rank".into())),
        Ok(v) => Ok(v),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Communicator;

    /// Two bulk segments on three nodes, numbered against the node order.
    struct Line([[u32; 2]; 2]);

    impl MeshView for Line {
        fn dim(&self) -> usize {
            1
        }
        fn n_nodes(&self) -> usize {
            3
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            [f64::from(node), 0.0, 0.0]
        }
        fn n_bulk(&self) -> usize {
            2
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> elmer_core::ElementRef<'_> {
            elmer_core::ElementRef { etype: elmer_core::ElementType(202), nodes: &self.0[e.0 as usize], tag: 1, parents: [None, None] }
        }
    }

    /// CreateMatrix (ElementUtils.F90:2178): the identity replaces the
    /// element order only when the slots fill `SIZE(Perm)`, which other
    /// solvers' edge and p dofs on the mesh enlarge.
    #[test]
    fn perm_keeps_the_element_order_below_ndeg() {
        let mesh = Line([[2, 1], [1, 0]]);
        let active = [ElemId(0), ElemId(1)];
        let mut p = ParamMap::new();
        p.insert("Optimize Bandwidth", Value::Logical(false));
        let b = ParAssembly;
        assert_eq!(b.build_perm_ndeg(&mesh, &active, &p, 3).unwrap().perm, [0, 1, 2]);
        assert_eq!(b.build_perm_for(&mesh, &active, &p).unwrap().perm, [0, 1, 2]);
        assert_eq!(b.build_perm_ndeg(&mesh, &active, &p, 5).unwrap().perm, [2, 1, 0]);
    }

    #[test]
    fn prepare_slot_moves_scaling() {
        let mut p = ParamMap::new();
        p.insert("Nonlinear System Consistent Norm", Value::Logical(true));
        prepare_slot(&mut p);
        assert_eq!(p.logical("linear system scaling"), Some(false));
        assert!(scaling_of(&p));
        assert_eq!(p.get("norm permutation"), None);

        let mut q = ParamMap::new();
        q.insert("Linear System Scaling", Value::Logical(false));
        prepare_slot(&mut q);
        assert!(!scaling_of(&q));
    }

    /// A rank without constraint rows has a collection matrix of its base
    /// matrix's pattern: the solve's own flag, not the registered dofs,
    /// says which of the two is being solved.
    #[test]
    fn a_collection_matrix_has_no_ndeg() {
        let a = CsrMatrix { nrows: 3, ncols: 3, row_ptr: vec![0, 1, 2, 3], col_idx: vec![0, 1, 2], values: vec![1.0; 3], diag: None };
        let (ctx, _g) = RankContext::install(Box::new(crate::context::tests::TwoRanks { other: 0.0 }), vec![1], vec![0], vec![false]);
        ctx.register(&[0], 3, &a);
        let mut p = ParamMap::new();
        assert_eq!(DistIterative::new(&p, &a).expect("base").ndeg(&ctx), 3);
        p.insert(elmer_solver::linsys::COLLECTION_KEY, Value::Logical(true));
        assert_eq!(DistIterative::new(&p, &a).expect("collection").ndeg(&ctx), 0);
    }

    #[test]
    fn backward_error_is_refused_for_parallel_gcr_and_idrs() {
        for (method, refused) in [("gcr", true), ("idrs", true), ("bicgstabl", false)] {
            for key in ["Linear System Componentwise Backward Error", "Linear System Normwise Backward Error"] {
                let mut p = ParamMap::new();
                p.insert("Linear System Iterative Method", Value::Str(method.into()));
                p.insert(key, Value::Logical(false));
                assert!(refuse_backward_error(&p).is_ok());
                p.insert(key, Value::Logical(true));
                assert_eq!(refuse_backward_error(&p).is_err(), refused, "{method} {key}");
            }
        }
    }

    /// Rank `r`'s own system: a banded matrix of `n = 12 + 7 r` rows whose
    /// coupling grows with the rank, so the ranks need different numbers
    /// of iterations.
    fn rank_system(r: usize) -> (CsrMatrix<f64>, Vec<f64>) {
        let n = 12 + 7 * r;
        let c = -1.0 - 0.4 * r as f64;
        let mut t = Vec::new();
        for i in 0..n {
            t.push((i, i as u32, 4.0 + 0.1 * i as f64));
            if i > 0 {
                t.push((i, i as u32 - 1, c));
            }
            if i + 1 < n {
                t.push((i, i as u32 + 1, c * 0.9));
            }
            // Fill that ILU(0) drops, so the methods need some rounds.
            if i >= 3 {
                t.push((i, i as u32 - 3, 0.5 * c));
            }
            if i + 3 < n {
                t.push((i, i as u32 + 3, 0.7 * c));
            }
        }
        let b = (0..n).map(|i| 1.0 + ((i * (r + 3)) % 5) as f64).collect();
        (elmer_sparse::from_triplets(n, n, t), b)
    }

    fn params(method: &str) -> ParamMap {
        let mut p = ParamMap::new();
        p.insert("Linear System Iterative Method", Value::Str(method.into()));
        p.insert("Linear System Preconditioning", Value::Str("ILU0".into()));
        p.insert("Linear System Convergence Tolerance", Value::Real { rows: 1, cols: 1, data: vec![1e-12] });
        p.insert("Linear System Max Iterations", Value::Integer(vec![200]));
        p.insert("Linear System Residual Output", Value::Integer(vec![0]));
        p
    }

    /// Row equilibration's Dirichlet diagonal of a shared row is the sum of
    /// both ranks' absolute row sums (MatrixScaling.F90:552-601); the complex
    /// one sums the moduli of the pairs.
    #[test]
    fn row_scaling_sums_shared_rows() {
        let got = elmer_dist::ThreadComm::run(2, |c| {
            let r = c.rank();
            // Two complex unknowns each, the last of rank 0 the first of rank 1.
            let first = if r == 0 { 0 } else { 2 };
            let owner = if r == 0 { vec![0; 4] } else { vec![0, 0, 1, 1] };
            let layout = DofLayout::new(c, (first..first + 4u64).collect(), owner).unwrap();
            let f = (r + 1) as f64;
            let t: Vec<_> = (0..4usize).flat_map(|i| (0..4u32).map(move |j| (i, j, if j % 2 == 0 { 3.0 * f } else { -4.0 * f }))).collect();
            let a = elmer_sparse::from_triplets(4, 4, t);
            (summed_row_scaling(c, &layout, &a), summed_complex_row_scaling(c, &layout, &a).unwrap())
        });
        assert_eq!(got[0].0, [1.0 / 14.0, 1.0 / 14.0, 1.0 / 42.0, 1.0 / 42.0]);
        assert_eq!(got[1].0, [1.0 / 42.0, 1.0 / 42.0, 1.0 / 28.0, 1.0 / 28.0]);
        assert_eq!(got[0].1, [0.1, 0.1, 1.0 / 30.0, 1.0 / 30.0]);
        assert_eq!(got[1].1, [1.0 / 30.0, 1.0 / 30.0, 0.05, 0.05]);
    }

    /// `rowsum` selects the row equilibration of the solve too, and a method
    /// the parallel solve lacks is refused instead of solving unscaled.
    #[test]
    fn scaling_methods_of_a_parallel_solve() {
        let mut p = params("bicgstab");
        prepare_slot(&mut p);
        assert!(!dist_options(&p).unwrap().row_equilibration);
        p.insert("Linear System Scaling Method", Value::Str("rowsum".into()));
        assert!(dist_options(&p).unwrap().row_equilibration);
        p.insert("Linear System Scaling Method", Value::Str("constant".into()));
        assert!(dist_options(&p).is_err());
        p.insert("Linear System Scaling Method", Value::Str("none".into()));
        assert!(!dist_options(&p).unwrap().scaling);
    }

    /// `No Precondition Recompute` in a distributed BiCGStab(l): the second
    /// solve applies the ILU of the first one's matrix (IterSolve.F90:1108),
    /// and the scaling comes back for the round trip of matrix and rhs.
    #[test]
    fn itermethod_solve_keeps_the_preconditioner() {
        let p = params("bicgstabl");
        let opts = dist_options(&p).unwrap();
        let cfg = IterMethodsConfig::from_params(&p).unwrap();
        elmer_dist::ThreadComm::run(2, |c| {
            let r = c.rank();
            let (a, b) = rank_system(r);
            let n = a.nrows;
            let first = if r == 0 { 0 } else { 12 };
            let layout = DofLayout::new(c, (first..first + n as u64).collect(), vec![r; n]).unwrap();
            let mut a2 = a.clone();
            a2.diag.clone().unwrap().iter().enumerate().for_each(|(i, &k)| a2.values[k] *= 1.0 + 0.5 * (i % 3) as f64);
            let solve = |a: &CsrMatrix<f64>, kept: &mut KeptPrecond, reuse: bool| {
                let mut x = vec![0.0; n];
                let (stats, diag) = itermethod_solve(c, &layout, a, &b, &mut x, &opts, &cfg, kept, reuse).unwrap();
                assert_eq!(stats.status, SolveStatus::Converged);
                assert!(diag.is_some_and(|(d, _)| d.len() == n));
                x
            };
            let mut kept = None;
            solve(&a, &mut kept, false);
            let applied = |k: &KeptPrecond| {
                let mut z = vec![0.0; n];
                k.as_ref().unwrap().apply(&b, &mut z);
                z
            };
            let first_ilu = applied(&kept);
            solve(&a2, &mut kept, true);
            assert_eq!(applied(&kept), first_ilu);
            solve(&a2, &mut kept, false);
            assert_ne!(applied(&kept), first_ilu);
        });
    }

    /// `Linear System Precondition Recompute = 3` factorizes at solves 0, 3,
    /// 6, ... instead of keeping the first ILU for ever.
    #[test]
    fn kept_ilu_is_recomputed_every_nth_solve() {
        let factorized = |p: &ParamMap, pc: DistPrecond| {
            let r = IluReuse::of(p, &pc);
            (0..7).filter(|&k| !r.applies(k)).collect::<Vec<_>>()
        };
        let mut p = ParamMap::new();
        assert_eq!(factorized(&p, DistPrecond::Ilu(0)), [0, 1, 2, 3, 4, 5, 6]);
        p.insert("Linear System Precondition Recompute", Value::Integer(vec![3]));
        assert_eq!(factorized(&p, DistPrecond::Ilu(0)), [0, 3, 6]);
        assert_eq!(factorized(&p, DistPrecond::Diagonal), [0, 1, 2, 3, 4, 5, 6]);
        p.insert("Linear System Refactorize", Value::Logical(false));
        assert!(factorized(&p, DistPrecond::Ilut(0.0)).is_empty());
    }

    #[test]
    fn ilu_factor_is_refused() {
        let mut p = params("bicgstabl");
        p.insert("Linear System ILU Factor", Value::real(0.0));
        assert!(dist_options(&p).is_ok());
        p.insert("Linear System ILU Factor", Value::real(0.1));
        assert!(matches!(dist_options(&p), Err(SolverError::Unsupported(_))));
        p.insert("Linear System Preconditioning", Value::Str("none".into()));
        assert!(dist_options(&p).is_ok());
    }

    /// With no dof shared, each rank runs the serial IterSolver on its own
    /// system after ScaleLinearSystem normalised the rhs by the norm over
    /// all ranks: bit for bit the serial method on that scaled system, each
    /// rank to its own convergence (SolveCore.F90:1644-1660).
    #[test]
    fn unshared_solve_is_the_serial_method_on_each_rank() {
        // The rhs norm ScaleLinearSystem reduces over both ranks.
        let scaled: Vec<_> = (0..2)
            .map(|r| {
                let (mut a, mut b) = rank_system(r);
                let d: Vec<f64> = (0..a.nrows).map(|i| 1.0 / a.values[a.diag.as_ref().unwrap()[i]].abs().sqrt()).collect();
                for i in 0..a.nrows {
                    for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                        a.values[k] *= d[i] * d[a.col_idx[k] as usize];
                    }
                }
                b.iter_mut().zip(&d).for_each(|(bi, di)| *bi *= di);
                (a, b, d)
            })
            .collect();
        let bnorm = (scaled[0].1.iter().map(|v| v * v).sum::<f64>() + scaled[1].1.iter().map(|v| v * v).sum::<f64>()).sqrt();
        for method in ["bicgstab", "bicgstabl"] {
            let p = params(method);
            let opts = dist_options(&p).unwrap();
            let cfg = ITERMETHODS.contains(&method).then(|| IterMethodsConfig::from_params(&p).unwrap());
            // Serial reference per rank.
            let want: Vec<(Vec<f64>, usize)> = scaled
                .iter()
                .map(|(a, b, d)| {
                    let b: Vec<f64> = b.iter().map(|v| v / bnorm).collect();
                    let mut x = vec![0.0; a.nrows];
                    let m = Ilu::ilu_n(a, 0).unwrap();
                    let op = LocalMatvec { a, ndeg: 0 };
                    let stats = match &cfg {
                        None => Huti::<f64>::new(opts.huti.clone()).solve(&op, &m, &b, &mut x, &elmer_core::SerialComm),
                        Some(c) => c.build_real(a).unwrap().solve(&op, &m, &b, &mut x, &elmer_core::SerialComm),
                    }
                    .unwrap();
                    let x = x.iter().zip(d).map(|(xi, di)| xi * di * bnorm).collect();
                    (x, stats.iterations)
                })
                .collect();
            assert_ne!(want[0].1, want[1].1, "{method}: the ranks should need different iteration counts");
            let got = elmer_dist::ThreadComm::run(2, |c| {
                let r = c.rank();
                let (a, b) = rank_system(r);
                let n = a.nrows;
                let first = if r == 0 { 0 } else { 12 };
                let layout = DofLayout::new(c, (first..first + n as u64).collect(), vec![r; n]).unwrap();
                let mut x = vec![0.0; n];
                let mut kept = None;
                let (stats, diag) = unshared_solve(c, &layout, &a, &b, &mut x, &opts, cfg.as_ref(), &mut kept, false).unwrap();
                assert!(diag.is_some_and(|(_, s)| s == bnorm));
                (x, stats.iterations)
            });
            for r in 0..2 {
                assert_eq!(got[r].1, want[r].1, "{method}: rank {r} iterations");
                assert_eq!(got[r].0, want[r].0, "{method}: rank {r} solution");
            }
        }
    }
}
