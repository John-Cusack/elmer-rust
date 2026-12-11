//! The default [`LinearSolverRegistry`]: HUTI Krylov methods from
//! `elmer-krylov`, BiCGStab(l)/GCR/IDR(s) from `elmer-itermethods`, direct
//! methods from `elmer-direct` and the ILU family and
//! diagonal preconditioner from `elmer-sparse`, keyed as IterSolve.F90 and
//! DirectSolve.F90 read the `Linear System *` keywords.

use elmer_core::{
    normalize_key, Communicator, CsrMatrix, DirectSolver, IterativeSolver, LinalgError, LinearOperator, ParamMap, Params,
    Preconditioner, SolveStats,
};
use elmer_direct::{kind_for_method, BandCholesky, BandLu, DirectKind, FaerCholesky, FaerLu};
use num_complex::Complex64;
use elmer_itermethods::{BiCgStabL, Gcr, Idrs, IterMethodsConfig, Jacobi, Richardson, Sgs};
use elmer_krylov::{Huti, HutiConfig};
use elmer_sparse::Ilu;

use crate::backend::LinearSolverRegistry;
use crate::error::SolverError;

/// Every `Linear System Direct Method` value `elmer-direct` serves
/// (DirectSolve.F90:4266).
pub const DIRECT_METHODS: &[&str] = &[
    "banded",
    "symmetric banded",
    "umfpack",
    "big umfpack",
    "smumps",
    "cmumps",
    "mumps",
    "dmumps",
    "zmumps",
    "mumpslocal",
    "superlu",
    "pardiso",
    "cpardiso",
    "cholmod",
];

/// The registry the default [`crate::Backends`] carry.
pub fn elmer_registry() -> LinearSolverRegistry {
    let mut r = LinearSolverRegistry::new();
    // IterSolve's CASE DEFAULT sends any unlisted method name to BiCGStab;
    // HutiConfig::from_params does that mapping and refuses the
    // IterativeMethods.F90 methods (lane L03).
    r.set_iterative_default(huti);
    for m in ["bicgstabl", "gcr", "idrs"] {
        r.register_iterative(m, itermethods);
    }
    for m in ["gcr", "idrs"] {
        r.register_iterative_with_matrix(m, itermethods_for);
    }
    r.register_iterative_with_matrix("bicgstab2", huti_for);
    for m in ["jacobi", "richardson", "sgs"] {
        r.register_iterative(m, stationary);
        r.register_iterative_with_matrix(m, stationary_for);
    }
    for m in DIRECT_METHODS {
        r.register_direct(m, direct);
    }
    r.register_precond("diagonal", precond);
    r.register_precond("ilut", precond);
    r.register_precond("ilu", precond);
    r.register_precond("circuit", precond);
    for k in 0..=9 {
        r.register_precond(&format!("ilu{k}"), precond);
    }
    r
}

fn huti(p: &ParamMap) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Ok(Box::new(Huti::<f64>::new(HutiConfig::from_params(p)?)))
}

/// HUTI with the matrix: `Linear System Componentwise Backward Error`
/// makes [`componentwise_backward_error`] on it HUTI's user stop criterion
/// (IterSolve.F90:894; BiCGStab(2) only, as `HutiConfig` checks).
fn huti_for(p: &ParamMap, a: &CsrMatrix<f64>, ndeg: usize) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    let cfg = HutiConfig::from_params(p)?;
    if cfg.stop_crit != elmer_krylov::HutiStop::UserSupplied {
        return Ok(Box::new(Huti::<f64>::new(cfg)));
    }
    let a = a.clone();
    let stop: elmer_krylov::StopFn<f64> = Box::new(move |x: &[f64], b: &[f64], _r: &[f64]| componentwise_backward_error(&a, ndeg, x, b));
    Ok(Box::new(Huti::<f64>::new(cfg).with_stop(stop)))
}

/// IterativeMethods.F90 Krylov methods; IterSolve.F90 routes these names there.
fn itermethods(p: &ParamMap) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    refuse_backward_error(p)?;
    let cfg = IterMethodsConfig::from_params(p)?;
    Ok(match cfg.method_name.as_str() {
        "bicgstabl" => Box::new(BiCgStabL::<f64>::new(&cfg)),
        "gcr" => Box::new(Gcr::<f64>::new(&cfg)),
        _ => Box::new(Idrs::<f64>::new(&cfg)),
    })
}

/// GCR and IDR(s) with a backward-error stop: HUTI's user stop criterion
/// (`HUTI_USUPPLIED_STOPC`) chosen by [`backward_error_stop`] on the
/// assembled (scaled) matrix. Without one, defers to [`itermethods`].
fn itermethods_for(p: &ParamMap, a: &CsrMatrix<f64>, ndeg: usize) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    let Some(stop) = backward_error_stop(p, a, ndeg) else {
        return itermethods(p);
    };
    let cfg = IterMethodsConfig::from_params(p)?;
    Ok(match cfg.method_name.as_str() {
        "gcr" => Box::new(Gcr::<f64>::new(&cfg).with_stop_criterion(stop)),
        _ => Box::new(Idrs::<f64>::new(&cfg).with_stop_criterion(stop)),
    })
}

/// IterSolve.F90:889-923, the real system's `StopcProc`:
/// `Linear System Componentwise Backward Error` gives
/// [`componentwise_backward_error`]; otherwise `Linear System Normwise
/// Backward Error` gives [`normwise_backward_error`] with `Linear System Row
/// Equilibration` and [`normwise_backward_error_generalized`] without it.
/// `None` is `HUTI_TRESID_SCALED_BYB`. The functions see the matrix the
/// iteration solves (`GlobalMatrix`, after ScaleLinearSystem).
fn backward_error_stop(p: &ParamMap, a: &CsrMatrix<f64>, ndeg: usize) -> Option<elmer_itermethods::StopFn<f64>> {
    if p.logical("linear system componentwise backward error") == Some(true) {
        let a = a.clone();
        return Some(Box::new(move |x: &[f64], b: &[f64], _r: &[f64]| componentwise_backward_error(&a, ndeg, x, b)));
    }
    if p.logical("linear system normwise backward error") != Some(true) {
        return None;
    }
    if p.logical("linear system row equilibration") == Some(true) {
        return Some(Box::new(|x: &[f64], b: &[f64], r: &[f64]| normwise_backward_error(x, b, r)));
    }
    let a = a.clone();
    Some(Box::new(move |x: &[f64], b: &[f64], _r: &[f64]| normwise_backward_error_generalized(&a, ndeg, x, b)))
}

/// IterSolve.F90:894-923 makes a backward error the stop criterion; it
/// needs the assembled matrix, which only [`itermethods_for`] has, and GCR
/// or IDR(s), which call `stopcfun` (IterativeMethods.F90:1315, 1643;
/// `RealBiCGStabl` sets `UseStopCFun` but never calls it). Anything else is
/// refused rather than run to the default `||r|| / ||b||`.
fn refuse_backward_error(p: &ParamMap) -> Result<(), SolverError> {
    for (key, name) in [
        ("linear system componentwise backward error", "Componentwise"),
        ("linear system normwise backward error", "Normwise"),
    ] {
        if p.logical(key) == Some(true) {
            return Err(SolverError::Unsupported(format!(
                "Linear System {name} Backward Error (BackwardError.F90) for this iterative method"
            )));
        }
    }
    Ok(())
}

/// `CRS_ABSMatrixVectorMultiply( A, u, v )`: `v = |A| u`, each row unrolled
/// by four.
fn crs_abs_matrix_vector_multiply(a: &CsrMatrix<f64>, u: &[f64]) -> Vec<f64> {
    let mut v = vec![0.0f64; a.nrows];
    for (i, vi) in v.iter_mut().enumerate() {
        let (lo, hi) = (a.row_ptr[i], a.row_ptr[i + 1]);
        let k = hi - lo;
        let (mut r1, mut r2, mut r3, mut r4) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut j = lo;
        while j < lo + 4 * (k / 4) {
            r1 += u[a.col_idx[j] as usize] * a.values[j].abs();
            r2 += u[a.col_idx[j + 1] as usize] * a.values[j + 1].abs();
            r3 += u[a.col_idx[j + 2] as usize] * a.values[j + 2].abs();
            r4 += u[a.col_idx[j + 3] as usize] * a.values[j + 3].abs();
            j += 4;
        }
        while j < hi {
            r1 += u[a.col_idx[j] as usize] * a.values[j].abs();
            j += 1;
        }
        *vi = r1 + r2 + r3 + r4;
    }
    v
}

/// `ComponentwiseBackwardError( x, b, r )`: `max_i |Ax - b|_i / (|A||x| + |b|)_i`,
/// `A x` by CRS_MatrixVectorMultiply (BackwardError.F90:153) with the
/// matrix's `ndeg`; the `|A|` product has no blocked form (CRSMatrix.F90:2007).
fn componentwise_backward_error(a: &CsrMatrix<f64>, ndeg: usize, x: &[f64], b: &[f64]) -> f64 {
    const AEPS: f64 = 10.0 * f64::EPSILON;
    let n = a.nrows;
    let mut res = vec![0.0f64; n];
    crate::matvec::crs_matrix_vector_multiply(a, ndeg, x, &mut res);
    let ax: Vec<f64> = x.iter().map(|v| v.abs()).collect();
    let d = crs_abs_matrix_vector_multiply(a, &ax);
    let mut err = 0.0f64;
    for i in 0..n {
        let r = res[i] - b[i];
        let d = d[i] + b[i].abs();
        if d.abs() < AEPS {
            if r.abs() > AEPS {
                return f64::MAX;
            }
            err = err.max(0.0);
        } else {
            err = err.max(r.abs() / d);
        }
    }
    err
}

/// gfortran's `MAXVAL(ABS(v))`: NaNs are skipped unless every entry is one;
/// an empty array gives `-HUGE`.
fn maxval_abs(v: &[f64]) -> f64 {
    let mut m = -f64::MAX;
    let mut seen = v.is_empty();
    for a in v.iter().map(|e| e.abs()) {
        if !a.is_nan() {
            seen = true;
            if a > m {
                m = a;
            }
        }
    }
    if seen {
        m
    } else {
        f64::NAN
    }
}

/// `NormwiseBackwardError( x, b, r )` (BackwardError.F90:68): the supremum
/// norm `||r|| / (||x|| + ||b||)`, the matrix taken as row-equilibrated to
/// unit norm; `r` is the method's own residual.
fn normwise_backward_error(x: &[f64], b: &[f64], r: &[f64]) -> f64 {
    maxval_abs(r) / (maxval_abs(x) + maxval_abs(b))
}

/// `NormwiseBackwardErrorGeneralized( x, b, r )` (BackwardError.F90:118):
/// `||b - Ax|| / (||A|| ||x|| + ||b||)` in the supremum norm, `||A||` the
/// largest absolute row sum.
fn normwise_backward_error_generalized(a: &CsrMatrix<f64>, ndeg: usize, x: &[f64], b: &[f64]) -> f64 {
    let n = a.nrows;
    let ones = vec![1.0f64; n];
    let anorm = maxval_abs(&crs_abs_matrix_vector_multiply(a, &ones));
    let mut res = vec![0.0f64; n];
    crate::matvec::crs_matrix_vector_multiply(a, ndeg, x, &mut res);
    for (ri, bi) in res.iter_mut().zip(b) {
        *ri -= bi;
    }
    maxval_abs(&res) / (anorm * maxval_abs(x) + maxval_abs(b))
}

/// Jacobi, Richardson and SGS outside [`LinearSolverRegistry::select_for`]:
/// they are built from the matrix.
fn stationary(p: &ParamMap) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    Err(SolverError::NotWired(format!(
        "iterative method {} (needs the matrix at construction)",
        p.string("linear system iterative method").unwrap_or("")
    )))
}

/// Jacobi, Richardson and SGS (IterativeMethods.F90:296, :404, :178) from
/// the assembled matrix. They ignore the preconditioner, as the Fortran
/// does.
fn stationary_for(p: &ParamMap, a: &CsrMatrix<f64>, _ndeg: usize) -> Result<Box<dyn IterativeSolver<f64> + Send>, SolverError> {
    let cfg = IterMethodsConfig::from_params(p)?;
    Ok(match cfg.method_name.as_str() {
        "jacobi" => Box::new(Jacobi::new(&cfg, a)?),
        "richardson" => Box::new(Richardson::new(&cfg, a)),
        _ => Box::new(OwnedSgs { cfg, a: a.clone() }),
    })
}

/// [`Sgs`] borrows its matrix; the registry hands out owned solvers, so this
/// keeps a copy of the assembled matrix for the one solve it is built for.
struct OwnedSgs {
    cfg: IterMethodsConfig,
    a: CsrMatrix<f64>,
}

impl IterativeSolver<f64> for OwnedSgs {
    fn solve(
        &mut self,
        a: &dyn LinearOperator<f64>,
        m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        comm: &dyn Communicator,
    ) -> Result<SolveStats, LinalgError> {
        Sgs::new(&self.cfg, &self.a).solve(a, m, b, x, comm)
    }
}

/// [`direct`] for a solver outside the registry (RadiationFactors' own
/// Gebhart system).
pub fn direct_solver(p: &ParamMap) -> Result<Box<dyn DirectSolver<f64> + Send>, SolverError> {
    direct(p)
}

/// `Linear System Direct Method`, default `banded` (DirectSolve.F90).
/// `umfpack` / `big umfpack` run the bit-exact UMFPACK 4.4 port
/// (`elmer-umfpack`), the other sparse LU methods faer's LU.
pub(crate) fn direct(p: &ParamMap) -> Result<Box<dyn DirectSolver<f64> + Send>, SolverError> {
    let method = p.string("linear system direct method").unwrap_or("banded");
    if elmer_umfpack::is_umfpack_method(method) {
        return Ok(Box::new(elmer_umfpack::UmfpackLu::new(|| Box::new(FaerLu::<f64>::new()))));
    }
    let kind = kind_for_method(method)?;
    Ok(match kind {
        DirectKind::BandLu => Box::new(BandLu::<f64>::new()),
        DirectKind::BandCholesky => Box::new(BandCholesky::<f64>::new()),
        DirectKind::SparseLu => Box::new(FaerLu::<f64>::new()),
        DirectKind::SparseCholesky => Box::new(FaerCholesky::<f64>::new()),
    })
}

/// `No Precondition Recompute`, `Linear System Precondition Recompute > 1`
/// or `Linear System Refactorize = False`: the preconditioner (or the
/// factorization) of a matrix is kept for its later solves.
pub fn precond_reuse(p: &ParamMap) -> bool {
    p.logical("no precondition recompute") == Some(true)
        || p.integer("linear system precondition recompute").is_some_and(|n| n > 1)
        || p.logical("linear system refactorize") == Some(false)
}

/// IterSolve.F90:1108-1118 for a real iterative solve: the ILU kept from
/// an earlier solve of the matrix (`Linear System Refactorize = False` with
/// no `Linear System Precondition Recompute` above 1, whose first solve
/// makes it, or `No Precondition Recompute`, which makes none:
/// [`without_ilu`]) with an `ilu[n]` or `ilut` preconditioner, which is all
/// `A % ILUValues` holds. Not for complex, direct, block or multigrid
/// solves, nor `Linear System ILU Factor`.
pub fn keeps_ilu(p: &ParamMap) -> bool {
    let kept = p.logical("no precondition recompute") == Some(true)
        || (p.logical("linear system refactorize") == Some(false)
            && p.integer("linear system precondition recompute").is_none_or(|n| n <= 1));
    let iterative = p.string("linear system solver").is_some_and(|s| normalize_key(s) == "iterative");
    let pc = normalize_key(p.string("linear system preconditioning").unwrap_or("none"));
    let ilu = pc == "ilut" || (pc.starts_with("ilu") && pc[3..].chars().all(|c| c.is_ascii_digit()));
    kept && iterative
        && ilu
        && p.logical("linear system complex") != Some(true)
        && p.real("linear system ilu factor").is_none_or(|f| f <= f64::EPSILON)
        && p.string("linear system iterative method").is_none_or(|m| normalize_key(m) != "mprgp")
}

/// `p` without the [`precond_reuse`] keywords: for the first solve of a
/// matrix, whose preconditioner is computed whatever they say.
pub fn without_precond_reuse(p: &ParamMap) -> ParamMap {
    let mut q = p.clone();
    for k in ["no precondition recompute", "linear system precondition recompute", "linear system refactorize"] {
        q.0.remove(k);
    }
    q
}

/// `p` with `No Precondition Recompute` on.
pub(crate) fn with_precond_kept(p: &ParamMap) -> ParamMap {
    let mut q = p.clone();
    q.insert("No Precondition Recompute", elmer_core::Value::Logical(true));
    q
}

/// `p` for a solve with `No Precondition Recompute` of a real matrix that
/// has no ILU yet: IterSolve.F90:1108 skips the factorization, the first
/// one too, and CRS_LUSolve without `A % ILUValues` divides by the matrix's
/// diagonal (CRSMatrix.F90:5377-5383).
pub fn without_ilu(p: &ParamMap) -> ParamMap {
    let mut q = without_precond_reuse(p);
    q.insert("Linear System Preconditioning", elmer_core::Value::Str("diagonal".into()));
    q
}

/// IterSolve.F90:1050-1100 for the CRS preconditioners: `diagonal`,
/// `ilut` (`Linear System ILUT Tolerance`), `ilu[n]` (`Linear System ILU
/// Order` first, else the digit in the name, out of 0..9 -> 0), and incomplete
/// Cholesky with `Linear System Symmetric ILU`. Recomputed every solve, as
/// Elmer's default; reuse options and `Linear System ILU Factor` are refused.
fn precond(p: &ParamMap, a: &CsrMatrix<f64>) -> Result<Box<dyn Preconditioner<f64> + Send>, SolverError> {
    if precond_reuse(p) {
        return Err(SolverError::Unsupported("preconditioner reuse across solves".into()));
    }
    if p.real("linear system ilu factor").is_some_and(|f| f > f64::EPSILON) {
        return Err(SolverError::Unsupported("Linear System ILU Factor".into()));
    }
    let name = normalize_key(p.string("linear system preconditioning").unwrap_or("none"));
    if p.logical(UNFACTORED_LU_KEY) == Some(true) {
        if name == "ilut" || name.starts_with("ilu") {
            return Ok(Box::new(UnfactoredLu::new(a)));
        }
        return Err(SolverError::Unsupported(format!("preconditioner {name} without its factorization")));
    }
    if name == "circuit" {
        let extra = p.integer(EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
        let cdofs = p.integer(CIRCUIT_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
        if extra > 0 && cdofs > 0 {
            return Ok(Box::new(CircuitPrecReal::new(p, a, extra, cdofs)?));
        }
        return Ok(Box::new(Ilu::ilu_n(a, circuit_ilu_order(p)?)?));
    }
    if name == "diagonal" {
        return Ok(Box::new(Ilu::diagonal(a)));
    }
    if name == "ilut" {
        let tol = p.real("linear system ilut tolerance").unwrap_or(0.0);
        return Ok(Box::new(Ilu::ilut(a, tol)?));
    }
    let mut level = match p.integer("linear system ilu order") {
        Some(k) => k,
        None => name
            .as_bytes()
            .get(3)
            .map_or(-1, |&c| i32::from(c) - i32::from(b'0')),
    };
    if !(0..=9).contains(&level) {
        level = 0;
    }
    // IterSolve.F90:1235-1268: with `Edge Basis` the ILU(n) is that of a
    // matrix with the identity on the ordinary dofs and only the entries of
    // the extra (constraint) rows and columns.
    if p.logical("edge basis") == Some(true) {
        let extra = p.integer(EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
        return Ok(Box::new(Ilu::ilu_n(&elmer_sparse::null_edges_matrix(a, extra), level as usize)?));
    }
    if p.logical("linear system symmetric ilu") == Some(true) {
        let retry = if p.logical("linear system cholesky retry") == Some(true) {
            Some(p.real("linear system cholesky factor").ok_or_else(|| {
                SolverError::Unsupported("Linear System Cholesky Retry without Linear System Cholesky Factor".into())
            })?)
        } else {
            None
        };
        return Ok(Box::new(Ilu::ic_n(a, level as usize, retry)?));
    }
    Ok(Box::new(Ilu::ilu_n(a, level as usize)?))
}

/// Set on a section whose ILU preconditioner (`ilu[n]`, `ilut`) is never
/// factored: IterSolve.F90:1108 skips the factorization under `No
/// Precondition Recompute`, so `A % ILUValues` stays unassociated, and
/// `CRS_LUPrecondition` (IterSolve.F90:1373-1378) then runs the fallback
/// of `CRS_LUSolve` ([`UnfactoredLu`]).
pub const UNFACTORED_LU_KEY: &str = "__linear system ilu values unassociated";

/// `CRS_LUSolve` (CRSMatrix.F90:5377-5383) without `A % ILUValues`: each
/// entry divided by the matrix diagonal, a zero diagonal leaving it as it
/// is. The diagonal is that of the (scaled) matrix being solved.
pub struct UnfactoredLu {
    diag: Vec<f64>,
}

impl UnfactoredLu {
    pub fn new(a: &CsrMatrix<f64>) -> Self {
        let diag = (0..a.nrows)
            .map(|i| (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&j| a.col_idx[j] as usize == i).map_or(0.0, |j| a.values[j]))
            .collect();
        Self { diag }
    }
}

impl Preconditioner<f64> for UnfactoredLu {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for ((z, &r), &d) in z.iter_mut().zip(r).zip(&self.diag) {
            *z = if d != 0.0 { r / d } else { r };
        }
    }
}

/// The number of extra dofs (`A % ExtraDOFs`, the constraint rows of a
/// collection matrix) the preconditioner of an `Edge Basis` system needs.
pub const EXTRA_DOFS_KEY: &str = "__linear system extra dofs";

/// Set for the solve of a collection matrix in a partitioned run: its
/// `A % ndeg` is AllocateMatrix's -1 (CRSMatrix.F90:3186), whatever the base
/// matrix's is. A rank without constraint rows has the base matrix's own
/// pattern, so the parallel solve cannot tell the two apart by itself.
pub const COLLECTION_KEY: &str = "__linear system collection";

/// `A % ParallelDOFs` of a collection matrix with an `AddMatrix`: the rows
/// the circuit block of the Circuit preconditioner spans.
pub const CIRCUIT_DOFS_KEY: &str = "__linear system circuit dofs";

/// `Linear System Preconditioning = Circuit` (CircuitPrec, VankaCreate.F90:
/// 689, :758) on a system without circuit rows: `CircuitPrecCreate` leaves
/// the circuit matrix empty and the preconditioner is the ILU(n) of
/// `Linear System ILU Order` (IterSolve.F90:1099, :1135, :1216), real or
/// complex. Refused: no ILU order (no factorization is made then), extra
/// (circuit or constraint) rows, and `Edge Basis`.
fn circuit_ilu_order(p: &ParamMap) -> Result<usize, SolverError> {
    if p.integer(EXTRA_DOFS_KEY).is_some_and(|e| e > 0) {
        return Err(SolverError::Unsupported("the Circuit preconditioner on a system with extra rows".into()));
    }
    circuit_ilu_level(p)
}

/// The ILU order of the Circuit preconditioner (see [`circuit_ilu_order`]).
fn circuit_ilu_level(p: &ParamMap) -> Result<usize, SolverError> {
    if p.logical("edge basis") == Some(true) {
        return Err(SolverError::Unsupported("the Circuit preconditioner with Edge Basis".into()));
    }
    match p.integer("linear system ilu order") {
        Some(k) if (0..=9).contains(&k) => Ok(k as usize),
        Some(k) => Err(SolverError::Unsupported(format!("the Circuit preconditioner with ILU order {k}"))),
        None => Err(SolverError::Unsupported("the Circuit preconditioner without Linear System ILU Order".into())),
    }
}

/// The direct solver of the Circuit preconditioner's block: `Linear System
/// Direct Method`, umfpack by default (VankaCreate.F90:712-735).
fn circuit_direct(p: &ParamMap, caller: &str) -> Result<Box<dyn DirectSolver<f64> + Send>, SolverError> {
    let method = normalize_key(p.string("linear system direct method").unwrap_or("umfpack"));
    match method.as_str() {
        "umfpack" => Ok(Box::new(elmer_umfpack::UmfpackLu::new(|| Box::new(FaerLu::<f64>::new())))),
        "mumps" => Err(SolverError::Unsupported("the Circuit preconditioner with MUMPS".into())),
        m => Err(SolverError::fatal(caller, format!("Impossible direct method: {m}"))),
    }
}

/// `Linear System Preconditioning = Circuit` on a real collection matrix
/// with circuit (`AddMatrix`) rows: `CircuitPrec` (VankaCreate.F90:689)
/// with the real `CircuitPrecCreate` (:1049-1066) and the ILU(n) of the
/// whole matrix (IterSolve.F90:1213, `CRS_IncompleteLU` without a
/// `ConstraintMatrix`). Without `Linear System ILU Order` Elmer computes no
/// ILU (ILUn = -1, IterSolve.F90:1099), and `CRS_LUPrecondition`
/// (CRSMatrix.F90:5304) of the collection matrix (`GlobalMatrix`) is
/// `CRS_LUSolve`'s diagonal solve (CRSMatrix.F90:5371-5378): each row
/// divided by its nonzero diagonal. The circuit block (recreated at each
/// solve, CircuitPrecCreate's FreeMatrix) is then solved directly, unless
/// it is all zero.
struct CircuitPrecReal {
    first: CircuitFirst,
    /// The first circuit row: `ndim - ExtraDOFs`.
    offset: usize,
    n: usize,
    lu: Option<std::sync::Mutex<Box<dyn DirectSolver<f64> + Send>>>,
}

impl CircuitPrecReal {
    fn new(p: &ParamMap, a: &CsrMatrix<f64>, extra: usize, cdofs: usize) -> Result<Self, SolverError> {
        let first = match p.integer("linear system ilu order") {
            Some(_) => CircuitFirst::Ilu(Box::new(Ilu::ilu_n(a, circuit_ilu_level(p)?)?)),
            None => {
                if p.logical("edge basis") == Some(true) {
                    return Err(SolverError::Unsupported("the Circuit preconditioner with Edge Basis".into()));
                }
                CircuitFirst::Diagonal(lu_solve_diagonal(a)?)
            }
        };
        if extra > a.nrows || extra != cdofs {
            return Err(SolverError::Unsupported("the Circuit preconditioner with uneven circuit rows".into()));
        }
        let nm = a.nrows - extra;
        let block = circuit_block_real(a, nm, cdofs);
        let lu = if block.values.iter().any(|v| v.abs() > 0.0) {
            let mut lu = circuit_direct(p, "CircuitPrec")?;
            lu.factor(&block)?;
            Some(std::sync::Mutex::new(lu))
        } else {
            None
        };
        Ok(CircuitPrecReal { first, offset: nm, n: cdofs, lu })
    }
}

/// The first stage of the real Circuit preconditioner: `CRS_LUSolve` with
/// or without an ILU.
enum CircuitFirst {
    Ilu(Box<Ilu<f64>>),
    /// `A % Values(A % Diag(i))` per row.
    Diagonal(Vec<f64>),
}

/// The diagonal `CRS_LUSolve` divides by when no ILU exists
/// (CRSMatrix.F90:5371-5378). A row without a stored diagonal (Elmer reads
/// `Values(0)` there) is refused.
fn lu_solve_diagonal(a: &CsrMatrix<f64>) -> Result<Vec<f64>, SolverError> {
    (0..a.nrows)
        .map(|i| {
            (a.row_ptr[i]..a.row_ptr[i + 1])
                .find(|&k| a.col_idx[k] as usize == i)
                .map(|k| a.values[k])
                .ok_or_else(|| SolverError::Unsupported(format!("the Circuit preconditioner on row {} without a diagonal", i + 1)))
        })
        .collect()
}

/// `CircuitPrecCreate` (VankaCreate.F90:1049-1066), real and serial: the
/// circuit rows' entries in the circuit columns, in a list matrix (explicit
/// zeros stay).
fn circuit_block_real(a: &CsrMatrix<f64>, nm: usize, n: usize) -> CsrMatrix<f64> {
    let mut rows: Vec<std::collections::BTreeMap<u32, f64>> = vec![Default::default(); n];
    for (i, row) in rows.iter_mut().enumerate() {
        let r = nm + i;
        for k in (a.row_ptr[r]..a.row_ptr[r + 1]).rev() {
            let q = a.col_idx[k] as usize;
            if q < nm {
                break;
            }
            if q >= nm + n {
                continue;
            }
            *row.entry((q - nm) as u32).or_insert(0.0) += a.values[k];
        }
    }
    let mut out = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for row in rows {
        for (c, v) in row {
            out.col_idx.push(c);
            out.values.push(v);
        }
        out.row_ptr.push(out.col_idx.len());
    }
    out
}

impl Preconditioner<f64> for CircuitPrecReal {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        // CRS_LUPrecondition(u, v).
        match &self.first {
            CircuitFirst::Ilu(ilu) => ilu.apply(r, z),
            CircuitFirst::Diagonal(d) => {
                for ((zi, &ri), &s1) in z.iter_mut().zip(r).zip(d) {
                    *zi = if s1 != 0.0 { ri / s1 } else { ri };
                }
            }
        }
        if let Some(lu) = &self.lu {
            let mut rv = r[self.offset..self.offset + self.n].to_vec();
            let lu = lu.lock().unwrap_or_else(|e| e.into_inner());
            if lu.solve_in_place(&mut rv).is_ok() {
                z[self.offset..self.offset + self.n].copy_from_slice(&rv);
            }
        }
    }
}

/// `Linear System Preconditioning = Circuit` on a complex collection
/// matrix with circuit (`AddMatrix`) rows: `CircuitPrecComplex`
/// (VankaCreate.F90:758) of `CircuitPrecCreate` (:845) and the complex
/// ILU(n) of the whole matrix (IterSolve.F90:1135, `CRS_ComplexIncompleteLU`
/// without a `ConstraintMatrix`). Applied, the ILU solve gives every dof,
/// then the circuit dofs are overwritten by the direct (UMFPACK) solve of
/// the circuit block on the residual's circuit part. Without `Linear
/// System ILU Order` no ILU is made (ILUn = -1) and `CRS_ComplexLUSolve`
/// returns its input (CRSMatrix.F90:5499): the identity. Serial only.
struct CircuitPrecComplex {
    ilu: Option<Ilu<Complex64>>,
    /// The first circuit dof, complex: `(ndim - ExtraDOFs) / 2`.
    offset: usize,
    /// The circuit block's real order (`CircuitMatrix % NumberOfRows`).
    n: usize,
    lu: std::sync::Mutex<Box<dyn DirectSolver<f64> + Send>>,
}

impl CircuitPrecComplex {
    fn new(p: &ParamMap, a: &CsrMatrix<Complex64>, extra: usize, cdofs: usize, log: &dyn elmer_core::Logger) -> Result<Self, SolverError> {
        let ilu = match p.integer("linear system ilu order") {
            Some(_) => Some(Ilu::ilu_n(a, circuit_ilu_level(p)?)?),
            None => None,
        };
        let ndim = 2 * a.nrows;
        if extra > ndim || !extra.is_multiple_of(2) || !cdofs.is_multiple_of(2) || extra != cdofs {
            return Err(SolverError::Unsupported("the Circuit preconditioner with uneven circuit rows".into()));
        }
        let nm = ndim - extra;
        let block = circuit_block(a, nm, cdofs);
        // 'Linear System Direct Method' of the solver, umfpack by default.
        let method = normalize_key(p.string("linear system direct method").unwrap_or("umfpack"));
        let mut lu = circuit_direct(p, "CircuitPrecComplex")?;
        log.info("CircuitPrecComplex", &format!("Using direct solver {method} of size {}", extra / 2), 10);
        lu.factor(&block)?;
        Ok(CircuitPrecComplex { ilu, offset: nm / 2, n: cdofs, lu: std::sync::Mutex::new(lu) })
    }
}

/// `CircuitPrecCreate` (VankaCreate.F90:845), complex and serial: the real
/// form of the circuit rows' entries in the circuit columns, every complex
/// value `c` with `|c| > AEPS` as the block `[re, im; -im, re]` (the
/// `TotValues` as Elmer reads them back), in a list matrix, so explicit
/// zeros stay.
fn circuit_block(a: &CsrMatrix<Complex64>, nm: usize, n: usize) -> CsrMatrix<f64> {
    let (off, m) = (nm / 2, n / 2);
    let mut rows: Vec<std::collections::BTreeMap<u32, f64>> = vec![Default::default(); n];
    for r in off..off + m {
        let ii = 2 * (r - off);
        for k in (a.row_ptr[r]..a.row_ptr[r + 1]).rev() {
            let q = a.col_idx[k] as usize;
            if q < off {
                break;
            }
            if q >= off + m {
                continue;
            }
            let jj = 2 * (q - off);
            let c = a.values[k];
            if c.norm() > elmer_sparse::scalar::AEPS {
                // TotValues(j) = re and TotValues(j+1) = -im.
                let (tj, tj1) = (c.re, -c.im);
                *rows[ii].entry(jj as u32).or_insert(0.0) += tj;
                *rows[ii].entry(jj as u32 + 1).or_insert(0.0) += -tj1;
                *rows[ii + 1].entry(jj as u32).or_insert(0.0) += tj1;
                *rows[ii + 1].entry(jj as u32 + 1).or_insert(0.0) += tj;
            }
        }
    }
    let mut out = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for row in rows {
        for (c, v) in row {
            out.col_idx.push(c);
            out.values.push(v);
        }
        out.row_ptr.push(out.col_idx.len());
    }
    out
}

impl Preconditioner<Complex64> for CircuitPrecComplex {
    fn apply(&self, r: &[Complex64], z: &mut [Complex64]) {
        // CRS_ComplexLUPrecondition(u, v).
        match &self.ilu {
            Some(ilu) => ilu.apply(r, z),
            None => z.copy_from_slice(r),
        }
        let m = self.n / 2;
        let mut rv: Vec<f64> = r[self.offset..self.offset + m].iter().flat_map(|c| [c.re, c.im]).collect();
        let lu = self.lu.lock().unwrap_or_else(|e| e.into_inner());
        if lu.solve_in_place(&mut rv).is_ok() {
            for (j, zj) in z[self.offset..self.offset + m].iter_mut().enumerate() {
                *zj = Complex64::new(rv[2 * j], rv[2 * j + 1]);
            }
        }
    }
}

/// Which product IterSolver hands the complex Krylov methods
/// (IterSolve.F90:1324-1337).
#[derive(Clone, Copy)]
pub(crate) enum ComplexProduct {
    /// `CRS_BlockComplexMatrixVectorProd` over the block view.
    BlockView,
    /// `CRS_ComplexMatrixVectorProd` (`Linear System Block CRS = False`) of
    /// a matrix with this `A % ndeg`.
    Entries(usize),
}

impl ComplexProduct {
    pub(crate) fn from_params(p: &ParamMap, ndeg: usize) -> Self {
        if p.logical("linear system block crs") == Some(false) {
            ComplexProduct::Entries(ndeg)
        } else {
            ComplexProduct::BlockView
        }
    }

    pub(crate) fn of(self, a: &CsrMatrix<Complex64>) -> crate::matvec::ElmerComplexMatvec<'_> {
        match self {
            ComplexProduct::BlockView => crate::matvec::ElmerComplexMatvec::new(a),
            ComplexProduct::Entries(ndeg) => crate::matvec::ElmerComplexMatvec::without_block_view(a, ndeg),
        }
    }
}

/// Complex systems (`Linear System Complex`): the solve on the native
/// complex form of the interleaved real system, with the same keywords as
/// [`elmer_registry`] reads. Direct: `banded` (`ZGBTF2`/`ZGBTRS`) and the
/// sparse LU methods; iterative: the HUTI methods in complex arithmetic and
/// BiCGStab(l) (also for `bicgstab2`, as IterSolve remaps it), GCR and
/// IDR(s); preconditioners `none`, `diagonal`, `ilu[n]` and `ilut`. Cholesky
/// methods, the stationary methods, incomplete Cholesky and preconditioner
/// reuse are refused.
///
/// The preconditioner is built from `prec` (`A % PrecValues`) instead of
/// `a` when given.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_complex_prec(
    p: &ParamMap,
    a: &CsrMatrix<Complex64>,
    prec: Option<&CsrMatrix<Complex64>>,
    product: ComplexProduct,
    b: &[Complex64],
    x: &mut [Complex64],
    log: &dyn elmer_core::Logger,
    comm: &dyn Communicator,
) -> Result<elmer_core::SolveStatus, SolverError> {
    solve_complex_op(p, a, prec, product, b, x, log, comm)
}

/// [`solve_complex_prec`] with the iterative methods applying `a` as Elmer's
/// IterSolver does to a complex child matrix
/// ([`crate::matvec::crs_complex_matrix_vector_multiply`]).
pub(crate) fn solve_complex_elmer_product(
    p: &ParamMap,
    a: &CsrMatrix<Complex64>,
    b: &[Complex64],
    x: &mut [Complex64],
    log: &dyn elmer_core::Logger,
    comm: &dyn Communicator,
) -> Result<elmer_core::SolveStatus, SolverError> {
    solve_complex_op(p, a, None, ComplexProduct::BlockView, b, x, log, comm)
}

#[allow(clippy::too_many_arguments)]
fn solve_complex_op(
    p: &ParamMap,
    a: &CsrMatrix<Complex64>,
    prec: Option<&CsrMatrix<Complex64>>,
    product: ComplexProduct,
    b: &[Complex64],
    x: &mut [Complex64],
    log: &dyn elmer_core::Logger,
    comm: &dyn Communicator,
) -> Result<elmer_core::SolveStatus, SolverError> {
    let kind = p.string("linear system solver").map(normalize_key).ok_or_else(|| {
        SolverError::fatal("SolveLinearSystem", "Give \"Linear System Solver\", e.g. \"iterative\" or \"direct\"")
    })?;
    match kind.as_str() {
        "direct" => {
            let method = p.string("linear system direct method").unwrap_or("banded");
            if elmer_umfpack::is_umfpack_method(method) {
                // Umfpack_SolveSystem (DirectSolve.F90) has only the real
                // umf4 routines: a complex matrix goes to UMFPACK as its
                // interleaved real form (after the complex scaling).
                let ar = to_interleaved(a);
                let mut d = direct(p)?;
                d.factor(&ar)?;
                let mut y: Vec<f64> = b.iter().flat_map(|z| [z.re, z.im]).collect();
                d.solve_in_place(&mut y)?;
                for (k, xk) in x.iter_mut().enumerate() {
                    *xk = Complex64::new(y[2 * k], y[2 * k + 1]);
                }
                return Ok(elmer_core::SolveStatus::Converged);
            }
            let mut d: Box<dyn DirectSolver<Complex64>> =
                match kind_for_method(method)? {
                    DirectKind::BandLu => Box::new(BandLu::<Complex64>::new()),
                    DirectKind::SparseLu => Box::new(FaerLu::<Complex64>::new()),
                    DirectKind::BandCholesky | DirectKind::SparseCholesky => {
                        return Err(SolverError::Unsupported("complex Cholesky direct method".into()))
                    }
                };
            d.factor(a)?;
            let mut y = b.to_vec();
            d.solve_in_place(&mut y)?;
            x.copy_from_slice(&y);
            Ok(elmer_core::SolveStatus::Converged)
        }
        "iterative" => {
            // CircuitPrecCreate reads the matrix values, not PrecValues.
            if prec.is_some() && p.integer(CIRCUIT_DOFS_KEY).is_some_and(|c| c > 0) {
                return Err(SolverError::Unsupported("the Circuit preconditioner with Linear System Preconditioning values".into()));
            }
            solve_complex_iterative(p, &product.of(a), prec.unwrap_or(a), b, x, log, comm).map(|s| s.status)
        }
        other => Err(SolverError::Unsupported(format!("Linear System Solver = {other}"))),
    }
}

/// IterSolve's complex Krylov solve of `op x = b`, preconditioned by the
/// section's preconditioner built from `prec_src` (`A % PrecValues` when
/// present, else the matrix). The inner products reduce through `comm`, so
/// a partitioned run passes its split operator on owned dofs
/// (`SParCMatrixVector`, `SParCDotProd`, `SParCNorm`).
pub fn solve_complex_iterative(
    p: &ParamMap,
    op: &dyn elmer_core::LinearOperator<Complex64>,
    prec_src: &CsrMatrix<Complex64>,
    b: &[Complex64],
    x: &mut [Complex64],
    log: &dyn elmer_core::Logger,
    comm: &dyn Communicator,
) -> Result<elmer_core::SolveStats, SolverError> {
    // CRS_ComplexIncompleteLU factors `A % PrecValues` when present.
    let precond = complex_precond(p, prec_src, log)?;
    solve_complex_iterative_with(p, op, &*precond, b, x, log, comm)
}

/// [`solve_complex_iterative`] with the preconditioner given.
pub fn solve_complex_iterative_with(
    p: &ParamMap,
    op: &dyn elmer_core::LinearOperator<Complex64>,
    precond: &dyn Preconditioner<Complex64>,
    b: &[Complex64],
    x: &mut [Complex64],
    log: &dyn elmer_core::Logger,
    comm: &dyn Communicator,
) -> Result<elmer_core::SolveStats, SolverError> {
    complex_backward_error(p)?;
    let mut solver = complex_method(p, log)?;
    Ok(solver.solve(op, precond, b, x, comm)?)
}

/// IterSolve's complex Krylov method of the section.
pub(crate) fn complex_method(p: &ParamMap, log: &dyn elmer_core::Logger) -> Result<Box<dyn IterativeSolver<Complex64>>, SolverError> {
    let m = p
        .string("linear system iterative method")
        .map(normalize_key)
        .unwrap_or_else(|| "bicgstab".into());
    let solver: Box<dyn IterativeSolver<Complex64>> = match m.as_str() {
        // IterSolve.F90:753: "The complex BiCGStab2 does not convince,
        // use BiCGStabl instead" (its `BiCGstabl polynomial degree`,
        // 2 by default).
        "bicgstabl" | "bicgstab2" | "gcr" | "idrs" => {
            let cfg = IterMethodsConfig::from_params(p)?;
            match m.as_str() {
                "bicgstabl" | "bicgstab2" => Box::new(BiCgStabL::<Complex64>::new(&cfg)),
                "gcr" => Box::new(Gcr::<Complex64>::new(&cfg)),
                _ => Box::new(Idrs::<Complex64>::new(&cfg)),
            }
        }
        "jacobi" | "richardson" | "sgs" => {
            return Err(SolverError::Unsupported(format!("complex iterative method {m}")))
        }
        _ => Box::new(Huti::<Complex64>::new(HutiConfig::from_params_with(p, true, log)?)),
    };
    Ok(solver)
}

/// IterSolve.F90:894-923 for a complex system: the componentwise backward
/// error and the normwise one without row equilibration are fatal there;
/// with it the criterion is `NormwiseBackwardError_Z`, which is not ported.
pub(crate) fn complex_backward_error(p: &ParamMap) -> Result<(), SolverError> {
    if p.logical("linear system componentwise backward error") == Some(true) {
        return Err(SolverError::fatal(
            "IterSolver",
            "Error computation does not support Linear System Complex = True",
        ));
    }
    if p.logical("linear system normwise backward error") == Some(true) {
        if p.logical("linear system row equilibration") != Some(true) {
            return Err(SolverError::fatal(
                "IterSolver",
                "Error computation needs Linear System Row Equilibration = True",
            ));
        }
        return Err(SolverError::Unsupported(
            "Linear System Normwise Backward Error for a complex system (NormwiseBackwardError_Z)".into(),
        ));
    }
    Ok(())
}

pub(crate) fn complex_precond(
    p: &ParamMap,
    a: &CsrMatrix<Complex64>,
    log: &dyn elmer_core::Logger,
) -> Result<Box<dyn Preconditioner<Complex64> + Send>, SolverError> {
    if p.logical("no precondition recompute") == Some(true)
        || p.integer("linear system precondition recompute").is_some_and(|n| n > 1)
        || p.logical("linear system refactorize") == Some(false)
    {
        return Err(SolverError::Unsupported("preconditioner reuse across solves".into()));
    }
    if p.real("linear system ilu factor").is_some_and(|f| f > f64::EPSILON) {
        return Err(SolverError::Unsupported("Linear System ILU Factor".into()));
    }
    let name = normalize_key(p.string("linear system preconditioning").unwrap_or("none"));
    if name == "none" {
        return Ok(Box::new(elmer_core::IdentityPrecond));
    }
    if name == "circuit" {
        let extra = p.integer(EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
        let cdofs = p.integer(CIRCUIT_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
        if extra > 0 && cdofs > 0 {
            return Ok(Box::new(CircuitPrecComplex::new(p, a, extra, cdofs, log)?));
        }
        // No ILU order, no factors (ILUn = -1, IterSolve.F90:1099): then
        // CRS_ComplexLUSolve returns its input (CRSMatrix.F90:5499). A
        // partition without circuit rows of its own comes here while the
        // owner of the circuit goes on.
        if extra == 0 && p.integer("linear system ilu order").is_none() {
            return Ok(Box::new(elmer_core::IdentityPrecond));
        }
        return Ok(Box::new(Ilu::ilu_n(a, circuit_ilu_order(p)?)?));
    }
    if name == "diagonal" {
        return Ok(Box::new(Ilu::diagonal(a)));
    }
    if name == "ilut" {
        let tol = p.real("linear system ilut tolerance").unwrap_or(0.0);
        return Ok(Box::new(Ilu::ilut(a, tol)?));
    }
    if name.starts_with("ilu") {
        if p.logical("linear system symmetric ilu") == Some(true) {
            return Err(SolverError::Unsupported("complex incomplete Cholesky".into()));
        }
        let mut level = match p.integer("linear system ilu order") {
            Some(k) => k,
            None => name.as_bytes().get(3).map_or(-1, |&c| i32::from(c) - i32::from(b'0')),
        };
        if !(0..=9).contains(&level) {
            level = 0;
        }
        // IterSolve.F90:1136-1200: `Edge Basis`, as for a real system.
        if p.logical("edge basis") == Some(true) {
            let extra = p.integer(EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
            if !extra.is_multiple_of(2) {
                return Err(SolverError::fatal("IterSolver", "an odd number of extra rows in a complex system"));
            }
            return Ok(Box::new(Ilu::ilu_n(&elmer_sparse::null_edges_matrix(a, extra / 2), level as usize)?));
        }
        return Ok(Box::new(Ilu::ilu_n(a, level as usize)?));
    }
    if ["bilu", "multigrid", "vanka", "auxiliary space solver", "slave"]
        .iter()
        .any(|k| name.starts_with(k))
    {
        return Err(SolverError::NotWired(format!("preconditioner {name}")));
    }
    log.warn("IterSolve", &format!("Unknown preconditioner type: {name}, feature disabled."));
    Ok(Box::new(elmer_core::IdentityPrecond))
}

/// The native complex form of an interleaved real system (row `2i` holds
/// `(re, -im)` of each complex entry, CRSMatrix.F90's complex routines):
/// entry `(i, j)` is `A(2i, 2j) - i A(2i, 2j+1)`; the vectors pair
/// `(v(2i), v(2i+1))`.
pub fn to_complex(a: &CsrMatrix<f64>) -> Result<CsrMatrix<Complex64>, SolverError> {
    if !a.nrows.is_multiple_of(2) {
        return Err(SolverError::fatal("SolveLinearSystem", "complex system with an odd number of rows"));
    }
    let n = a.nrows / 2;
    let mut c = CsrMatrix {
        nrows: n,
        ncols: n,
        row_ptr: vec![0],
        col_idx: Vec::new(),
        values: Vec::new(),
        diag: None,
    };
    let mut diag = Vec::with_capacity(n);
    for i in 0..n {
        let mut row: std::collections::BTreeMap<u32, Complex64> = std::collections::BTreeMap::new();
        for k in a.row_ptr[2 * i]..a.row_ptr[2 * i + 1] {
            let col = a.col_idx[k];
            let e = row.entry(col / 2).or_insert(Complex64::new(0.0, 0.0));
            if col.is_multiple_of(2) {
                e.re += a.values[k];
            } else {
                e.im -= a.values[k];
            }
        }
        let mut d = None;
        for (j, v) in row {
            if j as usize == i {
                d = Some(c.values.len());
            }
            c.col_idx.push(j);
            c.values.push(v);
        }
        diag.push(d);
        c.row_ptr.push(c.values.len());
    }
    c.diag = diag.into_iter().collect();
    Ok(c)
}

/// The interleaved real form of a native complex matrix, the inverse of
/// [`to_complex`]: entry `(i, j) = re + i im` gives `A(2i, 2j) = re`,
/// `A(2i, 2j+1) = -im`, `A(2i+1, 2j) = im`, `A(2i+1, 2j+1) = re`.
pub(crate) fn to_interleaved(c: &CsrMatrix<Complex64>) -> CsrMatrix<f64> {
    let n = 2 * c.nrows;
    let mut a = CsrMatrix {
        nrows: n,
        ncols: 2 * c.ncols,
        row_ptr: vec![0],
        col_idx: Vec::new(),
        values: Vec::new(),
        diag: None,
    };
    let mut diag = Vec::with_capacity(n);
    for i in 0..c.nrows {
        let row = c.row_ptr[i]..c.row_ptr[i + 1];
        for half in 0..2u32 {
            let r = 2 * i as u32 + half;
            let mut d = None;
            for k in row.clone() {
                let (j, z) = (c.col_idx[k], c.values[k]);
                for (col, v) in [(2 * j, if half == 0 { z.re } else { z.im }), (2 * j + 1, if half == 0 { -z.im } else { z.re })] {
                    if col == r {
                        d = Some(a.values.len());
                    }
                    a.col_idx.push(col);
                    a.values.push(v);
                }
            }
            diag.push(d);
            a.row_ptr.push(a.values.len());
        }
    }
    a.diag = diag.into_iter().collect();
    a
}

pub fn pair_up(v: &[f64]) -> Vec<Complex64> {
    v.as_chunks::<2>().0.iter().map(|&[re, im]| Complex64::new(re, im)).collect()
}

/// The ILU level of `Linear System Preconditioning = BILU<n>` (`n` one
/// digit, 0 otherwise), or `None` for another preconditioner
/// (IterSolve.F90:1078-1087).
pub(crate) fn bilu_level(p: &ParamMap) -> Option<usize> {
    let name = normalize_key(p.string("linear system preconditioning")?);
    if !name.starts_with("bilu") {
        return None;
    }
    let k = name.as_bytes().get(4).map_or(-1, |&c| i32::from(c) - i32::from(b'0'));
    Some(if (0..=9).contains(&k) { k as usize } else { 0 })
}

/// `CRS_BlockDiagonal(A, B, Blocks)` (CRSMatrix.F90:3002): the entries of
/// `a` whose row and column belong to the same of `blocks` components.
pub(crate) fn block_diagonal(a: &CsrMatrix<f64>, blocks: usize) -> CsrMatrix<f64> {
    let mut b = CsrMatrix { nrows: a.nrows, ncols: a.ncols, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for i in 0..a.nrows {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let c = a.col_idx[k] as usize;
            if (i + 1) % blocks == (c + 1) % blocks {
                b.col_idx.push(a.col_idx[k]);
                b.values.push(a.values[k]);
            }
        }
        b.row_ptr.push(b.values.len());
    }
    b
}

/// `PRECOND_BILUn` (IterSolve.F90:1277-1290): ILU(`level`) of the block
/// diagonal of `a` with `dofs` blocks, applied as the preconditioner of `a`.
pub(crate) fn bilu(
    a: &CsrMatrix<f64>,
    dofs: usize,
    level: usize,
) -> Result<Box<dyn Preconditioner<f64> + Send>, SolverError> {
    Ok(Box::new(Ilu::ilu_n(&block_diagonal(a, dofs), level)?))
}

/// CheckLinearSolverOptions (MainUtils.F90:164): a serial `Linear System
/// Solver = Direct` without `Linear System Direct Method` is UMFPACK in
/// Elmer (HAVE_UMFPACK), not `banded`. The section with the method added,
/// or `None` when nothing changes.
pub(crate) fn serial_direct_default(p: &ParamMap, comm: &dyn Communicator) -> Option<ParamMap> {
    let direct = p.string("linear system solver").is_some_and(|s| normalize_key(s) == "direct");
    if comm.size() > 1 || !direct || p.string("linear system direct method").is_some() {
        return None;
    }
    let mut q = p.clone();
    q.insert("Linear System Direct Method", elmer_core::Value::Str("umfpack".into()));
    Some(q)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The ILU fallback of CRS_LUSolve: a division by the diagonal, a zero
    /// one leaving the entry; other preconditioners are refused with it.
    #[test]
    fn unfactored_ilu_divides_by_the_diagonal() {
        let a = CsrMatrix {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 2, 3, 4],
            col_idx: vec![0, 1, 1, 2],
            values: vec![4.0, 1.0, 3.0, 0.0],
            diag: None,
        };
        let mut p = ParamMap::default();
        p.insert(UNFACTORED_LU_KEY, elmer_core::Value::Logical(true));
        p.insert("Linear System Preconditioning", elmer_core::Value::Str("ILU1".into()));
        let m = precond(&p, &a).expect("the fallback");
        let mut z = [0.0; 3];
        m.apply(&[2.0, 6.0, 5.0], &mut z);
        assert_eq!(z, [0.5, 2.0, 5.0]);
        p.insert("Linear System Preconditioning", elmer_core::Value::Str("vanka".into()));
        assert!(precond(&p, &a).is_err());
    }

    /// CircuitPrecCreate's block: only the circuit rows' entries in the
    /// circuit columns, each complex `c` as `[re, im; -im, re]`.
    #[test]
    fn circuit_block_takes_the_circuit_rows_and_columns() {
        let c = Complex64::new;
        // Two FE dofs and two circuit dofs, complex.
        let a = CsrMatrix {
            nrows: 4,
            ncols: 4,
            row_ptr: vec![0, 2, 4, 7, 9],
            col_idx: vec![0, 2, 1, 3, 0, 2, 3, 1, 3],
            values: vec![c(1.0, 0.0), c(5.0, 5.0), c(1.0, 0.0), c(6.0, 6.0), c(7.0, 7.0), c(2.0, 3.0), c(4.0, -1.0), c(8.0, 8.0), c(0.0, 0.0)],
            diag: None,
        };
        let b = circuit_block(&a, 4, 4);
        assert_eq!(b.row_ptr, vec![0, 4, 8, 8, 8]);
        assert_eq!(b.col_idx, vec![0, 1, 2, 3, 0, 1, 2, 3]);
        assert_eq!(b.values, vec![2.0, 3.0, 4.0, -1.0, -3.0, 2.0, 1.0, 4.0]);
    }

    /// The real circuit block (CircuitPrecCreate): the circuit rows'
    /// entries in the circuit columns, explicit zeros kept; FE columns and
    /// columns past the block dropped.
    #[test]
    fn real_circuit_block_keeps_zeros_and_drops_fe_columns() {
        // Two FE dofs, two circuit dofs.
        let a = CsrMatrix {
            nrows: 4,
            ncols: 4,
            row_ptr: vec![0, 2, 4, 7, 9],
            col_idx: vec![0, 2, 1, 3, 0, 2, 3, 1, 3],
            values: vec![1.0, 5.0, 1.0, 6.0, 7.0, 2.0, 4.0, 8.0, 0.0],
            diag: None,
        };
        let b = circuit_block_real(&a, 2, 2);
        assert_eq!(b.row_ptr, vec![0, 2, 3]);
        assert_eq!(b.col_idx, vec![0, 1, 1]);
        assert_eq!(b.values, vec![2.0, 4.0, 0.0]);
    }

    /// Without an ILU order the real Circuit preconditioner divides by the
    /// nonzero diagonals (CRS_LUSolve without ILUValues), keeps rows with a
    /// zero diagonal, then solves the circuit block.
    #[test]
    fn real_circuit_preconditioner_without_ilu_is_diagonal_then_block() {
        // Two FE dofs (diagonals 2 and 0), two circuit dofs.
        let a = CsrMatrix {
            nrows: 4,
            ncols: 4,
            row_ptr: vec![0, 1, 2, 4, 6],
            col_idx: vec![0, 1, 2, 3, 2, 3],
            values: vec![2.0, 0.0, 2.0, 1.0, 1.0, 1.0],
            diag: None,
        };
        let p = ParamMap::default();
        let prec = CircuitPrecReal::new(&p, &a, 2, 2).unwrap();
        let mut z = vec![0.0; 4];
        prec.apply(&[4.0, 3.0, 3.0, 2.0], &mut z);
        // [[2,1],[1,1]] x = [3,2] gives x = [1,1].
        let want = [2.0, 3.0, 1.0, 1.0];
        assert!(z.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-14), "{z:?}");
        let missing = CsrMatrix { nrows: 1, ncols: 1, row_ptr: vec![0, 0], col_idx: vec![], values: vec![], diag: None };
        assert!(lu_solve_diagonal(&missing).is_err());
    }

    /// The Circuit preconditioner without circuit rows is ILU(n); it is
    /// refused without an ILU order and on a system with extra rows.
    #[test]
    fn circuit_preconditioner_is_ilu_n_without_circuit_rows() {
        let mut p = ParamMap::default();
        assert!(circuit_ilu_order(&p).is_err());
        p.insert("Linear System ILU Order", elmer_core::Value::Integer(vec![2]));
        assert_eq!(circuit_ilu_order(&p).unwrap(), 2);
        p.insert(EXTRA_DOFS_KEY, elmer_core::Value::Integer(vec![3]));
        assert!(circuit_ilu_order(&p).is_err());
    }

    /// A complex system without circuit rows (the partitions that own none)
    /// and without an ILU order has the identity (CRSMatrix.F90:5499);
    /// extra rows that are not circuit rows stay refused.
    #[test]
    fn complex_circuit_preconditioner_without_rows_or_order_is_the_identity() {
        let a = CsrMatrix::<Complex64> {
            nrows: 1,
            ncols: 1,
            row_ptr: vec![0, 1],
            col_idx: vec![0],
            values: vec![Complex64::new(4.0, 1.0)],
            diag: Some(vec![0]),
        };
        let mut p = ParamMap::default();
        p.insert("Linear System Preconditioning", elmer_core::Value::Str("Circuit".into()));
        let prec = complex_precond(&p, &a, &elmer_core::NullLogger).unwrap();
        let r = [Complex64::new(1.0, -2.0)];
        let mut z = [Complex64::new(0.0, 0.0)];
        prec.apply(&r, &mut z);
        assert_eq!(z, r);
        p.insert(EXTRA_DOFS_KEY, elmer_core::Value::Integer(vec![2]));
        assert!(complex_precond(&p, &a, &elmer_core::NullLogger).is_err());
    }

    /// Complex `bicgstab2` is BiCGStab(l) (IterSolve.F90:753): the same
    /// iterates as `bicgstabl` with the same keywords.
    #[test]
    fn complex_bicgstab2_is_bicgstabl() {
        let a = CsrMatrix::<Complex64> {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 2, 5, 7],
            col_idx: vec![0, 1, 0, 1, 2, 1, 2],
            values: vec![
                Complex64::new(4.0, 1.0),
                Complex64::new(-1.0, 0.0),
                Complex64::new(-1.0, 0.0),
                Complex64::new(4.0, -0.5),
                Complex64::new(-1.0, 0.25),
                Complex64::new(-1.0, 0.25),
                Complex64::new(3.0, 2.0),
            ],
            diag: Some(vec![0, 3, 6]),
        };
        let b = [Complex64::new(1.0, 0.0), Complex64::new(0.0, 1.0), Complex64::new(2.0, -1.0)];
        let solve = |method: &str| {
            let mut p = ParamMap::default();
            p.insert("Linear System Solver", elmer_core::Value::Str("Iterative".into()));
            p.insert("Linear System Iterative Method", elmer_core::Value::Str(method.into()));
            p.insert("Linear System Convergence Tolerance", elmer_core::Value::real(1e-12));
            p.insert("Linear System Max Iterations", elmer_core::Value::Integer(vec![100]));
            let mut x = vec![Complex64::new(0.0, 0.0); 3];
            solve_complex_prec(&p, &a, None, ComplexProduct::BlockView, &b, &mut x, &elmer_core::NullLogger, &elmer_core::SerialComm).unwrap();
            x
        };
        let (x2, xl) = (solve("BiCGStab2"), solve("BiCGStabl"));
        assert_eq!(x2, xl);
        let mut r = [Complex64::new(0.0, 0.0); 3];
        a.apply(&x2, &mut r);
        for (ri, bi) in r.iter().zip(&b) {
            assert!((ri - bi).norm() < 1e-10);
        }
    }

    /// `to_interleaved` is the inverse of `to_complex`, with the diagonal.
    #[test]
    fn interleaved_round_trip() {
        let c = CsrMatrix::<Complex64> {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 3],
            col_idx: vec![0, 1, 1],
            values: vec![Complex64::new(2.0, -3.0), Complex64::new(-1.0, 0.5), Complex64::new(4.0, 1.0)],
            diag: Some(vec![0, 2]),
        };
        let a = to_interleaved(&c);
        assert_eq!(a.row_ptr, vec![0, 4, 8, 10, 12]);
        assert_eq!(a.values[..4], [2.0, 3.0, -1.0, -0.5]);
        assert_eq!(a.values[4..8], [-3.0, 2.0, 0.5, -1.0]);
        assert_eq!(a.diag, Some(vec![0, 5, 8, 11]));
        let back = to_complex(&a).unwrap();
        assert_eq!(back.values, c.values);
        assert_eq!(back.col_idx, c.col_idx);
        assert_eq!(back.diag, c.diag);
    }

    /// `max_i |Ax - b|_i / (|A||x| + |b|)_i` on a 2 x 2 system; a row with
    /// `|A||x| + |b|` below AEPS and no residual counts zero.
    #[test]
    fn componentwise_backward_error_is_the_worst_row() {
        let a = CsrMatrix::<f64> {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 3],
            col_idx: vec![0, 1, 1],
            values: vec![2.0, -1.0, 4.0],
            diag: None,
        };
        let x = [1.0, 1.0];
        // Ax = [1, 4]; b = [1, 3]: rows 0 / (3 + 1) and 1 / (4 + 3).
        let e = componentwise_backward_error(&a, 1, &x, &[1.0, 3.0]);
        assert_eq!(e, 1.0 / 7.0);
        let z = CsrMatrix::<f64> {
            nrows: 1,
            ncols: 1,
            row_ptr: vec![0, 1],
            col_idx: vec![0],
            values: vec![0.0],
            diag: None,
        };
        assert_eq!(componentwise_backward_error(&z, 1, &[1.0], &[0.0]), 0.0);
        assert_eq!(componentwise_backward_error(&z, 1, &[1.0], &[1.0]), 1.0);
    }

    #[test]
    fn normwise_backward_errors() {
        // Row sums of |A|: 3 and 4, so ||A|| = 4.
        let a = CsrMatrix::<f64> {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 3],
            col_idx: vec![0, 1, 1],
            values: vec![2.0, -1.0, 4.0],
            diag: None,
        };
        let x = [1.0, -2.0];
        let b = [1.0, -5.0];
        // The given residual, not b - Ax: 0.5 / (2 + 5).
        assert_eq!(normwise_backward_error(&x, &b, &[0.5, -0.25]), 0.5 / 7.0);
        // Ax = [4, -8]; |Ax - b| = [3, 3]: 3 / (4 * 2 + 5).
        assert_eq!(normwise_backward_error_generalized(&a, 1, &x, &b), 3.0 / 13.0);
        // gfortran's MAXVAL skips a NaN unless all are; then the stop is NaN (diverged).
        assert_eq!(maxval_abs(&[f64::NAN, -3.0]), 3.0);
        assert!(normwise_backward_error(&x, &b, &[f64::NAN, f64::NAN]).is_nan());
    }

    #[test]
    fn backward_error_selection() {
        let a = CsrMatrix::<f64> {
            nrows: 1,
            ncols: 1,
            row_ptr: vec![0, 1],
            col_idx: vec![0],
            values: vec![2.0],
            diag: None,
        };
        let mut p = ParamMap::new();
        assert!(backward_error_stop(&p, &a, 1).is_none());
        p.insert("Linear System Normwise Backward Error", elmer_core::Value::Logical(true));
        // Generalized: |2*1 - 1| / (2 * 1 + 1).
        let f = backward_error_stop(&p, &a, 1).unwrap();
        assert_eq!(f(&[1.0], &[1.0], &[0.0]), 1.0 / 3.0);
        p.insert("Linear System Row Equilibration", elmer_core::Value::Logical(true));
        let f = backward_error_stop(&p, &a, 1).unwrap();
        assert_eq!(f(&[1.0], &[1.0], &[0.0]), 0.0);
        p.insert("Linear System Iterative Method", elmer_core::Value::Str("BiCGStabl".into()));
        assert!(matches!(itermethods(&p), Err(SolverError::Unsupported(_))));
        assert!(complex_backward_error(&p).is_err());
        p.insert("Linear System Componentwise Backward Error", elmer_core::Value::Logical(true));
        // Componentwise first: |2 - 1| / (2 + 1).
        let f = backward_error_stop(&p, &a, 1).unwrap();
        assert_eq!(f(&[1.0], &[1.0], &[0.0]), 1.0 / 3.0);
    }

    /// `No Precondition Recompute` on a matrix without an ILU: the solve
    /// divides by the diagonal, whatever ILU the section names.
    #[test]
    fn no_recompute_without_an_ilu_is_the_diagonal() {
        let mut p = ParamMap::default();
        p.insert("Linear System Solver", elmer_core::Value::Str("Iterative".into()));
        p.insert("Linear System Preconditioning", elmer_core::Value::Str("ILU2".into()));
        p.insert("No Precondition Recompute", elmer_core::Value::Logical(true));
        assert!(keeps_ilu(&p));
        let q = without_ilu(&p);
        assert!(!precond_reuse(&q));
        let a = CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 2, 4], col_idx: vec![0, 1, 0, 1], values: vec![2.0, 1.0, 1.0, 4.0], diag: Some(vec![0, 3]) };
        let mut z = vec![0.0; 2];
        precond(&q, &a).unwrap().apply(&[1.0, 1.0], &mut z);
        assert_eq!(z, vec![0.5, 0.25]);
    }

    /// `Edge Basis`: the complex ILU(n) is that of the identity with the
    /// entries of the extra rows and columns (IterSolve.F90:1136-1200).
    #[test]
    fn complex_edge_basis_ilu_is_the_identity_without_extra_rows() {
        let c = |re: f64, im: f64| Complex64::new(re, im);
        let a = CsrMatrix {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 2, 5, 7],
            col_idx: vec![0, 1, 0, 1, 2, 1, 2],
            values: vec![c(4.0, 1.0), c(1.0, 0.0), c(1.0, 0.0), c(3.0, -1.0), c(0.5, 0.0), c(0.5, 0.0), c(2.0, 0.0)],
            diag: Some(vec![0, 3, 6]),
        };
        let m = elmer_sparse::null_edges_matrix(&a, 0);
        assert_eq!((m.col_idx, m.values), (vec![0, 1, 2], vec![c(1.0, 0.0); 3]));
        let m = elmer_sparse::null_edges_matrix(&a, 1);
        assert_eq!(m.col_idx, vec![0, 1, 2, 1, 2]);
        assert_eq!(m.values, vec![c(1.0, 0.0), c(1.0, 0.0), c(0.5, 0.0), c(0.5, 0.0), c(2.0, 0.0)]);
        let mut p = ParamMap::new();
        p.insert("Linear System Preconditioning", elmer_core::Value::Str("ILU".into()));
        p.insert("Edge Basis", elmer_core::Value::Logical(true));
        let m = complex_precond(&p, &a, &elmer_core::NullLogger).unwrap();
        let r = [c(1.0, 2.0), c(-3.0, 0.5), c(0.25, 1.0)];
        let mut z = r;
        m.apply(&r, &mut z);
        assert_eq!(z, r);
    }
}
