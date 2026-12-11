//! The solve of one diagonal block: `SolveLinearSystem` (SolveCore.F90:1186)
//! as `BlockMatrixPrec` calls it, under the `block NN:` namespace.

use elmer_core::{
    normalize_key, Communicator, CsrMatrix, DirectSolver, IdentityPrecond, IterativeSolver, LinalgError, Logger,
    ParamMap, Params, Preconditioner, SolveStatus,
};
use elmer_direct::{kind_for_method, BandCholesky, BandLu, DirectKind, FaerCholesky, FaerLu};
use elmer_itermethods::{BiCgStabL, Gcr, Idrs, IterMethodsConfig, Jacobi, Richardson, Sgs};
use elmer_krylov::{Huti, HutiConfig};
use elmer_sparse::{CsrOp, Ilu};

use crate::BlockError;

/// What one inner solve did.
#[derive(Clone, Debug, PartialEq)]
pub struct InnerStats {
    /// Iterations of an iterative method; 0 for a direct solve or a zero
    /// right-hand side.
    pub iterations: usize,
    /// The last monitored residual (0 when not iterated).
    pub residual: f64,
}

/// Solves `A x = b` for one diagonal block. `params` is the solver section
/// as seen under the block's namespaces; `x` holds the initial guess. An
/// implementation may keep factorizations and preconditioners per block
/// where `Linear System Refactorize` in `params` lets it.
pub trait InnerSolver: Send {
    fn solve(
        &mut self,
        block: usize,
        params: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError>;

    /// [`solve`](Self::solve) on the block's own matrix and right-hand side,
    /// which the solve may leave changed as `SolveLinearSystem` leaves them:
    /// scaled in place (MatrixScaling.F90:255, `a*(d_i*d_j)`) and scaled
    /// back in place (:737, `a/(d_i*d_j)`), which moves some entries by an
    /// ulp. Those values stay: the next sweep scales them again and the
    /// outer iteration's `BlockMatrixVectorProd` (BlockSolve.F90:2979)
    /// multiplies with them. By default the solve of copies.
    fn solve_in_place(
        &mut self,
        block: usize,
        params: &ParamMap,
        a: &mut CsrMatrix<f64>,
        b: &mut [f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        self.solve(block, params, a, b, x)
    }
}

/// `Linear System Solver = Multigrid` for a block (`MultiGridSolve`,
/// SolveCore.F90:1656), which the caller provides: the multigrids live with
/// the solver. Called on the (scaled) block system; a hierarchy it builds
/// belongs to the block's matrix (`Matrix1 % Parent`) and may be kept for
/// the block's later solves.
pub trait InnerMultigrid: Send {
    fn solve(
        &mut self,
        block: usize,
        params: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
        log: &dyn Logger,
    ) -> Result<InnerStats, BlockError>;
}

/// The serial `SolveLinearSystem` path for a block: `Linear System Skip
/// Scaling` / `Linear System Scaling` (default on) around the solve, the zero
/// right-hand side shortcut, `Linear System Solver = Iterative` with the
/// IterSolve methods and the `diagonal`, `ilu[n]` and `ilut`
/// preconditioners, or `Direct` with the DirectSolve methods. A block's
/// factorization or preconditioner is rebuilt when its matrix differs from
/// the one it was built from, unless `Linear System Refactorize = False`
/// keeps it (IterSolve.F90:1114-1118, DirectSolve.F90:441-450): the
/// `diagonal` preconditioner and the banded solvers always use the current
/// matrix. Rebuilding from the same values gives the same numbers, so an
/// unchanged matrix keeps its factorization either way.
pub struct ElmerInner<'a> {
    log: &'a dyn Logger,
    comm: &'a dyn Communicator,
    /// `Global Abort Not Converged` (Simulation, default true).
    global_abort: bool,
    cache: Vec<Option<Cached>>,
    /// Per block, the `A % ndeg` of the matrix it solves (`Block Solvers`:
    /// the slave solver's own matrix); empty for the general product.
    ndeg: Vec<usize>,
    /// `Linear System Solver = Multigrid`; refused without it.
    multigrid: Option<Box<dyn InnerMultigrid + 'a>>,
}

/// A block's preconditioner or factorization and the matrix values it was
/// built from.
struct Cached {
    kind: CachedKind,
    values: Vec<f64>,
}

enum CachedKind {
    Precond(Box<dyn Preconditioner<f64> + Send>),
    Direct(Box<dyn DirectSolver<f64> + Send>),
}

/// The block solve's matrix: a matrix the scaling works on a copy of, or
/// the block's own matrix, scaled and scaled back in place.
enum BlockMatrix<'m> {
    Shared(&'m CsrMatrix<f64>),
    InPlace(&'m mut CsrMatrix<f64>),
}

impl<'a> ElmerInner<'a> {
    pub fn new(log: &'a dyn Logger, comm: &'a dyn Communicator, global_abort: bool) -> Self {
        ElmerInner {
            log,
            comm,
            global_abort,
            cache: Vec::new(),
            ndeg: Vec::new(),
            multigrid: None,
        }
    }

    /// The solve of the blocks whose `Linear System Solver` is `multigrid`.
    pub fn with_multigrid(mut self, multigrid: Box<dyn InnerMultigrid + 'a>) -> Self {
        self.multigrid = Some(multigrid);
        self
    }

    /// The `A % ndeg` of each block's matrix, which picks the order of the
    /// Krylov product's sums (`CRS_MatrixVectorMultiply`,
    /// [`crate::split::crs_matvec`]).
    pub fn with_ndeg(mut self, ndeg: Vec<usize>) -> Self {
        self.ndeg = ndeg;
        self
    }

    /// The cached preconditioner or factorization of `block` if it may
    /// serve `a`: built from the same values, or kept by `Linear System
    /// Refactorize = False` where the method reads it (`keepable`).
    fn reusable(&self, block: usize, p: &ParamMap, a: &CsrMatrix<f64>, keepable: bool) -> Option<&CachedKind> {
        let refactorize = p.logical("linear system refactorize").unwrap_or(true);
        match &self.cache[block] {
            Some(c) if (keepable && !refactorize) || c.values == a.values => self.cache[block].as_ref().map(|c| &c.kind),
            _ => None,
        }
    }

    fn solve_scaled(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        let kind = p.string("linear system solver").map(normalize_key).ok_or_else(|| {
            BlockError::fatal(
                "SolveLinearSystem",
                "Give \"Linear System Solver\", e.g. \"iterative\" or \"direct\"",
            )
        })?;
        if self.cache.len() <= block {
            self.cache.resize_with(block + 1, || None);
        }
        match kind.as_str() {
            "iterative" => {
                // IterSolve.F90:1108: `No Precondition Recompute` skips the
                // factorization; an ILU that was never built then leaves
                // CRS_LUSolve dividing by the diagonal (CRSMatrix.F90:5372).
                // Otherwise the ILU is rebuilt unless `Linear System
                // Refactorize = False` keeps one (:1114-1118); the
                // `diagonal` preconditioner reads the matrix at each
                // application (CRS_DiagPrecondition, CRSMatrix.F90:2878).
                let no_recompute = p.logical("no precondition recompute") == Some(true);
                let cached = if no_recompute {
                    self.cache[block].as_ref().map(|c| &c.kind)
                } else {
                    self.reusable(block, p, a, is_ilu(p))
                };
                let fallback;
                let built;
                let m: &dyn Preconditioner<f64> = match cached {
                    Some(CachedKind::Precond(m)) => &**m,
                    Some(CachedKind::Direct(_)) => {
                        return Err(BlockError::fatal("SolveLinearSystem", "block changed its solver kind"))
                    }
                    None if no_recompute && is_ilu(p) => {
                        fallback = DiagonalFallback(a);
                        &fallback
                    }
                    None => {
                        self.cache[block] = Some(Cached {
                            kind: CachedKind::Precond(precond(p, a, self.log)?),
                            values: a.values.clone(),
                        });
                        built = self.cache[block].as_ref().map(|c| &c.kind);
                        let Some(CachedKind::Precond(m)) = built else { unreachable!() };
                        &**m
                    }
                };
                let mut solver = iterative(p, Some(a))?;
                let ndeg = self.ndeg.get(block).copied().unwrap_or(1);
                let stats = if ndeg > 1 {
                    let op = ElmerOp { a, ndeg: crate::split::product_ndeg(a, ndeg) };
                    solver.solve(&op, m, b, x, self.comm)?
                } else {
                    solver.solve(&CsrOp(a), m, b, x, self.comm)?
                };
                check_converged(p, &stats.status, self.global_abort)?;
                Ok(InnerStats {
                    iterations: stats.iterations,
                    residual: stats.residual,
                })
            }
            "direct" => {
                // DirectSolve.F90:441-450: UMFPACK and the other sparse
                // solvers factorize unless `Linear System Refactorize =
                // False` keeps a factorization; BandSolver (:188) always
                // factors the current matrix.
                let method = normalize_key(p.string("linear system direct method").unwrap_or("banded"));
                let keepable = !matches!(method.as_str(), "banded" | "symmetric banded");
                if self.reusable(block, p, a, keepable).is_none() {
                    let mut d = direct(p)?;
                    d.factor(a)?;
                    self.cache[block] = Some(Cached {
                        kind: CachedKind::Direct(d),
                        values: a.values.clone(),
                    });
                }
                let Some(Cached { kind: CachedKind::Direct(d), .. }) = &self.cache[block] else {
                    return Err(BlockError::fatal("SolveLinearSystem", "block changed its solver kind"));
                };
                let mut y = b.to_vec();
                d.solve_in_place(&mut y)?;
                x.copy_from_slice(&y);
                Ok(InnerStats {
                    iterations: 0,
                    residual: 0.0,
                })
            }
            "block" => Err(BlockError::Unsupported("nested block linear systems".into())),
            "multigrid" if self.multigrid.is_some() => {
                let log = self.log;
                self.multigrid.as_mut().expect("checked").solve(block, p, a, b, x, log)
            }
            other => Err(BlockError::Unsupported(format!(
                "block {}: Linear System Solver = {other}",
                11 * (block + 1)
            ))),
        }
    }

    /// `SolveLinearSystem` for one block (SolveCore.F90:1186).
    fn solve_block(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: BlockMatrix<'_>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        if p.logical("linear system skip complex") != Some(true) && p.logical("linear system complex") == Some(true) {
            return Err(BlockError::Unsupported("complex blocks (Linear System Complex)".into()));
        }
        for k in [
            "linear system normalize guess",
            "nonlinear system acceleration",
            "linear system skip mask",
            "linear system use hypre",
            "linear system use rocalution",
        ] {
            if p.logical(k) == Some(true) {
                return Err(BlockError::Unsupported(format!("block solve option {k}")));
            }
        }
        // SolveCore.F90:1263-1268.
        let scale =
            p.logical("linear system skip scaling") != Some(true) && p.logical("linear system scaling").unwrap_or(true);
        // SolveCore.F90:1502-1520: b = 0 has only the trivial solution.
        let bnorm = b.iter().map(|v| v * v).sum::<f64>().sqrt();
        if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
            self.log.info("SolveLinearSystem", "Solution trivially zero!", 5);
            x.fill(0.0);
            return Ok(InnerStats {
                iterations: 0,
                residual: 0.0,
            });
        }
        if p.logical("linear system nullify guess") == Some(true) {
            x.fill(0.0);
        }
        if !scale {
            let a = match &a {
                BlockMatrix::Shared(a) => a,
                BlockMatrix::InPlace(a) => &**a,
            };
            return self.solve_scaled(block, p, a, b, x);
        }
        // ScaleLinearSystem / BackScaleLinearSystem (SolveCore.F90:1540,
        // :1714): the block's own matrix is scaled and scaled back in place
        // (MatrixScaling.F90:255, :737), which leaves some entries an ulp
        // off ([`InnerSolver::solve_in_place`]); any other matrix and the caller's
        // right-hand side are scaled on copies.
        let method = if p.logical("linear system row equilibration") == Some(true) {
            elmer_sparse::ScalingMethod::RowEquilibration
        } else {
            elmer_sparse::ScalingMethod::from_keyword(p.string("linear system scaling method").unwrap_or("diagonal"))?
        };
        let opts = elmer_sparse::ScaleOptions {
            method,
            apply: true,
            rhs_scaling: bnorm != 0.0,
        };
        let mut copy;
        let sa: &mut CsrMatrix<f64> = match a {
            BlockMatrix::Shared(a) => {
                copy = a.clone();
                &mut copy
            }
            BlockMatrix::InPlace(a) => a,
        };
        let mut sb = b.to_vec();
        let scaling = elmer_sparse::scale_system(sa, Some(&mut sb[..]), Some(&mut *x), &opts);
        let r = self.solve_scaled(block, p, sa, &sb, x);
        scaling.unscale(sa, Some(&mut sb[..]), Some(&mut *x));
        r
    }
}

impl InnerSolver for ElmerInner<'_> {
    fn solve(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        self.solve_block(block, p, BlockMatrix::Shared(a), b, x)
    }

    fn solve_in_place(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &mut CsrMatrix<f64>,
        b: &mut [f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        self.solve_block(block, p, BlockMatrix::InPlace(a), b, x)
    }
}

/// IterSolve.F90:1640-1660: a solve that hit its iteration limit is a
/// numerical error unless `Linear System Abort Not Converged = False`, and
/// fatal only under `Global Abort Not Converged` (default true). A solve
/// over the divergence limit heeds the second keyword alone.
pub(crate) fn check_converged(p: &dyn Params, status: &SolveStatus, global_abort: bool) -> Result<(), BlockError> {
    if *status == SolveStatus::MaxIterations
        && p.logical("linear system abort not converged").unwrap_or(true)
        && global_abort
    {
        return Err(BlockError::Numerical {
            caller: "IterSolve".into(),
            msg: "Too many iterations were needed.".into(),
        });
    }
    if *status == SolveStatus::Diverged && global_abort {
        return Err(BlockError::Numerical {
            caller: "IterSolve".into(),
            msg: "System diverged over maximum tolerance.".into(),
        });
    }
    Ok(())
}

/// IterSolve's method dispatch (IterSolve.F90:724-780): the
/// IterativeMethods.F90 names go to `elmer-itermethods`, every other name to
/// the HUTI methods of `elmer-krylov` (an unknown one to BiCGStab).
/// `a` is the matrix the stationary methods read; without it they are refused.
pub(crate) fn iterative(
    p: &ParamMap,
    a: Option<&CsrMatrix<f64>>,
) -> Result<Box<dyn IterativeSolver<f64> + Send>, BlockError> {
    let m = p
        .string("linear system iterative method")
        .map(normalize_key)
        .unwrap_or_else(|| "bicgstab".into());
    Ok(match m.as_str() {
        "bicgstabl" | "gcr" | "idrs" => {
            if m != "bicgstabl" {
                refuse_backward_error(p, &m)?;
            }
            let cfg = IterMethodsConfig::from_params(p)?;
            match m.as_str() {
                "bicgstabl" => Box::new(BiCgStabL::<f64>::new(&cfg)),
                "gcr" => Box::new(Gcr::<f64>::new(&cfg)),
                _ => Box::new(Idrs::<f64>::new(&cfg)),
            }
        }
        "jacobi" | "richardson" | "sgs" => {
            let a =
                a.ok_or_else(|| BlockError::Unsupported(format!("outer iterative method {m} of a block system")))?;
            let cfg = IterMethodsConfig::from_params(p)?;
            match m.as_str() {
                "jacobi" => Box::new(Jacobi::new(&cfg, a)?),
                "richardson" => Box::new(Richardson::new(&cfg, a)),
                _ => Box::new(OwnedSgs { cfg, a: a.clone() }),
            }
        }
        _ => Box::new(Huti::<f64>::new(HutiConfig::from_params(p)?)),
    })
}

/// IterSolve.F90:889-923: a backward error as GCR's and IDR(s)'s stop
/// criterion (IterativeMethods.F90:1315, 1643) is not ported for block
/// systems, where it would be silently replaced by `||r|| / ||b||`.
/// `RealBiCGStabl` never calls `stopcfun`, and the HUTI configuration
/// refuses these keywords itself.
fn refuse_backward_error(p: &ParamMap, method: &str) -> Result<(), BlockError> {
    for (key, name) in [
        ("linear system componentwise backward error", "Componentwise"),
        ("linear system normwise backward error", "Normwise"),
    ] {
        if p.logical(key) == Some(true) {
            return Err(BlockError::Unsupported(format!(
                "Linear System {name} Backward Error with {method} in a block linear system"
            )));
        }
    }
    Ok(())
}

/// [`Sgs`] borrows its matrix; this keeps a copy for the solve.
struct OwnedSgs {
    cfg: IterMethodsConfig,
    a: CsrMatrix<f64>,
}

impl IterativeSolver<f64> for OwnedSgs {
    fn solve(
        &mut self,
        a: &dyn elmer_core::LinearOperator<f64>,
        m: &dyn Preconditioner<f64>,
        b: &[f64],
        x: &mut [f64],
        comm: &dyn Communicator,
    ) -> Result<elmer_core::SolveStats, LinalgError> {
        Sgs::new(&self.cfg, &self.a).solve(a, m, b, x, comm)
    }
}

/// IterSolve.F90:1050-1100 for the CRS preconditioners: `none`, `diagonal`,
/// `ilut` (`Linear System ILUT Tolerance`), `ilu[n]` (`Linear System ILU
/// Order` first, else the digit in the name, out of 0..9 -> 0) and incomplete
/// Cholesky with `Linear System Symmetric ILU`. An unknown name is warned
/// about and treated as `none`.
fn precond(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    log: &dyn Logger,
) -> Result<Box<dyn Preconditioner<f64> + Send>, BlockError> {
    if p.real("linear system ilu factor").is_some_and(|f| f > f64::EPSILON) {
        return Err(BlockError::Unsupported("Linear System ILU Factor".into()));
    }
    let name = normalize_key(p.string("linear system preconditioning").unwrap_or("none"));
    if name == "none" {
        return Ok(Box::new(IdentityPrecond));
    }
    if name == "diagonal" {
        return Ok(Box::new(Ilu::diagonal(a)));
    }
    if name == "ilut" {
        let tol = p.real("linear system ilut tolerance").unwrap_or(0.0);
        return Ok(Box::new(Ilu::ilut(a, tol)?));
    }
    if name.starts_with("ilu") {
        let mut level = match p.integer("linear system ilu order") {
            Some(k) => k,
            None => name.as_bytes().get(3).map_or(-1, |&c| i32::from(c) - i32::from(b'0')),
        };
        if !(0..=9).contains(&level) {
            level = 0;
        }
        if p.logical("linear system symmetric ilu") == Some(true) {
            let retry = if p.logical("linear system cholesky retry") == Some(true) {
                Some(p.real("linear system cholesky factor").ok_or_else(|| {
                    BlockError::Unsupported("Linear System Cholesky Retry without Linear System Cholesky Factor".into())
                })?)
            } else {
                None
            };
            return Ok(Box::new(Ilu::ic_n(a, level as usize, retry)?));
        }
        return Ok(Box::new(Ilu::ilu_n(a, level as usize)?));
    }
    if [
        "bilu",
        "multigrid",
        "vanka",
        "auxiliary space solver",
        "slave",
        "circuit",
    ]
    .iter()
    .any(|k| name.starts_with(k))
    {
        return Err(BlockError::Unsupported(format!("block preconditioner {name}")));
    }
    log.warn(
        "IterSolve",
        &format!("Unknown preconditioner type: {name}, feature disabled."),
    );
    Ok(Box::new(IdentityPrecond))
}

/// The preconditioner names CRS_LUPrecondition serves.
fn is_ilu(p: &ParamMap) -> bool {
    normalize_key(p.string("linear system preconditioning").unwrap_or("none")).starts_with("ilu")
}

/// A block's matrix with Elmer's product for its `ndeg`
/// ([`crate::split::crs_matvec`]).
struct ElmerOp<'a> {
    a: &'a CsrMatrix<f64>,
    /// Checked by `product_ndeg`.
    ndeg: usize,
}

impl elmer_core::LinearOperator<f64> for ElmerOp<'_> {
    fn nrows(&self) -> usize {
        self.a.nrows
    }

    fn ncols(&self) -> usize {
        self.a.ncols
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        crate::split::crs_matvec_checked(self.a, self.ndeg, x, y);
    }

    fn apply_transpose(&self, x: &[f64], y: &mut [f64]) -> Result<(), LinalgError> {
        elmer_core::LinearOperator::apply_transpose(&CsrOp(self.a), x, y)
    }
}

/// CRS_LUSolve without factors: `b(i) / A(i,i)` where the diagonal is nonzero.
struct DiagonalFallback<'a>(&'a CsrMatrix<f64>);

impl Preconditioner<f64> for DiagonalFallback<'_> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        let a = self.0;
        for i in 0..a.nrows {
            let d = (a.row_ptr[i]..a.row_ptr[i + 1])
                .find(|&k| a.col_idx[k] as usize == i)
                .map_or(0.0, |k| a.values[k]);
            z[i] = if d != 0.0 { r[i] / d } else { r[i] };
        }
    }
}

/// `Linear System Direct Method`, default `banded` (DirectSolve.F90);
/// `umfpack` / `big umfpack` run the UMFPACK 4.4 port.
fn direct(p: &ParamMap) -> Result<Box<dyn DirectSolver<f64> + Send>, BlockError> {
    let method = p.string("linear system direct method").unwrap_or("banded");
    if elmer_umfpack::is_umfpack_method(method) {
        return Ok(Box::new(elmer_umfpack::UmfpackLu::new(|| Box::new(FaerLu::<f64>::new()))));
    }
    Ok(
        match kind_for_method(method)? {
            DirectKind::BandLu => Box::new(BandLu::<f64>::new()),
            DirectKind::BandCholesky => Box::new(BandCholesky::<f64>::new()),
            DirectKind::SparseLu => Box::new(FaerLu::<f64>::new()),
            DirectKind::SparseCholesky => Box::new(FaerCholesky::<f64>::new()),
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Value;

    /// A backward-error stop criterion is refused by name where the method
    /// would use it, and ignored where the Fortran ignores it.
    #[test]
    fn backward_error_is_refused_for_gcr_and_idrs() {
        for key in ["Linear System Normwise Backward Error", "Linear System Componentwise Backward Error"] {
            for (method, refused) in [("gcr", true), ("idrs", true), ("bicgstabl", false)] {
                let mut p = ParamMap::new();
                p.insert("Linear System Iterative Method", Value::Str(method.into()));
                p.insert("Linear System Convergence Tolerance", Value::Real { rows: 1, cols: 1, data: vec![1e-8] });
                p.insert("Linear System Max Iterations", Value::Integer(vec![10]));
                p.insert(key, Value::Logical(false));
                assert!(iterative(&p, None).is_ok(), "{method} {key} = False");
                p.insert(key, Value::Logical(true));
                assert_eq!(matches!(iterative(&p, None), Err(BlockError::Unsupported(_))), refused, "{method} {key}");
            }
        }
    }
}
