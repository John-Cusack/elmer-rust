//! `Linear System Preconditioning = Multigrid` with `MG Method = p` for a
//! complex system in a partitioned run: `MultigridPrec` (MGPrec.F90:28-95)
//! over `PMGSolve` and `PMGSweep` (Multigrid.F90:901-1470) with the
//! parallel branches of `MGSmooth` (Smoothers.F90:51-438).
//!
//! The levels are built from each rank's local matrix (`GlobalMatrix %
//! EMatrix`, the scaled matrix whose shared rows hold this rank's part only)
//! as in serial ([`elmer_solver::pmg`]). Two kinds of vectors run through
//! the cycle, as in Elmer:
//!
//! * the local ones (`x`, `b`, `r` of `PMGSolve`, every local row), which
//!   the residual is injected from, the correction added to, and the
//!   internal Gauss-Seidel sweeps over;
//! * the owned ones of the split matrix (`TmpXVec`, `InsideMatrix % RHS`,
//!   `TmpRVec`: `Mx`, `Mb`, `Mr`), which the complex Jacobi sweeps and the
//!   residual's product work on.
//!
//! `ParallelUpdateSolve` copies the owned rows of the local vectors into
//! the owned ones; `ParallelUpdateResult` copies them back and gives every
//! copy of a shared row its owner's value.
//!
//! The lowest level is `DirectSolver` on the rank's own coarse matrix: each
//! rank factors and solves its part alone, from a right-hand side that is
//! zero on the rows it does not own (`MultigridPrec` sets only the owned
//! ones, and the residual of every level keeps it so).
//!
//! Only two levels are ported (the levels between would need their own
//! split matrices, `ParallelInitMatrix` of `Matrix2`, Multigrid.F90:
//! 1251-1272), with the complex smoothers `cjacobi` and `cjacobi+isgs`.

use std::sync::Mutex;

use elmer_core::{CsrMatrix, DirectSolver, ParamMap, Params, Preconditioner, NO_DOF};
use elmer_dist::{DistCsr, DofLayout, Exchange};
use elmer_solver::elmer_eigen::Complex64 as C;
use elmer_solver::linsys::to_complex;
use elmer_solver::pmg;
use elmer_solver::SolverError;

use crate::complex::ComplexSplit;

const CALLER: &str = "PMGSolve";

/// The p-multigrid preconditioner of one rank: the top level's split
/// matrix, its local matrix and the factored lowest level.
pub(crate) struct ParPmg<'a> {
    ex: &'a dyn Exchange,
    layout: &'a DofLayout,
    /// The split matrix for `MGmv`'s real product (`SParMatrixVectorVals`).
    real: &'a DistCsr,
    /// Its complex view for `ComplexJacobi`'s `MGCmv` (`SParCMatrixVector`).
    split: &'a ComplexSplit,
    /// `CMPLX(Values(k), -Values(k+1))` at `M % Diag(2j-1)` of the owned-rows
    /// matrix `M`.
    m_diag: Vec<C>,
    /// The local matrix in complex form, its diagonal and the complex rows
    /// `InternalComplexSGS` skips (`GInterface`).
    local: CsrMatrix<C>,
    local_diag: Vec<C>,
    skip: Vec<bool>,
    /// `Matrix2 % Eperm`: the coarse row of each local row.
    eperm: Vec<u32>,
    n2: usize,
    lowest: Mutex<Box<dyn DirectSolver<f64> + Send>>,
    s: pmg::Settings,
}

/// The preconditioner of the scaled local matrix `a` split into `real` (and
/// `split`, its complex view), with `degree` the p-multigrid degree and
/// `ginterface` the `GInterface` of each local row. Collective: a rank that
/// cannot build it fails them all.
#[allow(clippy::too_many_arguments)]
pub(crate) fn build<'a>(
    p: &ParamMap,
    ex: &'a dyn Exchange,
    layout: &'a DofLayout,
    real: &'a DistCsr,
    split: &'a ComplexSplit,
    a: &CsrMatrix<f64>,
    degree: &[u32],
    ginterface: &[bool],
) -> Result<ParPmg<'a>, SolverError> {
    let local = build_local(p, split, a, degree, ginterface);
    let mut flag = [if local.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut flag);
    match local {
        Err(e) => Err(e),
        Ok(_) if flag[0] != 0.0 => Err(SolverError::fatal(CALLER, "the p-multigrid levels failed on another rank")),
        Ok((s, m_diag, local, local_diag, skip, eperm, n2, lowest)) => {
            Ok(ParPmg { ex, layout, real, split, m_diag, local, local_diag, skip, eperm, n2, lowest: Mutex::new(lowest), s })
        }
    }
}

type Local = (pmg::Settings, Vec<C>, CsrMatrix<C>, Vec<C>, Vec<bool>, Vec<u32>, usize, Box<dyn DirectSolver<f64> + Send>);

/// This rank's part of [`build`].
fn build_local(p: &ParamMap, split: &ComplexSplit, a: &CsrMatrix<f64>, degree: &[u32], ginterface: &[bool]) -> Result<Local, SolverError> {
    let s = pmg::settings(p)?;
    if s.total != 2 {
        return Err(SolverError::Unsupported(format!(
            "p-multigrid in parallel with MG Levels = {} (only two levels: the levels between need their own split matrices, ParallelInitMatrix of Matrix2)",
            s.total
        )));
    }
    // Multigrid.F90:968-975: without `MG Lowest Linear Solver` a parallel
    // run solves the lowest level with ParallelIter.
    if p.get("mg lowest linear solver").is_none() {
        return Err(SolverError::Unsupported("p-multigrid in parallel without MG Lowest Linear Solver = direct (the default there is ParallelIter)".into()));
    }
    match s.smoother() {
        "cjacobi" | "cjacobi+isgs" => {}
        // Smoothers.F90:203-206.
        "icsgs" => {
            return Err(SolverError::fatal(
                "MGSmooth",
                "Smoother \"icsgs\" only smooths the rows owned by the partition, use \"cjacobi+isgs\" in parallel",
            ))
        }
        m => return Err(SolverError::Unsupported(format!("p-multigrid smoother {m} of a complex system in parallel"))),
    }
    let n = a.nrows;
    if degree.len() != n || ginterface.len() != n {
        return Err(SolverError::fatal(CALLER, format!("{} degrees and {} interface flags for {n} rows", degree.len(), ginterface.len())));
    }
    // Multigrid.F90:1148-1240: the coarse rows and the local values on them.
    let (eperm, coarse) = pmg::coarse_level(a, degree, s.pat[0]);
    // Multigrid.F90:961-1036: `DirectSolver` in the `mglowest:` namespace.
    let mut lowest = elmer_solver::linsys::direct_solver(&pmg::lowest_params(p))?;
    lowest.factor(&coarse)?;
    let m_diag = pmg::complex_diag(split.inside())?;
    let local = to_complex(a)?;
    let local_diag = pmg::complex_diag(&local)?;
    // InternalComplexSGS tests `GInterface(i)` at the first real row of each
    // complex row.
    let skip = (0..local.nrows).map(|l| ginterface[2 * l]).collect();
    Ok((s, m_diag, local, local_diag, skip, eperm, coarse.nrows, lowest))
}

impl ParPmg<'_> {
    /// `ParallelNorm( n, x )`: the local sum of squares in order, summed over
    /// the ranks (`SParNorm`).
    fn norm(&self, x: &[f64]) -> f64 {
        let mut s = [x.iter().fold(0.0, |s, v| s + v * v)];
        self.ex.sum_f64(&mut s);
        s[0].sqrt()
    }

    /// `PMGSolve` at the top level from the local `x` and `b` (`b` zero off
    /// the owned rows). Returns `TmpXVec`, the owned rows of the result.
    fn solve(&self, x: &mut [f64], b: &[f64]) -> Result<Vec<C>, SolverError> {
        let n = x.len();
        // ParallelInitSolve: `TmpXVec` from the owned rows of x, and the
        // owned right-hand side (ExchangeRHSIf of a b that is zero off the
        // owned rows). The residual PMGSolve computes next is overwritten by
        // the first smoothing before anything reads it.
        let mb = pmg::pairs(&self.layout.gather_owned(b));
        let mut mx = pmg::pairs(&self.layout.gather_owned(x));
        let mut rhs_norm = self.norm(b);
        if rhs_norm < f64::MIN_POSITIVE.sqrt() {
            rhs_norm = 1.0;
        }
        let (max_iter, tol) = self.s.iterations(true);
        let mut r = vec![0.0; n];
        for _ in 0..max_iter {
            let rnorm = self.sweep(x, b, &mut r, &mut mx, &mb)?;
            if rnorm.is_nan() || rnorm > 1.0e50 {
                return Err(SolverError::fatal(CALLER, "We seem to have diverged"));
            }
            if rnorm / rhs_norm < tol {
                break;
            }
        }
        // ParallelUpdateResult then gives the copies of shared rows their
        // owners' values; MultigridPrec reads the owned rows only.
        Ok(mx)
    }

    /// `PMGSweep`: pre-smooth, inject the residual into the coarse level,
    /// solve there from zero, add the correction to every local row,
    /// post-smooth.
    fn sweep(&self, x: &mut [f64], b: &[f64], r: &mut [f64], mx: &mut Vec<C>, mb: &[C]) -> Result<f64, SolverError> {
        self.smooth(true, x, b, r, mx, mb)?;
        let mut x2 = vec![0.0; self.n2];
        for (i, &j) in self.eperm.iter().enumerate() {
            if j != NO_DOF {
                x2[j as usize] = r[i];
            }
        }
        self.lowest.lock().unwrap_or_else(std::sync::PoisonError::into_inner).solve_in_place(&mut x2)?;
        for (i, &j) in self.eperm.iter().enumerate() {
            if j != NO_DOF {
                x[i] += x2[j as usize];
            }
        }
        self.smooth(false, x, b, r, mx, mb)
    }

    /// `MGSmooth` in parallel with a complex smoother; the residual `b - A x`
    /// is left in `r` (zero off the owned rows, as `b` is) and the norm of
    /// its owned rows returned.
    fn smooth(&self, pre: bool, x: &mut [f64], b: &[f64], r: &mut [f64], mx: &mut Vec<C>, mb: &[C]) -> Result<f64, SolverError> {
        let (ex, layout) = (self.ex, self.layout);
        // ParallelUpdateSolve( A,x,r ). `TmpRVec` is written by the first
        // product of ComplexJacobi before it is read.
        *mx = pmg::pairs(&layout.gather_owned(x));
        let mut mr = vec![C::new(0.0, 0.0); mx.len()];
        let (rounds, w) = self.s.rounds(self.s.total, pre);
        if rounds > 0 {
            let mut product = |u: &[C], v: &mut [C]| self.split.matvec(ex, u, v);
            pmg::complex_jacobi_rounds(&self.m_diag, &mut product, mx, mb, &mut mr, w, rounds);
            if self.s.smoother() == "cjacobi+isgs" {
                // Smoothers.F90:352-366. ParallelUpdateResult( A,x,r ): x
                // from `TmpXVec` on every copy. Of r only the rows the
                // Gauss-Seidel below writes are read again.
                let mut xr = vec![0.0; 2 * mx.len()];
                pmg::unpair(mx, &mut xr);
                layout.owned_to_local(ex, &xr, x);
                let mut xc = pmg::pairs(x);
                let bc = pmg::pairs(b);
                let mut rc = pmg::pairs(r);
                pmg::internal_complex_sgs_rounds(&self.local, &self.local_diag, Some(&self.skip), &mut xc, &bc, &mut rc, w, rounds);
                pmg::unpair(&xc, x);
                pmg::unpair(&rc, r);
                // ParallelUpdateSolve( A,x,r ).
                *mx = pmg::pairs(&layout.gather_owned(x));
                pmg::complex_jacobi_rounds(&self.m_diag, &mut product, mx, mb, &mut mr, w, rounds);
            }
        }
        // Smoothers.F90:427-435: MGmv( A,x,r,.TRUE. ) is the real product of
        // the split matrix on `TmpXVec`, written back to the owned rows of x
        // and r (SParUpdateResult) with r zero elsewhere (ZeroNotOwned);
        // then r = b - r and Mr = Mb - Mr.
        let mut xr = vec![0.0; 2 * mx.len()];
        pmg::unpair(mx, &mut xr);
        let mut ax = vec![0.0; xr.len()];
        self.real.matvec(ex, &xr, &mut ax);
        r.fill(0.0);
        for (j, &i) in layout.owned().iter().enumerate() {
            x[i as usize] = xr[j];
            r[i as usize] = ax[j];
        }
        for (ri, bi) in r.iter_mut().zip(b) {
            *ri = bi - *ri;
        }
        let mut mbr = vec![0.0; ax.len()];
        pmg::unpair(mb, &mut mbr);
        for (a, bi) in ax.iter_mut().zip(&mbr) {
            *a = bi - *a;
        }
        Ok(self.norm(&ax))
    }
}

impl Preconditioner<C> for ParPmg<'_> {
    /// `MultigridPrec` in parallel: the owned rows of `r` into a local
    /// right-hand side zero elsewhere, the cycle from `x = b`, and the owned
    /// rows of the result.
    fn apply(&self, r: &[C], z: &mut [C]) {
        let mut v = vec![0.0; 2 * r.len()];
        pmg::unpair(r, &mut v);
        let mut b = vec![0.0; self.layout.n_local()];
        for (j, &i) in self.layout.owned().iter().enumerate() {
            b[i as usize] = v[j];
        }
        let mut x = b.clone();
        match self.solve(&mut x, &b) {
            Ok(mx) => z.copy_from_slice(&mx),
            Err(e) => panic!("MultigridPrec: {e}"),
        }
    }
}
