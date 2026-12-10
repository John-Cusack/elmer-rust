//! One parallel iterative solve as `SolveLinearSystem` runs it with
//! `Linear System Solver = Iterative`: zero-rhs shortcut, diagonal scaling
//! (`ScaleLinearSystem`, MatrixScaling.F90), the split matrix, a block-local
//! preconditioner on the inside matrix and HUTI on owned dofs
//! (`SolveHutiter`, SParIterSolver.F90:2511), then back-scaling and the ghost
//! update (`ExchangeResult`).

use elmer_core::{
    CsrMatrix, IdentityPrecond, IterativeSolver, LinalgError, Params, Preconditioner, SolveStats,
    SolveStatus,
};
use elmer_krylov::{Huti, HutiConfig, OutputSink};
use elmer_sparse::Ilu;

use crate::exchange::Exchange;
use crate::layout::DofLayout;
use crate::matrix::DistCsr;
use crate::{agree, DistError};

/// `Linear System Preconditioning`, applied to each rank's inside matrix only
/// (block Jacobi across ranks), as the parallel IterSolve does.
#[derive(Clone, Debug, PartialEq)]
pub enum DistPrecond {
    None,
    Diagonal,
    /// ILU(n), `n` in 0..=9.
    Ilu(usize),
    /// ILUT with `Linear System ILUT Tolerance`.
    Ilut(f64),
}

/// What one distributed solve reads from the solver section.
#[derive(Clone, Debug)]
pub struct DistSolveOptions {
    pub huti: HutiConfig,
    pub precond: DistPrecond,
    /// `Linear System Scaling` with the `diagonal` method (default on).
    pub scaling: bool,
    /// With [`Self::scaling`]: `Linear System Row Equilibration`
    /// (`RowEquilibration`, MatrixScaling.F90:488-634) in place of the
    /// diagonal scaling.
    pub row_equilibration: bool,
    /// The matrix's `A % ndeg`, which the split inside matrix inherits
    /// ([`DistCsr::with_ndeg`]); 0 keeps the default product.
    pub ndeg: usize,
    /// `Edge Basis = True`: ILU(n) is taken of
    /// [`elmer_sparse::null_edges_matrix`] (IterSolve.F90:1216-1268), with
    /// this rank's number of extra rows (`SourceMatrix % ExtraDOFs`, the
    /// last local rows).
    pub null_edges: Option<usize>,
}

impl DistSolveOptions {
    /// The matrix ILU(n) factors: `inside`, or with `Edge Basis` its
    /// `PrecMat`, whose extra rows are the owned ones among the last local
    /// rows (`InsideMatrix % ExtraDOFs`, SParIterSolver.F90:2566-2575).
    pub fn ilu_matrix<'a>(&self, layout: &DofLayout, inside: &'a CsrMatrix<f64>) -> std::borrow::Cow<'a, CsrMatrix<f64>> {
        match self.null_edges {
            None => std::borrow::Cow::Borrowed(inside),
            Some(extra) => {
                let first = layout.n_local().saturating_sub(extra);
                let owned = layout.owned().iter().filter(|&&i| i as usize >= first).count();
                std::borrow::Cow::Owned(elmer_sparse::null_edges_matrix(inside, owned))
            }
        }
    }

    pub fn new(huti: HutiConfig) -> Self {
        DistSolveOptions {
            huti,
            precond: DistPrecond::None,
            scaling: true,
            row_equilibration: false,
            ndeg: 0,
            null_edges: None,
        }
    }

    /// IterSolve's preconditioner choice (IterSolve.F90:1050-1100) and
    /// SolveLinearSystem's scaling switch. Choices this crate does not
    /// implement are refused rather than replaced.
    pub fn from_params(p: &dyn Params) -> Result<Self, LinalgError> {
        let huti = HutiConfig::from_params(p)?;
        let name = p
            .string("Linear System Preconditioning")
            .map_or("none".to_string(), |s| s.trim().to_ascii_lowercase());
        if p.logical("Linear System Symmetric ILU") == Some(true) {
            return Err(LinalgError::Unsupported(
                "Linear System Symmetric ILU in parallel".into(),
            ));
        }
        let precond = match name.as_str() {
            "none" => DistPrecond::None,
            "diagonal" => DistPrecond::Diagonal,
            "ilut" => DistPrecond::Ilut(p.real("Linear System ILUT Tolerance").unwrap_or(0.0)),
            s if s.starts_with("ilu") => {
                let n = p.integer("Linear System ILU Order").unwrap_or_else(|| {
                    s.as_bytes()
                        .get(3)
                        .map_or(-1, |&c| i32::from(c) - i32::from(b'0'))
                });
                DistPrecond::Ilu(if (0..=9).contains(&n) { n as usize } else { 0 })
            }
            s if s.starts_with("bilu")
                || s.starts_with("vanka")
                || matches!(
                    s,
                    "multigrid" | "auxiliary space solver" | "slave" | "circuit"
                ) =>
            {
                return Err(LinalgError::Unsupported(format!(
                    "Linear System Preconditioning = {s} in parallel"
                )))
            }
            // IterSolve warns and runs without a preconditioner.
            _ => DistPrecond::None,
        };
        // ScaleLinearSystem (MatrixScaling.F90:84-108).
        let mut scaling = p.logical("Linear System Scaling").unwrap_or(true);
        let row_equilibration =
            scaling && p.logical("Linear System Row Equilibration") == Some(true);
        if scaling && !row_equilibration {
            let method = p
                .string("Linear System Scaling Method")
                .map_or("diagonal".to_string(), |s| s.trim().to_ascii_lowercase());
            match method.as_str() {
                "diagonal" => {}
                "none" => scaling = false,
                s => {
                    return Err(LinalgError::Unsupported(format!(
                        "Linear System Scaling Method = {s} in parallel"
                    )))
                }
            }
        }
        Ok(DistSolveOptions {
            huti,
            precond,
            scaling,
            row_equilibration,
            ndeg: 0,
            null_edges: (p.logical("Edge Basis") == Some(true)).then_some(0),
        })
    }
}

/// Solve the distributed system whose rank-local pieces are `a` and `b`
/// (local assembled matrix and rhs, partial sums at shared dofs), starting
/// from `x` (consistent across copies). On return `x` holds the solution at
/// every local dof, ghosts included. Collective.
///
/// HUTI prints its residual lines on rank 0 only, to `sink` when given.
/// `MaxIterations` and `Diverged` come back in the status; whether that is
/// fatal (`Linear System Abort Not Converged`) is the caller's decision.
pub fn dist_solve(
    comm: &dyn Exchange,
    layout: &DofLayout,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &DistSolveOptions,
    sink: Option<OutputSink>,
) -> Result<SolveStats, DistError> {
    dist_solve_kept(comm, layout, a, b, x, opts, sink, &mut None, false).map(|(stats, _)| stats)
}

/// A preconditioner kept between the solves of one matrix (the split inside
/// matrix's ILU factors, which `No Precondition Recompute` reuses).
pub type KeptPrecond = Option<Box<dyn Preconditioner<f64>>>;

/// The diagonal scaling a solve applied and its rhs scaling.
pub type Scaling = (Vec<f64>, f64);

/// [`dist_solve`] that keeps its preconditioner in `kept`, and with `reuse`
/// solves with the one already there (IterSolve.F90:1108, `No Precondition
/// Recompute`) instead of computing it from this matrix. Also returns the
/// diagonal scaling it applied and the rhs scaling, `None` when it did not
/// scale (no scaling, or a zero rhs): what [`scaling_round_trip`] and
/// [`rhs_round_trip`] take. Collective.
#[allow(clippy::too_many_arguments)]
pub fn dist_solve_kept(
    comm: &dyn Exchange,
    layout: &DofLayout,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &DistSolveOptions,
    sink: Option<OutputSink>,
    kept: &mut KeptPrecond,
    reuse: bool,
) -> Result<(SolveStats, Option<Scaling>), DistError> {
    let n = layout.n_local();
    agree(
        comm,
        if b.len() == n && x.len() == n {
            Ok(())
        } else {
            Err(format!(
                "rhs {} and x {} for {n} local dofs",
                b.len(),
                x.len()
            ))
        },
    )?;

    // SolveCore.F90:1514-1520: the norm of the unsummed local pieces.
    let mut bb = [b.iter().map(|v| v * v).sum::<f64>()];
    comm.sum_f64(&mut bb);
    if bb[0].sqrt() <= f64::MIN_POSITIVE {
        x.fill(0.0);
        return Ok((
            SolveStats {
                iterations: 0,
                residual: 0.0,
                status: SolveStatus::Converged,
            },
            None,
        ));
    }

    let mut a = a.clone();
    let mut b = b.to_vec();
    let (diag, rhs_scaling) = if opts.scaling && opts.row_equilibration {
        (row_equilibrate(comm, layout, &mut a, &mut b), 1.0)
    } else if opts.scaling {
        scale_diagonal(comm, layout, &mut a, &mut b, x)
    } else {
        (vec![1.0; n], 1.0)
    };

    let m = DistCsr::from_local(comm, layout, &a)?.with_ndeg(opts.ndeg);
    let b_own = layout.sum_to_owned(comm, &b);
    let mut x_own = layout.gather_owned(x);

    if !(reuse && kept.is_some()) {
        let prec: Box<dyn Preconditioner<f64>> = match &opts.precond {
            DistPrecond::None => Box::new(IdentityPrecond),
            DistPrecond::Diagonal => Box::new(Ilu::diagonal(m.inside())),
            DistPrecond::Ilu(k) => Box::new(agree(
                comm,
                Ilu::ilu_n(&opts.ilu_matrix(layout, m.inside()), *k).map_err(|e| e.to_string()),
            )?),
            DistPrecond::Ilut(tol) => Box::new(agree(
                comm,
                Ilu::ilut(m.inside(), *tol).map_err(|e| e.to_string()),
            )?),
        };
        *kept = Some(prec);
    }
    let prec = kept.as_deref().expect("set above");

    let mut huti: Huti = Huti::new(opts.huti.clone());
    if let Some(s) = sink {
        huti.set_output(s);
    }
    let op = m.operator(comm);
    let stats = if opts.huti.stop_crit == elmer_krylov::HutiStop::UserSupplied {
        // `Linear System Componentwise Backward Error`, the only user stop
        // criterion HutiConfig selects (IterSolve.F90:894-901).
        let stop = |x: &[f64], b: &[f64], _r: &[f64]| componentwise_backward_error(comm, &m, x, b);
        huti.solve_with_stop(&op, prec, &b_own, &mut x_own, comm, &stop)?
    } else {
        huti.solve(&op, prec, &b_own, &mut x_own, comm)?
    };

    layout.owned_to_local(comm, &x_own, x);
    // ReverseRowEquilibration leaves x as it is.
    if !opts.row_equilibration {
        for (xi, d) in x.iter_mut().zip(&diag) {
            // BackScaleLinearSystem: x * Diag * RhsScaling, left to right.
            *xi = *xi * d * rhs_scaling;
        }
    }
    Ok((stats, opts.scaling.then_some((diag, rhs_scaling))))
}

/// `ComponentwiseBackwardError( x, b, r )` in parallel (BackwardError.F90:
/// 170-217) on the owned HUTI vectors: `res = A x - b` (`SParMatrixVector`)
/// and `d = |A| |x| + |b|` (`SParABSMatrixVector`), the largest
/// `|res_i| / d_i` (`HUGE` where `d_i` vanishes but `res_i` does not), then
/// `ParallelReduction(err, 2)`. Collective.
fn componentwise_backward_error(comm: &dyn Exchange, m: &DistCsr, x: &[f64], b: &[f64]) -> f64 {
    const AEPS: f64 = 10.0 * f64::EPSILON;
    let n = x.len();
    let mut res = vec![0.0; n];
    m.matvec(comm, x, &mut res);
    for (r, bi) in res.iter_mut().zip(b) {
        *r -= bi;
    }
    let ax: Vec<f64> = x.iter().map(|v| v.abs()).collect();
    let mut d = vec![0.0; n];
    m.abs_matvec(comm, &ax, &mut d);
    for (di, bi) in d.iter_mut().zip(b) {
        *di += bi.abs();
    }
    let mut err = 0.0f64;
    for i in 0..n {
        if d[i].abs() < AEPS {
            if res[i].abs() > AEPS {
                // The Fortran RETURNs here (BackwardError.F90:203-206),
                // skipping the ParallelReduction on that rank only, which
                // the other ranks then wait in; the reduction is kept so
                // every rank takes part, and HUGE is the max either way.
                err = f64::MAX;
                break;
            }
            err = err.max(0.0);
        } else {
            err = err.max(res[i].abs() / d[i]);
        }
    }
    let mut e = [err];
    comm.max_f64(&mut e);
    e[0]
}

/// `RowEquilibration` (MatrixScaling.F90:488-634) of a rank's piece of a
/// real system, without `Row Equilibration Use M-V`: each row's absolute
/// sum over the local values, summed over the partitions sharing the row
/// (`ParallelSumVector`), inverted (1 where not above `TINY`); the rows of
/// `a` and `b` are multiplied by it. Returns the inverted sums
/// (`DiagScaling`). Collective.
pub fn row_equilibrate(
    comm: &dyn Exchange,
    layout: &DofLayout,
    a: &mut CsrMatrix<f64>,
    b: &mut [f64],
) -> Vec<f64> {
    let n = a.nrows;
    let mut d: Vec<f64> = (0..n)
        .map(|i| {
            let mut tmp = 0.0;
            for v in &a.values[a.row_ptr[i]..a.row_ptr[i + 1]] {
                tmp += v.abs();
            }
            tmp
        })
        .collect();
    layout.sum_shared(comm, &mut d);
    for di in d.iter_mut() {
        *di = if *di > f64::MIN_POSITIVE { 1.0 / *di } else { 1.0 };
    }
    for i in 0..n {
        for v in &mut a.values[a.row_ptr[i]..a.row_ptr[i + 1]] {
            *v *= d[i];
        }
    }
    for (bi, di) in b.iter_mut().zip(&d) {
        *bi *= di;
    }
    d
}

/// What [`row_equilibrate`] and `ReverseRowEquilibration` leave on a
/// system's own matrix and rhs, in place: `(v * d_i) / d_i`.
pub fn row_round_trip(a: &mut CsrMatrix<f64>, b: &mut [f64], d: &[f64]) {
    if d.len() == b.len() {
        for (bi, di) in b.iter_mut().zip(d) {
            *bi = (*bi * di) / di;
        }
    }
    if d.len() == a.nrows {
        for i in 0..a.nrows {
            for v in &mut a.values[a.row_ptr[i]..a.row_ptr[i + 1]] {
                *v = (*v * d[i]) / d[i];
            }
        }
    }
}

/// What scaling the rhs (`b <- D b / RhsScaling`, [`dist_solve`]) and
/// back (`BackScaleLinearSystem`: `b <- b / D * RhsScaling`) leaves on it,
/// in place, as on Elmer's own rhs after a partitioned solve. Without rhs
/// scaling `rhs_scaling` is 1 and the division by it is exact.
pub fn rhs_round_trip(b: &mut [f64], d: &[f64], rhs_scaling: f64) {
    for (bi, di) in b.iter_mut().zip(d) {
        *bi = ((*bi * di) / rhs_scaling) / di * rhs_scaling;
    }
}

/// What scaling a matrix by `d` (`A <- D A D`, [`dist_solve`]) and back
/// (`BackScaleLinearSystem`: `A <- A / (D D)`) leaves on it, in place: each
/// value `(v * (d_i d_j)) / (d_i d_j)`, as Elmer's own matrix after a
/// partitioned solve.
pub fn scaling_round_trip(a: &mut CsrMatrix<f64>, d: &[f64]) {
    for i in 0..a.nrows {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let s = d[i] * d[a.col_idx[k] as usize];
            a.values[k] = (a.values[k] * s) / s;
        }
    }
}

/// `ScaleLinearSystemDiagonal` with `RhsScaling`: `A <- D A D`, `b <- D b / |D b|`,
/// `x <- x / (D |D b|)` with `D = 1/sqrt(|diag A|)` from the summed diagonal.
/// Returns `D` per local dof and the rhs scaling. Collective.
pub fn scale_diagonal(
    comm: &dyn Exchange,
    layout: &DofLayout,
    a: &mut CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
) -> (Vec<f64>, f64) {
    let n = a.nrows;
    let diag_of = |a: &CsrMatrix<f64>, i: usize| {
        (a.row_ptr[i]..a.row_ptr[i + 1])
            .find(|&k| a.col_idx[k] as usize == i)
            .map(|k| a.values[k])
    };
    let mut d: Vec<f64> = (0..n).map(|i| diag_of(a, i).unwrap_or(0.0)).collect();
    layout.sum_shared(comm, &mut d);

    // A (numerically) zero diagonal anywhere: those rows use the local absolute
    // row sum instead, and the vector is summed again.
    let mut zero = [if d.iter().any(|v| v.abs() <= f64::MIN_POSITIVE) {
        1.0
    } else {
        0.0
    }];
    comm.max_f64(&mut zero);
    if zero[0] > f64::MIN_POSITIVE {
        for (i, di) in d.iter_mut().enumerate() {
            *di = if di.abs() <= f64::MIN_POSITIVE {
                a.values[a.row_ptr[i]..a.row_ptr[i + 1]]
                    .iter()
                    .map(|v| v.abs())
                    .sum()
            } else {
                diag_of(a, i).unwrap_or(0.0)
            };
        }
        layout.sum_shared(comm, &mut d);
    }
    for di in d.iter_mut() {
        *di = if di.abs() > f64::MIN_POSITIVE {
            1.0 / di.abs().sqrt()
        } else {
            1.0
        };
    }

    for i in 0..n {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            a.values[k] *= d[i] * d[a.col_idx[k] as usize];
        }
    }
    for (bi, di) in b.iter_mut().zip(&d) {
        *bi *= di;
    }
    let summed = layout.sum_to_owned(comm, b);
    let mut s = [summed.iter().map(|v| v * v).sum::<f64>()];
    comm.sum_f64(&mut s);
    let bnorm = s[0].sqrt();
    let rhs_scaling = if bnorm < f64::MIN_POSITIVE.sqrt() {
        1.0
    } else {
        for bi in b.iter_mut() {
            *bi /= bnorm;
        }
        bnorm
    };
    for (xi, di) in x.iter_mut().zip(&d) {
        *xi /= di * rhs_scaling;
    }
    (d, rhs_scaling)
}
