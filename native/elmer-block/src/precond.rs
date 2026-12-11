//! `BlockMatrixPrec` (BlockSolve.F90:3777): one block Jacobi or block
//! Gauss-Seidel sweep, each diagonal block solved from a zero initial guess.

use std::sync::Mutex;

use elmer_core::{CsrMatrix, ParamMap, Preconditioner};

use crate::{BlockError, BlockSystem, InnerSolver};

/// A tailored preconditioning matrix solved in place of a diagonal block
/// (`SubMatrix(i,i) % PrecMat`, here the `Block Matrix Schur Variable`
/// matrix of the last block).
#[derive(Clone, Debug)]
pub struct PrecBlock<'a> {
    pub matrix: &'a CsrMatrix<f64>,
    /// `DoPrecScaling` (BlockSolve.F90:3934-3961): the matrix belongs to the
    /// unscaled system while the outer iteration runs in the scaled one: the
    /// block's `DiagScaling` entries, per row, and `RhsScaling`.
    pub unscale: Option<(Vec<f64>, f64)>,
}

/// The keywords a sweep reads, resolved once per block solve.
#[derive(Clone, Debug)]
pub struct PrecSettings<'a> {
    /// Solution order of the blocks, 0-based (`Block Order`, default 1..n).
    pub order: Vec<usize>,
    /// `Block Gauss-Seidel`: later blocks see the updated right-hand side.
    pub gauss_seidel: bool,
    /// `Dummy block i`: the block passes its right-hand side through.
    pub dummy: Vec<bool>,
    /// The section as each block's inner solve sees it (`block:` then `block
    /// NN:` pushed, with BlockMatrixPrec's own `ListAddLogical` settings).
    pub inner: Vec<ParamMap>,
    /// [`inner`](Self::inner) from the second sweep on: BlockMatrixPrec
    /// ends with `Linear System Refactorize = False` in the section of the
    /// block solve (BlockSolve.F90:4207), which BlockKrylovIter sets back to
    /// true after the iteration (:4625). A block of another solver reads
    /// that solver's section and is the same in both.
    pub later: Vec<ParamMap>,
    /// `passive[k][i]`: `Block Gauss-Seidel Passive ki`, the update of block
    /// `k` from block `i` is skipped.
    pub passive: Vec<Vec<bool>>,
    /// Per block, the matrix solved instead of `A(i,i)`, if any.
    pub prec: Vec<Option<PrecBlock<'a>>>,
    /// `Block Scaling`: per block row, the `DiagScaling` of
    /// `CreateBlockMatrixScaling`; the system the sweep reads is scaled by it.
    /// Each block is taken back to the unscaled system around its solve as
    /// `DoBlockMatrixScaling(.TRUE./.FALSE., i, i, b, UsePrecMat)` does, in
    /// place (BlockSolve.F90:3929, :4105).
    pub scaling: Option<Vec<Vec<f64>>>,
}

/// One inner solve of a sweep.
#[derive(Clone, Debug, PartialEq)]
pub struct InnerRecord {
    /// The block solved, 0-based.
    pub block: usize,
    pub iterations: usize,
    pub residual: f64,
}

/// `u = M^-1 v` for the block system: blocks in [`PrecSettings::order`],
/// each solving `A(i,i) u(i) = v(i)` (Gauss-Seidel: `v(i)` less the
/// already solved blocks' coupling). Inner failures are kept and reported
/// by [`take_error`](Self::take_error) since `apply` cannot fail.
///
/// The block system is shared with the outer product ([`crate::BlockOperator`])
/// and changed in place as Elmer changes it: `Block Scaling` takes a diagonal
/// block back to the unscaled system and scales it again around its solve,
/// and the inner solve ([`InnerSolver::solve_in_place`]) may scale and
/// back-scale it (`SolveLinearSystem`), each leaving its rounding in the
/// matrix the outer iteration multiplies with. The tailored matrices are the
/// preconditioner's own copies, changed in place likewise.
pub struct BlockPreconditioner<'a> {
    sys: &'a Mutex<BlockSystem>,
    settings: PrecSettings<'a>,
    state: Mutex<State<'a>>,
}

struct State<'a> {
    inner: Box<dyn InnerSolver + 'a>,
    records: Vec<InnerRecord>,
    applications: usize,
    error: Option<BlockError>,
    /// The tailored matrices (`PrecMat`), per block.
    prec: Vec<Option<CsrMatrix<f64>>>,
    /// `TotMatrix % SubVector(k) % DiagScaling`, inverted and back around
    /// each block solve.
    diag: Option<Vec<Vec<f64>>>,
}

impl<'a> BlockPreconditioner<'a> {
    pub fn new(sys: &'a Mutex<BlockSystem>, mut settings: PrecSettings<'a>, inner: Box<dyn InnerSolver + 'a>) -> Self {
        let prec = settings.prec.iter().map(|p| p.as_ref().map(|p| p.matrix.clone())).collect();
        let diag = settings.scaling.take();
        BlockPreconditioner {
            sys,
            settings,
            state: Mutex::new(State {
                inner,
                records: Vec::new(),
                applications: 0,
                error: None,
                prec,
                diag,
            }),
        }
    }

    /// The first inner failure, if any.
    pub fn take_error(&self) -> Option<BlockError> {
        self.lock().error.take()
    }

    /// Every inner solve so far, in order.
    pub fn records(&self) -> Vec<InnerRecord> {
        self.lock().records.clone()
    }

    /// Number of sweeps so far (`TotMatrix % NoIters`).
    pub fn applications(&self) -> usize {
        self.lock().applications
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, State<'a>> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn sweep(&self, st: &mut State<'a>, v: &[f64], u: &mut [f64]) -> Result<(), BlockError> {
        let mut guard = self.sys.lock().unwrap_or_else(|e| e.into_inner());
        let sys = &mut *guard;
        let s = &self.settings;
        // `apply` counted this sweep already.
        let views = if st.applications > 1 { &s.later } else { &s.inner };
        let n = sys.size();
        let nb = sys.nblocks();
        u[..n].fill(0.0);
        // Block Gauss-Seidel works on a copy of v; block Jacobi hands v's
        // own pieces to the solves, which Elmer scales in place: here a copy
        // of the piece is scaled.
        let mut vtmp = v[..n].to_vec();
        let mut rtmp = Vec::new();
        for (j, &i) in s.order.iter().enumerate() {
            let ri = sys.range(i);
            if s.dummy[i] {
                u[ri.clone()].copy_from_slice(&v[ri]);
                continue;
            }
            let mut own_b;
            let b: &mut [f64] = if s.gauss_seidel {
                &mut vtmp[ri.clone()]
            } else {
                own_b = v[ri.clone()].to_vec();
                &mut own_b
            };
            let use_prec = st.prec[i].is_some();
            if !use_prec && sys.block(i, i).is_none() {
                continue;
            }
            // DoBlockMatrixScaling(.TRUE., i, i, b, UsePrecMat): the inverted
            // scaling applied, then inverted back.
            if let Some(d) = st.diag.as_mut() {
                let d = &mut d[i];
                for x in d.iter_mut() {
                    *x = 1.0 / *x;
                }
                if !use_prec {
                    scale_block_rows(sys.blocks[i * nb + i].as_mut(), d);
                }
                for (bk, dk) in b.iter_mut().zip(d.iter()) {
                    *bk *= dk;
                }
                for x in d.iter_mut() {
                    *x = 1.0 / *x;
                }
            }
            let x = &mut u[ri.clone()];
            let stats = match (&mut st.prec[i], &s.prec[i]) {
                (Some(matrix), Some(PrecBlock { unscale: Some((d, rhs)), .. })) => {
                    // x and b to the unscaled system and the solution back.
                    for (xk, dk) in x.iter_mut().zip(d) {
                        *xk = *xk * dk * rhs;
                    }
                    let mut bt: Vec<f64> = b.iter().zip(d).map(|(bk, dk)| bk / dk * rhs).collect();
                    let stats = st.inner.solve_in_place(i, &views[i], matrix, &mut bt, x)?;
                    for (xk, dk) in x.iter_mut().zip(d) {
                        *xk /= dk * rhs;
                    }
                    stats
                }
                (Some(matrix), _) => st.inner.solve_in_place(i, &views[i], matrix, b, x)?,
                (None, _) => {
                    let a = sys.blocks[i * nb + i].as_mut().expect("checked above");
                    st.inner.solve_in_place(i, &views[i], a, b, x)?
                }
            };
            // DoBlockMatrixScaling(.FALSE., i, i, b, UsePrecMat).
            if let Some(d) = st.diag.as_ref() {
                if !use_prec {
                    scale_block_rows(sys.blocks[i * nb + i].as_mut(), &d[i]);
                }
                for (bk, dk) in b.iter_mut().zip(&d[i]) {
                    *bk *= dk;
                }
            }
            st.records.push(InnerRecord {
                block: i,
                iterations: stats.iterations,
                residual: stats.residual,
            });
            if !s.gauss_seidel {
                continue;
            }
            for &k in &s.order[j + 1..] {
                if s.passive[k][i] {
                    continue;
                }
                let Some(aki) = sys.block(k, i) else { continue };
                rtmp.clear();
                rtmp.resize(aki.nrows, 0.0);
                sys.matvec(k, i, &u[ri.clone()], &mut rtmp);
                for (t, r) in vtmp[sys.range(k)].iter_mut().zip(&rtmp) {
                    *t -= r;
                }
            }
        }
        Ok(())
    }
}

/// Every row `r` of `a` times `d[r]` (DoBlockMatrixScaling's matrix loop).
fn scale_block_rows(a: Option<&mut CsrMatrix<f64>>, d: &[f64]) {
    let Some(a) = a else { return };
    for (r, &dr) in d.iter().enumerate().take(a.nrows) {
        for v in &mut a.values[a.row_ptr[r]..a.row_ptr[r + 1]] {
            *v *= dr;
        }
    }
}

impl Preconditioner<f64> for BlockPreconditioner<'_> {
    fn apply(&self, v: &[f64], u: &mut [f64]) {
        let mut st = self.lock();
        st.applications += 1;
        if st.error.is_some() {
            let n = self.sys.lock().unwrap_or_else(|e| e.into_inner()).size();
            u[..n].copy_from_slice(&v[..n]);
            return;
        }
        if let Err(e) = self.sweep(&mut st, v, u) {
            st.error = Some(e);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scale_block_rows_scales_each_row_in_place() {
        let mut a = CsrMatrix {
            nrows: 2,
            ncols: 2,
            row_ptr: vec![0, 2, 3],
            col_idx: vec![0, 1, 1],
            values: vec![1.0, 2.0, 3.0],
            diag: None,
        };
        scale_block_rows(Some(&mut a), &[0.5, 2.0]);
        assert_eq!(a.values, vec![0.5, 1.0, 6.0]);
        // DoBlockMatrixScaling(.TRUE.) then (.FALSE.): 1/d, then d.
        scale_block_rows(Some(&mut a), &[2.0, 0.5]);
        assert_eq!(a.values, vec![1.0, 2.0, 3.0]);
        scale_block_rows(None, &[2.0]);
    }
}
