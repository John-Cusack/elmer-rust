//! `BlockMatrixVectorProd` (BlockSolve.F90:2979).

use std::sync::Mutex;

use elmer_core::LinearOperator;

use crate::BlockSystem;

/// `v = A u` over the block-ordered vector: row block `i` sums
/// `A(i,j) u(j)` over `j` in order, skipping absent submatrices and the rows
/// of a `Dummy block i`. The system is the one the preconditioner changes
/// in place ([`crate::BlockPreconditioner`]).
pub struct BlockOperator<'a> {
    sys: &'a Mutex<BlockSystem>,
    dummy: Vec<bool>,
    n: usize,
}

impl<'a> BlockOperator<'a> {
    /// `dummy[i]` is `Dummy block i+1` as the outer iteration reads it.
    pub fn new(sys: &'a Mutex<BlockSystem>, dummy: Vec<bool>) -> Self {
        let n = sys.lock().unwrap_or_else(|e| e.into_inner()).size();
        BlockOperator { sys, dummy, n }
    }
}

impl LinearOperator<f64> for BlockOperator<'_> {
    fn nrows(&self) -> usize {
        self.n
    }

    fn ncols(&self) -> usize {
        self.n
    }

    fn apply(&self, u: &[f64], v: &mut [f64]) {
        let guard = self.sys.lock().unwrap_or_else(|e| e.into_inner());
        let sys = &*guard;
        v[..sys.size()].fill(0.0);
        let mut s = Vec::new();
        for (i, &dummy) in self.dummy.iter().enumerate() {
            if dummy {
                continue;
            }
            let ri = sys.range(i);
            for j in 0..sys.nblocks() {
                let Some(a) = sys.block(i, j) else { continue };
                s.clear();
                s.resize(a.nrows, 0.0);
                sys.matvec(i, j, &u[sys.range(j)], &mut s);
                for (vk, sk) in v[ri.clone()].iter_mut().zip(&s) {
                    *vk += sk;
                }
            }
        }
    }
}
