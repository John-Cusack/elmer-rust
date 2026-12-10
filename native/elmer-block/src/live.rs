//! The diagonal blocks an inner solve changes in place.
//!
//! BlockMatrixPrec (BlockSolve.F90:3921-3936) solves block `i` on
//! `A => ASolver % Matrix` for a block of another solver, the matrix that
//! BlockInitMatrix made the block itself (`SubMatrix(i,i) % Mat =>
//! PSolver % Matrix`, :470), else on `A => TotMatrix % Submatrix(i,i) %
//! Mat`. `SolveLinearSystem` scales that matrix in place
//! (`ScaleLinearSystem`, MatrixScaling.F90:255, `a*(d_i*d_j)`) and scales
//! it back in place (`BackScaleLinearSystem`, MatrixScaling.F90:737,
//! `a/(d_i*d_j)`). The round trip moves some entries by an ulp, and those
//! values stay: the next sweep scales them again, and the outer iteration's
//! `BlockMatrixVectorProd` (BlockSolve.F90:2979) multiplies with them.
//!
//! [`LiveBlocks`] holds that matrix for each diagonal block whose inner
//! solve runs on the block itself, shared by the [`crate::BlockOperator`]
//! and the [`crate::BlockPreconditioner`] of one `BlockKrylovIter`. A block
//! solved through a [`crate::PrecBlock`] has no entry and keeps its matrix
//! as is: a Schur matrix (`PrecMat`), and the blocks of `Block Scaling`,
//! whose in-place unscaling and rescaling around the solve
//! (`DoBlockMatrixScaling`, :3975 and :4110) is not ported.

use std::sync::{Mutex, MutexGuard};

use elmer_core::CsrMatrix;

use crate::BlockSystem;

/// Per diagonal block, the matrix the inner solves scale and back-scale in
/// place, starting from the block system's values.
pub struct LiveBlocks {
    blocks: Vec<Option<Mutex<CsrMatrix<f64>>>>,
}

impl LiveBlocks {
    /// A copy of block `(i, i)` of `sys` for every `i` with `live(i)` and a
    /// present diagonal block.
    pub fn new(sys: &BlockSystem, live: impl Fn(usize) -> bool) -> Self {
        let blocks = (0..sys.nblocks())
            .map(|i| match sys.block(i, i) {
                Some(a) if live(i) => Some(Mutex::new(a.clone())),
                _ => None,
            })
            .collect();
        LiveBlocks { blocks }
    }

    /// The live matrix of block `(i, i)`, if it has one.
    pub fn get(&self, i: usize) -> Option<MutexGuard<'_, CsrMatrix<f64>>> {
        self.blocks
            .get(i)?
            .as_ref()
            .map(|m| m.lock().unwrap_or_else(|e| e.into_inner()))
    }
}
