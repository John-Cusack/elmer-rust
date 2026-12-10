// Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
// SPDX-License-Identifier: LGPL-2.1-or-later

//! `Linear System Preconditioning = Vanka` (VankaCreate.F90): `VankaCreate`
//! in its element mode (`Vanka Mode = 0`) sums the inverse of each active
//! element's block of the matrix (`A % PrecValues` when present) into
//! `A % ILUValues`, on the matrix's pattern, after the scaling; `VankaPrec`
//! applies that matrix (`CRS_MatrixVectorProd`). A complex system is the
//! interleaved real one, so the complex preconditioner multiplies the
//! `(re, im)` pairs as real vectors.
//!
//! Refused: the row, edge and face modes (`Vanka Mode` 1-3, `vanka1` ...),
//! partitioned runs and real systems (no element blocks reach the real
//! preconditioner factory).

use elmer_core::{CsrMatrix, ParamMap, Params, Preconditioner};
use num_complex::Complex64;

use crate::error::SolverError;

/// The element blocks `VankaCreate` inverts: each active element's rows
/// (`DOFs*(Perm(Indexes)-1)+dof`), in `GetElementDOFs` order.
pub(crate) type Blocks = Vec<Vec<u32>>;

/// Whether `p` asks for the Vanka preconditioner of an iterative solve.
pub(crate) fn wanted(p: &ParamMap) -> bool {
    p.string("linear system solver").is_some_and(|s| matches!(elmer_core::normalize_key(s).as_str(), "iterative" | "multigrid"))
        && p.string("linear system preconditioning").is_some_and(|s| elmer_core::normalize_key(s).starts_with("vanka"))
}

/// `VankaCreate` (VankaCreate.F90:111), element mode: `ILUValues` on the
/// pattern of `a`, from the values of `a` (already `TotValues`).
pub(crate) fn create(p: &ParamMap, a: &CsrMatrix<f64>, blocks: &[Vec<u32>]) -> Result<CsrMatrix<f64>, SolverError> {
    let name = elmer_core::normalize_key(p.string("linear system preconditioning").unwrap_or("vanka"));
    // SolveCore.F90:1593-1597: `vankaN` sets `Vanka Mode = N`.
    let mode = match name.as_bytes().get(5) {
        Some(&c) => i32::from(c) - i32::from(b'0'),
        None => p.integer("vanka mode").unwrap_or(0),
    };
    if mode != 0 {
        return Err(SolverError::Unsupported(format!("Vanka Mode = {mode}")));
    }
    let get = |i: usize, j: usize| -> f64 {
        let r = a.row_ptr[i]..a.row_ptr[i + 1];
        a.col_idx[r.clone()].iter().position(|&c| c as usize == j).map_or(0.0, |k| a.values[r.start + k])
    };
    let mut ilu = CsrMatrix { values: vec![0.0; a.values.len()], ..a.clone() };
    let mut al = Vec::new();
    for ind in blocks {
        let l = ind.len();
        if l == 0 {
            continue;
        }
        // AL(j,k), column-major as InvertMatrix takes it.
        al.clear();
        al.resize(l * l, 0.0);
        for k in 0..l {
            for j in 0..l {
                al[j + k * l] = get(ind[j] as usize, ind[k] as usize);
            }
        }
        if invert_matrix(&mut al, l).is_none() {
            return Err(SolverError::fatal("VankaCreate", "a singular element block"));
        }
        for j in 0..l {
            let row = ind[j] as usize;
            for k in 0..l {
                let col = ind[k];
                let r = ilu.row_ptr[row]..ilu.row_ptr[row + 1];
                // CRS_AddToMatrixElement: an entry outside the pattern is
                // skipped (with a warning in Elmer).
                if let Some(pos) = ilu.col_idx[r.clone()].iter().position(|&c| c == col) {
                    ilu.values[r.start + pos] += al[j + k * l];
                }
            }
        }
    }
    Ok(ilu)
}

/// `VankaPrec`: `z = ILUValues r` (`CRS_MatrixVectorProd` on the matrix
/// of `A % ndeg = ndeg`) on the interleaved real vectors.
pub(crate) struct VankaComplex {
    pub ilu: CsrMatrix<f64>,
    pub ndeg: usize,
}

impl Preconditioner<Complex64> for VankaComplex {
    fn apply(&self, r: &[Complex64], z: &mut [Complex64]) {
        let rr: Vec<f64> = r.iter().flat_map(|c| [c.re, c.im]).collect();
        let mut zz = vec![0.0; self.ilu.nrows];
        crate::matvec::crs_matrix_vector_multiply(&self.ilu, self.ndeg, &rr, &mut zz);
        for (k, zk) in z.iter_mut().enumerate() {
            *zk = Complex64::new(zz[2 * k], zz[2 * k + 1]);
        }
    }
}

/// The interleaved real values on `pattern` of the complex matrix `c`
/// (`A(2i, 2j) = re`, `A(2i, 2j+1) = -im`, `A(2i+1, 2j) = im`,
/// `A(2i+1, 2j+1) = re`): `TotValues` after the scaling.
pub(crate) fn real_values(pattern: &CsrMatrix<f64>, c: &CsrMatrix<Complex64>) -> CsrMatrix<f64> {
    let mut out = CsrMatrix { values: vec![0.0; pattern.values.len()], ..pattern.clone() };
    for i in 0..pattern.nrows {
        let ci = i / 2;
        let r = c.row_ptr[ci]..c.row_ptr[ci + 1];
        for k in pattern.row_ptr[i]..pattern.row_ptr[i + 1] {
            let j = pattern.col_idx[k] as usize;
            let Some(pos) = c.col_idx[r.clone()].iter().position(|&cj| cj as usize == j / 2) else { continue };
            let z = c.values[r.start + pos];
            out.values[k] = match (i % 2, j % 2) {
                (0, 0) | (1, 1) => z.re,
                (0, _) => -z.im,
                _ => z.im,
            };
        }
    }
    out
}

/// `LUDecomp` (LinearAlgebra.F90:191) on column-major `a`: LU with column
/// pivoting, the diagonal replaced by its reciprocal.
fn lu_decomp(a: &mut [f64], n: usize, pivot: &mut [usize]) -> Option<()> {
    let ix = |i: usize, j: usize| i + j * n;
    for i in 0..n {
        let mut j = i;
        for k in i + 1..n {
            if a[ix(i, k)].abs() > a[ix(i, j)].abs() {
                j = k;
            }
        }
        if a[ix(i, j)].abs() == 0.0 {
            return None;
        }
        pivot[i] = j;
        if j != i {
            for k in 0..=i {
                a.swap(ix(k, j), ix(k, i));
            }
        }
        for k in i + 1..n {
            a[ix(i, k)] /= a[ix(i, i)];
        }
        for k in i + 1..n {
            if j != i {
                a.swap(ix(k, i), ix(k, j));
            }
            for l in i + 1..n {
                a[ix(k, l)] -= a[ix(k, i)] * a[ix(i, l)];
            }
        }
    }
    pivot[n - 1] = n - 1;
    for i in 0..n {
        if a[ix(i, i)].abs() == 0.0 {
            return None;
        }
        a[ix(i, i)] = 1.0 / a[ix(i, i)];
    }
    Some(())
}

/// `InvertMatrix` (LinearAlgebra.F90:56): `a` (column-major) by its inverse.
fn invert_matrix(a: &mut [f64], n: usize) -> Option<()> {
    let ix = |i: usize, j: usize| i + j * n;
    let mut pivot = vec![0usize; n];
    lu_decomp(a, n, &mut pivot)?;
    // INV(U)
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = -a[ix(i, j)];
            for k in i + 1..j {
                s -= a[ix(i, k)] * a[ix(k, j)];
            }
            a[ix(i, j)] = s;
        }
    }
    // INV(L)
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = 0.0;
            for k in i + 1..=j {
                s -= a[ix(j, k)] * a[ix(k, i)];
            }
            a[ix(j, i)] = a[ix(i, i)] * s;
        }
    }
    // A = INV(AP)
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in i.max(j)..n {
                if k != i {
                    s += a[ix(i, k)] * a[ix(k, j)];
                } else {
                    s += a[ix(k, j)];
                }
            }
            a[ix(i, j)] = s;
        }
    }
    // A = INV(A) (at last)
    for i in (0..n).rev() {
        if pivot[i] != i {
            for j in 0..n {
                a.swap(ix(i, j), ix(pivot[i], j));
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The inverse of a pivoting 3x3 matrix.
    #[test]
    fn invert_matrix_inverts() {
        let m = [0.0, 2.0, 1.0, 1.0, 0.0, 3.0, 4.0, 1.0, 0.0];
        let mut a = m;
        invert_matrix(&mut a, 3).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let s: f64 = (0..3).map(|k| m[i + 3 * k] * a[k + 3 * j]).sum();
                assert!((s - f64::from(u8::from(i == j))).abs() < 1e-14);
            }
        }
    }
}
