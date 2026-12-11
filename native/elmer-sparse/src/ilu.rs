//! Incomplete factorizations: `CRS_IncompleteLU`, `CRS_ComplexIncompleteLU`,
//! `CRS_ILUT`, `CRS_ComplexILUT`, the incomplete Cholesky branch and the
//! diagonal preconditioner, with the `CRS_LUSolve` triangular solves.
//!
//! Loop bodies are transliterations of CRSMatrix.F90 (lines 4065-5570) with
//! the same operation order, so factors and solves match the serial Fortran
//! build bit for bit. Factors hold what Elmer's do: strictly lower
//! multipliers, the upper part, and the *reciprocal* of the pivot on the
//! diagonal slot. An LU factor is stored split by triangle ([`Split`]) so
//! that each triangular sweep streams only the entries it reads;
//! [`Ilu::crs`] gives Elmer's storage back.

use crate::scalar::{diag_index, norm2, ElmerScalar, AEPS};
use elmer_core::{CsrMatrix, LinalgError, Preconditioner, Scalar};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// ILU(n) or ILUT factors.
    Lu,
    /// Incomplete Cholesky (`A % Cholesky`): lower triangle only.
    Cholesky,
    /// `CRS_DiagPrecondition`: `vals` holds the matrix diagonal.
    Jacobi,
}

/// An incomplete-factorization (or diagonal) preconditioner.
#[derive(Clone, Debug)]
pub struct Ilu<T: Scalar = f64> {
    n: usize,
    kind: Kind,
    /// Cholesky factors in Elmer's row storage; `vals` alone holds the
    /// diagonal preconditioner. Empty for an LU factor.
    rows: Vec<usize>,
    cols: Vec<u32>,
    diag: Vec<usize>,
    vals: Vec<T>,
    /// An LU factor; empty otherwise.
    lu: Split<T>,
}

/// An LU factor split by triangle. Row `i`'s strictly lower entries are
/// `lc/lv[lp[i]..lp[i + 1]]`, its strictly upper entries
/// `uc/uv[up[i]..up[i + 1]]`, both in Elmer's column order, and `piv[i]` is
/// its reciprocal pivot. In Elmer's storage a row keeps both triangles
/// together, so each sweep would also pull the other triangle's entries
/// through the cache. The solves run the same operations in the same order.
#[derive(Clone, Debug)]
struct Split<T> {
    lp: Vec<usize>,
    lc: Vec<u32>,
    lv: Vec<T>,
    up: Vec<usize>,
    uc: Vec<u32>,
    uv: Vec<T>,
    piv: Vec<T>,
}

impl<T> Default for Split<T> {
    fn default() -> Self {
        Split {
            lp: Vec::new(),
            lc: Vec::new(),
            lv: Vec::new(),
            up: Vec::new(),
            uc: Vec::new(),
            uv: Vec::new(),
            piv: Vec::new(),
        }
    }
}

impl<T> Split<T> {
    /// The split of a pattern in Elmer's storage, without values.
    fn pattern(rows: &[usize], cols: &[u32], diag: &[usize]) -> Self {
        let n = diag.len();
        let nu: usize = (0..n).map(|i| rows[i + 1] - diag[i] - 1).sum();
        let mut s = Split {
            lp: Vec::with_capacity(n + 1),
            lc: Vec::with_capacity(cols.len() - n - nu),
            up: Vec::with_capacity(n + 1),
            uc: Vec::with_capacity(nu),
            ..Default::default()
        };
        s.lp.push(0);
        s.up.push(0);
        for i in 0..n {
            s.lc.extend_from_slice(&cols[rows[i]..diag[i]]);
            s.lp.push(s.lc.len());
            s.uc.extend_from_slice(&cols[diag[i] + 1..rows[i + 1]]);
            s.up.push(s.uc.len());
        }
        s
    }

    fn lower_cols(&self, i: usize) -> &[u32] {
        &self.lc[self.lp[i]..self.lp[i + 1]]
    }

    fn upper_cols(&self, i: usize) -> &[u32] {
        &self.uc[self.up[i]..self.up[i + 1]]
    }
}

/// Structure of the matrix in a form the factorization loops use.
struct Pattern<'a> {
    n: usize,
    rows: &'a [usize],
    cols: &'a [u32],
    diag: Vec<usize>,
}

fn pattern<'a, T: Scalar>(
    a: &'a CsrMatrix<T>,
    need_diag: bool,
) -> Result<Pattern<'a>, LinalgError> {
    if a.nrows != a.ncols {
        return Err(LinalgError::Dim(format!(
            "incomplete factorization needs a square matrix, got {}x{}",
            a.nrows, a.ncols
        )));
    }
    if a.row_ptr.len() != a.nrows + 1 || a.col_idx.len() != a.values.len() {
        return Err(LinalgError::Dim("inconsistent CSR arrays".into()));
    }
    let mut diag = Vec::with_capacity(a.nrows);
    for i in 0..a.nrows {
        let (lo, hi) = (a.row_ptr[i], a.row_ptr[i + 1]);
        if lo == hi {
            return Err(LinalgError::Singular(i));
        }
        if !a.col_idx[lo..hi].windows(2).all(|w| w[0] < w[1]) {
            return Err(LinalgError::Dim(format!(
                "row {i} columns are not strictly ascending (call sort_rows)"
            )));
        }
        match diag_index(a, i) {
            Some(d) => diag.push(d),
            None if need_diag => return Err(LinalgError::Singular(i)),
            None => diag.push(usize::MAX),
        }
    }
    Ok(Pattern {
        n: a.nrows,
        rows: &a.row_ptr,
        cols: &a.col_idx,
        diag,
    })
}

/// One round of `InitializeILU1`: add the fill from eliminating the strictly
/// lower entries of each row against the rows above.
fn ilu1_pattern(
    n: usize,
    rows: &[usize],
    cols: &[u32],
    diag: &[usize],
) -> (Vec<usize>, Vec<u32>, Vec<usize>) {
    // `InitializeILU1` marks the row's columns, scans the band `row_min..i`
    // for marked ones and adds the upper part of each such row, then reads
    // the marks back over `row_min..=row_max`. The columns it finds marked in
    // the band are exactly the row's stored strictly lower ones (fill marks
    // are never followed), and the read-back yields the sorted union of the
    // row and its fill, so walking the stored entries and merging the sorted
    // fill gives the same pattern without the two band scans.
    let mut mark = vec![false; n];
    let mut fill: Vec<u32> = Vec::new();
    let mut out_rows = vec![0usize; n + 1];
    let mut out_cols: Vec<u32> = Vec::with_capacity(cols.len() * 2);
    let mut out_diag = vec![0usize; n];
    for i in 0..n {
        let row = &cols[rows[i]..rows[i + 1]];
        for &j in row {
            mark[j as usize] = true;
        }
        fill.clear();
        for &k in &cols[rows[i]..diag[i]] {
            let k = k as usize;
            for &j in &cols[diag[k] + 1..rows[k + 1]] {
                if !mark[j as usize] {
                    mark[j as usize] = true;
                    fill.push(j);
                }
            }
        }
        fill.sort_unstable();
        let (mut a, mut b) = (0, 0);
        while a < row.len() || b < fill.len() {
            let j = if b == fill.len() || (a < row.len() && row[a] < fill[b]) {
                a += 1;
                row[a - 1]
            } else {
                b += 1;
                fill[b - 1]
            };
            mark[j as usize] = false;
            if j as usize == i {
                out_diag[i] = out_cols.len();
            }
            out_cols.push(j);
        }
        out_rows[i + 1] = out_cols.len();
    }
    (out_rows, out_cols, out_diag)
}

/// Pattern of ILU(`level`): the matrix pattern for 0, else `level` rounds of fill.
fn ilu_n_pattern(p: &Pattern<'_>, level: usize) -> (Vec<usize>, Vec<u32>, Vec<usize>) {
    if level == 0 {
        return (p.rows.to_vec(), p.cols.to_vec(), p.diag.clone());
    }
    let mut cur = ilu1_pattern(p.n, p.rows, p.cols, &p.diag);
    for _ in 1..level {
        cur = ilu1_pattern(p.n, &cur.0, &cur.1, &cur.2);
    }
    cur
}

impl<T: ElmerScalar> Ilu<T> {
    /// ILU(`level`) of `a` (`CRS_IncompleteLU` / `CRS_ComplexIncompleteLU`).
    /// `a` must be square with sorted rows that all store their diagonal.
    pub fn ilu_n(a: &CsrMatrix<T>, level: usize) -> Result<Self, LinalgError> {
        Self::ilu_n_with_values(a, &a.values, level)
    }

    /// As [`Ilu::ilu_n`], factorizing `values` (which share `a`'s structure)
    /// instead of `a.values` (Elmer's `PrecValues`).
    pub fn ilu_n_with_values(
        a: &CsrMatrix<T>,
        values: &[T],
        level: usize,
    ) -> Result<Self, LinalgError> {
        if values.len() != a.values.len() {
            return Err(LinalgError::Dim("values length differs from nnz".into()));
        }
        let p = pattern(a, true)?;
        let n = p.n;
        let (lr, lc, ld) = ilu_n_pattern(&p, level);
        let mut f = Split::pattern(&lr, &lc, &ld);
        drop((lr, lc, ld));
        f.lv = vec![T::zero(); f.lc.len()];
        f.uv = vec![T::zero(); f.uc.len()];
        f.piv = vec![T::zero(); n];
        let mut s = vec![T::zero(); n];
        let mut c = vec![false; n];
        for i in 0..n {
            for k in p.rows[i]..p.rows[i + 1] {
                s[p.cols[k] as usize] = values[k];
            }
            for &j in f
                .lower_cols(i)
                .iter()
                .chain(&[i as u32])
                .chain(f.upper_cols(i))
            {
                c[j as usize] = true;
            }
            for m in f.lp[i]..f.lp[i + 1] {
                let k = f.lc[m] as usize;
                if s[k] == T::zero() {
                    continue;
                }
                let dk = f.piv[k];
                if dk.abs() > AEPS {
                    s[k] = s[k].elmer_div(dk);
                }
                for l in f.up[k]..f.up[k + 1] {
                    let j = f.uc[l] as usize;
                    if c[j] {
                        s[j] = s[j] - s[k] * f.uv[l];
                    }
                }
            }
            for k in f.lp[i]..f.lp[i + 1] {
                let col = f.lc[k] as usize;
                f.lv[k] = s[col];
                s[col] = T::zero();
                c[col] = false;
            }
            f.piv[i] = s[i];
            s[i] = T::zero();
            c[i] = false;
            for k in f.up[i]..f.up[i + 1] {
                let col = f.uc[k] as usize;
                f.uv[k] = s[col];
                s[col] = T::zero();
                c[col] = false;
            }
        }
        invert_pivots(&mut f.piv);
        Ok(Ilu::lu(n, f))
    }

    /// ILUT with drop tolerance `tol` relative to the row norm of `a`
    /// (`CRS_ILUT` / `CRS_ComplexILUT`).
    pub fn ilut(a: &CsrMatrix<T>, tol: f64) -> Result<Self, LinalgError> {
        Self::ilut_with_values(a, &a.values, tol)
    }

    /// As [`Ilu::ilut`], factorizing `values` instead of `a.values`.
    pub fn ilut_with_values(a: &CsrMatrix<T>, values: &[T], tol: f64) -> Result<Self, LinalgError> {
        if values.len() != a.values.len() {
            return Err(LinalgError::Dim("values length differs from nnz".into()));
        }
        let p = pattern(a, false)?;
        let n = p.n;
        // The Fortran norm of a complex row runs over the interleaved (re, -im) reals.
        let row_norms: Vec<f64> = (0..n)
            .map(|i| {
                let mut comps = Vec::with_capacity(T::COMPONENTS * (p.rows[i + 1] - p.rows[i]));
                for k in p.rows[i]..p.rows[i + 1] {
                    values[k].for_each_component(&mut |x| comps.push(x));
                }
                norm2(comps.into_iter())
            })
            .collect();

        let mut f = Split::<T>::default();
        f.lp.push(0);
        f.up.push(0);
        let mut s = vec![T::zero(); n];
        let mut c = vec![false; n];
        for i in 0..n {
            for k in p.rows[i]..p.rows[i + 1] {
                let col = p.cols[k] as usize;
                c[col] = true;
                s[col] = values[k];
            }
            let row_min = p.cols[p.rows[i]] as usize;
            let mut row_max = p.cols[p.rows[i + 1] - 1] as usize;
            for k in row_min..i {
                if c[k] {
                    let dk = f.piv[k];
                    if dk.abs() > AEPS {
                        s[k] = s[k].elmer_div(dk);
                    }
                    for l in f.up[k]..f.up[k + 1] {
                        let j = f.uc[l] as usize;
                        if !c[j] {
                            c[j] = true;
                            row_max = row_max.max(j);
                        }
                        s[j] = s[j] - s[k] * f.uv[l];
                    }
                }
            }
            let thresh = tol * row_norms[i];
            let mut has_diag = false;
            for k in row_min..=row_max {
                if c[k] {
                    let m = s[k].abs();
                    let keep = if T::DROP_INCLUSIVE {
                        m >= thresh
                    } else {
                        m > thresh
                    };
                    if k == i {
                        has_diag = true;
                        f.piv.push(s[k]);
                    } else if keep && k < i {
                        f.lc.push(k as u32);
                        f.lv.push(s[k]);
                    } else if keep {
                        f.uc.push(k as u32);
                        f.uv.push(s[k]);
                    }
                    s[k] = T::zero();
                    c[k] = false;
                }
            }
            if !has_diag {
                return Err(LinalgError::Singular(i));
            }
            f.lp.push(f.lc.len());
            f.up.push(f.uc.len());
        }
        invert_pivots(&mut f.piv);
        Ok(Ilu::lu(n, f))
    }

    /// An LU factor.
    fn lu(n: usize, lu: Split<T>) -> Self {
        Ilu {
            n,
            kind: Kind::Lu,
            rows: Vec::new(),
            cols: Vec::new(),
            diag: Vec::new(),
            vals: Vec::new(),
            lu,
        }
    }

    /// `CRS_DiagPrecondition` / `CRS_ComplexDiagPrecondition`: `z = r / diag(A)`.
    /// A tiny real pivot (`<= AEPS`) leaves that entry of `r` unchanged.
    pub fn diagonal(a: &CsrMatrix<T>) -> Self {
        let vals = (0..a.nrows)
            .map(|i| diag_index(a, i).map_or(T::zero(), |j| a.values[j]))
            .collect();
        Ilu {
            n: a.nrows,
            kind: Kind::Jacobi,
            rows: Vec::new(),
            cols: Vec::new(),
            diag: Vec::new(),
            vals,
            lu: Split::default(),
        }
    }

    /// Order of the system.
    pub fn n(&self) -> usize {
        self.n
    }
    /// Stored factor entries (zero for the diagonal preconditioner).
    pub fn nnz(&self) -> usize {
        match self.kind {
            Kind::Lu => self.lu.lc.len() + self.n + self.lu.uc.len(),
            _ => self.cols.len(),
        }
    }
    /// The factor in Elmer's storage (zero-based `ILURows`, `ILUCols`,
    /// `ILUDiag` and `ILUValues`, reciprocal pivots on the diagonal slots).
    /// For the diagonal preconditioner only the values: the diagonal.
    pub fn crs(&self) -> (Vec<usize>, Vec<u32>, Vec<usize>, Vec<T>) {
        if self.kind != Kind::Lu {
            return (
                self.rows.clone(),
                self.cols.clone(),
                self.diag.clone(),
                self.vals.clone(),
            );
        }
        let s = &self.lu;
        let nnz = self.nnz();
        let (mut rows, mut cols, mut diag, mut vals) = (
            Vec::with_capacity(self.n + 1),
            Vec::with_capacity(nnz),
            Vec::with_capacity(self.n),
            Vec::with_capacity(nnz),
        );
        rows.push(0);
        for i in 0..self.n {
            cols.extend_from_slice(&s.lc[s.lp[i]..s.lp[i + 1]]);
            vals.extend_from_slice(&s.lv[s.lp[i]..s.lp[i + 1]]);
            diag.push(cols.len());
            cols.push(i as u32);
            vals.push(s.piv[i]);
            cols.extend_from_slice(&s.uc[s.up[i]..s.up[i + 1]]);
            vals.extend_from_slice(&s.uv[s.up[i]..s.up[i + 1]]);
            rows.push(cols.len());
        }
        (rows, cols, diag, vals)
    }

    /// `b <- M^-1 b` (`CRS_LUSolve` / `CRS_ComplexLUSolve`).
    pub fn solve_in_place(&self, b: &mut [T]) {
        assert!(b.len() >= self.n, "rhs shorter than the system");
        match self.kind {
            Kind::Jacobi => {
                for (bi, &d) in b.iter_mut().zip(&self.vals) {
                    if !T::JACOBI_GUARD || d.abs() > AEPS {
                        *bi = bi.elmer_div(d);
                    }
                }
            }
            Kind::Lu => lu_solve(&self.lu, b),
            Kind::Cholesky => cholesky_solve(self, b),
        }
    }

    /// `b <- M^-T b` (plain transpose, no conjugation).
    pub fn solve_transpose_in_place(&self, b: &mut [T]) {
        assert!(b.len() >= self.n, "rhs shorter than the system");
        match self.kind {
            Kind::Jacobi | Kind::Cholesky => self.solve_in_place(b),
            Kind::Lu => {
                let f = &self.lu;
                for i in 0..self.n {
                    let wi = b[i] * f.piv[i];
                    b[i] = wi;
                    for j in f.up[i]..f.up[i + 1] {
                        let c = f.uc[j] as usize;
                        b[c] = b[c] - f.uv[j] * wi;
                    }
                }
                for i in (0..self.n).rev() {
                    let zi = b[i];
                    for j in f.lp[i]..f.lp[i + 1] {
                        let c = f.lc[j] as usize;
                        b[c] = b[c] - f.lv[j] * zi;
                    }
                }
            }
        }
    }
}

/// "Prescale the diagonal for the LU solve": pivots below `AEPS` become 1.
fn invert_pivots<T: ElmerScalar>(piv: &mut [T]) {
    for d in piv {
        *d = if d.abs() < AEPS {
            T::one()
        } else {
            T::one().elmer_div(*d)
        };
    }
}

fn lu_solve<T: ElmerScalar>(f: &Split<T>, b: &mut [T]) {
    let n = f.piv.len();
    for i in 0..n {
        let (lo, hi) = (f.lp[i], f.lp[i + 1]);
        b[i] = row_minus(b[i], &f.lc[lo..hi], &f.lv[lo..hi], b);
    }
    for i in (0..n).rev() {
        let (lo, hi) = (f.up[i], f.up[i + 1]);
        b[i] = f.piv[i] * row_minus(b[i], &f.uc[lo..hi], &f.uv[lo..hi], b);
    }
}

/// `start - sum(vals[j] * b[cols[j]])` in `CRS_LUSolve`'s order: groups of
/// four into four accumulators (the first starting from `start`), the tail
/// into the first, combined as `((s1 + s2) + s3) + s4`. The row is taken as
/// slices chunked by four, so only the gathers from `b` are bounds-checked.
#[inline(always)]
fn row_minus<T: ElmerScalar>(start: T, cols: &[u32], vals: &[T], b: &[T]) -> T {
    let (mut s1, mut s2, mut s3, mut s4) = (start, T::zero(), T::zero(), T::zero());
    let (c4, c_tail) = cols.as_chunks::<4>();
    let (v4, v_tail) = vals.as_chunks::<4>();
    for (c, v) in c4.iter().zip(v4) {
        s1 = s1 - v[0] * b[c[0] as usize];
        s2 = s2 - v[1] * b[c[1] as usize];
        s3 = s3 - v[2] * b[c[2] as usize];
        s4 = s4 - v[3] * b[c[3] as usize];
    }
    for (&c, &v) in c_tail.iter().zip(v_tail) {
        s1 = s1 - v * b[c as usize];
    }
    s1 + s2 + s3 + s4
}

fn cholesky_solve<T: ElmerScalar>(f: &Ilu<T>, b: &mut [T]) {
    let (rows, cols, diag, vals) = (&f.rows, &f.cols, &f.diag, &f.vals);
    for i in 0..f.n {
        let (mut s1, mut s2, mut s3, mut s4) = (b[i], T::zero(), T::zero(), T::zero());
        let k = diag[i] - rows[i];
        let end4 = rows[i] + 4 * (k / 4);
        let mut j = rows[i];
        while j < end4 {
            s1 = s1 - vals[j] * b[cols[j] as usize];
            s2 = s2 - vals[j + 1] * b[cols[j + 1] as usize];
            s3 = s3 - vals[j + 2] * b[cols[j + 2] as usize];
            s4 = s4 - vals[j + 3] * b[cols[j + 3] as usize];
            j += 4;
        }
        for j in end4..diag[i] {
            s1 = s1 - vals[j] * b[cols[j] as usize];
        }
        b[i] = (s1 + s2 + s3 + s4) * vals[diag[i]];
    }
    for i in (0..f.n).rev() {
        b[i] = b[i] * vals[diag[i]];
        for j in rows[i]..diag[i] {
            let c = cols[j] as usize;
            b[c] = b[c] - vals[j] * b[i];
        }
    }
}

impl Ilu<f64> {
    /// Incomplete Cholesky on the ILU(`level`) pattern (`CRS_IncompleteLU` with
    /// `A % Cholesky`), for symmetric positive definite matrices. Only the lower
    /// triangle of `a` is read. `retry` is `Linear System Cholesky Retry` with
    /// its `Linear System Cholesky Factor`: on a nonpositive pivot the diagonal
    /// is scaled up by `1 + factor` and the factorization restarts.
    pub fn ic_n(a: &CsrMatrix<f64>, level: usize, retry: Option<f64>) -> Result<Self, LinalgError> {
        let p = pattern(a, true)?;
        let n = p.n;
        let (lr, lc, ld) = ilu_n_pattern(&p, level);
        let mut lv = vec![0.0; lc.len()];
        let mut s = vec![0.0; n];
        let mut t = vec![0.0; n];
        let c_factor = retry.map(|f| f + 1.0);
        let mut scl = 1.0_f64;
        'attempt: loop {
            s.fill(0.0);
            t.fill(0.0);
            for i in 0..n {
                for k in p.rows[i]..=p.diag[i] {
                    t[p.cols[k] as usize] = a.values[k];
                }
                for k in lr[i]..=ld[i] {
                    s[lc[k] as usize] = lv[k];
                }
                s[i] = scl * t[i];
                for m in lr[i]..ld[i] {
                    let j = lc[m] as usize;
                    let (mut r1, mut r2, mut r3, mut r4) = (t[j], 0.0, 0.0, 0.0);
                    let pn = ld[j] - lr[j];
                    let end4 = lr[j] + 4 * (pn / 4);
                    let mut l = lr[j];
                    while l < end4 {
                        r1 -= s[lc[l] as usize] * lv[l];
                        r2 -= s[lc[l + 1] as usize] * lv[l + 1];
                        r3 -= s[lc[l + 2] as usize] * lv[l + 2];
                        r4 -= s[lc[l + 3] as usize] * lv[l + 3];
                        l += 4;
                    }
                    for l in end4..ld[j] {
                        r1 -= s[lc[l] as usize] * lv[l];
                    }
                    s[j] = (r1 + r2 + r3 + r4) * lv[ld[j]];
                    s[i] -= s[j] * s[j];
                }
                if s[i] <= AEPS {
                    s[i] = 1.0;
                    if let Some(cf) = c_factor {
                        scl *= cf;
                        continue 'attempt;
                    }
                } else {
                    s[i] = 1.0 / s[i].sqrt();
                }
                for k in p.rows[i]..=p.diag[i] {
                    t[p.cols[k] as usize] = 0.0;
                }
                for k in lr[i]..=ld[i] {
                    let j = lc[k] as usize;
                    lv[k] = s[j];
                    s[j] = 0.0;
                }
            }
            break;
        }
        Ok(Ilu {
            n,
            kind: Kind::Cholesky,
            rows: lr,
            cols: lc,
            diag: ld,
            vals: lv,
            lu: Split::default(),
        })
    }
}

impl<T: ElmerScalar> Preconditioner<T> for Ilu<T> {
    fn apply(&self, r: &[T], z: &mut [T]) {
        z[..self.n].copy_from_slice(&r[..self.n]);
        self.solve_in_place(z);
    }

    fn apply_transpose(&self, r: &[T], z: &mut [T]) -> Result<(), LinalgError> {
        z[..self.n].copy_from_slice(&r[..self.n]);
        self.solve_transpose_in_place(z);
        Ok(())
    }
}

/// The `PrecMat` of IterSolve.F90:1244-1258 (`NullEdges`, no
/// `ConstraintMatrix`): rows from last to first, the diagonal 1 on the
/// first `n - extra` rows (an index only on the others), then the row's
/// entries in an extra row or column, as the list matrix accumulates them.
/// ILU(n) of a system with `Edge Basis = True` is taken of this matrix.
///
/// The complex form (IterSolve.F90:1141-1190) is the same on the interleaved
/// rows: each 2x2 block holds one complex entry, the identity's imaginary
/// part 0.
pub fn null_edges_matrix<T: Scalar>(a: &CsrMatrix<T>, extra: usize) -> CsrMatrix<T> {
    let n = a.nrows;
    let k = n.saturating_sub(extra);
    let mut rows: Vec<std::collections::BTreeMap<u32, T>> = vec![Default::default(); n];
    for i in (0..n).rev() {
        if i >= k {
            rows[i].entry(i as u32).or_insert(T::zero());
        } else {
            let d = rows[i].entry(i as u32).or_insert(T::zero());
            *d = *d + T::one();
        }
        for j in (a.row_ptr[i]..a.row_ptr[i + 1]).rev() {
            let c = a.col_idx[j] as usize;
            if i >= k || c >= k {
                let v = rows[i].entry(c as u32).or_insert(T::zero());
                *v = *v + a.values[j];
            }
        }
    }
    let mut out = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut diag = Vec::with_capacity(n);
    for (i, r) in rows.into_iter().enumerate() {
        let mut d = None;
        for (c, v) in r {
            if c as usize == i {
                d = Some(out.values.len());
            }
            out.col_idx.push(c);
            out.values.push(v);
        }
        diag.push(d);
        out.row_ptr.push(out.values.len());
    }
    out.diag = diag.into_iter().collect();
    out
}

#[cfg(test)]
mod tests {
    use super::{ilu1_pattern, ilu_n_pattern, pattern, row_minus, Ilu, AEPS};
    use crate::scalar::{norm2, ElmerScalar};
    use elmer_core::CsrMatrix;

    /// `InitializeILU1` as CRSMatrix.F90 writes it, with the band scans.
    fn ilu1_pattern_band(
        n: usize,
        rows: &[usize],
        cols: &[u32],
        diag: &[usize],
    ) -> (Vec<usize>, Vec<u32>, Vec<usize>) {
        let mut c = vec![0u8; n];
        let mut out_rows = vec![0usize; n + 1];
        let mut out_cols: Vec<u32> = Vec::new();
        let mut out_diag = vec![0usize; n];
        for i in 0..n {
            for k in rows[i]..rows[i + 1] {
                c[cols[k] as usize] = 1;
            }
            let row_min = cols[rows[i]] as usize;
            let mut row_max = cols[rows[i + 1] - 1] as usize;
            for k in row_min..i {
                if c[k] == 1 {
                    for l in diag[k] + 1..rows[k + 1] {
                        let j = cols[l] as usize;
                        if c[j] == 0 {
                            c[j] = 2;
                            row_max = row_max.max(j);
                        }
                    }
                }
            }
            for k in row_min..=row_max {
                if c[k] > 0 {
                    c[k] = 0;
                    if k == i {
                        out_diag[i] = out_cols.len();
                    }
                    out_cols.push(k as u32);
                }
            }
            out_rows[i + 1] = out_cols.len();
        }
        (out_rows, out_cols, out_diag)
    }

    /// A sorted pattern with a stored diagonal and `per_row` random
    /// off-diagonals within `band` of it (or anywhere when `band == n`).
    fn random_pattern(
        n: usize,
        per_row: usize,
        band: usize,
        seed: u64,
    ) -> (Vec<usize>, Vec<u32>, Vec<usize>) {
        let mut x = seed;
        let mut next = || {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 33) as usize
        };
        let (mut rows, mut cols, mut diag) = (vec![0], Vec::new(), Vec::new());
        for i in 0..n {
            let mut r = vec![i];
            for _ in 0..per_row {
                let lo = i.saturating_sub(band);
                let hi = (i + band).min(n - 1);
                r.push(lo + next() % (hi - lo + 1));
            }
            r.sort_unstable();
            r.dedup();
            diag.push(cols.len() + r.iter().position(|&j| j == i).unwrap());
            cols.extend(r.iter().map(|&j| j as u32));
            rows.push(cols.len());
        }
        (rows, cols, diag)
    }

    #[test]
    fn fill_from_stored_entries_is_the_band_scan_pattern() {
        for (n, per_row, band, seed) in [
            (1, 0, 1, 1),
            (7, 2, 7, 2),
            (40, 3, 5, 3),
            (200, 6, 30, 4),
            (300, 4, 300, 5),
            (500, 10, 60, 6),
        ] {
            let mut p = random_pattern(n, per_row, band, seed);
            let mut q = p.clone();
            for level in 1..=3 {
                p = ilu1_pattern(n, &p.0, &p.1, &p.2);
                q = ilu1_pattern_band(n, &q.0, &q.1, &q.2);
                assert_eq!(p, q, "n {n} per_row {per_row} band {band} level {level}");
            }
        }
    }

    type Elmer = (Vec<usize>, Vec<u32>, Vec<usize>, Vec<f64>);

    /// Pivots inverted as before the split, on the diagonal slots.
    fn invert_on_slots(ld: &[usize], lv: &mut [f64]) {
        for &d in ld {
            lv[d] = if lv[d].abs() < AEPS { 1.0 } else { 1.0 / lv[d] };
        }
    }

    /// `ilu_n_with_values` as it factored into Elmer's storage before the split.
    #[allow(clippy::assign_op_pattern, clippy::identity_op)] // kept verbatim
    fn ilu_n_elmer_storage(a: &CsrMatrix<f64>, level: usize) -> Elmer {
        let values = &a.values;
        let p = pattern(a, true).unwrap();
        let n = p.n;
        let (lr, lc, ld) = ilu_n_pattern(&p, level);
        let mut lv = vec![0.0f64; lc.len()];
        let mut s = vec![0.0f64; n];
        let mut c = vec![false; n];
        for i in 0..n {
            for k in p.rows[i]..p.rows[i + 1] {
                s[p.cols[k] as usize] = values[k];
            }
            for k in lr[i]..lr[i + 1] {
                c[lc[k] as usize] = true;
            }
            for m in lr[i]..ld[i] {
                let k = lc[m] as usize;
                if s[k] == 0.0 {
                    continue;
                }
                let dk = lv[ld[k]];
                if dk.abs() > AEPS {
                    s[k] = s[k].elmer_div(dk);
                }
                for l in ld[k] + 1..lr[k + 1] {
                    let j = lc[l] as usize;
                    if c[j] {
                        s[j] = s[j] - s[k] * lv[l];
                    }
                }
            }
            for k in lr[i]..lr[i + 1] {
                let col = lc[k] as usize;
                lv[k] = s[col];
                s[col] = 0.0;
                c[col] = false;
            }
        }
        invert_on_slots(&ld, &mut lv);
        (lr, lc, ld, lv)
    }

    /// `ilut_with_values` as it factored into Elmer's storage before the split.
    #[allow(clippy::assign_op_pattern, clippy::identity_op)] // kept verbatim
    fn ilut_elmer_storage(a: &CsrMatrix<f64>, tol: f64) -> Elmer {
        let values = &a.values;
        let p = pattern(a, false).unwrap();
        let n = p.n;
        // The Fortran norm of a complex row runs over the interleaved (re, -im) reals.
        let row_norms: Vec<f64> = (0..n)
            .map(|i| {
                let mut comps = Vec::with_capacity(1 * (p.rows[i + 1] - p.rows[i]));
                for k in p.rows[i]..p.rows[i + 1] {
                    values[k].for_each_component(&mut |x| comps.push(x));
                }
                norm2(comps.into_iter())
            })
            .collect();

        let mut lr = vec![0usize; n + 1];
        let mut lc: Vec<u32> = Vec::new();
        let mut lv: Vec<f64> = Vec::new();
        let mut ld = vec![usize::MAX; n];
        let mut s = vec![0.0f64; n];
        let mut c = vec![false; n];
        for i in 0..n {
            for k in p.rows[i]..p.rows[i + 1] {
                let col = p.cols[k] as usize;
                c[col] = true;
                s[col] = values[k];
            }
            let row_min = p.cols[p.rows[i]] as usize;
            let mut row_max = p.cols[p.rows[i + 1] - 1] as usize;
            for k in row_min..i {
                if c[k] {
                    let dk = lv[ld[k]];
                    if dk.abs() > AEPS {
                        s[k] = s[k].elmer_div(dk);
                    }
                    for l in ld[k] + 1..lr[k + 1] {
                        let j = lc[l] as usize;
                        if !c[j] {
                            c[j] = true;
                            row_max = row_max.max(j);
                        }
                        s[j] = s[j] - s[k] * lv[l];
                    }
                }
            }
            let thresh = tol * row_norms[i];
            for k in row_min..=row_max {
                if c[k] {
                    let m = s[k].abs();
                    let keep = if <f64 as ElmerScalar>::DROP_INCLUSIVE {
                        m >= thresh
                    } else {
                        m > thresh
                    };
                    if keep || k == i {
                        if k == i {
                            ld[i] = lc.len();
                        }
                        lc.push(k as u32);
                        lv.push(s[k]);
                    }
                    s[k] = 0.0;
                    c[k] = false;
                }
            }
            if ld[i] == usize::MAX {
                panic!("singular row {i}");
            }
            lr[i + 1] = lc.len();
        }
        invert_on_slots(&ld, &mut lv);
        (lr, lc, ld, lv)
    }

    /// `CRS_LUSolve` and the transpose solve over Elmer's storage, as they
    /// ran before the split.
    fn solves_in_elmer_storage(f: &Ilu<f64>, b: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let (rows, cols, diag, vals) = f.crs();
        let n = f.n();
        let mut x = b.to_vec();
        for i in 0..n {
            x[i] = row_minus(x[i], &cols[rows[i]..diag[i]], &vals[rows[i]..diag[i]], &x);
        }
        for i in (0..n).rev() {
            let (lo, hi) = (diag[i] + 1, rows[i + 1]);
            x[i] = vals[diag[i]] * row_minus(x[i], &cols[lo..hi], &vals[lo..hi], &x);
        }
        let mut y = b.to_vec();
        for i in 0..n {
            let wi = y[i] * vals[diag[i]];
            y[i] = wi;
            for j in diag[i] + 1..rows[i + 1] {
                y[cols[j] as usize] -= vals[j] * wi;
            }
        }
        for i in (0..n).rev() {
            let zi = y[i];
            for j in rows[i]..diag[i] {
                y[cols[j] as usize] -= vals[j] * zi;
            }
        }
        (x, y)
    }

    #[test]
    fn split_factor_solves_as_elmer_storage() {
        for (n, per_row, band, seed) in [
            (1, 0, 1, 7),
            (60, 3, 8, 8),
            (400, 7, 40, 9),
            (300, 4, 300, 10),
        ] {
            let (row_ptr, col_idx, diag) = random_pattern(n, per_row, band, seed);
            let mut x = seed;
            let mut next = || {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (x >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            };
            let mut values: Vec<f64> = (0..col_idx.len()).map(|_| next()).collect();
            for &d in &diag {
                values[d] += 4.0 + per_row as f64;
            }
            let b: Vec<f64> = (0..n).map(|_| next()).collect();
            let a = CsrMatrix {
                nrows: n,
                ncols: n,
                row_ptr,
                col_idx,
                values,
                diag: None,
            };
            let factors = (0..3)
                .map(|level| Ilu::ilu_n(&a, level).unwrap())
                .chain([0.0, 0.05].map(|tol| Ilu::ilut(&a, tol).unwrap()));
            let before = (0..3)
                .map(|level| ilu_n_elmer_storage(&a, level))
                .chain([0.0, 0.05].map(|tol| ilut_elmer_storage(&a, tol)));
            for (k, (f, old)) in factors.zip(before).enumerate() {
                let (rows, cols, diag, vals) = f.crs();
                let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(
                    (&rows, &cols, &diag),
                    (&old.0, &old.1, &old.2),
                    "n {n} factor {k}"
                );
                assert_eq!(bits(&vals), bits(&old.3), "n {n} factor {k} values");
                assert_eq!(f.nnz(), cols.len());
                assert!((0..n).all(|i| cols[diag[i]] as usize == i
                    && cols[rows[i]..rows[i + 1]].windows(2).all(|w| w[0] < w[1])));
                let (want, want_t) = solves_in_elmer_storage(&f, &b);
                let (mut got, mut got_t) = (b.clone(), b.clone());
                f.solve_in_place(&mut got);
                f.solve_transpose_in_place(&mut got_t);
                assert_eq!(bits(&got), bits(&want), "n {n} factor {k}");
                assert_eq!(bits(&got_t), bits(&want_t), "n {n} factor {k} transpose");
            }
        }
    }

    /// Without extra rows the preconditioner matrix of an `Edge Basis`
    /// system is the identity; with one it keeps that row and column.
    #[test]
    fn null_edges_keep_only_the_extra_rows_and_columns() {
        let a = CsrMatrix {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 3, 5, 8],
            col_idx: vec![0, 1, 2, 0, 1, 0, 1, 2],
            values: vec![4.0, 1.0, 2.0, 1.0, 5.0, 2.0, 3.0, 6.0],
            diag: None,
        };
        let id = super::null_edges_matrix(&a, 0);
        assert_eq!((id.col_idx, id.values), (vec![0, 1, 2], vec![1.0; 3]));
        let m = super::null_edges_matrix(&a, 1);
        assert_eq!(m.row_ptr, vec![0, 2, 3, 6]);
        assert_eq!(m.col_idx, vec![0, 2, 1, 0, 1, 2]);
        assert_eq!(m.values, vec![1.0, 2.0, 1.0, 2.0, 3.0, 6.0]);
        assert_eq!(m.diag, Some(vec![0, 2, 5]));
    }
}
