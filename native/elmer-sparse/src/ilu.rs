//! Incomplete factorizations: `CRS_IncompleteLU`, `CRS_ComplexIncompleteLU`,
//! `CRS_ILUT`, `CRS_ComplexILUT`, the incomplete Cholesky branch and the
//! diagonal preconditioner, with the `CRS_LUSolve` triangular solves.
//!
//! Loop bodies are transliterations of CRSMatrix.F90 (lines 4065-5570) with
//! the same operation order, so factors and solves match the serial Fortran
//! build bit for bit. Factors are stored as Elmer stores them: strictly lower
//! multipliers, the upper part, and the *reciprocal* of the pivot on the
//! diagonal slot.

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
    rows: Vec<usize>,
    cols: Vec<u32>,
    diag: Vec<usize>,
    vals: Vec<T>,
    /// Level schedule of the triangular solves, built on the first
    /// threaded solve (`ilu_par`).
    sched: std::sync::OnceLock<crate::ilu_par::Schedule>,
}

/// Rows below which the triangular solves stay on one thread.
pub const PAR_MIN_ROWS: usize = 20_000;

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
        let mut lv = vec![T::zero(); lc.len()];
        let mut s = vec![T::zero(); n];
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
                if s[k] == T::zero() {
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
                s[col] = T::zero();
                c[col] = false;
            }
        }
        invert_pivots(&ld, &mut lv);
        Ok(Ilu {
            n,
            kind: Kind::Lu,
            rows: lr,
            cols: lc,
            diag: ld,
            vals: lv,
            sched: Default::default(),
        })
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

        let mut lr = vec![0usize; n + 1];
        let mut lc: Vec<u32> = Vec::new();
        let mut lv: Vec<T> = Vec::new();
        let mut ld = vec![usize::MAX; n];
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
                    let keep = if T::DROP_INCLUSIVE {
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
                    s[k] = T::zero();
                    c[k] = false;
                }
            }
            if ld[i] == usize::MAX {
                return Err(LinalgError::Singular(i));
            }
            lr[i + 1] = lc.len();
        }
        invert_pivots(&ld, &mut lv);
        Ok(Ilu {
            n,
            kind: Kind::Lu,
            rows: lr,
            cols: lc,
            diag: ld,
            vals: lv,
            sched: Default::default(),
        })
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
            sched: Default::default(),
        }
    }

    /// Order of the system.
    pub fn n(&self) -> usize {
        self.n
    }
    /// Stored factor entries (zero for the diagonal preconditioner).
    pub fn nnz(&self) -> usize {
        self.cols.len()
    }
    /// Row pointers of the factor pattern (`ILURows`, 0-based).
    pub fn row_ptr(&self) -> &[usize] {
        &self.rows
    }
    /// Column indices of the factor pattern (`ILUCols`, 0-based).
    pub fn col_idx(&self) -> &[u32] {
        &self.cols
    }
    /// Diagonal slots of the factor (`ILUDiag`, 0-based).
    pub fn diag_idx(&self) -> &[usize] {
        &self.diag
    }
    /// Factor values (`ILUValues`): reciprocal pivots on the diagonal slots.
    pub fn values(&self) -> &[T] {
        &self.vals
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
            Kind::Lu => lu_solve(self, b),
            Kind::Cholesky => cholesky_solve(self, b),
        }
    }

    /// `b <- M^-T b` (plain transpose, no conjugation).
    pub fn solve_transpose_in_place(&self, b: &mut [T]) {
        assert!(b.len() >= self.n, "rhs shorter than the system");
        match self.kind {
            Kind::Jacobi | Kind::Cholesky => self.solve_in_place(b),
            Kind::Lu => {
                for i in 0..self.n {
                    let wi = b[i] * self.vals[self.diag[i]];
                    b[i] = wi;
                    for j in self.diag[i] + 1..self.rows[i + 1] {
                        let c = self.cols[j] as usize;
                        b[c] = b[c] - self.vals[j] * wi;
                    }
                }
                for i in (0..self.n).rev() {
                    let zi = b[i];
                    for j in self.rows[i]..self.diag[i] {
                        let c = self.cols[j] as usize;
                        b[c] = b[c] - self.vals[j] * zi;
                    }
                }
            }
        }
    }
}

/// "Prescale the diagonal for the LU solve": pivots below `AEPS` become 1.
fn invert_pivots<T: ElmerScalar>(ld: &[usize], lv: &mut [T]) {
    for &d in ld {
        lv[d] = if lv[d].abs() < AEPS {
            T::one()
        } else {
            T::one().elmer_div(lv[d])
        };
    }
}

fn lu_solve<T: ElmerScalar>(f: &Ilu<T>, b: &mut [T]) {
    if f.n >= PAR_MIN_ROWS && T::lu_solve_threaded(f, b, crate::par::threads()) {
        return;
    }
    lu_solve_serial(f, b);
}

fn lu_solve_serial<T: ElmerScalar>(f: &Ilu<T>, b: &mut [T]) {
    let (rows, cols, diag, vals) = (&f.rows, &f.cols, &f.diag, &f.vals);
    for i in 0..f.n {
        b[i] = row_minus(b[i], &cols[rows[i]..diag[i]], &vals[rows[i]..diag[i]], b);
    }
    for i in (0..f.n).rev() {
        let (lo, hi) = (diag[i] + 1, rows[i + 1]);
        b[i] = vals[diag[i]] * row_minus(b[i], &cols[lo..hi], &vals[lo..hi], b);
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
            sched: Default::default(),
        })
    }
}

impl Ilu<f64> {
    /// [`Ilu::solve_in_place`] of an LU factor on `nt` threads by level
    /// schedule (`ilu_par`): bit for bit the serial solve. `false` (and
    /// `b` untouched) for one thread, a factor of another kind, or no pool.
    pub fn solve_in_place_threads(&self, b: &mut [f64], nt: usize) -> bool {
        if nt <= 1 || self.kind != Kind::Lu {
            return false;
        }
        assert!(b.len() >= self.n, "rhs shorter than the system");
        let sched = self
            .sched
            .get_or_init(|| crate::ilu_par::Schedule::new(&self.rows, &self.cols, &self.diag));
        let f = crate::ilu_par::Factor {
            rows: &self.rows,
            cols: &self.cols,
            diag: &self.diag,
            vals: &self.vals,
        };
        crate::ilu_par::lu_solve(&f, sched, b, nt)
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

#[cfg(test)]
mod tests {
    use super::ilu1_pattern;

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
}

#[cfg(test)]
mod par_tests {
    use super::*;
    use crate::ops::from_triplets;

    /// A nonsymmetric 7-point operator on an `m`^3 grid, rows in natural order.
    fn grid(m: usize) -> CsrMatrix<f64> {
        let id = |x: usize, y: usize, z: usize| x + m * (y + m * z);
        let mut t = Vec::new();
        for z in 0..m {
            for y in 0..m {
                for x in 0..m {
                    let i = id(x, y, z);
                    t.push((i, i as u32, 6.5 + (i % 7) as f64 * 0.1));
                    let nb = [
                        (x > 0).then(|| id(x - 1, y, z)),
                        (x + 1 < m).then(|| id(x + 1, y, z)),
                        (y > 0).then(|| id(x, y - 1, z)),
                        (y + 1 < m).then(|| id(x, y + 1, z)),
                        (z > 0).then(|| id(x, y, z - 1)),
                        (z + 1 < m).then(|| id(x, y, z + 1)),
                    ];
                    for (k, j) in nb.into_iter().flatten().enumerate() {
                        t.push((i, j as u32, -1.0 - 0.03 * k as f64 + 0.01 * (i % 5) as f64));
                    }
                }
            }
        }
        from_triplets(m * m * m, m * m * m, t)
    }

    #[test]
    fn threaded_lu_solve_is_bitwise_serial() {
        let a = grid(18);
        let n = a.nrows;
        let b: Vec<f64> = (0..n)
            .map(|i| ((i as f64) * 0.618).sin() * 1e3 / (1 + i % 11) as f64)
            .collect();
        for level in 0..3 {
            let ilu = Ilu::ilu_n(&a, level).unwrap();
            let sched = crate::ilu_par::Schedule::new(&ilu.rows, &ilu.cols, &ilu.diag);
            // ILU(2)'s fill chains this grid's rows into small levels only:
            // one serial step per sweep, which the solve must handle too.
            if level < 2 {
                assert!(sched.lower.steps() > 1 && sched.upper.steps() > 1);
                assert!(
                    sched.lower.shared.iter().any(|&s| s) && sched.lower.shared.iter().any(|&s| !s)
                );
            }
            let mut want = b.clone();
            lu_solve_serial(&ilu, &mut want);
            for nt in 2..9 {
                let mut got = b.clone();
                assert!(ilu.solve_in_place_threads(&mut got, nt));
                for i in 0..n {
                    assert_eq!(
                        got[i].to_bits(),
                        want[i].to_bits(),
                        "ILU({level}), {nt} threads, row {i}"
                    );
                }
            }
        }
        // One thread, or another kind of factor: left to the serial path.
        assert!(!Ilu::ilu_n(&a, 0)
            .unwrap()
            .solve_in_place_threads(&mut b.clone(), 1));
        assert!(!Ilu::<f64>::diagonal(&a).solve_in_place_threads(&mut b.clone(), 4));
    }
}
