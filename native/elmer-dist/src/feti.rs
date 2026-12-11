//! The FETI solver of `Linear System Solver = feti` (fem/src/Feti.F90): the
//! local (unsummed) matrices are solved on their own, Lagrange coefficients
//! tie the copies of every shared dof together, and a conjugate projected
//! gradient iteration (`FetiCPG`) finds the coefficients.
//!
//! Ported: one dof per node (the kernel of a floating subdomain is one
//! constant per connected piece, `FetiFloatingDomain`), the standard and the
//! total scheme (`Total Feti`, Dirichlet conditions by coefficients), the
//! kernel removed by pinned dofs or by coefficients (`Feti Fixing Using
//! L.C.`), the `B A B^T` preconditioner and the iterative projection
//! (`Feti CPG Projection Iterative`). Every other choice is refused by
//! [`FetiOptions::from_params`].

use elmer_core::{CsrMatrix, DirectSolver, LinalgError, LinearOperator, Params, SolveStats, SolveStatus};

use crate::exchange::Exchange;
use crate::layout::DofLayout;
use crate::{agree, DistError};

/// `FetiProject`'s tolerance in every call.
const PROJECTION_TOL: f64 = 1e-12;

/// What a FETI solve reads from the solver section.
#[derive(Clone, Debug, PartialEq)]
pub struct FetiOptions {
    /// `Total Feti`.
    pub total: bool,
    /// `Feti Fixing Using L.C.`.
    pub fixing_by_coefficients: bool,
    /// `Feti Preconditioning` (default on).
    pub precondition: bool,
    /// `Feti Kernel Tolerance`.
    pub kernel_tol: f64,
    /// `Feti Fixing Tolerance`.
    pub fixing_tol: f64,
    /// `Linear System Convergence Tolerance`.
    pub tol: f64,
    /// `Linear System Max Iterations`.
    pub max_iter: usize,
    /// `Linear System Residual Output` (0: silent).
    pub output: i32,
    /// `Linear System Abort Not Converged`.
    pub abort_not_converged: bool,
}

impl FetiOptions {
    /// The section's options; the parts of Feti.F90 that are not ported are
    /// refused.
    pub fn from_params(p: &dyn Params) -> Result<Self, LinalgError> {
        let refuse = |m: String| Err(LinalgError::Unsupported(format!("Linear System Solver = feti with {m}")));
        let word = |k: &str| p.string(k).map(|s| s.trim().to_ascii_lowercase());
        match word("Linear System Iterative Method") {
            Some(m) if m == "cpg" => {}
            m => return refuse(format!("Linear System Iterative Method = {} (only CPG)", m.unwrap_or_default())),
        }
        match word("Linear System Direct Method") {
            Some(m) if m == "umfpack" || m == "big umfpack" => {}
            m => return refuse(format!("Linear System Direct Method = {} (only umfpack)", m.unwrap_or_default())),
        }
        if p.logical("Feti CPG Projection Iterative") != Some(true) {
            return refuse("the direct coarse problem (Feti CPG Projection Iterative = False)".into());
        }
        for k in ["Feti Use As Preconditioner", "Feti dump system"] {
            if p.logical(k) == Some(true) {
                return refuse(k.into());
            }
        }
        if p.logical("Linear System Refactorize") == Some(false) {
            return refuse("Linear System Refactorize = False".into());
        }
        if p.integer("Linear System CPG Restart").is_some_and(|n| n > 0) {
            return refuse("Linear System CPG Restart".into());
        }
        let need = |k: &'static str| LinalgError::Unsupported(format!("Linear System Solver = feti without {k}"));
        Ok(FetiOptions {
            total: p.logical("Total Feti") == Some(true),
            fixing_by_coefficients: p.logical("Feti Fixing Using L.C.") == Some(true),
            precondition: p.logical("Feti Preconditioning").unwrap_or(true),
            kernel_tol: p.real("Feti Kernel Tolerance").unwrap_or(1.0e-9),
            fixing_tol: p.real("Feti Fixing Tolerance").unwrap_or(1.0e-6),
            tol: p
                .real("Linear System Convergence Tolerance")
                .ok_or_else(|| need("Linear System Convergence Tolerance"))?,
            max_iter: p
                .integer("Linear System Max Iterations")
                .ok_or_else(|| need("Linear System Max Iterations"))?
                .max(0) as usize,
            output: p.integer("Linear System Residual Output").unwrap_or(1),
            abort_not_converged: p.logical("Linear System Abort Not Converged") == Some(true),
        })
    }
}

/// The connectivity matrix `B` of this rank's coefficients, with the
/// messages of `FetiSendRecvIf` (`f = B b`) and `FetiSendRecvLC`
/// (`f = B^T b`).
struct Coefficients {
    /// The local dof of each coefficient.
    row: Vec<u32>,
    /// This rank's entry of each coefficient.
    own: Vec<f64>,
    /// `Bmat % RHS`: the value of a Dirichlet coefficient, else zero.
    rhs: Vec<f64>,
    /// The ranks that hold copies of dofs this rank owns.
    out: Vec<OutNeighbour>,
    /// `(owner, dofs)`: the dofs held here that `owner` owns.
    held: Vec<(usize, Vec<u32>)>,
}

struct OutNeighbour {
    rank: usize,
    /// Dofs in a message.
    len: usize,
    /// `(message position, coefficient, entry of B)`, by coefficient.
    terms: Vec<(u32, u32, f64)>,
}

impl Coefficients {
    /// `constrained` marks the Dirichlet dofs, left out of the interface
    /// conditions unless `total`; `conditions` are the Dirichlet
    /// coefficients the total scheme adds (`FetiAddDtoB`). Collective.
    fn new(
        comm: &dyn Exchange,
        layout: &DofLayout,
        constrained: &[bool],
        total: bool,
        conditions: &[(u32, f64)],
    ) -> Result<Self, DistError> {
        let keep = |i: u32| total || !constrained[i as usize];
        let held: Vec<(usize, Vec<u32>)> = layout
            .copies_in()
            .iter()
            .map(|(o, dofs)| (*o, dofs.iter().copied().filter(|&i| keep(i)).collect()))
            .filter(|(_, d): &(usize, Vec<u32>)| !d.is_empty())
            .collect();
        // The holders of each owned dof besides its owner, with the dof's
        // position in that holder's messages.
        let mut holders: Vec<Vec<(usize, u32)>> = vec![Vec::new(); layout.n_owned()];
        let mut out: Vec<OutNeighbour> = Vec::new();
        let mut kept: Vec<Vec<u64>> = vec![Vec::new(); layout.size()];
        for (rank, pos) in layout.copies_out() {
            let mut len = 0;
            for &p in pos {
                let i = layout.owned()[p as usize];
                if keep(i) {
                    holders[p as usize].push((out.len(), len));
                    kept[*rank].push(layout.gids()[i as usize]);
                    len += 1;
                }
            }
            if len > 0 {
                out.push(OutNeighbour { rank: *rank, len: len as usize, terms: Vec::new() });
            }
        }
        // Both sides of an interface must agree on what is on it.
        let mut mine: Vec<Vec<u64>> = vec![Vec::new(); layout.size()];
        for (o, dofs) in &held {
            mine[*o] = dofs.iter().map(|&i| layout.gids()[i as usize]).collect();
        }
        let theirs = comm.all_to_all_u64(&mine);
        let same = (0..layout.size()).all(|r| r == layout.rank() || theirs[r] == kept[r]);
        agree(comm, if same { Ok(()) } else { Err("FETI: the partitions disagree on the interface dofs".into()) })?;

        let (mut row, mut own) = (Vec::new(), Vec::new());
        for (p, h) in holders.iter().enumerate() {
            // Orthogonal connectivity of a dof with several copies
            // (Feti.F90:789-809): coefficient j ties copy j+1 to the mean
            // of the first j, the owner's copy being the first.
            for j in 1..=h.len() {
                let jj = j as f64;
                let val = 1.0 / (jj * (1.0 + 1.0 / jj).sqrt());
                let lc = row.len() as u32;
                row.push(layout.owned()[p]);
                own.push(val);
                for &(n, at) in &h[..j - 1] {
                    out[n].terms.push((at, lc, val));
                }
                let (n, at) = h[j - 1];
                out[n].terms.push((at, lc, -jj * val));
            }
        }
        let mut rhs = vec![0.0; row.len()];
        for &(i, v) in conditions {
            row.push(i);
            own.push(1.0);
            rhs.push(v);
        }
        Ok(Coefficients { row, own, rhs, out, held })
    }

    /// `FetiSendRecvIf`: `f = B b`. Collective.
    fn apply(&self, comm: &dyn Exchange, b: &[f64]) -> Vec<f64> {
        let send: Vec<(usize, Vec<f64>)> =
            self.held.iter().map(|(o, dofs)| (*o, dofs.iter().map(|&i| b[i as usize]).collect())).collect();
        let mut recv: Vec<(usize, Vec<f64>)> = self.out.iter().map(|o| (o.rank, vec![0.0; o.len])).collect();
        comm.exchange_f64(&send, &mut recv);
        let mut f: Vec<f64> = self.own.iter().zip(&self.row).map(|(c, &i)| c * b[i as usize]).collect();
        for (o, (_, v)) in self.out.iter().zip(&recv) {
            for &(at, lc, c) in &o.terms {
                f[lc as usize] += c * v[at as usize];
            }
        }
        f
    }

    /// `FetiSendRecvLC`: `f = B^T b`, over the `n` local dofs. Collective.
    fn apply_transposed(&self, comm: &dyn Exchange, n: usize, b: &[f64]) -> Vec<f64> {
        let mut f = vec![0.0; n];
        for ((&i, c), bi) in self.row.iter().zip(&self.own).zip(b) {
            f[i as usize] += c * bi;
        }
        let send: Vec<(usize, Vec<f64>)> = self
            .out
            .iter()
            .map(|o| {
                let mut v = vec![0.0; o.len];
                for &(at, lc, c) in &o.terms {
                    v[at as usize] += c * b[lc as usize];
                }
                (o.rank, v)
            })
            .collect();
        let mut recv: Vec<(usize, Vec<f64>)> = self.held.iter().map(|(o, d)| (*o, vec![0.0; d.len()])).collect();
        comm.exchange_f64(&send, &mut recv);
        for ((_, dofs), (_, v)) in self.held.iter().zip(&recv) {
            for (&i, x) in dofs.iter().zip(v) {
                f[i as usize] += x;
            }
        }
        f
    }
}

/// `FetiConnectedComponents`: the number of pieces of the matrix graph and
/// the piece (from 1) of every row; 0 for a row without off-diagonal
/// coupling, such as an eliminated Dirichlet dof.
pub fn connected_components(a: &CsrMatrix<f64>) -> (usize, Vec<u32>) {
    const COUPLED: u32 = u32::MAX;
    let entries = |i: usize| (a.row_ptr[i]..a.row_ptr[i + 1]).filter(|&k| a.values[k] != 0.0).map(|k| a.col_idx[k] as usize);
    let mut comp: Vec<u32> = (0..a.nrows).map(|i| if entries(i).any(|j| j != i) { COUPLED } else { 0 }).collect();
    let mut nc = 0;
    let mut stack = Vec::new();
    for i in 0..a.nrows {
        if comp[i] != COUPLED {
            continue;
        }
        nc += 1;
        comp[i] = nc;
        stack.push(i);
        while let Some(k) = stack.pop() {
            for j in entries(k) {
                if comp[j] == COUPLED {
                    comp[j] = nc;
                    stack.push(j);
                }
            }
        }
    }
    (nc as usize, comp)
}

/// `FetiMatrixNorm`: the infinity norm, 1 for a zero matrix.
fn matrix_norm(a: &CsrMatrix<f64>) -> f64 {
    let norm = (0..a.nrows)
        .map(|i| a.values[a.row_ptr[i]..a.row_ptr[i + 1]].iter().fold(0.0, |s, v| s + v.abs()))
        .fold(0.0, f64::max);
    if norm <= 0.0 {
        1.0
    } else {
        norm
    }
}

fn norm2(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |s, x| s + x * x).sqrt()
}

/// The kernel of one subdomain (`z`, one orthonormal vector per floating
/// piece) and the dof pinned in each piece (`FixInds`).
struct Kernel {
    z: Vec<Vec<f64>>,
    fix: Vec<usize>,
}

impl Kernel {
    /// `FetiFloatingDomain` for one dof per node, then the
    /// orthonormalization of `FetiCheckKernel`. `diag` is the scaling of the
    /// system, in which the constant is `1 / diag`.
    fn find(a: &CsrMatrix<f64>, diag: Option<&[f64]>, tol: f64) -> Self {
        let n = a.nrows;
        let (nc, comp) = connected_components(a);
        let anorm = matrix_norm(a);
        let mut z: Vec<Vec<f64>> = Vec::new();
        let mut fix = Vec::new();
        for c in 1..=nc as u32 {
            let mut v: Vec<f64> =
                (0..n).map(|j| if comp[j] == c { 1.0 / diag.map_or(1.0, |d| d[j]) } else { 0.0 }).collect();
            let h = norm2(&v);
            if h <= 0.0 {
                continue;
            }
            v.iter_mut().for_each(|x| *x /= h);
            let mut av = vec![0.0; n];
            a.apply(&v, &mut av);
            // A piece that carries a Dirichlet condition is not free.
            if norm2(&av) / anorm > tol {
                continue;
            }
            // MAXLOC: the first of the largest.
            let at = (1..n).fold(0, |m, j| if v[j].abs() > v[m].abs() { j } else { m });
            fix.push(at);
            z.push(v);
        }
        // Modified Gram-Schmidt. The pieces are disjoint, so only the
        // normalization can change anything.
        for v in &mut z {
            let nrm = norm2(v);
            v.iter_mut().for_each(|x| *x /= nrm);
        }
        Kernel { z, fix }
    }

    fn dim(&self) -> usize {
        self.z.len()
    }

    /// `FetiFixingUsable`: the smallest singular value of `z(:, FixInds)`.
    /// Each vector lives on its own piece, so that matrix is diagonal.
    fn fixing_usable(&self, tol: f64) -> bool {
        self.z.iter().zip(&self.fix).all(|(v, &i)| v[i].abs() > tol)
    }

    /// `MATMUL(u, z)`.
    fn combine(&self, n: usize, u: &[f64]) -> Vec<f64> {
        let mut p = vec![0.0; n];
        for (v, c) in self.z.iter().zip(u) {
            for (pj, vj) in p.iter_mut().zip(v) {
                *pj += c * vj;
            }
        }
        p
    }

    /// `MATMUL(z, q)`.
    fn project(&self, q: &[f64]) -> Vec<f64> {
        self.z.iter().map(|v| v.iter().zip(q).fold(0.0, |s, (a, b)| s + a * b)).collect()
    }
}

/// `CRS_SetSymmDirichlet(A, y, n, 0)` on the values: row and column `n`
/// zeroed, the diagonal one.
fn pin(a: &mut CsrMatrix<f64>, n: usize) {
    for k in a.row_ptr[n]..a.row_ptr[n + 1] {
        let i = a.col_idx[k] as usize;
        for j in a.row_ptr[i]..a.row_ptr[i + 1] {
            if a.col_idx[j] as usize == n {
                a.values[j] = 0.0;
            }
        }
    }
    for k in a.row_ptr[n]..a.row_ptr[n + 1] {
        a.values[k] = if a.col_idx[k] as usize == n { 1.0 } else { 0.0 };
    }
}

/// `[A z^T; z 0]` without stored zeros (Feti.F90:2627-2658).
fn bordered(a: &CsrMatrix<f64>, z: &[Vec<f64>]) -> CsrMatrix<f64> {
    let n = a.nrows;
    let (mut row_ptr, mut col_idx, mut values) = (vec![0usize], Vec::new(), Vec::new());
    for i in 0..n {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            if a.values[k] != 0.0 {
                col_idx.push(a.col_idx[k]);
                values.push(a.values[k]);
            }
        }
        for (j, v) in z.iter().enumerate() {
            if v[i] != 0.0 {
                col_idx.push((n + j) as u32);
                values.push(v[i]);
            }
        }
        row_ptr.push(values.len());
    }
    for v in z {
        for (i, &x) in v.iter().enumerate() {
            if x != 0.0 {
                col_idx.push(i as u32);
                values.push(x);
            }
        }
        row_ptr.push(values.len());
    }
    let nrows = n + z.len();
    CsrMatrix { nrows, ncols: nrows, row_ptr, col_idx, values, diag: None }
}

/// The local system with its kernel removed.
struct Subdomain<'a> {
    comm: &'a dyn Exchange,
    n: usize,
    coefficients: Coefficients,
    kernel: Kernel,
    /// Dofs pinned to zero in `matrix`; none when it is [`bordered`], with
    /// the kernel's coefficients after its `n` rows.
    pinned: Vec<usize>,
    matrix: CsrMatrix<f64>,
    direct: &'a dyn DirectSolver<f64>,
    /// `parallelreduction(nz, 2)`.
    max_kernel: usize,
}

impl Subdomain<'_> {
    /// `FetiDirectSolver`.
    fn solve(&self, b: &[f64]) -> Result<Vec<f64>, LinalgError> {
        let mut x = b[..self.n].to_vec();
        for &i in &self.pinned {
            x[i] = 0.0;
        }
        x.resize(self.matrix.nrows, 0.0);
        self.direct.solve_in_place(&mut x)?;
        x.truncate(self.n);
        Ok(x)
    }

    /// The check of the first local solve (Feti.F90:2216-2258): a kernel
    /// larger than the one found shows as a solution that does not solve.
    fn solve_checked(&self, b: &[f64]) -> Result<Vec<f64>, String> {
        if self.kernel.dim() == 0 {
            return self.solve(b).map_err(|e| e.to_string());
        }
        let mut t = b[..self.n].to_vec();
        for &i in &self.pinned {
            t[i] = 0.0;
        }
        t.resize(self.matrix.nrows, 0.0);
        let mut x = t.clone();
        self.direct.solve_in_place(&mut x).map_err(|e| e.to_string())?;
        let mut r = vec![0.0; x.len()];
        self.matrix.apply(&x, &mut r);
        for (ri, ti) in r.iter_mut().zip(&t) {
            *ri -= ti;
        }
        let (rn, bn) = (norm2(&r), norm2(&t));
        // A NaN residual is not a solution either.
        if bn > 0.0 && (rn.is_nan() || rn > 1.0e-6 * bn) {
            return Err(format!(
                "FetiDirectSolver: the local matrix was not solved: relative residual {:.5E}. Its kernel is most \
                 likely bigger than the {} modes found for it, which happens when a partition holds pieces joined at \
                 a single node or edge",
                rn / bn,
                self.kernel.dim()
            ));
        }
        x.truncate(self.n);
        Ok(x)
    }

    /// A local result every rank agrees on, so that no rank waits alone.
    fn together<T>(&self, r: Result<T, LinalgError>) -> Result<T, LinalgError> {
        agree(self.comm, r.map_err(|e| e.to_string())).map_err(to_linalg)
    }

    /// `FetiMV`: `B A^-1 B^T u`.
    fn operator(&self, u: &[f64]) -> Result<Vec<f64>, LinalgError> {
        let b = self.coefficients.apply_transposed(self.comm, self.n, u);
        let x = self.together(self.solve(&b))?;
        Ok(self.coefficients.apply(self.comm, &x))
    }

    /// `FetiPrec`: `B A B^T v`, with the fixed matrix.
    fn precondition(&self, v: &[f64]) -> Vec<f64> {
        let mut x = self.coefficients.apply_transposed(self.comm, self.n, v);
        x.resize(self.matrix.nrows, 0.0);
        let mut b = vec![0.0; self.matrix.nrows];
        self.matrix.apply(&x, &mut b);
        self.coefficients.apply(self.comm, &b[..self.n])
    }

    /// `SParDotProd`.
    fn dot(&self, x: &[f64], y: &[f64]) -> f64 {
        let mut s = [x.iter().zip(y).fold(0.0, |s, (a, b)| s + b * a)];
        self.comm.sum_f64(&mut s);
        s[0]
    }

    /// `SParNorm`.
    fn norm(&self, x: &[f64]) -> f64 {
        self.dot(x, x).sqrt()
    }

    /// `G u = B z^T u`.
    fn g(&self, u: &[f64]) -> Vec<f64> {
        self.coefficients.apply(self.comm, &self.kernel.combine(self.n, u))
    }

    /// `G^T u = z B^T u`.
    fn gt(&self, u: &[f64]) -> Vec<f64> {
        self.kernel.project(&self.coefficients.apply_transposed(self.comm, self.n, u))
    }

    /// `FCG`: `G^T G x = b` by conjugate gradients from `x = b`.
    fn coarse(&self, b: &[f64]) -> Vec<f64> {
        if self.norm(b) == 0.0 {
            return vec![0.0; b.len()];
        }
        let mut x = b.to_vec();
        let t = self.gt(&self.g(&x));
        let mut r: Vec<f64> = t.iter().zip(b).map(|(t, b)| -(t - b)).collect();
        let mut err = self.norm(&r);
        if err < PROJECTION_TOL {
            return x;
        }
        let mut s = r.clone();
        let mut prev = 0.0;
        for iter in 1..=500 {
            let rho = self.dot(&r, &r);
            if iter > 1 {
                let beta = rho / prev;
                for (si, ri) in s.iter_mut().zip(&r) {
                    *si = ri + beta * *si;
                }
            }
            prev = rho;
            let t = self.gt(&self.g(&s));
            let alpha = rho / self.dot(&s, &t);
            for (xi, si) in x.iter_mut().zip(&s) {
                *xi += alpha * si;
            }
            for (ri, ti) in r.iter_mut().zip(&t) {
                *ri -= alpha * ti;
            }
            err = self.norm(&r);
            if err < PROJECTION_TOL {
                break;
            }
        }
        // A NaN error has not converged either.
        if self.comm.rank() == 0 && (err.is_nan() || err >= PROJECTION_TOL) {
            println!("fcg not converged {err}");
        }
        x
    }

    /// `FetiProject(OP=0)`: `t = (I - G (G^T G)^-1 G^T) t`.
    fn project(&self, t: &mut [f64]) {
        if self.max_kernel == 0 {
            return;
        }
        let s = self.g(&self.coarse(&self.gt(t)));
        for (ti, si) in t.iter_mut().zip(&s) {
            *ti -= si;
        }
    }

    /// `FetiCPG`: the coefficients and the kernel amplitudes for the right
    /// hand side `b` of the coefficients and `f` of the local systems.
    fn cpg(&self, b: &[f64], f: &[f64], o: &FetiOptions) -> Result<(Vec<f64>, Vec<f64>, SolveStats), LinalgError> {
        let nz = self.kernel.dim();
        let done = |iterations, residual, status| SolveStats { iterations, residual, status };
        let mut x = vec![0.0; b.len()];
        let bnorm = self.norm(b);
        if bnorm == 0.0 {
            return Ok((x, vec![0.0; nz], done(0, 0.0, SolveStatus::Converged)));
        }
        // FetiProject(OP=1): the part of the solution the kernel fixes.
        if self.max_kernel > 0 {
            x = self.g(&self.coarse(&self.kernel.project(f)));
            x.iter_mut().for_each(|v| *v = -*v);
        }
        let residual = |x: &[f64]| -> Result<Vec<f64>, LinalgError> {
            Ok(self.operator(x)?.iter().zip(b).map(|(t, b)| -(t - b)).collect())
        };
        let mut r = residual(&x)?;
        self.project(&mut r);
        let (mut err0, mut iterations) = (self.norm(&r), 0);
        let mut err1 = err0 / bnorm;
        let show = |iter: usize, e0: f64, e1: f64| println!("{iter:>12} {e0:>24.16E} {e1:>24.16E}");
        if o.output != 0 && self.comm.rank() == 0 {
            println!("\n          iter     |ax-b|                    |ax-b|/b");
            println!("       --------------------------------------------------");
            show(0, err0, err1);
        }
        if err1 >= o.tol {
            let mut s: Vec<f64> = Vec::new();
            let mut prev = 0.0;
            for iter in 1..=o.max_iter {
                iterations = iter;
                let mut t = r.clone();
                if o.precondition {
                    t = self.precondition(&r);
                    self.project(&mut t);
                }
                let rho = self.dot(&r, &t);
                if iter == 1 {
                    s = t;
                } else {
                    let beta = rho / prev;
                    for (si, ti) in s.iter_mut().zip(&t) {
                        *si = ti + beta * *si;
                    }
                }
                prev = rho;
                let mut t = self.operator(&s)?;
                let alpha = rho / self.dot(&s, &t);
                for (xi, si) in x.iter_mut().zip(&s) {
                    *xi += alpha * si;
                }
                self.project(&mut t);
                for (ri, ti) in r.iter_mut().zip(&t) {
                    *ri -= alpha * ti;
                }
                err0 = self.norm(&r);
                err1 = err0 / bnorm;
                if o.output > 0 && iter % o.output as usize == 0 && self.comm.rank() == 0 {
                    show(iter, err0, err1);
                }
                if err1 < o.tol {
                    break;
                }
            }
        }
        // NaN counts as not converged.
        let converged = err1 < o.tol;
        if !converged {
            let msg = format!(
                "CPG did not converge in {} iterations: residual {err1:.5E} against a tolerance of {:.5E}",
                o.max_iter, o.tol
            );
            if o.abort_not_converged {
                return Err(LinalgError::Breakdown { method: "FetiCPG", detail: msg });
            }
            if self.comm.rank() == 0 {
                println!("WARNING:: FetiCPG: {msg}");
            }
        }
        // FetiProject(OP=2): the kernel amplitudes. Feti.F90:1448 leaves
        // before this when the first residual is below the tolerance; the
        // amplitudes are then whatever the work vector held, so they are
        // computed here in that case too.
        let alpha = if self.max_kernel > 0 { self.coarse(&self.gt(&residual(&x)?)) } else { Vec::new() };
        let status = if converged { SolveStatus::Converged } else { SolveStatus::MaxIterations };
        Ok((x, alpha, done(iterations, err1, status)))
    }
}

fn to_linalg(e: DistError) -> LinalgError {
    match e {
        DistError::Linalg(l) => l,
        other => LinalgError::Breakdown { method: "Feti", detail: other.to_string() },
    }
}

/// The rank-local pieces of a system for [`feti_solve`].
pub struct FetiSystem<'a> {
    /// The local matrix, unsummed at shared dofs, scaled by `diag`.
    pub a: &'a CsrMatrix<f64>,
    /// The local right hand side, likewise.
    pub b: &'a [f64],
    /// `A % DiagScaling`, when the system is scaled.
    pub diag: Option<&'a [f64]>,
    /// `A % ConstrainedDOF`: the eliminated Dirichlet dofs, every copy.
    pub constrained: &'a [bool],
    /// The Dirichlet conditions of the total scheme: local dof and value,
    /// each dof once, in the order `FetiAddDtoB` meets them.
    pub conditions: &'a [(u32, f64)],
}

/// `Feti` (Feti.F90:2453): solves the system whose rank-local pieces are
/// `sys` into `x`, over all local dofs. `direct` factors the local matrix.
/// Collective.
pub fn feti_solve(
    comm: &dyn Exchange,
    layout: &DofLayout,
    sys: &FetiSystem<'_>,
    o: &FetiOptions,
    direct: &mut dyn DirectSolver<f64>,
    x: &mut [f64],
) -> Result<SolveStats, LinalgError> {
    let n = layout.n_local();
    let sizes_ok = sys.a.nrows == n
        && sys.b.len() == n
        && x.len() == n
        && sys.constrained.len() == n
        && sys.diag.is_none_or(|d| d.len() == n)
        && sys.conditions.iter().all(|&(i, _)| (i as usize) < n);
    agree(comm, if sizes_ok { Ok(()) } else { Err(format!("FETI: vectors that do not fit {n} local dofs")) })
        .map_err(to_linalg)?;

    // FetiAddDtoB (Feti.F90:657): the value over `A % DiagScaling`. As in
    // Elmer it is not divided by the rhs scaling, so a nonzero value is only
    // met when the rhs is not scaled.
    let conditions: Vec<(u32, f64)> = if o.total {
        sys.conditions.iter().map(|&(i, v)| (i, sys.diag.map_or(v, |d| v / d[i as usize]))).collect()
    } else {
        Vec::new()
    };
    let coefficients = Coefficients::new(comm, layout, sys.constrained, o.total, &conditions).map_err(to_linalg)?;
    let kernel = Kernel::find(sys.a, sys.diag, o.kernel_tol);
    let nz = kernel.dim();
    let mut max_kernel = [nz as f64];
    comm.max_f64(&mut max_kernel);

    let with_border = nz > 0 && (o.fixing_by_coefficients || !kernel.fixing_usable(o.fixing_tol));
    let (matrix, pinned) = if with_border {
        (bordered(sys.a, &kernel.z), Vec::new())
    } else {
        let mut a = sys.a.clone();
        for &i in &kernel.fix {
            pin(&mut a, i);
        }
        (a, kernel.fix.clone())
    };
    agree(comm, direct.factor(&matrix).map_err(|e| e.to_string())).map_err(to_linalg)?;
    let sub = Subdomain {
        comm,
        n,
        coefficients,
        kernel,
        pinned,
        matrix,
        direct: &*direct,
        max_kernel: max_kernel[0] as usize,
    };

    // The right hand side of the coefficients: -B A^-1 b, plus the Dirichlet
    // values in the total scheme.
    let mut x0 = agree(comm, sub.solve_checked(sys.b)).map_err(to_linalg)?;
    x0.iter_mut().for_each(|v| *v = -*v);
    let mut y = sub.coefficients.apply(comm, &x0);
    if o.total {
        for (yi, r) in y.iter_mut().zip(&sub.coefficients.rhs) {
            *yi += r;
        }
    }
    let (lambda, alpha, stats) = sub.cpg(&y, sys.b, o)?;

    // x = A^-1 (b + B^T lambda) + z^T alpha.
    let mut t = sub.coefficients.apply_transposed(comm, n, &lambda);
    for (ti, bi) in t.iter_mut().zip(sys.b) {
        *ti += bi;
    }
    x.copy_from_slice(&sub.together(sub.solve(&t))?);
    if nz > 0 {
        for (xi, zi) in x.iter_mut().zip(&sub.kernel.combine(n, &alpha)) {
            *xi += zi;
        }
    }
    Ok(stats)
}
