//! `Linear System Complex` in a partitioned run: `SolveLinearSystem` with
//! `ScaleLinearSystem`'s complex diagonal, then `ParallelIter`'s complex
//! branch (`SolveHutiter`, SParIterSolver.F90:2649-2676).
//!
//! The matrix stays in Elmer's interleaved real form (row `2i` holds
//! `(re, -im)` of each complex entry) through the scaling and the split, as
//! Elmer keeps it. The Krylov method then runs on owned complex dofs:
//!
//! * the product is `SParCMatrixVector`: the local part against the inside
//!   block's complex view (`CRS_BlockComplexMatrixVectorMultiply`, four
//!   partial sums, bit for bit the scalar `CRS_ComplexMatrixVectorMultiply`),
//!   and each interface block's odd rows as one complex running sum per row
//!   (`SParCBuildIfBlocks`), sent as the `(re, im)` pair of its two rows;
//! * the inner products and the norm are `SParCDotProd` / `SParCNorm`
//!   (a sequential local sum, then the global one), which the methods do
//!   through the communicator;
//! * the preconditioner factors the inside block (`PrecValues` when the
//!   solver has them), as in serial, or is the p-multigrid cycle
//!   ([`crate::pmg`]).

use elmer_core::{normalize_key, CsrMatrix, LinearOperator, Logger, ParamMap, Params, SolveStatus, Value};
use elmer_dist::{rhs_round_trip, scaling_round_trip, DistCsr, DofLayout, Exchange};
use elmer_solver::elmer_eigen::Complex64;
use elmer_solver::linsys::{pair_up, solve_complex_iterative, solve_complex_iterative_with, to_complex};
use elmer_solver::SolverError;

use crate::backend::{dist_err, scaling_of, RankAlone};
use crate::context::RankContext;

/// One neighbour's interface block: its rank, complex row pointers, owned
/// complex columns and entries.
type IfBlock = (usize, Vec<usize>, Vec<u32>, Vec<Complex64>);

/// `SParCMatrixVector`'s view of a split interleaved matrix.
pub(crate) struct ComplexSplit {
    inside: CsrMatrix<Complex64>,
    /// Per row owner: complex rows (`row_ptr`), owned complex columns and
    /// the entries `CMPLX(Values(k), -Values(k+1))` of each block's odd rows.
    blocks: Vec<IfBlock>,
    /// Owned real positions the partial sums from each neighbour land on.
    recv: Vec<(usize, Vec<u32>)>,
}

impl ComplexSplit {
    /// The complex view of `m`, or why its interface rows do not pair up
    /// into complex rows (the interleaved structure Elmer's walk assumes).
    fn new(m: &DistCsr) -> Result<Self, String> {
        let inside = to_complex(m.inside()).map_err(|e| e.to_string())?;
        let mut blocks = Vec::new();
        for (rank, row_ptr, cols, vals) in m.interface_blocks() {
            let nrows = row_ptr.len() - 1;
            if !nrows.is_multiple_of(2) {
                return Err(format!("interface block for rank {rank}: {nrows} rows, not complex pairs"));
            }
            let mut rp = vec![0usize];
            let mut cc = Vec::new();
            let mut vv = Vec::new();
            for j in 0..nrows / 2 {
                let (lo, hi) = (row_ptr[2 * j], row_ptr[2 * j + 1]);
                if !(hi - lo).is_multiple_of(2) {
                    return Err(format!("interface block for rank {rank}: row {} has an odd number of entries", 2 * j));
                }
                for k in (lo..hi).step_by(2) {
                    if !cols[k].is_multiple_of(2) || cols[k + 1] != cols[k] + 1 {
                        return Err(format!("interface block for rank {rank}: columns {} {} are not a complex pair", cols[k], cols[k + 1]));
                    }
                    cc.push(cols[k] / 2);
                    vv.push(Complex64::new(vals[k], -vals[k + 1]));
                }
                rp.push(cc.len());
            }
            blocks.push((rank, rp, cc, vv));
        }
        let recv = m.interface_positions().to_vec();
        for (rank, pos) in &recv {
            let paired = pos.len().is_multiple_of(2)
                && pos.as_chunks::<2>().0.iter().all(|&[re, im]| re.is_multiple_of(2) && im == re + 1);
            if !paired {
                return Err(format!("interface rows from rank {rank} are not complex pairs"));
            }
        }
        Ok(ComplexSplit { inside, blocks, recv })
    }

    /// The owned-rows matrix in complex form.
    pub(crate) fn inside(&self) -> &CsrMatrix<Complex64> {
        &self.inside
    }

    /// `v = A u` on owned complex dofs. Collective.
    pub(crate) fn matvec(&self, ex: &dyn Exchange, u: &[Complex64], v: &mut [Complex64]) {
        let send: Vec<(usize, Vec<f64>)> = self
            .blocks
            .iter()
            .map(|(rank, rp, cc, vv)| {
                let mut part = Vec::with_capacity(2 * (rp.len() - 1));
                for j in 0..rp.len() - 1 {
                    let mut a = Complex64::new(0.0, 0.0);
                    for k in rp[j]..rp[j + 1] {
                        a += vv[k] * u[cc[k] as usize];
                    }
                    part.push(a.re);
                    part.push(a.im);
                }
                (*rank, part)
            })
            .collect();
        let mut recv: Vec<(usize, Vec<f64>)> = self.recv.iter().map(|(r, p)| (*r, vec![0.0; p.len()])).collect();
        // The local product defines v; the neighbours' partial sums add to
        // it through its real view.
        elmer_solver::crs_complex_matrix_vector_multiply(&self.inside, u, v);
        ex.exchange_f64(&send, &mut recv);
        for ((_, pos), (_, vals)) in self.recv.iter().zip(&recv) {
            for (&p, &x) in pos.iter().zip(vals) {
                let z = &mut v[p as usize / 2];
                if p.is_multiple_of(2) {
                    z.re += x;
                } else {
                    z.im += x;
                }
            }
        }
    }
}

struct ComplexOperator<'a> {
    split: &'a ComplexSplit,
    ex: &'a dyn Exchange,
}

impl LinearOperator<Complex64> for ComplexOperator<'_> {
    fn nrows(&self) -> usize {
        self.split.inside.nrows
    }

    fn ncols(&self) -> usize {
        self.split.inside.ncols
    }

    fn apply(&self, x: &[Complex64], y: &mut [Complex64]) {
        self.split.matvec(self.ex, x, y);
    }
}

/// `ScaleLinearSystem`'s complex diagonal (MatrixScaling.F90:170-200): the
/// diagonal entry's pair `(Values(j), Values(j+1))` of each odd row, summed
/// over the ranks holding the dof (`ParallelSumVector`), then
/// `1/SQRT(ABS(CMPLX(d, -d')))` for both rows of the pair. Collective.
fn complex_diagonal(ex: &dyn Exchange, layout: &DofLayout, a: &CsrMatrix<f64>) -> Vec<f64> {
    let n = a.nrows;
    let mut d = vec![0.0; n];
    for i in (0..n).step_by(2) {
        if let Some(j) = (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i) {
            d[i] = a.values[j];
            d[i + 1] = a.values.get(j + 1).copied().unwrap_or(0.0);
        }
    }
    layout.sum_shared(ex, &mut d);
    for i in (0..n).step_by(2) {
        let s = Complex64::new(d[i], -d[i + 1]).norm().sqrt();
        let f = if s > f64::MIN_POSITIVE { 1.0 / s } else { 1.0 };
        d[i] = f;
        d[i + 1] = f;
    }
    d
}

/// The owned circuit rows of a Circuit-preconditioned collection matrix
/// with `nrows` local rows: `(ExtraDOFs, ParallelDOFs)` of the inside
/// block, `None` without the Circuit preconditioner or extra rows. The
/// owned extra rows must be the last owned ones and all circuit rows
/// (no constraint rows besides them). One partition must own them all:
/// CircuitPrecCreate numbers a circuit column by its row's place among
/// the owned circuit rows (VankaCreate.F90:1019-1044), which a column
/// another partition owns does not have. Collective.
fn circuit_dofs(ex: &dyn Exchange, p: &ParamMap, layout: &DofLayout, nrows: usize) -> Result<Option<(usize, usize)>, SolverError> {
    let circuit = p.string("linear system preconditioning").is_some_and(|s| normalize_key(s) == "circuit");
    let extra = p.integer(elmer_solver::linsys::EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
    let cdofs = p.integer(elmer_solver::linsys::CIRCUIT_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
    if !circuit || extra == 0 {
        return Ok(None);
    }
    if extra != cdofs || extra > nrows {
        return Err(SolverError::Unsupported("the Circuit preconditioner with constraint rows besides the circuit rows in parallel".into()));
    }
    let nm = nrows - extra;
    let owned = layout.owned();
    let k = owned.iter().filter(|&&i| i as usize >= nm).count();
    if owned[owned.len() - k..].iter().any(|&i| (i as usize) < nm) {
        return Err(SolverError::fatal("CircuitPrecCreate", "owned circuit rows do not follow the owned system rows"));
    }
    let mut owners = [if k > 0 { 1.0 } else { 0.0 }];
    ex.sum_f64(&mut owners);
    if owners[0] > 1.0 {
        return Err(SolverError::Unsupported("the Circuit preconditioner with circuit rows owned by more than one partition".into()));
    }
    Ok(Some((k, k)))
}

/// [`elmer_solver::ComplexParallelSolve`] of a partitioned run. Collective.
#[allow(clippy::too_many_arguments)]
pub(crate) fn complex_solve(
    p: &ParamMap,
    a: &mut CsrMatrix<f64>,
    prec: Option<&[f64]>,
    ndeg: usize,
    p_degrees: Option<&[u32]>,
    b: &mut [f64],
    x: &mut [f64],
    nullify: bool,
    log: &dyn Logger,
) -> Result<bool, SolverError> {
    let ctx = RankContext::current()
        .ok_or_else(|| SolverError::NotWired("a complex linear system in parallel outside a partitioned run".into()))?;
    let ex: &dyn Exchange = &*ctx.ex;
    let layout = ctx.layout_of(a).map_err(dist_err)?;
    let kind = p.string("linear system solver").map(normalize_key).unwrap_or_default();
    if kind != "iterative" {
        return Err(SolverError::Unsupported(format!("Linear System Solver = {kind} with Linear System Complex in parallel")));
    }
    // Without the block view the local product follows `A % ndeg`
    // (CRS_ComplexMatrixVectorMultiply's dense-block branches).
    if p.logical("linear system block crs") == Some(false) {
        return Err(SolverError::Unsupported("Linear System Block CRS = False in parallel".into()));
    }
    let n = layout.n_local();
    if a.nrows != n || b.len() != n || x.len() != n || !n.is_multiple_of(2) {
        return Err(SolverError::fatal("SolveLinearSystem", format!("complex system of {} rows for {n} local dofs", a.nrows)));
    }
    log.info("SolveLinearSystem", "Assuming complex valued linear system", 6);
    // `Linear System Preconditioning = Multigrid`: MultigridPrec over
    // PMGSolve (`MG Method = p`, whose degrees the solver hands in).
    let multigrid = p.string("linear system preconditioning").is_some_and(|s| normalize_key(s) == "multigrid");
    let p_degrees = match (multigrid, p_degrees) {
        (false, _) => None,
        (true, Some(d)) => Some(d),
        (true, None) => {
            return Err(SolverError::Unsupported("Linear System Preconditioning = multigrid other than MG Method = p with Linear System Complex in parallel".into()))
        }
    };
    if p_degrees.is_some() && prec.is_some() {
        return Err(SolverError::Unsupported("p-multigrid with a preconditioning matrix".into()));
    }
    if nullify {
        x.fill(0.0);
    }

    // ScaleLinearSystem: matrix, PrecValues, rhs (by the norm of its summed
    // owned part) and the initial guess. The system's own matrix and rhs
    // take the scaling's round trip afterwards.
    let mut pv: Option<Vec<f64>> = prec.filter(|v| v.len() == a.values.len()).map(<[f64]>::to_vec);
    let mut asc = a.clone();
    let mut bsc = b.to_vec();
    if scaling_of(p) && p.logical("linear system row equilibration") == Some(true) {
        return Err(SolverError::Unsupported("Linear System Row Equilibration with Linear System Complex in parallel".into()));
    }
    let scaling = if scaling_of(p) && p.string("linear system scaling method").is_none_or(|m| normalize_key(m) == "diagonal") {
        let d = complex_diagonal(ex, &layout, a);
        for i in 0..n {
            for k in asc.row_ptr[i]..asc.row_ptr[i + 1] {
                let f = d[i] * d[asc.col_idx[k] as usize];
                asc.values[k] *= f;
                if let Some(pv) = pv.as_mut() {
                    pv[k] *= f;
                }
            }
        }
        for (bi, di) in bsc.iter_mut().zip(&d) {
            *bi *= di;
        }
        let summed = layout.sum_to_owned(ex, &bsc);
        let mut s = [summed.iter().map(|v| v * v).sum::<f64>()];
        ex.sum_f64(&mut s);
        let bnorm = s[0].sqrt();
        let rhs_scaling = if bnorm < f64::MIN_POSITIVE.sqrt() {
            1.0
        } else {
            bsc.iter_mut().for_each(|bi| *bi /= bnorm);
            bnorm
        };
        for (xi, di) in x.iter_mut().zip(&d) {
            *xi /= di * rhs_scaling;
        }
        Some((d, rhs_scaling))
    } else if p.string("linear system scaling method").is_some_and(|m| normalize_key(m) != "diagonal") {
        return Err(SolverError::Unsupported("Linear System Scaling Method other than diagonal with Linear System Complex in parallel".into()));
    } else {
        None
    };

    // SplitMatrix: the values and the PrecValues summed alike. The inside
    // matrix keeps the matrix's ndeg (SParIterSolver.F90:857) for the real
    // product of the p-multigrid residual.
    let m = DistCsr::from_local(ex, &layout, &asc).map_err(dist_err)?.with_ndeg(ndeg);
    let split = ComplexSplit::new(&m);
    let mut flag = [if split.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut flag);
    let split = match split {
        Err(e) => return Err(SolverError::Unsupported(format!("complex linear system in parallel: {e}"))),
        Ok(_) if flag[0] != 0.0 => return Err(SolverError::Unsupported("complex linear system in parallel: another rank's split".into())),
        Ok(s) => s,
    };
    let unshared = ctx.nothing_shared(a);
    let pmg = match p_degrees {
        None => None,
        Some(_) if unshared => return Err(SolverError::Unsupported("p-multigrid on a matrix with nothing shared in parallel".into())),
        Some(d) => {
            let Some(gi) = ctx.ginterface_of(a) else {
                return Err(SolverError::Unsupported("p-multigrid in parallel on a matrix without GInterface".into()));
            };
            Some(crate::pmg::build(p, ex, &layout, &m, &split, &asc, d, &gi)?)
        }
    };
    let prec_inside = match &pv {
        Some(v) => {
            let pm = CsrMatrix { values: v.clone(), ..asc.clone() };
            let pd = DistCsr::from_local(ex, &layout, &pm).map_err(dist_err)?;
            to_complex(pd.inside())?
        }
        None => split.inside.clone(),
    };
    // `Linear System Preconditioning = Circuit` (CircuitPrecCreate and
    // CircuitPrecComplex, VankaCreate.F90:845, :758) on the inside block:
    // the ILU(n) of the block, then on the partition that owns circuit
    // rows the direct solve of their circuit block. That block is the
    // owner's entries summed with the other partitions' (CircuitPrecCreate's
    // exchange, :884-998), as the split's inside block has them, and the
    // circuit rows are the inside block's last (`InsideMatrix % ExtraDOFs`,
    // SParIterSolver.F90:2566-2575).
    let circuit_p;
    let p = match circuit_dofs(ex, p, &layout, a.nrows)? {
        Some((extra, cdofs)) => {
            if pv.is_some() {
                return Err(SolverError::Unsupported("the Circuit preconditioner with Linear System Preconditioning values".into()));
            }
            let mut q = p.clone();
            q.insert(elmer_solver::linsys::EXTRA_DOFS_KEY, Value::Integer(vec![extra as i32]));
            q.insert(elmer_solver::linsys::CIRCUIT_DOFS_KEY, Value::Integer(vec![cdofs as i32]));
            circuit_p = q;
            &circuit_p
        }
        // The `Edge Basis` ILU (IterSolve.F90:1136-1200) keeps the rows of
        // `InsideMatrix % ExtraDOFs`: this partition's own extra rows.
        None if p.logical("edge basis") == Some(true) && p.integer(elmer_solver::linsys::EXTRA_DOFS_KEY).is_some_and(|e| e > 0) => {
            let extra = p.integer(elmer_solver::linsys::EXTRA_DOFS_KEY).map_or(0, |e| e.max(0) as usize);
            let nm = a.nrows.saturating_sub(extra);
            let k = layout.owned().iter().filter(|&&i| i as usize >= nm).count();
            let mut q = p.clone();
            q.insert(elmer_solver::linsys::EXTRA_DOFS_KEY, Value::Integer(vec![k as i32]));
            circuit_p = q;
            &circuit_p
        }
        None => p,
    };
    let b_own = pair_up(&layout.sum_to_owned(ex, &bsc));
    let mut x_own = pair_up(&layout.gather_owned(x));
    let op = ComplexOperator { split: &split, ex };
    // SolveCore.F90:1644-1660: with nothing shared the serial IterSolver
    // runs on each rank's own system (the inside block is all of it, and
    // the product exchanges nothing), with the rank's own norms.
    let alone = RankAlone(ex.rank());
    let comm: &dyn elmer_core::Communicator = if unshared { &alone } else { ex };
    let stats = match &pmg {
        Some(m) => solve_complex_iterative_with(p, &op, m, &b_own, &mut x_own, log, comm),
        None => solve_complex_iterative(p, &op, &prec_inside, &b_own, &mut x_own, log, comm),
    };
    let mut r = stats.and_then(|stats| {
        // IterSolve.F90:1652-1659.
        let abort = p.logical("linear system abort not converged").unwrap_or(true);
        if abort && matches!(stats.status, SolveStatus::MaxIterations | SolveStatus::Diverged) {
            return Err(SolverError::fatal("IterSolve", "Numerical Error: Too many iterations were needed."));
        }
        Ok(stats)
    });
    if unshared {
        // One rank's Fatal ends the run on all of them.
        let mut any = [if r.is_err() { 1.0 } else { 0.0 }];
        ex.max_f64(&mut any);
        if any[0] != 0.0 && r.is_ok() {
            r = Err(SolverError::fatal("IterSolve", "Numerical Error: failed on another rank."));
        }
    }
    let xr: Vec<f64> = x_own.iter().flat_map(|z| [z.re, z.im]).collect();
    layout.owned_to_local(ex, &xr, x);
    if let Some((d, rhs_scaling)) = scaling {
        for (xi, di) in x.iter_mut().zip(&d) {
            // BackScaleLinearSystem: x * Diag * RhsScaling, left to right.
            *xi = *xi * di * rhs_scaling;
        }
        scaling_round_trip(a, &d);
        rhs_round_trip(b, &d, rhs_scaling);
    }
    r.map(|_| true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_dist::ThreadComm;

    /// The inside block's circuit rows: the owned ones among the extra
    /// rows, all on the owner of the circuit unknowns (rank 0 here), none
    /// on the other rank; nothing without the Circuit preconditioner.
    #[test]
    fn owned_circuit_rows_of_the_inside_block() {
        let out = ThreadComm::run(2, |c| {
            let me = elmer_core::Communicator::rank(c);
            // Two system rows each (one shared), then four circuit rows
            // every rank holds, owned by rank 0.
            let gid = if me == 0 { vec![0, 1, 10, 11, 12, 13] } else { vec![1, 2, 10, 11, 12, 13] };
            let owner = if me == 0 { vec![0; 6] } else { vec![0, 1, 0, 0, 0, 0] };
            let layout = DofLayout::new(c, gid, owner).unwrap();
            let mut p = ParamMap::new();
            p.insert("Linear System Preconditioning", Value::Str("Circuit".into()));
            p.insert(elmer_solver::linsys::EXTRA_DOFS_KEY, Value::Integer(vec![4]));
            p.insert(elmer_solver::linsys::CIRCUIT_DOFS_KEY, Value::Integer(vec![4]));
            let with = circuit_dofs(c, &p, &layout, 6).unwrap();
            p.insert("Linear System Preconditioning", Value::Str("ILU2".into()));
            (with, circuit_dofs(c, &p, &layout, 6).unwrap())
        });
        assert_eq!(out[0], (Some((4, 4)), None));
        assert_eq!(out[1], (Some((0, 0)), None));
    }
}
