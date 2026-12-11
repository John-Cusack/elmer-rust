//! The inner solves of a block system with harmonic blocks: `SolveLinearSystem(
//! A, btmp, x, ..., ASolver )` (SolveCore.F90:1186) as BlockMatrixPrec calls
//! it (BlockSolve.F90:4070-4078) on a block whose `A % COMPLEX` may be true.
//!
//! The block's own matrix is scaled and scaled back in place
//! (`ScaleLinearSystemDiagonal`, MatrixScaling.F90:122, with the complex
//! branch's one factor per pair; `BackScaleLinearSystemDiagonal`, :690), so
//! the rounding of the round trip stays in the matrix the outer iteration
//! multiplies with. A direct solve is UMFPACK's of the interleaved real
//! matrix (`UMFPack_SolveSystem`, DirectSolve.F90:309, has no complex form);
//! an iterative one runs in complex arithmetic on the block view of the odd
//! rows (`CRS_BuildBlockCRS`, CRSMatrix.F90:2460).
//!
//! BlockMatrixPrec ends with `Linear System Refactorize = False` in the
//! section of the solver doing the block solve (BlockSolve.F90:4189): the
//! first block keeps its ILU or factorization from its first solve. The
//! blocks of the other solvers read their own sections and are factored
//! anew from the drifted matrix at each sweep.

use num_complex::Complex64;

use elmer_block::{BlockError, InnerSolver, InnerStats};
use elmer_core::{CsrMatrix, ParamMap, Params};

use crate::block_own::to_block_error;
use crate::error::SolverError;

/// See the module documentation. Block 0 is the block solve's own solver.
pub(crate) struct HarmonicInner<'a> {
    linear: &'a crate::LinearSolverRegistry,
    simulation: &'a ParamMap,
    log: &'a dyn elmer_core::Logger,
    comm: &'a dyn elmer_core::Communicator,
    global_abort: bool,
    /// `A % ndeg` of each block's matrix, 0 for one without it.
    ndeg: Vec<usize>,
    /// `A % COMPLEX` of each block's matrix.
    complex: Vec<bool>,
    kept: Vec<Kept>,
}

/// What a block's matrix keeps from one solve to the next.
#[derive(Default)]
struct Kept {
    /// `A % CILUValues`.
    complex_ilu: Option<Box<dyn elmer_core::Preconditioner<Complex64> + Send>>,
    /// `A % ILUValues`.
    ilu: crate::solver::PrecondCache,
    /// `A % UMFPack_Numeric`.
    umfpack: Option<Box<dyn elmer_core::DirectSolver<f64> + Send>>,
}

impl<'a> HarmonicInner<'a> {
    pub fn new(
        linear: &'a crate::LinearSolverRegistry,
        simulation: &'a ParamMap,
        log: &'a dyn elmer_core::Logger,
        comm: &'a dyn elmer_core::Communicator,
        global_abort: bool,
        ndeg: Vec<usize>,
        complex: Vec<bool>,
    ) -> Self {
        let kept = complex.iter().map(|_| Kept::default()).collect();
        HarmonicInner { linear, simulation, log, comm, global_abort, ndeg, complex, kept }
    }

    fn solve_block(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &mut CsrMatrix<f64>,
        b: &mut [f64],
        x: &mut [f64],
    ) -> Result<(), SolverError> {
        const CALLER: &str = "SolveLinearSystem";
        for k in ["linear system normalize guess", "linear system skip mask", "linear system use hypre", "linear system use rocalution"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("{k} in a harmonic block system")));
            }
        }
        // SolveCore.F90:1253-1262.
        let complex = if p.logical("linear system skip complex") == Some(true) {
            false
        } else {
            p.logical("linear system complex").unwrap_or(self.complex[block])
        };
        self.complex[block] = complex;
        // SolveCore.F90:1502-1527.
        let bnorm = b.iter().fold(0.0, |s, v| s + v * v).sqrt();
        if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
            self.log.info(CALLER, "Solution trivially zero!", 5);
            x.fill(0.0);
            return Ok(());
        }
        let nullify = p.logical("linear system nullify guess") == Some(true);
        let kind = p
            .string("linear system solver")
            .map(elmer_core::normalize_key)
            .ok_or_else(|| SolverError::fatal(CALLER, "Give \"Linear System Solver\", e.g. \"iterative\" or \"direct\""))?;
        if p.logical("no precondition recompute") == Some(true)
            || p.integer("linear system precondition recompute").is_some_and(|n| n > 1)
        {
            return Err(SolverError::Unsupported("Precondition Recompute keywords in a harmonic block system".into()));
        }
        let keep = block == 0 || p.logical("linear system refactorize") == Some(false);
        if !keep {
            self.kept[block] = Kept::default();
        }
        let kept = &mut self.kept[block];
        let iterative = match kind.as_str() {
            "iterative" => true,
            "direct" if p.string("linear system direct method").is_some_and(elmer_umfpack::is_umfpack_method) => false,
            other => {
                return Err(SolverError::Unsupported(format!("Linear System Solver = {other} (other than UMFPACK) in a harmonic block system")))
            }
        };
        if iterative && !complex {
            // The real solve, in place on the block's matrix.
            let ilu = elmer_core::normalize_key(p.string("linear system preconditioning").unwrap_or("none")).starts_with("ilu");
            let env = crate::solver::BlockEnv {
                dofs: 1,
                ndeg: self.ndeg[block],
                simulation: self.simulation,
                schur: None,
                multigrid: None,
                alias: None,
                precond: ilu.then_some(&kept.ilu),
                prec_values: None,
                limits: None,
                p_degrees: None,
                vanka: None,
            };
            let q = crate::linsys::without_precond_reuse(p);
            let converged = crate::solver::solve_linear(self.linear, &env, &q, a, b, x, bnorm, nullify, self.log, self.comm)?;
            return self.check_converged(p, converged);
        }
        let scale = p.logical("linear system skip scaling") != Some(true) && p.logical("linear system scaling").unwrap_or(true);
        let diag = if scale {
            let method = if p.logical("linear system row equilibration") == Some(true) {
                "row equilibration"
            } else {
                p.string("linear system scaling method").unwrap_or("diagonal")
            };
            if !matches!(elmer_sparse::ScalingMethod::from_keyword(method)?, elmer_sparse::ScalingMethod::Diagonal) {
                return Err(SolverError::Unsupported(format!("Linear System Scaling Method = {method} in a harmonic block system")));
            }
            Some(diagonal_scaling(a, complex)?)
        } else {
            None
        };
        let mut rhs_scaling = 1.0;
        if let Some(d) = &diag {
            rhs_scaling = scale_in_place(a, b, x, d, bnorm != 0.0);
        }
        if nullify {
            x.fill(0.0);
        }
        let r = if iterative {
            self.log.info(CALLER, "Assuming complex valued linear system", 6);
            complex_iterative(p, a, &mut kept.complex_ilu, b, x, self.log, self.comm)
        } else {
            umfpack(p, a, &mut kept.umfpack, b, x).map(|_| true)
        };
        if let Some(d) = &diag {
            scale_back_in_place(a, b, x, d, rhs_scaling);
        }
        self.check_converged(p, r?)
    }

    /// IterSolve.F90:1640-1660.
    fn check_converged(&self, p: &ParamMap, converged: bool) -> Result<(), SolverError> {
        if !converged && p.logical("linear system abort not converged").unwrap_or(true) && self.global_abort {
            return Err(SolverError::Numerical { caller: "IterSolve".into(), msg: "Too many iterations were needed.".into() });
        }
        Ok(())
    }
}

impl InnerSolver for HarmonicInner<'_> {
    fn solve(&mut self, block: usize, p: &ParamMap, a: &CsrMatrix<f64>, b: &[f64], x: &mut [f64]) -> Result<InnerStats, BlockError> {
        let (mut a, mut b) = (a.clone(), b.to_vec());
        self.solve_in_place(block, p, &mut a, &mut b, x)
    }

    fn solve_in_place(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &mut CsrMatrix<f64>,
        b: &mut [f64],
        x: &mut [f64],
    ) -> Result<InnerStats, BlockError> {
        self.solve_block(block, p, a, b, x).map_err(to_block_error)?;
        Ok(InnerStats { iterations: 0, residual: 0.0 })
    }
}

/// IterSolver of a complex matrix: the Krylov method on its block view,
/// preconditioned by `ilu`, made from the matrix when there is none.
fn complex_iterative(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    ilu: &mut Option<Box<dyn elmer_core::Preconditioner<Complex64> + Send>>,
    b: &[f64],
    x: &mut [f64],
    log: &dyn elmer_core::Logger,
    comm: &dyn elmer_core::Communicator,
) -> Result<bool, SolverError> {
    if p.logical("linear system block crs") == Some(false) {
        return Err(SolverError::Unsupported("Linear System Block CRS = False in a harmonic block system".into()));
    }
    let ac = crate::linsys::to_complex(a)?;
    // CRS_ComplexDiagPrecondition reads the matrix at each solve.
    if elmer_core::normalize_key(p.string("linear system preconditioning").unwrap_or("none")) == "diagonal" {
        *ilu = None;
    }
    let m = match ilu {
        Some(m) => m,
        None => ilu.insert(crate::linsys::complex_precond(&crate::linsys::without_precond_reuse(p), &ac, log)?),
    };
    let bc = crate::linsys::pair_up(b);
    let mut xc = crate::linsys::pair_up(x);
    let stats = crate::linsys::solve_complex_iterative_with(p, &crate::matvec::ElmerComplexMatvec::new(&ac), &**m, &bc, &mut xc, log, comm)?;
    for (v, z) in x.as_chunks_mut::<2>().0.iter_mut().zip(&xc) {
        v[0] = z.re;
        v[1] = z.im;
    }
    Ok(matches!(stats.status, elmer_core::SolveStatus::Converged))
}

/// `UMFPack_SolveSystem` of the interleaved real matrix.
fn umfpack(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    numeric: &mut Option<Box<dyn elmer_core::DirectSolver<f64> + Send>>,
    b: &[f64],
    x: &mut [f64],
) -> Result<(), SolverError> {
    let lu = match numeric {
        Some(lu) => lu,
        None => {
            let mut lu = crate::linsys::direct(p)?;
            lu.factor(a)?;
            numeric.insert(lu)
        }
    };
    let mut y = b.to_vec();
    lu.solve_in_place(&mut y)?;
    x.copy_from_slice(&y);
    Ok(())
}

/// `Diag` of ScaleLinearSystemDiagonal, one factor per row; for a complex
/// matrix both rows of a pair get `1 / sqrt|A(i,i)|`.
fn diagonal_scaling(a: &CsrMatrix<f64>, complex: bool) -> Result<Vec<f64>, SolverError> {
    use elmer_sparse::ElmerScalar;
    if !complex {
        return Ok(f64::diagonal_scaling(a));
    }
    let d = Complex64::diagonal_scaling(&crate::linsys::to_complex(a)?);
    Ok(d.into_iter().flat_map(|v| [v, v]).collect())
}

/// MatrixScaling.F90:253-361: `A(i,j) * (D(i) * D(j))`, `b D / |b D|`
/// (with `rhs`) and `x / (D |b D|)`. Returns `A % RhsScaling`.
fn scale_in_place(a: &mut CsrMatrix<f64>, b: &mut [f64], x: &mut [f64], d: &[f64], rhs: bool) -> f64 {
    for i in 0..a.nrows {
        for j in a.row_ptr[i]..a.row_ptr[i + 1] {
            a.values[j] *= d[i] * d[a.col_idx[j] as usize];
        }
    }
    b.iter_mut().zip(d).for_each(|(b, d)| *b *= d);
    let mut scaling = 1.0;
    if rhs {
        let bnorm = b.iter().fold(0.0, |s, v| s + v * v).sqrt();
        if bnorm >= f64::MIN_POSITIVE.sqrt() {
            scaling = bnorm;
            b.iter_mut().for_each(|b| *b /= bnorm);
        }
    }
    x.iter_mut().zip(d).for_each(|(x, d)| *x /= d * scaling);
    scaling
}

/// MatrixScaling.F90:716-739: `x D |b|`, `b / D |b|` and `A(i,j) / (D(i) D(j))`.
fn scale_back_in_place(a: &mut CsrMatrix<f64>, b: &mut [f64], x: &mut [f64], d: &[f64], scaling: f64) {
    x.iter_mut().zip(d).for_each(|(x, d)| *x = *x * d * scaling);
    b.iter_mut().zip(d).for_each(|(b, d)| *b = *b / d * scaling);
    for i in 0..a.nrows {
        for j in a.row_ptr[i]..a.row_ptr[i + 1] {
            a.values[j] /= d[i] * d[a.col_idx[j] as usize];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One complex 2x2 system `[4+2i, 1; 1, 9i]`, interleaved.
    fn system() -> CsrMatrix<f64> {
        let z = [[(4.0, 2.0), (1.0, 0.0)], [(1.0, 0.0), (0.0, 9.0)]];
        let mut a = CsrMatrix { nrows: 4, ncols: 4, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for row in z {
            for part in 0..2 {
                for (j, (re, im)) in row.into_iter().enumerate() {
                    a.col_idx.extend([2 * j as u32, 2 * j as u32 + 1]);
                    a.values.extend(if part == 0 { [re, -im] } else { [im, re] });
                }
                a.row_ptr.push(a.values.len());
            }
        }
        a.diag = Some(vec![0, 5, 10, 15]);
        a
    }

    fn section(direct: bool) -> ParamMap {
        let mut p = ParamMap::new();
        let mut put = |k: &str, v: elmer_core::Value| p.insert(k, v);
        if direct {
            put("Linear System Solver", elmer_core::Value::Str("direct".into()));
            put("Linear System Direct Method", elmer_core::Value::Str("umfpack".into()));
        } else {
            put("Linear System Solver", elmer_core::Value::Str("iterative".into()));
            put("Linear System Iterative Method", elmer_core::Value::Str("bicgstabl".into()));
            put("Linear System Preconditioning", elmer_core::Value::Str("ilu0".into()));
            put("Linear System Max Iterations", elmer_core::Value::Integer(vec![50]));
            put("Linear System Convergence Tolerance", elmer_core::Value::real(1.0e-12));
        }
        p
    }

    /// Both methods solve the complex system, in complex scaling, and leave
    /// the matrix and the right-hand side back in their own scale.
    #[test]
    fn solves_a_complex_block_in_place() {
        let a0 = system();
        let want = [1.0, -2.0, 0.5, 3.0];
        let mut b0 = vec![0.0; 4];
        elmer_sparse::spmv(&a0, &want, &mut b0);
        let registry = crate::linsys::elmer_registry();
        let sim = ParamMap::new();
        for direct in [false, true] {
            let mut inner = HarmonicInner::new(
                &registry,
                &sim,
                &elmer_core::NullLogger,
                &elmer_core::SerialComm,
                true,
                vec![2],
                vec![true],
            );
            let (mut a, mut b) = (a0.clone(), b0.clone());
            // Twice: the second solve uses the kept factorization.
            for _ in 0..2 {
                let mut x = vec![0.0; 4];
                inner.solve_in_place(0, &section(direct), &mut a, &mut b, &mut x).unwrap();
                for (x, w) in x.iter().zip(want) {
                    assert!((x - w).abs() < 1e-9, "{x} {w}");
                }
            }
            for (v, w) in a.values.iter().zip(&a0.values).chain(b.iter().zip(&b0)) {
                assert!((v - w).abs() <= 1e-14 * w.abs(), "{v} {w}");
            }
        }
    }

    #[test]
    fn complex_scaling_is_one_factor_per_pair() {
        let d = diagonal_scaling(&system(), true).unwrap();
        assert_eq!(d[0], d[1]);
        assert_eq!(d[0], 1.0 / 20.0f64.sqrt().sqrt());
        assert_eq!((d[2], d[3]), (1.0 / 3.0, 1.0 / 3.0));
    }

    #[test]
    fn refuses_other_scalings() {
        let mut p = section(true);
        p.insert("Linear System Row Equilibration", elmer_core::Value::Logical(true));
        let registry = crate::linsys::elmer_registry();
        let sim = ParamMap::new();
        let mut inner =
            HarmonicInner::new(&registry, &sim, &elmer_core::NullLogger, &elmer_core::SerialComm, true, vec![2], vec![true]);
        let mut x = vec![0.0; 4];
        let r = inner.solve_in_place(0, &p, &mut system(), &mut [1.0; 4], &mut x);
        assert!(matches!(r, Err(BlockError::Unsupported(_))));
    }
}
