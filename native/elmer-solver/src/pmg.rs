//! p-multigrid (`MG Method = p` / `MG PElement = True`): `PMGSolve` and
//! `PMGSweep` (Multigrid.F90:901-1470) as the preconditioner of a Krylov
//! method (`Linear System Preconditioning = Multigrid`, `MultigridPrec`).
//!
//! Each dof has the degree of its basis function (`ElementBasisDegree`
//! over the active elements); level `l` below the top keeps the dofs of
//! degree up to `MG P at Level(l)` (default `l`), in their order, with the
//! submatrix of the top matrix on them (the coarse values copied, not
//! projected). A sweep smooths (`MGSmooth`), injects the residual into the
//! next level down, solves there from zero, adds the correction back by
//! injection and smooths again. The lowest level is a direct solve,
//! factored once for the preconditioner (`mglowest: Linear System
//! Refactorize` only for a new system).
//!
//! With `Edge Basis` (Multigrid.F90:1092-1128) every row has degree 2 but
//! those that the node numbers and the first DOF of each edge address
//! (`NumberOfNodes + 2*(i-1)+1`, `Second Kind Basis`: the first two of
//! three), which have degree 1.
//!
//! A complex system (`Linear System Complex`) runs the same cycle on its
//! interleaved real form, the scaled matrix the Krylov method iterates on
//! (`MultigridPrec`, MGPrec.F90:28, hands `GlobalMatrix` and the complex
//! vectors as their (re, im) pairs to `MultiGridSolve`), with the complex
//! smoothers of `MGSmooth` (Smoothers.F90:51): `cjacobi` (`ComplexJacobi`),
//! `icsgs` (`InternalComplexSGS`) and their composite `cjacobi+isgs`, each
//! relaxed by `MG Smoother Relaxation Factor`. The lowest level is solved
//! by `DirectSolver` in the `mglowest:` namespace; of its keywords only the
//! direct method reaches UMFPACK (`Linear System Scaling` is read by the
//! MUMPS paths alone).
//!
//! As with the algebraic preconditioner, the cycle logs nothing (the
//! preconditioner has no logger); pmultg's, SD_pmultg's and the
//! VectorHelmholtz waveguides' `MG Residual` lines were checked against the
//! golden output while porting.
//!
//! Refused: `MG Lowest Linear Solver` other than direct, ILU or ILUT `MG
//! Preconditioning` (the BiCGStab smoother's) and `Linear System Solver =
//! Multigrid` with p levels. A partitioned run builds its own cycle of a
//! complex system from the pieces public here ([`settings`],
//! [`coarse_level`], [`complex_jacobi_rounds`],
//! [`internal_complex_sgs_rounds`]); the serial preconditioner below is not
//! used there.

use std::sync::Mutex;

use elmer_core::{CsrMatrix, DirectSolver, ElemId, LinearOperator, Logger, MeshView, ParamMap, Params, NO_DOF};
use elmer_krylov::HutiScalar;
use num_complex::Complex64 as C;

use crate::error::SolverError;
use crate::multigrid::{e_fmt, Hierarchy, MgOptions};
use crate::sim::Simulation;

const CALLER: &str = "PMGSolve";

/// `Degree(1:n)` of `PMGSolve` (Multigrid.F90:1123-1146) for the solver of
/// slot `ix`: each matrix row's basis degree, 0 where no active element
/// touches it.
pub(crate) fn degrees(sim: &Simulation, ix: usize, mesh: &dyn MeshView, nrows: usize) -> Result<Vec<u32>, SolverError> {
    let slot = &sim.slots[ix];
    let p = &slot.params;
    let id = slot.variable.ok_or_else(|| SolverError::fatal("MultiGridSolve", "solver has no variable"))?;
    let dofs = sim.vars.by_id(id).dofs.max(1);
    let sd = slot
        .dofs
        .as_ref()
        .ok_or_else(|| SolverError::Unsupported("p-multigrid without p elements".into()))?;
    if p.logical("edge basis") == Some(true) {
        return edge_degrees(p, sd.as_ref(), mesh.n_nodes(), dofs, nrows);
    }
    let mut degree = vec![0u32; nrows];
    let mut slots = Vec::new();
    for e in (0..mesh.n_bulk() as u32).map(ElemId) {
        let active = sim.model.body_of_tag(mesh.element(e).tag).is_some_and(|b| sim.model.solver_active_on_body(slot.id, b));
        if !active {
            continue;
        }
        sd.element_slots(e, &mut slots);
        let deg = sd.element_basis_degree(e).map_err(|m| SolverError::Unsupported(format!("p-multigrid: {m}")))?;
        for (&s, &d) in slots.iter().zip(&deg) {
            if s == NO_DOF {
                continue;
            }
            for k in 0..dofs {
                degree[dofs * s as usize + k] = d;
            }
        }
    }
    Ok(degree)
}

/// `Degree` of the `EdgeBasis` block (Multigrid.F90:1092-1128): 2, but 1
/// for the rows of the slots `Permutation(i)` of the first `NumberOfNodes`
/// DOF indices and of `NumberOfNodes + 2*(i-1)+1` for each edge `i` (the
/// first two of `NumberOfNodes + 3*(i-1)+j` with `Second Kind Basis`). The
/// indices are taken as written, whatever the layout puts there.
fn edge_degrees(p: &ParamMap, sd: &dyn crate::SolverDofs, n_nodes: usize, dofs: usize, nrows: usize) -> Result<Vec<u32>, SolverError> {
    let perm = sd.perm().perm;
    let second_kind = p.logical("second kind basis") == Some(true);
    let mut degree = vec![2u32; nrows];
    let mut mark = |g: usize| -> Result<(), SolverError> {
        let j2 = *perm.get(g).ok_or_else(|| SolverError::fatal(CALLER, format!("DOF index {} beyond the permutation", g + 1)))?;
        if j2 != NO_DOF {
            for k in 0..dofs {
                let r = dofs * j2 as usize + k;
                if r >= nrows {
                    return Err(SolverError::fatal(CALLER, format!("row {r} beyond the {nrows} rows")));
                }
                degree[r] = 1;
            }
        }
        Ok(())
    };
    for i in 0..n_nodes {
        mark(i)?;
    }
    for i in 0..sd.n_edges() {
        if second_kind {
            for j in 0..2 {
                mark(n_nodes + 3 * i + j)?;
            }
        } else {
            mark(n_nodes + 2 * i)?;
        }
    }
    Ok(degree)
}

/// The p-multigrid preconditioner: the levels' matrices (coarsest first),
/// each level's map from top rows to its own (`Matrix % Eperm`), and the
/// factored lowest level.
pub(crate) struct PmgPrecond {
    h: Hierarchy,
    eperm: Vec<Vec<u32>>,
    lowest: Mutex<Box<dyn DirectSolver<f64> + Send>>,
    opts: MgOptions,
    /// The complex form of each level's matrix, for the complex smoothers.
    cmats: Vec<Option<CsrMatrix<C>>>,
    /// `MG Smoother Relaxation Factor`, indexed by `InvLevel`.
    relax: Vec<f64>,
    /// `A % ndeg` of the top matrix; the lower levels come from
    /// `AllocateMatrix`, which have none.
    ndeg: usize,
}

/// The complex smoothers of `MGSmooth`.
const COMPLEX_SMOOTHERS: [&str; 3] = ["cjacobi", "icsgs", "cjacobi+isgs"];

/// The `mglowest:` namespace over the section (`ListPushNamespace`): its
/// keywords in place of the plain ones, with `Linear System Solver =
/// direct`.
pub fn lowest_params(p: &ParamMap) -> ParamMap {
    let mut q = p.clone();
    for (k, v) in &p.0 {
        if let Some(rest) = k.strip_prefix("mglowest:") {
            q.insert(rest.trim_start(), v.clone());
        }
    }
    q.insert("Linear System Solver", elmer_core::Value::Str("direct".into()));
    q
}

/// The p-multigrid preconditioner of the top matrix `a`, the lowest level
/// factored with `direct`.
pub(crate) fn preconditioner(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    degree: &[u32],
    direct: Box<dyn DirectSolver<f64> + Send>,
) -> Result<Box<dyn elmer_core::Preconditioner<f64> + Send>, SolverError> {
    Ok(Box::new(build(p, a, degree, direct)?))
}

/// The `MG*` keywords `PMGSolve` (Multigrid.F90:1253-1290) and `MGSmooth`
/// (Smoothers.F90:136-212) read for a p-multigrid preconditioner.
#[derive(Clone, Debug)]
pub struct Settings {
    /// `MG Levels` (1 when absent).
    pub total: usize,
    /// `MG P at Level`: the largest degree level `l` keeps, default `l`.
    pub pat: Vec<u32>,
    /// `MG Max Iterations`, `MG Convergence Tolerance`, `MG Level Max
    /// Iterations`, `MG Level Convergence Tolerance`, `MG Pre/Post Smoothing
    /// Iterations` and `MG Smoother`.
    pub(crate) opts: MgOptions,
    /// `MG Smoother Relaxation Factor`, indexed by `InvLevel`.
    pub relax: Vec<f64>,
    /// Whether the smoother is one of the complex ones.
    pub complex: bool,
}

impl Settings {
    /// `MG Smoother` (normalised).
    pub fn smoother(&self) -> &str {
        &self.opts.smoother
    }

    /// `MaxIter` and `Tolerance` of `PMGSolve` at the top level (`top`) or
    /// below it (Multigrid.F90:1253-1274).
    pub fn iterations(&self, top: bool) -> (usize, f64) {
        if top {
            (self.opts.max_iter, self.opts.tolerance)
        } else {
            (self.opts.level_max_iter, self.opts.level_tolerance)
        }
    }

    /// `Rounds` and `Omega` of `MGSmooth` at `level` (Smoothers.F90:131-212):
    /// the pre- or post-smoothing iterations and the relaxation factor at
    /// `InvLevel = MAX(1, 1 + MultiGridTotal - Level)`.
    pub fn rounds(&self, level: usize, pre: bool) -> (usize, f64) {
        let inv_level = (1 + self.total).saturating_sub(level).max(1);
        let pick = |v: &[usize]| v.get(inv_level.min(v.len()).saturating_sub(1)).copied().unwrap_or(1);
        let rounds = if pre { pick(&self.opts.pre) } else { pick(&self.opts.post) };
        (rounds, self.relax[inv_level.min(self.relax.len()) - 1])
    }
}

/// [`Settings`] of the section `p`, refusing what [`PmgPrecond`] does not
/// port.
pub fn settings(p: &ParamMap) -> Result<Settings, SolverError> {
    let total = p
        .integer("mg levels")
        .or_else(|| p.integer("multigrid levels"))
        .map_or(1, |k| k.max(1) as usize);
    if p.get("mg lowest linear solver").is_some_and(|v| !matches!(v, elmer_core::Value::Str(s) if elmer_core::normalize_key(s) == "direct"))
        || p.logical("mg lowest linear solver iterative") == Some(true)
    {
        return Err(SolverError::Unsupported("p-multigrid with an MG Lowest Linear Solver other than direct".into()));
    }
    let prec = p
        .string("mg preconditioning")
        .or_else(|| p.string("linear system preconditioning"))
        .map(elmer_core::normalize_key)
        .unwrap_or_default();
    if prec.starts_with("ilu") {
        return Err(SolverError::Unsupported(format!("p-multigrid with MG Preconditioning = {prec}")));
    }
    // `MG P at Level`, default 1, 2, ..., Level-1.
    let pat: Vec<u32> = match p.get("mg p at level") {
        Some(elmer_core::Value::Integer(v)) => v.iter().map(|&k| k.max(0) as u32).collect(),
        _ => (1..total as u32).collect(),
    };
    if pat.len() + 1 < total {
        return Err(SolverError::fatal(CALLER, format!("MG P at Level has {} entries for MG Levels = {total}", pat.len())));
    }
    let ints = |k: &str| match p.get(k) {
        Some(elmer_core::Value::Integer(v)) => Some(v.iter().map(|&i| i.max(0) as usize).collect::<Vec<_>>()),
        _ => None,
    };
    let multigrid = p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "multigrid");
    let smoother = p
        .string("mg smoother")
        .or_else(|| p.string("linear system iterative method"))
        .map(elmer_core::normalize_key)
        .unwrap_or_else(|| "sgs".into());
    let complex = COMPLEX_SMOOTHERS.contains(&smoother.as_str());
    if !["jacobi", "sgs", "bsgs"].contains(&smoother.as_str()) && !complex {
        return Err(SolverError::Unsupported(format!("p-multigrid smoother {smoother}")));
    }
    if complex && p.logical("linear system complex") != Some(true) {
        return Err(SolverError::Unsupported(format!("the complex smoother {smoother} of a real system")));
    }
    for k in ["mg lowest smoother", "mg smoother reduction tol"] {
        if p.get(k).is_some() {
            return Err(SolverError::Unsupported(format!("p-multigrid with '{k}'")));
        }
    }
    let relax = match p.get("mg smoother relaxation factor") {
        None => vec![1.0],
        Some(elmer_core::Value::Real { data, rows: 1, cols: 1 }) => data.clone(),
        Some(_) => return Err(SolverError::Unsupported("an MG Smoother Relaxation Factor other than one constant".into())),
    };
    let opts = MgOptions {
        max_iter: p
            .integer("mg max iterations")
            .or_else(|| if multigrid { p.integer("linear system max iterations") } else { Some(1) })
            .unwrap_or(1)
            .max(0) as usize,
        tolerance: p
            .real("mg convergence tolerance")
            .or_else(|| p.real("linear system convergence tolerance"))
            .unwrap_or(0.0),
        level_max_iter: p.integer("mg level max iterations").map_or(1, |k| k.max(0) as usize),
        level_tolerance: p.real("mg level convergence tolerance").unwrap_or(f64::MAX),
        sweeps: vec![1],
        pre: ints("mg pre smoothing iterations").unwrap_or_else(|| vec![1]),
        post: ints("mg post smoothing iterations").unwrap_or_else(|| vec![1]),
        smoother,
    };
    Ok(Settings { total, pat, opts, relax, complex })
}

/// One level below the top (Multigrid.F90:1148-1216): `Matrix2 % Eperm`,
/// the top row of each kept row in order (`degree <= pat`), and the
/// submatrix of `a` on those rows and columns, its values copied
/// (Multigrid.F90:1222-1240).
pub fn coarse_level(a: &CsrMatrix<f64>, degree: &[u32], pat: u32) -> (Vec<u32>, CsrMatrix<f64>) {
    let n = a.nrows;
    let mut ep = vec![NO_DOF; n];
    let mut j = 0u32;
    for (i, &d) in degree.iter().enumerate() {
        if d <= pat {
            ep[i] = j;
            j += 1;
        }
    }
    let mut m = CsrMatrix { nrows: j as usize, ncols: j as usize, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for i in 0..n {
        if ep[i] == NO_DOF {
            continue;
        }
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let c = ep[a.col_idx[k] as usize];
            if c != NO_DOF {
                m.col_idx.push(c);
                m.values.push(a.values[k]);
            }
        }
        m.row_ptr.push(m.values.len());
    }
    (ep, m)
}

/// [`PmgPrecond`] for the top matrix `a`.
fn build(p: &ParamMap, a: &CsrMatrix<f64>, degree: &[u32], mut direct: Box<dyn DirectSolver<f64> + Send>) -> Result<PmgPrecond, SolverError> {
    let s = settings(p)?;
    let n = a.nrows;
    if degree.len() != n {
        return Err(SolverError::fatal(CALLER, format!("{} degrees for {n} rows", degree.len())));
    }
    // Levels 1..total-1 from the top's rows; the top is the identity.
    let mut eperm = Vec::with_capacity(s.total);
    let mut mats = Vec::with_capacity(s.total);
    for l in 1..s.total {
        let (ep, m) = coarse_level(a, degree, s.pat[l - 1]);
        eperm.push(ep);
        mats.push(m);
    }
    eperm.push((0..n as u32).collect());
    mats.push(a.clone());
    direct.factor(&mats[0])?;
    let cmats = mats
        .iter()
        .map(|m| if s.complex { crate::linsys::to_complex(m).map(Some) } else { Ok(None) })
        .collect::<Result<Vec<_>, _>>()?;
    let h = Hierarchy::new(mats.into_iter().map(|m| (m, None)).collect(), None)?;
    Ok(PmgPrecond { h, eperm, lowest: Mutex::new(direct), opts: s.opts, cmats, relax: s.relax, ndeg: 0 })
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

impl PmgPrecond {
    fn total(&self) -> usize {
        self.h.levels.len()
    }

    /// `PMGSolve` at `level` (1 = lowest).
    fn solve(&self, level: usize, x: &mut [f64], b: &[f64], log: &dyn Logger) -> Result<(), SolverError> {
        let a = &self.h.levels[level - 1].a;
        let n = a.nrows;
        if level <= 1 {
            log.info(CALLER, "Starting lowest linear solver using: direct", 10);
            let mut y = b[..n].to_vec();
            self.lowest.lock().unwrap_or_else(std::sync::PoisonError::into_inner).solve_in_place(&mut y)?;
            x[..n].copy_from_slice(&y);
            return Ok(());
        }
        let mut r = vec![0.0; n];
        a.apply(x, &mut r);
        for (ri, bi) in r.iter_mut().zip(b) {
            *ri = bi - *ri;
        }
        let mut rhs_norm = norm(&b[..n]);
        if rhs_norm < f64::MIN_POSITIVE.sqrt() {
            log.info(CALLER, "Right-hand side is almost zero, not normalizing by it", 8);
            rhs_norm = 1.0;
        }
        let top = level == self.total();
        let (max_iter, tol) = if top {
            (self.opts.max_iter, self.opts.tolerance)
        } else {
            (self.opts.level_max_iter, self.opts.level_tolerance)
        };
        let n2 = self.h.levels[level - 2].a.nrows;
        let mut r2 = vec![0.0; n2];
        let mut x2 = vec![0.0; n2];
        for iter in 1..=max_iter {
            let rnorm = self.sweep(level, x, b, &mut r, &mut r2, &mut x2, log)?;
            log.info(
                CALLER,
                &format!(
                    "MG Residual at level: {level} iter: {iter} is:{}{}{}",
                    e_fmt(rnorm / rhs_norm, 20, 12, 3),
                    e_fmt(rnorm, 20, 12, 3),
                    e_fmt(rhs_norm, 20, 12, 3)
                ),
                5,
            );
            if rnorm.is_nan() || rnorm > 1.0e50 {
                return Err(SolverError::fatal(CALLER, "We seem to have diverged"));
            }
            let done = if top { rnorm / rhs_norm < tol } else { rnorm < tol };
            if done {
                break;
            }
        }
        Ok(())
    }

    /// `PMGSweep`: pre-smooth, inject the residual into the level below,
    /// solve there, add the correction back, post-smooth.
    #[allow(clippy::too_many_arguments)]
    fn sweep(
        &self,
        level: usize,
        x: &mut [f64],
        b: &[f64],
        r: &mut [f64],
        r2: &mut [f64],
        x2: &mut [f64],
        log: &dyn Logger,
    ) -> Result<f64, SolverError> {
        self.smooth(level, x, b, r, true)?;
        let (here, below) = (&self.eperm[level - 1], &self.eperm[level - 2]);
        for (&k, &j) in here.iter().zip(below) {
            if j != NO_DOF {
                r2[j as usize] = r[k as usize];
            }
        }
        self.solve(level - 1, x2, r2, log)?;
        for (&k, &j) in here.iter().zip(below) {
            if j != NO_DOF {
                x[k as usize] += x2[j as usize];
            }
        }
        self.smooth(level, x, b, r, false)
    }

    /// `MGSmooth`: the complex smoothers here, the others in
    /// [`Hierarchy::smooth`]; the residual `b - A x` is left in `r` and its
    /// norm returned.
    fn smooth(&self, level: usize, x: &mut [f64], b: &[f64], r: &mut [f64], pre: bool) -> Result<f64, SolverError> {
        let Some(ac) = self.cmats[level - 1].as_ref() else {
            return self.h.smooth(level, x, b, r, &self.opts, pre);
        };
        let a = &self.h.levels[level - 1].a;
        let inv_level = (1 + self.total()).saturating_sub(level).max(1);
        let pick = |v: &[usize]| v.get(inv_level.min(v.len()).saturating_sub(1)).copied().unwrap_or(1);
        let rounds = if pre { pick(&self.opts.pre) } else { pick(&self.opts.post) };
        let w = self.relax[inv_level.min(self.relax.len()) - 1];
        if rounds > 0 {
            match self.opts.smoother.as_str() {
                "cjacobi" => complex_jacobi(ac, x, b, r, w, rounds)?,
                "icsgs" => internal_complex_sgs(ac, x, b, r, w, rounds)?,
                _ => {
                    // 'cjacobi+isgs': Jacobi, the internal SGS, Jacobi again.
                    complex_jacobi(ac, x, b, r, w, rounds)?;
                    internal_complex_sgs(ac, x, b, r, w, rounds)?;
                    complex_jacobi(ac, x, b, r, w, rounds)?;
                }
            }
        }
        // MGmv: CRS_MatrixVectorMultiply, whose partial sums follow `ndeg`.
        let ndeg = if level == self.total() { self.ndeg } else { 0 };
        crate::matvec::crs_matrix_vector_multiply(a, ndeg, x, r);
        for (ri, bi) in r.iter_mut().zip(b) {
            *ri = bi - *ri;
        }
        Ok(norm(r))
    }
}

/// The diagonal entries of a complex matrix (`Diag(2j-1)` of its real form).
pub fn complex_diag(ac: &CsrMatrix<C>) -> Result<Vec<C>, SolverError> {
    (0..ac.nrows)
        .map(|i| {
            (ac.row_ptr[i]..ac.row_ptr[i + 1])
                .find(|&k| ac.col_idx[k] as usize == i)
                .map(|k| ac.values[k])
                .ok_or_else(|| SolverError::fatal("MGSmooth", format!("complex row {} has no diagonal", i + 1)))
        })
        .collect()
}

/// The (re, im) pairs of an interleaved real vector.
pub fn pairs(v: &[f64]) -> Vec<C> {
    v.as_chunks::<2>().0.iter().map(|&[re, im]| C::new(re, im)).collect()
}

/// An interleaved real vector from its (re, im) pairs.
pub fn unpair(z: &[C], v: &mut [f64]) {
    for (k, c) in z.iter().enumerate() {
        v[2 * k] = c.re;
        v[2 * k + 1] = c.im;
    }
}

/// `ComplexJacobi(n, A, M, x, b, r, w, Rounds)` (Smoothers.F90:680-719) on
/// complex vectors: each round `r = A x` by `MGCmv` (`product`), then `r =
/// (b - r) / Diag` with gfortran's complex quotient (Smith's,
/// [`HutiScalar::fdiv`]; num_complex's inherent `fdiv` is not it) and
/// `x = x + w r`. `diag` is the diagonal of the matrix `M` the rows run over
/// (the owned-rows matrix in parallel).
pub fn complex_jacobi_rounds(diag: &[C], product: &mut dyn FnMut(&[C], &mut [C]), x: &mut [C], b: &[C], r: &mut [C], w: f64, rounds: usize) {
    for _ in 0..rounds {
        product(x, r);
        for j in 0..diag.len() {
            r[j] = HutiScalar::fdiv(b[j] - r[j], diag[j]);
            x[j] += C::new(w * r[j].re, w * r[j].im);
        }
    }
}

/// `InternalComplexSGS(n, A, M, x, b, r, w, Rounds)` (Smoothers.F90:915-988)
/// on complex vectors: a forward then a backward relaxed Gauss-Seidel sweep
/// over the complex rows of the local matrix `ac` (diagonal `diag`), each
/// row's sum `SUM x(col) * a` in column order. A row with `skip` set (`A %
/// ParallelInfo % GInterface` of its first real row in parallel) is left
/// alone.
#[allow(clippy::too_many_arguments)]
pub fn internal_complex_sgs_rounds(ac: &CsrMatrix<C>, diag: &[C], skip: Option<&[bool]>, x: &mut [C], b: &[C], r: &mut [C], w: f64, rounds: usize) {
    let n = ac.nrows;
    let row = |l: usize, x: &mut [C], r: &mut [C]| {
        if skip.is_some_and(|s| s[l]) {
            return;
        }
        let mut s = C::new(0.0, 0.0);
        for k in ac.row_ptr[l]..ac.row_ptr[l + 1] {
            s += x[ac.col_idx[k] as usize] * ac.values[k];
        }
        r[l] = HutiScalar::fdiv(b[l] - s, diag[l]);
        x[l] += C::new(w * r[l].re, w * r[l].im);
    };
    for _ in 0..rounds {
        for l in 0..n {
            row(l, x, r);
        }
        for l in (0..n).rev() {
            row(l, x, r);
        }
    }
}

/// [`complex_jacobi_rounds`] of a serial run on interleaved real vectors,
/// with the complex product of `MGCmv` (`CRS_ComplexMatrixVectorMultiply`).
fn complex_jacobi(ac: &CsrMatrix<C>, x: &mut [f64], b: &[f64], r: &mut [f64], w: f64, rounds: usize) -> Result<(), SolverError> {
    let diag = complex_diag(ac)?;
    let mut xc = pairs(x);
    let bc = pairs(b);
    let mut rc = vec![C::new(0.0, 0.0); ac.nrows];
    let mut product = |u: &[C], v: &mut [C]| crate::matvec::crs_complex_matrix_vector_multiply(ac, u, v);
    complex_jacobi_rounds(&diag, &mut product, &mut xc, &bc, &mut rc, w, rounds);
    unpair(&xc, x);
    unpair(&rc, r);
    Ok(())
}

/// [`internal_complex_sgs_rounds`] of a serial run on interleaved real
/// vectors.
pub(crate) fn internal_complex_sgs(ac: &CsrMatrix<C>, x: &mut [f64], b: &[f64], r: &mut [f64], w: f64, rounds: usize) -> Result<(), SolverError> {
    let diag = complex_diag(ac)?;
    let mut xc = pairs(x);
    let bc = pairs(b);
    let mut rc = pairs(r);
    internal_complex_sgs_rounds(ac, &diag, None, &mut xc, &bc, &mut rc, w, rounds);
    unpair(&xc, x);
    unpair(&rc, r);
    Ok(())
}

/// `MultigridPrec` (MGPrec.F90:28) of a complex system: the p-multigrid
/// cycle on the (re, im) pairs of the complex vectors, from `x = b`.
pub(crate) struct PmgComplex(PmgPrecond);

/// The p-multigrid preconditioner of a complex system whose scaled
/// interleaved real form is `a` (`GlobalMatrix`), with its `A % ndeg`.
pub(crate) fn complex_preconditioner(
    p: &ParamMap,
    a: &CsrMatrix<f64>,
    ndeg: usize,
    degree: &[u32],
    direct: Box<dyn DirectSolver<f64> + Send>,
) -> Result<PmgComplex, SolverError> {
    Ok(PmgComplex(PmgPrecond { ndeg, ..build(p, a, degree, direct)? }))
}

impl elmer_core::Preconditioner<C> for PmgComplex {
    fn apply(&self, r: &[C], z: &mut [C]) {
        let mut v = vec![0.0; 2 * r.len()];
        unpair(r, &mut v);
        let mut u = v.clone();
        if let Err(e) = self.0.solve(self.0.total(), &mut u, &v, &elmer_core::NullLogger) {
            panic!("MultigridPrec: {e}");
        }
        for (k, zk) in z.iter_mut().enumerate() {
            *zk = C::new(u[2 * k], u[2 * k + 1]);
        }
    }
}

impl elmer_core::Preconditioner<f64> for PmgPrecond {
    /// `MultigridPrec`: the cycle from the initial guess `z = r`.
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        z.copy_from_slice(r);
        if let Err(e) = self.solve(self.total(), z, r, &elmer_core::NullLogger) {
            panic!("MultigridPrec: {e}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 1D Laplacian on `n` nodes.
    fn laplace(n: usize) -> CsrMatrix<f64> {
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            for (j, v) in [(i.wrapping_sub(1), -1.0), (i, 2.0), (i + 1, -1.0)] {
                if j < n {
                    a.col_idx.push(j as u32);
                    a.values.push(v);
                }
            }
            a.row_ptr.push(a.values.len());
        }
        a
    }

    fn params(levels: i32, pat: Option<Vec<i32>>) -> ParamMap {
        let mut p = ParamMap::new();
        p.insert("mg levels", elmer_core::Value::Integer(vec![levels]));
        if let Some(v) = pat {
            p.insert("mg p at level", elmer_core::Value::Integer(v));
        }
        p
    }

    #[test]
    fn levels_keep_the_low_degree_rows_in_order() {
        let a = laplace(4);
        let pmg = build(&params(2, None), &a, &[1, 2, 1, 2], Box::new(elmer_direct::FaerLu::<f64>::new())).expect("pmg");
        assert_eq!(pmg.eperm[0], vec![0, NO_DOF, 1, NO_DOF]);
        // Rows and columns 0 and 2 of the Laplacian: only the diagonals.
        assert_eq!(pmg.h.levels[0].a.values, vec![2.0, 2.0]);
        assert_eq!(pmg.eperm[1], vec![0, 1, 2, 3]);
    }

    #[test]
    fn the_cycle_reduces_the_residual() {
        let a = laplace(7);
        let degree = [1, 3, 2, 4, 1, 2, 4];
        let pmg = build(&params(3, Some(vec![1, 2, 4])), &a, &degree, Box::new(elmer_direct::FaerLu::<f64>::new())).expect("pmg");
        let b = [1.0; 7];
        let mut x = vec![0.0; 7];
        pmg.solve(3, &mut x, &b, &elmer_core::NullLogger).expect("solve");
        let mut r = vec![0.0; 7];
        a.apply(&x, &mut r);
        let res: f64 = r.iter().zip(&b).map(|(ri, bi)| (bi - ri) * (bi - ri)).sum::<f64>().sqrt();
        assert!(res < norm(&b), "{res}");
    }

    /// A complex tridiagonal system with a dominant diagonal.
    fn complex_system() -> (CsrMatrix<C>, Vec<f64>) {
        let n = 5;
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            for j in i.saturating_sub(1)..(i + 2).min(n) {
                a.col_idx.push(j as u32);
                a.values.push(if i == j { C::new(4.0, 1.0 + i as f64) } else { C::new(-1.0, 0.5) });
            }
            a.row_ptr.push(a.values.len());
        }
        let b: Vec<f64> = (0..2 * n).map(|k| 1.0 + k as f64 * 0.25).collect();
        (a, b)
    }

    fn complex_residual(a: &CsrMatrix<C>, x: &[f64], b: &[f64]) -> f64 {
        let ar = crate::linsys::to_interleaved(a);
        let mut r = vec![0.0; x.len()];
        ar.apply(x, &mut r);
        r.iter().zip(b).map(|(ri, bi)| (bi - ri) * (bi - ri)).sum::<f64>().sqrt()
    }

    #[test]
    fn complex_jacobi_and_sgs_converge_on_the_interleaved_system() {
        let (a, b) = complex_system();
        for sgs in [false, true] {
            let mut x = vec![0.0; b.len()];
            let mut r = vec![0.0; b.len()];
            if sgs {
                internal_complex_sgs(&a, &mut x, &b, &mut r, 1.0, 30).unwrap();
            } else {
                complex_jacobi(&a, &mut x, &b, &mut r, 1.0, 60).unwrap();
            }
            assert!(complex_residual(&a, &x, &b) < 1e-12 * norm(&b), "sgs {sgs}");
        }
    }

    #[test]
    fn one_relaxed_jacobi_round_is_a_scaled_diagonal_solve() {
        let (a, b) = complex_system();
        let mut x = vec![0.0; b.len()];
        let mut r = vec![0.0; b.len()];
        complex_jacobi(&a, &mut x, &b, &mut r, 0.5, 1).unwrap();
        let d = complex_diag(&a).unwrap();
        for j in 0..a.nrows {
            let want = HutiScalar::fdiv(C::new(b[2 * j], b[2 * j + 1]), d[j]);
            assert_eq!((x[2 * j], x[2 * j + 1]), (0.5 * want.re, 0.5 * want.im));
        }
    }

    /// InternalComplexSGS leaves the rows it skips (`GInterface`) as they
    /// were, and relaxes the others against them.
    #[test]
    fn the_internal_sgs_skips_the_interface_rows() {
        let (a, b) = complex_system();
        let diag = complex_diag(&a).unwrap();
        let skip = [true, false, false, false, true];
        let bc = pairs(&b);
        let mut x = vec![C::new(0.5, -0.25); a.nrows];
        let mut r = vec![C::new(0.0, 0.0); a.nrows];
        internal_complex_sgs_rounds(&a, &diag, Some(&skip), &mut x, &bc, &mut r, 1.0, 40);
        assert_eq!((x[0], x[4]), (C::new(0.5, -0.25), C::new(0.5, -0.25)));
        assert_eq!((r[0], r[4]), (C::new(0.0, 0.0), C::new(0.0, 0.0)));
        // The interior rows solve their equations with rows 0 and 4 fixed.
        for l in 1..4 {
            let mut s = C::new(0.0, 0.0);
            for k in a.row_ptr[l]..a.row_ptr[l + 1] {
                s += a.values[k] * x[a.col_idx[k] as usize];
            }
            assert!((s - bc[l]).norm() < 1e-12, "row {l}");
        }
    }

    #[test]
    fn the_lowest_namespace_overrides_the_plain_keys() {
        let mut p = ParamMap::default();
        p.insert("Linear System Scaling", elmer_core::Value::Logical(false));
        p.insert("mglowest: Linear System Direct Method", elmer_core::Value::Str("umfpack".into()));
        p.insert("Linear System Solver", elmer_core::Value::Str("iterative".into()));
        let q = lowest_params(&p);
        assert_eq!(q.string("linear system direct method"), Some("umfpack"));
        assert_eq!(q.string("linear system solver"), Some("direct"));
    }
}
