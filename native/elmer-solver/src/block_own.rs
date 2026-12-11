//! `Linear System Block Mode` without `Block Solvers`: `BlockSolveInt`
//! (BlockSolve.F90:5007-5389) splitting the solver's own matrix. The split
//! is by component (`BlockPickMatrix`, :719, with `Block Structure`), by a
//! block index per dof (`BlockPickMatrixPerm`, :1131) from the horizontal
//! and vertical edges (`Block Hor-Ver System`, `BlockPickMatrixHorVer`,
//! :1567) or the lowest-order and higher-order edge dofs (`Block Hcurl
//! System`, `Block Quadratic Hcurl System`, `BlockPickMatrixHcurl`, :1792),
//! or the whole matrix as the (1,1) block (`Block Nested System`, or a
//! variable of one dof) with the constraint matrix as the second block row
//! (`BlockPickConstraint`, :2003: `C`, `C^T`, the multipliers `lambda_n`
//! and the (2,2) `PrecMat` from `Block Diag Coeff`). The tailored
//! preconditioning matrices of `BlockPrecMatrix` (:2351) come from `Block
//! Split Complex` and, for a nested system, `A % PrecValues`. The system
//! goes to `BlockKrylovIter` under `outer:`; every diagonal block is solved
//! by `SolveLinearSystem` in place (its scaling, complex arithmetic and
//! preconditioners), and the block solution is copied back
//! (`BlockBackCopyVar`, :646). The same split serves the harmonic system of
//! `Harmonic Mode` (ChangeToHarmonicSystem, then SolveSystem) and a system
//! a solver assembles and keeps itself (the non-Piola steady
//! `WhitneyAVSolver`).
//!
//! `Block A-V System` (`BlockPickAV`, :1004) is the split by node and edge
//! dofs. `Linear System Solver = Block` gets to the same BlockSolveInt from
//! SolveLinearSystem (SolveCore.F90:1663), on the scaled system.
//!
//! `Linear System Residual Mode` (SolveCore.F90:3177-3189) solves
//! `A dx = b - A x0` from zero. ComputeChange, which adds `x0` back, is not
//! called after a block solve, so the variable keeps `dx`.
//!
//! Refused: the other splittings (Hdiv, Re-Im, nodal, Cartesian,
//! domain, `Block Complex System`), add matrices and constraint modes,
//! constraints with a split matrix or more than one constraint matrix, one
//! block without `Block Nested System`, the tailored matrices other than the
//! complex sums, `Block Monolithic`, the residual mode of a
//! harmonic system or one the solver keeps itself, eigen and `Harmonic
//! Analysis` systems, and what `elmer-block` refuses.

use elmer_core::{CsrMatrix, ParamMap, Params};

use crate::error::SolverError;
use crate::solver::SolverCtx;

const CALLER: &str = "BlockSolveInt";

/// How BlockSolveInt splits the matrix.
enum Split {
    /// `BlockIndex` (0-based block of each row), `NoVar`.
    Index(Vec<usize>, usize),
    /// `BlockPickMatrix` by component or `Block Structure`.
    Component(elmer_block::BlockLayout),
    /// The original matrix as the (1,1) block (`Block Nested System`, or
    /// one dof with constraints).
    Whole,
}

/// The section keywords this split refuses.
fn check(p: &ParamMap) -> Result<(), SolverError> {
    for k in [
        "constraint modes analysis",
        "eliminate linear constraints",
        "harmonic analysis",
        "block monolithic",
        "block hdiv system",
        "block re-im system",
        "block nodal system",
        "block cartesian system",
        "block domain system",
        "block complex system",
        "block split complex hcurl",
        "block quadratic hcurl faces",
        "block quadratic hcurl semicomplex",
        "create schur matrix approximation",
    ] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
        }
    }
    for k in ["before linsolve", "after linsolve", "block matrix schur variable"] {
        if p.get(k).is_some() {
            return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
        }
    }
    // BlockPrecMatrix's tailored matrices other than the complex sums.
    if let Some(k) = p.0.keys().find(|k| {
        k.starts_with("prec matrix") && !(k.as_str() == "prec matrix complex coeff" || k.starts_with("prec matrix complex coeff "))
    }) {
        return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
    }
    Ok(())
}

/// `Linear System Residual Mode` outside [`solve`].
fn refuse_residual_mode(p: &ParamMap, what: &str) -> Result<(), SolverError> {
    if p.logical("linear system residual mode") == Some(true) {
        return Err(SolverError::Unsupported(format!("linear system residual mode of {what} with Linear System Block Mode")));
    }
    Ok(())
}

/// The refusals of the solver's state.
fn check_ctx(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    if ctx.comm.size() > 1 {
        return Err(SolverError::Unsupported("Linear System Block Mode in parallel".into()));
    }
    check(ctx.params())?;
    if ctx.params().logical("harmonic mode") == Some(true) {
        return Err(SolverError::Unsupported("Harmonic Mode with Linear System Block Mode outside ChangeToHarmonicSystem".into()));
    }
    if crate::harmonic::active(ctx) {
        return Err(SolverError::Unsupported("a harmonic system with Linear System Block Mode".into()));
    }
    if crate::eigen::active(ctx) {
        return Err(SolverError::Unsupported("an eigen system with Linear System Block Mode without Block Solvers".into()));
    }
    let sim = &*ctx.sim;
    if sim.block_tot.is_some_and(|o| o.slot != ctx.slot) {
        return Err(SolverError::Unsupported(
            "Linear System Block Mode after the block system of another solver (shared TotMatrix)".into(),
        ));
    }
    let s = &sim.slots[ctx.slot];
    if s.add_matrix.is_some() || s.cmodes.is_some() {
        return Err(SolverError::Unsupported("add matrices or constraint modes in a Linear System Block Mode system".into()));
    }
    if s.constraints.is_some() && s.own_constraints.is_some() {
        return Err(SolverError::Unsupported("two constraint matrices in a Linear System Block Mode system".into()));
    }
    if s.nt.is_some() {
        return Err(SolverError::Unsupported("normal-tangential systems in Linear System Block Mode".into()));
    }
    if s.variable.is_none() {
        return Err(SolverError::fatal(CALLER, "the solver has no variable"));
    }
    Ok(())
}

/// The block solve of `ctx`'s own system. Returns the solver variable's
/// norm, untouched (no `ComputeChange`).
pub(crate) fn solve(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    check_ctx(ctx)?;
    let (mesh, log, comm, slot) = (ctx.mesh, ctx.log, ctx.comm, ctx.slot);
    let id = ctx.sim.slots[slot].variable.expect("checked");
    let mut x = ctx.sim.vars.by_id(id).values.clone();
    let residual_mode = ctx.params().logical("linear system residual mode") == Some(true);
    let lambda;
    {
        let sim = &*ctx.sim;
        let sys = sim.slots[slot]
            .system
            .as_ref()
            .ok_or_else(|| SolverError::fatal(CALLER, "the solver has no matrix"))?;
        let n = sys.matrix.nrows;
        if sys.rhs.len() < n {
            return Err(SolverError::fatal(CALLER, "right-hand side shorter than the matrix"));
        }
        let prec_values = sim.slots[slot].asm.prec.as_deref().filter(|v| v.len() == sys.matrix.values.len());
        let s = &sim.slots[slot];
        let cm = s.constraints.as_ref().or(s.own_constraints.as_ref());
        let res;
        let mut b = &sys.rhs[..n];
        if residual_mode {
            log.info("SolveSystem", "Changing the equation to residual based mode", 10);
            res = residual(&sys.matrix, b, &x[..n]);
            b = &res;
            x.fill(0.0);
        }
        lambda = split_solve(sim, slot, mesh, &sys.matrix, b, prec_values, &mut x, log, comm, None, cm, None)?;
    }
    let sim = &mut *ctx.sim;
    if let Some((values, perm)) = lambda {
        store_lambda(sim, values, perm, mesh.n_nodes())?;
    }
    let v = sim.vars.by_id_mut(id);
    let n = x.len();
    let x0 = std::mem::replace(&mut v.values, x);
    if residual_mode {
        v.nonlin_values = Some(x0);
    }
    v.values_changed = true;
    mark_block_matrix(sim, slot);
    sim.slots[slot].lin_converged = true;
    sim.update_2nd_order(slot, n)?;
    sim.publish_live();
    sim.run_slave_solvers(slot, "Nonlinear Post Solvers", mesh, log, comm)?;
    Ok(sim.vars.by_id(id).conv.norm)
}

/// `LinearSystemResidual`: `b - A x`.
fn residual(a: &CsrMatrix<f64>, b: &[f64], x: &[f64]) -> Vec<f64> {
    let mut r = vec![0.0; b.len()];
    elmer_core::LinearOperator::apply(a, x, &mut r);
    for (ri, bi) in r.iter_mut().zip(b) {
        *ri = bi - *ri;
    }
    r
}

/// BlockSolveInt allocated the solver's block matrix (`TotMatrix`).
pub(crate) fn mark_block_matrix(sim: &mut crate::sim::Simulation, slot: usize) {
    if !sim.slots[slot].block_matrix {
        sim.slots[slot].block_matrix = true;
        sim.block_tot = Some(crate::block_alias::BlockOwner { slot, components: false });
    }
}

/// The block solve of a system the solver assembled and keeps itself, on
/// its slot's dof order (rows `dofs * slot + k`): `x` holds the initial
/// guess and gets the solution.
pub(crate) fn solve_system(ctx: &SolverCtx<'_>, a: &CsrMatrix<f64>, b: &[f64], x: &mut [f64]) -> Result<(), SolverError> {
    check_ctx(ctx)?;
    refuse_residual_mode(ctx.params(), "a system the solver keeps itself")?;
    let s = &ctx.sim.slots[ctx.slot];
    if s.constraints.is_some() || s.own_constraints.is_some() {
        return Err(SolverError::Unsupported("constraints in a Linear System Block Mode system the solver keeps itself".into()));
    }
    if ctx.sim.slots[ctx.slot].asm.prec.is_some() {
        return Err(SolverError::Unsupported("A % PrecValues of a system the solver keeps itself".into()));
    }
    if crate::block_mode::active(ctx.params()) {
        return split_solve(ctx.sim, ctx.slot, ctx.mesh, a, b, None, x, ctx.log, ctx.comm, None, None, None).map(|_| ());
    }
    // `Linear System Solver = Block`: SolveLinearSystem's zero right-hand
    // side test and scaling around BlockSolveExt (SolveCore.F90:1502-1700).
    let p = ctx.params();
    if !crate::block_alias::is_block(p) {
        return Err(SolverError::fatal(CALLER, "a block solve without Linear System Block Mode or Linear System Solver = Block"));
    }
    for k in [
        "linear system complex",
        "nonlinear system acceleration",
        "nonlinear system compute change in scaled system",
        "linear system normalize guess",
        "linear system nullify first guess",
    ] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("{k} with Linear System Solver = Block on a solver's own system")));
        }
    }
    let bnorm = b.iter().fold(0.0, |s, v| s + v * v).sqrt();
    if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
        ctx.info("SolveLinearSystem", "Solution trivially zero!", 5);
        x.fill(0.0);
        return Ok(());
    }
    let (mut a, mut b) = (a.clone(), b.to_vec());
    let scale = p.logical("linear system skip scaling") != Some(true) && p.logical("linear system scaling").unwrap_or(true);
    let scaling = if scale {
        let method = if p.logical("linear system row equilibration") == Some(true) {
            elmer_sparse::ScalingMethod::RowEquilibration
        } else {
            elmer_sparse::ScalingMethod::from_keyword(p.string("linear system scaling method").unwrap_or("diagonal"))?
        };
        let opts = elmer_sparse::ScaleOptions { method, apply: true, rhs_scaling: bnorm != 0.0 };
        Some(elmer_sparse::scale_system(&mut a, Some(&mut b[..]), Some(&mut *x), &opts))
    } else {
        None
    };
    if p.logical("linear system nullify guess") == Some(true) {
        x.fill(0.0);
    }
    let outer = scaling.as_ref().map(|rs| elmer_block::OuterScaling { diag: rs.diag(), rhs_scaling: rs.rhs_scaling() });
    split_solve(ctx.sim, ctx.slot, ctx.mesh, &a, &b, None, x, ctx.log, ctx.comm, None, None, outer)?;
    if let Some(rs) = scaling {
        rs.unscale(&mut a, Some(&mut b[..]), Some(&mut *x));
    }
    Ok(())
}

/// SolveSystem's BlockSolveExt on the harmonic system of
/// ChangeToHarmonicSystem (DefUtils.F90:4535, SolveCore.F90:3242): `a` of
/// `dofs` (twice the real variable's) interleaved real and imaginary
/// components, `Aharm % COMPLEX` = `complex`. Only the component split
/// (BlockPickMatrix) and Block Nested System are taken.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_harmonic(
    sim: &crate::sim::Simulation,
    slot: usize,
    mesh: &dyn elmer_core::MeshView,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    dofs: usize,
    complex: bool,
    log: &dyn elmer_core::Logger,
    comm: &dyn elmer_core::Communicator,
) -> Result<(), SolverError> {
    if comm.size() > 1 {
        return Err(SolverError::Unsupported("Linear System Block Mode in parallel".into()));
    }
    let p = &sim.slots[slot].params;
    refuse_residual_mode(p, "a Harmonic Mode system")?;
    for k in ["block hcurl system", "block quadratic hcurl system", "block hor-ver system", "block scaling"] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("{k} of a Harmonic Mode system")));
        }
    }
    let s = &sim.slots[slot];
    if sim.block_tot.is_some_and(|o| o.slot != slot) {
        return Err(SolverError::Unsupported(
            "Linear System Block Mode after the block system of another solver (shared TotMatrix)".into(),
        ));
    }
    if s.constraints.is_some() || s.own_constraints.is_some() || s.add_matrix.is_some() || s.cmodes.is_some() || s.nt.is_some() {
        return Err(SolverError::Unsupported("constraints, add matrices or N-T systems in a Harmonic Mode block system".into()));
    }
    // CreateChildMatrix makes no PrecValues for Aharm.
    split_solve(sim, slot, mesh, a, b, None, x, log, comm, Some((dofs, complex)), None, None).map(|_| ())
}

/// The block variable of the constraint rows (BlockPickConstraint,
/// BlockSolve.F90:2304-2314 and CreateBlockVariable): `lambda_n`, of one
/// dof, its `Perm` the constraints' `ConsPerm` over the matrix rows.
fn store_lambda(sim: &mut crate::sim::Simulation, values: Vec<f64>, perm: Vec<u32>, n_nodes: usize) -> Result<(), SolverError> {
    const NAME: &str = "lambda_n";
    match sim.vars.id(NAME) {
        Some(id) => {
            let v = sim.vars.by_id_mut(id);
            v.values = values;
            v.values_changed = true;
        }
        None => {
            if perm.len() != n_nodes {
                return Err(SolverError::Unsupported(format!(
                    "the constraint variable {NAME} over {} matrix rows on a mesh of {n_nodes} nodes",
                    perm.len()
                )));
            }
            let perm: Vec<u32> = perm.iter().map(|&k| if k == 0 { elmer_core::NO_DOF } else { k - 1 }).collect();
            sim.vars.add(crate::Variable::new(NAME, elmer_core::FieldKind::Nodal, 1, Some(perm.into()), values))?;
        }
    }
    Ok(())
}

/// The constraint blocks of BlockPickConstraint (BlockSolve.F90:2003-2342)
/// for one variable of one dof and one constraint matrix (`InheritCM`):
/// `C` as is for block (2,1), `CRS_Transpose(C)` for (1,2) (its rows past
/// `MAXVAL(C % Cols)` empty), and the (2,2) `PrecMat`, `-Block Diag Coeff`
/// times the entries of `C` in the columns of the constrained dofs, by
/// `ConsPerm` (the rows each constraint stands for, its `InvPerm`). The
/// `ConsPerm` (1-based, 0 off the constraints) is returned too.
/// The multipliers' values and `ConsPerm` after a constrained block solve.
type Multipliers = (Vec<f64>, Vec<u32>);

type ConstraintBlocks = (CsrMatrix<f64>, CsrMatrix<f64>, CsrMatrix<f64>, Vec<u32>);

fn pick_constraint(cm: &crate::constraints::ConstraintMatrix, n: usize, coeff: f64) -> Result<ConstraintBlocks, SolverError> {
    const C: &str = "BlockPickConstraint";
    let c = &cm.matrix;
    let m = c.nrows;
    // The dual (biorthogonal) projector's `TValues` would be the transpose's.
    if cm.tvalues.is_some() {
        return Err(SolverError::Unsupported("biorthogonal projectors in Linear System Block Mode".into()));
    }
    if cm.inv_perm.len() != m {
        return Err(SolverError::fatal(C, "constraint matrix without its InvPerm"));
    }
    if c.col_idx.iter().any(|&k| k as usize >= n) {
        return Err(SolverError::Unsupported("constraint matrix entries past the system's rows (constraint diagonals) in Linear System Block Mode".into()));
    }
    // ConsPerm(rowi) = i, rowi = MOD(InvPerm(i)-1, n)+1 (:2208-2224).
    let mut cons_perm = vec![0u32; n];
    for (i, &ip) in cm.inv_perm.iter().enumerate() {
        if ip == elmer_core::NO_DOF {
            return Err(SolverError::Unsupported(format!("{C}: constraint row {} without its dof", i + 1)));
        }
        cons_perm[ip as usize % n] = (i + 1) as u32;
    }
    if cons_perm.iter().filter(|&&k| k > 0).count() != m {
        return Err(SolverError::Unsupported(format!("{C}: two constraint rows for one dof (lambda_n smaller than the constraints)")));
    }
    let c1 = CsrMatrix { nrows: m, ncols: n, row_ptr: c.row_ptr.clone(), col_idx: c.col_idx.clone(), values: c.values.clone(), diag: None };
    // CRS_Transpose (CRSMatrix.F90:2061): the column hits row by row.
    let mut count = vec![0usize; n + 1];
    for &k in &c.col_idx {
        count[k as usize + 1] += 1;
    }
    for k in 0..n {
        count[k + 1] += count[k];
    }
    let row_ptr = count.clone();
    let mut next = count;
    let mut col_idx = vec![0u32; c.values.len()];
    let mut values = vec![0.0; c.values.len()];
    for i in 0..m {
        for j in c.row_ptr[i]..c.row_ptr[i + 1] {
            let k = c.col_idx[j] as usize;
            col_idx[next[k]] = i as u32;
            values[next[k]] = c.values[j];
            next[k] += 1;
        }
    }
    let c1t = CsrMatrix { nrows: n, ncols: m, row_ptr, col_idx, values, diag: None };
    // The (2,2) PrecMat: AddToMatrixElement on a list matrix, then
    // List_toCRSMatrix (columns sorted, sums kept).
    let mut rows: Vec<std::collections::BTreeMap<u32, f64>> = vec![Default::default(); m];
    for (i, row) in rows.iter_mut().enumerate() {
        for j in c.row_ptr[i]..c.row_ptr[i + 1] {
            let val = c.values[j];
            if val == 0.0 {
                continue;
            }
            let k = cons_perm[c.col_idx[j] as usize];
            if k > 0 {
                // "The sign -1 is needed for consistency"
                *row.entry(k - 1).or_insert(0.0) += -coeff * val;
            }
        }
    }
    if rows.iter().any(|r| r.is_empty()) {
        return Err(SolverError::Unsupported(format!("{C}: a constraint row without a constrained dof (empty preconditioner row)")));
    }
    let mut prec = CsrMatrix { nrows: m, ncols: m, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut diag = Vec::with_capacity(m);
    for (i, row) in rows.iter().enumerate() {
        for (&k, &v) in row {
            if k as usize == i {
                diag.push(prec.col_idx.len());
            }
            prec.col_idx.push(k);
            prec.values.push(v);
        }
        prec.row_ptr.push(prec.col_idx.len());
    }
    prec.diag = (diag.len() == m).then_some(diag);
    Ok((c1, c1t, prec, cons_perm))
}

/// BlockSolveInt from the split to BlockBackCopyVar for `a x = b` of solver
/// slot `slot` (section, variable dofs, dof layout); `harmonic` overrides
/// the dofs and `Linear System Complex` for the harmonic system. With the
/// constraint matrix `cm` (BlockPickConstraint) the multipliers' values and
/// `ConsPerm` come back. `outer_scaling` is SolveLinearSystem's scaling of
/// `a`, `b` and `x`, when it called the block solve.
#[allow(clippy::too_many_arguments)]
fn split_solve(
    sim: &crate::sim::Simulation,
    slot: usize,
    mesh: &dyn elmer_core::MeshView,
    a: &CsrMatrix<f64>,
    b_mono: &[f64],
    prec_values: Option<&[f64]>,
    x_mono: &mut [f64],
    log: &dyn elmer_core::Logger,
    comm: &dyn elmer_core::Communicator,
    harmonic: Option<(usize, bool)>,
    cm: Option<&crate::constraints::ConstraintMatrix>,
    outer_scaling: Option<elmer_block::OuterScaling<'_>>,
) -> Result<Option<Multipliers>, SolverError> {
    let p = &sim.slots[slot].params;
    check(p)?;
    let id = sim.slots[slot].variable.ok_or_else(|| SolverError::fatal(CALLER, "the solver has no variable"))?;
    let dofs = harmonic.map_or(sim.vars.by_id(id).dofs, |h| h.0);
    let n = a.nrows;
    if a.ncols != n || x_mono.len() != n || b_mono.len() != n {
        return Err(SolverError::Unsupported(format!(
            "a block split of a matrix of {} rows for a variable of {} values",
            n,
            x_mono.len()
        )));
    }
    let complex = harmonic.map_or(p.logical("linear system complex") == Some(true), |h| h.1);
    let hcurl = p.logical("block hcurl system") == Some(true) || p.logical("block quadratic hcurl system") == Some(true);
    let horver = p.logical("block hor-ver system") == Some(true);
    let nested = p.logical("block nested system") == Some(true);
    log.info(CALLER, "---------------------------------------", 5);
    if p.get("block preconditioner").is_none() {
        log.info(CALLER, "Using block preconditioning mode by default", 4);
    }
    let s = &sim.slots[slot];
    let split = if hcurl {
        let (index, novar) = pick_hcurl(s, p, mesh.n_nodes(), dofs, n)?;
        Split::Index(index, novar)
    } else if p.logical("block a-v system") == Some(true) {
        let perm = s.perm.as_ref().ok_or_else(|| SolverError::fatal("BlockPickAV", "the solver has no permutation"))?;
        let n_edges = s.solver_dofs().map_or(0, |d| d.n_edges());
        let (index, novar) = pick_av(perm, p, mesh.n_nodes(), n_edges, dofs, n)?;
        if novar < 2 {
            // NoVar = 1: DefaultSolve of the one block under `outer:`.
            return Err(SolverError::Unsupported("Block A-V System with only nodal or only edge dofs".into()));
        }
        Split::Index(index, novar)
    } else if horver {
        let (index, novar) = pick_hor_ver(s, p, mesh, dofs, n)?;
        Split::Index(index, novar)
    } else if nested || dofs == 1 && cm.is_some() {
        // BlockDummy, or VarDofs = 1: the original matrix as the (1,1) block.
        Split::Whole
    } else {
        let layout = elmer_block::BlockLayout::from_params(p, dofs).map_err(crate::solver::block_error)?;
        if layout.nblocks < 2 {
            // NoVar = 1 without Block Nested System: DefaultSolve of the
            // one block under `outer:` (BlockSolve.F90:5328-5340).
            return Err(SolverError::Unsupported(
                "Linear System Block Mode of one block without Block Nested System".into(),
            ));
        }
        Split::Component(layout)
    };
    if let Some(cm) = cm {
        log.info(CALLER, &format!("Block system has ConstraintMatrix with {} rows!", cm.matrix.nrows), 10);
        if !matches!(split, Split::Whole) {
            return Err(SolverError::Unsupported("constraints with a split of the solver's matrix in Linear System Block Mode".into()));
        }
        if dofs > 1 {
            return Err(SolverError::fatal("BlockPickConstraint", "Not done for vectors!"));
        }
        if prec_values.is_some() && !nested {
            return Err(SolverError::Unsupported("A % PrecValues of the (1,1) block with constraints in Linear System Block Mode".into()));
        }
        for k in ["block diag true", "skip constraint prec", "block a-v system old"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("{k} in Linear System Block Mode")));
            }
        }
        if p.0.keys().any(|k| k.starts_with("schur operator")) {
            return Err(SolverError::Unsupported("Schur Operator with constraints in Linear System Block Mode".into()));
        }
    }
    let novar = match &split {
        Split::Index(_, k) => *k,
        Split::Component(l) => l.nblocks,
        Split::Whole => 1 + usize::from(cm.is_some()),
    };
    if matches!(split, Split::Component(_)) && p.get("block structure").is_some() {
        log.info("BlockInitMatrix", &format!("Using given block structure of size: {dofs}"), 8);
    } else {
        log.info("BlockInitMatrix", "Inheriting blocks from variable dofs", 8);
        log.info("BlockInitMatrix", &format!("Inheriting block count {novar} from variable dofs"), 8);
    }
    log.info("BlockInitMatrix", &format!("Block matrix will be of size {novar}"), 6);
    // The constraint blocks' (2,2) PrecMat and ConsPerm.
    let mut constraint = None;
    // The block system and, per block-ordered row, its monolithic row.
    let (bsys, back): (elmer_block::BlockSystem, Vec<usize>) = match &split {
        Split::Index(index, novar) => {
            if prec_values.is_some() {
                return Err(SolverError::Unsupported(
                    "A % PrecValues with a block index split (BlockPickMatrixPerm's preconditioning matrices)".into(),
                ));
            }
            let (blocks, back) = pick_matrix_perm(a, index, *novar)?;
            for k in 0..*novar {
                let size = blocks[k * novar + k].as_ref().map_or(0, |m| m.nrows);
                log.info(
                    "BlockInitVar",
                    &format!("Variable > Block variable {} < for size {size} does not exist, creating", k + 1),
                    4,
                );
            }
            (elmer_block::BlockSystem::from_blocks(*novar, blocks).map_err(crate::solver::block_error)?, back)
        }
        Split::Component(layout) => {
            let eliminate_zero = p.logical("block eliminate zero submatrices") == Some(true);
            let s = elmer_block::BlockSystem::split(a, layout.clone(), eliminate_zero).map_err(crate::solver::block_error)?;
            let back = s.perm.clone();
            (s, back)
        }
        Split::Whole => 'whole: {
            log.info(CALLER, "Using the original matrix as the (1,1) block!", 10);
            let Some(cm) = cm else {
                // NoVar = 1 with BlockDummy (BlockSolve.F90:5328): the outer
                // BlockKrylovIter on the matrix itself.
                let mut s = elmer_block::BlockSystem::from_blocks(1, vec![Some(a.clone())]).map_err(crate::solver::block_error)?;
                s.set_ndeg(0, 0, dofs);
                break 'whole (s, (0..n).collect());
            };
            let coeff = p.real("block diag coeff").unwrap_or(1.0);
            let (c1, c1t, cprec, perm) = pick_constraint(cm, n, coeff)?;
            let m = c1.nrows;
            // The (2,2) block exists without entries.
            let empty = CsrMatrix { nrows: m, ncols: m, row_ptr: vec![0; m + 1], col_idx: Vec::new(), values: Vec::new(), diag: None };
            let blocks = vec![Some(a.clone()), Some(c1t), Some(c1), Some(empty)];
            let mut s = elmer_block::BlockSystem::from_blocks(2, blocks).map_err(crate::solver::block_error)?;
            // The solver's own matrix (CRS_CreateMatrix): `A % ndeg` its dofs.
            s.set_ndeg(0, 0, dofs);
            if sim.vars.get("lambda_n").is_some() {
                log.info("BlockPickConstraint", "Using existing variable > lambda_n <", 4);
            } else {
                log.info("BlockPickConstraint", "Variable > lambda_n < does not exist, creating", 4);
                log.info("CreateBlockVariable", "Creating variable lambda_n with 1 dofs", 4);
            }
            constraint = Some((cprec, perm));
            (s, (0..n).collect())
        }
    };
    for i in 0..novar {
        if bsys.block(i, i).is_none() {
            return Err(SolverError::fatal("BlockKrylovIter", format!("Submatrix {} not associated!", 11 * (i + 1))));
        }
    }
    log.info(CALLER, "Block matrix system created", 12);
    let mut prec = prec_matrices(p, &|k| sim.creal(p, k, mesh), &bsys, prec_values, nested, log)?;
    let mut xb: Vec<f64> = back.iter().map(|&k| x_mono[k]).collect();
    let mut bb: Vec<f64> = back.iter().map(|&k| b_mono[k]).collect();
    let mut cons_perm = None;
    if let Some((cprec, perm)) = constraint {
        let m = cprec.nrows;
        // The multipliers start from `lambda_n`; their block has no
        // right-hand side ("Submatrix rhs 22 not associated!").
        match sim.vars.get("lambda_n") {
            Some(v) if v.values.len() == m => xb.extend_from_slice(&v.values),
            Some(_) => return Err(SolverError::Unsupported("lambda_n of another size than the constraints".into())),
            None => xb.resize(n + m, 0.0),
        }
        log.warn("BlockKrylovIter", "Submatrix rhs 22 not associated!");
        bb.resize(n + m, 0.0);
        prec[1] = Some(cprec);
        cons_perm = Some(perm);
    }
    let complex_flags = vec![complex; novar];
    let sim_p = &sim.model.simulation;
    let global_abort = sim_p.logical("global abort not converged").unwrap_or(true);
    let opts = elmer_block::BlockOptions {
        additive_namespaces: sim_p.logical("additive namespaces") == Some(true),
        outer_scaling,
        global_abort,
        schur: None,
        sections: None,
        complex: Some(&complex_flags),
        own: true,
        prec: Some(&prec),
    };
    // Only the solver's own matrix carries its dofs; the constraint block
    // is a list matrix turned CRS.
    let ndeg: Vec<usize> = (0..novar).map(|i| if i == 0 && matches!(split, Split::Whole) { dofs } else { 0 }).collect();
    let inner = OwnInner {
        linear: &sim.backends.linear,
        simulation: sim_p,
        log,
        comm,
        global_abort,
        ndeg,
        kept: (0..novar).map(|_| Default::default()).collect(),
    };
    // CheckLinearSolverOptions: a serial direct solve without a method is UMFPACK.
    let p_inner = crate::linsys::serial_direct_default(p, comm).unwrap_or_else(|| p.clone());
    elmer_block::block_solve_system(&p_inner, &bsys, &bb, &mut xb, &opts, Box::new(inner), log, comm)
        .map_err(crate::solver::block_error)?;
    // BlockBackCopyVar: the block solution into the monolithic vector.
    for (k, &m) in back.iter().enumerate() {
        x_mono[m] = xb[k];
    }
    log.info(CALLER, "All done", 4);
    log.info(CALLER, "-------------------------------------------------", 5);
    Ok(cons_perm.map(|perm| (xb[n..].to_vec(), perm)))
}

/// `BlockPickMatrixHorVer` (BlockSolve.F90:1567-1786), not Cartesian: each
/// edge dof of an active element is vertical (block 1) when its edge spans
/// the element's extent in the `Active Coordinate` (default 3) to within
/// `1e-3`, horizontal (block 2) when it spans none of it. Returns the
/// 0-based block of each row and `NoVar = 2`.
fn pick_hor_ver(
    s: &crate::sim::SolverSlot,
    p: &ParamMap,
    mesh: &dyn elmer_core::MeshView,
    dofs: usize,
    n: usize,
) -> Result<(Vec<usize>, usize), SolverError> {
    const C: &str = "BlockPickMatrixHorVer";
    let d = s
        .solver_dofs()
        .ok_or_else(|| SolverError::Unsupported("Block Hor-Ver System of a nodal solver".into()))?;
    let active = p.integer("active coordinate").unwrap_or(3);
    if !(1..=3).contains(&active) {
        return Err(SolverError::fatal(C, format!("Active Coordinate {active} out of range")));
    }
    let c = (active - 1) as usize;
    if !(1..=2).contains(&dofs) {
        return Err(SolverError::Unsupported(format!("Block Hor-Ver System of a variable of {dofs} dofs")));
    }
    let wtol = 1.0e-3;
    // DTag: 0 untagged, 1 vertical, 2 horizontal.
    let mut tag = vec![0u8; n];
    let mut slots = Vec::new();
    for &e in &s.active {
        let el = mesh.element(e);
        let coords: Vec<f64> = el.nodes.iter().map(|&k| mesh.coord(k)[c]).collect();
        let min = coords.iter().copied().fold(f64::INFINITY, f64::min);
        let max = coords.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let wlen = max - min;
        d.element_slots(e, &mut slots);
        let edges = d
            .element_edges(e)
            .ok_or_else(|| SolverError::fatal(C, "the mesh has no edges"))?;
        for (i, &j) in slots.iter().enumerate() {
            if i >= edges.len() {
                return Err(SolverError::fatal(C, "Cannot do faces yet!"));
            }
            if j == elmer_core::NO_DOF {
                continue;
            }
            let [n1, n2] = edges[i].1;
            let (a1, a2) = (mesh.coord(n1)[c], mesh.coord(n2)[c]);
            let wproj = (a1.max(a2) - a1.min(a2)) / wlen;
            let t = if wproj > 1.0 - wtol {
                1
            } else if wproj < wtol {
                2
            } else {
                continue;
            };
            let j = j as usize;
            for k in 0..dofs {
                let r = dofs * j + k;
                if r >= n {
                    return Err(SolverError::fatal(C, "edge dof outside the matrix"));
                }
                tag[r] = t;
            }
        }
    }
    if let Some(r) = tag.iter().position(|&t| t == 0) {
        return Err(SolverError::fatal(C, format!("dof {} is neither vertical nor horizontal", r + 1)));
    }
    Ok((tag.into_iter().map(|t| t as usize - 1).collect(), 2))
}

/// `BlockPickAV` (BlockSolve.F90:1004-1099): the nodes' dofs are block 1,
/// the others (edges, faces, bubbles) the next one; with `Block Split
/// Piola` those past the first `n_nodes + n_edges` of `perm` a third. Two
/// dofs (real and imaginary) share a block, or with `Block Split Complex`
/// get one each. Returns the 0-based block of each row and `NoVar`.
fn pick_av(
    perm: &[u32],
    p: &ParamMap,
    n_nodes: usize,
    n_edges: usize,
    dofs: usize,
    n: usize,
) -> Result<(Vec<usize>, usize), SolverError> {
    const C: &str = "BlockPickAV";
    if !(1..=2).contains(&dofs) {
        return Err(SolverError::fatal(C, format!("Only implemented for 1 or 2 dofs: {dofs}")));
    }
    let split_piola = p.logical("block split piola") == Some(true);
    let (mut vis, mut ais, mut pis) = (0, 0, 0);
    let mut tag = vec![usize::MAX; n];
    for (i, &j) in perm.iter().enumerate() {
        if j == elmer_core::NO_DOF {
            continue;
        }
        // The last dof of the slot (`BlockIndex(dofs*j)`), in 1-based blocks.
        let t = if i < n_nodes {
            vis = 1;
            1
        } else if split_piola && i >= n_nodes + n_edges {
            pis = 1;
            vis + ais + 1
        } else {
            ais = 1;
            vis + 1
        };
        for k in 0..dofs {
            *tag.get_mut(dofs * j as usize + k).ok_or_else(|| SolverError::fatal(C, "dof outside the matrix"))? = t - 1;
        }
    }
    if let Some(r) = tag.iter().position(|&t| t == usize::MAX) {
        return Err(SolverError::fatal(C, format!("row {} has no block", r + 1)));
    }
    let mut novar = vis + ais + pis;
    if dofs == 2 && p.logical("block split complex") == Some(true) {
        for (r, t) in tag.iter_mut().enumerate() {
            *t = 2 * *t + r % 2;
        }
        novar *= 2;
    }
    Ok((tag, novar))
}

/// `BlockPickMatrixHcurl` (BlockSolve.F90:1792-1937) without `Block Complex
/// System` and faces: the lowest-order dof of each edge (the first
/// `EDOFs_Order1` of its `EDOFs`) is block 1, every other dof block 2.
fn pick_hcurl(
    s: &crate::sim::SolverSlot,
    p: &ParamMap,
    n_nodes: usize,
    dofs: usize,
    n: usize,
) -> Result<(Vec<usize>, usize), SolverError> {
    const C: &str = "BlockPickMatrixHcurl";
    let d = s.solver_dofs().ok_or_else(|| SolverError::fatal(C, "This subroutine needs Edges!"))?;
    let n_edges = d.n_edges();
    if n_edges == 0 {
        return Err(SolverError::fatal(C, "This subroutine needs Edges!"));
    }
    let perm = s.perm.as_ref().ok_or_else(|| SolverError::fatal(C, "the solver has no permutation"))?;
    let second = p.logical("second kind basis") == Some(true);
    let (edofs, order1) = if second {
        if p.logical("quadratic approximation") == Some(true) {
            (3, if p.logical("block quadratic hcurl pick simplest") == Some(true) { 1 } else { 2 })
        } else {
            (2, 1)
        }
    } else {
        (2, 1)
    };
    if !(1..=2).contains(&dofs) {
        return Err(SolverError::Unsupported(format!("Block Hcurl System of a variable of {dofs} dofs")));
    }
    // 0-based blocks: the default is block 2.
    let mut tag = vec![1usize; n];
    for i in 0..n_edges {
        for l in 1..=order1 {
            let j = n_nodes + edofs * i + l - 1;
            let Some(&k) = perm.get(j) else { continue };
            if k == elmer_core::NO_DOF {
                continue;
            }
            for c in 0..dofs {
                let r = dofs * k as usize + c;
                if r >= n {
                    return Err(SolverError::fatal(C, "edge dof outside the matrix"));
                }
                tag[r] = 0;
            }
        }
    }
    Ok((tag, 2))
}

/// `BlockPickMatrixPerm` (BlockSolve.F90:1131-1423) without an AddMatrix:
/// row `i` of `a` goes to block row `index[i]`, numbered in order within
/// its block (`BlockNumbering`), its entries to the submatrices of their
/// column blocks in column order (the list matrices `List_toCRSMatrix`
/// makes CRS). Returns the row-major submatrices and, per block-ordered
/// row, its monolithic row (`InvPerm`, `BlockPerm`).
#[allow(clippy::type_complexity)]
fn pick_matrix_perm(
    a: &CsrMatrix<f64>,
    index: &[usize],
    novar: usize,
) -> Result<(Vec<Option<CsrMatrix<f64>>>, Vec<usize>), SolverError> {
    let n = a.nrows;
    let mut count = vec![0usize; novar];
    let mut number = vec![0usize; n];
    for i in 0..n {
        let b = index[i];
        if b >= novar {
            return Err(SolverError::fatal("BlockPickMatrixPerm", format!("row {} has no block", i + 1)));
        }
        number[i] = count[b];
        count[b] += 1;
    }
    let mut offset = vec![0usize; novar + 1];
    for k in 0..novar {
        offset[k + 1] = offset[k] + count[k];
    }
    let mut back = vec![0usize; n];
    for i in 0..n {
        back[offset[index[i]] + number[i]] = i;
    }
    let mut blocks: Vec<CsrMatrix<f64>> = (0..novar * novar)
        .map(|k| CsrMatrix {
            nrows: count[k / novar],
            ncols: count[k % novar],
            row_ptr: vec![0],
            col_idx: Vec::new(),
            values: Vec::new(),
            diag: None,
        })
        .collect();
    let mut diag: Vec<Vec<Option<usize>>> = vec![Vec::new(); novar];
    // Rows in block order, so each submatrix gets its rows in turn.
    for &i in &back {
        let br = index[i];
        let bi = number[i];
        let mut d = None;
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let col = a.col_idx[k] as usize;
            let bc = index[col];
            let m = &mut blocks[br * novar + bc];
            if bc == br && number[col] == bi {
                d = Some(m.values.len());
            }
            m.col_idx.push(number[col] as u32);
            m.values.push(a.values[k]);
        }
        for bc in 0..novar {
            let m = &mut blocks[br * novar + bc];
            m.row_ptr.push(m.values.len());
        }
        diag[br].push(d);
    }
    let mut out = Vec::with_capacity(novar * novar);
    for (k, mut m) in blocks.into_iter().enumerate() {
        let (r, c) = (k / novar, k % novar);
        if r == c && diag[r].iter().all(Option::is_some) {
            m.diag = Some(diag[r].iter().map(|d| d.expect("checked")).collect());
        }
        // A submatrix no entry reached stays an empty list matrix
        // (`NumberOfRows = 0`), which the products skip.
        out.push(if m.values.is_empty() && r != c { None } else { Some(m) });
    }
    Ok((out, back))
}

/// `BlockPrecMatrix` (BlockSolve.F90:2351-2563) for what these systems
/// reach: with `Block Split Complex` (or `Prec Matrix Complex Coeff [i]`)
/// and no `A % PrecValues`, block `i`'s preconditioning matrix is
/// `A(i,i) + c A(i,i+1)` for odd `i` and `A(i,i) - c A(i,i-1)` for even `i`,
/// summed value by value; for `Block Nested System` the matrix's
/// `PrecValues` on its pattern.
/// `creal` is `ListGetCReal` of the section (BlockSolve.F90:2403-2409).
fn prec_matrices(
    p: &ParamMap,
    creal: &dyn Fn(&str) -> Result<Option<f64>, SolverError>,
    sys: &elmer_block::BlockSystem,
    prec_values: Option<&[f64]>,
    nested: bool,
    log: &dyn elmer_core::Logger,
) -> Result<Vec<Option<CsrMatrix<f64>>>, SolverError> {
    const C: &str = "BlockPrecMatrix";
    log.info(C, "Checking for tailored preconditioning matrices", 6);
    let nb = sys.nblocks();
    let mut out: Vec<Option<CsrMatrix<f64>>> = vec![None; nb];
    for (r, slot) in out.iter_mut().enumerate() {
        let mut coeff = creal(&format!("prec matrix complex coeff {}", r + 1))?;
        if coeff.is_none() {
            coeff = creal("prec matrix complex coeff")?;
        }
        let got = match coeff {
            Some(_) => true,
            None => p.logical("block split complex") == Some(true),
        };
        let coeff0 = coeff.unwrap_or(1.0);
        if !got {
            continue;
        }
        if prec_values.is_some() {
            log.info("BlockPermMatrix", "Skipping adding off-diagonal prec values!", 4);
            continue;
        }
        log.info(C, "Creating preconditioning matrix from block sums", 8);
        if !nb.is_multiple_of(2) {
            return Err(SolverError::fatal(C, "Assuming even number of blocks for the complex preconditioner!"));
        }
        let (col, c) = if r % 2 == 0 { (r + 1, coeff0) } else { (r - 1, -coeff0) };
        let a = sys.block(r, r).expect("diagonal blocks are present");
        let mut m = a.clone();
        let off = sys.block(r, col).map_or(&[][..], |b| &b.values[..]);
        if off.len() != m.values.len() {
            return Err(SolverError::fatal(
                C,
                format!("Mismatch in matrix size for block: {}", 10 * (r + 1) + col + 1),
            ));
        }
        for (v, o) in m.values.iter_mut().zip(off) {
            *v += c * o;
        }
        *slot = Some(m);
    }
    // Block Nested System: PrecValues become the (1,1) PrecMat.
    if nested {
        if let Some(pv) = prec_values {
            log.info(C, "Moving PrecValues to PrecMat!", 4);
            let a = sys.block(0, 0).expect("diagonal blocks are present");
            out[0] = Some(CsrMatrix { values: pv.to_vec(), ..a.clone() });
        }
    }
    Ok(out)
}

/// The kept preconditioner of one block ([`crate::solver::BlockEnv::precond`]).
type Kept = crate::solver::PrecondCache;

/// `SolveLinearSystem( A, b, x, ..., ASolver )` of one diagonal block as
/// BlockMatrixPrec calls it (BlockSolve.F90:4070-4078), on the block's own
/// matrix and right-hand side, which it leaves scaled and back-scaled as
/// Elmer does. An ILU preconditioner is kept from the block's first solve
/// (`Linear System Refactorize = False` after the first sweep, :4189).
struct OwnInner<'a> {
    linear: &'a crate::LinearSolverRegistry,
    simulation: &'a ParamMap,
    log: &'a dyn elmer_core::Logger,
    comm: &'a dyn elmer_core::Communicator,
    global_abort: bool,
    /// `A % ndeg` of each block's matrix (0 for a picked submatrix).
    ndeg: Vec<usize>,
    kept: Vec<Kept>,
}

/// A [`SolverError`] of an inner solve as the block solve reports it.
pub(crate) fn to_block_error(e: SolverError) -> elmer_block::BlockError {
    match e {
        SolverError::Fatal { caller, msg } => elmer_block::BlockError::Fatal { caller, msg },
        SolverError::Numerical { caller, msg } => elmer_block::BlockError::Numerical { caller, msg },
        SolverError::Unsupported(m) => elmer_block::BlockError::Unsupported(m),
        SolverError::Linalg(e) => elmer_block::BlockError::Linalg(e),
        other => elmer_block::BlockError::fatal("SolveLinearSystem", other.to_string()),
    }
}

impl elmer_block::InnerSolver for OwnInner<'_> {
    fn solve(
        &mut self,
        block: usize,
        params: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
    ) -> Result<elmer_block::InnerStats, elmer_block::BlockError> {
        let mut a = a.clone();
        let mut b = b.to_vec();
        self.solve_in_place(block, params, &mut a, &mut b, x)
    }

    fn solve_in_place(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &mut CsrMatrix<f64>,
        b: &mut [f64],
        x: &mut [f64],
    ) -> Result<elmer_block::InnerStats, elmer_block::BlockError> {
        let zero = elmer_block::InnerStats { iterations: 0, residual: 0.0 };
        // SolveCore.F90:1502-1527.
        let bnorm = b.iter().fold(0.0, |s, v| s + v * v).sqrt();
        if bnorm <= f64::MIN_POSITIVE && p.logical("skip zero rhs test") != Some(true) {
            self.log.info("SolveLinearSystem", "Solution trivially zero!", 5);
            x.fill(0.0);
            return Ok(zero);
        }
        let nullify = p.logical("linear system nullify guess") == Some(true);
        let pc = elmer_core::normalize_key(p.string("linear system preconditioning").unwrap_or("none"));
        let ilu = pc.starts_with("ilu");
        // `none` and `diagonal` leave nothing to keep (IterSolve.F90:1118
        // factorizes for the ILU types only), so reuse means nothing there.
        let iterative = p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "iterative");
        let stateless = iterative && matches!(pc.as_str(), "none" | "diagonal");
        let env = crate::solver::BlockEnv {
            dofs: 1,
            ndeg: self.ndeg.get(block).copied().unwrap_or(0),
            simulation: self.simulation,
            schur: None,
            multigrid: None,
            alias: None,
            precond: ilu.then(|| &self.kept[block]),
            prec_values: None,
            limits: None,
            p_degrees: None,
            vanka: None,
        };
        // The kept ILU stands for `Linear System Refactorize = False` (set
        // by every sweep, or given): the first solve computes it.
        let p_first;
        let p = if (ilu || stateless) && crate::linsys::precond_reuse(p) {
            p_first = crate::linsys::without_precond_reuse(p);
            &p_first
        } else {
            p
        };
        let converged = crate::solver::solve_linear(self.linear, &env, p, a, b, x, bnorm, nullify, self.log, self.comm)
            .map_err(to_block_error)?;
        // IterSolve.F90:1640-1660.
        if !converged && p.logical("linear system abort not converged").unwrap_or(true) && self.global_abort {
            return Err(elmer_block::BlockError::Numerical {
                caller: "IterSolve".into(),
                msg: "Too many iterations were needed.".into(),
            });
        }
        Ok(zero)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn csr(n: usize, ncols: usize, rows: &[&[(u32, f64)]]) -> CsrMatrix<f64> {
        let mut m = CsrMatrix { nrows: n, ncols, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for r in rows {
            for &(c, v) in *r {
                m.col_idx.push(c);
                m.values.push(v);
            }
            m.row_ptr.push(m.col_idx.len());
        }
        m
    }

    #[test]
    fn pick_av_splits_nodes_from_edges() {
        let no = elmer_core::NO_DOF;
        // Two nodes (one without a dof), two edges, one face.
        let perm = [2, no, 0, 3, 1];
        let p = ParamMap::new();
        assert_eq!(pick_av(&perm, &p, 2, 2, 1, 4).unwrap(), (vec![1, 1, 0, 1], 2));
        let mut q = ParamMap::new();
        q.insert("Block Split Piola", elmer_core::Value::Logical(true));
        assert_eq!(pick_av(&perm, &q, 2, 2, 1, 4).unwrap(), (vec![1, 2, 0, 1], 3));
        assert_eq!(pick_av(&[no, 1, 0], &p, 1, 2, 2, 4).unwrap(), (vec![0; 4], 1));
        q.insert("Block Split Complex", elmer_core::Value::Logical(true));
        assert_eq!(pick_av(&[1, 0], &q, 1, 1, 2, 4).unwrap(), (vec![2, 3, 0, 1], 4));
        assert!(pick_av(&perm, &p, 2, 2, 1, 5).is_err());
        assert!(pick_av(&perm, &p, 2, 2, 3, 12).is_err());
    }

    #[test]
    fn pick_matrix_perm_orders_rows_by_block() {
        // Rows 0 and 2 in block 2, row 1 in block 1.
        let a = csr(3, 3, &[&[(0, 1.0), (1, 2.0), (2, 3.0)], &[(0, 4.0), (1, 5.0)], &[(1, 6.0), (2, 7.0)]]);
        let (blocks, back) = pick_matrix_perm(&a, &[1, 0, 1], 2).unwrap();
        assert_eq!(back, vec![1, 0, 2]);
        let b11 = blocks[0].as_ref().unwrap();
        assert_eq!((b11.nrows, b11.values.clone(), b11.diag.clone()), (1, vec![5.0], Some(vec![0])));
        let b12 = blocks[1].as_ref().unwrap();
        assert_eq!((b12.col_idx.clone(), b12.values.clone()), (vec![0], vec![4.0]));
        let b21 = blocks[2].as_ref().unwrap();
        assert_eq!((b21.row_ptr.clone(), b21.values.clone()), (vec![0, 1, 2], vec![2.0, 6.0]));
        let b22 = blocks[3].as_ref().unwrap();
        assert_eq!((b22.col_idx.clone(), b22.values.clone()), (vec![0, 1, 1], vec![1.0, 3.0, 7.0]));
        assert_eq!(b22.diag, Some(vec![0, 2]));
    }

    #[test]
    fn pick_matrix_perm_drops_empty_off_diagonal_blocks() {
        let a = csr(2, 2, &[&[(0, 1.0)], &[(1, 2.0)]]);
        let (blocks, _) = pick_matrix_perm(&a, &[0, 1], 2).unwrap();
        assert!(blocks[1].is_none() && blocks[2].is_none());
        assert!(blocks[0].is_some() && blocks[3].is_some());
        assert!(pick_matrix_perm(&a, &[0, 2], 2).is_err());
    }

    #[test]
    fn pick_constraint_blocks() {
        // Two constraints on dofs 3 and 1 of four: x3 - x0 = 0, x1 - x3 = 0.
        let cm = crate::constraints::ConstraintMatrix {
            matrix: csr(2, 6, &[&[(0, -1.0), (3, 1.0)], &[(1, 2.0), (3, -0.5), (2, 0.0)]]),
            rhs: vec![0.0; 2],
            inv_perm: vec![3, 4 + 1],
            tvalues: None,
        };
        let (c1, c1t, prec, perm) = pick_constraint(&cm, 4, 0.1).unwrap();
        assert_eq!(perm, vec![0, 2, 0, 1]);
        assert_eq!((c1.nrows, c1.ncols, c1.values.len()), (2, 4, 5));
        // CRS_Transpose, padded to the system's rows.
        assert_eq!((c1t.nrows, c1t.ncols), (4, 2));
        assert_eq!(c1t.row_ptr, vec![0, 1, 2, 3, 5]);
        assert_eq!(c1t.col_idx, vec![0, 1, 1, 0, 1]);
        assert_eq!(c1t.values, vec![-1.0, 2.0, 0.0, 1.0, -0.5]);
        // -coeff C over the constrained columns, by ConsPerm; zeros skipped.
        assert_eq!(prec.row_ptr, vec![0, 1, 3]);
        assert_eq!(prec.col_idx, vec![0, 0, 1]);
        assert_eq!(prec.values, vec![-0.1 * 1.0, -0.1 * -0.5, -0.1 * 2.0]);
        assert_eq!(prec.diag, Some(vec![0, 2]));
    }

    #[test]
    fn pick_constraint_refusals() {
        let one = |inv: Vec<u32>, cols: &[(u32, f64)]| crate::constraints::ConstraintMatrix {
            matrix: csr(1, 8, &[cols]),
            rhs: vec![0.0],
            inv_perm: inv,
            tvalues: None,
        };
        // A column past the system (a constraint diagonal).
        assert!(pick_constraint(&one(vec![0], &[(0, 1.0), (4, 1.0)]), 4, 1.0).is_err());
        // No dof for the row.
        assert!(pick_constraint(&one(vec![elmer_core::NO_DOF], &[(0, 1.0)]), 4, 1.0).is_err());
        // A row without its constrained dof gives an empty preconditioner row.
        assert!(pick_constraint(&one(vec![0], &[(1, 1.0)]), 4, 1.0).is_err());
        let two = crate::constraints::ConstraintMatrix {
            matrix: csr(2, 4, &[&[(0, 1.0)], &[(0, 1.0)]]),
            rhs: vec![0.0; 2],
            inv_perm: vec![0, 0],
            tvalues: None,
        };
        assert!(pick_constraint(&two, 4, 1.0).is_err());
    }

    #[test]
    fn prec_matrices_from_split_complex() {
        let d = |v: f64| Some(csr(1, 1, &[&[(0, v)]]));
        let sys = elmer_block::BlockSystem::from_blocks(2, vec![d(4.0), d(1.0), d(-1.0), d(4.0)]).unwrap();
        let mut p = ParamMap::default();
        p.insert("Block Split Complex", elmer_core::Value::Logical(true));
        let out = prec_matrices(&p, &|k| Ok(p.real(k)), &sys, None, false, &elmer_core::NullLogger).unwrap();
        // A(1,1) + A(1,2) and A(2,2) - A(2,1).
        assert_eq!(out[0].as_ref().unwrap().values, vec![5.0]);
        assert_eq!(out[1].as_ref().unwrap().values, vec![5.0]);
        p.insert("Prec Matrix Complex Coeff 2", elmer_core::Value::Real { data: vec![0.5], rows: 1, cols: 1 });
        let out = prec_matrices(&p, &|k| Ok(p.real(k)), &sys, None, false, &elmer_core::NullLogger).unwrap();
        assert_eq!(out[1].as_ref().unwrap().values, vec![4.5]);
        // A coefficient that depends on something is evaluated.
        let out = prec_matrices(&p, &|k| Ok(k.ends_with(" 1").then_some(2.0)), &sys, None, false, &elmer_core::NullLogger).unwrap();
        assert_eq!(out[0].as_ref().unwrap().values, vec![6.0]);
        // PrecValues take over.
        let out = prec_matrices(&p, &|k| Ok(p.real(k)), &sys, Some(&[9.0]), false, &elmer_core::NullLogger).unwrap();
        assert!(out.iter().all(Option::is_none));
    }

    #[test]
    fn prec_matrices_nested_moves_prec_values() {
        let sys = elmer_block::BlockSystem::from_blocks(1, vec![Some(csr(1, 1, &[&[(0, 2.0)]]))]).unwrap();
        let out = prec_matrices(&ParamMap::default(), &|_| Ok(None), &sys, Some(&[3.0]), true, &elmer_core::NullLogger).unwrap();
        assert_eq!(out[0].as_ref().unwrap().values, vec![3.0]);
        let out = prec_matrices(&ParamMap::default(), &|_| Ok(None), &sys, Some(&[3.0]), false, &elmer_core::NullLogger).unwrap();
        assert!(out[0].is_none());
    }

    #[test]
    fn residual_mode_right_hand_side() {
        let a = csr(2, 2, &[&[(0, 2.0), (1, 1.0)], &[(1, 4.0)]]);
        assert_eq!(residual(&a, &[5.0, 6.0], &[1.0, 2.0]), vec![1.0, -2.0]);
        assert_eq!(residual(&a, &[5.0, 6.0], &[0.0, 0.0]), vec![5.0, 6.0]);
        let mut p = ParamMap::default();
        assert!(refuse_residual_mode(&p, "x").is_ok());
        p.insert("Linear System Residual Mode", elmer_core::Value::Logical(true));
        assert!(check(&p).is_ok() && refuse_residual_mode(&p, "x").is_err());
    }

    #[test]
    fn check_refuses_unported_keys() {
        let mut p = ParamMap::default();
        assert!(check(&p).is_ok());
        p.insert("Prec Matrix Complex Coeff", elmer_core::Value::Real { data: vec![1.0], rows: 1, cols: 1 });
        assert!(check(&p).is_ok());
        p.insert("Prec Matrix Something", elmer_core::Value::Logical(true));
        assert!(check(&p).is_err());
        let mut p = ParamMap::default();
        p.insert("block hdiv system", elmer_core::Value::Logical(true));
        assert!(check(&p).is_err());
    }
}
