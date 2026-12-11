//! `BlockSolveInt` (BlockSolve.F90:5007) and `BlockKrylovIter` (:4417).

use elmer_core::{normalize_key, Communicator, CsrMatrix, Logger, ParamMap, Params, SolveStats, Value};

use crate::inner::{check_converged, iterative};
use crate::namespace::{block_namespace, resolve};
use crate::precond::PrecBlock;
use crate::standard::standard_iter;
use crate::{
    BlockError, BlockLayout, BlockOperator, BlockPreconditioner, BlockSystem, ElmerInner, InnerRecord, InnerSolver,
    PrecSettings,
};

/// The scaling `SolveLinearSystem` applied to the monolithic system before
/// the block solve (`Linear System Scaling`, default on): `A % DiagScaling`
/// and `A % RhsScaling`.
#[derive(Clone, Copy, Debug)]
pub struct OuterScaling<'a> {
    pub diag: &'a [f64],
    pub rhs_scaling: f64,
}

/// What the caller knows that the solver section does not.
#[derive(Clone, Copy, Debug)]
pub struct BlockOptions<'a> {
    /// `Additive Namespaces` (Simulation): keys are also looked up under the
    /// enclosing namespaces (`block:` and `outer:` for an inner solve).
    pub additive_namespaces: bool,
    /// The monolithic scaling, when active. The inner solves then skip their
    /// own scaling unless `Eliminate Nested Scaling = False`, and a Schur
    /// block is solved in the unscaled system.
    pub outer_scaling: Option<OuterScaling<'a>>,
    /// `Global Abort Not Converged` (Simulation, default true).
    pub global_abort: bool,
    /// The matrix of the solver named by `Block Matrix Schur Variable`
    /// (IncompressibleNS sets it with `Block Preconditioner`): the last
    /// block's preconditioning matrix (BlockPrecMatrix, BlockSolve.F90:2523).
    pub schur: Option<&'a CsrMatrix<f64>>,
    /// `Block Solvers` (BlockInitMatrix, BlockSolve.F90:487-497): per block,
    /// the section of the solver whose matrix the block is, which its inner
    /// `SolveLinearSystem` reads (`ASolver % Values`); `None` for a block of
    /// the solver doing the block solve, whose section also carries
    /// BlockMatrixPrec's `ListAddLogical` settings. `None` here: every block
    /// reads the block solve's own section.
    pub sections: Option<&'a [Option<ParamMap>]>,
    /// Per block, `A % COMPLEX` of its matrix, which `Block Scaling` reads
    /// (`CreateBlockMatrixScaling`); `None`: all real.
    pub complex: Option<&'a [bool]>,
    /// The caller split the solver's own matrix (BlockSolveInt without
    /// `Block Solvers`: BlockPickMatrix, BlockPickMatrixPerm and the
    /// splittings feeding it) and refuses the splittings it does not port.
    pub own: bool,
    /// Per block, the tailored preconditioning matrix of BlockPrecMatrix
    /// (`SubMatrix(i,i) % PrecMat`), solved in place of the block.
    pub prec: Option<&'a [Option<CsrMatrix<f64>>]>,
}

impl Default for BlockOptions<'_> {
    fn default() -> Self {
        BlockOptions {
            additive_namespaces: false,
            outer_scaling: None,
            global_abort: true,
            schur: None,
            sections: None,
            complex: None,
            own: false,
            prec: None,
        }
    }
}

/// What a block solve did.
#[derive(Clone, Debug)]
pub struct BlockReport {
    /// Number of blocks (`NoVar`).
    pub nblocks: usize,
    /// The outer iteration; `None` when the right-hand side was zero and the
    /// solver was not called.
    pub outer: Option<SolveStats>,
    /// Preconditioner sweeps (`TotMatrix % NoIters`).
    pub sweeps: usize,
    /// Every inner solve, in order.
    pub inner: Vec<InnerRecord>,
    /// `CompNorm` of the right-hand side and of the solution before and after.
    pub rhs_norm: f64,
    pub start_norm: f64,
    pub solution_norm: f64,
    /// `MaxChange`: `2 |x - x0| / (x + x0)` of the two norms.
    pub max_change: f64,
}

/// Solves `A x = b` with the block strategy of the solver section `params`
/// for a variable of `dofs` components; `x` holds the initial guess. Inner
/// solves use [`ElmerInner`].
#[allow(clippy::too_many_arguments)]
pub fn block_solve(
    params: &ParamMap,
    dofs: usize,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &BlockOptions,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<BlockReport, BlockError> {
    let inner = ElmerInner::new(log, comm, opts.global_abort);
    block_solve_with(params, dofs, a, b, x, opts, Box::new(inner), log, comm)
}

/// Keywords selecting block strategies or features that are not ported.
const UNPORTED_LOGICALS: &[(&str, &str)] = &[
    ("block a-v system", "Block A-V System"),
    ("block hcurl system", "Block Hcurl System"),
    ("block quadratic hcurl system", "Block Quadratic Hcurl System"),
    ("block hdiv system", "Block Hdiv System"),
    ("block re-im system", "Block Re-Im System"),
    ("block nodal system", "Block Nodal System"),
    ("block hor-ver system", "Block Hor-Ver System"),
    ("block cartesian system", "Block Cartesian System"),
    ("block domain system", "Block Domain System"),
    ("block nested system", "Block Nested System"),
    ("block complex system", "Block Complex System"),
    ("block mv monolithic", "Block MV Monolithic"),
    ("block amgx m-v", "Block AMGX M-V"),
    ("block prec reuse", "Block Prec Reuse"),
    ("block split complex", "Block Split Complex"),
    ("block split complex hcurl", "Block Split Complex Hcurl"),
    ("create schur matrix approximation", "Create Schur Matrix Approximation"),
    ("linear system complex", "complex block systems (Linear System Complex)"),
    (
        "linear system residual mode",
        "Linear System Residual Mode with a block solver",
    ),
];

/// Keys of the blocks of other solvers (`Block Solvers`) and their
/// coupling blocks: refused unless the caller assembled those blocks
/// ([`BlockOptions::sections`]).
const SLAVE_KEYS: &[(&str, &str)] = &[
    ("block solvers", "Block Solvers (blocks from other solvers)"),
    ("structure solver index", "fluid-structure coupling blocks"),
    ("plate solver index", "fluid-structure coupling blocks"),
    ("shell solver index", "fluid-structure coupling blocks"),
];

/// Keys (or key prefixes) that are refused when present at all.
const UNPORTED_KEYS: &[(&str, &str)] = &[
    ("schur operator", "Schur Operator"),
    ("schur multiplier", "Schur Multiplier"),
    ("prec matrix", "tailored preconditioning matrices (Prec Matrix ...)"),
];

/// The splittings and settings a caller splitting the solver's own matrix
/// handles itself ([`BlockOptions::own`]).
const OWN_SPLIT_KEYS: &[&str] = &[
    "block a-v system",
    "block hcurl system",
    "block quadratic hcurl system",
    "block hor-ver system",
    "block nested system",
    "block split complex",
    "linear system complex",
    "linear system residual mode",
];

fn refuse_unported(p: &ParamMap, slaves: bool, own: bool, complex: bool) -> Result<(), BlockError> {
    for (k, what) in UNPORTED_LOGICALS {
        if own && OWN_SPLIT_KEYS.contains(k) {
            continue;
        }
        // The caller gave each block's `A % COMPLEX`; its inner solver
        // takes complex blocks.
        if complex && *k == "linear system complex" {
            continue;
        }
        if p.logical(k) == Some(true) {
            return Err(BlockError::Unsupported(format!("{what} in a block linear system")));
        }
    }
    // Block Scaling and the structure couplings come with the blocks of
    // other solvers only.
    if !slaves && !own {
        for (k, what) in [
            ("block scaling", "Block Scaling"),
            ("structure-structure coupling", "Structure-Structure Coupling"),
            ("block monolithic", "Block Monolithic"),
        ] {
            if p.logical(k) == Some(true) {
                return Err(BlockError::Unsupported(format!("{what} in a block linear system")));
            }
        }
    }
    let keys = UNPORTED_KEYS.iter().chain(if slaves { &[][..] } else { SLAVE_KEYS });
    for (k, what) in keys {
        // The caller reads `Prec Matrix Complex Coeff` and refuses the rest.
        if own && *k == "prec matrix" {
            continue;
        }
        if p.0.keys().any(|key| key == k || key.starts_with(&format!("{k} "))) {
            return Err(BlockError::Unsupported(format!("{what} in a block linear system")));
        }
    }
    Ok(())
}

/// [`block_solve`] with a caller-supplied inner solver.
#[allow(clippy::too_many_arguments)]
pub fn block_solve_with<'a>(
    params: &ParamMap,
    dofs: usize,
    a: &CsrMatrix<f64>,
    b: &[f64],
    x: &mut [f64],
    opts: &BlockOptions,
    inner: Box<dyn InnerSolver + 'a>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<BlockReport, BlockError> {
    log.info("BlockSolveInt", "---------------------------------------", 5);
    if opts.sections.is_some() || opts.own {
        return Err(BlockError::fatal(
            "BlockSolveInt",
            "the blocks of other solvers come assembled (block_solve_system)",
        ));
    }
    check_supported(params, opts, comm)?;
    if params.get("block preconditioner").is_none() {
        log.info("BlockSolveInt", "Using block preconditioning mode by default", 4);
    }
    let n = a.nrows;
    if b.len() < n || x.len() < n {
        return Err(BlockError::fatal(
            "BlockSolveInt",
            "right-hand side or solution shorter than the matrix",
        ));
    }
    let layout = BlockLayout::from_params(params, dofs)?;
    if layout.nblocks < 2 {
        // BlockSolveInt hands a single block to DefaultSolve under `outer:`.
        return Err(BlockError::Unsupported("a block linear system of one block".into()));
    }
    log.info(
        "BlockInitMatrix",
        &format!("Block matrix will be of size {}", layout.nblocks),
        6,
    );
    let eliminate_zero = params.logical("block eliminate zero submatrices") == Some(true);
    let sys = BlockSystem::split(a, layout, eliminate_zero)?;
    for i in 0..sys.nblocks() {
        if sys.block(i, i).is_none() {
            return Err(BlockError::fatal(
                "BlockKrylovIter",
                format!("Submatrix {} not associated!", 11 * (i + 1)),
            ));
        }
    }
    let mut xb = sys.gather(x);
    let bb = sys.gather(b);
    let report = solve_system(params, &sys, &bb, &mut xb, opts, inner, log, comm)?;
    sys.scatter(&xb, x);
    log.info("BlockSolveInt", "All done", 4);
    log.info("BlockSolveInt", "-------------------------------------------------", 5);
    Ok(report)
}

/// The block solve of a system assembled per block (`BlockSolver` without a
/// `Procedure`, MainUtils.F90:4323): `b` and `x` are block-ordered (the block
/// variables one after the other). Inner solves use `inner`.
#[allow(clippy::too_many_arguments)]
pub fn block_solve_system<'a>(
    params: &ParamMap,
    sys: &BlockSystem,
    b: &[f64],
    x: &mut [f64],
    opts: &BlockOptions,
    inner: Box<dyn InnerSolver + 'a>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<BlockReport, BlockError> {
    check_supported(params, opts, comm)?;
    if opts.sections.is_some_and(|s| s.len() != sys.nblocks()) {
        return Err(BlockError::fatal("BlockInitMatrix", "one solver section per block expected"));
    }
    if params.logical("block monolithic") == Some(true) {
        return Err(BlockError::fatal("BlockSolveInt", "a monolithic block system goes through block_monolithic_system"));
    }
    if sys.nblocks() < 2 && !opts.own {
        // BlockSolver hands a single block to DefaultSolve under `outer:`;
        // a solver's own matrix comes here as one block only with `Block
        // Nested System`, whose BlockKrylovIter runs (BlockSolve.F90:5328).
        return Err(BlockError::Unsupported("a block linear system of one block".into()));
    }
    if b.len() < sys.size() || x.len() < sys.size() {
        return Err(BlockError::fatal(
            "BlockSolver",
            "right-hand side or solution shorter than the block system",
        ));
    }
    solve_system(params, sys, b, x, opts, inner, log, comm)
}

/// `Block Monolithic` of the blocks of other solvers: `BlockSolveInt`
/// (BlockSolve.F90:5314-5346) with `Block Scaling` (`CreateBlockMatrixScaling`,
/// `DoBlockMatrixScaling`) and the real branch of `BlockMonolithicSolve`
/// (BlockSolve.F90:4677): the block rows, scaled, laid side by side in one
/// CRS matrix (`CollMat`, each row's blocks in column-block order) with the
/// diagonal blocks' right-hand sides. The caller solves it with the
/// section's `outer:` view (`SolveLinearSystem(CollMat, ...)`); the block
/// scaling changes the system, not its solution.
pub fn block_monolithic_system(
    params: &ParamMap,
    sys: &BlockSystem,
    b: &[f64],
    opts: &BlockOptions,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<(CsrMatrix<f64>, Vec<f64>), BlockError> {
    check_supported(params, opts, comm)?;
    if opts.sections.is_none_or(|s| s.len() != sys.nblocks()) {
        return Err(BlockError::fatal("BlockInitMatrix", "one solver section per block expected"));
    }
    if params.logical("block monolithic") != Some(true) {
        return Err(BlockError::fatal("BlockMonolithicSolve", "Block Monolithic is not set"));
    }
    if opts.complex.is_some_and(|c| c.iter().any(|&x| x)) {
        return Err(BlockError::Unsupported("a complex monolithic block system".into()));
    }
    if sys.nblocks() < 2 {
        return Err(BlockError::Unsupported("a block linear system of one block".into()));
    }
    if b.len() < sys.size() {
        return Err(BlockError::fatal("BlockSolveInt", "right-hand side shorter than the block system"));
    }
    let nb = sys.nblocks();
    let scaled;
    let (sys, b): (&BlockSystem, Vec<f64>) = if params.logical("block scaling") == Some(true) {
        let diag = block_matrix_scaling(params, sys, None, log);
        log.info("DoBlockMatrixScaling", "Performing block matrix row equilibration", 12);
        scaled = scale_rows(sys, &diag);
        let bs = (0..nb).flat_map(|k| b[sys.range(k)].iter().zip(&diag[k]).map(|(b, d)| d * b)).collect();
        (&scaled, bs)
    } else {
        (sys, b[..sys.size()].to_vec())
    };
    log.info("BlockSolveInt", "Using monolithic strategy for the block", 6);
    log.info("BlockMonolithicSolve", "Solving block matrix as monolithic!", 6);
    Ok((monolithic_matrix(sys), b))
}

/// `CollMat` of BlockMonolithicSolve's real branch (BlockSolve.F90:4843-4880).
/// Of a system of mass blocks on the stiffness blocks' patterns (zero
/// where a block has none), its values are `CollMat % MassValues`.
pub fn monolithic_matrix(sys: &BlockSystem) -> CsrMatrix<f64> {
    let nb = sys.nblocks();
    let n = sys.size();
    let mut c = CsrMatrix { nrows: n, ncols: n, row_ptr: Vec::with_capacity(n + 1), col_idx: Vec::new(), values: Vec::new(), diag: None };
    c.row_ptr.push(0);
    for r in 0..nb {
        for i in 0..sys.range(r).len() {
            for col in 0..nb {
                let Some(a) = sys.block(r, col) else { continue };
                if a.row_ptr.len() < i + 2 {
                    continue;
                }
                let off = sys.range(col).start as u32;
                for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                    c.col_idx.push(off + a.col_idx[k]);
                    c.values.push(a.values[k]);
                }
            }
            c.row_ptr.push(c.values.len());
        }
    }
    c
}

/// Refusals shared by both entry points.
fn check_supported(params: &ParamMap, opts: &BlockOptions, comm: &dyn Communicator) -> Result<(), BlockError> {
    if comm.size() > 1 {
        return Err(BlockError::Unsupported("parallel block linear systems".into()));
    }
    refuse_unported(params, opts.sections.is_some(), opts.own, opts.complex.is_some())?;
    if opts.own && (opts.sections.is_some() || opts.schur.is_some()) {
        return Err(BlockError::fatal(
            "BlockSolveInt",
            "the solver's own matrix split with other solvers' blocks or a Schur matrix",
        ));
    }
    if opts.own && opts.outer_scaling.is_some() && opts.prec.is_some_and(|p| p.iter().any(Option::is_some)) {
        // DoPrecScaling (BlockSolve.F90:3934-3961) of a picked block.
        return Err(BlockError::Unsupported(
            "tailored preconditioning matrices in the scaled system of a solver's own matrix".into(),
        ));
    }
    if opts.own {
        if params.logical("block scaling precmatrix") == Some(true) {
            return Err(BlockError::Unsupported("Block Scaling PrecMatrix".into()));
        }
        if params.logical("block preconditioner") == Some(false) && params.logical("block scaling") == Some(true) {
            return Err(BlockError::Unsupported("Block Scaling with Block Preconditioner = False".into()));
        }
    }
    if opts.sections.is_some() {
        if opts.schur.is_some() || opts.outer_scaling.is_some() {
            return Err(BlockError::Unsupported(
                "a Schur matrix or an outer scaling with the blocks of other solvers".into(),
            ));
        }
        if params.logical("block scaling precmatrix") == Some(true) {
            return Err(BlockError::Unsupported("Block Scaling PrecMatrix".into()));
        }
        if params.logical("block preconditioner") == Some(false) {
            return Err(BlockError::Unsupported(
                "Block Preconditioner = False with the blocks of other solvers".into(),
            ));
        }
    }
    if params.get("block matrix schur variable").is_some() && opts.schur.is_none() {
        return Err(BlockError::fatal(
            "BlockPrecMatrix",
            "Schur matrix does not exist for: Block Matrix Schur Variable",
        ));
    }
    Ok(())
}

/// `Block Preconditioner` (default true) picks `BlockKrylovIter`, else
/// `BlockStandardIter`; both run under `outer:`.
#[allow(clippy::too_many_arguments)]
fn solve_system<'a>(
    params: &ParamMap,
    sys: &BlockSystem,
    b: &[f64],
    x: &mut [f64],
    opts: &BlockOptions,
    inner: Box<dyn InnerSolver + 'a>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<BlockReport, BlockError> {
    if params.logical("block preconditioner") == Some(false) {
        log.info("BlockSolveInt", "Using block solution strategy", 6);
        standard(params, sys, b, x, opts, inner, log)
    } else {
        log.info("BlockSolveInt", "Using block preconditioning strategy", 6);
        krylov_iter(params, sys, b, x, opts, inner, log, comm)
    }
}

/// `BlockStandardIter` under `outer:`, with `block:` and `block NN:` for the
/// corrections.
fn standard<'a>(
    params: &ParamMap,
    sys: &BlockSystem,
    b: &[f64],
    x: &mut [f64],
    opts: &BlockOptions,
    mut inner: Box<dyn InnerSolver + 'a>,
    log: &dyn Logger,
) -> Result<BlockReport, BlockError> {
    let nb = sys.nblocks();
    let add = opts.additive_namespaces;
    let outer = resolve(params, &["outer:"], add);
    let order = block_order(&outer, nb)?;
    let views = |base: &ParamMap| -> Vec<ParamMap> {
        (0..nb)
            .map(|i| resolve(base, &["outer:", "block:", &block_namespace(i)], add))
            .collect()
    };
    let first = views(params);
    // BlockSolve.F90:4296: from the second iteration on the preconditioners
    // are not recomputed.
    let mut later = params.clone();
    later.insert("no precondition recompute", Value::Logical(true));
    let later = views(&later);
    // The tailored matrix replaces the block as is: BlockStandardIter does no
    // DoPrecScaling.
    let prec: Vec<Option<PrecBlock<'_>>> = prec_blocks(sys, opts)?
        .into_iter()
        .map(|p| p.map(|p| PrecBlock { unscale: None, ..p }))
        .collect();
    let start_norm = comp_norm(&x[..sys.size()]);
    let out = standard_iter(&outer, &order, [&first, &later], &prec, sys, b, x, &mut *inner, log)?;
    let solution_norm = comp_norm(&x[..sys.size()]);
    Ok(BlockReport {
        nblocks: nb,
        sweeps: out.stats.iterations,
        max_change: out.stats.residual,
        outer: Some(out.stats),
        inner: out.records,
        rhs_norm: comp_norm(&b[..sys.size()]),
        start_norm,
        solution_norm,
    })
}

/// `BlockKrylovIter`: the outer iteration under `outer:`, on block-ordered
/// vectors. With `Block Scaling` (BlockSolveInt, BlockSolve.F90:5308-5311)
/// the outer iteration runs in the row-equilibrated block system
/// (`CreateBlockMatrixScaling`, `DoBlockMatrixScaling`); each diagonal
/// block is taken back to the unscaled system in place around its solve
/// (BlockMatrixPrec, :3929 and :4105). The solution needs no back-scaling.
#[allow(clippy::too_many_arguments)]
fn krylov_iter<'a>(
    params: &ParamMap,
    sys: &BlockSystem,
    bb: &[f64],
    xb: &mut [f64],
    opts: &BlockOptions,
    inner: Box<dyn InnerSolver + 'a>,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<BlockReport, BlockError> {
    let nb = sys.nblocks();
    let ndim = sys.size();
    let (bb, xb) = (&bb[..ndim], &mut xb[..ndim]);

    let scaling = if params.logical("block scaling") == Some(true) {
        Some(block_matrix_scaling(params, sys, opts.complex, log))
    } else {
        None
    };
    let scaled_b: Vec<f64>;
    // The system the outer product and the sweeps share and change.
    let (op_sys, bb) = match &scaling {
        Some(diag) => {
            log.info("DoBlockMatrixScaling", "Performing block matrix row equilibration", 12);
            scaled_b = (0..nb)
                .flat_map(|k| bb[sys.range(k)].iter().zip(&diag[k]).map(|(b, d)| d * b))
                .collect();
            (scale_rows(sys, diag), &scaled_b[..])
        }
        None => (sys.clone(), bb),
    };
    let op_sys = std::sync::Mutex::new(op_sys);

    let rhs_norm = comp_norm(bb);
    log.info("BlockKrylovIter", &format!("Rhs norm at start: {rhs_norm:12.5E}"), 10);
    let mut report = BlockReport {
        nblocks: nb,
        outer: None,
        sweeps: 0,
        inner: Vec::new(),
        rhs_norm,
        start_norm: 0.0,
        solution_norm: 0.0,
        max_change: 0.0,
    };
    if rhs_norm < f64::EPSILON {
        log.warn(
            "BlockKrylovIter",
            "With zero'ish r.h.s. it does not make sense to call the solver!",
        );
        return Ok(report);
    }
    let prev = comp_norm(xb);
    report.start_norm = prev;
    log.info("BlockKrylovIter", &format!("Solution norm at start: {prev:12.5E}"), 10);

    let add = opts.additive_namespaces;
    let outer = resolve(params, &["outer:"], add);
    let mut settings = prec_settings(params, &outer, sys, opts, add)?;
    if let Some(diag) = scaling {
        for (i, prec) in settings.prec.iter().enumerate().take(nb) {
            if sys.block(i, i).is_none() && prec.is_none() {
                return Err(BlockError::fatal("BlockKrylovIter", format!("Submatrix {} not associated!", 11 * (i + 1))));
            }
        }
        settings.scaling = Some(diag);
    }
    let mv_dummy = (0..nb).map(|i| dummy(&outer, i)).collect();

    let op = BlockOperator::new(&op_sys, mv_dummy);
    let prec = BlockPreconditioner::new(&op_sys, settings, inner);
    // The outer IterSolver gets the block operator and preconditioner; the
    // stationary methods read matrix entries and have none to read.
    let mut solver = iterative(&outer, None)?;
    let stats = solver.solve(&op, &prec, bb, xb, comm);
    if let Some(e) = prec.take_error() {
        return Err(e);
    }
    let stats = stats?;
    report.sweeps = prec.applications();
    report.inner = prec.records();
    check_converged(&outer, &stats.status, opts.global_abort)?;
    log.info("BlockKrylovIter", "Finished block system iteration", 18);

    let xnorm = comp_norm(xb);
    log.info("BlockKrylovIter", &format!("Solution norm: {xnorm:12.5E}"), 8);
    report.max_change = 2.0 * (xnorm - prev).abs() / (xnorm + prev);
    log.info(
        "BlockKrylovIter",
        &format!("Relative change: {:12.5E}", report.max_change),
        8,
    );
    report.solution_norm = xnorm;
    report.outer = Some(stats);
    Ok(report)
}

/// `CreateBlockMatrixScaling` (BlockSolve.F90:3353): for each block row
/// `k` the 1-norms of its rows over every block `(k, l)` (only `(k, k)`
/// with `Block Scaling Diagonal`), inverted where above `EPSILON`, else 1.
/// A complex block row (`complex[k]`) sums the moduli of the interleaved
/// pairs into its real rows and scales the imaginary rows alike.
fn block_matrix_scaling(params: &ParamMap, sys: &BlockSystem, complex: Option<&[bool]>, log: &dyn Logger) -> Vec<Vec<f64>> {
    let nb = sys.nblocks();
    let diag_only = params.logical("block scaling diagonal") == Some(true);
    let mut out = Vec::with_capacity(nb);
    let mut blocknrm = 0.0f64;
    // The complex flag of the first block with rows holds for all.
    let cplx = complex.is_some_and(|c| (0..nb).find(|&k| sys.block(k, k).is_some_and(|a| a.nrows > 0)).is_some_and(|k| c[k]));
    let m = if cplx { 2 } else { 1 };
    for k in 0..nb {
        let mut diag = vec![0.0f64; sys.range(k).len()];
        for l in 0..nb {
            if diag_only && k != l {
                continue;
            }
            let Some(a) = sys.block(k, l) else { continue };
            for i in (0..a.nrows).step_by(m) {
                let span = a.row_ptr[i]..a.row_ptr[i + 1];
                let mut tmp = 0.0;
                if cplx {
                    for j in span.step_by(2) {
                        tmp += (a.values[j].powi(2) + a.values[j + 1].powi(2)).sqrt();
                    }
                } else {
                    for j in span {
                        tmp += a.values[j].abs();
                    }
                }
                diag[i] += tmp;
            }
        }
        let nrm = diag.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        blocknrm = blocknrm.max(nrm);
        for i in (0..diag.len()).step_by(m) {
            diag[i] = if diag[i] > f64::EPSILON { 1.0 / diag[i] } else { 1.0 };
        }
        if cplx {
            for i in (1..diag.len()).step_by(2) {
                diag[i] = diag[i - 1];
            }
        }
        log.info(
            "CreateBlockMatrixScaling",
            &format!("Unscaled matrix norm for block {}: {nrm:12.5E}", k + 1),
            10,
        );
        out.push(diag);
    }
    log.info("CreateBlockMatrixScaling", &format!("Unscaled matrix norm: {blocknrm:12.5E}"), 7);
    out
}

/// `DoBlockMatrixScaling(.FALSE.)` on a copy: every row of block row `k`
/// times `diag[k]`.
fn scale_rows(sys: &BlockSystem, diag: &[Vec<f64>]) -> BlockSystem {
    let mut out = sys.clone();
    let nb = sys.nblocks();
    for (ix, b) in out.blocks.iter_mut().enumerate() {
        let Some(a) = b else { continue };
        let d = &diag[ix / nb];
        for i in 0..a.nrows {
            for v in &mut a.values[a.row_ptr[i]..a.row_ptr[i + 1]] {
                *v *= d[i];
            }
        }
    }
    out
}

/// `Block Order` (1-based) as 0-based block indices, default `0..nb`.
fn block_order(outer: &ParamMap, nb: usize) -> Result<Vec<usize>, BlockError> {
    Ok(match outer.get("block order") {
        Some(Value::Integer(o)) => {
            if o.len() != nb {
                return Err(BlockError::fatal(
                    "BlockMatrixPrec",
                    format!("Block Order size should be {nb}"),
                ));
            }
            let mut seen = vec![false; nb];
            let mut order = Vec::with_capacity(nb);
            for &k in o {
                if k < 1 || k as usize > nb || seen[k as usize - 1] {
                    return Err(BlockError::fatal(
                        "BlockMatrixPrec",
                        "Block Order is not a permutation of the blocks",
                    ));
                }
                seen[k as usize - 1] = true;
                order.push(k as usize - 1);
            }
            order
        }
        Some(_) => {
            return Err(BlockError::fatal(
                "BlockMatrixPrec",
                "Block Order is not an integer array",
            ))
        }
        None => (0..nb).collect(),
    })
}

/// `CompNorm` (BlockSolve.F90:2853), serial: `sqrt(sum x^2 / n)`.
pub fn comp_norm(x: &[f64]) -> f64 {
    (x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64).sqrt()
}

/// `Dummy block i` (1-based in the keyword) in the view `p`.
fn dummy(p: &ParamMap, i: usize) -> bool {
    p.logical(&format!("dummy block {}", i + 1)) == Some(true)
}

/// The settings `BlockMatrixPrec` reads. `outer` is the section under
/// `outer:`, where the outer iteration calls the preconditioner.
fn prec_settings<'a>(
    params: &ParamMap,
    outer: &ParamMap,
    sys: &BlockSystem,
    opts: &BlockOptions<'a>,
    add: bool,
) -> Result<PrecSettings<'a>, BlockError> {
    let nb = sys.nblocks();
    let order = block_order(outer, nb)?;
    let gauss_seidel = outer.logical("block gauss-seidel") == Some(true);
    // BlockMatrixPrec.F90:3870-3876: with the outer scaling active, nested
    // scaling is eliminated unless asked otherwise.
    let no_nested_scaling = opts.outer_scaling.is_some() && outer.logical("eliminate nested scaling").unwrap_or(true);
    let prec = prec_blocks(sys, opts)?;
    // The ListAddLogical calls of BlockMatrixPrec put plain keys in the
    // section, below any namespaced spelling. `Linear System Skip Scaling`
    // is set around the solve of an ordinary block and reset after it, so a
    // block solved with a Schur matrix sees it false.
    let mut base = params.clone();
    base.insert("linear system skip complex", Value::Logical(false));
    base.insert("linear system skip loads", Value::Logical(true));
    let block_view = resolve(&base, &["outer:", "block:"], add);
    let dummy = (0..nb).map(|i| dummy(&block_view, i)).collect();
    let mut inner = Vec::with_capacity(nb);
    let mut later = Vec::with_capacity(nb);
    let mut passive = vec![vec![false; nb]; nb];
    for i in 0..nb {
        let ns = block_namespace(i);
        let mut base = base.clone();
        if no_nested_scaling {
            let skip = !prec[i].as_ref().is_some_and(|p| p.unscale.is_some());
            base.insert("linear system skip scaling", Value::Logical(skip));
        }
        let view = resolve(&base, &["outer:", "block:", &ns], add);
        base.insert("linear system refactorize", Value::Logical(false));
        let view_later = resolve(&base, &["outer:", "block:", &ns], add);
        for (k, row) in passive.iter_mut().enumerate() {
            let key = normalize_key(&format!("block gauss-seidel passive {}{}", k + 1, i + 1));
            row[i] = view.logical(&key) == Some(true);
        }
        // A block of another solver is solved with that solver's section
        // (`SolveLinearSystem(A, ..., ASolver)`), under the same namespaces.
        match opts.sections.and_then(|s| s[i].as_ref()) {
            Some(own) => {
                let own = resolve(own, &["outer:", "block:", &ns], add);
                later.push(own.clone());
                inner.push(own);
            }
            None => {
                inner.push(view);
                later.push(view_later);
            }
        }
    }
    Ok(PrecSettings {
        order,
        gauss_seidel,
        dummy,
        inner,
        later,
        passive,
        prec,
        scaling: None,
    })
}

/// The preconditioning matrix of each block: the Schur matrix for the last
/// one, with `DoPrecScaling` when the monolithic system is scaled.
fn prec_blocks<'a>(sys: &BlockSystem, opts: &BlockOptions<'a>) -> Result<Vec<Option<PrecBlock<'a>>>, BlockError> {
    let nb = sys.nblocks();
    let mut prec: Vec<Option<PrecBlock<'a>>> = vec![None; nb];
    if let Some(own) = opts.prec {
        if own.len() != nb {
            return Err(BlockError::fatal("BlockPrecMatrix", "one preconditioning matrix slot per block expected"));
        }
        for (i, m) in own.iter().enumerate() {
            let Some(m) = m.as_ref().filter(|m| m.nrows > 0) else { continue };
            if m.nrows != sys.range(i).len() || m.ncols != m.nrows {
                return Err(BlockError::fatal(
                    "BlockPrecMatrix",
                    format!("preconditioning matrix of size {} does not fit block {}", m.nrows, 11 * (i + 1)),
                ));
            }
            prec[i] = Some(PrecBlock { matrix: m, unscale: None });
        }
    }
    let Some(schur) = opts.schur else { return Ok(prec) };
    let last = nb - 1;
    if schur.nrows == 0 {
        return Ok(prec);
    }
    if schur.nrows != sys.range(last).len() || schur.ncols != schur.nrows {
        return Err(BlockError::fatal(
            "BlockPrecMatrix",
            format!("Schur matrix of size {} does not fit block {}", schur.nrows, 11 * nb),
        ));
    }
    let unscale = match opts.outer_scaling {
        None => None,
        Some(sc) => {
            // `DiagScaling(k::l)`: component k of every node, k the block's
            // only component (`InvBlockStruct`).
            let Some(layout) = &sys.layout else {
                return Err(BlockError::Unsupported(
                    "a Schur block in the scaled system of a block-assembled system".into(),
                ));
            };
            let comps: Vec<usize> = (0..layout.comps).filter(|&c| layout.block_of[c] == last).collect();
            let [k] = comps[..] else {
                return Err(BlockError::fatal(
                    "BlockMatrixPrec",
                    format!("Cannot define the originating block {} for scaling!", nb),
                ));
            };
            let d: Vec<f64> = sc.diag.iter().skip(k).step_by(layout.comps).copied().collect();
            if d.len() != schur.nrows {
                return Err(BlockError::fatal(
                    "BlockMatrixPrec",
                    "DiagScaling does not fit the Schur matrix",
                ));
            }
            Some((d, sc.rhs_scaling))
        }
    };
    prec[last] = Some(PrecBlock { matrix: schur, unscale });
    Ok(prec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{NullLogger, SerialComm};

    fn csr(nrows: usize, ncols: usize, rows: &[&[(u32, f64)]]) -> CsrMatrix<f64> {
        let mut a = CsrMatrix { nrows, ncols, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for r in rows {
            for &(c, v) in *r {
                a.col_idx.push(c);
                a.values.push(v);
            }
            a.row_ptr.push(a.values.len());
        }
        a
    }

    /// Blocks 11 = [2 1; 1 4], 22 = [5], 12 = [1; 0], 21 = [0 -2].
    fn system() -> BlockSystem {
        let a11 = csr(2, 2, &[&[(0, 2.0), (1, 1.0)], &[(0, 1.0), (1, 4.0)]]);
        let a12 = csr(2, 1, &[&[(0, 1.0)], &[]]);
        let a21 = csr(1, 2, &[&[(1, -2.0)]]);
        let a22 = csr(1, 1, &[&[(0, 5.0)]]);
        BlockSystem::from_blocks(2, vec![Some(a11), Some(a12), Some(a21), Some(a22)]).unwrap()
    }

    fn params(keys: &[&str]) -> ParamMap {
        let mut p = ParamMap::new();
        for k in keys {
            p.insert(k, Value::Logical(true));
        }
        p
    }

    /// CreateBlockMatrixScaling: one over the row's 1-norm over its whole
    /// block row, or over the diagonal block with `Block Scaling Diagonal`.
    #[test]
    fn block_scaling_row_norms() {
        let sys = system();
        let d = block_matrix_scaling(&params(&[]), &sys, None, &NullLogger);
        assert_eq!(d, vec![vec![1.0 / 4.0, 1.0 / 5.0], vec![1.0 / 7.0]]);
        let d = block_matrix_scaling(&params(&["block scaling diagonal"]), &sys, None, &NullLogger);
        assert_eq!(d, vec![vec![1.0 / 3.0, 1.0 / 5.0], vec![1.0 / 5.0]]);
        let s = scale_rows(&sys, &d);
        assert_eq!(s.block(0, 1).unwrap().values, vec![1.0 / 3.0]);
        assert_eq!(s.block(1, 0).unwrap().values, vec![-2.0 / 5.0]);
    }

    /// BlockMonolithicSolve's CollMat: each row's blocks side by side in
    /// column-block order, with the diagonal blocks' right-hand sides.
    #[test]
    fn monolithic_collects_block_rows() {
        let sys = system();
        let sections = vec![None, Some(ParamMap::new())];
        let opts = BlockOptions { sections: Some(&sections), ..Default::default() };
        let p = params(&["block monolithic"]);
        let (a, b) = block_monolithic_system(&p, &sys, &[1.0, 2.0, 3.0], &opts, &NullLogger, &SerialComm).unwrap();
        assert_eq!(a.row_ptr, vec![0, 3, 5, 7]);
        assert_eq!(a.col_idx, vec![0, 1, 2, 0, 1, 1, 2]);
        assert_eq!(a.values, vec![2.0, 1.0, 1.0, 1.0, 4.0, -2.0, 5.0]);
        assert_eq!(b, vec![1.0, 2.0, 3.0]);
        // Without the slave sections (the solver's own matrix split) the
        // monolithic route stays refused.
        let opts = BlockOptions::default();
        assert!(matches!(
            block_monolithic_system(&p, &sys, &[1.0, 2.0, 3.0], &opts, &NullLogger, &SerialComm),
            Err(BlockError::Unsupported(_))
        ));
    }
}
