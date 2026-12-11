//! Cluster multigrid (`Linear System Solver = Multigrid`, `MG Method =
//! cluster`) as the solver of a block (`BlockStandardIter` ->
//! `SolveLinearSystem` -> `MultiGridSolve` -> `CMGSolve`): the cycle
//! (`CMGSolve` / `CMGSweep`, Multigrid.F90:5034-5560), the transfers
//! (`CRS_ClusterProject`, :5628), the coarse matrices
//! (`CRS_ClusterMatrixCreate`, :5696) and the clustering of matrix
//! connections (`ChooseClusterNodes` default method, `CMGBonds`,
//! `CMGClusterForm`, ClusteringMethods.F90:731-1660), smoothed by
//! [`crate::multigrid::mg_smooth`] (`MGSmooth`) with `CRS_MatrixVectorMultiply`'s
//! general product, the lowest level solved by the band LU of
//! `DirectSolver`'s default (`banded`).
//!
//! The hierarchy is built on a block's first solve and kept with the block
//! (`Matrix1 % Parent`): the later solves of the block reuse it.
//! [`BlockMultigrid`] picks this method or the algebraic one
//! ([`crate::amg::BlockHierarchy`]) by `MG Method`.
//!
//! Refused: the other `MG Cluster Method`s, `MG Cluster Size` other than 0,
//! `MG Strong Connection Maximum` / `Minimum`, `MG Recompute Projector`, `MG
//! Cluster Save`, `MG Matrix Enforce Zero Rowsum`, lowest-level solvers
//! other than the banded direct one, the `bicgstab` smoother (its ILU) and
//! parallel runs.

use std::time::Instant;

use elmer_core::{normalize_key, CsrMatrix, DirectSolver, Logger, ParamMap, Params, Value};

use crate::amg;
use crate::error::SolverError;
use crate::multigrid::{e_fmt, mg_smooth, smoothing_rounds, MgOptions};

/// `CRS_MatrixVectorMultiply` for the matrices here (`A % ndeg` of a block
/// or a cluster matrix takes the general loop).
fn product(a: &CsrMatrix<f64>, x: &[f64], y: &mut [f64]) {
    elmer_sparse::spmv(a, x, y);
}

/// `SQRT(DOT_PRODUCT(x, x))` / `SQRT(SUM(x**2))`.
fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

/// One level of the hierarchy: the node clusters `cf` of the finer
/// matrix (`Matrix1 % Gorder`, 1-based cluster numbers, 0 for none) and the
/// coarse matrix (`Matrix1 % Parent`).
struct ClusterLevel {
    cf: Vec<usize>,
    coarse: CsrMatrix<f64>,
}

/// The keywords `CMGSolve`, `ChooseClusterNodes`, `CMGBonds`,
/// `CMGClusterForm` and `CRS_ClusterMatrixCreate` read.
#[derive(Clone, Debug)]
struct CmgOptions {
    /// `Solver % MultiGridTotal`: the larger of `MG Levels` and `Multigrid
    /// Levels` (SolveCore.F90:1348).
    total: usize,
    mg: MgOptions,
    /// `MG Normalize RHS`.
    normalize: bool,
    /// `MG Lowest Linear Solver Limit` (20).
    direct_limit: usize,
    /// `MG Eliminate Dirichlet` (true; the finest level only).
    eliminate_dirichlet: bool,
    /// `MG Cluster Alpha`, per inverse level; empty when not given.
    alpha: Vec<f64>,
    /// `MG Determining Component` (1).
    component1: usize,
    /// `MG Strong Connection Limit` (0.06), `MG Eliminate Dirichlet Limit`
    /// (1e-8).
    strong_lim: f64,
    dir_lim: f64,
    /// `MG Boundary Priority` (1), `MG Cluster Priority` (`MIN(1,
    /// BoundPoints+1)`), `MG Cluster Orphans` (true).
    bound_points: i64,
    cluster_points: i64,
    cluster_orphans: bool,
    /// `MG Matrix Create Epsilon` (`SQRT(TINY)`).
    epsilon: f64,
}

/// `MultiGridSolve`'s method (Multigrid.F90:82): `MG Method`, else the first
/// of `MG Algebraic`, `MG Cluster` and `MG PElement`, else `geometric`.
fn mg_method(p: &ParamMap) -> String {
    p.string("mg method").map(normalize_key).unwrap_or_else(|| {
        if p.logical("mg algebraic") == Some(true) {
            "algebraic".into()
        } else if p.logical("mg cluster") == Some(true) {
            "cluster".into()
        } else if p.logical("mg pelement") == Some(true) {
            "p".into()
        } else {
            "geometric".into()
        }
    })
}

/// The lowest level of `method` multigrid is solved by the default `Linear
/// System Direct Method`, `banded`; another one is refused.
pub(crate) fn banded_lowest(p: &ParamMap, method: &str) -> Result<(), SolverError> {
    if let Some(m) = p.string("mglowest: linear system direct method").or_else(|| p.string("linear system direct method")) {
        if normalize_key(m) != "banded" {
            return Err(SolverError::Unsupported(format!("{method} multigrid lowest level with Linear System Direct Method = {m}")));
        }
    }
    Ok(())
}

/// `Solver % MultiGridTotal` (the larger of `MG Levels` and `Multigrid
/// Levels`, SolveCore.F90:1348) and the cycle and smoother keywords
/// `AMGSolve`, `CMGSolve` and `MGSmooth` share.
pub(crate) fn cycle_options(p: &ParamMap, dofs: usize, method: &str) -> Result<(usize, MgOptions), SolverError> {
    let ints = |k: &str| match p.get(k) {
        Some(Value::Integer(v)) => Some(v.iter().map(|&i| i.max(0) as usize).collect::<Vec<_>>()),
        _ => None,
    };
    // MGSmooth (Smoothers.F90:185-198).
    let smoother = p
        .string("mg smoother")
        .or_else(|| p.string("linear system iterative method"))
        .map(normalize_key)
        .unwrap_or_else(|| if dofs == 1 { "sgs".into() } else { "bsgs".into() });
    if !["jacobi", "sgs", "bsgs"].contains(&smoother.as_str()) {
        return Err(SolverError::Unsupported(format!("{method} multigrid smoother {smoother}")));
    }
    let total = [p.integer("mg levels"), p.integer("multigrid levels")]
        .into_iter()
        .flatten()
        .map(|k| k.max(1) as usize)
        .max()
        .unwrap_or(0);
    // The finest level's `MG Max Iterations`, else `Linear System Max
    // Iterations` of a multigrid solver.
    let multigrid = p.string("linear system solver").is_some_and(|s| normalize_key(s) == "multigrid");
    let max_iter = p
        .integer("mg max iterations")
        .or_else(|| if multigrid { Some(p.integer("linear system max iterations").unwrap_or(0)) } else { Some(1) })
        .unwrap_or(1)
        .max(0) as usize;
    let mg = MgOptions {
        max_iter,
        tolerance: p
            .real("mg convergence tolerance")
            .or_else(|| p.real("linear system convergence tolerance"))
            .unwrap_or(0.0),
        level_max_iter: p.integer("mg level max iterations").map_or(1, |i| i.max(0) as usize),
        level_tolerance: p.real("mg level convergence tolerance").unwrap_or(f64::MAX),
        sweeps: ints("mg sweeps").unwrap_or_else(|| vec![1]),
        pre: ints("mg pre smoothing iterations").unwrap_or_else(|| vec![1]),
        post: ints("mg post smoothing iterations").unwrap_or_else(|| vec![1]),
        smoother,
    };
    Ok((total, mg))
}

impl CmgOptions {
    fn from_params(p: &ParamMap, dofs: usize) -> Result<Self, SolverError> {
        if let Some(m) = p.string("mg cluster method").map(normalize_key) {
            if m != "default" {
                return Err(SolverError::Unsupported(format!("MG Cluster Method = {m}")));
            }
        }
        for k in ["mg recompute projector", "mg cluster save", "mg matrix enforce zero rowsum", "mg lowest linear solver iterative"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("cluster multigrid with {k}")));
            }
        }
        if let Some(s) = p.string("mg lowest linear solver").or_else(|| p.string("mglowest: linear system solver")) {
            if normalize_key(s) != "direct" {
                return Err(SolverError::Unsupported(format!("MG Lowest Linear Solver = {s}")));
            }
        }
        banded_lowest(p, "cluster")?;
        if p.integer("mg cluster size").is_some_and(|k| k != 0) {
            return Err(SolverError::Unsupported("MG Cluster Size other than 0".into()));
        }
        for k in ["mg strong connection maximum", "mg strong connection minimum"] {
            if p.integer(k).is_some_and(|k| k > 0) {
                return Err(SolverError::Unsupported(format!("cluster multigrid with {k}")));
            }
        }
        let (total, mg) = cycle_options(p, dofs, "cluster")?;
        let alpha = match p.get("mg cluster alpha") {
            Some(Value::Real { rows, cols, data }) => (0..*rows).map(|i| data[i * cols]).collect(),
            _ => Vec::new(),
        };
        let bound_points = p.integer("mg boundary priority").map_or(1, i64::from);
        Ok(Self {
            total,
            mg,
            normalize: p.logical("mg normalize rhs") == Some(true),
            direct_limit: p.integer("mg lowest linear solver limit").map_or(20, |k| k.max(0) as usize),
            eliminate_dirichlet: p.logical("mg eliminate dirichlet").unwrap_or(true),
            alpha,
            component1: if dofs > 1 {
                p.integer("mg determining component").map_or(1, |k| (k.max(1) as usize).min(dofs))
            } else {
                1
            },
            strong_lim: p.real("mg strong connection limit").unwrap_or(0.06),
            dir_lim: p.real("mg eliminate dirichlet limit").unwrap_or(1.0e-8),
            bound_points,
            cluster_points: p.integer("mg cluster priority").map_or((bound_points + 1).min(1), i64::from),
            cluster_orphans: p.logical("mg cluster orphans").unwrap_or(true),
            epsilon: p.real("mg matrix create epsilon").unwrap_or(f64::MIN_POSITIVE.sqrt()),
        })
    }
}

/// `CMGBonds` (ClusteringMethods.F90:1119): the strong connections of the
/// `component1` rows (`bonds`, per matrix entry) and the Dirichlet nodes
/// (`fixed`, 1-based node index; index 0 unused). Nothing is passive in a
/// serial run.
fn cmg_bonds(a: &CsrMatrix<f64>, components: usize, opts: &CmgOptions, elim_dir: bool, log: &dyn Logger) -> (Vec<bool>, Vec<bool>) {
    let nodesize = a.nrows / components;
    let mut bonds = vec![false; a.values.len()];
    let mut fixed = vec![false; nodesize + 1];
    let mut strongbonds = 0usize;
    let mut elimnods = 0usize;
    let mut measures: Vec<(usize, f64)> = Vec::new();
    // `diagbond` keeps its value from the previous row when a row has no
    // diagonal, as in the Fortran.
    let mut diagbond = 0.0f64;
    for (nodeind, fixed) in fixed.iter_mut().enumerate().skip(1) {
        let matind = (nodeind - 1) * components + opts.component1;
        measures.clear();
        for j in a.row_ptr[matind - 1]..a.row_ptr[matind] {
            let cj = a.col_idx[j] as usize + 1;
            if matind % components != cj % components {
                continue;
            }
            if cj != matind {
                measures.push((j, a.values[j].abs()));
            } else {
                diagbond = a.values[j].abs();
            }
        }
        let maxbond = measures.iter().fold(0.0f64, |m, &(_, v)| if v > m { v } else { m });
        // Mark Dirichlet nodes in order to favor boundaries in future.
        if elim_dir && maxbond < opts.dir_lim * diagbond {
            *fixed = true;
            elimnods += 1;
            continue;
        }
        if measures.is_empty() {
            continue;
        }
        for &(j, m) in &measures {
            if m >= opts.strong_lim * maxbond {
                bonds[j] = true;
                strongbonds += 1;
            }
        }
    }
    if elimnods > 0 {
        log.info("CMGBonds", &format!("Number of eliminated nodes{elimnods:>8}"), 4);
    }
    // WRITE '(A,F8.3)' of the default-real `1.0*strongbonds/nodesize`.
    let avg = 1.0f32 * strongbonds as f32 / nodesize as f32;
    log.info("CMGBonds", &format!("Average number of strong bonds{avg:>8.3}"), 4);
    (bonds, fixed)
}

/// `CMGClusterForm` (ClusteringMethods.F90:1251) with `MG Cluster Size = 0`:
/// the cluster of each node (`CF`, 1-based node index, index 0 unused;
/// clusters numbered from 1, 0 for a node left out). The bookkeeping arrays
/// keep the Fortran's 1-based positions.
fn cmg_cluster_form(
    a: &CsrMatrix<f64>,
    bonds: &[bool],
    fixed: &[bool],
    components: usize,
    opts: &CmgOptions,
    log: &dyn Logger,
) -> Result<Vec<usize>, SolverError> {
    let c1 = opts.component1;
    let nodesize = a.nrows / components;
    // Row `m` (1-based) as entry indices, an entry's 1-based column, and the
    // node of a column (`(ci-Component1)/Components + 1`, truncating).
    let row = |m: usize| a.row_ptr[m - 1]..a.row_ptr[m];
    let col = |j: usize| a.col_idx[j] as usize + 1;
    let node_of = |ci: usize| ((ci as isize - c1 as isize) / components as isize + 1) as usize;
    let mut cf = vec![0usize; nodesize + 1];
    let mut con = vec![0i64; nodesize + 1];
    let mut cnods = 0usize;
    let mut cind = 0usize;
    // `rind` keeps its value between rounds, as in the Fortran.
    let mut rind = 0usize;
    // Set an initial measure of importance.
    for nodeind in 1..=nodesize {
        con[nodeind] = if fixed[nodeind] { 0 } else { 1 };
    }
    // "Add a point for each clustered neighbour": no node is clustered yet.
    // Add some weight if the node is connected to a Dirichlet node.
    if opts.bound_points != 0 {
        for nodeind in 1..=nodesize {
            if fixed[nodeind] {
                continue;
            }
            let matind = components * (nodeind - 1) + c1;
            for i in row(matind) {
                if bonds[i] && fixed[node_of(col(i))] {
                    con[nodeind] += opts.bound_points;
                }
            }
        }
    }
    let mut max_con = con[1..].iter().copied().max().unwrap_or(0);
    let gat_max = (2 * max_con + 100).max(1) as usize;
    let mut gat_lims = vec![0usize; gat_max + 1];
    let mut gat_nos = vec![0usize; gat_max + 1];
    for nodeind in 1..=nodesize {
        if con[nodeind] > 0 {
            gat_nos[con[nodeind] as usize] += 1;
        }
    }
    let mut anods: usize = gat_nos.iter().sum();
    for k in 2..=max_con.max(0) as usize {
        gat_lims[k] = gat_lims[k - 1] + gat_nos[k - 1];
    }
    let mut con_ind = vec![0usize; nodesize + 1];
    let mut rev_con_ind = vec![0usize; anods + 1];
    gat_nos.iter_mut().for_each(|g| *g = 0);
    for nodeind in 1..=nodesize {
        if con[nodeind] > 0 {
            let c = con[nodeind] as usize;
            gat_nos[c] += 1;
            con_ind[nodeind] = gat_nos[c] + gat_lims[c];
        }
    }
    for nodeind in 1..=nodesize {
        if con[nodeind] > 0 {
            rev_con_ind[con_ind[nodeind]] = nodeind;
        }
    }

    while max_con > 0 {
        let mut nodeind = rev_con_ind[anods];
        // The cluster points of the node with maximum points.
        let mut sumcon = 0i64;
        let mut nbonds = 0usize;
        let matind = components * (nodeind - 1) + c1;
        for j in row(matind) {
            if !bonds[j] {
                continue;
            }
            let nodecj = node_of(col(j));
            nbonds += 1;
            if cf[nodecj] == 0 {
                sumcon += con[nodecj];
            }
        }
        let mut maxsumcon = sumcon;
        let mut nextind = nodeind;
        if opts.cluster_orphans && sumcon == 0 && nbonds > 0 {
            // Join a tightly coupled node that cannot start a new cluster
            // to the cluster of its most strongly coupled neighbour.
            let mut maxv = 0.0f64;
            for j in row(matind) {
                if !bonds[j] {
                    continue;
                }
                let nodecj = node_of(col(j));
                if fixed[nodecj] {
                    continue;
                }
                if cf[nodecj] > 0 && a.values[j].abs() > maxv {
                    maxv = a.values[j].abs();
                    rind = cf[nodecj];
                }
            }
            if rind == 0 {
                return Err(SolverError::fatal("CMGClusterForm", "an orphan node without a clustered neighbour"));
            }
        } else {
            // The cluster points of its strongly coupled unclustered
            // neighbours.
            for j in row(matind) {
                if !bonds[j] {
                    continue;
                }
                sumcon = 0;
                let cj = col(j);
                let nodecj = node_of(cj);
                if !fixed[nodecj] && cf[nodecj] == 0 {
                    for i in row(cj) {
                        if bonds[i] {
                            let nodeci = node_of(col(i));
                            if cf[nodeci] == 0 {
                                sumcon += con[nodeci];
                            }
                        }
                    }
                }
                if sumcon > maxsumcon {
                    maxsumcon = sumcon;
                    nextind = nodecj;
                }
            }
            cind += 1;
            rind = cind;
        }
        // The new center for clustering is nextind.
        nodeind = nextind;
        cf[nodeind] = rind;
        cnods += 1;
        // Its strongly bonded neighbours join cluster `cind`.
        let matind = components * (nodeind - 1) + c1;
        for j in row(matind) {
            if !bonds[j] {
                continue;
            }
            let cj = col(j);
            let nodecj = node_of(cj);
            if cf[nodecj] != 0 {
                continue;
            }
            cf[nodecj] = cind;
            cnods += 1;
            if fixed[nodecj] {
                continue;
            }
            // Recompute the measure of importance for the neighbours.
            for i in row(cj) {
                if !bonds[i] {
                    continue;
                }
                let nodeci = node_of(col(i));
                if fixed[nodeci] || cf[nodeci] != 0 {
                    continue;
                }
                for _ in 0..opts.cluster_points.max(0) {
                    let points = (con[nodeci] + 1) as usize;
                    if points >= gat_lims.len() {
                        gat_lims.resize(points + 1, 0);
                    }
                    let oldorder = con_ind[nodeci];
                    if gat_lims[points] == 0 {
                        gat_lims[points] = anods;
                    }
                    let neworder = gat_lims[points];
                    con[nodeci] = points as i64;
                    gat_lims[points] -= 1;
                    if neworder != oldorder {
                        let k = rev_con_ind[neworder];
                        con_ind[nodeci] = neworder;
                        con_ind[k] = oldorder;
                        rev_con_ind[neworder] = nodeci;
                        rev_con_ind[oldorder] = k;
                    }
                }
            }
        }
        // Shorten the list from the top where the nodes are already set.
        let mut refcon = 0i64;
        while anods > 0 {
            if cf[rev_con_ind[anods]] == 0 {
                break;
            }
            max_con = con[rev_con_ind[anods]];
            refcon = refcon.max(max_con);
            anods -= 1;
        }
        if anods > 0 {
            max_con = con[rev_con_ind[anods]];
            refcon = refcon.max(max_con);
            let hi = (refcon + 1) as usize;
            if hi >= gat_lims.len() {
                gat_lims.resize(hi + 1, 0);
            }
            for g in &mut gat_lims[(max_con + 1) as usize..=hi] {
                *g = 0;
            }
        } else {
            max_con = 0;
        }
    }
    log.info("CMGClusterForm", &format!("Number of clusters{cind:>8}"), 4);
    let avg = 1.0f32 * cnods as f32 / cind as f32;
    log.info("CMGClusterForm", &format!("Average size of clusters{avg:>8.3}"), 4);
    Ok(cf)
}

/// `ChooseClusterNodes` (ClusteringMethods.F90:731), the default method:
/// clustering based on the matrix connections.
fn choose_cluster_nodes(
    a: &CsrMatrix<f64>,
    components: usize,
    opts: &CmgOptions,
    elim_dir: bool,
    log: &dyn Logger,
) -> Result<Vec<usize>, SolverError> {
    log.info("ChooseClusterNodes", "Using clustering based on matrix connections", 4);
    let (bonds, fixed) = cmg_bonds(a, components, opts, elim_dir, log);
    cmg_cluster_form(a, &bonds, &fixed, components, opts, log)
}

/// `CRS_ClusterMatrixCreate` (Multigrid.F90:5696): the coarse matrix that
/// sums the entries of each cluster's rows and columns. Rows go cluster by
/// cluster (component by component), each cluster's nodes in increasing
/// order; the columns of a row are in the order met, not sorted. Entries
/// below `MG Matrix Create Epsilon` are skipped for several components only.
fn cluster_matrix_create(a: &CsrMatrix<f64>, cf: &[usize], components: usize, epsilon: f64, log: &dyn Logger) -> CsrMatrix<f64> {
    let nnod_a = a.nrows / components;
    let nnod_b = cf[1..].iter().copied().max().unwrap_or(0);
    let nmat_b = nnod_b * components;
    // ClusterOrder: the nodes of each cluster, in increasing node order.
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); nnod_b + 1];
    for i in 1..=nnod_a {
        if cf[i] > 0 {
            members[cf[i]].push(i);
        }
    }
    let mut b = CsrMatrix { nrows: nmat_b, ncols: nmat_b, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    // Row(newcol): the entry of column `newcol` in the current row, + 1.
    let mut at = vec![0usize; nmat_b + 1];
    let mut ind: Vec<usize> = Vec::new();
    for (cluster, nodes) in members.iter().enumerate().skip(1) {
        for comp in 1..=components {
            for &newcol in &ind {
                at[newcol] = 0;
            }
            ind.clear();
            for &i in nodes {
                let mati = components * (i - 1) + comp;
                for j in a.row_ptr[mati - 1]..a.row_ptr[mati] {
                    let cj = a.col_idx[j] as usize + 1;
                    let k = cf[(cj - 1) / components + 1];
                    if k == 0 {
                        continue;
                    }
                    if components > 1 && a.values[j].abs() < epsilon {
                        continue;
                    }
                    let newcol = components * (k - 1) + (cj - 1) % components + 1;
                    if at[newcol] == 0 {
                        ind.push(newcol);
                        b.col_idx.push((newcol - 1) as u32);
                        b.values.push(a.values[j]);
                        at[newcol] = b.values.len();
                    } else {
                        b.values[at[newcol] - 1] += a.values[j];
                    }
                }
            }
            debug_assert_eq!(b.row_ptr.len(), components * (cluster - 1) + comp);
            b.row_ptr.push(b.values.len());
        }
    }
    // WRITE '(A,F10.3)' of the default-real `1.0*SIZE(A%Cols)/TotalNonZeros`.
    let factor = 1.0f32 * a.values.len() as f32 / b.values.len() as f32;
    log.info("CRS_ClusterMatrixCreate", &format!("Coarse matrix reduction factor{factor:>10.3}"), 4);
    b
}

/// `CRS_ClusterProject( CF, u, v, DOFs, Trans = .FALSE. )`: `v` is the sum
/// of `u` over each cluster.
fn cluster_restrict(cf: &[usize], dofs: usize, u: &[f64], v: &mut [f64]) {
    v.fill(0.0);
    for i in 1..=u.len() / dofs {
        let j = cf[i];
        if j > 0 {
            for k in 0..dofs {
                v[dofs * (j - 1) + k] += u[dofs * (i - 1) + k];
            }
        }
    }
}

/// `CRS_ClusterProject( CF, u, v, DOFs, Trans = .TRUE. )`: each clustered
/// node of `v` takes its cluster's value of `u`; the others keep theirs.
fn cluster_prolong(cf: &[usize], dofs: usize, u: &[f64], v: &mut [f64]) {
    for i in 1..=v.len() / dofs {
        let j = cf[i];
        if j > 0 {
            for k in 0..dofs {
                v[dofs * (i - 1) + k] = u[dofs * (j - 1) + k];
            }
        }
    }
}

/// The hierarchy below a block's matrix and the solve over it.
struct Hierarchy<'h> {
    top: &'h CsrMatrix<f64>,
    levels: &'h [ClusterLevel],
    opts: &'h CmgOptions,
    dofs: usize,
}

impl Hierarchy<'_> {
    fn matrix(&self, depth: usize) -> &CsrMatrix<f64> {
        if depth == 0 {
            self.top
        } else {
            &self.levels[depth - 1].coarse
        }
    }

    /// `CMGSolve` at `level` (`depth` levels below the finest). Returns the
    /// iterations and the last residual norm relative to the right-hand
    /// side.
    fn solve(&self, depth: usize, level: usize, x: &mut [f64], b: &mut [f64], log: &dyn Logger) -> Result<(usize, f64), SolverError> {
        let opts = self.opts;
        let t0 = Instant::now();
        let a = self.matrix(depth);
        let n = a.nrows;
        let mut rhs_norm = norm(b);
        if rhs_norm < f64::MIN_POSITIVE.sqrt() {
            log.info("CMGSolve", "Right-hand side is almost zero, not normalizing by it", 8);
            rhs_norm = 1.0;
        }
        if opts.normalize {
            x[..n].iter_mut().for_each(|v| *v /= rhs_norm);
            b[..n].iter_mut().for_each(|v| *v /= rhs_norm);
        }
        let unnormalize = |x: &mut [f64], b: &mut [f64]| {
            if opts.normalize {
                x[..n].iter_mut().for_each(|v| *v *= rhs_norm);
                b[..n].iter_mut().for_each(|v| *v *= rhs_norm);
            }
        };
        if level <= 1 || n < opts.direct_limit || depth == self.levels.len() {
            log.info("CMGSolve", &format!("Solving for the lowest level: {level}"), 6);
            log.info("CMGSolve", "Solving for the lowest level: direct", 8);
            // DirectSolver -> BandSolver (`Linear System Direct Method`
            // defaults to banded).
            let mut d = elmer_direct::BandLu::<f64>::new();
            d.factor(a)?;
            let mut y = b[..n].to_vec();
            d.solve_in_place(&mut y)?;
            x[..n].copy_from_slice(&y);
            unnormalize(x, b);
            log.info("CMGSolve", "Lowest level solved", 9);
            return Ok((0, 0.0));
        }
        let mut r = vec![0.0; n];
        product(a, x, &mut r);
        for (ri, bi) in r.iter_mut().zip(b.iter()) {
            *ri = bi - *ri;
        }
        let (max_iter, tol, finest) = if level == opts.total {
            (opts.mg.max_iter, opts.mg.tolerance, true)
        } else {
            (opts.mg.level_max_iter, opts.mg.level_tolerance, false)
        };
        let mut done = (0, 0.0);
        for iter in 1..=max_iter {
            let rnorm = self.sweep(depth, level, x, b, &mut r, log)?;
            log.info(
                "CMGSolve",
                &format!("MG Residual at level: {level} iter: {iter} is:{}{}", e_fmt(rnorm / rhs_norm, 20, 12, 3), e_fmt(rnorm, 20, 12, 3)),
                5,
            );
            if rnorm.is_nan() || rnorm > 1.0e50 {
                return Err(SolverError::fatal("CMGSolve", "We seem to have diverged"));
            }
            done = (iter, rnorm / rhs_norm);
            let converged = if finest { rnorm / rhs_norm < tol } else { rnorm < tol };
            if converged {
                break;
            }
        }
        unnormalize(x, b);
        if finest {
            log.info("CMGSolve", &format!("MG iter time: {:>8.2}", t0.elapsed().as_secs_f64()), 5);
        }
        Ok(done)
    }

    /// `CMGSweep`: pre-smooth, restrict the residual onto the clusters,
    /// solve the coarse correction `MG Sweeps` times from zero, prolong it
    /// onto the residual (the unclustered nodes keep theirs) and add that
    /// to the solution, post-smooth. Returns the post-smoothed residual
    /// norm.
    fn sweep(&self, depth: usize, level: usize, x: &mut [f64], b: &[f64], r: &mut [f64], log: &dyn Logger) -> Result<f64, SolverError> {
        let opts = self.opts;
        let a = self.matrix(depth);
        let lv = &self.levels[depth];
        // CMGSolve's InvLevel; MGSmooth's is at least 1.
        let inv_level = 1 + opts.total - level;
        let sweeps = opts.mg.sweeps.get(inv_level.min(opts.mg.sweeps.len()).saturating_sub(1)).copied().unwrap_or(1);
        let smooth_level = inv_level.max(1);
        let smooth = |x: &mut [f64], r: &mut [f64], pre: bool| {
            let rounds = smoothing_rounds(&opts.mg, smooth_level, pre);
            if rounds == 0 {
                log.info("MGSmooth", "Zero smoothing rounds given, doing nothing.", 4);
            }
            mg_smooth(a, None, self.dofs, rounds, &opts.mg.smoother, x, b, r, &product)
        };
        smooth(x, r, true)?;
        let n2 = lv.coarse.nrows;
        let mut r2 = vec![0.0; n2];
        cluster_restrict(&lv.cf, self.dofs, r, &mut r2);
        let mut x2 = vec![0.0; n2];
        for _ in 0..sweeps {
            self.solve(depth + 1, level - 1, &mut x2, &mut r2, log)?;
        }
        cluster_prolong(&lv.cf, self.dofs, &x2, r);
        for (xi, ri) in x.iter_mut().zip(r.iter()) {
            *xi += ri;
        }
        smooth(x, r, false)
    }
}

/// `CMGSolve`'s hierarchy creation from the finest level down: a level gets
/// a coarse matrix while it is above 1 and has at least `MG Lowest Linear
/// Solver Limit` rows; Dirichlet nodes are eliminated on the finest level
/// only, and `MG Cluster Alpha` divides each coarse matrix.
fn build(a: &CsrMatrix<f64>, dofs: usize, opts: &CmgOptions, log: &dyn Logger) -> Result<Vec<ClusterLevel>, SolverError> {
    let mut levels: Vec<ClusterLevel> = Vec::new();
    let mut level = opts.total;
    loop {
        let m = levels.last().map_or(a, |l| &l.coarse);
        if level <= 1 || m.nrows < opts.direct_limit {
            break;
        }
        let t0 = Instant::now();
        log.info("CMGSolve", "-------------------------------------------------", 4);
        log.info("CMGSolve", &format!("Creating a new matrix and projector for level{level:>3}"), 4);
        let elim_dir = opts.eliminate_dirichlet && level == opts.total;
        let cf = choose_cluster_nodes(m, dofs, opts, elim_dir, log)?;
        let mut coarse = cluster_matrix_create(m, &cf, dofs, opts.epsilon, log);
        if !opts.alpha.is_empty() {
            let inv_level = 1 + opts.total - level;
            let alpha = opts.alpha[inv_level.min(opts.alpha.len()) - 1];
            coarse.values.iter_mut().for_each(|v| *v /= alpha);
        }
        log.info("CMGSolve", &format!("MG coarse matrix creation time (s): {:>8.3}", t0.elapsed().as_secs_f64()), 5);
        levels.push(ClusterLevel { cf, coarse });
        level -= 1;
    }
    Ok(levels)
}

/// The levels below one block's matrix (`Matrix1 % Parent`).
enum BlockLevels {
    Cluster(Vec<ClusterLevel>),
    Algebraic(Vec<amg::BlockLevel>),
}

/// The multigrid (`MultiGridSolve`, cluster or algebraic) of the blocks
/// whose `Linear System Solver` is `multigrid`, each block's hierarchy kept
/// over its solves.
#[derive(Default)]
pub(crate) struct BlockMultigrid {
    blocks: Vec<Option<BlockLevels>>,
}

impl BlockMultigrid {
    fn solve_block(&mut self, block: usize, p: &ParamMap, a: &CsrMatrix<f64>, b: &[f64], x: &mut [f64], log: &dyn Logger) -> Result<(usize, f64), SolverError> {
        // The block's variable has one component (`Var % DOFs` of `disp i`).
        let dofs = 1;
        let method = mg_method(p);
        if self.blocks.len() <= block {
            self.blocks.resize_with(block + 1, || None);
        }
        let start = || {
            log.info("MultiGridSolve", "*********************************", 7);
            log.info("MultiGridSolve", &format!("Performing multigrid solution: {method}"), 7);
        };
        let kept = &mut self.blocks[block];
        match method.as_str() {
            "cluster" => {
                let opts = CmgOptions::from_params(p, dofs)?;
                start();
                if kept.is_none() {
                    *kept = Some(BlockLevels::Cluster(build(a, dofs, &opts, log)?));
                }
                let Some(BlockLevels::Cluster(levels)) = kept.as_ref() else {
                    return Err(SolverError::fatal("MultiGridSolve", "block changed its MG Method"));
                };
                let h = Hierarchy { top: a, levels, opts: &opts, dofs };
                let mut rhs = b.to_vec();
                h.solve(0, opts.total, x, &mut rhs, log)
            }
            "algebraic" => {
                let opts = amg::BlockOptions::from_params(p, dofs)?;
                start();
                if kept.is_none() {
                    *kept = Some(BlockLevels::Algebraic(amg::build_block(a, p, dofs, &opts, log)?));
                }
                let Some(BlockLevels::Algebraic(levels)) = kept.as_ref() else {
                    return Err(SolverError::fatal("MultiGridSolve", "block changed its MG Method"));
                };
                let h = amg::BlockHierarchy { top: a, levels, opts: &opts, dofs };
                h.solve(0, opts.total, x, b, log)
            }
            _ => Err(SolverError::Unsupported(format!("a block's Linear System Solver = Multigrid with MG Method = {method}"))),
        }
    }
}

impl elmer_block::InnerMultigrid for BlockMultigrid {
    fn solve(
        &mut self,
        block: usize,
        p: &ParamMap,
        a: &CsrMatrix<f64>,
        b: &[f64],
        x: &mut [f64],
        log: &dyn Logger,
    ) -> Result<elmer_block::InnerStats, elmer_block::BlockError> {
        let (iterations, residual) = self.solve_block(block, p, a, b, x, log).map_err(|e| match e {
            SolverError::Fatal { caller, msg } => elmer_block::BlockError::Fatal { caller, msg },
            SolverError::Numerical { caller, msg } => elmer_block::BlockError::Numerical { caller, msg },
            SolverError::Unsupported(m) => elmer_block::BlockError::Unsupported(m),
            SolverError::Linalg(e) => elmer_block::BlockError::Linalg(e),
            other => elmer_block::BlockError::fatal("CMGSolve", other.to_string()),
        })?;
        Ok(elmer_block::InnerStats { iterations, residual })
    }
}

/// The inner solver of a block solve: [`elmer_block::ElmerInner`] with the
/// block multigrids for `Linear System Solver = Multigrid` blocks.
pub(crate) fn elmer_inner<'a>(log: &'a dyn Logger, comm: &'a dyn elmer_core::Communicator, global_abort: bool) -> elmer_block::ElmerInner<'a> {
    elmer_block::ElmerInner::new(log, comm, global_abort).with_multigrid(Box::new(BlockMultigrid::default()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_block::InnerSolver;
    use elmer_core::{NullLogger, SerialComm};

    /// The `[-1 2 -1]` chain of `n` nodes, columns sorted; with `dirichlet`
    /// the end rows are identity rows (their columns kept).
    fn chain(n: usize, dirichlet: bool) -> CsrMatrix<f64> {
        let mut m = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            let fixed = dirichlet && (i == 0 || i + 1 == n);
            for j in i.saturating_sub(1)..(i + 2).min(n) {
                m.col_idx.push(j as u32);
                m.values.push(match (fixed, i == j) {
                    (true, true) => 1.0,
                    (true, false) => 0.0,
                    (false, true) => 2.0,
                    (false, false) => -1.0,
                });
            }
            m.row_ptr.push(m.values.len());
        }
        m
    }

    fn params(extra: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::default();
        p.insert("Linear System Solver", Value::Str("multigrid".into()));
        p.insert("MG Method", Value::Str("cluster".into()));
        p.insert("MG Levels", Value::Integer(vec![10]));
        p.insert("MG Smoother", Value::Str("sgs".into()));
        for (k, v) in extra {
            p.insert(k, v.clone());
        }
        p
    }

    fn opts(extra: &[(&str, Value)]) -> CmgOptions {
        CmgOptions::from_params(&params(extra), 1).unwrap()
    }

    /// CMGBonds: a row whose largest off-diagonal is below `MG Eliminate
    /// Dirichlet Limit` times its diagonal is fixed (finest level only),
    /// and the strong bonds are those of at least `MG Strong Connection
    /// Limit` times the largest.
    #[test]
    fn bonds_fix_dirichlet_rows_and_keep_strong_connections() {
        let mut a = chain(5, true);
        // Row 3 (1-based): weaken the connection to node 4.
        a.values[a.row_ptr[2] + 2] = -0.01;
        let o = opts(&[("MG Strong Connection Limit", Value::real(0.1))]);
        let (bonds, fixed) = cmg_bonds(&a, 1, &o, true, &NullLogger);
        assert_eq!(fixed, vec![false, true, false, false, false, true]);
        let row3: Vec<bool> = (a.row_ptr[2]..a.row_ptr[3]).map(|k| bonds[k]).collect();
        assert_eq!(row3, vec![true, false, false]);
        // Without the elimination nothing is fixed, and the zero
        // off-diagonal of an end row is a bond: `0 >= StrongLim * 0`.
        let (bonds, fixed) = cmg_bonds(&a, 1, &o, false, &NullLogger);
        assert!(fixed.iter().all(|f| !f));
        assert!(bonds[a.row_ptr[0] + 1]);
    }

    /// CMGClusterForm on a chain of five, worked by hand: the first center
    /// is the last node's neighbour with the most unclustered points (node
    /// 4, cluster 1 = {3, 4, 5}); node 2, promoted by node 3's clustering,
    /// comes next and its best neighbour node 1 starts cluster 2 = {1, 2}.
    #[test]
    fn cluster_form_follows_the_point_bookkeeping() {
        let a = chain(5, false);
        let o = opts(&[]);
        let (bonds, fixed) = cmg_bonds(&a, 1, &o, false, &NullLogger);
        let cf = cmg_cluster_form(&a, &bonds, &fixed, 1, &o, &NullLogger).unwrap();
        assert_eq!(cf[1..], [2, 2, 1, 1, 1]);
    }

    /// CRS_ClusterMatrixCreate sums each cluster's block, its columns in
    /// the order met (unsorted) and the first hit holding the first value.
    #[test]
    fn cluster_matrix_sums_blocks_in_encounter_order() {
        let a = chain(5, false);
        let cf = vec![0, 2, 2, 1, 1, 1];
        let b = cluster_matrix_create(&a, &cf, 1, 0.0, &NullLogger);
        assert_eq!(b.nrows, 2);
        assert_eq!(b.row_ptr, vec![0, 2, 4]);
        assert_eq!(b.col_idx, vec![1, 0, 1, 0]);
        assert_eq!(b.values, vec![-1.0, 2.0, 2.0, -1.0]);
    }

    /// CRS_ClusterProject: the restriction sums over clusters, the
    /// prolongation overwrites only the clustered nodes.
    #[test]
    fn cluster_project_restricts_and_prolongs() {
        let cf = vec![0, 1, 0, 2, 1];
        let mut v = vec![9.0; 2];
        cluster_restrict(&cf, 1, &[1.0, 2.0, 3.0, 4.0], &mut v);
        assert_eq!(v, vec![5.0, 3.0]);
        let mut u = vec![-1.0, -2.0, -3.0, -4.0];
        cluster_prolong(&cf, 1, &[10.0, 20.0], &mut u);
        assert_eq!(u, vec![10.0, -2.0, 20.0, 10.0]);
        // Two components per node.
        let cf = vec![0, 1, 1];
        let mut v = vec![0.0; 2];
        cluster_restrict(&cf, 2, &[1.0, 2.0, 3.0, 4.0], &mut v);
        assert_eq!(v, vec![4.0, 6.0]);
    }

    /// A block with `Linear System Solver = Multigrid` goes through the
    /// cluster multigrid, which reduces the residual by the tolerance and
    /// keeps the hierarchy for the next solve.
    #[test]
    fn block_multigrid_solves_and_keeps_its_hierarchy() {
        let n = 200;
        let a = chain(n, true);
        let mut b = vec![1.0 / (n * n) as f64; n];
        b[0] = 0.0;
        b[n - 1] = 0.0;
        let p = params(&[
            ("MG Max Iterations", Value::Integer(vec![100])),
            ("Linear System Convergence Tolerance", Value::real(1e-8)),
            ("Linear System Scaling", Value::Logical(false)),
            ("MG Cluster Alpha", Value::real(1.8)),
        ]);
        let mut inner = elmer_inner(&NullLogger, &SerialComm, true);
        let mut x = vec![0.0; n];
        let stats = inner.solve(0, &p, &a, &b, &mut x).unwrap();
        assert!(stats.iterations > 1 && stats.residual < 1e-8, "{stats:?}");
        let mut r = vec![0.0; n];
        product(&a, &x, &mut r);
        let res = r.iter().zip(&b).map(|(ri, bi)| (bi - ri).powi(2)).sum::<f64>().sqrt();
        assert!(res < 1e-8 * norm(&b));

        let mut mg = BlockMultigrid::default();
        let mut y = vec![0.0; n];
        mg.solve_block(1, &p, &a, &b, &mut y, &NullLogger).unwrap();
        assert!(mg.blocks[0].is_none());
        let depth = |mg: &BlockMultigrid| match &mg.blocks[1] {
            Some(BlockLevels::Cluster(l)) => l.len(),
            _ => 0,
        };
        let built = depth(&mg);
        assert!(built >= 2);
        assert_eq!(x, y);
        mg.solve_block(1, &p, &a, &b, &mut y, &NullLogger).unwrap();
        assert_eq!(depth(&mg), built);
    }

    #[test]
    fn unported_cluster_options_are_refused() {
        for (k, v) in [
            ("MG Cluster Size", Value::Integer(vec![3])),
            ("MG Cluster Method", Value::Str("geometric".into())),
            ("MG Strong Connection Minimum", Value::Integer(vec![4])),
            ("MG Smoother", Value::Str("bicgstab".into())),
            ("MG Lowest Linear Solver", Value::Str("iterative".into())),
        ] {
            let r = CmgOptions::from_params(&params(&[(k, v)]), 1);
            assert!(matches!(r, Err(SolverError::Unsupported(_))), "{k}");
        }
        let p = params(&[("MG Method", Value::Str("geometric".into()))]);
        let a = chain(30, true);
        let r = BlockMultigrid::default().solve_block(0, &p, &a, &[1.0; 30], &mut [0.0; 30], &NullLogger);
        assert!(matches!(r, Err(SolverError::Unsupported(_))));
    }
}
