//! Algebraic multigrid (`MG Method = algebraic`, `AMGSolve`,
//! Multigrid.F90:1484-5019) as the Krylov preconditioner of `Linear System
//! Preconditioning = multigrid` (`MultigridPrec`, MGPrec.F90:28): the
//! strong connections (`AMGBonds`), the C/F split (`AMGCoarse`, `MG
//! Coarsening Mode = 3`) and coarse numbering (`ChooseCoarseNodes`), the
//! projector (`InterpolateF2C`), the coarse matrix
//! (`CRS_ProjectMatrixCreate`) per level down to level 1 or `MG Lowest
//! Linear Solver Limit` rows, and the cycle (`AMGSweep` on
//! `multigrid::Hierarchy` with `Kind::Algebraic`, a direct solve at the
//! bottom).
//!
//! As the solver of a block (`Linear System Solver = Multigrid` under the
//! block's namespace) `AMGSolve` runs through [`BlockHierarchy`], which keeps
//! the Fortran's entry order: the coarse matrices' columns in the order met
//! and both projections through `P = R^T` (`CRS_ProjectVector`).
//!
//! Refused: `Linear System Solver = Multigrid` with the algebraic method
//! outside a block, the other coarsening modes, the complex,
//! pseudo-geometric and compatible-relaxation variants, `MG Positive
//! Connection Eliminate`, `MG Recompute Projector`, iterative lowest solves,
//! smoothers other than `jacobi`, `sgs` and `bsgs`, and parallel runs.

use std::time::Instant;

use elmer_core::{CsrMatrix, DirectSolver, Logger, ParamMap, Params};

use crate::error::SolverError;
use crate::multigrid::{e_fmt, mg_smooth, smoothing_rounds, CoarseSolve, Hierarchy, Kind, MgOptions};

/// The `MG*` keywords `AMGBonds` reads.
#[derive(Clone, Debug)]
pub(crate) struct BondOptions {
    /// `MG Strong Connection Limit` (0.06).
    pub neg_lim: f64,
    /// `MG Positive Connection Allow` and `MG Positive Connection Limit` (1).
    pub allow_pos: bool,
    pub pos_lim: f64,
    /// `MG Eliminate Dirichlet` (true on the finest level) and `MG
    /// Eliminate Dirichlet Limit` (1e-8).
    pub eliminate_dirichlet: bool,
    pub dir_lim: f64,
    /// `MG Strong Connection Maximum` / `Minimum` (0: none).
    pub max_conns: usize,
    pub min_conns: usize,
}

impl BondOptions {
    pub(crate) fn from_params(p: &ParamMap, finest: bool) -> Self {
        Self {
            neg_lim: p.real("mg strong connection limit").unwrap_or(0.06),
            allow_pos: p.logical("mg positive connection allow") == Some(true),
            pos_lim: p.real("mg positive connection limit").unwrap_or(1.0),
            eliminate_dirichlet: finest && p.logical("mg eliminate dirichlet").unwrap_or(true),
            dir_lim: p.real("mg eliminate dirichlet limit").unwrap_or(1.0e-8),
            max_conns: p.integer("mg strong connection maximum").map_or(0, |k| k.max(0) as usize),
            min_conns: p.integer("mg strong connection minimum").map_or(0, |k| k.max(0) as usize),
        }
    }
}

fn diag(a: &CsrMatrix<f64>, i: usize) -> f64 {
    (a.row_ptr[i]..a.row_ptr[i + 1])
        .find(|&k| a.col_idx[k] as usize == i)
        .map_or(0.0, |k| a.values[k])
}

/// `AMGBonds`: marks the strong connections (`bonds[k]` for matrix entry
/// `k`) between candidate rows of the same component; a candidate whose
/// largest off-diagonal is below `MG Eliminate Dirichlet Limit` times its
/// diagonal is fixed (`cands = -1`, `fixed`) when Dirichlet rows are
/// eliminated. `cands[i] != 0` marks the candidates.
pub(crate) fn bonds(a: &CsrMatrix<f64>, cands: &mut [i32], fixed: &mut [bool], components: usize, o: &BondOptions) -> Vec<bool> {
    let n = a.nrows;
    let mut bonds = vec![false; a.values.len()];
    let maxconn = (0..n).map(|i| a.row_ptr[i + 1] - a.row_ptr[i]).max().unwrap_or(0);
    let mut measures = vec![0.0; maxconn];
    for ind in 0..n {
        if cands[ind] == 0 {
            continue;
        }
        let (lo, hi) = (a.row_ptr[ind], a.row_ptr[ind + 1]);
        let diagsign = if diag(a, ind) < 0.0 { -1.0 } else { 1.0 };
        let same = |cj: usize| ind % components == cj % components;
        let (mut maxbond, mut minbond, mut minmaxset) = (0.0f64, 0.0f64, false);
        for j in lo..hi {
            let cj = a.col_idx[j] as usize;
            if !same(cj) || cands[cj] == 0 || cj == ind {
                continue;
            }
            if minmaxset {
                maxbond = maxbond.max(a.values[j]);
                minbond = minbond.min(a.values[j]);
            } else {
                maxbond = a.values[j];
                minbond = a.values[j];
                minmaxset = true;
            }
        }
        if !minmaxset {
            maxbond = 0.0;
        } else if o.allow_pos {
            maxbond = maxbond.abs().max(minbond.abs());
        } else {
            if minbond * diagsign < 0.0 {
                maxbond = minbond;
            }
            maxbond = maxbond.abs();
        }
        if maxbond <= o.dir_lim * diag(a, ind).abs() {
            if o.eliminate_dirichlet {
                fixed[ind] = true;
                cands[ind] = -1;
            }
            continue;
        }
        if !minmaxset {
            continue;
        }
        let (mut posnew, mut negnew) = (0usize, 0usize);
        for j in lo..hi {
            let cj = a.col_idx[j] as usize;
            if !same(cj) || cands[cj] == 0 || cj == ind {
                continue;
            }
            let v = a.values[j];
            if diagsign * v <= 0.0 {
                let meas = v.abs() / (o.neg_lim * maxbond);
                measures[j - lo] = -meas;
                if meas > 1.0 {
                    bonds[j] = true;
                    negnew += 1;
                }
            } else if o.allow_pos {
                let meas = v.abs() / (o.pos_lim * maxbond);
                measures[j - lo] = meas;
                if meas > 1.0 {
                    bonds[j] = true;
                    posnew += 1;
                }
            } else {
                measures[j - lo] = 0.0;
            }
        }
        if o.max_conns > 0 {
            while posnew + negnew > o.max_conns {
                let mut measlim = f64::MAX;
                let mut measind = lo;
                for j in lo..hi {
                    if !bonds[j] {
                        continue;
                    }
                    let meas = measures[j - lo].abs();
                    if meas < measlim {
                        measlim = meas;
                        measind = j;
                    }
                }
                if measures[measind - lo] < 0.0 {
                    negnew -= 1;
                } else {
                    posnew -= 1;
                }
                bonds[measind] = false;
            }
        }
        if o.min_conns > 0 {
            while posnew + negnew < o.min_conns {
                let (mut measlim, mut measind) = (0.0, None);
                for j in lo..hi {
                    if bonds[j] {
                        continue;
                    }
                    let cj = a.col_idx[j] as usize;
                    if cands[cj] == 0 || cj == ind || !same(cj) {
                        continue;
                    }
                    let meas = measures[j - lo].abs();
                    if meas > measlim {
                        measlim = meas;
                        measind = Some(j);
                    }
                }
                let Some(j) = measind.filter(|_| measlim >= 1.0e-50) else { break };
                if measures[j - lo] < 0.0 {
                    negnew += 1;
                } else {
                    posnew += 1;
                }
                bonds[j] = true;
            }
        }
    }
    bonds
}

/// `AMGCoarse` with `MG Coarsening Mode = 3` (the default): coarse nodes
/// taken in order of their count of strongly connected candidates, kept in
/// buckets (`GatLims`, `ConInd`, `RevConInd`); each pick turns its
/// undecided strong neighbours fine and raises the counts of their
/// candidate neighbours. `cf` is `> 0` for coarse nodes (in pick order) and
/// `< 0` for fine ones. Index arithmetic follows the Fortran 1-based
/// arrays.
// The 1-based index loops mirror the Fortran's arrays line for line.
#[allow(clippy::needless_range_loop)]
pub(crate) fn coarse(a: &CsrMatrix<f64>, cands: &mut [i32], bonds: &[bool], cf: &mut [i32], follow_bounds: i32) {
    let nods = a.nrows;
    // 1-based views: row r (1..=nods) spans k in rows[r]..rows[r+1].
    let rows = |r: usize| a.row_ptr[r - 1]..a.row_ptr[r];
    let col = |k: usize| a.col_idx[k] as usize + 1;
    let mut con = vec![0i64; nods + 1];
    let (mut cind, mut find) = (0i32, 0i32);
    let cf1 = |cf: &[i32], i: usize| cf[i - 1];
    let cand = |cands: &[i32], i: usize| cands[i - 1];
    for ind in 1..=nods {
        if cf1(cf, ind) == 0 {
            continue;
        }
        if cf1(cf, ind) < 0 {
            find += 1;
            cf[ind - 1] = -find;
            continue;
        }
        cind += 1;
        cf[ind - 1] = cind;
        if cand(cands, ind) == 0 {
            continue;
        }
        for k in rows(ind) {
            if !bonds[k] {
                continue;
            }
            let ci = col(k);
            if cand(cands, ci) == 0 {
                continue;
            }
            if cf1(cf, ci) == 0 {
                find += 1;
                cf[ci - 1] = -find;
            }
        }
    }
    for ind in 1..=nods {
        if cf1(cf, ind) > 0 || cand(cands, ind) <= 0 {
            continue;
        }
        for k in rows(ind) {
            if !bonds[k] {
                continue;
            }
            let ci = col(k);
            if cand(cands, ci) > 0 && cf1(cf, ci) == 0 {
                if cf1(cf, ind) == 0 {
                    con[ci] += 1;
                }
                if cf1(cf, ind) < 0 {
                    con[ci] += 2;
                }
            }
        }
    }
    if follow_bounds != 0 {
        for ind in 1..=nods {
            if cand(cands, ind) <= 0 {
                continue;
            }
            for k in rows(ind) {
                if bonds[k] && cand(cands, col(k)) == -1 {
                    con[ind] += i64::from(follow_bounds);
                }
            }
        }
        if follow_bounds < 0 {
            let m = con[1..].iter().copied().min().unwrap_or(0);
            con[1..].iter_mut().for_each(|c| *c -= m);
        }
    }
    cands.iter_mut().for_each(|c| *c = (*c).max(0));

    let mut maxcon = con[1..].iter().copied().max().unwrap_or(0);
    let gatmax = (2 * maxcon + 1).max(1) as usize;
    let mut gatlims = vec![0usize; gatmax + 1];
    let mut gatnos = vec![0usize; gatmax + 1];
    for ind in 1..=nods {
        if con[ind] != 0 {
            gatnos[con[ind] as usize] += 1;
        }
    }
    let mut anods: usize = gatnos.iter().sum();
    for i in 2..=maxcon.max(1) as usize {
        gatlims[i] = gatlims[i - 1] + gatnos[i - 1];
    }
    let mut conind = vec![0usize; nods + 1];
    let mut revconind = vec![0usize; anods + 1];
    gatnos.iter_mut().for_each(|g| *g = 0);
    for ind in 1..=nods {
        if con[ind] == 0 {
            continue;
        }
        let c = con[ind] as usize;
        gatnos[c] += 1;
        conind[ind] = gatnos[c] + gatlims[c];
    }
    for ind in 1..=nods {
        if con[ind] != 0 {
            revconind[conind[ind]] = ind;
        }
    }
    while maxcon > 0 {
        let ind = revconind[anods];
        cind += 1;
        cf[ind - 1] = cind;
        for j in rows(ind) {
            if !bonds[j] {
                continue;
            }
            let cj = col(j);
            if cf1(cf, cj) != 0 {
                continue;
            }
            find += 1;
            cf[cj - 1] = -find;
            if cand(cands, cj) == 0 {
                continue;
            }
            for i in rows(cj) {
                if !bonds[i] {
                    continue;
                }
                let ci = col(i);
                if cand(cands, ci) > 0 && cf1(cf, ci) == 0 {
                    let points = (con[ci] + 1) as usize;
                    if points >= gatlims.len() {
                        gatlims.resize(points + 1, 0);
                    }
                    let oldorder = conind[ci];
                    if gatlims[points] == 0 {
                        gatlims[points] = anods;
                    }
                    let neworder = gatlims[points];
                    con[ci] = points as i64;
                    gatlims[points] -= 1;
                    if neworder != oldorder {
                        let k = revconind[neworder];
                        conind[ci] = neworder;
                        conind[k] = oldorder;
                        revconind[neworder] = ci;
                        revconind[oldorder] = k;
                    }
                }
            }
        }
        let mut refcon = 0i64;
        while anods > 0 {
            if cf1(cf, revconind[anods]) == 0 {
                break;
            }
            maxcon = con[revconind[anods]];
            refcon = refcon.max(maxcon);
            anods -= 1;
        }
        if anods > 0 {
            maxcon = con[revconind[anods]];
            refcon = refcon.max(maxcon);
            let (lo, hi) = (maxcon as usize + 1, refcon as usize + 1);
            if hi >= gatlims.len() {
                gatlims.resize(hi + 1, 0);
            }
            for g in &mut gatlims[lo..=hi] {
                *g = 0;
            }
        } else {
            maxcon = 0;
        }
    }
    for ind in 1..=nods {
        if cand(cands, ind) > 0 && cf1(cf, ind) == 0 {
            cind += 1;
            cf[ind - 1] = cind;
        }
    }
}

/// `ChooseCoarseNodes` up to the coarse numbering: candidates (every row,
/// or every `components`-th from `MG Determining Component`), strong
/// connections, the C/F split, then `cf[i]` the 1-based coarse index of a
/// coarse row and 0 for a fine one. Returns `cf`, the coarse count and the
/// rows fixed by Dirichlet elimination.
pub(crate) fn choose_coarse_nodes(
    a: &CsrMatrix<f64>,
    p: &ParamMap,
    components: usize,
    finest: bool,
) -> Result<(Vec<i32>, usize, Vec<bool>), SolverError> {
    for k in ["mg complex matrix", "mg pseudo geometric", "mg compatible relax init", "mg compatible relax merit", "mg positive connection eliminate"] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("algebraic multigrid with {k}")));
        }
    }
    let mode = p.integer("mg coarsening mode").unwrap_or(3);
    if mode != 3 {
        return Err(SolverError::Unsupported(format!("MG Coarsening Mode = {mode}")));
    }
    let nods = a.nrows;
    let first = if components > 1 {
        p.integer("mg determining component").map_or(1, |c| c.clamp(1, components as i32) as usize)
    } else {
        1
    };
    let mut cands = vec![0i32; nods];
    for i in (first - 1..nods).step_by(components.max(1)) {
        cands[i] = 1;
    }
    let mut fixed = vec![false; nods];
    let b = bonds(a, &mut cands, &mut fixed, components, &BondOptions::from_params(p, finest));
    let mut cf = vec![0i32; nods];
    coarse(a, &mut cands, &b, &mut cf, p.integer("mg boundary priority").unwrap_or(1));
    let mut cnods = 0;
    for c in cf.iter_mut() {
        if *c < 0 {
            *c = 0;
        } else if *c > 0 {
            cnods += 1;
            *c = cnods;
        }
    }
    Ok((cf, cnods as usize, fixed))
}

/// The `MG*` keywords `InterpolateF2C` reads.
#[derive(Clone, Debug)]
pub(crate) struct InterpOptions {
    /// `MG Projection Limit` (0.6).
    pub proj_lim: f64,
    /// `MG Projection Lumping`.
    pub lumping: bool,
    /// `MG Direct Interpolate` and `MG Direct Interpolate Limit`.
    pub direct: bool,
    pub direct_limit: usize,
    /// `MG Negative Connection Favor Factor` (1).
    pub favor_neg: f64,
    /// `MG Determining Component` (1-based).
    pub component1: usize,
}

impl InterpOptions {
    pub(crate) fn from_params(p: &ParamMap, components: usize) -> Self {
        let direct = p.logical("mg direct interpolate") == Some(true);
        Self {
            proj_lim: p.real("mg projection limit").unwrap_or(0.6),
            lumping: p.logical("mg projection lumping") == Some(true),
            direct,
            direct_limit: p
                .integer("mg direct interpolate limit")
                .map_or(if direct { 0 } else { usize::MAX }, |k| k.max(0) as usize),
            favor_neg: p.real("mg negative connection favor factor").unwrap_or(1.0),
            component1: if components > 1 {
                p.integer("mg determining component").map_or(1, |c| c.clamp(1, components as i32) as usize)
            } else {
                1
            },
        }
    }
}

/// `InterpolateF2C`'s default-real literal `0.99`.
const NEARLY: f64 = 0.99f32 as f64;

/// `InterpolateF2C`: the projector (fine nodes x coarse nodes, the
/// determining component's rows) from the C/F split `cf` (1-based coarse
/// indices, 0 for fine) and the rows `fixed` by Dirichlet elimination.
/// A coarse row interpolates itself; a fine one from its coarse
/// neighbours, through its fine neighbours too (unless directly), with the
/// dominant sign's coefficients kept beyond `MG Projection Limit` of the
/// largest and the other sign's while they still count.
#[allow(clippy::needless_range_loop)]
pub(crate) fn interpolate_f2c(a: &CsrMatrix<f64>, cf: &[i32], fixed: &[bool], components: usize, o: &InterpOptions) -> CsrMatrix<f64> {
    let fdofs = a.nrows;
    let comps = components.max(1);
    let same = |x: usize, y: usize| (x + 1) % comps == (y + 1) % comps;
    let val_at = |k: usize| a.values[k];
    let diag_k = |i: usize| (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == i);
    let ncoarse = cf.iter().filter(|&&c| c > 0).count();
    let nrows = fdofs / comps;
    let mut p = CsrMatrix { nrows, ncols: ncoarse, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut coeffs_inds = vec![0usize; fdofs];
    for ind in (o.component1 - 1..fdofs).step_by(comps) {
        if cf[ind] > 0 {
            p.col_idx.push(cf[ind] as u32 - 1);
            p.values.push(1.0);
            p.row_ptr.push(p.values.len());
            continue;
        }
        let mut inds: Vec<usize> = Vec::new();
        let mut coeffs: Vec<f64> = Vec::new();
        let mut diag = 0usize;
        let mut ncoarse_nb = 0usize;
        if o.direct {
            for k in a.row_ptr[ind]..a.row_ptr[ind + 1] {
                let ci = a.col_idx[k] as usize;
                if !same(ci, ind) || fixed[ci] {
                    continue;
                }
                let v = val_at(k);
                if v.abs() < 1.0e-50 {
                    continue;
                }
                inds.push(ci);
                coeffs.push(v);
                if ci == ind {
                    diag = inds.len();
                } else if cf[ci] > 0 {
                    ncoarse_nb += 1;
                }
            }
        }
        if ncoarse_nb < o.direct_limit {
            inds.clear();
            coeffs.clear();
            diag = 0;
            for k in a.row_ptr[ind]..a.row_ptr[ind + 1] {
                let ci = a.col_idx[k] as usize;
                if !same(ci, ind) || fixed[ci] {
                    continue;
                }
                if cf[ci] > 0 || ci == ind {
                    let v = val_at(k);
                    if v.abs() < 1.0e-50 {
                        continue;
                    }
                    inds.push(ci);
                    coeffs.push(v);
                    coeffs_inds[ci] = inds.len();
                    if ci == ind {
                        diag = inds.len();
                    }
                }
            }
            for k in a.row_ptr[ind]..a.row_ptr[ind + 1] {
                let ci = a.col_idx[k] as usize;
                if !same(ci, ind) || cf[ci] > 0 || ci == ind || fixed[ci] {
                    continue;
                }
                let Some(dk) = diag_k(ci) else { continue };
                for j in a.row_ptr[ci]..a.row_ptr[ci + 1] {
                    let cj = a.col_idx[j] as usize;
                    if cj == ci || !same(cj, ind) || fixed[cj] {
                        continue;
                    }
                    let v = val_at(k) * val_at(j) / val_at(dk);
                    if v.abs() < 1.0e-50 {
                        continue;
                    }
                    let mut slot = coeffs_inds[cj];
                    if slot == 0 {
                        inds.push(cj);
                        coeffs.push(0.0);
                        slot = inds.len();
                        coeffs_inds[cj] = slot;
                    }
                    coeffs[slot - 1] -= v;
                }
            }
            for &i in &inds {
                coeffs_inds[i] = 0;
            }
        }
        let no = inds.len();
        if no <= 1 || diag == 0 {
            p.row_ptr.push(p.values.len());
            continue;
        }
        let d = diag - 1;
        if o.lumping {
            let s: f64 = coeffs.iter().sum();
            coeffs[d] -= s;
        }
        if coeffs[d] < 0.0 {
            coeffs.iter_mut().for_each(|c| *c = -*c);
        }
        let (mut possum, mut negsum, mut posmax, mut negmax) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut posi, mut negi) = (0usize, 0usize);
        let mut diagsum = 0.0;
        for i in 0..no {
            let v = coeffs[i];
            if i == d {
                diagsum = v;
            } else if v > 0.0 {
                possum += v;
                if cf[inds[i]] > 0 {
                    posmax = posmax.max(v);
                    posi += 1;
                }
            } else {
                negsum += v;
                if cf[inds[i]] > 0 {
                    negmax = negmax.min(v);
                    negi += 1;
                }
            }
        }
        if posi == 0 && negi == 0 {
            p.row_ptr.push(p.values.len());
            continue;
        }
        let mut pos: Vec<(usize, f64)> = Vec::new();
        let mut neg: Vec<(usize, f64)> = Vec::new();
        let (mut poscsum, mut negcsum) = (0.0, 0.0);
        if posi == 0 || possum.abs() <= negsum.abs() * o.favor_neg {
            if negi == 0 {
                p.row_ptr.push(p.values.len());
                continue;
            }
            for i in 0..no {
                let (v, ci) = (coeffs[i], inds[i]);
                if cf[ci] == 0 {
                    continue;
                }
                if v < o.proj_lim * negmax {
                    neg.push((ci, v));
                    negcsum += v;
                } else if v > o.proj_lim * posmax {
                    pos.push((ci, v));
                }
            }
            negi = neg.len();
            posi = 0;
            let refbond = -o.proj_lim * negsum * negmax / (o.favor_neg * negcsum);
            if possum > refbond {
                bubble(&mut pos, |a, b| a < b);
                poscsum = 0.0;
                for i in 0..pos.len() {
                    if i == 0 {
                        if possum < refbond {
                            break;
                        }
                    } else {
                        let posbond = possum * pos[i].1 / (poscsum + pos[i].1);
                        if posbond < refbond && pos[i].1 < NEARLY * pos[i - 1].1 {
                            break;
                        }
                    }
                    posi = i + 1;
                    poscsum += pos[i].1;
                }
            }
        } else {
            for i in 0..no {
                let (v, ci) = (coeffs[i], inds[i]);
                if cf[ci] == 0 {
                    continue;
                }
                if v > o.proj_lim * posmax {
                    pos.push((ci, v));
                    poscsum += v;
                } else if v < o.proj_lim * negmax {
                    neg.push((ci, v));
                }
            }
            posi = pos.len();
            negi = 0;
            let refbond = o.proj_lim * possum * posmax / (poscsum * o.favor_neg);
            if -negsum > refbond {
                bubble(&mut neg, |a, b| a > b);
                negcsum = 0.0;
                for i in 0..neg.len() {
                    if i == 0 {
                        if -negsum < refbond {
                            break;
                        }
                    } else {
                        let negbond = negsum * neg[i].1 / (negcsum + neg[i].1);
                        if -negbond < refbond && neg[i].1 > NEARLY * neg[i - 1].1 {
                            break;
                        }
                    }
                    negi = i + 1;
                    negcsum += neg[i].1;
                }
            }
        }
        if posi == 0 {
            diagsum += possum / o.favor_neg;
        }
        if negi == 0 {
            diagsum = (diagsum + negsum) / o.favor_neg;
        }
        for &(ci, v) in &neg[..negi] {
            p.col_idx.push(cf[ci] as u32 - 1);
            p.values.push(-negsum * v / (negcsum * diagsum));
        }
        for &(ci, v) in &pos[..posi] {
            p.col_idx.push(cf[ci] as u32 - 1);
            p.values.push(-possum * v / (poscsum * diagsum * o.favor_neg));
        }
        p.row_ptr.push(p.values.len());
    }
    p
}

/// The Fortran's bubble passes: entries `i` and `i + 1` swap when
/// `swap(v_i, v_i+1)`.
fn bubble(v: &mut [(usize, f64)], swap: impl Fn(f64, f64) -> bool) {
    let n = v.len();
    for _ in 1..n {
        for i in 0..n - 1 {
            if swap(v[i].1, v[i + 1].1) {
                v.swap(i, i + 1);
            }
        }
    }
}

/// `CRS_ProjectMatrixCreate(A, P, R, B, DOFs)` with `P = R^T`: the coarse
/// matrix `B = P A R` from the node projector `r` (fine nodes x coarse
/// nodes, `ProjT`), `dofs` components per node; with several components
/// the entries of `A` below `MG Matrix Create Epsilon` are skipped. A row's
/// columns are in the order first met, not sorted.
pub(crate) fn project_matrix_create(a: &CsrMatrix<f64>, r: &CsrMatrix<f64>, dofs: usize, epsilon: f64) -> CsrMatrix<f64> {
    // P = R^T, rows in increasing fine order (CRS_Transpose).
    let nc = r.ncols;
    let mut prow: Vec<Vec<(usize, f64)>> = vec![Vec::new(); nc];
    for i in 0..r.nrows {
        for k in r.row_ptr[i]..r.row_ptr[i + 1] {
            prow[r.col_idx[k] as usize].push((i, r.values[k]));
        }
    }
    let nb = nc * dofs;
    let mut b = CsrMatrix { nrows: nb, ncols: nb, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut slot = vec![usize::MAX; nb];
    for prow_i in &prow {
        for m in 0..dofs {
            let mut cols: Vec<usize> = Vec::new();
            let mut vals: Vec<f64> = Vec::new();
            for &(pj, pv) in prow_i {
                let cj = dofs * pj + m;
                for k in a.row_ptr[cj]..a.row_ptr[cj + 1] {
                    if dofs > 1 && a.values[k].abs() < epsilon {
                        continue;
                    }
                    let ck = a.col_idx[k] as usize;
                    let (n, node) = (ck % dofs, ck / dofs);
                    for l in r.row_ptr[node]..r.row_ptr[node + 1] {
                        let cl = dofs * r.col_idx[l] as usize + n;
                        let v = pv * a.values[k] * r.values[l];
                        if slot[cl] == usize::MAX {
                            slot[cl] = cols.len();
                            cols.push(cl);
                            vals.push(v);
                        } else {
                            vals[slot[cl]] += v;
                        }
                    }
                }
            }
            for &c in &cols {
                slot[c] = usize::MAX;
                b.col_idx.push(c as u32);
            }
            b.values.extend(vals);
            b.row_ptr.push(b.values.len());
        }
    }
    b
}

/// `a` with the columns of each row in increasing order.
fn sort_rows(a: &mut CsrMatrix<f64>) {
    for i in 0..a.nrows {
        let span = a.row_ptr[i]..a.row_ptr[i + 1];
        let mut row: Vec<(u32, f64)> = span.clone().map(|k| (a.col_idx[k], a.values[k])).collect();
        row.sort_by_key(|&(c, _)| c);
        for (k, (c, v)) in span.zip(row) {
            a.col_idx[k] = c;
            a.values[k] = v;
        }
    }
}

/// The level hierarchy of `AMGSolve` (coarsest first): from the finest
/// matrix down while the level is above 1 and the matrix has at least `MG
/// Lowest Linear Solver Limit` (20) rows; Dirichlet rows are eliminated on
/// the finest level only. The interpolation operators are expanded to the
/// dofs (`CRS_ProjectVector` applies the node projector per component).
pub(crate) fn build(a: &CsrMatrix<f64>, p: &ParamMap, dofs: usize, levels: usize, ilu: Option<usize>) -> Result<Hierarchy, SolverError> {
    let direct_limit = p.integer("mg lowest linear solver limit").map_or(20, |k| k.max(0) as usize);
    let epsilon = p.real("mg matrix create epsilon").unwrap_or(f64::MIN_POSITIVE.sqrt());
    let mut mats: Vec<(CsrMatrix<f64>, Option<CsrMatrix<f64>>)> = Vec::new();
    let mut cur = a.clone();
    let mut level = levels;
    loop {
        if level <= 1 || cur.nrows < direct_limit {
            mats.push((cur, None));
            break;
        }
        let (cf, _, fixed) = choose_coarse_nodes(&cur, p, dofs, level == levels)?;
        let proj = interpolate_f2c(&cur, &cf, &fixed, dofs, &InterpOptions::from_params(p, dofs));
        let mut next = project_matrix_create(&cur, &proj, dofs, epsilon);
        sort_rows(&mut next);
        mats.push((cur, Some(expand(&proj, dofs))));
        cur = next;
        level -= 1;
    }
    mats.reverse();
    let mut h = Hierarchy::new(mats, ilu)?;
    h.kind = Kind::Algebraic;
    h.dofs = dofs;
    Ok(h)
}

/// The node projector applied per component: row `dofs i + c`, columns
/// `dofs j + c`.
fn expand(p: &CsrMatrix<f64>, dofs: usize) -> CsrMatrix<f64> {
    if dofs == 1 {
        return p.clone();
    }
    let mut e = CsrMatrix { nrows: p.nrows * dofs, ncols: p.ncols * dofs, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for i in 0..p.nrows {
        for c in 0..dofs {
            for k in p.row_ptr[i]..p.row_ptr[i + 1] {
                e.col_idx.push(dofs as u32 * p.col_idx[k] + c as u32);
                e.values.push(p.values[k]);
            }
            e.row_ptr.push(e.values.len());
        }
    }
    e
}

/// `AMGSolve` at the finest level of `h`.
pub(crate) fn solve(
    h: &Hierarchy,
    x: &mut [f64],
    b: &mut [f64],
    opts: &MgOptions,
    coarse: &CoarseSolve<'_>,
    log: &dyn elmer_core::Logger,
) -> Result<(), SolverError> {
    h.solve(h.levels.len(), x, b, opts, coarse, log)
}

/// The multigrid preconditioners ported: `AMGSolve` and `PMGSolve`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MgPrec {
    Algebraic,
    PElement,
}

/// The `MG Method` of `MultiGridSolve` (Multigrid.F90:96-107): the
/// keyword, else `MG Algebraic`, `MG Cluster`, `MG PElement`, else
/// geometric.
pub(crate) fn mg_method(p: &ParamMap) -> String {
    p.string("mg method").map(elmer_core::normalize_key).unwrap_or_else(|| {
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

/// Which multigrid preconditioner the section asks for, if any; the
/// geometric and cluster ones are refused.
pub(crate) fn wants_preconditioner(p: &ParamMap) -> Result<Option<MgPrec>, SolverError> {
    let prec = p.string("linear system preconditioning").map(elmer_core::normalize_key);
    if prec.as_deref() != Some("multigrid") {
        return Ok(None);
    }
    if p.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) != "iterative") {
        return Ok(None);
    }
    let method = mg_method(p);
    if method == "p" {
        return Ok(Some(MgPrec::PElement));
    }
    if method != "algebraic" {
        return Err(SolverError::Unsupported(format!("multigrid preconditioner with MG Method = {method}")));
    }
    for k in ["mg recompute projector", "mg coarse level save", "mg lowest linear solver iterative", "mg lowest linear solver unsolve"] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("algebraic multigrid with {k}")));
        }
    }
    Ok(Some(MgPrec::Algebraic))
}

/// `MultigridPrec` (MGPrec.F90:28) over `AMGSolve`: `z = M^-1 r` is the
/// multigrid cycle from the initial guess `z = r`, `MG Max Iterations`
/// cycles (one by default for a preconditioner).
pub(crate) struct AmgPrecond {
    h: Hierarchy,
    opts: MgOptions,
}

impl elmer_core::Preconditioner<f64> for AmgPrecond {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        let mut b = r.to_vec();
        z.copy_from_slice(r);
        let coarse = |a: &CsrMatrix<f64>, b: &[f64], x: &mut [f64]| -> Result<(), SolverError> {
            let mut d = elmer_direct::FaerLu::<f64>::new();
            d.factor(a)?;
            let mut y = b.to_vec();
            d.solve_in_place(&mut y)?;
            x.copy_from_slice(&y);
            Ok(())
        };
        if let Err(e) = solve(&self.h, z, &mut b, &self.opts, &coarse, &elmer_core::NullLogger) {
            panic!("MultigridPrec: {e}");
        }
    }
}

/// The algebraic multigrid preconditioner of `a` with `dofs` components
/// per node and `A % ndeg = ndeg`.
pub(crate) fn preconditioner(p: &ParamMap, a: &CsrMatrix<f64>, dofs: usize, ndeg: usize) -> Result<Box<dyn elmer_core::Preconditioner<f64> + Send>, SolverError> {
    let levels = p
        .integer("mg levels")
        .or_else(|| p.integer("multigrid levels"))
        .map_or(10, |k| k.max(1) as usize);
    let ints = |k: &str| match p.get(k) {
        Some(elmer_core::Value::Integer(v)) => Some(v.iter().map(|&i| i.max(0) as usize).collect::<Vec<_>>()),
        _ => None,
    };
    let smoother = p
        .string("mg smoother")
        .or_else(|| p.string("linear system iterative method"))
        .map(elmer_core::normalize_key)
        .unwrap_or_else(|| if dofs == 1 { "sgs".into() } else { "bsgs".into() });
    if !["jacobi", "sgs", "bsgs"].contains(&smoother.as_str()) {
        return Err(SolverError::Unsupported(format!("algebraic multigrid smoother {smoother}")));
    }
    let opts = MgOptions {
        max_iter: p.integer("mg max iterations").map_or(1, |k| k.max(0) as usize),
        tolerance: p
            .real("mg convergence tolerance")
            .or_else(|| p.real("linear system convergence tolerance"))
            .unwrap_or(0.0),
        level_max_iter: p.integer("mg level max iterations").map_or(1, |k| k.max(0) as usize),
        level_tolerance: p.real("mg level convergence tolerance").unwrap_or(f64::MAX),
        sweeps: ints("mg sweeps").unwrap_or_else(|| vec![1]),
        pre: ints("mg pre smoothing iterations").unwrap_or_else(|| vec![1]),
        post: ints("mg post smoothing iterations").unwrap_or_else(|| vec![1]),
        smoother,
    };
    let mut h = build(a, p, dofs, levels, None)?;
    h.ndeg = ndeg;
    Ok(Box::new(AmgPrecond { h, opts }))
}

/// One level below a block's matrix: the projector `P` (coarse nodes x fine
/// nodes, `Matrix1 % Ematrix`) and the coarse matrix (`Matrix1 % Parent`).
pub(crate) struct BlockLevel {
    p: CsrMatrix<f64>,
    coarse: CsrMatrix<f64>,
}

/// The keywords of `AMGSolve` for a block beside those the coarsening and
/// the interpolation read themselves.
#[derive(Clone, Debug)]
pub(crate) struct BlockOptions {
    /// `Solver % MultiGridTotal`.
    pub total: usize,
    pub mg: MgOptions,
    /// `MG Lowest Linear Solver Limit` (20).
    direct_limit: usize,
    /// `MG Lowest Linear Solver Unsolve`: the lowest level is left unsolved.
    unsolve: bool,
    /// `MG Matrix Create Epsilon` (`SQRT(TINY)`).
    epsilon: f64,
}

impl BlockOptions {
    pub(crate) fn from_params(p: &ParamMap, dofs: usize) -> Result<Self, SolverError> {
        for k in ["mg recompute projector", "mg coarse level save", "mg projector matrix save", "mg projected matrix save"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("algebraic multigrid with {k}")));
            }
        }
        let unsolve = p.logical("mg lowest linear solver unsolve") == Some(true);
        if !unsolve {
            if p.logical("mg lowest linear solver iterative") == Some(true) {
                return Err(SolverError::Unsupported("algebraic multigrid with mg lowest linear solver iterative".into()));
            }
            crate::cmg::banded_lowest(p, "algebraic")?;
        }
        let (total, mg) = crate::cmg::cycle_options(p, dofs, "algebraic")?;
        Ok(Self {
            total,
            mg,
            direct_limit: p.integer("mg lowest linear solver limit").map_or(20, |k| k.max(0) as usize),
            unsolve,
            epsilon: p.real("mg matrix create epsilon").unwrap_or(f64::MIN_POSITIVE.sqrt()),
        })
    }
}

/// `CRS_Transpose`: the rows of `a`'s transpose, each in increasing column
/// order.
fn transpose(a: &CsrMatrix<f64>) -> CsrMatrix<f64> {
    let mut row_ptr = vec![0usize; a.ncols + 1];
    for &c in &a.col_idx {
        row_ptr[c as usize + 1] += 1;
    }
    for i in 0..a.ncols {
        row_ptr[i + 1] += row_ptr[i];
    }
    let mut at = row_ptr.clone();
    let mut t = CsrMatrix { nrows: a.ncols, ncols: a.nrows, row_ptr, col_idx: vec![0; a.values.len()], values: vec![0.0; a.values.len()], diag: None };
    for i in 0..a.nrows {
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let c = a.col_idx[k] as usize;
            t.col_idx[at[c]] = i as u32;
            t.values[at[c]] = a.values[k];
            at[c] += 1;
        }
    }
    t
}

/// `CRS_ProjectVector( PMatrix, u, v, DOFs, Trans )` (Multigrid.F90:4763).
fn project_vector(p: &CsrMatrix<f64>, u: &[f64], v: &mut [f64], dofs: usize, trans: bool) {
    v.fill(0.0);
    for i in 0..p.nrows {
        for k in p.row_ptr[i]..p.row_ptr[i + 1] {
            let j = p.col_idx[k] as usize;
            for c in 0..dofs {
                if trans {
                    v[dofs * j + c] += u[dofs * i + c] * p.values[k];
                } else {
                    v[dofs * i + c] += u[dofs * j + c] * p.values[k];
                }
            }
        }
    }
}

/// `AMGSolve`'s hierarchy creation for a block's matrix, finest first: a
/// level gets a projector and a coarse matrix while it is above 1 and has at
/// least `MG Lowest Linear Solver Limit` rows.
pub(crate) fn build_block(a: &CsrMatrix<f64>, p: &ParamMap, dofs: usize, opts: &BlockOptions, log: &dyn Logger) -> Result<Vec<BlockLevel>, SolverError> {
    let mut levels: Vec<BlockLevel> = Vec::new();
    let mut level = opts.total;
    loop {
        let m = levels.last().map_or(a, |l| &l.coarse);
        if level <= 1 || m.nrows < opts.direct_limit {
            break;
        }
        let t0 = Instant::now();
        log.info("AMGSolve", "------------------------------------------------", 4);
        log.info("AMGSolve", &format!("Creating a new matrix and projector for level{level:>3}"), 4);
        let (cf, cnods, fixed) = choose_coarse_nodes(m, p, dofs, level == opts.total)?;
        if cnods == 0 {
            return Err(SolverError::fatal("AMGSolve", "no coarse nodes were chosen"));
        }
        log.info("ChooseCoarseNodes", &format!("Coarse node ratio{:>8.3}", m.nrows as f64 / cnods as f64), 4);
        let r = interpolate_f2c(m, &cf, &fixed, dofs, &InterpOptions::from_params(p, dofs));
        log.info("InterpolateF2C", &format!("Projector matrix size{:>8}", r.nrows), 4);
        let coarse = project_matrix_create(m, &r, dofs, opts.epsilon);
        let factor = 1.0f32 * m.values.len() as f32 / coarse.values.len() as f32;
        log.info("CRS_ProjectMatrixCreate", &format!("Coarse matrix reduction factor{factor:>10.3}"), 4);
        log.info("AMGSolve", &format!("MG coarse matrix creation time: {:>8.2}", t0.elapsed().as_secs_f64()), 5);
        levels.push(BlockLevel { p: transpose(&r), coarse });
        level -= 1;
    }
    Ok(levels)
}

/// The hierarchy below a block's matrix and `AMGSolve` over it.
pub(crate) struct BlockHierarchy<'h> {
    pub top: &'h CsrMatrix<f64>,
    pub levels: &'h [BlockLevel],
    pub opts: &'h BlockOptions,
    pub dofs: usize,
}

impl BlockHierarchy<'_> {
    fn matrix(&self, depth: usize) -> &CsrMatrix<f64> {
        if depth == 0 {
            self.top
        } else {
            &self.levels[depth - 1].coarse
        }
    }

    /// `AMGSolve` (Multigrid.F90:1484) at `level`, `depth` levels below the
    /// finest. Returns the iterations and the last residual norm relative to
    /// the right-hand side.
    pub(crate) fn solve(&self, depth: usize, level: usize, x: &mut [f64], b: &[f64], log: &dyn Logger) -> Result<(usize, f64), SolverError> {
        let opts = self.opts;
        let t0 = Instant::now();
        let a = self.matrix(depth);
        if depth == self.levels.len() {
            if opts.unsolve {
                log.info("AMGSolve", "Leaving lowest level of AMG cycle unsolved", 12);
            } else {
                // DirectSolver -> BandSolver (`Linear System Direct Method`
                // defaults to banded).
                let mut d = elmer_direct::BandLu::<f64>::new();
                d.factor(a)?;
                x.copy_from_slice(b);
                d.solve_in_place(x)?;
            }
            return Ok((0, 0.0));
        }
        let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut rhs_norm = norm(b);
        if rhs_norm < f64::MIN_POSITIVE.sqrt() {
            log.info("AMGSolve", "Right-hand side is almost zero, not normalizing by it", 8);
            rhs_norm = 1.0;
        }
        let (max_iter, tol) = if depth == 0 {
            (opts.mg.max_iter, opts.mg.tolerance)
        } else {
            (opts.mg.level_max_iter, opts.mg.level_tolerance)
        };
        let mut r = vec![0.0; a.nrows];
        let mut done = (0, 0.0);
        for iter in 1..=max_iter {
            let rel = self.sweep(depth, level, x, b, &mut r, log)? / rhs_norm;
            log.info("AMGSolve", &format!("MG Residual at level: {level} iter: {iter} is:{}", e_fmt(rel, 20, 12, 3)), 5);
            if rel.is_nan() || rel > 1.0e50 {
                return Err(SolverError::fatal("AMGSolve", "We seem to have diverged"));
            }
            done = (iter, rel);
            if rel < tol {
                break;
            }
        }
        if depth == 0 {
            log.info("AMGSolve", &format!("MG iter time: {:>8.2}", t0.elapsed().as_secs_f64()), 5);
        }
        Ok(done)
    }

    /// `AMGSweep` (Multigrid.F90:1831): pre-smooth, restrict the residual,
    /// improve the coarse correction `MG Sweeps` times from zero, prolong it
    /// and add it to the solution, post-smooth. Returns the post-smoothed
    /// residual norm.
    fn sweep(&self, depth: usize, level: usize, x: &mut [f64], b: &[f64], r: &mut [f64], log: &dyn Logger) -> Result<f64, SolverError> {
        let mg = &self.opts.mg;
        let a = self.matrix(depth);
        let lv = &self.levels[depth];
        let inv_level = 1 + self.opts.total - level;
        let sweeps = mg.sweeps.get(inv_level.min(mg.sweeps.len()).saturating_sub(1)).copied().unwrap_or(1);
        let smooth = |x: &mut [f64], r: &mut [f64], pre: bool| {
            let rounds = smoothing_rounds(mg, inv_level, pre);
            if rounds == 0 {
                log.info("MGSmooth", "Zero smoothing rounds given, doing nothing.", 4);
            }
            mg_smooth(a, None, self.dofs, rounds, &mg.smoother, x, b, r, &elmer_sparse::spmv)
        };
        smooth(x, r, true)?;
        let mut r2 = vec![0.0; lv.coarse.nrows];
        project_vector(&lv.p, r, &mut r2, self.dofs, false);
        let mut x2 = vec![0.0; lv.coarse.nrows];
        for _ in 0..sweeps {
            self.solve(depth + 1, level - 1, &mut x2, &r2, log)?;
        }
        project_vector(&lv.p, &x2, r, self.dofs, true);
        for (xi, ri) in x.iter_mut().zip(r.iter()) {
            *xi += ri;
        }
        smooth(x, r, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 5-point Laplacian on an `m x m` grid with an anisotropic x
    /// coupling `eps`.
    fn grid(m: usize, eps: f64) -> CsrMatrix<f64> {
        let n = m * m;
        let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for i in 0..n {
            let (x, y) = (i % m, i / m);
            let mut row = vec![(i, 2.0 + 2.0 * eps)];
            if y > 0 {
                row.push((i - m, -1.0));
            }
            if x > 0 {
                row.push((i - 1, -eps));
            }
            if x + 1 < m {
                row.push((i + 1, -eps));
            }
            if y + 1 < m {
                row.push((i + m, -1.0));
            }
            row.sort_by_key(|&(c, _)| c);
            for (c, v) in row {
                a.col_idx.push(c as u32);
                a.values.push(v);
            }
            a.row_ptr.push(a.values.len());
        }
        a
    }

    fn opts() -> BondOptions {
        BondOptions::from_params(&ParamMap::new(), true)
    }

    #[test]
    fn strong_connections_follow_the_dominant_coupling() {
        // With eps = 0.01 only the y couplings exceed 0.06 of the largest.
        let a = grid(4, 0.01);
        let mut cands = vec![1; 16];
        let mut fixed = vec![false; 16];
        let b = bonds(&a, &mut cands, &mut fixed, 1, &opts());
        for i in 0..16 {
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                let j = a.col_idx[k] as usize;
                let vertical = j + 4 == i || i + 4 == j;
                assert_eq!(b[k], vertical, "row {i} col {j}");
            }
        }
        assert!(!fixed.iter().any(|&f| f));
    }

    #[test]
    fn a_dirichlet_row_is_fixed_and_left_out() {
        let mut a = grid(3, 1.0);
        // Row 4 becomes a Dirichlet row: only its diagonal.
        for k in a.row_ptr[4]..a.row_ptr[5] {
            if a.col_idx[k] != 4 {
                a.values[k] = 0.0;
            }
        }
        let mut cands = vec![1; 9];
        let mut fixed = vec![false; 9];
        let b = bonds(&a, &mut cands, &mut fixed, 1, &opts());
        assert!(fixed[4] && cands[4] == -1);
        assert!((a.row_ptr[4]..a.row_ptr[5]).all(|k| !b[k]));
    }

    #[test]
    fn maximum_connections_drop_the_weakest() {
        let a = grid(4, 0.5);
        let mut cands = vec![1; 16];
        let mut fixed = vec![false; 16];
        let o = BondOptions { max_conns: 2, ..opts() };
        let b = bonds(&a, &mut cands, &mut fixed, 1, &o);
        for i in 0..16 {
            let n = (a.row_ptr[i]..a.row_ptr[i + 1]).filter(|&k| b[k]).count();
            assert!(n <= 2, "row {i}: {n}");
        }
    }

    #[test]
    fn coarsening_splits_the_isotropic_grid() {
        let a = grid(5, 1.0);
        let (cf, nc, _) = choose_coarse_nodes(&a, &ParamMap::new(), 1, true).unwrap();
        // Every fine node has a strongly connected coarse neighbour and the
        // coarse nodes are numbered 1..=nc.
        assert!(nc > 0 && nc < 25, "{nc}");
        let mut seen: Vec<i32> = cf.iter().copied().filter(|&c| c > 0).collect();
        seen.sort_unstable();
        assert_eq!(seen, (1..=nc as i32).collect::<Vec<_>>());
        for i in 0..25 {
            if cf[i] == 0 {
                let has = (a.row_ptr[i]..a.row_ptr[i + 1]).any(|k| cf[a.col_idx[k] as usize] > 0);
                assert!(has, "fine node {i} without a coarse neighbour");
            }
        }
    }

    #[test]
    fn anisotropic_grid_coarsens_along_the_strong_direction() {
        // Strong y couplings only: each column is coarsened on its own, so
        // no two vertically adjacent nodes are both coarse.
        let a = grid(6, 0.01);
        let (cf, _, _) = choose_coarse_nodes(&a, &ParamMap::new(), 1, true).unwrap();
        for i in 0..30 {
            assert!(!(cf[i] > 0 && cf[i + 6] > 0), "nodes {i} and {} both coarse", i + 6);
        }
    }

    #[test]
    fn interpolation_reproduces_constants() {
        // Rows summing to zero (no Dirichlet rows): a constant is
        // interpolated exactly, so each fine row of the projector sums to
        // one; a coarse row is the identity.
        let m = 6;
        let n = m * m;
        let mut a = grid(m, 1.0);
        for i in 0..n {
            let s: f64 = (a.row_ptr[i]..a.row_ptr[i + 1])
                .filter(|&k| a.col_idx[k] as usize != i)
                .map(|k| a.values[k])
                .sum();
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                if a.col_idx[k] as usize == i {
                    a.values[k] = -s;
                }
            }
        }
        let (cf, nc, fixed) = choose_coarse_nodes(&a, &ParamMap::new(), 1, true).unwrap();
        let p = interpolate_f2c(&a, &cf, &fixed, 1, &InterpOptions::from_params(&ParamMap::new(), 1));
        assert_eq!((p.nrows, p.ncols), (n, nc));
        for i in 0..n {
            let row = &p.values[p.row_ptr[i]..p.row_ptr[i + 1]];
            if cf[i] > 0 {
                assert_eq!(row, &[1.0]);
            } else {
                let s: f64 = row.iter().sum();
                assert!((s - 1.0).abs() < 1e-12, "row {i}: {row:?}");
            }
        }
    }

    fn dense_solve(a: &CsrMatrix<f64>, b: &[f64], x: &mut [f64]) -> Result<(), SolverError> {
        let n = a.nrows;
        let mut m = vec![0.0; n * n];
        for i in 0..n {
            for k in a.row_ptr[i]..a.row_ptr[i + 1] {
                m[i * n + a.col_idx[k] as usize] = a.values[k];
            }
        }
        x.copy_from_slice(b);
        for c in 0..n {
            for r in c + 1..n {
                let f = m[r * n + c] / m[c * n + c];
                for k in c..n {
                    m[r * n + k] -= f * m[c * n + k];
                }
                x[r] -= f * x[c];
            }
        }
        for c in (0..n).rev() {
            let s: f64 = (c + 1..n).map(|k| m[c * n + k] * x[k]).sum();
            x[c] = (x[c] - s) / m[c * n + c];
        }
        Ok(())
    }

    #[test]
    fn amg_cycles_solve_the_grid_laplacian() {
        let m = 12;
        let n = m * m;
        let a = grid(m, 1.0);
        let h = build(&a, &ParamMap::new(), 1, 10, None).unwrap();
        assert!(h.levels.len() >= 3, "{} levels", h.levels.len());
        let mut b = vec![1.0; n];
        let mut x = vec![0.0; n];
        let opts = MgOptions {
            max_iter: 100,
            tolerance: 1.0e-10,
            level_max_iter: 1,
            level_tolerance: f64::MAX,
            sweeps: vec![1],
            pre: vec![2],
            post: vec![2],
            smoother: "sgs".into(),
        };
        solve(&h, &mut x, &mut b, &opts, &dense_solve, &elmer_core::NullLogger).unwrap();
        let mut exact = vec![0.0; n];
        dense_solve(&a, &b, &mut exact).unwrap();
        for i in 0..n {
            assert!((x[i] - exact[i]).abs() < 1e-8 * exact[i].abs().max(1.0), "{i}: {} vs {}", x[i], exact[i]);
        }
    }

    #[test]
    fn coarse_matrix_is_the_galerkin_product() {
        let a = grid(6, 1.0);
        let (cf, _, fixed) = choose_coarse_nodes(&a, &ParamMap::new(), 1, true).unwrap();
        let r = interpolate_f2c(&a, &cf, &fixed, 1, &InterpOptions::from_params(&ParamMap::new(), 1));
        let mut b = project_matrix_create(&a, &r, 1, 0.0);
        sort_rows(&mut b);
        let g = crate::multigrid::galerkin(&a, &r);
        assert_eq!((b.row_ptr.clone(), b.col_idx.clone()), (g.row_ptr.clone(), g.col_idx.clone()));
        for (x, y) in b.values.iter().zip(&g.values) {
            assert!((x - y).abs() < 1e-12 * x.abs().max(1.0));
        }
    }

    /// CRS_ProjectMatrixCreate stores a row's columns in the order met, and
    /// CRS_ProjectVector with `P = R^T` restricts and prolongs by it.
    #[test]
    fn projections_follow_the_transposed_projector() {
        // Three fine nodes, two coarse ones; the middle row met 2 before 1.
        let r = CsrMatrix { nrows: 3, ncols: 2, row_ptr: vec![0, 1, 3, 4], col_idx: vec![1, 1, 0, 0], values: vec![1.0, 0.25, 0.75, 1.0], diag: None };
        let p = transpose(&r);
        assert_eq!(p.row_ptr, vec![0, 2, 4]);
        assert_eq!(p.col_idx, vec![1, 2, 0, 1]);
        assert_eq!(p.values, vec![0.75, 1.0, 1.0, 0.25]);
        let mut v = vec![9.0; 2];
        project_vector(&p, &[1.0, 2.0, 3.0], &mut v, 1, false);
        assert_eq!(v, vec![4.5, 1.5]);
        let mut u = vec![9.0; 3];
        project_vector(&p, &[2.0, 4.0], &mut u, 1, true);
        assert_eq!(u, vec![4.0, 2.5, 2.0]);
        let a = CsrMatrix { nrows: 3, ncols: 3, row_ptr: vec![0, 1, 2, 3], col_idx: vec![0, 1, 2], values: vec![1.0; 3], diag: None };
        let b = project_matrix_create(&a, &r, 1, 0.0);
        assert_eq!(b.col_idx, vec![1, 0, 1, 0]);
        assert_eq!(b.values, vec![0.1875, 1.5625, 1.0625, 0.1875]);
    }

    /// A block's cycles converge with the lowest level solved; left unsolved
    /// (`MG Lowest Linear Solver Unsolve`) they still reduce the residual.
    #[test]
    fn block_cycles_converge_and_may_leave_the_lowest_level_unsolved() {
        let m = 12;
        let a = grid(m, 1.0);
        let b = vec![1.0; m * m];
        for unsolve in [false, true] {
            let mut p = ParamMap::new();
            p.insert("Linear System Solver", elmer_core::Value::Str("multigrid".into()));
            p.insert("Multigrid Levels", elmer_core::Value::Integer(vec![10]));
            p.insert("MG Max Iterations", elmer_core::Value::Integer(vec![100]));
            p.insert("Linear System Convergence Tolerance", elmer_core::Value::real(1.0e-8));
            p.insert("MG Lowest Linear Solver Unsolve", elmer_core::Value::Logical(unsolve));
            let opts = BlockOptions::from_params(&p, 1).unwrap();
            let levels = build_block(&a, &p, 1, &opts, &elmer_core::NullLogger).unwrap();
            assert!(levels.len() >= 2, "{} levels", levels.len());
            let h = BlockHierarchy { top: &a, levels: &levels, opts: &opts, dofs: 1 };
            let mut x = vec![0.0; m * m];
            let (iters, rel) = h.solve(0, opts.total, &mut x, &b, &elmer_core::NullLogger).unwrap();
            assert!(iters > 1 && rel < 1.0e-8, "unsolve {unsolve}: {iters} {rel}");
        }
    }
}
