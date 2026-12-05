//! The Zirka hysteresis model (ZirkaHysteresis.F90, module `zirka`) and the
//! model-wide state of `ZirkaUtils`: the `GlobalHysteresisModel_t` of each
//! `Zirka Material`, which Elmer hangs on the material's `zirka material`
//! list entry (`GetZirkaPointer`) and which `MagnetoDynamics2D` and
//! `MagnetoDynamicsCalcFields` both read.
//!
//! A master curve (`MasterCurve_t`) is the stack of reversal curves
//! (`RevCurve_t`) of one direction at one integration point. Elmer links
//! them with pointers; here they live in one vector: node 0 is the
//! ascending master branch (`rc_asc`), node 1 the descending one
//! (`rc_desc`), and node `k + 1` is `children(k)`.

use std::collections::BTreeMap;

use elmer_core::{ElemId, FieldKind};
use elmer_expr::curve::{cubic_spline, derivate_curve, interpolate_curve};

use crate::error::SolverError;
use crate::variable::VarId;
use crate::variable::Variable;
use crate::SolverCtx;

/// `STACKSIZEINCREMENT`.
const STACK_SIZE_INCREMENT: usize = 20;

/// `SplineLoop_t`: the major loop (the ascending branch, the descending one
/// mirrored from it) and the single valued curve of saturation, each as
/// `(B, H)` columns with their spline coefficients.
#[derive(Clone, Debug)]
pub struct SplineLoop {
    asc: [Vec<f64>; 2],
    desc: [Vec<f64>; 2],
    sat: [Vec<f64>; 2],
    r_asc: Vec<f64>,
    r_desc: Vec<f64>,
    r_sat: Vec<f64>,
    blimits: [f64; 2],
}

impl SplineLoop {
    /// `InitSplineLoop` (ZirkaHysteresis.F90:208): `asc` and `single` are
    /// the `(B, H)` rows of `Ascending BH curve` and `Single valued BH
    /// curve`.
    pub fn new(asc: &[[f64; 2]], single: &[[f64; 2]]) -> Result<Self, SolverError> {
        if asc.len() < 2 || single.len() < 2 {
            return Err(SolverError::fatal("InitSplineLoop", "a BH curve needs at least two points"));
        }
        let col = |rows: &[[f64; 2]], c: usize| rows.iter().map(|r| r[c]).collect::<Vec<f64>>();
        let asc_c = [col(asc, 0), col(asc, 1)];
        // BHdesc(:,k) = -BHasc(N:1:-1,k).
        let desc_c: [Vec<f64>; 2] = [asc.iter().rev().map(|r| -r[0]).collect(), asc.iter().rev().map(|r| -r[1]).collect()];
        let sat_c = [col(single, 0), col(single, 1)];
        let r_asc = cubic_spline(&asc_c[0], &asc_c[1], false);
        let r_desc = cubic_spline(&desc_c[0], &desc_c[1], false);
        let r_sat = cubic_spline(&sat_c[0], &sat_c[1], false);
        let b1 = asc[0][0];
        Ok(Self { asc: asc_c, desc: desc_c, sat: sat_c, r_asc, r_desc, r_sat, blimits: [b1, -b1] })
    }

    /// `EvalSplineLoop` (:403): `(Hasc, Hdesc)`; outside the limits of the
    /// loop both are the single valued curve.
    fn eval(&self, b: f64) -> (f64, f64) {
        if b < self.blimits[0] || b > self.blimits[1] {
            let h = self.eval_single(b);
            return (h, h);
        }
        (
            interpolate_curve(&self.asc[0], &self.asc[1], b, Some(&self.r_asc)),
            interpolate_curve(&self.desc[0], &self.desc[1], b, Some(&self.r_desc)),
        )
    }

    /// `EvalSplineLoopSingle` (:445): the single valued curve, odd in B.
    fn eval_single(&self, b: f64) -> f64 {
        let neg = b < 0.0;
        let b = if neg { -b } else { b };
        let h = interpolate_curve(&self.sat[0], &self.sat[1], b, Some(&self.r_sat));
        if neg {
            -h
        } else {
            h
        }
    }

    /// The last abscissa of the ascending branch, `BHasc(N,1)`.
    fn asc_last(&self) -> f64 {
        *self.asc[0].last().expect("two points")
    }

    /// The last abscissa of the single valued curve, `BHsat(N,1)`.
    fn sat_last(&self) -> f64 {
        *self.sat[0].last().expect("two points")
    }
}

/// `ZirkaABC_t`: the coefficients of the reversal curves.
#[derive(Clone, Debug)]
pub struct ZirkaAbc {
    pub coeffs: [f64; 4],
    pub b_mult: f64,
    pub c_mult: f64,
}

impl Default for ZirkaAbc {
    fn default() -> Self {
        Self { coeffs: [7.73, 2.76, -28.63, 28.36], b_mult: 0.22, c_mult: 0.125 }
    }
}

impl ZirkaAbc {
    /// `GetABC` (:166).
    fn get_abc(&self, dbout: f64, dbrev: f64) -> (f64, f64, f64) {
        let beta = dbrev / dbout;
        // beta**(k-1), k = 1..4.
        let pw = [1.0, beta, beta * beta, beta * beta * beta];
        let mut a = 0.0;
        for k in 0..4 {
            a += self.coeffs[k] * pw[k];
        }
        (a * dbrev, self.b_mult * (1.0 - beta), self.c_mult)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    /// `SimpleEvalAscendingSpline`.
    Asc,
    /// `SimpleEvalDescendingSpline`.
    Desc,
    /// `SimpleEvalRevCurve`.
    Rev,
}

/// `RevCurve_t`.
#[derive(Clone, Debug)]
struct RevCurve {
    bp: f64,
    bq: f64,
    a: f64,
    b: f64,
    c: f64,
    dbrev: f64,
    dhrev: f64,
    depth: i64,
    parent: usize,
    kind: Kind,
}

impl RevCurve {
    fn new(kind: Kind, parent: usize) -> Self {
        Self { bp: 0.0, bq: 0.0, a: 0.0, b: 0.0, c: 0.0, dbrev: 0.0, dhrev: 0.0, depth: 0, parent, kind }
    }

    fn ascending(&self) -> bool {
        self.bp < self.bq
    }
}

/// `MasterCurve_t`: the reversal stack of one direction `b0`.
#[derive(Clone, Debug)]
pub struct MasterCurve {
    nodes: Vec<RevCurve>,
    head: usize,
    pub b0: [f64; 3],
    /// The cached curve `BH(:,1:2)` and its monotone spline `r_bh`.
    bh: [Vec<f64>; 2],
    r_bh: Vec<f64>,
    cache_subsample: usize,
}

const ASC: usize = 0;
const DESC: usize = 1;

/// The node of `children(k)`.
fn child(k: usize) -> usize {
    k + 1
}

fn not_finite(b: f64) -> SolverError {
    SolverError::fatal("Zirka", format!("cannot drive or evaluate a hysteresis curve at B = {b}"))
}

/// How a master curve is initialised (`init_master_curve`'s `init` and
/// `initseq`).
#[derive(Clone, Debug)]
pub enum MasterInit {
    /// `Init to zero`: the decaying sequence from the end of the loop.
    Zero,
    /// `Zirka Init Sequence`.
    Sequence(Vec<f64>),
}

impl MasterCurve {
    /// `init_master_curve` (:246).
    pub fn new(bigloop: &SplineLoop, abc: &ZirkaAbc, init: &MasterInit, b0: [f64; 3], cache_subsample: usize) -> Result<Self, SolverError> {
        let mut nodes = vec![RevCurve::new(Kind::Asc, DESC), RevCurve::new(Kind::Desc, ASC)];
        // children(1) % parent => rc_desc, children(k) % parent => children(k-1).
        for k in 1..=STACK_SIZE_INCREMENT {
            nodes.push(RevCurve::new(Kind::Rev, if k == 1 { DESC } else { child(k - 1) }));
        }
        let n = bigloop.asc[0].len();
        nodes[DESC].bp = bigloop.desc[0][n - 1];
        nodes[DESC].bq = bigloop.asc[0][0];
        nodes[ASC].bp = bigloop.asc[0][0];
        nodes[ASC].bq = bigloop.desc[0][n - 1];
        let mut mc = Self { nodes, head: DESC, b0, bh: [Vec::new(), Vec::new()], r_bh: Vec::new(), cache_subsample };
        let seq: Vec<f64> = match init {
            MasterInit::Sequence(s) => s.clone(),
            // `REAL :: up`: default (single) precision.
            MasterInit::Zero => {
                let up = bigloop.asc_last() as f32 as f64;
                (0..12).map(|k| up * (-0.5f64).powi(k)).collect()
            }
        };
        let last = seq.len().saturating_sub(1);
        for (k, &b) in seq.iter().enumerate() {
            mc.drive(bigloop, abc, b, k == last)?;
        }
        Ok(mc)
    }

    /// `RecurseDepth` (:296): the curve on which `b` is evaluated; in
    /// saturation the master branch of that side.
    fn recurse_depth(&self, i: usize, b: f64) -> Option<usize> {
        let rc = &self.nodes[i];
        if rc.ascending() {
            if rc.bp < b && b < rc.bq {
                return Some(i);
            }
            if rc.bq <= b {
                if rc.depth == 0 {
                    return Some(rc.parent);
                }
                return self.recurse_depth(self.nodes[rc.parent].parent, b);
            }
            if rc.bp >= b {
                if rc.depth == 0 {
                    return Some(i);
                }
                return self.recurse_depth(rc.parent, b);
            }
            None
        } else {
            if rc.bp > b && b > rc.bq {
                return Some(i);
            }
            let mut out = None;
            if b <= rc.bq {
                if rc.depth == 0 {
                    return Some(rc.parent);
                }
                // No `exit outer` here: the next test may still apply.
                out = self.recurse_depth(self.nodes[rc.parent].parent, b);
            }
            if b >= rc.bp {
                if rc.depth == 0 {
                    return Some(i);
                }
                return self.recurse_depth(rc.parent, b);
            }
            out
        }
    }

    /// `simple_eval`: the master branches from the loop, a reversal curve
    /// from its parent and grandparent (`SimpleEvalRevCurve`, :465).
    fn simple_eval(&self, bigloop: &SplineLoop, i: usize, b: f64) -> f64 {
        let rc = &self.nodes[i];
        match rc.kind {
            Kind::Asc => bigloop.eval(b).0,
            Kind::Desc => bigloop.eval(b).1,
            Kind::Rev => {
                let hp = self.simple_eval(bigloop, rc.parent, b);
                let hap = self.simple_eval(bigloop, self.nodes[rc.parent].parent, b);
                // H is undefined in Elmer for depth <= 0; a reversal node
                // always has depth >= 1 once it is reachable.
                let x = (rc.bq - b) / rc.dbrev;
                let dhout = hap - hp;
                let dh = rc.dhrev * (1.0 - rc.b) * x * (-(rc.a * (1.0 - x))).exp() + dhout * rc.b * x.powf(rc.c);
                hap - dh
            }
        }
    }

    /// `RecurEvalCurve` (:550).
    fn eval_uncached(&self, bigloop: &SplineLoop, b: f64) -> Result<f64, SolverError> {
        let i = self.recurse_depth(self.head, b).ok_or_else(|| not_finite(b))?;
        Ok(self.simple_eval(bigloop, i, b))
    }

    /// `mc_eval(B, dhdb, cached=.TRUE.)` (:527): H and dH/dB of the cached
    /// curve.
    pub fn eval_cached(&self, b: f64) -> Result<(f64, f64), SolverError> {
        if self.bh[0].len() < 2 {
            return Err(SolverError::fatal("Zirka", "the hysteresis curve cache was never built"));
        }
        let h = interpolate_curve(&self.bh[0], &self.bh[1], b, Some(&self.r_bh));
        let dhdb = derivate_curve(&self.bh[0], &self.bh[1], b, Some(&self.r_bh));
        Ok((h, dhdb))
    }

    /// `HBDrive` (:565): moves the reversal stack to `b` and, with `cache`,
    /// rebuilds the cached curve over `[-Bmax, Bmax)` of the saturation curve.
    pub fn drive(&mut self, bigloop: &SplineLoop, abc: &ZirkaAbc, b: f64, cache: bool) -> Result<(), SolverError> {
        if !b.is_finite() {
            return Err(not_finite(b));
        }
        let rc = self.recurse_depth(self.head, b).ok_or_else(|| not_finite(b))?;
        self.add_stack(bigloop, abc, rc, b);
        if cache {
            let bmax = bigloop.sat_last();
            let bmin = -bigloop.sat_last();
            let n_cache = bigloop.sat[0].len() / self.cache_subsample;
            if n_cache < 2 {
                return Err(SolverError::fatal("Zirka", "Zirka Spline Cache Subsample leaves fewer than two cache points"));
            }
            let mut bh = [vec![0.0; n_cache], vec![0.0; n_cache]];
            for n in 1..=n_cache {
                let bhere = bmin + ((n - 1) as f64 * (bmax - bmin)) / n_cache as f64;
                bh[0][n - 1] = bhere;
                bh[1][n - 1] = self.eval_uncached(bigloop, bhere)?;
            }
            self.r_bh = cubic_spline(&bh[0], &bh[1], true);
            self.bh = bh;
        }
        Ok(())
    }

    /// `AddStack` (:619) with its `check_reallocate`.
    fn add_stack(&mut self, bigloop: &SplineLoop, abc: &ZirkaAbc, parent: usize, b: f64) {
        let p = &self.nodes[parent];
        if !p.ascending() {
            if b <= p.bq {
                self.head = p.parent;
                return;
            }
            if b > p.bp {
                self.head = parent;
                return;
            }
        }
        let p = &self.nodes[parent];
        if p.ascending() {
            if b >= p.bq {
                self.head = p.parent;
                return;
            }
            if b < p.bp {
                self.head = parent;
                return;
            }
        }
        let newdepth = (self.nodes[parent].depth + 1) as usize;
        let parent = if newdepth > 1 {
            // The stack grows by STACKSIZEINCREMENT in Elmer; each new
            // child's parent is the one before it.
            while self.nodes.len() < child(newdepth) + 1 {
                let prev = self.nodes.len() - 1;
                self.nodes.push(RevCurve::new(Kind::Rev, prev));
            }
            for k in 2..=newdepth {
                self.nodes[child(k)].parent = child(k - 1);
            }
            child(newdepth - 1)
        } else {
            parent
        };
        let x = child(newdepth);
        let bq = self.nodes[parent].bp;
        let grand = self.nodes[parent].parent;
        let dbrev = bq - b;
        let dbout = bq - self.nodes[grand].bp;
        let (a, bb, c) = abc.get_abc(dbout.abs(), dbrev.abs());
        {
            let n = &mut self.nodes[x];
            n.depth = newdepth as i64;
            n.parent = parent;
            n.bp = b;
            n.bq = bq;
            n.dbrev = dbrev;
            n.a = a;
            n.b = bb;
            n.c = c;
        }
        let hpp = self.simple_eval(bigloop, grand, b);
        let hp = self.simple_eval(bigloop, parent, b);
        self.nodes[x].dhrev = hpp - hp;
        self.head = x;
    }
}

/// `GlobalHysteresisModel_t`: the loop, the coefficients and the master
/// curves `Curves(n_dir, ipindex)` of one Zirka material.
#[derive(Clone, Debug)]
pub struct HysteresisModel {
    pub masterloop: SplineLoop,
    pub abc: ZirkaAbc,
    pub cache_subsample: usize,
    pub n_dir: usize,
    /// Per global integration point (0-based), its `n_dir` curves, once
    /// initialised.
    pub curves: Vec<Option<Vec<MasterCurve>>>,
}

impl HysteresisModel {
    /// `zirkamodel % curves(:, ipindex) % drive(SUM(B0 * B_ip))` of
    /// DriveHysteresis, with the cache.
    pub fn drive_ip(&mut self, ip: usize, b_ip: [f64; 3]) -> Result<(), SolverError> {
        let Self { masterloop, abc, curves, .. } = self;
        let Some(Some(cs)) = curves.get_mut(ip) else {
            return Err(SolverError::fatal("DriveHysteresis", format!("no hysteresis model at integration point {}", ip + 1)));
        };
        for mc in cs.iter_mut() {
            let mut bdir = 0.0;
            for k in 0..3 {
                bdir += mc.b0[k] * b_ip[k];
            }
            mc.drive(masterloop, abc, bdir, true)?;
        }
        Ok(())
    }

    /// The curves of integration point `ip`.
    pub fn curves_at(&self, ip: usize) -> Result<&[MasterCurve], SolverError> {
        match self.curves.get(ip) {
            Some(Some(cs)) => Ok(cs),
            _ => Err(SolverError::fatal("Zirka", format!("no hysteresis model at integration point {}", ip + 1))),
        }
    }
}

/// The Zirka models of the run, by 0-based material index, and the
/// materials `InitHysteresis` has initialised (`zirka initialized`).
#[derive(Clone, Debug, Default)]
pub struct Zirka {
    pub models: BTreeMap<usize, HysteresisModel>,
    pub initialized: Vec<usize>,
}

/// `CreateZirkaVariable` (ZirkaHysteresis.F90:982): a one-component
/// integration point variable of the running solver over the elements whose
/// material sets `Zirka Material` (`CreateIpPerm` with that mask),
/// written to the output.
pub fn create_ip_variable(ctx: &mut SolverCtx<'_>, name: &str) -> Result<VarId, SolverError> {
    let slot = &ctx.sim.slots[ctx.slot];
    let perm = crate::exported::ip_perm(ctx.sim, ctx.mesh, slot, Some(("material", "zirka material")))?;
    let n = *perm.last().expect("one entry") as usize;
    let v = Variable::new(name, FieldKind::Ip, 1, Some(perm.into()), vec![0.0; n]);
    ctx.sim.vars.add(v)
}

/// `GetIPIndex(LocalIp, Element, IpVar)` (DefUtils.F90:359), 0-based both
/// ways: `None` where the variable is not on the element, or (with Elmer's
/// warning) when it has fewer points than `local + 1`.
pub fn ip_index(ctx: &SolverCtx<'_>, var: VarId, e: ElemId, local: usize) -> Option<usize> {
    let v = ctx.sim.vars.by_id(var);
    let perm = v.perm.as_ref()?;
    let k = e.0 as usize;
    let (lo, hi) = (*perm.get(k)? as usize, *perm.get(k + 1)? as usize);
    let m = hi - lo;
    if m == 0 {
        return None;
    }
    if m < local + 1 {
        ctx.warn("GetIpIndex", "Inconsistent number of IP points!");
        return None;
    }
    Some(lo + local)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tanh-like major loop: H(B) ascending lags the descending branch.
    fn sample_loop() -> SplineLoop {
        let n = 41;
        let asc: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let b = -1.5 + 3.0 * i as f64 / (n - 1) as f64;
                [b, 100.0 * (b - 0.2 * (1.0 - (b / 1.5).powi(2))) + 400.0 * b.powi(5)]
            })
            .collect();
        let single: Vec<[f64; 2]> = (0..2 * n)
            .map(|i| {
                let b = 3.0 * i as f64 / (2 * n - 1) as f64;
                [b, 100.0 * b + 400.0 * b.powi(5)]
            })
            .collect();
        SplineLoop::new(&asc, &single).expect("a loop")
    }

    #[test]
    fn descending_branch_mirrors_the_ascending_one() {
        let l = sample_loop();
        for b in [-1.2, -0.3, 0.0, 0.7, 1.4] {
            let (ha, hd) = l.eval(b);
            let (ha2, hd2) = l.eval(-b);
            assert!((ha + hd2).abs() < 1e-9 && (hd + ha2).abs() < 1e-9, "b = {b}");
        }
        // Outside the loop both branches are the odd single valued curve.
        let (ha, hd) = l.eval(2.0);
        assert_eq!(ha, hd);
        assert_eq!(l.eval(-2.0).0, -ha);
    }

    #[test]
    fn reversal_curves_stack_and_unwind() {
        let l = sample_loop();
        let abc = ZirkaAbc::default();
        let mc = MasterCurve::new(&l, &abc, &MasterInit::Sequence(vec![2.0, -0.5, 0.1, -0.05]), [0.0, 1.0, 0.0], 2).unwrap();
        // 2.0 saturates (descending master), -0.5 reverses from it (depth 1),
        // 0.1 reverses again (depth 2), -0.05 a third time (depth 3).
        assert_eq!(mc.nodes[mc.head].depth, 3);
        assert_eq!(mc.nodes[mc.head].bp, -0.05);
        assert_eq!(mc.nodes[mc.head].bq, 0.1);
        // A reversal curve starts on its parent: H(Bp) is the parent's.
        let head = &mc.nodes[mc.head];
        let h_head = mc.simple_eval(&l, mc.head, head.bp);
        let h_parent = mc.simple_eval(&l, head.parent, head.bp);
        assert!((h_head - h_parent).abs() < 1e-9 * h_parent.abs().max(1.0));
        // Driving past the inner reversal points wipes their loops out: 0.3
        // lies on the first reversal curve, and reverses from it.
        let mut mc2 = mc.clone();
        mc2.drive(&l, &abc, 0.3, true).unwrap();
        assert_eq!(mc2.nodes[mc2.head].depth, 2);
        assert_eq!((mc2.nodes[mc2.head].bp, mc2.nodes[mc2.head].bq), (0.3, -0.5));
        // The cache samples the curve on [-Bmax, Bmax) of the single valued
        // curve, n / subsample points, and interpolates it.
        assert_eq!(mc2.bh[0].len(), 82 / 2);
        assert_eq!(mc2.bh[0][0], -3.0);
        let bk = mc2.bh[0][17];
        let (h, _) = mc2.eval_cached(bk).unwrap();
        assert!((h - mc2.eval_uncached(&l, bk).unwrap()).abs() < 1e-9 * h.abs().max(1.0));
        assert!(mc2.clone().drive(&l, &abc, f64::NAN, true).is_err());
    }

    #[test]
    fn abc_follows_the_paper_polynomial() {
        let abc = ZirkaAbc::default();
        let (a, b, c) = abc.get_abc(2.0, 1.0);
        let beta: f64 = 0.5;
        let poly = 7.73 + 2.76 * beta - 28.63 * beta * beta + 28.36 * beta * beta * beta;
        assert!((a - poly).abs() < 1e-12);
        assert!((b - 0.22 * 0.5).abs() < 1e-15);
        assert_eq!(c, 0.125);
    }
}
