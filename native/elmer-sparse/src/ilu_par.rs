//! Level-scheduled `CRS_LUSolve` on several threads, bit for bit the serial
//! solve.
//!
//! Row `i` of the forward sweep reads only `b[c]` for its columns `c < i`,
//! which earlier rows have finished. Grouping rows into levels (a row's
//! level is one more than the highest level among the rows it reads) gives
//! sets of rows that read nothing from each other, so the rows of one level
//! can run on any threads in any order. The backward sweep is the same with
//! columns `c > i`. Every row still computes its own sum in the serial
//! order, so each `b[i]` is the serial value whatever the thread count.
//!
//! The `nt` workers of the shared pool (`par::pool`) each run one share,
//! and meet at a barrier after each level. Runs of levels too small to
//! share are done by the first thread alone, with one barrier after the
//! run. Values pass between threads through `AtomicU64` cells (plain loads
//! and stores on x86-64); the barrier orders them.

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

/// A level with fewer rows than this is not worth a barrier per thread.
const MIN_PAR_ROWS: usize = 64;

/// The schedule of one sweep: steps run in order, a barrier after each.
#[derive(Clone, Debug, Default)]
pub(crate) struct Sweep {
    /// Rows in solve order, grouped by step.
    pub(crate) rows: Vec<u32>,
    /// Step `s` covers `rows[ptr[s]..ptr[s + 1]]`.
    pub(crate) ptr: Vec<usize>,
    /// Whether step `s` is shared among threads (one level) or run by the
    /// first thread alone (a run of small levels, in row order).
    pub(crate) shared: Vec<bool>,
}

/// Both sweeps' schedules of one factor.
#[derive(Clone, Debug, Default)]
pub(crate) struct Schedule {
    pub(crate) lower: Sweep,
    pub(crate) upper: Sweep,
}

impl Schedule {
    /// The schedule of a factor in `CRS_LUSolve`'s storage: the forward
    /// sweep reads `cols[rows[i]..diag[i]]`, the backward sweep
    /// `cols[diag[i] + 1..rows[i + 1]]`.
    pub(crate) fn new(rows: &[usize], cols: &[u32], diag: &[usize]) -> Schedule {
        let n = diag.len();
        let mut lo = vec![0u32; n];
        for i in 0..n {
            lo[i] = cols[rows[i]..diag[i]]
                .iter()
                .map(|&c| lo[c as usize] + 1)
                .max()
                .unwrap_or(0);
        }
        let mut up = vec![0u32; n];
        for i in (0..n).rev() {
            up[i] = cols[diag[i] + 1..rows[i + 1]]
                .iter()
                .map(|&c| up[c as usize] + 1)
                .max()
                .unwrap_or(0);
        }
        Schedule {
            lower: Sweep::from_levels(&lo, false),
            upper: Sweep::from_levels(&up, true),
        }
    }
}

impl Sweep {
    /// Steps from per-row levels. Within a level rows keep their order
    /// (descending for the backward sweep), and consecutive small levels
    /// merge into one serial step, which runs them level by level.
    fn from_levels(level: &[u32], backward: bool) -> Sweep {
        let nlev = level.iter().map(|&l| l as usize + 1).max().unwrap_or(0);
        let mut count = vec![0usize; nlev + 1];
        for &l in level {
            count[l as usize + 1] += 1;
        }
        for k in 0..nlev {
            count[k + 1] += count[k];
        }
        let mut by_level = vec![0u32; level.len()];
        let mut next = count.clone();
        let order: Box<dyn Iterator<Item = usize>> = if backward {
            Box::new((0..level.len()).rev())
        } else {
            Box::new(0..level.len())
        };
        for i in order {
            let l = level[i] as usize;
            by_level[next[l]] = i as u32;
            next[l] += 1;
        }
        let mut sweep = Sweep {
            rows: by_level,
            ptr: vec![0],
            shared: Vec::new(),
        };
        let mut l = 0;
        while l < nlev {
            if count[l + 1] - count[l] >= MIN_PAR_ROWS {
                sweep.ptr.push(count[l + 1]);
                sweep.shared.push(true);
                l += 1;
            } else {
                while l < nlev && count[l + 1] - count[l] < MIN_PAR_ROWS {
                    l += 1;
                }
                sweep.ptr.push(count[l]);
                sweep.shared.push(false);
            }
        }
        sweep
    }

    #[cfg(test)]
    pub(crate) fn steps(&self) -> usize {
        self.shared.len()
    }
}

/// A sense-reversing barrier that spins, then yields.
struct SpinBarrier {
    n: usize,
    waiting: AtomicUsize,
    generation: AtomicUsize,
}

impl SpinBarrier {
    fn new(n: usize) -> Self {
        SpinBarrier {
            n,
            waiting: AtomicUsize::new(0),
            generation: AtomicUsize::new(0),
        }
    }

    fn wait(&self) {
        let gen = self.generation.load(Ordering::Acquire);
        if self.waiting.fetch_add(1, Ordering::AcqRel) + 1 == self.n {
            self.waiting.store(0, Ordering::Relaxed);
            self.generation.fetch_add(1, Ordering::AcqRel);
            return;
        }
        let mut spins = 0u32;
        while self.generation.load(Ordering::Acquire) == gen {
            if spins < 1 << 12 {
                std::hint::spin_loop();
                spins += 1;
            } else {
                std::thread::yield_now();
            }
        }
    }
}

/// `start - sum(vals[j] * x[cols[j]])` in `CRS_LUSolve`'s order (as
/// `ilu::row_minus`): groups of four into four accumulators, the tail into
/// the first, combined as `((s1 + s2) + s3) + s4`.
#[inline(always)]
fn row_minus(start: f64, cols: &[u32], vals: &[f64], x: &[AtomicU64]) -> f64 {
    let get = |c: u32| f64::from_bits(x[c as usize].load(Ordering::Relaxed));
    let (mut s1, mut s2, mut s3, mut s4) = (start, 0.0, 0.0, 0.0);
    let (c4, c_tail) = cols.as_chunks::<4>();
    let (v4, v_tail) = vals.as_chunks::<4>();
    for (c, v) in c4.iter().zip(v4) {
        s1 -= v[0] * get(c[0]);
        s2 -= v[1] * get(c[1]);
        s3 -= v[2] * get(c[2]);
        s4 -= v[3] * get(c[3]);
    }
    for (&c, &v) in c_tail.iter().zip(v_tail) {
        s1 -= v * get(c);
    }
    s1 + s2 + s3 + s4
}

/// The factor arrays the sweeps read.
pub(crate) struct Factor<'a> {
    pub(crate) rows: &'a [usize],
    pub(crate) cols: &'a [u32],
    pub(crate) diag: &'a [usize],
    pub(crate) vals: &'a [f64],
}

impl Factor<'_> {
    fn lower_row(&self, i: usize, x: &[AtomicU64]) {
        let (lo, hi) = (self.rows[i], self.diag[i]);
        let s = row_minus(
            f64::from_bits(x[i].load(Ordering::Relaxed)),
            &self.cols[lo..hi],
            &self.vals[lo..hi],
            x,
        );
        x[i].store(s.to_bits(), Ordering::Relaxed);
    }

    fn upper_row(&self, i: usize, x: &[AtomicU64]) {
        let (lo, hi) = (self.diag[i] + 1, self.rows[i + 1]);
        let s = row_minus(
            f64::from_bits(x[i].load(Ordering::Relaxed)),
            &self.cols[lo..hi],
            &self.vals[lo..hi],
            x,
        );
        x[i].store((self.vals[self.diag[i]] * s).to_bits(), Ordering::Relaxed);
    }
}

/// `b <- (LU)^-1 b` on the `nt` workers of [`crate::par::pool`] by `sched`.
/// `false`, with `b` untouched, when there is no such pool.
pub(crate) fn lu_solve(f: &Factor<'_>, sched: &Schedule, b: &mut [f64], nt: usize) -> bool {
    let Some(pool) = crate::par::pool(nt) else {
        return false;
    };
    let n = f.diag.len();
    let x: Vec<AtomicU64> = b[..n].iter().map(|v| AtomicU64::new(v.to_bits())).collect();
    let barrier = SpinBarrier::new(nt);
    let work = |t: usize| {
        for (sweep, upper) in [(&sched.lower, false), (&sched.upper, true)] {
            for s in 0..sweep.shared.len() {
                let step = &sweep.rows[sweep.ptr[s]..sweep.ptr[s + 1]];
                let mine = if sweep.shared[s] {
                    let per = step.len().div_ceil(nt);
                    &step[(t * per).min(step.len())..((t + 1) * per).min(step.len())]
                } else if t == 0 {
                    step
                } else {
                    &[]
                };
                for &i in mine {
                    if upper {
                        f.upper_row(i as usize, &x);
                    } else {
                        f.lower_row(i as usize, &x);
                    }
                }
                barrier.wait();
            }
        }
    };
    // One `work(t)` on each of the pool's `nt` workers: each worker runs
    // only its own, so all `nt` reach every barrier.
    pool.broadcast(|ctx| work(ctx.index()));
    for (bi, xi) in b[..n].iter_mut().zip(&x) {
        *bi = f64::from_bits(xi.load(Ordering::Relaxed));
    }
    true
}
