//! Row-parallel loops for the CRS kernels.
//!
//! A row's sum never crosses threads: each thread computes whole rows in
//! the serial order, so a parallel `y = A x` is bit for bit the serial one
//! at any thread count (report 4.5: threaded SpMV is free, numerics are
//! not). The thread count follows `OMP_NUM_THREADS`, the variable
//! ElmerSolver's OpenMP build reads; unset or invalid means one thread.
//!
//! Threads come from a rayon pool of exactly that many workers, built once
//! and kept, so a call costs a wake-up rather than thread starts. Work is
//! never split by rayon's stealing: the caller fixes the ranges, and every
//! value a range computes depends only on its rows.

use std::sync::{Arc, Mutex, OnceLock};

/// Below this many stored entries a product stays on the calling thread:
/// starting threads would cost more than the rows they share.
pub const PAR_MIN_NNZ: usize = 1 << 16;

/// Worker threads for the row-parallel kernels, read once per process.
pub fn threads() -> usize {
    static T: OnceLock<usize> = OnceLock::new();
    *T.get_or_init(|| parse_threads(std::env::var("OMP_NUM_THREADS").ok().as_deref()))
}

/// `OMP_NUM_THREADS` as a count: its first entry (OpenMP's list form names
/// the outermost level first), at least one.
pub fn parse_threads(v: Option<&str>) -> usize {
    v.and_then(|s| s.split(',').next()?.trim().parse::<usize>().ok())
        .unwrap_or(1)
        .max(1)
}

/// Runs `f(first_row, rows_of_y)` over `y[..nrows]` split into at most
/// `nt` contiguous row ranges of about equal stored entries (`row_ptr` is
/// the CRS row pointer), on the pool of `nt` workers ([`pool`]). The ranges
/// depend only on `row_ptr` and `nt`, never on which worker runs them.
/// Returns each range's result in row order.
pub fn for_row_ranges<T, R, F>(row_ptr: &[usize], y: &mut [T], nt: usize, f: F) -> Vec<R>
where
    T: Send,
    R: Send,
    F: Fn(usize, &mut [T]) -> R + Sync,
{
    let nrows = row_ptr.len() - 1;
    let nnz = row_ptr[nrows] - row_ptr[0];
    let nt = nt.clamp(1, nrows.max(1));
    // Range k ends at the first row whose start passes k/nt of the entries.
    let mut bounds = vec![0usize];
    for k in 1..nt {
        let target = row_ptr[0] + nnz * k / nt;
        let r = row_ptr[..=nrows]
            .partition_point(|&p| p < target)
            .min(nrows);
        bounds.push(r.max(*bounds.last().unwrap()));
    }
    bounds.push(nrows);
    let mut chunks = Vec::with_capacity(nt);
    let mut rest = &mut y[..nrows];
    for w in bounds.windows(2) {
        let (head, tail) = rest.split_at_mut(w[1] - w[0]);
        chunks.push((w[0], head));
        rest = tail;
    }
    match pool(nt) {
        Some(p) => {
            use rayon::prelude::*;
            p.install(|| chunks.into_par_iter().map(|(r, c)| f(r, c)).collect())
        }
        None => chunks.into_iter().map(|(r, c)| f(r, c)).collect(),
    }
}

/// The pool of `nt` workers, built on first use and kept. `None` for one
/// thread, or when the pool cannot be built: the caller then runs on its
/// own thread, with the same results.
pub fn pool(nt: usize) -> Option<Arc<rayon::ThreadPool>> {
    static POOLS: Mutex<Vec<(usize, Arc<rayon::ThreadPool>)>> = Mutex::new(Vec::new());
    if nt <= 1 {
        return None;
    }
    let mut pools = POOLS.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, p)) = pools.iter().find(|(n, _)| *n == nt) {
        return Some(p.clone());
    }
    let p = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(nt)
            .thread_name(|i| format!("elmer-sparse-{i}"))
            .build()
            .ok()?,
    );
    pools.push((nt, p.clone()));
    Some(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thread_count_from_the_environment_value() {
        assert_eq!(parse_threads(None), 1);
        assert_eq!(parse_threads(Some("8")), 8);
        assert_eq!(parse_threads(Some("4,2")), 4);
        assert_eq!(parse_threads(Some("0")), 1);
        assert_eq!(parse_threads(Some("x")), 1);
    }

    #[test]
    fn ranges_cover_every_row_once_in_order() {
        let row_ptr: Vec<usize> = (0..=10).map(|i| i * i).collect();
        for nt in 1..14 {
            let mut y = vec![0usize; 10];
            let firsts = for_row_ranges(&row_ptr, &mut y, nt, |r0, c| {
                for (k, v) in c.iter_mut().enumerate() {
                    *v = r0 + k + 1;
                }
                r0
            });
            assert_eq!(y, (1..=10).collect::<Vec<_>>(), "nt {nt}");
            assert!(firsts.windows(2).all(|w| w[0] <= w[1]));
        }
    }
}
