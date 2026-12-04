//! [`WorldExchange`]: the MPI transport a partitioned run owns.

use elmer_core::Communicator;
use elmer_dist::{Exchange, MpiExchange};
use elmer_mpi::MpiComm;

/// [`Exchange`] over `MPI_COMM_WORLD` that owns its [`MpiComm`], so the
/// run's [`crate::RankContext`] can hold it. Drop it before the
/// [`elmer_mpi::MpiRuntime`].
pub struct WorldExchange(pub MpiComm);

fn trace(rank: usize, op: &str) {
    if std::env::var_os("ELMER_TRACE_COLL").is_none() {
        return;
    }
    let bt = std::backtrace::Backtrace::force_capture().to_string();
    let frames: Vec<&str> = bt
        .lines()
        .map(str::trim)
        .filter(|l| l.contains(": ") && (l.contains("elmer_") || l.contains("Elmer")) && !l.contains("transport") && !l.contains("backtrace"))
        .map(|l| l.split_once(": ").map_or(l, |(_, f)| f))
        .take(7)
        .collect();
    eprintln!("COLL r{rank} {op} | {}", frames.join(" < "));
}

impl Communicator for WorldExchange {
    fn rank(&self) -> usize {
        self.0.rank()
    }

    fn size(&self) -> usize {
        self.0.size()
    }

    fn sum_f64(&self, buf: &mut [f64]) {
        trace(self.0.rank(), "sum");
        self.0.sum_f64(buf);
    }

    fn max_f64(&self, buf: &mut [f64]) {
        trace(self.0.rank(), "max");
        self.0.max_f64(buf);
    }

    fn barrier(&self) {
        self.0.barrier();
    }
}

impl Exchange for WorldExchange {
    fn all_to_all_u64(&self, send: &[Vec<u64>]) -> Vec<Vec<u64>> {
        trace(self.0.rank(), "a2a");
        MpiExchange::new(&self.0).all_to_all_u64(send)
    }

    fn exchange_f64(&self, send: &[(usize, Vec<f64>)], recv: &mut [(usize, Vec<f64>)]) {
        trace(self.0.rank(), "xch");
        MpiExchange::new(&self.0).exchange_f64(send, recv);
    }
}
