//! Process communicator: distributed-ready (strategy report 3.5), serial now.

pub trait Communicator: Send + Sync {
    fn rank(&self) -> usize;
    fn size(&self) -> usize;
    /// In-place element-wise sum across ranks.
    fn sum_f64(&self, buf: &mut [f64]);
    /// In-place element-wise max across ranks.
    fn max_f64(&self, buf: &mut [f64]);
    fn barrier(&self);
    /// The parallel job of a `Single Mesh` run, whose ranks each solve
    /// their own copy of the whole mesh: `ParEnv` of the run, while the
    /// simulation itself stays serial (`Mesh % SingleMesh`). `None` in any
    /// other run.
    fn single_mesh_job(&self) -> Option<&dyn Communicator> {
        None
    }
}

/// One rank: reductions are the identity.
#[derive(Copy, Clone, Debug, Default)]
pub struct SerialComm;

impl Communicator for SerialComm {
    fn rank(&self) -> usize {
        0
    }
    fn size(&self) -> usize {
        1
    }
    fn sum_f64(&self, _buf: &mut [f64]) {}
    fn max_f64(&self, _buf: &mut [f64]) {}
    fn barrier(&self) {}
}

/// Every rank's `mine`, in rank order (`MPI_ALLGATHERV`), carried exactly by
/// two maxima over buffers that hold `-inf` outside each rank's own block.
/// Collective. `None`, on the ranks that hold one, for a NaN, which a
/// maximum would not carry.
pub fn all_gather_f64(comm: &dyn Communicator, mine: &[f64]) -> Option<Vec<Vec<f64>>> {
    let (me, np) = (comm.rank(), comm.size());
    let mut lens = vec![f64::NEG_INFINITY; np];
    lens[me] = mine.len() as f64;
    comm.max_f64(&mut lens);
    let lens: Vec<usize> = lens.iter().map(|&l| l as usize).collect();
    let mut off = vec![0usize; np + 1];
    for p in 0..np {
        off[p + 1] = off[p] + lens[p];
    }
    let mut buf = vec![f64::NEG_INFINITY; off[np]];
    buf[off[me]..off[me + 1]].copy_from_slice(mine);
    comm.max_f64(&mut buf);
    if mine.iter().any(|v| v.is_nan()) {
        return None;
    }
    Some((0..np).map(|p| buf[off[p]..off[p + 1]].to_vec()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_rank_gathers_its_own_values_bit_for_bit() {
        let x = [1.5, -0.0, f64::NEG_INFINITY, 2f64.powi(52) + 1.0];
        let g = all_gather_f64(&SerialComm, &x).unwrap();
        assert_eq!(g.len(), 1);
        assert_eq!(g[0].iter().map(|v| v.to_bits()).collect::<Vec<_>>(), x.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
        assert!(all_gather_f64(&SerialComm, &[f64::NAN]).is_none());
        assert_eq!(all_gather_f64(&SerialComm, &[]).unwrap(), vec![Vec::<f64>::new()]);
    }
}
