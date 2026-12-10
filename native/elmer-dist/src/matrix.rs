//! Elmer's split parallel matrix (`SplitMatrix`, SParIterSolver.F90:143) and
//! its matvec (`SParMatrixVectorVals`, SParIterSolver.F90:2763).
//!
//! Each rank starts from its local assembled matrix: rows and columns are its
//! local dofs, and rows of shared dofs hold only this rank's contributions.
//! The global operator is the sum of the local ones. Every entry `(i, j)` moves
//! to the rank that owns column `j`, because that rank holds `x_j`:
//!
//! * row and column owned here: the `InsideMatrix` (owned positions on both
//!   axes), with contributions from all ranks added up;
//! * row owned by rank `r`, column owned here: the interface block for `r`.
//!
//! The matvec is then `y = Inside x` plus, from each neighbour, the partial row
//! sums its interface block computed against its own `x`. No ghost values of
//! `x` are needed and the Krylov vectors hold owned dofs only.
//!
//! The partial sums round as Elmer's do. An interface row is evaluated once
//! per `IfMatrix` group it appears in: group `r` holds this rank's own entries
//! of rows owned by `r` plus what `r` sent, group `s` what a third rank `s`
//! sent. Groups go out in ascending rank order and the owner adds each partial
//! in arrival order (`SParMatVecCommSetup`, `Recv_LocIf_Wait`). Within a row
//! the columns are in global id order when the group has both own and
//! received entries, which `CombineCRSMatIndices` sorts, and in the order they
//! came otherwise.

use std::collections::HashMap;

use elmer_core::{CsrMatrix, LinearOperator, NO_DOF};
use elmer_sparse::from_triplets;

use crate::exchange::Exchange;
use crate::layout::DofLayout;
use crate::{agree, DistError};

/// Interface rows this rank evaluates for the row owner `rank`: CSR over
/// owned columns, rows in the order the owner expects them (by group, then
/// global id; a row may appear once per group).
#[derive(Clone, Debug)]
struct IfBlock {
    rank: usize,
    row_ptr: Vec<usize>,
    cols: Vec<u32>,
    vals: Vec<f64>,
}

/// One rank's part of a distributed matrix. See the module docs.
#[derive(Clone, Debug)]
pub struct DistCsr {
    inside: CsrMatrix<f64>,
    /// `InsideMatrix % ndeg` for the local product: 0 for the default loop.
    ndeg: usize,
    send_if: Vec<IfBlock>,
    /// `(rank, owned positions)`: where the partial sums from `rank` land.
    recv_if: Vec<(usize, Vec<u32>)>,
}

impl DistCsr {
    /// Collective. `local` is this rank's assembled matrix over the dofs of
    /// `layout` (square, `layout.n_local()` rows).
    pub fn from_local(
        comm: &dyn Exchange,
        layout: &DofLayout,
        local: &CsrMatrix<f64>,
    ) -> Result<Self, DistError> {
        let (me, size) = (comm.rank(), comm.size());
        let n = layout.n_local();
        agree(
            comm,
            if local.nrows == n && local.ncols == n && local.row_ptr.len() == n + 1 {
                Ok(())
            } else {
                Err(format!(
                    "local matrix {}x{} for {n} local dofs",
                    local.nrows, local.ncols
                ))
            },
        )?;
        let (gid, owner, pos) = (layout.gids(), layout.owners(), layout.owned_pos());

        let mut inside: Vec<(usize, u32, f64)> = Vec::new();
        // Interface entries kept here: (row owner, group, row gid, owned
        // column, value). The group is Elmer's `IfMatrix` index: the row
        // owner for this rank's own entries, the sending rank otherwise.
        let mut iface: Vec<(usize, usize, u64, u32, f64)> = Vec::new();
        // To column owners: row gid, row owner, column gid, value bits.
        let mut out: Vec<Vec<u64>> = vec![Vec::new(); size];
        for i in 0..n {
            for k in local.row_ptr[i]..local.row_ptr[i + 1] {
                let j = local.col_idx[k] as usize;
                let v = local.values[k];
                match (owner[i] == me, owner[j] == me) {
                    (true, true) => inside.push((pos[i] as usize, pos[j], v)),
                    (false, true) => iface.push((owner[i], owner[i], gid[i], pos[j], v)),
                    (_, false) => {
                        out[owner[j]].extend([gid[i], owner[i] as u64, gid[j], v.to_bits()])
                    }
                }
            }
        }
        let got = comm.all_to_all_u64(&out);
        // Groups with entries of this rank's own rows / sent by that rank.
        let mut has_own = vec![false; size];
        for e in &iface {
            has_own[e.1] = true;
        }
        let has_recv: Vec<bool> = got.iter().map(|b| !b.is_empty()).collect();

        let owned_by_gid: HashMap<u64, u32> = layout
            .owned()
            .iter()
            .map(|&l| (gid[l as usize], pos[l as usize]))
            .collect();
        let mut bad = None;
        for (src, buf) in got.iter().enumerate() {
            for e in buf.as_chunks::<4>().0 {
                let (gi, ro, gj, v) = (e[0], e[1] as usize, e[2], f64::from_bits(e[3]));
                let Some(&pj) = owned_by_gid.get(&gj) else {
                    bad.get_or_insert(format!("rank {src} sent column {gj}, not owned here"));
                    continue;
                };
                if ro == me {
                    match owned_by_gid.get(&gi) {
                        Some(&pi) => inside.push((pi as usize, pj, v)),
                        None => {
                            bad.get_or_insert(format!("rank {src} sent row {gi}, not owned here"));
                        }
                    }
                } else if ro < size {
                    iface.push((ro, src, gi, pj, v));
                } else {
                    bad.get_or_insert(format!("rank {src} sent row owner {ro}"));
                }
            }
        }
        agree(comm, bad.map_or(Ok(()), Err))?;

        let n_own = layout.n_owned();
        // Duplicates add up in arrival order: local entries, then by source
        // rank. Explicit zero diagonal slots for the preconditioners.
        inside.extend((0..n_own).map(|i| (i, i as u32, 0.0)));
        let inside = from_triplets(n_own, n_own, inside);

        // Interface blocks per row owner: rows by group, then global id.
        let mut by_rank: Vec<Vec<(usize, u64, u32, f64)>> = vec![Vec::new(); size];
        for (ro, g, gi, pj, v) in iface {
            by_rank[ro].push((g, gi, pj, v));
        }
        let owned_gid: Vec<u64> = layout.owned().iter().map(|&l| gid[l as usize]).collect();
        let mut send_if = Vec::new();
        let mut row_gids: Vec<Vec<u64>> = vec![Vec::new(); size];
        for (r, mut ents) in by_rank.into_iter().enumerate() {
            if ents.is_empty() {
                continue;
            }
            // Stable: within a row, columns stay in the order they came
            // (local CSR order, then each sender's CSR order) unless the
            // group merges both kinds, which CombineCRSMatIndices sorts.
            ents.sort_by_key(|&(g, gi, c, _)| {
                let merged = has_own[g] && has_recv[g];
                (g, gi, if merged { owned_gid[c as usize] } else { 0 })
            });
            let mut rows: Vec<u64> = Vec::new();
            let mut row_ptr = vec![0usize];
            let mut cols: Vec<u32> = Vec::new();
            let mut vals: Vec<f64> = Vec::new();
            let mut prev: Option<(usize, u64, u32)> = None;
            for &(g, gi, c, v) in &ents {
                if prev == Some((g, gi, c)) {
                    *vals.last_mut().unwrap() += v;
                    continue;
                }
                if prev.map(|p| (p.0, p.1)) != Some((g, gi)) {
                    if prev.is_some() {
                        row_ptr.push(cols.len());
                    }
                    rows.push(gi);
                }
                cols.push(c);
                vals.push(v);
                prev = Some((g, gi, c));
            }
            row_ptr.push(cols.len());
            send_if.push(IfBlock {
                rank: r,
                row_ptr,
                cols,
                vals,
            });
            row_gids[r] = rows;
        }

        // Row owners learn which of their rows each neighbour will send.
        let rows_in = comm.all_to_all_u64(&row_gids);
        let mut recv_if = Vec::new();
        let mut bad = None;
        for (src, gids) in rows_in.iter().enumerate() {
            if gids.is_empty() {
                continue;
            }
            let p: Vec<u32> = gids
                .iter()
                .map(|g| {
                    owned_by_gid.get(g).copied().unwrap_or_else(|| {
                        bad.get_or_insert(format!("rank {src} computes row {g}, not owned here"));
                        NO_DOF
                    })
                })
                .collect();
            recv_if.push((src, p));
        }
        agree(comm, bad.map_or(Ok(()), Err))?;
        Ok(DistCsr {
            inside,
            ndeg: 0,
            send_if,
            recv_if,
        })
    }

    /// `InsideMatrix % Ndeg = SourceMatrix % Ndeg` (`SplitMatrix`,
    /// SParIterSolver.F90:857; `SolveLinearSystem` sets it again,
    /// SolveCore.F90:1630): the inside product
    /// (`CRS_MatrixVectorMultiply`) then steps through each row a block of
    /// `ndeg` at a time, one accumulator per block column. A matrix whose
    /// inside rows are not whole blocks of consecutive columns keeps the
    /// default loop, as [`elmer_sparse::spmv_blocked`] requires.
    pub fn with_ndeg(mut self, ndeg: usize) -> Self {
        let width = match ndeg {
            5 | 10 => 5,
            4 | 8 => 4,
            3 | 6 => 3,
            2 => 2,
            _ => 0,
        };
        let a = &self.inside;
        let whole = width > 0
            && (0..a.nrows).all(|i| {
                let (lo, hi) = (a.row_ptr[i], a.row_ptr[i + 1]);
                (hi - lo) % ndeg == 0
                    && (lo..hi).step_by(width).all(|j| {
                        let c = a.col_idx[j];
                        (1..width).all(|k| a.col_idx[j + k] == c + k as u32)
                    })
            });
        self.ndeg = if whole { ndeg } else { 0 };
        self
    }

    /// Owned rows by owned columns, with every contribution added up and a
    /// stored diagonal in each row. The block the preconditioner factors.
    pub fn inside(&self) -> &CsrMatrix<f64> {
        &self.inside
    }

    pub fn n_owned(&self) -> usize {
        self.inside.nrows
    }

    /// The interface blocks, in the order [`matvec`](Self::matvec) sends
    /// them: `(row owner, row_ptr, owned columns, values)`, the rows in the
    /// order the owner adds them up.
    pub fn interface_blocks(&self) -> impl Iterator<Item = (usize, &[usize], &[u32], &[f64])> + '_ {
        self.send_if.iter().map(|b| (b.rank, &b.row_ptr[..], &b.cols[..], &b.vals[..]))
    }

    /// `(rank, owned positions)`: where each neighbour's partial sums land,
    /// in the order [`matvec`](Self::matvec) receives and adds them.
    pub fn interface_positions(&self) -> &[(usize, Vec<u32>)] {
        &self.recv_if
    }

    /// Ranks this one sends interface partial sums to and receives them from.
    pub fn neighbours(&self) -> (Vec<usize>, Vec<usize>) {
        (
            self.send_if.iter().map(|b| b.rank).collect(),
            self.recv_if.iter().map(|(r, _)| *r).collect(),
        )
    }

    /// `y = A x` on owned vectors. Collective.
    pub fn matvec(&self, comm: &dyn Exchange, x: &[f64], y: &mut [f64]) {
        let send: Vec<(usize, Vec<f64>)> = self
            .send_if
            .iter()
            .map(|b| {
                let part = (0..b.row_ptr.len() - 1)
                    .map(|j| {
                        (b.row_ptr[j]..b.row_ptr[j + 1])
                            .fold(0.0, |s, k| s + b.vals[k] * x[b.cols[k] as usize])
                    })
                    .collect();
                (b.rank, part)
            })
            .collect();
        let mut recv: Vec<(usize, Vec<f64>)> = self
            .recv_if
            .iter()
            .map(|(r, p)| (*r, vec![0.0; p.len()]))
            .collect();
        // The local product defines y; partial sums from neighbours add to it.
        if self.ndeg > 1 {
            elmer_sparse::spmv_blocked(&self.inside, self.ndeg, x, y)
                .expect("whole blocks were checked in with_ndeg");
        } else {
            elmer_sparse::spmv(&self.inside, x, y);
        }
        comm.exchange_f64(&send, &mut recv);
        for ((_, pos), (_, vals)) in self.recv_if.iter().zip(&recv) {
            for (&p, &v) in pos.iter().zip(vals) {
                y[p as usize] += v;
            }
        }
    }

    /// `y = |A| x` on owned vectors (`SParABSMatrixVectorVals`,
    /// SParIterSolver.F90:2895-3009): the same split as
    /// [`matvec`](Self::matvec), each stored value taken absolute, the
    /// inside rows summed left to right. Collective.
    pub fn abs_matvec(&self, comm: &dyn Exchange, x: &[f64], y: &mut [f64]) {
        let send: Vec<(usize, Vec<f64>)> = self
            .send_if
            .iter()
            .map(|b| {
                let part = (0..b.row_ptr.len() - 1)
                    .map(|j| {
                        (b.row_ptr[j]..b.row_ptr[j + 1])
                            .fold(0.0, |s, k| s + b.vals[k].abs() * x[b.cols[k] as usize])
                    })
                    .collect();
                (b.rank, part)
            })
            .collect();
        let mut recv: Vec<(usize, Vec<f64>)> = self
            .recv_if
            .iter()
            .map(|(r, p)| (*r, vec![0.0; p.len()]))
            .collect();
        let a = &self.inside;
        for (i, yi) in y.iter_mut().enumerate().take(a.nrows) {
            *yi = (a.row_ptr[i]..a.row_ptr[i + 1])
                .fold(0.0, |s, k| s + a.values[k].abs() * x[a.col_idx[k] as usize]);
        }
        comm.exchange_f64(&send, &mut recv);
        for ((_, pos), (_, vals)) in self.recv_if.iter().zip(&recv) {
            for (&p, &v) in pos.iter().zip(vals) {
                y[p as usize] += v;
            }
        }
    }

    /// The matrix as a [`LinearOperator`] on owned vectors, for HUTI.
    pub fn operator<'a>(&'a self, comm: &'a dyn Exchange) -> DistOperator<'a> {
        DistOperator { a: self, comm }
    }
}

/// [`DistCsr`] bound to its communicator. `apply` is collective, so every
/// rank must call it the same number of times, which the HUTI methods do.
pub struct DistOperator<'a> {
    a: &'a DistCsr,
    comm: &'a dyn Exchange,
}

impl LinearOperator<f64> for DistOperator<'_> {
    fn nrows(&self) -> usize {
        self.a.n_owned()
    }

    fn ncols(&self) -> usize {
        self.a.n_owned()
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        self.a.matvec(self.comm, x, y);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exchange::ThreadComm;

    /// One rank, one row of two 2-dof blocks: `[1e16, 1, -1e16, 1] x` with
    /// `x = 1`. The default loop (four accumulators) gives
    /// `((1e16 + 1) - 1e16) + 1 = 1`; the `ndeg = 2` loop sums the block
    /// columns apart, `(1e16 - 1e16) + (1 + 1) = 2`.
    #[test]
    fn ndeg_two_sums_the_block_columns_apart() {
        let out = ThreadComm::run(1, |c| {
            let layout = DofLayout::new(c, vec![0, 1, 2, 3], vec![0; 4]).expect("layout");
            let mut t: Vec<(usize, u32, f64)> = vec![(0, 0, 1e16), (0, 1, 1.0), (0, 2, -1e16), (0, 3, 1.0)];
            t.extend((1..4).map(|i| (i, i as u32, 1.0)));
            t.push((1, 0, 0.0));
            t.push((2, 3, 0.0));
            t.push((3, 2, 0.0));
            let a = from_triplets(4, 4, t);
            let m = DistCsr::from_local(c, &layout, &a).expect("split");
            let x = [1.0; 4];
            let mut y0 = [0.0; 4];
            m.matvec(c, &x, &mut y0);
            let mut y2 = [0.0; 4];
            m.clone().with_ndeg(2).matvec(c, &x, &mut y2);
            (y0[0], y2[0])
        });
        assert_eq!(out[0], (1.0, 2.0));
    }

    /// Two ranks, each holding half of a shared 2x2 block: `|A| x` takes the
    /// absolute value of the summed entries, not of each rank's part.
    #[test]
    fn abs_matvec_of_summed_entries() {
        let out = ThreadComm::run(2, |c| {
            // Global dofs 0 (owned by rank 0) and 1 (owned by rank 1), both
            // local to both ranks; each rank adds half of [[2, -4], [-6, 8]].
            let layout = DofLayout::new(c, vec![0, 1], vec![0, 1]).expect("layout");
            let a = from_triplets(2, 2, vec![(0, 0, 1.0), (0, 1, -2.0), (1, 0, -3.0), (1, 1, 4.0)]);
            let m = DistCsr::from_local(c, &layout, &a).expect("split");
            let x = [1.0];
            let (mut y, mut z) = ([0.0], [0.0]);
            m.abs_matvec(c, &x, &mut y);
            m.matvec(c, &x, &mut z);
            (y[0], z[0])
        });
        assert_eq!(out[0], (6.0, -2.0));
        assert_eq!(out[1], (14.0, 2.0));
    }

    #[test]
    fn ndeg_without_whole_blocks_keeps_the_default_loop() {
        let out = ThreadComm::run(1, |c| {
            let layout = DofLayout::new(c, vec![0, 1, 2], vec![0; 3]).expect("layout");
            let a = from_triplets(3, 3, vec![(0, 0, 1e16), (0, 1, 1.0), (0, 2, -1e16), (1, 1, 1.0), (2, 2, 1.0)]);
            DistCsr::from_local(c, &layout, &a).expect("split").with_ndeg(2).ndeg
        });
        assert_eq!(out[0], 0);
    }
}
