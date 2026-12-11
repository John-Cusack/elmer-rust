//! The rank's parallel state for the duration of one run.
//!
//! `elmer-solver` reaches the linear solvers through plain function
//! factories and hands assembly backends only a matrix, so the transport,
//! the node ownership and the dof layout of every matrix it created live
//! here, one per thread (one per rank). [`RankContext::install`] sets it,
//! the returned guard clears it.

use std::cell::RefCell;
use std::rc::Rc;

use elmer_core::{CsrMatrix, NO_DOF};
use elmer_dist::{DistError, DofLayout, Exchange};

/// A matrix `elmer-solver` created, and the dofs behind its rows.
struct Registered {
    row_ptr: Vec<usize>,
    col_idx: Vec<u32>,
    /// Global dof id and owner of every row.
    gid: Vec<u64>,
    owner: Vec<usize>,
    layout: Option<Rc<DofLayout>>,
    /// Dofs per slot of the matrix's variable (`A % ndeg` of `CRS_CreateMatrix`).
    dofs: usize,
    /// The rows of the last Dirichlet conditions applied to it, after
    /// `CommunicateDirichletBCs` (every holder's constrained copies).
    dirichlet: Vec<u32>,
    /// The conditions of its last `Total Feti` assembly: row and value.
    feti: Vec<(u32, f64)>,
    /// The preconditioner of its last distributed solve (the split inside
    /// matrix's `ILUValues`), for `No Precondition Recompute`.
    kept: elmer_dist::KeptPrecond,
    /// Its iterative solves so far (the inside matrix's `SolveCount`).
    solves: usize,
    /// Rows on mesh nodes shared with another partition (`COUNT( Matrix %
    /// ParallelInfo % GInterface )` of a nodal matrix); `None` for rows
    /// given by [`RankContext::register_rows`].
    interface: Option<usize>,
    /// `Matrix % ParallelInfo % GInterface` of every row, where known: a
    /// nodal row's node's, or what [`RankContext::set_ginterface`] gave.
    ginterface: Option<Vec<bool>>,
}

/// Transport and ownership of one rank.
pub struct RankContext {
    pub ex: Box<dyn Exchange>,
    node_gid: Vec<u64>,
    node_owner: Vec<usize>,
    /// Mesh nodes held by more than one partition (`GInterface`).
    node_shared: Vec<bool>,
    /// `Mesh % PeriodicPerm` of the nodes: the node each one maps to,
    /// [`NO_DOF`] (or past the end) where none.
    conformed: RefCell<Vec<u32>>,
    matrices: RefCell<Vec<Registered>>,
    /// The mesh nodes as dofs, built on first use.
    nodes: RefCell<Option<Rc<DofLayout>>>,
}

thread_local! {
    static CONTEXT: RefCell<Option<Rc<RankContext>>> = const { RefCell::new(None) };
}

/// Clears the thread's [`RankContext`] when dropped.
pub struct ContextGuard(());

impl Drop for ContextGuard {
    fn drop(&mut self) {
        CONTEXT.with(|c| c.borrow_mut().take());
    }
}

impl RankContext {
    /// Makes this the thread's context until the guard drops. `node_gid`,
    /// `node_owner` and `node_shared` (held by more than one partition)
    /// describe the local mesh nodes.
    pub fn install(ex: Box<dyn Exchange>, node_gid: Vec<u64>, node_owner: Vec<usize>, node_shared: Vec<bool>) -> (Rc<Self>, ContextGuard) {
        let ctx = Rc::new(RankContext { ex, node_gid, node_owner, node_shared, conformed: RefCell::new(Vec::new()), matrices: RefCell::new(Vec::new()), nodes: RefCell::new(None) });
        CONTEXT.with(|c| *c.borrow_mut() = Some(Rc::clone(&ctx)));
        (ctx, ContextGuard(()))
    }

    /// The thread's context, if a parallel run is in progress.
    pub fn current() -> Option<Rc<Self>> {
        CONTEXT.with(|c| c.borrow().clone())
    }

    /// The conforming map's node partners (`ConformingMap::partner`), for
    /// the matrices registered from now on.
    pub fn set_conformed(&self, partner: &[u32]) {
        *self.conformed.borrow_mut() = partner.to_vec();
    }

    /// Records a matrix created for `perm` (node -> slot, [`NO_DOF`] when
    /// absent) with `dofs` dofs per slot. Global dof `dofs * (gid - 1) + k`
    /// is Elmer's nodal `GlobalDOFs`; the node's owner owns its dofs.
    ///
    /// Nodes share a slot under `Apply Conforming BCs`. `Matrix % Perm`
    /// leaves the mapped ones out (ParallelUtils.F90:154-160), so the row is
    /// that of the node they map to ([`RankContext::set_conformed`]).
    pub fn register(&self, perm: &[u32], dofs: usize, a: &CsrMatrix<f64>) {
        let conformed = self.conformed.borrow();
        // A solver that conforms gives the mapped node the other's slot; in
        // any other one the node has a slot of its own and keeps its row.
        let shares = |node: usize, slot: u32| {
            conformed.get(node).is_some_and(|&p| p != NO_DOF && perm.get(p as usize) == Some(&slot))
        };
        let mut gid = vec![0u64; a.nrows];
        let mut owner = vec![0usize; a.nrows];
        let mut interface = 0;
        let mut ginterface = vec![false; a.nrows];
        let d = dofs as u64;
        for (node, &slot) in perm.iter().enumerate().take(self.node_gid.len()) {
            if slot == NO_DOF || shares(node, slot) {
                continue;
            }
            for k in 0..dofs {
                let row = slot as usize * dofs + k;
                if row < a.nrows {
                    gid[row] = d * (self.node_gid[node] - 1) + k as u64;
                    owner[row] = self.node_owner[node];
                    // MatrixParallelInfoDefault: a nodal row's GInterface
                    // is its node's (ParallelUtils.F90:561).
                    let shared = self.node_shared.get(node).copied().unwrap_or(false);
                    interface += usize::from(shared);
                    ginterface[row] = shared;
                }
            }
        }
        let mut m = self.matrices.borrow_mut();
        m.retain(|r| r.row_ptr != a.row_ptr || r.col_idx != a.col_idx);
        m.push(Registered {
            row_ptr: a.row_ptr.clone(),
            col_idx: a.col_idx.clone(),
            gid,
            owner,
            layout: None,
            dofs,
            dirichlet: Vec::new(),
            feti: Vec::new(),
            kept: None,
            solves: 0,
            interface: Some(interface),
            ginterface: Some(ginterface),
        });
    }

    /// Whether a matrix of `a`'s pattern is registered. Local.
    pub fn is_registered(&self, a: &CsrMatrix<f64>) -> bool {
        self.matrices.borrow().iter().any(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx)
    }

    /// Records a matrix whose rows have the global dof ids `gid` and owners
    /// `owner` given directly (a DG solver's, [`MatrixParallelInfoDG`]).
    pub fn register_rows(&self, gid: Vec<u64>, owner: Vec<usize>, a: &CsrMatrix<f64>) {
        self.push_rows(gid, owner, a, None);
    }

    /// [`register_rows`](Self::register_rows) of a collection matrix whose
    /// last `n_global` rows are held by every rank (the circuit rows):
    /// SetupExtraDOFs sets `GInterface` for them whatever the mesh shares
    /// (ParallelUtils.F90:769-771), so they count in
    /// [`nothing_shared`](Self::nothing_shared).
    pub fn register_global_rows(&self, gid: Vec<u64>, owner: Vec<usize>, a: &CsrMatrix<f64>, n_global: usize) {
        let shared = self.node_shared.iter().filter(|&&s| s).count();
        self.push_rows(gid, owner, a, Some(shared + n_global));
    }

    fn push_rows(&self, gid: Vec<u64>, owner: Vec<usize>, a: &CsrMatrix<f64>, interface: Option<usize>) {
        let mut m = self.matrices.borrow_mut();
        // The dofs the matrix was created with stay.
        let dofs = m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map_or(1, |r| r.dofs);
        m.retain(|r| r.row_ptr != a.row_ptr || r.col_idx != a.col_idx);
        m.push(Registered { row_ptr: a.row_ptr.clone(), col_idx: a.col_idx.clone(), gid, owner, layout: None, dofs, dirichlet: Vec::new(), feti: Vec::new(), kept: None, solves: 0, interface, ginterface: None });
    }

    /// Records `GInterface` of every row of a registered matrix (an edge
    /// element matrix's, from its nodes', edges' and faces' interface flags).
    pub fn set_ginterface(&self, a: &CsrMatrix<f64>, ginterface: Vec<bool>) {
        let mut m = self.matrices.borrow_mut();
        if let Some(r) = m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx) {
            r.ginterface = Some(ginterface);
        }
    }

    /// `GInterface` of every row of a registered matrix, when known.
    pub fn ginterface_of(&self, a: &CsrMatrix<f64>) -> Option<Vec<bool>> {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).and_then(|r| r.ginterface.clone())
    }

    /// Every holder's value of each shared mesh node summed into each copy,
    /// own value first, then the other holders' in ascending rank order.
    /// Collective (and again on first use, to build the node layout).
    pub fn sum_shared_nodes(&self, v: &mut [f64]) -> Result<(), DistError> {
        self.node_layout()?.sum_shared(&*self.ex, v);
        Ok(())
    }

    /// Every copy of each shared mesh node gets `pick` of all holders'
    /// values (min or max: the order does not matter). Collective.
    pub fn pick_shared_nodes(&self, v: &mut [f64], pick: fn(f64, f64) -> f64) -> Result<(), DistError> {
        self.node_layout()?.reduce_shared(&*self.ex, v, |h, _| h.iter().map(|&(_, x)| x).reduce(pick).expect("a holder"));
        Ok(())
    }

    /// The mesh nodes as dofs. Collective on first use.
    fn node_layout(&self) -> Result<Rc<DofLayout>, DistError> {
        let built = self.nodes.borrow().clone();
        let layout = match built {
            Some(l) => l,
            None => {
                let l = Rc::new(DofLayout::new(&*self.ex, self.node_gid.clone(), self.node_owner.clone())?);
                *self.nodes.borrow_mut() = Some(Rc::clone(&l));
                l
            }
        };
        Ok(layout)
    }

    /// The global dof ids, owners and Dirichlet rows a registered matrix's
    /// rows have (`None` when `a` is not registered).
    pub fn rows_of(&self, a: &CsrMatrix<f64>) -> Option<(Vec<u64>, Vec<usize>, Vec<u32>)> {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map(|r| (r.gid.clone(), r.owner.clone(), r.dirichlet.clone()))
    }

    /// Whether this rank owns each row of a registered matrix.
    pub fn rows_owned(&self, a: &CsrMatrix<f64>) -> Option<Vec<bool>> {
        let (me, m) = (self.ex.rank(), self.matrices.borrow());
        let r = m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx)?;
        Some(r.owner.iter().map(|&o| o == me).collect())
    }

    /// Records the Dirichlet rows of a registered matrix, every holder's
    /// copies included (`CommunicateDirichletBCs`).
    pub fn set_dirichlet_rows(&self, a: &CsrMatrix<f64>, rows: Vec<u32>) {
        let mut m = self.matrices.borrow_mut();
        if let Some(r) = m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx) {
            r.dirichlet = rows;
        }
    }

    /// Records the Dirichlet conditions of a `Total Feti` solve of a
    /// registered matrix; false when `a` is not registered.
    pub fn set_feti_conditions(&self, a: &CsrMatrix<f64>, conditions: &[(u32, f64)]) -> bool {
        let mut m = self.matrices.borrow_mut();
        let found = m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx);
        found.map(|r| r.feti = conditions.to_vec()).is_some()
    }

    /// The conditions [`set_feti_conditions`](Self::set_feti_conditions)
    /// recorded for `a`.
    pub fn feti_conditions(&self, a: &CsrMatrix<f64>) -> Vec<(u32, f64)> {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map(|r| r.feti.clone()).unwrap_or_default()
    }

    /// Dofs per slot of a registered matrix (1 when it is not registered):
    /// `A % ndeg` as `CRS_CreateMatrix` sets it.
    pub fn dofs_of(&self, a: &CsrMatrix<f64>) -> usize {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map_or(1, |r| r.dofs)
    }

    /// Takes the preconditioner kept for a registered matrix (none when
    /// there is none or `a` is not registered).
    pub fn take_kept(&self, a: &CsrMatrix<f64>) -> elmer_dist::KeptPrecond {
        let mut m = self.matrices.borrow_mut();
        m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).and_then(|r| r.kept.take())
    }

    /// Keeps `p` for a registered matrix (dropped when `a` is not registered).
    pub fn put_kept(&self, a: &CsrMatrix<f64>, p: elmer_dist::KeptPrecond) {
        let mut m = self.matrices.borrow_mut();
        if let Some(r) = m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx) {
            r.kept = p;
        }
    }

    /// The iterative solves of a registered matrix so far (`A % SolveCount`).
    pub fn solve_count(&self, a: &CsrMatrix<f64>) -> usize {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map_or(0, |r| r.solves)
    }

    /// One more iterative solve of a registered matrix.
    pub fn count_solve(&self, a: &CsrMatrix<f64>) {
        let mut m = self.matrices.borrow_mut();
        if let Some(r) = m.iter_mut().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx) {
            r.solves += 1;
        }
    }

    /// The rows [`set_dirichlet_rows`](Self::set_dirichlet_rows) recorded
    /// for `a` (none when `a` is not registered).
    pub fn dirichlet_rows(&self, a: &CsrMatrix<f64>) -> Vec<u32> {
        let m = self.matrices.borrow();
        m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx).map(|r| r.dirichlet.clone()).unwrap_or_default()
    }

    /// `Matrix % ParallelInfo % NothingShared` (ParallelInitMatrix,
    /// ParallelUtils.F90:250-252): no rank has a row of `a` on the
    /// partition interface. A nodal matrix counts its rows on shared mesh
    /// nodes. The rows of [`register_rows`](Self::register_rows) (DG, p
    /// elements, constraint rows) all derive their `GInterface` from shared
    /// nodes, so without any shared mesh node on any rank none of them is
    /// shared; otherwise they are taken as shared, which keeps the
    /// distributed solve for them. The circuit rows of
    /// [`register_global_rows`](Self::register_global_rows) are on the
    /// interface without any shared node. Collective. `a` not registered here
    /// counts as unshared on this rank.
    pub fn nothing_shared(&self, a: &CsrMatrix<f64>) -> bool {
        let local = {
            let m = self.matrices.borrow();
            match m.iter().find(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx) {
                Some(Registered { interface: Some(k), .. }) => *k,
                Some(_) => self.node_shared.iter().filter(|&&s| s).count(),
                None => 0,
            }
        };
        let mut count = [local as f64];
        self.ex.sum_f64(&mut count);
        count[0] == 0.0
    }

    /// The dof layout of a matrix registered with [`register`](Self::register),
    /// found by its sparsity pattern. Collective on every call (one max
    /// reduction of a found flag), and again on first use of a matrix.
    pub fn layout_of(&self, a: &CsrMatrix<f64>) -> Result<Rc<DofLayout>, DistError> {
        let found = {
            let m = self.matrices.borrow();
            m.iter().position(|r| r.row_ptr == a.row_ptr && r.col_idx == a.col_idx)
        };
        // Collective, as elmer-dist's `agree`: a rank that does not know the
        // matrix must not return alone while the others go on into
        // `DofLayout::new` (or the solve's reductions) and wait for it
        // forever. Every rank learns that one failed, and all return an error.
        let mut missing = [if found.is_none() { 1.0 } else { 0.0 }];
        self.ex.max_f64(&mut missing);
        let rank = self.ex.rank();
        let Some(i) = found else {
            return Err(DistError::Local { rank, msg: "a linear system whose matrix the parallel assembly did not create".into() });
        };
        if missing[0] != 0.0 {
            return Err(DistError::Remote { rank });
        }
        if let Some(l) = &self.matrices.borrow()[i].layout {
            return Ok(Rc::clone(l));
        }
        let (gid, owner) = {
            let m = self.matrices.borrow();
            (m[i].gid.clone(), m[i].owner.clone())
        };
        let layout = Rc::new(DofLayout::new(&*self.ex, gid, owner)?);
        self.matrices.borrow_mut()[i].layout = Some(Rc::clone(&layout));
        Ok(layout)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use elmer_core::Communicator;

    /// Rank 0 of two; the other rank's contribution to a max reduction is
    /// `other`. Point-to-point exchange is never reached by these tests.
    pub(crate) struct TwoRanks {
        pub(crate) other: f64,
    }

    impl Communicator for TwoRanks {
        fn rank(&self) -> usize {
            0
        }
        fn size(&self) -> usize {
            2
        }
        fn sum_f64(&self, buf: &mut [f64]) {
            buf.iter_mut().for_each(|x| *x += self.other);
        }
        fn max_f64(&self, buf: &mut [f64]) {
            buf.iter_mut().for_each(|x| *x = x.max(self.other));
        }
        fn barrier(&self) {}
    }

    impl Exchange for TwoRanks {
        fn all_to_all_u64(&self, _send: &[Vec<u64>]) -> Vec<Vec<u64>> {
            unreachable!("the agreement fails before any exchange")
        }
        fn exchange_f64(&self, _send: &[(usize, Vec<f64>)], _recv: &mut [(usize, Vec<f64>)]) {
            unreachable!("the agreement fails before any exchange")
        }
    }

    fn matrix() -> CsrMatrix<f64> {
        CsrMatrix { nrows: 1, ncols: 1, row_ptr: vec![0, 1], col_idx: vec![0], values: vec![1.0], diag: None }
    }

    /// The radiation_np2 hang: one rank's matrix was changed outside the
    /// parallel assembly. Every rank must get an error, not only that one.
    #[test]
    fn a_matrix_unknown_on_any_rank_fails_every_rank() {
        // Unknown here: this rank's own error.
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![1], vec![0], vec![false]);
        assert!(matches!(ctx.layout_of(&matrix()), Err(DistError::Local { rank: 0, .. })));
        drop(_g);
        // Known here but unknown on the other rank: a remote failure, before
        // the collective DofLayout::new that the other rank would never join.
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 1.0 }), vec![1], vec![0], vec![false]);
        ctx.register(&[0], 1, &matrix());
        assert!(matches!(ctx.layout_of(&matrix()), Err(DistError::Remote { rank: 0 })));
    }

    /// A projector's matrix registered through `register_other` numbers an
    /// unknown pattern, and leaves a known one (its Dirichlet rows) alone.
    #[test]
    fn register_other_keeps_a_known_matrix() {
        use elmer_solver::{AssemblyBackend, Perm};
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![1], vec![0], vec![false]);
        let perm = Perm { perm: vec![0], n_slots: 1 };
        assert!(!ctx.is_registered(&matrix()));
        crate::backend::ParAssembly.register_other(&perm, 1, &matrix());
        assert!(ctx.is_registered(&matrix()));
        ctx.set_dirichlet_rows(&matrix(), vec![0]);
        crate::backend::ParAssembly.register_other(&perm, 1, &matrix());
        assert_eq!(ctx.dirichlet_rows(&matrix()), vec![0]);
        assert_eq!(crate::backend::ParAssembly.rows_owned(&matrix()), Some(vec![true]));
    }

    /// `NothingShared` (ParallelUtils.F90:250-252): the matrix's rows on
    /// shared mesh nodes, counted over every rank.
    #[test]
    fn nothing_shared_counts_interface_rows_on_every_rank() {
        let two = || CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 1, 2], col_idx: vec![0, 1], values: vec![1.0, 1.0], diag: None };
        // No shared node here nor on the other rank.
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![1, 2, 3], vec![0; 3], vec![false, false, true]);
        ctx.register(&[0, 1, NO_DOF], 1, &two());
        assert!(ctx.nothing_shared(&two()));
        // The other rank has an interface row.
        drop(_g);
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 1.0 }), vec![1, 2, 3], vec![0; 3], vec![false, false, true]);
        ctx.register(&[0, 1, NO_DOF], 1, &two());
        assert!(!ctx.nothing_shared(&two()));
        // A row on the shared node.
        drop(_g);
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![1, 2, 3], vec![0; 3], vec![false, false, true]);
        ctx.register(&[0, NO_DOF, 1], 1, &two());
        assert!(!ctx.nothing_shared(&two()));
        // Rows given directly are shared as soon as a mesh node is.
        ctx.register_rows(vec![0, 1], vec![0, 0], &two());
        assert!(!ctx.nothing_shared(&two()));
        drop(_g);
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![1, 2], vec![0; 2], vec![false, false]);
        ctx.register_rows(vec![0, 1], vec![0, 0], &two());
        assert!(ctx.nothing_shared(&two()));
        // A circuit row is, without any shared mesh node.
        ctx.register_global_rows(vec![0, 1], vec![0, 0], &two(), 1);
        assert!(!ctx.nothing_shared(&two()));
    }

    /// ParallelUtils.F90:154-160: the row two conforming nodes share has the
    /// global number and owner of the one mapped to, whichever comes last.
    #[test]
    fn a_conforming_row_is_the_partner_nodes() {
        let two = || CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 1, 2], col_idx: vec![0, 1], values: vec![1.0, 1.0], diag: None };
        let (ctx, _g) = RankContext::install(Box::new(TwoRanks { other: 0.0 }), vec![11, 12, 13], vec![0, 0, 1], vec![false, false, true]);
        // Node 2 maps to node 0.
        ctx.set_conformed(&[NO_DOF, NO_DOF, 0]);
        ctx.register(&[0, 1, 0], 1, &two());
        assert_eq!(ctx.rows_of(&two()).map(|r| (r.0, r.1)), Some((vec![10, 11], vec![0, 0])));
        assert_eq!(ctx.ginterface_of(&two()), Some(vec![false, false]));
        // A solver that does not conform: node 2 has a row of its own.
        ctx.register(&[0, NO_DOF, 1], 1, &two());
        assert_eq!(ctx.rows_of(&two()).map(|r| (r.0, r.1)), Some((vec![10, 12], vec![0, 1])));
    }
}
