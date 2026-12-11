//! `Apply Conforming BCs`: the dofs of a `Conforming BC` boundary share the
//! dof of their partner on the target boundary (`Mesh % PeriodicPerm`),
//! with the sign flipped for an antisymmetric pair or an edge of the
//! opposite orientation (`Mesh % PeriodicFlip`). `elmer-mortar` builds the
//! map (`GeneratePeriodicProjectors`); this module applies it to a solver's
//! permutation (`InitialPermutation`, Lists.F90), to its local systems
//! (`FlipPeriodicLocalMatrix` and `FlipPeriodicLocalForce`, DefUtils.F90)
//! and, through [`ConformingDofs`], to the element dofs of a solver with a
//! [`SolverDofs`] layout (`GetElementDOFs` indexes into the conformed
//! `Perm`, `PeriodicFlip(Indexes)` for the flips).

use std::sync::Arc;

use elmer_core::{CsrMatrix, ElemId, ElementBasis, LocalSystem, QuadPoint, NO_DOF};

use crate::backend::{Perm, SolverDofs};

/// `Mesh % PeriodicPerm` and `Mesh % PeriodicFlip` over Elmer's dof
/// indexes: the nodes, then `NumberOfNodes + MaxEdgeDOFs * (edge - 1) + i`
/// of the edges (MortarUtils.F90:8873-8875). A node-only map is as long
/// as the nodes.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConformingMap {
    /// Dof index -> the index whose dof it takes (0-based), [`NO_DOF`]
    /// where none.
    pub partner: Vec<u32>,
    /// Dof index -> its value is the negative of its partner's.
    pub flip: Vec<bool>,
    /// Whether the edge dofs are in the map (`ConformingEdgePerm` ran for
    /// the mesh's edges, or found that it had none to do).
    pub edges_done: bool,
}

impl ConformingMap {
    /// Whether dof index `n` takes another index's dof.
    pub fn is_mapped(&self, n: u32) -> bool {
        self.partner.get(n as usize).is_some_and(|&p| p != NO_DOF)
    }

    /// `Mesh % PeriodicFlip(n)`.
    pub fn flipped(&self, n: u32) -> bool {
        self.flip.get(n as usize).copied().unwrap_or(false)
    }
}

/// `InitialPermutation`'s conforming block: the mapped nodes are dropped,
/// the rest renumbered in node order, and each mapped node then takes its
/// partner's slot. Returns `Solver % PeriodicFlipActive`: whether a mapped
/// node of the field is flipped.
pub fn apply_conforming(perm: &mut Perm, map: &ConformingMap) -> bool {
    let m = perm.perm.len();
    let mapped = |i: usize| map.partner.get(i).is_some_and(|&p| p != NO_DOF);
    let mut k = 0u32;
    let mut renum = vec![NO_DOF; m];
    for i in 0..m {
        if perm.perm[i] != NO_DOF && !mapped(i) {
            renum[i] = k;
            k += 1;
        }
    }
    let mut flips = 0;
    for i in 0..m {
        if perm.perm[i] != NO_DOF && mapped(i) {
            let j = map.partner[i] as usize;
            renum[i] = renum.get(j).copied().unwrap_or(NO_DOF);
            if map.flipped(i as u32) {
                flips += 1;
            }
        }
    }
    perm.perm = renum;
    perm.n_slots = k as usize;
    flips > 0
}

/// `FlipPeriodicLocalMatrix` and `FlipPeriodicLocalForce` for the element
/// with `nodes` (one per local function, `local.n / nodes.len()` dofs
/// each): an entry coupling a flipped and an unflipped node changes sign,
/// as does the force of a flipped node. `false` when no node is flipped and
/// `local` is unchanged.
pub fn flip_local(local: &mut LocalSystem, nodes: &[u32], map: &ConformingMap) -> bool {
    let flips: Vec<bool> = nodes.iter().map(|&n| map.flipped(n)).collect();
    flip_local_by(local, &flips)
}

/// [`flip_local`] by `PeriodicFlip(Indexes(i))` of the element's local
/// functions, `flips[i]` (`local.n / flips.len()` dofs each).
pub fn flip_local_by(local: &mut LocalSystem, flips: &[bool]) -> bool {
    if !flips.iter().any(|&f| f) {
        return false;
    }
    let n = flips.len();
    let m = local.n;
    let dofs = m / n;
    for i in 0..n {
        for j in 0..n {
            if flips[i] != flips[j] {
                for k in 0..dofs {
                    for l in 0..dofs {
                        let x = &mut local.stiff[(dofs * i + k) * m + dofs * j + l];
                        *x = -*x;
                    }
                }
            }
        }
    }
    for i in 0..n {
        if flips[i] {
            for k in 0..dofs {
                local.force[dofs * i + k] = -local.force[dofs * i + k];
            }
        }
    }
    true
}

/// A [`SolverDofs`] layout with `Apply Conforming BCs`: `InitialPermutation`'s
/// conforming block (Lists.F90:678-733) applied to the layout's `Perm`
/// (indexed by Elmer's dof indexes, `GetElementDOFs`), so the element dofs
/// of a mapped index land in its partner's slot. The matrix graph is the
/// layout's with every slot renamed (`MakeListMatrix` over the conformed
/// `Perm` couples what the elements of either side couple). The other
/// queries are the layout's.
pub struct ConformingDofs {
    inner: Arc<dyn SolverDofs>,
    perm: Perm,
    /// Layout slot -> dof index (the layout's `Perm` inverted).
    index_of: Vec<u32>,
    /// `Mesh % PeriodicFlip` while `Solver % PeriodicFlipActive`.
    flips: Option<Arc<ConformingMap>>,
}

impl ConformingDofs {
    /// The layout `inner` with `map` applied, and `Solver %
    /// PeriodicFlipActive`.
    pub fn new(inner: Arc<dyn SolverDofs>, map: Arc<ConformingMap>) -> (Self, bool) {
        let base = inner.perm();
        let mut index_of = vec![NO_DOF; base.n_slots];
        for (i, &s) in base.perm.iter().enumerate() {
            if s != NO_DOF {
                index_of[s as usize] = i as u32;
            }
        }
        let mut perm = base;
        let active = apply_conforming(&mut perm, &map);
        let flips = active.then_some(map);
        (ConformingDofs { inner, perm, index_of, flips }, active)
    }

    fn slot(&self, s: u32) -> u32 {
        match self.index_of.get(s as usize) {
            Some(&i) if i != NO_DOF => self.perm.perm[i as usize],
            _ => NO_DOF,
        }
    }
}

impl SolverDofs for ConformingDofs {
    fn perm(&self) -> Perm {
        self.perm.clone()
    }

    fn create_matrix(&self, dofs: usize) -> CsrMatrix<f64> {
        let a = self.inner.create_matrix(dofs);
        let n = self.perm.n_slots * dofs;
        let mut rows: Vec<Vec<u32>> = vec![Vec::new(); n];
        let map = |r: usize| -> Option<usize> {
            let s = self.slot((r / dofs) as u32);
            (s != NO_DOF).then(|| s as usize * dofs + r % dofs)
        };
        for r in 0..a.nrows {
            let Some(nr) = map(r) else { continue };
            for &c in &a.col_idx[a.row_ptr[r]..a.row_ptr[r + 1]] {
                if let Some(nc) = map(c as usize) {
                    rows[nr].push(nc as u32);
                }
            }
        }
        let mut row_ptr = Vec::with_capacity(n + 1);
        row_ptr.push(0);
        let mut col_idx = Vec::new();
        let mut diag = Vec::with_capacity(n);
        for (i, mut r) in rows.into_iter().enumerate() {
            r.sort_unstable();
            r.dedup();
            let start = col_idx.len();
            diag.push(r.binary_search(&(i as u32)).map_or(usize::MAX, |p| start + p));
            col_idx.extend(r);
            row_ptr.push(col_idx.len());
        }
        let nnz = col_idx.len();
        CsrMatrix {
            nrows: n,
            ncols: n,
            row_ptr,
            col_idx,
            values: vec![0.0; nnz],
            diag: Some(diag),
        }
    }

    fn element_slots(&self, e: ElemId, out: &mut Vec<u32>) {
        self.inner.element_slots(e, out);
        for s in out.iter_mut() {
            *s = self.slot(*s);
        }
    }

    fn boundary_extra_slots(&self, e: ElemId, out: &mut Vec<u32>) {
        self.inner.boundary_extra_slots(e, out);
        for s in out.iter_mut() {
            *s = self.slot(*s);
        }
    }

    fn element_flips(&self, e: ElemId, out: &mut Vec<bool>) {
        out.clear();
        let Some(map) = &self.flips else { return };
        let mut slots = Vec::new();
        self.inner.element_slots(e, &mut slots);
        out.extend(slots.iter().map(|&s| match self.index_of.get(s as usize) {
            Some(&i) if i != NO_DOF => map.flipped(i),
            _ => false,
        }));
    }

    fn element_basis(&self, e: ElemId) -> Result<Box<dyn ElementBasis + Send + Sync>, String> {
        self.inner.element_basis(e)
    }

    fn element_basis_scalar(&self, e: ElemId) -> Result<Box<dyn ElementBasis + Send + Sync>, String> {
        self.inner.element_basis_scalar(e)
    }

    fn element_edge_basis(
        &self,
        mesh: &dyn elmer_core::MeshView,
        e: ElemId,
        uvw: [f64; 3],
        style: (bool, u8),
        gids: Option<&[u64]>,
    ) -> Result<(Vec<[f64; 3]>, Vec<f64>), String> {
        self.inner.element_edge_basis(mesh, e, uvw, style, gids)
    }

    fn element_rule(&self, e: ElemId) -> Result<Vec<QuadPoint>, String> {
        self.inner.element_rule(e)
    }

    fn element_rule_np(&self, e: ElemId, np: usize) -> Result<Vec<QuadPoint>, String> {
        self.inner.element_rule_np(e, np)
    }

    fn element_nodes(&self, e: ElemId) -> Vec<u32> {
        self.inner.element_nodes(e)
    }

    fn dg_layout(&self) -> Option<&crate::DgIndexes> {
        self.inner.dg_layout()
    }

    fn local_bubbles(&self, e: ElemId) -> usize {
        self.inner.local_bubbles(e)
    }

    fn element_bdofs(&self, e: ElemId) -> usize {
        self.inner.element_bdofs(e)
    }

    fn element_edges(&self, e: ElemId) -> Option<Vec<(u32, [u32; 2])>> {
        self.inner.element_edges(e)
    }

    fn n_edges(&self) -> usize {
        self.inner.n_edges()
    }

    fn edge_layout(&self) -> (usize, usize) {
        self.inner.edge_layout()
    }

    fn face_layout(&self) -> (usize, usize) {
        self.inner.face_layout()
    }

    fn bubble_layout(&self) -> Option<(usize, usize)> {
        self.inner.bubble_layout()
    }

    fn element_faces(&self, e: ElemId) -> Option<Vec<(u32, Vec<u32>)>> {
        self.inner.element_faces(e)
    }

    fn n_faces(&self) -> usize {
        self.inner.n_faces()
    }

    fn boundary_face(&self, e: ElemId) -> Option<(Vec<u32>, Vec<u32>)> {
        self.inner.boundary_face(e)
    }

    fn p_face(&self, e: ElemId) -> Result<crate::PFace, String> {
        self.inner.p_face(e)
    }

    fn ndeg_parts(&self) -> (usize, usize) {
        self.inner.ndeg_parts()
    }

    fn max_edge_face_dofs(&self) -> (usize, usize) {
        self.inner.max_edge_face_dofs()
    }

    fn face_bdofs(&self, face: usize) -> usize {
        self.inner.face_bdofs(face)
    }

    fn edge_rule(&self, nodes: [u32; 2]) -> Option<Result<Vec<QuadPoint>, String>> {
        self.inner.edge_rule(nodes)
    }

    fn is_p_element(&self, e: ElemId) -> bool {
        self.inner.is_p_element(e)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mapped_nodes_take_their_partners_slot_after_renumbering() {
        // Nodes 0..5 all active; node 4 -> node 1 (flipped), node 2 -> node 0.
        let mut p = Perm {
            perm: vec![0, 1, 2, 3, 4],
            n_slots: 5,
        };
        let map = ConformingMap {
            partner: vec![NO_DOF, NO_DOF, 0, NO_DOF, 1],
            flip: vec![false, false, false, false, true],
            edges_done: false,
        };
        assert!(apply_conforming(&mut p, &map));
        assert_eq!(p.perm, vec![0, 1, 0, 2, 1]);
        assert_eq!(p.n_slots, 3);
    }

    #[test]
    fn flips_change_the_sign_of_mixed_couplings() {
        let map = ConformingMap {
            partner: vec![NO_DOF, 0],
            flip: vec![false, true],
            edges_done: false,
        };
        let mut l = LocalSystem {
            n: 2,
            stiff: vec![1.0, 2.0, 3.0, 4.0],
            mass: None,
            damp: None,
            force: vec![5.0, 6.0],
        };
        assert!(flip_local(&mut l, &[0, 1], &map));
        assert_eq!(l.stiff, vec![1.0, -2.0, -3.0, 4.0]);
        assert_eq!(l.force, vec![5.0, -6.0]);
    }
}
