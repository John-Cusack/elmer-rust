//! `Element % hK` and `Element % StabilizationMK` of each mesh, as Elmer
//! keeps them on the elements.
//!
//! - `MeshStabParams` (MeshBasics.F90:2325-2394) sets them at mesh load
//!   (ModelDescription.F90:3444-3448) and on an adaptive new mesh
//!   (MainUtils.F90:544): `StabParam` with `UseLongEdge = Stabilization Use
//!   Longest Element Edge` when `Mesh % Stabilize`, else `ElementDiameter`;
//!   nothing under `Skip Mesh Stabilization`, which leaves the
//!   `AllocateElement` values `hK = 0`, `StabilizationMK = 0`
//!   (MeshIO.F90:72-74; GetElementType's recomputation of a zero `mK`,
//!   ElemInfo.F90:117, is the element type's, not the element's).
//! - `DisplaceMesh( Mesh, Update, sgn = 1, Perm, DOFs )` with the default
//!   `StabRecomp` (MeshBasics.F90, after the node update) recomputes them at
//!   the moved nodes, without `UseLongEdge`, for each bulk element none of
//!   whose nodes is outside `Perm`: MeshSolve's mesh update and
//!   `DefaultInitialize`'s `Displace Mesh At Init`.
//! - Any other move (the mesh mappers, StressSolve's `Displace Mesh`, a
//!   free surface) leaves them as they were.
//!
//! The values are functions of the coordinates and the flags they were
//! computed from, and `StabParam` lives in `elmer-fe`, which this crate does
//! not depend on: each element keeps those coordinates (a snapshot shared by
//! the elements of one update) and the reader evaluates them
//! ([`crate::SolverCtx::element_stab_source`]).

use std::sync::Arc;

use elmer_core::{ElemId, MeshView, Params, NO_DOF};

use crate::error::SolverError;
use crate::sim::Simulation;

/// Where `Element % hK` and `Element % StabilizationMK` of one element
/// come from.
pub enum StabSource<'a> {
    /// Never computed (`Skip Mesh Stabilization`): `AllocateElement`'s
    /// `hK = 0` and `StabilizationMK = 0` (MeshIO.F90:72-74).
    Unset,
    /// `StabParam( Element, Nodes, n, mK, hK, UseLongEdge )` at the
    /// element's nodes in `coords` when `stabilize` (`Mesh % Stabilize`),
    /// else `hK = ElementDiameter( Element, Nodes, UseLongEdge )` and a
    /// zero `mK`.
    Computed {
        /// The mesh's node coordinates at the computation.
        coords: &'a [[f64; 3]],
        long_edge: bool,
        stabilize: bool,
    },
}

/// The node coordinates and `UseLongEdge` of one computation.
type Computed = (Arc<[[f64; 3]]>, bool);

/// The per-element stabilization parameters of one mesh.
#[derive(Clone, Default)]
pub(crate) struct MeshStab {
    /// `Mesh % Stabilize`.
    stabilize: bool,
    /// By element number (bulk, then boundary): the coordinates and
    /// `UseLongEdge` of the last computation; `None` when none ran (`Skip
    /// Mesh Stabilization`).
    elems: Vec<Option<Computed>>,
}

fn coords_of(mesh: &dyn MeshView) -> Arc<[[f64; 3]]> {
    (0..mesh.n_nodes() as u32).map(|n| mesh.coord(n)).collect()
}

impl MeshStab {
    /// `DisplaceMesh( .., sgn = 1, Perm, .. )` with `StabRecomp`: the bulk
    /// elements whose nodes all have a `Perm` entry (all of them for an
    /// identity `perm`) take the mesh's current coordinates, without
    /// `UseLongEdge`.
    pub(crate) fn displaced(&mut self, mesh: &dyn MeshView, perm: Option<&[u32]>) {
        let coords = coords_of(mesh);
        let n = mesh.n_bulk().min(self.elems.len());
        for (e, slot) in self.elems.iter_mut().enumerate().take(n) {
            let nodes = mesh.element(ElemId(e as u32)).nodes;
            let outside = perm.is_some_and(|p| nodes.iter().any(|&k| p.get(k as usize).is_none_or(|&s| s == NO_DOF)));
            if !outside {
                *slot = Some((coords.clone(), false));
            }
        }
    }

    /// `None` for an element number beyond the mesh.
    pub(crate) fn source(&self, e: ElemId) -> Option<StabSource<'_>> {
        Some(match self.elems.get(e.0 as usize)? {
            Some((coords, long_edge)) => StabSource::Computed { coords, long_edge: *long_edge, stabilize: self.stabilize },
            None => StabSource::Unset,
        })
    }

    pub(crate) fn n_elements(&self) -> usize {
        self.elems.len()
    }
}

impl Simulation {
    /// `MeshStabParams( Mesh )` of mesh `m` (`mesh`): `Mesh % Stabilize`
    /// when a solver on it has `Stabilize`, `Stabilization Method = vms` or
    /// `stabilized`, or `Pressure Stabilization`; every element's values
    /// at the current coordinates with `Stabilization Use Longest Element
    /// Edge`, unless `Skip Mesh Stabilization`.
    pub(crate) fn mesh_stab_params(&self, m: usize, mesh: &dyn MeshView) -> Result<MeshStab, SolverError> {
        let mut stabilize = false;
        for p in &self.model.solvers {
            if self.mesh_index_of(p)? != m {
                continue;
            }
            let method = p.string("stabilization method").map(elmer_core::normalize_key);
            stabilize |= p.logical("stabilize") == Some(true)
                || matches!(method.as_deref(), Some("vms") | Some("stabilized"))
                || p.logical("pressure stabilization") == Some(true);
        }
        let n = mesh.n_bulk() + mesh.n_boundary();
        let sim = &self.model.simulation;
        if sim.logical("skip mesh stabilization") == Some(true) {
            return Ok(MeshStab { stabilize, elems: vec![None; n] });
        }
        let long_edge = sim.logical("stabilization use longest element edge") == Some(true);
        let coords = coords_of(mesh);
        Ok(MeshStab { stabilize, elems: vec![Some((coords, long_edge)); n] })
    }

    /// [`MeshStab::displaced`] of mesh `m`.
    pub(crate) fn stab_displaced(&mut self, m: usize, mesh: &dyn MeshView, perm: Option<&[u32]>) {
        if let Some(s) = self.stab.get_mut(m) {
            s.displaced(mesh, perm);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ElementRef, ElementType};

    /// Two line elements 0-1 and 1-2 on the nodes `x`.
    struct Lines(Vec<[f64; 3]>);
    const ELEMS: [[u32; 2]; 2] = [[0, 1], [1, 2]];
    impl MeshView for Lines {
        fn dim(&self) -> usize {
            1
        }
        fn n_nodes(&self) -> usize {
            self.0.len()
        }
        fn coord(&self, n: u32) -> [f64; 3] {
            self.0[n as usize]
        }
        fn n_bulk(&self) -> usize {
            ELEMS.len()
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> ElementRef<'_> {
            ElementRef { etype: ElementType(202), nodes: &ELEMS[e.0 as usize], tag: 1, parents: [None, None] }
        }
    }

    #[test]
    fn displace_mesh_recomputes_only_elements_inside_perm() {
        let mesh = Lines(vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        let at_load: Arc<[[f64; 3]]> = coords_of(&mesh);
        let mut stab = MeshStab { stabilize: true, elems: vec![Some((at_load.clone(), true)); 2] };
        let moved = Lines(vec![[0.0; 3], [1.5, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        // Node 2 has no slot: element 1 keeps its load-time values, element
        // 0 takes the moved nodes, without UseLongEdge.
        stab.displaced(&moved, Some(&[0, 1, NO_DOF]));
        let Some(StabSource::Computed { coords, long_edge, stabilize }) = stab.source(ElemId(0)) else { panic!() };
        assert_eq!((coords[1], long_edge, stabilize), ([1.5, 0.0, 0.0], false, true));
        let Some(StabSource::Computed { coords, long_edge, .. }) = stab.source(ElemId(1)) else { panic!() };
        assert_eq!((coords[1], long_edge), ([1.0, 0.0, 0.0], true));
        // Every node: both recomputed.
        stab.displaced(&moved, None);
        let Some(StabSource::Computed { coords, .. }) = stab.source(ElemId(1)) else { panic!() };
        assert_eq!(coords[1], [1.5, 0.0, 0.0]);
        // Skip Mesh Stabilization: none to recompute from.
        let skipped = MeshStab { stabilize: true, elems: vec![None; 2] };
        assert!(matches!(skipped.source(ElemId(0)), Some(StabSource::Unset)));
    }
}
