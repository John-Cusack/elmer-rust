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
//! - `MoveBoundary` (FreeSurface.F90:770-782) calls `StabParam( Element,
//!   ElementNodes, n, mK, hK )` on every bulk element at the moved nodes,
//!   without `UseLongEdge`, whether or not `Mesh % Stabilize`.
//! - `StructuredMeshMapper` calls `MeshStabParams` again after its mapping
//!   unless `Recompute Stabilization = False` (StructuredMeshMapper.F90:138-155,
//!   378), which also replaces the values an extruded mesh copied from its
//!   input mesh.
//! - Any other move (RigidMeshMapper, StressSolve's `Displace Mesh`)
//!   leaves them as they were.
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
pub enum StabOrigin<'a> {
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

/// The node coordinates, `UseLongEdge` and whether `StabParam` ran
/// whatever `Mesh % Stabilize` (`MoveBoundary`) of one computation.
type Computed = (Arc<[[f64; 3]]>, bool, bool);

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
                *slot = Some((coords.clone(), false, false));
            }
        }
    }

    /// `MoveBoundary`'s `StabParam` of every bulk element at the mesh's
    /// current coordinates, without `UseLongEdge`.
    pub(crate) fn free_surface_moved(&mut self, mesh: &dyn MeshView) {
        let coords = coords_of(mesh);
        let n = mesh.n_bulk().min(self.elems.len());
        for slot in self.elems.iter_mut().take(n) {
            *slot = Some((coords.clone(), false, true));
        }
    }

    /// `None` for an element number beyond the mesh.
    pub(crate) fn source(&self, e: ElemId) -> Option<StabOrigin<'_>> {
        Some(match self.elems.get(e.0 as usize)? {
            Some((coords, long_edge, forced)) => {
                StabOrigin::Computed { coords, long_edge: *long_edge, stabilize: self.stabilize || *forced }
            }
            None => StabOrigin::Unset,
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
        Ok(MeshStab { stabilize, elems: vec![Some((coords, long_edge, false)); n] })
    }

    /// [`MeshStab::free_surface_moved`] of mesh `m`.
    pub(crate) fn stab_free_surface(&mut self, m: usize, mesh: &dyn MeshView) {
        if let Some(s) = self.stab.get_mut(m) {
            s.free_surface_moved(mesh);
        }
    }

    /// A later `MeshStabParams( Mesh )` of mesh `m`: every element, bulk and
    /// boundary, at the current coordinates, the values copied from an input
    /// mesh ([`crate::sim::StabSource`]) included. Under `Skip Mesh
    /// Stabilization` the routine returns before touching the elements
    /// (MeshBasics.F90:2360-2361).
    pub(crate) fn stab_recompute(&mut self, m: usize, mesh: &dyn MeshView) -> Result<(), SolverError> {
        if self.model.simulation.logical("skip mesh stabilization") == Some(true) {
            return Ok(());
        }
        let new = self.mesh_stab_params(m, mesh)?;
        if let Some(s) = self.stab.get_mut(m) {
            *s = new;
        }
        if m == 0 {
            self.set_stab_sources(Default::default());
        }
        Ok(())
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

    /// Two line elements 0-1 and 1-2 on movable nodes.
    struct Line(Vec<[f64; 3]>);
    const ELEMS: [[u32; 2]; 2] = [[0, 1], [1, 2]];
    impl MeshView for Line {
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
            2
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> ElementRef<'_> {
            ElementRef { etype: ElementType(202), nodes: &ELEMS[e.0 as usize], tag: 1, parents: [None, None] }
        }
    }

    fn at(s: &MeshStab, e: u32) -> Option<(Vec<[f64; 3]>, bool)> {
        match s.source(ElemId(e))? {
            StabOrigin::Unset => None,
            StabOrigin::Computed { coords, long_edge, .. } => Some((coords.to_vec(), long_edge)),
        }
    }

    #[test]
    fn displace_mesh_recomputes_only_elements_all_of_whose_nodes_move() {
        let x0 = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let mut mesh = Line(x0.clone());
        let mut s = MeshStab { stabilize: true, elems: vec![Some((x0.clone().into(), true, false)); 2] };
        // A move without DisplaceMesh's recomputation keeps the load values.
        mesh.0[1][0] = 1.5;
        assert_eq!(at(&s, 0), Some((x0.clone(), true)));
        // DisplaceMesh(+1) over nodes 1 and 2: element 0 has node 0 outside
        // the Perm and keeps them; element 1 is recomputed, without
        // UseLongEdge.
        let perm = [NO_DOF, 0, 1];
        s.displaced(&mesh, Some(&perm));
        assert_eq!(at(&s, 0), Some((x0.clone(), true)));
        assert_eq!(at(&s, 1), Some((mesh.0.clone(), false)));
        // With every node: both.
        s.displaced(&mesh, None);
        assert_eq!(at(&s, 0), Some((mesh.0.clone(), false)));
    }

    #[test]
    fn a_second_mesh_stab_params_takes_the_moved_nodes_and_drops_copies() {
        let mut mesh = Line(vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        let model = |skip: bool| {
            let mut m = crate::Model::default();
            m.simulation.insert("Stabilization Use Longest Element Edge", elmer_core::Value::Logical(true));
            m.simulation.insert("Skip Mesh Stabilization", elmer_core::Value::Logical(skip));
            m
        };
        for skip in [false, true] {
            mesh.0[1][0] = 1.0;
            let x0 = mesh.0.clone();
            let mut sim = Simulation::new(model(skip));
            sim.stab = vec![MeshStab { stabilize: false, elems: vec![Some((x0.clone().into(), true, false)); 2] }];
            let src = crate::StabSource { etype: ElementType(101), xyz: vec![[0.0; 3]], cdim: 1 };
            sim.set_stab_sources([(1, src)].into());
            mesh.0[1][0] = 1.5;
            sim.stab_recompute(0, &mesh).unwrap();
            let want = if skip { x0 } else { mesh.0.clone() };
            assert_eq!(at(&sim.stab[0], 1), Some((want, true)));
            assert_eq!(sim.stab_source(ElemId(1)).is_some(), skip);
        }
    }

    #[test]
    fn skip_mesh_stabilization_leaves_elements_unset_until_displace_mesh() {
        let mesh = Line(vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        let mut s = MeshStab { stabilize: false, elems: vec![None; 2] };
        assert!(matches!(s.source(ElemId(0)), Some(StabOrigin::Unset)));
        assert!(s.source(ElemId(2)).is_none());
        s.displaced(&mesh, None);
        assert_eq!(at(&s, 1), Some((mesh.0.clone(), false)));
    }

    #[test]
    fn move_boundary_recomputes_every_bulk_element_with_stab_param() {
        let x0 = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let mut mesh = Line(x0.clone());
        let mut s = MeshStab { stabilize: false, elems: vec![Some((x0.clone().into(), true, false)); 2] };
        mesh.0[2][0] = 2.5;
        s.free_surface_moved(&mesh);
        // Every bulk element at the moved nodes, without UseLongEdge, and
        // StabParam whatever Mesh % Stabilize.
        for e in 0..2 {
            assert_eq!(at(&s, e), Some((mesh.0.clone(), false)));
            assert!(matches!(s.source(ElemId(e)), Some(StabOrigin::Computed { stabilize: true, .. })));
        }
    }
}
