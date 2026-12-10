//! Node coordinates the mesh mappers can move.
//!
//! RigidMeshMapper and StructuredMeshMapper assign `Mesh % Nodes` in place;
//! `elmer-physics-meshtools` reaches the coordinates through its
//! thread-local [`motion::install`]. [`MovableMesh`] keeps them in a
//! [`SharedCoords`] that every solver and the VTU writer read, and
//! [`MotionGuard`] installs it for the run.

use std::sync::{Arc, PoisonError, RwLock};

use elmer_core::{ElemId, ElementRef, MeshView};
use elmer_physics_flow::free_surface;
use elmer_physics_meshtools::motion::{self, MeshMotion, SharedCoords};

/// The coordinates of the mesh the run is on now (`Model % Nodes`), for the
/// live model view user functions read them through.
#[derive(Clone, Default)]
pub(crate) struct CurrentCoords(Arc<RwLock<Option<Arc<SharedCoords>>>>);

impl CurrentCoords {
    pub(crate) fn set(&self, coords: Arc<SharedCoords>) {
        *self.0.write().unwrap_or_else(PoisonError::into_inner) = Some(coords);
    }

    pub(crate) fn source(&self) -> elmer_solver::live::CoordSource {
        let cell = self.0.clone();
        Arc::new(move |node: u32| {
            let c = cell.read().unwrap_or_else(PoisonError::into_inner);
            c.as_ref().filter(|c| (node as usize) < c.len()).map(|c| c.get(node))
        })
    }
}

/// `mesh` with its node coordinates in a [`SharedCoords`].
pub struct MovableMesh<'a> {
    mesh: &'a dyn MeshView,
    coords: Arc<SharedCoords>,
}

impl<'a> MovableMesh<'a> {
    pub fn new(mesh: &'a dyn MeshView) -> Self {
        let coords = (0..mesh.n_nodes() as u32).map(|n| mesh.coord(n)).collect();
        MovableMesh { mesh, coords: Arc::new(SharedCoords::new(coords)) }
    }

    pub(crate) fn coords(&self) -> Arc<SharedCoords> {
        self.coords.clone()
    }

    /// Installs the coordinates as this thread's mesh motion until the
    /// guard drops.
    pub fn install(&self) -> MotionGuard {
        let coords: Arc<dyn MeshMotion> = self.coords.clone();
        // FlowSolve's free surfaces move the same coordinates.
        let c = self.coords.clone();
        let mover: free_surface::NodeMover = Arc::new(move |x: &[[f64; 3]]| c.set_coords(x));
        // StressSolve's `DisplaceMesh` too.
        let c = self.coords.clone();
        let elastic: elmer_physics_elastic::motion::NodeMover = Arc::new(move |x: &[[f64; 3]]| c.set_coords(x));
        // And ShellSolver's.
        let c = self.coords.clone();
        let shell: elmer_physics_shell::motion::NodeMover = Arc::new(move |x: &[[f64; 3]]| c.set_coords(x));
        // And DefaultInitialize's for mortar contact.
        let c = self.coords.clone();
        let contact: elmer_mortar::contact::NodeMover = Arc::new(move |x: &[[f64; 3]]| c.set_coords(x));
        // And DefaultInitialize's `Displace Mesh At Init` for the n-t normals.
        let c = self.coords.clone();
        let init: elmer_solver::node_mover::NodeMover = Arc::new(move |x: &[[f64; 3]]| c.set_coords(x));
        MotionGuard(
            motion::install(Some(coords)),
            free_surface::install_node_mover(Some(mover)),
            elmer_physics_elastic::motion::install_node_mover(Some(elastic)),
            elmer_physics_shell::motion::install_node_mover(Some(shell)),
            elmer_mortar::contact::install_node_mover(Some(contact)),
            elmer_solver::node_mover::install_node_mover(Some(init)),
        )
    }
}

/// A mesh the run moved to (adaptive refinement) with its coordinates in a
/// [`SharedCoords`]: [`install`](Self::install) points every node mover at
/// them, so `Displace Mesh` and the mesh mappers move the current mesh. The
/// run's [`MotionGuard`] restores the original movers at its end.
pub(crate) struct OwnedMovableMesh {
    mesh: Arc<dyn MeshView + Send + Sync>,
    coords: Arc<SharedCoords>,
}

impl OwnedMovableMesh {
    pub(crate) fn new(mesh: Arc<dyn MeshView + Send + Sync>) -> Self {
        let coords = (0..mesh.n_nodes() as u32).map(|n| mesh.coord(n)).collect();
        OwnedMovableMesh { mesh, coords: Arc::new(SharedCoords::new(coords)) }
    }

    pub(crate) fn coords(&self) -> Arc<SharedCoords> {
        self.coords.clone()
    }

    pub(crate) fn install(&self) {
        let coords: Arc<dyn MeshMotion> = self.coords.clone();
        motion::install(Some(coords));
        let c = self.coords.clone();
        free_surface::install_node_mover(Some(Arc::new(move |x: &[[f64; 3]]| c.set_coords(x))));
        let c = self.coords.clone();
        // The run goes on: StressSolve/ElasticSolve keep `AllocationsDone`.
        elmer_physics_elastic::motion::switch_node_mover(Some(Arc::new(move |x: &[[f64; 3]]| c.set_coords(x))));
        let c = self.coords.clone();
        elmer_physics_shell::motion::install_node_mover(Some(Arc::new(move |x: &[[f64; 3]]| c.set_coords(x))));
        let c = self.coords.clone();
        elmer_solver::node_mover::install_node_mover(Some(Arc::new(move |x: &[[f64; 3]]| c.set_coords(x))));
    }
}

impl MeshView for OwnedMovableMesh {
    fn dim(&self) -> usize {
        self.mesh.dim()
    }
    fn n_nodes(&self) -> usize {
        self.mesh.n_nodes()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.coords.get(node)
    }
    fn n_bulk(&self) -> usize {
        self.mesh.n_bulk()
    }
    fn n_boundary(&self) -> usize {
        self.mesh.n_boundary()
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        self.mesh.element(e)
    }
    fn element_edges(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_edges(e)
    }
    fn element_faces(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_faces(e)
    }
    fn edge_order(&self) -> Option<&[u64]> {
        self.mesh.edge_order()
    }
    fn face_order(&self) -> Option<&[u64]> {
        self.mesh.face_order()
    }
}

/// Restores the previously installed mesh motion on drop.
pub struct MotionGuard(
    Option<Arc<dyn MeshMotion>>,
    Option<free_surface::NodeMover>,
    Option<elmer_physics_elastic::motion::NodeMover>,
    Option<elmer_physics_shell::motion::NodeMover>,
    Option<elmer_mortar::contact::NodeMover>,
    Option<elmer_solver::node_mover::NodeMover>,
);

impl Drop for MotionGuard {
    fn drop(&mut self) {
        motion::install(self.0.take());
        free_surface::install_node_mover(self.1.take());
        elmer_physics_elastic::motion::install_node_mover(self.2.take());
        elmer_physics_shell::motion::install_node_mover(self.3.take());
        elmer_mortar::contact::install_node_mover(self.4.take());
        elmer_solver::node_mover::install_node_mover(self.5.take());
    }
}

impl MeshView for MovableMesh<'_> {
    fn dim(&self) -> usize {
        self.mesh.dim()
    }
    fn n_nodes(&self) -> usize {
        self.mesh.n_nodes()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.coords.get(node)
    }
    fn n_bulk(&self) -> usize {
        self.mesh.n_bulk()
    }
    fn n_boundary(&self) -> usize {
        self.mesh.n_boundary()
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        self.mesh.element(e)
    }
    fn element_edges(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_edges(e)
    }
    fn element_faces(&self, e: ElemId) -> Option<&[u32]> {
        self.mesh.element_faces(e)
    }
    fn edge_order(&self) -> Option<&[u64]> {
        self.mesh.edge_order()
    }
    fn face_order(&self) -> Option<&[u64]> {
        self.mesh.face_order()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::ElementType;

    struct OneSegment;

    impl MeshView for OneSegment {
        fn dim(&self) -> usize {
            1
        }
        fn n_nodes(&self) -> usize {
            2
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            [node as f64, 0.0, 0.0]
        }
        fn n_bulk(&self) -> usize {
            1
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, _e: ElemId) -> ElementRef<'_> {
            ElementRef { etype: ElementType(202), nodes: &[0, 1], tag: 1, parents: [None, None] }
        }
    }

    /// A mapper's `set_coords` is what the mesh reads while the guard
    /// lives; dropping it uninstalls the motion.
    #[test]
    fn installed_motion_moves_the_nodes() {
        let mesh = MovableMesh::new(&OneSegment);
        assert_eq!(mesh.coord(1), [1.0, 0.0, 0.0]);
        {
            let _guard = mesh.install();
            let current = motion::install(None).unwrap();
            current.set_coords(&[[0.0; 3], [2.0, 0.5, 0.0]]);
            motion::install(Some(current));
            assert_eq!(mesh.coord(1), [2.0, 0.5, 0.0]);
        }
        assert!(motion::install(None).is_none());
    }
}
