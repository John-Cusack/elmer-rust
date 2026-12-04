//! The runner's node coordinates for `DisplaceMesh` in DefaultInitialize
//! (DefUtils.F90:3923-3952): `Displace Mesh At Init` moves the mesh by the
//! solution for the n-t setup and moves it back. The runner owns the
//! coordinates and installs a [`NodeMover`] for the solvers of its thread,
//! as the mortar contact and StressSolve's `Displace Mesh` do.

use std::cell::RefCell;
use std::sync::Arc;

/// Replaces every node coordinate of the mesh the solvers read.
pub type NodeMover = Arc<dyn Fn(&[[f64; 3]])>;

thread_local! {
    static MOVER: RefCell<Option<NodeMover>> = const { RefCell::new(None) };
}

/// Installs the runner's node mover for the solvers run on this thread,
/// returning the previous one.
pub fn install_node_mover(m: Option<NodeMover>) -> Option<NodeMover> {
    MOVER.with(|c| std::mem::replace(&mut *c.borrow_mut(), m))
}

pub(crate) fn mover() -> Option<NodeMover> {
    MOVER.with(|c| c.borrow().clone())
}

/// `DisplaceMesh(Mesh, Update, sgn, Perm, DOFs)` without `UpdateDirs`:
/// `x(i) += sgn * Update(DOFs*(Perm(i)-1)+j)` for the first `min(DOFs, 3)`
/// coordinates of every node with a dof.
pub(crate) fn displaced(coords: &[[f64; 3]], update: &[f64], sgn: f64, perm: &[u32], dofs: usize) -> Vec<[f64; 3]> {
    let mut out = coords.to_vec();
    for (i, x) in out.iter_mut().enumerate().take(perm.len()) {
        let k = perm[i];
        if k == elmer_core::NO_DOF {
            continue;
        }
        let k = dofs * k as usize;
        for (d, xd) in x.iter_mut().enumerate().take(dofs.min(3)) {
            *xd += sgn * update[k + d];
        }
    }
    out
}
