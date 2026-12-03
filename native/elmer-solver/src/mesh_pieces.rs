//! `CalculateMeshPieces` (MeshBasics.F90:6567) in its node mode, as
//! ElmerSolver.F90:2756 runs it on the model's mesh after the `Before All`
//! solvers when the Simulation has `Calculate Mesh Pieces` or `Desired Mesh
//! Pieces`.
//!
//! Elmer numbers the nodes of the bulk elements 1, 2, ... in node order,
//! lowers each element's nodes to their least number until nothing changes,
//! and renumbers the surviving numbers in the order their first node comes.
//! That leaves each connected set of bulk nodes the rank of its first node
//! among the sets, and 0 on the nodes of no bulk element: the labels below,
//! from a union-find.

use elmer_core::{ElemId, FieldKind, Logger, MeshView, NO_DOF};

use crate::error::SolverError;
use crate::variable::{Variable, VariableStore};

const CALLER: &str = "CalculateMeshPieces";

/// Each node's piece (1-based; 0 off the bulk elements) and the number of
/// pieces.
pub(crate) fn mesh_pieces(mesh: &dyn MeshView) -> (Vec<u32>, usize) {
    let n = mesh.n_nodes();
    let mut parent: Vec<u32> = vec![NO_DOF; n];
    fn root(parent: &mut [u32], mut i: u32) -> u32 {
        while parent[i as usize] != i {
            let up = parent[parent[i as usize] as usize];
            parent[i as usize] = up;
            i = up;
        }
        i
    }
    for t in 0..mesh.n_bulk() {
        let nodes = mesh.element(ElemId(t as u32)).nodes;
        for &a in nodes {
            if parent[a as usize] == NO_DOF {
                parent[a as usize] = a;
            }
        }
        let Some(&first) = nodes.first() else { continue };
        for &b in &nodes[1..] {
            let (ra, rb) = (root(&mut parent, first), root(&mut parent, b));
            if ra != rb {
                parent[ra.max(rb) as usize] = ra.min(rb);
            }
        }
    }
    let mut label = vec![0u32; n];
    let mut pieces = 0;
    let mut piece = vec![0u32; n];
    for i in 0..n {
        if parent[i] == NO_DOF {
            continue;
        }
        let r = root(&mut parent, i as u32) as usize;
        if label[r] == 0 {
            pieces += 1;
            label[r] = pieces as u32;
        }
        piece[i] = label[r];
    }
    (piece, pieces)
}

/// `CalculateMeshPieces(CurrentModel % Mesh)`: the check against `Desired
/// Mesh Pieces`, else the nodal variable `Mesh Piece` when there are several.
pub(crate) fn calculate_mesh_pieces(
    mesh: &dyn MeshView,
    desired: Option<i32>,
    parallel: bool,
    vars: &mut VariableStore,
    log: &dyn Logger,
) -> Result<(), SolverError> {
    if parallel {
        log.warn(CALLER, "Implemented only for serial meshes!");
    }
    let (piece, pieces) = mesh_pieces(mesh);
    let off = piece.iter().filter(|&&p| p == 0).count();
    if off > 0 {
        log.info(CALLER, &format!("Number of non-body nodes in mesh is {off}"), 5);
    }
    log.info(CALLER, &format!("Number of separate pieces in mesh is {pieces}"), 5);
    if let Some(d) = desired {
        if d as usize == pieces {
            log.info(CALLER, &format!("Number of pieces agree with the requested {d}"), 4);
            return Ok(());
        }
        return Err(SolverError::fatal(CALLER, format!("Number of pieces differ from the requested {d}")));
    }
    if pieces == 1 {
        return Ok(());
    }
    let values = piece.iter().map(|&p| p as f64).collect();
    match vars.get_mut("mesh piece") {
        Some(v) if v.perm.is_none() && v.values.len() == piece.len() => v.values = values,
        Some(_) => return Err(SolverError::Unsupported("Calculate Mesh Pieces: an existing Mesh Piece variable".into())),
        None => {
            vars.add(Variable::new("Mesh Piece", FieldKind::Nodal, 1, None, values))?;
        }
    }
    log.info(CALLER, "Creating variable showing the non-connected domains: mesh piece", 5);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ElementRef, ElementType};

    struct Lines(Vec<[u32; 2]>, usize);
    impl MeshView for Lines {
        fn dim(&self) -> usize {
            1
        }
        fn n_nodes(&self) -> usize {
            self.1
        }
        fn coord(&self, _: u32) -> [f64; 3] {
            [0.0; 3]
        }
        fn n_bulk(&self) -> usize {
            self.0.len()
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> ElementRef<'_> {
            ElementRef { etype: ElementType(202), nodes: &self.0[e.0 as usize], tag: 1, parents: [None, None] }
        }
    }

    #[test]
    fn pieces_are_numbered_by_their_first_node_and_loose_nodes_get_zero() {
        // Nodes 0-3-5 and 1-2-6 (joined late, from the high end), 4 alone.
        let mesh = Lines(vec![[5, 3], [6, 2], [0, 5], [2, 1]], 7);
        assert_eq!(mesh_pieces(&mesh), (vec![1, 2, 2, 1, 0, 1, 2], 2));
    }
}
