//! `Mesh Levels` on a partitioned mesh: `SplitMeshEqual` on every rank's
//! piece (`elmer-mesh-levels`), then the parallel information of the new
//! nodes, which Elmer derives in `SParEdgeNumbering` /
//! `SParFaceNumbering` (SParIterComm.F90:750, :1414).
//!
//! A new node sits at the midpoint of an old edge, the centre of an old
//! quadrilateral face, or the centre of an old element. It can be shared
//! only when all its parent nodes are shared, and only with ranks that hold
//! all of them; such a rank shares it exactly when it has the same edge or
//! face, which both sides recognise by the sorted global ids of the parent
//! nodes. The lowest holding rank owns the node. New global ids continue
//! after the largest old one: owners number their new nodes in local order,
//! rank by rank, and send the ids to the other holders. Each rank then puts
//! its new nodes in the order of their global ids, as SParGlobalNumbering
//! does.

use std::collections::HashMap;

use elmer_core::{MeshView, ParamMap, Params};
use elmer_dist::Exchange;
use elmer_mesh_levels::{split_mesh_equal, topology::find_mesh_edges, Mesh, MeshLevelsError};
use elmer_solver::SolverError;

use crate::mesh::{Elem, Nodes, ParMesh};

fn levels_err(e: MeshLevelsError) -> SolverError {
    match e {
        MeshLevelsError::Unsupported(m) => SolverError::Unsupported(m),
        MeshLevelsError::Invalid(m) => SolverError::fatal("LoadModel", m),
    }
}

/// The `Mesh Levels` keywords `elmer_mesh_levels::mesh_levels` refuses,
/// checked before any rank splits. Returns the number of splits.
pub fn splits(simulation: &ParamMap) -> Result<usize, SolverError> {
    let levels = simulation.integer("mesh levels").unwrap_or(1);
    if levels <= 1 {
        return Ok(0);
    }
    for key in ["split mesh quads", "increase element order", "constant stencil"] {
        if simulation.logical(key) == Some(true) {
            return Err(SolverError::Unsupported(format!("{key} on a refined mesh")));
        }
    }
    if simulation.logical("mesh keep grading") == Some(true) {
        return Err(SolverError::Unsupported("Mesh Keep Grading".into()));
    }
    Ok(levels as usize - 1)
}

/// FollowCurvedBoundary's collectives over the ranks, for the partition
/// whose nodes have the global ids `gids` and the holders `parts`.
struct RankReduce<'a> {
    ex: &'a dyn Exchange,
    gids: &'a [u64],
    parts: &'a [Vec<usize>],
}

impl elmer_run::follow::FitReduce for RankReduce<'_> {
    fn max(&self, v: &mut [f64]) {
        self.ex.max_f64(v);
    }

    fn parallel(&self) -> bool {
        self.ex.size() > 1
    }

    fn share_tags(&self, tags: &mut [bool]) {
        let (me, np) = (self.ex.rank(), self.ex.size());
        let mut send = vec![Vec::new(); np];
        for (k, _) in tags.iter().enumerate().filter(|(_, &t)| t) {
            for &r in self.parts[k].iter().filter(|&&r| r != me) {
                send[r].push(self.gids[k]);
            }
        }
        let got = self.ex.all_to_all_u64(&send);
        let local: HashMap<u64, usize> = self.gids.iter().enumerate().map(|(k, &g)| (g, k)).collect();
        for g in got.iter().flatten() {
            if let Some(&k) = local.get(g) {
                tags[k] = true;
            }
        }
    }
}

/// `FollowCurvedBoundary` of this rank's partition: LoadMesh2 calls it on
/// the loaded piece and SplitMeshEqual after each split, the circle fits
/// reduced over the ranks so that every rank fits the boundary's circle.
/// The p tetrahedra are first put in their `ConvertToACTetra` order and the
/// boundary elements in their p parents' (`AssignLocalNumber`), as
/// LoadMesh2 and SplitMeshEqual leave them, which fixes the edges the next
/// split numbers (as the serial run's `follow_levels`). Collective when a
/// BC has a `Follow` keyword.
pub fn follow(mesh: &mut ParMesh, model: &mut elmer_solver::Model, ex: &dyn Exchange) -> Result<(), SolverError> {
    if !elmer_run::follow::any_follow(&model.boundary_conditions) {
        return Ok(());
    }
    let mut m = Mesh::from_view(&*mesh);
    elmer_run::follow::ac_tetra(&mut m, model)?;
    elmer_run::follow::p_boundary_order(&mut m, model);
    let r = RankReduce { ex, gids: mesh.node_gids(), parts: mesh.node_parts() };
    elmer_run::follow::follow_curved_boundary_with(&mut m, model, &r)?;
    mesh.coords_mut().copy_from_slice(&m.coords);
    for (e, el) in m.elements.iter().enumerate() {
        mesh.element_nodes_mut(e).copy_from_slice(&el.nodes);
    }
    Ok(())
}

/// A partition split by [`discont`], and its `Mesh % DiscontPerm` when the
/// boundary was not doubled.
pub type DiscontPiece = (ParMesh, Option<Vec<u32>>);

/// `CreateDiscontMesh` (LoadMesh2) on this rank's partition, then
/// `EnlargeParallelInfo` (MeshBasics.F90:1314): a new node copies the
/// global number of the node it duplicates plus the largest global number
/// of any rank, and that node's neighbours. `None` when this rank's piece
/// is left as it is. Collective when a BC is discontinuous.
///
/// On a halo partitioning the nodes only halo elements touch are not
/// duplicated (`MarkHaloNodes`). Refused: DG or p solvers, whose element
/// numbering the new mesh does not carry.
pub fn discont(mesh: &ParMesh, model: &mut elmer_solver::Model, ex: &dyn Exchange) -> Result<Option<DiscontPiece>, SolverError> {
    const CALLER: &str = "CreateDiscontMesh";
    let bcs: Vec<&ParamMap> = model.boundary_conditions.iter().filter(|bc| bc.logical("discontinuous boundary") == Some(true)).collect();
    if bcs.is_empty() {
        return Ok(None);
    }
    if ex.size() > 1 {
        if bcs.iter().any(|bc| bc.get("discontinuous target bodies").is_none() && bc.get("discontinuous target body").is_none()) {
            return Err(SolverError::fatal(CALLER, "Please give > Discontinuous Target Bodies < on the BC!"));
        }
        let element_numbered = |p: &ParamMap| {
            p.logical("discontinuous galerkin") == Some(true) || p.string("element").is_some_and(|e| e.trim().to_ascii_lowercase().starts_with("p:"))
        };
        if model.solvers.iter().any(element_numbered) {
            return Err(SolverError::Unsupported("Discontinuous Boundary in parallel with DG or p element solvers".into()));
        }
    }
    // MarkHaloNodes: with halo bulk elements, the nodes none of the
    // partition's own bulk elements touch.
    let halo_nodes = mesh.halo_elements().filter(|h| h[..mesh.n_bulk()].iter().any(|&x| x)).and_then(|h| {
        let mut node = vec![true; mesh.n_nodes()];
        for e in (0..mesh.n_bulk()).filter(|&e| !h[e]) {
            for &j in mesh.element(elmer_core::ElemId(e as u32)).nodes {
                node[j as usize] = false;
            }
        }
        node.iter().any(|&x| x).then_some(node)
    });
    let local = elmer_run::case::discont_mesh(model, mesh, halo_nodes.as_deref());
    // Every rank learns whether any rank failed before the collectives.
    let mut failed = [if local.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut failed);
    let d = match local {
        Err(e) => return Err(e),
        Ok(_) if failed[0] != 0.0 => return Err(SolverError::fatal(CALLER, "another rank could not split its partition")),
        Ok(d) => d,
    };
    let gids = mesh.node_gids();
    let mut goffset = [gids.iter().copied().max().unwrap_or(0) as f64];
    ex.max_f64(&mut goffset);
    let goffset = goffset[0] as u64;
    let Some(d) = d else {
        // The holders' check below is collective: answer with nothing.
        let asked = ex.all_to_all_u64(&vec![Vec::new(); ex.size()]);
        let answers: Vec<Vec<u64>> = asked.iter().map(|q| vec![0; q.len()]).collect();
        ex.all_to_all_u64(&answers);
        return Ok(None);
    };
    let n0 = gids.len();
    let n1 = d.mesh.coords.len();
    let mut gid: Vec<u64> = gids.to_vec();
    let mut parts: Vec<Vec<usize>> = mesh.node_parts().to_vec();
    gid.resize(n1, 0);
    parts.resize(n1, vec![mesh.rank()]);
    for (i, &k) in d.copies.iter().enumerate().take(n0) {
        if k > 0 {
            let j = n0 + k as usize - 1;
            gid[j] = gids[i] + goffset;
            parts[j] = mesh.node_parts()[i].clone();
        }
    }
    if gid[n0..].contains(&0) {
        return Err(SolverError::fatal(CALLER, "a new node that copies no node"));
    }
    // A neighbour of the original that did not duplicate the node has no
    // copy: it is dropped from the copy's holders (its owner stays first).
    let me = mesh.rank();
    let mut ask = vec![Vec::new(); ex.size()];
    for j in n0..n1 {
        for &r in parts[j].iter().filter(|&&r| r != me) {
            ask[r].push(gid[j]);
        }
    }
    let asked = ex.all_to_all_u64(&ask);
    let mine: std::collections::HashSet<u64> = gid[n0..].iter().copied().collect();
    let answers: Vec<Vec<u64>> = asked.iter().map(|q| q.iter().map(|g| u64::from(mine.contains(g))).collect()).collect();
    let got = ex.all_to_all_u64(&answers);
    let mut has: std::collections::HashSet<(usize, u64)> = std::collections::HashSet::new();
    for (r, yes) in got.iter().enumerate() {
        for (&g, &y) in ask[r].iter().zip(yes) {
            if y == 1 {
                has.insert((r, g));
            }
        }
    }
    for j in n0..n1 {
        let g = gid[j];
        parts[j].retain(|&r| r == me || has.contains(&(r, g)));
    }
    let nodes = Nodes { coords: d.mesh.coords.clone(), gid, parts };
    let elems = d.mesh.elements.iter().map(|e| Elem { etype: e.etype, nodes: e.nodes.clone(), tag: e.tag, parents: e.parents }).collect();
    let mut new = ParMesh::new(mesh.rank(), mesh.n_parts(), d.mesh.dim, nodes, elems, d.mesh.n_bulk);
    if !mesh.element_gids().is_empty() && mesh.element_gids().len() + d.element_copies.len() != d.mesh.elements.len() {
        return Err(SolverError::fatal(CALLER, "the new mesh's elements are not the old ones and their copies"));
    }
    new.inherit_element_ids(mesh, &d.element_copies);
    // `Mesh % DiscontPerm` only when the boundary was not doubled.
    Ok(Some((new, d.discont_mesh.then_some(d.perm))))
}

/// The old nodes each new node of `split_mesh_equal(old)` averages, in the
/// split's numbering: edges, quadrilateral faces, 404/808 centres.
fn new_node_parents(old: &Mesh) -> Result<Vec<Vec<u32>>, SolverError> {
    let topo = find_mesh_edges(old).map_err(levels_err)?;
    let mut parents: Vec<Vec<u32>> = topo.edges.iter().map(|e| e.to_vec()).collect();
    parents.extend(topo.faces.iter().filter(|f| f.len() == 4).cloned());
    parents.extend(old.bulk().iter().filter(|e| matches!(e.etype.family(), 4 | 8)).map(|e| e.nodes.clone()));
    Ok(parents)
}

/// Message layout of a key list: `len, gid_1 .. gid_len` per key.
fn push_key(buf: &mut Vec<u64>, key: &[u64]) {
    buf.push(key.len() as u64);
    buf.extend_from_slice(key);
}

fn keys(buf: &[u64]) -> Vec<&[u64]> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < buf.len() {
        let n = buf[i] as usize;
        out.push(&buf[i + 1..i + 1 + n]);
        i += 1 + n;
    }
    out
}

/// The rank-local split and the parents of its new nodes, checked against
/// the coordinates the split gave them.
fn local_split(old: &Mesh, mesh: &ParMesh) -> Result<(Vec<Vec<u32>>, Mesh), SolverError> {
    let parents = new_node_parents(old)?;
    let new = split_mesh_equal(mesh).map_err(levels_err)?;
    let n_old = old.coords.len();
    if new.coords.len() != n_old + parents.len() {
        return Err(SolverError::fatal(
            "SplitMeshEqual",
            format!("{} new nodes, {} parent sets", new.coords.len() - n_old, parents.len()),
        ));
    }
    // The split averages the parents the same way (sum from zero, divide).
    for (k, p) in parents.iter().enumerate() {
        let c = new.coords[n_old + k];
        let mean = |d: usize| p.iter().fold(0.0, |s, &n| s + old.coords[n as usize][d]) / p.len() as f64;
        if c != [mean(0), mean(1), mean(2)] {
            return Err(SolverError::fatal("SplitMeshEqual", format!("new node {} is not its parents' centre", n_old + k + 1)));
        }
    }
    Ok((parents, new))
}

/// One `SplitMeshEqual` of a partitioned mesh, with global ids, holders and
/// owners for the new nodes. Collective.
pub fn split(mesh: &ParMesh, ex: &dyn Exchange) -> Result<ParMesh, SolverError> {
    let (me, np) = (ex.rank(), ex.size());
    let old = Mesh::from_view(mesh);
    let local = local_split(&old, mesh);
    // Every rank learns whether any rank failed before the collectives.
    let mut failed = [if local.is_err() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut failed);
    let (parents, new) = match local {
        Err(e) => return Err(e),
        Ok(_) if failed[0] != 0.0 => return Err(SolverError::fatal("SplitMeshEqual", "another rank could not split its partition")),
        Ok(v) => v,
    };

    let gids = mesh.node_gids();
    let holders = mesh.node_parts();
    // Ranks other than this one that hold every parent, and the sorted
    // parent gids, of each new node.
    let candidates: Vec<Vec<usize>> = parents
        .iter()
        .map(|p| {
            let mut c: Vec<usize> = holders[p[0] as usize].iter().copied().filter(|&r| r != me).collect();
            for &n in &p[1..] {
                c.retain(|r| holders[n as usize].contains(r));
            }
            c.sort_unstable();
            c
        })
        .collect();
    let key_of = |k: usize| {
        let mut key: Vec<u64> = parents[k].iter().map(|&n| gids[n as usize]).collect();
        key.sort_unstable();
        key
    };
    let mut by_key: HashMap<Vec<u64>, usize> = HashMap::new();
    let mut ask: Vec<Vec<u64>> = vec![Vec::new(); np];
    let mut asked_for: Vec<Vec<usize>> = vec![Vec::new(); np];
    for (k, c) in candidates.iter().enumerate() {
        if c.is_empty() {
            continue;
        }
        let key = key_of(k);
        for &r in c {
            push_key(&mut ask[r], &key);
            asked_for[r].push(k);
        }
        by_key.insert(key, k);
    }

    // Does the asking rank's edge or face exist here too?
    let asked = ex.all_to_all_u64(&ask);
    let answers: Vec<Vec<u64>> = asked
        .iter()
        .enumerate()
        .map(|(r, buf)| {
            keys(buf)
                .into_iter()
                .map(|key| u64::from(by_key.get(key).is_some_and(|&k| candidates[k].contains(&r))))
                .collect()
        })
        .collect();
    let got = ex.all_to_all_u64(&answers);
    let mut node_parts: Vec<Vec<usize>> = vec![vec![me]; parents.len()];
    for (r, yes) in got.iter().enumerate() {
        for (&k, &y) in asked_for[r].iter().zip(yes) {
            if y == 1 {
                node_parts[k].push(r);
            }
        }
    }
    for p in &mut node_parts {
        p.sort_unstable();
    }

    // Owners number their new nodes after the largest old id.
    let mut top = [gids.iter().copied().max().unwrap_or(0) as f64];
    ex.max_f64(&mut top);
    let mut counts = vec![0.0; np];
    counts[me] = node_parts.iter().filter(|p| p[0] == me).count() as f64;
    ex.sum_f64(&mut counts);
    let mut next = top[0] as u64 + counts[..me].iter().sum::<f64>() as u64 + 1;
    let mut new_gid = vec![0u64; parents.len()];
    for (k, p) in node_parts.iter().enumerate() {
        if p[0] == me {
            new_gid[k] = next;
            next += 1;
        }
    }
    // The other holders ask the owner for the id.
    let mut req: Vec<Vec<u64>> = vec![Vec::new(); np];
    let mut req_for: Vec<Vec<usize>> = vec![Vec::new(); np];
    for (k, p) in node_parts.iter().enumerate() {
        if p[0] != me {
            push_key(&mut req[p[0]], &key_of(k));
            req_for[p[0]].push(k);
        }
    }
    let reqs = ex.all_to_all_u64(&req);
    let mut missing = None;
    let replies: Vec<Vec<u64>> = reqs
        .iter()
        .map(|buf| {
            keys(buf)
                .into_iter()
                .map(|key| match by_key.get(key) {
                    Some(&k) if node_parts[k][0] == me => new_gid[k],
                    _ => {
                        missing.get_or_insert_with(|| format!("asked for the id of a new node with parents {key:?}"));
                        0
                    }
                })
                .collect()
        })
        .collect();
    let ids = ex.all_to_all_u64(&replies);
    for (r, v) in ids.iter().enumerate() {
        for (&k, &g) in req_for[r].iter().zip(v) {
            new_gid[k] = g;
        }
    }
    let mut bad = [if missing.is_some() { 1.0 } else { 0.0 }];
    ex.max_f64(&mut bad);
    if bad[0] != 0.0 {
        return Err(SolverError::fatal("SParEdgeNumbering", missing.unwrap_or_else(|| "another rank lost a new node".into())));
    }

    // SParGlobalNumbering ends by putting the new nodes in the order of
    // their global ids (`SortI` of `GlobalDOFs(n:)` and `SwapNodes`), the
    // elements following them (`Reorder`).
    let n_old = gids.len();
    let mut order: Vec<usize> = (0..new_gid.len()).collect();
    order.sort_by_key(|&k| new_gid[k]);
    let mut position = vec![0usize; new_gid.len()];
    for (pos, &k) in order.iter().enumerate() {
        position[k] = pos;
    }
    let renumber = |n: u32| -> u32 {
        let n = n as usize;
        if n < n_old {
            n as u32
        } else {
            (n_old + position[n - n_old]) as u32
        }
    };
    let coords: Vec<[f64; 3]> =
        new.coords[..n_old].iter().copied().chain(order.iter().map(|&k| new.coords[n_old + k])).collect();
    let nodes = Nodes {
        coords,
        gid: gids.iter().copied().chain(order.iter().map(|&k| new_gid[k])).collect(),
        parts: holders.iter().cloned().chain(order.iter().map(|&k| node_parts[k].clone())).collect(),
    };
    let elems = new
        .elements
        .iter()
        .map(|e| Elem { etype: e.etype, nodes: e.nodes.iter().map(|&n| renumber(n)).collect(), tag: e.tag, parents: e.parents })
        .collect();
    Ok(ParMesh::new(me, mesh.n_parts(), new.dim, nodes, elems, new.n_bulk))
}
