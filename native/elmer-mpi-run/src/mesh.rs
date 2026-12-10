//! [`ParMesh`]: one rank's piece of an ElmerGrid partitioning as the
//! [`MeshView`] the solver assembles on, with the global id and owner of
//! every local node.
//!
//! Local nodes keep their partition-file order, as Elmer reads them, so the
//! bandwidth optimisation gives Elmer's per-partition `Perm`. The first rank
//! in a node's `part.K.shared` list owns it ([`ParMesh::owned_nodes`]).

use std::path::Path;

use elmer_core::{ElemId, ElementRef, MeshView};
use elmer_dist::Exchange;
use elmer_mpi::{PartError, PartitionMesh};

pub(crate) struct Elem {
    pub(crate) etype: elmer_core::ElementType,
    pub(crate) nodes: Vec<u32>,
    pub(crate) tag: i32,
    pub(crate) parents: [Option<ElemId>; 2],
}

/// One rank's mesh: owned bulk elements, then the boundary elements.
pub struct ParMesh {
    rank: usize,
    n_parts: usize,
    dim: usize,
    coords: Vec<[f64; 3]>,
    node_gid: Vec<u64>,
    /// Ranks holding each node; the first owns it.
    node_parts: Vec<Vec<usize>>,
    node_owner: Vec<usize>,
    elems: Vec<Elem>,
    n_bulk: usize,
    /// Global id (`GElementIndex`) and owning partition (`PartIndex`) of
    /// every element, bulk then boundary; empty for a serial mesh.
    elem_gid: Vec<u64>,
    elem_owner: Vec<usize>,
    /// [`MeshView::edge_order`] ([`crate::edges`]).
    edge_keys: Option<Vec<u64>>,
    /// [`MeshView::face_order`] ([`crate::faces`]).
    face_keys: Option<Vec<u64>>,
    /// The last `n_imported` elements came from other partitions
    /// ([`ParMesh::radiation_distribute`]); they are not halo elements.
    n_imported: usize,
}

/// Node data in local order.
pub(crate) struct Nodes {
    pub(crate) coords: Vec<[f64; 3]>,
    pub(crate) gid: Vec<u64>,
    pub(crate) parts: Vec<Vec<usize>>,
}

impl ParMesh {
    /// One rank's mesh over `nodes` in their given order.
    pub(crate) fn new(rank: usize, n_parts: usize, dim: usize, nodes: Nodes, elems: Vec<Elem>, n_bulk: usize) -> Self {
        let node_owner = nodes.parts.iter().map(|p| p[0]).collect();
        ParMesh {
            rank,
            n_parts,
            dim,
            coords: nodes.coords,
            node_gid: nodes.gid,
            node_parts: nodes.parts,
            node_owner,
            elems,
            n_bulk,
            elem_gid: Vec::new(),
            edge_keys: None,
            face_keys: None,
            elem_owner: Vec::new(),
            n_imported: 0,
        }
    }

    /// Rank `rank` of `<mesh_dir>/partitioning.<n_parts>`, coordinates
    /// multiplied by `scale` (`Coordinate Scaling`). Halo elements
    /// (`ElmerGrid -halo`) are kept, marked by [`ParMesh::halo_elements`]:
    /// no solver assembles them, a DG solver numbers their DG nodes.
    pub fn read(mesh_dir: &Path, rank: usize, n_parts: usize, scale: f64) -> Result<Self, String> {
        let part = PartitionMesh::read(mesh_dir, rank, n_parts).map_err(|e: PartError| e.to_string())?;
        Ok(Self::from_partition(&part, scale))
    }

    /// The elements (bulk then boundary) of another partition, `None` when
    /// every element is this rank's.
    pub fn halo_elements(&self) -> Option<Vec<bool>> {
        let local = self.elem_owner.len() - self.n_imported;
        let h: Vec<bool> = self.elem_owner.iter().enumerate().map(|(e, &o)| e < local && o != self.rank).collect();
        h.iter().any(|&x| x).then_some(h)
    }

    /// Sets [`MeshView::edge_order`].
    pub fn set_edge_order(&mut self, keys: Vec<u64>) {
        self.edge_keys = Some(keys);
    }

    /// Sets [`MeshView::face_order`].
    pub fn set_face_order(&mut self, keys: Vec<u64>) {
        self.face_keys = Some(keys);
    }

    /// Global element ids (`GElementIndex`), bulk then boundary.
    /// Gives the elements of a mesh made from `from` (its elements in their
    /// order, then copies of the elements `copies` names) their global ids
    /// and owners: a copy keeps its original's.
    pub(crate) fn inherit_element_ids(&mut self, from: &ParMesh, copies: &[u32]) {
        if from.elem_gid.is_empty() {
            return;
        }
        let pick = |i: usize| (from.elem_gid[i], from.elem_owner[i]);
        (self.elem_gid, self.elem_owner) = (0..from.elem_gid.len()).chain(copies.iter().map(|&c| c as usize)).map(pick).unzip();
    }

    pub fn element_gids(&self) -> &[u64] {
        &self.elem_gid
    }

    /// Owning partition of every element, bulk then boundary.
    pub fn element_owners(&self) -> &[usize] {
        &self.elem_owner
    }

    /// The whole mesh DB in `mesh_dir` as the only rank's piece, as
    /// `ElmerSolver_mpi` reads it at np=1: every node owned, global id
    /// `index + 1`.
    pub fn read_serial(mesh_dir: &Path, scale: f64) -> Result<Self, String> {
        let dir = mesh_dir.to_str().ok_or("non-UTF-8 mesh path")?;
        let mesh = elmer_mesh::load(dir).map_err(|e| format!("{dir}: {e:?}"))?;
        Ok(Self::from_view(&elmer_mesh::adapters::MeshViewAdapter::new(&mesh), scale))
    }

    /// One rank holding all of `view`.
    pub fn from_view(view: &dyn MeshView, scale: f64) -> Self {
        let n = view.n_nodes();
        let nodes = Nodes {
            coords: (0..n).map(|i| view.coord(i as u32).map(|c| scale * c)).collect(),
            gid: (1..=n as u64).collect(),
            parts: vec![vec![0]; n],
        };
        Self::new(0, 1, view.dim(), nodes, elems_of(view), view.n_bulk())
    }

    /// Rank `rank` of `np`'s slice of an extruded mesh (`MeshExtrudeSlices`,
    /// MeshExtrusion.F90:1263-1407): node `j` of local layer `i` is global
    /// node `(first_layer + i) * n + j`; the bottom layer of a rank past the
    /// first is shared with the rank below and the top layer of a rank
    /// before the last with the rank above, the upper rank owning both. Bulk
    /// element `j` of local layer `i` is global element `(first_layer + i) *
    /// nb + j` (MeshExtrusion.F90:1397-1404). The boundary elements get no
    /// `GElementIndex` there; they are given 0, and [`elmer_run::case::extrude_slice`]
    /// refuses radiation, which orders boundary elements by it. Every element
    /// is this rank's.
    pub fn from_slice(slice: &elmer_run::case::ExtrudedSlice, rank: usize, np: usize) -> Self {
        let m = &slice.mesh;
        let (n, nb, nl) = (slice.base_nodes, slice.base_bulk, slice.layers);
        let first = slice.first_layer as u64;
        let mut gid = Vec::with_capacity(m.coords.len());
        let mut parts = Vec::with_capacity(m.coords.len());
        for i in 0..=nl {
            for j in 0..n {
                gid.push((first + i as u64) * n as u64 + j as u64 + 1);
                parts.push(if i == 0 && rank > 0 {
                    vec![rank, rank - 1]
                } else if i == nl && rank + 1 < np {
                    vec![rank + 1, rank]
                } else {
                    vec![rank]
                });
            }
        }
        let nodes = Nodes { coords: m.coords.clone(), gid, parts };
        let elems: Vec<Elem> = m
            .elements
            .iter()
            .map(|e| Elem { etype: e.etype, nodes: e.nodes.clone(), tag: e.tag, parents: e.parents })
            .collect();
        let mut out = Self::new(rank, np, m.dim, nodes, elems, m.n_bulk);
        out.elem_gid = (0..m.elements.len())
            .map(|e| if e < m.n_bulk { (first + (e / nb) as u64) * nb as u64 + (e % nb) as u64 + 1 } else { 0 })
            .collect();
        out.elem_owner = vec![rank; m.elements.len()];
        out
    }

    /// Rank `rank`'s piece of the serial mesh `self` partitioned by `part`
    /// (`Mesh % RePartition`, 1-based, bulk then boundary), as
    /// `RedistributeMesh` (MeshPartition.F90:2084-2182) builds it from the
    /// pieces rank 0 sends (no halo):
    /// - a boundary element without a partition takes its left parent's,
    ///   else its right parent's (PackMeshPieces);
    /// - the elements are the partition's, bulk then boundary, in serial
    ///   order, `GElementIndex` the serial index; a boundary element's
    ///   parents are its serial parents that are this rank's
    ///   (UnpackMeshPieces);
    /// - the nodes are those of the partition's elements (rank 0's own piece
    ///   counts its boundary elements, a received piece its bulk elements),
    ///   numbered in serial order, `GlobalDOFs` the serial index
    ///   (LocalNumberingMeshPieces);
    /// - a node in the bulk elements of several partitions
    ///   (UpdateInterfaceNodeCandidates) is shared by the ranks holding it,
    ///   in rank order, the lowest owning it (FindRepartitionInterfaces: the
    ///   ranks holding a node touch, so the bounding-box test of
    ///   FindMeshNeighboursGeometric keeps them).
    pub(crate) fn redistributed(&self, part: &[i32], rank: usize, np: usize) -> Result<Self, String> {
        let (n, nb, ne) = (self.coords.len(), self.n_bulk, self.elems.len());
        if part.len() != ne {
            return Err(format!("{} partitions for {ne} elements", part.len()));
        }
        let mut part = part.to_vec();
        for t in nb..ne {
            if part[t] <= 0 {
                let [l, r] = self.elems[t].parents;
                let p = l.or(r).ok_or("Boundary element lacking parent info")?;
                part[t] = part[p.0 as usize];
            }
        }
        if let Some(&p) = part.iter().find(|&&p| p > np as i32) {
            return Err(format!("Partition number exceeds process number: {p}"));
        }
        // The ranks holding each node, and the interface candidates.
        let mut holders: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut first = vec![0i32; n];
        let mut iface = vec![false; n];
        for (t, e) in self.elems.iter().enumerate() {
            let p = part[t];
            if p <= 0 || (t >= nb && p != 1) {
                continue;
            }
            for &k in &e.nodes {
                let k = k as usize;
                if t < nb {
                    if first[k] == 0 {
                        first[k] = p;
                    } else if first[k] != p {
                        iface[k] = true;
                    }
                }
                let r = (p - 1) as usize;
                if !holders[k].contains(&r) {
                    holders[k].push(r);
                }
            }
        }
        let mine = |t: usize| part[t] == rank as i32 + 1;
        let mut local = vec![u32::MAX; n];
        for k in 0..n {
            if holders[k].contains(&rank) {
                local[k] = 0;
            }
        }
        let (mut coords, mut gid, mut parts) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..n {
            if local[k] == u32::MAX {
                continue;
            }
            local[k] = coords.len() as u32;
            coords.push(self.coords[k]);
            gid.push(k as u64 + 1);
            let mut h = if iface[k] { holders[k].clone() } else { vec![rank] };
            h.sort_unstable();
            parts.push(h);
        }
        let mut elem_local = vec![None; nb];
        let mut ids = Vec::new();
        for t in (0..ne).filter(|&t| mine(t)) {
            if t < nb {
                elem_local[t] = Some(ElemId(ids.len() as u32));
            }
            ids.push(t);
        }
        let n_bulk = ids.iter().filter(|&&t| t < nb).count();
        let mut elems = Vec::with_capacity(ids.len());
        for &t in &ids {
            let e = &self.elems[t];
            let nodes = e
                .nodes
                .iter()
                .map(|&k| match local[k as usize] {
                    u32::MAX => Err(format!("element {} has a node of no bulk element of its partition", t + 1)),
                    l => Ok(l),
                })
                .collect::<Result<Vec<u32>, String>>()?;
            let parents = e.parents.map(|p| p.and_then(|p| elem_local.get(p.0 as usize).copied().flatten()));
            if t >= nb && parents.iter().all(Option::is_none) {
                return Err(format!("No parent for boundary element: {}", t + 1));
            }
            elems.push(Elem { etype: e.etype, nodes, tag: e.tag, parents });
        }
        let mut out = Self::new(rank, np, self.dim, Nodes { coords, gid, parts }, elems, n_bulk);
        out.elem_gid = ids.iter().map(|&t| t as u64 + 1).collect();
        out.elem_owner = vec![rank; ids.len()];
        Ok(out)
    }

    /// `MeshExtrude` (MeshExtrusion.F90:425-1121) of this rank's piece
    /// `self` as `out` ([`elmer_run::case::extrude_partition`]), with its
    /// `ParallelInfo`: node `j` of layer `i` keeps the holders of `j` and is
    /// global node `GlobalDOFs(j) + i * gnodes`, `gnodes` the nodes the ranks
    /// own; bulk element `j` of layer `i` is global element
    /// `GElementIndex(j) + i * gelements`, `gelements` the bulk elements the
    /// ranks own. A side
    /// boundary and a plane element copy the old element (`Elem_out =
    /// Elem_in`), its global number and partition included. `kept` are the
    /// old boundary elements with a BC, the ones extruded. Collective.
    pub(crate) fn extruded(&self, comm: &dyn elmer_core::Communicator, out: &elmer_mesh_levels::Mesh, layers: usize, kept: &[usize]) -> Result<Self, String> {
        let (n, nb) = (self.coords.len(), self.n_bulk);
        let mut g = [
            self.node_owner.iter().filter(|&&o| o == self.rank).count() as f64,
            self.elem_owner[..self.elem_owner.len().min(nb)].iter().filter(|&&o| o == self.rank).count() as f64,
        ];
        if !self.elem_gid.is_empty() {
            comm.sum_f64(&mut g);
        } else {
            g = [n as f64, nb as f64];
        }
        let (gnodes, gelements) = (g[0] as u64, g[1] as u64);
        let mut gid = Vec::with_capacity(out.coords.len());
        let mut parts = Vec::with_capacity(out.coords.len());
        for i in 0..=layers as u64 {
            gid.extend(self.node_gid.iter().map(|&g| g + i * gnodes));
            parts.extend(self.node_parts.iter().cloned());
        }
        if gid.len() != out.coords.len() {
            return Err(format!("MeshExtrude: {} nodes for {} layers of {n}", out.coords.len(), layers + 1));
        }
        let n_planes = out.elements.len() - out.n_bulk - layers * kept.len();
        if out.n_bulk != layers * nb || !n_planes.is_multiple_of(nb.max(1)) {
            return Err("MeshExtrude: the extruded elements do not match the partition".into());
        }
        let nodes = Nodes { coords: out.coords.clone(), gid, parts };
        let elems = out
            .elements
            .iter()
            .map(|e| Elem { etype: e.etype, nodes: e.nodes.clone(), tag: e.tag, parents: e.parents })
            .collect();
        let mut m = Self::new(self.rank, self.n_parts, out.dim, nodes, elems, out.n_bulk);
        if !self.elem_gid.is_empty() {
            let bulk = (0..layers as u64).flat_map(|i| (0..nb).map(move |j| (i, j))).map(|(i, j)| (self.elem_gid[j] + i * gelements, self.elem_owner[j]));
            let sides = (0..layers).flat_map(|_| kept.iter().map(|&b| (self.elem_gid[nb + b], self.elem_owner[nb + b])));
            let planes = (0..n_planes).map(|k| (self.elem_gid[k % nb], self.elem_owner[k % nb]));
            (m.elem_gid, m.elem_owner) = bulk.chain(sides).chain(planes).unzip();
        }
        Ok(m)
    }

    /// [`ParMesh::read`] from an already read partition without halo
    /// elements.
    pub fn from_partition(part: &PartitionMesh, scale: f64) -> Self {
        let rank = part.rank();
        let n = part.n_nodes();
        let mut parts = vec![vec![rank]; n];
        for s in part.shared() {
            parts[s.local as usize] = s.parts.clone();
        }
        let nodes = Nodes {
            coords: (0..n).map(|i| part.coord(i as u32).map(|c| scale * c)).collect(),
            gid: part.node_gids().to_vec(),
            parts,
        };
        let mut m = Self::new(rank, part.n_parts(), part.dim(), nodes, elems_of(part), part.n_bulk());
        let all = part.bulk_elements().iter().chain(part.boundary_elements());
        (m.elem_gid, m.elem_owner) = all.map(|e| (e.gid, e.owner)).unzip();
        m
    }

    pub fn rank(&self) -> usize {
        self.rank
    }

    pub fn n_parts(&self) -> usize {
        self.n_parts
    }

    /// Global (1-based, as in the mesh files) id of every local node.
    /// The node coordinates, to move (FollowCurvedBoundary).
    pub(crate) fn coords_mut(&mut self) -> &mut [[f64; 3]] {
        &mut self.coords
    }

    /// Element `e`'s nodes, to reorder (ConvertToACTetra).
    pub(crate) fn element_nodes_mut(&mut self, e: usize) -> &mut [u32] {
        &mut self.elems[e].nodes
    }

    pub fn node_gids(&self) -> &[u64] {
        &self.node_gid
    }

    /// Owning rank of every local node.
    pub fn node_owners(&self) -> &[usize] {
        &self.node_owner
    }

    /// Ranks holding each local node (this one included); the first owns it.
    pub fn node_parts(&self) -> &[Vec<usize>] {
        &self.node_parts
    }

    /// Whether this rank owns each local node.
    pub fn owned_nodes(&self) -> Vec<bool> {
        self.node_owner.iter().map(|&o| o == self.rank).collect()
    }

    /// Bulk and boundary element types present.
    pub fn element_types(&self) -> std::collections::BTreeSet<u16> {
        self.elems.iter().map(|e| e.etype.0).collect()
    }

    /// `RadiationParallelMeshDistribute` (MeshBasics.F90:1411-1771): every
    /// radiating boundary element of the other partitions, with its nodes,
    /// is appended to this one, so that each rank sees the whole radiation
    /// surface. `radiating(tag)` is `RadiationCheck` of a boundary element's
    /// condition. Collective.
    ///
    /// * The nodes of this rank's radiating elements become shared with
    ///   every rank (`NeighbourList` = this rank, then the others).
    /// * A received node already here gains the sender and this rank among
    ///   its holders; a new one is appended, held by the sender and this
    ///   rank. A received element keeps the sender as owner (`PartIndex`)
    ///   and its global id, without parents.
    /// * Each radiating node is then owned by the owner of the radiating
    ///   element with the largest global id touching it.
    ///
    /// Returns the imported elements' flags (bulk then boundary).
    pub fn radiation_distribute(&mut self, ex: &dyn Exchange, radiating: &dyn Fn(i32) -> bool) -> Vec<bool> {
        let (np, me) = (self.n_parts, self.rank);
        let mut imported = vec![false; self.elems.len()];
        if np <= 1 || ex.size() <= 1 {
            return imported;
        }
        let nb = self.n_bulk;
        let n_nodes = self.coords.len();
        let own: Vec<usize> = (nb..self.elems.len()).filter(|&e| radiating(self.elems[e].tag)).collect();
        let mut flag = vec![false; n_nodes];
        for &e in &own {
            for &n in &self.elems[e].nodes {
                flag[n as usize] = true;
            }
        }
        // cPerm and the coordinates sent; the own radiating nodes are
        // shared with every rank.
        let mut cperm = vec![0u64; n_nodes];
        let mut coords: Vec<u64> = Vec::new();
        let mut n_coord = 0u64;
        for i in 0..n_nodes {
            if !flag[i] {
                continue;
            }
            n_coord += 1;
            cperm[i] = n_coord;
            let c = self.coords[i];
            coords.extend([self.node_gid[i], c[0].to_bits(), c[1].to_bits(), c[2].to_bits()]);
            self.node_parts[i] = std::iter::once(me).chain((0..ex.size()).filter(|&j| j != me)).collect();
        }
        let mut msg: Vec<u64> = vec![own.len() as u64, n_coord];
        for &e in &own {
            let el = &self.elems[e];
            msg.extend([u64::from(el.etype.0), el.tag as i64 as u64, self.elem_gid[e], el.nodes.len() as u64]);
            msg.extend(el.nodes.iter().map(|&n| cperm[n as usize]));
            self.elem_owner[e] = me;
        }
        msg.extend(coords);
        let send: Vec<Vec<u64>> = (0..ex.size()).map(|j| if j == me { Vec::new() } else { msg.clone() }).collect();
        let recv = ex.all_to_all_u64(&send);
        let total: u64 = recv.iter().enumerate().filter(|&(i, _)| i != me).map(|(_, r)| r.first().copied().unwrap_or(0)).sum();
        if own.is_empty() || total == 0 {
            self.node_owner = self.node_parts.iter().map(|p| p[0]).collect();
            return imported;
        }
        for (i, r) in recv.iter().enumerate() {
            if i == me || r.first().copied().unwrap_or(0) == 0 {
                continue;
            }
            let (n_surf, n_c) = (r[0] as usize, r[1] as usize);
            let mut pos = 2;
            let mut surfs = Vec::with_capacity(n_surf);
            for _ in 0..n_surf {
                let (code, tag, gid, nn) = (r[pos] as u16, r[pos + 1] as i64 as i32, r[pos + 2], r[pos + 3] as usize);
                surfs.push((code, tag, gid, r[pos + 4..pos + 4 + nn].to_vec()));
                pos += 4 + nn;
            }
            // SearchNode over the nodes present before this sender's.
            let mut by_gid: Vec<(u64, usize)> = self.node_gid.iter().copied().zip(0..).collect();
            by_gid.sort_unstable();
            let mut local = vec![0usize; n_c + 1];
            for j in 0..n_c {
                let q = &r[pos + 4 * j..pos + 4 * j + 4];
                let k = by_gid.binary_search_by_key(&q[0], |&(g, _)| g).ok().map(|x| by_gid[x].1);
                local[j + 1] = match k {
                    Some(k) => {
                        let parts = &mut self.node_parts[k];
                        if !parts.contains(&i) {
                            parts.push(i);
                        }
                        if !parts.contains(&me) {
                            parts.push(me);
                        }
                        k
                    }
                    None => {
                        self.coords.push([f64::from_bits(q[1]), f64::from_bits(q[2]), f64::from_bits(q[3])]);
                        self.node_gid.push(q[0]);
                        self.node_parts.push(vec![i, me]);
                        self.coords.len() - 1
                    }
                };
            }
            for (code, tag, gid, nodes) in surfs {
                self.elems.push(Elem {
                    etype: elmer_core::ElementType(code),
                    nodes: nodes.iter().map(|&c| local[c as usize] as u32).collect(),
                    tag,
                    parents: [None, None],
                });
                self.elem_gid.push(gid);
                self.elem_owner.push(i);
                imported.push(true);
                self.n_imported += 1;
            }
        }
        // The owner of a radiating node: the owner of the radiating element
        // of largest global id on it.
        let mut gmax = vec![0u64; self.coords.len()];
        let rad: Vec<usize> = (nb..self.elems.len()).filter(|&e| radiating(self.elems[e].tag)).collect();
        for &e in &rad {
            for &n in &self.elems[e].nodes {
                gmax[n as usize] = gmax[n as usize].max(self.elem_gid[e]);
            }
        }
        for &e in &rad {
            let owner = self.elem_owner[e];
            for &n in &self.elems[e].nodes {
                if self.elem_gid[e] != gmax[n as usize] {
                    continue;
                }
                let parts = &mut self.node_parts[n as usize];
                if let Some(k) = parts.iter().position(|&p| p == owner) {
                    parts.swap(0, k);
                }
            }
        }
        self.node_owner = self.node_parts.iter().map(|p| p[0]).collect();
        imported
    }
}

pub(crate) fn elems_of(view: &dyn MeshView) -> Vec<Elem> {
    (0..view.n_bulk() + view.n_boundary())
        .map(|e| {
            let el = view.element(ElemId(e as u32));
            Elem { etype: el.etype, nodes: el.nodes.to_vec(), tag: el.tag, parents: el.parents }
        })
        .collect()
}

impl MeshView for ParMesh {
    fn dim(&self) -> usize {
        self.dim
    }

    fn n_nodes(&self) -> usize {
        self.coords.len()
    }

    fn coord(&self, node: u32) -> [f64; 3] {
        self.coords[node as usize]
    }

    fn n_bulk(&self) -> usize {
        self.n_bulk
    }

    fn n_boundary(&self) -> usize {
        self.elems.len() - self.n_bulk
    }

    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let el = &self.elems[e.0 as usize];
        ElementRef { etype: el.etype, nodes: &el.nodes, tag: el.tag, parents: el.parents }
    }

    fn edge_order(&self) -> Option<&[u64]> {
        self.edge_keys.as_deref()
    }

    fn face_order(&self) -> Option<&[u64]> {
        self.face_keys.as_deref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> std::path::PathBuf {
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/angle/angle")
    }

    /// ReDistributeMesh's pieces of a serial mesh cut in two by the first
    /// coordinate, the boundary elements' partitions inherited.
    #[test]
    fn redistributed_pieces_cover_the_serial_mesh() {
        let base = ParMesh::read_serial(&fixture(), 1.0).unwrap();
        let (n, nb, nbd) = (base.n_nodes(), base.n_bulk(), base.n_boundary());
        let mid = {
            let mut x: Vec<f64> = base.coords.iter().map(|c| c[0]).collect();
            x.sort_by(f64::total_cmp);
            x[n / 2]
        };
        let part: Vec<i32> = (0..nb + nbd)
            .map(|t| {
                if t >= nb {
                    return 0;
                }
                let e = &base.elems[t];
                let x = e.nodes.iter().map(|&k| base.coords[k as usize][0]).sum::<f64>() / e.nodes.len() as f64;
                if x < mid { 1 } else { 2 }
            })
            .collect();
        let (mut bulk, mut bdry, mut owned) = (Vec::new(), 0, 0);
        for rank in 0..2 {
            let m = base.redistributed(&part, rank, 2).unwrap();
            assert!(m.node_gids().windows(2).all(|w| w[0] < w[1]));
            for (i, p) in m.node_parts().iter().enumerate() {
                assert!(p.windows(2).all(|w| w[0] < w[1]) && p.contains(&rank));
                assert_eq!(m.node_owners()[i], p[0]);
            }
            owned += m.owned_nodes().iter().filter(|&&o| o).count();
            let gids = m.element_gids();
            bulk.extend_from_slice(&gids[..m.n_bulk()]);
            for (e, &g) in gids.iter().enumerate().skip(m.n_bulk()) {
                bdry += 1;
                let parent = m.element(ElemId(e as u32)).parents.iter().flatten().next().copied().unwrap();
                assert!(parent.0 < m.n_bulk() as u32);
                assert!(g as usize > nb);
            }
            assert!(m.n_bulk() > 0 && m.n_bulk() < nb);
        }
        bulk.sort_unstable();
        assert_eq!(bulk, (1..=nb as u64).collect::<Vec<_>>());
        assert_eq!((bdry, owned), (nbd, n));
        assert!(base.redistributed(&part, 0, 1).is_err());
    }

    #[test]
    fn nodes_keep_the_partition_file_order() {
        for rank in 0..3 {
            let part = PartitionMesh::read(&fixture(), rank, 3).unwrap();
            let mesh = ParMesh::from_partition(&part, 1.0);
            let owned = mesh.owned_nodes();
            assert_eq!(owned.iter().filter(|&&o| o).count(), part.n_owned_nodes());
            assert_eq!(mesh.node_gids(), part.node_gids());
            for (i, &o) in owned.iter().enumerate() {
                assert_eq!(o, mesh.node_owners()[i] == rank);
                assert_eq!(part.coord(i as u32), mesh.coord(i as u32));
            }
            // The same elements over the same nodes.
            for e in 0..part.n_bulk() + part.n_boundary() {
                let (a, b) = (part.element(ElemId(e as u32)), mesh.element(ElemId(e as u32)));
                assert_eq!((a.etype, a.tag, a.parents, a.nodes), (b.etype, b.tag, b.parents, b.nodes));
            }
        }
    }

    /// The ranks' totals of `extruded`'s one reduction (owned nodes, owned
    /// bulk elements), as the sum would give them.
    struct Totals([f64; 2]);

    impl elmer_core::Communicator for Totals {
        fn rank(&self) -> usize {
            0
        }
        fn size(&self) -> usize {
            3
        }
        fn sum_f64(&self, buf: &mut [f64]) {
            buf.copy_from_slice(&self.0);
        }
        fn max_f64(&self, _buf: &mut [f64]) {}
        fn barrier(&self) {}
    }

    /// Three partitions extruded into three levels: every global node of
    /// every level is owned by exactly one rank, held by the same ranks as
    /// its base node, and the bulk elements number every layer apart.
    #[test]
    fn extruded_partitions_number_every_level() {
        use elmer_core::{ParamMap, Value};
        let parts: Vec<ParMesh> = (0..3).map(|r| ParMesh::from_partition(&PartitionMesh::read(&fixture(), r, 3).unwrap(), 1.0)).collect();
        let owned = parts.iter().enumerate().map(|(r, m)| m.node_owners().iter().filter(|&&o| o == r).count()).sum::<usize>();
        let gelements = parts.iter().map(|m| m.n_bulk()).sum::<usize>();
        let comm = Totals([owned as f64, gelements as f64]);
        let mut node_gids = Vec::new();
        let mut elem_gids = Vec::new();
        for (r, base) in parts.iter().enumerate() {
            let mut model = elmer_solver::Model::default();
            model.simulation.insert("Extruded Mesh Levels", Value::Integer(vec![3]));
            model.bodies.push(ParamMap::new());
            for t in 1..=2 {
                let mut bc = ParamMap::new();
                bc.insert("Target Boundaries", Value::Integer(vec![t]));
                model.boundary_conditions.push(bc);
            }
            let ext = elmer_run::case::extrude_partition(&mut model, base, &mut |x| x).unwrap().unwrap();
            assert_eq!(ext.layers, 2);
            let m = base.extruded(&comm, &ext.mesh, ext.layers, &ext.kept).unwrap();
            for (i, &g) in m.node_gids().iter().enumerate() {
                assert_eq!(m.node_parts()[i], base.node_parts()[i % base.n_nodes()]);
                if m.node_owners()[i] == r {
                    node_gids.push(g);
                }
            }
            elem_gids.extend_from_slice(&m.element_gids()[..m.n_bulk()]);
            // The planes copy the base bulk elements' numbers.
            let planes = &m.element_gids()[m.n_bulk() + 2 * ext.kept.len()..];
            assert_eq!(planes, [&base.element_gids()[..base.n_bulk()], &base.element_gids()[..base.n_bulk()]].concat());
        }
        node_gids.sort_unstable();
        assert_eq!(node_gids, (1..=3 * owned as u64).collect::<Vec<_>>());
        elem_gids.sort_unstable();
        assert_eq!(elem_gids, (1..=2 * gelements as u64).collect::<Vec<_>>());
    }

    /// Two ranks' slices of four layers: two layers each, the middle level
    /// shared and owned by the upper rank, the bottom plane on the first
    /// rank and the top plane on the last.
    #[test]
    fn extruded_slices_share_one_level() {
        use elmer_core::{ParamMap, Params, Value};
        let base = ParMesh::read_serial(&fixture(), 1.0).unwrap();
        let (n, nb, nbd) = (base.n_nodes(), base.n_bulk(), base.n_boundary());
        let mut owned = 0;
        let mut bulk_gids = Vec::new();
        for rank in 0..2 {
            let mut model = elmer_solver::Model::default();
            model.simulation.insert("Extruded Mesh Layers", Value::Integer(vec![4]));
            model.simulation.insert("Extruded Mesh Slices", Value::Logical(true));
            model.bodies.push(ParamMap::new());
            for t in 1..=2 {
                let mut bc = ParamMap::new();
                bc.insert("Target Boundaries", Value::Integer(vec![t]));
                model.boundary_conditions.push(bc);
            }
            let slice = elmer_run::case::extrude_slice(&mut model, &base, rank, 2).unwrap();
            assert_eq!((slice.first_layer, slice.layers), (2 * rank, 2));
            let m = ParMesh::from_slice(&slice, rank, 2);
            assert_eq!(m.n_nodes(), 3 * n);
            let first = (2 * rank * n) as u64 + 1;
            assert_eq!(m.node_gids(), &(first..first + 3 * n as u64).collect::<Vec<_>>()[..]);
            let shared = if rank == 0 { &m.node_parts()[2 * n] } else { &m.node_parts()[0] };
            assert_eq!(shared, &vec![1, 0]);
            owned += m.owned_nodes().iter().filter(|&&o| o).count();
            // Bulk, the sides of two layers, one plane.
            assert_eq!((m.n_bulk(), m.n_boundary()), (2 * nb, 2 * nbd + nb));
            bulk_gids.extend_from_slice(&m.element_gids()[..m.n_bulk()]);
            assert!(m.element_gids()[m.n_bulk()..].iter().all(|&g| g == 0));
            assert_eq!(model.bodies[0].get("extruded child bcs"), Some(&Value::Integer(vec![3, 4])));
        }
        assert_eq!(owned, 5 * n);
        bulk_gids.sort_unstable();
        assert_eq!(bulk_gids, (1..=4 * nb as u64).collect::<Vec<_>>());
    }
}
