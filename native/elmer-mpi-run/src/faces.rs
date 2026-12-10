//! The parallel numbering of a 3D mesh's faces (`SParFaceNumbering`,
//! SParIterComm.F90:1414-1945), for the order of `Mesh % Faces` and the
//! face dofs' global numbers.
//!
//! A face is a candidate interface face when all its nodes are interface
//! nodes and it lacks one of its two bulk parents here. Its partitions are
//! those of its first node that every other node lists too; with two or
//! more it is an interface face, owned by the greatest. Each rank numbers
//! the faces it owns after the lower ranks' counts; owners send the
//! numbers of their interface faces to the other partitions, who find them
//! by the global ids of the face's first three nodes in local order. A face
//! left without a number passes its ownership to the next partition of its
//! list and the round repeats.

use elmer_dist::Exchange;
use elmer_run::elmer_pdofs::pmesh::VisitedFace;

use crate::mesh::ParMesh;

/// `SParFaceNumbering`'s result, in the order of the faces it was given.
#[derive(Clone, Debug, Default)]
pub struct FaceNumbering {
    /// `GElementIndex`, 1-based.
    pub numbers: Vec<u64>,
    /// `FaceInterface`.
    pub interface: Vec<bool>,
    /// `FaceNeighbourList`, the owner first.
    pub neighbours: Vec<Vec<usize>>,
}

/// One face of the local list (`Facen_t`).
struct Facen {
    n: u64,
    interface: bool,
    neighbours: Vec<usize>,
    /// Global ids of the first three face nodes sorted by local index
    /// (`parentnodes`); zero for a face that is no candidate.
    parent: [u64; 3],
}

/// SParFaceNumbering over `faces` (`first_visit_faces_3d`, the order
/// `FindMeshFaces3D` creates them in). Collective.
pub fn face_numbers_3d(ex: &dyn Exchange, mesh: &ParMesh, faces: &[VisitedFace]) -> Result<FaceNumbering, String> {
    const CALLER: &str = "SParFaceNumbering";
    let me = ex.rank();
    let np = ex.size();
    let gid = mesh.node_gids();
    let parts = mesh.node_parts();
    let ig = |n: u32| parts[n as usize].len() > 1;
    let mut f: Vec<Facen> = Vec::with_capacity(faces.len());
    for face in faces {
        let nd = face.nodes.len();
        let mut fc = Facen { n: 0, interface: false, neighbours: vec![me], parent: [0; 3] };
        if face.nodes.iter().all(|&n| ig(n)) && !face.two_parents {
            // The partitions of the first node that each other node lists
            // (AddToCommonList, SParIterComm.F90:1515-1527).
            let lists: Vec<&Vec<usize>> = face.nodes.iter().map(|&n| &parts[n as usize]).collect();
            let mut common: Vec<usize> = lists[0].iter().copied().filter(|p| lists[1..nd].iter().all(|l| l.contains(p))).collect();
            if common.len() >= 2 {
                let q = *common.iter().max().expect("two entries");
                let at = common.iter().position(|&r| r == q).expect("present");
                common.swap(0, at);
                fc.interface = true;
                fc.neighbours = common;
                // Sort(nd, parentnodes(i,:)): by local node index; the
                // first three go out (SParIterComm.F90:1555, 1657-1659).
                let mut sorted = face.nodes.clone();
                sorted.sort_unstable();
                fc.parent = [gid[sorted[0] as usize], gid[sorted[1] as usize], gid[sorted[2] as usize]];
            }
        }
        f.push(fc);
    }
    let n_faces = f.len() as u64;

    for _round in 0..64 {
        // 10 CONTINUE: number the owned faces after the lower ranks' counts.
        let mut counts = vec![0.0f64; np];
        counts[me] = f.iter().filter(|x| x.neighbours[0] == me).count() as f64;
        ex.sum_f64(&mut counts);
        let mut k = counts[..me].iter().sum::<f64>() as u64;
        for x in f.iter_mut() {
            x.n = 0;
            if x.neighbours[0] == me {
                k += 1;
                x.n = k;
            }
        }
        let ifaces: Vec<usize> = (0..f.len()).filter(|&i| f[i].interface).collect();

        // Owners send (number, parent node ids) to every other partition.
        let mut send = vec![Vec::new(); np];
        for (r, out) in send.iter_mut().enumerate() {
            if r == me {
                continue;
            }
            for x in f.iter().filter(|x| x.neighbours[0] == me) {
                for _ in x.neighbours[1..].iter().filter(|&&m| m == r) {
                    out.extend([x.n, x.parent[0], x.parent[1], x.parent[2]]);
                }
            }
        }
        let got = ex.all_to_all_u64(&send);
        // An unmatched number goes back only when `k`, the loop variable
        // the test reads (`IF (k>n)`, SParIterComm.F90:1699), was not reset
        // by a match loop: with no interface face here it still holds the
        // last face number given above.
        let send_back = ifaces.is_empty() && k > n_faces;
        let mut back = vec![Vec::new(); np];
        for (proc, msg) in got.iter().enumerate() {
            for t in msg.as_chunks::<4>().0 {
                let hit = ifaces.iter().copied().find(|&j| f[j].n == 0 && f[j].parent == [t[1], t[2], t[3]]);
                if let Some(j) = hit {
                    f[j].n = t[0];
                } else if send_back {
                    back[proc].push(t[0]);
                }
            }
        }
        // The partitions that did not take a face leave its list.
        let back = ex.all_to_all_u64(&back);
        for (proc, msg) in back.iter().enumerate() {
            if msg.is_empty() {
                continue;
            }
            for &j in &ifaces {
                if msg.contains(&f[j].n) {
                    let l = f[j].neighbours.len();
                    f[j].neighbours.retain(|&r| r != proc);
                    if l == 2 {
                        f[j].interface = false;
                    }
                }
            }
        }

        // A face left without a number goes to the next partition listed.
        // The second sum tells every partition that one of them has a face
        // nobody is left to number.
        let mut unnumbered = [0.0f64; 2];
        for x in f.iter_mut().filter(|x| x.n == 0) {
            unnumbered[0] += 1.0;
            let k = x.neighbours.len();
            if k < 2 {
                unnumbered[1] += 1.0;
                continue;
            }
            x.neighbours.remove(0);
            if k == 2 {
                x.interface = false;
            }
        }
        ex.sum_f64(&mut unnumbered);
        if unnumbered[1] != 0.0 {
            return Err(format!("{CALLER}: a face without a number and no partition left to own it"));
        }
        if unnumbered[0] == 0.0 {
            return Ok(FaceNumbering {
                numbers: f.iter().map(|x| x.n).collect(),
                interface: f.iter().map(|x| x.interface).collect(),
                neighbours: f.into_iter().map(|x| x.neighbours).collect(),
            });
        }
    }
    Err(format!("{CALLER}: faces left unnumbered after 64 rounds"))
}

/// The closing exchange of SParFaceNumbering (SParIterComm.F90:1868-1937):
/// each partition sends the `BDOFs` of its interface faces to the others
/// listed, and a face takes the greatest. `numbering` is in the sorted
/// face order, `bdofs(i)` face `i`'s `BDOFs`. The faces' dof counts are
/// fixed by then here, so a neighbour's greater count is refused.
/// Collective.
pub fn check_face_bdofs(ex: &dyn Exchange, numbering: &FaceNumbering, bdofs: &dyn Fn(usize) -> usize) -> Result<(), String> {
    let me = ex.rank();
    let np = ex.size();
    let ifaces: Vec<usize> = (0..numbering.numbers.len()).filter(|&i| numbering.interface[i]).collect();
    let mut send = vec![Vec::new(); np];
    for (r, out) in send.iter_mut().enumerate() {
        if r == me {
            continue;
        }
        for &l in &ifaces {
            for _ in numbering.neighbours[l].iter().filter(|&&k| k == r) {
                out.extend([numbering.numbers[l], bdofs(l) as u64]);
            }
        }
    }
    let got = ex.all_to_all_u64(&send);
    let mut bad = [0.0f64];
    for msg in &got {
        for t in msg.as_chunks::<2>().0 {
            if let Some(&k) = ifaces.iter().find(|&&k| numbering.numbers[k] == t[0]) {
                if t[1] > bdofs(k) as u64 {
                    bad[0] = 1.0;
                }
            }
        }
    }
    ex.max_f64(&mut bad);
    if bad[0] != 0.0 {
        return Err("SParFaceNumbering: an interface face with more dofs (BDOFs) on another partition".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::{Elem, Nodes};
    use elmer_core::{Communicator, ElementType};
    use elmer_dist::ThreadComm;

    /// Two wedges (706) on a quad interface face 2-3-6-5, one per rank, no
    /// halo: wedge 1-2-3/4-5-6 on rank 0, wedge 2-7-3/5-8-6 on rank 1.
    fn wedge_mesh(rank: usize) -> ParMesh {
        let (gids, elem): (Vec<u64>, [u64; 6]) = if rank == 0 {
            (vec![1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6])
        } else {
            (vec![2, 3, 5, 6, 7, 8], [2, 7, 3, 5, 8, 6])
        };
        let parts = gids
            .iter()
            .map(|&g| match g {
                2 | 5 => vec![0, 1],
                3 | 6 => vec![1, 0],
                _ => vec![rank],
            })
            .collect();
        let local = |g: u64| gids.iter().position(|&x| x == g).expect("held") as u32;
        let elems = vec![Elem { etype: ElementType(706), nodes: elem.iter().map(|&g| local(g)).collect(), tag: 1, parents: [None, None] }];
        let nodes = Nodes { coords: vec![[0.0; 3]; gids.len()], gid: gids.clone(), parts };
        ParMesh::new(rank, 2, 3, nodes, elems, 1)
    }

    #[test]
    fn the_shared_quad_face_gets_one_number() {
        let out = ThreadComm::run(2, |ex| {
            let mesh = wedge_mesh(ex.rank());
            let faces = elmer_run::elmer_pdofs::pmesh::first_visit_faces_3d(&mesh).expect("wedges");
            let f = face_numbers_3d(ex, &mesh, &faces).expect("numbered");
            let gid = mesh.node_gids();
            faces
                .iter()
                .enumerate()
                .map(|(i, face)| {
                    let mut g: Vec<u64> = face.nodes.iter().map(|&n| gid[n as usize]).collect();
                    g.sort_unstable();
                    (g, f.numbers[i], f.interface[i], f.neighbours[i].clone())
                })
                .collect::<Vec<_>>()
        });
        // Five faces a wedge, the quad 2-3-5-6 shared: nine in all,
        // numbered 1..=9, owned by the greater partition.
        let mut all = std::collections::BTreeMap::new();
        for (rank, named) in out.iter().enumerate() {
            assert_eq!(named.len(), 5);
            for (g, k, interface, nb) in named {
                if let Some(prev) = all.insert(g.clone(), *k) {
                    assert_eq!(prev, *k, "{g:?}");
                }
                let shared = *g == [2, 3, 5, 6];
                assert_eq!(*interface, shared, "{g:?}");
                assert_eq!(*nb, if shared { vec![1, 0] } else { vec![rank] }, "{g:?}");
            }
        }
        let mut k: Vec<u64> = all.values().copied().collect();
        k.sort_unstable();
        assert_eq!(k, (1..=9).collect::<Vec<u64>>());
    }
}
