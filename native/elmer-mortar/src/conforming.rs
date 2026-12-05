//! The conforming part of `GeneratePeriodicProjectors` (MortarUtils.F90):
//! for every `Conforming BC = k` boundary condition, `PeriodicPermutation`
//! pairs each of its nodes with the nearest node of boundary condition `k`
//! (`ConformingNodePerm`), and chains through a second map are resolved
//! once. The result is `Mesh % PeriodicPerm` and `Mesh % PeriodicFlip` as an
//! [`elmer_solver::conforming::ConformingMap`], which `elmer-solver` applies
//! to the solvers with `Apply Conforming BCs`.
//!
//! The nodes are mapped at load ([`generate_conforming_map`]); the edges
//! (`ConformingEdgePerm`) when a solver with edge dofs first needs them
//! ([`extend_conforming_map`]), on the mesh edges of its dof layout. The
//! face permutation (`ConformingFacePerm`, a mesh with face dofs) is not
//! ported.

use elmer_core::{Params, Value, NO_DOF};
use elmer_solver::conforming::ConformingMap;

use elmer_core::{ElemId, MeshView};

use crate::interface::{create_interface_meshes, create_interface_meshes_faces, map_interface_coordinate, FaceOf, InterfaceMesh};
use crate::overlay::overlay_interface_meshes;
use crate::projector::ProjectorEnv;
use crate::MortarError;

const CALLER: &str = "PeriodicPermutation";

/// Projector families `PeriodicPermutation` handles through interface
/// meshes that are not ported.
/// (`Level Projector` is not read by `PeriodicPermutation`.)
const REFUSED: [&str; 8] = [
    "rotational projector",
    "anti rotational projector",
    "cylindrical projector",
    "axial projector",
    "anti axial projector",
    "sliding projector",
    "anti sliding projector",
    "flat projector",
];

fn flag(p: &dyn Params, k: &str) -> bool {
    p.logical(k).unwrap_or(false)
}

/// `ListGetInteger(BC, 'Conforming BC')`.
fn conforming_target(bc: &dyn Params) -> Option<usize> {
    match bc.get("conforming bc")? {
        Value::Integer(v) => v.first().map(|&k| k.max(0) as usize),
        Value::Real { data, .. } => data.first().map(|&k| k.round().max(0.0) as usize),
        _ => None,
    }
}

/// `Mesh % PeriodicPerm` and `Mesh % PeriodicFlip` of the model, or `None`
/// when no boundary condition has `Conforming BC`.
pub fn generate_conforming_map(env: &ProjectorEnv<'_>) -> Result<Option<ConformingMap>, MortarError> {
    if !env.bcs.iter().any(|b| b.get("conforming bc").is_some()) {
        return Ok(None);
    }
    let n = env.mesh.n_nodes();
    // 1-based partner, 0 where none, as the Fortran tables.
    let mut perm = vec![0usize; n];
    let mut flip = vec![false; n];
    for this in 1..=env.bcs.len() {
        if let Some(target) = conforming_target(env.bcs[this - 1]) {
            periodic_permutation(env, this, target, &mut perm, &mut flip)?;
        }
    }
    let (mut noconf, mut nocyclic) = (0usize, 0usize);
    for i in 0..n {
        let j = perm[i];
        if j > 0 {
            noconf += 1;
            if perm[j - 1] > 0 {
                perm[i] = perm[j - 1];
                flip[i] = if flip[i] { !flip[j - 1] } else { flip[j - 1] };
                nocyclic += 1;
            }
        }
    }
    let noflip = flip.iter().filter(|&&f| f).count();
    let gen = "GeneratePeriodicProjectors";
    env.log.info(gen, &format!("Number of conforming maps: {noconf}"), 8);
    if nocyclic > 0 {
        env.log.info(gen, &format!("Number of cyclic maps: {nocyclic}"), 8);
    }
    if noflip > 0 {
        env.log.info(gen, &format!("Number of periodic flips: {noflip}"), 8);
    }
    Ok(Some(ConformingMap {
        partner: perm
            .iter()
            .map(|&p| if p > 0 { (p - 1) as u32 } else { NO_DOF })
            .collect(),
        flip,
        edges_done: false,
    }))
}

/// `PeriodicPermutation(Model, Mesh, This, Trgt, PerPerm, PerFlip)` for the
/// nodes.
fn periodic_permutation(
    env: &ProjectorEnv<'_>,
    this: usize,
    target: usize,
    perm: &mut [usize],
    flip: &mut [bool],
) -> Result<(), MortarError> {
    if this == 0 || target == 0 {
        return Ok(());
    }
    env.log.info(
        CALLER,
        &format!("Creating mapping between BCs {this} and {target}"),
        8,
    );
    let bc = env.bcs[this - 1];
    let split = env
        .simulation
        .logical("mortar bcs split quadratic")
        .unwrap_or(false);
    let Some((mut b1, mut b2)) =
        create_interface_meshes(env.mesh, env.bc_of, env.bcs.len(), this, target, split)?
    else {
        return Ok(());
    };
    let map: Option<Vec<i32>> = match bc.get("projector coordinate mapping") {
        Some(Value::Integer(v)) => Some(v.clone()),
        _ => None,
    };
    map_interface_coordinate(&mut b1, &mut b2, map.as_deref())?;

    if let Some(k) = REFUSED.iter().find(|k| flag(bc, k)) {
        return Err(MortarError::Unsupported(format!(
            "Conforming BC with {k} (only the radial, the plane and the overlaid generic interface are ported)"
        )));
    }
    let anti_radial = flag(bc, "anti radial projector");
    let radial = anti_radial || flag(bc, "radial projector");
    let anti_plane = flag(bc, "anti plane projector");
    let plane = anti_plane || flag(bc, "plane projector");
    // `AntiPeriodic` defaults to the anti projectors (MortarUtils.F90:8713).
    let anti = bc.logical("antisymmetric bc").unwrap_or(anti_radial || anti_plane);

    // `RadialInterfaceMeshes`: both meshes to `(r, z, 0)`, so the nodes
    // pair across the angle (MortarUtils.F90:8749). `PlaneInterfaceMeshes`
    // would turn both interface meshes into the same orthonormal frame
    // (tangents and plane normal); the nearest-node match below is
    // invariant under that, so it is not applied. The overlay defaults to
    // on only without a projector family (not a sliding projector).
    if radial {
        crate::level::radial_interface_meshes(&mut b1, &mut b2, env.log);
    }
    let enforce = bc.logical("mortar bc enforce overlay");
    if enforce.unwrap_or(!(plane || radial)) {
        overlay_interface_meshes(&b1, &mut b2, bc, env.log)?;
    }
    if !flag(bc, "projector skip nodes") {
        conforming_node_perm(env, &b1, &b2, perm, flip, anti)?;
    }
    env.log.info(CALLER, "Periodic permutation created, now exiting...", 8);
    Ok(())
}

/// `ConformingNodePerm`: each node of `b1` not yet mapped takes the nearest
/// node of `b2` (the first at the smallest squared distance, stopping at one
/// closer than machine epsilon). A node on both sides keeps its own dof.
fn conforming_node_perm(
    env: &ProjectorEnv<'_>,
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    perm: &mut [usize],
    flip: &mut [bool],
    anti: bool,
) -> Result<(), MortarError> {
    let caller = "ConformingNodePerm";
    env.log.info(caller, "Creating permutations for conforming nodes", 8);
    if perm.is_empty() || b1.coords.is_empty() || b2.coords.is_empty() {
        return Ok(());
    }
    let mut used = vec![false; b2.coords.len()];
    let (mut same, mut double, mut hits) = (0usize, 0usize, 0usize);
    let mut max_min = 0.0f64;
    for (i1, x1) in b1.coords.iter().enumerate() {
        let j1 = b1.inv_perm[i1] as usize;
        if perm[j1] > 0 {
            continue;
        }
        let mut min = f64::MAX;
        let mut mini = 0;
        for (i2, x2) in b2.coords.iter().enumerate() {
            let (dx, dy, dz) = (x1[0] - x2[0], x1[1] - x2[1], x1[2] - x2[2]);
            let ss = dx * dx + dy * dy + dz * dz;
            if ss < min {
                min = ss;
                mini = i2;
            }
            if min < f64::EPSILON {
                break;
            }
        }
        let j2 = b2.inv_perm[mini] as usize;
        if j1 == j2 {
            same += 1;
            continue;
        }
        if used[mini] {
            double += 1;
        } else {
            used[mini] = true;
            hits += 1;
        }
        perm[j1] = j2 + 1;
        max_min = max_min.max(min);
        if anti {
            flip[j1] = true;
        }
    }
    if same > 0 {
        env.log.info(caller, &format!("Number of nodes are the same: {same}"), 8);
    }
    env.log.info(caller, &format!("Number of conforming nodes found: {hits}"), 8);
    env.log.info(
        caller,
        &format!("Maximum minimum deviation in node coords: {:12.4E}", max_min.sqrt()),
        10,
    );
    if double > 0 {
        return Err(MortarError::Fatal(format!(
            "{caller}: This is not conforming! Number of nodes used twice: {double} (out of {})",
            b1.coords.len()
        )));
    }
    Ok(())
}

/// The mesh edges a solver's dof layout gives [`extend_conforming_map`]:
/// `Mesh % NumberOfEdges`, `Mesh % MaxEdgeDOFs` and `Mesh % MaxFaceDOFs`,
/// each edge's `NodeIndexes` (0-based) and `Find_Face` of a boundary
/// element.
pub struct ConformingEdgeMesh<'a> {
    pub edge_nodes: &'a [[u32; 2]],
    pub max_edge_dofs: usize,
    pub max_face_dofs: usize,
    pub face_of: FaceOf<'a>,
}

/// `PeriodicPermutation`'s edge part (`DoEdges`, MortarUtils.F90:8730-8828)
/// for every `Conforming BC` boundary, in boundary condition order, added
/// to the node map `map`: the interface meshes with the mesh faces' node
/// order and edges, transformed as for the nodes (`RadialInterfaceMeshes`,
/// `PlaneInterfaceMeshes`, the overlay), then `ConformingEdgePerm`. The
/// edge entries' chains are then resolved as `GeneratePeriodicProjectors`
/// resolves all (MortarUtils.F90:8893-8907); the node entries are left as
/// they are. `DoEdges` needs edge dofs in a 3D mesh and coordinate system,
/// and no `Projector Skip Edges`.
///
/// Refused: a mesh with face dofs (`ConformingFacePerm`) and more than one
/// dof per edge (`Gradient Basis Functions`).
pub fn extend_conforming_map(
    env: &ProjectorEnv<'_>,
    edges: &ConformingEdgeMesh<'_>,
    map: &ConformingMap,
) -> Result<ConformingMap, MortarError> {
    let n0 = env.mesh.n_nodes();
    let n_edges = edges.edge_nodes.len();
    let edofs = edges.max_edge_dofs;
    let n = n0 + edofs * n_edges;
    // 1-based partners, 0 where none, as the Fortran tables.
    let mut perm = vec![0usize; n];
    let mut flip = vec![false; n];
    for (i, (&p, &f)) in map.partner.iter().zip(&map.flip).enumerate().take(n) {
        if p != NO_DOF {
            perm[i] = p as usize + 1;
        }
        flip[i] = f;
    }
    let do_mesh = edofs > 0 && n_edges > 0 && env.mesh.dim() == 3 && env.coord_dim == 3;
    for this in 1..=env.bcs.len() {
        let Some(target) = conforming_target(env.bcs[this - 1]) else { continue };
        if this == 0 || target == 0 {
            continue;
        }
        let bc = env.bcs[this - 1];
        if flag(bc, "projector skip edges") || !do_mesh {
            continue;
        }
        if edges.max_face_dofs > 0 {
            return Err(MortarError::Unsupported(
                "Conforming BC on a mesh with face dofs (ConformingFacePerm)".into(),
            ));
        }
        if edofs > 1 {
            return Err(MortarError::Unsupported(
                "Conforming BC with more than one dof per edge (Gradient Basis Functions)".into(),
            ));
        }
        let split = env
            .simulation
            .logical("mortar bcs split quadratic")
            .unwrap_or(false);
        let Some((mut b1, mut b2)) = create_interface_meshes_faces(
            env.mesh,
            env.bc_of,
            env.bcs.len(),
            this,
            target,
            split,
            Some(edges.face_of),
            None,
        )?
        else {
            continue;
        };
        let cmap: Option<Vec<i32>> = match bc.get("projector coordinate mapping") {
            Some(Value::Integer(v)) => Some(v.clone()),
            _ => None,
        };
        map_interface_coordinate(&mut b1, &mut b2, cmap.as_deref())?;
        if let Some(k) = REFUSED.iter().find(|k| flag(bc, k)) {
            return Err(MortarError::Unsupported(format!(
                "Conforming BC with {k} (only the radial, the plane and the overlaid generic interface are ported)"
            )));
        }
        let anti_radial = flag(bc, "anti radial projector");
        let radial = anti_radial || flag(bc, "radial projector");
        let anti_plane = flag(bc, "anti plane projector");
        let plane = anti_plane || flag(bc, "plane projector");
        let anti = bc.logical("antisymmetric bc").unwrap_or(anti_radial || anti_plane);
        if radial {
            crate::level::radial_interface_meshes(&mut b1, &mut b2, env.log);
        } else if plane {
            crate::level::plane_interface_meshes(&mut b1, &mut b2, bc, env.coord_dim, env.coord_dim, env.log)?;
        }
        let enforce = bc.logical("mortar bc enforce overlay");
        if enforce.unwrap_or(!(plane || radial)) {
            overlay_interface_meshes(&b1, &mut b2, bc, env.log)?;
        }
        conforming_edge_perm(env, &b1, &b2, edges.edge_nodes, n0, edofs, &mut perm, &mut flip, anti)?;
    }
    // The chains of the edge entries (an edge entry only points to one).
    let (mut noconf, mut nocyclic) = (0usize, 0usize);
    for i in n0..n {
        let j = perm[i];
        if j > 0 {
            noconf += 1;
            if perm[j - 1] > 0 {
                perm[i] = perm[j - 1];
                flip[i] = if flip[i] { !flip[j - 1] } else { flip[j - 1] };
                nocyclic += 1;
            }
        }
    }
    let gen = "GeneratePeriodicProjectors";
    env.log.info(gen, &format!("Number of conforming edge maps: {noconf}"), 8);
    if nocyclic > 0 {
        env.log.info(gen, &format!("Number of cyclic edge maps: {nocyclic}"), 8);
    }
    let noflip = flip[n0..].iter().filter(|&&f| f).count();
    if noflip > 0 {
        env.log.info(gen, &format!("Number of periodic edge flips: {noflip}"), 8);
    }
    Ok(ConformingMap {
        partner: perm
            .iter()
            .map(|&p| if p > 0 { (p - 1) as u32 } else { NO_DOF })
            .collect(),
        flip,
        edges_done: true,
    })
}

/// `GetEdgeMap` of the triangle and the quadrilateral (0-based).
fn face_edge_map(code: u16) -> Option<&'static [[usize; 2]]> {
    match code / 100 {
        3 => Some(&[[0, 1], [1, 2], [2, 0]]),
        4 => Some(&[[0, 1], [1, 2], [2, 3], [3, 0]]),
        _ => None,
    }
}

/// `CreateEdgeCenters`: the edges of the interface mesh's elements in
/// first-use order, each with its end points in the order of the mesh
/// edge's `NodeIndexes` and the sum of the two (the centre, unhalved);
/// `z` only when `dim` is 3.
#[allow(clippy::type_complexity)]
fn create_edge_centers(
    b: &InterfaceMesh,
    edge_nodes: &[[u32; 2]],
    dim: usize,
) -> Result<(Vec<u32>, Vec<[[f64; 3]; 3]>), MortarError> {
    let mut done = vec![false; edge_nodes.len()];
    let mut inds = Vec::new();
    let mut xs = Vec::new();
    for e in 0..b.n_elements() {
        let el = b.element(ElemId(e as u32));
        let emap = face_edge_map(el.etype.0).ok_or_else(|| {
            MortarError::Unsupported(format!("ConformingEdgePerm on boundary elements of type {}", el.etype.0))
        })?;
        let eidx = b.element_edges(e);
        if eidx.len() != emap.len() {
            return Err(MortarError::Fatal(format!(
                "ConformingEdgePerm: boundary element {} has {} edges",
                b.parent(e).0 + 1,
                eidx.len()
            )));
        }
        for (i, &eind) in eidx.iter().enumerate() {
            let eind_u = eind as usize;
            if done[eind_u] {
                continue;
            }
            done[eind_u] = true;
            let (mut k1, mut k2) = (el.nodes[emap[i][0]] as usize, el.nodes[emap[i][1]] as usize);
            // The order of the global edge, which the sign check uses.
            if b.inv_perm[k1] != edge_nodes[eind_u][0] {
                std::mem::swap(&mut k1, &mut k2);
            }
            let (p1, p2) = (b.coords[k1], b.coords[k2]);
            let z = |p: [f64; 3]| if dim == 3 { p[2] } else { 0.0 };
            xs.push([
                [p1[0], p1[1], z(p1)],
                [p2[0], p2[1], z(p2)],
                [p1[0] + p2[0], p1[1] + p2[1], z(p1) + z(p2)],
            ]);
            inds.push(eind);
        }
    }
    Ok((inds, xs))
}

/// `ConformingEdgePerm` (MortarUtils.F90:9431-9752), one dof per edge: each
/// edge of `b1` not yet mapped takes the edge of `b2` with the nearest
/// centre (the first at the smallest squared distance, `z` counted only
/// when `b1` is not flat in `z`); an edge on both sides keeps its own dof.
/// The pair's sign flips where the two edges, from their first to their
/// second node, run opposite ways in the interface coordinates (`coordprod
/// * indexprod < 0`), and with `anti` where they run the same way.
#[allow(clippy::too_many_arguments)]
fn conforming_edge_perm(
    env: &ProjectorEnv<'_>,
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    edge_nodes: &[[u32; 2]],
    n0: usize,
    edofs: usize,
    perm: &mut [usize],
    flip: &mut [bool],
    anti: bool,
) -> Result<(), MortarError> {
    let caller = "ConformingEdgePerm";
    env.log.info(caller, "Creating permutation to eliminate conforming edge DOFs", 8);
    if edge_nodes.is_empty() || edofs == 0 {
        return Ok(());
    }
    let (minz, maxz) = b1
        .coords
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| (lo.min(c[2]), hi.max(c[2])));
    let dim = if maxz - minz > f64::EPSILON { 3 } else { 2 };
    let (inds, ex) = create_edge_centers(b1, edge_nodes, dim)?;
    env.log.info(caller, &format!("Number of edges in slave mesh: {}", inds.len()), 10);
    let (inds_m, ex_m) = create_edge_centers(b2, edge_nodes, dim)?;
    env.log.info(caller, &format!("Number of edges in master mesh: {}", inds_m.len()), 10);
    if inds.is_empty() || inds_m.is_empty() {
        return Ok(());
    }
    let mut periodic = vec![usize::MAX; inds.len()];
    let mut used = vec![false; inds_m.len()];
    let (mut same, mut double) = (0usize, 0usize);
    let mut max_min = 0.0f64;
    for (i1, x) in ex.iter().enumerate() {
        let c1 = x[2];
        let eind = inds[i1] as usize;
        if perm[n0 + edofs * eind] > 0 {
            continue;
        }
        let mut min = f64::MAX;
        let mut mini = 0;
        for (i2, xm) in ex_m.iter().enumerate() {
            let c2 = xm[2];
            let (dx, dy, dz) = (c1[0] - c2[0], c1[1] - c2[1], c1[2] - c2[2]);
            let ss = if dim == 3 { dx * dx + dy * dy + dz * dz } else { dx * dx + dy * dy };
            if ss < min {
                min = ss;
                mini = i2;
            }
        }
        if eind == inds_m[mini] as usize {
            same += 1;
            continue;
        }
        if used[mini] {
            double += 1;
        } else {
            used[mini] = true;
        }
        periodic[i1] = mini;
        max_min = max_min.max(min);
    }
    env.log.info(
        caller,
        &format!("Maximum minimum deviation in edge centers:{:12.4E}", max_min.sqrt()),
        8,
    );
    let mut minus = 0usize;
    for (e, &em) in periodic.iter().enumerate() {
        if em == usize::MAX {
            continue;
        }
        let (eind, eindm) = (inds[e] as usize, inds_m[em] as usize);
        let (k1, k2) = (edge_nodes[eind][0] as i64 + 1, edge_nodes[eind][1] as i64 + 1);
        let (km1, km2) = (edge_nodes[eindm][0] as i64 + 1, edge_nodes[eindm][1] as i64 + 1);
        let (x, xm) = (&ex[e], &ex_m[em]);
        let mut coordprod = (x[0][0] - x[1][0]) * (xm[0][0] - xm[1][0]) + (x[0][1] - x[1][1]) * (xm[0][1] - xm[1][1]);
        if dim == 3 {
            coordprod += (x[0][2] - x[1][2]) * (xm[0][2] - xm[1][2]);
        }
        // An INTEGER product, then REAL(dp) (its sign is what counts).
        let indexprod = ((k1 - k2) * (km1 - km2)) as f64;
        let i0 = n0 + edofs * eind;
        if coordprod * indexprod < 0.0 {
            minus += 1;
            flip[i0] = !anti;
        } else {
            flip[i0] = anti;
        }
        perm[i0] = n0 + edofs * eindm + 1;
    }
    if same > 0 {
        env.log.info(caller, &format!("Number of edges are the same: {same}"), 8);
    }
    if minus == 0 {
        env.log.info(caller, "All edges in conforming projector have consistent sign!", 8);
    } else {
        env.log.info(
            caller,
            &format!("Flipped sign of {minus} (out of {}) edge projectors", inds.len() * edofs),
            6,
        );
    }
    if double > 0 {
        return Err(MortarError::Fatal(format!(
            "{caller}: This is not conforming! Number of edges used twice: {double} (out of {})",
            inds.len()
        )));
    }
    Ok(())
}
