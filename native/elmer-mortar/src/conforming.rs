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
//! ([`extend_conforming_map`]), on the mesh edges of its dof layout, and
//! with them the face dofs of a Piola basis (`ConformingFacePerm`).

use elmer_core::{Params, Value, NO_DOF};
use elmer_solver::conforming::ConformingMap;

use elmer_core::{ElemId, MeshView};

use crate::interface::{create_interface_meshes, create_interface_meshes_faces, map_interface_coordinate, FaceOf, InterfaceMesh};
use crate::overlay::overlay_interface_meshes;
use crate::projector::{FaceEdgeBasis, ProjectorEnv};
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
/// element; for the face dofs (`ConformingFacePerm`) `Mesh %
/// NumberOfFaces`, the mesh face of a boundary element with its `BDOFs`,
/// the face's edge basis and `EdgeElementStyle`'s `BasisDegree`.
pub struct ConformingEdgeMesh<'a> {
    pub edge_nodes: &'a [[u32; 2]],
    pub max_edge_dofs: usize,
    pub max_face_dofs: usize,
    pub face_of: FaceOf<'a>,
    pub n_faces: usize,
    /// `Find_Face`'s `ElementIndex` (0-based) and `BDOFs`.
    pub face_index: &'a dyn Fn(ElemId) -> Option<(u32, usize)>,
    /// `EdgeElementInfo( Face, ..., ApplyPiolaTransform = .TRUE. )`;
    /// `None` refuses a mesh with face dofs.
    pub face_basis: Option<FaceEdgeBasis<'a>>,
    pub basis_degree: usize,
}

/// `PeriodicPermutation`'s edge part (`DoEdges`, MortarUtils.F90:8730-8828)
/// for every `Conforming BC` boundary, in boundary condition order, added
/// to the node map `map`: the interface meshes with the mesh faces' node
/// order and edges, transformed as for the nodes (`RadialInterfaceMeshes`,
/// `PlaneInterfaceMeshes`, the overlay), then `ConformingEdgePerm`. The
/// edge entries' chains are then resolved as `GeneratePeriodicProjectors`
/// resolves all (MortarUtils.F90:8893-8907); the node entries are left as
/// they are. `DoEdges` needs edge dofs in a 3D mesh and coordinate system,
/// and no `Projector Skip Edges`. A mesh with face dofs then pairs them
/// too (`ConformingFacePerm`), and their chains are resolved with the
/// edges'.
///
/// Refused: more than one dof per edge (`Gradient Basis Functions`), face
/// dofs without a face basis or with `MaxFaceDOFs` other than 2 (the
/// Fortran numbers them `2*(face-1)+j`).
pub fn extend_conforming_map(
    env: &ProjectorEnv<'_>,
    edges: &ConformingEdgeMesh<'_>,
    map: &ConformingMap,
) -> Result<ConformingMap, MortarError> {
    let n0 = env.mesh.n_nodes();
    let n_edges = edges.edge_nodes.len();
    let edofs = edges.max_edge_dofs;
    let nf0 = n0 + edofs * n_edges;
    let n = nf0 + edges.max_face_dofs * edges.n_faces;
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
        if edges.max_face_dofs > 0 && (edges.face_basis.is_none() || edges.max_face_dofs != 2) {
            return Err(MortarError::Unsupported(format!(
                "Conforming BC on a mesh with {} face dofs per face without the lowest-order Piola face basis (ConformingFacePerm)",
                edges.max_face_dofs
            )));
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
        if edges.max_face_dofs > 0 {
            conforming_face_perm(env, &b1, &b2, edges, nf0, &mut perm, &mut flip, radial, anti)?;
        }
    }
    // The chains of the edge and face entries (each only points to one of
    // its kind).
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

/// `CreateFaceCenters` (in `ConformingFacePerm`): the mean `x` and `y` of
/// each interface element's nodes in the interface coordinates.
fn create_face_centers(b: &InterfaceMesh) -> Vec<[f64; 2]> {
    (0..b.n_elements())
        .map(|e| {
            let el = b.element(ElemId(e as u32));
            let n = el.nodes.len() as f64;
            let (mut x, mut y) = (0.0, 0.0);
            for &k in el.nodes {
                x += b.coords[k as usize][0];
                y += b.coords[k as usize][1];
            }
            [x / n, y / n]
        })
        .collect()
}

/// `CheckFaceBasisDirections` (MortarUtils.F90:9947-10085) with `kmax =
/// 0`, as the Fortran runs it, and two face dofs: the face's edge basis at
/// its centre (`EdgeElementInfo` with the Piola transform at `uvw = 0`) on
/// both faces (`xyz` and global nodes `gi` each), each turned by
/// `ATAN2(x, y)` of its node centroid when `radial` and normalised; face
/// dof `i` of the first face takes the face dof `j` of the second whose
/// basis has the inner product `+1` (`swap = j`) or `-1` (`swap = -j`)
/// with it, to `1e-2`. `edofs` is the face's edge dofs (one per node).
fn check_face_basis_directions(
    basis: FaceEdgeBasis<'_>,
    faces: [(&[[f64; 3]], &[i64]); 2],
    edofs: usize,
    radial: bool,
) -> Result<[i32; 2], MortarError> {
    let caller = "ConformingFacePerm";
    let mut eb: [Vec<[f64; 3]>; 2] = [Vec::new(), Vec::new()];
    for (side, (xyz, gi)) in faces.into_iter().enumerate() {
        let n = xyz.len() as f64;
        let r2 = xyz.iter().fold([0.0; 3], |a, p| [a[0] + p[0], a[1] + p[1], a[2] + p[2]]).map(|c| c / n);
        let code = match xyz.len() {
            3 => 303,
            4 => 404,
            k => return Err(MortarError::Unsupported(format!("{caller}: a mesh face of {k} nodes"))),
        };
        let (mut w, _) = basis(code, xyz, gi, [0.0; 3]).map_err(|e| MortarError::Fatal(format!("{caller}: {e}")))?;
        if w.len() < edofs + 2 {
            return Err(MortarError::Fatal(format!(
                "{caller}: the face basis has {} functions, not {}",
                w.len(),
                edofs + 2
            )));
        }
        w.truncate(edofs + 2);
        let phi = r2[0].atan2(r2[1]);
        for v in w.iter_mut() {
            if radial {
                let (x1, y1) = (v[0], v[1]);
                v[0] = phi.cos() * x1 - phi.sin() * y1;
                v[1] = phi.sin() * x1 + phi.cos() * y1;
            }
            let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if s > f64::EPSILON {
                *v = v.map(|c| c / s);
            }
        }
        eb[side] = w;
    }
    let mut swap = [0i32; 2];
    for (i, sw) in swap.iter_mut().enumerate() {
        let a = eb[0][edofs + i];
        for j in 0..2 {
            let b = eb[1][edofs + j];
            let s = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            if (s - 1.0).abs() < 1.0e-2 {
                *sw = j as i32 + 1;
                break;
            } else if (s + 1.0).abs() < 1.0e-2 {
                *sw = -(j as i32 + 1);
                break;
            }
        }
    }
    if swap[0].abs() + swap[1].abs() != 3 {
        return Err(MortarError::Fatal(format!("{caller}: Could not ensure face edge basis directions")));
    }
    Ok(swap)
}

/// `ConformingFacePerm` (MortarUtils.F90:9758-10114): each element of `b1`
/// takes the element of `b2` with the nearest centre in the interface `x`
/// and `y` (the first at the smallest squared distance); a face on both
/// sides keeps its dofs. A pair whose face has two dofs (`BDOFs`) maps
/// them by [`check_face_basis_directions`], flipped where the bases run
/// opposite ways, or with `anti` where they run the same way.
///
/// The Fortran's `CheckFaceBasisDirections` also checks one edge of a
/// face without face dofs; that only counts flips for a message and is
/// not ported.
#[allow(clippy::too_many_arguments)]
fn conforming_face_perm(
    env: &ProjectorEnv<'_>,
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    edges: &ConformingEdgeMesh<'_>,
    nf0: usize,
    perm: &mut [usize],
    flip: &mut [bool],
    radial: bool,
    anti: bool,
) -> Result<(), MortarError> {
    let caller = "ConformingFacePerm";
    env.log.info(caller, "Creating permutation to eliminate conforming face DOFs", 8);
    if edges.n_faces == 0 || edges.max_face_dofs == 0 {
        return Ok(());
    }
    let (nofaces, nofacesm) = (b1.n_elements(), b2.n_elements());
    if nofaces == 0 || nofacesm == 0 {
        return Ok(());
    }
    let Some(basis) = edges.face_basis else {
        return Err(MortarError::Unsupported(format!("{caller}: face dofs without a face basis")));
    };
    if edges.basis_degree > 1 {
        return Err(MortarError::Unsupported(format!(
            "{caller}: Cannot yet handle higher-order basis (CheckFaceBasisDirections)"
        )));
    }
    let face_of = |b: &InterfaceMesh, e: usize| {
        (edges.face_index)(b.parent(e)).ok_or_else(|| {
            MortarError::Fatal(format!("{caller}: boundary element {} has no mesh face", b.parent(e).0 + 1))
        })
    };
    let fx = create_face_centers(b1);
    env.log.info(caller, &format!("Number of faces in slave mesh: {nofaces}"), 10);
    let fxm = create_face_centers(b2);
    env.log.info(caller, &format!("Number of faces in master mesh: {nofacesm}"), 10);
    let mut periodic = vec![usize::MAX; nofaces];
    let mut used = vec![false; nofacesm];
    let (mut same, mut double) = (0usize, 0usize);
    let mut max_min = 0.0f64;
    for (i1, c1) in fx.iter().enumerate() {
        let mut min = f64::MAX;
        let mut mini = 0;
        for (i2, c2) in fxm.iter().enumerate() {
            let ss = (c1[0] - c2[0]).powi(2) + (c1[1] - c2[1]).powi(2);
            if ss < min {
                min = ss;
                mini = i2;
            }
        }
        if face_of(b1, i1)?.0 == face_of(b2, mini)?.0 {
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
        &format!("Maximum minimum deviation in face centers:{:12.4E}", max_min.sqrt()),
        8,
    );
    if same > 0 {
        env.log.info(caller, &format!("Number of faces are the same: {same}"), 8);
    }
    if double > 0 {
        return Err(MortarError::Fatal(format!(
            "{caller}: This is not conforming! Number of faces used twice: {double} (out of {nofaces})"
        )));
    }
    let mut minus = 0usize;
    for (e, &em) in periodic.iter().enumerate() {
        if em == usize::MAX {
            continue;
        }
        let (eind, fdofs) = face_of(b1, e)?;
        let (eindm, _) = face_of(b2, em)?;
        if fdofs != 2 {
            continue;
        }
        let nodes = (edges.face_of)(b1.parent(e)).map(|f| f.0);
        let nodes_m = (edges.face_of)(b2.parent(em)).map(|f| f.0);
        let (Some(nodes), Some(nodes_m)) = (nodes, nodes_m) else {
            return Err(MortarError::Fatal(format!("{caller}: a boundary element without its mesh face")));
        };
        let edofs = nodes.len() * edges.max_edge_dofs;
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| env.mesh.coord(k)).collect();
        let xyz_m: Vec<[f64; 3]> = nodes_m.iter().map(|&k| env.mesh.coord(k)).collect();
        let gi: Vec<i64> = nodes.iter().map(|&k| i64::from(k)).collect();
        let gim: Vec<i64> = nodes_m.iter().map(|&k| i64::from(k)).collect();
        let swap = check_face_basis_directions(basis, [(&xyz, &gi), (&xyz_m, &gim)], edofs, radial)?;
        for (j, &sw) in swap.iter().enumerate() {
            let i0 = nf0 + 2 * eind as usize + j;
            flip[i0] = anti != (sw < 0);
            perm[i0] = nf0 + 2 * eindm as usize + sw.unsigned_abs() as usize;
        }
        minus += swap.iter().filter(|&&s| s < 0).count();
    }
    if minus == 0 {
        env.log.info(caller, "All faces in conforming projector have consistent sign!", 8);
    } else {
        env.log.info(
            caller,
            &format!("Flipped sign of {minus} (out of {}) face projectors", 2 * nofaces),
            6,
        );
    }
    Ok(())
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

#[cfg(test)]
mod tests {
    use super::*;

    /// A stand-in face basis: four zero edge functions, then the two face
    /// functions along the face's first and second sides, each oriented
    /// from the lower to the higher global node.
    fn sides(_code: u16, xyz: &[[f64; 3]], gi: &[i64], _uvw: [f64; 3]) -> Result<(Vec<[f64; 3]>, Vec<f64>), String> {
        let dir = |a: usize, b: usize| {
            let (p, q) = if gi[a] < gi[b] { (a, b) } else { (b, a) };
            std::array::from_fn(|c| xyz[q][c] - xyz[p][c])
        };
        let mut w = vec![[0.0; 3]; 4];
        w.push(dir(0, 1));
        w.push(dir(1, 2));
        Ok((w, Vec::new()))
    }

    #[test]
    fn face_dofs_pair_by_their_basis_directions_across_a_radial_interface() {
        // A face in the plane y = 0 (x > 0) and its copy turned by 90
        // degrees into x = 0 (y > 0): `ATAN2(x, y)` turns both onto the
        // same reference plane.
        let f1 = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.0, 1.0], [1.0, 0.0, 1.0]];
        let f2 = f1.map(|p| [0.0, p[0], p[2]]);
        let g = [0i64, 1, 2, 3];
        let s = check_face_basis_directions(&sides, [(&f1, &g), (&f2, &g)], 4, true).unwrap();
        assert_eq!(s, [1, 2]);
        // The second face numbered backwards along its first side: that
        // face dof runs the other way.
        let gr = [1i64, 0, 2, 3];
        let s = check_face_basis_directions(&sides, [(&f1, &g), (&f2, &gr)], 4, true).unwrap();
        assert_eq!(s, [-1, 2]);
        // Without the radial turn the bases are orthogonal: not conforming.
        assert!(check_face_basis_directions(&sides, [(&f1, &g), (&f2, &g)], 4, false).is_err());
    }
}
