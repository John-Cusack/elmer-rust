//! The normal projector (`NormalProjector`, MortarUtils.F90:1845-2020):
//! `NormalProjectorWeak1D` (MortarUtils.F90:2704-3127) with
//! `TemporalSegmentMortarAssembly` on a 2D mesh, `NormalProjectorWeak`
//! (MortarUtils.F90:2026-2696) with `TemporalTriangleMortarAssembly` on a
//! 3D one.
//!
//! Each slave element moves into its own normal-tangential frame, the
//! master elements near it with it: the tangential coordinates are then
//! the interface coordinates of a level projector. A master element is a
//! candidate when its centre is within `Projector Max Distance` of the
//! slave's (at least 1.2 times the mean of the largest element sizes), its
//! tangential range meets the slave's, its normal range comes within the
//! distance, and its normal faces the slave's (`Max Search Normal`, -0.1).
//! The normals are those of the boundary elements turned away from their
//! `Left` parents (`PeriodicFlip` of `CreateInterfaceMeshes`).
//!
//! Ported: nodal dofs of linear lines (2D) and linear triangles and
//! quadrilaterals (3D), `Mortar BC Scaling`, `Mortar BC Gauss Points` (3D).
//! Refused: the biorthogonal basis, `Create Dual Projector`, p-elements,
//! parallel runs with halo elements, the debugging output keywords
//! (`Projector Save Element Index`, `Projector Debug Element Index`,
//! `Projector Save Fraction`).

use std::collections::BTreeMap;

use elmer_core::{BasisEval, ElemId, Logger, MeshView, Params};
use elmer_fe::{element_info, element_type, gauss_points, MetricStatus};
use elmer_interp::geom::{global_to_local, point_in_element, PointTol};
use elmer_interp::shape::Shape;

use crate::interface::InterfaceMesh;
use crate::level::{line_normal, surface_normal, temporal_segment_mortar, Segment, SegmentAssembly, SegmentCoeffs};
use crate::projector::Projector;
use crate::MortarError;

fn fe(e: elmer_fe::FeError) -> MortarError {
    MortarError::Fatal(e.to_string())
}

fn flag(p: &dyn Params, k: &str) -> bool {
    p.logical(k).unwrap_or(false)
}

/// What `NormalProjector` takes of the model.
pub struct NormalOptions<'a> {
    pub bc: &'a dyn Params,
    pub solver: Option<&'a dyn Params>,
    pub mesh: &'a dyn MeshView,
    pub coord_dim: usize,
    /// `Mortar BC Scaling`, 1 by default.
    pub node_scale: f64,
    /// A parallel run: the partition's own elements are not told apart.
    pub parallel: bool,
}

/// `NormalVector( Element, Nodes, Check = .TRUE., Parent = Left, Turn )` of
/// `CreateInterfaceMeshes` (MortarUtils.F90:320-330): whether the normal of
/// each interface element's boundary element turns to point away from its
/// `Left` parent (`CheckNormalDirectionParent`, ElementGeometry.F90): the
/// vector from the element's point (`u = v = 0`, a triangle's centre) to
/// the parent's centre has a positive component along it.
pub(crate) fn periodic_flip(mesh: &dyn MeshView, m: &InterfaceMesh) -> Result<Vec<bool>, MortarError> {
    const CALLER: &str = "CreateInterfaceMeshes";
    let mut st = MetricStatus::default();
    let mut b = BasisEval::default();
    let mut point_of = |code: u16, x: &[[f64; 3]], uvw: [f64; 3]| -> Result<[f64; 3], MortarError> {
        element_info(element_type(code).map_err(fe)?, x, uvw, 3, &mut st, &mut b).map_err(fe)?;
        Ok(std::array::from_fn(|a| b.basis.iter().zip(x).fold(0.0, |s, (bi, xi)| s + bi * xi[a])))
    };
    let third = 1.0 / 3.0;
    (0..m.n_bulk())
        .map(|e| {
            let te = mesh.element(m.parent(e));
            let x: Vec<[f64; 3]> = te.nodes.iter().map(|&k| mesh.coord(k)).collect();
            let (normal, uvw) = match (te.etype.0, mesh.dim()) {
                (202, 2) => (line_normal(202, &x, 0.0)?, [0.0; 3]),
                (303, 3) => (surface_normal(303, &x, third, third)?, [third, third, 0.0]),
                (404, 3) => (surface_normal(404, &x, 0.0, 0.0)?, [0.0; 3]),
                (c, d) => {
                    return Err(MortarError::Unsupported(format!(
                        "{CALLER}: normal projector on boundary elements of type {c} in a {d}D mesh"
                    )))
                }
            };
            let parent = te.parents[0].ok_or_else(|| {
                // NormalVector then checks against the bodies instead.
                MortarError::Unsupported(format!("{CALLER}: normal projector on a boundary element without a left parent"))
            })?;
            let pe = mesh.element(parent);
            let puvw = match pe.etype.0 {
                202 | 404 | 808 => [0.0; 3],
                303 => [third, third, 0.0],
                504 => [0.25; 3],
                706 => [third, third, 0.0],
                c => return Err(MortarError::Unsupported(format!("{CALLER}: normal projector with parents of type {c}"))),
            };
            let px: Vec<[f64; 3]> = pe.nodes.iter().map(|&k| mesh.coord(k)).collect();
            let p = point_of(te.etype.0, &x, uvw)?;
            let c = point_of(pe.etype.0, &px, puvw)?;
            Ok((c[0] - p[0]) * normal[0] + (c[1] - p[1]) * normal[1] + (c[2] - p[2]) * normal[2] > 0.0)
        })
        .collect()
}

/// `TangentDirections( Normal, Tangent1 )` without `Tangent2`
/// (ElementUtils.F90:2634-2670, the "2D tangent only" branch):
/// `(n_y, -n_x, 0)` normalised, so that `(t, n)` is a right-handed frame.
/// The call with both tangents takes `(-n_y, n_x, 0)` (or `(0, -n_z,
/// n_y)`) instead; that branch is `elmer_solver::tangent_directions`.
fn tangent_direction(n: [f64; 3]) -> [f64; 3] {
    let t = [n[1], -n[0], 0.0];
    let s = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    t.map(|v| v / s)
}

/// `SUM( a * r )` of two 3-vectors.
fn dot(a: [f64; 3], r: [f64; 3]) -> f64 {
    a[0] * r[0] + a[1] * r[1] + a[2] * r[2]
}

/// `NormalProjector( BMesh2, BMesh1, BC )`: the Galerkin projector of the
/// slave `b1` onto the master `b2` in local normal-tangential frames.
pub fn normal_projector(
    b2: &InterfaceMesh,
    b1: &InterfaceMesh,
    o: &NormalOptions<'_>,
    log: &dyn Logger,
) -> Result<Projector, MortarError> {
    const CALLER: &str = "NormalProjector";
    log.info(CALLER, "Creating projector using local normal-tangential coordinates", 7);
    let bc = o.bc;
    if o.parallel {
        return Err(MortarError::Unsupported("the normal projector in parallel".into()));
    }
    let mut mesh_dim = o.mesh.dim();
    if mesh_dim == 3 && b1.n_bulk() > 0 && b1.element(ElemId(0)).etype.family() == 2 {
        log.warn(CALLER, "Enforcing 1D integration for 1D boundary elements in 3D mesh!?");
        mesh_dim = 2;
    }
    if flag(bc, "create dual projector") {
        return Err(MortarError::Unsupported("Create Dual Projector with the normal projector".into()));
    }
    // `Use Biorthogonal Basis`, else the solver's `Eliminate Linear
    // Constraints`.
    let biorth = bc
        .logical("use biorthogonal basis")
        .unwrap_or_else(|| o.solver.is_some_and(|s| flag(s, "eliminate linear constraints")));
    if biorth {
        return Err(MortarError::Unsupported("the biorthogonal basis with the normal projector".into()));
    }
    // NodePerm: every slave node.
    let mut node_perm = vec![0usize; o.mesh.n_nodes()];
    for e in 0..b1.n_bulk() {
        for &k in b1.element(ElemId(e as u32)).nodes {
            node_perm[b1.inv_perm[k as usize] as usize] = 1;
        }
    }
    let mut n = 0usize;
    for p in node_perm.iter_mut() {
        if *p > 0 {
            n += 1;
            *p = n;
        }
    }
    log.info(CALLER, &format!("Initial number of slave dofs: {n}"), 10);
    // `Max Search Normal`; its default -0.1 is a single precision constant.
    let max_normal_dot = bc.real("max search normal").unwrap_or(f64::from(-0.1f32));
    let flip1 = periodic_flip(o.mesh, b1)?;
    let flip2 = periodic_flip(o.mesh, b2)?;
    let mut inv_perm = vec![elmer_core::NO_DOF; n];
    let mut list: Vec<BTreeMap<u32, f64>> = vec![BTreeMap::new(); n];
    let sides = Sides { b1, b2, flip1: &flip1, flip2: &flip2 };
    if mesh_dim == 3 {
        // `Projector Max Distance` of the boundary, else of the solver.
        let max_distance = bc
            .real("projector max distance")
            .or_else(|| o.solver.and_then(|s| s.real("projector max distance")))
            .unwrap_or(0.0);
        normal_weak(&sides, o, max_normal_dot, max_distance, &node_perm, &mut inv_perm, &mut list, log)?;
    } else {
        normal_weak_1d(&sides, o, max_normal_dot, &node_perm, &mut inv_perm, &mut list, log)?;
    }

    let mut rows = vec![0usize];
    let mut cols = Vec::new();
    let mut values = Vec::new();
    for row in &list {
        for (&c, &v) in row {
            cols.push(c);
            values.push(v);
        }
        rows.push(cols.len());
    }
    log.info(CALLER, &format!("Number of rows in projector: {}", list.len()), 12);
    log.info(CALLER, &format!("Number of entries in projector: {}", values.len()), 12);
    let set = inv_perm.iter().filter(|&&p| p != elmer_core::NO_DOF).count();
    if set > 0 {
        log.info(CALLER, &format!("Projector % InvPerm set for dofs: {set}"), 7);
    }
    if set < n {
        log.warn(CALLER, &format!("Projector % InvPerm not set in for dofs: {}", n - set));
    }
    log.info(CALLER, "Projector created", 10);
    Ok(Projector {
        rows,
        cols,
        values,
        inv_perm,
        projector_bc: 0,
        galerkin: true,
        slave_scale: 1.0,
        master_scale: 1.0,
        mortar_perm: false,
        rhs: None,
        diag: None,
        active: None,
        child: None,
        nitsche: false,
    })
}

/// The two interface meshes with their `PeriodicFlip`.
struct Sides<'a> {
    b1: &'a InterfaceMesh,
    b2: &'a InterfaceMesh,
    flip1: &'a [bool],
    flip2: &'a [bool],
}

/// `NormalProjectorWeak1D` for linear line elements.
fn normal_weak_1d(
    s: &Sides<'_>,
    o: &NormalOptions<'_>,
    max_normal_dot: f64,
    node_perm: &[usize],
    inv_perm: &mut [u32],
    list: &mut [BTreeMap<u32, f64>],
    log: &dyn Logger,
) -> Result<(), MortarError> {
    const CALLER: &str = "NormalProjectorWeak1D";
    log.info(CALLER, "Creating weak constraints using a 1D normal integrator", 8);
    let (b1, b2) = (s.b1, s.b2);
    if o.bc.get("projector save element index").is_some() {
        return Err(MortarError::Unsupported(format!("{CALLER}: projector save element index")));
    }
    // The routine's own `Projector Max Distance`, of the boundary only.
    let mut max_distance = o.bc.real("projector max distance").unwrap_or(0.0);
    let ends = |m: &InterfaceMesh, e: usize| -> Result<([f64; 3], [f64; 3]), MortarError> {
        let el = m.element(ElemId(e as u32));
        if el.etype.family() != 2 {
            return Err(MortarError::Fatal(format!("{CALLER}: We should only treat segments here!")));
        }
        if el.etype.0 != 202 {
            return Err(MortarError::Unsupported(format!("{CALLER}: elements of type {}", el.etype.0)));
        }
        Ok((m.coords[el.nodes[0] as usize], m.coords[el.nodes[1] as usize]))
    };
    // The largest element of either side and the master centres.
    let mut max_h = [0.0f64; 2];
    let mut centre2 = Vec::with_capacity(b2.n_bulk());
    for (im, m) in [b1, b2].into_iter().enumerate() {
        for e in 0..m.n_bulk() {
            let (p, q) = ends(m, e)?;
            let d = [p[0] - q[0], p[1] - q[1]];
            max_h[im] = max_h[im].max((d[0] * d[0] + d[1] * d[1]).sqrt());
            if im == 1 {
                centre2.push([(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0]);
            }
        }
    }
    let elem_h = 0.5 * (max_h[0] + max_h[1]);
    if max_distance < elem_h {
        log.info(CALLER, "Increasing search distance radius", 5);
        // `1.2 * ElemH` with a single precision 1.2.
        max_distance = f64::from(1.2f32) * elem_h;
    }
    let seg = element_type(202).map_err(fe)?;
    let ip = gauss_points(elmer_core::ElementType(202), Some(seg.gauss_points2)).map_err(fe)?;
    let ip_sum: f64 = ip.s.iter().sum();
    let shape = Shape::get(202).ok_or_else(|| MortarError::Unsupported("the line element shape".into()))?;
    let mut st = MetricStatus::default();
    let mut bs = BasisEval::default();
    let c = SegmentCoeffs { arc_coeff: 1.0, node_coeff: 1.0, node_scale: o.node_scale, sgn0: 1.0 };
    let (mut tot_hits, mut tot_ref, mut tot_sum) = (0usize, 0.0f64, 0.0f64);
    let (mut max_err, mut min_err) = (0.0f64, f64::MAX);
    let (mut max_ind, mut min_ind) = (0usize, 0usize);
    for ind in 0..b1.n_bulk() {
        let el = b1.element(ElemId(ind as u32));
        let (p, q) = ends(b1, ind)?;
        let mut nodes = vec![[p[0], p[1], 0.0], [q[0], q[1], 0.0]];
        let centre = [(nodes[0][0] + nodes[1][0]) / 2.0, (nodes[0][1] + nodes[1][1]) / 2.0];
        // The element's frame: the normal, turned with the element, and
        // `TangentDirections`.
        let mut normal = line_normal(202, &nodes, 0.0)?;
        if s.flip1[ind] {
            normal = normal.map(|v| -v);
        }
        let tangent = tangent_direction(normal);
        let to_nt = |c: [f64; 3]| {
            let r = [c[0], c[1], 0.0];
            [dot(tangent, r), dot(normal, r), 0.0]
        };
        for c in nodes.iter_mut() {
            *c = to_nt(*c);
        }
        let xmin = nodes[0][0].min(nodes[1][0]);
        let xmax = nodes[0][0].max(nodes[1][0]);
        let dx = xmax - xmin;
        let ymin = nodes[0][1].min(nodes[1][1]);
        let ymax = nodes[0][1].max(nodes[1][1]);
        for c in nodes.iter_mut() {
            c[1] = 0.0;
        }
        element_info(seg, &nodes, [0.0; 3], o.coord_dim, &mut st, &mut bs).map_err(fe)?;
        let ref_area = bs.det_j * ip_sum;
        let mut sum_area = 0.0f64;
        // List_AddMatrixIndex: the rows of the slave nodes exist.
        for &k in el.nodes {
            let j = b1.inv_perm[k as usize];
            let nrow = node_perm[j as usize];
            if nrow != 0 {
                list[nrow - 1].entry(j).or_insert(0.0);
            }
        }
        let mut hits = 0usize;
        for indm in 0..b2.n_bulk() {
            if (centre[0] - centre2[indm][0]).abs() > max_distance || (centre[1] - centre2[indm][1]).abs() > max_distance {
                continue;
            }
            let (p, q) = ends(b2, indm)?;
            let mut nodes_m = vec![to_nt(p), to_nt(q)];
            let xminm = nodes_m[0][0].min(nodes_m[1][0]);
            let xmaxm = nodes_m[0][0].max(nodes_m[1][0]);
            if xminm > xmax || xmaxm < xmin {
                continue;
            }
            let yminm = nodes_m[0][1].min(nodes_m[1][1]);
            let ymaxm = nodes_m[0][1].max(nodes_m[1][1]);
            if yminm > ymax + max_distance || ymaxm < ymin - max_distance {
                continue;
            }
            // The master's normal in the slave's frame, where the slave's
            // is (0, 1): facing ones have a negative second component.
            let mut normal_m = line_normal(202, &nodes_m, 0.0)?;
            if s.flip2[indm] {
                normal_m = normal_m.map(|v| -v);
            }
            if normal_m[1] >= max_normal_dot {
                continue;
            }
            let cut = [[xmin.max(xminm), 0.0, 0.0], [xmax.min(xmaxm), 0.0, 0.0]];
            let dxcut = cut[1][0] - cut[0][0];
            if dxcut < 1.0e-12 || dxcut < 1.0e-8 * dx {
                continue;
            }
            hits += 1;
            for c in nodes_m.iter_mut() {
                c[1] = 0.0;
            }
            let g = Segment { cut: &cut, nodes: &nodes, nodes_m: &nodes_m, shape, shape_m: shape };
            let mut a = SegmentAssembly { node_perm, inv_perm: &mut *inv_perm, list: &mut *list, sum_area: &mut sum_area };
            temporal_segment_mortar(b1, ind, b2, indm, &g, &c, o.coord_dim, &mut a)?;
        }
        tot_hits += hits;
        tot_sum += sum_area;
        tot_ref += ref_area;
        let err = sum_area / ref_area;
        if err > max_err {
            max_err = err;
            max_ind = ind + 1;
        }
        if err < min_err {
            min_err = err;
            min_ind = ind + 1;
        }
    }
    let es = elmer_solver::fortran_fmt::es;
    log.info(CALLER, &format!("Number of integration pairs: {tot_hits}"), 10);
    log.info(CALLER, &format!("Total reference length:{}", es(tot_ref, 12, 5)), 8);
    log.info(CALLER, &format!("Total integrated length:{}", es(tot_sum, 12, 5)), 8);
    log.info(CALLER, &format!("Average ratio in length integration:{}", es(tot_sum / tot_ref, 12, 3)), 8);
    log.info(
        CALLER,
        &format!("Maximum relative discrepancy in length (element: {max_ind}):{}", es(max_err - 1.0, 12, 4)),
        8,
    );
    log.info(
        CALLER,
        &format!("Minimum relative discrepancy in length (element: {min_ind}):{}", es(min_err - 1.0, 12, 4)),
        8,
    );
    Ok(())
}

/// The nodes of element `e` of `m`.
fn element_nodes(m: &InterfaceMesh, e: usize) -> Vec<[f64; 3]> {
    m.element(ElemId(e as u32)).nodes.iter().map(|&k| m.coords[k as usize]).collect()
}

/// `NormalProjectorWeak` (MortarUtils.F90:2026-2696) for linear triangles
/// and quadrilaterals: in the slave's frame `(t1, t2, n)` the common
/// polygon of the slave and a facing master element (edge crossings and
/// corners inside the other, sorted by angle about their centre, close
/// points merged) is cut into a fan of triangles, each integrated by
/// `TemporalTriangleMortarAssembly`. The master loop of a slave stops once
/// its area is covered.
#[allow(clippy::too_many_arguments)]
fn normal_weak(
    s: &Sides<'_>,
    o: &NormalOptions<'_>,
    max_normal_dot: f64,
    mut max_distance: f64,
    node_perm: &[usize],
    inv_perm: &mut [u32],
    list: &mut [BTreeMap<u32, f64>],
    log: &dyn Logger,
) -> Result<(), MortarError> {
    const CALLER: &str = "NormalProjectorWeak";
    log.info(CALLER, "Creating weak constraints using a normal integrator", 8);
    let (b1, b2) = (s.b1, s.b2);
    for key in ["projector save element index", "projector debug element index", "projector save fraction"] {
        if o.bc.get(key).is_some() {
            return Err(MortarError::Unsupported(format!("{CALLER}: {key}")));
        }
    }
    let tri = element_type(303).map_err(fe)?;
    let ipt = match o.bc.integer("mortar bc gauss points") {
        Some(n) if n > 0 => gauss_points(elmer_core::ElementType(303), Some(n as usize)),
        _ => gauss_points(elmer_core::ElementType(303), None),
    }
    .map_err(fe)?;
    log.info(CALLER, &format!("Number of integration points for temporal triangle: {}", ipt.s.len()), 7);
    let check = |m: &InterfaceMesh, e: usize| -> Result<(u16, &'static Shape), MortarError> {
        let code = m.element(ElemId(e as u32)).etype.0;
        if code != 303 && code != 404 {
            return Err(MortarError::Unsupported(format!("{CALLER}: elements of type {code}")));
        }
        let shape = Shape::get(code).ok_or_else(|| MortarError::Unsupported(format!("{CALLER}: the shape of {code}")))?;
        Ok((code, shape))
    };
    // Element sizes from the corner ranges, the master centres.
    let (mut max_h, mut min_h) = ([0.0f64; 2], [f64::MAX; 2]);
    let mut centre2 = Vec::with_capacity(b2.n_bulk());
    for (im, m) in [b1, b2].into_iter().enumerate() {
        for e in 0..m.n_bulk() {
            check(m, e)?;
            let x = element_nodes(m, e);
            let range = |a: usize| {
                x.iter().map(|c| c[a]).fold(f64::NEG_INFINITY, f64::max) - x.iter().map(|c| c[a]).fold(f64::INFINITY, f64::min)
            };
            let d = [range(0), range(1), range(2)];
            let h = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            max_h[im] = max_h[im].max(h);
            min_h[im] = min_h[im].min(h);
            if im == 1 {
                let ne = x.len() as f64;
                centre2.push(std::array::from_fn::<f64, 3, _>(|a| x.iter().fold(0.0, |s, c| s + c[a]) / ne));
            }
        }
    }
    let tol_s = 1.0e-8 * min_h[0].min(min_h[1]);
    let elem_h = 0.5 * (max_h[0] + max_h[1]);
    if max_distance < elem_h {
        log.info(CALLER, "Increasing search distance radius", 5);
        // `1.2 * ElemH` with a single precision 1.2.
        max_distance = f64::from(1.2f32) * elem_h;
    }
    // `RefArea*(1.0_dp - 1.0e-6)`: a single precision 1.0e-6.
    let covered = 1.0 - f64::from(1.0e-6f32);
    let tol = PointTol { local: Some(1.0e-8), ..Default::default() };
    let cd = o.coord_dim;
    let mut st = MetricStatus::default();
    let (mut bt, mut bs, mut bm) = (BasisEval::default(), BasisEval::default(), BasisEval::default());
    let (mut tot_cands, mut tot_hits, mut edge_hits, mut corner_hits) = (0usize, 0usize, 0usize, 0usize);
    let (mut initial_hits, mut active_hits, mut max_sub, mut max_sub_elem) = (0usize, 0usize, 0usize, 0usize);
    let (mut tot_ref, mut tot_sum) = (0.0f64, 0.0f64);
    let (mut max_err, mut min_err) = (0.0f64, f64::MAX);
    let (mut max_ind, mut min_ind) = (0usize, 0usize);
    let (mut min_depth, mut max_depth) = (f64::MAX, f64::MIN);
    for ind in 0..b1.n_bulk() {
        let el = b1.element(ElemId(ind as u32));
        let (code, shape) = check(b1, ind)?;
        let def = element_type(code).map_err(fe)?;
        let mut nodes = element_nodes(b1, ind);
        let ne = nodes.len();
        let nef = ne as f64;
        let centre: [f64; 3] = std::array::from_fn(|a| nodes.iter().fold(0.0, |s, c| s + c[a]) / nef);
        let (u0, v0) = if code == 303 { (1.0 / 3.0, 1.0 / 3.0) } else { (0.0, 0.0) };
        let mut normal = surface_normal(code, &nodes, u0, v0)?;
        if s.flip1[ind] {
            normal = normal.map(|v| -v);
        }
        // TangentDirections( Normal, Tangent, Tangent2 ), the two-tangent
        // branch (ElementUtils.F90:2634-2670).
        let (t1, t2) = elmer_solver::tangent_directions(normal);
        let to_nt = |c: [f64; 3]| [dot(t1, c), dot(t2, c), dot(normal, c)];
        for c in nodes.iter_mut() {
            *c = to_nt(*c);
        }
        let min_of = |v: &[[f64; 3]], a: usize| v.iter().map(|c| c[a]).fold(f64::INFINITY, f64::min);
        let max_of = |v: &[[f64; 3]], a: usize| v.iter().map(|c| c[a]).fold(f64::NEG_INFINITY, f64::max);
        let (xmin, xmax, ymin, ymax) = (min_of(&nodes, 0), max_of(&nodes, 0), min_of(&nodes, 1), max_of(&nodes, 1));
        let (zmin, zmax) = (min_of(&nodes, 2), max_of(&nodes, 2));
        let zave = nodes.iter().fold(0.0, |s, c| s + c[2]) / nef;
        for c in nodes.iter_mut() {
            c[2] = 0.0;
        }
        element_info(def, &nodes, [0.0; 3], cd, &mut st, &mut bs).map_err(fe)?;
        let ref_area = bs.det_j * gauss_points(el.etype, None).map_err(fe)?.s.iter().sum::<f64>();
        let mut sum_area = 0.0f64;
        for &k in el.nodes {
            let j = b1.inv_perm[k as usize];
            let nrow = node_perm[j as usize];
            if nrow != 0 {
                list[nrow - 1].entry(j).or_insert(0.0);
            }
        }
        let (mut elem_cands, mut elem_hits) = (0usize, 0usize);
        for indm in 0..b2.n_bulk() {
            if (0..3).any(|a| (centre[a] - centre2[indm][a]).abs() > max_distance) {
                continue;
            }
            let elm = b2.element(ElemId(indm as u32));
            let (code_m, shape_m) = check(b2, indm)?;
            let def_m = element_type(code_m).map_err(fe)?;
            let mut nodes_m: Vec<[f64; 3]> = element_nodes(b2, indm).into_iter().map(to_nt).collect();
            let ne_m = nodes_m.len();
            let xminm = min_of(&nodes_m, 0);
            if xminm > xmax {
                continue;
            }
            let xmaxm = max_of(&nodes_m, 0);
            if xmaxm < xmin {
                continue;
            }
            let yminm = min_of(&nodes_m, 1);
            if yminm > ymax {
                continue;
            }
            let ymaxm = max_of(&nodes_m, 1);
            if ymaxm < ymin {
                continue;
            }
            if min_of(&nodes_m, 2) > zmax + max_distance || max_of(&nodes_m, 2) < zmin - max_distance {
                continue;
            }
            // The master's normal in the slave's frame, where the slave's
            // is (0, 0, 1).
            let (um, vm) = if code_m == 303 { (1.0 / 3.0, 1.0 / 3.0) } else { (0.0, 0.0) };
            let mut normal_m = surface_normal(code_m, &nodes_m, um, vm)?;
            if s.flip2[indm] {
                normal_m = normal_m.map(|v| -v);
            }
            if normal_m[2] >= max_normal_dot {
                continue;
            }
            for c in nodes_m.iter_mut() {
                c[2] = 0.0;
            }
            elem_cands += 1;
            // The polygon: edge crossings, then the corners of either
            // element inside the other.
            let (mut x, mut y): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
            let mut corner = vec![false; ne];
            let mut corner_m = vec![false; ne_m];
            for i in 0..ne {
                let i2 = if i + 1 >= ne { 0 } else { i + 1 };
                let (x1, y1, x2, y2) = (nodes[i][0], nodes[i][1], nodes[i2][0], nodes[i2][1]);
                for im in 0..ne_m {
                    let i2m = if im + 1 >= ne_m { 0 } else { im + 1 };
                    let (x1m, y1m, x2m, y2m) = (nodes_m[im][0], nodes_m[im][1], nodes_m[i2m][0], nodes_m[i2m][1]);
                    // A(2,2) column-major.
                    let mut a = [x2 - x1, y2 - y1, x1m - x2m, y1m - y2m];
                    let det_a = a[0] * a[3] - a[2] * a[1];
                    let abs_a = (a[0].abs() + a[2].abs()) * (a[1].abs() + a[3].abs());
                    if det_a.abs() < 1.0e-8 * abs_a + 1.0e-20 {
                        continue;
                    }
                    let b = [x1m - x1, y1m - y1];
                    elmer_fe::invert_matrix(&mut a, 2).ok_or_else(|| MortarError::Fatal(format!("{CALLER}: singular edge system")))?;
                    let c = [a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1]];
                    if c.iter().any(|&v| v < 0.0) || c.iter().any(|&v| v > 1.0) {
                        continue;
                    }
                    x.push(x1 + c[0] * (x2 - x1));
                    y.push(y1 + c[0] * (y2 - y1));
                    if c[0].abs() < 1.0e-6 {
                        corner[i] = true;
                    } else if (c[0] - 1.0).abs() < 1.0e-6 {
                        corner[i2] = true;
                    }
                    if c[1].abs() < 1.0e-6 {
                        corner_m[im] = true;
                    } else if (c[1] - 1.0).abs() < 1.0e-6 {
                        corner_m[i2m] = true;
                    }
                    edge_hits += 1;
                }
            }
            for i in (0..ne).filter(|&i| !corner[i]) {
                let p = [nodes[i][0], nodes[i][1], 0.0];
                if p[0] < xminm - tol_s || p[0] > xmaxm + tol_s || p[1] < yminm - tol_s || p[1] > ymaxm + tol_s {
                    continue;
                }
                if point_in_element(shape_m, &nodes_m, p, tol, false, cd).inside {
                    x.push(p[0]);
                    y.push(p[1]);
                    corner_hits += 1;
                }
            }
            for i in (0..ne_m).filter(|&i| !corner_m[i]) {
                let p = [nodes_m[i][0], nodes_m[i][1], 0.0];
                if p[0] < xmin - tol_s || p[0] > xmax + tol_s || p[1] < ymin - tol_s || p[1] > ymax + tol_s {
                    continue;
                }
                if point_in_element(shape, &nodes, p, tol, false, cd).inside {
                    x.push(p[0]);
                    y.push(p[1]);
                    corner_hits += 1;
                }
            }
            let kmax = x.len();
            if kmax < 3 {
                continue;
            }
            initial_hits += kmax;
            let xt = x.iter().sum::<f64>() / kmax as f64;
            let yt = y.iter().sum::<f64>() / kmax as f64;
            let mut phi: Vec<f64> = (0..kmax).map(|k| (y[k] - yt).atan2(x[k] - xt)).collect();
            let mut inds: Vec<usize> = (0..kmax).collect();
            crate::generic::sort_r(&mut inds, &mut phi);
            let mut x: Vec<f64> = inds.iter().map(|&k| x[k]).collect();
            let mut y: Vec<f64> = inds.iter().map(|&k| y[k]).collect();
            let mut j = 0;
            for k in 1..kmax {
                let dist = (x[j] - x[k]).powi(2) + (y[j] - y[k]).powi(2);
                if dist > tol_s {
                    j += 1;
                    if j != k {
                        x[j] = x[k];
                        y[j] = y[k];
                    }
                }
            }
            let kmax = j + 1;
            if kmax < 3 {
                continue;
            }
            elem_hits += 1;
            active_hits += kmax;
            if kmax > max_sub {
                max_sub = kmax;
                max_sub_elem = ind + 1;
            }
            // `Depth` is taken after the master's normal coordinates are
            // zeroed, so it is the slave's mean depth.
            let depth = zave - nodes_m.iter().fold(0.0, |s, c| s + c[2]) / ne_m as f64;
            max_depth = max_depth.max(depth);
            min_depth = min_depth.min(depth);
            for k in 0..kmax - 2 {
                let d_area = 0.5 * ((x[k + 1] - x[0]) * (y[k + 2] - y[0]) - (x[k + 2] - x[0]) * (y[k + 1] - y[0])).abs();
                if d_area < tol_s * tol_s * ref_area {
                    continue;
                }
                let tnodes = [[x[0], y[0], 0.0], [x[k + 1], y[k + 1], 0.0], [x[k + 2], y[k + 2], 0.0]];
                // TemporalTriangleMortarAssembly.
                let mut area = 0.0f64;
                let mut degenerate = false;
                for g in 0..ipt.s.len() {
                    if element_info(tri, &tnodes, [ipt.u[g], ipt.v[g], ipt.w[g]], cd, &mut st, &mut bt).is_err() {
                        break;
                    }
                    if bt.det_j < 1.0e-12 {
                        degenerate = true;
                        break;
                    }
                    let xq = bt.basis[0] * tnodes[0][0] + bt.basis[1] * tnodes[1][0] + bt.basis[2] * tnodes[2][0];
                    let yq = bt.basis[0] * tnodes[0][1] + bt.basis[1] * tnodes[1][1] + bt.basis[2] * tnodes[2][1];
                    let weight = bt.det_j * ipt.s[g];
                    area += weight;
                    let uvw = global_to_local(shape, &nodes, [xq, yq, 0.0], cd);
                    if element_info(def, &nodes, uvw, cd, &mut st, &mut bs).is_err() {
                        continue;
                    }
                    let uvw_m = global_to_local(shape_m, &nodes_m, [xq, yq, 0.0], cd);
                    if element_info(def_m, &nodes_m, uvw_m, cd, &mut st, &mut bm).is_err() {
                        continue;
                    }
                    for jn in 0..ne {
                        let jj = b1.inv_perm[el.nodes[jn] as usize];
                        let nrow = node_perm[jj as usize];
                        if nrow == 0 {
                            continue;
                        }
                        inv_perm[nrow - 1] = jj;
                        let val = bs.basis[jn] * weight;
                        let row = &mut list[nrow - 1];
                        for i in 0..ne {
                            *row.entry(b1.inv_perm[el.nodes[i] as usize]).or_insert(0.0) += bs.basis[i] * val;
                        }
                        for i in 0..ne_m {
                            *row.entry(b2.inv_perm[elm.nodes[i] as usize]).or_insert(0.0) += -o.node_scale * bm.basis[i] * val;
                        }
                    }
                }
                // A degenerate triangle returns before `SumArea` grows.
                if !degenerate {
                    sum_area += area;
                }
            }
            if sum_area > ref_area * covered {
                break;
            }
        }
        tot_cands += elem_cands;
        tot_hits += elem_hits;
        tot_sum += sum_area;
        tot_ref += ref_area;
        let err = sum_area / ref_area;
        if err > max_err {
            max_err = err;
            max_ind = ind + 1;
        }
        if err < min_err {
            min_err = err;
            min_ind = ind + 1;
        }
    }
    let es = elmer_solver::fortran_fmt::es;
    for (what, n) in [
        ("Number of integration pair candidates", tot_cands),
        ("Number of integration pairs", tot_hits),
        ("Number of edge intersections", edge_hits),
        ("Number of corners inside element", corner_hits),
        ("Number of initial corners", initial_hits),
        ("Number of active corners", active_hits),
        ("Number of most subelement corners", max_sub),
        ("Element of most subelement corners", max_sub_elem),
    ] {
        log.info(CALLER, &format!("{what}: {n}"), 10);
    }
    log.info(CALLER, &format!("Total reference area:{}", es(tot_ref, 12, 5)), 8);
    log.info(CALLER, &format!("Total integrated area:{}", es(tot_sum, 12, 5)), 8);
    log.info(CALLER, &format!("Average ratio in area integration:{}", es(tot_sum / tot_ref, 15, 6)), 5);
    log.info(
        CALLER,
        &format!("Maximum relative discrepancy in areas (element: {max_ind}):{}", es(max_err - 1.0, 12, 4)),
        6,
    );
    log.info(
        CALLER,
        &format!("Minimum relative discrepancy in areas (element: {min_ind}):{}", es(min_err - 1.0, 12, 4)),
        6,
    );
    log.info(CALLER, &format!("Minimum depth in normal direction:{}", es(min_depth, 12, 4)), 8);
    log.info(CALLER, &format!("Maximum depth in normal direction:{}", es(max_depth, 12, 4)), 8);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 2D frame `(t, n)` of `TangentDirections( Normal, Tangent )` is
    /// right-handed: `t x n = +z`, so a line keeps its orientation in it.
    #[test]
    fn tangent_direction_makes_a_right_handed_frame() {
        for a in [0.0f64, 0.7, 2.0, -2.5] {
            let n = [a.cos(), a.sin(), 0.0];
            let t = tangent_direction(n);
            assert!((t[0] * n[1] - t[1] * n[0] - 1.0).abs() < 1e-15, "{a}");
            assert!(dot(t, n).abs() < 1e-15);
            // A line along t has its NormalVector along n in the frame.
            let ends = [[0.0, 0.0, 0.0], [t[0], t[1], 0.0]];
            let nt: Vec<[f64; 3]> = ends.iter().map(|&r| [dot(t, r), dot(n, r), 0.0]).collect();
            let nl = line_normal(202, &nt, 0.0).unwrap();
            assert!((nl[1] - 1.0).abs() < 1e-15, "{a}: {nl:?}");
        }
    }
}
