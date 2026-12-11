//! `AddProjectorWeakGeneric` (MortarUtils.F90:4346-5567) for nodal dofs: the
//! Galerkin level projector of a 3D mesh, whose interface meshes have been
//! mapped to a plane `(x, y)`.
//!
//! Each slave element is intersected with every master element it may
//! overlap: the polygon of edge-edge crossings and of the corners of either
//! element inside the other, sorted by angle about its centre (`SortR`),
//! with nearby points merged, is cut into a fan of triangles. Each triangle
//! is integrated with the `GaussPoints2` rule of the triangle (or `Mortar BC
//! Gauss Points`): row `nrow` of slave node `j` gets `N_j N_i w` on the
//! slave nodes and `-sgn NodeScale N_j M_k w` on the master nodes.
//!
//! With a repeating (rotational) interface the master element is shifted by
//! whole periods `ArcRange` until it meets the slave element, and an
//! antisymmetric one changes sign on odd periods. Ported: nodal dofs, the
//! edge dofs of the lowest-order Piola basis and of the Whitney basis
//! (`GetEdgeBasis`) on triangles and quadrilaterals (`DoEdges`: row
//! of slave edge `j` gets `W_j . W_i w` on the slave edges and `-sgn
//! EdgeScale W_j . M_k w` on the master edges, entries above 1e-12),
//! `Projector Node Multiplier`, `Projector Edge Multiplier`, `Projector Max
//! Distance`, full circles, and axial interfaces (`Naxial`, `Axial Projector
//! Periods`): elements prefiltered by their radius range, the master turned
//! about the axis by whole periods found from the elements' angles.
//! With a biorthogonal basis each triangle also gives the dual rows
//! (`Projector % Child`): the slave basis times the inverse of the slave
//! mass matrix on the triangle, row `i` scaled by the integral of basis `i`.
//! On p elements (`pElemBasis`) the slave and master functions are the p
//! basis of the mesh faces, on the p reference triangle (but not in the
//! mass matrix of the biorthogonal basis, as the Fortran has it), and the
//! edge and face dofs are rows and columns too unless `Projector Linear
//! Basis` (`pElemProj`).
//! Refused (by the caller): other edge bases, the dual
//! Lagrange coefficients, `Projector Symmetry X/Y`; here `Axial Projector
//! Periods` on a full circle.

use std::collections::BTreeMap;

use elmer_core::{BasisEval, ElemId, ElementType, Logger, MeshView};
use elmer_fe::{element_info, element_type, gauss_points, MetricStatus};
use elmer_interp::geom::{global_to_local, point_in_element, PointTol};
use elmer_interp::shape::Shape;
use elmer_solver::PFace;

use crate::interface::InterfaceMesh;
use crate::MortarError;

fn fe(e: elmer_fe::FeError) -> MortarError {
    MortarError::Fatal(format!("AddProjectorWeakGeneric: {e}"))
}

/// `SortR(n, a, b)` (GeneralUtils.F90): `b` descending (the heap is built
/// for the minimum), `a` permuted with it.
/// Elmer's heapsort, including where it stores the sifted entry, so that
/// ties end up where the Fortran puts them.
pub(crate) fn sort_r(a: &mut [usize], b: &mut [f64]) {
    let n = b.len();
    if n <= 1 {
        return;
    }
    // 1-based indices as in the Fortran.
    let (mut l, mut ir) = (n / 2 + 1, n);
    loop {
        let (ra, rb);
        if l > 1 {
            l -= 1;
            ra = a[l - 1];
            rb = b[l - 1];
        } else {
            ra = a[ir - 1];
            rb = b[ir - 1];
            a[ir - 1] = a[0];
            b[ir - 1] = b[0];
            ir -= 1;
            if ir == 1 {
                a[0] = ra;
                b[0] = rb;
                return;
            }
        }
        let mut i = l;
        let mut j = l + l;
        while j <= ir {
            if j < ir && b[j - 1] > b[j] {
                j += 1;
            }
            if rb > b[j - 1] {
                a[i - 1] = a[j - 1];
                b[i - 1] = b[j - 1];
                i = j;
                j += i;
            } else {
                j = ir + 1;
            }
            a[i - 1] = ra;
            b[i - 1] = rb;
        }
    }
}

/// The edge rows of `AddProjectorWeakGeneric` (`DoEdges`, lowest-order
/// Piola basis on triangles).
pub(crate) struct GenericEdges<'a> {
    /// `EdgePerm`: 1-based row within the edge block, 0 if not a row.
    pub edge_perm: &'a [usize],
    pub edge_row0: usize,
    /// `Mesh % NumberOfNodes`: edge `k`'s dof is `n_nodes + k`.
    pub n_nodes: usize,
    /// `Projector Edge Multiplier`.
    pub edge_coeff: f64,
    /// `EdgeScale` (= `NodeScale`).
    pub edge_scale: f64,
    pub basis: crate::projector::FaceEdgeBasis<'a>,
    /// `PiolaVersion`: the basis at the p-reference triangle's point, with
    /// its nodal basis; else `GetEdgeBasis` at the standard element's
    /// point, the nodal basis `ElementInfo`'s.
    pub piola: bool,
    /// `FaceRow0`: the face rows follow the edge rows.
    pub face_row0: usize,
    /// The first face dof of a boundary element's mesh face.
    pub face_dof0: crate::projector::FaceDof0<'a>,
    /// In a parallel run, the parent mesh's elements of other partitions:
    /// their faces give no face rows.
    pub halo: Option<&'a [bool]>,
}

impl GenericEdges<'_> {
    /// `Parallel .AND. Element % PartIndex /= ParEnv % MyPe` of the slave
    /// element with parent mesh element `parent` (MortarUtils.F90:5360-5362).
    fn skips_face_rows(&self, parent: elmer_core::ElemId) -> bool {
        self.halo.is_some_and(|h| h[parent.0 as usize])
    }
}

/// The geometry `LevelProjector` sets up for the integrator.
pub(crate) struct GenericSetup<'a> {
    pub node_coeff: f64,
    pub node_scale: f64,
    pub max_distance: Option<f64>,
    /// `ArcCoeff`: `2 pi Radius / 360` for a rotational interface, else 1.
    pub arc_coeff: f64,
    pub xtol: f64,
    pub ytol: f64,
    pub xrange: f64,
    /// `RelTolX`: 1e-6 for a repeating interface or a full circle, else
    /// `RelTolY`.
    pub rel_tol_x: f64,
    pub rel_tol_y: f64,
    pub repeating: bool,
    pub anti_repeating: bool,
    pub full_circle: bool,
    /// `Naxial` (`Axial Projector Periods`): above 1 the periods are turns
    /// about the z axis of the plane, found from the elements' angles.
    pub naxial: i32,
    pub gauss_points: Option<usize>,
    pub coord_dim: usize,
    pub edges: Option<GenericEdges<'a>>,
    /// `BiOrthogonalBasis`, with `DualMaster`: the dual rows
    /// (`Projector % Child`) test with the biorthogonal basis, the master
    /// columns too when `DualMaster`.
    pub biorth: Option<Biorth>,
    pub p: Option<GenericP<'a>>,
}

/// `pElemBasis`: the p faces of the two interface meshes, by element.
#[derive(Clone, Copy)]
pub(crate) struct GenericP<'a> {
    pub slave: &'a [PFace],
    pub master: &'a [PFace],
    /// `pElemProj`: the dofs beyond the nodes are rows and columns.
    pub proj: bool,
}

/// The biorthogonal basis keywords of `LevelProjector`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Biorth {
    pub dual_master: bool,
}

/// `ConvertToPReference(303, u, v, w)`.
fn p_reference_triangle(uvw: [f64; 3]) -> [f64; 3] {
    [2.0 * uvw[0] + uvw[1] - 1.0, 3.0f64.sqrt() * uvw[1], uvw[2]]
}

fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The coordinates of an element, `x` scaled by `arc`, `z` zero.
fn plane_nodes(m: &InterfaceMesh, e: usize, arc: f64) -> Vec<[f64; 3]> {
    m.element(ElemId(e as u32)).nodes.iter().map(|&n| {
        let c = m.coords[n as usize];
        [arc * c[0], c[1], 0.0]
    })
    .collect()
}

/// `SegmentOriginDistance2` (MortarUtils.F90:6309): the squared distance
/// of the origin from the segment `(x1,y1)`-`(x2,y2)`.
fn segment_origin_distance2(x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    let eps = f64::MIN_POSITIVE.sqrt();
    let r2 = x1 * x1 + y1 * y1;
    if r2 <= eps {
        return r2;
    }
    let s2 = (x1 - x2).powi(2) + (y1 - y2).powi(2);
    if s2 <= eps {
        return r2;
    }
    let q = (x1 * (x1 - x2) + y1 * (y1 - y2)) / (r2 * s2).sqrt();
    if q <= 0.0 {
        r2
    } else if q >= 1.0 {
        x2 * x2 + y2 * y2
    } else {
        let xc = x1 + q * (x2 - x1);
        let yc = y1 + q * (y2 - y1);
        xc * xc + yc * yc
    }
}

/// The angles (degrees) of the first `ne` nodes of an axial projector's
/// element, the centre node (`center`, its index in the element) taking the
/// mean of the others; mapped to `[0, 360]` when they span 180 degrees or
/// more (`wide`). Returns the angles' minimum and maximum
/// (MortarUtils.F90:4555-4611, 4774-4809).
fn axial_angles(nodes: &[[f64; 3]], ne: usize, center: Option<usize>, wide: &dyn Fn(f64, f64) -> bool) -> (f64, f64) {
    let rad2deg = 180.0 / std::f64::consts::PI;
    // The release build vectorizes this loop (MortarUtils.F90:4577-4579,
    // 4772-4774) two nodes at a time through libmvec's atan2.
    let (y, x): (Vec<f64>, Vec<f64>) = nodes[..ne].iter().map(|c| (c[1], c[0])).unzip();
    let mut alpha: Vec<f64> = elmer_fe::libmvec::atan2_vec_loop(&y, &x, 2).into_iter().map(|a| rad2deg * a).collect();
    let mean = |alpha: &mut Vec<f64>, j: usize| {
        alpha[j] = 0.0;
        alpha[j] = alpha.iter().sum::<f64>() / (ne - 1) as f64;
    };
    if let Some(j) = center {
        mean(&mut alpha, j);
    }
    let (mut amin, mut amax) = (min_of(alpha.iter().copied()), max_of(alpha.iter().copied()));
    if wide(amin, amax) {
        for a in alpha.iter_mut() {
            if *a < 0.0 {
                *a += 360.0;
            }
        }
        if let Some(j) = center {
            mean(&mut alpha, j);
        }
        (amin, amax) = (min_of(alpha.iter().copied()), max_of(alpha.iter().copied()));
    }
    (amin, amax)
}

/// The smallest and largest squared distance of an element's corners and
/// edges from the origin (MortarUtils.F90:4558-4574).
fn radius_range2(nodes: &[[f64; 3]], ne: usize) -> (f64, f64) {
    let rmax2 = nodes[..ne].iter().map(|c| c[0] * c[0] + c[1] * c[1]).fold(0.0, f64::max);
    let rmin2 = (0..ne)
        .map(|j| {
            let k = if j + 1 >= ne { 0 } else { j + 1 };
            segment_origin_distance2(nodes[j][0], nodes[j][1], nodes[k][0], nodes[k][1])
        })
        .fold(f64::MAX, f64::min);
    (rmin2, rmax2)
}

/// Turns the plane nodes by `dalpha` radians about the origin.
fn rotate(nodes: &mut [[f64; 3]], dalpha: f64) {
    for c in nodes.iter_mut() {
        let (x0, y0) = (c[0], c[1]);
        c[0] = dalpha.cos() * x0 - dalpha.sin() * y0;
        c[1] = dalpha.sin() * x0 + dalpha.cos() * y0;
    }
}

fn min_of(v: impl Iterator<Item = f64>) -> f64 {
    v.fold(f64::INFINITY, f64::min)
}
fn max_of(v: impl Iterator<Item = f64>) -> f64 {
    v.fold(f64::NEG_INFINITY, f64::max)
}

/// `Element % TYPE % NumberOfEdges` of a face element.
fn n_edges(code: u16) -> Result<usize, MortarError> {
    match code / 100 {
        3 => Ok(3),
        4 => Ok(4),
        _ => Err(MortarError::Unsupported(format!("generic level projector on boundary elements of type {code}"))),
    }
}

/// The shape `GlobalToLocal` uses: the linear element of the corners
/// (`LinCode = 101 * ne`) for a higher-order one.
fn linear_shape(code: u16, ne: usize) -> Result<&'static Shape, MortarError> {
    let lin = (101 * ne) as u16;
    let c = if code != lin { lin } else { code };
    Shape::get(c).ok_or_else(|| MortarError::Unsupported(format!("level projector on element type {code}")))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn weak_generic(
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    s: &GenericSetup<'_>,
    node_perm: &[usize],
    inv_perm: &mut [u32],
    list: &mut [BTreeMap<u32, f64>],
    mut child: Option<&mut [BTreeMap<u32, f64>]>,
    log: &dyn Logger,
) -> Result<(), MortarError> {
    const CALLER: &str = "AddProjectorWeakGeneric";
    log.info(CALLER, "Creating weak constraints using a generic integrator", 8);
    let arc_tol = s.arc_coeff * s.xtol;
    let arc_range = s.arc_coeff * s.xrange;
    let dist_tol = arc_tol * arc_tol + s.ytol * s.ytol;
    let tri = element_type(303).map_err(fe)?;
    let ngp = s.gauss_points.unwrap_or(tri.gauss_points2);
    let ip = gauss_points(ElementType(303), Some(ngp)).map_err(fe)?;
    let tol = PointTol { local: Some(1.0e-8), ..Default::default() };
    let cd = s.coord_dim;
    let mut st = MetricStatus::default();
    let (mut bt, mut bs, mut bm) = (BasisEval::default(), BasisEval::default(), BasisEval::default());
    let (mut tot_cands, mut tot_hits, mut edge_hits, mut corner_hits) = (0usize, 0usize, 0usize, 0usize);
    let (mut initial_hits, mut active_hits, mut max_sub, mut max_sub_elem) = (0usize, 0usize, 0usize, 0usize);
    let (mut tot_ref, mut tot_sum) = (0.0f64, 0.0f64);
    let (mut max_err, mut min_err) = (0.0f64, f64::MAX);
    let (mut max_ind, mut min_ind) = (0usize, 0usize);
    let (mut nslave, mut nmaster) = (0usize, 0usize);
    let naxial = s.naxial;
    if naxial > 1 && s.full_circle {
        return Err(MortarError::Unsupported("Axial Projector Periods on a full circle".into()));
    }
    // The centre nodes of an axial interface, where the angle is undefined
    // (MortarUtils.F90:4484-4508).
    let centre = |m: &InterfaceMesh| m.coords.iter().position(|c| c[0] * c[0] + c[1] * c[1] < 1.0e-20);
    let (center_i, center_im) = if naxial > 1 { (centre(b1), centre(b2)) } else { (None, None) };
    let center_of = |m: &InterfaceMesh, e: usize, ne: usize, c: Option<usize>| {
        c.and_then(|c| m.element(ElemId(e as u32)).nodes[..ne].iter().position(|&k| k as usize == c))
    };
    let z_range = |m: &InterfaceMesh, e: usize, ne: usize| -> (f64, f64) {
        let z = m.element(ElemId(e as u32)).nodes[..ne].iter().map(|&n| m.coords[n as usize][2]);
        (min_of(z.clone()), max_of(z))
    };
    for ind in 0..b1.n_bulk() {
        let el = b1.element(ElemId(ind as u32));
        let code = el.etype.0;
        let def = element_type(code).map_err(fe)?;
        let n = el.nodes.len();
        let ne = n_edges(code)?;
        let shape = linear_shape(code, ne)?;
        let mut nodes = plane_nodes(b1, ind, s.arc_coeff);
        let (mut rmin2, mut rmax2, mut amin, mut amax) = (0.0, 0.0, 0.0, 0.0);
        if naxial > 1 {
            (rmin2, rmax2) = radius_range2(&nodes, ne);
            (amin, amax) = axial_angles(&nodes, ne, center_of(b1, ind, ne, center_i), &|a, b| b - a >= 180.0);
        }
        let mut left_circle = false;
        if s.full_circle {
            left_circle = nodes[..ne].iter().all(|c| c[0].abs() > s.arc_coeff * 90.0);
            if left_circle {
                for c in nodes.iter_mut().take(n) {
                    if c[0] < 0.0 {
                        c[0] += s.arc_coeff * 360.0;
                    }
                }
            }
        }
        let xmin = min_of(nodes[..ne].iter().map(|c| c[0]));
        let xmax = max_of(nodes[..ne].iter().map(|c| c[0]));
        let ymin = min_of(nodes[..ne].iter().map(|c| c[1]));
        let ymax = max_of(nodes[..ne].iter().map(|c| c[1]));
        let (zmin, zmax) = z_range(b1, ind, ne);
        let pf = s.p.map(|p| &p.slave[ind]);
        // `Indexes(1:nd)` (the nodes alone off p elements), and how many
        // of them are rows and columns.
        let ix: Vec<u32> = match pf {
            Some(f) => f.dofs.clone(),
            None => el.nodes.iter().map(|&k| b1.inv_perm[k as usize]).collect(),
        };
        let nd = ix.len();
        let nr = if s.p.is_some_and(|p| p.proj) { nd } else { n };
        let ref_area = match pf {
            Some(f) => {
                f.basis.eval(el.etype, &nodes, [0.0; 3], &mut bs).map_err(MortarError::Fatal)?;
                bs.det_j * f.weight
            }
            None => {
                element_info(def, &nodes, [0.0; 3], cd, &mut st, &mut bs).map_err(fe)?;
                bs.det_j * gauss_points(el.etype, None).map_err(fe)?.s.iter().sum::<f64>()
            }
        };
        let mut sum_area = 0.0f64;
        // List_AddMatrixIndex: the rows of the slave dofs exist.
        for &j in &ix[..nr] {
            let nrow = node_perm[j as usize];
            if nrow != 0 {
                list[nrow - 1].entry(j).or_insert(0.0);
            }
        }
        let (mut elem_cands, mut elem_hits) = (0usize, 0usize);
        for indm in 0..b2.n_bulk() {
            let elm = b2.element(ElemId(indm as u32));
            let code_m = elm.etype.0;
            let def_m = element_type(code_m).map_err(fe)?;
            let n_m = elm.nodes.len();
            let pf_m = s.p.map(|p| &p.master[indm]);
            let ix_m: Vec<u32> = match pf_m {
                Some(f) if s.p.is_some_and(|p| p.proj) => f.dofs.clone(),
                Some(f) => f.dofs[..n_m].to_vec(),
                None => elm.nodes.iter().map(|&k| b2.inv_perm[k as usize]).collect(),
            };
            let ne_corner = (code_m / 100) as usize;
            if let Some(md) = s.max_distance {
                let (zminm, zmaxm) = z_range(b2, indm, ne_corner);
                if zmaxm < zmin - md || zminm > zmax + md {
                    continue;
                }
            }
            let mut nodes_m = plane_nodes(b2, indm, s.arc_coeff);
            let (mut yminm, mut ymaxm) = (0.0, 0.0);
            let (mut aminm, mut amaxm) = (0.0, 0.0);
            if naxial <= 1 {
                yminm = min_of(nodes_m[..ne_corner].iter().map(|c| c[1]));
                if yminm > ymax {
                    continue;
                }
                ymaxm = max_of(nodes_m[..ne_corner].iter().map(|c| c[1]));
                if ymaxm < ymin {
                    continue;
                }
            } else {
                // The radius first: it knows no periods.
                let (rmin2m, rmax2m) = radius_range2(&nodes_m, ne_corner);
                if rmax2m < rmin2 || rmin2m > rmax2 {
                    continue;
                }
                (aminm, amaxm) = axial_angles(&nodes_m, ne_corner, center_of(b2, indm, ne_corner, center_im), &|a, b| b - a > 180.0);
            }
            if left_circle {
                if nodes_m[..ne_corner].iter().all(|c| c[0].abs() - s.arc_coeff * 90.0 < arc_tol) {
                    continue;
                }
                for c in nodes_m[..ne_corner].iter_mut() {
                    if c[0] < 0.0 {
                        c[0] += s.arc_coeff * 360.0;
                    }
                }
            }
            let (mut nrange, mut nrange1, mut nrange2) = (0i64, 0i64, 0i64);
            if s.repeating && naxial > 1 {
                // The master turned by whole periods onto the slave.
                let n = f64::from(naxial);
                nrange1 = (n * (amaxm - amin + s.rel_tol_x) / 360.0).floor() as i64;
                nrange2 = (n * (amax - aminm + s.rel_tol_x) / 360.0).floor() as i64;
                if (nrange1 - nrange2).rem_euclid(i64::from(naxial)) == 0 {
                    nrange2 = nrange1;
                }
                if nrange1.rem_euclid(i64::from(naxial)) != 0 {
                    rotate(&mut nodes_m, nrange1 as f64 * 2.0 * std::f64::consts::PI / n);
                }
                nrange = nrange1;
            } else if s.repeating {
                let xminm = min_of(nodes_m.iter().map(|c| c[0]));
                let xmaxm = max_of(nodes_m.iter().map(|c| c[0]));
                nrange1 = ((xmaxm - xmin + arc_tol) / arc_range).floor() as i64;
                nrange2 = ((xmax - xminm + arc_tol) / arc_range).floor() as i64;
                if nrange1 != 0 {
                    for c in nodes_m.iter_mut() {
                        c[0] -= nrange1 as f64 * arc_range;
                    }
                }
                nrange = nrange1;
            }
            let mut xminm = min_of(nodes_m[..ne_corner].iter().map(|c| c[0]));
            let mut xmaxm = max_of(nodes_m[..ne_corner].iter().map(|c| c[0]));
            if s.full_circle && !left_circle && xmaxm - xminm > s.arc_coeff * 180.0 {
                continue;
            }
            let ne_m = n_edges(code_m)?;
            let shape_m = linear_shape(code_m, ne_m)?;
            // Label 200; label 100 shifts a repeating master once more.
            loop {
                // An axial turn moves y too: its check waits until here.
                let y_apart = naxial > 1 && {
                    yminm = min_of(nodes_m.iter().map(|c| c[1]));
                    ymaxm = max_of(nodes_m.iter().map(|c| c[1]));
                    yminm > ymax || ymaxm < ymin
                };
                if !(xminm > xmax || xmaxm < xmin || y_apart) {
                    elem_cands += 1;
                    let mut x: Vec<f64> = Vec::new();
                    let mut y: Vec<f64> = Vec::new();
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
                            elmer_fe::invert_matrix(&mut a, 2)
                                .ok_or_else(|| MortarError::Fatal(format!("{CALLER}: singular edge system")))?;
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
                    for i in 0..ne {
                        if corner[i] {
                            continue;
                        }
                        let p = [nodes[i][0], nodes[i][1], 0.0];
                        if p[0] < xminm - arc_tol || p[0] > xmaxm + arc_tol || p[1] < yminm - s.ytol || p[1] > ymaxm + s.ytol {
                            continue;
                        }
                        if point_in_element(Shape::get(code_m).unwrap_or(shape_m), &nodes_m, p, tol, false, cd).inside {
                            x.push(p[0]);
                            y.push(p[1]);
                            corner_hits += 1;
                        }
                    }
                    for i in 0..ne_m {
                        if corner_m[i] {
                            continue;
                        }
                        let p = [nodes_m[i][0], nodes_m[i][1], 0.0];
                        if p[0] < xmin - arc_tol || p[0] > xmax + arc_tol || p[1] < ymin - s.ytol || p[1] > ymax + s.ytol {
                            continue;
                        }
                        if point_in_element(Shape::get(code).unwrap_or(shape), &nodes, p, tol, false, cd).inside {
                            x.push(p[0]);
                            y.push(p[1]);
                            corner_hits += 1;
                        }
                    }
                    let mut kmax = x.len();
                    if kmax >= 3 {
                        let sgn0: f64 = if s.anti_repeating && nrange.rem_euclid(2) != 0 { -1.0 } else { 1.0 };
                        initial_hits += kmax;
                        let xt = x.iter().sum::<f64>() / kmax as f64;
                        let yt = y.iter().sum::<f64>() / kmax as f64;
                        // MortarUtils.F90:5031-5034, which the release build
                        // vectorizes four corners at a time (the loop also
                        // stores the integer inds) through libmvec's atan2.
                        let dy: Vec<f64> = y.iter().map(|&v| v - yt).collect();
                        let dx: Vec<f64> = x.iter().map(|&v| v - xt).collect();
                        let mut phi = elmer_fe::libmvec::atan2_vec_loop(&dy, &dx, 4);
                        let mut inds: Vec<usize> = (0..kmax).collect();
                        sort_r(&mut inds, &mut phi);
                        let xs: Vec<f64> = inds.iter().map(|&k| x[k]).collect();
                        let ys: Vec<f64> = inds.iter().map(|&k| y[k]).collect();
                        let (mut x, mut y) = (xs, ys);
                        let mut j = 0;
                        for k in 1..kmax {
                            let dist = (x[j] - x[k]).powi(2) + (y[j] - y[k]).powi(2);
                            if dist > dist_tol {
                                j += 1;
                                if j != k {
                                    x[j] = x[k];
                                    y[j] = y[k];
                                }
                            }
                        }
                        kmax = j + 1;
                        if kmax >= 3 {
                            elem_hits += 1;
                            active_hits += kmax;
                            if kmax > max_sub {
                                max_sub = kmax;
                                max_sub_elem = ind + 1;
                            }
                            for k in 0..kmax - 2 {
                                let d_area = 0.5
                                    * ((x[k + 1] - x[0]) * (y[k + 2] - y[0]) - (x[k + 2] - x[0]) * (y[k + 1] - y[0])).abs();
                                if d_area < s.rel_tol_y * s.rel_tol_y * ref_area {
                                    continue;
                                }
                                let tnodes = [[x[0], y[0], 0.0], [x[k + 1], y[k + 1], 0.0], [x[k + 2], y[k + 2], 0.0]];
                                // The biorthogonal basis on the triangle
                                // (MortarUtils.F90:5129-5180): the slave
                                // mass matrix's inverse, row i scaled by
                                // the integral of basis i.
                                let mut mass = Vec::new();
                                if s.biorth.is_some() {
                                    mass = vec![0.0; nd * nd];
                                    let mut coeff = vec![0.0; nd];
                                    for g in 0..ip.s.len() {
                                        if element_info(tri, &tnodes, [ip.u[g], ip.v[g], ip.w[g]], cd, &mut st, &mut bt).is_err() {
                                            break;
                                        }
                                        let xq = bt.basis[0] * tnodes[0][0] + bt.basis[1] * tnodes[1][0] + bt.basis[2] * tnodes[2][0];
                                        let yq = bt.basis[0] * tnodes[0][1] + bt.basis[1] * tnodes[1][1] + bt.basis[2] * tnodes[2][1];
                                        let wtemp = bt.det_j * ip.s[g];
                                        let uvw = global_to_local(shape, &nodes[..ne], [xq, yq, 0.0], cd);
                                        // A p triangle at the standard element's
                                        // point: no ConvertToPReference here.
                                        let bad = match pf {
                                            Some(f) => f.basis.eval(el.etype, &nodes, uvw, &mut bs).is_err(),
                                            None => element_info(def, &nodes, uvw, cd, &mut st, &mut bs).is_err(),
                                        };
                                        if bad {
                                            continue;
                                        }
                                        for i in 0..nd {
                                            for j in 0..nd {
                                                mass[i + j * nd] += wtemp * bs.basis[i] * bs.basis[j];
                                            }
                                            coeff[i] += wtemp * bs.basis[i];
                                        }
                                    }
                                    elmer_fe::invert_matrix(&mut mass, nd)
                                        .ok_or_else(|| MortarError::Fatal(format!("{CALLER}: singular biorthogonal mass matrix")))?;
                                    for i in 0..nd {
                                        for j in 0..nd {
                                            mass[i + j * nd] *= coeff[i];
                                        }
                                    }
                                }
                                for g in 0..ip.s.len() {
                                    if element_info(tri, &tnodes, [ip.u[g], ip.v[g], ip.w[g]], cd, &mut st, &mut bt).is_err() {
                                        break;
                                    }
                                    let xq = bt.basis[0] * tnodes[0][0] + bt.basis[1] * tnodes[1][0] + bt.basis[2] * tnodes[2][0];
                                    let yq = bt.basis[0] * tnodes[0][1] + bt.basis[1] * tnodes[1][1] + bt.basis[2] * tnodes[2][1];
                                    let wtemp = bt.det_j * ip.s[g];
                                    sum_area += wtemp;
                                    let uvw = global_to_local(shape, &nodes[..ne], [xq, yq, 0.0], cd);
                                    let uvw_m = global_to_local(shape_m, &nodes_m[..ne_m], [xq, yq, 0.0], cd);
                                    // With edges `ElementInfo( TrueElement, ..., EdgeBasis )`
                                    // on the p-reference triangle gives the nodal basis too.
                                    let (mut wb, mut wbm) = (Vec::new(), Vec::new());
                                    if let Some(ed) = s.edges.as_ref().filter(|ed| !ed.piola) {
                                        // ElementInfo( TrueElement, ..., dBasisdx ) and
                                        // GetEdgeBasis at the standard element's point.
                                        let gi: Vec<i64> = el.nodes.iter().map(|&k| i64::from(b1.inv_perm[k as usize])).collect();
                                        element_info(def, &nodes, uvw, cd, &mut st, &mut bs).map_err(fe)?;
                                        wb = (ed.basis)(code, &nodes[..n], &gi, uvw)
                                            .map_err(|e| MortarError::Fatal(format!("{CALLER}: {e}")))?
                                            .0;
                                        let gim: Vec<i64> = elm.nodes.iter().map(|&k| i64::from(b2.inv_perm[k as usize])).collect();
                                        if element_info(def_m, &nodes_m, uvw_m, cd, &mut st, &mut bm).is_err() {
                                            continue;
                                        }
                                        let Ok((w, _)) = (ed.basis)(code_m, &nodes_m[..n_m], &gim, uvw_m) else {
                                            continue;
                                        };
                                        wbm = w;
                                    } else if let Some(ed) = &s.edges {
                                        let gi: Vec<i64> = el.nodes.iter().map(|&k| i64::from(b1.inv_perm[k as usize])).collect();
                                        // ConvertToPReference(303) for triangles only.
                                        let pref = |c: u16, p: [f64; 3]| if c / 100 == 3 { p_reference_triangle(p) } else { p };
                                        let (w, nb) = (ed.basis)(code, &nodes[..n], &gi, pref(code, uvw))
                                            .map_err(|e| MortarError::Fatal(format!("{CALLER}: {e}")))?;
                                        wb = w;
                                        bs.basis.clear();
                                        bs.basis.extend_from_slice(&nb[..n]);
                                        let gim: Vec<i64> = elm.nodes.iter().map(|&k| i64::from(b2.inv_perm[k as usize])).collect();
                                        let Ok((w, nb)) = (ed.basis)(code_m, &nodes_m[..n_m], &gim, pref(code_m, uvw_m)) else {
                                            continue;
                                        };
                                        wbm = w;
                                        bm.basis.clear();
                                        bm.basis.extend_from_slice(&nb[..n_m]);
                                    } else if let (Some(f), Some(fm)) = (pf, pf_m) {
                                        let pref = |c: u16, p: [f64; 3]| if c / 100 == 3 { p_reference_triangle(p) } else { p };
                                        f.basis.eval(el.etype, &nodes, pref(code, uvw), &mut bs).map_err(MortarError::Fatal)?;
                                        if fm.basis.eval(elm.etype, &nodes_m, pref(code_m, uvw_m), &mut bm).is_err() {
                                            continue;
                                        }
                                    } else {
                                        element_info(def, &nodes, uvw, cd, &mut st, &mut bs).map_err(fe)?;
                                        if element_info(def_m, &nodes_m, uvw_m, cd, &mut st, &mut bm).is_err() {
                                            continue;
                                        }
                                    }
                                    // CoeffBasis: the biorthogonal basis here.
                                    let dual: Vec<f64> = if s.biorth.is_some() {
                                        (0..nd).map(|i| (0..nd).map(|j| mass[i + j * nd] * bs.basis[j]).sum()).collect()
                                    } else {
                                        Vec::new()
                                    };
                                    for (jn, &jj) in ix[..nr].iter().enumerate() {
                                        let nrow = node_perm[jj as usize];
                                        if nrow == 0 {
                                            continue;
                                        }
                                        inv_perm[nrow - 1] = jj;
                                        let val = bs.basis[jn] * wtemp;
                                        let row = &mut list[nrow - 1];
                                        nslave += nd;
                                        for (i, &ii) in ix[..nr].iter().enumerate() {
                                            *row.entry(ii).or_insert(0.0) += s.node_coeff * bs.basis[i] * val;
                                        }
                                        for (i, &ii) in ix_m.iter().enumerate() {
                                            nmaster += 1;
                                            *row.entry(ii).or_insert(0.0) +=
                                                -sgn0 * s.node_scale * s.node_coeff * bm.basis[i] * val;
                                        }
                                        if let (Some(bo), Some(ch)) = (s.biorth, child.as_deref_mut()) {
                                            let val_dual = dual[jn] * wtemp;
                                            let row = &mut ch[nrow - 1];
                                            for (i, &ii) in ix[..nr].iter().enumerate() {
                                                *row.entry(ii).or_insert(0.0) += s.node_coeff * bs.basis[i] * val_dual;
                                            }
                                            let vm = if bo.dual_master { val_dual } else { val };
                                            for (i, &ii) in ix_m.iter().enumerate() {
                                                *row.entry(ii).or_insert(0.0) +=
                                                    -sgn0 * s.node_scale * s.node_coeff * bm.basis[i] * vm;
                                            }
                                        }
                                    }
                                    if let Some(ed) = &s.edges {
                                        // `Indexes(nn+1:)`: the face's edge dofs, then its
                                        // face dofs (`vecdofs = edofs + bdofs`).
                                        let dofs = |m: &InterfaceMesh, e: usize, nw: usize| -> Result<Vec<u32>, MortarError> {
                                            let mut d: Vec<u32> = m.element_edges(e).iter().map(|&k| (ed.n_nodes + k as usize) as u32).collect();
                                            let bd = nw.saturating_sub(d.len());
                                            if bd > 0 {
                                                let f0 = (ed.face_dof0)(m.parent(e)).ok_or_else(|| {
                                                    MortarError::Fatal(format!("{CALLER}: a boundary element without its mesh face"))
                                                })?;
                                                d.extend((0..bd).map(|i| (f0 + i) as u32));
                                            }
                                            Ok(d)
                                        };
                                        let ix = dofs(b1, ind, wb.len())?;
                                        let ix_m = dofs(b2, indm, wbm.len())?;
                                        let edofs = b1.element_edges(ind).len();
                                        let bdofs = ix.len() - edofs;
                                        for (j, &jdof) in ix.iter().enumerate() {
                                            let nrow = if j < edofs {
                                                let er = ed.edge_perm[b1.element_edges(ind)[j] as usize];
                                                if er == 0 {
                                                    continue;
                                                }
                                                ed.edge_row0 + er
                                            } else if ed.skips_face_rows(b1.parent(ind)) {
                                                // The partition that owns the face writes its rows.
                                                continue;
                                            } else {
                                                ed.face_row0 + bdofs * ind + (j - edofs) + 1
                                            };
                                            inv_perm[nrow - 1] = jdof;
                                            let row = &mut list[nrow - 1];
                                            for (i, &ii) in ix.iter().enumerate() {
                                                let val = wtemp * dot3(&wb[j], &wb[i]);
                                                if val.abs() > 1.0e-12 {
                                                    nslave += 1;
                                                    *row.entry(ii).or_insert(0.0) += ed.edge_coeff * val;
                                                }
                                            }
                                            for (i, &ii) in ix_m.iter().enumerate() {
                                                let val = -wtemp * sgn0 * dot3(&wb[j], &wbm[i]);
                                                if val.abs() > 1.0e-12 {
                                                    nmaster += 1;
                                                    *row.entry(ii).or_insert(0.0) += ed.edge_scale * ed.edge_coeff * val;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                // Label 100.
                if s.repeating && nrange != nrange2 {
                    if naxial > 1 {
                        rotate(&mut nodes_m, 2.0 * std::f64::consts::PI * (nrange2 - nrange) as f64 / f64::from(naxial));
                    } else {
                        for c in nodes_m.iter_mut() {
                            c[0] += arc_range * (nrange2 - nrange1) as f64;
                        }
                    }
                    nrange = nrange2;
                    xminm = min_of(nodes_m[..ne_m].iter().map(|c| c[0]));
                    xmaxm = max_of(nodes_m[..ne_m].iter().map(|c| c[0]));
                    continue;
                }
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
    log.info(CALLER, &format!("Number of integration pair candidates: {tot_cands}"), 10);
    log.info(CALLER, &format!("Number of integration pairs: {tot_hits}"), 10);
    log.info(CALLER, &format!("Number of edge intersections: {edge_hits}"), 10);
    log.info(CALLER, &format!("Number of corners inside element: {corner_hits}"), 10);
    log.info(CALLER, &format!("Number of initial corners: {initial_hits}"), 10);
    log.info(CALLER, &format!("Number of active corners: {active_hits}"), 10);
    log.info(CALLER, &format!("Number of most subelement corners: {max_sub}"), 10);
    log.info(CALLER, &format!("Element of most subelement corners: {max_sub_elem}"), 10);
    log.info(CALLER, &format!("Total reference area:{}", es(tot_ref, 12, 5)), 8);
    log.info(CALLER, &format!("Total integrated area:{}", es(tot_sum, 12, 5)), 8);
    log.info(CALLER, &format!("Average ratio in area integration:{}", es(tot_sum / tot_ref, 15, 6)), 8);
    log.info(
        CALLER,
        &format!("Maximum relative discrepancy in areas (element: {max_ind}):{}", es(max_err - 1.0, 12, 4)),
        8,
    );
    log.info(
        CALLER,
        &format!("Minimum relative discrepancy in areas (element: {min_ind}):{}", es(min_err - 1.0, 12, 4)),
        8,
    );
    log.info(CALLER, &format!("Number of slave entries: {nslave}"), 10);
    log.info(CALLER, &format!("Number of master entries: {nmaster}"), 10);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sort_r_sorts_descending_and_permutes() {
        let mut b = vec![0.3, -1.0, 2.0, 0.1, -0.5];
        let mut a: Vec<usize> = (0..b.len()).collect();
        sort_r(&mut a, &mut b);
        // As the Fortran sorts: descending.
        assert_eq!(b, vec![2.0, 0.3, 0.1, -0.5, -1.0]);
        assert_eq!(a, vec![2, 0, 3, 4, 1]);
    }

    #[test]
    fn segment_origin_distance2_as_the_fortran() {
        // The nearer end when the origin lies behind either end.
        assert_eq!(segment_origin_distance2(1.0, 0.0, 2.0, 0.0), 1.0);
        assert_eq!(segment_origin_distance2(2.0, 0.0, 1.0, 0.0), 1.0);
        // A degenerate segment, or one starting at the origin.
        assert_eq!(segment_origin_distance2(3.0, 4.0, 3.0, 4.0), 25.0);
        assert_eq!(segment_origin_distance2(0.0, 0.0, 1.0, 1.0), 0.0);
        // q is scaled by |p1| |p1 - p2|, not |p1 - p2|^2: across the x
        // axis q = 1/sqrt(2) where the foot of the normal has 1/2, so the
        // result is 4 - 2 sqrt(2), not the true 1.
        let d = segment_origin_distance2(1.0, 1.0, 1.0, -1.0);
        assert!((d - (4.0 - 2.0 * 2.0f64.sqrt())).abs() < 1e-15, "{d}");
        let d = segment_origin_distance2(1.0, 0.0, 0.0, 1.0);
        let q = 1.0 / 2.0f64.sqrt();
        assert!((d - ((1.0 - q).powi(2) + q * q)).abs() < 1e-15, "{d}");
    }

    #[test]
    fn rotate_turns_about_the_axis() {
        let mut c = [[1.0, 0.0, 0.5]];
        rotate(&mut c, std::f64::consts::FRAC_PI_2);
        assert!(c[0][0].abs() < 1e-15 && (c[0][1] - 1.0).abs() < 1e-15);
        assert_eq!(c[0][2], 0.5);
    }
}
