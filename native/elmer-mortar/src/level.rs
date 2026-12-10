//! The level projector of a 2D mesh (`LevelProjector` with
//! `AddProjectorWeak1D` and `TemporalSegmentMortarAssembly`, MortarUtils.F90)
//! and the interface-mesh maps that lead to it: `FlatInterfaceMeshes`,
//! `PlaneInterfaceMeshes` and `RadialInterfaceMeshes`.
//!
//! After the map both interface meshes are lines along `x`. Each slave
//! (`this`) element is cut by every master (`target`) element it overlaps
//! in `x`, and each common segment is integrated with the line's
//! `GaussPoints2` rule: row `nrow` of slave node `j` gets
//! `N_j N_i w` on the slave nodes `i` and `-scale N_j M_k w` on the master
//! nodes `k`.
//!
//! Ported: the Galerkin (weak) projector for nodal dofs of a 2D mesh, with
//! `Projector Node Multiplier`, `Projector Max Distance`, `Mortar BC
//! Scaling` and `Level Projector Eliminate Redundant Nodes`, also on a
//! rotational interface (repeating, anti-repeating or a full circle), and
//! the strong (node-to-segment) projector of nodal dofs
//! (`AddNodalProjectorStrongGeneric`). Refused: the strong projector with
//! edge dofs, the
//! conforming strong one, p-elements, biorthogonal or dual bases of the weak
//! projector and Nitsche. The 3D surface integrator
//! (`AddProjectorWeakGeneric`) is [`crate::generic`]'s.

use std::collections::BTreeMap;

use elmer_core::{BasisEval, ElemId, ElementType, Logger, MeshView, Params, Value};
use elmer_fe::{element_info, element_type, gauss_points, MetricStatus};
use elmer_interp::geom::global_to_local;
use elmer_interp::shape::Shape;

use crate::interface::InterfaceMesh;
use crate::projector::Projector;
use crate::MortarError;

fn flag(p: &dyn Params, k: &str) -> bool {
    p.logical(k).unwrap_or(false)
}

fn fe(e: elmer_fe::FeError) -> MortarError {
    MortarError::Fatal(format!("LevelProjector: {e}"))
}

/// `FlatInterfaceMeshes`: the coordinate the interface is flat in becomes
/// `z`, and in 2D `y` is zeroed. Without `Flat Projector Reduce Dimension`
/// the coordinate is detected anew (the smallest relative extent over both
/// meshes), even when `Flat Projector Coordinate` is given: the Fortran's
/// `Found` is that of the later keyword. Returns the coordinate used
/// (1-based; 0 when none is given and none detected), which the Fortran
/// stores back into the boundary condition.
pub fn flat_interface_meshes(
    b1: &mut InterfaceMesh,
    b2: &mut InterfaceMesh,
    bc: &dyn Params,
    model_dim: usize,
    log: &dyn Logger,
) -> usize {
    log.info("FlatInterfaceMeshes", "Flattening interface meshes to 2D", 8);
    let mut flat = bc.integer("flat projector coordinate").unwrap_or(0).clamp(0, 3) as usize;
    let reduce = bc.logical("flat projector reduce dimension");
    if reduce.is_none() {
        let mut rel1 = 0.0;
        for (j, m) in [&*b1, &*b2].into_iter().enumerate() {
            let (mut max_diff, mut min_diff, mut min_i) = (0.0f64, f64::MAX, 0usize);
            for i in 0..model_dim {
                let mx = m.coords.iter().map(|c| c[i]).fold(f64::NEG_INFINITY, f64::max);
                let mn = m.coords.iter().map(|c| c[i]).fold(f64::INFINITY, f64::min);
                let diff = mx - mn;
                max_diff = max_diff.max(diff);
                if diff < min_diff {
                    min_diff = diff;
                    min_i = i + 1;
                }
            }
            let rel = min_diff / max_diff;
            if j == 0 {
                flat = min_i;
                rel1 = rel;
            } else if rel < rel1 {
                flat = min_i;
            }
        }
        log.info("FlatInterfaceMeshes", &format!("> Flat Projector Coordinate < set to: {flat}"), 4);
    }
    for m in [b1, b2] {
        for c in m.coords.iter_mut() {
            match flat {
                2 => {
                    *c = [c[0], c[2], c[1]];
                    if model_dim == 2 {
                        c[1] = 0.0;
                    }
                }
                1 => {
                    *c = [c[1], c[2], c[0]];
                    if model_dim == 2 {
                        c[1] = 0.0;
                    }
                }
                _ => {}
            }
            if reduce == Some(true) {
                c[2] = 0.0;
            }
        }
    }
    flat
}

/// `NormalVector( Element, Nodes, u, v, .FALSE. )` of a line element.
fn line_normal(code: u16, x: &[[f64; 3]], u: f64) -> Result<[f64; 3], MortarError> {
    let d: Vec<f64> = match code {
        202 => vec![-0.5, 0.5],
        203 => vec![u - 0.5, u + 0.5, -2.0 * u],
        t => {
            return Err(MortarError::Unsupported(format!(
                "Plane Projector Normal detection on boundary elements of type {t}"
            )))
        }
    };
    let dot = |a: usize| d.iter().zip(x).fold(0.0, |s, (di, xi)| s + di * xi[a]);
    let (dxdu, dydu) = (dot(0), dot(1));
    let det = dxdu * dxdu + dydu * dydu;
    if det <= 0.0 {
        return Ok([0.0; 3]);
    }
    let det = 1.0 / det.sqrt();
    Ok([-dydu * det, dxdu * det, 0.0])
}

/// `NormalVector( Element, Nodes, u, v, .FALSE. )` of a linear surface
/// element: `(x_u x x_v) / sqrt(det A)` with the metric `A` of the
/// surface.
fn surface_normal(code: u16, x: &[[f64; 3]], u: f64, v: f64) -> Result<[f64; 3], MortarError> {
    let (du, dv): (Vec<f64>, Vec<f64>) = match code {
        303 => (vec![-1.0, 1.0, 0.0], vec![-1.0, 0.0, 1.0]),
        404 => (
            vec![-(1.0 - v) / 4.0, (1.0 - v) / 4.0, (1.0 + v) / 4.0, -(1.0 + v) / 4.0],
            vec![-(1.0 - u) / 4.0, -(1.0 + u) / 4.0, (1.0 + u) / 4.0, (1.0 - u) / 4.0],
        ),
        t => {
            return Err(MortarError::Unsupported(format!(
                "Plane Projector Normal detection on boundary elements of type {t}"
            )))
        }
    };
    let dot = |d: &[f64], a: usize| d.iter().zip(x).fold(0.0, |s, (di, xi)| s + di * xi[a]);
    let (xu, yu, zu) = (dot(&du, 0), dot(&du, 1), dot(&du, 2));
    let (xv, yv, zv) = (dot(&dv, 0), dot(&dv, 1), dot(&dv, 2));
    let auu = xu * xu + yu * yu + zu * zu;
    let auv = xu * xv + yu * yv + zu * zv;
    let avv = xv * xv + yv * yv + zv * zv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    Ok([(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det])
}

/// `PlaneInterfaceMeshes`: coordinates in the frame `(t1, t2, n)` of the
/// plane normal, `y` zeroed in 2D. Without `Plane Projector Normal` the
/// normal is the area-weighted mean normal of the flatter mesh (the master
/// one negated), which the Fortran stores back into the boundary condition;
/// it is returned.
pub fn plane_interface_meshes(
    b1: &mut InterfaceMesh,
    b2: &mut InterfaceMesh,
    bc: &dyn Params,
    model_dim: usize,
    coord_dim: usize,
    log: &dyn Logger,
) -> Result<[f64; 3], MortarError> {
    log.info("PlaneInterfaceMeshes", "Flattening interface meshes to a plane", 8);
    let given = match bc.get("plane projector normal") {
        Some(Value::Real { data, .. }) if data.len() >= 3 => Some([data[0], data[1], data[2]]),
        _ => None,
    };
    let normal = match given {
        Some(n) => n,
        None => {
            let mut st = MetricStatus::default();
            let mut be = BasisEval::default();
            let (mut pn1, mut planeness1) = ([0.0; 3], 0.0);
            let (mut pn, mut planeness) = ([0.0; 3], 0.0);
            for (j, m) in [&*b1, &*b2].into_iter().enumerate() {
                let mut sum = [0.0f64; 3];
                let mut refsum = 0.0f64;
                let mut normal0: Option<[f64; 3]> = None;
                for e in 0..m.n_bulk() {
                    let el = m.element(ElemId(e as u32));
                    let def = element_type(el.etype.0).map_err(fe)?;
                    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| m.coords[n as usize]).collect();
                    let rule = gauss_points(el.etype, None).map_err(fe)?;
                    for k in 0..rule.s.len() {
                        element_info(def, &xyz, [rule.u[k], rule.v[k], rule.w[k]], coord_dim, &mut st, &mut be)
                            .map_err(fe)?;
                        // NormalVector by the element's own dimension.
                        let mut n = if el.etype.0 >= 300 {
                            surface_normal(el.etype.0, &xyz, rule.u[k], rule.v[k])?
                        } else if model_dim == 3 {
                            return Err(MortarError::Unsupported(
                                "Plane Projector Normal detection on line elements in 3D".into(),
                            ));
                        } else {
                            line_normal(el.etype.0, &xyz, rule.u[k])?
                        };
                        let n0 = *normal0.get_or_insert(n);
                        if n[0] * n0[0] + n[1] * n0[1] + n[2] * n0[2] < 0.0 {
                            n = n.map(|x| -x);
                        }
                        for a in 0..3 {
                            sum[a] += rule.s[k] * be.det_j * n[a];
                        }
                        refsum += rule.s[k] * be.det_j;
                    }
                }
                let length = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
                pn = sum.map(|x| x / length);
                planeness = length / refsum;
                if j == 0 {
                    pn1 = pn;
                    planeness1 = planeness;
                }
            }
            // An exact comparison, as written.
            let n = if planeness1 > planeness {
                log.info("PlaneInterfaceMeshes", "Selecting slave normal", 12);
                pn1
            } else {
                log.info("PlaneInterfaceMeshes", "Selecting master normal", 12);
                pn.map(|x| -x)
            };
            log.info(
                "PlaneInterfaceMeshes",
                &format!("PlaneNormal selected:{:8.3}{:8.3}{:8.3}", n[0], n[1], n[2]),
                8,
            );
            n
        }
    };
    let (t1, t2) = elmer_solver::tangent_directions(normal);
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    for m in [b1, b2] {
        for c in m.coords.iter_mut() {
            let x = *c;
            *c = [dot(&x, &t1), if model_dim == 3 { dot(&x, &t2) } else { 0.0 }, dot(&x, &normal)];
        }
    }
    Ok(normal)
}

/// `RadialInterfaceMeshes`: `(x, y, z) -> (r, z, 0)`.
pub fn radial_interface_meshes(b1: &mut InterfaceMesh, b2: &mut InterfaceMesh, log: &dyn Logger) {
    let mut ext = [[0.0f64; 2]; 2];
    for (k, m) in [b1, b2].into_iter().enumerate() {
        let (mut rmin, mut rmax) = (f64::MAX, f64::MIN);
        for c in m.coords.iter_mut() {
            let r = (c[0] * c[0] + c[1] * c[1]).sqrt();
            let z = c[2];
            *c = [r, z, 0.0];
            rmin = rmin.min(r);
            rmax = rmax.max(r);
        }
        ext[k] = [rmin, rmax];
    }
    let rad = ext[0][1].max(ext[1][1]);
    let err1 = (ext[0][1] - ext[1][1]).abs() / rad;
    let err2 = (ext[0][0] - ext[1][0]).abs() / rad;
    if err1 > 1.0e-3 || err2 > 1.0e-3 {
        log.warn("RadialInterfaceMeshes", "Discrepancy of radius may be too large!");
    }
}

/// `RotationalInterfaceMeshes` (MortarUtils.F90:7272), not cylindrical:
/// each mesh to `(phi, z, r)` with `phi` in degrees, relative to `Cylinder
/// Center` and in the frame of `Cylinder Normal` when given, the slave one
/// offset by `Rotational Projector Angle Offset` (or the boundary's `Mesh
/// Rotate 3`). A mesh crossing 180 degrees is moved to a continuous angle
/// range; one covering all four quadrants is a full circle. A constant `z`
/// is flattened. Returns the radius (the slave's largest), whether the
/// interface is a full circle and, if not, the number of periods (given, or
/// `360 / dfii` of the master when that is an integer). The Fortran also
/// stores `Rotor Radius` and `Rotor Periods` in the Simulation section; they
/// are not kept here.
///
/// `Cylindrical` (the cylindrical projector): whether the slave is a full
/// circle, and the move of its angles past 180 degrees, decide for the
/// master too, and there is no number of periods. `CylinderFit`, which the
/// Fortran calls for it and for `Rotational Projector Center Fit`, stores
/// `Cylinder Center` and `Cylinder Normal` as arrays, which the `Cylinder
/// Center X` ... read here never finds: it changes nothing and is skipped.
pub fn rotational_interface_meshes(
    b1: &mut InterfaceMesh,
    b2: &mut InterfaceMesh,
    bc: &dyn Params,
    simulation: &dyn Params,
    cylindrical: bool,
    log: &dyn Logger,
) -> Result<(f64, bool, Option<i32>), MortarError> {
    const CALLER: &str = "RotationalInterfaceMeshes";
    let rad2deg = 180.0 / std::f64::consts::PI;
    let comp = |k: &str| bc.real(k);
    let cx = [comp("cylinder center x"), comp("cylinder center y"), comp("cylinder center z")];
    let got_center = cx.iter().any(Option::is_some);
    let x0 = cx.map(|v| v.unwrap_or(0.0));
    let nx = [comp("cylinder normal x"), comp("cylinder normal y"), comp("cylinder normal z")];
    let got_normal = nx.iter().any(Option::is_some);
    let normal = nx.map(|v| v.unwrap_or(0.0));
    let (t1, t2) = if got_normal { elmer_solver::tangent_directions(normal) } else { ([0.0; 3], [0.0; 3]) };
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let es = |v: f64| elmer_solver::fortran_fmt::es(v, 12, 3);
    let mut full_circle = false;
    let (mut move_angle, mut fii0) = (false, 0.0f64);
    let mut ext = [[[0.0f64; 3]; 2]; 2];
    for (k, m) in [&mut *b1, &mut *b2].into_iter().enumerate() {
        let mut offset = None;
        if k == 0 {
            offset = bc.real("rotational projector angle offset").or_else(|| bc.real("mesh rotate 3"));
            if offset.is_some() && simulation.logical("rotate in radians") == Some(true) {
                offset = offset.map(|d| d * rad2deg);
            }
        }
        let which = if k == 0 { "this" } else { "target" };
        log.info(CALLER, &format!("Initial extrema for {which} boundary (x,y,z)"), 8);
        for i in 0..3 {
            let mn = m.coords.iter().map(|c| c[i]).fold(f64::INFINITY, f64::min);
            let mx = m.coords.iter().map(|c| c[i]).fold(f64::NEG_INFINITY, f64::max);
            log.info(CALLER, &format!("Coordinate {}: {}{}", i + 1, es(mn), es(mx)), 8);
        }
        for c in m.coords.iter_mut() {
            let mut x = *c;
            if got_center {
                for a in 0..3 {
                    x[a] -= x0[a];
                }
            }
            if got_normal {
                let t = x;
                x = [dot(&t1, &t), dot(&t2, &t), dot(&normal, &t)];
            }
            let mut alpha = rad2deg * x[1].atan2(x[0]);
            let rad = (x[0] * x[0] + x[1] * x[1]).sqrt();
            if let Some(d) = offset {
                alpha = (alpha + d).rem_euclid(360.0);
                if alpha > 180.0 {
                    alpha -= 360.0;
                }
            }
            *c = [alpha, x[2], rad];
        }
        if cylindrical && k == 1 {
            if move_angle {
                for c in m.coords.iter_mut() {
                    if c[0] < fii0 {
                        c[0] += 360.0;
                    }
                }
            }
        } else {
        let (mut hit0, mut hit90, mut hit180, mut hit270) = (false, false, false, false);
        for e in 0..m.n_bulk() {
            let el = m.element(ElemId(e as u32));
            let fmin = el.nodes.iter().map(|&n| m.coords[n as usize][0]).fold(f64::INFINITY, f64::min);
            let fmax = el.nodes.iter().map(|&n| m.coords[n as usize][0]).fold(f64::NEG_INFINITY, f64::max);
            if fmax - fmin > 180.0 {
                hit180 = true;
            } else {
                hit0 |= fmax >= 0.0 && fmin <= 0.0;
                hit90 |= fmax >= 90.0 && fmin <= 90.0;
                hit270 |= fmax >= -90.0 && fmin <= -90.0;
            }
        }
        full_circle = hit0 && hit90 && hit180 && hit270;
        if full_circle {
            log.info(CALLER, "Cylindrical interface seems to be a full circle", 6);
        } else if hit180 {
            let fii = if !hit0 {
                0.0
            } else if !hit270 {
                -90.0
            } else if !hit90 {
                90.0
            } else {
                0.0
            };
            for c in m.coords.iter_mut() {
                if c[0] < fii {
                    c[0] += 360.0;
                }
            }
            move_angle = true;
            fii0 = fii;
        }
        }
        log.info(CALLER, &format!("Transformed extrema for {which} boundary (phi,z,r)"), 8);
        for i in 0..3 {
            let mn = m.coords.iter().map(|c| c[i]).fold(f64::INFINITY, f64::min);
            let mx = m.coords.iter().map(|c| c[i]).fold(f64::NEG_INFINITY, f64::max);
            ext[k][0][i] = mn;
            ext[k][1][i] = mx;
            log.info(CALLER, &format!("Coordinate {}: {}{}", i + 1, es(mn), es(mx)), 8);
        }
        if ext[k][0][2] < f64::EPSILON {
            return Err(MortarError::Fatal(format!("{CALLER}: Radius cannot be almost zero!")));
        }
    }
    let eps_rad = 1.0e-3;
    let radius = ext[0][1][2];
    let err1 = (ext[0][1][2] - ext[0][0][2]) / radius;
    let err2 = (ext[1][1][2] - ext[1][0][2]) / radius;
    log.info(CALLER, &format!("Radius of the rotational interface:{}", es(radius)), 8);
    log.info(CALLER, &format!("Discrepancy from constant radius for Mesh1:{}", es(err1)), 8);
    if err1 > eps_rad {
        log.warn(CALLER, "Discrepancy of radius is rather large!");
    }
    log.info(CALLER, &format!("Discrepancy from constant radius for Mesh2:{}", es(err2)), 8);
    if err2 > eps_rad {
        log.warn(CALLER, "Discrepancy of radius is rather large!");
    }
    let e1 = (ext[0][1][1] - ext[0][0][1]) / radius;
    let e2 = (ext[1][1][1] - ext[1][0][1]) / radius;
    if e1 < eps_rad && e2 < eps_rad {
        log.info(CALLER, "The effective interface meshes are 1D", 8);
        for c in b1.coords.iter_mut().chain(b2.coords.iter_mut()) {
            c[1] = 0.0;
        }
    } else {
        log.info(CALLER, "The effective interface meshes are 2D", 8);
    }
    if cylindrical || full_circle {
        return Ok((radius, full_circle, None));
    }
    let dfii1 = ext[0][1][0] - ext[0][0][0];
    let dfii2 = ext[1][1][0] - ext[1][0][0];
    log.info(CALLER, &format!("This boundary dfii:  {}", es(dfii1)), 8);
    log.info(CALLER, &format!("Target boundary dfii:  {}", es(dfii2)), 8);
    log.info(CALLER, &format!("Discrepancy in dfii:{}", es(2.0 * (dfii1 - dfii2).abs() / (dfii1 + dfii2))), 8);
    let nsym = 360.0 / dfii2;
    let periods = match bc.integer("rotational projector periods") {
        Some(i) => {
            log.info(CALLER, &format!("Using enforced number of periods: {i}"), 8);
            log.info(CALLER, &format!("Suggested number of periods:{}", es(nsym)), 8);
            i
        }
        None => {
            log.info(CALLER, &format!("Suggested sections in target:{}", es(nsym)), 8);
            if (nsym - nsym.round()).abs() < 0.01 || nsym < 1.5 {
                nsym.round() as i32
            } else {
                return Err(MortarError::Fatal(format!("{CALLER}: Check your settings, this cannot be periodic!")));
            }
        }
    };
    Ok((radius, false, Some(periods)))
}

/// `AxialInterfaceMeshes` (MortarUtils.F90:7631-7781), after
/// `FlatInterfaceMeshes`: the number of periods of an axial interface.
/// The angle about `Axial Projector Center` (in the frame of `Axial
/// Projector Normal` when given, else about z) of the nodes past half the
/// largest radius gives each mesh its angular extent `dfii` (the smaller of
/// the extents in `[-180, 180]` and in `[0, 360]`); a mesh hitting all four
/// quadrants is a full circle, one period. Otherwise `360 / min(dfii1,
/// dfii2)`, rounded. `Axial Projector Periods` overrides it; the Fortran
/// stores the computed value there, which a later call then finds, and the
/// width of a rigidly rotating interface does not change. The meshes are
/// not moved.
pub fn axial_interface_meshes(b1: &InterfaceMesh, b2: &InterfaceMesh, bc: &dyn Params, log: &dyn Logger) -> i32 {
    const CALLER: &str = "AxialInterfaceMeshes";
    let rad2deg = 180.0 / std::f64::consts::PI;
    let comp = |k: &str| bc.real(k);
    let cx = [comp("axial projector center x"), comp("axial projector center y"), comp("axial projector center z")];
    let got_center = cx.iter().any(Option::is_some);
    let x0 = cx.map(|v| v.unwrap_or(0.0));
    let nx = [comp("axial projector normal x"), comp("axial projector normal y"), comp("axial projector normal z")];
    let got_normal = nx.iter().any(Option::is_some);
    let normal = nx.map(|v| v.unwrap_or(0.0));
    let (t1, t2) = if got_normal {
        elmer_solver::tangent_directions(normal)
    } else {
        log.info(CALLER, "Assuming axial interface to have z-axis the normal!", 8);
        ([0.0; 3], [0.0; 3])
    };
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let es = |v: f64| elmer_solver::fortran_fmt::es(v, 12, 3);
    let mut full_circle = false;
    let mut dfii = [0.0f64; 2];
    for (k, m) in [b1, b2].into_iter().enumerate() {
        let (mut hit0, mut hit90, mut hit180, mut hit270) = (false, false, false, false);
        let mut maxrad = 0.0f64;
        let (mut minalpha, mut maxalpha) = (f64::MAX, -f64::MAX);
        let (mut minalpha2, mut maxalpha2) = (f64::MAX, -f64::MAX);
        for sweep in 1..=2 {
            for c in &m.coords {
                let mut x = *c;
                if got_center {
                    for a in 0..3 {
                        x[a] -= x0[a];
                    }
                }
                if got_normal {
                    let t = x;
                    x = [dot(&t1, &t), dot(&t2, &t), dot(&normal, &t)];
                }
                let rad = (x[0] * x[0] + x[1] * x[1]).sqrt();
                if sweep == 1 {
                    maxrad = maxrad.max(rad);
                    continue;
                }
                if rad < 0.5 * maxrad {
                    continue;
                }
                hit0 |= x[0] > 0.0 && x[1].abs() < x[0].abs();
                hit90 |= x[1] > 0.0 && x[0].abs() < x[1].abs();
                hit180 |= x[0] < 0.0 && x[1].abs() < x[0].abs();
                hit270 |= x[1] < 0.0 && x[0].abs() < x[1].abs();
                let mut alpha = rad2deg * x[1].atan2(x[0]);
                minalpha = minalpha.min(alpha);
                maxalpha = maxalpha.max(alpha);
                if alpha < 0.0 {
                    alpha += 360.0;
                }
                minalpha2 = minalpha2.min(alpha);
                maxalpha2 = maxalpha2.max(alpha);
            }
        }
        full_circle = hit0 && hit90 && hit180 && hit270;
        if full_circle {
            log.info(CALLER, "Axial interface seems to be a full circle", 6);
            break;
        }
        dfii[k] = (maxalpha2 - minalpha2).min(maxalpha - minalpha);
        let which = if k == 0 { "This boundary dfii: " } else { "Target boundary dfii: " };
        log.info(CALLER, &format!("{which}{}", es(dfii[k])), 8);
    }
    let nsym = if full_circle {
        1.0
    } else {
        let err1 = 2.0 * (dfii[0] - dfii[1]).abs() / (dfii[0] + dfii[1]);
        log.info(CALLER, &format!("Discrepancy in dfii:{}", es(err1)), 8);
        360.0 / dfii[0].min(dfii[1])
    };
    log.info(CALLER, &format!("Suggested number of periods:{}", es(nsym)), 8);
    match bc.integer("axial projector periods") {
        Some(i) => {
            log.info(CALLER, &format!("Using enforced number of periods: {i}"), 8);
            i
        }
        None => nsym.round() as i32,
    }
}

/// What `LevelProjector` reads besides the meshes.
pub struct LevelOptions<'a> {
    pub bc: &'a dyn Params,
    pub simulation: &'a dyn Params,
    pub solver: Option<&'a dyn Params>,
    /// `Mesh % MeshDim` of the parent mesh.
    pub mesh_dim: usize,
    /// Nodes of the parent mesh (`NodePerm` size).
    pub n_nodes: usize,
    /// `CoordinateSystemDimension()`.
    pub coord_dim: usize,
    /// `NodeScale` (`Mortar BC Scaling`, else -1 for the anti projectors).
    pub node_scale: f64,
    /// `Repeating`, `AntiRepeating`, `FullCircle` and `Radius` of
    /// `PeriodicProjector`, and the rotational interface's number of periods.
    pub repeating: bool,
    pub anti_repeating: bool,
    pub full_circle: bool,
    pub radius: f64,
    pub periods: Option<i32>,
    /// `Naxial`: the BC's `Axial Projector Periods`, which
    /// [`axial_interface_meshes`] sets for an axial projector; 0 without.
    pub naxial: i32,
    /// `DoNodes`.
    pub do_nodes: bool,
    /// `DoEdges`: the solver's edge dofs, when they are projected.
    pub edges: Option<crate::projector::EdgeEnv<'a>>,
    /// In a parallel run, the parent mesh's elements of other partitions:
    /// only the slave elements of the partition's own give rows.
    pub halo: Option<&'a [bool]>,
    /// The boundary condition's keywords at element nodes, for `Level
    /// Projector Condition`.
    pub bc_values: Option<crate::projector::BcNodeValues<'a>>,
    /// `This`: the 1-based boundary condition of the slave side.
    pub bc_index: usize,
}

/// `LevelProjector( BMesh1, BMesh2, .FALSE., .FALSE., .FALSE., 1, DoNodes,
/// .FALSE., NodeScale, NodeScale, BC )` of a 2D mesh with a Galerkin
/// projector (`AddProjectorWeak1D`).
pub fn level_projector(
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    o: &LevelOptions<'_>,
    log: &dyn Logger,
) -> Result<Projector, MortarError> {
    const CALLER: &str = "LevelProjector";
    log.info(CALLER, "Creating projector for a levelized mesh", 7);
    let bc = o.bc;
    let real = |k: &str| bc.real(k).or_else(|| o.simulation.real(k));
    let node_coeff = real("projector node multiplier").unwrap_or(1.0);
    let max_distance = real("projector max distance");
    if flag(bc, "nitsche projector") {
        return Err(MortarError::Unsupported("Nitsche Projector".into()));
    }
    // WeakProjector / StrongProjector.
    let weak = match bc.logical("galerkin projector") {
        Some(g) => g,
        None => !bc.logical("level projector strong").unwrap_or(true),
    };
    let strong_nodes = o.do_nodes && bc.logical("level projector nodes strong").unwrap_or(!weak);
    if o.do_nodes && flag(bc, "level projector conforming nodes strong") {
        return Err(MortarError::Unsupported("Level Projector Conforming Nodes Strong".into()));
    }
    let solver_flag = |k: &str| o.solver.is_some_and(|s| flag(s, k));
    // `Use Biorthogonal Basis`, by default `Eliminate Linear Constraints`
    // without `Create Dual Projector`: it changes only the weak projector
    // (the `Use Transpose Values` it adds to the solver only gives a
    // message). With strong nodes and no edges nothing is left weak
    // (`SomethingUndone`).
    let biorth = flag(bc, "use biorthogonal basis")
        || (bc.get("create dual projector").is_none() && solver_flag("eliminate linear constraints"));
    if flag(bc, "create dual projector") || (biorth && !(strong_nodes && o.edges.is_none())) {
        return Err(MortarError::Unsupported("biorthogonal or dual level projectors".into()));
    }
    if strong_nodes && o.edges.is_some() {
        return Err(MortarError::Unsupported("the strong (node-to-segment) level projector with edge dofs".into()));
    }
    let mut mesh_dim = o.mesh_dim;
    if mesh_dim == 3 && b1.n_bulk() > 0 && b1.element(ElemId(0)).etype.family() == 2 {
        log.warn(CALLER, "Enforcing 1D integration for 1D boundary elements in 3D mesh!");
        mesh_dim = 2;
    }
    let rotational = flag(bc, "rotational projector") || flag(bc, "anti rotational projector");
    let cylindrical = flag(bc, "cylindrical projector");
    if mesh_dim != 2 && mesh_dim != 3 {
        return Err(MortarError::Unsupported(format!("the level projector of a {mesh_dim}D mesh")));
    }
    if mesh_dim == 3 && (flag(bc, "projector symmetry x") || flag(bc, "projector symmetry y")) {
        return Err(MortarError::Unsupported("Projector Symmetry".into()));
    }

    // NodePerm: slave nodes, less those on the master side.
    let mut node_perm = vec![0usize; o.n_nodes];
    let foreign = |e: usize| o.halo.is_some_and(|h| h[b1.parent(e).0 as usize]);
    for e in 0..b1.n_bulk() {
        if !o.do_nodes {
            break;
        }
        if foreign(e) {
            continue;
        }
        for &n in b1.element(ElemId(e as u32)).nodes {
            node_perm[b1.inv_perm[n as usize] as usize] = 1;
        }
    }
    if o.do_nodes && bc.logical("level projector eliminate redundant nodes").unwrap_or(true) {
        let mut m = 0;
        for e in 0..b2.n_bulk() {
            for &n in b2.element(ElemId(e as u32)).nodes {
                let k = b2.inv_perm[n as usize] as usize;
                if node_perm[k] != 0 {
                    node_perm[k] = 0;
                    m += 1;
                }
            }
        }
        if m > 0 {
            log.info(CALLER, &format!("Eliminating redundant nodes from projector: {m}"), 10);
        }
    }
    // MortarUtils.F90:3599-3620: `Level Projector Condition` at the slave
    // elements' parent nodes; a node with a negative value leaves.
    if o.do_nodes && bc.get("level projector condition").is_some() {
        let eval = o.bc_values.ok_or_else(|| {
            MortarError::Unsupported("Level Projector Condition where keywords cannot be evaluated".into())
        })?;
        let mut m = 0;
        for e in 0..b1.n_bulk() {
            let parent = b1.parent(e);
            let cond = eval(o.bc_index, "level projector condition", parent)
                .map_err(|m| MortarError::Fatal(format!("{CALLER}: {m}")))?
                .ok_or_else(|| MortarError::Fatal(format!("{CALLER}: Level Projector Condition not found")))?;
            for &(k, c) in &cond {
                let k = k as usize;
                if node_perm[k] != 0 && c < 0.0 {
                    m += 1;
                    node_perm[k] = 0;
                }
            }
        }
        log.info(CALLER, &format!("Eliminated nodes with negative condition: {m}"), 10);
    }
    let mut m = 0usize;
    for p in node_perm.iter_mut() {
        if *p > 0 {
            m += 1;
            *p = m;
        }
    }
    if o.do_nodes {
        log.info(CALLER, &format!("Number of active nodes in projector: {m}"), 8);
    }
    // EdgePerm: the slave faces' edges, less the master's, numbered after
    // the nodes (EdgeRow0).
    let edge_row0 = m;
    let mut edge_perm: Vec<usize> = Vec::new();
    let mut rows_total = m;
    if let Some(ed) = &o.edges {
        if !weak {
            return Err(MortarError::Unsupported("the strong edge level projector".into()));
        }
        if !ed.piola || ed.second_order || ed.max_edge_dofs != 1 {
            return Err(MortarError::Unsupported("edge level projectors of other than the lowest-order Piola basis".into()));
        }
        if mesh_dim != 3 {
            return Err(MortarError::Unsupported("edge level projectors of a 2D mesh".into()));
        }
        for b in [b1, b2] {
            if (0..b.n_bulk()).any(|e| b.element(ElemId(e as u32)).etype.0 != 303) {
                return Err(MortarError::Unsupported("edge level projectors on other than linear triangles".into()));
            }
        }
        if flag(bc, "level projector eliminate edges greedy") {
            return Err(MortarError::Unsupported("Level Projector Eliminate Edges Greedy".into()));
        }
        edge_perm = vec![0usize; ed.n_edges];
        for e in (0..b1.n_bulk()).filter(|&e| !foreign(e)) {
            for &k in b1.element_edges(e) {
                edge_perm[k as usize] = 1;
            }
        }
        let n = edge_perm.iter().sum::<usize>();
        let eliminate = bc.logical("level projector eliminate redundant edges").unwrap_or(true);
        if eliminate {
            for e in 0..b2.n_bulk() {
                for &k in b2.element_edges(e) {
                    edge_perm[k as usize] = 0;
                }
            }
        }
        let mut me = 0usize;
        for p in edge_perm.iter_mut() {
            if *p > 0 {
                me += 1;
                *p = me;
            }
        }
        if eliminate {
            log.info(CALLER, &format!("Eliminating redundant edges from projector: {}", n - me), 10);
        }
        log.info(CALLER, &format!("Number of active edges in projector: {me}"), 8);
        rows_total = edge_row0 + me;
        // The first-order triangles have no face dofs (BDOFs = 0).
        log.info(CALLER, &format!("Number of active faces in projector: {}", b1.n_bulk()), 8);
        log.info(CALLER, "Number of active face DOFs in projector: 0", 8);
    }
    log.info(CALLER, &format!("Max number of rows in projector: {rows_total}"), 10);
    let mut inv_perm = vec![elmer_core::NO_DOF; rows_total];
    let mut list: Vec<BTreeMap<u32, f64>> = vec![BTreeMap::new(); rows_total];

    // XTol and YTol from the master's extent, before a rotational
    // interface's XRange becomes the period.
    let ext = |a: usize| {
        let mx = b2.coords.iter().map(|c| c[a]).fold(f64::NEG_INFINITY, f64::max);
        let mn = b2.coords.iter().map(|c| c[a]).fold(f64::INFINITY, f64::min);
        mx - mn
    };
    let (mut xrange, yrange) = (ext(0), ext(1));
    let rel_tol_y = 1.0e-4;
    let rel_tol_x = if o.full_circle || o.repeating { 1.0e-6 } else { rel_tol_y };
    let (ytol, xtol) = (rel_tol_y * yrange, rel_tol_x * xrange);
    let arc_coeff = if rotational || cylindrical { (2.0 * std::f64::consts::PI * o.radius) / 360.0 } else { 1.0 };
    if rotational {
        xrange = if o.full_circle {
            360.0
        } else {
            let p = o.periods.ok_or_else(|| {
                MortarError::Fatal("LevelProjector: Rotational Projector requires > Rotational Projector Periods <".into())
            })?;
            360.0 / p.max(1) as f64
        };
    }
    if strong_nodes {
        let tol = StrongTol { xtol, ytol, arc_coeff, xrange };
        strong_generic(b1, b2, o, node_coeff, max_distance, &tol, &node_perm, &mut inv_perm, &mut list, log)?;
    } else if mesh_dim == 2 {
        if !o.do_nodes {
            return Err(MortarError::Unsupported("Projector Skip Nodes in a 2D level projector".into()));
        }
        let period = Period { arc_coeff, xtol, xrange };
        weak_1d(b1, b2, o, node_coeff, max_distance, &period, &node_perm, &mut inv_perm, &mut list, log)?;
    } else {
        let setup = crate::generic::GenericSetup {
            node_coeff,
            node_scale: o.node_scale,
            max_distance,
            arc_coeff,
            xtol,
            ytol,
            xrange,
            rel_tol_x,
            rel_tol_y,
            repeating: o.repeating,
            anti_repeating: o.anti_repeating,
            full_circle: o.full_circle,
            naxial: o.naxial,
            gauss_points: bc.integer("mortar bc gauss points").map(|n| n.max(1) as usize),
            coord_dim: o.coord_dim,
            edges: o.edges.map(|ed| crate::generic::GenericEdges {
                edge_perm: &edge_perm,
                edge_row0,
                n_nodes: o.n_nodes,
                edge_coeff: real("projector edge multiplier").unwrap_or(1.0),
                edge_scale: o.node_scale,
                basis: ed.basis,
            }),
        };
        crate::generic::weak_generic(b1, b2, &setup, &node_perm, &mut inv_perm, &mut list, log)?;
    }

    let unset = inv_perm.iter().filter(|&&p| p == elmer_core::NO_DOF).count();
    if unset > 0 {
        log.warn(CALLER, &format!("Projector % InvPerm not set in for dofs: {unset}"));
    }
    let mut rows = vec![0usize];
    let mut cols = Vec::new();
    let mut values = Vec::new();
    for row in list {
        for (c, v) in row {
            cols.push(c);
            values.push(v);
        }
        rows.push(cols.len());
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
    })
}

/// `XTol`, `YTol`, `ArcCoeff` and `XRange` of the level projector.
struct StrongTol {
    xtol: f64,
    ytol: f64,
    arc_coeff: f64,
    xrange: f64,
}

/// `AddNodalProjectorStrongGeneric` (MortarUtils.F90:3955-4159): each slave
/// node's row is the node itself
/// (`NodeCoeff`, the projector being `P = I - Q`) less the basis of the
/// master element it lies in at the master nodes (`NodeScale * NodeCoeff`
/// times them, below 1e-8 dropped). The master element is the first of the
/// `y` and `x` tolerances whose smallest basis value at the node is at
/// least -1e-12, else the one with the largest smallest value, if that is
/// above -1e-6; a node without one gets an empty row. On a rotational
/// interface `x` is an angle, times `ArcCoeff`; a full circle maps the left
/// half (`LeftCircle`) to [0, 360] to take away the jump at 180 degrees, and a
/// repeating one shifts the master element by whole periods (an anti-repeating
/// one without a sign change: the Fortran has none here).
#[allow(clippy::too_many_arguments)]
fn strong_generic(
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    o: &LevelOptions<'_>,
    node_coeff: f64,
    max_distance: Option<f64>,
    tol: &StrongTol,
    node_perm: &[usize],
    inv_perm: &mut [u32],
    list: &mut [BTreeMap<u32, f64>],
    log: &dyn Logger,
) -> Result<(), MortarError> {
    const CALLER: &str = "AddNodalProjectorStrongGeneric";
    log.info(CALLER, "Creating strong (node-to-surface) generic projector for nodal dofs", 10);
    let mut node_perm = node_perm.to_vec();
    let mut st = MetricStatus::default();
    let mut be = BasisEval::default();
    let mut n_undefined = 0usize;
    let arc = tol.arc_coeff;
    let arc_tol = arc * tol.xtol;
    let arc_range = arc * tol.xrange;
    let extent = |nodes: &[[f64; 3]]| {
        let xmax = nodes.iter().map(|c| c[0]).fold(f64::NEG_INFINITY, f64::max);
        let xmin = nodes.iter().map(|c| c[0]).fold(f64::INFINITY, f64::min);
        (xmax, xmin)
    };
    // The projector of style P x + Q x = 0 (`SelfProject`).
    let sgn0 = -1.0f64;
    for ind in 0..b1.coords.len() {
        let parent = b1.inv_perm[ind];
        let nrow = node_perm[parent as usize];
        if nrow == 0 {
            continue;
        }
        node_perm[parent as usize] = 0;
        inv_perm[nrow - 1] = parent;
        let mut x1 = arc * b1.coords[ind][0];
        let y1 = b1.coords[ind][1];
        let z1 = if max_distance.is_some() { b1.coords[ind][2] } else { 0.0 };
        // x is in [-180,180] and the right part of the circle is [-90,90].
        let left_circle = o.full_circle && x1.abs() > arc * 90.0;
        if left_circle && x1 < 0.0 {
            x1 += arc * 360.0;
        }
        let mut found = false;
        let mut max_min_basis = -f64::MAX;
        let mut coeff: Vec<f64> = Vec::new();
        let mut coeffi: Vec<u32> = Vec::new();
        for indm in 0..b2.n_bulk() {
            let elm = b2.element(ElemId(indm as u32));
            if let Some(md) = max_distance {
                let dz = elm.nodes.iter().map(|&k| (b2.coords[k as usize][2] - z1).abs()).fold(f64::INFINITY, f64::min);
                if dz > md {
                    continue;
                }
            }
            let ymaxm = elm.nodes.iter().map(|&k| b2.coords[k as usize][1]).fold(f64::NEG_INFINITY, f64::max);
            let yminm = elm.nodes.iter().map(|&k| b2.coords[k as usize][1]).fold(f64::INFINITY, f64::min);
            if (y1 - ymaxm).max(yminm - y1) > tol.ytol {
                continue;
            }
            // NodesM: x and y of the master element, z zero.
            let mut nodes_m: Vec<[f64; 3]> =
                elm.nodes.iter().map(|&k| [arc * b2.coords[k as usize][0], b2.coords[k as usize][1], 0.0]).collect();
            if left_circle {
                // The master nodes are all on the right.
                if nodes_m.iter().all(|c| c[0].abs() - arc * 90.0 < arc_tol) {
                    continue;
                }
                for c in nodes_m.iter_mut().filter(|c| c[0] < 0.0) {
                    c[0] += arc * 360.0;
                }
            }
            let (mut xmaxm, mut xminm) = extent(&nodes_m);
            // An element over the +180/-180 jump could give a faulty hit.
            if o.full_circle && !left_circle && xmaxm - xminm > arc * 180.0 {
                continue;
            }
            let mut second_range = false;
            if o.repeating {
                let nrange = ((xmaxm - x1) / arc_range).floor();
                if nrange != 0.0 {
                    nodes_m.iter_mut().for_each(|c| c[0] -= nrange * arc_range);
                    (xmaxm, xminm) = extent(&nodes_m);
                }
                // There may be a hit in the next period as well.
                second_range = xminm + arc_range < x1 + arc_tol;
            }
            loop {
                if (x1 - xmaxm).max(xminm - x1) < tol.xtol {
                    let def = element_type(elm.etype.0).map_err(fe)?;
                    let shape = Shape::get(elm.etype.0)
                        .ok_or_else(|| MortarError::Unsupported(format!("level projector on element type {}", elm.etype.0)))?;
                    let uvw = global_to_local(shape, &nodes_m, [x1, y1, z1], o.coord_dim);
                    element_info(def, &nodes_m, uvw, o.coord_dim, &mut st, &mut be).map_err(fe)?;
                    let nm = elm.nodes.len();
                    let min_basis = be.basis[..nm].iter().copied().fold(f64::INFINITY, f64::min);
                    if min_basis > max_min_basis {
                        max_min_basis = min_basis;
                        coeff = be.basis[..nm].to_vec();
                        coeffi = elm.nodes.to_vec();
                        found = max_min_basis >= -1.0e-12;
                    }
                }
                if found || !second_range {
                    break;
                }
                second_range = false;
                nodes_m.iter_mut().for_each(|c| c[0] += arc_range);
                (xmaxm, xminm) = extent(&nodes_m);
            }
            if found {
                break;
            }
        }
        if !found {
            if max_min_basis > -1.0e-6 {
                found = true;
            } else {
                n_undefined += 1;
                if max_distance.is_none() {
                    log.warn(
                        CALLER,
                        &format!(
                            "Problematic node: {:>8}{:>8}{}{}{}",
                            ind + 1,
                            0,
                            elmer_solver::fortran_fmt::es(x1, 15, 6),
                            elmer_solver::fortran_fmt::es(y1, 15, 6),
                            elmer_solver::fortran_fmt::es(max_min_basis, 15, 6)
                        ),
                    );
                }
            }
        }
        if found {
            let row = &mut list[nrow - 1];
            *row.entry(parent).or_insert(0.0) += node_coeff;
            for (c, &k) in coeff.iter().zip(&coeffi) {
                let val = sgn0 * c;
                // Too small entries skipped: the weights sum to one.
                if val.abs() < 1.0e-8 {
                    continue;
                }
                *row.entry(b2.inv_perm[k as usize]).or_insert(0.0) += o.node_scale * node_coeff * val;
            }
        }
    }
    if n_undefined > 0 {
        let msg = format!("Nodes could not be found in any element: {n_undefined}");
        if max_distance.is_some() {
            log.info(CALLER, &msg, 4);
        } else {
            log.warn(CALLER, &msg);
        }
    }
    Ok(())
}

/// The `x` coordinates of an element of an interface mesh.
fn xs(m: &InterfaceMesh, e: usize) -> Vec<[f64; 3]> {
    m.element(ElemId(e as u32)).nodes.iter().map(|&n| [m.coords[n as usize][0], 0.0, 0.0]).collect()
}

/// `ArcCoeff`, `XTol` and `XRange` of the level projector: the weight of a
/// degree of a rotational interface, and the period of a repeating one.
struct Period {
    arc_coeff: f64,
    xtol: f64,
    xrange: f64,
}

/// `AddProjectorWeak1D` with `TemporalSegmentMortarAssembly`. A repeating
/// (rotational, not full-circle) interface shifts each master element by
/// whole periods onto the slave element, and once more when it reaches past
/// the slave's end; an anti-repeating one turns the sign of the master's
/// entries for an odd shift. On a full circle, slave elements on the left
/// (all nodes beyond 90 degrees) are taken to 0..360 with their masters.
#[allow(clippy::too_many_arguments)]
fn weak_1d(
    b1: &InterfaceMesh,
    b2: &InterfaceMesh,
    o: &LevelOptions<'_>,
    node_coeff: f64,
    max_distance: Option<f64>,
    period: &Period,
    node_perm: &[usize],
    inv_perm: &mut [u32],
    list: &mut [BTreeMap<u32, f64>],
    log: &dyn Logger,
) -> Result<(), MortarError> {
    const CALLER: &str = "AddProjectorWeak1D";
    log.info(CALLER, "Creating weak constraints using a 1D integrator", 8);
    let seg = element_type(202).map_err(fe)?;
    let ip = gauss_points(ElementType(202), Some(seg.gauss_points2)).map_err(fe)?;
    let ip_sum: f64 = ip.s.iter().sum();
    let mut st = MetricStatus::default();
    let (mut bt, mut bs, mut bm) = (BasisEval::default(), BasisEval::default(), BasisEval::default());
    let z_of = |m: &InterfaceMesh, e: usize| -> (f64, f64) {
        let z = m.element(ElemId(e as u32)).nodes.iter().map(|&n| m.coords[n as usize][2]);
        (z.clone().fold(f64::INFINITY, f64::min), z.fold(f64::NEG_INFINITY, f64::max))
    };
    let (mut tot_hits, mut tot_ref, mut tot_sum) = (0usize, 0.0f64, 0.0f64);
    let (mut max_err, mut min_err) = (0.0f64, f64::MAX);
    let (mut max_ind, mut min_ind) = (0usize, 0usize);
    for ind in 0..b1.n_bulk() {
        let el = b1.element(ElemId(ind as u32));
        let def = element_type(el.etype.0).map_err(fe)?;
        let shape = Shape::get(el.etype.0)
            .ok_or_else(|| MortarError::Unsupported(format!("level projector on element type {}", el.etype.0)))?;
        let mut nodes = xs(b1, ind);
        let n = nodes.len();
        let left_circle = o.full_circle && nodes.iter().all(|c| c[0].abs() > 90.0);
        if left_circle {
            for c in nodes.iter_mut().filter(|c| c[0] < 0.0) {
                c[0] += 360.0;
            }
        }
        let xmin = nodes.iter().map(|c| c[0]).fold(f64::INFINITY, f64::min);
        let xmax = nodes.iter().map(|c| c[0]).fold(f64::NEG_INFINITY, f64::max);
        let dx = xmax - xmin;
        let (zmin, zmax) = z_of(b1, ind);
        element_info(def, &nodes, [0.0; 3], o.coord_dim, &mut st, &mut bs).map_err(fe)?;
        let ref_area = bs.det_j * period.arc_coeff * ip_sum;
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
        let (xtol, xrange) = (period.xtol, period.xrange);
        for indm in 0..b2.n_bulk() {
            let elm = b2.element(ElemId(indm as u32));
            let mut nodes_m = xs(b2, indm);
            if left_circle {
                if nodes_m.iter().all(|c| c[0].abs() - 90.0 < xtol) {
                    continue;
                }
                for c in nodes_m.iter_mut().filter(|c| c[0] < 0.0) {
                    c[0] += 360.0;
                }
            }
            let mut xminm = nodes_m.iter().map(|c| c[0]).fold(f64::INFINITY, f64::min);
            let mut xmaxm = nodes_m.iter().map(|c| c[0]).fold(f64::NEG_INFINITY, f64::max);
            let (mut nrange, mut nrange2) = (0i64, 0i64);
            let shift = |nodes_m: &mut Vec<[f64; 3]>, xminm: &mut f64, xmaxm: &mut f64, d: f64| {
                *xminm += d;
                *xmaxm += d;
                for c in nodes_m.iter_mut() {
                    c[0] += d;
                }
            };
            if o.repeating {
                nrange = ((xmaxm - xmin + xtol) / xrange).floor() as i64;
                if nrange != 0 {
                    // `x - Nrange * XRange`.
                    let d = nrange as f64 * xrange;
                    xminm -= d;
                    xmaxm -= d;
                    for c in nodes_m.iter_mut() {
                        c[0] -= d;
                    }
                }
                nrange2 = i64::from(xminm + xrange < xmax + xtol);
            }
            if o.full_circle && !left_circle && xmaxm - xminm > 180.0 {
                continue;
            }
            loop {
                let mut overlap = xminm < xmax && xmaxm > xmin;
                if overlap {
                    if let Some(md) = max_distance {
                        let (zminm, zmaxm) = z_of(b2, indm);
                        overlap = !(zmaxm < zmin - md || zminm > zmax + md);
                    }
                }
                let cut = [[xmin.max(xminm), 0.0, 0.0], [xmax.min(xmaxm), 0.0, 0.0]];
                let dxcut = cut[1][0] - cut[0][0];
                if overlap && !(dxcut < 1.0e-12 || dxcut < 1.0e-8 * dx) {
                    let sgn0 = if o.anti_repeating && nrange.rem_euclid(2) != 0 { -1.0 } else { 1.0 };
                    hits += 1;
                    let def_m = element_type(elm.etype.0).map_err(fe)?;
                    let shape_m = Shape::get(elm.etype.0).ok_or_else(|| {
                        MortarError::Unsupported(format!("level projector on element type {}", elm.etype.0))
                    })?;
                    // TemporalSegmentMortarAssembly.
                    for k in 0..ip.s.len() {
                        element_info(seg, &cut, [ip.u[k], ip.v[k], ip.w[k]], o.coord_dim, &mut st, &mut bt)
                            .map_err(fe)?;
                        let xt = bt.basis[0] * cut[0][0] + bt.basis[1] * cut[1][0];
                        let wtemp = period.arc_coeff * bt.det_j * ip.s[k];
                        let uvw = global_to_local(shape, &nodes, [xt, 0.0, 0.0], o.coord_dim);
                        element_info(def, &nodes, uvw, o.coord_dim, &mut st, &mut bs).map_err(fe)?;
                        sum_area += wtemp;
                        let uvw_m = global_to_local(shape_m, &nodes_m, [xt, 0.0, 0.0], o.coord_dim);
                        element_info(def_m, &nodes_m, uvw_m, o.coord_dim, &mut st, &mut bm).map_err(fe)?;
                        for j in 0..n {
                            let jj = b1.inv_perm[el.nodes[j] as usize];
                            let nrow = node_perm[jj as usize];
                            if nrow == 0 {
                                continue;
                            }
                            inv_perm[nrow - 1] = jj;
                            let val = node_coeff * bs.basis[j] * wtemp;
                            let row = &mut list[nrow - 1];
                            for i in 0..n {
                                *row.entry(b1.inv_perm[el.nodes[i] as usize]).or_insert(0.0) += bs.basis[i] * val;
                            }
                            for i in 0..elm.nodes.len() {
                                *row.entry(b2.inv_perm[elm.nodes[i] as usize]).or_insert(0.0) +=
                                    -sgn0 * o.node_scale * bm.basis[i] * val;
                            }
                        }
                    }
                }
                // Label 100: once more, a period on.
                if o.repeating && nrange2 != 0 {
                    shift(&mut nodes_m, &mut xminm, &mut xmaxm, nrange2 as f64 * xrange);
                    nrange += nrange2;
                    nrange2 = 0;
                    continue;
                }
                break;
            }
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
    log.info(CALLER, &format!("Number of integration pairs: {tot_hits}"), 10);
    log.info(CALLER, &format!("Total reference length:{}", elmer_solver::fortran_fmt::es(tot_ref, 12, 5)), 8);
    log.info(CALLER, &format!("Total integrated length:{}", elmer_solver::fortran_fmt::es(tot_sum, 12, 5)), 8);
    log.info(
        CALLER,
        &format!("Average ratio in length integration:{}", elmer_solver::fortran_fmt::es(tot_sum / tot_ref, 12, 3)),
        8,
    );
    log.info(
        CALLER,
        &format!(
            "Maximum relative discrepancy in length (element: {max_ind}):{}",
            elmer_solver::fortran_fmt::es(max_err - 1.0, 12, 4)
        ),
        8,
    );
    log.info(
        CALLER,
        &format!(
            "Minimum relative discrepancy in length (element: {min_ind}):{}",
            elmer_solver::fortran_fmt::es(min_err - 1.0, 12, 4)
        ),
        8,
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{NullLogger, ParamMap};

    /// A slave line at x = 0, 1, 2 (parent nodes 0..2) over a master line at
    /// x = -0.5, 1, 2.5 (parent nodes 3..5): each slave node's row is the
    /// node less the master basis at it, the zero entry at the shared
    /// master node dropped.
    #[test]
    fn strong_level_projector_takes_the_master_basis_at_each_node() {
        let line = |xs: [f64; 3], parents: Vec<u32>| {
            InterfaceMesh::from_elements(
                xs.iter().map(|&x| [x, 0.0, 0.0]).collect(),
                parents,
                &[(202, vec![0, 1]), (202, vec![1, 2])],
            )
        };
        let b1 = line([0.0, 1.0, 2.0], vec![0, 1, 2]);
        let b2 = line([-0.5, 1.0, 2.5], vec![3, 4, 5]);
        let mut bc = ParamMap::new();
        bc.insert("galerkin projector", Value::Logical(false));
        let sim = ParamMap::new();
        let o = LevelOptions {
            bc: &bc,
            simulation: &sim,
            solver: None,
            mesh_dim: 2,
            n_nodes: 6,
            coord_dim: 2,
            node_scale: 1.0,
            repeating: false,
            anti_repeating: false,
            full_circle: false,
            radius: 1.0,
            periods: None,
            do_nodes: true,
            edges: None,
            halo: None,
            naxial: 0,
            bc_index: 1,
            bc_values: None,
        };
        let p = level_projector(&b1, &b2, &o, &NullLogger).unwrap();
        assert_eq!(p.inv_perm, vec![0, 1, 2]);
        let want: [&[(u32, f64)]; 3] =
            [&[(0, 1.0), (3, -2.0 / 3.0), (4, -1.0 / 3.0)], &[(1, 1.0), (4, -1.0)], &[(2, 1.0), (4, -1.0 / 3.0), (5, -2.0 / 3.0)]];
        for (i, w) in want.iter().enumerate() {
            let row: Vec<(u32, f64)> = p.row(i).collect();
            assert_eq!(row.len(), w.len(), "row {i}: {row:?}");
            for ((c, v), (wc, wv)) in row.iter().zip(w.iter()) {
                assert_eq!(c, wc);
                assert!((v - wv).abs() < 1e-14, "row {i}: {v} vs {wv}");
            }
        }
    }

    /// The strong projector of a rotational interface is refused.
    #[test]
    fn strong_level_projector_of_a_full_circle() {
        // Angles in degrees: the slave nodes 170 and -170 lie in the master
        // element from 160 to -160, over the jump at 180.
        let at = |a: f64| [a, 0.0, 0.0];
        let b = InterfaceMesh::from_elements(vec![at(170.0), at(-170.0), at(45.0)], vec![0, 1, 2], &[(202, vec![0, 1]), (202, vec![1, 2])]);
        let b2 = InterfaceMesh::from_elements(
            vec![at(0.0), at(90.0), at(160.0), at(-160.0), at(-90.0)],
            vec![3, 4, 5, 6, 7],
            &[(202, vec![0, 1]), (202, vec![1, 2]), (202, vec![2, 3]), (202, vec![3, 4]), (202, vec![4, 0])],
        );
        let mut bc = ParamMap::new();
        bc.insert("galerkin projector", Value::Logical(false));
        bc.insert("rotational projector", Value::Logical(true));
        let sim = ParamMap::new();
        let o = LevelOptions {
            bc: &bc,
            simulation: &sim,
            solver: None,
            mesh_dim: 2,
            n_nodes: 8,
            coord_dim: 2,
            node_scale: 1.0,
            repeating: false,
            anti_repeating: false,
            full_circle: true,
            radius: 1.0,
            periods: None,
            do_nodes: true,
            edges: None,
            halo: None,
            naxial: 0,
            bc_index: 1,
            bc_values: None,
        };
        let p = level_projector(&b, &b2, &o, &NullLogger).unwrap();
        let want: [&[(u32, f64)]; 3] =
            [&[(0, 1.0), (5, -0.75), (6, -0.25)], &[(1, 1.0), (5, -0.25), (6, -0.75)], &[(2, 1.0), (3, -0.5), (4, -0.5)]];
        for (i, w) in want.iter().enumerate() {
            let row: Vec<(u32, f64)> = p.row(i).collect();
            assert_eq!(row.len(), w.len(), "row {i}: {row:?}");
            for ((c, v), (wc, wv)) in row.iter().zip(w.iter()) {
                assert_eq!(c, wc);
                assert!((v - wv).abs() < 1e-13, "row {i}: {v} vs {wv}");
            }
        }
    }
}
