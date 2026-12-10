//! `FollowCurvedBoundary` (MeshBasics.F90:2893) with `Follow Polynom
//! Boundary = Integer ndeg`: the nodes of the boundary are moved onto a
//! polynomial patch, once when the mesh is loaded (LoadMesh2, MeshLoad.F90:
//! 692) and again after each `Mesh Levels` split (SplitMeshEqual,
//! MeshSplit.F90:1690), so the new boundary nodes lie on the surface.
//!
//! The patch (`PolynomBoundaryFit`, MeshBasics.F90:2580) is fitted on the
//! first call and kept in the boundary condition (`Patch Corners x/y/z`,
//! `Patch Height Basis`), as Elmer stores it in the BC's list; a given
//! `Patch Height Basis` is used as is. Its four corners are the boundary
//! nodes with the smallest sums of element angles, the farthest pair made
//! corners 1 and 3; the height over the corners' plane is fitted in the
//! serendipity p basis of degree `ndeg` on the corners' quadrilateral,
//! weighted by the nodes' boundary measure, with the corner heights imposed.
//! A node is then projected onto the plane and lifted by the patch height
//! there (`PatchElementApply`).
//!
//! `Follow Circle Boundary` (2D boundaries) fits a circle (`CylinderFit`,
//! GeometryFitting.F90:68, kept in the BC as `Cylinder Center` and
//! `Cylinder Radius`, or taken from them) through three boundary nodes: the
//! extremes along the tangent `Tangent1` of the z axis and the node farthest
//! from both; each node is then scaled radially onto it.
//!
//! `Follow Cylinder Boundary` (3D boundaries) does the same in the plane
//! normal to the given `Cylinder Normal`, and scales each node radially
//! from the axis.
//!
//! In a partitioned run each rank follows its own piece, and the circle
//! fit takes CylinderFit's collective reductions ([`FitReduce`]): the
//! extremes and the third node are those of the whole boundary, so every
//! rank fits the same circle.
//!
//! Without `Cylinder Normal` the axis is fitted first, from the boundary
//! normals.
//!
//! Refused: the sphere, torus and function boundaries, circles on 3D
//! boundaries, cylinders on 2D boundaries and, in parallel, the axis fit
//! and the polynomial patch fit.

use elmer_core::{ElementBasis, MeshView, ParamMap, Params, Value};
use elmer_mesh_levels::Mesh as LevelsMesh;
use elmer_solver::{Model, SolverError};

const CALLER: &str = "FollowCurvedBoundary";

/// The collective steps of FollowCurvedBoundary over the partitions: the
/// reductions of `CylinderFit` (`BCMode` with `ParEnv % PEs > 1`) and the
/// node tags of `SetCurvedBoundary`. [`Serial`] for one partition.
pub trait FitReduce {
    /// `MPI_ALLREDUCE(..., MPI_MAX)` of `v`, in place.
    fn max(&self, v: &mut [f64]);
    /// More than one partition (`ParEnv % PEs > 1`).
    fn parallel(&self) -> bool;
    /// `CommunicateParallelSystemTag(ParallelInfo, LTag = tags)`: a node
    /// tagged on any partition that holds it is tagged on every one.
    fn share_tags(&self, tags: &mut [bool]);
}

/// One partition: no reductions.
pub struct Serial;

impl FitReduce for Serial {
    fn max(&self, _v: &mut [f64]) {}

    fn parallel(&self) -> bool {
        false
    }

    fn share_tags(&self, _tags: &mut [bool]) {}
}

fn reduce_max(r: &dyn FitReduce, x: f64) -> f64 {
    let mut v = [x];
    r.max(&mut v);
    v[0]
}

/// `ParallelReduction(x, 1)`: the minimum, as the negated maximum.
fn reduce_min(r: &dyn FitReduce, x: f64) -> f64 {
    -reduce_max(r, -x)
}

/// `cdim` of `CylinderFit`: 2 when the first element of the BC is below
/// the 300 family, 3 otherwise, 0 without one; the maximum over the
/// partitions.
fn fit_dim(mesh: &LevelsMesh, model: &Model, bc: usize, r: &dyn FitReduce) -> usize {
    let local = bc_elements(mesh, model, bc).next().map_or(0, |e| if e.etype.0 < 300 { 2 } else { 3 });
    reduce_max(r, local as f64) as usize
}

/// Whether any boundary condition has a `Follow ...` keyword
/// (`ListCheckPrefixAnyBC(Model, 'Follow')`).
pub fn any_follow(bcs: &[ParamMap]) -> bool {
    bcs.iter().any(|bc| bc.0.keys().any(|k| k.starts_with("follow")))
}

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `NormalDirection(t1, t2)`: the normalized cross product.
fn normal_direction(t1: [f64; 3], t2: [f64; 3]) -> [f64; 3] {
    let n = cross(t1, t2);
    let s = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    [n[0] / s, n[1] / s, n[2] / s]
}

/// The patch: its corners and the heights of its basis.
struct Patch {
    corners: [[f64; 3]; 4],
    height: Vec<f64>,
    ndeg: usize,
}

impl Patch {
    fn normal(&self) -> [f64; 3] {
        let [c1, c2, _, c4] = self.corners;
        normal_direction(sub(c2, c1), sub(c4, c1))
    }

    /// The serendipity p basis of the corners' quadrilateral at the point
    /// `v2` of its plane: `QuadNodalPBasisAll`, then per edge `j` the
    /// `SD_QuadEdgePBasis(j, k+1, u, v, j == 4)`, `k = 1..ndeg-1`.
    fn basis(&self, v2: [f64; 3]) -> Result<Vec<f64>, SolverError> {
        let shape = elmer_interp::shape::Shape::get(404).ok_or_else(|| fatal("no 404 shape"))?;
        let uvw = elmer_interp::geom::global_to_local(shape, &self.corners, v2, 3);
        let (u, v) = (uvw[0], uvw[1]);
        let edofs = self.ndeg.saturating_sub(1);
        let mut b = vec![0.0; 4 * (1 + edofs)];
        let mut nb = 0;
        elmer_pdofs::elmer_fe_hp::quad::quad_nodal(u, v, &mut b, &mut nb);
        let mut q = 4;
        for j in 1..=4 {
            for k in 1..=edofs {
                let (f, _) = elmer_pdofs::elmer_fe_hp::sd_quad_edge(j, k + 1, u, v, j == 4)
                    .ok_or_else(|| fatal(format!("no SD_QuadEdgePBasis of degree {}", k + 1)))?;
                b[q] = f;
                q += 1;
            }
        }
        Ok(b)
    }

    /// `PatchElementApply`.
    fn apply(&self, v1: [f64; 3]) -> Result<[f64; 3], SolverError> {
        let c1 = self.corners[0];
        let normal = self.normal();
        let norm_proj = dot(sub(v1, c1), normal);
        let mut v2 = [v1[0] - norm_proj * normal[0], v1[1] - norm_proj * normal[1], v1[2] - norm_proj * normal[2]];
        let b = self.basis(v2)?;
        let h: f64 = b.iter().zip(&self.height).map(|(b, h)| b * h).sum();
        for (x, n) in v2.iter_mut().zip(normal) {
            *x += h * n;
        }
        Ok(v2)
    }
}

/// The boundary elements of BC `bc` (1-based).
fn bc_elements<'a>(mesh: &'a LevelsMesh, model: &'a Model, bc: usize) -> impl Iterator<Item = &'a elmer_mesh_levels::Element> {
    mesh.boundary().iter().filter(move |el| model.bc_of_tag(el.tag) == Some(bc))
}

/// `PolynomBoundaryFit` without a stored patch: FindBoundaryCorners,
/// SetBoundaryWeights, FitBoundaryPatch.
fn fit(mesh: &LevelsMesh, model: &Model, bc: usize, ndeg: usize) -> Result<Patch, SolverError> {
    let x = &mesh.coords;
    let n_nodes = x.len();
    let mut active = vec![false; n_nodes];
    let mut angle_sum = vec![0.0f64; n_nodes];
    let mut weights = vec![0.0f64; n_nodes];
    // FindBoundaryCorners.
    for el in bc_elements(mesh, model, bc) {
        let n = (el.etype.0 % 100) as usize;
        if !(3..=4).contains(&n) {
            return Err(SolverError::fatal("PolynomBoundaryFit", "2D polynom can only bet fitted on 2D elements!"));
        }
        for i in 0..n {
            let (i1, i2) = ((i + n - 1) % n, (i + 1) % n);
            let j = el.nodes[i] as usize;
            let mut v1 = sub(x[el.nodes[i1] as usize], x[j]);
            let mut v2 = sub(x[el.nodes[i2] as usize], x[j]);
            let n1 = dot(v1, v1).sqrt();
            let n2 = dot(v2, v2).sqrt();
            v1 = v1.map(|c| c / n1);
            v2 = v2.map(|c| c / n2);
            angle_sum[j] += dot(v1, v2).acos();
            active[j] = true;
        }
    }
    let mut corners = [0usize; 4];
    for c in corners.iter_mut() {
        // MINLOC(AngleSum, Mask = ActiveNode): the first minimum.
        let k = (0..n_nodes)
            .filter(|&i| active[i])
            .fold(None, |m: Option<usize>, i| match m {
                Some(j) if angle_sum[j] <= angle_sum[i] => Some(j),
                _ => Some(i),
            })
            .ok_or_else(|| fatal(format!("Boundary Condition {bc}: no boundary nodes to fit")))?;
        *c = k;
        angle_sum[k] = 3.0 * std::f64::consts::PI;
    }
    let (mut i1, mut i2, mut maxdist) = (0usize, 0usize, 0.0f64);
    for i in 0..4 {
        for j in i + 1..4 {
            let v = sub(x[corners[j]], x[corners[i]]);
            let dist = dot(v, v).sqrt();
            if dist > maxdist {
                (i1, i2, maxdist) = (i, j, dist);
            }
        }
    }
    if i1 != 0 {
        corners.swap(0, i1);
    }
    if i2 != 2 {
        corners.swap(2, i2);
    }
    // SetBoundaryWeights.
    let lb = elmer_fe::LagrangeBasis::new(3);
    let mut ev = elmer_core::BasisEval::default();
    for el in bc_elements(mesh, model, bc) {
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| x[k as usize]).collect();
        let def = elmer_fe::element_type(el.etype.0).map_err(|e| fatal(e.to_string()))?;
        let rule = elmer_fe::quadrature::gauss_points(el.etype, Some(def.gauss_points)).map_err(|e| fatal(e.to_string()))?;
        for i in 0..rule.len() {
            lb.eval(el.etype, &xyz, [rule.u[i], rule.v[i], rule.w[i]], &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            for (k, &nd) in el.nodes.iter().enumerate() {
                weights[nd as usize] += rule.s[i] * ev.det_j * ev.basis[k];
            }
        }
    }
    // FitBoundaryPatch.
    let patch0 = Patch { corners: corners.map(|c| x[c]), height: Vec::new(), ndeg };
    let edofs = ndeg.saturating_sub(1);
    let nd = 4 * (1 + edofs);
    let c1 = patch0.corners[0];
    let normal = patch0.normal();
    let mut mass = vec![0.0f64; nd * nd]; // column-major MASS(i, j)
    let mut force = vec![0.0f64; nd];
    let mut dir = [0.0f64; 4];
    for i in 0..n_nodes {
        if !active[i] {
            continue;
        }
        let v1 = x[i];
        let norm_proj = dot(sub(v1, c1), normal);
        let v2 = [v1[0] - norm_proj * normal[0], v1[1] - norm_proj * normal[1], v1[2] - norm_proj * normal[2]];
        let basis = patch0.basis(v2)?;
        let weight = weights[i];
        for q in 0..nd {
            for r in 0..nd {
                mass[r + q * nd] += weight * basis[r] * basis[q];
            }
        }
        for r in 0..nd {
            force[r] += weight * basis[r] * norm_proj;
        }
        for (j, &c) in corners.iter().enumerate() {
            if c == i {
                dir[j] = norm_proj;
            }
        }
    }
    for j in 0..4 {
        for c in 0..nd {
            mass[j + c * nd] = 0.0;
        }
        mass[j + j * nd] = 1.0;
        force[j] = dir[j];
    }
    let mut pivot = vec![0usize; nd];
    elmer_fe::lu_decomp(&mut mass, nd, &mut pivot).ok_or_else(|| SolverError::fatal("FitBoundaryPatch", "LU-decomposition fails"))?;
    elmer_fe::lu_solve_pivot(&mass, nd, &mut force, &pivot);
    Ok(Patch { height: force, ..patch0 })
}

fn reals(p: &ParamMap, key: &str) -> Option<Vec<f64>> {
    match p.get(key)? {
        Value::Real { data, .. } => Some(data.clone()),
        _ => None,
    }
}

fn column(v: &[f64]) -> Value {
    Value::Real { rows: v.len(), cols: 1, data: v.to_vec() }
}

/// `FollowCurvedBoundary(Model, Mesh, SetP = .FALSE.)` on `mesh`: each BC
/// with `Follow Polynom Boundary` moves its nodes onto its patch, fitted on
/// the first call and kept in the BC.
pub(crate) fn follow_curved_boundary(mesh: &mut LevelsMesh, model: &mut Model) -> Result<(), SolverError> {
    follow_curved_boundary_with(mesh, model, &Serial)
}

/// [`follow_curved_boundary`] of one partition of a parallel run, the
/// circle fits reduced over the partitions by `r`. Collective.
pub fn follow_curved_boundary_with(mesh: &mut LevelsMesh, model: &mut Model, r: &dyn FitReduce) -> Result<(), SolverError> {
    if !any_follow(&model.boundary_conditions) {
        return Ok(());
    }
    for b in 0..model.boundary_conditions.len() {
        let bc = &model.boundary_conditions[b];
        if bc.logical("follow circle boundary") == Some(true) {
            follow_circle(mesh, model, b + 1, r)?;
            continue;
        }
        if bc.logical("follow cylinder boundary") == Some(true) {
            follow_cylinder(mesh, model, b + 1, r)?;
            continue;
        }
        for mode in ["follow sphere boundary", "follow function boundary", "follow toroid boundary"] {
            if bc.logical(mode) == Some(true) {
                return Err(SolverError::Unsupported(format!("Boundary Condition {}: {mode}", b + 1)));
            }
        }
        if bc.get("follow polynom boundary").is_none() {
            continue;
        }
        let ndeg = bc.integer("follow polynom boundary").unwrap_or(0).max(0) as usize;
        if reals(bc, "patch height basis").is_none() && r.parallel() {
            return Err(SolverError::Unsupported(format!(
                "Boundary Condition {}: Follow Polynom Boundary in parallel (PolynomBoundaryFit's reductions)",
                b + 1
            )));
        }
        if reals(bc, "patch height basis").is_none() {
            let patch = fit(mesh, model, b + 1, ndeg)?;
            let bc = &mut model.boundary_conditions[b];
            for (c, key) in ["Patch Corners x", "Patch Corners y", "Patch Corners z"].iter().enumerate() {
                bc.insert(key, column(&patch.corners.map(|p| p[c])));
            }
            bc.insert("Patch Height Basis", column(&patch.height));
        }
        let bc = &model.boundary_conditions[b];
        let height = reals(bc, "patch height basis").expect("set above");
        let get = |k: &str| reals(bc, k).filter(|v| v.len() >= 4).ok_or_else(|| fatal(format!("{k} not found")));
        let (cx, cy, cz) = (get("patch corners x")?, get("patch corners y")?, get("patch corners z")?);
        let patch = Patch { corners: std::array::from_fn(|i| [cx[i], cy[i], cz[i]]), height, ndeg };
        // SetCurvedBoundary, `.NOT. SetP`: every node of the BC's elements.
        let mut done = vec![false; mesh.coords.len()];
        for el in bc_elements(mesh, model, b + 1) {
            for &k in &el.nodes {
                done[k as usize] = true;
            }
        }
        for (j, d) in done.iter().enumerate() {
            if *d {
                mesh.coords[j] = patch.apply(mesh.coords[j])?;
            }
        }
    }
    Ok(())
}

/// `Det3x3` (LinearAlgebra.F90:883), `a[row][col]`.
fn det3x3(a: [[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// `TangentDirections(Normal, Tangent1, Tangent2)` (ElementUtils.F90:2634).
fn tangent_directions(n: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let mut t1 = if n[0].abs() <= n[2].abs() && n[1].abs() <= n[2].abs() { [0.0, -n[2], n[1]] } else { [-n[1], n[0], 0.0] };
    let s = dot(t1, t1).sqrt();
    t1 = t1.map(|c| c / s);
    let mut t2 = [n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0]];
    let s = dot(t2, t2).sqrt();
    t2 = t2.map(|c| c / s);
    (t1, t2)
}

/// The circle part of `CylinderFit` (GeometryFitting.F90:68) for the axis
/// `axis`, over the `active` nodes: in the plane of `TangentDirections(axis)`,
/// the extremes along `Tangent1` and the node farthest from both, and the
/// circle through the three. Returns the centre `x0 Tangent1 + y0 Tangent2`
/// and the radius.
///
/// In parallel the extremes and the farthest node are those of every
/// partition: a partition whose own value is within 1e-8 of the reduced one
/// gives its node's coordinates, the others `-HUGE`, and the coordinates
/// are reduced by their maximum.
fn fit_circle(x: &[[f64; 3]], active: &[bool], axis: [f64; 3], r: &dyn FitReduce) -> Result<([f64; 3], f64), SolverError> {
    let (t1, t2) = tangent_directions(axis);
    let (mut min_d, mut max_d) = (f64::MAX, -f64::MAX);
    let mut ind = [0usize; 3];
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let d1 = dot(t1, *p);
        if d1 < min_d {
            min_d = d1;
            ind[0] = i;
        }
        if d1 > max_d {
            max_d = d1;
            ind[1] = i;
        }
    }
    let mut cc = [[-f64::MAX; 3]; 3];
    for j in 0..2 {
        if r.parallel() {
            let (mine, all) = if j == 0 { (min_d, reduce_min(r, min_d)) } else { (max_d, reduce_max(r, max_d)) };
            if (mine - all).abs() > 1.0e-8 {
                continue;
            }
        }
        let p = x[ind[j]];
        cc[j] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    }
    if r.parallel() {
        let mut v = [cc[0][0], cc[0][1], cc[0][2], cc[1][0], cc[1][1], cc[1][2]];
        r.max(&mut v);
        cc[0] = [v[0], v[1], v[2]];
        cc[1] = [v[3], v[4], v[5]];
    }
    let mut maxdist = 0.0;
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let (d1, d2) = (dot(t1, *p), dot(t2, *p));
        let mut mind = f64::MAX;
        for c in cc.iter().take(2) {
            mind = mind.min((d1 - c[0]).powi(2) + (d2 - c[1]).powi(2));
        }
        if maxdist < mind {
            maxdist = mind;
            ind[2] = i;
        }
    }
    let doit = !r.parallel() || (maxdist - reduce_max(r, maxdist)).abs() < 1.0e-8;
    if doit {
        let p = x[ind[2]];
        cc[2] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    }
    if r.parallel() {
        let mut v: Vec<f64> = cc.iter().flatten().copied().collect();
        r.max(&mut v);
        cc = std::array::from_fn(|k| [v[3 * k], v[3 * k + 1], v[3 * k + 2]]);
    }
    let sq = |k: usize| cc[k][0] * cc[k][0] + cc[k][1] * cc[k][1];
    let m11 = det3x3(std::array::from_fn(|k| [cc[k][0], cc[k][1], 1.0]));
    let m12 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][1], 1.0]));
    let m13 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], 1.0]));
    let m14 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], cc[k][1]]));
    if m11.abs() < f64::EPSILON {
        return Err(SolverError::fatal("CylinderFit", "Points cannot be an a circle"));
    }
    let x0 = 0.5 * m12 / m11;
    let y0 = -0.5 * m13 / m11;
    let rad = (x0 * x0 + y0 * y0 + m14 / m11).sqrt();
    let c: [f64; 3] = std::array::from_fn(|a| x0 * t1[a] + y0 * t2[a]);
    Ok((c, rad))
}

/// `NormalVector(Element, Nodes, Check = .FALSE.)` of a linear boundary
/// triangle: `dx/du x dx/dv` over the square root of the metric's
/// determinant, the derivatives summed in node order. The direction is
/// not checked, so its sign is the node order's.
fn triangle_normal(x: [[f64; 3]; 3]) -> [f64; 3] {
    let (du, dv) = ([-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]);
    let d = |w: [f64; 3], a: usize| (0..3).fold(0.0, |s, i| s + w[i] * x[i][a]);
    let (xu, yu, zu) = (d(du, 0), d(du, 1), d(du, 2));
    let (xv, yv, zv) = (d(dv, 0), d(dv, 1), d(dv, 2));
    let auu = xu * xu + yu * yu + zu * zu;
    let auv = xu * xv + yu * yv + zu * zv;
    let avv = xv * xv + yv * yv + zv * zv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    [(yu * zv - yv * zu) * det, (xv * zu - xu * zv) * det, (xu * yv - xv * yu) * det]
}

/// The axis part of `CylinderFit` (GeometryFitting.F90:154-217) without
/// `Cylinder Normal`: `NiNj`, the sum of `n n^T` of the BC's elements'
/// normals; the axis coordinate `AxisI` is the one of the smallest diagonal
/// (the first of equals), and the axis is column `AxisI` of the inverse of
/// `NiNj` with row `AxisI` made that of the identity (`InvertMatrix`),
/// normalised.
///
/// Refused: boundary elements other than the linear triangle (the fit runs
/// on the mesh as loaded; `NormalVector`'s point on other shapes is not
/// staged).
fn fit_axis(x: &[[f64; 3]], elements: &[&elmer_mesh_levels::Element]) -> Result<[f64; 3], SolverError> {
    let mut ninj = [0.0f64; 9];
    for el in elements {
        if el.etype.0 != 303 {
            return Err(SolverError::Unsupported(format!(
                "the axis fit of CylinderFit on boundary elements of type {}",
                el.etype.0
            )));
        }
        let n = triangle_normal(std::array::from_fn(|k| x[el.nodes[k] as usize]));
        for i in 0..3 {
            for j in 0..3 {
                ninj[3 * i + j] += n[i] * n[j];
            }
        }
    }
    let mut axis_i = 0;
    for i in 1..3 {
        if ninj[3 * i + i] < ninj[3 * axis_i + axis_i] {
            axis_i = i;
        }
    }
    // A(i, j) = NiNj(3*(i-1)+j), column-major for InvertMatrix.
    let mut a = [0.0f64; 9];
    for i in 0..3 {
        for j in 0..3 {
            a[i + 3 * j] = if i == axis_i { if j == axis_i { 1.0 } else { 0.0 } } else { ninj[3 * i + j] };
        }
    }
    elmer_fe::invert_matrix(&mut a, 3).ok_or_else(|| SolverError::fatal("InvertMatrix", "LU-decomposition fails"))?;
    let v = [a[3 * axis_i], a[1 + 3 * axis_i], a[2 + 3 * axis_i]];
    let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    Ok(v.map(|c| c / s))
}

/// `CylinderFit(Mesh, BC, bc, 2, FitParams)` then `SetCurvedBoundary` in
/// mode 1 (circle).
fn follow_circle(mesh: &mut LevelsMesh, model: &mut Model, bc: usize, r: &dyn FitReduce) -> Result<(), SolverError> {
    let x = &mesh.coords;
    // cdim from the first element of the BC, over the partitions.
    let cdim = fit_dim(mesh, model, bc, r);
    if cdim == 0 {
        return Ok(());
    }
    if cdim == 3 {
        return Err(SolverError::Unsupported(format!("Boundary Condition {bc}: Follow Circle Boundary on a 3D boundary")));
    }
    let mut active = vec![false; x.len()];
    for el in bc_elements(mesh, model, bc) {
        for &k in &el.nodes {
            active[k as usize] = true;
        }
    }
    let params = &model.boundary_conditions[bc - 1];
    let center = reals(params, "cylinder center");
    let radius = params.real("cylinder radius");
    let (orig, rad) = match (center, radius) {
        (Some(c), Some(r)) if c.len() >= 2 => ([c[0], c[1]], r),
        _ => {
            let (c, rad) = fit_circle(x, &active, [0.0, 0.0, 1.0], r)?;
            let bcp = &mut model.boundary_conditions[bc - 1];
            bcp.insert("Cylinder Center", column(&c));
            bcp.insert("Cylinder Radius", Value::Real { rows: 1, cols: 1, data: vec![rad] });
            ([c[0], c[1]], rad)
        }
    };
    // SetCurvedBoundary's DoneNode: the BC's nodes on any partition.
    r.share_tags(&mut active);
    for (j, p) in mesh.coords.iter_mut().enumerate() {
        if !active[j] {
            continue;
        }
        let c = [p[0] - orig[0], p[1] - orig[1]];
        let rat = rad / (c[0] * c[0] + c[1] * c[1]).sqrt();
        *p = [rat * c[0] + orig[0], rat * c[1] + orig[1], p[2]];
    }
    Ok(())
}

/// `CylinderFit(Mesh, BC, bc, dim, FitParams)` on a 3D boundary, then
/// `SetCurvedBoundary` in mode 2 (cylinder): each node of the BC is scaled
/// radially onto the cylinder in the frame of its axis and the axis'
/// `TangentDirections`.
///
/// `Cylinder Normal`, `Cylinder Center` and `Cylinder Radius` together are
/// used as given. Otherwise the circle is fitted for the given normal, or
/// for the axis fitted from the boundary normals ([`fit_axis`]) without
/// one, and the centre, radius and fitted axis are kept in the BC, as the
/// Fortran adds them to its list, so later calls (each `Mesh Levels` split,
/// `Increase Element Order`) reuse them. Refused: the axis fit in parallel.
fn follow_cylinder(mesh: &mut LevelsMesh, model: &mut Model, bc: usize, r: &dyn FitReduce) -> Result<(), SolverError> {
    let cdim = fit_dim(mesh, model, bc, r);
    if cdim == 0 {
        return Ok(());
    }
    // cdim 2 (line elements): CylinderFit returns a circle's three
    // parameters where the cylinder mode reads seven.
    if cdim == 2 {
        return Err(SolverError::Unsupported(format!("Boundary Condition {bc}: Follow Cylinder Boundary on a 2D boundary")));
    }
    let mut active = vec![false; mesh.coords.len()];
    for el in bc_elements(mesh, model, bc) {
        for &k in &el.nodes {
            active[k as usize] = true;
        }
    }
    let params = &model.boundary_conditions[bc - 1];
    let vec3 = |k: &str| reals(params, k).filter(|v| v.len() >= 3).map(|v| [v[0], v[1], v[2]]);
    let (normal, center, radius) = (vec3("cylinder normal"), vec3("cylinder center"), params.real("cylinder radius"));
    let (nrm, orig, rad) = match (normal, center, radius) {
        (Some(n), Some(c), Some(r)) => (n, c, r),
        _ => {
            let nrm = match normal {
                Some(n) => n,
                None => {
                    if r.parallel() {
                        return Err(SolverError::Unsupported(format!(
                            "Boundary Condition {bc}: the axis fit of CylinderFit in parallel (its NiNj reduction)"
                        )));
                    }
                    let elements: Vec<&elmer_mesh_levels::Element> = bc_elements(mesh, model, bc).collect();
                    fit_axis(&mesh.coords, &elements)?
                }
            };
            let (c, rad) = fit_circle(&mesh.coords, &active, nrm, r)?;
            let bcp = &mut model.boundary_conditions[bc - 1];
            bcp.insert("Cylinder Center", column(&c));
            if normal.is_none() {
                bcp.insert("Cylinder Normal", column(&nrm));
            }
            bcp.insert("Cylinder Radius", Value::Real { rows: 1, cols: 1, data: vec![rad] });
            (nrm, c, rad)
        }
    };
    // SetCurvedBoundary's DoneNode: the BC's nodes on any partition.
    r.share_tags(&mut active);
    let (t1, t2) = tangent_directions(nrm);
    for (j, p) in mesh.coords.iter_mut().enumerate() {
        if !active[j] {
            continue;
        }
        let c = sub(*p, orig);
        let mut nt = [dot(nrm, c), dot(t1, c), dot(t2, c)];
        let rat = rad / (nt[1] * nt[1] + nt[2] * nt[2]).sqrt();
        nt[1] *= rat;
        nt[2] *= rat;
        *p = std::array::from_fn(|a| nt[0] * nrm[a] + nt[1] * t1[a] + nt[2] * t2[a] + orig[a]);
    }
    Ok(())
}

/// `ConvertToACTetra` of the p tetrahedra: LoadMesh2 reorders the nodes of
/// each bulk 504 element with p definitions (MeshLoad.F90:1046), and
/// SplitMeshEqual each new one (MeshSplit.F90:1617). The order fixes the
/// edges' numbering and so the nodes each split adds. A tetrahedron is a p
/// element when a solver active on its body has a p `Element` definition.
pub fn ac_tetra(mesh: &mut LevelsMesh, model: &Model) -> Result<(), SolverError> {
    let p_solvers: Vec<usize> =
        model.solvers.iter().enumerate().filter(|(_, s)| elmer_pdofs::is_p_section(*s)).map(|(i, _)| i + 1).collect();
    if p_solvers.is_empty() {
        return Ok(());
    }
    let n_bulk = mesh.n_bulk;
    for el in &mut mesh.elements[..n_bulk] {
        if el.etype.0 != 504 {
            continue;
        }
        let Some(body) = model.body_of_tag(el.tag) else { continue };
        if p_solvers.iter().any(|&s| model.solver_active_on_body(s, body)) {
            elmer_pdofs::convert_to_ac_tetra(&mut el.nodes).map_err(|e| SolverError::fatal("ConvertToACTetra", e.to_string()))?;
        }
    }
    Ok(())
}

/// Whether an `Element` definition gives p elements of degree above one,
/// for which `PrepareMesh` creates edges (`NeedEdges`, MeshLoad.F90:1014).
/// A degree that is not a number (`p:%...`) counts as one.
fn needs_p_edges(def: &str) -> bool {
    def.to_lowercase().split("p:").skip(1).any(|t| {
        let digits: String = t.trim_start().chars().take_while(char::is_ascii_digit).collect();
        digits.parse::<u32>().map_or(true, |p| p > 1)
    })
}

/// `SetMeshEdgeFaceDofs` of PrepareMesh (MeshBasics.F90:2224-2248): a
/// boundary element takes the node order its p parent, the left one first,
/// has along that edge or face (`AssignLocalNumber`). The order fixes that
/// of the elements the next split makes of it, and so which of two
/// neighbours sets their edge's `Follow P Curvature` coordinates last.
/// Called after [`ac_tetra`].
pub fn p_boundary_order(mesh: &mut LevelsMesh, model: &Model) {
    let p_solvers: Vec<usize> = model
        .solvers
        .iter()
        .enumerate()
        .filter(|(_, s)| s.string("element").is_some_and(needs_p_edges))
        .map(|(i, _)| i + 1)
        .collect();
    if p_solvers.is_empty() {
        return;
    }
    let (bulk, boundary) = mesh.elements.split_at_mut(mesh.n_bulk);
    let first_order = |c: u16| matches!(c, 303 | 404 | 504 | 605 | 706 | 808);
    for el in boundary {
        let parent = el.parents.iter().flatten().filter_map(|p| bulk.get(p.0 as usize)).find(|p| {
            first_order(p.etype.0)
                && model.body_of_tag(p.tag).is_some_and(|b| p_solvers.iter().any(|&s| model.solver_active_on_body(s, b)))
        });
        if let Some(nodes) = parent.and_then(|p| elmer_pdofs::boundary_node_order(p.etype.0, &p.nodes, &el.nodes)) {
            el.nodes = nodes;
        }
    }
}

/// The loaded mesh as a [`LevelsMesh`] followed onto its curved boundaries,
/// then `Mesh Levels - 1` equal splits, each followed again. p tetrahedra
/// and the boundary elements of p elements are reordered on load and after
/// each split ([`ac_tetra`], [`p_boundary_order`]).
pub(crate) fn follow_levels(mesh: &dyn MeshView, model: &mut Model) -> Result<LevelsMesh, SolverError> {
    let err = |e: elmer_mesh_levels::MeshLevelsError| match e {
        elmer_mesh_levels::MeshLevelsError::Unsupported(m) => SolverError::Unsupported(m),
        elmer_mesh_levels::MeshLevelsError::Invalid(m) => SolverError::fatal("LoadModel", m),
    };
    let mut cur = LevelsMesh::from_view(mesh);
    ac_tetra(&mut cur, model)?;
    p_boundary_order(&mut cur, model);
    follow_curved_boundary(&mut cur, model)?;
    let levels = model.simulation.integer("mesh levels").unwrap_or(1);
    if levels > 1 {
        // `mesh_levels`' own checks, one split at a time, on BCs without the
        // `Follow` keywords it refuses.
        let mut sim = model.simulation.clone();
        sim.insert("Mesh Levels", Value::Integer(vec![2]));
        let bcs: Vec<ParamMap> = model
            .boundary_conditions
            .iter()
            .map(|bc| ParamMap(bc.0.iter().filter(|(k, _)| !k.starts_with("follow")).map(|(k, v)| (k.clone(), v.clone())).collect()))
            .collect();
        for _ in 1..levels {
            cur = elmer_mesh_levels::mesh_levels(&cur, &sim, &bcs).map_err(err)?.ok_or_else(|| fatal("no split"))?;
            ac_tetra(&mut cur, model)?;
            p_boundary_order(&mut cur, model);
            follow_curved_boundary(&mut cur, model)?;
        }
    }
    Ok(cur)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_flat_patch_projects_onto_the_corners_plane_and_a_lift_follows_the_basis() {
        let corners = [[0.0, 0.0, 1.0], [2.0, 0.0, 1.0], [2.0, 2.0, 1.0], [0.0, 2.0, 1.0]];
        let flat = Patch { corners, height: vec![0.0; 8], ndeg: 2 };
        assert_eq!(flat.normal(), [0.0, 0.0, 1.0]);
        let p = flat.apply([0.5, 1.5, 7.0]).unwrap();
        assert!((p[0] - 0.5).abs() < 1e-12 && (p[1] - 1.5).abs() < 1e-12 && (p[2] - 1.0).abs() < 1e-12);
        // Corner heights lift by the bilinear nodal basis: the centre by the mean.
        let lifted = Patch { corners, height: vec![1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0], ndeg: 2 };
        let c = lifted.apply([1.0, 1.0, 0.0]).unwrap();
        assert!((c[2] - 2.0).abs() < 1e-12, "{c:?}");
    }

    fn el(code: u16, nodes: &[u32], tag: i32) -> elmer_mesh_levels::Element {
        elmer_mesh_levels::Element { etype: elmer_core::ElementType(code), nodes: nodes.to_vec(), tag, parents: [None, None] }
    }

    fn cylinder_bc(extra: &[(&str, Value)]) -> ParamMap {
        let mut bc = ParamMap::default();
        bc.insert("Target Boundaries", Value::Integer(vec![1]));
        bc.insert("Follow Cylinder Boundary", Value::Logical(true));
        for (k, v) in extra {
            bc.insert(k, v.clone());
        }
        bc
    }

    #[test]
    fn a_cylinder_boundary_is_scaled_radially_about_its_axis() {
        let mut mesh = LevelsMesh {
            dim: 3,
            coords: vec![[2.0, 0.0, 0.5], [0.0, 3.0, 1.0], [-1.5, 0.0, 0.0], [5.0, 5.0, 5.0]],
            elements: vec![el(303, &[0, 1, 2], 1)],
            n_bulk: 0,
        };
        let mut model = Model {
            boundary_conditions: vec![cylinder_bc(&[
                ("Cylinder Normal", column(&[0.0, 0.0, 1.0])),
                ("Cylinder Center", column(&[0.0, 0.0, 0.0])),
                ("Cylinder Radius", Value::Real { rows: 1, cols: 1, data: vec![1.0] }),
            ])],
            ..Default::default()
        };
        follow_curved_boundary(&mut mesh, &mut model).unwrap();
        let want = [[1.0, 0.0, 0.5], [0.0, 1.0, 1.0], [-1.0, 0.0, 0.0], [5.0, 5.0, 5.0]];
        for (p, w) in mesh.coords.iter().zip(want) {
            assert!((0..3).all(|a| (p[a] - w[a]).abs() < 1e-15), "{p:?} vs {w:?}");
        }
    }

    #[test]
    fn a_cylinder_without_centre_and_radius_is_fitted_and_kept_in_the_bc() {
        // Four nodes on the circle of radius 2 about (1, 1), at several heights.
        let coords = vec![[3.0, 1.0, 0.0], [1.0, 3.0, 0.4], [-1.0, 1.0, 0.5], [1.0, -1.0, 0.2]];
        let mut mesh = LevelsMesh { dim: 3, coords: coords.clone(), elements: vec![el(404, &[0, 1, 2, 3], 1)], n_bulk: 0 };
        let mut model =
            Model { boundary_conditions: vec![cylinder_bc(&[("Cylinder Normal", column(&[0.0, 0.0, 1.0]))])], ..Default::default() };
        follow_curved_boundary(&mut mesh, &mut model).unwrap();
        for (p, w) in mesh.coords.iter().zip(&coords) {
            assert!((0..3).all(|a| (p[a] - w[a]).abs() < 1e-12), "{p:?} vs {w:?}");
        }
        let bc = &model.boundary_conditions[0];
        let c = reals(bc, "cylinder center").unwrap();
        assert!((c[0] - 1.0).abs() < 1e-12 && (c[1] - 1.0).abs() < 1e-12 && c[2].abs() < 1e-12, "{c:?}");
        assert!((bc.real("cylinder radius").unwrap() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn a_cylinder_without_its_normal_fits_its_axis_from_the_boundary_normals() {
        // Six triangles around the cylinder x^2 + (y - 1)^2 = 4 between
        // z = 0 and z = 3: the axis is z, kept in the BC with the circle.
        let ring = |z: f64| (0..3).map(move |k| {
            let t = 2.0 * std::f64::consts::PI * k as f64 / 3.0 + 0.3;
            [2.0 * t.cos(), 1.0 + 2.0 * t.sin(), z]
        });
        let coords: Vec<[f64; 3]> = ring(0.0).chain(ring(3.0)).collect();
        let mut elements = Vec::new();
        for k in 0..3u32 {
            let m = (k + 1) % 3;
            elements.push(el(303, &[k, m, k + 3], 1));
            elements.push(el(303, &[m, m + 3, k + 3], 1));
        }
        let mut mesh = LevelsMesh { dim: 3, coords: coords.clone(), elements, n_bulk: 0 };
        let mut model = Model { boundary_conditions: vec![cylinder_bc(&[])], ..Default::default() };
        follow_curved_boundary(&mut mesh, &mut model).unwrap();
        let bc = &model.boundary_conditions[0];
        let n = reals(bc, "cylinder normal").unwrap();
        assert!(n[0].abs() < 1e-12 && n[1].abs() < 1e-12 && (n[2].abs() - 1.0).abs() < 1e-12, "{n:?}");
        let c = reals(bc, "cylinder center").unwrap();
        assert!(c[0].abs() < 1e-12 && (c[1] - 1.0).abs() < 1e-12, "{c:?}");
        assert!((bc.real("cylinder radius").unwrap() - 2.0).abs() < 1e-12);
        for (p, w) in mesh.coords.iter().zip(&coords) {
            assert!((0..3).all(|a| (p[a] - w[a]).abs() < 1e-12), "{p:?} vs {w:?}");
        }
    }

    #[test]
    fn p_tetrahedra_are_reordered_as_convert_to_ac_tetra_does_and_nodal_ones_are_not() {
        let mesh0 = LevelsMesh {
            dim: 3,
            coords: vec![[0.0; 3]; 10],
            elements: vec![el(504, &[5, 2, 9, 1], 1), el(504, &[5, 2, 9, 1], 2)],
            n_bulk: 2,
        };
        let section = |k: &str, v: Value| {
            let mut p = ParamMap::default();
            p.insert(k, v);
            p
        };
        let model = Model {
            solvers: vec![section("Element", Value::Str("p:2".into())), section("Equation", Value::Str("other".into()))],
            equations: vec![section("Active Solvers", Value::Integer(vec![1])), section("Active Solvers", Value::Integer(vec![2]))],
            bodies: vec![section("Equation", Value::Integer(vec![1])), section("Equation", Value::Integer(vec![2]))],
            ..Default::default()
        };
        let mut mesh = mesh0.clone();
        ac_tetra(&mut mesh, &model).unwrap();
        let mut want = vec![5, 2, 9, 1];
        elmer_pdofs::convert_to_ac_tetra(&mut want).unwrap();
        assert_ne!(want, vec![5, 2, 9, 1]);
        assert_eq!(mesh.elements[0].nodes, want);
        assert_eq!(mesh.elements[1].nodes, vec![5, 2, 9, 1]);
    }

    #[test]
    fn boundary_elements_of_p_parents_take_the_parents_order() {
        let mut quad = el(404, &[0, 1, 2, 3], 1);
        quad.tag = 1;
        let edge = |nodes: &[u32]| elmer_mesh_levels::Element { parents: [Some(elmer_core::ElemId(0)), None], ..el(202, nodes, 1) };
        let mesh0 = LevelsMesh { dim: 2, coords: vec![[0.0; 3]; 4], elements: vec![quad, edge(&[1, 0]), edge(&[2, 3])], n_bulk: 1 };
        let section = |k: &str, v: Value| {
            let mut p = ParamMap::default();
            p.insert(k, v);
            p
        };
        // A p quad's third edge runs from node 4 to node 3 (getQuadEdgeMap).
        for (def, want, third) in [("p:2", [0, 1], [3, 2]), ("p:1", [1, 0], [2, 3]), ("n:1 e:1", [1, 0], [2, 3])] {
            let model = Model {
                solvers: vec![section("Element", Value::Str(def.into()))],
                equations: vec![section("Active Solvers", Value::Integer(vec![1]))],
                bodies: vec![section("Equation", Value::Integer(vec![1]))],
                ..Default::default()
            };
            let mut mesh = mesh0.clone();
            p_boundary_order(&mut mesh, &model);
            assert_eq!(mesh.elements[1].nodes, want, "{def}");
            assert_eq!(mesh.elements[2].nodes, third, "{def}");
        }
    }

}
