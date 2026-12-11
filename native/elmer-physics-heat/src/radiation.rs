//! `Radiation = Diffuse Gray`: the radiating surfaces, their Gebhart
//! factors (`RadiationFactors` of RadiationFactors.F90 with the `ViewFactors`
//! prestep done in process by `elmer-viewfactors`) and the boundary
//! assembly of `LocalMatrixDiffuseGray` (HeatSolve.F90:2774).
//!
//! Supported: axisymmetric two-node boundary elements (`viewaxis`), and in
//! Cartesian coordinates two-node lines of a 2D mesh and linear triangles
//! and quadrilaterals of a 3D one (`view3d`, shadowing by ray casting or by
//! clipping, the inner integral by quadrature or in closed form, in 3D the
//! shadow mesh of `Viewfactor Combine Elements`, with the `Viewfactor
//! Symmetry` mirror planes), explicit Gebhart factors, open
//! boundaries, the Newton and the Picard linearisation.
//! Factors are computed once, on the first solve, from the emissivities
//! and geometry of that moment (the Fortran's `FirstTime` call).
//! With `Radiosity Model` (or `Spectral Model`) the view factors feed the
//! radiosities of `crate::radiosity` instead of Gebhart factors.

use std::collections::HashMap;

use elmer_core::{BasisEval, CsrMatrix, ElemId, ElementBasis, Params, Quadrature, NO_DOF};
use elmer_solver::{SolverCtx, SolverError};
use crate::factor_mesh::{factor_nodes, FactorOrder};
use elmer_viewfactors::{
    gebhart_factors_with, line_direction, normalize_factors_with, GebhartMatrix, saved_rows, surface_direction,
    shadow_mesh, view_factors_3d_shadowed, view_factors_axis, CartSurface, GebhartInput, ParentInfo, RadiatorParams,
};

const CALLER: &str = "RadiationFactors";

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(what.to_string())
}

/// `ElementArea` (ElementUtils.F90:3346) of a two-node boundary element in
/// axisymmetric coordinates: `SUM r detJ s` over `GaussPoints(Element)`
/// (its analytic branch is compiled out).
fn element_area_axis(a: [f64; 3], b: [f64; 3]) -> Result<f64, SolverError> {
    let fe = |e: elmer_fe::FeError| SolverError::fatal("ElementArea", e.to_string());
    let def = elmer_fe::element_type(202).map_err(fe)?;
    let ip = elmer_fe::gauss_points(elmer_core::ElementType(202), None).map_err(fe)?;
    let nodes = [[a[0], a[1], 0.0], [b[0], b[1], 0.0]];
    let mut st = elmer_fe::MetricStatus::default();
    let mut ev = BasisEval::default();
    let mut area = 0.0;
    for t in 0..ip.s.len() {
        elmer_fe::element_info(def, &nodes, [ip.u[t], ip.v[t], ip.w[t]], 2, &mut st, &mut ev).map_err(fe)?;
        let x = nodes[0][0] * ev.basis[0] + nodes[1][0] * ev.basis[1];
        area += x * ev.det_j * ip.s[t];
    }
    Ok(area)
}

/// `ElementArea` (ElementUtils.F90:3346) of a boundary element in Cartesian
/// coordinates: `SUM detJ s` over `GaussPoints(Element)`, `cdim` the
/// coordinate system dimension.
pub(crate) fn element_area_cart(code: u16, xyz: &[[f64; 3]], cdim: usize) -> Result<f64, SolverError> {
    let fe = |e: elmer_fe::FeError| SolverError::fatal("ElementArea", e.to_string());
    let def = elmer_fe::element_type(code).map_err(fe)?;
    let ip = elmer_fe::gauss_points(elmer_core::ElementType(code), None).map_err(fe)?;
    let mut st = elmer_fe::MetricStatus::default();
    let mut ev = BasisEval::default();
    let mut area = 0.0;
    for t in 0..ip.s.len() {
        elmer_fe::element_info(def, xyz, [ip.u[t], ip.v[t], ip.w[t]], cdim, &mut st, &mut ev).map_err(fe)?;
        area += ev.det_j * ip.s[t];
    }
    Ok(area)
}

/// `NormalVector( Boundary, Nodes )` (ElementDescription.F90) at its default
/// point, without the orientation check: for a line `(-y_u, x_u)`, for a
/// surface `x_u x x_v`, both over the square root of the metric's
/// determinant.
pub(crate) fn normal_vector(code: u16, xyz: &[[f64; 3]]) -> Result<[f64; 3], SolverError> {
    let def = elmer_fe::element_type(code).map_err(|e| SolverError::fatal("NormalVector", e.to_string()))?;
    let n = def.n_nodes;
    let (u, v) = if code / 100 == 3 { (1.0 / 3.0, 1.0 / 3.0) } else { (0.0, 0.0) };
    let mut dl = vec![[0.0f64; 3]; n];
    elmer_fe::basis::nodal_first_derivatives(def, u, v, 0.0, &mut dl);
    let dot = |k: usize, c: usize| {
        let mut s = 0.0;
        for i in 0..n {
            s += dl[i][k] * xyz[i][c];
        }
        s
    };
    let (dxdu, dydu, dzdu) = (dot(0, 0), dot(0, 1), dot(0, 2));
    if code / 100 == 2 {
        let det = dxdu * dxdu + dydu * dydu;
        if det <= 0.0 {
            return Ok([0.0; 3]);
        }
        let det = 1.0 / det.sqrt();
        return Ok([-dydu * det, dxdu * det, 0.0]);
    }
    let (dxdv, dydv, dzdv) = (dot(1, 0), dot(1, 1), dot(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    Ok([
        (dydu * dzdv - dydv * dzdu) * det,
        (dxdv * dzdu - dxdu * dzdv) * det,
        (dxdu * dydv - dxdv * dydu) * det,
    ])
}

/// `DirectedNormalVector`'s centre of an element: `SUM(x) / k`.
pub(crate) fn centre(xyz: &[[f64; 3]]) -> [f64; 3] {
    let k = xyz.len() as f64;
    [0, 1, 2].map(|c| {
        let mut s = 0.0;
        for x in xyz {
            s += x[c];
        }
        s / k
    })
}

/// A radiating surface as `ViewFactors` sees it after `SymmetryDuplication`:
/// the global (mirrored) node numbers, coordinates and parents.
#[derive(Clone)]
struct VfSurface {
    code: u16,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    left: Option<(ParentInfo, bool)>,
    right: Option<(ParentInfo, bool)>,
    target: Option<i32>,
}

impl VfSurface {
    /// `MirrorMesh` in `plane` of `axis`: node `k` becomes `k + nd`.
    fn mirrored(&self, axis: usize, plane: f64, nd: usize) -> Self {
        let flip = |mut p: [f64; 3]| {
            p[axis] = 2.0 * plane - p[axis];
            p
        };
        let parent = |p: Option<(ParentInfo, bool)>| {
            p.map(|(mut i, r)| {
                i.node = flip(i.node);
                (i, r)
            })
        };
        Self {
            code: self.code,
            nodes: self.nodes.iter().map(|&k| k + nd).collect(),
            xyz: self.xyz.iter().copied().map(flip).collect(),
            left: parent(self.left),
            right: parent(self.right),
            target: self.target,
        }
    }

    /// `NormalVector` turned by `DirectedNormalVector`.
    fn directed_normal(&self) -> Result<[f64; 3], SolverError> {
        let nrm = normal_vector(self.code, &self.xyz)?;
        let dir = surface_direction(
            nrm,
            centre(&self.xyz),
            self.left.map(|l| l.0),
            self.right.map(|r| r.0),
            self.target,
            (self.left.is_some_and(|l| l.1), self.right.is_some_and(|r| r.1)),
        )
        .map_err(|err| SolverError::fatal("ViewFactors", err.to_string()))?;
        Ok(if dir > 0.0 { nrm } else { nrm.map(|c| -c) })
    }
}

/// The `ViewFactors` surface of the boundary element `e` of `nodes` (in the
/// order the factor program saw them, [`factor_nodes`]): its global node
/// numbers and (rewritten) coordinates.
#[allow(clippy::too_many_arguments)]
fn vf_surface(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    nodes: &[u32],
    vf_coord: &dyn Fn(u32) -> Result<[f64; 3], SolverError>,
    vf_index: &dyn Fn(u32) -> usize,
    left: Option<(ParentInfo, bool)>,
    right: Option<(ParentInfo, bool)>,
    target: Option<i32>,
) -> Result<VfSurface, SolverError> {
    let el = ctx.mesh.element(e);
    let code = el.etype.0;
    let fits = match ctx.mesh.dim() {
        2 => code == 202,
        _ => code == 303 || code == 404,
    };
    if !fits {
        return Err(unsupported(&format!(
            "Cartesian diffuse gray radiation on boundary elements of type {code} in a {}D mesh",
            ctx.mesh.dim()
        )));
    }
    let mut xyz = Vec::with_capacity(nodes.len());
    for &k in nodes {
        xyz.push(vf_coord(k)?);
    }
    Ok(VfSurface {
        code,
        nodes: nodes.iter().map(|&k| vf_index(k)).collect(),
        xyz,
        left,
        right,
        target,
    })
}

/// The view factors and areas of one radiation body.
struct CartFactors {
    /// Row-major `n * n`, of the surfaces before mirroring.
    factors: Vec<f64>,
    /// `ElementArea` of every surface, the mirrored ones after them.
    areas: Vec<f64>,
}

/// The Cartesian path of the `ViewFactors` program for the `specs` of one
/// radiation body (oriented by `dirs`, the sign of `DirectedNormalVector`):
/// `SymmetryDuplication` in the `planes` (node `k` of a copy is `k + nd`),
/// the areas and directed normals, `ExtractMeshInfo`'s compact node
/// numbering, `ViewFactors3D`, `SymmetryReduction`, and the factors below
/// `min_vf` cut to zero (`FindInitialMinMax`).
#[allow(clippy::too_many_arguments)]
fn cartesian_factors(
    specs: &[VfSurface],
    dirs: &[f64],
    planes: &[(usize, f64)],
    nd: usize,
    cart: &CartMethod,
    cdim: usize,
    min_vf: f64,
) -> Result<CartFactors, SolverError> {
    let n0 = specs.len();
    let mut all = specs.to_vec();
    let mut nd = nd;
    for &(axis, plane) in planes {
        let copies: Vec<VfSurface> = all.iter().map(|s| s.mirrored(axis, plane, nd)).collect();
        all.extend(copies);
        nd *= 2;
    }
    let mut areas = Vec::with_capacity(all.len());
    let mut normals = Vec::with_capacity(all.len());
    for (k, sf) in all.iter().enumerate() {
        areas.push(element_area_cart(sf.code, &sf.xyz, cdim)?);
        normals.push(if k < n0 {
            let nrm = normal_vector(sf.code, &sf.xyz)?;
            if dirs[k] > 0.0 {
                nrm
            } else {
                nrm.map(|c| -c)
            }
        } else {
            sf.directed_normal()?
        });
    }
    let mut used: Vec<(usize, [f64; 3])> = all
        .iter()
        .flat_map(|sf| sf.nodes.iter().copied().zip(sf.xyz.iter().copied()))
        .collect();
    used.sort_by_key(|u| u.0);
    used.dedup_by_key(|u| u.0);
    let coord: Vec<[f64; 3]> = used.iter().map(|u| u.1).collect();
    let compact = |k: usize| used.binary_search_by_key(&k, |u| u.0).expect("a node of the surfaces");
    let surfaces: Vec<CartSurface> = all
        .iter()
        .zip(&normals)
        .map(|(sf, &normal)| CartSurface {
            nodes: sf.nodes.iter().map(|&k| compact(k)).collect(),
            normal,
        })
        .collect();
    let shadow = match &cart.shadow {
        Some(sh) => sh.mesh(&surfaces, &coord)?,
        None => Vec::new(),
    };
    let mut f = view_factors_3d_shadowed(&surfaces, &coord, &cart.params, cart.combine, &shadow)
        .map_err(|err| SolverError::Unsupported(format!("view factors: {err}")))?;
    let mut n = all.len();
    for _ in planes {
        let half = n / 2;
        let mut g = Vec::with_capacity(half * half);
        for i in 0..half {
            for j in 0..half {
                g.push(f[i * n + j] + f[i * n + j + half]);
            }
        }
        f = g;
        n = half;
    }
    for x in &mut f {
        if *x < min_vf {
            *x = 0.0;
        }
    }
    Ok(CartFactors { factors: f, areas })
}

/// `Viewfactor Combine Elements` in 3D: the planar sets of the surfaces
/// become the shadowing elements (`PlanarReduce`).
#[derive(Copy, Clone)]
pub(crate) struct PlanarShadow {
    /// `Viewfactor BBox Shadow`: the elements in the faces of the bounding
    /// box shadow too.
    bbox: bool,
}

impl PlanarShadow {
    /// The corners of the shadowing elements made of `surfaces`.
    pub(crate) fn mesh(self, surfaces: &[CartSurface], coord: &[[f64; 3]]) -> Result<Vec<Vec<[f64; 3]>>, SolverError> {
        let elements: Vec<Vec<usize>> = surfaces.iter().map(|s| s.nodes.clone()).collect();
        let normals: Vec<[f64; 3]> = surfaces.iter().map(|s| s.normal).collect();
        shadow_mesh(&elements, &normals, coord, self.bbox).map_err(|err| unsupported(&format!("view factors: {err}")))
    }
}

/// How the Cartesian factors are computed.
#[derive(Copy, Clone)]
pub(crate) struct CartMethod {
    pub(crate) params: RadiatorParams,
    /// `Viewfactor Combine Elements` of a 2D mesh (`CombineInt`).
    pub(crate) combine: bool,
    /// The same keyword in 3D (`Combine3D`).
    pub(crate) shadow: Option<PlanarShadow>,
}

/// The Cartesian view factor keywords that `GetCartParameters`
/// (ViewFactors.F90:2019) and the main program read, refused where they ask
/// for what is not ported. The method keywords act on pairs of surfaces
/// only: the radiator factors take them and never use them, as in the C.
pub(crate) fn cartesian_params(ctx: &SolverCtx<'_>) -> Result<CartMethod, SolverError> {
    let p = ctx.params();
    // `Clipping` selects the closed form unless the solver says otherwise.
    let closed = p.logical("Viewfactor Closed Form Integration");
    let clip = match p.string("Viewfactor Shadowing") {
        None => false,
        Some(s) if s.eq_ignore_ascii_case("ray casting") => false,
        Some(s) if s.eq_ignore_ascii_case("clipping") => true,
        Some(s) => {
            return Err(SolverError::fatal(
                "ViewFactors",
                format!("Unknown \"Viewfactor Shadowing\": {}", s.to_lowercase()),
            ))
        }
    };
    for key in ["Viewfactor Surface Shadow Mesh", "Viewfactor Volume Shadow Mesh"] {
        if p.get(key).is_some() {
            return Err(unsupported(&format!("solver keyword \"{key}\"")));
        }
    }
    for key in ["Viewfactor Use Symmetry", "Viewfactor Symmetry Eliminate Nodes"] {
        if p.logical(key) == Some(true) {
            return Err(unsupported(&format!("solver keyword \"{key}\"")));
        }
    }
    let combine = p.logical("Viewfactor combine elements");
    let planar = ctx.mesh.dim() != 2 && combine == Some(true);
    if planar && p.integer("Viewfactor Flatten Body").is_some_and(|b| b > 0) {
        return Err(unsupported("solver keyword \"Viewfactor Flatten Body\" (the planar plate approximation)"));
    }
    let count = |key: &str| p.integer(key).map(|n| n.max(1) as usize);
    let mut params = RadiatorParams::from_keywords(
        p.real("Viewfactor Area Tolerance"),
        p.real("Viewfactor Factor Tolerance"),
        count("Viewfactor Number Of Rays"),
        count("Viewfactor Line Integration Points"),
        count("Viewfactor Quad Integration Points"),
        count("Viewfactor Triangle Integration Points"),
    );
    params.closed_form = closed.unwrap_or(clip);
    params.clip = clip;
    params.shaft_cull = p.get("Viewfactor Shaft Cull").map(|_| p.logical("Viewfactor Shaft Cull") == Some(true));
    Ok(CartMethod {
        params,
        combine: ctx.mesh.dim() == 2 && combine.unwrap_or(true),
        shadow: planar.then(|| PlanarShadow { bbox: p.logical("Viewfactor BBox Shadow") == Some(true) }),
    })
}

/// Whether a solver is the `Viewfactor Mapping Solver`, which `ViewFactors`
/// runs on the mesh it loads (`AddAndExecuteSingleSolver`,
/// ViewFactors.F90:692). Here the factors take the mesh that solver has
/// moved in this run: refused when it has not run yet, or when the mapping
/// follows the time, which is zero in `ViewFactors`, and was not done at
/// time zero.
pub(crate) fn mapping_solver(ctx: &SolverCtx<'_>) -> Result<bool, SolverError> {
    use elmer_solver::sim::ExecWhen;
    let sim = &ctx.sim;
    let mut found = false;
    for s in sim.slots.iter().filter(|s| s.params.logical("Viewfactor Mapping Solver") == Some(true)) {
        found = true;
        if s.times_visited == 0 {
            return Err(unsupported("a \"Viewfactor Mapping Solver\" that has not run before the factors are computed"));
        }
        if matches!(s.exec_when, ExecWhen::WhenCreated | ExecWhen::BeforeAll) {
            continue;
        }
        let timed = sim.model.body_forces.iter().chain(&sim.model.boundary_conditions).any(|l| {
            l.0.iter().any(|(k, v)| {
                k.starts_with("mesh ")
                    && matches!(v, elmer_core::Value::Dependent(d) if d.variables.iter().any(|x| x.to_lowercase().starts_with("time")))
            })
        });
        if timed {
            return Err(unsupported("a \"Viewfactor Mapping Solver\" that follows the time"));
        }
    }
    Ok(found)
}

/// `fm_MatVec`: the dense row-major Jacobian of `NormalizeFactors`.
struct DenseOp<'a> {
    n: usize,
    a: &'a [f64],
}

impl elmer_core::LinearOperator<f64> for DenseOp<'_> {
    fn nrows(&self) -> usize {
        self.n
    }
    fn ncols(&self) -> usize {
        self.n
    }
    fn apply(&self, x: &[f64], y: &mut [f64]) {
        for i in 0..self.n {
            let mut s = 0.0;
            for j in 0..self.n {
                s += self.a[i * self.n + j] * x[j];
            }
            y[i] = s;
        }
    }
}

/// `fm_DiagPrec`: `u = v * Jdiag`.
struct DiagPrec<'a>(&'a [f64]);

impl elmer_core::Preconditioner<f64> for DiagPrec<'_> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        for i in 0..r.len() {
            z[i] = r[i] * self.0[i];
        }
    }
}

/// ViewFactors' `IterSolv`: HUTI CG (the port), `HUTI_TRESID_SCALED_BYB` to
/// 1e-6 in at most 100 iterations from the given `x`, the diagonal as the
/// left preconditioner.
fn hut_itersolv(jac: &[f64], jdiag: &[f64], x: &mut [f64], b: &[f64]) {
    use elmer_core::IterativeSolver;
    use elmer_solver::elmer_krylov::{Huti, HutiConfig, HutiMethod, HutiStop};
    let mut cfg = HutiConfig::new(HutiMethod::Cg);
    cfg.max_iter = 100;
    cfg.tol = 1.0e-6;
    cfg.max_tol = 1.0e20;
    cfg.stop_crit = HutiStop::TrueResidualScaledByB;
    cfg.left_precond = true;
    cfg.abort_not_converged = false;
    let op = DenseOp { n: b.len(), a: jac };
    // A non-converged step is used as it stands, as IterSolv does.
    let _ = Huti::new(cfg).solve(&op, &DiagPrec(jdiag), b, x, &elmer_core::SerialComm);
}

/// `Radiation = Diffuse Gray` on the boundary element's condition.
pub(crate) fn is_diffuse_gray(ctx: &SolverCtx<'_>, e: ElemId) -> bool {
    ctx.bc_params(e)
        .and_then(|bc| bc.string("Radiation"))
        .is_some_and(|s| s.eq_ignore_ascii_case("diffuse gray"))
        && ctx.mesh.element(e).etype.family() > 1
}

/// The view factors of one `Radiation Boundary` set, kept for the Gebhart
/// factors (`VFStore`).
struct Cavity {
    surfaces: Vec<ElemId>,
    /// `(surface, relative area * view factor)` of each surface.
    rows: Vec<Vec<(usize, f64)>>,
    rel_areas: Vec<f64>,
}

/// The diffuse gray radiation of the model, set up on the first solve.
pub(crate) struct DiffuseGray {
    /// The sets of the Gebhart factors; none with the radiosity model.
    cavities: Vec<Cavity>,
    /// The imported surfaces of a partitioned run, which get no factors.
    foreign: Vec<ElemId>,
    /// `TimesVisited`: the calls of the solver so far.
    visited: i32,
    /// Boundary element -> Gebhart factors `(radiating element, factor)`.
    factors: HashMap<u32, Vec<(ElemId, f64)>>,
    /// Every radiating element, by element index: this partition's and, in
    /// a partitioned run, those imported from the others.
    radiating: Vec<ElemId>,
    topology_done: bool,
    /// `Radiosity Model`: the radiosities replace the Gebhart factors.
    radiosity: Option<crate::radiosity::Radiosity>,
}

/// `TabulateBoundaryAverages`: element means of the emissivity, the
/// absorptivity and the reflectivity of a radiating boundary element.
pub(crate) fn optical(ctx: &SolverCtx<'_>, e: ElemId) -> Result<(f64, f64, f64), SolverError> {
    let n = ctx.mesh.element(e).nodes.len() as f64;
    let mean = |v: Option<Vec<f64>>| v.map(|v| v.iter().sum::<f64>() / n);
    let bc = ctx.bc_params(e);
    let from =
        |sec: Option<&elmer_core::ParamMap>, key: &str| -> Result<Option<f64>, SolverError> {
            match sec {
                Some(s) => Ok(mean(ctx.real_at_nodes(s, key, e)?)),
                None => Ok(None),
            }
        };
    if let Some(emis) = from(bc, "Emissivity")? {
        let abso = from(bc, "Absorptivity")?.unwrap_or(emis);
        let refl = from(bc, "Reflectivity")?.unwrap_or(1.0 - abso);
        return Ok((emis, abso, refl));
    }
    // The material of the parent: Left first, then Right.
    for parent in ctx.mesh.element(e).parents.into_iter().flatten() {
        let mat = ctx.body_params(parent).and_then(|b| b.material);
        if let Some(emis) = from(mat, "Emissivity")? {
            let abso = from(mat, "Absorptivity")?.unwrap_or(emis);
            let refl = from(mat, "Reflectivity")?.unwrap_or(1.0 - abso);
            return Ok((emis, abso, refl));
        }
    }
    Ok((0.0, 0.0, 1.0))
}

/// `TabulateEmissivity` (RadiationFactors.F90:1140-1230) for the Gebhart
/// factors: the emissivity and the reflectivity, `1 - absorptivity -
/// transmissivity`. The first factors (`topo`, computed while the matrix is
/// made) take an emissivity that is no plain constant from `Initial
/// Emissivity` in the same list, else the solver's `Constant Emissivity`, else
/// 0.5, with the absorptivity equal to it.
fn reflectivity_for_factors(ctx: &SolverCtx<'_>, e: ElemId, topo: bool) -> Result<(f64, f64), SolverError> {
    if topo {
        let list = emissivity_list(ctx, e, "TabulateEmissivity")?;
        let constant = matches!(
            list.get("Emissivity"),
            Some(elmer_core::Value::Real { .. } | elmer_core::Value::Integer(_) | elmer_core::Value::Logical(_))
        );
        if !constant {
            let emis = list
                .real("Initial Emissivity")
                .or_else(|| ctx.params().real("Constant Emissivity"))
                .unwrap_or(0.5);
            return Ok((emis, 1.0 - emis));
        }
    }
    let (emis, abso, trans) = tabulate_emissivity(ctx, e, &["Absorptivity"])?;
    Ok((emis, 1.0 - abso - trans))
}

/// The list `TabulateEmissivity` reads the optical properties of boundary
/// element `e` from: its condition when that has an `Emissivity`, else the
/// material of the first parent (Left, then Right) that has one.
fn emissivity_list<'a>(ctx: &'a SolverCtx<'_>, e: ElemId, caller: &str) -> Result<&'a elmer_core::ParamMap, SolverError> {
    let mut list = ctx.bc_params(e).filter(|b| b.get("Emissivity").is_some());
    if list.is_none() {
        for parent in ctx.mesh.element(e).parents.into_iter().flatten() {
            let mat = ctx.body_params(parent).and_then(|b| b.material);
            if mat.is_some_and(|m| m.get("Emissivity").is_some()) {
                list = mat;
                break;
            }
        }
    }
    list.ok_or_else(|| SolverError::fatal(caller, "Emissivity list not associated!".to_string()))
}

/// `TabulateEmissivity` (and the `ListGetReal` branch of
/// `TabulateSpectralEmissivity`) for boundary element `e`: the element
/// means of the emissivity, of the absorptivity (the first of `abs_keys`
/// given, else the emissivity) and of the transmissivity (zero when not
/// given), at the current values of the variables.
pub(crate) fn tabulate_emissivity(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    abs_keys: &[&str],
) -> Result<(f64, f64, f64), SolverError> {
    let n = ctx.mesh.element(e).nodes.len() as f64;
    let mean = |v: Option<Vec<f64>>| v.map(|v| v.iter().sum::<f64>() / n);
    let list = emissivity_list(ctx, e, "TabulateEmissivity")?;
    let get = |key: &str| -> Result<Option<f64>, SolverError> {
        Ok(mean(ctx.real_at_nodes(list, key, e)?))
    };
    let emis = get("Emissivity")?.unwrap_or(0.0);
    let trans = get("Transmissivity")?.unwrap_or(0.0);
    let mut abso = None;
    for key in abs_keys {
        abso = get(key)?;
        if abso.is_some() {
            break;
        }
    }
    Ok((emis, abso.unwrap_or(emis), trans))
}

/// `GetParentInfo`: the body of a parent, the last node not on the boundary
/// element, and whether the body is radiative.
fn parent_info(
    ctx: &SolverCtx<'_>,
    parent: Option<ElemId>,
    nodes: &[u32],
) -> Option<(ParentInfo, bool)> {
    let p = parent?;
    let pe = ctx.mesh.element(p);
    let node = pe
        .nodes
        .iter()
        .rev()
        .find(|n| !nodes.contains(n))
        .copied()?;
    let body = ctx.sim.model.body_of_tag(pe.tag)?;
    let bp = ctx.sim.model.body_params(body)?;
    let rad = bp
        .body
        .logical("Radiative Body")
        .or_else(|| bp.material.and_then(|m| m.logical("Radiative Body")))
        .unwrap_or_else(|| bp.material.is_some_and(|m| m.get("Emissivity").is_some()));
    Some((
        ParentInfo {
            body: body as i32,
            node: ctx.mesh.coord(node),
        },
        rad,
    ))
}

/// A solver keyword of the Gebhart factors, under the `Gebhart` or else the
/// `Gebhardt` spelling, as RadiationFactors.F90 reads them.
fn gebhart_key<T>(key: &str, get: impl Fn(&str) -> Option<T>) -> Option<T> {
    get(key).or_else(|| get(&key.replace("Gebhart", "Gebhardt")))
}

/// Refuses the solver keywords of RadiationFactors.F90 that would change the
/// factors or their use and are not ported. A logical one at `False` is the
/// default.
fn check_factor_keywords(p: &elmer_core::ParamMap, radiosity: bool) -> Result<(), SolverError> {
    for key in [
        "Update View Factors",
        "Update Radiator Factors",
        "Use ViewFactors As Gebhart Factors",
        "Radiation Factors Solver Full",
        "Gebhart Factors Solver Full",
        "Viewfactor Rigid Mesh Mapping",
        "Save Gebhart Factors",
    ] {
        if gebhart_key(key, |k| p.logical(k)) == Some(true) {
            return Err(unsupported(&format!("solver keyword \"{key}\"")));
        }
    }
    if radiosity {
        return Ok(());
    }
    if gebhart_key("Implicit Gebhart Factor Fraction", |k| p.get(k).cloned()).is_some() {
        return Err(unsupported("solver keyword \"Implicit Gebhart Factor Fraction\""));
    }
    if gebhart_key("Update Gebhart Factors", |k| p.logical(k)) == Some(true) {
        if gebhart_key("Gebhart Factors Fixed After Nonlinear Iterations", |k| p.integer(k)).is_some() {
            return Err(unsupported("solver keyword \"Gebhart Factors Fixed After Nonlinear Iterations\""));
        }
        if p.logical("Matrix Topology Fixed") == Some(true) {
            return Err(unsupported("\"Matrix Topology Fixed\" with \"Update Gebhart Factors\""));
        }
    }
    // RadiationFactors.F90:164-174: the first of these given decides.
    let iterative = p
        .logical("Radiation Factors Solver Iterative")
        .or_else(|| gebhart_key("Gebhart Factors Solver Iterative", |k| p.logical(k)))
        .unwrap_or_else(|| {
            p.string("radiation: Linear System Solver").is_some_and(|s| s.eq_ignore_ascii_case("iterative"))
        });
    if iterative {
        return Err(unsupported(
            "an iterative solver for the Gebhart factors (\"Radiation Factors Solver Iterative\" or \"radiation: Linear System Solver\")",
        ));
    }
    Ok(())
}

impl DiffuseGray {
    /// Computes the Gebhart factors of every diffuse gray boundary element.
    pub(crate) fn setup(
        ctx: &SolverCtx<'_>,
        bnd: &[ElemId],
        axisym: bool,
    ) -> Result<Option<Self>, SolverError> {
        // GetMeshRadiationSurfaceInfo: in a partitioned run the surfaces
        // imported by RadiationParallelMeshDistribute too, by global element
        // id (the serial order).
        let foreign: Vec<ElemId> = ctx.foreign_boundary_elements().filter(|&e| is_diffuse_gray(ctx, e)).collect();
        let mut radiating: Vec<ElemId> = bnd
            .iter()
            .copied()
            .filter(|&e| is_diffuse_gray(ctx, e))
            .chain(foreign.iter().copied())
            .collect();
        radiating.sort_by_key(|&e| ctx.element_gid(e));
        // Only this partition's surfaces get factors (`PartIndex == myPE`);
        // every rank joins the exchange of the orientations below.
        let parallel = ctx.comm.size() > 1;
        // Every partition with surfaces must see all of them; agreed, so
        // that no rank goes on alone into the exchange below.
        let mut n_max = [radiating.len() as f64, -(radiating.len() as f64)];
        if parallel {
            ctx.comm.max_f64(&mut n_max);
        }
        let (n_hi, n_lo) = (n_max[0] as usize, (-n_max[1]) as usize);
        if n_hi == 0 {
            return Ok(None);
        }
        if parallel && n_lo != n_hi {
            return Err(unsupported(&format!(
                "diffuse gray radiation with surfaces missing on some partitions ({n_lo} to {n_hi}; this rank {}, {} imported)",
                radiating.len(),
                foreign.len()
            )));
        }
        // The node order of the mesh the factor program ran on, when the
        // mesh was rewritten after it (crate::factor_mesh): the factors
        // only; the assembly keeps the mesh's own order.
        let order = FactorOrder::load(ctx)?;
        // GetBodyRadiationSurfaceInfo counts a `Radiator BC` boundary among
        // the radiation surfaces too, which the factors here do not.
        let (radiosity, _) = crate::radiosity::model_flags(ctx.params());
        if bnd.iter().any(|&e| crate::radiators::is_radiator_bc(ctx, e) && !is_diffuse_gray(ctx, e)) {
            return Err(unsupported(
                "a Radiator BC boundary without diffuse gray radiation next to diffuse gray radiation",
            ));
        }
        if !axisym {
            let cs = ctx.simulation_params().string("coordinate system").unwrap_or("cartesian");
            if !elmer_core::normalize_key(cs).starts_with("cartesian") {
                return Err(unsupported(&format!(
                    "diffuse gray radiation in the coordinate system \"{cs}\""
                )));
            }
        }
        check_factor_keywords(ctx.params(), radiosity)?;

        // Radiation bodies (`Radiation Boundary`), each its own cavity.
        let body_of = |e: ElemId| -> usize {
            ctx.bc_params(e)
                .and_then(|b| b.integer("Radiation Boundary"))
                .map_or(1, |k| k.max(1) as usize)
        };
        let max_body = radiating.iter().map(|&e| body_of(e)).max().unwrap_or(1);
        if radiosity && max_body > 1 {
            return Err(unsupported("the radiosity model with more than one Radiation Boundary"));
        }
        let mut radio = None;

        // RadiationFactors rewrites `mesh.nodes` as `(i7,i3,3f20.12)` for the
        // `ViewFactors` program (`Update Factors Geometry`, default on when
        // it computes the factors), which reloads the mesh from it: the
        // view factors see the coordinates rounded to 12 decimals.
        // A `ViewFactors` run before the solver (`ELMER_VIEWFACTORS_PRESTEP`,
        // which elmer-coverage sets for such a test) leaves the factors file
        // in place: RadiationFactors then neither computes nor rewrites.
        // A `Viewfactor Mapping Solver` keeps it from the rewrite too
        // (RadiationFactors.F90:269-275).
        // `Compute View Factors = True` computes them in any case.
        let prestep = std::env::var_os("ELMER_VIEWFACTORS_PRESTEP").is_some()
            && ctx.params().logical("Compute View Factors") != Some(true);
        let mapped = mapping_solver(ctx)?;
        let update_geometry = !prestep
            && !mapped
            && ctx.params().logical("Update Factors Geometry").unwrap_or(true)
            && ctx.params().logical("Viewfactor Rigid Mesh Mapping") != Some(true);
        if update_geometry && ctx.simulation_params().get("Coordinate Scaling").is_some() {
            return Err(unsupported("Coordinate Scaling with diffuse gray radiation"));
        }
        let vf_coord = |n: u32| -> Result<[f64; 3], SolverError> {
            let x = ctx.mesh.coord(n);
            if !update_geometry {
                return Ok(x);
            }
            let mut r = [0.0; 3];
            for (d, v) in x.iter().enumerate() {
                if v.abs() >= 1.0e7 {
                    return Err(unsupported("coordinates too large for the f20.12 mesh.nodes rewrite"));
                }
                r[d] = format!("{v:.12}").parse().expect("a formatted number");
            }
            Ok(r)
        };
        // ViewFactors runs on the whole mesh: its surfaces and coordinates
        // are by global node number (the local index in a serial run), which
        // fixes the order in which it combines aligned elements.
        let n_nodes = ctx.mesh.n_nodes();
        let vf_index = |n: u32| (ctx.node_gid(n) - 1) as usize;
        let n_global = (0..n_nodes as u32).map(|n| vf_index(n) + 1).max().unwrap_or(0);
        let mut coord: Vec<f64> = Vec::new();
        if axisym {
            coord = vec![0.0; 2 * n_global];
            for n in 0..n_nodes as u32 {
                let x = vf_coord(n)?;
                let g = vf_index(n);
                coord[2 * g] = x[0];
                coord[2 * g + 1] = x[1];
            }
        }
        // The Cartesian geometry: the parameters, and the mirror planes
        // that the view factors see the mesh doubled in (SymmetryDuplication,
        // folded back by SymmetryReduction).
        let cart = if axisym { None } else { Some(cartesian_params(ctx)?) };
        let planes = if axisym { Vec::new() } else { crate::radiators::symmetry_planes(ctx)? };
        if parallel && !planes.is_empty() {
            return Err(unsupported("\"Viewfactor Symmetry\" planes in a partitioned run"));
        }
        let divide = ctx
            .params()
            .integer("Viewfactor divide")
            .map_or(1, |d| d.max(1) as usize);
        let combine = ctx
            .params()
            .logical("Viewfactor combine elements")
            .unwrap_or(ctx.mesh.dim() == 2);
        let min_vf = ctx.params().real("Minimum View Factor").unwrap_or(1.0e-20);
        let single = ctx.params().logical("Viewfactor Binary Output") == Some(true)
            && ctx.params().logical("Viewfactor single precision") == Some(true);
        // ViewFactors' orientation of each surface from its parents. An
        // imported surface has none here: its own partition orients it, and
        // the ranks sum the orientations (each surface has one owner).
        let mut dirs = vec![0.0; radiating.len()];
        for (k, &e) in radiating.iter().enumerate() {
            if foreign.contains(&e) {
                continue;
            }
            let el = ctx.mesh.element(e);
            let bc = ctx.bc_params(e).expect("radiating elements have a condition");
            let left = parent_info(ctx, el.parents[0], el.nodes);
            let right = parent_info(ctx, el.parents[1], el.nodes);
            let target = bc.integer("Radiation Target Body").or_else(|| bc.integer("Normal Target Body"));
            let fnodes = factor_nodes(ctx, order.as_ref(), e)?;
            if !axisym {
                let sf = vf_surface(ctx, e, &fnodes, &vf_coord, &vf_index, left, right, target)?;
                let nrm = normal_vector(sf.code, &sf.xyz)?;
                let dir = surface_direction(
                    nrm,
                    centre(&sf.xyz),
                    left.map(|l| l.0),
                    right.map(|r| r.0),
                    target,
                    (left.is_some_and(|l| l.1), right.is_some_and(|r| r.1)),
                )
                .map_err(|err| SolverError::fatal("ViewFactors", err.to_string()))?;
                dirs[k] = if dir > 0.0 { 1.0 } else { -1.0 };
                continue;
            }
            if fnodes.len() != 2 {
                return Err(unsupported("diffuse gray radiation on higher order elements"));
            }
            let (a, b) = (vf_coord(fnodes[0])?, vf_coord(fnodes[1])?);
            let dir = line_direction(
                a,
                b,
                left.map(|l| l.0),
                right.map(|r| r.0),
                target,
                (left.is_some_and(|l| l.1), right.is_some_and(|r| r.1)),
            )
            .map_err(|err| SolverError::fatal("ViewFactors", err.to_string()))?;
            dirs[k] = if dir > 0.0 { 1.0 } else { -1.0 };
        }
        if parallel {
            ctx.comm.sum_f64(&mut dirs);
        }
        let dir_of: HashMap<u32, f64> = radiating.iter().zip(&dirs).map(|(e, &d)| (e.0, d)).collect();

        let mut cavities = Vec::new();
        for rb in 1..=max_body {
            let surfaces: Vec<ElemId> = radiating
                .iter()
                .copied()
                .filter(|&e| body_of(e) == rb)
                .collect();
            let n = surfaces.len();
            if n == 0 {
                continue;
            }
            let rows;
            let areas;
            if let Some(cart) = &cart {
                let mut open = false;
                let mut specs = Vec::with_capacity(n);
                for &e in &surfaces {
                    let bc = ctx.bc_params(e).expect("radiating elements have a condition");
                    open |= bc.logical("Radiation Boundary Open") == Some(true);
                    let (left, right) = if foreign.contains(&e) {
                        (None, None)
                    } else {
                        let el = ctx.mesh.element(e);
                        (parent_info(ctx, el.parents[0], el.nodes), parent_info(ctx, el.parents[1], el.nodes))
                    };
                    let target = bc.integer("Radiation Target Body").or_else(|| bc.integer("Normal Target Body"));
                    let fnodes = factor_nodes(ctx, order.as_ref(), e)?;
                    specs.push(vf_surface(ctx, e, &fnodes, &vf_coord, &vf_index, left, right, target)?);
                }
                let dirs: Vec<f64> = surfaces.iter().map(|e| dir_of[&e.0]).collect();
                let mut vf = cartesian_factors(&specs, &dirs, &planes, n_global, cart, ctx.mesh.dim(), min_vf)?;
                normalize_factors_with(&mut vf.factors, &vf.areas[..n], open, &mut hut_itersolv);
                rows = saved_rows(&vf.factors, n, n, min_vf, single);
                let mut a = Vec::with_capacity(n);
                for &e in &surfaces {
                    let el = ctx.mesh.element(e);
                    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                    a.push(element_area_cart(el.etype.0, &xyz, ctx.mesh.dim())?);
                }
                areas = a;
            } else {
                let mut surf = Vec::with_capacity(2 * n);
                // `ViewFactors`' areas (rewritten coordinates) normalise the
                // factors; RadiationFactors' own (`ElementArea` on the mesh)
                // scale them.
                let mut areas_axis = Vec::with_capacity(n);
                let mut vf_areas = Vec::with_capacity(n);
                let mut open = false;
                for &e in &surfaces {
                    let el = ctx.mesh.element(e);
                    if el.nodes.len() != 2 {
                        return Err(unsupported(
                            "diffuse gray radiation on higher order elements",
                        ));
                    }
                    let bc = ctx
                        .bc_params(e)
                        .expect("radiating elements have a condition");
                    open |= bc.logical("Radiation Boundary Open") == Some(true);
                    // The factor program's node order for its own geometry,
                    // the mesh's for RadiationFactors' areas.
                    let fnodes = factor_nodes(ctx, order.as_ref(), e)?;
                    let (n1, n2) = (fnodes[0], fnodes[1]);
                    let (a, b) = (vf_coord(n1)?, vf_coord(n2)?);
                    let (ea, eb) = (ctx.mesh.coord(el.nodes[0]), ctx.mesh.coord(el.nodes[1]));
                    if dir_of[&e.0] > 0.0 {
                        surf.extend([vf_index(n2), vf_index(n1)]);
                    } else {
                        surf.extend([vf_index(n1), vf_index(n2)]);
                    }
                    vf_areas.push(element_area_axis(a, b)?);
                    areas_axis.push(element_area_axis(ea, eb)?);
                }

                let mut vf = view_factors_axis(&surf, &coord, divide, combine);
                normalize_factors_with(&mut vf, &vf_areas, open, &mut hut_itersolv);
                rows = saved_rows(&vf, n, n, min_vf, single);
                areas = areas_axis;
            }

            let max_area = areas.iter().copied().fold(f64::MIN, f64::max);
            let rel_areas: Vec<f64> = areas.iter().map(|a| a / max_area).collect();
            let rows: Vec<Vec<(usize, f64)>> = rows
                .into_iter()
                .enumerate()
                .map(|(i, r)| r.into_iter().map(|(j, v)| (j, rel_areas[i] * v)).collect())
                .collect();
            if radiosity {
                radio = Some(crate::radiosity::Radiosity::new(ctx, surfaces, rows, rel_areas)?);
                continue;
            }
            cavities.push(Cavity { surfaces, rows, rel_areas });
        }
        radiating.sort_unstable_by_key(|e| e.0);
        let mut out = Self {
            cavities,
            foreign,
            visited: 0,
            factors: HashMap::new(),
            radiating,
            topology_done: false,
            radiosity: radio,
        };
        out.gebhart(ctx, true)?;
        Ok(Some(out))
    }

    /// The call of `RadiationFactors` at the start of every solve
    /// (HeatSolve.F90:425): `Update Gebhart Factors` computes the factors
    /// again at the current emissivities, until `Gebhart Factors Fixed After
    /// Iterations` calls or a steady change below `Gebhart Factors Fixed
    /// Tolerance` (GetGebhartFactorsParameters, RadiationFactors.F90:361-411).
    pub(crate) fn update(&mut self, ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
        self.visited += 1;
        let p = ctx.params();
        if self.radiosity.is_some() || gebhart_key("Update Gebhart Factors", |k| p.logical(k)) != Some(true) {
            return Ok(());
        }
        // The first solve computes them whatever the limit: with `Update
        // Gebhart Factors` there was no TopoCall (MainUtils.F90:1715-1721),
        // so it is the one with `FirstTime` (RadiationFactors.F90:146).
        let fixed = |n: i32| self.visited > 1 && n < self.visited;
        if gebhart_key("Gebhart Factors Fixed After Iterations", |k| p.integer(k)).is_some_and(fixed) {
            return Ok(());
        }
        if let Some(tol) = gebhart_key("Gebhart Factors Fixed Tolerance", |k| p.real(k)) {
            if self.visited > 1 && ctx.convergence().is_some_and(|c| c.steady_change < tol) {
                return Ok(());
            }
        }
        self.gebhart(ctx, false)
    }

    /// `CalculateRadiation` for the Gebhart factors of every set; `topo` as
    /// in [`reflectivity_for_factors`].
    fn gebhart(&mut self, ctx: &SolverCtx<'_>, topo: bool) -> Result<(), SolverError> {
        let min_gebhart = ctx
            .params()
            .real("Minimum Gebhart Factor")
            .or_else(|| ctx.params().real("Minimum Gebhardt Factor"))
            .unwrap_or(1.0e-20);

        for Cavity { surfaces, rows, rel_areas } in &self.cavities {
            let n = surfaces.len();
            let (mut emis, mut refl) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for &e in surfaces {
                let (em, re) = reflectivity_for_factors(ctx, e, topo)?;
                emis.push(em);
                refl.push(re);
            }
            // InitRadiationSolver: the `radiation:` keywords, with
            // `Linear System Direct Method = Umfpack` unless given.
            let mut rp = elmer_core::ParamMap::default();
            rp.insert(
                "Linear System Direct Method",
                elmer_core::Value::Str(
                    ctx.params().string("radiation: Linear System Direct Method").unwrap_or("umfpack").to_string(),
                ),
            );
            let mut direct = elmer_solver::linsys::direct_solver(&rp)?;
            let mut factored = false;
            let mut solve = |g: &GebhartMatrix, b: &mut [f64]| -> Result<(), String> {
                if !factored {
                    let n = g.row_ptr.len() - 1;
                    let a = CsrMatrix {
                        nrows: n,
                        ncols: n,
                        row_ptr: g.row_ptr.clone(),
                        col_idx: g.cols.clone(),
                        values: g.values.clone(),
                        diag: None,
                    };
                    direct.factor(&a).map_err(|e| e.to_string())?;
                    factored = true;
                }
                direct.solve_in_place(b).map_err(|e| e.to_string())
            };
            let g = gebhart_factors_with(
                &GebhartInput {
                    rows,
                    rel_areas,
                    emissivity: &emis,
                    reflectivity: &refl,
                    min_factor: min_gebhart,
                },
                &mut solve,
            )
            .map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
            ctx.info(
                CALLER,
                &format!(
                    "Minimum Gebhart factors sum {:15.6E}, maximum {:15.6E}",
                    g.min_row_sum, g.max_row_sum
                ),
                5,
            );
            for (t, row) in g.rows.into_iter().enumerate() {
                if self.foreign.contains(&surfaces[t]) {
                    continue;
                }
                self.factors.insert(
                    surfaces[t].0,
                    row.into_iter().map(|(i, v)| (surfaces[i], v)).collect(),
                );
            }
        }
        // New couplings may appear: UpdateMatrixTopologyWithFactors.
        self.topology_done = false;
        Ok(())
    }

    /// The radiosity model, when `Radiosity Model` (or `Spectral Model`) is on.
    pub(crate) fn radiosity_mut(&mut self) -> Option<&mut crate::radiosity::Radiosity> {
        self.radiosity.as_mut()
    }

    /// The list-matrix rows `MakeListMatrix` adds for the factors
    /// (ElementUtils.F90:744-830): each node of a radiating element coupled
    /// to every node of the elements it sees.
    ///
    /// Every radiating element is listed, in element order, an imported one
    /// (without factors on this partition) with no couplings: its nodes are
    /// what InitialPermutation's radiation branch numbers.
    pub(crate) fn couplings(&self, mesh: &dyn elmer_core::MeshView) -> Vec<(u32, Vec<u32>)> {
        let mut out = Vec::new();
        for &e in &self.radiating {
            let cols: Vec<u32> = self
                .factors
                .get(&e.0)
                .into_iter()
                .flatten()
                .flat_map(|&(j, _)| mesh.element(j).nodes.iter().copied())
                .collect();
            for &n in mesh.element(e).nodes {
                out.push((n, cols.clone()));
            }
        }
        out
    }

    /// `UpdateMatrixTopologyWithFactors`: the couplings between the nodes of
    /// every radiating element and those of the elements it sees.
    pub(crate) fn extend_topology(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        // RadiationFactors leaves the matrix alone with the radiosity model.
        if self.topology_done || self.radiosity.is_some() {
            return Ok(());
        }
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut a = Vec::new();
        let mut b = Vec::new();
        for (&e, row) in &self.factors {
            radiation_slots(ctx, ElemId(e), &mut a)?;
            for &(j, _) in row {
                radiation_slots(ctx, j, &mut b)?;
                for &s in a.iter().filter(|&&s| s != NO_DOF) {
                    for &t in b.iter().filter(|&&t| t != NO_DOF) {
                        pairs.push((s as usize, t as usize));
                    }
                }
            }
        }
        let sys = ctx
            .system_mut()
            .ok_or_else(|| SolverError::fatal(CALLER, "no system to extend".to_string()))?;
        extend_pattern(&mut sys.matrix, pairs);
        ctx.system_pattern_changed();
        self.topology_done = true;
        Ok(())
    }

    /// `LocalMatrixDiffuseGray` for boundary element `e`, added straight to
    /// the system. `temps4` holds the element means of `T^4`, by element id;
    /// `radiators` the point radiators (`Radiator BC`), whose power reaches
    /// `e` directly and, after reflection, through the Gebhart factors.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn assemble(
        &self,
        ctx: &mut SolverCtx<'_>,
        basis: &dyn ElementBasis,
        quad: &dyn Quadrature,
        e: ElemId,
        temps4: &HashMap<u32, f64>,
        newton: bool,
        stefan: f64,
        radiators: Option<&crate::radiators::Radiators>,
    ) -> Result<(), SolverError> {
        if let Some(r) = &self.radiosity {
            return r.assemble(ctx, basis, quad, e, newton, stefan);
        }
        let fact = &self.factors[&e.0];
        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&nd| ctx.mesh.coord(nd)).collect();
        let (emis1, _, _) = optical(ctx, e)?;
        let bc = ctx
            .bc_params(e)
            .expect("radiating elements have a condition");
        let open = bc.logical("Radiation Boundary Open") == Some(true);
        let angle_fraction = if open {
            fact.iter().map(|f| f.1).sum::<f64>() / emis1
        } else {
            1.0
        };
        let open_text: Option<Vec<f64>> = if open {
            match ctx.real_at_nodes(bc, "Radiation External Temperature", e)? {
                Some(t) => Some(t),
                None => Some(
                    ctx.real_at_nodes(bc, "External Temperature", e)?
                        .ok_or_else(|| {
                            SolverError::fatal(
                                CALLER,
                                "External Temperature is not defined".to_string(),
                            )
                        })?,
                ),
            }
        } else {
            None
        };

        let ips = quad.gauss_points(el.etype, None);
        let mut slots = Vec::new();
        radiation_slots(ctx, e, &mut slots)?;
        let temps: Vec<f64> = {
            let f = ctx.primary().expect("heat solver has a variable");
            slots.iter().map(|&s| f.values[s as usize]).collect()
        };
        let axisym = {
            let cs = ctx.simulation_params().string("coordinate system");
            cs.is_some_and(|c| {
                let c = elmer_core::normalize_key(c);
                c == "axi symmetric" || c == "cylindric symmetric"
            })
        };

        let mut stiff = vec![0.0; n * n];
        let mut force = vec![0.0; n];
        let mut base = vec![0.0; n];
        let mut be = BasisEval::default();
        let mut weights = Vec::with_capacity(ips.len());
        for qp in &ips {
            basis
                .eval(el.etype, &xyz, qp.uvw, &mut be)
                .map_err(|err| SolverError::fatal(CALLER, format!("{err:?}")))?;
            let mut s = be.det_j * qp.weight;
            if axisym {
                s *= be.basis[..n]
                    .iter()
                    .zip(&xyz)
                    .map(|(b, x)| b * x[0])
                    .sum::<f64>();
            }
            weights.push((s, be.basis[..n].to_vec()));
        }
        let mean_t = temps.iter().sum::<f64>() / n as f64;

        let mut text = 0.0;
        let mut couplings: Vec<(u32, u32, f64)> = Vec::new();
        let mut rhs_add: Vec<(u32, f64)> = Vec::new();
        // `Radiators`: this element has radiator factors (and the model
        // radiator powers); then those of the elements it sees count too,
        // the part their reflectivity sends on, `(1-e_j)/e_j`: the power
        // `SUM(Radiators*RadiatorPowers)` and the emissivity of each.
        let own_radiators = radiators.and_then(|r| r.flux(e));
        let reflected = |j: ElemId| -> Result<Option<(f64, f64)>, SolverError> {
            let (Some(r), Some(_)) = (radiators, own_radiators) else {
                return Ok(None);
            };
            let Some(q) = r.flux(j) else {
                return Ok(None);
            };
            Ok(Some((q, optical(ctx, j)?.0)))
        };

        if newton {
            for (s, phi) in &weights {
                let coeff = 4.0 * emis1 * mean_t.powi(3) * stefan;
                let load = 3.0 * emis1 * mean_t.powi(4) * stefan;
                for p in 0..n {
                    for q in 0..n {
                        stiff[p * n + q] += s * phi[p] * phi[q] * coeff;
                    }
                    force[p] += s * phi[p] * load;
                    base[p] += s * phi[p];
                }
            }
            let mut other = Vec::new();
            for &(j, fj) in fact {
                let t4 = temps4[&j.0];
                let tj = t4.powf(0.25);
                radiation_slots(ctx, j, &mut other)?;
                let k = other.len() as f64;
                let coeff = -4.0 * fj * tj.powi(3) * stefan;
                let mut load = -3.0 * fj * tj.powi(4) * stefan;
                if let Some((q, ej)) = reflected(j)? {
                    load += fj * q * (1.0 - ej) / ej;
                }
                for p in 0..n {
                    for &q in &other {
                        couplings.push((slots[p], q, coeff * base[p] / k));
                    }
                    rhs_add.push((slots[p], load * base[p]));
                }
            }
            // The radiators' direct part (the radiosity model aside).
            if let Some(q) = own_radiators {
                for p in 0..n {
                    force[p] += base[p] * emis1 * q;
                }
            }
        } else {
            for &(j, fj) in fact {
                text += fj * temps4[&j.0] / emis1;
                if let Some((q, ej)) = reflected(j)? {
                    text += fj * q * (1.0 - ej) / ej / emis1 / stefan;
                }
            }
        }

        if let Some(at) = &open_text {
            if angle_fraction < 1.0 {
                let topen = at.iter().map(|t| t.powi(4)).sum::<f64>().powf(0.25);
                if newton {
                    let load = (1.0 - angle_fraction) * emis1 * topen.powi(4) * stefan;
                    for p in 0..n {
                        force[p] += base[p] * load;
                    }
                } else {
                    text += (1.0 - angle_fraction) * topen.powi(4);
                }
            }
        }

        if !newton {
            base.iter_mut().for_each(|b| *b = 0.0);
            let text = text.powf(0.25);
            for (s, phi) in &weights {
                let t0: f64 = phi.iter().zip(&temps).map(|(b, t)| b * t).sum();
                let coeff = emis1
                    * stefan
                    // T0**3 + T0**2*Text + T0*Text**2 + Text**3.
                    * (t0.powi(3) + t0 * t0 * text + t0 * (text * text) + text.powi(3));
                for p in 0..n {
                    for q in 0..n {
                        stiff[p * n + q] += s * phi[p] * phi[q] * coeff;
                    }
                    force[p] += s * phi[p] * coeff * text;
                    base[p] += s * phi[p];
                }
            }
        }

        let sys = ctx
            .system_mut()
            .ok_or_else(|| SolverError::fatal(CALLER, "no assembled system".to_string()))?;
        for (r, c, v) in couplings {
            add_entry(&mut sys.matrix, r as usize, c as usize, v)?;
        }
        for (r, v) in rhs_add {
            sys.rhs[r as usize] += v;
        }
        for p in 0..n {
            for q in 0..n {
                add_entry(
                    &mut sys.matrix,
                    slots[p] as usize,
                    slots[q] as usize,
                    stiff[p * n + q],
                )?;
            }
            sys.rhs[slots[p] as usize] += force[p];
        }
        Ok(())
    }
}

/// The system slots of a radiating boundary element: its nodes', or for a
/// DG solver `DgRadiationIndexes(Element, n, ElemInds, .TRUE.)`, the DG
/// indexes of its nodes in the first parent whose material has an
/// `Emissivity`.
pub(crate) fn radiation_slots(ctx: &SolverCtx<'_>, e: ElemId, out: &mut Vec<u32>) -> Result<(), SolverError> {
    match ctx.solver_dofs().and_then(|d| d.dg_layout()) {
        Some(ix) => {
            *out = crate::solver::dg_diffuse_gray_slots(ctx, ix, e)?;
            Ok(())
        }
        None => {
            ctx.element_slots(e, out);
            Ok(())
        }
    }
}

/// `TabulateBoundaryAverages`' `Temps4`, by boundary element id.
pub(crate) fn temps4(ctx: &SolverCtx<'_>, elems: &[ElemId]) -> Result<HashMap<u32, f64>, SolverError> {
    let mut slots = Vec::new();
    let mut out = HashMap::new();
    for &e in elems.iter().filter(|&&e| is_diffuse_gray(ctx, e)) {
        radiation_slots(ctx, e, &mut slots)?;
        let f = ctx.primary().expect("heat solver has a variable");
        // SUM(NodalTemp(1:n)**4) / n.
        let sum: f64 = slots.iter().map(|&s| f.values[s as usize].powi(4)).sum();
        out.insert(e.0, sum / slots.len() as f64);
    }
    Ok(out)
}

pub(crate) fn add_entry(a: &mut CsrMatrix<f64>, row: usize, col: usize, v: f64) -> Result<(), SolverError> {
    let (lo, hi) = (a.row_ptr[row], a.row_ptr[row + 1]);
    match a.col_idx[lo..hi].binary_search(&(col as u32)) {
        Ok(p) => {
            a.values[lo + p] += v;
            Ok(())
        }
        Err(_) => Err(SolverError::fatal(
            CALLER,
            format!("no matrix entry ({row}, {col}) for a radiation coupling"),
        )),
    }
}

/// Adds the `pairs` to the pattern of `a`, keeping the columns of a row
/// sorted and the values and the diagonal index consistent.
pub(crate) fn extend_pattern(a: &mut CsrMatrix<f64>, mut pairs: Vec<(usize, usize)>) {
    pairs.sort_unstable();
    pairs.dedup();
    let mut row_ptr = Vec::with_capacity(a.nrows + 1);
    let mut col_idx = Vec::with_capacity(a.col_idx.len() + pairs.len());
    let mut values = Vec::with_capacity(a.values.len() + pairs.len());
    let mut at = 0;
    row_ptr.push(0);
    for r in 0..a.nrows {
        let mut row: Vec<(u32, f64)> = (a.row_ptr[r]..a.row_ptr[r + 1])
            .map(|k| (a.col_idx[k], a.values[k]))
            .collect();
        while at < pairs.len() && pairs[at].0 == r {
            let c = pairs[at].1 as u32;
            if !row.iter().any(|&(x, _)| x == c) {
                row.push((c, 0.0));
            }
            at += 1;
        }
        row.sort_by_key(|&(c, _)| c);
        for (c, v) in row {
            col_idx.push(c);
            values.push(v);
        }
        row_ptr.push(col_idx.len());
    }
    let diag = (0..a.nrows)
        .map(|r| {
            col_idx[row_ptr[r]..row_ptr[r + 1]]
                .binary_search(&(r as u32))
                .map_or(usize::MAX, |p| row_ptr[r] + p)
        })
        .collect();
    a.row_ptr = row_ptr;
    a.col_idx = col_idx;
    a.values = values;
    a.diag = Some(diag);
}
