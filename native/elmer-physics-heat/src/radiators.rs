//! `Radiator BC`: heat from point sources (`Radiator Coordinates`,
//! `Radiator Power i`) delivered to the boundary elements by the radiator
//! factors of `elmer-viewfactors` (RadiatorFactors3D, then
//! `ReadRadiatorFactorsFromFile`), added to the flux of those elements as
//! `LocalMatrixBC` does.
//!
//! The factors are computed on the first solve. Point radiators on triangle
//! and quad surfaces of a 3D mesh are supported, with the `Viewfactor
//! Symmetry` mirror planes and the shadow mesh of `Viewfactor Combine
//! Elements`, and line radiators; on the lines of a Cartesian
//! 2D mesh point radiators (`LinearComputeRadiatorFactors`).

use std::collections::HashMap;

use elmer_core::{ElemId, ParamMap, Params, Value};
use elmer_solver::{SolverCtx, SolverError};
use crate::factor_mesh::{factor_nodes, FactorOrder};
use elmer_viewfactors::{
    radiator_factors_2d, radiator_factors_shadowed, saved_rows, surface_direction, CartSurface,
    ParentInfo, Radiator, RadiatorSurface,
};

const CALLER: &str = "RadiatorFactors";

/// A radiating surface before mirroring: its corners and the parents the
/// orientation looks at.
#[derive(Clone)]
struct Spec {
    /// Node numbers: the global ones, `+ nd` in each mirrored copy of the
    /// `nd` nodes before it.
    index: Vec<usize>,
    nodes: Vec<[f64; 3]>,
    left: Option<(ParentInfo, bool)>,
    right: Option<(ParentInfo, bool)>,
    target: Option<i32>,
}

impl Spec {
    fn mirrored(&self, axis: usize, plane: f64, nd: usize) -> Spec {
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
        Spec {
            index: self.index.iter().map(|k| k + nd).collect(),
            nodes: self.nodes.iter().copied().map(flip).collect(),
            left: parent(self.left),
            right: parent(self.right),
            target: self.target,
        }
    }
}

/// The radiator factors of the boundary elements of every `Radiator BC`.
pub(crate) struct Radiators {
    /// Boundary element -> factor of each radiator per unit area.
    per_element: HashMap<u32, Vec<f64>>,
    powers: Vec<f64>,
}

pub(crate) fn is_radiator_bc(ctx: &SolverCtx<'_>, e: ElemId) -> bool {
    ctx.bc_params(e)
        .is_some_and(|bc| bc.logical("Radiator BC") == Some(true))
        && ctx.mesh.element(e).etype.family() > 1
}

/// `GetParentInfo` for a parent of a 3D boundary element.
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

/// The `Viewfactor Symmetry` planes, in the order `SymmetryDuplication`
/// applies them: `(axis, plane)`.
pub(crate) fn symmetry_planes(ctx: &SolverCtx<'_>) -> Result<Vec<(usize, f64)>, SolverError> {
    let p = ctx.params();
    let mut planes = Vec::new();
    for (i, axis) in ["x", "y", "z"].into_iter().enumerate() {
        for side in ["min", "max"] {
            let key = format!("Viewfactor Symmetry {axis} {side}");
            if let Some(v) = ctx.creal(p, &key)? {
                planes.push((i, v));
            } else if side == "min"
                && p.logical(&format!("Viewfactor Symmetry {axis}")) == Some(true)
            {
                planes.push((i, 0.0));
            }
        }
    }
    if planes.iter().any(|&(a, _)| a >= 3) {
        unreachable!();
    }
    Ok(planes)
}

/// The list of radiators: the first body force that has one, else the solver
/// section.
fn radiator_list<'a>(ctx: &'a SolverCtx<'_>) -> &'a ParamMap {
    ctx.sim
        .model
        .body_forces
        .iter()
        .find(|b| b.get("Radiator Coordinates").is_some())
        .unwrap_or_else(|| ctx.params())
}

/// `Radiator Power i` of the `n` radiators, zero where absent.
fn read_powers(ctx: &SolverCtx<'_>, list: &ParamMap, n: usize) -> Result<Vec<f64>, SolverError> {
    (1..=n).map(|i| Ok(ctx.creal(list, &format!("Radiator Power {i}"))?.unwrap_or(0.0))).collect()
}

impl Radiators {
    /// Reads the powers again: the boundary assembly of every nonlinear
    /// iteration does (HeatSolve.F90:605-623), so a power that depends on
    /// time or on a variable follows it. The factors stay.
    pub(crate) fn update_powers(&mut self, ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
        self.powers = read_powers(ctx, radiator_list(ctx), self.powers.len())?;
        Ok(())
    }

    /// Computes the factors when a `Radiator BC` is present.
    pub(crate) fn setup(ctx: &SolverCtx<'_>, bnd: &[ElemId]) -> Result<Option<Self>, SolverError> {
        // The Radiators program runs on the whole mesh: in a partitioned run
        // the surfaces imported by RadiationParallelMeshDistribute too, by
        // global element id (the serial order). Only the own ones assemble.
        let foreign: Vec<ElemId> = ctx.foreign_boundary_elements().filter(|&e| is_radiator_bc(ctx, e)).collect();
        let mut radiating: Vec<ElemId> = bnd
            .iter()
            .copied()
            .filter(|&e| is_radiator_bc(ctx, e))
            .chain(foreign.iter().copied())
            .collect();
        radiating.sort_by_key(|&e| ctx.element_gid(e));
        if radiating.is_empty() {
            return Ok(None);
        }
        if !matches!(ctx.mesh.dim(), 2 | 3) {
            return Err(SolverError::Unsupported(
                "radiators on a mesh that is neither two nor three dimensional".into(),
            ));
        }
        let list = radiator_list(ctx);
        let Some(Value::Real { rows, cols, data }) = list.get("Radiator Coordinates") else {
            return Err(SolverError::fatal(
                CALLER,
                "No radiators present, quitting".to_string(),
            ));
        };
        let sources: Vec<Radiator> = match *cols {
            3 => (0..*rows)
                .map(|i| Radiator::Point([data[3 * i], data[3 * i + 1], data[3 * i + 2]]))
                .collect(),
            6 => (0..*rows)
                .map(|i| Radiator::Line {
                    start: [data[6 * i], data[6 * i + 1], data[6 * i + 2]],
                    end: [data[6 * i + 3], data[6 * i + 4], data[6 * i + 5]],
                })
                .collect(),
            _ => {
                return Err(SolverError::Unsupported(
                    "Radiator Coordinates with a column count other than 3 or 6".into(),
                ))
            }
        };
        let powers = read_powers(ctx, list, *rows)?;

        // The node order of the mesh the factor program ran on, when the
        // mesh was rewritten after it (crate::factor_mesh): the factors
        // only; the areas keep the mesh's own order.
        let order = FactorOrder::load(ctx)?;
        let parallel = ctx.comm.size() > 1;
        if parallel && !symmetry_planes(ctx)?.is_empty() {
            return Err(SolverError::Unsupported("\"Viewfactor Symmetry\" planes with radiators in a partitioned run".into()));
        }
        if ctx.mesh.dim() == 2 {
            return Self::setup_2d(ctx, &radiating, &foreign, order.as_ref(), &sources, powers).map(Some);
        }

        let mut open = false;
        let mut specs = Vec::with_capacity(radiating.len());
        for &e in &radiating {
            let el = ctx.mesh.element(e);
            if !(el.nodes.len() == 3 || el.nodes.len() == 4) {
                return Err(SolverError::Unsupported(
                    "radiators on elements other than triangles and quadrilaterals".into(),
                ));
            }
            let bc = ctx
                .bc_params(e)
                .expect("radiating elements have a condition");
            open |= bc.logical("Radiation Boundary Open") == Some(true);
            let fnodes = factor_nodes(ctx, order.as_ref(), e)?;
            specs.push(Spec {
                index: fnodes.iter().map(|&n| (ctx.node_gid(n) - 1) as usize).collect(),
                nodes: fnodes.iter().map(|&n| ctx.mesh.coord(n)).collect(),
                left: parent_info(ctx, el.parents[0], el.nodes),
                right: parent_info(ctx, el.parents[1], el.nodes),
                target: bc
                    .integer("Radiation Target Body")
                    .or_else(|| bc.integer("Normal Target Body")),
            });
        }
        let n_orig = specs.len();
        // The orientation of each surface from its parents. An imported
        // surface has none here: its own partition orients it, and the
        // ranks sum the orientations (each surface has one owner).
        let orient = |s: &Spec| -> Result<([f64; 3], f64), SolverError> {
            // NormalVector at the element's centre, as ExtractMeshInfo
            // takes it.
            let nrm = crate::radiation::normal_vector(if s.nodes.len() == 3 { 303 } else { 404 }, &s.nodes)?;
            let k = s.nodes.len() as f64;
            let centre = [0, 1, 2].map(|i| s.nodes.iter().map(|p| p[i]).sum::<f64>() / k);
            let dir = surface_direction(
                nrm,
                centre,
                s.left.map(|l| l.0),
                s.right.map(|r| r.0),
                s.target,
                (s.left.is_some_and(|l| l.1), s.right.is_some_and(|r| r.1)),
            )
            .map_err(|err| SolverError::fatal("ViewFactors", err.to_string()))?;
            Ok((nrm, if dir > 0.0 { 1.0 } else { -1.0 }))
        };
        let mut dirs = vec![0.0; n_orig];
        for (k, s) in specs.iter().enumerate() {
            if !foreign.contains(&radiating[k]) {
                dirs[k] = orient(s)?.1;
            }
        }
        if parallel {
            ctx.comm.sum_f64(&mut dirs);
        }

        let planes = symmetry_planes(ctx)?;
        let mut all = specs.clone();
        let mut nd = (0..ctx.mesh.n_nodes() as u32).map(|n| ctx.node_gid(n) as usize).max().unwrap_or(0);
        for &(axis, plane) in &planes {
            let mirrored: Vec<Spec> = all.iter().map(|s| s.mirrored(axis, plane, nd)).collect();
            all.extend(mirrored);
            nd *= 2;
        }

        let surfaces: Vec<RadiatorSurface> = all
            .iter()
            .enumerate()
            .map(|(k, s)| {
                let (nrm, dir) = if k < n_orig {
                    (crate::radiation::normal_vector(if s.nodes.len() == 3 { 303 } else { 404 }, &s.nodes)?, dirs[k])
                } else {
                    orient(s)?
                };
                Ok(RadiatorSurface {
                    nodes: s.nodes.clone(),
                    normal: if dir > 0.0 { nrm } else { nrm.map(|c| -c) },
                })
            })
            .collect::<Result<_, SolverError>>()?;

        let p = ctx.params();
        let cart = crate::radiation::cartesian_params(ctx)?;
        crate::radiation::mapping_solver(ctx)?;
        let shadow = match cart.shadow {
            None => Vec::new(),
            Some(sh) => {
                // ExtractMeshInfo's compact node numbering.
                let mut used: Vec<(usize, [f64; 3])> =
                    all.iter().flat_map(|s| s.index.iter().copied().zip(s.nodes.iter().copied())).collect();
                used.sort_by_key(|u| u.0);
                used.dedup_by_key(|u| u.0);
                let coord: Vec<[f64; 3]> = used.iter().map(|u| u.1).collect();
                let at = |k: usize| used.binary_search_by_key(&k, |u| u.0).expect("a node of the surfaces");
                let cart_surfaces: Vec<CartSurface> = all
                    .iter()
                    .zip(&surfaces)
                    .map(|(s, r)| CartSurface { nodes: s.index.iter().map(|&k| at(k)).collect(), normal: r.normal })
                    .collect();
                sh.mesh(&cart_surfaces, &coord)?
            }
        };
        let nrad = sources.len();
        let mut n = surfaces.len();
        let mut f = radiator_factors_shadowed(&surfaces, &sources, &cart.params, &shadow)
            .map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
        // RadiationFactors' areas: ElementArea on the mesh.
        let mut areas = Vec::with_capacity(n_orig);
        for &e in &radiating {
            let el = ctx.mesh.element(e);
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            areas.push(crate::radiation::element_area_cart(el.etype.0, &xyz, ctx.mesh.dim())?);
        }

        // SymmetryReduction: fold the mirrored half of each doubling back.
        for _ in &planes {
            let half = n / 2;
            let mut g = Vec::with_capacity(nrad * half);
            for i in 0..nrad {
                for j in 0..half {
                    g.push(f[i * n + j] + f[i * n + j + half]);
                }
            }
            f = g;
            n = half;
        }

        let min_factor = p.real("Minimum View Factor").unwrap_or(1.0e-20);
        for x in &mut f {
            if *x < min_factor {
                *x = 0.0;
            }
        }
        if !open {
            for row in f.chunks_mut(n) {
                let s: f64 = row.iter().sum();
                row.iter_mut().for_each(|x| *x /= s);
            }
        }
        let rows = saved_rows(&f, n, nrad, min_factor, false);

        let mut per_element: HashMap<u32, Vec<f64>> = HashMap::new();
        for (i, row) in rows.iter().enumerate() {
            for &(j, v) in row {
                per_element
                    .entry(radiating[j].0)
                    .or_insert_with(|| vec![0.0; nrad])[i] = v / areas[j];
            }
        }
        Ok(Some(Self {
            per_element,
            powers,
        }))
    }

    /// The Cartesian 2D path of the `ViewFactors -radiators` program: the
    /// line elements (202) of the `radiating` boundaries, oriented by
    /// `DirectedNormalVector`, `ExtractMeshInfo`'s compact node numbering,
    /// `RadiatorFactors3D` (LinearComputeRadiatorFactors, the shadowing
    /// lines combined by `Viewfactor Combine Elements`, default on), the
    /// cut below `Minimum View Factor` (FindInitialMinMax), the row
    /// normalisation of a closed set and the rows it saves; then
    /// `ReadRadiatorFactorsFromFile`'s division by `ElementArea`.
    fn setup_2d(
        ctx: &SolverCtx<'_>,
        radiating: &[ElemId],
        foreign: &[ElemId],
        order: Option<&FactorOrder>,
        sources: &[Radiator],
        powers: Vec<f64>,
    ) -> Result<Self, SolverError> {
        let points: Vec<[f64; 3]> = sources
            .iter()
            .map(|r| match *r {
                Radiator::Point(p) => Ok(p),
                Radiator::Line { .. } => Err(SolverError::Unsupported(
                    "line radiators (six column Radiator Coordinates) on a 2D mesh".into(),
                )),
            })
            .collect::<Result<_, _>>()?;
        if !symmetry_planes(ctx)?.is_empty() {
            return Err(SolverError::Unsupported(
                "\"Viewfactor Symmetry\" planes with radiators on a 2D mesh".into(),
            ));
        }
        let p = ctx.params();
        if p.logical("Viewfactor Rigid Mesh Mapping") == Some(true) {
            return Err(SolverError::Unsupported(
                "solver keyword \"Viewfactor Rigid Mesh Mapping\" with radiators".into(),
            ));
        }
        let mut open = false;
        let mut specs = Vec::with_capacity(radiating.len());
        for &e in radiating {
            let el = ctx.mesh.element(e);
            if el.etype.0 != 202 {
                return Err(SolverError::Unsupported(format!(
                    "radiators on boundary elements of type {} in a 2D mesh",
                    el.etype.0
                )));
            }
            let bc = ctx.bc_params(e).expect("radiating elements have a condition");
            open |= bc.logical("Radiation Boundary Open") == Some(true);
            let fnodes = factor_nodes(ctx, order, e)?;
            let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
            let nrm = crate::radiation::normal_vector(202, &xyz)?;
            // An imported surface is oriented by its own partition (below).
            let mut dir = 0.0;
            if !foreign.contains(&e) {
                let left = parent_info(ctx, el.parents[0], el.nodes);
                let right = parent_info(ctx, el.parents[1], el.nodes);
                let target = bc.integer("Radiation Target Body").or_else(|| bc.integer("Normal Target Body"));
                let d = surface_direction(
                    nrm,
                    crate::radiation::centre(&xyz),
                    left.map(|l| l.0),
                    right.map(|r| r.0),
                    target,
                    (left.is_some_and(|l| l.1), right.is_some_and(|r| r.1)),
                )
                .map_err(|err| SolverError::fatal("ViewFactors", err.to_string()))?;
                dir = if d > 0.0 { 1.0 } else { -1.0 };
            }
            specs.push((fnodes, nrm, dir));
        }
        let mut dirs: Vec<f64> = specs.iter().map(|s| s.2).collect();
        if ctx.comm.size() > 1 {
            ctx.comm.sum_f64(&mut dirs);
        }
        // ExtractMeshInfo: the nodes of the surfaces in (global) node order.
        let mut used: Vec<u32> = specs.iter().flat_map(|s| s.0.iter().copied()).collect();
        used.sort_unstable_by_key(|&k| ctx.node_gid(k));
        used.dedup();
        let index: HashMap<u32, usize> = used.iter().enumerate().map(|(i, &k)| (k, i)).collect();
        let coord: Vec<[f64; 3]> = used.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let surfaces: Vec<CartSurface> = specs
            .iter()
            .zip(&dirs)
            .map(|((nodes, normal, _), &dir)| CartSurface {
                nodes: nodes.iter().map(|k| index[k]).collect(),
                normal: if dir > 0.0 { *normal } else { normal.map(|c| -c) },
            })
            .collect();
        let cart = crate::radiation::cartesian_params(ctx)?;
        crate::radiation::mapping_solver(ctx)?;
        let n = surfaces.len();
        let nrad = points.len();
        let mut f = radiator_factors_2d(&surfaces, &coord, &points, &cart.params, cart.combine)
            .map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
        let min_factor = p.real("Minimum View Factor").unwrap_or(1.0e-20);
        for x in &mut f {
            if *x < min_factor {
                *x = 0.0;
            }
        }
        if !open {
            for row in f.chunks_mut(n) {
                let mut s = 0.0;
                for x in row.iter() {
                    s += x;
                }
                row.iter_mut().for_each(|x| *x /= s);
            }
        }
        let rows = saved_rows(&f, n, nrad, min_factor, false);
        // RadiationFactors' areas: ElementArea on the mesh.
        let mut areas = Vec::with_capacity(n);
        for &e in radiating {
            let el = ctx.mesh.element(e);
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            areas.push(crate::radiation::element_area_cart(el.etype.0, &xyz, ctx.mesh.dim())?);
        }
        let mut per_element: HashMap<u32, Vec<f64>> = HashMap::new();
        for (i, row) in rows.iter().enumerate() {
            for &(j, v) in row {
                per_element
                    .entry(radiating[j].0)
                    .or_insert_with(|| vec![0.0; nrad])[i] = v / areas[j];
            }
        }
        Ok(Self { per_element, powers })
    }

    /// `Element % BoundaryInfo % Radiators`: the factor of each radiator per
    /// unit area, for the elements the radiators see.
    pub(crate) fn factors(&self, e: ElemId) -> Option<&[f64]> {
        self.per_element.get(&e.0).map(Vec::as_slice)
    }

    /// `SUM(RadiatorPowers * Element % BoundaryInfo % Radiators)`.
    pub(crate) fn flux(&self, e: ElemId) -> Option<f64> {
        let f = self.per_element.get(&e.0)?;
        Some(f.iter().zip(&self.powers).map(|(a, b)| a * b).sum())
    }
}
