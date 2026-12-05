//! `IsosurfaceSolver` (fem/src/modules/Isosurface.F90): the isolines (2D)
//! or isosurfaces (3D) of a nodal field at the `Isosurface Values`, built as
//! Elmer builds them (the crossed elements, of the bodies or BCs with
//! `Create Isosurface` if any, split into a temporal triangle or
//! tetrahedron mesh, its edges, a node on every edge the level crosses, a
//! segment or one or two triangles per crossed simplex, each triangle
//! pointed up the gradient). The solver's global variable and norm are the
//! sum of the six sizes Elmer reports (mesh nodes and elements, temporal
//! elements and edges, isosurface nodes and elements).
//!
//! The isosurface mesh joins the meshes the outputs write (`Model %
//! Meshes`) unless `Isomesh Output Active` is off: its `Output File` in
//! `<Mesh Name>/` (default `isoline` / `isosurf`) with the `Isosurface
//! Interpolant` fields, its VTU pieces ([`elmer_solver::cutfem::ExtraMesh`]).
//! `Isosurface Fixed` keeps the mesh and remaps the fields (`ReMap`).
//! `Save Gmsh Geo File` writes the isolines as Gmsh splines
//! (`SaveGmshGeo2D`), `Save STL File` the isosurface (`SaveSTLSurface`
//! keeping the orientation). Refused: `Moving Mesh`, interpolants other
//! than nodal scalars, a `Create Isosurface` that is not a constant
//! logical, a Gmsh geo file of an isosurface.
//!
//! In a partitioned run every partition builds the isosurface of its own
//! elements, empty if need be, and the reported sizes count each mesh node,
//! temporal edge and isosurface node once, on its owner: an edge belongs to
//! the lowest partition holding it (`IsoEdgeOwners`), an isosurface node to
//! the owner of its edge (`CountOwned`). The isosurface nodes are numbered
//! globally (`BuildIsoParallelInfo`); the Gmsh file is written by partition
//! 0 from the lines gathered there (`GatherGeoLines`), the STL file from
//! the facets gathered there. Refused there: halo elements.

use std::collections::HashMap;

use elmer_core::{all_gather_f64, ElemId, FieldKind, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_solver::stl::{orient_facets, write_solid, Facet};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

pub const PROCEDURE: (&str, &str) = ("Isosurface", "IsosurfaceSolver");
const CALLER: &str = "IsosurfaceSolver";

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(Isosurface::default()))
}

/// Whether `params` is an IsosurfaceSolver section.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(lib, entry)| lib.eq_ignore_ascii_case(PROCEDURE.0) && entry.eq_ignore_ascii_case(PROCEDURE.1))
}

/// `IsosurfaceSolver_init`: `Variable = -nooutput -global <Equation>_var`
/// unless the section names one.
pub fn init_section(params: &mut ParamMap) {
    if params.get("variable").is_none() {
        let name = params.string("equation").unwrap_or("").to_string();
        params.insert("Variable", Value::Str(format!("-nooutput -global {name}_var")));
    }
}

#[derive(Default)]
struct Isosurface {
    /// `SurfaceExist` and `SaveParTmp` for `Isosurface Fixed`.
    saved: Option<[i64; 6]>,
    /// The isosurface mesh of the last creation, its name and interpolants,
    /// for `Isosurface Fixed` (`ReMap`).
    mesh: Option<(IsoLines, String, Vec<String>)>,
    /// `calls`, for `Mesh Numbering`.
    calls: usize,
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("IsosurfaceSolver: {what}"))
}

/// `MaxInterpolants`.
const MAX_INTERPOLANTS: usize = 32;

/// What [`build`] came to.
enum Built {
    /// Out before the previous mesh is released (`GOTO 100` with no
    /// isosurface variable or value): the previous mesh stays.
    Kept,
    /// Out after it, before a new one (no 2D or 3D elements).
    Released,
    /// The new mesh and its six sizes.
    Made([i64; 6], Box<IsoLines>),
}

impl Solver for Isosurface {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params();
        if p.logical("moving mesh") == Some(true) {
            return Err(unsupported("'moving mesh'"));
        }
        if ctx.comm.size() > 1 {
            if ctx.sim.node_gids().is_none() || ctx.sim.node_parts().is_none() {
                return Err(unsupported("a parallel run without the partitions' node numbering"));
            }
            if ctx.sim.halo_elements().is_some() {
                return Err(unsupported("halo elements in a parallel run"));
            }
        }
        // `GetLogical(..., 'Create Isosurface')` per element: only a plain
        // logical is read here.
        let model = &ctx.sim.model;
        if model.boundary_conditions.iter().chain(&model.body_forces).any(|s| s.get("create isosurface").is_some() && s.logical("create isosurface").is_none()) {
            return Err(unsupported("'Create Isosurface' other than a constant logical"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Determining the isosurface", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let p = ctx.params().clone();
        let owner = format!("solver {}", ctx.solver_id());
        let fixed = p.logical("isosurface fixed") == Some(true);
        let mut created = None;
        let sizes = match (fixed, self.saved) {
            (true, Some(s)) => {
                ctx.info(CALLER, "Remapping the fields", 4);
                // ReMap: the fields again on the nodes as they are.
                if let Some((iso, name, names)) = &self.mesh {
                    let fields = interpolate(ctx, iso, names);
                    let eq = p.string("equation").unwrap_or("").trim().to_string();
                    if let Some(m) = ctx.sim.extra_meshes.iter_mut().find(|m| m.suffix == owner && m.name.as_deref() == Some(name)) {
                        m.fields = names.iter().zip(fields).map(|(n, v)| (n.to_lowercase(), v, eq.clone())).collect();
                    }
                }
                s
            }
            _ => match build(ctx, &p)? {
                Built::Made(mut s, iso) => {
                    let gids = if ctx.comm.size() > 1 { Some(parallel_info(ctx, &iso, &mut s)?) } else { None };
                    self.saved = Some(s);
                    let (name, names) = self.publish(ctx, &p, &owner, &iso)?;
                    self.mesh = Some(((*iso).clone(), name, names));
                    created = Some((iso, gids));
                    s
                }
                Built::Released => {
                    // ReleaseIsoMesh.
                    ctx.sim.extra_meshes.retain(|m| m.suffix != owner || m.name.is_none());
                    self.saved = None;
                    self.mesh = None;
                    [0; 6]
                }
                Built::Kept => [0; 6],
            },
        };
        // `ParSizes`: the sizes summed over the partitions (collective).
        let sizes = reduce_sizes(ctx, sizes);
        if let Some((iso, gids)) = &created {
            let msg = [
                ("Initial mesh has ", " nodes"),
                ("Initial mesh has ", " elements"),
                ("Temporal mesh has ", " elements"),
                ("Temporal mesh has ", " edges"),
                ("Isosurface mesh has ", " nodes"),
                ("Isosurface mesh has ", " elements"),
            ];
            ctx.info("IsoSurfaceSolver", "Information on isosurface mesh sizes", 4);
            for (k, (a, b)) in msg.iter().enumerate() {
                ctx.info("IsoSurfaceSolver", &format!("{a}{}{b}", sizes[k]), 4);
            }
            if p.logical("save gmsh geo file") == Some(true) {
                if iso.dim == 3 {
                    return Err(unsupported("'Save Gmsh Geo File' of an isosurface (3D)"));
                }
                match gids {
                    Some(g) => {
                        if let Some(all) = gather_geo_lines(ctx, iso, g)? {
                            save_gmsh_geo(ctx, &p, &all)?;
                        }
                    }
                    None => save_gmsh_geo(ctx, &p, iso)?,
                }
            }
            if p.logical("save stl file") == Some(true) {
                save_stl(ctx, &p, iso)?;
            }
        }
        // `Solver % Variable % Values = SUM(ParSizes)`, its norm too.
        let total: i64 = sizes.iter().sum();
        let id = ctx.solver_id();
        let ix = ctx.sim.slots.iter().position(|s| s.id == id).expect("running solver has a slot");
        if let Some(vid) = ctx.sim.slots[ix].variable {
            let v = ctx.sim.vars.by_id_mut(vid);
            if v.values.len() == 1 {
                v.values[0] = total as f64;
                v.conv.norm = total as f64;
            }
        }
        Ok(())
    }
}

impl Isosurface {
    /// The isosurface mesh's name (`Mesh Name`, else `isoline` / `isosurf`,
    /// numbered with `Mesh Numbering`), its directory (`MakeDirectory`) and
    /// the mesh in the list the outputs save (`Model % Meshes`, after the
    /// previous one is released), with the interpolants as its fields
    /// (CreateNodes, Isosurface.F90:1083-1320) when `Isomesh Output Active`.
    /// Returns the name and the interpolants.
    fn publish(&mut self, ctx: &mut SolverCtx<'_>, p: &ParamMap, owner: &str, iso: &IsoLines) -> Result<(String, Vec<String>), SolverError> {
        let mut name = match p.string("mesh name") {
            Some(n) => n.trim().to_string(),
            None if iso.dim == 2 => "isoline".to_string(),
            None => "isosurf".to_string(),
        };
        if p.logical("mesh numbering") == Some(true) {
            self.calls += 1;
            name = format!("{name}{}", self.calls);
        }
        std::fs::create_dir_all(&name).map_err(|e| SolverError::fatal(CALLER, format!("{name}: {e}")))?;
        let names = interpolants(ctx, p)?;
        ctx.sim.extra_meshes.retain(|m| m.suffix != owner || m.name.is_none());
        if p.logical("isomesh output active").unwrap_or(true) {
            let eq = p.string("equation").unwrap_or("").trim().to_string();
            let fields = interpolate(ctx, iso, &names);
            let elements: Vec<Vec<u32>> = if iso.dim == 3 {
                iso.tris.iter().map(|t| t.iter().map(|&k| k as u32 - 1).collect()).collect()
            } else {
                iso.lines.iter().map(|t| t.iter().map(|&k| k as u32 - 1).collect()).collect()
            };
            ctx.sim.extra_meshes.push(elmer_solver::cutfem::ExtraMesh {
                suffix: owner.to_string(),
                name: Some(name.clone()),
                n_nodes: iso.nodes.len(),
                fields: names.iter().zip(fields).map(|(n, v)| (n.to_lowercase(), v, eq.clone())).collect(),
                geometry: Some(elmer_solver::cutfem::ExtraGeometry {
                    dim: iso.dim,
                    coords: iso.nodes.clone(),
                    etype: if iso.dim == 3 { 303 } else { 202 },
                    elements,
                    body: iso.elem_level.iter().map(|&l| l as i32).collect(),
                }),
            });
        }
        Ok((name, names))
    }
}

/// `GetInterpolants`: `Isosurface Interpolant i`, else `Variable i`, up to
/// the first missing name or variable. Refused: a variable other than a
/// nodal scalar.
fn interpolants(ctx: &SolverCtx<'_>, p: &ParamMap) -> Result<Vec<String>, SolverError> {
    let mut names = Vec::new();
    for i in 1..=MAX_INTERPOLANTS {
        let Some(n) = p.string(&format!("isosurface interpolant {i}")).or_else(|| p.string(&format!("variable {i}"))) else { break };
        let Some(v) = ctx.variable(n.trim()) else { break };
        if v.dofs != 1 || v.kind != FieldKind::Nodal {
            return Err(unsupported(&format!("interpolant {} other than a nodal scalar", n.trim())));
        }
        names.push(n.trim().to_string());
    }
    if names.len() == MAX_INTERPOLANTS {
        ctx.log.warn(CALLER, &format!("Only the first {MAX_INTERPOLANTS} interpolants are honoured!"));
    }
    Ok(names)
}

/// The interpolants on the isosurface nodes (CreateNodes, `ReMap`):
/// `(1-t) x1 + t x2` of the values at the parent nodes, zero where either
/// has none. An empty mesh's dummy variables have the one zero
/// (Isosurface.F90:1130-1139).
fn interpolate(ctx: &SolverCtx<'_>, iso: &IsoLines, names: &[String]) -> Vec<Vec<f64>> {
    names
        .iter()
        .map(|n| {
            let Some(v) = ctx.variable(n) else { return vec![0.0; iso.nodes.len().max(1)] };
            if iso.nodes.is_empty() {
                return vec![0.0];
            }
            let slot = |k: u32| match v.perm {
                Some(p) => (p[k as usize] != NO_DOF).then_some(p[k as usize] as usize),
                None => Some(k as usize),
            };
            let mut out = vec![0.0; iso.nodes.len()];
            for (j, o) in out.iter_mut().enumerate() {
                let (n1, n2) = iso.parents[j];
                let t = iso.t[j];
                if let (Some(m1), Some(m2)) = (slot(n1), slot(n2)) {
                    *o = (1.0 - t) * v.values[m1] + t * v.values[m2];
                }
            }
            out
        })
        .collect()
}

/// The level function at a node slot: the variable's value, or the norm of
/// its first `MeshDim` components.
struct Level<'a> {
    values: &'a [f64],
    perm: Option<&'a [u32]>,
    dofs: usize,
    comps: usize,
}

impl Level<'_> {
    /// `LevelPerm(node)` (1-based in Elmer, 0 for none): the slot, if any.
    fn slot(&self, node: u32) -> Option<usize> {
        match self.perm {
            Some(p) => {
                let s = p[node as usize];
                (s != NO_DOF).then_some(s as usize)
            }
            None => Some(node as usize),
        }
    }
    fn value(&self, slot: usize) -> f64 {
        if self.dofs == 1 {
            self.values[slot]
        } else {
            let mut s = 0.0;
            for l in 0..self.comps {
                let v = self.values[self.dofs * slot + l];
                s += v * v;
            }
            s.sqrt()
        }
    }
}

/// The isosurface construction (IsosurfaceSolver, Isosurface.F90:146-540).
fn build(ctx: &mut SolverCtx<'_>, p: &ParamMap) -> Result<Built, SolverError> {
    let mesh = ctx.mesh;
    let name = p.string("isosurface variable").unwrap_or("").to_string();
    let coords: Vec<f64>;
    let field = ctx.variable(&name);
    let level = match field {
        Some(f) => Level { values: f.values, perm: f.perm, dofs: f.dofs, comps: mesh.dim().min(f.dofs) },
        None => {
            // `Coordinate n`: the mesh coordinates, no permutation.
            let lower = name.trim().to_ascii_lowercase();
            let Some(c) = lower.strip_prefix("coordinate ").and_then(|s| s.trim().parse::<usize>().ok()).filter(|c| (1..=3).contains(c)) else {
                ctx.log.warn("Isosurface", &format!("Missing isosurface variable: {name}"));
                return Ok(Built::Kept);
            };
            coords = (0..mesh.n_nodes()).map(|i| mesh.coord(i as u32)[c - 1]).collect();
            Level { values: &coords, perm: None, dofs: 1, comps: 1 }
        }
    };
    let levels: Vec<f64> = match p.get("isosurface values") {
        Some(Value::Real { data, .. }) => data.clone(),
        Some(Value::Integer(v)) => v.iter().map(|&i| i as f64).collect(),
        _ => match ctx.creal(p, "isosurface value")? {
            Some(v) => vec![v],
            None => {
                ctx.log.warn(CALLER, "Could not determine Isosurface value");
                return Ok(Built::Kept);
            }
        },
    };

    // `Create Isosurface` in any BC: the boundary elements of those BCs;
    // else in any body force: the bulk elements of those bodies.
    let model = &ctx.sim.model;
    let n_bulk = mesh.n_bulk();
    let flag = |s: &ParamMap| s.logical("create isosurface") == Some(true);
    let bc_mask = model.boundary_conditions.iter().any(flag);
    let bf_mask = !bc_mask && model.body_forces.iter().any(flag);
    let range = if bc_mask { n_bulk..n_bulk + mesh.n_boundary() } else { 0..n_bulk };
    let in_mask = |e: usize| {
        let tag = mesh.element(ElemId(e as u32)).tag;
        if bc_mask {
            model.bc_of_tag(tag).is_some_and(|b| flag(&model.boundary_conditions[b - 1]))
        } else if bf_mask {
            model
                .body_of_tag(tag)
                .and_then(|b| model.bodies[b - 1].integer("body force"))
                .and_then(|k| model.body_forces.get((k as usize).wrapping_sub(1)))
                .is_some_and(flag)
        } else {
            true
        }
    };
    let elems: Vec<usize> = range.filter(|&e| in_mask(e)).collect();
    let mut dim = 0;
    for &e in &elems {
        let fam = mesh.element(ElemId(e as u32)).etype.family();
        if fam <= 2 {
            continue;
        } else if fam <= 4 {
            dim = dim.max(2);
        } else {
            dim = dim.max(3);
        }
    }
    // The leading dimension agrees in every partition (MPI_MAX).
    if ctx.comm.size() > 1 {
        let mut b = [dim as f64];
        ctx.comm.max_f64(&mut b);
        dim = b[0] as usize;
    }
    ctx.info(CALLER, &format!("Leading element dimension is {dim}"), 4);
    if dim != 2 && dim != 3 {
        ctx.log.warn("IsoSurfaceSolver", "Isosurface mesh can be created only for 2D or 3D");
        return Ok(Built::Released);
    }

    // The temporal simplex mesh of the crossed elements: each element split
    // by its family's map (TetraToTetraMap ... QuadToTriangleMap).
    let mut simplices: Vec<Vec<u32>> = Vec::new();
    for &e in &elems {
        let el = mesh.element(ElemId(e as u32));
        let n = el.etype.n_nodes();
        let nodes = &el.nodes[..n];
        let mut fun = Vec::with_capacity(n);
        let mut skip = false;
        for &nd in nodes {
            match level.slot(nd) {
                Some(s) => fun.push(level.value(s)),
                None => {
                    skip = true;
                    break;
                }
            }
        }
        if skip {
            continue;
        }
        let crossed = levels.iter().any(|&lv| {
            !(fun.iter().all(|f| f - lv < 0.0) || fun.iter().all(|f| f - lv > 0.0))
        });
        if !crossed {
            continue;
        }
        let map: &[&[usize]] = match (dim, el.etype.family()) {
            (2, 3) => &[&[0, 1, 2]],
            (2, 4) => &[&[0, 1, 2], &[0, 2, 3]],
            (3, 5) => &[&[0, 1, 2, 3]],
            (3, 6) => &[&[2, 4, 3, 0], &[2, 4, 1, 0]],
            (3, 7) => &[&[4, 3, 2, 0], &[4, 2, 1, 0], &[4, 5, 3, 2]],
            (3, 8) => &[&[0, 1, 3, 4], &[5, 6, 1, 4], &[2, 3, 1, 6], &[7, 6, 4, 3], &[1, 3, 4, 6]],
            (d, f) => return Err(unsupported(&format!("elements of family {f} in a {d}D isosurface mesh"))),
        };
        for m in map {
            simplices.push(m.iter().map(|&k| nodes[k]).collect());
        }
    }
    let n_new = simplices.len();
    if n_new == 0 {
        ctx.info(CALLER, "No potential elements found in this partition", 7);
    } else {
        ctx.info(CALLER, &format!("Found {n_new} potential elements"), 4);
    }

    // FindMeshEdges2D / FindMeshEdges3D: the edges of the simplices
    // (TriEdgeMap, TetraEdgeMap), numbered by first appearance, each with
    // the node order of the simplex that first has it.
    let edge_map: &[(usize, usize)] =
        if dim == 3 { &[(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)] } else { &[(0, 1), (1, 2), (2, 0)] };
    let mut edge_of: HashMap<(u32, u32), usize> = HashMap::new();
    let mut edges: Vec<(u32, u32)> = Vec::new();
    let mut simplex_edges: Vec<[usize; 6]> = Vec::with_capacity(n_new);
    for t in &simplices {
        let mut ix = [0usize; 6];
        for (k, &(i, j)) in edge_map.iter().enumerate() {
            let (a, b) = (t[i], t[j]);
            let key = (a.min(b), a.max(b));
            ix[k] = *edge_of.entry(key).or_insert_with(|| {
                edges.push((a, b));
                edges.len() - 1
            });
        }
        simplex_edges.push(ix);
    }
    let n_edges = edges.len();

    // CreateNodes: a node on each edge a level crosses; `eperm` marks them.
    let mut eperm = vec![0usize; n_edges];
    let mut n_iso_nodes = 0usize;
    let mut iso = IsoLines { dim, ..Default::default() };
    for (lev, &lv) in levels.iter().enumerate() {
        for (i, &(n1, n2)) in edges.iter().enumerate() {
            let (Some(m1), Some(m2)) = (level.slot(n1), level.slot(n2)) else { continue };
            let t1 = level.value(m1) - lv;
            let t2 = level.value(m2) - lv;
            if (t1 - t2).abs() < f64::MIN_POSITIVE {
                continue;
            }
            if t1 * t2 > 0.0 {
                continue;
            }
            n_iso_nodes += 1;
            eperm[i] = n_iso_nodes;
            // `t = ABS(t1/(t2-t1))`, the node at `(1-t) x1 + t x2`.
            let t = (t1 / (t2 - t1)).abs();
            let (x1, x2) = (mesh.coord(n1), mesh.coord(n2));
            iso.nodes.push(std::array::from_fn(|a| (1.0 - t) * x1[a] + t * x2[a]));
            // `IsoEdge`, `IsoLevel`, `InvPerm` and `Interpolant` of the node.
            iso.edge.push(i);
            iso.level.push(lev + 1);
            iso.parents.push((n1, n2));
            iso.t.push(t);
        }
    }

    // CreateSurfaces: CreateLineFromTriangle / CreateSurfaceFromTetra per
    // level, each element with its level as `BodyId`.
    let mut n_surf = 0usize;
    if n_iso_nodes > 0 {
        for (lev, &lv) in levels.iter().enumerate() {
            for (t, ix) in simplices.iter().zip(&simplex_edges) {
                let f: Vec<f64> = t.iter().map(|&k| level.slot(k).map_or(0.0, |s| level.value(s)) - lv).collect();
                let idx: [usize; 6] = std::array::from_fn(|k| eperm[ix[k]]);
                if dim == 2 {
                    let Some(line) = line_from_triangle(&f, &idx) else { continue };
                    if line.iter().all(|&j| j > 0) {
                        n_surf += 1;
                        iso.lines.push(line);
                        iso.elem_level.push(lev + 1);
                    }
                } else {
                    for mut tri in surface_from_tetra(&f, &idx) {
                        if tri.iter().all(|&j| j > 0) {
                            n_surf += 1;
                            orient_iso_triangle(mesh, t, &f, &iso.nodes, &mut tri);
                            iso.tris.push(tri);
                            iso.elem_level.push(lev + 1);
                        }
                    }
                }
            }
        }
    }
    iso.edges = edges;
    Ok(Built::Made(
        [
            mesh.n_nodes() as i64,
            n_bulk as i64,
            n_new as i64,
            n_edges as i64,
            n_iso_nodes as i64,
            n_surf as i64,
        ],
        Box::new(iso),
    ))
}

/// `CreateLineFromTriangle` (Isosurface.F90:1653): the segment of a
/// triangle with level values `f`, from the nodes on its edges `idx`.
fn line_from_triangle(f: &[f64], idx: &[usize; 6]) -> Option<[usize; 2]> {
    let (s1, s2, s3) = (f[0] > 0.0, f[1] > 0.0, f[2] > 0.0);
    let s = s1 as u8 + s2 as u8 + s3 as u8;
    if s == 0 || s == 3 {
        return None;
    }
    Some(if s == 1 {
        if s1 {
            [idx[0], idx[2]]
        } else if s2 {
            [idx[0], idx[1]]
        } else {
            [idx[1], idx[2]]
        }
    } else if !s1 {
        [idx[0], idx[2]]
    } else if !s2 {
        [idx[0], idx[1]]
    } else {
        [idx[1], idx[2]]
    })
}

/// `CreateSurfaceFromTetra` (Isosurface.F90:1571): the triangles of a
/// tetrahedron with level values `f`, from the nodes on its edges `idx`
/// (TetraEdgeMap order).
fn surface_from_tetra(f: &[f64], idx: &[usize; 6]) -> Vec<[usize; 3]> {
    let s: [bool; 4] = std::array::from_fn(|k| f[k] > 0.0);
    let n = s.iter().filter(|&&b| b).count();
    let i = |k: usize| idx[k - 1];
    match n {
        1 | 3 => {
            // The lone node: the one positive of one, negative of three.
            let lone = |k: usize| (n == 1 && s[k]) || (n == 3 && !s[k]);
            if lone(0) {
                vec![[i(1), i(3), i(4)]]
            } else if lone(1) {
                vec![[i(1), i(2), i(5)]]
            } else if lone(2) {
                vec![[i(2), i(3), i(6)]]
            } else if lone(3) {
                vec![[i(4), i(5), i(6)]]
            } else {
                Vec::new()
            }
        }
        2 => {
            if s[0] == s[1] {
                vec![[i(3), i(2), i(5)], [i(3), i(5), i(4)]]
            } else if s[0] == s[2] {
                vec![[i(1), i(2), i(6)], [i(1), i(6), i(4)]]
            } else if s[0] == s[3] {
                vec![[i(1), i(5), i(6)], [i(1), i(6), i(3)]]
            } else {
                Vec::new()
            }
        }
        _ => Vec::new(),
    }
}

/// `OrientIsoTriangle` (Isosurface.F90:1523): the triangle turned to
/// point up the gradient of the level function, from the side of the
/// tetrahedron `tet` where it is at most the level to where it is above.
fn orient_iso_triangle(mesh: &dyn MeshView, tet: &[u32], f: &[f64], nodes: &[[f64; 3]], tri: &mut [usize; 3]) {
    let p: [[f64; 3]; 3] = std::array::from_fn(|i| nodes[tri[i] - 1]);
    let u: [f64; 3] = std::array::from_fn(|a| p[1][a] - p[0][a]);
    let v: [f64; 3] = std::array::from_fn(|a| p[2][a] - p[0][a]);
    let nor = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let (mut xp, mut xm, mut np, mut nm) = ([0.0f64; 3], [0.0f64; 3], 0usize, 0usize);
    for (i, &ni) in tet.iter().enumerate() {
        let c = mesh.coord(ni);
        if f[i] > 0.0 {
            np += 1;
            for a in 0..3 {
                xp[a] += c[a];
            }
        } else {
            nm += 1;
            for a in 0..3 {
                xm[a] += c[a];
            }
        }
    }
    if np == 0 || nm == 0 {
        return;
    }
    let mut s = 0.0;
    for a in 0..3 {
        s += nor[a] * (xp[a] / np as f64 - xm[a] / nm as f64);
    }
    if s < 0.0 {
        tri.swap(1, 2);
    }
}

/// The isosurface mesh: its nodes and its line (2D) or triangle (3D)
/// elements (1-based nodes) with their levels (`BodyId`), and what a
/// partitioned run and the remapping need of the temporal mesh: its edges
/// (parent nodes), and the edge, 1-based level, parent nodes (`InvPerm`)
/// and position `t` along them (`Interpolant`) of each isosurface node.
#[derive(Clone, Default)]
struct IsoLines {
    dim: usize,
    nodes: Vec<[f64; 3]>,
    lines: Vec<[usize; 2]>,
    tris: Vec<[usize; 3]>,
    elem_level: Vec<usize>,
    edges: Vec<(u32, u32)>,
    edge: Vec<usize>,
    level: Vec<usize>,
    parents: Vec<(u32, u32)>,
    t: Vec<f64>,
}

/// The six sizes summed over the partitions (`MPI_ALLREDUCE`, `MPI_SUM`).
fn reduce_sizes(ctx: &SolverCtx<'_>, s: [i64; 6]) -> [i64; 6] {
    if ctx.comm.size() <= 1 {
        return s;
    }
    let mut b = s.map(|v| v as f64);
    ctx.comm.sum_f64(&mut b);
    b.map(|v| v as i64)
}

/// [`all_gather_f64`] as a solver error for a NaN.
fn gather(ctx: &SolverCtx<'_>, mine: &[f64]) -> Result<Vec<Vec<f64>>, SolverError> {
    all_gather_f64(ctx.comm, mine).ok_or_else(|| unsupported("a NaN sent between partitions"))
}

/// `IsoEdgeOwners`, `CountOwned` and `BuildIsoParallelInfo` (Isosurface.F90:
/// 621-959): every partition sends the edges it holds to the partitions
/// that hold both their nodes, named by the global numbers of the nodes; an
/// edge that another partition also holds is owned by the lowest of them.
/// `sizes` become the owned counts of the mesh nodes, edges and isoline
/// nodes. The isoline nodes are numbered from each partition's offset in
/// the running total of owned nodes, and the owners tell the sharers the
/// numbers of the others, named by the edge's node numbers and the level.
/// Returns the global numbers (1-based) of this partition's isoline nodes
/// and whether it owns each. Collective.
fn parallel_info(ctx: &mut SolverCtx<'_>, iso: &IsoLines, sizes: &mut [i64; 6]) -> Result<(Vec<u64>, Vec<bool>), SolverError> {
    let me = ctx.comm.rank();
    let (gids, parts) = match (ctx.sim.node_gids(), ctx.sim.node_parts()) {
        (Some(g), Some(p)) => (g.to_vec(), p.to_vec()),
        _ => return Err(unsupported("a parallel run without the partitions' node numbering")),
    };
    let key = |a: u32, b: u32| {
        let (g1, g2) = (gids[a as usize], gids[b as usize]);
        (g1.min(g2), g1.max(g2))
    };
    // IsoEdgeOwners: (partition, g1, g2) for every possible sharer.
    let n_edges = iso.edges.len();
    let mut send = Vec::new();
    let mut by_key: HashMap<(u64, u64), usize> = HashMap::with_capacity(n_edges);
    for (i, &(n1, n2)) in iso.edges.iter().enumerate() {
        let k = key(n1, n2);
        by_key.insert(k, i);
        let b = &parts[n2 as usize];
        for &a in parts[n1 as usize].iter().filter(|&&a| a != me) {
            if b.contains(&a) {
                send.extend([a as f64, k.0 as f64, k.1 as f64]);
            }
        }
    }
    let mut owner = vec![me; n_edges];
    let mut nbrs: Vec<Vec<usize>> = vec![vec![me]; n_edges];
    for (p, recv) in gather(ctx, &send)?.iter().enumerate() {
        for r in recv.as_chunks::<3>().0 {
            if r[0] as usize != me {
                continue;
            }
            if let Some(&i) = by_key.get(&(r[1] as u64, r[2] as u64)) {
                owner[i] = owner[i].min(p);
                nbrs[i].push(p);
            }
        }
    }
    for n in &mut nbrs {
        n.sort_unstable();
    }
    // CountOwned.
    sizes[0] = parts.iter().filter(|p| p.first() == Some(&me)).count() as i64;
    sizes[3] = owner.iter().filter(|&&o| o == me).count() as i64;
    let n_iso = iso.nodes.len();
    let own = |j: usize| owner[iso.edge[j]] == me;
    sizes[4] = (0..n_iso).filter(|&j| own(j)).count() as i64;
    // BuildIsoParallelInfo: MPI_SCAN of the owned counts.
    let n_own = sizes[4] as f64;
    let counts = gather(ctx, &[n_own])?;
    let offset: u64 = counts[..me].iter().map(|c| c[0] as u64).sum();
    let mut gid = vec![0u64; n_iso];
    let mut k = 0;
    for (j, g) in gid.iter_mut().enumerate() {
        if own(j) {
            k += 1;
            *g = offset + k;
        }
    }
    let mut send = Vec::new();
    for j in (0..n_iso).filter(|&j| own(j)) {
        let (a, b) = key(iso.parents[j].0, iso.parents[j].1);
        for &p in nbrs[iso.edge[j]].iter().filter(|&&p| p != me) {
            send.extend([p as f64, a as f64, b as f64, iso.level[j] as f64, gid[j] as f64]);
        }
    }
    for recv in gather(ctx, &send)? {
        for r in recv.as_chunks::<5>().0.iter().filter(|r| r[0] as usize == me) {
            let (a, b, lev, g) = (r[1] as u64, r[2] as u64, r[3] as usize, r[4] as u64);
            if let Some(j) = (0..n_iso).find(|&j| gid[j] == 0 && iso.level[j] == lev && key(iso.parents[j].0, iso.parents[j].1) == (a, b)) {
                gid[j] = g;
            }
        }
    }
    let unnumbered = gid.iter().filter(|&&g| g == 0).count();
    if unnumbered > 0 {
        ctx.log.warn(CALLER, &format!("Left {unnumbered} isosurface nodes unnumbered!"));
    }
    let mut b = [gid.iter().copied().max().unwrap_or(0) as f64];
    ctx.comm.max_f64(&mut b);
    ctx.info(CALLER, &format!("Isosurface mesh global nodes: {}", b[0] as u64), 7);
    Ok((gid, (0..n_iso).map(own).collect()))
}

/// `GatherGeoLines` (Isosurface.F90:1718): the isoline nodes a partition
/// owns, by their global numbers, and its line elements gathered on
/// partition 0, whose mesh has the nodes in global order. `None` on the
/// other partitions. Collective.
fn gather_geo_lines(ctx: &mut SolverCtx<'_>, iso: &IsoLines, (gid, owned): &(Vec<u64>, Vec<bool>)) -> Result<Option<IsoLines>, SolverError> {
    let me = ctx.comm.rank();
    let mut nodes = Vec::new();
    let mut xyz = Vec::new();
    // The owned nodes: the first of their sharers, the edge's owner.
    for (j, c) in iso.nodes.iter().enumerate() {
        if owned[j] {
            nodes.push(gid[j] as f64);
            xyz.extend_from_slice(c);
        }
    }
    let all_gid = gather(ctx, &nodes)?;
    let all_xyz = gather(ctx, &xyz)?;
    // Every line element is this partition's own (no halo).
    let segs: Vec<f64> = iso.lines.iter().flat_map(|&[a, b]| [gid[a - 1] as f64, gid[b - 1] as f64]).collect();
    let all_segs = gather(ctx, &segs)?;
    if me != 0 {
        return Ok(None);
    }
    let ntot: usize = all_gid.iter().map(Vec::len).sum();
    let n_geo = all_gid.iter().flatten().fold(0u64, |m, &g| m.max(g as u64)) as usize;
    let mut out = IsoLines { nodes: vec![[0.0; 3]; n_geo], ..Default::default() };
    for (g, c) in all_gid.iter().zip(&all_xyz) {
        for (k, &gj) in g.iter().enumerate() {
            out.nodes[gj as usize - 1] = [c[3 * k], c[3 * k + 1], c[3 * k + 2]];
        }
    }
    out.lines = all_segs.iter().flat_map(|s| s.as_chunks::<2>().0.iter().map(|p| [p[0] as usize, p[1] as usize])).collect();
    if ntot != n_geo {
        ctx.log.warn("SaveGmshGeo2D", &format!("Gathered {ntot} nodes but the numbers run to {n_geo}!"));
    }
    Ok(Some(out))
}

/// gfortran's `ESw.d`.
fn es(x: f64, w: usize, d: usize) -> String {
    elmer_solver::fortran_fmt::es(x, w, d)
}

/// `SaveGmshGeo2D` (Isosurface.F90:1853): the closed isoline loops as Gmsh
/// splines, the longest loop first, each with its `Line Loop` and `Plane
/// Surface`. Nothing is written for an open curve.
fn save_gmsh_geo(ctx: &mut SolverCtx<'_>, p: &ParamMap, iso: &IsoLines) -> Result<(), SolverError> {
    let n = iso.nodes.len();
    if n == 0 {
        return Ok(());
    }
    let filename = p.string("geo filename").unwrap_or("mesh.geo").to_string();
    // Neighbours(:,1:2), 1-based, 0 for none.
    let mut nb = vec![[0usize; 2]; n + 1];
    for &[i1, i2] in &iso.lines {
        if i1 == 0 || i2 == 0 {
            ctx.log.warn("SaveGmshGeo2D", &format!("Invalid indexes: {i1} and {i2}"));
        }
        if nb[i1][0] == 0 { nb[i1][0] = i2 } else { nb[i1][1] = i2 }
        if nb[i2][0] == 0 { nb[i2][0] = i1 } else { nb[i2][1] = i1 }
    }
    if nb[1..].iter().any(|b| b[1] == 0) {
        ctx.log.warn("SaveGmshGeo2D", "This does not seem to be a closed loop!");
        return Ok(());
    }
    let span = |a: usize| {
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for c in &iso.nodes {
            lo = lo.min(c[a]);
            hi = hi.max(c[a]);
        }
        hi - lo
    };
    let (dx, dy, dz) = (span(0), span(1), span(2));
    let diam = dx.max(dy.max(dz));
    let mesh_param = ctx.creal(p, "mesh parameter")?.unwrap_or(diam / 50.0);
    let node_eps = ctx.creal(p, "mesh node epsilon")?.unwrap_or(1.0e-3 * diam);
    const MAX_LOOPS: usize = 20;
    let mut used = vec![false; n + 1];
    let mut order = vec![0usize; n + 1];
    let (mut offset, mut size) = (vec![0i64; MAX_LOOPS + 1], vec![0i64; MAX_LOOPS + 1]);
    let (mut j, mut used_nodes, mut no_loop, mut new_loop) = (1usize, 0usize, 1usize, true);
    let mut prev = [0.0f64; 3];
    for _ in 0..n {
        used[j] = true;
        let c = iso.nodes[j - 1];
        let mut save = true;
        if !new_loop {
            let mut dist = 0.0;
            for a in 0..3 {
                dist += (c[a] - prev[a]) * (c[a] - prev[a]);
            }
            if dist < node_eps * node_eps {
                save = false;
            }
        }
        if save {
            size[no_loop] += 1;
            used_nodes += 1;
            order[used_nodes] = j;
            prev = c;
        }
        new_loop = false;
        if !used[nb[j][0]] {
            j = nb[j][0];
        } else if !used[nb[j][1]] {
            j = nb[j][1];
        } else {
            match (1..=n).find(|&k| !used[k]) {
                Some(k) => {
                    j = k;
                    if no_loop == MAX_LOOPS {
                        ctx.log.warn(CALLER, &format!("The static max number of loops ({MAX_LOOPS}) is too small, ignoring the rest!"));
                        break;
                    }
                    no_loop += 1;
                    new_loop = true;
                    offset[no_loop] = used_nodes as i64;
                }
                None => break,
            }
        }
    }
    ctx.info(CALLER, if used_nodes == n { "All nodes used".to_string() } else { format!("{used_nodes} nodes used") }.as_str(), 4);
    ctx.info("IsoSurfaceSolver", &format!("Number of loops found: {no_loop}"), 4);
    let save_loops = p.integer("save number of loops").map_or(no_loop, |k| (k.max(0) as usize).min(no_loop));
    let largest = |size: &[i64]| {
        let (mut j, mut m) = (0usize, 0i64);
        for (k, &s) in size.iter().enumerate().take(no_loop + 1).skip(1) {
            if s > m {
                j = k;
                m = s;
            }
        }
        j
    };
    let mut out = String::new();
    let mut node_index = 0usize;
    for _ in 0..save_loops {
        let j = largest(&size);
        for i in 1..=size[j] as usize {
            node_index += 1;
            let k = order[offset[j] as usize + i];
            let c = iso.nodes[k - 1];
            out.push_str(&format!(
                "Point({node_index}) = {{{},{},{},{}}};\n",
                es(c[0], 12, 4),
                es(c[1], 12, 4),
                es(c[2], 12, 4),
                es(mesh_param, 12, 4)
            ));
        }
        size[j] = -size[j];
    }
    for s in size.iter_mut() {
        *s = s.abs();
    }
    node_index = 0;
    for l in 1..=save_loops {
        let j = largest(&size);
        out.push_str(&format!("Spline({l}) = {{"));
        for i in 1..=size[j] as usize {
            out.push_str(&format!("{}, ", node_index + i));
        }
        out.push_str(&format!("{}}};\n", node_index + 1));
        node_index += size[j] as usize;
        size[j] = -size[j];
    }
    for j in 1..=save_loops {
        let k = save_loops + 2 * (j - 1);
        out.push_str(&format!("Line Loop({}) = {{{j}}};\n", k + 1));
        out.push_str(&format!("Plane Surface({}) = {{{}}};\n", k + 2, k + 1));
    }
    if let Err(e) = std::fs::write(&filename, out) {
        ctx.log.warn("SaveGmshGeo2D", &format!("Could not open file: {filename}: {e}"));
        return Ok(());
    }
    ctx.info(CALLER, &format!("Wrote geo file: {filename}"), 6);
    Ok(())
}

/// `NormalVector( Element, Nodes )` of a linear triangle, at its centre:
/// the unit normal from the surface derivatives of the basis
/// (`dN/du = [-1,1,0]`, `dN/dv = [-1,0,1]`).
fn triangle_normal(x: &[[f64; 3]; 3]) -> [f64; 3] {
    const DL: [[f64; 2]; 3] = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    let dot = |k: usize, c: usize| {
        let mut s = 0.0;
        for i in 0..3 {
            s += DL[i][k] * x[i][c];
        }
        s
    };
    let (dxdu, dydu, dzdu) = (dot(0, 0), dot(0, 1), dot(0, 2));
    let (dxdv, dydv, dzdv) = (dot(1, 0), dot(1, 1), dot(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    [(dydu * dzdv - dydv * dzdu) * det, (dxdv * dzdu - dxdu * dzdv) * det, (dxdu * dydv - dxdv * dydu) * det]
}

/// `SaveSTLSurface(IsoMesh, Params, KeepOrientation = .TRUE.)`
/// (SaveUtils.F90:1439-1700), the whole-mesh form: a facet per triangle,
/// its vote the normal against the element centre (`MeshCenter` is zero
/// by then), the facets of all partitions gathered on partition 0 in
/// partition order, which winds each patch consistently without turning
/// it (`OrientFacets` with `KeepDir`) and writes `STL Filename` (default
/// `mesh.stl`). An isoline has no facets. `Reference Values` only add
/// `This Values` to the section, which nothing here reads. Collective.
fn save_stl(ctx: &mut SolverCtx<'_>, p: &ParamMap, iso: &IsoLines) -> Result<(), SolverError> {
    const STL: &str = "SaveSTLSurface";
    let filename = p.string("stl filename").unwrap_or("mesh.stl").trim().to_string();
    ctx.info(STL, &format!("Writing the surface mesh to STL file: {filename}"), 4);
    let mut mine: Vec<f64> = Vec::with_capacity(13 * iso.tris.len());
    for tri in &iso.tris {
        let x: [[f64; 3]; 3] = std::array::from_fn(|i| iso.nodes[tri[i] - 1]);
        let c: [f64; 3] = std::array::from_fn(|a| {
            let mut s = 0.0;
            for xi in &x {
                s += xi[a];
            }
            s / 3.0
        });
        let nrm = triangle_normal(&x);
        let mut vote = 0.0;
        for a in 0..3 {
            vote += nrm[a] * c[a];
        }
        mine.extend_from_slice(&nrm);
        for xi in &x {
            mine.extend_from_slice(xi);
        }
        mine.push(vote);
    }
    let mut elem_cnt = [iso.tris.len() as f64];
    let parallel = ctx.comm.size() > 1;
    let all = if parallel { gather(ctx, &mine)?.concat() } else { mine };
    if parallel {
        ctx.comm.sum_f64(&mut elem_cnt);
    }
    if ctx.comm.rank() != 0 {
        return Ok(());
    }
    let mut facets: Vec<Facet> = all.as_chunks::<13>().0.to_vec();
    let mut out = String::new();
    let mut rev = 0;
    if !facets.is_empty() {
        let o = orient_facets(&mut facets, true);
        rev = o.rev;
        ctx.info(STL, &format!("Surface body has {} connected patch(es)", o.comp), 8);
        if o.bad_in > 0 {
            ctx.info(STL, &format!("Aligned {} inconsistently wound edges", o.bad_in), 8);
        }
        if o.bad > 0 {
            ctx.log.warn(STL, &format!("Could not orient {} edges consistently, the surface may be non-orientable!", o.bad));
        }
        write_solid(&mut out, "body", &facets);
    }
    std::fs::write(&filename, out).map_err(|e| SolverError::fatal(STL, format!("Could not open file: {filename}: {e}")))?;
    ctx.info(STL, &format!("Number of triangular elements in STL file: {}", elem_cnt[0] as i64), 4);
    ctx.info(STL, &format!("Number of element with reversed normal: {rev}"), 4);
    ctx.info(STL, "Finished writing the STL file!", 4);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ElementRef, ElementType};

    /// The unit tetrahedron's nodes only.
    struct Nodes([[f64; 3]; 4]);

    impl MeshView for Nodes {
        fn dim(&self) -> usize {
            3
        }
        fn n_nodes(&self) -> usize {
            4
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            self.0[node as usize]
        }
        fn n_bulk(&self) -> usize {
            0
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, _e: ElemId) -> ElementRef<'_> {
            ElementRef { etype: ElementType(504), nodes: &[], tag: 1, parents: [None, None] }
        }
    }

    #[test]
    fn tetra_cuts_follow_the_sign_pattern() {
        let idx = [1, 2, 3, 4, 5, 6];
        // One node above: the triangle of its three edges (1,2), (3,1), (1,4).
        assert_eq!(surface_from_tetra(&[1.0, -1.0, -1.0, -1.0], &idx), vec![[1, 3, 4]]);
        // Three above: the lone one below, node 4, its edges (1,4), (2,4), (3,4).
        assert_eq!(surface_from_tetra(&[1.0, 1.0, 1.0, -1.0], &idx), vec![[4, 5, 6]]);
        // Two and two: a quadrilateral in two triangles.
        assert_eq!(surface_from_tetra(&[1.0, 1.0, -1.0, -1.0], &idx), vec![[3, 2, 5], [3, 5, 4]]);
        assert!(surface_from_tetra(&[1.0; 4], &idx).is_empty());
        assert!(surface_from_tetra(&[-1.0; 4], &idx).is_empty());
    }

    #[test]
    fn iso_triangle_points_up_the_gradient() {
        let mesh = Nodes([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        // The level function is above the level at node 1 only: the
        // triangle cutting the edges from it faces node 1, the origin.
        let nodes = [[0.5, 0.0, 0.0], [9.0, 9.0, 9.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]];
        let mut tri = [1, 3, 4];
        orient_iso_triangle(&mesh, &[0, 1, 2, 3], &[1.0, -1.0, -1.0, -1.0], &nodes, &mut tri);
        assert_eq!(tri, [1, 4, 3]);
        let x = [nodes[0], nodes[3], nodes[2]];
        let n = triangle_normal(&x);
        assert!(n.iter().all(|&c| c < 0.0));
        // Already that way round: left alone.
        orient_iso_triangle(&mesh, &[0, 1, 2, 3], &[1.0, -1.0, -1.0, -1.0], &nodes, &mut tri);
        assert_eq!(tri, [1, 4, 3]);
    }
}
