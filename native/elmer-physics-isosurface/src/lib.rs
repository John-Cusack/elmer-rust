//! `IsosurfaceSolver` (fem/src/modules/Isosurface.F90), serial runs: the
//! isolines (2D) or isosurfaces (3D) of a nodal field at the `Isosurface
//! Values`, built as Elmer builds them (the crossed elements split into a
//! temporal triangle or tetrahedron mesh, its edges, a node on every edge
//! the level crosses, a segment per crossed triangle or one or two
//! triangles per crossed tetrahedron, pointed up the gradient). `Create
//! Isosurface` in a Body Force (or a Boundary Condition, for the boundary
//! elements) limits the elements. The solver's global variable and norm
//! are the sum of the six sizes Elmer reports (mesh nodes and elements,
//! temporal elements and edges, isosurface nodes and elements).
//!
//! `Save Gmsh Geo File` writes the isolines as Gmsh splines
//! (`SaveGmshGeo2D`), `Save STL File` the isosurface triangles as ASCII STL
//! (`SaveSTLSurface` with `KeepOrientation`). The other uses of the
//! isosurface mesh are not produced here and are refused: `Isosurface
//! Interpolant` fields on an isomesh that a `ResultOutputSolver` writes,
//! `Moving Mesh`, parallel runs.

pub mod stl;

use std::collections::HashMap;

use elmer_core::{ElemId, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

pub const PROCEDURE: (&str, &str) = ("Isosurface", "IsosurfaceSolver");
const CALLER: &str = "IsosurfaceSolver";
/// `MaxInterpolants` (Isosurface.F90).
const MAX_INTERPOLANTS: usize = 32;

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
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("IsosurfaceSolver: {what}"))
}

impl Solver for Isosurface {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params();
        if p.logical("moving mesh") == Some(true) {
            return Err(unsupported("'moving mesh'"));
        }
        if ctx.comm.size() > 1 {
            return Err(unsupported("parallel runs"));
        }
        let output_active = p.logical("isomesh output active").unwrap_or(true);
        let interpolants = p.0.keys().any(|k| k.starts_with("isosurface interpolant"));
        let result_output = ctx.sim.model.solvers.iter().any(|s| {
            elmer_solver::solver::procedure_of(s).is_some_and(|(_, e)| e.eq_ignore_ascii_case("resultoutputsolver"))
        });
        // An `Exec Solver = After All` isosurface comes after the last
        // output of the time loop: no ResultOutputSolver sees its mesh.
        let after_all = p.string("exec solver").is_some_and(|e| e.trim().eq_ignore_ascii_case("after all"));
        if output_active && result_output && !after_all {
            return Err(unsupported("an isoline mesh for ResultOutputSolver"));
        }
        let _ = interpolants; // interpolated onto the isomesh only, which nothing writes here
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Determining the isosurface", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let p = ctx.params().clone();
        let fixed = p.logical("isosurface fixed") == Some(true);
        let sizes = match (fixed, self.saved) {
            (true, Some(s)) => {
                ctx.info(CALLER, "Remapping the fields", 4);
                report_sizes(ctx, &s);
                Some(s)
            }
            _ => match build(ctx, &p)? {
                Some((s, iso)) => {
                    self.saved = Some(s);
                    report_sizes(ctx, &s);
                    if p.logical("save gmsh geo file") == Some(true) {
                        save_gmsh_geo(ctx, &p, &iso)?;
                    }
                    if p.logical("save stl file") == Some(true) {
                        save_stl(ctx, &p, &iso)?;
                    }
                    Some(s)
                }
                None => {
                    if self.saved.is_some() {
                        report_sizes(ctx, &[0; 6]);
                    }
                    None
                }
            },
        };
        let sizes = sizes.unwrap_or([0; 6]);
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

/// "Information on isosurface mesh sizes" (Isosurface.F90:566-581).
fn report_sizes(ctx: &SolverCtx<'_>, sizes: &[i64; 6]) {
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

/// The isoline construction; `None` where Elmer jumps to `100` before
/// creating the mesh (missing variable or levels, no 2D elements).
fn build(ctx: &mut SolverCtx<'_>, p: &ParamMap) -> Result<Option<([i64; 6], IsoLines)>, SolverError> {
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
                return Ok(None);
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
                return Ok(None);
            }
        },
    };

    let n_bulk = mesh.n_bulk();
    let model = &ctx.sim.model;
    // Isosurface.F90:241-249: `Create Isosurface` in a BC limits the
    // isosurface to those boundary elements, in a Body Force to those bulk
    // elements.
    let bc_mask = model.boundary_conditions.iter().any(|b| b.logical("create isosurface") == Some(true));
    let iso_mask = bc_mask || model.body_forces.iter().any(|b| b.logical("create isosurface") == Some(true));
    let range = if bc_mask { n_bulk..n_bulk + mesh.n_boundary() } else { 0..n_bulk };
    let masked_in = |e: ElemId| -> bool {
        if !iso_mask {
            return true;
        }
        let sec = if (e.0 as usize) < n_bulk {
            model
                .body_of_tag(mesh.element(e).tag)
                .and_then(|b| model.bodies.get(b - 1))
                .and_then(|b| b.integer("body force"))
                .filter(|&f| f >= 1)
                .and_then(|f| model.body_forces.get(f as usize - 1))
        } else {
            ctx.bc_params(e)
        };
        sec.and_then(|s| s.logical("create isosurface")) == Some(true)
    };
    let mut dim = 0;
    for e in range.clone() {
        let e = ElemId(e as u32);
        if !masked_in(e) {
            continue;
        }
        let fam = mesh.element(e).etype.family();
        if fam <= 2 {
            continue;
        } else if fam <= 4 {
            dim = dim.max(2);
        } else {
            dim = dim.max(3);
        }
    }
    ctx.info(CALLER, &format!("Leading element dimension is {dim}"), 4);
    if dim != 2 && dim != 3 {
        ctx.log.warn("IsoSurfaceSolver", "Isosurface mesh can be created only for 2D or 3D");
        return Ok(None);
    }
    // NewElemNodes: triangles in 2D, tetrahedra in 3D.
    let ns = dim + 1;

    // The temporal simplex mesh of the crossed elements
    // (Isosurface.F90:216-232, 316-407).
    ctx.info("IsoSurfaceSolver", "Creating a temporal mesh", 4);
    let mut simp: Vec<[u32; 4]> = Vec::new();
    for e in range {
        let e = ElemId(e as u32);
        if !masked_in(e) {
            continue;
        }
        let el = mesh.element(e);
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
        let fam = el.etype.family();
        let map: &[[usize; 4]] = match (dim, fam) {
            (2, 3) => &[[1, 2, 3, 0]],
            (2, 4) => &[[1, 2, 3, 0], [1, 3, 4, 0]],
            (3, 5) => &[[1, 2, 3, 4]],
            (3, 6) => &[[3, 5, 4, 1], [3, 5, 2, 1]],
            (3, 7) => &[[5, 4, 3, 1], [5, 3, 2, 1], [5, 6, 4, 3]],
            (3, 8) => &[[1, 2, 4, 5], [6, 7, 2, 5], [3, 4, 2, 7], [8, 7, 5, 4], [2, 4, 5, 7]],
            (d, f) => return Err(unsupported(&format!("elements of family {f} in a {d}D isosurface"))),
        };
        for m in map {
            let mut t = [0u32; 4];
            for l in 0..ns {
                t[l] = nodes[m[l] - 1];
            }
            simp.push(t);
        }
    }
    let n_new = simp.len();
    if n_new == 0 {
        ctx.info(CALLER, "No potential elements found in this partition", 7);
    } else {
        ctx.info(CALLER, &format!("Found {n_new} potential elements"), 4);
    }

    // FindMeshEdges2D / FindMeshEdges3D: the simplices' local edges,
    // numbered by first appearance, each with the node order of the first
    // simplex that has it.
    let local: &[(usize, usize)] = if dim == 2 {
        &[(0, 1), (1, 2), (2, 0)]
    } else {
        &[(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    };
    let mut edge_of: HashMap<(u32, u32), usize> = HashMap::new();
    let mut edges: Vec<(u32, u32)> = Vec::new();
    let mut simp_edges: Vec<[usize; 6]> = Vec::with_capacity(n_new);
    for t in &simp {
        let mut ix = [0usize; 6];
        for (k, &(i, j)) in local.iter().enumerate() {
            let (a, b) = (t[i], t[j]);
            let key = (a.min(b), a.max(b));
            ix[k] = *edge_of.entry(key).or_insert_with(|| {
                edges.push((a, b));
                edges.len() - 1
            });
        }
        simp_edges.push(ix);
    }
    let n_edges = edges.len();

    ctx.info(CALLER, "Creating a new mesh for isosurface", 4);
    // CreateNodes: a node on each edge a level crosses; `eperm` marks them.
    let mut eperm = vec![0usize; n_edges];
    let mut n_iso_nodes = 0usize;
    let mut iso = IsoLines::default();
    for &lv in &levels {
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
        }
    }
    if n_edges > 0 {
        ctx.info(CALLER, &format!("Creating {n_iso_nodes} nodes for isosurface"), 4);
        // GetInterpolants (Isosurface.F90:999-1021): `Isosurface
        // Interpolant i`, else `Variable i`, while the field exists. Their
        // values on the isosurface mesh are not kept (nothing here reads
        // that mesh).
        for i in 1..=MAX_INTERPOLANTS {
            let Some(name) = p
                .string(&format!("isosurface interpolant {i}"))
                .or_else(|| p.string(&format!("variable {i}")))
            else {
                break;
            };
            if ctx.variable(name).is_none() {
                break;
            }
            ctx.info("IsoSurfaceSolver", &format!("Creating variable {}", name.trim()), 4);
            if i == MAX_INTERPOLANTS {
                ctx.log.warn(CALLER, &format!("Only the first {MAX_INTERPOLANTS} interpolants are honoured!"));
            }
        }
    }

    // CreateSurfaces: CreateLineFromTriangle or CreateSurfaceFromTetra
    // per level.
    let mut n_surf = 0usize;
    if n_iso_nodes > 0 {
        for &lv in &levels {
            for (t, ix) in simp.iter().zip(&simp_edges) {
                let mut f = [0.0; 4];
                for k in 0..ns {
                    f[k] = level.slot(t[k]).map_or(0.0, |s| level.value(s)) - lv;
                }
                if dim == 2 {
                    let idx = [eperm[ix[0]], eperm[ix[1]], eperm[ix[2]]];
                    if let Some(line) = line_from_triangle(&f, &idx) {
                        if line.iter().all(|&j| j > 0) {
                            n_surf += 1;
                            iso.lines.push(line);
                        }
                    }
                } else {
                    let idx: [usize; 6] = std::array::from_fn(|k| eperm[ix[k]]);
                    for mut tri in surface_from_tetra(&f, &idx) {
                        if tri.iter().all(|&j| j > 0) {
                            n_surf += 1;
                            orient_iso_triangle(mesh, t, &f, &iso.nodes, &mut tri);
                            iso.tris.push(tri);
                        }
                    }
                }
            }
        }
    }
    Ok(Some((
        [
            mesh.n_nodes() as i64,
            n_bulk as i64,
            n_new as i64,
            n_edges as i64,
            n_iso_nodes as i64,
            n_surf as i64,
        ],
        iso,
    )))
}

/// `CreateLineFromTriangle(Triangle, F, Line)` (Isosurface.F90:1653).
fn line_from_triangle(f: &[f64; 4], idx: &[usize; 3]) -> Option<[usize; 2]> {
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

/// `CreateSurfaceFromTetra(Tetra, F, Surf)` (Isosurface.F90:1571-1647):
/// `idx` the isosurface nodes on the tetrahedron's six edges.
fn surface_from_tetra(f: &[f64; 4], idx: &[usize; 6]) -> Vec<[usize; 3]> {
    let [s1, s2, s3, s4] = [f[0] > 0.0, f[1] > 0.0, f[2] > 0.0, f[3] > 0.0];
    let s = s1 as u8 + s2 as u8 + s3 as u8 + s4 as u8;
    let i = |k: usize| idx[k - 1];
    match s {
        0 | 4 => vec![],
        1 | 3 => {
            let lone = |b: bool| (s == 1 && b) || (s == 3 && !b);
            if lone(s1) {
                vec![[i(1), i(3), i(4)]]
            } else if lone(s2) {
                vec![[i(1), i(2), i(5)]]
            } else if lone(s3) {
                vec![[i(2), i(3), i(6)]]
            } else if lone(s4) {
                vec![[i(4), i(5), i(6)]]
            } else {
                vec![]
            }
        }
        _ => {
            if s1 == s2 {
                vec![[i(3), i(2), i(5)], [i(3), i(5), i(4)]]
            } else if s1 == s3 {
                vec![[i(1), i(2), i(6)], [i(1), i(6), i(4)]]
            } else if s1 == s4 {
                vec![[i(1), i(5), i(6)], [i(1), i(6), i(3)]]
            } else {
                vec![]
            }
        }
    }
}

/// `OrientIsoTriangle(Element, F, Tri)` (Isosurface.F90:1523-1565): the
/// triangle's normal turned towards the tetrahedron's nodes above the
/// level (the mean of those above minus the mean of those below).
fn orient_iso_triangle(mesh: &dyn MeshView, tet: &[u32; 4], f: &[f64; 4], nodes: &[[f64; 3]], tri: &mut [usize; 3]) {
    let p = |i: usize| nodes[tri[i] - 1];
    let (p1, p2, p3) = (p(0), p(1), p(2));
    let u: [f64; 3] = std::array::from_fn(|a| p2[a] - p1[a]);
    let v: [f64; 3] = std::array::from_fn(|a| p3[a] - p1[a]);
    let nor = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let (mut xp, mut xm) = ([0.0f64; 3], [0.0f64; 3]);
    let (mut np, mut nm) = (0usize, 0usize);
    for i in 0..4 {
        let c = mesh.coord(tet[i]);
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

/// `SaveSTLSurface( IsoMesh, Params, KeepOrientation = .TRUE. )`
/// (SaveUtils.F90:1439-2021) on the isosurface mesh: its triangles (an
/// isoline mesh has none) as one `solid body`, the vote of each the
/// normal's projection on the element centre (`MeshCenter` is zero by
/// then), the patches wound consistently but not turned.
fn save_stl(ctx: &mut SolverCtx<'_>, p: &ParamMap, iso: &IsoLines) -> Result<(), SolverError> {
    const STL: &str = "SaveSTLSurface";
    let filename = p.string("stl filename").unwrap_or("mesh.stl").to_string();
    ctx.info(STL, &format!("Writing the surface mesh to STL file: {}", filename.trim()), 4);
    let mut facets: Vec<stl::Facet> = Vec::with_capacity(iso.tris.len());
    for tri in &iso.tris {
        let xyz = tri.map(|k| iso.nodes[k - 1]);
        let mut c = [0.0f64; 3];
        for (a, ca) in c.iter_mut().enumerate() {
            let mut s = 0.0;
            for x in &xyz {
                s += x[a];
            }
            *ca = s / 3.0;
        }
        let nrm = stl::triangle_normal(&xyz);
        let mut fa: stl::Facet = [0.0; 13];
        fa[..3].copy_from_slice(&nrm);
        for (j, x) in xyz.iter().enumerate() {
            fa[3 * j + 3..3 * j + 6].copy_from_slice(x);
        }
        fa[12] = nrm[0] * c[0] + nrm[1] * c[1] + nrm[2] * c[2];
        facets.push(fa);
    }
    let mut out = String::new();
    let mut reversed = 0;
    if !facets.is_empty() {
        let o = stl::orient_facets(&mut facets, true);
        reversed = o.reversed;
        ctx.info(STL, &format!("Surface body has {} connected patch(es)", o.patches), 8);
        if o.bad_in > 0 {
            ctx.info(STL, &format!("Aligned {} inconsistently wound edges", o.bad_in), 8);
        }
        if o.bad > 0 {
            ctx.log.warn(STL, &format!("Could not orient {} edges consistently, the surface may be non-orientable!", o.bad));
        }
        stl::write_solid(&mut out, "body", &facets);
    }
    std::fs::write(filename.trim(), out).map_err(|e| SolverError::fatal(STL, format!("Could not open file: {}: {e}", filename.trim())))?;
    ctx.info(STL, &format!("Number of triangular elements in STL file: {}", iso.tris.len()), 4);
    ctx.info(STL, &format!("Number of element with reversed normal: {reversed}"), 4);
    ctx.info(STL, "Finished writing the STL file!", 4);
    Ok(())
}

/// The isosurface mesh: its nodes and its line (2D) or triangle (3D)
/// elements (1-based nodes).
#[derive(Default)]
struct IsoLines {
    nodes: Vec<[f64; 3]>,
    lines: Vec<[usize; 2]>,
    tris: Vec<[usize; 3]>,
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
