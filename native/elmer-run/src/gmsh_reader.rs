//! `GmshOutputReader` (fem/src/modules/GmshOutputReader.F90): reads a
//! Gmsh 2 ASCII file with `$NodeData` (e.g. another case's results),
//! optionally shifts its mesh along `Align Coordinate` so that it ends where
//! this mesh begins, and interpolates its fields onto the same-named
//! variables of this mesh (`InterpolateMeshToMeshQ`), on the nodes of the
//! BCs with `Mask Name` true when one is given.
//!
//! With `Filename Partitions = n` > 1 the pieces `<file>_<n>np<i>` are read,
//! starting from this rank's own (`MODULO(ReadPart-1 + MyPe, n)`), missing
//! ones skipped, and joined into one mesh with their nodes and elements
//! numbered on after the previous piece's; with `Use Bounding Box` a piece
//! whose nodes' box misses this mesh's (by `Bounding Box Tolerance`, the
//! passive coordinate ignored) is left out.
//!
//! Refused: masks on bodies or body forces, and multi-component fields.

use std::path::PathBuf;

use elmer_adaptive::mesh::{Elem, OwnedMesh};
use elmer_core::{ElemId, ElementType, FieldKind, ParamMap, Params, Value, NO_DOF};
use elmer_interp::{build_projector, FieldData, InterpOptions, Location, Locator};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

pub(crate) const PROCEDURE: (&str, &str) = ("GmshOutputReader", "GmshOutputReader");
const CALLER: &str = "GmshOutputReader";

pub(crate) fn is_section(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

/// `GmshOutputReader_init`: no matrix.
pub(crate) fn init_section(p: &mut ParamMap) {
    if p.get("no matrix").is_none() {
        p.insert("No Matrix", Value::Logical(true));
    }
}

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(GmshOutputReader { case_dir: PathBuf::new() })));
}

pub(crate) struct GmshOutputReader {
    pub case_dir: PathBuf,
}

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m)
}

/// `GmshToElmerType`.
const GMSH_TO_ELMER: [u16; 21] = [202, 303, 404, 504, 808, 706, 605, 203, 306, 409, 510, 827, 0, 0, 101, 408, 820, 715, 613, 0, 310];

struct GmshData {
    coords: Vec<[f64; 3]>,
    elems: Vec<(u16, Vec<u32>)>,
    n_bulk: usize,
    dim: usize,
    fields: Vec<(String, Vec<f64>)>,
}

/// One file as `ReadSingleGmshFile` reads it: the elements with their
/// dimension, and the `$NodeData` dimension (`MeshDim`, reset per file).
struct GmshFile {
    coords: Vec<[f64; 3]>,
    elems: Vec<(u16, Vec<u32>, usize)>,
    mesh_dim: usize,
    fields: Vec<(String, Vec<f64>)>,
}

/// The pieces joined as the second pass of `GmshOutputReader` fills
/// `FromMesh`: each piece's nodes and elements after the previous ones'
/// (`CumNodes`, `CumElems`), `NoBulkElems` the last element of the largest
/// dimension of all pieces, `MeshDim` the last piece's, and each field
/// zero on the pieces without it.
fn join(files: &[GmshFile]) -> GmshData {
    let max_dim = files.iter().flat_map(|f| f.elems.iter().map(|e| e.2)).max().unwrap_or(0);
    let mut d = GmshData { coords: Vec::new(), elems: Vec::new(), n_bulk: 0, dim: 0, fields: Vec::new() };
    let total: usize = files.iter().map(|f| f.coords.len()).sum();
    for f in files {
        let cum = d.coords.len();
        for (name, vals) in &f.fields {
            let k = match d.fields.iter().position(|(n, _)| n == name) {
                Some(k) => k,
                None => {
                    d.fields.push((name.clone(), vec![0.0; total]));
                    d.fields.len() - 1
                }
            };
            d.fields[k].1[cum..cum + vals.len()].copy_from_slice(vals);
        }
        for (t, nodes, ed) in &f.elems {
            d.elems.push((*t, nodes.iter().map(|&n| n + cum as u32).collect()));
            if *ed == max_dim {
                d.n_bulk = d.elems.len();
            }
        }
        d.coords.extend_from_slice(&f.coords);
    }
    d.dim = max_dim.max(files.last().map_or(0, |f| f.mesh_dim));
    d
}

/// The piece read at `ReadPart = read_part + 1` by rank `rank`:
/// `MODULO(ReadPart-1 + MyPe, n) + 1`.
fn piece(read_part: usize, rank: usize, n: usize) -> usize {
    (read_part + rank) % n + 1
}

/// `ActivePart`: the piece's box `[lo, hi]` within `tol` of this mesh's in
/// each of the first `dim` coordinates but the passive one (1-based).
fn boxes_meet(piece: &[[f64; 3]], mine: &([f64; 3], [f64; 3]), dim: usize, passive: i32, tol: f64) -> bool {
    let (lo, hi) = bounding_box(piece.iter());
    (0..3).all(|i| (i + 1) as i32 == passive || i + 1 > dim || !(lo[i] > mine.1[i] + tol || hi[i] < mine.0[i] - tol))
}

fn bounding_box<'a>(points: impl Iterator<Item = &'a [f64; 3]>) -> ([f64; 3], [f64; 3]) {
    let mut b = ([f64::MAX; 3], [-f64::MAX; 3]);
    for c in points {
        for i in 0..3 {
            b.0[i] = b.0[i].min(c[i]);
            b.1[i] = b.1[i].max(c[i]);
        }
    }
    b
}

fn nums<T: std::str::FromStr>(line: &str) -> Vec<T> {
    line.split_whitespace().filter_map(|t| t.parse().ok()).collect()
}

fn next<'a>(l: &mut std::str::Lines<'a>) -> Result<&'a str, SolverError> {
    l.next().ok_or_else(|| fatal("unexpected end of the Gmsh file"))
}

/// `ReadSingleGmshFile`.
fn read_gmsh(text: &str) -> Result<GmshFile, SolverError> {
    let mut lines = text.lines();
    let mut d = GmshFile { coords: Vec::new(), elems: Vec::new(), mesh_dim: 0, fields: Vec::new() };
    while let Some(line) = lines.next() {
        let s = line.trim_start();
        if s.starts_with("$Nodes") {
            let n: usize = nums(next(&mut lines)?).first().copied().ok_or_else(|| fatal("node count"))?;
            for i in 0..n {
                let v: Vec<f64> = nums(next(&mut lines)?);
                if v.len() < 4 || v[0] as usize != i + 1 {
                    return Err(SolverError::Unsupported(format!("{CALLER}: node permutations")));
                }
                d.coords.push([v[1], v[2], v[3]]);
            }
        } else if s.starts_with("$Elements") {
            let n: usize = nums(next(&mut lines)?).first().copied().ok_or_else(|| fatal("element count"))?;
            for i in 0..n {
                let v: Vec<i64> = nums(next(&mut lines)?);
                if v.len() < 5 || v[0] as usize != i + 1 {
                    return Err(SolverError::Unsupported(format!("{CALLER}: element permutations")));
                }
                let t = GMSH_TO_ELMER.get(v[1] as usize - 1).copied().unwrap_or(0);
                if t == 0 {
                    return Err(fatal(format!("unknown Gmsh element type {}", v[1])));
                }
                let nn = elmer_fe::element_type(t).map_err(|e| fatal(e.to_string()))?.n_nodes;
                // `READ(str,*) j,GmshType,j,j,j, NodeIndexes(1:n)`.
                let nodes: Vec<u32> = v[5..5 + nn].iter().map(|&k| k as u32 - 1).collect();
                let ed = if t > 500 { 3 } else if t > 300 { 2 } else if t > 200 { 1 } else { 0 };
                d.elems.push((t, nodes, ed));
            }
        } else if s.starts_with("$NodeData") {
            next(&mut lines)?;
            let name = next(&mut lines)?.trim().trim_matches('"').to_string();
            next(&mut lines)?;
            next(&mut lines)?;
            d.mesh_dim = nums(next(&mut lines)?).first().copied().unwrap_or(0);
            next(&mut lines)?;
            let dofs: usize = nums(next(&mut lines)?).first().copied().unwrap_or(1);
            let n: usize = nums(next(&mut lines)?).first().copied().unwrap_or(0);
            if dofs != 1 {
                return Err(SolverError::Unsupported(format!("{CALLER}: multi-component field {name}")));
            }
            let mut vals = vec![0.0f64; d.coords.len()];
            for i in 0..n {
                let v: Vec<f64> = nums(next(&mut lines)?);
                if i < vals.len() {
                    vals[i] = v.get(1).copied().unwrap_or(0.0);
                }
            }
            d.fields.push((elmer_core::normalize_key(&name), vals));
        }
    }
    Ok(d)
}

impl Solver for GmshOutputReader {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        let parts = p.integer("filename partitions").unwrap_or(1).max(1) as usize;
        let mut base = p.string("filename").ok_or_else(|| fatal("Filename not given"))?.to_string();
        if !base.contains('.') {
            base.push_str(".msh");
        }
        // `SolverOutputDirectory(..., UseMeshDir = .TRUE.)`.
        let dir = match p.string("output directory") {
            Some(d) => self.case_dir.join(d),
            None => self.case_dir.join(ctx.sim.model.header.string("mesh name").unwrap_or(".")),
        };
        let path = dir.join(&base);

        // `Mask Name`: the nodes of the boundary elements whose BC has it true.
        let n_nodes = ctx.mesh.n_nodes();
        let mask = match p.string("mask name") {
            Some(m) => {
                let model = &ctx.sim.model;
                if model.bodies.iter().chain(&model.body_forces).any(|s| s.get(m).is_some()) {
                    return Err(SolverError::Unsupported(format!("{CALLER}: Mask Name on bodies")));
                }
                let mut perm = vec![NO_DOF; n_nodes];
                let mut k = 0;
                let nb = ctx.mesh.n_bulk();
                for e in nb..nb + ctx.mesh.n_boundary() {
                    let e = ElemId(e as u32);
                    if ctx.bc_params(e).is_some_and(|bc| bc.logical(m) == Some(true)) {
                        for &n in ctx.mesh.element(e).nodes {
                            if perm[n as usize] == NO_DOF {
                                perm[n as usize] = k;
                                k += 1;
                            }
                        }
                    }
                }
                if k == 0 {
                    return Ok(());
                }
                Some(perm)
            }
            None => None,
        };

        let mut g = if parts == 1 {
            let text = std::fs::read_to_string(&path).map_err(|e| fatal(format!("Could not open file: {}: {e}", path.display())))?;
            join(&[read_gmsh(&text)?])
        } else {
            // `Use Bounding Box`: this mesh's box, over the masked nodes.
            let mine = (p.logical("use bounding box") == Some(true)).then(|| {
                let coords: Vec<[f64; 3]> = (0..n_nodes as u32)
                    .filter(|&n| mask.as_ref().is_none_or(|m| m[n as usize] != NO_DOF))
                    .map(|n| ctx.mesh.coord(n))
                    .collect();
                bounding_box(coords.iter())
            });
            let tol = p.real("bounding box tolerance").unwrap_or(1.0e-6);
            let passive = p
                .integer("interpolation passive coordinate")
                .unwrap_or_else(|| p.integer("align coordinate").unwrap_or(0).abs());
            let dim = crate::compose::coordinate_system(&ctx.sim.model, ctx.mesh)?.dim;
            let rank = ctx.comm.rank();
            let mut files = Vec::new();
            for read_part in 0..parts {
                let file = format!("{}_{parts}np{}", path.display(), piece(read_part, rank, parts));
                let Ok(text) = std::fs::read_to_string(&file) else {
                    ctx.info(CALLER, &format!("Could not open file: {file}"), 4);
                    continue;
                };
                let f = read_gmsh(&text)?;
                if mine.as_ref().is_some_and(|b| !boxes_meet(&f.coords, b, dim, passive, tol)) {
                    continue;
                }
                files.push(f);
            }
            join(&files)
        };

        // `Align Coordinate`: the read mesh ends where this one begins.
        let align = p.integer("align coordinate").unwrap_or(0);
        if align != 0 {
            let k = align.unsigned_abs() as usize - 1;
            if k > 2 {
                return Err(fatal(format!("Invalid value for \"Align Coordinate\": {align}")));
            }
            let from: Vec<f64> = g.coords.iter().map(|c| c[k]).collect();
            let to: Vec<f64> = (0..n_nodes as u32).map(|n| ctx.mesh.coord(n)[k]).collect();
            let min = |v: &[f64]| v.iter().copied().fold(f64::MAX, f64::min);
            let max = |v: &[f64]| v.iter().copied().fold(f64::MIN, f64::max);
            let dx = if align > 0 { min(&to) - max(&from) } else { min(&from) - max(&to) };
            for c in &mut g.coords {
                c[k] += dx;
            }
        }

        let from = OwnedMesh {
            dim: g.dim,
            coords: g.coords.clone(),
            elems: g
                .elems
                .iter()
                .map(|(t, nodes)| Elem { etype: ElementType(*t), nodes: nodes.clone(), tag: 1, parents: [None, None] })
                .collect(),
            n_bulk: g.n_bulk,
        };
        let opts = InterpOptions::from_params(&ctx.sim.model.simulation, Some(&p));
        let loc = Locator::new(&from, opts).map_err(|e| fatal(e.to_string()))?;
        let fe = ctx
            .sim
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        let extras = elmer_interp::Extras { body_mask: None, new_mask_perm: mask.as_deref(), old_dg: None, new_dg: None };
        let projector = build_projector(&loc, ctx.mesh, fe.basis.as_ref(), &extras, ctx.log).map_err(|e| fatal(e.to_string()))?;
        // The reader's `Perm(i) = i`, given explicitly so the projector
        // writes through the target variable's own permutation.
        let ident: Vec<u32> = (0..g.coords.len() as u32).collect();
        for (name, vals) in &g.fields {
            let Some(id) = ctx.sim.vars.id(name) else { continue };
            let v = ctx.sim.vars.by_id_mut(id);
            if v.kind != FieldKind::Nodal || v.dofs != 1 {
                return Err(SolverError::Unsupported(format!("{CALLER}: {name} is not a scalar nodal variable")));
            }
            let old = FieldData { name: name.clone(), location: Location::Nodes, values: vals.clone(), perm: Some(ident.clone()), prev_values: Vec::new() };
            let mut new = vec![FieldData {
                name: name.clone(),
                location: Location::Nodes,
                values: v.values.clone(),
                perm: v.perm.as_deref().map(|q| q.to_vec()),
                prev_values: Vec::new(),
            }];
            projector.apply(std::slice::from_ref(&old), &mut new);
            v.values.copy_from_slice(&new[0].values);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(coords: Vec<[f64; 3]>, elems: Vec<(u16, Vec<u32>, usize)>, mesh_dim: usize, fields: Vec<(&str, Vec<f64>)>) -> GmshFile {
        GmshFile { coords, elems, mesh_dim, fields: fields.into_iter().map(|(n, v)| (n.to_string(), v)).collect() }
    }

    /// The second piece's nodes and elements follow the first's; the last
    /// element of the largest dimension ends the bulk although it is the
    /// first piece's dimension only; a field the first piece lacks is zero
    /// there.
    #[test]
    fn pieces_are_joined_with_offsets() {
        let a = file(
            vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            vec![(303, vec![0, 1, 2], 2), (202, vec![0, 1], 1)],
            3,
            vec![("t", vec![1.0, 2.0, 3.0])],
        );
        let b = file(
            vec![[2.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
            vec![(202, vec![0, 1], 1)],
            0,
            vec![("t", vec![4.0, 5.0]), ("u", vec![6.0, 7.0])],
        );
        let d = join(&[a, b]);
        assert_eq!(d.coords.len(), 5);
        assert_eq!(d.elems[2], (202, vec![3, 4]));
        assert_eq!(d.n_bulk, 1);
        assert_eq!(d.dim, 2, "MeshDim is the last piece's");
        assert_eq!(d.fields[0], ("t".to_string(), vec![1.0, 2.0, 3.0, 4.0, 5.0]));
        assert_eq!(d.fields[1], ("u".to_string(), vec![0.0, 0.0, 0.0, 6.0, 7.0]));
    }

    #[test]
    fn each_rank_starts_from_its_own_piece() {
        assert_eq!((0..4).map(|r| piece(r, 0, 4)).collect::<Vec<_>>(), [1, 2, 3, 4]);
        assert_eq!((0..4).map(|r| piece(r, 2, 4)).collect::<Vec<_>>(), [3, 4, 1, 2]);
        assert_eq!((0..4).map(|r| piece(r, 5, 4)).collect::<Vec<_>>(), [2, 3, 4, 1]);
    }

    /// A piece beyond this mesh in z meets it when z is passive, not
    /// otherwise; one beyond the tolerance in x never does.
    #[test]
    fn bounding_boxes_skip_the_passive_coordinate() {
        let mine = ([0.0; 3], [1.0; 3]);
        let piece = [[0.5, 0.5, 2.0], [0.6, 0.6, 2.0]];
        assert!(boxes_meet(&piece, &mine, 3, 3, 1e-6));
        assert!(!boxes_meet(&piece, &mine, 3, 0, 1e-6));
        let off = [[1.1, 0.5, 0.5]];
        assert!(!boxes_meet(&off, &mine, 3, 3, 1e-6));
        assert!(boxes_meet(&off, &mine, 3, 3, 0.2));
    }
}
