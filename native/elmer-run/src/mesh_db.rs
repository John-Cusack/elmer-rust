//! Elmer mesh DB reader (`mesh.nodes`, `mesh.elements`, `mesh.boundary`) as
//! a `MeshView`, standing in for S1's `elmer-mesh`, with boundary parents
//! resolved from `mesh.boundary`. The `elmer-run` binary and
//! `elmer-coverage` read meshes with it. Unlike the copy in `elmer-run`'s
//! tests, a malformed file is an error, not a panic.
#![allow(clippy::needless_range_loop)]

use std::path::Path;

use elmer_core::{ElemId, ElementRef, ElementType, MeshView, ParamMap, Params, Value};

struct Elem {
    etype: ElementType,
    nodes: Vec<u32>,
    tag: i32,
    parents: [Option<ElemId>; 2],
}

pub struct FileMesh {
    dim: usize,
    coords: Vec<[f64; 3]>,
    /// Bulk elements, then boundary elements.
    elems: Vec<Elem>,
    n_bulk: usize,
}

fn read_text(path: &Path) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

/// The non-empty lines of `text` as their whitespace-separated words,
/// borrowed from `text`.
fn rows(text: &str) -> Vec<Vec<&str>> {
    text.lines()
        .map(|l| l.split_whitespace().collect::<Vec<_>>())
        .filter(|l| !l.is_empty())
        .collect()
}

fn num<T: std::str::FromStr>(row: &[&str], i: usize, what: &str) -> Result<T, String> {
    row.get(i).and_then(|s| s.parse().ok()).ok_or_else(|| format!("mesh: bad {what} in `{}`", row.join(" ")))
}

/// `first` is the column of the element type; node ids follow it.
fn elem(row: &[&str], first: usize) -> Result<Elem, String> {
    let nodes = row
        .get(first + 1..)
        .unwrap_or(&[])
        .iter()
        .map(|s| s.parse::<u32>().ok().and_then(|n| n.checked_sub(1)).ok_or_else(|| format!("mesh: bad node id `{s}`")))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Elem { tag: num(row, 1, "tag")?, etype: ElementType(num(row, first, "element type")?), nodes, parents: [None, None] })
}

impl FileMesh {
    /// Reads `dir/mesh.*`; `dim` is the mesh dimension and
    /// `scale` the `Coordinate Scaling` factor (MeshUtils applies a scalar
    /// factor at load).
    pub fn read(dir: &Path, dim: usize, scale: f64) -> Result<Self, String> {
        let coords = rows(&read_text(&dir.join("mesh.nodes"))?)
            .iter()
            .map(|l| Ok([scale * num::<f64>(l, 2, "x")?, scale * num::<f64>(l, 3, "y")?, scale * num::<f64>(l, 4, "z")?]))
            .collect::<Result<Vec<_>, String>>()?;
        let bulk_text = read_text(&dir.join("mesh.elements"))?;
        let bulk_rows = rows(&bulk_text);
        // Parent columns hold mesh.elements ids, which need not be 1..n.
        let mut index = std::collections::HashMap::new();
        for (i, r) in bulk_rows.iter().enumerate() {
            index.insert(num::<u64>(r, 0, "element id")?, i as u32);
        }
        let mut elems = bulk_rows.iter().map(|r| elem(r, 2)).collect::<Result<Vec<_>, _>>()?;
        let n_bulk = elems.len();
        for r in rows(&read_text(&dir.join("mesh.boundary"))?) {
            let mut e = elem(&r, 4)?;
            // A parent id <= 0 (`-1` on point elements) is no parent.
            for k in 0..2 {
                let id = num::<i64>(&r, 2 + k, "parent")?;
                e.parents[k] = u64::try_from(id).ok().and_then(|id| index.get(&id)).map(|&i| ElemId(i));
            }
            elems.push(e);
        }
        if elems.iter().any(|e| e.nodes.iter().any(|&n| n as usize >= coords.len())) {
            return Err("mesh: element node id beyond mesh.nodes".into());
        }
        Ok(FileMesh { dim, coords, elems, n_bulk })
    }

    /// Element types in the mesh, bulk and boundary.
    pub fn element_types(&self) -> std::collections::BTreeSet<u16> {
        self.elems.iter().map(|e| e.etype.0).collect()
    }
}

impl MeshView for FileMesh {
    fn dim(&self) -> usize {
        self.dim
    }
    fn n_nodes(&self) -> usize {
        self.coords.len()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.coords[node as usize]
    }
    fn n_bulk(&self) -> usize {
        self.n_bulk
    }
    fn n_boundary(&self) -> usize {
        self.elems.len() - self.n_bulk
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        let el = &self.elems[e.0 as usize];
        ElementRef { etype: el.etype, nodes: &el.nodes, tag: el.tag, parents: el.parents }
    }
}

/// `elmer-run`'s `MeshLoader`: the mesh DB in `dir` with `Coordinate
/// Scaling` applied, refusing element types `elmer-fe` does not define.
pub fn load(dir: &Path, simulation: &ParamMap) -> Result<Box<dyn MeshView>, String> {
    load_shared(dir, simulation).map(|m| m as Box<dyn MeshView>)
}

/// [`load`], as a mesh the run can move to (`SwapMesh`).
pub fn load_shared(dir: &Path, simulation: &ParamMap) -> Result<Box<dyn MeshView + Send + Sync>, String> {
    // `Coordinate Scaling`: a constant scales at read; a vector is applied
    // after the mapping below, as `MapCoordinates` does.
    let (scale, per_axis) = match simulation.get("coordinate scaling") {
        None => (1.0, None),
        Some(Value::Real { data, .. }) if data.len() > 1 => (1.0, Some(data.clone())),
        Some(_) => (simulation.real("coordinate scaling").ok_or("Coordinate Scaling is not a constant")?, None),
    };
    let mut mesh = FileMesh::read(dir, 3, scale)?;
    // `MapCoordinates` (MeshLoad.F90:558): `Coordinate Mapping` permutes
    // the coordinate arrays.
    if let Some(Value::Integer(m)) = simulation.get("coordinate mapping") {
        let mut sorted = m.clone();
        sorted.sort_unstable();
        if sorted != [1, 2, 3] {
            return Err(format!("Inconsistent Coordinate Mapping: {m:?}"));
        }
        if m[..] != [1, 2, 3] {
            if scale != 1.0 {
                return Err("Coordinate Mapping with Coordinate Scaling".into());
            }
            for c in &mut mesh.coords {
                let o = *c;
                *c = [o[m[0] as usize - 1], o[m[1] as usize - 1], o[m[2] as usize - 1]];
            }
        }
    }
    // `MapCoordinates` (MeshLoad.F90:620) with a vector `Coordinate
    // Scaling`: after the mapping, `SetMeshDimension`'s `MaxDim` (the last
    // axis along which the nodes are not all equal); `CoordScale(i) =
    // Wrk(MIN(i, SIZE(Wrk)))` for `i <= MaxDim`, else 1; x is scaled
    // always, y when `MaxDim > 1`, z when `MaxDim > 2`.
    if let Some(wrk) = per_axis {
        let max_dim = match mesh.coords.first() {
            Some(&c0) => (0..3).rev().find(|&i| mesh.coords.iter().any(|c| c[i] != c0[i])).map_or(0, |i| i + 1),
            None => 0,
        };
        let mut cs = [1.0; 3];
        for (i, f) in cs.iter_mut().enumerate().take(max_dim) {
            *f = wrk[i.min(wrk.len() - 1)];
        }
        for c in &mut mesh.coords {
            c[0] *= cs[0];
            if max_dim > 1 {
                c[1] *= cs[1];
            }
            if max_dim > 2 {
                c[2] *= cs[2];
            }
        }
    }
    // `CoordinateTransformation(..., IrreversibleTransformation = .TRUE.)`
    // (MeshTransform.F90:1114) of `Coordinate Transformation`: the nodes
    // themselves become the transformed ones.
    if let Some(t) = simulation.string("coordinate transformation") {
        let coeff = if simulation.logical("coordinate transformation use degrees") == Some(true) {
            180.0 / std::f64::consts::PI
        } else {
            1.0
        };
        let rad0 = simulation.real("coordinate transformation radius").unwrap_or(0.0);
        let mode = match elmer_core::normalize_key(t).as_str() {
            "cartesian to polar" | "cartesian to cylindrical" => 1,
            "polar to cartesian" | "cylindrical to cartesian" => -1,
            other => return Err(format!("Unknown transformation: {other}")),
        };
        for c in &mut mesh.coords {
            let r0 = *c;
            *c = if mode == 1 {
                [rad0 + (r0[0].powi(2) + r0[1].powi(2)).sqrt(), coeff * r0[1].atan2(r0[0]), r0[2]]
            } else {
                [(r0[1] / coeff).cos() * (r0[0] + rad0), (r0[1] / coeff).sin() * (r0[0] + rad0), r0[2]]
            };
        }
    }
    // The mesh dimension (Elmer's `Mesh % MaxDim`, inherited by a plain
    // "cartesian" coordinate system) from the bulk elements.
    mesh.dim = match mesh.elems[..mesh.n_bulk].iter().map(|e| e.etype.family()).max() {
        Some(1 | 2) => 1,
        Some(3 | 4) => 2,
        _ => 3,
    };
    if let Some(t) = mesh.element_types().into_iter().find(|&t| elmer_fe::element_type(t).is_err()) {
        return Err(format!("element type {t} is not an elmer-fe Lagrange type"));
    }
    Ok(Box::new(mesh))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Coordinate Scaling(3) = 2 1 0` scales x by 2 and y by 1; z, the
    /// same at every node, is beyond `MaxDim` and stays. With a varying z
    /// it is scaled (by 0).
    #[test]
    fn coordinate_scaling_vector_scales_each_axis() {
        let dir = std::env::temp_dir().join(format!("elmer-run-scaling-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("mesh.header"), "4 1 0\n1\n404 1\n").unwrap();
        std::fs::write(dir.join("mesh.nodes"), "1 -1 0 0 0.5\n2 -1 1 0 0.5\n3 -1 1 2 0.5\n4 -1 0 2 0.5\n").unwrap();
        std::fs::write(dir.join("mesh.elements"), "1 1 404 1 2 3 4\n").unwrap();
        std::fs::write(dir.join("mesh.boundary"), "").unwrap();
        let mut sim = ParamMap::new();
        sim.insert("Coordinate Scaling", Value::Real { rows: 3, cols: 1, data: vec![2.0, 1.0, 0.0] });
        let mesh = load(&dir, &sim).unwrap();
        assert_eq!(mesh.coord(2), [2.0, 2.0, 0.5]);
        std::fs::write(dir.join("mesh.nodes"), "1 -1 0 0 0\n2 -1 1 0 0\n3 -1 1 2 0.5\n4 -1 0 2 0\n").unwrap();
        let mesh = load(&dir, &sim).unwrap();
        assert_eq!(mesh.coord(2), [2.0, 2.0, 0.0]);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
