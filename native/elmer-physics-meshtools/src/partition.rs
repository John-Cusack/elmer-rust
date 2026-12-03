//! `PartitionMeshSolver` (modules/PartitionMesh.F90): Elmer's internal
//! serial mesh partitioning. `PartitionMeshSerial` (MeshPartition.F90)
//! assigns every element a partition, `WriteMeshToDiskPartitioned`
//! (MeshIO.F90) writes the pieces in the parallel mesh format of ElmerGrid
//! under `<Output Directory>/partitioning.<n>`, and the solver's variable is
//! set to each node's partition.
//!
//! Ported is the path with one bulk set and no boundary sets: no `Partition
//! Set` in a boundary condition or equation, no `Partition Connected BCs`,
//! no equation balance or interface, partitioned `uniform`ly
//! (`ClusterElementsUniform`) or `directional`ly
//! (`ClusterElementsByDirection`, ClusteringMethods.F90). The rest is
//! refused as unsupported.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use elmer_core::{ElemId, MeshView, ParamMap, Params, Value};
use elmer_solver::{Model, Solver, SolverCtx, SolverError};

const CALLER: &str = "PartitionMesh";
const SERIAL: &str = "PartitionMeshSerial";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(PartitionMeshSolver))
}

pub struct PartitionMeshSolver;

impl Solver for PartitionMeshSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "Using internal mesh partitioning", 4);
        if ctx.comm.size() > 1 {
            ctx.info("PartitionMes", "Currently the mesh can only be partitioned in serial!", 4);
            return Ok(());
        }
        let params = ctx.params().clone();
        let dg = ctx.sim.slots.iter().any(|s| s.params.logical("discontinuous galerkin") == Some(true));
        let parts = partition_mesh_serial(ctx, &params, dg)?;
        let neighbours = neighbour_list(ctx.mesh, &parts);
        if let Some(dir) = params.string("output directory") {
            write_mesh_to_disk_partitioned(ctx.mesh, &ctx.sim.model, Path::new(dir), &parts, &neighbours)?;
        }
        if params.logical("partitioning exit") == Some(true) {
            return Err(SolverError::Unsupported("PartitionMesh: Partitioning Exit (STOP)".into()));
        }
        ctx.info(CALLER, "Create partitioning variable", 4);
        // `SetPartitionVariable`: `Var % Values(Element % NodeIndexes)`,
        // the node index taken as the value index, without `Perm`.
        let nb = ctx.mesh.n_bulk();
        let nodes: Vec<Vec<u32>> = (0..nb).map(|t| ctx.mesh.element(ElemId(t as u32)).nodes.to_vec()).collect();
        if ctx.primary().is_some() {
            ctx.info(CALLER, "Setting discontinuous field > Partition < ", 4);
        }
        if let Some(var) = ctx.primary_mut() {
            let values = var.values;
            values.iter_mut().for_each(|v| *v = 0.0);
            for (t, el) in nodes.iter().enumerate() {
                for &k in el {
                    if let Some(v) = values.get_mut(k as usize) {
                        *v = f64::from(parts[t]);
                    }
                }
            }
        }
        ctx.info(CALLER, "All done for now", 4);
        Ok(())
    }
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{SERIAL}: {what}"))
}

/// `PartitionMeshSerial` with no boundary sets: the partition (1-based) of
/// every element, bulk then boundary (`Mesh % RePartition`).
fn partition_mesh_serial(ctx: &SolverCtx<'_>, params: &ParamMap, dg: bool) -> Result<Vec<i32>, SolverError> {
    let model = &ctx.sim.model;
    let sim = &model.simulation;
    if sim.logical("partition equation balance") == Some(true) {
        return Err(unsupported("Partition Equation Balance"));
    }
    if sim.logical("partition equation interface") == Some(true) {
        return Err(unsupported("Partition Equation Interface"));
    }
    if model.boundary_conditions.iter().any(|bc| bc.get("partition set").is_some()) {
        return Err(unsupported("boundary sets (Partition Set in a Boundary Condition)"));
    }
    if params.logical("partition connected bcs") == Some(true) {
        return Err(unsupported("Partition Connected BCs"));
    }
    if model.equations.iter().any(|eq| eq.integer("partition set").is_some_and(|k| k > 0)) {
        return Err(unsupported("bulk sets (Partition Set in an Equation)"));
    }
    if dg {
        return Err(unsupported("Discontinuous Galerkin halo"));
    }
    let mesh = ctx.mesh;
    let n = mesh.n_bulk() + mesh.n_boundary();
    // `InitializeBulkElementSet` without equation sets: every element is in
    // the one set, boundary elements included.
    let cand = vec![true; n];
    let mut part = vec![0i32; n];
    partition_mesh_part(ctx, params, &cand, &mut part)?;
    inherit_bulk_to_boundary_part(mesh, &mut part);
    Ok(part)
}

/// `PartitionMeshPart(SetNo, NULL, .FALSE., PartOffset = 0, PartOffsetBC = 0)`.
fn partition_mesh_part(ctx: &SolverCtx<'_>, params: &ParamMap, cand: &[bool], part: &mut [i32]) -> Result<(), SolverError> {
    let mesh = ctx.mesh;
    let nbulk = mesh.n_bulk();
    let no_cand = cand.iter().filter(|&&c| c).count();
    ctx.info(SERIAL, &format!("Number of elements in set: {no_cand}"), 4);
    if no_cand == 0 {
        return Ok(());
    }
    let method = params.string("partitioning method").map(str::to_ascii_lowercase);
    let mut no_partitions = params.integer("number of partitions").unwrap_or(0);
    if no_partitions == 0 {
        if let (Some("uniform" | "directional"), Some(Value::Integer(divs))) =
            (method.as_deref(), params.get("partitioning divisions"))
        {
            no_partitions = divs.iter().map(|&d| d.max(1)).product();
        }
    }
    if no_partitions == 0 {
        // `ParEnv % PEs - PartOffsetBC` on one processor.
        no_partitions = 1;
    }
    if let Some(frac) = ctx.creal(params, "boundary partitioning maximum fraction")? {
        if no_cand as f64 <= frac * nbulk as f64 {
            no_partitions = 1;
        } else {
            no_partitions = (nbulk as f64 / (frac * no_cand as f64)).ceil() as i32;
        }
    }
    if no_partitions == 1 {
        for (p, &c) in part.iter_mut().zip(cand) {
            if c {
                *p = 1;
            }
        }
        return Ok(());
    }
    let Some(method) = method else {
        return Err(SolverError::fatal(SERIAL, "Undefined > Partitioning Method < e.g. \"uniform\", \"directional\""));
    };
    if params.get("partitioning coordinate transformation").is_some() {
        return Err(unsupported("Partitioning Coordinate Transformation"));
    }
    ctx.info(SERIAL, &format!("Using partitioning method: {method}"), 4);
    match method.as_str() {
        "directional" if params.logical("partition nodes") == Some(true) => {
            return Err(unsupported("Partition Nodes (ClusterNodesByDirection)"))
        }
        "directional" => cluster_elements_by_direction(params, mesh, part, cand)?,
        "uniform" => cluster_elements_uniform(params, mesh, part, cand)?,
        m => return Err(unsupported(&format!("Partitioning Method {m}"))),
    }
    Ok(())
}

/// A constant integer array keyword, `None` when absent.
fn int_array<'a>(p: &'a ParamMap, k: &str) -> Option<&'a [i32]> {
    match p.get(k)? {
        Value::Integer(v) => Some(v.as_slice()),
        _ => None,
    }
}

/// `SUM(Mesh % Nodes % c(NodeIndexes)) / n` for c = x, y, z.
fn centroid(mesh: &dyn MeshView, nodes: &[u32]) -> [f64; 3] {
    let n = nodes.len() as f64;
    std::array::from_fn(|c| nodes.iter().fold(0.0, |s, &k| s + mesh.coord(k)[c]) / n)
}

/// `ClusterElementsByDirection(Params, Mesh, Clustering, MaskActive)`.
fn cluster_elements_by_direction(
    params: &ParamMap,
    mesh: &dyn MeshView,
    clustering: &mut [i32],
    mask: &[bool],
) -> Result<(), SolverError> {
    const C: &str = "ClusterNodesByDirection";
    let nsize = mask.iter().filter(|&&m| m).count();
    let dim = mesh.dim();
    let given = ["clustering normal vector", "partitioning normal vector"]
        .iter()
        .find_map(|k| match params.get(k) {
            Some(Value::Real { data, cols, .. }) if !data.is_empty() => {
                Some(std::array::from_fn::<f64, 3, _>(|i| data.get(i * cols).copied().unwrap_or(0.0)))
            }
            _ => None,
        });
    let mut normal = given.unwrap_or([1.0, 1.0e-2, if dim == 3 { 1.0e-4 } else { 0.0 }]);
    let s = (normal[0].powi(2) + normal[1].powi(2) + normal[2].powi(2)).sqrt();
    normal = normal.map(|x| x / s);
    let (tangent1, tangent2) = elmer_solver::tangent_directions(normal);

    let mut divisions = [1i32; 3];
    if let Some(a) = int_array(params, "partitioning divisions").or_else(|| int_array(params, "mg cluster divisions")) {
        let n = a.len().min(dim);
        divisions[..n].copy_from_slice(&a[..n]);
    } else {
        let size = params.integer("partitioning size").or_else(|| params.integer("mg cluster size"));
        match size {
            Some(cs) if cs > 0 => {
                let q = nsize as i32 / cs;
                if dim == 2 {
                    divisions[0] = f64::from(q).powf(0.5) as i32;
                    divisions[1] = nsize as i32 / (cs * divisions[0]);
                } else {
                    divisions[0] = f64::from(q).powf(1.0 / 3.0) as i32;
                    divisions[1] = divisions[0];
                    divisions[2] = nsize as i32 / (cs * divisions[0] * divisions[1]);
                }
            }
            _ => return Err(SolverError::fatal(C, "Clustering Divisions not given!")),
        }
    }
    let clusters = (divisions[0] * divisions[1] * divisions[2]).max(0) as usize;
    let active: Vec<usize> = (0..mask.len()).filter(|&i| mask[i]).collect();
    let centroids: Vec<[f64; 3]> = active.iter().map(|&i| centroid(mesh, mesh.element(ElemId(i as u32)).nodes)).collect();

    let mut nodepart = vec![1i32; nsize];
    let mut nopart = vec![0i32; clusters];
    let mut elemsinpart = nsize as i32;
    for dir in 0..dim {
        let divs = divisions[dir];
        if divs <= 1 {
            continue;
        }
        let w = match dir {
            0 => normal,
            1 => tangent1,
            _ => tangent2,
        };
        let mut arrange: Vec<f64> = centroids.iter().map(|c| w[0] * c[0] + w[1] * c[1] + w[2] * c[2]).collect();
        let mut order: Vec<usize> = (0..nsize).collect();
        elmer_solver::elmer_eigen::sort_r(&mut order, &mut arrange);
        elemsinpart /= divs;
        nopart.iter_mut().for_each(|x| *x = 0);
        // `j` is 1-based and carries over from one element to the next.
        let mut j = 1i32;
        for &ind in &order {
            let k0 = (nodepart[ind] - 1) * divs;
            let at = |j: i32| (k0 + j - 1) as usize;
            for _ in 0..divs {
                let mut hit = false;
                if j < divs && nopart[at(j)] >= elemsinpart {
                    j += 1;
                    hit = true;
                }
                if j > 1 && nopart[at(j - 1)] < elemsinpart {
                    j -= 1;
                    hit = true;
                }
                if !hit {
                    break;
                }
            }
            let k = k0 + j;
            nopart[(k - 1) as usize] += 1;
            nodepart[ind] = k;
        }
    }
    for (jj, &i) in active.iter().enumerate() {
        clustering[i] = nodepart[jj];
    }
    Ok(())
}

/// `ClusterElementsUniform(Params, Mesh, Clustering, MaskActive)`: the
/// elements by the cell of a uniform grid over the bounding box their
/// centre falls in, the non-empty cells numbered in order.
fn cluster_elements_uniform(
    params: &ParamMap,
    mesh: &dyn MeshView,
    clustering: &mut [i32],
    mask: &[bool],
) -> Result<(), SolverError> {
    const C: &str = "ClusterElementsUniform";
    if mesh.n_bulk() == 0 {
        return Ok(());
    }
    let dim = mesh.dim();
    let nn = mesh.n_nodes() as u32;
    let mut node_mask = vec![true; nn as usize];
    if params.logical("partition masked bounding box") == Some(true) {
        node_mask.iter_mut().for_each(|m| *m = false);
        for (i, _) in mask.iter().enumerate().filter(|(_, &m)| m) {
            for &k in mesh.element(ElemId(i as u32)).nodes {
                node_mask[k as usize] = true;
            }
        }
    }
    let mut bbox = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    for k in (0..nn).filter(|&k| node_mask[k as usize]) {
        let x = mesh.coord(k);
        for c in 0..3 {
            bbox[2 * c] = bbox[2 * c].min(x[c]);
            bbox[2 * c + 1] = bbox[2 * c + 1].max(x[c]);
        }
    }
    let Some(a) = int_array(params, "partitioning divisions") else {
        return Err(SolverError::fatal(C, "> Partitioning Divisions < not given!"));
    };
    let mut divisions = [1i32; 3];
    let n = a.len().min(dim);
    divisions[..n].copy_from_slice(&a[..n]);
    let clusters = divisions[..dim].iter().product::<i32>().max(0) as usize;
    let mut elem_part = vec![0i32; mask.len()];
    let mut no_part = vec![0i32; clusters];
    for i in (0..mask.len()).filter(|&i| mask[i]) {
        let el = mesh.element(ElemId(i as u32));
        let c = centroid(mesh, el.nodes);
        let mut inds = [1i32; 3];
        for j in 0..dim {
            let r = f64::from(divisions[j]) * (c[j] - bbox[2 * j]) / (bbox[2 * j + 1] - bbox[2 * j]);
            inds[j] = (r.ceil() as i32).max(1);
        }
        let ind = (inds[0] - 1) * divisions[1] * divisions[2] + (inds[1] - 1) * divisions[2] + inds[2];
        elem_part[i] = ind;
        no_part[(ind - 1) as usize] += 1;
    }
    let mut n = 0;
    for p in no_part.iter_mut() {
        if *p > 0 {
            n += 1;
            *p = n;
        }
    }
    if (n as usize) < clusters {
        for e in elem_part.iter_mut().filter(|e| **e > 0) {
            *e = no_part[(*e - 1) as usize];
        }
    }
    for (c, &e) in clustering.iter_mut().zip(&elem_part) {
        if e > 0 {
            *c = e;
        }
    }
    Ok(())
}

/// `InheritBulkToBoundaryPart`: a boundary element takes the partition of
/// its first parent unless its own is one of its parents'.
fn inherit_bulk_to_boundary_part(mesh: &dyn MeshView, part: &mut [i32]) {
    let nb = mesh.n_bulk();
    for t in nb..nb + mesh.n_boundary() {
        let el = mesh.element(ElemId(t as u32));
        let mut parent_parts = [-1i32; 2];
        for p in el.parents.iter().flatten() {
            let pp = part[p.0 as usize];
            if parent_parts[0] == -1 {
                parent_parts[0] = pp;
            } else {
                parent_parts[1] = pp;
            }
        }
        if parent_parts[0] > -1 && (part[t] <= 0 || !parent_parts.contains(&part[t])) {
            part[t] = parent_parts[0];
        }
    }
}

/// `CreateNeighbourList`: the partitions of the bulk elements of each node,
/// in the order the elements first bring them.
fn neighbour_list(mesh: &dyn MeshView, part: &[i32]) -> Vec<Vec<i32>> {
    let mut list = vec![Vec::new(); mesh.n_nodes()];
    for t in 0..mesh.n_bulk() {
        let p = part[t];
        for &k in mesh.element(ElemId(t as u32)).nodes {
            let l: &mut Vec<i32> = &mut list[k as usize];
            if !l.contains(&p) {
                l.push(p);
            }
        }
    }
    list
}

/// Fortran `ES17.10`.
fn es17_10(x: f64) -> String {
    let s = format!("{x:.10E}");
    let (m, e) = s.split_once('E').unwrap_or((&s, "0"));
    let e: i32 = e.parse().unwrap_or(0);
    let sign = if e < 0 { '-' } else { '+' };
    let exp = if e.abs() <= 99 { format!("E{sign}{:02}", e.abs()) } else { format!("{sign}{:03}", e.abs()) };
    format!("{:>17}", format!("{m}{exp}"))
}

/// `WriteMeshToDiskPartitioned(Model, Mesh, Path, ElementPart, NeighbourList)`.
fn write_mesh_to_disk_partitioned(
    mesh: &dyn MeshView,
    model: &Model,
    path: &Path,
    part: &[i32],
    neighbours: &[Vec<i32>],
) -> Result<(), SolverError> {
    let no_partitions = part.iter().copied().max().unwrap_or(0);
    let dir = path.join(format!("partitioning.{no_partitions}"));
    fs::create_dir_all(&dir)?;
    let nb = mesh.n_bulk();
    let ne = nb + mesh.n_boundary();
    for partition in 1..=no_partitions {
        let prefix = |ext: &str| dir.join(format!("part.{partition}.{ext}"));
        let mut nodes = String::new();
        let mut no_nodes = 0;
        for (i, l) in neighbours.iter().enumerate() {
            if l.contains(&partition) {
                let x = mesh.coord(i as u32);
                let _ = writeln!(nodes, "{} -1 {}{}{}", i + 1, es17_10(x[0]), es17_10(x[1]), es17_10(x[2]));
                no_nodes += 1;
            }
        }
        fs::write(prefix("nodes"), nodes)?;

        let mut shared = String::new();
        let mut no_shared = 0;
        for (i, l) in neighbours.iter().enumerate() {
            if l.len() > 1 && l.contains(&partition) {
                no_shared += 1;
                let _ = write!(shared, "{} {} ", i + 1, l.len());
                for p in l {
                    let _ = write!(shared, "{p} ");
                }
                shared.push_str(" \n");
            }
        }
        fs::write(prefix("shared"), shared)?;

        let mut counts = std::collections::BTreeMap::<u16, usize>::new();
        let mut elements = String::new();
        let mut no_bulk = 0;
        for t in (0..nb).filter(|&t| part[t] == partition) {
            let el = mesh.element(ElemId(t as u32));
            let body = model.body_of_tag(el.tag).map_or(el.tag, |b| b as i32);
            let _ = write!(elements, "{} {} {} ", t + 1, body, el.etype.0);
            for &k in el.nodes {
                let _ = write!(elements, "{} ", k + 1);
            }
            elements.push_str(" \n");
            *counts.entry(el.etype.0).or_default() += 1;
            no_bulk += 1;
        }
        fs::write(prefix("elements"), elements)?;

        let mut boundary = String::new();
        let mut no_boundary = 0;
        for t in nb..ne {
            let el = mesh.element(ElemId(t as u32));
            let [p1, p2] = el.parents.map(|p| p.map_or(0, |p| p.0 as usize + 1));
            let hit = [p1, p2].iter().any(|&p| p > 0 && part[p - 1] == partition);
            if !hit {
                continue;
            }
            let constraint = model.bc_of_tag(el.tag).unwrap_or(0);
            let _ = write!(boundary, "{} {constraint} {p1} {p2} {}", t + 1, el.etype.0);
            for &k in el.nodes {
                let _ = write!(boundary, " {}", k + 1);
            }
            boundary.push('\n');
            *counts.entry(el.etype.0).or_default() += 1;
            no_boundary += 1;
        }
        fs::write(prefix("boundary"), boundary)?;

        let mut header = format!("{no_nodes} {no_bulk} {no_boundary}\n{}\n", counts.len());
        for (code, c) in counts.iter().rev() {
            let _ = writeln!(header, "{code} {c}");
        }
        let _ = writeln!(header, "{no_shared} 0");
        fs::write(prefix("header"), header)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn es17_10_matches_fortran() {
        assert_eq!(es17_10(0.0), " 0.0000000000E+00");
        assert_eq!(es17_10(0.67), " 6.7000000000E-01");
        assert_eq!(es17_10(-12.5), "-1.2500000000E+01");
    }
}
