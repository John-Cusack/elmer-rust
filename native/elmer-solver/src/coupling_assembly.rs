//! The coupling blocks of a block system built from other solvers'
//! matrices (`Block Solvers`): `StructureCouplingAssembly`
//! (SolverBasics.F90:8163) between a solid and a shell.
//!
//! The coupling matrices are assembled as Elmer's list matrices
//! (`AddToMatrixElement` on a `MATRIX_LIST`, then `List_ToCRSMatrix`): each
//! entry sums its contributions in the order they come, and the rows end
//! up sorted by column.

use std::collections::{BTreeMap, HashMap};

use elmer_core::{CsrMatrix, ElemId, Logger, MeshView, ParamMap, Params, NO_DOF};

use crate::error::SolverError;
use crate::sim::LinearSystem;

/// `TYPE(Matrix_t)` with `FORMAT = MATRIX_LIST`.
pub(crate) struct ListMatrix {
    rows: Vec<BTreeMap<u32, f64>>,
    ncols: usize,
}

impl ListMatrix {
    pub fn new(nrows: usize, ncols: usize) -> Self {
        ListMatrix { rows: vec![BTreeMap::new(); nrows], ncols }
    }

    /// `AddToMatrixElement(A, i, j, v)`, 0-based.
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        *self.rows[i].entry(j as u32).or_insert(0.0) += v;
    }

    /// `List_ToCRSMatrix`.
    pub fn to_crs(&self, log: &dyn Logger) -> CsrMatrix<f64> {
        let mut a = CsrMatrix {
            nrows: self.rows.len(),
            ncols: self.ncols,
            row_ptr: Vec::with_capacity(self.rows.len() + 1),
            col_idx: Vec::new(),
            values: Vec::new(),
            diag: None,
        };
        a.row_ptr.push(0);
        for r in &self.rows {
            for (&c, &v) in r {
                a.col_idx.push(c);
                a.values.push(v);
            }
            a.row_ptr.push(a.values.len());
        }
        log.info(
            "List_ToCRSMatrix",
            &format!("Changing matrix type with number of non-zeros: {}", a.values.len()),
            8,
        );
        a
    }
}

/// The position of entry `(i, j)` of a CRS matrix.
fn entry(a: &CsrMatrix<f64>, i: usize, j: usize) -> Option<usize> {
    (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&k| a.col_idx[k] as usize == j)
}

/// The diagonal position of row `i` (`A % Diag(i)`).
fn diag(a: &CsrMatrix<f64>, i: usize, caller: &str) -> Result<usize, SolverError> {
    match &a.diag {
        Some(d) if d[i] < a.values.len() && a.col_idx[d[i]] as usize == i => Ok(d[i]),
        _ => entry(a, i, i).ok_or_else(|| SolverError::fatal(caller, format!("no diagonal entry in row {}", i + 1))),
    }
}

/// One structure variable of the coupling: its `Perm` (by mesh node), its
/// components and the length of its values.
pub(crate) struct Side<'a> {
    pub perm: &'a [u32],
    pub dofs: usize,
    pub n: usize,
}

impl Side<'_> {
    /// `Perm(node)`, 0-based, `None` for a node without the variable.
    fn at(&self, node: usize) -> Option<usize> {
        self.perm.get(node).copied().filter(|&p| p != NO_DOF).map(|p| p as usize)
    }
}

/// What kind of structure the slave solver is (`Solid Solver`, `Plate
/// Solver`, `Shell Solver`, `Beam Solver` of its section).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct StructureKind {
    pub solid: bool,
    pub plate: bool,
    pub shell: bool,
    pub beam: bool,
}

impl StructureKind {
    pub fn of(p: &ParamMap) -> Self {
        let f = |k: &str| p.logical(k) == Some(true);
        StructureKind {
            solid: f("solid solver"),
            plate: f("plate solver"),
            shell: f("shell solver"),
            beam: f("beam solver"),
        }
    }
}

/// The two coupling blocks of a structure-structure coupling: `A_fs`
/// (slave rows, master columns) and `A_sf` (master rows, slave columns).
pub(crate) struct Coupling {
    pub fs: CsrMatrix<f64>,
    pub sf: CsrMatrix<f64>,
    /// `A_sf % MassValues` on the pattern of `sf` (`Block System Mass
    /// Lumping = False`).
    pub sf_mass: Option<Vec<f64>>,
}

/// Elmer's local edges of the linear bulk elements (the `FindMeshEdges`
/// edge maps), 0-based.
fn edge_map(code: u16) -> Option<&'static [[usize; 2]]> {
    Some(match code / 100 {
        2 => &[[0, 1]],
        3 => &[[0, 1], [1, 2], [2, 0]],
        4 => &[[0, 1], [1, 2], [2, 3], [3, 0]],
        5 => &[[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]],
        7 => &[[0, 1], [1, 2], [0, 2], [3, 4], [4, 5], [5, 3], [0, 3], [1, 4], [2, 5]],
        8 => &[[0, 1], [1, 2], [3, 2], [0, 3], [4, 5], [5, 6], [7, 6], [4, 7], [0, 4], [1, 5], [2, 6], [3, 7]],
        _ => return None,
    })
}

/// The edges (their nodes) and each bulk element's edges.
type MeshEdges = (Vec<[u32; 2]>, Vec<Vec<u32>>);

/// `FindMeshEdges` over the bulk elements: the edges numbered in the order
/// they are first met, and each element's edges. Only the linear element
/// types are accepted.
fn mesh_edges(mesh: &dyn MeshView) -> Result<MeshEdges, SolverError> {
    let mut table: HashMap<[u32; 2], u32> = HashMap::new();
    let mut edges = Vec::new();
    let mut elem_edges = Vec::with_capacity(mesh.n_bulk());
    for t in 0..mesh.n_bulk() {
        let el = mesh.element(ElemId(t as u32));
        let code = el.etype.0;
        let linear = matches!(code, 101 | 202 | 303 | 404 | 504 | 706 | 808);
        let map = match edge_map(code) {
            Some(m) if linear => m,
            _ if code == 101 => &[][..],
            _ => {
                return Err(SolverError::Unsupported(format!(
                    "StructureCouplingAssembly: mesh edges of element type {code}"
                )))
            }
        };
        let mut mine = Vec::with_capacity(map.len());
        for &[a, b] in map {
            let (n1, n2) = (el.nodes[a], el.nodes[b]);
            let id = *table.entry([n1.min(n2), n1.max(n2)]).or_insert_with(|| {
                edges.push([n1, n2]);
                edges.len() as u32 - 1
            });
            mine.push(id);
        }
        elem_edges.push(mine);
    }
    Ok((edges, elem_edges))
}

/// `NormalVector(Element, Nodes, Check=.TRUE.)` of a bulk surface element
/// (no boundary info, so no orientation check): the unit normal at the
/// centre (`u = v = 1/3` for a triangle, `0` for a quadrilateral).
fn surface_normal(mesh: &dyn MeshView, e: ElemId) -> Result<[f64; 3], SolverError> {
    let el = mesh.element(e);
    let shape = elmer_interp::shape::Shape::get(el.etype.0)
        .ok_or_else(|| SolverError::fatal("NormalVector", format!("no basis for element type {}", el.etype.0)))?;
    let uv = if el.etype.0 / 100 == 3 { 1.0 / 3.0 } else { 0.0 };
    let n = el.nodes.len();
    let mut d = vec![[0.0f64; 3]; n];
    shape.dbasis([uv, uv, 0.0], &mut d);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
    let col = |k: usize, c: usize| -> f64 { (0..n).map(|i| d[i][k] * xyz[i][c]).sum() };
    let (dxdu, dydu, dzdu) = (col(0, 0), col(0, 1), col(0, 2));
    let (dxdv, dydv, dzdv) = (col(1, 0), col(1, 1), col(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let deta = 1.0 / (auu * avv - auv * auv).sqrt();
    Ok([
        (dydu * dzdv - dydv * dzdu) * deta,
        (dxdv * dzdu - dxdu * dzdv) * deta,
        (dxdu * dydv - dxdv * dydu) * deta,
    ])
}

/// `ElementInfo(Element, Nodes, u, v, w, detJ, Basis, dBasisdx)` of a 3-D
/// element at the local point of `p` (`GlobalToLocal`): the global
/// gradients of the nodal basis.
fn solid_gradients(mesh: &dyn MeshView, e: ElemId, p: [f64; 3]) -> Result<Vec<[f64; 3]>, SolverError> {
    let el = mesh.element(e);
    let shape = elmer_interp::shape::Shape::get(el.etype.0)
        .ok_or_else(|| SolverError::fatal("ElementInfo", format!("no basis for element type {}", el.etype.0)))?;
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
    let uvw = elmer_interp::geom::global_to_local(shape, &xyz, p, mesh.dim());
    let n = el.nodes.len();
    let mut dl = vec![[0.0f64; 3]; n];
    shape.dbasis(uvw, &mut dl);
    // dx_i/du_k.
    let mut j = [[0.0f64; 3]; 3];
    for (i, row) in j.iter_mut().enumerate() {
        for (k, v) in row.iter_mut().enumerate() {
            *v = (0..n).map(|q| xyz[q][i] * dl[q][k]).sum();
        }
    }
    let det = j[0][0] * (j[1][1] * j[2][2] - j[1][2] * j[2][1]) - j[0][1] * (j[1][0] * j[2][2] - j[1][2] * j[2][0])
        + j[0][2] * (j[1][0] * j[2][1] - j[1][1] * j[2][0]);
    if det.abs() <= f64::MIN_POSITIVE {
        return Err(SolverError::fatal("ElementInfo", format!("Degenerate 3D element: {}", e.0 + 1)));
    }
    // (du_k/dx_i) = J^-1.
    let inv = [
        [
            (j[1][1] * j[2][2] - j[1][2] * j[2][1]) / det,
            (j[0][2] * j[2][1] - j[0][1] * j[2][2]) / det,
            (j[0][1] * j[1][2] - j[0][2] * j[1][1]) / det,
        ],
        [
            (j[1][2] * j[2][0] - j[1][0] * j[2][2]) / det,
            (j[0][0] * j[2][2] - j[0][2] * j[2][0]) / det,
            (j[0][2] * j[1][0] - j[0][0] * j[1][2]) / det,
        ],
        [
            (j[1][0] * j[2][1] - j[1][1] * j[2][0]) / det,
            (j[0][1] * j[2][0] - j[0][0] * j[2][1]) / det,
            (j[0][0] * j[1][1] - j[0][1] * j[1][0]) / det,
        ],
    ];
    Ok(dl
        .iter()
        .map(|g| {
            let mut out = [0.0; 3];
            for (i, o) in out.iter_mut().enumerate() {
                *o = (0..3).map(|k| g[k] * inv[k][i]).sum();
            }
            out
        })
        .collect())
}

/// `ReadSurfaceDirector`'s `mesh.director`: unit nodal directors by
/// 0-based node.
pub(crate) fn read_directors(path: &str) -> Result<HashMap<u32, [f64; 3]>, SolverError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| SolverError::fatal("ReadSurfaceDirector", format!("Opening mesh.director file failed: {e}")))?;
    let mut out = HashMap::new();
    for line in text.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() < 4 {
            continue;
        }
        let bad = || SolverError::fatal("ReadSurfaceDirector", format!("bad line in mesh.director: {line}"));
        let k: u32 = w[0].parse().map_err(|_| bad())?;
        let mut d = [0.0f64; 3];
        for i in 0..3 {
            d[i] = w[1 + i].replace(['d', 'D'], "E").parse().map_err(|_| bad())?;
        }
        let nr = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        out.insert(k.saturating_sub(1), [d[0] / nr, d[1] / nr, d[2] / nr]);
    }
    Ok(out)
}

/// The inputs of `StructureCouplingAssembly` besides the two matrices.
pub(crate) struct StructureInput<'a> {
    pub mesh: &'a dyn MeshView,
    pub log: &'a dyn Logger,
    /// `CurrentModel % Solver % Values`: the block solve's section.
    pub master_params: &'a ParamMap,
    /// The slave ("F") and the master ("S") structure.
    pub f: Side<'a>,
    pub s: Side<'a>,
    pub kind: StructureKind,
    /// `A_f % ConstrainedDOF`, `A_s % ConstrainedDOF`.
    pub constrained_f: &'a [bool],
    pub constrained_s: &'a [bool],
    /// The shell's nodal directors (`mesh.director`), when it has them as
    /// the elementwise property `director`; else the element normals.
    pub directors: Option<&'a HashMap<u32, [f64; 3]>>,
}

/// `StructureCouplingAssembly` (SolverBasics.F90:8163) for a shell or a
/// solid slave without drilling DOFs: modifies the slave's system `a_f`
/// and the master's right-hand side `rhs_s` and mass matrix `mass_s`, and
/// returns the coupling blocks. The slave's damping values at the
/// interface are dropped, as in Elmer; their cross terms (`Block System
/// Mass Lumping = False`) are not made, as only a damped eigen or harmonic
/// system, which the block mode refuses, would read them.
pub(crate) fn structure_coupling_assembly(
    inp: &StructureInput<'_>,
    a_f: &mut LinearSystem,
    rhs_s: &mut [f64],
    mut mass_s: Option<&mut CsrMatrix<f64>>,
) -> Result<Coupling, SolverError> {
    const CALLER: &str = "StructureCouplingAssembly";
    let (mesh, log) = (inp.mesh, inp.log);
    log.info(CALLER, "Creating coupling matrix for structures", 6);
    let dim = mesh.dim();
    let (f, s) = (&inp.f, &inp.s);
    let (fdofs, sdofs) = (f.dofs, s.dofs);
    let kind = inp.kind;
    if kind.solid {
        log.info(CALLER, "Assuming coupling with solid solver", 8);
    }
    if kind.beam {
        log.info(CALLER, "Assuming coupling with beam solver", 8);
    }
    if kind.plate {
        log.info(CALLER, "Assuming coupling with plate solver", 8);
    }
    if kind.shell {
        log.info(CALLER, "Assuming coupling with shell solver", 8);
    }
    let (nf, ns) = (f.n, s.n);
    log.info(CALLER, &format!("Slave structure dofs {nf} with {fdofs} components"), 10);
    log.info(CALLER, &format!("Master structure dofs {ns} with {sdofs} components"), 10);
    log.info(CALLER, &format!("Assuming {dim} active mesh dimensions"), 10);
    // SolverBasics.F90:8235-8250.
    let mut do_mass = false;
    if a_f.mass.is_some() {
        if mass_s.is_some() {
            do_mass = true;
        } else {
            log.warn(CALLER, "Both models should have MassValues if one has!");
        }
    }
    let do_damp = a_f.damp.is_some();
    if do_damp {
        log.warn(CALLER, "Damping matrix values at a coupling interface will be dropped!");
    }
    let lumping = inp.master_params.logical("block system mass lumping").unwrap_or(true);
    for m in [a_f.mass.as_ref(), a_f.damp.as_ref()].into_iter().flatten() {
        if m.values.len() != a_f.matrix.values.len() {
            return Err(SolverError::fatal(CALLER, "the slave's mass or damping matrix is not on its pattern"));
        }
    }

    let mut a_fs = ListMatrix::new(nf, ns);
    let mut a_sf = ListMatrix::new(ns, nf);
    let shared = f.perm.iter().zip(s.perm).filter(|(&a, &b)| a != NO_DOF && b != NO_DOF).count();
    if shared == 0 {
        log.info(CALLER, "No shared nodes between two structures! Nothing to do!", 6);
        return Ok(Coupling { fs: a_fs.to_crs(log), sf: a_sf.to_crs(log), sf_mass: None });
    }
    // The outmost entry that sizes the list matrices.
    a_fs.add(nf - 1, ns - 1, 0.0);
    a_sf.add(ns - 1, nf - 1, 0.0);

    let ensure_trans = inp.master_params.logical("block system topo symmetric") == Some(true);
    let a = &mut a_f.matrix;
    let n_nodes = mesh.n_nodes();

    if kind.shell {
        // Tag the nodes shared by the shell and the solid.
        let mut iface = vec![0usize; n_nodes];
        let mut iface_n = 0;
        for (i, t) in iface.iter_mut().enumerate() {
            if f.at(i).is_some() && s.at(i).is_some() {
                iface_n += 1;
                *t = iface_n;
            }
        }
        log.info(CALLER, &format!("Number of nodes shared by the shell and solid: {iface_n}"), 10);
        let (edges, elem_edges) = mesh_edges(mesh)?;
        let mut edge_perm = vec![0usize; edges.len()];
        let mut edge_count = 0;
        for (t, e) in edges.iter().enumerate() {
            if e.iter().all(|&k| iface[k as usize] > 0) {
                edge_count += 1;
                edge_perm[t] = edge_count;
            }
        }
        log.info(CALLER, &format!("Number of edges at interface: {edge_count}"), 10);
        if edge_count == 0 {
            log.info(CALLER, "Coupling matrices are empty! Nothing to do!", 6);
            return Ok(Coupling { fs: a_fs.to_crs(log), sf: a_sf.to_crs(log), sf_mass: None });
        }
        // The shell elements with an edge on the interface.
        let mut shell_tab: Vec<Vec<usize>> = vec![Vec::new(); edge_count];
        for (t, mine) in elem_edges.iter().enumerate() {
            let el = mesh.element(ElemId(t as u32));
            let code = el.etype.0;
            if !(300..=500).contains(&code) {
                continue;
            }
            let nodes = el.nodes;
            if nodes.iter().filter(|&&k| iface[k as usize] > 0).count() < 2 {
                continue;
            }
            if nodes.iter().any(|&k| f.at(k as usize).is_none()) {
                continue;
            }
            if nodes.iter().all(|&k| s.at(k as usize).is_some()) {
                continue;
            }
            for &j in mine {
                let k = edge_perm[j as usize];
                if k > 0 {
                    shell_tab[k - 1].push(t);
                }
            }
        }
        let max_shell = shell_tab.iter().map(Vec::len).max().unwrap_or(0);
        log.info(CALLER, &format!("Maximum number of owner-shell elements for one edge: {max_shell}"), 10);
        log.info(
            CALLER,
            &format!(
                "Total number of owner-shell elements for all edges: {}",
                shell_tab.iter().map(Vec::len).sum::<usize>()
            ),
            10,
        );
        let no_found = shell_tab.iter().filter(|v| v.is_empty()).count();
        if no_found > 0 {
            log.warn(CALLER, &format!("The number of deactivated interface edges: {no_found}"));
        }
        let several = shell_tab.iter().filter(|v| v.len() > 1).count();
        log.info(CALLER, &format!("Number of edges with several owner-shell elements: {several}"), 10);
        if several > 0 && inp.directors.is_some() {
            // SolverBasics.F90:8659: after the first owner-shell element the
            // director loop runs over the solid element's node count
            // (`n` reassigned at :8706), past the edge's two nodes.
            return Err(SolverError::Unsupported(
                "StructureCouplingAssembly: an interface edge of several shell elements with nodal directors".into(),
            ));
        }
        // The solid elements with an edge on the interface, and how many
        // times each node is met through them.
        let mut solid_tab: Vec<Vec<usize>> = vec![Vec::new(); edge_count];
        let mut node_hits = vec![0usize; n_nodes];
        for (t, mine) in elem_edges.iter().enumerate() {
            let el = mesh.element(ElemId(t as u32));
            if el.etype.0 < 500 {
                continue;
            }
            let nodes = el.nodes;
            if nodes.iter().filter(|&&k| iface[k as usize] > 0).count() < 2 {
                continue;
            }
            if nodes.iter().any(|&k| s.at(k as usize).is_none()) {
                continue;
            }
            for &j in mine {
                let k = edge_perm[j as usize];
                if k == 0 {
                    continue;
                }
                for &nd in &edges[j as usize] {
                    node_hits[nd as usize] += 1;
                }
                solid_tab[k - 1].push(t);
            }
        }
        let a_f0 = a.values.clone();
        // Zero the rows of the directional derivatives (components 4..6).
        for (t, e) in edges.iter().enumerate() {
            if edge_perm[t] == 0 {
                continue;
            }
            for &nd in e {
                let jf = f.at(nd as usize).expect("interface node");
                for lf in 4..=6 {
                    let kf = fdofs * jf + lf - 1;
                    if inp.constrained_f[kf] {
                        continue;
                    }
                    let row = a.row_ptr[kf]..a.row_ptr[kf + 1];
                    a.values[row.clone()].iter_mut().for_each(|v| *v = 0.0);
                    if do_mass {
                        a_f.mass.as_mut().expect("do_mass").values[row.clone()].iter_mut().for_each(|v| *v = 0.0);
                    }
                    if let Some(d) = a_f.damp.as_mut() {
                        d.values[row].iter_mut().for_each(|v| *v = 0.0);
                    }
                    a_f.rhs[kf] = 0.0;
                }
            }
        }
        let mut test = vec![0.0f64; nf];
        let director_at = |e: ElemId, node: u32| -> Result<[f64; 3], SolverError> {
            match inp.directors {
                Some(d) => d.get(&node).copied().ok_or_else(|| {
                    SolverError::fatal("ReadSurfaceDirector", format!("no director for node {}", node + 1))
                }),
                None => surface_normal(mesh, e),
            }
        };
        for (t, e) in edges.iter().enumerate() {
            let id = edge_perm[t];
            if id == 0 {
                continue;
            }
            let n = e.len() as f64;
            let c = |k: usize| e.iter().map(|&nd| mesh.coord(nd)[k]).sum::<f64>() / n;
            let centre = [c(0), c(1), c(2)];
            let weight0 = 1.0 / shell_tab[id - 1].len() as f64;
            for &st in &shell_tab[id - 1] {
                let se = ElemId(st as u32);
                let mut d = [0.0f64; 3];
                for &nd in e {
                    let dir = director_at(se, nd)?;
                    for k in 0..3 {
                        d[k] += dir[k];
                    }
                }
                let nrm = 1.0 / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let d = [nrm * d[0], nrm * d[1], nrm * d[2]];
                for &sol in &solid_tab[id - 1] {
                    let el = mesh.element(ElemId(sol as u32));
                    let dbasis = solid_gradients(mesh, ElemId(sol as u32), centre)?;
                    for &nd in e {
                        let jf = f.at(nd as usize).expect("interface node");
                        let weight = weight0 * (1.0 / node_hits[nd as usize] as f64);
                        for lf in 4..=6 {
                            let kf = fdofs * jf + lf - 1;
                            if inp.constrained_f[kf] {
                                continue;
                            }
                            for (p, &np) in el.nodes.iter().enumerate() {
                                let js = s.at(np as usize).expect("solid node");
                                let ks = sdofs * js + lf - 4;
                                for ls in 0..dim {
                                    let val = d[ls] * dbasis[p][ls];
                                    a_fs.add(kf, ks, weight * val);
                                    if ensure_trans {
                                        a_sf.add(ks, kf, 0.0);
                                    }
                                    for k in a.row_ptr[kf]..a.row_ptr[kf + 1] {
                                        a_sf.add(ks, a.col_idx[k] as usize, -weight * val * a_f0[k]);
                                    }
                                    if ensure_trans {
                                        for &c in &a.col_idx[a.row_ptr[kf]..a.row_ptr[kf + 1]] {
                                            a_fs.add(c as usize, ks, 0.0);
                                        }
                                    }
                                }
                            }
                            let dk = diag(a, kf, CALLER)?;
                            a.values[dk] += weight;
                            test[kf] += weight;
                        }
                    }
                }
            }
        }
        let mut bad = false;
        for (i, &w) in test.iter().enumerate() {
            if w.abs() > 1.0e-8 && (w - 1.0).abs() > 1.0e-8 {
                log.warn(CALLER, &format!("weight (index,value) {} {w}", i + 1));
                bad = true;
            }
        }
        if bad {
            return Err(SolverError::fatal(CALLER, "The coupling creates a weight inconsistency"));
        }
        log.info(CALLER, "Weight check done", 10);
    }

    if !(kind.solid || kind.shell) {
        return Err(SolverError::fatal(CALLER, "Coupling type not implemented yet!"));
    }
    let ncount = {
        // The displacement components of both models are the Cartesian ones.
        let mut count = 0;
        for i in 0..n_nodes {
            let (Some(jf), Some(js)) = (f.at(i), s.at(i)) else { continue };
            count += 1;
            for j in 0..dim {
                let kf = fdofs * jf + j;
                let ks = sdofs * js + j;
                // The slave's diagonal stays, so that its Dirichlet
                // condition to the master's value is set.
                let dk = diag(a, kf, CALLER)?;
                let vdiag = a.values[dk];
                rhs_s[ks] += a_f.rhs[kf];
                a_f.rhs[kf] = 0.0;
                for k in a.row_ptr[kf]..a.row_ptr[kf + 1] {
                    if !inp.constrained_s[ks] {
                        a_sf.add(ks, a.col_idx[k] as usize, a.values[k]);
                        if ensure_trans {
                            a_fs.add(a.col_idx[k] as usize, ks, 0.0);
                        }
                    }
                    a.values[k] = 0.0;
                    // The mass of the slave's tied rows is lumped to the
                    // master's diagonal (not all shell dofs are in the
                    // solid), so the inertia does not act on the condition.
                    if lumping {
                        if do_mass {
                            let mf = a_f.mass.as_mut().expect("do_mass");
                            if !inp.constrained_s[ks] {
                                let ms = mass_s.as_deref_mut().expect("do_mass");
                                let d = diag(ms, ks, CALLER)?;
                                ms.values[d] += mf.values[k];
                            }
                            mf.values[k] = 0.0;
                        }
                        if let Some(d) = a_f.damp.as_mut() {
                            d.values[k] = 0.0;
                        }
                    }
                }
                a.values[dk] = vdiag;
                a_fs.add(kf, ks, -vdiag);
                if ensure_trans {
                    a_sf.add(ks, kf, 0.0);
                }
            }
        }
        count
    };
    let fs = a_fs.to_crs(log);
    let sf = a_sf.to_crs(log);
    log.info(CALLER, &format!("Number of nodes on interface: {ncount}"), 10);
    log.info(CALLER, &format!("Number of entries in slave-master coupling matrix: {}", fs.values.len()), 10);
    log.info(CALLER, &format!("Number of entries in master-slave coupling matrix: {}", sf.values.len()), 10);
    // SolverBasics.F90:8975-9036: without lumping, the slave's tied mass
    // rows become cross terms of `A_sf` (on its CRS pattern).
    let mut sf_mass = None;
    if !lumping {
        for (der, on) in [(1, do_damp), (2, do_mass)] {
            if !on {
                continue;
            }
            let mut vals = vec![0.0f64; sf.values.len()];
            let mut count = 0;
            if der == 1 {
                log.info(CALLER, "Creating cross-terms for damping matrix", 10);
            } else {
                log.info(CALLER, "Creating cross-terms for mass matrix", 10);
            }
            let der_m = if der == 1 { a_f.damp.as_mut() } else { a_f.mass.as_mut() }.expect("checked");
            for i in 0..n_nodes {
                let (Some(jf), Some(js)) = (f.at(i), s.at(i)) else { continue };
                for j in 0..dim {
                    let kf = fdofs * jf + j;
                    let ks = sdofs * js + j;
                    for k in der_m.row_ptr[kf]..der_m.row_ptr[kf + 1] {
                        if !inp.constrained_s[ks] {
                            if let Some(p) = entry(&sf, ks, der_m.col_idx[k] as usize) {
                                vals[p] += der_m.values[k];
                            }
                            count += 1;
                        }
                        der_m.values[k] = 0.0;
                    }
                }
            }
            log.info(CALLER, &format!("Number of entries at interface: {count}"), 10);
            if der == 2 {
                sf_mass = Some(vals);
            }
        }
    }
    Ok(Coupling { fs, sf, sf_mass })
}

/// The inputs of `FsiCouplingAssembly` besides the two matrices.
pub(crate) struct FsiInput<'a> {
    pub mesh: &'a dyn MeshView,
    pub log: &'a dyn Logger,
    pub fe: &'a crate::backend::FeBackend,
    pub model: &'a crate::model::Model,
    /// The block solve's section (`FS multiplier`, `SF multiplier`).
    pub master_params: &'a ParamMap,
    /// The fluid ("F") and the structure ("S").
    pub f: Side<'a>,
    pub s: Side<'a>,
    pub is_plate: bool,
    pub is_shell: bool,
    pub is_ns: bool,
    /// `Use Density` of the fluid's solver.
    pub use_density: bool,
    pub constrained_f: &'a [bool],
    pub constrained_s: &'a [bool],
    /// `A_s % MassValues` is there.
    pub structure_mass: bool,
}

/// `FsiCouplingAssembly` (SolverBasics.F90:7347) of a pressure fluid
/// (Helmholtz or a scalar static one) and a solid, shell or plate: the
/// coupling blocks `A_fs` (fluid rows) and `A_sf` (structure rows) from the
/// boundary mass matrices of the shared boundary elements. A velocity
/// fluid (`IsNS`) and a transient coupling are refused; the coupling's
/// mass values (`DoMass`) are not made.
pub(crate) fn fsi_coupling_assembly(inp: &FsiInput<'_>) -> Result<Coupling, SolverError> {
    const CALLER: &str = "FsiCouplingAssembly";
    let (mesh, log) = (inp.mesh, inp.log);
    log.info(CALLER, "Creating coupling matrix for FSI", 6);
    let (f, s) = (&inp.f, &inp.s);
    let (fdofs, sdofs) = (f.dofs, s.dofs);
    let (nf, ns) = (f.n, s.n);
    let mut a_fs = ListMatrix::new(nf, ns);
    let mut a_sf = ListMatrix::new(ns, nf);
    let shared = f.perm.iter().zip(s.perm).filter(|(&a, &b)| a != NO_DOF && b != NO_DOF).count();
    if shared == 0 {
        let c = Coupling { fs: a_fs.to_crs(log), sf: a_sf.to_crs(log), sf_mass: None };
        log.info(CALLER, "No shared nodes between fluid and structure! Nothing to do!", 6);
        return Ok(c);
    }
    if inp.is_plate {
        log.info(CALLER, "Assuming structure to be plate", 8);
    } else if inp.is_shell {
        log.info(CALLER, "Assuming structure to be shell", 8);
    } else {
        log.info(CALLER, "Assuming structure to be solid", 8);
    }
    if inp.is_ns {
        return Err(SolverError::Unsupported("FsiCouplingAssembly with a velocity (Navier-Stokes) fluid".into()));
    }
    log.info(CALLER, "Assuming fluid to have pressure", 8);
    if inp.use_density {
        log.info(CALLER, "The Helmholtz equation is multiplied by density", 10);
    }
    // More than 3 structure dofs: a harmonic coupling.
    let mut dim = 3;
    let harmonic;
    if inp.is_plate {
        harmonic = sdofs == 6;
        if !harmonic && sdofs != 3 {
            return Err(SolverError::fatal(CALLER, format!("Invalid number of dofs in plate solver: {sdofs}")));
        }
    } else if inp.is_shell {
        harmonic = sdofs == 12;
        if !harmonic && sdofs != 6 {
            return Err(SolverError::fatal(CALLER, format!("Invalid number of dofs in shell solver: {sdofs}")));
        }
    } else {
        harmonic = sdofs == 4 || sdofs == 6;
        if !harmonic && sdofs != 2 && sdofs != 3 {
            return Err(SolverError::fatal(CALLER, format!("Invalid number of dofs in elasticity solver: {sdofs}")));
        }
        if sdofs == 4 || sdofs == 2 {
            dim = 2;
        }
    }
    let sim_p = &inp.model.simulation;
    if harmonic {
        log.info(CALLER, "Assuming harmonic coupling matrix", 10);
    } else {
        log.info(CALLER, "Assuming real valued coupling matrix", 10);
        if sim_p.string("simulation type").is_some_and(|t| elmer_core::normalize_key(t) == "transient") {
            return Err(SolverError::Unsupported("a transient FsiCouplingAssembly".into()));
        }
        log.info(CALLER, "Assuming steady-state coupling matrix", 10);
        // SolverBasics.F90:7985-8010: with the structure's mass values a
        // second pass over the interface fills `A_fs % MassValues` (on the
        // pattern of the first). A steady block solve never reads them (the
        // block mode refuses eigen and transient systems), so they are not
        // made.
        if inp.structure_mass {
            log.info(CALLER, "Skipping the mass values of the coupling matrices: a steady block solve does not use them", 10);
        }
    }
    if harmonic && fdofs != 2 {
        return Err(SolverError::fatal(CALLER, format!("Inconsistent number of harmonic dofs in pressure solver: {fdofs}")));
    }
    if !harmonic && fdofs != 1 {
        return Err(SolverError::fatal(CALLER, format!("Inconsistent number of real dofs in pressure solver: {fdofs}")));
    }
    let pcomp = 1;
    let omega = if harmonic {
        2.0 * std::f64::consts::PI
            * sim_p.real("frequency").ok_or_else(|| SolverError::fatal(CALLER, "Frequency in Simulation list not found!"))?
    } else {
        0.0
    };
    log.info(CALLER, &format!("Fluid dofs {nf} with {fdofs} components"), 10);
    log.info(CALLER, &format!("Structure dofs {ns} with {sdofs} components"), 10);
    log.info(CALLER, &format!("Assuming {dim} active dimensions"), 10);
    // The outmost entry that sizes the list matrices.
    a_fs.add(nf - 1, ns - 1, 0.0);
    a_sf.add(ns - 1, nf - 1, 0.0);

    let mult_fs = inp.master_params.real("fs multiplier").unwrap_or(1.0);
    let mult_sf = inp.master_params.real("sf multiplier").unwrap_or(1.0);
    let mut tcount = 0;
    let mut ev = elmer_core::BasisEval::default();
    let nb = mesh.n_bulk();
    for t in nb..nb + mesh.n_boundary() {
        let e = ElemId(t as u32);
        let el = mesh.element(e);
        let idx = el.nodes;
        let n = idx.len();
        if idx.iter().any(|&k| f.at(k as usize).is_none()) || idx.iter().any(|&k| s.at(k as usize).is_none()) {
            continue;
        }
        let mut normal = surface_normal(mesh, e)?;
        // The fluid parent orients the normal.
        let fluid_parent = |p: Option<ElemId>| p.filter(|&p| mesh.element(p).nodes.iter().all(|&k| f.at(k as usize).is_some()));
        let Some(parent) = fluid_parent(el.parents[0]).or_else(|| fluid_parent(el.parents[1])) else { continue };
        tcount += 1;
        let pel = mesh.element(parent);
        let xyz: Vec<[f64; 3]> = idx.iter().map(|&k| mesh.coord(k)).collect();
        let mut c = [0.0f64; 3];
        let mut pc = [0.0f64; 3];
        for k in 0..3 {
            c[k] = xyz.iter().map(|x| x[k]).sum::<f64>() / n as f64;
            pc[k] = pel.nodes.iter().map(|&q| mesh.coord(q)[k]).sum::<f64>() / pel.nodes.len() as f64;
        }
        if (0..3).map(|k| (pc[k] - c[k]) * normal[k]).sum::<f64>() < 0.0 {
            normal = normal.map(|v| -v);
        }
        let mat = inp
            .model
            .body_of_tag(pel.tag)
            .and_then(|b| inp.model.body_params(b))
            .and_then(|b| b.material);
        let rho = mat.and_then(|m| m.real("density").or_else(|| m.real("equilibrium density")));
        let Some(rho) = rho else {
            return Err(SolverError::fatal(CALLER, "Fluid density not found in material"));
        };
        let coeff = if inp.use_density { omega * omega } else { rho * omega * omega };
        let mut mass = vec![vec![0.0f64; n]; n];
        for qp in inp.fe.quadrature.gauss_points(el.etype, None) {
            inp.fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal(CALLER, m))?;
            let val = qp.weight * ev.det_j;
            for i in 0..n {
                for j in 0..n {
                    mass[i][j] += val * ev.basis[i] * ev.basis[j];
                }
            }
        }
        // A_fs: the structure's Neumann load on the pressure equation.
        for i in 0..n {
            let pf = f.at(idx[i] as usize).expect("fluid node");
            let ifluid = if harmonic { fdofs * pf + 2 * (pcomp - 1) } else { fdofs * pf + pcomp - 1 };
            let free_f = !inp.constrained_f[ifluid];
            let free_fim = !harmonic || !inp.constrained_f[ifluid + 1];
            for j in 0..n {
                let ps = s.at(idx[j] as usize).expect("structure node");
                if !inp.is_plate {
                    for (k, &nk) in normal.iter().enumerate().take(dim) {
                        let val = mass[i][j] * nk;
                        if harmonic {
                            let js = sdofs * ps + 2 * k;
                            a_fs.add(ifluid, js, if free_f { mult_fs * val * coeff } else { 0.0 });
                            a_fs.add(ifluid + 1, js + 1, if free_fim { mult_fs * val * coeff } else { 0.0 });
                            a_fs.add(ifluid, js + 1, 0.0);
                            a_fs.add(ifluid + 1, js, 0.0);
                        } else {
                            let js = sdofs * ps + k;
                            // "Ensure correct matrix structure" (:7810):
                            // `-MultFS*val*0.001`, a default-kind REAL(4)
                            // literal widened to 1.0000000474974513e-3.
                            a_fs.add(ifluid, js, if free_f { -mult_fs * val * f64::from(0.001f32) } else { 0.0 });
                        }
                    }
                } else {
                    let mut val = mass[i][j];
                    if normal[2] < 0.0 {
                        val = -val;
                    }
                    let js = sdofs * ps;
                    if harmonic {
                        a_fs.add(ifluid, js, if free_f { mult_fs * val * coeff } else { 0.0 });
                        a_fs.add(ifluid + 1, js + 1, if free_fim { mult_fs * val * coeff } else { 0.0 });
                        a_fs.add(ifluid, js + 1, 0.0);
                        a_fs.add(ifluid + 1, js, 0.0);
                    } else if free_f {
                        a_fs.add(ifluid, js, -mult_fs * val);
                    }
                }
            }
        }
        // A_sf: the pressure's load on the structure.
        for i in 0..n {
            let pf = f.at(idx[i] as usize).expect("fluid node");
            let ifluid = if harmonic { fdofs * pf + 2 * (pcomp - 1) } else { fdofs * pf + pcomp - 1 };
            for j in 0..n {
                let ps = s.at(idx[j] as usize).expect("structure node");
                let mut put = |js: usize, val: f64| {
                    let free_s = !inp.constrained_s[js];
                    if harmonic {
                        let free_sim = !inp.constrained_s[js + 1];
                        a_sf.add(js, ifluid, if free_s { mult_sf * val } else { 0.0 });
                        a_sf.add(js + 1, ifluid + 1, if free_sim { mult_sf * val } else { 0.0 });
                        a_sf.add(js, ifluid + 1, 0.0);
                        a_sf.add(js + 1, ifluid, 0.0);
                    } else if free_s {
                        a_sf.add(js, ifluid, mult_sf * val);
                    }
                };
                if !inp.is_plate {
                    for (k, &nk) in normal.iter().enumerate().take(dim) {
                        let js = if harmonic { sdofs * ps + 2 * k } else { sdofs * ps + k };
                        put(js, mass[i][j] * nk);
                    }
                } else {
                    let val = if normal[2] < 0.0 { -mass[i][j] } else { mass[i][j] };
                    put(sdofs * ps, val);
                }
            }
        }
    }
    let fs = a_fs.to_crs(log);
    let sf = a_sf.to_crs(log);
    log.info(CALLER, &format!("Number of elements on interface: {tcount}"), 10);
    log.info(CALLER, &format!("Number of entries in fluid-structure matrix: {}", fs.values.len()), 10);
    log.info(CALLER, &format!("Number of entries in structure-fluid matrix: {}", sf.values.len()), 10);
    Ok(Coupling { fs, sf, sf_mass: None })
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::NullLogger;

    /// AddToMatrixElement sums in call order; List_ToCRSMatrix sorts the
    /// columns of each row.
    #[test]
    fn list_matrix_sums_and_sorts() {
        let mut a = ListMatrix::new(2, 3);
        a.add(1, 2, 0.0);
        a.add(0, 2, 1.0);
        a.add(0, 0, 2.0);
        a.add(0, 2, 0.5);
        let c = a.to_crs(&NullLogger);
        assert_eq!(c.row_ptr, vec![0, 2, 3]);
        assert_eq!(c.col_idx, vec![0, 2, 2]);
        assert_eq!(c.values, vec![2.0, 1.5, 0.0]);
    }

    /// FindMeshEdges' hexahedron edges, in Elmer's local order.
    #[test]
    fn hexahedron_edges() {
        let m = edge_map(808).unwrap();
        assert_eq!(m.len(), 12);
        assert_eq!(m[2], [3, 2]);
        assert_eq!(m[8], [0, 4]);
        assert_eq!(edge_map(404).unwrap()[3], [3, 0]);
        assert!(edge_map(612).is_none());
    }

    /// ReadSurfaceDirector: nodal unit directors by 1-based node id.
    #[test]
    fn director_file() {
        let dir = std::env::temp_dir().join(format!("elmer-director-{}", std::process::id()));
        std::fs::write(&dir, "3 0.0 0.0 2.0D0\n1 3 4 0\n").unwrap();
        let d = read_directors(dir.to_str().unwrap()).unwrap();
        let _ = std::fs::remove_file(&dir);
        assert_eq!(d[&2], [0.0, 0.0, 1.0]);
        assert_eq!(d[&0], [0.6, 0.8, 0.0]);
    }
}
