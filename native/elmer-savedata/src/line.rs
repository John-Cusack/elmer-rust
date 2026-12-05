//! `SaveLine` (`fem/src/modules/SaveData/SaveLine.F90`) for the existing-
//! boundary mode as a scheduled [`Solver`].
//!
//! Every boundary element whose boundary condition has the `Save Mask`
//! keyword (default `Save Line`) true contributes its nodes. The nodes are
//! numbered by first touch and, unless `Optimize Node Ordering = False`, in
//! Elmer's bandwidth-optimal order for the line (MeshBasics.F90
//! `MakePermUsingMask`), so a boundary curve comes out as an ordered
//! polyline. One row per node: the label columns, the three coordinates and
//! the requested variables.
//!
//! `Polyline Coordinates` with `Polyline Divisions` add points along each
//! line (`SavePolyLines`): a point is located in a bulk element with
//! `PointInElement` and the fields are interpolated there. Those rows are
//! tabulated and written sorted by their position along the lines, after
//! the others. `Show Norm Index` sums one column into the solver's norm.
//! Without divisions a single line in 2-D is intersected with the mesh
//! edges instead (nodal fields only), each point at SavePolyLines' SAVEd
//! `linepos` (see [`SaveLine::linepos`]). 3-D face intersections, circles,
//! isocurves, axis lines, heat flux columns and `Intersect Edge` /
//! `Intersect Coordinate` are refused.

use elmer_assembly::{rcm_order, ListMatrix};
use elmer_core::{normalize_key, ElemId, Params};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::shape::Shape;
use elmer_saveio::savedata::{append_text, line_names_text, line_row_text, LineColumns, LineNodeCounts, NamesMeta};
use elmer_solver::{tangent_directions, Solver, SolverCtx, SolverError, Variable};

use crate::plan::LinePlan;
use crate::scalars::{set_variable_norm, split_output_path};
use crate::view::{component_name, resolve_line, Resolved, VarView};

const CALLER: &str = "SaveLine";

/// One value column of the file.
struct Column<'a> {
    name: String,
    view: VarView<'a>,
}

/// Nodes of the saved line in file order, each with the boundary condition
/// that last touched it.
#[derive(Clone, Debug, Default)]
struct LineNodes {
    /// 0-based node indices.
    nodes: Vec<usize>,
    /// 1-based BC id per entry of `nodes`.
    bc: Vec<usize>,
}

/// The `SaveLine` solver.
pub struct SaveLine {
    plan: LinePlan,
    meta: fn() -> NamesMeta,
    line: Option<LineNodes>,
    /// SavePolyLines' `linepos` (`REAL(KIND=dp) :: linepos = 0`, so SAVEd):
    /// without divisions in 2-D GlobalToLocalCoords leaves it alone and
    /// each point adds `2*(Line-1)`, so it accumulates over the points, the
    /// lines and the visits. 0 along the first line of the first visit;
    /// a point past 0 is tabulated.
    linepos: f64,
}

impl SaveLine {
    pub(crate) fn new(plan: LinePlan, meta: fn() -> NamesMeta) -> Self {
        SaveLine {
            plan,
            meta,
            line: None,
            linepos: 0.0,
        }
    }

    pub fn plan(&self) -> &LinePlan {
        &self.plan
    }
}

/// `CreateListForSaving(Model, Params, .TRUE., UseGenericKeyword=.TRUE.)`
/// (Lists.F90) when the section names no `Variable 1`: every output field of
/// the mesh's variable list in order, a multi-dof variable through its
/// components unless it is `Displacement` or `Mesh Update`, and component
/// variables (`velocity 2`) through their vector.
pub(crate) fn default_variables(store: &elmer_solver::VariableStore, dim: usize) -> Vec<String> {
    let exists = |name: &str| store.resolve(name).is_some();
    let displacement_v = store.get("displacement").is_some();
    // ElmerVariables' order: each variable, then its components.
    let mut fields: Vec<(String, usize, usize, elmer_core::FieldKind)> = Vec::new();
    for (id, v) in store.iter() {
        if !v.output {
            continue;
        }
        fields.push((v.name.clone(), v.dofs, v.values.len(), v.kind));
        for c in store.component_names(id) {
            fields.push((c, 1, v.values.len() / v.dofs.max(1), v.kind));
        }
    }
    let mut out = Vec::new();
    for (fname, dofs, len, kind) in &fields {
        if *kind == elmer_core::FieldKind::Global || *len == *dofs {
            continue;
        }
        let mut name = fname.clone();
        let set = match fname.as_str() {
            "coordinate 1" | "coordinate 2" | "coordinate 3" => false,
            "mesh update 1" | "mesh update 2" | "mesh update 3" => false,
            "mesh update" | "displacement" => true,
            _ if *dofs > 1 => false,
            _ => {
                let mut set = true;
                let mut is_vector = false;
                let index = fname.rsplit_once(' ').filter(|(_, t)| t.bytes().all(|b| b.is_ascii_digit()));
                let comp = index.and_then(|(_, t)| t.parse::<usize>().ok()).unwrap_or(0);
                let base = index.map_or(fname.as_str(), |(b, _)| b);
                let parent = index.and_then(|(b, _)| store.resolve(b)).map(|_| store.get(base));
                if let Some(parent) = parent {
                    let pd = parent.map_or(1, |v| v.dofs);
                    is_vector = pd == dim || pd == 3;
                    set = comp == 1 || !is_vector;
                } else if comp == 1 {
                    if exists(&format!("{base} {dim}")) {
                        is_vector = !exists(&format!("{base} 4"));
                    }
                } else if (comp == 2 || comp == 3) && exists(&format!("{base} 1")) {
                    set = exists(&format!("{base} 4"));
                    if !set && comp == 2 && dim == 3 {
                        set = !exists(&format!("{base} {dim}"));
                    }
                }
                if set && is_vector {
                    name = base.to_string();
                }
                set && !(name == "displacement" && displacement_v)
            }
        };
        if set {
            out.push(name);
        }
    }
    out
}

/// `VariableGetN` for every `Variable n` up to the first one that does not
/// resolve, then the columns they add.
fn columns<'a>(ctx: &'a SolverCtx<'_>, plan: &LinePlan) -> Result<Vec<Column<'a>>, SolverError> {
    let mut cols = Vec::new();
    for (i, name) in plan.variables.iter().enumerate() {
        match resolve_line(&ctx.sim.vars, name)? {
            None => {
                ctx.warn("VariableGetN", &format!("Variable given but not found: {name}"));
                break;
            }
            Some(Resolved::Global(_) | Resolved::GlobalComponent(..)) => {
                return Err(SolverError::Unsupported(format!(
                    "{CALLER}: Variable {} is a global variable",
                    i + 1
                )))
            }
            Some(Resolved::Field(v)) if v.ncomp == 1 => cols.push(Column {
                name: name.clone(),
                view: v,
            }),
            Some(Resolved::Field(v)) => {
                for k in 0..v.ncomp {
                    cols.push(Column {
                        name: component_name(name, k + 1),
                        view: VarView {
                            offset: v.offset + k,
                            ncomp: 1,
                            ..v
                        },
                    });
                }
            }
            Some(Resolved::Components { count, .. }) => {
                for k in 1..=count {
                    let alias = component_name(name, k);
                    let Some(Resolved::Field(v)) = resolve_line(&ctx.sim.vars, &alias)? else {
                        return Err(SolverError::fatal(CALLER, format!("component {alias} vanished")));
                    };
                    cols.push(Column { name: alias, view: v });
                }
            }
        }
    }
    Ok(cols)
}

/// `MakePermUsingMask` over the boundary elements and the `BoundaryIndex`
/// bookkeeping of `SaveExistingLines`.
fn find_line(ctx: &SolverCtx<'_>, plan: &LinePlan) -> Result<LineNodes, SolverError> {
    let m = &ctx.sim.model;
    if m.body_forces.iter().any(|b| b.get(&plan.mask).is_some()) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: Save Mask '{}' on a Body Force",
            plan.mask
        )));
    }
    let nb = ctx.mesh.n_bulk() as u32;
    let nbound = ctx.mesh.n_boundary() as u32;
    // Elements whose BC has the mask true, in mesh order.
    let hit: Vec<ElemId> = (nb..nb + nbound)
        .map(ElemId)
        .filter(|&e| ctx.bc_params(e).is_some_and(|bc| bc.logical(&plan.mask) == Some(true)))
        .collect();
    let parallel = ctx.comm.size() > 1;
    // In parallel every rank takes part in the exchange below.
    if hit.is_empty() && !parallel {
        return Ok(LineNodes::default());
    }

    // First-touch numbering, 1-based as in the Fortran.
    let n_all = ctx.mesh.n_nodes();
    let mut perm = vec![0usize; n_all];
    let mut k = 0;
    for &e in &hit {
        for &n in ctx.mesh.element(e).nodes {
            if perm[n as usize] == 0 {
                k += 1;
                perm[n as usize] = k;
            }
        }
    }

    // MakePermUsingMask with ParallelComm: a shared node another
    // partition numbered is appended, by the least such neighbour rank and
    // then in that neighbour's node order. Each holder offers
    // -(rank * 2^32 + local index) for the nodes it numbered, so the
    // greatest offer is the first one Fortran receives.
    if parallel {
        const NONE: f64 = f64::MIN;
        let parts = ctx.sim.node_parts();
        let shared = |i: usize| parts.is_some_and(|p| p[i].len() > 1);
        let me = ctx.comm.rank() as f64 * 4_294_967_296.0;
        let mut offer: Vec<f64> = (0..n_all)
            .map(|i| if perm[i] > 0 && shared(i) { -(me + i as f64) } else { NONE })
            .collect();
        ctx.nodes_max(&mut offer)?;
        let mut new: Vec<(f64, usize)> = (0..n_all)
            .filter(|&i| perm[i] == 0 && offer[i] > NONE)
            .map(|i| (-offer[i], i))
            .collect();
        new.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, i) in new {
            k += 1;
            perm[i] = k;
        }
    }
    if k == 0 {
        return Ok(LineNodes::default());
    }

    if plan.optimize_order.unwrap_or(!parallel) {
        // The first node of the numbering becomes the corner with the least
        // x + y + z.
        let mut best = (f64::MAX, 0usize);
        for (i, &p) in perm.iter().enumerate() {
            if p > 0 {
                let c = ctx.mesh.coord(i as u32);
                let d = c[0] + c[1] + c[2];
                if d < best.0 {
                    best = (d, i);
                }
            }
        }
        let first = perm.iter().position(|&p| p == 1).expect("node numbered 1");
        perm[first] = perm[best.1];
        perm[best.1] = 1;

        let mut list = ListMatrix::new(k);
        for &e in &hit {
            let nodes = ctx.mesh.element(e).nodes;
            for &a in nodes {
                for &b in nodes {
                    list.add(perm[a as usize] - 1, (perm[b as usize] - 1) as u32);
                }
            }
        }
        let new_index = rcm_order(&list);
        for p in perm.iter_mut().filter(|p| **p > 0) {
            *p = new_index[*p - 1] as usize + 1;
        }
    }

    let mut inv = vec![0usize; k];
    for (i, &p) in perm.iter().enumerate() {
        if p > 0 {
            inv[p - 1] = i;
        }
    }
    // The last boundary element that touches a node names its BC. Like the
    // Fortran, only elements whose nodes are all on the line count, and the
    // keyword has to be present on the BC (its value is not looked at).
    let mut bc_of = vec![0usize; k];
    // In parallel only the partition's own elements (`PartIndex == myPE`).
    let halo = ctx.sim.halo_elements();
    for e in (nb..nb + nbound).map(ElemId) {
        if halo.is_some_and(|h| h[e.0 as usize]) {
            continue;
        }
        let nodes = ctx.mesh.element(e).nodes;
        if nodes.iter().any(|&n| perm[n as usize] == 0) {
            continue;
        }
        let Some(id) = ctx.bc_id(e) else { continue };
        if ctx.sim.model.boundary_conditions[id - 1].get(&plan.mask).is_none() {
            continue;
        }
        for &n in nodes {
            bc_of[perm[n as usize] - 1] = id;
        }
    }
    Ok(LineNodes { nodes: inv, bc: bc_of })
}

/// `GetElementCorners`.
fn corners(code: u16) -> usize {
    match code / 100 {
        1 => 1,
        2 => 2,
        3 => 3,
        4 | 5 => 4,
        6 => 5,
        7 => 6,
        _ => 8,
    }
}

/// One `SavePolyLines` point: its position along the lines, labels, values.
struct PolyRow {
    pos: f64,
    labels: Vec<i64>,
    values: Vec<f64>,
}

/// `SavePolyLines` with `Polyline Divisions` (SaveLine.F90:1608): rows in
/// visiting order, and the number of points (`SaveNodes(2)`). Index loops as
/// in the Fortran.
#[allow(clippy::needless_range_loop)]
fn polyline_rows(
    ctx: &SolverCtx<'_>,
    plan: &LinePlan,
    cols: &[Column<'_>],
    label: &dyn Fn(usize, usize) -> Vec<i64>,
) -> Result<(Vec<PolyRow>, usize), SolverError> {
    let dim = ctx.mesh.dim();
    let eps = 1.0e-5;
    let mask_perm = ctx.primary().and_then(|f| f.perm.map(<[u32]>::to_vec));
    // `Var % Solver` of each column when it has p elements: the slot whose
    // primary variable has the column's permutation.
    let mut psolver: Vec<Option<std::sync::Arc<dyn elmer_solver::SolverDofs>>> = Vec::with_capacity(cols.len());
    for c in cols {
        let owner = c.view.perm.and_then(|cp| {
            (0..ctx.sim.slots.len()).find_map(|ix| {
                let d = ctx.sim.slot_dofs(ix)?;
                let v = ctx.sim.slots[ix].variable?;
                let vp = ctx.sim.vars.by_id(v).perm.as_deref()?;
                (std::ptr::eq(vp, cp)).then_some(d)
            })
        });
        if owner.is_some() && (c.view.elemental || c.view.dg || c.view.ip) {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: polyline values of the DG or elemental field '{}' of a p-element solver",
                c.name
            )));
        }
        // EvaluateVariableAtGivenPoint's IP branch takes `fip` only for a
        // one-dof variable; with more dofs it reads whatever the previous
        // call left there (ElementUtils.F90, `IF( Var % Dofs > 1 ) CONTINUE`).
        if c.view.ip && c.view.stride > 1 {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: polyline values of the {}-component IP field '{}'",
                c.view.stride, c.name
            )));
        }
        if !c.view.elemental && !c.view.dg && !c.view.ip && owner.is_none() && c.view.n_perm() > ctx.mesh.n_nodes() {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: polyline values of the non-nodal field '{}'",
                c.name
            )));
        }
        psolver.push(owner);
    }
    // `PickDGIndexes` of a DG field (`Element % DGIndexes`).
    let dg = if cols.iter().any(|c| c.view.dg) {
        Some(
            ctx.sim
                .dg_indexes
                .as_ref()
                .ok_or_else(|| SolverError::fatal(CALLER, "a DG field without the mesh's DG indexes"))?,
        )
    } else {
        None
    };
    let fe = if cols.iter().any(|c| c.view.ip) {
        Some(
            ctx.sim
                .backends
                .fe
                .as_ref()
                .ok_or_else(|| SolverError::NotWired("basis and quadrature for IP variables (elmer-fe)".into()))?,
        )
    } else {
        None
    };
    // `CSymmetry` of Ip2DgFieldInElement.
    let axi = ctx
        .sim
        .model
        .simulation
        .string("coordinate system")
        .is_some_and(|c| matches!(elmer_core::normalize_key(c).as_str(), "axi symmetric" | "cylindric symmetric"));
    let mut pslots = Vec::new();
    let mut peval = elmer_core::BasisEval::default();
    let mut rows = Vec::new();
    let mut count = 0usize;
    let mut basis = vec![0.0; 27];
    for (li, &(a, b)) in plan.polylines.iter().enumerate() {
        let line = li + 1;
        let mut r0 = a;
        let mut r1 = b;
        if dim != 3 || plan.polyline_cols < 3 {
            r0[2] = 0.0;
            r1[2] = 0.0;
        }
        let dr = [r1[0] - r0[0], r1[1] - r0[1], r1[2] - r0[2]];
        let s = (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]).sqrt();
        let ln = dr.map(|x| x / s);
        let (t1, t2) = tangent_directions(ln);
        let nsize = plan.divisions[li].max(0) as usize;
        let mut tag = vec![false; nsize + 1];
        for e in (0..ctx.mesh.n_bulk() as u32).map(ElemId) {
            let el = ctx.mesh.element(e);
            if let Some(p) = &mask_perm {
                if el.nodes.iter().any(|&k| p.get(k as usize).is_none_or(|&q| q == elmer_core::NO_DOF)) {
                    continue;
                }
            }
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let (mut mn, mut mx) = ([0.0; 3], [0.0; 3]);
            for (i, x) in xyz.iter().take(corners(el.etype.0)).enumerate() {
                let ds = [(x[0] - r0[0]) / s, (x[1] - r0[1]) / s, (x[2] - r0[2]) / s];
                let dot = |v: &[f64; 3]| ds[0] * v[0] + ds[1] * v[1] + ds[2] * v[2];
                let lc = [dot(&ln), dot(&t1), dot(&t2)];
                if i == 0 {
                    (mn, mx) = (lc, lc);
                } else {
                    for j in 0..3 {
                        mn[j] = mn[j].min(lc[j]);
                        mx[j] = mx[j].max(lc[j]);
                    }
                }
            }
            if mn[1] * mx[1] > eps || (dim == 3 && mn[2] * mx[2] > eps) {
                continue;
            }
            let imin = ((nsize as f64 * mn[0]).ceil()).max(0.0) as usize;
            let fmax = (nsize as f64 * mx[0]).floor();
            if fmax < 0.0 {
                continue;
            }
            let imax = (fmax as usize).min(nsize);
            let shape = Shape::get(el.etype.0)
                .ok_or_else(|| SolverError::Unsupported(format!("{CALLER}: polylines through element type {}", el.etype.0)))?;
            for i in imin..=imax {
                if tag[i] {
                    continue;
                }
                let g: [f64; 3] = std::array::from_fn(|d| r0[d] + i as f64 * dr[d] / nsize as f64);
                let tol = PointTol { local: Some(eps), ..PointTol::default() };
                let probe = point_in_element(shape, &xyz, g, tol, false, dim);
                if !probe.inside {
                    continue;
                }
                let n = xyz.len();
                basis.resize(n, 0.0);
                shape.basis(probe.uvw, &mut basis[..n]);
                tag[i] = true;
                count += 1;
                let pos = i as f64 / nsize as f64 + 2.0 * (line - 1) as f64;
                // EvaluateVariableAtGivenPoint: SUM( Basis * Values ) over the
                // element's nodes, 0 where some node has no value.
                let mut values = Vec::with_capacity(3 + cols.len());
                for d in 0..3 {
                    let mut acc = 0.0;
                    for k in 0..n {
                        acc += basis[k] * xyz[k][d];
                    }
                    values.push(acc);
                }
                for (c, ps) in cols.iter().zip(&psolver) {
                    // A p field (`pElem`): the p basis at the point in the p
                    // reference element (`ConvertToPReference`), over the
                    // element's dofs, 0 unless all of them have a value.
                    if let Some(d) = ps.as_ref().filter(|d| d.is_p_element(e)) {
                        d.element_slots(e, &mut pslots);
                        if pslots.contains(&elmer_core::NO_DOF) {
                            values.push(0.0);
                            continue;
                        }
                        let mut uvw = probe.uvw;
                        if el.etype.0 / 100 == 3 {
                            uvw[0] = 2.0 * uvw[0] + uvw[1] - 1.0;
                            uvw[1] *= 3.0f64.sqrt();
                        } else if el.etype.0 / 100 != 4 {
                            return Err(SolverError::Unsupported(format!(
                                "{CALLER}: polyline values of a p field on element type {}",
                                el.etype.0
                            )));
                        }
                        let pxyz: Vec<[f64; 3]> = d.element_nodes(e).iter().map(|&k| ctx.mesh.coord(k)).collect();
                        d.element_basis_scalar(e)
                            .and_then(|b| b.eval(el.etype, &pxyz, uvw, &mut peval))
                            .map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let mut acc = 0.0;
                        for (k, &sl) in pslots.iter().enumerate() {
                            acc += peval.basis[k] * c.view.at(sl as usize, 0);
                        }
                        values.push(acc);
                        continue;
                    }
                    // An IP field (EvaluateVariableAtGivenPoint's IpVar
                    // branch): the element's `l` point values, `Var %
                    // Values(i1+1:i2)` between `Var % Perm(ElementIndex)`
                    // and `Var % Perm(ElementIndex+1)`, fitted to nodal
                    // values by Ip2DgFieldInElement and summed with the
                    // nodal basis at the point; 0 when the element has none.
                    if c.view.ip {
                        if ctx.sim.slots.iter().enumerate().any(|(ix, _)| ctx.sim.slot_dofs(ix).is_some_and(|d| d.is_p_element(e))) {
                            return Err(SolverError::Unsupported(format!(
                                "{CALLER}: polyline values of the IP field '{}' on a p element",
                                c.name
                            )));
                        }
                        let offs = c.view.perm.ok_or_else(|| SolverError::fatal(CALLER, "an IP field without offsets"))?;
                        let t = e.0 as usize;
                        let (i1, i2) = if offs.len() > t + 1 { (offs[t] as usize, offs[t + 1] as usize) } else { (0, 0) };
                        if i2 <= i1 {
                            values.push(0.0);
                            continue;
                        }
                        let fe = fe.ok_or_else(|| SolverError::fatal(CALLER, "no element basis for an IP field"))?;
                        let fdg = elmer_solver::ip_to_dg_in_element(fe, el.etype, &xyz, &c.view.values[i1..i2], 1, axi)?;
                        let mut acc = 0.0;
                        for k in 0..n {
                            acc += basis[k] * fdg[0][k];
                        }
                        values.push(acc);
                        continue;
                    }
                    // An elemental field: the element's own value
                    // (`Var % Perm(Element % ElementIndex)`), 0 without one.
                    if c.view.elemental {
                        values.push(c.view.slot(e.0 as usize).map_or(0.0, |s| c.view.at(s, 0)));
                        continue;
                    }
                    // A DG field: over the element's DG indexes.
                    let slots: Option<Vec<usize>> = match dg.filter(|_| c.view.dg) {
                        Some(ix) => ix.index.get(e.0 as usize).and_then(|ix| {
                            ix.iter().map(|&d| if d == elmer_core::NO_DOF { None } else { c.view.slot(d as usize) }).collect()
                        }),
                        None => el.nodes.iter().map(|&k| c.view.slot(k as usize)).collect(),
                    };
                    values.push(match slots {
                        Some(sl) => {
                            let mut acc = 0.0;
                            for k in 0..n {
                                acc += basis[k] * c.view.at(sl[k], 0);
                            }
                            acc
                        }
                        None => 0.0,
                    });
                }
                rows.push(PolyRow { pos, labels: label(line, i), values });
            }
        }
    }
    Ok((rows, count))
}

/// `LUDecomp` then `InvertMatrix` (LinearAlgebra.F90) on a column-major
/// `n x n` matrix, as `elmer_fe::lu` ports them (elmer-fe is not a
/// dependency of this crate). `None` when a pivot is zero
/// (`Fatal('InvertMatrix')`).
#[allow(clippy::needless_range_loop)]
fn invert_matrix(a: &mut [f64], n: usize) -> Option<()> {
    let ix = |i: usize, j: usize| i + j * n;
    let mut pivot = vec![0usize; n];
    // LUDecomp: column pivoting, the diagonal replaced by its reciprocal.
    for i in 0..n {
        let mut j = i;
        for k in i + 1..n {
            if a[ix(i, k)].abs() > a[ix(i, j)].abs() {
                j = k;
            }
        }
        if a[ix(i, j)].abs() == 0.0 {
            return None;
        }
        pivot[i] = j;
        if j != i {
            for k in 0..=i {
                a.swap(ix(k, j), ix(k, i));
            }
        }
        for k in i + 1..n {
            a[ix(i, k)] /= a[ix(i, i)];
        }
        for k in i + 1..n {
            if j != i {
                a.swap(ix(k, i), ix(k, j));
            }
            for l in i + 1..n {
                a[ix(k, l)] -= a[ix(k, i)] * a[ix(i, l)];
            }
        }
    }
    pivot[n - 1] = n - 1;
    for i in 0..n {
        if a[ix(i, i)].abs() == 0.0 {
            return None;
        }
        a[ix(i, i)] = 1.0 / a[ix(i, i)];
    }
    // INV(U)
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = -a[ix(i, j)];
            for k in i + 1..j {
                s -= a[ix(i, k)] * a[ix(k, j)];
            }
            a[ix(i, j)] = s;
        }
    }
    // INV(L)
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = 0.0;
            for k in i + 1..=j {
                s -= a[ix(j, k)] * a[ix(k, i)];
            }
            a[ix(j, i)] = a[ix(i, i)] * s;
        }
    }
    // A = INV(AP)
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in i.max(j)..n {
                if k != i {
                    s += a[ix(i, k)] * a[ix(k, j)];
                } else {
                    s += a[ix(k, j)];
                }
            }
            a[ix(i, j)] = s;
        }
    }
    // A = INV(A) (at last)
    for i in (0..n).rev() {
        if pivot[i] != i {
            for j in 0..n {
                a.swap(ix(i, j), ix(pivot[i], j));
            }
        }
    }
    Some(())
}

/// `GlobalToLocalCoords` (SaveLine.F90) in 2-D: where the line `(l0, l1)`
/// crosses the edge `(p0, p1)`, as the edge's local coordinate `u`; `None`
/// when they are (almost) parallel or do not cross.
fn edge_crossing(l0: [f64; 3], l1: [f64; 3], p0: [f64; 3], p1: [f64; 3], eps: f64) -> Result<Option<f64>, SolverError> {
    let eps2 = f64::MIN_POSITIVE.sqrt();
    // A(i,j) column-major.
    let mut a = [l1[0] - l0[0], l1[1] - l0[1], p0[0] - p1[0], p0[1] - p1[1]];
    let det = a[0] * a[3] - a[2] * a[1];
    let abs = (0.0 + a[0].abs() + a[2].abs()) * (0.0 + a[1].abs() + a[3].abs());
    if det.abs() <= eps * abs + eps2 {
        return Ok(None);
    }
    let b = [p0[0] - l0[0], p0[1] - l0[1]];
    if invert_matrix(&mut a, 2).is_none() {
        return Err(SolverError::fatal("InvertMatrix", "inversion needs successful LU-decomposition"));
    }
    // MATMUL(A(1:2,1:2), B(1:2)).
    let c = [0.0 + a[0] * b[0] + a[2] * b[1], 0.0 + a[1] * b[0] + a[3] * b[1]];
    // `ANY(C < 0) .OR. ANY(C > 1)`: a NaN passes.
    #[allow(clippy::manual_range_contains)]
    if c.iter().any(|&x| x < 0.0 || x > 1.0) {
        return Ok(None);
    }
    Ok(Some(-1.0 + 2.0 * c[1]))
}

/// `SavePolyLines` without `Polyline Divisions` in 2-D (SaveLine.F90:1806):
/// the line is intersected with each edge of `Mesh % Edges`, in their
/// order, and the fields interpolated there with the edge's basis. A point
/// at a node (`1 - MAXVAL(Basis) < 1e-3`) is saved once per line. Labels
/// `MaxBoundary` (0 before the first line: no BC has the Save Mask) plus
/// the line, and the node nearest the point. The position is the SAVEd
/// `linepos` plus `2*(Line-1)` at each point.
fn polyline_edge_rows(
    ctx: &SolverCtx<'_>,
    plan: &LinePlan,
    cols: &[Column<'_>],
    label: &dyn Fn(usize, usize) -> Vec<i64>,
    linepos: &mut f64,
) -> Result<(Vec<PolyRow>, usize), SolverError> {
    if ctx.mesh.dim() == 3 {
        return polyline_face_rows(ctx, plan, cols, label, linepos);
    }
    if ctx.mesh.dim() != 2 {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: polylines without Polyline Divisions in {}-D",
            ctx.mesh.dim()
        )));
    }
    if ctx.sim.model.boundary_conditions.iter().any(|b| b.get(&plan.mask).is_some()) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: polylines without Polyline Divisions together with Save Mask boundaries (MaxBoundary)"
        )));
    }
    for c in cols {
        if c.view.elemental || c.view.dg || c.view.ip || c.view.n_perm() > ctx.mesh.n_nodes() {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: edge-intersection values of the non-nodal field '{}'",
                c.name
            )));
        }
        // A field of a p-element solver (`pElem` on the edge): its edge
        // has the solver's edge dofs after the nodes. Without any, the p
        // line basis 0.5*(1 -+ u) has the nodal basis's bits and the value
        // is the nodal one; with them it is refused.
        let owner = c.view.perm.and_then(|cp| {
            (0..ctx.sim.slots.len()).find_map(|ix| {
                let d = ctx.sim.slot_dofs(ix)?;
                let v = ctx.sim.slots[ix].variable?;
                let vp = ctx.sim.vars.by_id(v).perm.as_deref()?;
                std::ptr::eq(vp, cp).then_some(d)
            })
        });
        if let Some(d) = owner {
            let mut slots = Vec::new();
            for e in (0..ctx.mesh.n_bulk() as u32).map(ElemId) {
                d.element_slots(e, &mut slots);
                if slots.len() > d.element_nodes(e).len() + d.element_bdofs(e) {
                    return Err(SolverError::Unsupported(format!(
                        "{CALLER}: edge-intersection values of the p field '{}' with edge dofs",
                        c.name
                    )));
                }
            }
        }
    }
    // FindMeshEdges2D: the bulk elements' edges in first-visit order.
    for e in 0..ctx.mesh.n_bulk() as u32 {
        let el = ctx.mesh.element(ElemId(e));
        if !matches!(el.etype.0, 303 | 404) {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: edge intersections on element type {} (only linear triangles and quadrilaterals)",
                el.etype.0
            )));
        }
    }
    let edges = elmer_solver::dg_edges(ctx.mesh)?;
    let shape = Shape::get(202).ok_or_else(|| SolverError::fatal(CALLER, "no 202 element"))?;
    let mut rows = Vec::new();
    let mut count = 0usize;
    let mut basis = [0.0; 2];
    for (li, &(a, b)) in plan.polylines.iter().enumerate() {
        let line = li + 1;
        let (l0, l1) = ([a[0], a[1], 0.0], [b[0], b[1], 0.0]);
        let max_boundary = line;
        let mut tag = vec![false; ctx.mesh.n_nodes() + 1];
        for (_, _, nodes) in &edges {
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| {
                let c = ctx.mesh.coord(k);
                [c[0], c[1], 0.0]
            }).collect();
            let Some(u) = edge_crossing(l0, l1, xyz[0], xyz[1], plan.det_epsilon)? else {
                continue;
            };
            shape.basis([u, 0.0, 0.0], &mut basis);
            let maxind = if basis[0] < basis[1] { 1 } else { 0 };
            let node = nodes[maxind] as usize + 1;
            if 1.0 - basis[0].max(basis[1]) < 1.0e-3 {
                if tag[node] {
                    continue;
                }
                tag[node] = true;
            }
            count += 1;
            // EvaluateVariableAtGivenPoint over the edge's nodes.
            let mut values = Vec::with_capacity(3 + cols.len());
            for d in 0..3 {
                let mut acc = 0.0;
                for k in 0..2 {
                    acc += basis[k] * ctx.mesh.coord(nodes[k])[d];
                }
                values.push(acc);
            }
            for c in cols {
                let slots: Option<Vec<usize>> = nodes.iter().map(|&k| c.view.slot(k as usize)).collect();
                values.push(match slots {
                    Some(sl) => {
                        let mut acc = 0.0;
                        for k in 0..2 {
                            acc += basis[k] * c.view.at(sl[k], 0);
                        }
                        acc
                    }
                    None => 0.0,
                });
            }
            *linepos += (2 * (line - 1)) as f64;
            rows.push(PolyRow { pos: *linepos, labels: label(max_boundary, node), values });
        }
    }
    // Points of the first line share the position once it is past 0 (a
    // later visit): CloseLineFile then keeps or skips tied rows by SortR's
    // order of equal keys, compared in its descending array but written
    // ascending.
    let mut pos: Vec<f64> = rows.iter().map(|r| r.pos).filter(|&p| p > 0.0).collect();
    pos.sort_by(f64::total_cmp);
    if pos.windows(2).any(|w| (w[1] - w[0]).abs() < f64::EPSILON) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: polyline points without Polyline Divisions at tied positions (the first line past the first visit)"
        )));
    }
    Ok((rows, count))
}

/// `GlobalToLocalCoords` (SaveLine.F90:452-583) in 3-D: where the line
/// `(l0, l1)` crosses the face with corners `p` (a quadrilateral as the
/// triangles 1-2-3, then 1-4-3), as the face's local `(u, v)`. Each split
/// whose system is not (almost) singular sets `linepos` to its `C(1)`, the
/// position along the line, whether or not the point is inside.
fn face_crossing(l0: [f64; 3], l1: [f64; 3], p: &[[f64; 3]], eps: f64, linepos: &mut f64) -> Result<Option<[f64; 2]>, SolverError> {
    let eps2 = f64::MIN_POSITIVE.sqrt();
    let corners = p.len().min(4);
    for split in 0..=corners.saturating_sub(3) {
        // A(i,j) column-major: the line, then two edges of the face.
        let q = if split == 0 { p[1] } else { p[3] };
        let mut a = [0.0; 9];
        for i in 0..3 {
            a[i] = l1[i] - l0[i];
            a[i + 3] = p[0][i] - q[i];
            a[i + 6] = p[0][i] - p[2][i];
        }
        let m = |i: usize, j: usize| a[(i - 1) + 3 * (j - 1)];
        let det = m(1, 1) * (m(2, 2) * m(3, 3) - m(2, 3) * m(3, 2)) - m(1, 2) * (m(2, 1) * m(3, 3) - m(2, 3) * m(3, 1))
            + m(1, 3) * (m(2, 1) * m(3, 2) - m(2, 2) * m(3, 1));
        let row = |i: usize| 0.0 + m(i, 1).abs() + m(i, 2).abs() + m(i, 3).abs();
        let abs = row(1) * row(2) * row(3);
        if det.abs() <= eps * abs + eps2 {
            continue;
        }
        let b = [p[0][0] - l0[0], p[0][1] - l0[1], p[0][2] - l0[2]];
        if invert_matrix(&mut a, 3).is_none() {
            return Err(SolverError::fatal("InvertMatrix", "inversion needs successful LU-decomposition"));
        }
        // MATMUL(A(1:3,1:3), B(1:3)).
        let c: [f64; 3] = std::array::from_fn(|i| 0.0 + a[i] * b[0] + a[i + 3] * b[1] + a[i + 6] * b[2]);
        *linepos = c[0];
        // `ANY(C < 0) .OR. ANY(C > 1)`: a NaN passes.
        #[allow(clippy::manual_range_contains)]
        if c.iter().any(|&x| x < 0.0 || x > 1.0) {
            continue;
        }
        if c[1] + c[2] > 1.0 {
            continue;
        }
        return Ok(Some(if corners < 4 {
            [c[1], c[2]]
        } else if split == 0 {
            [2.0 * (c[1] + c[2]) - 1.0, 2.0 * c[2] - 1.0]
        } else {
            [2.0 * c[2] - 1.0, 2.0 * (c[1] + c[2]) - 1.0]
        }));
    }
    Ok(None)
}

/// `SavePolyLines` without `Polyline Divisions` in 3-D (SaveLine.F90:
/// 1806-1856): each line is intersected with each face of `Mesh % Faces`
/// (FindMeshFaces3D, MeshBasics.F90:4135: first-visit order, nodes as the
/// first bulk parent's face map has them) and the fields evaluated on the
/// face itself (EvaluateVariableAtGivenPoint, ElementUtils.F90:3735, with
/// the face as `Element` and no `Parent`). A point at a node (`1 -
/// MAXVAL(Basis) < 1e-3`) is saved once per line. Labels `MaxBoundary`
/// plus the line, and the node nearest the point; the position is the
/// crossing's `C(1)` plus `2*(Line-1)`.
///
/// The face has `ElementIndex` = its face number, so an elemental or IP
/// field reads the entry of the bulk element with that number: `Var %
/// Perm(face)` and, for IP, `Var % Perm(face)..Var % Perm(face+1)` fitted
/// to the face triangle by Ip2DgFieldInElement (`GaussPoints(face, l)`). A
/// DG field takes `PickDGIndexes` of the face: the DG indexes of its left,
/// else right, parent at the face's nodes, the first parent all of whose
/// DG indexes have a value.
#[allow(clippy::needless_range_loop)]
fn polyline_face_rows(
    ctx: &SolverCtx<'_>,
    plan: &LinePlan,
    cols: &[Column<'_>],
    label: &dyn Fn(usize, usize) -> Vec<i64>,
    linepos: &mut f64,
) -> Result<(Vec<PolyRow>, usize), SolverError> {
    if plan.polyline_cols < 3 {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: 3-D face intersections with fewer than 3 Polyline Coordinates columns"
        )));
    }
    if ctx.sim.model.boundary_conditions.iter().any(|b| b.get(&plan.mask).is_some()) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: polylines without Polyline Divisions together with Save Mask boundaries (MaxBoundary)"
        )));
    }
    // FindMeshFaces3D's faces of the linear elements only: a quadratic
    // element's faces carry its mid-edge nodes (and `corners = MIN(n,4)`).
    let nb = ctx.mesh.n_bulk();
    for e in (0..nb as u32).map(ElemId) {
        let code = ctx.mesh.element(e).etype.0;
        if !matches!(code, 504 | 706 | 808) {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: face intersections on element type {code} (only linear tetrahedra, wedges and bricks)"
            )));
        }
        // `isActivePElement` of a face and the p basis on it.
        if (0..ctx.sim.slots.len()).any(|ix| ctx.sim.slot_dofs(ix).is_some_and(|d| d.is_p_element(e))) {
            return Err(SolverError::Unsupported(format!("{CALLER}: face intersections in a mesh with p elements")));
        }
    }
    let n_elements = nb + ctx.mesh.n_boundary();
    for c in cols {
        if !c.view.elemental && !c.view.dg && !c.view.ip && c.view.n_perm() > ctx.mesh.n_nodes() {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: face-intersection values of the edge or non-nodal field '{}'",
                c.name
            )));
        }
        if c.view.ip && c.view.stride > 1 {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: polyline values of the {}-component IP field '{}'",
                c.view.stride, c.name
            )));
        }
        // CreateIpPerm: `IpOffset(NumberOfBulkElements +
        // NumberOfBoundaryElements + 1)`; its size decides which faces read one.
        if c.view.ip && c.view.perm.is_none_or(|p| p.len() != n_elements + 1) {
            return Err(SolverError::fatal(CALLER, format!("the IP field '{}' without its element offsets", c.name)));
        }
        if c.view.elemental && c.view.perm.is_none() {
            return Err(SolverError::fatal(CALLER, format!("the elemental field '{}' without a permutation", c.name)));
        }
    }
    let dg = if cols.iter().any(|c| c.view.dg) {
        Some(
            ctx.sim
                .dg_indexes
                .as_ref()
                .ok_or_else(|| SolverError::fatal(CALLER, "a DG field without the mesh's DG indexes"))?,
        )
    } else {
        None
    };
    let fe = if cols.iter().any(|c| c.view.ip) {
        Some(
            ctx.sim
                .backends
                .fe
                .as_ref()
                .ok_or_else(|| SolverError::NotWired("basis and quadrature for IP variables (elmer-fe)".into()))?,
        )
    } else {
        None
    };
    let axi = ctx
        .sim
        .model
        .simulation
        .string("coordinate system")
        .is_some_and(|c| matches!(normalize_key(c).as_str(), "axi symmetric" | "cylindric symmetric"));
    let faces = elmer_solver::dg_edges(ctx.mesh)?;
    let mut rows = Vec::new();
    let mut count = 0usize;
    let mut basis = [0.0; 4];
    for (li, &(l0, l1)) in plan.polylines.iter().enumerate() {
        let line = li + 1;
        let max_boundary = line;
        let mut tag = vec![false; ctx.mesh.n_nodes() + 1];
        for (f, (left, right, nodes)) in faces.iter().enumerate() {
            let n = nodes.len();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let Some([u, v]) = face_crossing(l0, l1, &xyz, plan.det_epsilon, linepos)? else {
                continue;
            };
            let code = if n == 3 { 303 } else { 404 };
            let shape = Shape::get(code).ok_or_else(|| SolverError::fatal(CALLER, format!("no {code} element")))?;
            shape.basis([u, v, 0.0], &mut basis[..n]);
            let w = &basis[..n];
            let mut maxind = 0;
            for i in 1..n {
                if w[maxind] < w[i] {
                    maxind = i;
                }
            }
            let node = nodes[maxind] as usize + 1;
            if 1.0 - w[maxind] < 1.0e-3 {
                if tag[node] {
                    continue;
                }
                tag[node] = true;
            }
            count += 1;
            *linepos += (2 * (line - 1)) as f64;
            let mut values = Vec::with_capacity(3 + cols.len());
            for d in 0..3 {
                let mut acc = 0.0;
                for k in 0..n {
                    acc += w[k] * xyz[k][d];
                }
                values.push(acc);
            }
            for c in cols {
                // The face's `ElementIndex` read as a bulk element's.
                if c.view.elemental {
                    let perm = c.view.perm.unwrap_or_default();
                    if perm.len() < f + 1 {
                        return Err(SolverError::Unsupported(format!(
                            "{CALLER}: the elemental field '{}' at face {} past its permutation (read as a value index)",
                            c.name,
                            f + 1
                        )));
                    }
                    values.push(c.view.slot(f).map_or(0.0, |s| c.view.at(s, 0)));
                    continue;
                }
                if c.view.ip {
                    let offs = c.view.perm.unwrap_or_default();
                    let (i1, i2) = if offs.len() > f + 1 { (offs[f] as usize, offs[f + 1] as usize) } else { (0, 0) };
                    if i2 <= i1 {
                        values.push(0.0);
                        continue;
                    }
                    let fe = fe.ok_or_else(|| SolverError::fatal(CALLER, "no element basis for an IP field"))?;
                    let fdg = elmer_solver::ip_to_dg_in_element(fe, elmer_core::ElementType(code), &xyz, &c.view.values[i1..i2], 1, axi)?;
                    let mut acc = 0.0;
                    for k in 0..n {
                        acc += w[k] * fdg[0][k];
                    }
                    values.push(acc);
                    continue;
                }
                let slots: Option<Vec<usize>> = match dg.filter(|_| c.view.dg) {
                    Some(ix) => {
                        let mut picked = None;
                        for p in [Some(*left), *right].into_iter().flatten() {
                            let Some(pix) = ix.index.get(p.0 as usize) else {
                                continue;
                            };
                            if pix.contains(&elmer_core::NO_DOF) {
                                return Err(SolverError::fatal(CALLER, "a bulk element without its DG indexes"));
                            }
                            if pix.iter().any(|&d| c.view.slot(d as usize).is_none()) {
                                continue;
                            }
                            let pel = ctx.mesh.element(p);
                            let mut di = Vec::with_capacity(n);
                            for &k in nodes {
                                let j = pel.nodes.iter().position(|&q| q == k).ok_or_else(|| SolverError::fatal(CALLER, "a face node not in its parent"))?;
                                di.push(pix[j]);
                            }
                            picked = Some(di);
                            break;
                        }
                        let Some(di) = picked else {
                            return Err(SolverError::Unsupported(format!(
                                "{CALLER}: the DG field '{}' on a face with no parent having all its values (PickDGIndexes leaves the indexes unset)",
                                c.name
                            )));
                        };
                        di.iter().map(|&d| c.view.slot(d as usize)).collect()
                    }
                    None => nodes.iter().map(|&k| c.view.slot(k as usize)).collect(),
                };
                values.push(match slots {
                    Some(sl) => {
                        let mut acc = 0.0;
                        for k in 0..n {
                            acc += w[k] * c.view.at(sl[k], 0);
                        }
                        acc
                    }
                    None => 0.0,
                });
            }
            rows.push(PolyRow { pos: *linepos, labels: label(max_boundary, node), values });
        }
    }
    // CloseLineFile skips a row by comparing its neighbours in SortR's
    // descending array while writing ascending: ties are not ported.
    let mut pos: Vec<f64> = rows.iter().map(|r| r.pos).filter(|&p| p > 0.0).collect();
    pos.sort_by(f64::total_cmp);
    if pos.windows(2).any(|w| (w[1] - w[0]).abs() < f64::EPSILON) {
        return Err(SolverError::Unsupported(format!(
            "{CALLER}: face-intersection points at tied positions along the lines"
        )));
    }
    Ok((rows, count))
}

impl Solver for SaveLine {
    /// `SaveLine_init`: `Show Norm Index` gets the norm variable
    /// `<Equation>_var` unless the section names a `Variable`.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        if self.plan.norm_index <= 0 || self.plan.section.get("variable").is_some() {
            return Ok(());
        }
        let eq = self.plan.equation.clone().unwrap_or_default();
        let name = normalize_key(&format!("{eq}_var"));
        let id = match ctx.sim.vars.id(&name) {
            Some(id) => id,
            None => {
                let mut v = Variable::global(&name, 0.0);
                v.output = false;
                ctx.sim.vars.add(v)?
            }
        };
        let ix = ctx.sim.slots.iter().position(|s| s.id == ctx.solver_id()).expect("running solver has a slot");
        ctx.sim.slots[ix].variable = Some(id);
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        let parallel = ctx.comm.size() > 1;
        if parallel {
            let p = &self.plan;
            if p.section.logical("parallel reduce") == Some(true) {
                return Err(SolverError::Unsupported("SaveLine: Parallel Reduce".into()));
            }
            if !p.polylines.is_empty() {
                return Err(SolverError::Unsupported("SaveLine: polylines in a partitioned run".into()));
            }
            if p.section.logical("calculate weights") == Some(true) {
                return Err(SolverError::Unsupported("SaveLine: Calculate Weights in a partitioned run".into()));
            }
        }
        // SaveLine.F90:262: the default list, on the first visit only.
        let first = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).is_some_and(|s| s.times_visited == 0);
        if first && self.plan.variables.is_empty() {
            self.plan.variables = default_variables(&ctx.sim.vars, ctx.mesh.dim());
        }
        let plan = self.plan.clone();
        ctx.info(CALLER, "-----------------------------------------", 4);
        ctx.info(CALLER, &format!("Saving data on lines to file: {}", plan.filename), 4);

        let slot = ctx.sim.slots.iter().position(|s| s.id == ctx.solver_id()).expect("running solver has a slot");
        let visited = ctx.sim.slots[slot].times_visited;
        let done_time = ctx.sim.slots[slot].done_time;

        if self.line.is_none() {
            let line = find_line(ctx, &plan)?;
            // SaveLine.F90:1366: `CalculateNodalWeights( Solver, .TRUE.,
            // SavePerm, TRIM(MaskName)//' Weights')` on the line's numbering.
            if !line.nodes.is_empty() && plan.section.logical("calculate weights") == Some(true) {
                let mut perm = vec![elmer_core::NO_DOF; ctx.mesh.n_nodes()];
                for (i, &n) in line.nodes.iter().enumerate() {
                    perm[n] = i as u32;
                }
                let name = format!("{} Weights", plan.mask);
                ctx.calculate_nodal_weights(true, &perm, &name, &name)?;
            }
            self.line = Some(line);
        }
        let line = self.line.as_ref().expect("set above").clone();
        let cols = columns(ctx, &plan)?;
        // Coordinates plus the variables.
        let n_results = 3 + cols.len();
        let set_norm = |ctx: &mut SolverCtx<'_>, norm: f64| {
            if plan.norm_index > 0 {
                if let Some(id) = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).and_then(|s| s.variable) {
                    set_variable_norm(ctx, id, norm);
                }
            }
        };
        if cols.is_empty() {
            set_norm(ctx, 0.0);
            ctx.info(CALLER, "All done", 3);
            return Ok(());
        }
        let label = |bc: usize, node: usize| -> Vec<i64> {
            let mut labels: Vec<i64> = Vec::new();
            if !plan.skip_boundary_info {
                if plan.line_marker != 0 {
                    labels.push(plan.line_marker.into());
                }
                if transient {
                    labels.push(done_time as i64);
                }
                labels.push(visited as i64 + 1);
                labels.push(bc as i64);
                labels.push(node as i64);
            }
            labels
        };
        // WriteFieldsAtElement's norm: a label column, or a value column.
        let mut norm = 0.0;
        let ni = plan.norm_index.max(0) as usize;
        let mut add_norm = |labels: &[i64], values: &[f64]| {
            if ni == 0 {
                return;
            }
            if ni <= labels.len() {
                norm += labels[ni - 1] as f64;
            } else if let Some(v) = values.get(ni - labels.len() - 1) {
                norm += v;
            }
        };

        let (display, path) = split_output_path(ctx, plan.section.string("output directory"), &plan.filename, visited == 0)?;
        // OpenLineFile: each partition writes its own `<file>.<rank>`.
        let (data_display, path) = if parallel {
            let d = format!("{display}.{}", ctx.comm.rank());
            (d.clone(), std::path::PathBuf::from(d))
        } else {
            (display.clone(), path)
        };

        // The boundary-line nodes read a field at the node itself; DG and
        // elemental fields there are not ported.
        if !line.nodes.is_empty() {
            if let Some(c) = cols.iter().find(|c| c.view.dg || c.view.elemental || c.view.ip) {
                return Err(SolverError::Unsupported(format!(
                    "{CALLER}: values of the DG, elemental or IP field '{}' on boundary lines",
                    c.name
                )));
            }
        }
        let mut text = String::new();
        let mut found_nan = 0usize;
        // WriteFieldsAtElement's ParNode: in parallel the label is the node's
        // global number.
        let gids = ctx.sim.node_gids().filter(|_| parallel);
        for (idx, &node) in line.nodes.iter().enumerate() {
            let labels = label(line.bc[idx], gids.map_or(node + 1, |g| g[node] as usize));
            let mut values = Vec::with_capacity(n_results);
            values.extend(ctx.mesh.coord(node as u32));
            for c in &cols {
                values.push(c.view.slot(node).map_or(0.0, |s| c.view.at(s, 0)));
            }
            for v in &mut values {
                if v.is_nan() {
                    found_nan += 1;
                    *v = -1.0;
                }
            }
            add_norm(&labels, &values);
            text.push_str(&line_row_text(&labels, &values));
        }
        // SavePolyLines. A point at position 0 is written at once; the rest
        // are tabulated and written sorted by position (CloseLineFile).
        let (mut rows, poly_count) = if plan.polylines.is_empty() {
            (Vec::new(), 0)
        } else if plan.divisions.is_empty() {
            // `linepos` is SavePolyLines' own: every SaveLine section in the
            // run shares it.
            let others = ctx.sim.model.solvers.iter().enumerate().any(|(i, s)| {
                i + 1 != ctx.solver_id()
                    && s.get("polyline coordinates").is_some()
                    && elmer_solver::solver::procedure_of(s).is_some_and(|(l, e)| {
                        normalize_key(&l) == "savedata" && normalize_key(&e) == "saveline"
                    })
            });
            if others {
                return Err(SolverError::Unsupported(format!(
                    "{CALLER}: polylines without Polyline Divisions with another SaveLine section's polylines (the shared SAVEd linepos)"
                )));
            }
            polyline_edge_rows(ctx, &plan, &cols, &label, &mut self.linepos)?
        } else {
            polyline_rows(ctx, &plan, &cols, &label)?
        };
        let mut table = Vec::new();
        for mut r in rows.drain(..) {
            for v in &mut r.values {
                if v.is_nan() {
                    found_nan += 1;
                    *v = -1.0;
                }
            }
            add_norm(&r.labels, &r.values);
            if r.pos > 0.0 {
                table.push(r);
            } else {
                text.push_str(&line_row_text(&r.labels, &r.values));
            }
        }
        table.sort_by(|a, b| a.pos.total_cmp(&b.pos));
        let mut prev: Option<f64> = None;
        for r in &table {
            if let Some(p) = prev {
                if r.pos > 0.0 && (r.pos - p).abs() < f64::EPSILON {
                    continue;
                }
            }
            prev = Some(r.pos);
            text.push_str(&line_row_text(&r.labels, &r.values));
        }
        // OpenLineFile prefixes the output directory to SideFile, which the
        // names file quotes: only when this partition wrote rows.
        let opened = !text.is_empty();
        if opened {
            append_text(&path, &text, visited > 0 || plan.file_append)
                .map_err(|e| SolverError::fatal(CALLER, format!("Problems saving {data_display}: {e}")))?;
        }

        // SaveVariableNames: in parallel the first partition only.
        if visited == 0 && ctx.comm.rank() == 0 {
            let mut meta = (self.meta)();
            meta.simulation_comment = ctx.simulation_params().string("comment").map(str::to_string);
            meta.comment = plan.section.string("comment").map(str::to_string);
            let mut names = vec!["coordinate 1".to_string(), "coordinate 2".into(), "coordinate 3".into()];
            names.extend(cols.iter().map(|c| c.name.clone()));
            let counts = LineNodeCounts {
                bc: line.nodes.len(),
                polyline: poly_count,
                ..Default::default()
            };
            let lc = LineColumns {
                line_marker: plan.line_marker != 0,
                timestep: transient,
                skip_boundary_info: plan.skip_boundary_info,
            };
            // Fortran also names the file itself from that SideFile, so a
            // partition without rows writes it to the working directory;
            // here it stays in the output directory.
            let side_file = if opened { display.as_str() } else { display.rsplit('/').next().unwrap_or(&display) };
            let names_path = format!("{display}.names");
            std::fs::write(&names_path, line_names_text(&meta, side_file, counts, lc, &names))
                .map_err(|e| SolverError::fatal(CALLER, format!("Could not save {names_path}: {e}")))?;
        }
        if plan.norm_index > 0 {
            // ParallelReduction(Norm): the partitions' sum.
            let mut n = [norm];
            ctx.comm.sum_f64(&mut n);
            set_norm(ctx, n[0]);
        }
        if found_nan > 0 {
            ctx.warn(CALLER, &format!("Replaced {found_nan} NaN entries with -1"));
        }
        ctx.info(CALLER, "All done", 3);
        Ok(())
    }
}

#[cfg(test)]
mod edge_tests {
    use super::{edge_crossing, face_crossing, invert_matrix};

    #[test]
    fn invert_matrix_inverts_with_pivoting() {
        // [[0 2] [1 3]] column-major; its inverse is [[-1.5 1] [0.5 0]].
        let mut a = [0.0, 1.0, 2.0, 3.0];
        invert_matrix(&mut a, 2).unwrap();
        assert_eq!(a, [-1.5, 0.5, 1.0, 0.0]);
        assert!(invert_matrix(&mut [0.0; 4], 2).is_none());
    }

    /// A vertical line through x = 0.25 crosses the edge (0,0)-(1,0) at
    /// u = -0.5; parallel and missed edges give nothing.
    #[test]
    fn crossing_of_a_line_and_an_edge() {
        let (l0, l1) = ([0.25, -1.0, 0.0], [0.25, 1.0, 0.0]);
        let eps = f64::from(1.0e-6f32);
        assert_eq!(edge_crossing(l0, l1, [0.0; 3], [1.0, 0.0, 0.0], eps).unwrap(), Some(-0.5));
        assert_eq!(edge_crossing(l0, l1, [1.0, 0.0, 0.0], [0.0; 3], eps).unwrap(), Some(0.5));
        assert_eq!(edge_crossing(l0, l1, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], eps).unwrap(), None);
        assert_eq!(edge_crossing(l0, l1, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], eps).unwrap(), None);
        assert_eq!(edge_crossing(l0, l1, [0.0, 2.0, 0.0], [1.0, 2.0, 0.0], eps).unwrap(), None);
    }

    /// A line along z through (0.25, 0.25) crosses the triangle z = 0.5
    /// with corners (0,0), (1,0), (0,1) at (u, v) = (0.25, 0.25), halfway
    /// along; the unit square there at the quadrilateral's (-0.5, -0.5).
    /// `linepos` is set even for a face that is missed.
    #[test]
    fn crossing_of_a_line_and_a_face() {
        let (l0, l1) = ([0.25, 0.25, 0.0], [0.25, 0.25, 1.0]);
        let eps = f64::from(1.0e-6f32);
        let tri = [[0.0, 0.0, 0.5], [1.0, 0.0, 0.5], [0.0, 1.0, 0.5]];
        let mut pos = 0.0;
        assert_eq!(face_crossing(l0, l1, &tri, eps, &mut pos).unwrap(), Some([0.25, 0.25]));
        assert_eq!(pos, 0.5);
        let quad = [[0.0, 0.0, 0.5], [1.0, 0.0, 0.5], [1.0, 1.0, 0.5], [0.0, 1.0, 0.5]];
        assert_eq!(face_crossing(l0, l1, &quad, eps, &mut pos).unwrap(), Some([-0.5, -0.5]));
        let far = [[2.0, 0.0, 0.25], [3.0, 0.0, 0.25], [2.0, 1.0, 0.25]];
        assert_eq!(face_crossing(l0, l1, &far, eps, &mut pos).unwrap(), None);
        assert_eq!(pos, 0.25);
        let parallel = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]];
        assert_eq!(face_crossing(l0, l1, &parallel, eps, &mut pos).unwrap(), None);
    }
}

#[cfg(test)]
mod default_list_tests {
    use super::default_variables;
    use elmer_core::FieldKind;
    use elmer_solver::{Variable, VariableStore};

    /// `CreateListForSaving` with the generic keyword: `Displacement` whole,
    /// other multi-dof variables through their components, no globals.
    #[test]
    fn stress_solve_fields() {
        let mut s = VariableStore::new();
        let comps = |n: &str, c: &[&str]| c.iter().map(|k| format!("{n}{k}")).collect::<Vec<_>>();
        s.add_with_components(
            Variable::new("displacement", FieldKind::Nodal, 2, None, vec![0.0; 8]),
            &comps("displacement", &[" 1", " 2"]),
        )
        .unwrap();
        s.add_with_components(
            Variable::new("stress", FieldKind::Nodal, 2, None, vec![0.0; 8]),
            &comps("stress", &["_xx", "_yy"]),
        )
        .unwrap();
        s.add(Variable::new("vonmises", FieldKind::Nodal, 1, None, vec![0.0; 4])).unwrap();
        s.add(Variable::global("time", 0.0)).unwrap();
        assert_eq!(default_variables(&s, 2), ["displacement", "stress_xx", "stress_yy", "vonmises"]);
    }
}
