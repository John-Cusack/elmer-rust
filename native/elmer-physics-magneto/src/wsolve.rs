//! `Wsolve` (WPotentialSolver.F90:150-648): the wire direction potential
//! of the circuits' 3D coils, the Poisson problem
//! `(C grad W, grad w) = (Source, w)` with `C` the element's conductivity
//! tensor (`GetElectricConductivityTensor`, turned by the coil's `RotM` in
//! stranded and foil coils), solved with the Dirichlet conditions of its
//! variable. Its solution is then copied, element by element, to the DG
//! fields `<var> Potential` (divided by the body's mean `|grad W|` in a
//! stranded coil) and `<var> Vector E` (the gradient, likewise).
//!
//! `Wsolve_Init0` (:42-138) gives those fields to an extra DG solver
//! (`elementaladd<n>`, `Exec Solver = Never`) on the solver's bodies;
//! [`init_section`] makes them `-dg` exported variables of the solver
//! itself: the same DG fields over the same elements, without the extra
//! solver section.
//!
//! The helpers [`local_field_of`], [`element_rotm`] and
//! [`conductivity_tensor`] are the shared `GetLocalSolution` of a DG or
//! nodal field, `GetElementRotM` and `GetElectricConductivityTensor` of
//! the 3D coil code.
//!
//! Refused: `Compute J Vector`, elements with other than nodal dofs
//! (`CondensateP`), a solver with `Discontinuous Galerkin` (Elmer then
//! finds no `W Potential`).

use elmer_core::{BasisEval, ElemId, FieldKind, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, VarId};

const CALLER: &str = "Wsolve";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("WPotentialSolver", "Wsolve");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(Wsolve)));
}

/// Whether `params` runs `Wsolve`.
pub fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

fn fatal(caller: &str, what: impl Into<String>) -> SolverError {
    SolverError::fatal(caller, what)
}

/// `GetString(GetSolverParams(), 'Variable')`, else `W`: the name without
/// its options.
fn var_name(p: &ParamMap) -> String {
    match p.string("variable") {
        Some(v) => {
            let name: Vec<&str> = v.split_whitespace().filter(|t| !t.starts_with('-')).collect();
            elmer_core::normalize_key(&name.join(" "))
        }
        None => "w".into(),
    }
}

/// `Wsolve_Init0`: the DG `<var> Potential` and `<var> Vector E` (see the
/// module doc). Nothing for a solver with `Discontinuous Galerkin`.
pub fn init_section(p: &mut ParamMap) {
    if p.logical("discontinuous galerkin") == Some(true) {
        return;
    }
    let name = var_name(p);
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    p.insert(&format!("Exported Variable {k}"), Value::Str(format!("-dg {name} Potential")));
    p.insert(
        &format!("Exported Variable {}", k + 1),
        Value::Str(format!("-dg {name} Vector E[{name} Vector E:3]")),
    );
}

/// `GetLocalSolution(x, UVariable)` of the scalar field `id` at element
/// `e`'s nodes (its DG indexes for a DG field), zero where the field has
/// no value.
pub(crate) fn local_field_of(ctx: &SolverCtx<'_>, id: VarId, e: ElemId) -> Result<Vec<f64>, SolverError> {
    let v = ctx.sim.vars.by_id(id);
    let nodes = ctx.mesh.element(e).nodes;
    match v.kind {
        FieldKind::Nodal => Ok(nodes.iter().map(|&k| v.slot(k).map_or(0.0, |s| v.values[s * v.dofs])).collect()),
        FieldKind::Dg => {
            let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| fatal(CALLER, "a DG field without DG indexes"))?;
            let perm = v.perm.as_ref().ok_or_else(|| fatal(CALLER, "a DG field without a permutation"))?;
            Ok(dg.index[e.0 as usize][..nodes.len()]
                .iter()
                .map(|&ix| match perm.get(ix as usize) {
                    Some(&r) if r != NO_DOF => v.values[r as usize * v.dofs],
                    _ => 0.0,
                })
                .collect())
        }
        k => Err(unsupported(format!("the field {} of kind {k:?}", v.name))),
    }
}

/// The nodal values of the vector field `id` (`dofs` components, at most
/// three used) at element `e`'s nodes, as `ListGetElementVectorSolution`
/// (Lists.F90:8817-8851, 9113) reads them: its DG indexes for a DG field;
/// `None` where a node has no value (`ActiveElement` false, the field
/// then zero).
pub(crate) fn local_vector_of(ctx: &SolverCtx<'_>, id: VarId, e: ElemId) -> Result<Option<Vec<[f64; 3]>>, SolverError> {
    let v = ctx.sim.vars.by_id(id);
    let nodes = ctx.mesh.element(e).nodes;
    let rows: Vec<Option<usize>> = match v.kind {
        FieldKind::Nodal => nodes.iter().map(|&k| v.slot(k)).collect(),
        FieldKind::Dg => {
            let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| fatal(CALLER, "a DG field without DG indexes"))?;
            let perm = v.perm.as_ref().ok_or_else(|| fatal(CALLER, "a DG field without a permutation"))?;
            dg.index[e.0 as usize][..nodes.len()]
                .iter()
                .map(|&ix| match perm.get(ix as usize) {
                    Some(&r) if r != NO_DOF => Some(r as usize),
                    _ => None,
                })
                .collect()
        }
        k => return Err(unsupported(format!("the field {} of kind {k:?}", v.name))),
    };
    if rows.iter().any(|r| r.is_none()) {
        return Ok(None);
    }
    Ok(Some(
        rows.iter()
            .map(|r| {
                let r = r.expect("checked");
                std::array::from_fn(|c| if c < v.dofs { v.values[v.dofs * r + c] } else { 0.0 })
            })
            .collect(),
    ))
}

/// `GetWPotentialVar` (CircuitUtils.F90:783): `W Potential`, else `W`.
pub(crate) fn w_potential_var(ctx: &SolverCtx<'_>) -> Option<VarId> {
    ctx.sim.vars.id("w potential").or_else(|| ctx.sim.vars.id("w"))
}

/// `GetElectricConductivityTensor(Element, n, Part, CoilBody, CoilType)`
/// (MagnetoDynamicsUtils.F90:37): `Electric Conductivity` (`Part = "re"`)
/// or `Electric Conductivity im` of the element's material at its nodes, a
/// scalar on the diagonal, a vector its first three diagonal entries, a
/// matrix the leading 3x3 block; `Tcoef(1,1)` zeroed in a foil winding.
pub(crate) fn conductivity_tensor(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    im: bool,
    coil_type: Option<&str>,
) -> Result<Vec<[[f64; 3]; 3]>, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    let mut t = vec![[[0.0; 3]; 3]; n];
    let key = if im { "electric conductivity im" } else { "electric conductivity" };
    if let Some(m) = ctx.body_params(e).and_then(|b| b.material) {
        if let Some((rows, cols, v)) = ctx.real_array_at_nodes(m, key, e)? {
            let w = rows * cols;
            for (j, tj) in t.iter_mut().enumerate() {
                let c = &v[j * w..(j + 1) * w];
                if rows == 1 && cols == 1 {
                    for (i, ti) in tj.iter_mut().enumerate() {
                        ti[i] = c[0];
                    }
                } else if rows == 1 || cols == 1 {
                    for i in 0..w.min(3) {
                        tj[i][i] = c[i];
                    }
                } else {
                    for i in 0..rows.min(3) {
                        for k in 0..cols.min(3) {
                            tj[i][k] = c[i * cols + k];
                        }
                    }
                }
            }
        }
    }
    if coil_type == Some("foil winding") {
        for tj in &mut t {
            tj[0][0] = 0.0;
        }
    }
    Ok(t)
}

/// `GetElementRotM(Element, RotM, n)` (MagnetoDynamicsUtils.F90:352): the
/// coil frame at the element's nodes, from the component's `Rotation
/// Matrix Origin` / `Alpha Reference` / `Beta Reference` (the rotation
/// about the beta axis), else RotMSolver's DG `RotM E` (row-major).
pub(crate) fn element_rotm(ctx: &SolverCtx<'_>, e: ElemId, cp: &ParamMap) -> Result<Vec<[[f64; 3]; 3]>, SolverError> {
    const WHO: &str = "GetElementRotM";
    let el = ctx.mesh.element(e);
    let n = el.nodes.len();
    let arr = |key: &str| -> Result<Option<[f64; 3]>, SolverError> {
        match cp.get(key) {
            None => Ok(None),
            Some(Value::Real { rows, data, .. }) => {
                if *rows < 3 || data.len() < 3 {
                    return Err(fatal(WHO, format!("{key} needs three components!")));
                }
                // ConstArray(1:3,1): the first column.
                let cols = data.len() / rows;
                Ok(Some([data[0], data[cols], data[2 * cols]]))
            }
            Some(_) => Err(unsupported(format!("'{key}' that is not a constant real array"))),
        }
    };
    if let Some(origin) = arr("rotation matrix origin")? {
        let alpha_ref = arr("rotation matrix alpha reference")?
            .ok_or_else(|| fatal(WHO, "Rotation Matrix Origin set but Rotation Matrix Alpha Reference not found!"))?;
        let beta_ref = arr("rotation matrix beta reference")?
            .ok_or_else(|| fatal(WHO, "Rotation Matrix Origin set but Rotation Matrix Beta Reference not found!"))?;
        let norm = |v: &[f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let mut out = Vec::with_capacity(n);
        for &k in el.nodes {
            let x = ctx.mesh.coord(k);
            let nb = norm(&beta_ref);
            let r = [beta_ref[0] / nb, beta_ref[1] / nb, beta_ref[2] / nb];
            let mut xref = [x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]];
            let d = xref[0] * r[0] + xref[1] * r[1] + xref[2] * r[2];
            for i in 0..3 {
                xref[i] -= d * r[i];
            }
            let c = (xref[0] * alpha_ref[0] + xref[1] * alpha_ref[1] + xref[2] * alpha_ref[2]) / norm(&xref) / norm(&alpha_ref);
            let s = (1.0 - c * c).sqrt();
            let t = 1.0 - c;
            out.push([
                [t * r[0] * r[0] + c, t * r[0] * r[1] - s * r[2], t * r[0] * r[2] + s * r[1]],
                [t * r[0] * r[1] + s * r[2], t * r[1] * r[1] + c, t * r[1] * r[2] - s * r[0]],
                [t * r[0] * r[2] - s * r[1], t * r[1] * r[2] + s * r[0], t * r[2] * r[2] + c],
            ]);
        }
        return Ok(out);
    }
    let id = ctx.sim.vars.id("rotm e").ok_or_else(|| fatal(WHO, "RotM E variable not found"))?;
    let v = ctx.sim.vars.by_id(id);
    let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| fatal(WHO, "RotM E without DG indexes"))?;
    let perm = v.perm.as_ref().ok_or_else(|| fatal(WHO, "RotM E without a permutation"))?;
    if v.dofs != 9 {
        return Err(fatal(WHO, "RotM E is not a nine-component field"));
    }
    let mut out = vec![[[0.0; 3]; 3]; n];
    for (j, m) in out.iter_mut().enumerate() {
        let r = perm[dg.index[e.0 as usize][j] as usize];
        if r == NO_DOF {
            return Err(fatal(WHO, "an element outside RotM E"));
        }
        for k in 0..9 {
            m[k / 3][k % 3] = v.values[9 * r as usize + k];
        }
    }
    Ok(out)
}

/// The coil of an element (WPotentialSolver.F90:253-277): `(CoilBody,
/// CoilType, RotM, NoRotM)`.
struct Coil {
    coil_type: Option<String>,
    rotm: Option<Vec<[[f64; 3]; 3]>>,
}

fn element_coil(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Coil, SolverError> {
    let cp = crate::circuits::component_params(ctx, e)?;
    let Some(cp) = cp else { return Ok(Coil { coil_type: None, rotm: None }) };
    let Some(ct) = cp.string("coil type").map(elmer_core::normalize_key) else {
        return Ok(Coil { coil_type: None, rotm: None });
    };
    let rotm = match ct.as_str() {
        "stranded" => {
            if cp.logical("without rotm") == Some(true) {
                None
            } else {
                Some(element_rotm(ctx, e, cp)?)
            }
        }
        "massive" => None,
        "foil winding" => Some(element_rotm(ctx, e, cp)?),
        _ => return Err(fatal(CALLER, "Non existent Coil Type Chosen!")),
    };
    Ok(Coil { coil_type: Some(ct), rotm })
}

/// `C = RotM C RotM^T` at a point, of the nodal `Tcoef` and `RotM`
/// interpolated with `b`.
fn point_tensor(tcoef: &[[[f64; 3]; 3]], rotm: Option<&[[[f64; 3]; 3]]>, b: &[f64]) -> [[f64; 3]; 3] {
    let interp = |t: &[[[f64; 3]; 3]], i: usize, j: usize| -> f64 {
        let mut s = 0.0;
        for (tk, bk) in t.iter().zip(b) {
            s += tk[i][j] * bk;
        }
        s
    };
    let mut c = [[0.0; 3]; 3];
    for (i, ci) in c.iter_mut().enumerate() {
        for (j, cij) in ci.iter_mut().enumerate() {
            *cij = interp(tcoef, i, j);
        }
    }
    match rotm {
        Some(r) => crate::local::rotate_tensor(&c, r, b),
        None => c,
    }
}

pub struct Wsolve;

impl Solver for Wsolve {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        // IF (.NOT.ASSOCIATED(Solver % Matrix)) RETURN.
        if ctx.variable_name().is_none() || ctx.params().logical("no matrix") == Some(true) {
            return Ok(());
        }
        let p = ctx.params().clone();
        if p.logical("discontinuous galerkin") == Some(true) {
            return Err(fatal("SaveElementWSolution()", "W Potential variable not found"));
        }
        if p.logical("compute j vector") == Some(true) {
            return Err(unsupported("Compute J Vector"));
        }
        crate::circuits::add_components_to_body_lists(ctx)?;
        let varname = var_name(&p);
        let dim = ctx.mesh.dim();
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut slots = Vec::new();
        ctx.default_initialize()?;
        for &e in &elems {
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            ctx.element_slots(e, &mut slots);
            if slots.len() != n {
                return Err(unsupported("elements with other than nodal dofs (CondensateP)"));
            }
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let etype = el.etype;
            let load = match ctx.body_params(e).and_then(|b| b.body_force) {
                Some(b) => ctx.real_at_nodes(b, "source", e)?.unwrap_or_else(|| vec![0.0; n]),
                None => vec![0.0; n],
            };
            let coil = element_coil(ctx, e)?;
            let tcoef = conductivity_tensor(ctx, e, false, coil.coil_type.as_deref())?;
            let ls = local_matrix(etype, &xyz, &load, &tcoef, coil.rotm.as_deref(), dim)?;
            ctx.default_update(&ls, e)?;
        }
        // The boundary loop (:300-327) cycles at once.
        ctx.default_dirichlet()?;
        ctx.default_solve()?;
        save_w(ctx, &varname, &elems, dim)
    }
}

/// `LocalMatrix` (WPotentialSolver.F90:331-391).
fn local_matrix(
    etype: elmer_core::ElementType,
    xyz: &[[f64; 3]],
    load: &[f64],
    tcoef: &[[[f64; 3]; 3]],
    rotm: Option<&[[[f64; 3]; 3]]>,
    dim: usize,
) -> Result<LocalSystem, SolverError> {
    let n = xyz.len();
    let def = elmer_fe::element_type(etype.0).map_err(|e| fatal(CALLER, e.to_string()))?;
    let rule = elmer_fe::quadrature::gauss_points(etype, None).map_err(|e| fatal(CALLER, e.to_string()))?;
    let mut status = MetricStatus::default();
    let mut ls = LocalSystem { n, stiff: vec![0.0; n * n], mass: None, damp: None, force: vec![0.0; n] };
    for t in 0..rule.len() {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, xyz, [rule.u[t], rule.v[t], rule.w[t]], dim, &mut status, &mut be)
            .map_err(|e| fatal(CALLER, e.to_string()))?;
        let (b, g) = (&be.basis[..n], &be.dbasis_dx[..n]);
        let c = point_tensor(tcoef, rotm, b);
        let mut load_at_ip = 0.0;
        for (bk, lk) in b.iter().zip(load) {
            load_at_ip += bk * lk;
        }
        for i in 0..n {
            // MATMUL(C, dBasisdx(i,:)).
            let mut cg = [0.0; 3];
            for (r, cr) in cg.iter_mut().enumerate() {
                *cr = c[r][0] * g[i][0] + c[r][1] * g[i][1] + c[r][2] * g[i][2];
            }
            for j in 0..n {
                let v = cg[0] * g[j][0] + cg[1] * g[j][1] + cg[2] * g[j][2];
                ls.stiff[i * n + j] += v * be.det_j * rule.s[t];
            }
        }
        for (i, f) in ls.force.iter_mut().enumerate() {
            *f += rule.s[t] * be.det_j * load_at_ip * b[i];
        }
    }
    Ok(ls)
}

/// `W Potential` in the numbering of `Wsolve_Init0`'s DG solver
/// (WPotentialSolver.F90:86-120). That solver exports it without `-dg`,
/// so it shares the solver's own permutation, which `InitialPermutation`'s
/// DG branch makes (Lists.F90:373-447; `Optimize Bandwidth = False`): the
/// DG indexes of the active parents of the mesh edges (2D) or faces (3D),
/// in mesh order, left then right, at first sight. In 3D the edges' Left
/// and Right end up as faces (FindMeshEdges3D, MeshBasics.F90:243-300),
/// which have no DG dofs, so only the face loop numbers. `-dg W Vector E`
/// keeps `CreateDGPerm`'s numbering. The values move with the indexes.
fn dg_solver_perm(ctx: &mut SolverCtx<'_>, pot: VarId, elems: &[ElemId]) -> Result<(), SolverError> {
    let nb = ctx.mesh.n_bulk();
    let mut active = vec![false; nb];
    for e in elems.iter().filter(|e| (e.0 as usize) < nb) {
        active[e.0 as usize] = true;
    }
    let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| fatal("SaveElementWSolution()", "W Potential variable not found"))?;
    let mut perm = vec![NO_DOF; dg.count];
    let mut k = 0u32;
    for (l, r, _) in elmer_solver::dg_edges(ctx.mesh)? {
        for p in std::iter::once(l).chain(r).filter(|p| active[p.0 as usize]) {
            for &d in &dg.index[p.0 as usize] {
                if perm[d as usize] == NO_DOF {
                    perm[d as usize] = k;
                    k += 1;
                }
            }
        }
    }
    let v = ctx.sim.vars.by_id_mut(pot);
    let old = v.perm.as_ref().ok_or_else(|| fatal("SaveElementWSolution()", "W Potential without a permutation"))?;
    if old.len() != perm.len() || old.iter().filter(|&&s| s != NO_DOF).count() != k as usize {
        return Err(unsupported("W Potential over other elements than the solver's"));
    }
    if old.iter().zip(&perm).any(|(a, b)| (*a == NO_DOF) != (*b == NO_DOF)) {
        return Err(unsupported("W Potential over other elements than the solver's"));
    }
    if old[..] != perm[..] {
        let dofs = v.dofs;
        let mut values = vec![0.0; v.values.len()];
        for (&a, &b) in old.iter().zip(&perm).filter(|(a, _)| **a != NO_DOF) {
            let (a, b) = (a as usize * dofs, b as usize * dofs);
            values[b..b + dofs].copy_from_slice(&v.values[a..a + dofs]);
        }
        v.values = values;
        v.perm = Some(perm.into());
    }
    Ok(())
}

/// `GetWNormsForBodies` (:567-626) and `SaveElementWSolution`
/// (:426-563) over the active elements.
fn save_w(ctx: &mut SolverCtx<'_>, varname: &str, elems: &[ElemId], dim: usize) -> Result<(), SolverError> {
    const WHO: &str = "SaveElementWSolution()";
    let wid = ctx.sim.vars.id(varname).ok_or_else(|| fatal(CALLER, format!("no variable {varname}")))?;
    let pot = ctx
        .sim
        .vars
        .id(&format!("{varname} potential"))
        .ok_or_else(|| fatal(WHO, "W Potential variable not found"))?;
    let vec = ctx
        .sim
        .vars
        .id(&format!("{varname} vector e"))
        .ok_or_else(|| fatal(WHO, "W Vector variable not found"))?;
    let n_bodies = ctx.sim.model.bodies.len();
    // GetWNormsForBodies: `GetLocalSolution(Wbase, 'W')` (the name "W").
    let wbase_id = ctx.sim.vars.id("w");
    let mut coeff = vec![0.0; n_bodies + 1];
    let mut volume = vec![0.0; n_bodies + 1];
    let mut info: Vec<(ElemId, Option<String>)> = Vec::with_capacity(elems.len());
    for &e in elems {
        let coil = element_coil(ctx, e)?;
        let body = ctx.body_params(e).map_or(0, |b| b.body_id);
        if coil.coil_type.is_some() {
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let wb = match wbase_id {
                Some(id) => local_field_of(ctx, id, e)?,
                None => vec![0.0; n],
            };
            let def = elmer_fe::element_type(el.etype.0).map_err(|x| fatal(CALLER, x.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| fatal(CALLER, x.to_string()))?;
            let mut status = MetricStatus::default();
            for t in 0..rule.len() {
                let mut be = BasisEval::default();
                elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], dim, &mut status, &mut be)
                    .map_err(|x| fatal(CALLER, x.to_string()))?;
                let s = rule.s[t] * be.det_j;
                volume[body] += s;
                // w = -MATMUL(WBase(1:n), dBasisdx(1:n,:)).
                let mut w = [0.0; 3];
                for (c, wc) in w.iter_mut().enumerate() {
                    let mut acc = 0.0;
                    for k in 0..n {
                        acc += wb[k] * be.dbasis_dx[k][c];
                    }
                    *wc = -acc;
                }
                coeff[body] += (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt() * s;
            }
        }
        info.push((e, coil.coil_type));
    }
    // `ParallelReduction` of both (WPotentialSolver.F90:640-642).
    if ctx.comm.size() > 1 {
        ctx.comm.sum_f64(&mut coeff);
        ctx.comm.sum_f64(&mut volume);
    }
    let wnorm: Vec<f64> = coeff.iter().zip(&volume).map(|(c, v)| if *v != 0.0 { c / v } else { 0.0 }).collect();
    ctx.info("GetWnormsForBodies", "W norm computed in components.", 9);
    dg_solver_perm(ctx, pot, elems)?;

    let mut writes: Vec<(VarId, usize, f64)> = Vec::new();
    {
        let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| fatal(WHO, "W Potential variable not found"))?;
        let pv = ctx.sim.vars.by_id(pot);
        let vv = ctx.sim.vars.by_id(vec);
        let pperm = pv.perm.as_ref().ok_or_else(|| fatal(WHO, "W Potential without a permutation"))?;
        let vperm = vv.perm.as_ref().ok_or_else(|| fatal(WHO, "W Vector E without a permutation"))?;
        for (e, coil_type) in &info {
            let e = *e;
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            // GetLocalSolution(wpot, varname).
            let wpot = local_field_of(ctx, wid, e)?;
            let body = ctx.body_params(e).map_or(0, |b| b.body_id);
            let mut wn = wnorm[body];
            let def = elmer_fe::element_type(el.etype.0).map_err(|x| fatal(CALLER, x.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(el.etype, None).map_err(|x| fatal(CALLER, x.to_string()))?;
            if rule.len() < n {
                return Err(unsupported("an element with fewer integration points than nodes"));
            }
            let stranded = coil_type.as_deref() == Some("stranded");
            let mut status = MetricStatus::default();
            for t in 0..n {
                let ix = dg.index[e.0 as usize][t] as usize;
                // W Potential.
                if !stranded {
                    wn = 1.0;
                }
                if wn > f64::EPSILON {
                    let r = pperm[ix];
                    if r == NO_DOF {
                        return Err(fatal(WHO, "an element outside W Potential"));
                    }
                    for k in 0..pv.dofs {
                        writes.push((pot, pv.dofs * r as usize + k, wpot[t] / wn));
                    }
                }
                // W Vector E at integration point t (`IP % U(t)` with t over
                // the nodes, "hopefully at the vardof locations").
                let mut be = BasisEval::default();
                elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], dim, &mut status, &mut be)
                    .map_err(|x| fatal(CALLER, x.to_string()))?;
                let mut wv = [0.0; 3];
                for (c, w) in wv.iter_mut().enumerate() {
                    for k in 0..n {
                        *w += wpot[k] * be.dbasis_dx[k][c];
                    }
                }
                let r = vperm[ix];
                if r == NO_DOF {
                    return Err(fatal(WHO, "an element outside W Vector E"));
                }
                for (k, w) in wv.iter().enumerate().take(vv.dofs) {
                    if wn > f64::EPSILON {
                        if !stranded {
                            wn = 1.0;
                        }
                        writes.push((vec, vv.dofs * r as usize + k, w / wn));
                    }
                }
            }
        }
    }
    for (id, i, x) in writes {
        ctx.sim.vars.by_id_mut(id).values[i] = x;
    }
    ctx.sim.vars.by_id_mut(pot).values_changed = true;
    ctx.sim.vars.by_id_mut(vec).values_changed = true;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Init0's DG fields: the next free exported variables, named after
    /// the variable; nothing for a DG solver.
    #[test]
    fn init_adds_the_dg_fields() {
        let mut p = ParamMap::new();
        p.insert("Variable", Value::Str("W".into()));
        p.insert("Exported Variable 1", Value::Str("x".into()));
        init_section(&mut p);
        assert_eq!(p.string("exported variable 2"), Some("-dg w Potential"));
        assert_eq!(p.string("exported variable 3"), Some("-dg w Vector E[w Vector E:3]"));
        let mut q = ParamMap::new();
        q.insert("Discontinuous Galerkin", Value::Logical(true));
        init_section(&mut q);
        assert!(q.get("exported variable 1").is_none());
    }

    /// The conductivity tensor turned by a quarter turn about z swaps the
    /// x and y conductivities.
    #[test]
    fn rotm_turns_the_tensor() {
        let t = vec![[[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]]; 2];
        let r = vec![[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]; 2];
        let c = point_tensor(&t, Some(&r), &[0.5, 0.5]);
        assert_eq!(c, [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 3.0]]);
        assert_eq!(point_tensor(&t, None, &[0.25, 0.75]), t[0]);
    }
}
