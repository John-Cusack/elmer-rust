//! Element integrals of SaveScalars: `BulkIntegrals` (SaveScalars.F90:2153),
//! `BoundaryIntegrals` (2438) and `BoundaryStatistics` (2862), plus the
//! nodal statistics `VectorStatistics` (1846) and `VectorMeanDeviation`
//! (2043).
//!
//! Integrals need an element basis and a quadrature rule, which come from
//! `elmer-fe` through [`crate::install_fe`]. In a partitioned run each rank
//! integrates its own elements; `SaveScalars` reduces the sums, and the
//! means, rms and variance are reduced here.

use std::f64::consts::PI;

use elmer_core::{normalize_key, BasisEval, Communicator, ElemId, ElementBasis, ElementType, ParamMap, Params, Quadrature};
use elmer_solver::{SolverCtx, SolverError};

use crate::plan::MaskKind;
use crate::view::VarView;

/// Basis and quadrature of the front end's element library.
pub(crate) struct Fe {
    pub basis: Box<dyn ElementBasis + Send>,
    pub quad: Box<dyn Quadrature + Send>,
}

/// One integration point of an element: `s = DetJ * weight` (with the
/// axisymmetric `2 pi r` already in), the basis values and their physical
/// gradients.
pub(crate) struct Ip {
    /// The point on the (nodal) reference element.
    pub uvw: [f64; 3],
    pub s: f64,
    pub basis: Vec<f64>,
    pub grad: Vec<[f64; 3]>,
}

/// The `Coordinate System` as far as the integrals care.
pub(crate) fn axisymmetric(ctx: &SolverCtx<'_>) -> Result<bool, SolverError> {
    match ctx.simulation_params().string("coordinate system") {
        None => Ok(false),
        Some(s) => {
            let s = normalize_key(s);
            if s.starts_with("cartesian") {
                Ok(false)
            } else if s == "axi symmetric" || s == "cylindric symmetric" {
                Ok(true)
            } else {
                Err(SolverError::Unsupported(format!("SaveScalars integrals with Coordinate System = {s}")))
            }
        }
    }
}

/// Basis, `DetJ` and quadrature weight at every integration point of `e`
/// (`GaussPoints` + `ElementInfo`). `passive` is Elmer's `Passive
/// Coordinate`, 1-based: that coordinate of every node is taken as zero.
pub(crate) fn element_points(
    ctx: &SolverCtx<'_>,
    fe: &Fe,
    e: ElemId,
    passive: Option<usize>,
    axisym: bool,
) -> Result<Vec<Ip>, SolverError> {
    let el = ctx.mesh.element(e);
    let mut xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    if let Some(p) = passive.filter(|p| (1..=3).contains(p)) {
        xyz.iter_mut().for_each(|x| x[p - 1] = 0.0);
    }
    let mut out = BasisEval::default();
    let mut pts = Vec::new();
    for q in fe.quad.gauss_points(el.etype, None) {
        fe.basis
            .eval(el.etype, &xyz, q.uvw, &mut out)
            .map_err(|m| SolverError::fatal("ElementInfo", format!("element {}: {m}", e.0 + 1)))?;
        let mut s = out.det_j * q.weight;
        if axisym {
            let x: f64 = xyz.iter().zip(&out.basis).map(|(p, b)| p[0] * b).sum();
            s *= 2.0 * PI * x;
        }
        pts.push(Ip {
            uvw: q.uvw,
            s,
            basis: out.basis.clone(),
            grad: out.dbasis_dx.clone(),
        });
    }
    Ok(pts)
}

/// `ConvertToPReference` (Integration.F90:3444): a point of the nodal
/// reference element on the p reference element.
fn to_p_reference(t: ElementType, [u, v, w]: [f64; 3]) -> Result<[f64; 3], SolverError> {
    let s3 = 3.0f64.sqrt();
    Ok(match t.0 / 100 {
        1 | 2 | 4 | 8 => [u, v, w],
        3 | 7 => [2.0 * u + v - 1.0, s3 * v, w],
        5 => [2.0 * u + v + w - 1.0, s3 * v + 1.0 / s3 * w, 2.0 * (2.0f64 / 3.0).sqrt() * w],
        6 => [u, v, 2.0f64.sqrt() * w],
        _ => return Err(SolverError::fatal("Integration::ConvertToPReference", "Unsupported element type")),
    })
}

/// The p branch of `EvaluateVariableAtGivenPoint` (ElementUtils.F90:3735)
/// for an element that is an active p element of the variable's solver:
/// the p basis at the point moved to the p reference element, over the
/// element's dofs (`mGetElementDOFs` with `Var % Solver`).
struct PField {
    basis: Box<dyn ElementBasis + Send + Sync>,
    etype: ElementType,
    xyz: Vec<[f64; 3]>,
    slots: Vec<u32>,
    out: BasisEval,
}

impl PField {
    fn new(ctx: &SolverCtx<'_>, d: &dyn elmer_solver::SolverDofs, e: ElemId) -> Result<Self, SolverError> {
        let mut slots = Vec::new();
        d.element_slots(e, &mut slots);
        Ok(PField {
            basis: d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?,
            etype: ctx.mesh.element(e).etype,
            xyz: d.element_nodes(e).iter().map(|&n| ctx.mesh.coord(n)).collect(),
            slots,
            out: BasisEval::default(),
        })
    }

    /// Component `k` of the field at nodal reference point `uvw`, and its
    /// gradient.
    fn eval(&mut self, view: &VarView<'_>, k: usize, uvw: [f64; 3]) -> Result<(f64, [f64; 3]), SolverError> {
        let p = to_p_reference(self.etype, uvw)?;
        self.basis.eval(self.etype, &self.xyz, p, &mut self.out).map_err(|m| SolverError::fatal("ElementInfo", m))?;
        let (mut val, mut grad) = (0.0, [0.0; 3]);
        for (i, &s) in self.slots.iter().enumerate() {
            if s == elmer_core::NO_DOF {
                continue;
            }
            let x = view.at(s as usize, k);
            val += self.out.basis[i] * x;
            for (g, d) in grad.iter_mut().zip(&self.out.dbasis_dx[i]) {
                *g += x * d;
            }
        }
        Ok((val, grad))
    }
}

/// The non-nodal dofs of `Var % Solver`: those of the solver that shares
/// the variable's permutation, `None` when it is nodal.
fn variable_dofs<'a>(ctx: &'a SolverCtx<'_>, view: &VarView<'_>) -> Option<&'a dyn elmer_solver::SolverDofs> {
    let vp = view.perm?;
    ctx.sim
        .slots
        .iter()
        .find(|s| s.perm.as_deref().is_some_and(|p| std::ptr::eq(p, vp)))
        .and_then(|s| s.solver_dofs())
}

fn is_point(t: ElementType) -> bool {
    t.0 == 101
}

/// The section a masked operator reads its logical from.
fn mask_holds(ctx: &SolverCtx<'_>, e: ElemId, kind: MaskKind, name: &str) -> bool {
    let Some(bp) = ctx.body_params(e) else { return false };
    let list = match kind {
        MaskKind::Body => Some(bp.body),
        MaskKind::BodyForce => bp.body_force,
        MaskKind::Material => bp.material,
        MaskKind::None => return true,
    };
    list.is_some_and(|l| l.logical(name) == Some(true))
}

/// `CreateNodeMask`: nodes of the bulk elements whose body, body force or
/// material has `name` true.
pub(crate) fn node_mask(ctx: &SolverCtx<'_>, kind: MaskKind, name: &str, len: usize) -> Vec<bool> {
    let mut mask = vec![false; len];
    for t in 0..ctx.mesh.n_bulk() as u32 {
        let e = ElemId(t);
        if mask_holds(ctx, e, kind, name) {
            for &n in ctx.mesh.element(e).nodes {
                if let Some(m) = mask.get_mut(n as usize) {
                    *m = true;
                }
            }
        }
    }
    mask
}

/// Nodes per `Nodal Variable` flag: the first `n_nodes` permutation entries
/// are nodal, the rest belong to edge and p-element dofs.
fn index_range(view: &VarView<'_>, nodal: Option<bool>, n_nodes: usize) -> std::ops::Range<usize> {
    let n = view.n_perm();
    match nodal {
        None => 0..n,
        Some(true) => 0..n_nodes.min(n),
        Some(false) => n_nodes.min(n)..n,
    }
}

/// `VectorStatistics`: `sum`, `max`, `mean`, `variance`, ... over the nodes
/// of the field, the Euclidean norm per node for a vector field.
///
/// `owned` (a partitioned run): whether this rank owns each permutation
/// entry; the others are skipped. `reduce` sums over the ranks what the
/// means and the variance need (SaveScalars.F90:1974-2030).
pub(crate) fn vector_statistics(
    view: &VarView<'_>,
    oper: &str,
    nodal: Option<bool>,
    mask: Option<&[bool]>,
    n_nodes: usize,
    owned: Option<&[bool]>,
    reduce: Option<&dyn Communicator>,
) -> f64 {
    let (mut count, mut sumx, mut sumxx, mut sumabs) = (0usize, 0.0, 0.0, 0.0);
    let (mut max, mut min) = (f64::MAX.copysign(-1.0), f64::MAX);
    let (mut abs_max, mut abs_min) = (0.0f64, f64::MAX);
    let mut range = index_range(view, nodal, n_nodes);
    if let Some(m) = mask {
        range.end = range.end.min(m.len());
    }
    for i in range {
        if mask.is_some_and(|m| !m[i]) {
            continue;
        }
        let Some(slot) = view.slot(i) else { continue };
        if owned.is_some_and(|o| !o[i]) {
            continue;
        }
        let x = view.magnitude(slot);
        count += 1;
        sumx += x;
        sumxx += x * x;
        sumabs += x.abs();
        max = max.max(x);
        min = min.min(x);
        if x.abs() > abs_max.abs() {
            abs_max = x;
        }
        if x.abs() < abs_min.abs() {
            abs_min = x;
        }
    }
    let mut c = count as f64;
    if let (Some(comm), "mean" | "mean abs" | "mean square" | "variance") = (reduce, oper) {
        let mut sums = [c, sumx, sumxx, sumabs];
        comm.sum_f64(&mut sums);
        [c, sumx, sumxx, sumabs] = sums;
    }
    if c == 0.0 {
        return 0.0;
    }
    match oper {
        "sum" => sumx,
        "sum square" => sumxx,
        "sum abs" => sumabs,
        "max" => max,
        "min" => min,
        "range" => max - min,
        "max abs" => abs_max,
        "min abs" => abs_min,
        "mean" => sumx / c,
        "mean square" => sumxx / c,
        "rms" => (sumxx / c).sqrt(),
        "mean abs" => sumabs / c,
        "variance" => {
            // Despite the name this is the standard deviation (F90:2025).
            let mean = sumx / c;
            let v = sumxx / c - mean * mean;
            if v > 0.0 {
                v.sqrt()
            } else {
                0.0
            }
        }
        _ => unreachable!("statistic {oper} is checked when the plan is built"),
    }
}

/// `VectorMeanDeviation`: the mean absolute deviation from the mean, over
/// the `owned` nodes of this rank.
pub(crate) fn vector_mean_deviation(view: &VarView<'_>, mask: Option<&[bool]>, owned: Option<&[bool]>) -> f64 {
    let mut n = view.n_perm();
    if let Some(m) = mask {
        n = n.min(m.len());
    }
    let values: Vec<f64> = (0..n)
        .filter(|&i| mask.is_none_or(|m| m[i]) && owned.is_none_or(|o| o[i]))
        .filter_map(|i| view.slot(i))
        .map(|s| view.magnitude(s))
        .collect();
    if values.is_empty() {
        return 0.0;
    }
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    values.iter().map(|x| (x - mean).abs()).sum::<f64>() / values.len() as f64
}

/// What `BulkIntegrals` is asked for.
pub(crate) struct BulkRequest<'a> {
    pub oper: &'a str,
    pub mask: MaskKind,
    pub mask_name: &'a str,
    pub passive: Option<usize>,
    /// `Coefficient n`: the material keyword weighting the integral.
    pub coeff: Option<&'a str>,
    /// `Parallel Reduce`: the means, the rms and the variance sum their
    /// integrals over the ranks here (SaveScalars.F90:2378-2417).
    pub reduce: bool,
}

/// `ListGetReal(Material, name, n, nodes)`: a scalar material keyword at
/// `nodes`, zero where the material lacks it (as `ListGetReal` returns).
fn material_scalar(ctx: &SolverCtx<'_>, material: Option<&ParamMap>, name: &str, e: ElemId) -> Result<Vec<f64>, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    Ok(match material {
        Some(m) => ctx.real_at_nodes(m, name, e)?.unwrap_or_else(|| vec![0.0; n]),
        None => vec![0.0; n],
    })
}

/// `ListGetRealArray(Material, name, Pwrk, n, nodes)` as `EnergyTensor`
/// at each of `nodes` (SaveScalars.F90:2244, :2640): a 1-row value on the
/// diagonal, a column on the diagonal, else the matrix, at most 3x3.
fn energy_tensors(ctx: &SolverCtx<'_>, material: Option<&ParamMap>, name: &str, nodes: &[u32]) -> Result<Vec<[[f64; 3]; 3]>, SolverError> {
    let v = material.and_then(|m| m.get(name)).ok_or_else(|| {
        SolverError::Unsupported(format!("SaveScalars: Coefficient '{name}' missing from the material"))
    })?;
    let c = elmer_solver::expr::compile_value(v, &ctx.sim.backends.udfs);
    let (rows, cols) = (c.rows(), c.cols());
    let mut out = vec![0.0; nodes.len() * rows * cols];
    let matc: &dyn elmer_expr::MatcEngine = match ctx.sim.backends.matc.as_deref() {
        Some(m) => m,
        None => &elmer_solver::expr::NoMatc,
    };
    c.eval_nodes(nodes, &ctx.fields(), matc, &mut out)?;
    Ok(out
        .chunks_exact(rows * cols)
        .map(|p| {
            let mut t = [[0.0; 3]; 3];
            if rows == 1 {
                for (d, row) in t.iter_mut().enumerate() {
                    row[d] = p[0];
                }
            } else if cols == 1 {
                for d in 0..rows.min(3) {
                    t[d][d] = p[d];
                }
            } else {
                for i in 0..rows.min(3) {
                    for j in 0..cols.min(3) {
                        t[i][j] = p[i * cols + j];
                    }
                }
            }
            t
        })
        .collect())
}

/// `SUM(EnergyTensor(j,k,1:n) * Basis(1:n)) * Grad(k)` summed over `k`.
fn tensor_times(tensors: &[[[f64; 3]; 3]], basis: &[f64], grad: &[f64; 3], dim: usize) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (j, o) in out.iter_mut().enumerate().take(dim) {
        for k in 0..dim {
            *o += tensors.iter().zip(basis).map(|(t, b)| t[j][k] * b).sum::<f64>() * grad[k];
        }
    }
    out
}

/// `BulkIntegrals`, weighted by `Coefficient n` of the element's material
/// when given (a tensor for `diffusive energy`).
pub(crate) fn bulk_integral(
    ctx: &SolverCtx<'_>,
    fe: &Fe,
    view: &VarView<'_>,
    req: &BulkRequest<'_>,
) -> Result<f64, SolverError> {
    let axisym = axisymmetric(ctx)?;
    let dim = ctx.mesh.dim();
    if req.oper == "diffusive energy" && view.elemental {
        return Err(SolverError::Unsupported("SaveScalars: diffusive energy of an elemental variable".into()));
    }
    if req.oper == "diffusive energy" && view.ncomp != 1 {
        return Err(SolverError::Unsupported(
            "SaveScalars: diffusive energy of a vector field".into(),
        ));
    }
    let var_dofs = variable_dofs(ctx, view);
    // `ElementalVar` (a DG variable): `PermIndexes => Element % DgIndexes`,
    // the values interpolated over them.
    let dg = if view.dg {
        if req.oper == "diffusive energy" {
            return Err(SolverError::Unsupported("SaveScalars: diffusive energy of a DG variable".into()));
        }
        Some(
            ctx.sim
                .dg_indexes
                .as_ref()
                .ok_or_else(|| SolverError::fatal("SaveScalars", "a DG variable without the mesh's DG indexes"))?,
        )
    } else {
        None
    };
    let (mut integral1, mut integral2, mut vol) = (0.0, 0.0, 0.0);
    let mut hits = 0usize;
    let nb = ctx.mesh.n_bulk() as u32;
    let total = nb + ctx.mesh.n_boundary() as u32;
    for t in 0..total {
        // Boundary elements are visited only when no bulk element took part.
        if t == nb && hits > 0 {
            break;
        }
        let e = ElemId(t);
        let el = ctx.mesh.element(e);
        if is_point(el.etype) {
            continue;
        }
        // `ANY(Var % Perm(PermIndexes) == 0)`: an elemental variable's Perm
        // is indexed by element, yet the Fortran checks it at the node
        // indexes too.
        let perm_indexes: Vec<u32> = match dg {
            Some(ix) => ix.index.get(t as usize).cloned().unwrap_or_default(),
            None => el.nodes.to_vec(),
        };
        if view.perm.is_some() && perm_indexes.iter().any(|&n| n == elmer_core::NO_DOF || view.slot(n as usize).is_none()) {
            continue;
        }
        // An elemental variable has one value per element.
        let own = match view.elemental {
            false => None,
            true => Some(view.slot(t as usize).ok_or_else(|| {
                SolverError::Unsupported(format!("SaveScalars: element {t} has no value of an elemental variable"))
            })?),
        };
        hits += 1;
        if req.mask != MaskKind::None && !mask_holds(ctx, e, req.mask, req.mask_name) {
            continue;
        }
        let diff_energy = req.oper == "diffusive energy";
        let (mut energy_coeff, mut tensors) = (None, None);
        if let Some(name) = req.coeff {
            if t >= nb {
                return Err(SolverError::Unsupported("SaveScalars: Coefficient on boundary elements".into()));
            }
            let material = ctx.body_params(e).and_then(|b| b.material);
            if diff_energy {
                tensors = Some(energy_tensors(ctx, material, name, el.nodes)?);
            } else {
                energy_coeff = Some(material_scalar(ctx, material, name, e)?);
            }
        }
        let mut pfield = match var_dofs {
            Some(d) if own.is_none() && d.is_p_element(e) => Some(PField::new(ctx, d, e)?),
            _ => None,
        };
        for ip in element_points(ctx, fe, e, req.passive, axisym)? {
            // `coeff = SUM(EnergyCoeff * Basis)`, then `vol = coeff * vol + S`.
            let coeff = energy_coeff.as_ref().map_or(1.0, |c| c.iter().zip(&ip.basis).map(|(c, b)| c * b).sum());
            vol = coeff * vol + ip.s;
            let n = el.nodes.len();
            // On a p element of the variable's solver, the values and the
            // gradient (component 0) come from the p field.
            let mut pvals = Vec::new();
            let mut pgrad = None;
            if let Some(pf) = pfield.as_mut() {
                for k in 0..view.ncomp {
                    let (v, g) = pf.eval(view, k, ip.uvw)?;
                    pvals.push(v);
                    if k == 0 {
                        pgrad = Some(g);
                    }
                }
            }
            let comp = |k: usize| -> f64 {
                if let Some(&v) = pvals.get(k) {
                    return v;
                }
                match own {
                    Some(s) => view.at(s, k),
                    None => (0..n)
                        .map(|i| ip.basis[i] * view.slot(perm_indexes[i] as usize).map_or(0.0, |s| view.at(s, k)))
                        .sum(),
                }
            };
            let func = if view.ncomp > 1 {
                (0..view.ncomp).map(|k| comp(k).powi(2)).sum::<f64>().sqrt()
            } else {
                comp(0)
            };
            match req.oper {
                "volume" => integral1 += coeff * ip.s,
                "int" | "int mean" | "potential energy" => integral1 += ip.s * coeff * func,
                "int square" | "int square mean" | "int rms" => integral1 += ip.s * coeff * func * func,
                "int abs" | "int abs mean" => integral1 += ip.s * coeff * func.abs(),
                "int variance" => {
                    integral1 += ip.s * coeff * func;
                    integral2 += ip.s * coeff * func * func;
                }
                "diffusive energy" => {
                    let mut grad = [0.0; 3];
                    if let Some(g) = pgrad {
                        grad = g;
                    } else {
                        for i in 0..n {
                            let v = view.slot(el.nodes[i] as usize).map_or(0.0, |s| view.at(s, 0));
                            for (g, d) in grad.iter_mut().zip(&ip.grad[i]) {
                                *g += v * d;
                            }
                        }
                    }
                    integral1 += ip.s
                        * match &tensors {
                            None => grad[..dim].iter().map(|g| g * g).sum::<f64>(),
                            Some(t) => {
                                let cg = tensor_times(t, &ip.basis, &grad, dim);
                                (0..dim).map(|j| grad[j] * cg[j]).sum::<f64>()
                            }
                        };
                }
                _ => unreachable!("bulk operator {} is checked when the plan is built", req.oper),
            }
        }
    }
    let mut hits = hits as f64;
    if req.reduce && matches!(req.oper, "int mean" | "int square mean" | "int abs mean" | "int rms" | "int variance") {
        let mut sums = [hits, integral1, integral2, vol];
        ctx.comm.sum_f64(&mut sums);
        [hits, integral1, integral2, vol] = sums;
    }
    if hits == 0.0 {
        return Ok(0.0);
    }
    Ok(match req.oper {
        "volume" | "int" | "int abs" | "int square" | "potential energy" => integral1,
        "int mean" | "int square mean" | "int abs mean" => integral1 / vol,
        "int rms" => (integral1 / vol).sqrt(),
        "int variance" => (integral2 / vol - (integral1 / vol).powi(2)).sqrt(),
        "diffusive energy" => 0.5 * integral1,
        _ => unreachable!(),
    })
}

/// Result of `BoundaryIntegrals` for the boundary conditions that took part.
pub(crate) struct BoundaryTotals {
    pub fluxes: Vec<f64>,
    pub areas: Vec<f64>,
    /// `Save Flux Range`: the smallest and largest point flux of a flux
    /// operator.
    pub range: (f64, f64),
}

/// Whether BC `bc` (a section) is one of the `ActiveBC` of SaveScalars.F90:641.
pub(crate) fn bc_is_active(bc: &elmer_core::ParamMap, mask_name: &str) -> bool {
    bc.logical("flux integrate") == Some(true) || bc.logical(mask_name) == Some(true)
}

/// The parent `BoundaryIntegrals` takes the gradient from for `diffusive
/// flux`: the one of `Flux Integrate Body`, else the left parent unless the
/// field misses one of its nodes, then the right one.
fn flux_parent(ctx: &SolverCtx<'_>, e: ElemId, bc: &elmer_core::ParamMap, v: &VarView<'_>) -> Result<ElemId, SolverError> {
    const CALLER: &str = "SaveScalars";
    let [left, right] = ctx.mesh.element(e).parents;
    if let Some(body) = bc.integer("flux integrate body") {
        let of = |p: Option<ElemId>| p.filter(|&p| ctx.body_params(p).is_some_and(|b| b.body_id as i32 == body));
        return of(left).or_else(|| of(right)).ok_or_else(|| {
            SolverError::fatal(CALLER, format!("No such flux integrate body on bc {}", ctx.bc_id(e).unwrap_or(0)))
        });
    }
    let has_field = |p: ElemId| v.perm.is_none() || ctx.mesh.element(p).nodes.iter().all(|&n| v.slot(n as usize).is_some());
    left.filter(|&p| has_field(p))
        .or_else(|| right.filter(|&p| has_field(p)))
        .ok_or_else(|| SolverError::fatal(CALLER, "No solution available for specified boundary"))
}

/// `NormalVector(Element, ElementNodes, u, v, Check=.TRUE.)`
/// (ElementGeometry.F90:634) of boundary element `e` at its reference point
/// `uvw`, `xyz` its nodes (with the passive coordinate zeroed).
///
/// The direction is that of `CheckNormalDirection` (:451-568), whichever
/// parent the flux is taken in: out of the parent with the larger body id,
/// or out of the only one, or into the body of `Normal Target Body`. Between
/// two elements of one body the normal stays as the nodes order it.
fn flux_normal(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    bc: &elmer_core::ParamMap,
    xyz: &[[f64; 3]],
    uvw: [f64; 3],
) -> Result<[f64; 3], SolverError> {
    let el = ctx.mesh.element(e);
    let family = el.etype.0 / 100;
    if !(2..=4).contains(&family) || (family == 2 && ctx.mesh.dim() > 2) {
        return Err(SolverError::Unsupported(format!("SaveScalars flux operators on boundary element {}", el.etype.0)));
    }
    let shape = |code: u16| {
        elmer_interp::shape::Shape::get(code)
            .ok_or_else(|| SolverError::Unsupported(format!("SaveScalars flux operators on element {code}")))
    };
    let bshape = shape(el.etype.0)?;
    let mut dl = vec![[0.0; 3]; xyz.len()];
    bshape.dbasis(uvw, &mut dl);
    let tangent = |k: usize| -> [f64; 3] { std::array::from_fn(|a| xyz.iter().zip(&dl).map(|(x, d)| x[a] * d[k]).sum()) };
    let t = tangent(0);
    let mut n = if family == 2 {
        [-t[1], t[0], 0.0]
    } else {
        let b = tangent(1);
        [t[1] * b[2] - t[2] * b[1], t[2] * b[0] - t[0] * b[2], t[0] * b[1] - t[1] * b[0]]
    };
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    n = n.map(|c| c / len);

    let out_body = bc.integer("normal target body").filter(|&k| k > 0);
    let body = |p: ElemId| ctx.body_params(p).map_or(0, |b| b.body_id as i32);
    let reference = match el.parents {
        [Some(l), Some(r)] => match out_body {
            Some(k) => Some(if body(l) == k { r } else { l }),
            None => match body(l).cmp(&body(r)) {
                std::cmp::Ordering::Greater => Some(l),
                std::cmp::Ordering::Less => Some(r),
                std::cmp::Ordering::Equal => None,
            },
        },
        [l, r] => l.or(r),
    };
    let Some(p) = reference else { return Ok(n) };
    let pel = ctx.mesh.element(p);
    let pshape = shape(pel.etype.0)?;
    let centre = match pel.etype.0 / 100 {
        2 | 4 | 8 => [0.0; 3],
        3 | 7 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        5 => [0.25; 3],
        6 => [0.0, 0.0, 1.0 / 3.0],
        _ => return Err(SolverError::fatal("CheckNormalDirection", "Invalid elementcode for parent element!")),
    };
    let mut pb = vec![0.0; pel.nodes.len()];
    pshape.basis(centre, &mut pb);
    let mut bb = vec![0.0; xyz.len()];
    bshape.basis(uvw, &mut bb);
    let d: f64 = (0..3)
        .map(|a| {
            let c: f64 = pel.nodes.iter().zip(&pb).map(|(&m, b)| b * ctx.mesh.coord(m)[a]).sum();
            let x: f64 = xyz.iter().zip(&bb).map(|(x, b)| b * x[a]).sum();
            (c - x) * n[a]
        })
        .sum();
    if (d > 0.0) != (out_body == Some(body(p))) {
        n = n.map(|c| -c);
    }
    Ok(n)
}

/// `diffusive flux` at one integration point of boundary element `e`: the
/// normal component of `EnergyTensor . grad u`, the gradient taken in
/// `parent`; the tensor (`Coefficient n`, at the boundary nodes) is the
/// identity without one. In a p element of the field's solver the gradient
/// is that of the p field (`EvaluateVariableAtGivenPoint(.., DoGrad, Parent)`,
/// ElementUtils.F90:3735).
#[allow(clippy::too_many_arguments)]
fn diffusive_flux(
    ctx: &SolverCtx<'_>,
    fe: &Fe,
    e: ElemId,
    parent: ElemId,
    v: &VarView<'_>,
    basis: &[f64],
    tensors: Option<&[[[f64; 3]; 3]]>,
    nrm: [f64; 3],
) -> Result<f64, SolverError> {
    let el = ctx.mesh.element(e);
    let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let mut x = [0.0; 3];
    for (b, p) in basis.iter().zip(&xyz) {
        for k in 0..3 {
            x[k] += b * p[k];
        }
    }
    let pel = ctx.mesh.element(parent);
    let pxyz: Vec<[f64; 3]> = pel.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
    let shape = elmer_interp::shape::Shape::get(pel.etype.0)
        .ok_or_else(|| SolverError::Unsupported(format!("SaveScalars diffusive flux on element {}", pel.etype.0)))?;
    let dim = ctx.mesh.dim();
    let uvw = elmer_interp::geom::global_to_local(shape, &pxyz, x, dim);
    let grad = match variable_dofs(ctx, v).filter(|d| d.is_p_element(parent)) {
        Some(d) => PField::new(ctx, d, parent)?.eval(v, 0, uvw)?.1,
        None => {
            let mut out = BasisEval::default();
            fe.basis
                .eval(pel.etype, &pxyz, uvw, &mut out)
                .map_err(|m| SolverError::fatal("ElementInfo", format!("element {}: {m}", parent.0 + 1)))?;
            let mut grad = [0.0; 3];
            for (k, &n) in pel.nodes.iter().enumerate() {
                let u = v.slot(n as usize).map_or(0.0, |s| v.at(s, 0));
                for d in 0..3 {
                    grad[d] += out.dbasis_dx[k][d] * u;
                }
            }
            grad
        }
    };
    let flow = match tensors {
        Some(t) => tensor_times(t, basis, &grad, dim),
        None => grad,
    };
    Ok((0..dim).map(|d| nrm[d] * flow[d]).sum())
}

/// `convective flux` at one integration point of boundary element `e`
/// (SaveScalars.F90:2788): the normal component of `u * velocity` with the
/// velocity of `Flow Solution` for a scalar field, of the field itself for
/// a vector field, interpolated on the boundary element. Without
/// `Coefficient` the coefficient is one. `comps` is the field, or the
/// component fields of a component variable (`LocalVectorSolution` rows;
/// the missing rows are zero).
fn convective_flux(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    comps: &[&VarView<'_>],
    velo: Option<&VarView<'_>>,
    basis: &[f64],
    nrm: [f64; 3],
) -> f64 {
    let el = ctx.mesh.element(e);
    let dim = ctx.mesh.dim();
    let interp = |view: &VarView<'_>, k: usize| -> f64 {
        el.nodes.iter().zip(basis).map(|(&n, b)| b * view.slot(n as usize).map_or(0.0, |s| view.at(s, k))).sum()
    };
    let v = comps[0];
    let mut flow = [0.0; 3];
    match velo {
        Some(w) => {
            for (j, f) in flow.iter_mut().enumerate().take(dim) {
                // SUM(LocalVectorSolution(1,:) * LocalVeloSolution(j,:) * Basis)
                *f = el
                    .nodes
                    .iter()
                    .zip(basis)
                    .map(|(&n, b)| {
                        let u = v.slot(n as usize).map_or(0.0, |s| v.at(s, 0));
                        let vel = w.slot(n as usize).map_or(0.0, |s| w.at(s, j));
                        b * u * vel
                    })
                    .sum();
            }
        }
        None if comps.len() > 1 || v.ncomp == 1 => {
            for (f, c) in flow.iter_mut().zip(comps).take(dim) {
                *f = interp(c, 0);
            }
        }
        None => {
            for (j, f) in flow.iter_mut().enumerate().take(dim) {
                *f = interp(v, j);
            }
        }
    }
    (0..dim).map(|d| nrm[d] * flow[d]).sum()
}

/// `BoundaryIntegrals` for `boundary int`, `boundary int mean`, `area`,
/// `diffusive flux` and `convective flux`; per boundary condition, 0-based.
///
/// `others` are the `Var2`, `Var3` of a component variable (`convective
/// flux` of `<name>` given as `<name> 1`, `<name> 2`, ..; `view` is `<name>
/// 1`). BoundaryIntegrals reads them only while `NoDofs` is still one: the
/// first boundary element with a boundary condition, masked or not, reads
/// every component and sets `NoDofs`; from then on `GetVectorLocalSolution`
/// of the one-dof `<name> 1` leaves the other rows zero
/// (SaveScalars.F90:2529-2552), so the later elements see `<name> 1` alone.
#[allow(clippy::too_many_arguments)]
pub(crate) fn boundary_integrals(
    ctx: &SolverCtx<'_>,
    fe: &Fe,
    view: Option<&VarView<'_>>,
    others: &[VarView<'_>],
    oper: &str,
    mask_name: &str,
    passive: Option<usize>,
    coeff: Option<&str>,
) -> Result<BoundaryTotals, SolverError> {
    if coeff.is_some() && oper != "diffusive flux" {
        return Err(SolverError::Unsupported(format!("SaveScalars: Coefficient with {oper}")));
    }
    let axisym = axisymmetric(ctx)?;
    let nbc = ctx.sim.model.boundary_conditions.len();
    let mut totals = BoundaryTotals {
        fluxes: vec![0.0; nbc],
        areas: vec![0.0; nbc],
        range: (f64::MAX, -f64::MAX),
    };
    let area_only = oper == "area";
    let dim = ctx.mesh.dim();
    // `convective flux` of a scalar takes the velocity of `Flow Solution`.
    let velo = match (oper, view) {
        ("convective flux", Some(v)) if v.ncomp == 1 => match crate::view::resolve(&ctx.sim.vars, "flow solution")? {
            Some(crate::view::Resolved::Field(w)) if w.ncomp >= dim => Some(w),
            _ => {
                return Err(SolverError::fatal(
                    "SaveScalars",
                    "For convective flux of a scalar we need the convective field!",
                ))
            }
        },
        ("convective flux", Some(v)) if v.ncomp < dim => {
            return Err(SolverError::Unsupported(format!("SaveScalars: convective flux & NoDofs {} < DIM", v.ncomp)))
        }
        _ => None,
    };
    // NoDofs > 1 once a component variable's components have been read.
    let mut components_read = false;
    let nb = ctx.mesh.n_bulk() as u32;
    for t in nb..nb + ctx.mesh.n_boundary() as u32 {
        let e = ElemId(t);
        let Some(bc_ix) = ctx.bc_id(e) else { continue };
        let all_components = !others.is_empty() && !area_only && !components_read;
        components_read |= all_components;
        let bc = &ctx.sim.model.boundary_conditions[bc_ix - 1];
        if !bc_is_active(bc, mask_name) {
            continue;
        }
        let el = ctx.mesh.element(e);
        if is_point(el.etype) {
            continue;
        }
        let field = if area_only { None } else { view };
        // `GetScalarLocalSolution` (DefUtils.F90:652): a DG field's values
        // are at the boundary element's own `DGIndexes`. The check below
        // still reads `Perm` by node number, as the Fortran does.
        let dg = match field.filter(|v| v.dg) {
            Some(_) if oper != "boundary int" && oper != "boundary int mean" => {
                return Err(SolverError::Unsupported(format!("SaveScalars: {oper} of a DG field")));
            }
            Some(_) => {
                let ix = ctx.sim.dg_indexes.as_ref().and_then(|d| d.index.get(e.0 as usize));
                Some(ix.ok_or_else(|| SolverError::fatal("SaveScalars", "a DG field without the mesh's DG indexes"))?)
            }
            None => None,
        };
        if let Some(v) = field {
            if v.perm.is_some() && el.nodes.iter().any(|&n| v.slot(n as usize).is_none()) {
                continue;
            }
        }
        let parent = match (oper, field) {
            ("diffusive flux", Some(v)) => {
                if v.ncomp != 1 {
                    return Err(SolverError::fatal("SaveScalars", "diffusive flux & NoDofs /= 1?"));
                }
                Some(flux_parent(ctx, e, bc, v)?)
            }
            ("convective flux", Some(v)) => Some(flux_parent(ctx, e, bc, v)?),
            _ => None,
        };
        // The parent's material, at the boundary element's nodes.
        let tensors = match (coeff, parent) {
            (Some(name), Some(p)) => {
                let material = ctx.body_params(p).and_then(|b| b.material);
                Some(energy_tensors(ctx, material, name, el.nodes)?)
            }
            _ => None,
        };
        // `ElementNodes`, the passive coordinate zeroed.
        let mut xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
        if let Some(p) = passive.filter(|p| (1..=3).contains(p)) {
            xyz.iter_mut().for_each(|x| x[p - 1] = 0.0);
        }
        for ip in element_points(ctx, fe, e, passive, axisym)? {
            let flux = match field {
                None => ip.s,
                Some(v) if parent.is_some() => {
                    let nrm = flux_normal(ctx, e, bc, &xyz, ip.uvw)?;
                    let flux = if oper == "convective flux" {
                        if others.is_empty() {
                            convective_flux(ctx, e, &[v], velo.as_ref(), &ip.basis, nrm)
                        } else {
                            // NoDofs > 1: the components as a vector, of which
                            // only the first is still read after one element.
                            let mut comps = vec![v];
                            if all_components {
                                comps.extend(others.iter());
                            }
                            convective_flux(ctx, e, &comps, None, &ip.basis, nrm)
                        }
                    } else {
                        diffusive_flux(ctx, fe, e, parent.unwrap(), v, &ip.basis, tensors.as_deref(), nrm)?
                    };
                    totals.range = (totals.range.0.min(flux), totals.range.1.max(flux));
                    ip.s * flux
                }
                Some(v) => {
                    let comp = |k: usize| -> f64 {
                        dg.map_or(el.nodes, |ix| &ix[..])
                            .iter()
                            .zip(&ip.basis)
                            .map(|(&n, b)| b * v.slot(n as usize).map_or(0.0, |s| v.at(s, k)))
                            .sum()
                    };
                    let func = if v.ncomp > 1 {
                        (0..v.ncomp).map(|k| comp(k).powi(2)).sum::<f64>().sqrt()
                    } else {
                        comp(0)
                    };
                    ip.s * func
                }
            };
            totals.fluxes[bc_ix - 1] += flux;
            totals.areas[bc_ix - 1] += ip.s;
        }
    }
    Ok(totals)
}

/// `BoundaryStatistics`: one value over the distinct nodes of the boundary
/// elements whose BC has `mask_name` true, and over the edge and face dofs
/// of those elements for a field of a p solver (`mGetElementDOFs(Indexes,
/// Element, Var % Solver)`, SaveScalars.F90:2922). Returns the value and the
/// number of dofs visited.
pub(crate) fn boundary_statistics(
    ctx: &SolverCtx<'_>,
    view: &VarView<'_>,
    oper: &str,
    mask_name: &str,
) -> Result<(f64, usize), SolverError> {
    let (find_min_max, mut value) = match oper {
        "boundary min" | "boundary min abs" => (true, f64::MAX),
        "boundary max" | "boundary max abs" => (true, -f64::MAX),
        _ => (false, 0.0),
    };
    let mut seen = vec![false; view.values.len() / view.stride.max(1)];
    let mut count = 0usize;
    // In a partitioned run a sum counts only the nodes this rank owns
    // (`NeighbourList(..) % Neighbours(1) == MyPE`, SaveScalars.F90:2951).
    let owned = if find_min_max { None } else { ctx.node_owned() };
    let dofs = variable_dofs(ctx, view);
    let mut slots = Vec::new();
    let nb = ctx.mesh.n_bulk() as u32;
    for t in nb..nb + ctx.mesh.n_boundary() as u32 {
        let e = ElemId(t);
        let Some(bc) = ctx.bc_params(e) else { continue };
        if bc.logical(mask_name) != Some(true) {
            continue;
        }
        let nodes = ctx.mesh.element(e).nodes;
        match dofs {
            Some(d) => {
                d.element_slots(e, &mut slots);
                if owned.is_some() && slots.len() > nodes.len() {
                    return Err(SolverError::Unsupported(format!("SaveScalars: {oper} of a p element field in parallel")));
                }
            }
            None => {
                slots.clear();
                slots.extend(nodes.iter().map(|&n| view.slot(n as usize).map_or(elmer_core::NO_DOF, |s| s as u32)));
            }
        }
        for (i, &slot) in slots.iter().enumerate() {
            if slot == elmer_core::NO_DOF {
                continue;
            }
            let slot = slot as usize;
            if seen[slot] {
                continue;
            }
            if owned.is_some_and(|o| !o[nodes[i] as usize]) {
                continue;
            }
            seen[slot] = true;
            let val = if view.ncomp <= 1 {
                view.at(slot, 0)
            } else {
                // BoundaryStatistics sums the components and takes the root
                // without squaring them first (SaveScalars.F90:2965-2968).
                (0..view.ncomp).map(|k| view.at(slot, k)).sum::<f64>().sqrt()
            };
            if find_min_max {
                match oper {
                    "boundary min" => value = value.min(val),
                    "boundary max" => value = value.max(val),
                    "boundary min abs" => {
                        if value.abs() < val.abs() {
                            value = val;
                        }
                    }
                    _ => {
                        if value.abs() > val.abs() {
                            value = val;
                        }
                    }
                }
            } else {
                value += val;
            }
            count += 1;
        }
    }
    if oper == "boundary dofs" {
        value = count as f64;
    }
    Ok((value, count))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The nodal reference triangle's and tetrahedron's vertices land on
    /// the p reference element's (`ConvertToPReference`): the triangle
    /// (-1,0), (1,0), (0,sqrt 3); the tetrahedron adds (0, 1/sqrt 3,
    /// 2 sqrt(2/3)). Quads and bricks are unchanged.
    #[test]
    fn nodal_points_move_to_the_p_reference_element() {
        let s3 = 3.0f64.sqrt();
        let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-15);
        let tri = ElementType(303);
        assert!(close(to_p_reference(tri, [0.0, 0.0, 0.0]).unwrap(), [-1.0, 0.0, 0.0]));
        assert!(close(to_p_reference(tri, [1.0, 0.0, 0.0]).unwrap(), [1.0, 0.0, 0.0]));
        assert!(close(to_p_reference(tri, [0.0, 1.0, 0.0]).unwrap(), [0.0, s3, 0.0]));
        let tet = ElementType(510);
        let top = to_p_reference(tet, [0.0, 0.0, 1.0]).unwrap();
        assert!(close(top, [0.0, 1.0 / s3, 2.0 * (2.0f64 / 3.0).sqrt()]));
        assert_eq!(to_p_reference(ElementType(408), [0.3, -0.2, 0.0]).unwrap(), [0.3, -0.2, 0.0]);
        assert!(to_p_reference(ElementType(101), [0.0; 3]).is_ok());
        assert!(to_p_reference(ElementType(901), [0.0; 3]).is_err());
    }

    /// In a partitioned run each rank counts the entries it owns and the
    /// mean divides the global sum by the global count
    /// (SaveScalars.F90:1940-2010); the extrema keep every entry.
    #[test]
    fn statistics_over_the_owned_nodes_and_the_ranks() {
        struct Other;
        impl Communicator for Other {
            fn rank(&self) -> usize {
                0
            }
            fn size(&self) -> usize {
                2
            }
            fn sum_f64(&self, b: &mut [f64]) {
                // The other rank owns one node of value 6.
                for (x, o) in b.iter_mut().zip([1.0, 6.0, 36.0, 6.0]) {
                    *x += o;
                }
            }
            fn max_f64(&self, _: &mut [f64]) {}
            fn barrier(&self) {}
        }
        let v = [1.0, 2.0, 6.0];
        let view = VarView { values: &v, perm: None, stride: 1, offset: 0, ncomp: 1, elemental: false, dg: false, ip: false };
        let owned = [true, true, false];
        let stat = |oper: &str| vector_statistics(&view, oper, None, None, 3, Some(&owned), Some(&Other));
        assert_eq!(stat("sum"), 3.0);
        assert_eq!(stat("mean"), 3.0);
        assert_eq!(stat("mean square"), 41.0 / 3.0);
        assert_eq!(vector_statistics(&view, "max", None, None, 3, None, Some(&Other)), 6.0);
        assert_eq!(vector_mean_deviation(&view, None, Some(&owned)), 0.5);
    }
}
