//! `RotMSolver` (CoordinateTransform.F90:94-484): the local coordinate
//! system of the coils. On every active element of a body with `Alpha
//! Reference` and `Beta Reference`, at each node, the gradients of the
//! direction fields `alpha` and `beta` (DirectionSolver's DG `alpha
//! Direction` / `beta Direction`, else the nodal `alpha` / `beta`) give the
//! element frame `(grad alpha, grad beta, grad alpha x grad beta)`; its
//! rotation from the reference frame, made orthogonal by the polar
//! decomposition, goes to the DG `RotM E` (row-major, nine dofs) and its
//! columns to `Alpha Vector E`, `Beta Vector E` and `Gamma Vector E`.
//!
//! The solver solves nothing: its variable (`Dummy`) stays zero.
//!
//! Refused: `Local Coordinate System Beta Reference and Gamma` (the frame
//! from `CoilCurrent E`), and a NaN frame (`NormalOfDegenerateElement`).

use elmer_core::{BasisEval, ElemId, FieldKind, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, VarId};

const CALLER: &str = "RotMSolver";

/// `(library, entry)`.
pub const PROCEDURE: (&str, &str) = ("CoordinateTransform", "RotMSolver");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(RotMSolver::default())));
}

fn unsupported(what: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", what.into()))
}

type M3 = [[f64; 3]; 3];
type V3 = [f64; 3];

/// `ind1`, `ind2`: the row-major order of `RotM E`'s nine components.
const IND1: [usize; 9] = [0, 0, 0, 1, 1, 1, 2, 2, 2];
const IND2: [usize; 9] = [0, 1, 2, 0, 1, 2, 0, 1, 2];

/// The SAVEd state of the `First` visit (CoordinateTransform.F90:136-191).
struct Setup {
    rotm: VarId,
    alpha: VarId,
    beta: VarId,
    gamma: VarId,
    use_pdecomp: bool,
    /// `REAL :: PDDetTol`: a default (single precision) real.
    pd_det_tol: f32,
    pd_max_iter: i64,
}

#[derive(Default)]
pub struct RotMSolver {
    setup: Option<Setup>,
}

fn required_var(ctx: &SolverCtx<'_>, name: &str) -> Result<VarId, SolverError> {
    ctx.sim.vars.id(name).ok_or_else(|| SolverError::fatal("RotMSolver()", format!("{name} variable not found")))
}

impl RotMSolver {
    fn first(ctx: &mut SolverCtx<'_>) -> Result<Setup, SolverError> {
        let rotm = required_var(ctx, "RotM E")?;
        let alpha = required_var(ctx, "Alpha Vector E")?;
        let beta = required_var(ctx, "Beta Vector E")?;
        let gamma = required_var(ctx, "Gamma Vector E")?;
        let p = ctx.params().clone();
        let use_pdecomp = p.logical("use polar decomposition").unwrap_or(true);
        let pd_det_tol = match ctx.creal(&p, "polar decomposition determinant tolerance")? {
            Some(t) => t as f32,
            None => {
                ctx.warn("CoordinateTransform", "Polar Decomposition Determinant Tolerance not set.");
                1e-9
            }
        };
        let pd_max_iter = match p.integer("polar decomposition max iterations") {
            Some(i) => i64::from(i),
            None => {
                ctx.warn("CoordinateTransform", "Polar Decomposition Max Iteration not set.");
                100
            }
        };
        Ok(Setup { rotm, alpha, beta, gamma, use_pdecomp, pd_det_tol, pd_max_iter })
    }
}

/// `GetConstRealArray(BodyParams, a, key)` of a three-component reference
/// direction; `None` when the body lacks it.
fn reference(body: &ParamMap, key: &str, what: &str) -> Result<Option<V3>, SolverError> {
    match body.get(key) {
        None => Ok(None),
        Some(&Value::Real { rows, ref data, .. }) => {
            if rows != 3 {
                return Err(SolverError::fatal(CALLER, format!("{what} should have three components!")));
            }
            // alpha_ref(1:3,1): the first column.
            let cols = data.len() / 3;
            Ok(Some([data[0], data[cols], data[2 * cols]]))
        }
        Some(_) => Err(unsupported(format!("'{key}' that is not a constant real array"))),
    }
}

impl Solver for RotMSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if self.setup.is_none() {
            self.setup = Some(Self::first(ctx)?);
        }
        let setup = self.setup.as_ref().expect("set above");
        // CoordSys_ijk: the Cartesian axes as rows.
        let ijk: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for e in elems {
            let Some(bp) = ctx.body_params(e) else {
                return Err(SolverError::fatal(CALLER, "Body Parameters not found"));
            };
            let body = bp.body;
            let Some(a) = reference(body, "alpha reference", "Alpha Reference")? else { continue };
            let Some(b) = reference(body, "beta reference", "Beta Reference")? else { continue };
            if body.logical("local coordinate system beta reference and gamma") == Some(true) {
                return Err(unsupported("Local Coordinate System Beta Reference and Gamma"));
            }
            let r0 = normalized(a);
            let r1 = normalized(b);
            let reference = [r0, r1, normalized(cross(r0, r1))];
            compute_rotm(ctx, setup, e, &ijk, &reference)?;
        }
        Ok(())
    }
}

/// `GetLocalSolution(x, name)` of a scalar field at the element's nodes
/// (its DG indexes for a DG field), zero where the field has no value;
/// `None` when there is no such field.
fn local_solution(ctx: &SolverCtx<'_>, name: &str, e: ElemId) -> Result<Option<Vec<f64>>, SolverError> {
    let Some(id) = ctx.sim.vars.id(name) else { return Ok(None) };
    let v = ctx.sim.vars.by_id(id);
    let nodes = ctx.mesh.element(e).nodes;
    match v.kind {
        FieldKind::Nodal => Ok(Some(nodes.iter().map(|&k| v.slot(k).map_or(0.0, |s| v.values[s * v.dofs])).collect())),
        FieldKind::Dg => {
            let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "a DG field without DG indexes"))?;
            let perm = v.perm.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "a DG field without a permutation"))?;
            Ok(Some(
                dg.index[e.0 as usize][..nodes.len()]
                    .iter()
                    .map(|&ix| match perm.get(ix as usize) {
                        Some(&r) if r != NO_DOF => v.values[r as usize * v.dofs],
                        _ => 0.0,
                    })
                    .collect(),
            ))
        }
        k => Err(unsupported(format!("the direction field {name} of kind {k:?}"))),
    }
}

/// The first field of `names` that exists (`VariableGet`, in order).
fn direction(ctx: &SolverCtx<'_>, names: [&str; 2], e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    for name in names {
        if let Some(v) = local_solution(ctx, name, e)? {
            return Ok(v);
        }
    }
    // Neither field: the automatic array keeps whatever it held.
    Err(unsupported(format!("no field {} nor {} for the {n} nodes of an element", names[0], names[1])))
}

/// `ComputeRotM` (CoordinateTransform.F90:233-399).
fn compute_rotm(ctx: &mut SolverCtx<'_>, setup: &Setup, e: ElemId, ijk: &M3, reference: &M3) -> Result<(), SolverError> {
    let el = ctx.mesh.element(e);
    let nn = el.nodes.len();
    let xyz: Vec<V3> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let alpha = direction(ctx, ["alpha direction", "alpha"], e, nn)?;
    let beta = direction(ctx, ["beta direction", "beta"], e, nn)?;
    let def = elmer_fe::element_type(el.etype.0).map_err(|x| SolverError::fatal(CALLER, x.to_string()))?;
    let dg = ctx.sim.dg_indexes.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "RotM E without DG indexes"))?;
    let dgix: Vec<u32> = dg.index[e.0 as usize][..nn].to_vec();
    let mut status = MetricStatus::default();
    let mut writes: Vec<(VarId, usize, f64)> = Vec::new();
    let slot_of = |ctx: &SolverCtx<'_>, id: VarId, j: usize| -> Result<(usize, usize), SolverError> {
        // `Values(DOFs*(Perm(DGIndexes(j))-1)+k)` whatever the field's type:
        // the exported fields of this DG solver live on its DG permutation.
        let v = ctx.sim.vars.by_id(id);
        let perm = v.perm.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "a DG field without a permutation"))?;
        match perm.get(dgix[j] as usize) {
            Some(&r) if r != NO_DOF => Ok((r as usize, v.dofs)),
            _ => Err(SolverError::fatal(CALLER, format!("an element outside {}", v.name))),
        }
    };
    for j in 0..nn {
        let mut be = BasisEval::default();
        elmer_fe::info::element_info(def, &xyz, [def.node_u[j], def.node_v[j], def.node_w[j]], ctx.mesh.dim(), &mut status, &mut be)
            .map_err(|x| SolverError::fatal(CALLER, x.to_string()))?;
        let g = &be.dbasis_dx[..nn];
        let c0 = normalized(vecmat(&alpha, g));
        if c0.iter().any(|x| x.is_nan()) {
            return Err(unsupported("a NaN element coordinate system (NormalOfDegenerateElement)"));
        }
        let c1 = normalized(vecmat(&beta, g));
        if c1.iter().any(|x| x.is_nan()) {
            return Err(unsupported("a NaN element coordinate system (NormalOfDegenerateElement)"));
        }
        let coord_sys = [c0, c1, normalized(cross(c0, c1))];
        let jac_ref = jac(reference, ijk);
        let jac_e = jac(&coord_sys, reference);
        let mut relem = matmul(&jac_ref, &jac_e);
        if setup.use_pdecomp {
            polar_decomposition(&mut relem, setup.pd_max_iter, setup.pd_det_tol)?;
        }
        // CoordSys2(i,:) = MATMUL(Relem, e_i): the columns of Relem.
        let col = |i: usize| -> V3 { [0, 1, 2].map(|k| relem[k][0] * ijk[i][0] + relem[k][1] * ijk[i][1] + relem[k][2] * ijk[i][2]) };
        let (r, d) = slot_of(ctx, setup.rotm, j)?;
        for k in 0..d {
            writes.push((setup.rotm, d * r + k, relem[IND1[k]][IND2[k]]));
        }
        for (i, id) in [setup.alpha, setup.beta, setup.gamma].into_iter().enumerate() {
            let c = col(i);
            let (r, d) = slot_of(ctx, id, j)?;
            for (k, ck) in c.iter().enumerate().take(d) {
                writes.push((id, d * r + k, *ck));
            }
        }
    }
    for (id, i, x) in writes {
        let v = ctx.sim.vars.by_id_mut(id);
        v.values[i] = x;
        v.values_changed = true;
    }
    Ok(())
}

/// `MATMUL(x(1:nn), dBasisdx(1:nn,:))`.
fn vecmat(x: &[f64], g: &[[f64; 3]]) -> V3 {
    [0, 1, 2].map(|k| x.iter().zip(g).fold(0.0, |s, (a, gi)| s + a * gi[k]))
}

/// `normalized(a) = a / SQRT(SUM(a**2))` (VecUtils).
fn normalized(a: V3) -> V3 {
    let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    a.map(|x| x / n)
}

/// Elmer's `CrossProduct( v1, v2 )`.
fn cross(v1: V3, v2: V3) -> V3 {
    [v1[1] * v2[2] - v1[2] * v2[1], -v1[0] * v2[2] + v1[2] * v2[0], v1[0] * v2[1] - v1[1] * v2[0]]
}

fn dot(a: &V3, b: &V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `jac(OldCoord, NewCoord)` (VecUtils): `jac(i,j) = New_i . Old_j /
/// |Old_j|` over the rows of the frames.
fn jac(old: &M3, new: &M3) -> M3 {
    let mut j = [[0.0; 3]; 3];
    for (r, row) in j.iter_mut().enumerate() {
        for (c, x) in row.iter_mut().enumerate() {
            *x = dot(&new[r], &old[c]) / dot(&old[c], &old[c]).sqrt();
        }
    }
    j
}

fn matmul(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for (i, row) in c.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

/// `Det3x3` (LinearAlgebra.F90).
fn det3x3(a: &M3) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// `InvertMatrix3x3( A, B, detA )` (LinearAlgebra.F90).
fn invert3x3(g: &M3, det: f64) -> M3 {
    let s = 1.0 / det;
    let mut gi = [[0.0; 3]; 3];
    gi[0][0] = s * (g[1][1] * g[2][2] - g[2][1] * g[1][2]);
    gi[1][0] = -s * (g[1][0] * g[2][2] - g[2][0] * g[1][2]);
    gi[2][0] = s * (g[1][0] * g[2][1] - g[2][0] * g[1][1]);
    gi[0][1] = -s * (g[0][1] * g[2][2] - g[2][1] * g[0][2]);
    gi[1][1] = s * (g[0][0] * g[2][2] - g[2][0] * g[0][2]);
    gi[2][1] = -s * (g[0][0] * g[2][1] - g[2][0] * g[0][1]);
    gi[0][2] = s * (g[0][1] * g[1][2] - g[1][1] * g[0][2]);
    gi[1][2] = -s * (g[0][0] * g[1][2] - g[1][0] * g[0][2]);
    gi[2][2] = s * (g[0][0] * g[1][1] - g[1][0] * g[0][1]);
    gi
}

/// `PolarDecomposition` (CoordinateTransform.F90:401-437): the iteration
/// `R = (R + R^-T) / 2` until the determinant before a step is within
/// `tol` of one.
fn polar_decomposition(r: &mut M3, max_iter: i64, tol: f32) -> Result<(), SolverError> {
    if r.iter().flatten().any(|x| x.is_nan()) {
        return Ok(());
    }
    let tol = f64::from(tol);
    let mut det = 0.0;
    for _ in 0..max_iter.max(0) {
        det = det3x3(r);
        let inv = invert3x3(r, det);
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] = (r[i][j] + inv[j][i]) / 2.0;
            }
        }
        if (det - 1.0).abs() <= tol {
            return Ok(());
        }
    }
    Err(SolverError::fatal(
        "PolarDecomposition",
        format!("Failed: Polar Decomposition Tolerance (|det-1| = {:e})", (det - 1.0).abs()),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rotation is its own polar factor: one step, the determinant one.
    #[test]
    fn polar_decomposition_keeps_a_rotation() {
        let (c, s) = (0.6, 0.8);
        let mut r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let r0 = r;
        polar_decomposition(&mut r, 100, 1e-9).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((r[i][j] - r0[i][j]).abs() < 1e-15);
            }
        }
    }

    /// A scaled rotation converges to the rotation.
    #[test]
    fn polar_decomposition_removes_a_scaling() {
        let mut r = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        polar_decomposition(&mut r, 100, 1e-9).unwrap();
        for (i, row) in r.iter().enumerate() {
            for (j, x) in row.iter().enumerate() {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((x - want).abs() < 1e-9);
            }
        }
        let mut never = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        assert!(polar_decomposition(&mut never, 1, 1e-9).is_err());
    }

    /// jac(ref, ijk) of a frame rotated about z is its transpose, and an
    /// element frame equal to the reference gives `Relem = jac(ref, ijk)
    /// jac(ref, ref)`, here the reference frame's transpose itself.
    #[test]
    fn jacobians_compose_to_the_frame_rotation() {
        let ijk = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let f = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let j = jac(&f, &ijk);
        assert_eq!(j, [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(jac(&f, &f), ijk);
        assert_eq!(matmul(&j, &jac(&f, &f)), j);
        assert_eq!(matmul(&j, &jac(&ijk, &f)), ijk);
        assert_eq!(cross([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), [0.0, 0.0, 1.0]);
    }
}
