//! `EMWaveSolver.F90` (fem/src/modules): electromagnetic waves in time,
//! `eps d2E/dt2 + sigma dE/dt + curl (1/mu) curl E = -dJ/dt`, on edge
//! elements (`Procedure = "EMWaveSolver" "EMWaveSolver"`), and its nodal
//! post-processor `EMWaveCalcFields`.
//!
//! [`init_section`] is `EMWaveSolver_Init0`: the `Element` `EdgeElementStyle`
//! picks, `Hcurl Basis`, `Use Global Mass Matrix` with `Constant Bulk
//! Matrix`, the variable `E` (not saved), `Time Derivative Order = 2`.
//! [`calc_init_section`] is `EMWaveCalcFields_Init0` + `_Init`: the
//! primary solver index, the `-nooutput hr_dummy` variable and the exported
//! nodal `Elfield[Elfield:3]`.
//!
//! The solver: `LocalMatrix` (`STIFF = 1/mu (curl, curl)`, `MASS = eps (.,.)`,
//! `DAMP = sigma (.,.)`, `FORCE = -(dJ/dt, .)`) on `GaussPoints(EdgeBasis,
//! PReferenceElement=Piola)` with the Piola basis, through
//! `Default2ndOrderTime` (with `Use Global Mass Matrix`: the global mass and
//! damping matrices and `Time2ndOrder_CRS` at `DefaultFinishAssembly`); on
//! the boundary edges `Electric Damping Coefficient` (`DAMP = B/mu (w, w)`)
//! and `Magnetic Boundary Load` with the trace of the edge basis
//! (`EdgeElementInfo` on the line), and the tangential `E {e}` Dirichlet
//! values (`VectorElementEdgeDOFs`). `DefaultSolve`.
//!
//! The constant bulk matrix is reassembled at each step: it is the same
//! matrix `RestoreBulkMatrix` gives back.
//!
//! In 3-D (bricks): the Piola basis (`-brick b:3 -quad_face b:2`, on
//! `GaussPointsPBrick(3,3,3)`) or the Whitney one (`n:0 e:1`, on
//! `GaussPointsBrick(8)`); `LocalMatrixBC` on the boundary quadrilateral's
//! mesh face (`ElementInfo(Face, ..., EdgeBasis)`, the face's edges and
//! face DOFs taken from the parent brick); `DefaultDirichletBCs` for
//! `E {e}`: `VectorElementEdgeDOFs` on the face's edges and, for the Piola
//! basis, `SolveLocalFaceDOFs` for its two face DOFs.
//!
//! `Eigen Analysis` (steady state): the mass goes to `Matrix % MassValues`
//! through `Default2ndOrderTime` (`Use Global Mass Matrix`), and
//! `DefaultSolve` runs the eigen system. `EMWaveCalcFields` then projects
//! each eigenvector's real and imaginary parts to `Elfield`'s
//! `EigenVectors` (its values stay as they are).
//!
//! Ported: 2D first-order Piola quadrilaterals; 3D first-order Piola and
//! Whitney bricks.
//! Refused: other element types, the second-order and second-kind bases,
//! `TEM Potential`, a steady-state run without `Eigen Analysis`, the
//! elemental (DG) fields and the time derivatives of the post-processor.

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::case::has_prefix;
use crate::topology::edge_map;

const CALLER: &str = "EMWaveSolver";

pub const PROC: (&str, &str) = ("EMWaveSolver", "EMWaveSolver");
pub const CALC: (&str, &str) = ("EMWaveSolver", "EMWaveCalcFields");

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROC.0, PROC.1, |_| Ok(Box::new(EmWave)));
    registry.register(CALC.0, CALC.1, |_| Ok(Box::new(EmWaveCalc)));
}

fn is_proc(p: &ParamMap, proc: (&str, &str)) -> bool {
    elmer_solver::solver::procedure_of(p).is_some_and(|(l, e)| {
        l.trim_start_matches("./").eq_ignore_ascii_case(proc.0) && e.eq_ignore_ascii_case(proc.1)
    })
}

pub fn is_section(p: &ParamMap) -> bool {
    is_proc(p, PROC)
}

pub fn is_calc_section(p: &ParamMap) -> bool {
    is_proc(p, CALC)
}

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

/// `EdgeElementStyle`: (Piola, second kind, degree).
fn style(p: &ParamMap) -> (bool, bool, u8) {
    let quadratic = p.logical("quadratic approximation") == Some(true);
    let second = p.logical("second kind basis") == Some(true);
    let piola = p.logical("use piola transform") == Some(true) || quadratic || second;
    (piola, second, if quadratic { 2 } else { 1 })
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `EMWaveSolver_Init0`.
pub fn init_section(p: &mut ParamMap) {
    if p.get("element").is_none() {
        let (piola, second, k) = style(p);
        let e = if k == 2 {
            "n:0 e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2"
        } else if second {
            "n:0 e:2"
        } else if piola {
            "n:0 e:1 -quad b:2 -brick b:3 -quad_face b:2"
        } else {
            "n:0 e:1"
        };
        p.insert("Element", Value::Str(e.into()));
    }
    add_new(p, "Hcurl Basis", Value::Logical(true));
    if p.logical("constant bulk matrix") == Some(true) || p.logical("eigen analysis") == Some(true) {
        add_new(p, "Use Global Mass Matrix", Value::Logical(true));
    }
    add_new(p, "Variable Output", Value::Logical(false));
    add_new(p, "Variable", Value::Str("E".into()));
    // AddEquationBasics: `Variable Output = False` keeps the field out of
    // the result files.
    if p.logical("variable output") == Some(false) {
        if let Some(v) = p.string("variable").filter(|v| !v.contains("-nooutput")).map(|v| format!("-nooutput {v}")) {
            p.insert("Variable", Value::Str(v));
        }
    }
    add_new(p, "Linear System Complex", Value::Logical(false));
    add_new(p, "Time derivative order", Value::Integer(vec![2]));
}

/// `EMWaveCalcFields_Init0` and `EMWaveCalcFields_Init` for solver
/// section `i` of `solvers`.
pub fn calc_init_section(solvers: &mut [ParamMap], i: usize) {
    let soln = solvers.iter().position(|s| {
        s.string("procedure").is_some_and(|p| p.contains("EMWaveSolver") && !p.contains("EMWaveCalcFields"))
    });
    let p = &mut solvers[i];
    if let Some(s) = soln {
        p.insert("Primary Solver Index", Value::Integer(vec![s as i32 + 1]));
    }
    p.insert("Variable", Value::Str("-nooutput hr_dummy".into()));
    p.insert("Linear System Refactorize", Value::Logical(false));
    add_new(p, "Skip Compute Nonlinear Change", Value::Logical(true));
    if p.logical("calculate nodal fields") == Some(false) {
        return;
    }
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    p.insert(&format!("Exported Variable {k}"), Value::Str("Elfield[Elfield:3]".into()));
}

/// `ListGetElementReal(h, Basis, Element)`: a constant as it is, else
/// `SUM(Basis * nodal values)`; `None` when the keyword is not given.
fn elem_real(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str, e: ElemId, basis: &[f64]) -> Result<Option<f64>, SolverError> {
    let Some(p) = p else { return Ok(None) };
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { data, .. }) if data.len() == 1 => Ok(Some(data[0])),
        Some(_) => {
            let v = ctx.real_at_nodes(p, key, e)?.unwrap_or_default();
            let mut s = 0.0;
            for (b, x) in basis.iter().zip(&v) {
                s += b * x;
            }
            Ok(Some(s))
        }
    }
}

/// `GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion)`:
/// `EdgeElementGaussPoints` of a first-order basis (Integration.F90:3358):
/// `GaussPointsQuad(9)` on the Piola quadrilateral, `GaussPointsPBrick(3,3,3)`
/// on the Piola brick and `GaussPointsBrick(8)` on the Whitney one.
fn bulk_rule(code: u16, piola: bool) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let fatal = |m: String| SolverError::fatal(CALLER, m);
    match (code, piola) {
        (404, true) => elmer_fe::quadrature::gauss_points(ElementType(404), Some(9)).map_err(|e| fatal(e.to_string())),
        (808, true) => p_brick_27(),
        (808, false) => elmer_fe::quadrature::gauss_points(ElementType(808), Some(8)).map_err(|e| fatal(e.to_string())),
        (c, _) => Err(unsupported(format!("element type {c}"))),
    }
}

/// `GaussPointsPBrick(3,3,3)`: `u` outermost, `w` innermost.
fn p_brick_27() -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let g = elmer_fe::quadrature::gauss_points(ElementType(202), Some(3)).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let mut r = elmer_fe::quadrature::GaussRule { u: Vec::new(), v: Vec::new(), w: Vec::new(), s: Vec::new() };
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                r.u.push(g.u[i]);
                r.v.push(g.u[j]);
                r.w.push(g.u[k]);
                r.s.push(g.s[i] * g.s[j] * g.s[k]);
            }
        }
    }
    Ok(r)
}

/// `ElementInfo(Element, Nodes, u, v, w, detJ, Basis, dBasisdx, EdgeBasis =
/// WBasis, RotBasis = RotWBasis, USolver)` at one point: `EdgeElementInfo`
/// with the Piola transform, else the nodal basis and `GetEdgeBasis`.
struct Ip {
    det: f64,
    basis: Vec<f64>,
    w: Vec<[f64; 3]>,
    curl: Vec<[f64; 3]>,
}

fn edge_point(etype: ElementType, xyz: &[[f64; 3]], gindex: &[i64], uvw: [f64; 3], piola: bool, degree: u8, cdim: usize) -> Result<Ip, SolverError> {
    if piola {
        let (ev, basis, _) = crate::piola::edge_info_cdim(etype, xyz, gindex, uvw, degree, cdim)?;
        Ok(Ip { det: ev.det, basis, w: ev.edge, curl: ev.curl })
    } else {
        let mut st = elmer_fe::MetricStatus::default();
        let pe = crate::local::eval_point(etype.0, xyz, gindex, uvw, &mut st)?;
        Ok(Ip { det: pe.det_j, basis: pe.basis, w: pe.w, curl: pe.curl })
    }
}

fn consts(ctx: &SolverCtx<'_>) -> Result<(f64, f64), SolverError> {
    let c = ctx.constants();
    let eps0 = c
        .real("permittivity of vacuum")
        .ok_or_else(|| SolverError::fatal("EMWaveSolver_Init0", "> Permittivity of Vacuum < is required"))?;
    let mu0 = c
        .real("permeability of vacuum")
        .ok_or_else(|| SolverError::fatal("EMWaveSolver_Init0", "> Permeability of Vacuum < is required"))?;
    Ok((eps0, mu0))
}

struct EmWave;

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(bool, u8), SolverError> {
    elmer_solver::edge_style::check_edge_style(sp, false, CALLER)?;
    let (piola, second, k) = style(sp);
    if ctx.mesh.dim() == 2 && !piola {
        return Err(SolverError::fatal(CALLER, "A 2D model needs Use Piola Transform = True"));
    }
    if second || k != 1 {
        return Err(unsupported("the second-order and second-kind bases"));
    }
    for bc in &ctx.sim.model.boundary_conditions {
        if has_prefix(bc, "tem potential") {
            return Err(unsupported("'TEM Potential'"));
        }
    }
    Ok((piola, k))
}

/// The parent's local edge of a boundary line and the slot of its DOF.
fn boundary_edge(ctx: &SolverCtx<'_>, b: ElemId, slots: &mut Vec<u32>) -> Result<Option<(ElemId, usize, u32)>, SolverError> {
    let el = ctx.mesh.element(b);
    let nb = ctx.mesh.n_bulk();
    let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb) else {
        return Ok(None);
    };
    let pel = ctx.mesh.element(parent);
    let emap = edge_map(pel.etype.0 / 100);
    let Some(l) = emap
        .iter()
        .position(|&[i, j]| el.nodes[..2].contains(&pel.nodes[i]) && el.nodes[..2].contains(&pel.nodes[j]))
    else {
        return Ok(None);
    };
    ctx.element_slots(parent, slots);
    Ok(Some((parent, l, slots[l])))
}

/// `VectorElementEdgeDOFs` of a first-order basis on 2D boundary edges:
/// `Integral(1) = int (L + VL.e)` along the parent's edge `(j, k)`,
/// negated when `k < j` globally.
fn edge_dirichlet(ctx: &SolverCtx<'_>, var: &str) -> Result<Vec<(u32, f64)>, SolverError> {
    let prefix = format!("{var} {{e}}");
    let rule = elmer_fe::quadrature::gauss_points(ElementType(202), None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut slots = Vec::new();
    let mut fixed = Vec::new();
    let mut ev = BasisEval::default();
    for &b in &boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        if !has_prefix(bc, &prefix) || crate::piola::edge_bc_skipped(ctx, bc, b)? {
            continue;
        }
        let el = ctx.mesh.element(b);
        if el.etype.0 != 202 {
            return Err(unsupported(format!("'{prefix}' on element type {}", el.etype.0)));
        }
        let Some((parent, l, slot)) = boundary_edge(ctx, b, &mut slots)? else { continue };
        let pel = ctx.mesh.element(parent);
        let [j, k] = edge_map(pel.etype.0 / 100)[l];
        let (nj, nk) = (pel.nodes[j], pel.nodes[k]);
        let order: [usize; 2] = if el.nodes[0] == nj { [0, 1] } else { [1, 0] };
        let at = |key: &str| -> Result<[f64; 2], SolverError> {
            Ok(match ctx.real_at_nodes(bc, key, b)? {
                Some(v) => [v[order[0]], v[order[1]]],
                None => [0.0; 2],
            })
        };
        let load = at(&prefix)?;
        let vload = [at(&format!("{prefix} 1"))?, at(&format!("{prefix} 2"))?, at(&format!("{prefix} 3"))?];
        let (pj, pk) = (ctx.mesh.coord(nj), ctx.mesh.coord(nk));
        let d = [pk[0] - pj[0], pk[1] - pj[1], pk[2] - pj[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let dir = d.map(|x| x / len);
        let xyz = [pj, pk];
        let mut integral = 0.0f64;
        for t in 0..rule.len() {
            elmer_fe::LagrangeBasis::new(3)
                .eval(ElementType(202), &xyz, [rule.u[t], 0.0, 0.0], &mut ev)
                .map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let s = rule.s[t] * ev.det_j;
            let (b0, b1) = (ev.basis[0], ev.basis[1]);
            let lv = load[0] * b0 + load[1] * b1;
            let vl: [f64; 3] = std::array::from_fn(|c| vload[c][0] * b0 + vload[c][1] * b1);
            let ve = (vl[0] * dir[0] + vl[1] * dir[1]) + vl[2] * dir[2];
            integral += s * (lv + ve);
        }
        if nk < nj {
            integral = -integral;
        }
        if slot != NO_DOF {
            fixed.push((slot, integral));
        }
    }
    Ok(fixed)
}

/// A boundary quadrilateral's mesh face (`GetBoundaryFaceIndex`) as the 3D
/// kernels see it: its parent brick, the face nodes (the boundary
/// element's order), the parent's slot of each face edge (in the
/// quadrilateral's edge order), its node pairs, and the slots of the two
/// face DOFs in the parent (Piola basis) where the parent has them.
struct BoundaryFace {
    parent: ElemId,
    nodes: [u32; 4],
    edge_slots: [u32; 4],
    edge_nodes: [[u32; 2]; 4],
    face_slots: Option<[u32; 2]>,
}

/// The parent of boundary element `b` (`Element % BoundaryInfo % Left`, else
/// `Right`), when it is an active bulk element of the solver.
fn active_parent(ctx: &SolverCtx<'_>, b: ElemId) -> Option<ElemId> {
    let nb = ctx.mesh.n_bulk();
    let el = ctx.mesh.element(b);
    let p = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb)?;
    ctx.active_elements().any(|e| e == p).then_some(p)
}

fn boundary_face(ctx: &SolverCtx<'_>, b: ElemId, piola: bool, slots: &mut Vec<u32>) -> Result<Option<BoundaryFace>, SolverError> {
    let el = ctx.mesh.element(b);
    if el.etype.0 != 404 {
        return Err(unsupported(format!("3D boundary elements of type {}", el.etype.0)));
    }
    let Some(parent) = active_parent(ctx, b) else { return Ok(None) };
    let pel = ctx.mesh.element(parent);
    if pel.etype.0 != 808 {
        return Err(unsupported(format!("a boundary face of an element of type {}", pel.etype.0)));
    }
    let nodes: [u32; 4] = [el.nodes[0], el.nodes[1], el.nodes[2], el.nodes[3]];
    let pnodes = pel.nodes;
    let Some(q) = elmer_fe_hp::face::BRICK_FACE_MAP.iter().position(|f| f.iter().all(|&k| nodes.contains(&pnodes[k - 1]))) else {
        return Ok(None);
    };
    ctx.element_slots(parent, slots);
    let pmap = edge_map(8);
    let qmap = edge_map(4);
    let mut edge_slots = [NO_DOF; 4];
    let mut edge_nodes = [[0u32; 2]; 4];
    for (l, &[i, j]) in qmap.iter().enumerate() {
        let (a, c) = (nodes[i], nodes[j]);
        let Some(pl) = pmap.iter().position(|&[pi, pj]| (pnodes[pi] == a && pnodes[pj] == c) || (pnodes[pi] == c && pnodes[pj] == a)) else {
            return Err(SolverError::fatal(CALLER, "a face edge missing from its parent"));
        };
        edge_slots[l] = slots[pl];
        edge_nodes[l] = [pnodes[pmap[pl][0]], pnodes[pmap[pl][1]]];
    }
    // GetElementDOFs of the parent: 12 edge, 6 x 2 face, then 3 bubble DOFs.
    let face_slots = if piola {
        if slots.len() != 27 {
            return Err(SolverError::fatal(CALLER, format!("{} DOFs on a Piola brick", slots.len())));
        }
        Some([slots[12 + 2 * q], slots[12 + 2 * q + 1]])
    } else {
        None
    };
    Ok(Some(BoundaryFace { parent, nodes, edge_slots, edge_nodes, face_slots }))
}

/// A constant keyword of `p`; a varying one is refused (the 3D boundary
/// kernel evaluates the parent's material with the face's basis).
fn const_or_refuse(p: Option<&ParamMap>, key: &str) -> Result<Option<f64>, SolverError> {
    let Some(p) = p else { return Ok(None) };
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { data, .. }) if data.len() == 1 => Ok(Some(data[0])),
        Some(_) => Err(unsupported(format!("a varying '{key}' on the boundary"))),
    }
}

const BC_KEYS: [&str; 4] = ["magnetic boundary load 1", "magnetic boundary load 2", "magnetic boundary load 3", "electric damping coefficient"];

/// `DoBoundaryAssembly` in 3D: `LocalMatrixBC` on the mesh face of each
/// boundary quadrilateral (`ElementInfo(Face, ..., EdgeBasis, USolver)`,
/// the face's own Piola / Whitney basis), then `Default2ndOrderTimeR` and
/// `DefaultUpdateEquationsR` at the face's DOFs. A face whose condition gives
/// none of `Magnetic Boundary Load i` and `Electric Damping Coefficient`
/// adds zeros and is passed over.
fn boundary_3d(ctx: &mut SolverCtx<'_>, piola: bool, degree: u8, mu0: f64) -> Result<(), SolverError> {
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut slots = Vec::new();
    for &b in &boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        let fam = ctx.mesh.element(b).etype.0 / 100;
        if fam == 1 {
            continue;
        }
        if !BC_KEYS.iter().any(|k| bc.get(k).is_some()) {
            continue;
        }
        if fam != 4 {
            return Err(unsupported(format!("boundary terms on element type {}", ctx.mesh.element(b).etype.0)));
        }
        let Some(face) = boundary_face(ctx, b, piola, &mut slots)? else { continue };
        let bc = bc.clone();
        let xyz: Vec<[f64; 3]> = face.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let gindex: Vec<i64> = face.nodes.iter().map(|&k| k as i64 + 1).collect();
        let pmat = ctx.body_params(face.parent).and_then(|bp| bp.material);
        let mu = mu0 * const_or_refuse(pmat, "relative permeability")?.unwrap_or(0.0);
        let muinv = 1.0 / mu;
        let mut idx: Vec<u32> = face.edge_slots.to_vec();
        if let Some(f) = face.face_slots {
            idx.extend(f);
        }
        let nd = idx.len();
        let rule = elmer_fe::quadrature::gauss_points(ElementType(404), Some(if piola { 9 } else { 4 }))
            .map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
        let mut damp = vec![0.0; nd * nd];
        let mut force = vec![0.0; nd];
        let mut any_damp = false;
        for t in 0..rule.len() {
            let ip = edge_point(ElementType(404), &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], piola, degree, 3)?;
            if ip.w.len() != nd {
                return Err(SolverError::fatal(CALLER, format!("{} face basis functions for {nd} DOFs", ip.w.len())));
            }
            let weight = ip.det * rule.s[t];
            let l: [f64; 3] = [
                elem_real(ctx, Some(&bc), "magnetic boundary load 1", b, &ip.basis)?.unwrap_or(0.0),
                elem_real(ctx, Some(&bc), "magnetic boundary load 2", b, &ip.basis)?.unwrap_or(0.0),
                elem_real(ctx, Some(&bc), "magnetic boundary load 3", b, &ip.basis)?.unwrap_or(0.0),
            ];
            let dot3 = |a: &[f64; 3], c: &[f64; 3]| (a[0] * c[0] + a[1] * c[1]) + a[2] * c[2];
            for i in 0..nd {
                force[i] -= muinv * dot3(&l, &ip.w[i]) * weight;
            }
            if let Some(bv) = elem_real(ctx, Some(&bc), "electric damping coefficient", b, &ip.basis)? {
                any_damp = true;
                for i in 0..nd {
                    for j in 0..nd {
                        damp[i * nd + j] += muinv * bv * dot3(&ip.w[i], &ip.w[j]) * weight;
                    }
                }
            }
        }
        if idx.contains(&NO_DOF) {
            return Err(SolverError::fatal(CALLER, "a boundary face without its DOFs"));
        }
        // Default2ndOrderTimeR: with `Use Global Mass Matrix` the (zero)
        // mass and the damping go to the global matrices.
        if ctx.params().logical("use global mass matrix") != Some(true) {
            return Err(unsupported("3D boundary terms without 'Use Global Mass Matrix'"));
        }
        if any_damp {
            ctx.update_damp_at(&damp, &idx, b)?;
        }
        let ls = LocalSystem { n: nd, stiff: vec![0.0; nd * nd], mass: None, damp: None, force };
        ctx.update_equations_at(&ls, &idx, b)?;
    }
    Ok(())
}

/// `SolveLocalFaceDOFs` (DefUtils.F90:7395) of the first-order Piola basis
/// on a quadrilateral face: the two face DOFs as the L2 best approximation
/// of `g x n` given the edge DOFs `edofs`: `EdgeElementInfo(...,
/// TangentialTrMapping=.TRUE.)` on `GaussPoints(Face, PReferenceElement,
/// EdgeBasisDegree=1)` (`GaussPointsQuad(9)`), `NormalVector(Face, Nodes,
/// u, v, .FALSE.)`, `LUSolve`.
fn solve_local_face_dofs(ctx: &SolverCtx<'_>, bc: &ParamMap, prefix: &str, face: &BoundaryFace, edofs: &[f64; 4]) -> Result<[f64; 2], SolverError> {
    let fatal = |m: String| SolverError::fatal("SolveLocalFaceDOFs", m);
    let xyz: Vec<[f64; 3]> = face.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let gindex: Vec<i64> = face.nodes.iter().map(|&k| k as i64 + 1).collect();
    let mut vload = [[0.0f64; 4]; 3];
    for (c, v) in vload.iter_mut().enumerate() {
        if let Some(x) = ctx.real_at_node_list(bc, &format!("{prefix} {}", c + 1), &face.nodes)? {
            v.copy_from_slice(&x[..4]);
        }
    }
    let rule = elmer_fe::quadrature::gauss_points(ElementType(404), Some(9)).map_err(|m| fatal(m.to_string()))?;
    let mut mass = [[0.0f64; 2]; 2];
    let mut force = [0.0f64; 2];
    for p in 0..rule.len() {
        let (ev, basis, a) = elmer_fe_hp::edge::edge_element_info_trace(ElementType(404), &xyz, &gindex, [rule.u[p], rule.v[p], rule.w[p]], 1).map_err(fatal)?;
        if ev.dofs != 6 {
            return Err(fatal(format!("{} face basis functions", ev.dofs)));
        }
        // NormalVector: a1 x a2 / |a1 x a2|.
        let [du, dv] = a;
        let auu = du[0] * du[0] + du[1] * du[1] + du[2] * du[2];
        let auv = du[0] * dv[0] + du[1] * dv[1] + du[2] * dv[2];
        let avv = dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2];
        let det_a = 1.0 / (auu * avv - auv * auv).sqrt();
        let normal = [
            (du[1] * dv[2] - dv[1] * du[2]) * det_a,
            (dv[0] * du[2] - du[0] * dv[2]) * det_a,
            (du[0] * dv[1] - dv[0] * du[1]) * det_a,
        ];
        let vl: [f64; 3] = std::array::from_fn(|c| {
            let mut acc = 0.0;
            for (x, bq) in vload[c].iter().zip(&basis) {
                acc += x * bq;
            }
            acc
        });
        let cross = [vl[1] * normal[2] - vl[2] * normal[1], vl[2] * normal[0] - vl[0] * normal[2], vl[0] * normal[1] - vl[1] * normal[0]];
        let s = rule.s[p] * ev.det;
        let dot3 = |x: &[f64; 3], y: &[f64; 3]| (x[0] * y[0] + x[1] * y[1]) + x[2] * y[2];
        for i in 0..2 {
            for j in 0..2 {
                mass[i][j] += dot3(&ev.edge[4 + i], &ev.edge[4 + j]) * s;
            }
            force[i] += dot3(&cross, &ev.edge[4 + i]) * s;
            for (j, &d) in edofs.iter().enumerate() {
                force[i] -= d * dot3(&ev.edge[j], &ev.edge[4 + i]) * s;
            }
        }
    }
    // LUSolve of the 2 x 2 system (partial pivoting).
    let (r0, r1) = if mass[1][0].abs() > mass[0][0].abs() { (1, 0) } else { (0, 1) };
    let piv = mass[r0][0];
    if piv == 0.0 {
        return Err(fatal("singular face mass matrix".into()));
    }
    let m = mass[r1][0] / piv;
    let u11 = mass[r1][1] - m * mass[r0][1];
    let y1 = force[r1] - m * force[r0];
    let x1 = y1 / u11;
    let x0 = (force[r0] - mass[r0][1] * x1) / piv;
    Ok([x0, x1])
}

/// `DefaultDirichletBCs` for `<var> {e}` in 3D (DefUtils.F90:6786-6905): on
/// each boundary quadrilateral, the face's edges get `VectorElementEdgeDOFs`
/// and, for the Piola basis, its two face DOFs `SolveLocalFaceDOFs`, in
/// boundary element order (a later face's value wins).
fn edge_dirichlet_3d(ctx: &SolverCtx<'_>, var: &str, piola: bool) -> Result<Vec<(u32, f64)>, SolverError> {
    let prefix = format!("{var} {{e}}");
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut slots = Vec::new();
    let mut fixed = Vec::new();
    for &b in &boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        if !has_prefix(bc, &prefix) {
            continue;
        }
        if bc.get(&format!("{var} condition")).is_some() {
            return Err(unsupported(format!("'{var} Condition' with '{prefix}'")));
        }
        let fam = ctx.mesh.element(b).etype.0 / 100;
        if fam != 4 {
            return Err(unsupported(format!("'{prefix}' on element type {}", ctx.mesh.element(b).etype.0)));
        }
        let Some(face) = boundary_face(ctx, b, piola, &mut slots)? else {
            return Err(unsupported(format!("'{prefix}' on a boundary without an active parent")));
        };
        let mut work = [0.0f64; 4];
        for l in 0..4 {
            let [a, c] = face.edge_nodes[l];
            let nodes = crate::piola::edge_nodes(ctx, face.parent, a, c);
            work[l] = crate::piola::edge_dof_value(ctx, bc, &prefix, a, c, nodes)?;
            fixed.push((face.edge_slots[l], work[l]));
        }
        if let Some(fs) = face.face_slots {
            let v = solve_local_face_dofs(ctx, bc, &prefix, &face, &work)?;
            fixed.push((fs[0], v[0]));
            fixed.push((fs[1], v[1]));
        }
    }
    Ok(fixed.into_iter().filter(|&(s, _)| s != NO_DOF).collect())
}

impl Solver for EmWave {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        if ctx.solver_dofs().is_none() {
            return Err(SolverError::fatal(CALLER, "the edge element DOFs (no DofsBackend)"));
        }
        let sp = ctx.params().clone();
        let eigen = sp.logical("eigen analysis") == Some(true);
        if !transient && !eigen {
            return Err(unsupported("a steady-state run without 'Eigen Analysis'"));
        }
        if transient && eigen {
            return Err(unsupported("'Eigen Analysis' in a transient run"));
        }
        let (piola, degree) = check(ctx, &sp)?;
        let cdim = ctx.mesh.dim();
        if ctx.primary().map(|v| v.dofs) != Some(1) {
            return Err(SolverError::fatal(CALLER, "Invalid variable size"));
        }
        let (eps0, mu0) = consts(ctx)?;
        let var = ctx.variable_name().unwrap_or("e").to_ascii_lowercase();
        let max_iter = sp.integer("nonlinear system max iterations").unwrap_or(1).max(1);
        // EMWaveSolver.F90:200.
        ctx.default_start()?;
        for _ in 0..max_iter {
            // DoBulkAssembly.
            ctx.default_initialize()?;
            let nbulk = ctx.mesh.n_bulk();
            let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
            let mut slots = Vec::new();
            for &e in &active {
                ctx.element_slots(e, &mut slots);
                if slots.contains(&NO_DOF) {
                    return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
                }
                let nd = slots.len();
                let el = ctx.mesh.element(e);
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
                let etype = el.etype;
                let bp = ctx.body_params(e);
                let (material, body_force) = (bp.as_ref().and_then(|b| b.material), bp.as_ref().and_then(|b| b.body_force));
                let rule = bulk_rule(etype.0, piola)?;
                let mut ls = LocalSystem {
                    n: nd,
                    stiff: vec![0.0; nd * nd],
                    mass: Some(vec![0.0; nd * nd]),
                    damp: Some(vec![0.0; nd * nd]),
                    force: vec![0.0; nd],
                };
                for t in 0..rule.len() {
                    let ip = edge_point(etype, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], piola, degree, cdim)?;
                    if ip.w.len() != nd {
                        return Err(SolverError::fatal(CALLER, format!("{} edge basis functions for {nd} DOFs", ip.w.len())));
                    }
                    let basis = &ip.basis;
                    let weight = ip.det * rule.s[t];
                    let eps = eps0 * elem_real(ctx, material, "relative permittivity", e, basis)?.unwrap_or(0.0);
                    let mu = mu0 * elem_real(ctx, material, "relative permeability", e, basis)?.unwrap_or(0.0);
                    let muinv = 1.0 / mu;
                    let cond = elem_real(ctx, material, "electric conductivity", e, basis)?.unwrap_or(0.0);
                    let l: [f64; 3] = [
                        elem_real(ctx, body_force, "current density rate 1", e, basis)?.unwrap_or(0.0),
                        elem_real(ctx, body_force, "current density rate 2", e, basis)?.unwrap_or(0.0),
                        elem_real(ctx, body_force, "current density rate 3", e, basis)?.unwrap_or(0.0),
                    ];
                    let (w, r) = (&ip.w, &ip.curl);
                    let dot3 = |a: &[f64; 3], b: &[f64; 3]| (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2];
                    let (mass, damp) = (ls.mass.as_mut().unwrap(), ls.damp.as_mut().unwrap());
                    for i in 0..nd {
                        ls.force[i] -= dot3(&l, &w[i]) * weight;
                        for j in 0..nd {
                            ls.stiff[i * nd + j] += muinv * dot3(&r[i], &r[j]) * weight;
                            mass[i * nd + j] += eps * dot3(&w[j], &w[i]) * weight;
                            damp[i * nd + j] += cond * dot3(&w[j], &w[i]) * weight;
                        }
                    }
                }
                ctx.default_second_order_time(&mut ls, e, dt)?;
                ctx.default_update(&ls, e)?;
            }
            ctx.default_finish_bulk_assembly()?;

            // DoBoundaryAssembly: the boundary edges in 2D, faces in 3D.
            if cdim == 3 {
                boundary_3d(ctx, piola, degree, mu0)?;
                ctx.default_finish_boundary_assembly()?;
                let fixed = edge_dirichlet_3d(ctx, &var, piola)?;
                ctx.default_dirichlet_after(&fixed)?;
                ctx.default_solve()?;
                if ctx.convergence().is_some_and(|c| c.nonlin_converged == 1) {
                    break;
                }
                continue;
            }
            let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
            let mut bslots = Vec::new();
            for &b in &boundary {
                let Some(bc) = ctx.bc_params(b) else { continue };
                let el = ctx.mesh.element(b);
                if el.etype.0 / 100 == 1 {
                    continue;
                }
                if el.etype.0 != 202 {
                    return Err(unsupported(format!("boundary elements of type {}", el.etype.0)));
                }
                let Some((parent, l, slot)) = boundary_edge(ctx, b, &mut slots)? else { continue };
                ctx.element_slots(b, &mut bslots);
                if bslots.as_slice() != [slot] {
                    return Err(SolverError::fatal(CALLER, "a boundary edge without its edge DOF"));
                }
                let pel = ctx.mesh.element(parent);
                let [j, k] = edge_map(pel.etype.0 / 100)[l];
                let (nj, nk) = (pel.nodes[j], pel.nodes[k]);
                // `Mesh % Edges(k)`: its only element's node order.
                let xs = [ctx.mesh.coord(nj), ctx.mesh.coord(nk)];
                let reverse = nk < nj;
                let pmat = ctx.body_params(parent).and_then(|bp| bp.material);
                let rule = elmer_fe::quadrature::gauss_points(ElementType(202), Some(2)).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
                let mut damp = 0.0f64;
                let mut force = 0.0f64;
                let mut any_damp = false;
                for t in 0..rule.len() {
                    let u = rule.u[t];
                    // LineNodalPBasis and its derivative.
                    let basis = [0.5 * (1.0 - u), 0.5 * (1.0 + u)];
                    let dl = [-0.5, 0.5];
                    // ElementMetric of the line in 2D.
                    let dx: [f64; 3] = std::array::from_fn(|c| xs[0][c] * dl[0] + xs[1][c] * dl[1]);
                    let g = dx[0] * dx[0] + dx[1] * dx[1];
                    let metric = 1.0 / g;
                    let det_j = g.sqrt();
                    let eb = if reverse { -0.5 } else { 0.5 };
                    let w: [f64; 3] = std::array::from_fn(|c| if c < 2 { (dx[c] * metric) * eb } else { 0.0 });
                    let weight = det_j * rule.s[t];
                    let mu = mu0 * elem_real(ctx, pmat, "relative permeability", parent, &basis)?.unwrap_or(0.0);
                    let muinv = 1.0 / mu;
                    let lb: [f64; 3] = [
                        elem_real(ctx, Some(bc), "magnetic boundary load 1", b, &basis)?.unwrap_or(0.0),
                        elem_real(ctx, Some(bc), "magnetic boundary load 2", b, &basis)?.unwrap_or(0.0),
                        elem_real(ctx, Some(bc), "magnetic boundary load 3", b, &basis)?.unwrap_or(0.0),
                    ];
                    let lw = (lb[0] * w[0] + lb[1] * w[1]) + lb[2] * w[2];
                    force -= muinv * lw * weight;
                    if let Some(bv) = elem_real(ctx, Some(bc), "electric damping coefficient", b, &basis)? {
                        any_damp = true;
                        let ww = (w[0] * w[0] + w[1] * w[1]) + w[2] * w[2];
                        damp += muinv * bv * ww * weight;
                    }
                }
                let mut ls = LocalSystem { n: 1, stiff: vec![0.0], mass: Some(vec![0.0]), damp: Some(vec![if any_damp { damp } else { 0.0 }]), force: vec![force] };
                ctx.default_second_order_time(&mut ls, b, dt)?;
                ctx.default_update(&ls, b)?;
            }
            ctx.default_finish_boundary_assembly()?;
            let fixed = edge_dirichlet(ctx, &var)?;
            ctx.default_dirichlet_after(&fixed)?;
            ctx.default_solve()?;
            if ctx.convergence().is_some_and(|c| c.nonlin_converged == 1) {
                break;
            }
        }
        // EMWaveSolver.F90:215.
        ctx.default_finish()
    }
}

struct EmWaveCalc;

impl Solver for EmWaveCalc {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const CALC_CALLER: &str = "EMWaveCalcFields";
        let sp = ctx.params().clone();
        let soln = sp
            .integer("primary solver index")
            .ok_or_else(|| SolverError::fatal(CALC_CALLER, "We should know > Primary Solver Index <"))? as usize;
        let psp = ctx.sim.model.solvers.get(soln - 1).cloned().ok_or_else(|| SolverError::fatal(CALC_CALLER, "no primary solver"))?;
        let (piola, second, degree) = style(&psp);
        let cdim = ctx.mesh.dim();
        if second || degree != 1 || (cdim == 2 && !piola) {
            return Err(SolverError::Unsupported(format!("{CALC_CALLER}: other than the first-order basis")));
        }
        let eigen = psp.logical("eigen analysis") == Some(true);
        let mut refused = vec!["average within materials"];
        // Without an eigen analysis the time derivatives come as `dEdt` and
        // `ddEddt` (refused); with one the keyword is not read.
        if !eigen {
            refused.push("calculate electric field derivatives");
        }
        for k in refused {
            if sp.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("{CALC_CALLER}: '{k}'")));
            }
        }
        let pix = ctx
            .sim
            .slots
            .iter()
            .position(|s| s.id == soln)
            .ok_or_else(|| SolverError::fatal(CALC_CALLER, "primary solver slot not found"))?;
        let pvar = ctx.sim.slots[pix].variable.ok_or_else(|| SolverError::fatal(CALC_CALLER, "no potential variable"))?;
        if ctx.sim.vars.by_id(pvar).dofs != 1 {
            return Err(SolverError::fatal(CALC_CALLER, "Primary variable should have 1 dofs"));
        }
        let Some(ef_id) = ctx.sim.vars.id("elfield") else { return Ok(()) };
        if ctx.sim.vars.id("elfield e").is_some() {
            return Err(SolverError::Unsupported(format!("{CALC_CALLER}: the elemental fields")));
        }
        // NOFeigen and the `EigenVectors` of Elfield (allocated once, the
        // eigenvalues copied).
        let nof_eigen = if eigen {
            let pv = ctx.sim.vars.by_id(pvar);
            let (vals, n) = (pv.eigen_values.clone(), pv.eigen_vectors.len());
            let ef = ctx.sim.vars.by_id_mut(ef_id);
            if ef.eigen_vectors.is_empty() {
                let len = ef.values.len();
                ef.eigen_vectors = vec![vec![num_complex::Complex64::new(0.0, 0.0); len]; n];
                ef.eigen_values = vals;
            }
            n
        } else {
            1
        };
        // FORCE columns: the real part (or the field), then the imaginary.
        let cdofs = if eigen { 2 } else { 1 };
        ctx.default_initialize()?;
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let mut pslots = Vec::new();
        let mut slots = Vec::new();
        for i_eigen in 0..nof_eigen {
            let mut gforce = vec![vec![0.0; n_rows]; 3 * cdofs];
            for &e in &active {
                let el = ctx.mesh.element(e);
                let etype = el.etype;
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let gindex: Vec<i64> = el.nodes.iter().map(|&k| k as i64 + 1).collect();
                {
                    let d = ctx.sim.slot_dofs(pix).ok_or_else(|| SolverError::fatal(CALC_CALLER, "the potential has no DOF layout"))?;
                    d.element_slots(e, &mut pslots);
                }
                let pv = ctx.sim.vars.by_id(pvar);
                let at = |s: u32, im: bool| -> f64 {
                    if s == NO_DOF {
                        0.0
                    } else if eigen {
                        let z = pv.eigen_vectors[i_eigen][s as usize];
                        if im {
                            z.im
                        } else {
                            z.re
                        }
                    } else {
                        pv.values[s as usize]
                    }
                };
                let sol: Vec<f64> = pslots.iter().map(|&s| at(s, false)).collect();
                let dsol: Vec<f64> = if eigen { pslots.iter().map(|&s| at(s, true)).collect() } else { Vec::new() };
                ctx.element_slots(e, &mut slots);
                let n = slots.len();
                let rule = bulk_rule(etype.0, piola)?;
                let mut mass = vec![0.0; n * n];
                let mut force = vec![vec![0.0f64; 3 * cdofs]; n];
                for t in 0..rule.len() {
                    let ip = edge_point(etype, &xyz, &gindex, [rule.u[t], rule.v[t], rule.w[t]], piola, degree, cdim)?;
                    let nd = ip.w.len().min(sol.len());
                    // EF_ip = MATMUL(sol(1:nd), WBasis(1:nd,:)).
                    let field = |x: &[f64]| -> [f64; 3] {
                        let mut f = [0.0f64; 3];
                        for (c, fc) in f.iter_mut().enumerate() {
                            let mut acc = 0.0;
                            for i in 0..nd {
                                acc += x[i] * ip.w[i][c];
                            }
                            *fc = acc;
                        }
                        f
                    };
                    let mut ef = vec![field(&sol)];
                    if eigen {
                        ef.push(field(&dsol));
                    }
                    let s = rule.s[t] * ip.det;
                    for p in 0..n {
                        if i_eigen == 0 {
                            for q in 0..n {
                                mass[p * n + q] += s * ip.basis[p] * ip.basis[q];
                            }
                        }
                        for (k, f) in ef.iter().enumerate() {
                            for c in 0..3 {
                                force[p][3 * k + c] += s * f[c] * ip.basis[p];
                            }
                        }
                    }
                }
                // DefaultUpdateEquations(MASS, FORCE(:,1)) on the first
                // pass; the constant bulk matrix after it.
                if i_eigen == 0 {
                    let ls = LocalSystem { n, stiff: mass, mass: None, damp: None, force: force.iter().map(|f| f[0]).collect() };
                    ctx.default_update(&ls, e)?;
                }
                for (c, g) in gforce.iter_mut().enumerate() {
                    for (p, &s) in slots.iter().enumerate() {
                        if s != NO_DOF {
                            g[s as usize] += force[p][c];
                        }
                    }
                }
            }
            if i_eigen == 0 {
                ctx.default_finish_bulk_assembly()?;
                ctx.default_finish_boundary_assembly()?;
            }
            // GlobalSol.
            for (i, g) in gforce.into_iter().enumerate() {
                if let Some(sys) = ctx.system_mut() {
                    sys.rhs = g;
                }
                if let Some(v) = ctx.primary_mut() {
                    v.values.fill(0.0);
                }
                ctx.default_solve()?;
                let x = ctx.primary().map(|v| v.values.to_vec()).unwrap_or_default();
                let ef = ctx.sim.vars.by_id_mut(ef_id);
                let c = i % 3;
                if eigen {
                    let ev = &mut ef.eigen_vectors[i_eigen];
                    for (k, xk) in x.iter().enumerate() {
                        if let Some(z) = ev.get_mut(3 * k + c) {
                            if i < 3 {
                                *z = num_complex::Complex64::new(*xk, 0.0);
                            } else {
                                z.im = *xk;
                            }
                        }
                    }
                } else {
                    for (k, xk) in x.iter().enumerate() {
                        if 3 * k + c < ef.values.len() {
                            ef.values[3 * k + c] = *xk;
                        }
                    }
                    ef.values_changed = true;
                }
            }
        }
        Ok(())
    }
}
