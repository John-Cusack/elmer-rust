//! `VectorHelmholtzSolver` and `VectorHelmholtzCalcFields`
//! (`fem/src/modules/VectorHelmholtz.F90`): the time-harmonic electric
//! field `E` (`E[E re:1 E im:1]`, `Linear System Complex`) of
//!
//! ```text
//!   curl(mu^-1 curl E) - i omega sigma E - omega^2 eps E = i omega J
//! ```
//!
//! on the first-order Piola-transformed edge basis of tetrahedra
//! (`Element = "n:0 e:1 ..."` of `_Init0`) and on the first- and
//! second-order (`Quadratic Approximation`) bases of prisms, the latter also
//! with `Gradient Basis Functions`, with the Robin, magnetic
//! boundary load, surface current and absorbing conditions of
//! `LocalMatrixBC`, and the damped preconditioning matrix (`Linear System
//! Preconditioning Damp Coefficient`, `Mass-proportional Damping`, or
//! `Curl-Curl Preconditioning`) that `DefaultUpdatePrec` assembles for the
//! ILU of `A % PrecValues`.
//!
//! `LocalMatrixBC` assembles on `Mesh % Faces(k)`: for a tetrahedron the
//! boundary triangle in the node order of its parent's face map
//! (`FindMeshFaces3D`), whose edge DOFs are the parent's; for a prism the
//! mesh face (`Find_Face`) with its edges' DOFs and its own face DOFs
//! (`-tri_face b:2 -quad_face b:4` of the second-order basis).
//!
//! CalcFields projects `B`, `H`, `E`, the Poynting vector, its divergence
//! and the Joule heating onto the nodal basis (one solve per component,
//! `GlobalSol`) and onto each element (`LocalSol`), and sums the `Energy
//! Functional` and the integral of the divergence of the Poynting vector.
//!
//! The `eigenmode` port of `ElectricPortModel` (VectorHelmholtzUtils):
//! `B = i Beta` from the BC's `Port Beta` that `EMPortSolver` set, and
//! the load `2 B` times the port mode `Eigenfunction Index` of that solver
//! (`Eigensolver Index`), none for a `Port Passive` one; triangular port
//! faces. Zero `<var> re|im {e}` values fix the DOFs of first-order prism
//! faces (`DefaultDirichletBCs`, `BCMode = 2`).
//!
//! `Linear System Preconditioning = auxiliary space solver`: Init0's
//! `ams res` / `ams update` fields (`-dofs 2`, `Preconditioning Residual`
//! / `Preconditioning Update`) for the `Prec Solvers` that
//! `SlavePrecComplex` runs (elmer-solver's `slaveprec`).
//!
//! Serial only (a complex system is refused in parallel). Refused: other
//! element types and bases, the gauge and scalar-potential options,
//! eigen analysis, the other port types and S matrices, the AMS
//! matrices of `AMS Vector|Scalar Solver` slaves, thin sheets, good conductors, TEM potentials, dipole
//! loads, nonzero or tetrahedral or second-order `{e}` Dirichlet values,
//! `{e}` values with the preconditioning matrix, nonlinear iterations and
//! the electric potential.

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe_hp::edge::edge_element_info_nodal_v;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};
use num_complex::Complex64 as C;

use crate::case::has_prefix;
use crate::topology::edge_map;

const CALLER: &str = "VectorHelmholtzSolver";
const CALC_CALLER: &str = "VectorHelmholtzCalcFields";
pub const PROC: (&str, &str) = ("VectorHelmholtz", "VectorHelmholtzSolver");
pub const CALC: (&str, &str) = ("VectorHelmholtz", "VectorHelmholtzCalcFields");

/// `AEPS = 10 * EPSILON(1.0_dp)`.
const AEPS: f64 = 10.0 * f64::EPSILON;

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROC.0, PROC.1, |_| Ok(Box::new(VectorHelmholtz)));
    registry.register(CALC.0, CALC.1, |_| Ok(Box::new(CalcFields)));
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

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `EdgeElementStyle(..., GradientVersion)`: `Gradient Basis Functions` or
/// `Simplicial Mesh`.
fn gradient(p: &ParamMap) -> bool {
    p.logical("gradient basis functions") == Some(true) || p.logical("simplicial mesh") == Some(true)
}

/// `EdgeElementStyle`: (Piola, second kind, degree).
pub(crate) fn style(p: &ParamMap) -> (bool, bool, u8) {
    let quadratic = p.logical("quadratic approximation") == Some(true);
    let second = p.logical("second kind basis") == Some(true);
    let piola = p.logical("use piola transform") == Some(true) || quadratic || second;
    (piola, second, if quadratic { 2 } else { 1 })
}

/// Whether the scalar unknown comes with the edge field (`WithNDOFs`).
fn with_ndofs(p: &ParamMap) -> bool {
    ["use gauss law", "use lagrange gauge", "lorenz condition"].iter().any(|k| p.logical(k) == Some(true))
}

/// `VectorHelmholtzSolver_Init0` and `_Init`'s preconditioning matrix.
/// Options the solver refuses are left for it to refuse.
pub fn init_section(p: &mut ParamMap) {
    let ndofs = with_ndofs(p);
    if p.get("element").is_none() {
        let (piola, second, k) = style(p);
        let e = match (ndofs, k, second, piola) {
            (true, 2, _, _) => "n:1 e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2",
            (true, _, true, _) => "n:1 e:2",
            (true, _, false, true) => "n:1 e:1 -quad b:2 -brick b:3 -quad_face b:2",
            (true, _, false, false) => "n:1 e:1",
            (false, 2, true, _) => "n:0 e:3 -tri b:3 -tri_face b:3",
            (false, 2, false, _) => "n:0 e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2",
            (false, _, true, _) => "n:0 e:2",
            (false, _, false, true) => "n:0 e:1 -quad b:2 -brick b:3 -quad_face b:2",
            (false, _, false, false) => "n:0 e:1",
        };
        p.insert("Element", Value::Str(e.into()));
    }
    add_new(p, "Bubbles in Global System", Value::Logical(true));
    if ndofs {
        add_new(p, "Variable Output", Value::Logical(true));
        add_new(p, "Variable", Value::Str("AV[AV re:1 AV im:1]".into()));
    } else {
        add_new(p, "Variable Output", Value::Logical(false));
        add_new(p, "Variable", Value::Str("E[E re:1 E im:1]".into()));
    }
    add_new(p, "Linear System Complex", Value::Logical(true));
    // AddEquationBasics: `Variable Output = False` (and the loads, which
    // follow it) stays out of the result files.
    if p.logical("variable output") == Some(false) {
        if let Some(v) = p.string("variable").filter(|v| !v.contains("-nooutput")).map(|v| format!("-nooutput {v}")) {
            p.insert("Variable", Value::Str(v));
        }
    }
    // Init0 (VectorHelmholtz.F90:121-135): the residual and update fields
    // of the auxiliary space preconditioner, unless named by the user.
    if p.string("linear system preconditioning").is_some_and(|s| elmer_core::normalize_key(s) == "auxiliary space solver") {
        for (key, name) in [("preconditioning residual", "ams res"), ("preconditioning update", "ams update")] {
            if p.get(key).is_none() {
                let mut k = 1;
                while p.get(&format!("exported variable {k}")).is_some() {
                    k += 1;
                }
                p.insert(&format!("Exported Variable {k}"), Value::Str(format!("-dofs 2 {name}")));
                p.insert(key, Value::Str(name.into()));
            }
        }
    }
    // _Init: `ListCheckPrefix(..., 'Linear System Preconditioning Damp
    // Coefficient')`.
    if p.0.keys().any(|k| k.starts_with("linear system preconditioning damp coefficient")) {
        add_new(p, "Allocate Preconditioning Matrix", Value::Logical(true));
    }
}

/// `VectorHelmholtzCalcFields_Init0` and `_Init` for solver section `i`:
/// the primary solver's index, the never-run DG solver that holds the
/// elemental fields (`Calculate Elemental Fields`, by default), the result
/// scalars that start at zero and the exported nodal fields (`Calculate
/// Nodal Fields`, by default).
pub fn calc_init_section(model: &mut elmer_solver::Model, i: usize) {
    let soln = match model.solvers[i].integer("primary solver index") {
        Some(s) if s > 0 => Some(s as usize),
        _ => model
            .solvers
            .iter()
            .position(|s| s.string("procedure").is_some_and(|p| p.contains("VectorHelmholtzSolver")))
            .map(|s| s + 1),
    };
    if let Some(s) = soln {
        model.solvers[i].insert("Primary Solver Index", Value::Integer(vec![s as i32]));
    }
    let on = |p: &ParamMap, k: &str| p.logical(k) == Some(true);
    let field = |name: &str, n: usize, e: &str| format!("{name}{e}[{name} re{e}:{n} {name} im{e}:{n}]");
    // _Init0: a DG solver (`Exec Solver = Never`) after the others, active
    // where this one is, with the elemental fields.
    let sp = model.solvers[i].clone();
    if !on(&sp, "discontinuous galerkin") && sp.logical("calculate elemental fields") != Some(false) {
        let n = model.solvers.len() as i32;
        for eq in model.equations.iter_mut() {
            if let Some(Value::Integer(active)) = eq.get("active solvers").cloned() {
                if active.contains(&(i as i32 + 1)) {
                    let mut a = active;
                    a.push(n + 1);
                    eq.insert("Active Solvers", Value::Integer(a));
                }
            }
        }
        let mut dg = ParamMap::default();
        dg.insert("Discontinuous Galerkin", Value::Logical(true));
        dg.insert("Exec Solver", Value::Str("never".into()));
        dg.insert("No Matrix", Value::Logical(true));
        dg.insert("Equation", Value::Str("never".into()));
        dg.insert("Procedure", Value::Str("\"VectorHelmholtz\" \"VectorHelmholtz_Dummy\"".into()));
        dg.insert("Variable", Value::Str("-nooutput cf_dummy".into()));
        if let Some(m) = soln.and_then(|s| model.solvers.get(s - 1)).and_then(|p| p.get("mesh")).cloned() {
            dg.insert("Mesh", m);
        }
        let mut list = Vec::new();
        if on(&sp, "calculate magnetic flux density") {
            list.push(field("Magnetic Flux Density", 3, " E"));
        }
        if on(&sp, "calculate electric field") {
            list.push(field("Electric field", 3, " E"));
        }
        if on(&sp, "calculate magnetic field strength") {
            list.push(field("Magnetic Field Strength", 3, " E"));
        }
        if on(&sp, "calculate poynting vector") {
            list.push(field("Poynting vector", 3, " E"));
        }
        if on(&sp, "calculate div of poynting vector") {
            list.push(field("Div Poynting Vector", 1, " E"));
            list.push(field("Joule Heating", 1, " E"));
        }
        for (k, s) in list.into_iter().enumerate() {
            dg.insert(&format!("Exported Variable {}", k + 1), Value::Str(s));
        }
        model.solvers.push(dg);
    }
    // _Init.
    if model.solvers[i].logical("calculate energy functional") == Some(true) {
        elmer_solver::results::add_result(&mut model.simulation, "res: Energy Functional", 0.0);
        elmer_solver::results::add_result(&mut model.simulation, "res: Energy Functional im", 0.0);
    }
    if model.solvers[i].logical("show angular frequency") == Some(true) {
        elmer_solver::results::add_result(&mut model.simulation, "res: Angular Frequency", 0.0);
    }
    let p = &mut model.solvers[i];
    p.insert("Variable", Value::Str("-nooutput vectorhelmholtz_dummy".into()));
    p.insert("Linear System Refactorize", Value::Logical(false));
    let mut list: Vec<String> = Vec::new();
    if on(p, "calculate electric potential") {
        list.push("Electric Potential[Electric Potential re:1 Electric Potential im:1]".into());
    }
    if p.logical("calculate nodal fields") != Some(false) {
        if on(p, "calculate magnetic flux density") {
            list.push(field("Magnetic Flux Density", 3, ""));
        }
        if on(p, "calculate electric field") {
            list.push(field("Electric field", 3, ""));
        }
        if on(p, "calculate magnetic field strength") {
            list.push(field("Magnetic Field Strength", 3, ""));
        }
        if on(p, "calculate poynting vector") {
            list.push(field("Poynting vector", 3, ""));
        }
        if on(p, "calculate div of poynting vector") {
            list.push(field("Div Poynting Vector", 1, ""));
            list.push(field("Joule Heating", 1, ""));
        }
    }
    let mut k = 1;
    while p.get(&format!("exported variable {k}")).is_some() {
        k += 1;
    }
    for s in list {
        p.insert(&format!("Exported Variable {k}"), Value::Str(s));
        k += 1;
    }
}

/// `Permeability of Vacuum` (inverted) and `Permittivity of Vacuum` of
/// the Constants, else Elmer's values.
fn vacuum(ctx: &SolverCtx<'_>) -> (f64, f64) {
    let c = ctx.constants();
    let mu0inv = match c.real("permeability of vacuum") {
        Some(m) if m != 0.0 => 1.0 / m,
        Some(m) => m,
        None => 1.0 / (std::f64::consts::PI * 4.0e-7),
    };
    let eps0 = c.real("permittivity of vacuum").unwrap_or(8.854187817e-12);
    (mu0inv, eps0)
}

/// `ListGetElementReal(h, Basis, Element)` of one keyword: a constant as it
/// is, else its values at `nodes` (`e`'s, in another order) interpolated
/// with `basis`; `None` when not given.
fn real_at(ctx: &SolverCtx<'_>, m: &ParamMap, key: &str, e: ElemId, nodes: &[u32], basis: &[f64]) -> Result<Option<f64>, SolverError> {
    match m.get(key) {
        None => Ok(None),
        Some(Value::Real { data, rows, cols, .. }) if data.len() == 1 && *rows * *cols == 1 => Ok(Some(data[0])),
        Some(Value::Real { rows, cols, .. }) if *rows * *cols != 1 => Err(unsupported(format!("a tensor '{key}'"))),
        Some(_) => {
            let own = ctx.mesh.element(e).nodes;
            let v = ctx.real_at_nodes(m, key, e)?.unwrap_or_default();
            let mut s = 0.0;
            for (b, n) in basis.iter().zip(nodes) {
                let x = own.iter().position(|o| o == n).and_then(|i| v.get(i)).copied().unwrap_or(0.0);
                s += b * x;
            }
            Ok(Some(s))
        }
    }
}

/// `ListGetElementComplex`: `key` and `key im`.
fn complex_at(ctx: &SolverCtx<'_>, m: Option<&ParamMap>, key: &str, e: ElemId, nodes: &[u32], basis: &[f64]) -> Result<Option<C>, SolverError> {
    let Some(m) = m else { return Ok(None) };
    let re = real_at(ctx, m, key, e, nodes, basis)?;
    let im = real_at(ctx, m, &format!("{key} im"), e, nodes, basis)?;
    if re.is_none() && im.is_none() {
        return Ok(None);
    }
    Ok(Some(C::new(re.unwrap_or(0.0), im.unwrap_or(0.0))))
}

/// `ListGetElementComplex3D`: `key 1..3` and `key im 1..3`, zero where not
/// given.
fn complex3_at(ctx: &SolverCtx<'_>, m: Option<&ParamMap>, key: &str, e: ElemId, nodes: &[u32], basis: &[f64]) -> Result<[C; 3], SolverError> {
    let mut out = [C::new(0.0, 0.0); 3];
    let Some(m) = m else { return Ok(out) };
    for (c, z) in out.iter_mut().enumerate() {
        let re = real_at(ctx, m, &format!("{key} {}", c + 1), e, nodes, basis)?;
        let im = real_at(ctx, m, &format!("{key} im {}", c + 1), e, nodes, basis)?;
        *z = C::new(re.unwrap_or(0.0), im.unwrap_or(0.0));
    }
    Ok(out)
}

/// `EdgeElementGaussPoints(family, PiolaVersion=.TRUE., degree)`
/// (Integration.F90:3358): on the p-reference elements the 3-point
/// triangle (6 points of degree 2), the 9-point quadrilateral, the 4-point
/// tetrahedron and `GaussPointsWedge2(6, 3)` for the prism. The
/// second-order tetrahedron is refused.
fn rule(code: u16, degree: u8) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let fatal = |e: elmer_fe::FeError| SolverError::fatal(CALLER, e.to_string());
    match code {
        303 | 706 => {
            let np = if code == 706 || degree == 2 { 6 } else { 3 };
            let mut p = elmer_fe::quadrature::gauss_points_triangle(np).map_err(fatal)?;
            let sqrt3 = 3.0f64.sqrt();
            for i in 0..p.len() {
                let (uq, vq, sq) = (p.u[i], p.v[i], p.s[i]);
                p.u[i] = -1.0 + 2.0 * uq + vq;
                p.v[i] = sqrt3 * vq;
                p.s[i] = sqrt3 * 2.0 * sq;
            }
            if code == 303 {
                return Ok(p);
            }
            // GaussPointsWedge2(6, 3, PReferenceElement=.TRUE.): the
            // triangle's points outer, the segment's inner.
            let seg = elmer_fe::quadrature::gauss_points(ElementType(202), Some(3)).map_err(fatal)?;
            let mut w = elmer_fe::quadrature::GaussRule { u: Vec::new(), v: Vec::new(), w: Vec::new(), s: Vec::new() };
            for i in 0..p.len() {
                for j in 0..seg.len() {
                    w.u.push(p.u[i]);
                    w.v.push(p.v[i]);
                    w.w.push(seg.u[j]);
                    w.s.push(p.s[i] * seg.s[j]);
                }
            }
            Ok(w)
        }
        404 => elmer_fe::quadrature::gauss_points(ElementType(404), Some(9)).map_err(fatal),
        504 if degree == 1 => {
            let mut p = elmer_fe::quadrature::gauss_points_tetra(4).map_err(fatal)?;
            for i in 0..p.len() {
                let (uq, vq, wq, sq) = (p.u[i], p.v[i], p.w[i], p.s[i]);
                p.u[i] = -1.0 + 2.0 * uq + vq + wq;
                p.v[i] = 3.0f64.sqrt() * vq + 1.0 / 3.0f64.sqrt() * wq;
                p.w[i] = 8.0f64.sqrt() / 3.0f64.sqrt() * wq;
                p.s[i] = 8.0f64.sqrt() * 2.0 * sq;
            }
            Ok(p)
        }
        c => Err(unsupported(format!("element type {c}"))),
    }
}

/// `ElementInfo(..., EdgeBasis, RotBasis, USolver)` of the Piola basis of
/// the solver's degree (`GradientVersion` with `Gradient Basis
/// Functions`): the edge basis, its curl, the nodal basis and `detJ`.
struct Point {
    w: Vec<[f64; 3]>,
    curl: Vec<[f64; 3]>,
    basis: Vec<f64>,
    det: f64,
}

fn point(code: u16, xyz: &[[f64; 3]], nodes: &[u32], uvw: [f64; 3], b: Basis) -> Result<Point, SolverError> {
    let gindex: Vec<i64> = nodes.iter().map(|&k| k as i64 + 1).collect();
    let (ev, basis, _) =
        edge_element_info_nodal_v(ElementType(code), xyz, &gindex, uvw, b.degree, b.gradient, 3).map_err(|m| SolverError::fatal(CALLER, m))?;
    Ok(Point { w: ev.edge[..ev.dofs].to_vec(), curl: ev.curl[..ev.dofs].to_vec(), basis, det: ev.det })
}

fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `SUM(L * W)` of a complex and a real vector.
fn cdot(l: &[C; 3], w: &[f64; 3]) -> C {
    l[0] * w[0] + l[1] * w[1] + l[2] * w[2]
}

/// The complex `n x n` local matrix and force as `DefaultUpdateEquations`
/// glues them: `[re -im; im re]` per entry, `[re, im]` per row.
fn to_real(a: &[C], f: &[C], n: usize) -> LocalSystem {
    let m = 2 * n;
    let mut r = vec![0.0; m * m];
    for p in 0..n {
        for q in 0..n {
            let z = a[p * n + q];
            r[2 * p * m + 2 * q] = z.re;
            r[2 * p * m + 2 * q + 1] = -z.im;
            r[(2 * p + 1) * m + 2 * q] = z.im;
            r[(2 * p + 1) * m + 2 * q + 1] = z.re;
        }
    }
    let mut force = vec![0.0; m];
    for (p, z) in f.iter().enumerate() {
        force[2 * p] = z.re;
        force[2 * p + 1] = z.im;
    }
    LocalSystem { n: m, stiff: r, mass: None, damp: None, force }
}

/// The node order of `Mesh % Faces(k)` for boundary triangle `b`: its
/// lowest-numbered bulk parent's face map order (`FindMeshFaces3D`), with
/// that parent.
fn face_of(ctx: &SolverCtx<'_>, b: ElemId) -> Option<(ElemId, Vec<u32>)> {
    const TETRA_FACES: [[usize; 3]; 4] = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let el = ctx.mesh.element(b);
    let nb = ctx.mesh.n_bulk();
    let parent = el.parents.iter().flatten().copied().filter(|p| (p.0 as usize) < nb).min_by_key(|p| p.0)?;
    let pel = ctx.mesh.element(parent);
    if pel.etype.0 != 504 {
        return None;
    }
    let mut own = el.nodes.to_vec();
    own.sort_unstable();
    TETRA_FACES.iter().find_map(|f| {
        let nodes: Vec<u32> = f.iter().map(|&i| pel.nodes[i]).collect();
        let mut sorted = nodes.clone();
        sorted.sort_unstable();
        (sorted == own).then_some((parent, nodes))
    })
}

/// The edge basis: `EdgeElementStyle`'s degree and `GradientVersion`.
#[derive(Clone, Copy)]
struct Basis {
    degree: u8,
    gradient: bool,
}

/// The solver's options.
struct Opts {
    basis: Basis,
    omega: f64,
    mu0inv: f64,
    eps0: f64,
    rob0: f64,
    low_frequency: bool,
    /// `PrecMatrix`, with the damping coefficient.
    prec: Option<C>,
    mass_proportional: bool,
    curl_curl_prec: bool,
}

const REFUSED_SOLVER: &[&str] = &[
    "use gauss law",
    "use lagrange gauge",
    "lorenz condition",
    "apply conservation of charge",
    "eigen analysis",
    "calculate s matrix",
    "constraint modes analysis",
    "second kind basis",
    "cubic approximation",
];

const REFUSED_BC: &[&str] = &[
    "constraint mode",
    "s matrix port",
    "good conductor bc",
    "layer thickness",
    "tem potential",
];

fn check(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<(), SolverError> {
    for k in REFUSED_SOLVER {
        if sp.logical(k) == Some(true) {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    let (piola, _, _) = style(sp);
    if !piola {
        return Err(unsupported("the basis without the Piola transform"));
    }
    for k in ["dipole coordinates", "circulation bc"] {
        if sp.get(k).is_some() {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    // GetAuxSolverInfo (VectorHelmholtz.F90:396-439): the nodal AMS
    // matrices assembled on the side for `AMS Vector Solver` / `AMS Scalar
    // Solver` slaves are not ported; the slaves assemble their own.
    if let Some(Value::Integer(ids)) = sp.get("prec solvers") {
        for &j in ids {
            let section = usize::try_from(j).ok().and_then(|j| j.checked_sub(1)).and_then(|j| ctx.sim.model.solvers.get(j));
            if section.is_some_and(|q| q.logical("ams vector solver") == Some(true) || q.logical("ams scalar solver") == Some(true)) {
                return Err(unsupported("the AMS matrices of 'AMS Vector Solver' / 'AMS Scalar Solver'"));
            }
        }
    }
    if sp.integer("nonlinear system max iterations").is_some_and(|i| i > 1) {
        return Err(unsupported("more than one nonlinear iteration"));
    }
    if ctx.mesh.dim() != 3 {
        return Err(unsupported("a 2D mesh"));
    }
    let model = &ctx.sim.model;
    for bc in &model.boundary_conditions {
        for k in REFUSED_BC {
            if bc.0.keys().any(|key| key.starts_with(k)) {
                return Err(unsupported(format!("boundary condition '{}'", k.trim())));
            }
        }
        // DefinePortParameters / ElectricPortModel: only the `eigenmode`
        // port (Port Type Index 3); the keys EMPortSolver sets are read
        // by it alone.
        let port_type = bc.string("port type").map(|t| t.trim().to_ascii_lowercase());
        if port_type.as_deref().is_some_and(|t| t != "eigenmode") || (port_type.is_none() && bc.get("port impedance").is_some()) {
            return Err(unsupported(format!("port type '{}'", port_type.as_deref().unwrap_or("rectangular"))));
        }
        for key in bc.0.keys().filter(|k| k.starts_with("port ")) {
            let known = ["port type", "port index", "port passive", "port beta", "port beta im", "port beta parent"].contains(&key.as_str())
                || key.strip_prefix("port label ").is_some_and(|n| n.trim().parse::<u32>().is_ok());
            if !known {
                return Err(unsupported(format!("boundary condition '{key}'")));
            }
        }
        // `<var> re|im {e}` is ported (zero, see [`edge_dirichlet`]).
        // NOTE: `Variable` reads `-nooutput e[...]` once Init0 sets
        // `Variable Output = False`, so this check of the nodal values
        // then finds no key (as before this port).
        if let Some(var) = sp.string("variable").map(|v| v.split('[').next().unwrap_or(v).trim().to_ascii_lowercase()) {
            for c in ["re", "im"] {
                let comp = format!("{var} {c}");
                let edge = format!("{comp} {{e}}");
                if bc.0.keys().any(|k| k.starts_with(&comp) && !k.starts_with(&edge)) {
                    return Err(unsupported(format!("Dirichlet conditions on '{comp}'")));
                }
            }
        }
    }
    Ok(())
}

/// `ElectricPortModel` (VectorHelmholtzUtils.F90:243-438) of an
/// `eigenmode` port face: `B = i Beta` with the real `Port Beta`, and the
/// face's edge values of eigenmode `Eigenfunction Index` of the port
/// solver (`Re_Eigenf`, `Im_Eigenf` beyond the nodal DOFs), `None` with
/// `Port Passive`.
struct EigenPort {
    beta: f64,
    eigenf: Option<Vec<C>>,
}

/// `ElectricPortModel(3, ...)` of an eigenmode port at one point: `B = i
/// Beta` and `L = 2 B SUM(CMPLX(Re_Eigenf(p) W(p,:), Im_Eigenf(p) W(p,:)))`,
/// zero when passive.
fn port_load(port: &EigenPort, w: &[[f64; 3]]) -> (C, [C; 3]) {
    let zero = C::new(0.0, 0.0);
    let b = C::new(0.0, 1.0) * C::new(port.beta, 0.0);
    let Some(f) = &port.eigenf else { return (b, [zero; 3]) };
    let mut l = [zero; 3];
    for (p, v) in f.iter().enumerate() {
        for c in 0..3 {
            l[c] += C::new(v.re * w[p][c], v.im * w[p][c]);
        }
    }
    let two_b = C::new(2.0 * b.re, 2.0 * b.im);
    (b, l.map(|x| two_b * x))
}

/// `Eigensolver Index` (VectorHelmholtzSolver_Init): the first solver
/// whose `Procedure` names `EMPortSolver`.
fn eigensolver_index(ctx: &SolverCtx<'_>) -> Result<Option<usize>, SolverError> {
    let model = &ctx.sim.model;
    let any = model.boundary_conditions.iter().any(|bc| bc.string("port type").is_some_and(|t| t.trim().eq_ignore_ascii_case("eigenmode")));
    if !any {
        return Ok(None);
    }
    let soln = model.solvers.iter().position(|p| elmer_solver::solver::procedure_of(p).is_some_and(|(_, e)| e.contains("EMPortSolver")));
    match soln {
        Some(i) => Ok(Some(i + 1)),
        None => Err(SolverError::fatal("VectorHelmholtzSolver_Init", "Eigenfunction BC given without solving a port model")),
    }
}

/// `ElectricPortModel(2, ...)` on the face of boundary element `b`, whose
/// face nodes are `fnodes`: `None` when its BC is no port.
/// `mGetElementDOFs(DofInds, Face, USolver = EigenSolver)` is matched by
/// the edges' nodes against the port solver's own boundary element `b`.
fn eigen_port(ctx: &SolverCtx<'_>, bc: &ParamMap, b: ElemId, fnodes: &[u32], soln: Option<usize>) -> Result<Option<EigenPort>, SolverError> {
    if !bc.string("port type").is_some_and(|t| t.trim().eq_ignore_ascii_case("eigenmode")) {
        return Ok(None);
    }
    let soln = soln.ok_or_else(|| SolverError::fatal(CALLER, "no eigensolver"))?;
    if fnodes.len() != 3 {
        return Err(unsupported("an eigenmode port on quadrilateral faces"));
    }
    let beta = match bc.get("port beta") {
        None => 0.0,
        Some(Value::Real { data, .. }) if data.len() == 1 => data[0],
        Some(_) => return Err(unsupported("a non-constant 'Port Beta'")),
    };
    let ind = bc.integer("eigenfunction index").unwrap_or(0).max(1) as usize;
    let dofs = ctx.solver_dofs_of(soln).ok_or_else(|| SolverError::fatal(CALLER, "the eigensolver has no edge DOFs"))?;
    let var = ctx
        .sim
        .slots
        .iter()
        .find(|s| s.id == soln)
        .and_then(|s| s.variable)
        .ok_or_else(|| SolverError::fatal(CALLER, "the eigensolver has no variable"))?;
    let ev = ctx.sim.vars.by_id(var).eigen_vectors.get(ind - 1).ok_or_else(|| SolverError::fatal(CALLER, format!("no eigenvector {ind}")))?;
    let edges = dofs.element_edges(b).ok_or_else(|| SolverError::fatal(CALLER, "the port element has no edges"))?;
    let mut slots = Vec::new();
    dofs.element_slots(b, &mut slots);
    let n = ctx.mesh.element(b).nodes.len();
    if slots.len() != n + edges.len() {
        return Err(unsupported("an eigenmode port whose solver has other than one nodal and one edge DOF"));
    }
    let mut eigenf = Vec::with_capacity(3);
    for &[a, c] in edge_map(3) {
        let mut want = [fnodes[a], fnodes[c]];
        want.sort_unstable();
        let l = edges
            .iter()
            .position(|(_, e)| {
                let mut e = *e;
                e.sort_unstable();
                e == want
            })
            .ok_or_else(|| SolverError::fatal(CALLER, "a port face edge outside the port solver's element"))?;
        let s = slots[n + l];
        if s == NO_DOF {
            return Err(SolverError::fatal(CALLER, "a port face edge outside the port solver"));
        }
        eigenf.push(ev[s as usize]);
    }
    let passive = bc.logical("port passive") == Some(true);
    Ok(Some(EigenPort { beta, eigenf: (!passive).then_some(eigenf) }))
}

/// `DefaultDirichletBCs` of `<var> re|im {e}` on prism faces: the face
/// is active (its parent is), so `BCMode = 2` fixes its edges' and its own
/// DOFs; only zero values, for which `VectorElementEdgeDOFs` and
/// `SolveLocalFaceDOFs` give zero.
fn edge_dirichlet(ctx: &SolverCtx<'_>, var: &str, basis: Basis, active: &std::collections::HashSet<u32>) -> Result<Vec<(u32, f64)>, SolverError> {
    let mut fixed = std::collections::BTreeMap::new();
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    for (c, comp) in ["re", "im"].iter().enumerate() {
        let prefix = format!("{var} {comp} {{e}}");
        for &b in &boundary {
            let Some(bc) = ctx.bc_params(b) else { continue };
            if !has_prefix(bc, &prefix) {
                continue;
            }
            for (k, _) in bc.0.iter().filter(|(k, _)| k.starts_with(&prefix)) {
                if crate::material::const_real(bc, k).map_err(SolverError::from)? != Some(0.0) {
                    return Err(unsupported(format!("a nonzero '{k}'")));
                }
            }
            if basis.degree != 1 {
                return Err(unsupported(format!("'{prefix}' of the second-order basis")));
            }
            if !matches!(ctx.mesh.element(b).etype.0 / 100, 3 | 4) {
                return Err(unsupported(format!("'{prefix}' on element type {}", ctx.mesh.element(b).etype.0)));
            }
            let Some((parent, _, slots)) = prism_face(ctx, b, basis)? else {
                return Err(unsupported(format!("'{prefix}' outside the prisms")));
            };
            if !active.contains(&parent.0) {
                return Err(unsupported(format!("'{prefix}' on a face of an inactive element")));
            }
            for s in slots.into_iter().filter(|&s| s != NO_DOF) {
                fixed.insert(2 * s + c as u32, 0.0);
            }
        }
    }
    Ok(fixed.into_iter().collect())
}

struct VectorHelmholtz;

impl Solver for VectorHelmholtz {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let sp = ctx.params().clone();
        check(ctx, &sp)?;
        // Only a partitioned run lacks the backend: edge DOFs are not
        // numbered across partitions yet.
        if ctx.solver_dofs().is_none() {
            return Err(SolverError::Unsupported(format!("{CALLER}: edge element DOFs in this run (no DofsBackend)")));
        }
        if ctx.primary().map(|v| v.dofs) != Some(2) {
            return Err(SolverError::fatal(CALLER, "Variable is not of size two, Use: Variable = E[E re:1 E im:1]"));
        }
        let damp_re = ctx.creal(&sp, "linear system preconditioning damp coefficient")?;
        let damp_im = ctx.creal(&sp, "linear system preconditioning damp coefficient im")?;
        let has_damp = damp_re.is_some() || damp_im.is_some();
        let damp = C::new(damp_re.unwrap_or(0.0), damp_im.unwrap_or(0.0));
        let mass_proportional = has_damp && sp.logical("mass-proportional damping") == Some(true);
        let curl_curl_prec = sp.logical("curl-curl preconditioning") == Some(true);
        let mut prec_matrix = has_damp || curl_curl_prec;
        if prec_matrix && sp.string("linear system solver").is_some_and(|s| elmer_core::normalize_key(s) == "direct") {
            ctx.warn(CALLER, "Generating preconditioning matrix does not make sense for direct methods, canceling!");
            prec_matrix = false;
        }
        let (mu0inv, eps0) = vacuum(ctx);
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let first = active.first().copied().ok_or_else(|| SolverError::fatal(CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, &sp, first)?
            .ok_or_else(|| SolverError::fatal(CALLER, "Harmonic wave equation requires angular frequency!"))?;
        let (_, _, degree) = style(&sp);
        let o = Opts {
            basis: Basis { degree, gradient: gradient(&sp) },
            omega,
            mu0inv,
            eps0,
            rob0: omega * (eps0 / mu0inv).sqrt(),
            low_frequency: sp.logical("low frequency model") == Some(true),
            prec: prec_matrix.then_some(damp),
            mass_proportional,
            curl_curl_prec,
        };
        ctx.default_initialize()?;
        let mut slots = Vec::new();
        for &e in &active {
            ctx.element_slots(e, &mut slots);
            if slots.contains(&NO_DOF) {
                return Err(SolverError::fatal(CALLER, format!("element {} lacks DOFs", e.0)));
            }
            let (stiff, prec) = local_matrix(ctx, e, slots.len(), &o)?;
            if let Some(p) = prec {
                ctx.default_update_prec(&p, e)?;
            }
            ctx.default_update(&stiff, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        let active_set: std::collections::HashSet<u32> = active.iter().map(|e| e.0).collect();
        let soln = eigensolver_index(ctx)?;
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        for b in boundary {
            let Some(bc) = ctx.bc_params(b).cloned() else { continue };
            match ctx.mesh.element(b).etype.0 / 100 {
                1 => continue,
                3 | 4 => {}
                c => return Err(unsupported(format!("boundary conditions on elements of family {c}"))),
            }
            let face = match face_of(ctx, b) {
                Some((parent, fnodes)) => Some((parent, fnodes, None)),
                None => prism_face(ctx, b, o.basis)?.map(|(p, f, s)| (p, f, Some(s))),
            };
            let Some((parent, fnodes, slots)) = face else {
                return Err(unsupported(format!("boundary element {} outside the tetrahedra and prisms", b.0)));
            };
            if !active_set.contains(&parent.0) {
                continue;
            }
            let port = eigen_port(ctx, &bc, b, &fnodes, soln)?;
            local_matrix_bc(ctx, &bc, b, parent, &fnodes, slots, port.as_ref(), &o)?;
        }
        ctx.default_finish_boundary_assembly()?;
        let var = ctx.variable_name().unwrap_or("e").to_ascii_lowercase();
        let fixed = edge_dirichlet(ctx, &var, o.basis, &active_set)?;
        if !fixed.is_empty() && o.prec.is_some() {
            return Err(unsupported("'{e}' conditions with the preconditioning matrix (DefaultDirichletBCs on A % PrecValues)"));
        }
        ctx.default_dirichlet_after(&fixed)?;
        ctx.default_solve()?;
        Ok(())
    }
}

/// `LocalMatrix`: the bulk element's system and, with `PrecMatrix`, its
/// preconditioning matrix.
fn local_matrix(ctx: &SolverCtx<'_>, e: ElemId, nd: usize, o: &Opts) -> Result<(LocalSystem, Option<LocalSystem>), SolverError> {
    let el = ctx.mesh.element(e);
    let code = el.etype.0;
    let nodes = el.nodes.to_vec();
    let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
    let (material, body_force) = (bp.material, bp.body_force);
    let rule = rule(code, o.basis.degree)?;
    let zero = C::new(0.0, 0.0);
    let mut stiff = vec![zero; nd * nd];
    let mut mass = vec![zero; nd * nd];
    let mut curl_mat = vec![zero; nd * nd];
    let mut force = vec![zero; nd];
    let im = C::new(0.0, 1.0);
    for t in 0..rule.len() {
        let pt = point(code, &xyz, &nodes, [rule.u[t], rule.v[t], rule.w[t]], o.basis)?;
        if pt.w.len() != nd {
            return Err(SolverError::fatal(CALLER, format!("{nd} element DOFs for {} edge basis functions", pt.w.len())));
        }
        let weight = pt.det * rule.s[t];
        let muinv = match complex_at(ctx, material, "relative reluctivity", e, &nodes, &pt.basis)? {
            Some(m) => m * o.mu0inv,
            None => C::new(o.mu0inv, 0.0),
        };
        for p in 0..nd {
            for q in 0..nd {
                curl_mat[p * nd + q] += muinv * dot3(&pt.curl[p], &pt.curl[q]) * weight;
            }
        }
        if let Some(cond) = complex_at(ctx, material, "electric conductivity", e, &nodes, &pt.basis)? {
            if cond.norm() > AEPS {
                for p in 0..nd {
                    for q in 0..nd {
                        stiff[p * nd + q] -= im * o.omega * cond * dot3(&pt.w[q], &pt.w[p]) * weight;
                    }
                }
            }
        }
        if !o.low_frequency {
            let eps = match complex_at(ctx, material, "relative permittivity", e, &nodes, &pt.basis)? {
                Some(r) => o.eps0 * r,
                None => C::new(o.eps0, 0.0),
            };
            for p in 0..nd {
                for q in 0..nd {
                    mass[p * nd + q] += eps * dot3(&pt.w[q], &pt.w[p]) * weight;
                }
            }
        }
        let l = complex3_at(ctx, body_force, "current density", e, &nodes, &pt.basis)?;
        let found = body_force.is_some_and(|bf| (1..=3).any(|c| bf.get(&format!("current density {c}")).is_some() || bf.get(&format!("current density im {c}")).is_some()));
        if found {
            for p in 0..nd {
                force[p] += im * o.omega * cdot(&l, &pt.w[p]) * weight;
            }
        }
    }
    let om2 = o.omega * o.omega;
    for m in mass.iter_mut() {
        *m = -(om2 * *m);
    }
    let mut prec = o.prec.map(|damp| {
        if o.curl_curl_prec {
            (0..nd * nd).map(|k| stiff[k] + curl_mat[k]).collect::<Vec<C>>()
        } else if o.mass_proportional {
            mass.iter().map(|&m| -(damp * m)).collect()
        } else {
            (0..nd * nd).map(|k| damp * (stiff[k] + curl_mat[k] - mass[k])).collect()
        }
    });
    for k in 0..nd * nd {
        stiff[k] = stiff[k] + curl_mat[k] + mass[k];
    }
    if let Some(p) = prec.as_mut() {
        if !o.curl_curl_prec {
            for k in 0..nd * nd {
                p[k] = stiff[k] + p[k];
            }
        }
    }
    let prec = prec.map(|p| to_real(&p, &vec![zero; nd], nd));
    Ok((to_real(&stiff, &force, nd), prec))
}

/// A prism's boundary face: the parent, the face's nodes and its DOF slots.
type PrismFace = (ElemId, Vec<u32>, Vec<u32>);

/// `Find_Face(Mesh, Parent, Element)` of boundary element `b` whose parent
/// is a prism: the parent, the mesh face's nodes and the face's DOF slots
/// (`GetElementDOFs` of `Mesh % Faces(k)`: each of `Face % EdgeIndexes`'
/// edge DOFs, then the face's own), read off the parent's slots, which
/// hold the edges, then the faces, then the bubbles. `None` when `b` lies
/// on no prism.
fn prism_face(ctx: &SolverCtx<'_>, b: ElemId, basis: Basis) -> Result<Option<PrismFace>, SolverError> {
    let el = ctx.mesh.element(b);
    let nb = ctx.mesh.n_bulk();
    // Find_Face's parent: Left, else Right.
    let Some(parent) = el.parents.iter().flatten().copied().find(|p| (p.0 as usize) < nb) else {
        return Ok(None);
    };
    if ctx.mesh.element(parent).etype.0 != 706 {
        return Ok(None);
    }
    let dofs = ctx.solver_dofs().ok_or_else(|| SolverError::fatal(CALLER, "no DOF layout"))?;
    let (Some((fnodes, fedges)), Some(pedges), Some(pfaces)) =
        (dofs.boundary_face(b), dofs.element_edges(parent), dofs.element_faces(parent))
    else {
        return Err(SolverError::fatal(CALLER, format!("boundary element {} has no mesh face", b.0)));
    };
    let mut pslots = Vec::new();
    dofs.element_slots(parent, &mut pslots);
    // `-tri_face b:2 -quad_face b:4` of degree 2; `-quad_face b:2` of
    // degree 1.
    let edofs = basis.degree as usize;
    let face_dofs = |n: usize| match (basis.degree, n) {
        (2, 3) => 2,
        (2, _) => 4,
        (_, 3) => 0,
        _ => 2,
    };
    let mut slots = Vec::new();
    let fmap = edge_map(fnodes.len() as u16);
    for (j, g) in fedges.iter().enumerate() {
        let l = pedges
            .iter()
            .position(|(k, _)| k == g)
            .ok_or_else(|| SolverError::fatal(CALLER, "a face edge outside its parent"))?;
        // Face % EdgeIndexes(j) joins the face's nodes of its edge map.
        let [a, c] = fmap[j];
        let mut en = pedges[l].1;
        en.sort_unstable();
        let mut fe = [fnodes[a], fnodes[c]];
        fe.sort_unstable();
        if en != fe {
            return Err(SolverError::fatal(CALLER, "the face's edges are not in its edge map order"));
        }
        slots.extend_from_slice(&pslots[edofs * l..edofs * (l + 1)]);
    }
    let mut want = fnodes.clone();
    want.sort_unstable();
    let mut off = edofs * pedges.len();
    let mut found = false;
    for (_, nodes) in &pfaces {
        let mut have = nodes.clone();
        have.sort_unstable();
        let k = face_dofs(nodes.len());
        if have == want {
            slots.extend_from_slice(&pslots[off..off + k]);
            found = true;
            break;
        }
        off += k;
    }
    if !found {
        return Err(SolverError::fatal(CALLER, "a boundary face outside its parent"));
    }
    Ok(Some((parent, fnodes, slots)))
}

/// `LocalMatrixBC` on the face of boundary element `b` (`fnodes`, in the
/// face's order) of `parent`: a tetrahedron's triangle glued at the
/// parent's edge DOFs, or a prism's face at `slots`.
#[allow(clippy::too_many_arguments)]
fn local_matrix_bc(
    ctx: &mut SolverCtx<'_>,
    bc: &ParamMap,
    b: ElemId,
    parent: ElemId,
    fnodes: &[u32],
    face_slots: Option<Vec<u32>>,
    port: Option<&EigenPort>,
    o: &Opts,
) -> Result<(), SolverError> {
    let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let code = if fnodes.len() == 4 { 404 } else { 303 };
    let rule = rule(code, o.basis.degree)?;
    let pmat = ctx.body_params(parent).and_then(|bp| bp.material).cloned();
    let constant = |m: &ParamMap, k: &str| -> Result<Option<C>, SolverError> {
        let one = |k: &str| -> Result<Option<f64>, SolverError> {
            match m.get(k) {
                None => Ok(None),
                Some(Value::Real { data, rows, cols, .. }) if data.len() == 1 && *rows * *cols == 1 => Ok(Some(data[0])),
                Some(_) => Err(unsupported(format!("a non-constant material '{k}' at a boundary"))),
            }
        };
        let (re, im) = (one(k)?, one(&format!("{k} im"))?);
        Ok((re.is_some() || im.is_some()).then(|| C::new(re.unwrap_or(0.0), im.unwrap_or(0.0))))
    };
    let (mur, epsr) = match pmat.as_ref() {
        Some(m) => (
            constant(m, "relative reluctivity")?.unwrap_or(C::new(1.0, 0.0)),
            constant(m, "relative permittivity")?.unwrap_or(C::new(1.0, 0.0)),
        ),
        None => (C::new(1.0, 0.0), C::new(1.0, 0.0)),
    };
    let absorb = bc.logical("absorbing bc") == Some(true);
    if absorb && port.is_some() {
        return Err(SolverError::fatal(CALLER, "Boundary condition not uniquely defined!"));
    }
    let muinv = mur * o.mu0inv;
    let im = C::new(0.0, 1.0);
    let zero = C::new(0.0, 0.0);
    let nd = match &face_slots {
        Some(s) => s.len(),
        None => 3,
    };
    let mut stiff = vec![zero; nd * nd];
    let mut force = vec![zero; nd];
    let mut update = false;
    for t in 0..rule.len() {
        let pt = point(code, &xyz, fnodes, [rule.u[t], rule.v[t], rule.w[t]], o.basis)?;
        if pt.w.len() != nd {
            return Err(SolverError::fatal(CALLER, format!("{nd} face DOFs for {} edge basis functions", pt.w.len())));
        }
        let weight = pt.det * rule.s[t];
        let (bcoef, l) = if absorb {
            (im * o.rob0 * (epsr / mur).sqrt(), [zero; 3])
        } else if let Some(port) = port {
            port_load(port, &pt.w)
        } else {
            let bcoef = complex_at(ctx, Some(bc), "electric robin coefficient", b, fnodes, &pt.basis)?.unwrap_or(zero);
            let mag = complex3_at(ctx, Some(bc), "magnetic boundary load", b, fnodes, &pt.basis)?;
            let esc = complex3_at(ctx, Some(bc), "electric surface current", b, fnodes, &pt.basis)?;
            let tem = [zero; 3];
            let a = im * o.omega / muinv;
            (bcoef, std::array::from_fn(|c| mag[c] + tem[c] - a * esc[c]))
        };
        let ll = l[0].norm_sqr() + l[1].norm_sqr() + l[2].norm_sqr();
        if bcoef.norm() < AEPS && ll.abs() < AEPS {
            continue;
        }
        update = true;
        for i in 0..nd {
            force[i] -= muinv * cdot(&l, &pt.w[i]) * weight;
            for j in 0..nd {
                stiff[i * nd + j] -= muinv * bcoef * dot3(&pt.w[i], &pt.w[j]) * weight;
            }
        }
    }
    if !update {
        return Ok(());
    }
    let slots = match face_slots {
        Some(s) => s,
        None => tetra_face_slots(ctx, parent, fnodes, nd)?,
    };
    if let Some(damp) = o.prec {
        let p: Vec<C> = if o.mass_proportional || o.curl_curl_prec {
            stiff.clone()
        } else {
            stiff.iter().map(|&s| damp * s + s).collect()
        };
        ctx.update_global_prec(&to_real(&p, &vec![zero; nd], nd), &slots)?;
    }
    ctx.update_global_equations(&to_real(&stiff, &force, nd), &slots)?;
    Ok(())
}

/// The slots of a tetrahedron's boundary triangle: the face's edges at the
/// parent's edge DOFs.
fn tetra_face_slots(ctx: &SolverCtx<'_>, parent: ElemId, fnodes: &[u32], nd: usize) -> Result<Vec<u32>, SolverError> {
    let pnodes = ctx.mesh.element(parent).nodes.to_vec();
    let mut pslots = Vec::new();
    ctx.element_slots(parent, &mut pslots);
    let emap = edge_map(5);
    let mut slots = Vec::with_capacity(nd);
    for &[a, c] in edge_map(3) {
        let (na, nc) = (fnodes[a], fnodes[c]);
        let l = emap
            .iter()
            .position(|&[i, j]| (pnodes[i] == na && pnodes[j] == nc) || (pnodes[i] == nc && pnodes[j] == na))
            .ok_or_else(|| SolverError::fatal(CALLER, "a face edge outside its parent"))?;
        slots.push(pslots[l]);
    }
    Ok(slots)
}

struct CalcFields;

/// One computed field: its nodal and elemental variables and component
/// count (`m`, re and im).
struct Field {
    nodal: Option<elmer_solver::VarId>,
    elem: Option<elmer_solver::VarId>,
    m: usize,
}

impl Solver for CalcFields {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let sp = ctx.params().clone();
        let soln = sp
            .integer("primary solver index")
            .filter(|&s| s > 0)
            .ok_or_else(|| SolverError::fatal(CALC_CALLER, "We should know > Primary Solver Index <"))? as usize;
        let psp = ctx.sim.model.solvers.get(soln - 1).cloned().ok_or_else(|| SolverError::fatal(CALC_CALLER, "no primary solver"))?;
        if sp.get("potential variable").is_some() {
            return Err(SolverError::Unsupported(format!("{CALC_CALLER}: 'Potential Variable'")));
        }
        for k in ["average within materials", "discontinuous galerkin", "calculate electric potential"] {
            if sp.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("{CALC_CALLER}: '{k}'")));
            }
        }
        let (piola, second, degree) = style(&psp);
        if !piola || second || degree > 2 || with_ndofs(&psp) {
            return Err(SolverError::Unsupported(format!("{CALC_CALLER}: other than the first- and second-order Piola bases")));
        }
        // ElementInfo(..., USolver = pSolver): the primary solver's style.
        let basis = Basis { degree, gradient: gradient(&psp) };
        let pix = ctx
            .sim
            .slots
            .iter()
            .position(|s| s.id == soln)
            .ok_or_else(|| SolverError::fatal(CALC_CALLER, "primary solver slot not found"))?;
        let pvar = ctx.sim.slots[pix].variable.ok_or_else(|| SolverError::fatal(CALC_CALLER, "no potential variable"))?;
        if ctx.sim.vars.by_id(pvar).dofs != 2 {
            return Err(SolverError::fatal(CALC_CALLER, format!("Primary variable should have 2 dofs: {}", ctx.sim.vars.by_id(pvar).dofs)));
        }
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let first = active.first().copied().ok_or_else(|| SolverError::fatal(CALC_CALLER, "no active elements"))?;
        let omega = crate::calcfields2d::angular_frequency(ctx, &psp, first)?
            .ok_or_else(|| SolverError::fatal(CALC_CALLER, "Harmonic wave equation requires angular frequency!"))?;
        let (mu0inv, eps0) = vacuum(ctx);
        let var = |name: &str| ctx.sim.vars.id(name);
        let fields = [
            Field { nodal: var("magnetic flux density"), elem: var("magnetic flux density e"), m: 6 },
            Field { nodal: var("magnetic field strength"), elem: var("magnetic field strength e"), m: 6 },
            Field { nodal: var("electric field"), elem: var("electric field e"), m: 6 },
            Field { nodal: var("poynting vector"), elem: var("poynting vector e"), m: 6 },
            Field { nodal: var("div poynting vector"), elem: var("div poynting vector e"), m: 2 },
            Field { nodal: var("joule heating"), elem: var("joule heating e"), m: 2 },
        ];
        let nfields: usize = fields.iter().filter(|f| f.nodal.is_some()).map(|f| f.m).sum();
        let efields: usize = fields.iter().filter(|f| f.elem.is_some()).map(|f| f.m).sum();
        let nodal_fields = nfields > 0;
        let elemental = efields > 0;
        // FORCE's columns: each field computed, nodal or elemental.
        let nf: usize = fields.iter().filter(|f| f.nodal.is_some() || f.elem.is_some()).map(|f| f.m).sum();

        // `Calculate Energy Functional`: x . (A x) of the primary system.
        if sp.logical("calculate energy functional") == Some(true) {
            if ctx.comm.size() > 1 {
                return Err(SolverError::Unsupported(format!("{CALC_CALLER}: the Energy Functional in parallel")));
            }
            let xx = ctx.sim.vars.by_id(pvar).values.to_vec();
            let sys = ctx.sim.slots[pix].system.as_ref().ok_or_else(|| SolverError::fatal(CALC_CALLER, "the primary solver has no matrix"))?;
            let mut tv = vec![0.0; sys.matrix.nrows];
            // MatrixVectorMultiply (VectorHelmholtz.F90:1821), `A % ndeg` 2:
            // the real and the imaginary columns in a partial sum each.
            elmer_solver::crs_matrix_vector_multiply(&sys.matrix, 2, &xx[..sys.matrix.ncols], &mut tv);
            let (mut re, mut im) = (0.0, 0.0);
            for i in 0..xx.len() / 2 {
                re = re + xx[2 * i] * tv[2 * i] - xx[2 * i + 1] * tv[2 * i + 1];
                im = im + xx[2 * i] * tv[2 * i + 1] + xx[2 * i + 1] * tv[2 * i];
            }
            ctx.info(CALC_CALLER, &format!("Energy Functional value: {re} {im}"), 4);
            let sim = &mut ctx.sim.model.simulation;
            elmer_solver::results::add_result(sim, "res: Energy Functional", re);
            elmer_solver::results::add_result(sim, "res: Energy Functional im", im);
        }

        ctx.default_initialize()?;
        let n_rows = ctx.system().map_or(0, |s| s.rhs.len());
        let mut gforce = if nodal_fields { vec![vec![0.0; n_rows]; nf] } else { Vec::new() };
        let (mut energy, mut energy_im) = (0.0, 0.0);
        let im = C::new(0.0, 1.0);
        let zero = C::new(0.0, 0.0);
        let mut pslots = Vec::new();
        let mut slots = Vec::new();
        for &e in &active {
            let el = ctx.mesh.element(e);
            let code = el.etype.0;
            let nodes = el.nodes.to_vec();
            let n = nodes.len();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            {
                let d = ctx.sim.slot_dofs(pix).ok_or_else(|| SolverError::fatal(CALC_CALLER, "the potential has no DOF layout"))?;
                d.element_slots(e, &mut pslots);
            }
            let pv = ctx.sim.vars.by_id(pvar);
            let sol: Vec<C> = pslots
                .iter()
                .map(|&s| if s == NO_DOF { zero } else { C::new(pv.values[2 * s as usize], pv.values[2 * s as usize + 1]) })
                .collect();
            let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALC_CALLER, format!("element {} has no body", e.0)))?;
            let (material, body_force) = (bp.material, bp.body_force);
            let rule = rule(code, basis.degree)?;
            let mut mass = vec![0.0; n * n];
            let mut force = vec![vec![0.0; n]; nf.max(1)];
            for t in 0..rule.len() {
                let pt = point(code, &xyz, &nodes, [rule.u[t], rule.v[t], rule.w[t]], basis)?;
                let nd = pt.w.len().min(sol.len());
                let mut b = [zero; 3];
                let mut ef = [zero; 3];
                for c in 0..3 {
                    let (mut rr, mut ri, mut wr, mut wi) = (0.0, 0.0, 0.0, 0.0);
                    for k in 0..nd {
                        rr += sol[k].re * pt.curl[k][c];
                        ri += sol[k].im * pt.curl[k][c];
                        wr += sol[k].re * pt.w[k][c];
                        wi += sol[k].im * pt.w[k][c];
                    }
                    b[c] = C::new(ri / omega, rr / -omega);
                    ef[c] = C::new(wr, wi);
                }
                let j = complex3_at(ctx, body_force, "current density", e, &nodes, &pt.basis)?;
                let r = match complex_at(ctx, material, "relative reluctivity", e, &nodes, &pt.basis)? {
                    Some(r) => r * mu0inv,
                    None => C::new(mu0inv, 0.0),
                };
                let h: [C; 3] = std::array::from_fn(|c| r * b[c]);
                let pr = match complex_at(ctx, material, "relative permittivity", e, &nodes, &pt.basis)? {
                    Some(p) => eps0 * p,
                    None => C::new(eps0, 0.0),
                };
                let hc: [C; 3] = std::array::from_fn(|c| h[c].conj());
                let exhc = [
                    ef[1] * hc[2] - ef[2] * hc[1],
                    -ef[0] * hc[2] + ef[2] * hc[0],
                    ef[0] * hc[1] - ef[1] * hc[0],
                ];
                let edotj = ef[0] * j[0].conj() + ef[1] * j[1].conj() + ef[2] * j[2].conj();
                let bh = b[0] * hc[0] + b[1] * hc[1] + b[2] * hc[2];
                let ee = ef[0] * (pr * ef[0]).conj() + ef[1] * (pr * ef[1]).conj() + ef[2] * (pr * ef[2]).conj();
                let div_s = 0.5 * (im * omega * (bh + ee) - edotj);
                let s = rule.s[t] * pt.det;
                energy += div_s.re * s;
                energy_im += div_s.im * s;
                for p in 0..n {
                    for q in 0..n {
                        mass[p * n + q] += s * pt.basis[p] * pt.basis[q];
                    }
                    let mut k = 0;
                    let mut put = |v: f64, f: &mut Vec<Vec<f64>>| {
                        f[k][p] += v * pt.basis[p];
                        k += 1;
                    };
                    if fields[0].nodal.is_some() || fields[0].elem.is_some() {
                        for z in &b {
                            put(s * z.re, &mut force);
                        }
                        for z in &b {
                            put(s * z.im, &mut force);
                        }
                    }
                    if fields[1].nodal.is_some() || fields[1].elem.is_some() {
                        for z in &h {
                            put(s * z.re, &mut force);
                        }
                        for z in &h {
                            put(s * z.im, &mut force);
                        }
                    }
                    if fields[2].nodal.is_some() || fields[2].elem.is_some() {
                        for z in &ef {
                            put(s * z.re, &mut force);
                        }
                        for z in &ef {
                            put(s * z.im, &mut force);
                        }
                    }
                    if fields[3].nodal.is_some() || fields[3].elem.is_some() {
                        for z in &exhc {
                            put(0.5 * s * z.re, &mut force);
                        }
                        for z in &exhc {
                            put(0.5 * s * z.im, &mut force);
                        }
                    }
                    if fields[4].nodal.is_some() || fields[4].elem.is_some() {
                        put(s * div_s.re, &mut force);
                        put(s * div_s.im, &mut force);
                        put(0.5 * s * edotj.re, &mut force);
                        put(0.5 * s * edotj.im, &mut force);
                    }
                }
            }
            if nodal_fields {
                let ls = LocalSystem { n, stiff: mass.clone(), mass: None, damp: None, force: force[0].clone() };
                ctx.default_update(&ls, e)?;
                ctx.element_slots(e, &mut slots);
                for (g, f) in gforce.iter_mut().zip(&force) {
                    for (p, &s) in slots.iter().enumerate() {
                        if s != NO_DOF {
                            g[s as usize] += f[p];
                        }
                    }
                }
            }
            if elemental {
                // Column-major for LUDecomp; the mass matrix is symmetric.
                let mut a = mass.clone();
                let mut pivot = vec![0usize; n];
                if !crate::calcfields2d::lu_decomp(&mut a, n, &mut pivot) {
                    return Err(SolverError::fatal(CALC_CALLER, "LU-decomposition fails"));
                }
                let dg = ctx.sim.ensure_dg_indexes(ctx.mesh).index[e.0 as usize].clone();
                let mut dofs = 0;
                for f in &fields {
                    let Some(v) = f.elem else { continue };
                    let var = ctx.sim.vars.by_id_mut(v);
                    let perm = var.perm.clone().ok_or_else(|| SolverError::fatal(CALC_CALLER, "a DG field without a permutation"))?;
                    let ind: Vec<u32> = dg.iter().map(|&d| if d == NO_DOF { NO_DOF } else { perm[d as usize] }).collect();
                    for i in 0..f.m {
                        let mut x = force[dofs].clone();
                        dofs += 1;
                        crate::calcfields2d::lu_solve(n, &a, &mut x, &pivot);
                        for (q, &r) in ind.iter().enumerate() {
                            if r != NO_DOF {
                                var.values[var.dofs * r as usize + i] = x[q];
                            }
                        }
                    }
                    var.values_changed = true;
                }
            }
        }
        if nodal_fields {
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            // GlobalSol: each component from a zero guess.
            let mut dofs = 0;
            for f in &fields {
                if f.nodal.is_none() {
                    if f.elem.is_some() {
                        dofs += f.m;
                    }
                    continue;
                }
                let id = f.nodal.expect("checked");
                for i in 0..f.m {
                    let g = std::mem::take(&mut gforce[dofs]);
                    dofs += 1;
                    if let Some(sys) = ctx.system_mut() {
                        sys.rhs = g;
                    }
                    if let Some(v) = ctx.primary_mut() {
                        v.values.fill(0.0);
                    }
                    ctx.default_solve()?;
                    let x = ctx.primary().map(|v| v.values.to_vec()).unwrap_or_default();
                    let fv = ctx.sim.vars.by_id_mut(id);
                    for (k, xk) in x.iter().enumerate() {
                        if f.m * k + i < fv.values.len() {
                            fv.values[f.m * k + i] = *xk;
                        }
                    }
                    fv.values_changed = true;
                }
            }
        }
        ctx.info(CALC_CALLER, &format!("(Electro) Integral of Divergence of Poynting Vector: {energy} {energy_im}"), 4);
        let sim = &mut ctx.sim.model.simulation;
        elmer_solver::results::add_result(sim, "res: Integral of Div Poynting Vector", energy);
        elmer_solver::results::add_result(sim, "res: Integral of Div Poynting Vector im", energy_im);
        if sp.logical("show angular frequency") == Some(true) {
            elmer_solver::results::add_result(&mut ctx.sim.model.simulation, "res: Angular Frequency", omega);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `B = i Beta`; `L = 2 B SUM(f(p) W(p))`, and zero for a passive port.
    #[test]
    fn the_eigenmode_port_load_is_twice_b_times_the_mode() {
        let w = [[1.0, 0.0, 2.0], [0.0, 3.0, 0.0]];
        let f = vec![C::new(1.0, 2.0), C::new(-1.0, 0.5)];
        let (b, l) = port_load(&EigenPort { beta: 3.0, eigenf: Some(f) }, &w);
        assert_eq!(b, C::new(0.0, 3.0));
        // SUM(f W) = (1+2i, -3+1.5i, 2+4i); times 2B = 6i.
        assert_eq!(l, [C::new(-12.0, 6.0), C::new(-9.0, -18.0), C::new(-24.0, 12.0)]);
        let (b, l) = port_load(&EigenPort { beta: 3.0, eigenf: None }, &w);
        assert_eq!(b, C::new(0.0, 3.0));
        assert!(l.iter().all(|x| *x == C::new(0.0, 0.0)));
    }
}
