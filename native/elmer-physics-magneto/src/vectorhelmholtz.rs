//! `VectorHelmholtzSolver` and `VectorHelmholtzCalcFields`
//! (`fem/src/modules/VectorHelmholtz.F90`): the time-harmonic electric
//! field `E` (`E[E re:1 E im:1]`, `Linear System Complex`) of
//!
//! ```text
//!   curl(mu^-1 curl E) - i omega sigma E - omega^2 eps E = i omega J
//! ```
//!
//! on the first-order Piola-transformed edge basis of tetrahedra
//! (`Element = "n:0 e:1 ..."` of `_Init0`), of the first kind or the
//! second (`Second Kind Basis`, `"n:0 e:2"`), or the lowest-order basis
//! without the Piola transform (`GetEdgeBasis`, `Element = "n:0 e:1"`) of
//! tetrahedra and bricks, with the Robin, magnetic
//! boundary load, surface current and absorbing conditions of
//! `LocalMatrixBC`, and the damped preconditioning matrix (`Linear System
//! Preconditioning Damp Coefficient`, `Mass-proportional Damping`, or
//! `Curl-Curl Preconditioning`) that `DefaultUpdatePrec` assembles for the
//! ILU of `A % PrecValues`.
//!
//! `LocalMatrixBC` assembles on `Mesh % Faces(k)`: the boundary triangle
//! or quadrilateral in the node order of its parent's face map
//! (`FindMeshFaces3D`), whose edge DOFs are the parent's.
//!
//! CalcFields projects `B`, `H`, `E`, the Poynting vector, its divergence
//! and the Joule heating onto the nodal basis (one solve per component,
//! `GlobalSol`) and onto each element (`LocalSol`), and sums the `Energy
//! Functional` and the integral of the divergence of the Poynting vector.
//!
//! `Constraint Modes Analysis` (or `Calculate S Matrix`) computes the S
//! matrix with the library's EM-wave constraint modes over the `Run
//! Control` loop: `_Init0` adds their keywords, and [`boundary_wave_flux`]
//! is `BoundaryWaveFlux` of `LumpingUtils` on this basis. `<var> re {e}` and
//! `<var> im {e}` are Dirichlet values of the edge DOFs (`DefaultDirichletBCs`,
//! without the Piola transform, or zeros on the second-kind basis).
//!
//! Serial only (a complex system is refused in parallel). Refused: other
//! element types and bases, the gauge and scalar-potential options,
//! eigen analysis, ports, AMS preconditioners, thin sheets,
//! good conductors, TEM potentials, dipole loads, `{e}` Dirichlet values
//! on the first-kind Piola basis, nonzero on the second-kind one or with a
//! preconditioning matrix, nonlinear iterations and the electric potential.

use elmer_core::{ElemId, ElementType, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe_hp::edge::edge_element_info_nodal;
use elmer_fe_hp::edge_second_linear::{edge_element_info_second_linear, EDGE_DOFS as SECOND_EDGE_DOFS};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, WaveFlux};
use num_complex::Complex64 as C;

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

/// `EdgeElementStyle`: (Piola, second kind, degree).
fn style(p: &ParamMap) -> (bool, bool, u8) {
    let quadratic = p.logical("quadratic approximation") == Some(true);
    let second = p.logical("second kind basis") == Some(true);
    let piola = p.logical("use piola transform") == Some(true) || quadratic || second;
    (piola, second, if quadratic { 2 } else { 1 })
}

/// The first-order edge basis `EdgeElementStyle` picks.
#[derive(Clone, Copy)]
struct Basis {
    /// `PiolaVersion`.
    piola: bool,
    /// `SecondFamily` (with the Piola transform always).
    second: bool,
}

impl Basis {
    fn of(p: &ParamMap) -> Self {
        let (piola, second, _) = style(p);
        Basis { piola, second }
    }

    /// `EDOFs`, the DOFs of one edge.
    fn edge_dofs(self) -> usize {
        if self.second {
            SECOND_EDGE_DOFS
        } else {
            1
        }
    }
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
    // VectorHelmholtz.F90:133-158: the S matrix by the library's constraint
    // modes (the BCs' `S Matrix Port` is [`init_model`]'s).
    if p.logical("calculate s matrix") == Some(true) {
        add_new(p, "Constraint Modes Analysis", Value::Logical(true));
    }
    if p.logical("constraint modes analysis") == Some(true) {
        for k in ["Constraint Modes Constant Matrix", "Constraint Modes Lumped", "Constraint Modes Fluxes", "Constraint Modes EM Wave"] {
            add_new(p, k, Value::Logical(true));
        }
        match p.0.remove("s matrix filename") {
            Some(v) => {
                p.insert("Constraint Modes Matrix Filename", v);
            }
            None => add_new(p, "Constraint Modes Matrix Filename", Value::Str("SMatrix.dat".into())),
        }
        if let Some(v) = p.0.remove("s matrix symmetric") {
            p.insert("Constraint Modes Fluxes Symmetric", v);
        }
    }
    // AddEquationBasics: `Variable Output = False` (and the loads, which
    // follow it) stays out of the result files.
    if p.logical("variable output") == Some(false) {
        if let Some(v) = p.string("variable").filter(|v| !v.contains("-nooutput")).map(|v| format!("-nooutput {v}")) {
            p.insert("Variable", Value::Str(v));
        }
    }
    // _Init: `ListCheckPrefix(..., 'Linear System Preconditioning Damp
    // Coefficient')`.
    if p.0.keys().any(|k| k.starts_with("linear system preconditioning damp coefficient")) {
        add_new(p, "Allocate Preconditioning Matrix", Value::Logical(true));
    }
}

/// [`init_section`] of solver section `i` and the model-wide part of
/// `_Init0`: with `Constraint Modes Analysis` each BC's `S Matrix Port` is
/// its `Constraint Mode` (`ListRenameAllBC`).
pub fn init_model(model: &mut elmer_solver::Model, i: usize) {
    init_section(&mut model.solvers[i]);
    if model.solvers[i].logical("constraint modes analysis") == Some(true) {
        for bc in &mut model.boundary_conditions {
            if let Some(v) = bc.0.remove("s matrix port") {
                bc.insert("Constraint Mode", v);
            }
        }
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

/// `EdgeElementGaussPoints(family, PiolaVersion=.TRUE., 1)`: the 3-point
/// triangle and the 4-point tetrahedron on the p-reference elements.
fn rule(code: u16) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    let fatal = |e: elmer_fe::FeError| SolverError::fatal(CALLER, e.to_string());
    match code {
        303 => {
            let mut p = elmer_fe::quadrature::gauss_points_triangle(3).map_err(fatal)?;
            let sqrt3 = 3.0f64.sqrt();
            for i in 0..p.len() {
                let (uq, vq, sq) = (p.u[i], p.v[i], p.s[i]);
                p.u[i] = -1.0 + 2.0 * uq + vq;
                p.v[i] = sqrt3 * vq;
                p.s[i] = sqrt3 * 2.0 * sq;
            }
            Ok(p)
        }
        504 => {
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

/// `ElementInfo(..., EdgeBasis, RotBasis, USolver)` of a first-order
/// Piola basis: the edge basis, its curl, the nodal basis and `detJ`.
struct Point {
    w: Vec<[f64; 3]>,
    curl: Vec<[f64; 3]>,
    basis: Vec<f64>,
    det: f64,
}

fn point(code: u16, second: bool, xyz: &[[f64; 3]], nodes: &[u32], uvw: [f64; 3]) -> Result<Point, SolverError> {
    let gindex: Vec<i64> = nodes.iter().map(|&k| k as i64 + 1).collect();
    let info = if second {
        edge_element_info_second_linear(ElementType(code), xyz, &gindex, uvw, 3)
    } else {
        edge_element_info_nodal(ElementType(code), xyz, &gindex, uvw, 1, 3)
    };
    let (ev, basis, _) = info.map_err(|m| SolverError::fatal(CALLER, m))?;
    Ok(Point { w: ev.edge[..ev.dofs].to_vec(), curl: ev.curl[..ev.dofs].to_vec(), basis, det: ev.det })
}

/// `GaussPoints(Element, PReferenceElement=PiolaVersion, EdgeBasisDegree=1)`:
/// [`rule`] with the Piola transform, else `EdgeElementGaussPoints` on the
/// standard reference element (Integration.F90:3358), the counts of
/// [`crate::local::edge_rule`].
fn rule_for(code: u16, piola: bool) -> Result<elmer_fe::quadrature::GaussRule, SolverError> {
    if piola {
        return rule(code);
    }
    crate::local::edge_rule(code).map_err(|e| unsupported(e.to_string()))
}

/// `ElementInfo(..., EdgeBasis, RotBasis, USolver)`: [`point`] with the
/// Piola transform, else the nodal metric and `GetEdgeBasis`.
fn point_for(code: u16, b: Basis, xyz: &[[f64; 3]], nodes: &[u32], uvw: [f64; 3]) -> Result<Point, SolverError> {
    if b.piola {
        return point(code, b.second, xyz, nodes, uvw);
    }
    let gindex: Vec<i64> = nodes.iter().map(|&k| k as i64 + 1).collect();
    let mut status = elmer_fe::metric::MetricStatus::default();
    let pt = crate::local::eval_point(code, xyz, &gindex, uvw, &mut status).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let ne = edge_map(code / 100).len();
    Ok(Point { w: pt.w[..ne].to_vec(), curl: pt.curl[..ne].to_vec(), basis: pt.basis, det: pt.det_j })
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
    const TETRA_FACES: [&[usize]; 4] = [&[0, 1, 2], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]];
    // `BrickFaceMap(:, 1:4)`.
    const BRICK_FACES: [&[usize]; 6] =
        [&[0, 1, 2, 3], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]];
    let el = ctx.mesh.element(b);
    let nb = ctx.mesh.n_bulk();
    let parent = el.parents.iter().flatten().copied().filter(|p| (p.0 as usize) < nb).min_by_key(|p| p.0)?;
    let pel = ctx.mesh.element(parent);
    let faces: &[&[usize]] = match pel.etype.0 {
        504 => &TETRA_FACES,
        808 => &BRICK_FACES,
        _ => return None,
    };
    let mut own = el.nodes.to_vec();
    own.sort_unstable();
    faces.iter().find_map(|f| {
        let nodes: Vec<u32> = f.iter().map(|&i| pel.nodes[i]).collect();
        let mut sorted = nodes.clone();
        sorted.sort_unstable();
        (sorted == own).then_some((parent, nodes))
    })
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
    "quadratic approximation",
];

const REFUSED_BC: &[&str] = &[
    "port ",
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
    for k in ["prec solvers", "dipole coordinates", "circulation bc"] {
        if sp.get(k).is_some() {
            return Err(unsupported(format!("'{k}'")));
        }
    }
    if sp.string("linear system preconditioning").is_some_and(|s| elmer_core::normalize_key(s) == "auxiliary space solver") {
        return Err(unsupported("the auxiliary space solver"));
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
        // `<var> re {e}` and `<var> im {e}`: DefaultDirichletBCs of the
        // edge DOFs of the lowest-order basis ([`edge_dirichlet`]); a second
        // DefaultDirichletBCs puts them on `A % PrecValues` too.
        if let Some(var) = sp.string("variable").map(dirichlet_name) {
            let prec = sp.0.keys().any(|k| k.starts_with("linear system preconditioning damp coefficient"))
                || sp.logical("curl-curl preconditioning") == Some(true);
            for c in ["re", "im"] {
                let name = format!("{var} {c}");
                for key in bc.0.keys().filter(|k| k.starts_with(&name)) {
                    if !key.starts_with(&format!("{name} {{e}}")) {
                        return Err(unsupported(format!("Dirichlet conditions on '{key}'")));
                    }
                    let b = Basis::of(sp);
                    if b.piola && !b.second {
                        return Err(unsupported(format!("'{key}' with the first-kind Piola basis")));
                    }
                    if prec {
                        return Err(unsupported(format!("'{key}' with a preconditioning matrix")));
                    }
                }
            }
        }
    }
    Ok(())
}

/// The variable's name as its BC keywords spell it.
fn dirichlet_name(v: &str) -> String {
    let v = v.trim_start_matches("-nooutput").trim();
    v.split('[').next().unwrap_or(v).trim().to_ascii_lowercase()
}

/// `DefaultDirichletBCs` of `<var> re {e}` (even rows) and `<var> im {e}`
/// (odd rows) on the edge DOFs of the lowest-order basis, or zeros on
/// both DOFs of each edge of the second-kind basis.
fn edge_dirichlet(ctx: &SolverCtx<'_>, sp: &ParamMap) -> Result<Vec<(u32, f64)>, SolverError> {
    let Some(var) = sp.string("variable").map(dirichlet_name) else { return Ok(Vec::new()) };
    let second = Basis::of(sp).second;
    let mut fixed = Vec::new();
    for (k, c) in [(0u32, "re"), (1, "im")] {
        let name = format!("{var} {c}");
        let f = if second { second_edge_dirichlet(ctx, &name)? } else { crate::piola::edge_dirichlet(ctx, &name, 0, &|_| 0)? };
        fixed.extend(f.into_iter().map(|(s, v)| (2 * s + k, v)));
    }
    Ok(fixed)
}

/// `DefaultDirichletBCs` (DefUtils.F90:6700-6858) of `<name> {e}` on the
/// second-kind basis: both DOFs of every edge of the boundary face, for a
/// constant zero, whose `VectorElementEdgeDOFs` are zero. Other values are
/// refused.
fn second_edge_dirichlet(ctx: &SolverCtx<'_>, name: &str) -> Result<Vec<(u32, f64)>, SolverError> {
    let prefix = format!("{name} {{e}}");
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    let active: std::collections::HashSet<u32> = ctx.active_elements().map(|e| e.0).collect();
    let mut fixed = Vec::new();
    for b in boundary {
        let Some(bc) = ctx.bc_params(b) else { continue };
        let mut given = false;
        for key in bc.0.keys().filter(|k| k.starts_with(&prefix)) {
            match crate::material::const_real(bc, key) {
                Ok(Some(v)) if v == 0.0 => given = true,
                _ => return Err(unsupported(format!("a nonzero '{key}' on the second-kind basis"))),
            }
        }
        if !given {
            continue;
        }
        if bc.0.keys().any(|k| k.ends_with(" condition") && k.strip_suffix(" condition").is_some_and(|v| name.starts_with(&format!("{v} ")))) {
            return Err(unsupported(format!("'{prefix}' with a condition")));
        }
        let fam = ctx.mesh.element(b).etype.0 / 100;
        if fam != 3 {
            return Err(unsupported(format!("'{prefix}' of the second-kind basis on elements of family {fam}")));
        }
        let Some((parent, fnodes)) = face_of(ctx, b) else {
            return Err(unsupported(format!("'{prefix}' on boundary element {} outside the tetrahedra", b.0)));
        };
        if !active.contains(&parent.0) {
            return Err(unsupported(format!("'{prefix}' on boundary element {} of an inactive element", b.0)));
        }
        let slots = face_slots(ctx, parent, &fnodes, 303, SECOND_EDGE_DOFS)?;
        fixed.extend(slots.into_iter().filter(|&s| s != NO_DOF).map(|s| (s, 0.0)));
    }
    Ok(fixed)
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
        let o = Opts {
            basis: Basis::of(&sp),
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
        let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
        for b in boundary {
            let Some(bc) = ctx.bc_params(b).cloned() else { continue };
            match ctx.mesh.element(b).etype.0 / 100 {
                1 => continue,
                3 | 4 => {}
                c => return Err(unsupported(format!("boundary conditions on elements of family {c}"))),
            }
            let Some((parent, fnodes)) = face_of(ctx, b) else {
                return Err(unsupported(format!("boundary element {} outside the tetrahedra and bricks", b.0)));
            };
            if !active_set.contains(&parent.0) {
                continue;
            }
            local_matrix_bc(ctx, &bc, b, parent, &fnodes, &o)?;
        }
        ctx.default_finish_boundary_assembly()?;
        let fixed = edge_dirichlet(ctx, &sp)?;
        ctx.default_dirichlet_after(&fixed)?;
        ctx.set_wave_flux(boundary_wave_flux);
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
    let rule = rule_for(code, o.basis.piola)?;
    let zero = C::new(0.0, 0.0);
    let mut stiff = vec![zero; nd * nd];
    let mut mass = vec![zero; nd * nd];
    let mut curl_mat = vec![zero; nd * nd];
    let mut force = vec![zero; nd];
    let im = C::new(0.0, 1.0);
    for t in 0..rule.len() {
        let pt = point_for(code, o.basis, &xyz, &nodes, [rule.u[t], rule.v[t], rule.w[t]])?;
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

/// `LocalMatrixBC` on the face of boundary triangle or quadrilateral `b`
/// (`fnodes`, in the face's order) of tetrahedron or brick `parent`, glued
/// at the parent's edge DOFs.
fn local_matrix_bc(ctx: &mut SolverCtx<'_>, bc: &ParamMap, b: ElemId, parent: ElemId, fnodes: &[u32], o: &Opts) -> Result<(), SolverError> {
    let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let fcode: u16 = if fnodes.len() == 4 { 404 } else { 303 };
    let rule = rule_for(fcode, o.basis.piola)?;
    let (mur, epsr) = parent_material(ctx, parent)?;
    let absorb = bc.logical("absorbing bc") == Some(true);
    let muinv = mur * o.mu0inv;
    let im = C::new(0.0, 1.0);
    let zero = C::new(0.0, 0.0);
    let nd = o.basis.edge_dofs() * edge_map(fcode / 100).len();
    let mut stiff = vec![zero; nd * nd];
    let mut force = vec![zero; nd];
    let mut update = false;
    for t in 0..rule.len() {
        let pt = point_for(fcode, o.basis, &xyz, fnodes, [rule.u[t], rule.v[t], rule.w[t]])?;
        let weight = pt.det * rule.s[t];
        let (bcoef, l) = if absorb {
            (im * o.rob0 * (epsr / mur).sqrt(), [zero; 3])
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
    let slots = face_slots(ctx, parent, fnodes, fcode, o.basis.edge_dofs())?;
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

/// The parent's `Relative Reluctivity` and `Relative Permittivity` (both
/// 1 when not given), which a boundary integral reads at its own Gauss
/// points: constants only.
fn parent_material(ctx: &SolverCtx<'_>, parent: ElemId) -> Result<(C, C), SolverError> {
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
    Ok(match pmat.as_ref() {
        Some(m) => (
            constant(m, "relative reluctivity")?.unwrap_or(C::new(1.0, 0.0)),
            constant(m, "relative permittivity")?.unwrap_or(C::new(1.0, 0.0)),
        ),
        None => (C::new(1.0, 0.0), C::new(1.0, 0.0)),
    })
}

/// The edge DOFs of face `fnodes` (`fcode`): its edges at the parent's
/// edge DOFs (`edofs` per edge), in the face's edge order.
fn face_slots(ctx: &SolverCtx<'_>, parent: ElemId, fnodes: &[u32], fcode: u16, edofs: usize) -> Result<Vec<u32>, SolverError> {
    let pnodes = ctx.mesh.element(parent).nodes.to_vec();
    let mut pslots = Vec::new();
    ctx.element_slots(parent, &mut pslots);
    let emap = edge_map(ctx.mesh.element(parent).etype.0 / 100);
    let mut slots = Vec::with_capacity(4 * edofs);
    for &[a, c] in edge_map(fcode / 100) {
        let (na, nc) = (fnodes[a], fnodes[c]);
        let l = emap
            .iter()
            .position(|&[i, j]| (pnodes[i] == na && pnodes[j] == nc) || (pnodes[i] == nc && pnodes[j] == na))
            .ok_or_else(|| SolverError::fatal(CALLER, "a face edge outside its parent"))?;
        slots.extend_from_slice(&pslots[edofs * l..edofs * (l + 1)]);
    }
    Ok(slots)
}

/// `BoundaryWaveFlux` (LumpingUtils.F90:1802-1931) with `LocalIntegBC_E`
/// (:1936-2119), the `EMWaveFluxes` reduction of the `Constraint Modes EM
/// Wave` S matrix: over the faces (`Mesh % Faces`) of the boundary elements
/// of the BCs `masters`, at the Gauss points of the edge basis,
///
/// ```text
///   int_el   = sum w e . conj(L)      OutFlux
///   int_norm = sum w |L . conj(L)|    InFlux
///   trans    = sum w B / omega        PortImp = 1 / trans
/// ```
///
/// with `B` and `L` of `LocalMatrixBC` (the Robin coefficient, or the
/// absorbing one, and the magnetic load less `i omega / mu` times the
/// surface current), `L` divided by `2 B`. Ports (`ElectricPortModel`'s
/// `GotPort`), TEM potentials and the Gauss law (`LocalIntegBC_AV`) are
/// refused with the solver; `PortBC` is unused on this path. Each call
/// prints Elmer's `LumpedCurr e:` line.
fn boundary_wave_flux(ctx: &SolverCtx<'_>, masters: &[usize], _port_bc: bool) -> Result<WaveFlux, SolverError> {
    const FLUX: &str = "BoundaryWaveFlux";
    let sp = ctx.params();
    let names: Vec<String> = masters.iter().map(|&m| m.to_string()).collect();
    ctx.info(FLUX, &format!("Performing reduction for BCs: {}", names.join(" ")), 10);
    let nbulk = ctx.mesh.n_bulk();
    let first = ctx.active_elements().find(|e| (e.0 as usize) < nbulk).ok_or_else(|| SolverError::fatal(FLUX, "no active elements"))?;
    let omega = crate::calcfields2d::angular_frequency(ctx, sp, first)?.ok_or_else(|| SolverError::fatal(FLUX, "We need angular frequency!"))?;
    let var = ctx.primary().ok_or_else(|| SolverError::fatal(FLUX, "solver has no variable"))?;
    if var.dofs != 2 {
        return Err(SolverError::fatal(FLUX, "Invalid number of components for vector potential!"));
    }
    let values = var.values;
    let basis = Basis::of(sp);
    let (mu0inv, eps0) = vacuum(ctx);
    let rob0 = omega * (eps0 / mu0inv).sqrt();
    let im = C::new(0.0, 1.0);
    let zero = C::new(0.0, 0.0);
    let (mut int_el, mut int_norm, mut trans) = (zero, zero, zero);
    let mut area = 0.0;
    let boundary: Vec<ElemId> = ctx.boundary_elements().collect();
    for b in boundary {
        let Some(bc_id) = ctx.bc_id(b) else { continue };
        if !masters.contains(&bc_id) {
            continue;
        }
        let Some(bc) = ctx.bc_params(b) else { continue };
        if ctx.mesh.element(b).etype.0 / 100 < 3 {
            return Err(unsupported(format!("{FLUX} on boundary element {} of an edge", b.0)));
        }
        let Some((parent, fnodes)) = face_of(ctx, b) else {
            return Err(unsupported(format!("{FLUX} on boundary element {} outside the tetrahedra and bricks", b.0)));
        };
        let fcode: u16 = if fnodes.len() == 4 { 404 } else { 303 };
        let rule = rule_for(fcode, basis.piola)?;
        let xyz: Vec<[f64; 3]> = fnodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let slots = face_slots(ctx, parent, &fnodes, fcode, basis.edge_dofs())?;
        let e_local: Vec<C> = slots
            .iter()
            .map(|&s| if s == NO_DOF { zero } else { C::new(values[2 * s as usize], values[2 * s as usize + 1]) })
            .collect();
        let (mur, epsr) = parent_material(ctx, parent)?;
        let muinv = mur * mu0inv;
        let absorb = bc.logical("absorbing bc") == Some(true);
        for t in 0..rule.len() {
            let pt = point_for(fcode, basis, &xyz, &fnodes, [rule.u[t], rule.v[t], rule.w[t]])?;
            let weight = rule.s[t] * pt.det;
            let (bcoef, mut l) = if absorb {
                (im * rob0 * (epsr / mur).sqrt(), [zero; 3])
            } else {
                let bcoef = complex_at(ctx, Some(bc), "electric robin coefficient", b, &fnodes, &pt.basis)?.unwrap_or(zero);
                let mag = complex3_at(ctx, Some(bc), "magnetic boundary load", b, &fnodes, &pt.basis)?;
                let esc = complex3_at(ctx, Some(bc), "electric surface current", b, &fnodes, &pt.basis)?;
                let a = im * omega / muinv;
                (bcoef, std::array::from_fn(|c| mag[c] - a * esc[c]))
            };
            if bcoef.norm() > AEPS {
                for z in &mut l {
                    *z /= 2.0 * bcoef;
                }
            }
            let e_ip: [C; 3] = std::array::from_fn(|c| (0..e_local.len()).map(|i| e_local[i] * pt.w[i][c]).sum());
            int_el += weight * (e_ip[0] * l[0].conj() + e_ip[1] * l[1].conj() + e_ip[2] * l[2].conj());
            int_norm += weight * (l[0] * l[0].conj() + l[1] * l[1].conj() + l[2] * l[2].conj()).norm();
            trans += bcoef * weight / omega;
            area += weight;
        }
    }
    let zimp = 1.0 / trans;
    if int_norm.norm() < 1.0e-20 {
        println!(" int_norm:{}{}{}", list_complex(int_norm), list_g(area), list_g(f64::EPSILON));
        ctx.warn(FLUX, "Source seems to be close to zero!");
    }
    println!(
        " LumpedCurr e:{}{}{}{}{}{}",
        list_complex(int_el),
        list_complex(int_norm),
        list_g(area),
        list_complex(trans),
        list_complex(zimp),
        list_g(int_norm.norm())
    );
    ctx.info(FLUX, "Reduction operator finished", 12);
    Ok(WaveFlux { out: int_el, in_flux: int_norm, imp: zimp })
}

/// A real of a `PRINT *` line (17 significant digits; the spacing is not
/// gfortran's list-directed layout).
fn list_g(x: f64) -> String {
    format!("  {}", elmer_solver::fortran_fmt::es(x, 24, 16).trim())
}

/// A complex of a `PRINT *` line, `(re,im)`.
fn list_complex(z: C) -> String {
    format!(
        "  ({},{})",
        elmer_solver::fortran_fmt::es(z.re, 24, 16).trim(),
        elmer_solver::fortran_fmt::es(z.im, 24, 16).trim()
    )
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
        let basis = Basis::of(&psp);
        if style(&psp).2 != 1 || with_ndofs(&psp) {
            return Err(SolverError::Unsupported(format!("{CALC_CALLER}: other than the first-order edge bases")));
        }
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
            let parallel = ctx.comm.size() > 1;
            let xx = ctx.sim.vars.by_id(pvar).values.to_vec();
            let sys = ctx.sim.slots[pix].system.as_ref().ok_or_else(|| SolverError::fatal(CALC_CALLER, "the primary solver has no matrix"))?;
            // VectorHelmholtz.F90:1813-1833: in parallel the split matrix's
            // product (ParallelInitSolve, ParallelMatrixVector) on the rows
            // this rank owns, zero on the others (which the owner test
            // skips), the sums reduced over the ranks.
            let tv = if parallel {
                let mv = ctx.sim.backends.matvec.as_ref().filter(|_| sys.matrix.nrows == xx.len()).ok_or_else(|| {
                    SolverError::Unsupported(format!("{CALC_CALLER}: the Energy Functional in parallel without the split product"))
                })?;
                mv.owned_residual(&sys.matrix, &xx, &vec![0.0; xx.len()])?
            } else {
                let mut tv = vec![0.0; sys.matrix.nrows];
                elmer_core::LinearOperator::apply(&sys.matrix, &xx[..sys.matrix.ncols], &mut tv);
                tv
            };
            let (mut re, mut im) = (0.0, 0.0);
            for i in 0..xx.len() / 2 {
                re = re + xx[2 * i] * tv[2 * i] - xx[2 * i + 1] * tv[2 * i + 1];
                im = im + xx[2 * i] * tv[2 * i + 1] + xx[2 * i + 1] * tv[2 * i];
            }
            if let (true, Some(mv)) = (parallel, ctx.sim.backends.matvec.as_ref()) {
                re = mv.reduce_sum(re)?;
                im = mv.reduce_sum(im)?;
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
            let rule = rule_for(code, basis.piola)?;
            let mut mass = vec![0.0; n * n];
            let mut force = vec![vec![0.0; n]; nf.max(1)];
            for t in 0..rule.len() {
                let pt = point_for(code, basis, &xyz, &nodes, [rule.u[t], rule.v[t], rule.w[t]])?;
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
