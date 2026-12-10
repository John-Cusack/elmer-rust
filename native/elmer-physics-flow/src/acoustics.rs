//! `AcousticsSolver` of the `Acoustics` module (fem/src/modules/Acoustics.F90):
//! the time-harmonic, generalized Navier-Stokes equations of an ideal gas,
//! linearized about its equilibrium state, for the complex velocity,
//! temperature and pressure (`Re/Im` pairs, `2 (dim + 2)` dofs per node).
//!
//! [`acoustics_bulk_local`] is `LocalMatrix` (Acoustics.F90:5195) on a nodal
//! element or on a p element whose `nb` bubbles (`Element = "p:1 b:1"`,
//! velocity only) `LCondensateBubbles` (5766) eliminates;
//! [`acoustics_boundary_local`] is `LocalMatrixBoundary` (5833): the specific
//! acoustic and thermal impedances and the surface traction. The assembled
//! unknowns are a scaled temperature and a `div v`-type term; after the solve
//! the nodal values become the true temperature and pressure (1547-1596),
//! while the variable's norm stays that of the solved system.
//!
//! Coordinates: Cartesian or axisymmetric. Refused: the legacy `Bubbles` and
//! `Mini Bubbles`, `Block Preconditioning`, `Utilize Previous Solution`,
//! `Bulk Viscosity`, slip boundaries, the couplings to a Helmholtz solution,
//! to BEM and to a shell, and the fluidic force and acoustic impedance
//! integrals.

// Index loops spell out the Fortran's.
#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, LocalSystem, ParamMap, Params, QuadPoint, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "AcousticsSolver";

/// `Procedure = "Acoustics" "AcousticsSolver"`.
pub const PROCEDURE: (&str, &str) = ("Acoustics", "AcousticsSolver");

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(Acoustics::default()))
}

/// `AcousticsSolver_init` (Acoustics.F90:39): the complex linear system and
/// the variable with its component names (`cdim` is
/// `CoordinateSystemDimension()`).
pub fn solver_defaults(params: &mut ParamMap, cdim: usize) {
    if params.get("linear system complex").is_none() {
        params.insert("Linear System Complex", Value::Logical(true));
    }
    if params.get("variable").is_none() {
        let velocity: String = (1..=cdim.max(2)).map(|i| format!("Re Velocity {i}:1 Im Velocity {i}:1 ")).collect();
        let name = format!("Flow[{velocity}Re Temperature:1 Im Temperature:1 Re Pressure:1 Im Pressure:1]");
        params.insert("Variable", Value::Str(name));
    }
}

fn fatal(msg: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, msg)
}

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

/// A `COMPLEX(KIND=dp)` with GCC's Fortran rules (`-fcx-fortran-rules`:
/// Smith's division, no NaN recovery).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C {
    pub re: f64,
    pub im: f64,
}

const ZERO: C = C { re: 0.0, im: 0.0 };

impl C {
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    /// `self * x` of a real `x`.
    fn r(self, x: f64) -> Self {
        Self { re: self.re * x, im: self.im * x }
    }
    fn div(self, d: Self) -> Self {
        if d.re.abs() < d.im.abs() {
            let ratio = d.re / d.im;
            let den = d.re * ratio + d.im;
            Self { re: (self.re * ratio + self.im) / den, im: (self.im * ratio - self.re) / den }
        } else {
            let ratio = d.im / d.re;
            let den = d.im * ratio + d.re;
            Self { re: (self.im * ratio + self.re) / den, im: (self.im - self.re * ratio) / den }
        }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
}

impl std::ops::Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C { re: self.re + o.re, im: self.im + o.im }
    }
}

impl std::ops::Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        C { re: self.re - o.re, im: self.im - o.im }
    }
}

impl std::ops::Neg for C {
    type Output = C;
    fn neg(self) -> C {
        C { re: -self.re, im: -self.im }
    }
}

impl std::ops::Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re }
    }
}

/// A row-major complex `m x m` matrix.
struct Mat {
    m: usize,
    a: Vec<C>,
}

impl Mat {
    fn zeros(m: usize) -> Self {
        Self { m, a: vec![ZERO; m * m] }
    }
    fn at(&self, i: usize, j: usize) -> C {
        self.a[i * self.m + j]
    }
    fn set(&mut self, i: usize, j: usize, x: C) {
        self.a[i * self.m + j] = x;
    }
    fn add(&mut self, i: usize, j: usize, x: C) {
        let e = &mut self.a[i * self.m + j];
        *e = *e + x;
    }
    fn swap(&mut self, a: (usize, usize), b: (usize, usize)) {
        self.a.swap(a.0 * self.m + a.1, b.0 * self.m + b.1);
    }
}

/// `ComplexInvertMatrix` (LinearAlgebra.F90:260) with `ComplexLUDecomp`
/// (353): column pivoting, the inverse in place. `None` when singular.
fn complex_invert(a: &mut Mat) -> Option<()> {
    let n = a.m;
    let mut pivot: Vec<usize> = (0..n).collect();
    for i in 0..n {
        let mut j = i;
        for k in i + 1..n {
            if a.at(i, k).abs() > a.at(i, j).abs() {
                j = k;
            }
        }
        if a.at(i, j).abs() == 0.0 {
            return None;
        }
        pivot[i] = j;
        if j != i {
            for k in 0..=i {
                a.swap((k, j), (k, i));
            }
        }
        for k in i + 1..n {
            a.set(i, k, a.at(i, k).div(a.at(i, i)));
        }
        for k in i + 1..n {
            if j != i {
                a.swap((k, i), (k, j));
            }
            for l in i + 1..n {
                a.set(k, l, a.at(k, l) - a.at(k, i) * a.at(i, l));
            }
        }
    }
    for i in 0..n {
        a.set(i, i, C::new(1.0, 0.0).div(a.at(i, i)));
    }
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = -a.at(i, j);
            for k in i + 1..j {
                s = s - a.at(i, k) * a.at(k, j);
            }
            a.set(i, j, s);
        }
    }
    for i in (0..n.saturating_sub(1)).rev() {
        for j in (i + 1..n).rev() {
            let mut s = ZERO;
            for k in i + 1..=j {
                s = s - a.at(j, k) * a.at(k, i);
            }
            a.set(j, i, a.at(i, i) * s);
        }
    }
    for i in 0..n {
        for j in 0..n {
            let mut s = ZERO;
            for k in i.max(j)..n {
                s = s + if k != i { a.at(i, k) * a.at(k, j) } else { a.at(k, j) };
            }
            a.set(i, j, s);
        }
    }
    for i in (0..n).rev() {
        if pivot[i] != i {
            for j in 0..n {
                a.swap((i, j), (pivot[i], j));
            }
        }
    }
    Some(())
}

/// `LCondensateBubbles` (Acoustics.F90:5766): the last `K % m - l` rows
/// (bubble velocities) eliminated from the first `l`.
fn condensate(k: &mut Mat, f: &mut [C], l: usize) -> Option<()> {
    let b = k.m - l;
    let mut kbb = Mat::zeros(b);
    for i in 0..b {
        for j in 0..b {
            kbb.set(i, j, k.at(l + i, l + j));
        }
    }
    complex_invert(&mut kbb)?;
    let sum = |n: usize, term: &dyn Fn(usize) -> C| (0..n).fold(ZERO, |s, x| s + term(x));
    let fb: Vec<C> = (0..b).map(|i| sum(b, &|x| kbb.at(i, x) * f[l + x])).collect();
    // MATMUL( Kbb, Kbl ), `b x l`.
    let mut t = vec![ZERO; b * l];
    for i in 0..b {
        for j in 0..l {
            t[i * l + j] = sum(b, &|x| kbb.at(i, x) * k.at(l + x, j));
        }
    }
    for i in 0..l {
        f[i] = f[i] - sum(b, &|x| k.at(i, l + x) * fb[x]);
        for j in 0..l {
            let s = sum(b, &|x| k.at(i, l + x) * t[x * l + j]);
            k.set(i, j, k.at(i, j) - s);
        }
    }
    Some(())
}

/// The nodal part of `LSTIFF`, `LFORCE` as the interleaved real system.
fn to_real(k: &Mat, f: &[C], m: usize) -> LocalSystem {
    let mut out = LocalSystem::zeros(2 * m);
    let w = 2 * m;
    for i in 0..m {
        out.force[2 * i] = f[i].re;
        out.force[2 * i + 1] = f[i].im;
        for j in 0..m {
            let z = k.at(i, j);
            out.stiff[2 * i * w + 2 * j] = z.re;
            out.stiff[2 * i * w + 2 * j + 1] = -z.im;
            out.stiff[(2 * i + 1) * w + 2 * j] = z.im;
            out.stiff[(2 * i + 1) * w + 2 * j + 1] = z.re;
        }
    }
    out
}

/// `SUM( x(1:n) * Basis(1:n) )`.
fn sum(x: &[f64], b: &[f64]) -> f64 {
    x.iter().zip(b).fold(0.0, |s, (x, b)| s + x * b)
}

/// An element with its basis, rule and coordinate system.
pub struct Geometry<'a> {
    pub basis: &'a dyn ElementBasis,
    pub rule: &'a [QuadPoint],
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `AxisSymmetric` coordinates.
    pub axisymmetric: bool,
}

impl Geometry<'_> {
    fn radius(&self, b: &[f64]) -> f64 {
        self.xyz.iter().zip(b).fold(0.0, |s, (x, b)| s + b * x[0])
    }
}

/// Nodal material values and sources of a bulk element.
pub struct AcousticsBulk {
    /// `Specific Heat`, `Specific Heat Ratio`, `Equilibrium Density`,
    /// `Equilibrium Temperature`, `Heat Conductivity`, `Viscosity`.
    pub specific_heat: Vec<f64>,
    pub heat_ratio: Vec<f64>,
    pub density: Vec<f64>,
    pub temperature: Vec<f64>,
    pub conductivity: Vec<f64>,
    pub viscosity: Vec<f64>,
    /// `Re/Im Heat Source`.
    pub heat_source: [Vec<f64>; 2],
    /// `Re/Im Body Force i`, interleaved.
    pub load: [Vec<f64>; 6],
}

/// `LocalMatrix` (Acoustics.F90:5195) of an element with `nb` bubbles after
/// its nodal functions, condensed.
pub fn acoustics_bulk_local(g: &Geometry<'_>, nb: usize, omega: f64, mat: &AcousticsBulk) -> Result<LocalSystem, SolverError> {
    let (n, dim) = (g.xyz.len(), g.dim);
    let l = dim + 2;
    let nbasis = n + nb;
    let m = l * n + dim * nb;
    let lambda: Vec<f64> = mat.viscosity.iter().map(|v| -2.0 / 3.0 * v).collect();
    // The row (column) of velocity component `i` of basis function `p`.
    let vel = |p: usize, i: usize| if p < n { p * l + i } else { (p - n) * dim + l * n + i };
    let mut k = Mat::zeros(m);
    let mut f = vec![ZERO; m];
    let mut ev = BasisEval::default();
    for qp in g.rule {
        g.basis.eval(g.etype, g.xyz, qp.uvw, &mut ev).map_err(|e| SolverError::fatal("ElementInfo", e))?;
        let (b, db) = (&ev.basis[..nbasis], &ev.dbasis_dx[..nbasis]);
        let mut s = qp.weight * ev.det_j;
        let mut r = 1.0;
        if g.axisymmetric {
            r = g.radius(b);
            s *= r;
        }
        let cv = sum(&mat.specific_heat, b);
        let gamma = sum(&mat.heat_ratio, b);
        let rho0 = sum(&mat.density, b);
        let t0 = sum(&mat.temperature, b);
        let kappa = sum(&mat.conductivity, b);
        let mu = sum(&mat.viscosity, b);
        let la = sum(&lambda, b);
        let p0 = (gamma - 1.0) * cv * rho0 * t0;
        let k1 = kappa / (rho0 * omega * (gamma - 1.0) * cv);
        let k2 = 1.0 / (gamma - 1.0);
        let k3 = 1.0 / (omega * omega);
        let f1 = k3 * sum(&mat.heat_source[0], b);
        let f2 = k3 * sum(&mat.heat_source[1], b);
        let load: [f64; 6] = std::array::from_fn(|i| if i < 2 * dim { 1.0 / omega * sum(&mat.load[i], b) } else { 0.0 });
        let temp_p = C::new(s, 0.0).div(C::new(1.0, omega / p0 * la));
        let pres_p = C::new(s * rho0 * omega, 0.0).div(C::new(p0 / omega, la));
        let rinv = 1.0 / r;

        // The heat and pressure equations.
        for p in 0..n {
            let (tr, pr) = (p * l + dim, p * l + dim + 1);
            for q in 0..n {
                let mut a = C::new(-k2 * b[q] * b[p], 0.0);
                for i in 0..dim {
                    k.add(pr, vel(q, i), C::new(0.0, db[q][i] * b[p] * s));
                    if i == 0 && g.axisymmetric {
                        k.add(pr, vel(q, i), C::new(0.0, rinv * b[q] * b[p] * s));
                    }
                    a.im += k1 * db[q][i] * db[p][i];
                }
                k.add(tr, q * l + dim, a.r(s));
                k.add(tr, q * l + dim + 1, temp_p.r(b[q]).r(b[p]));
                k.add(pr, q * l + dim + 1, -pres_p.r(b[q]).r(b[p]));
            }
            f[tr] = f[tr] + C::new(-f2, f1).r(s * b[p]);
        }
        for p in 0..n {
            let pr = p * l + dim + 1;
            for q in n..nbasis {
                for i in 0..dim {
                    k.add(pr, vel(q, i), C::new(0.0, db[q][i] * b[p] * s));
                    if i == 0 && g.axisymmetric {
                        k.add(pr, vel(q, i), C::new(0.0, rinv * b[q] * b[p] * s));
                    }
                }
            }
        }

        // The momentum equation, nodal and bubble test functions.
        let visc = -mu / (omega * rho0);
        let hoop = -2.0 * mu / (omega * rho0) / (r * r);
        for i in 0..dim {
            for p in 0..nbasis {
                let row = vel(p, i);
                for q in 0..nbasis {
                    if q < n {
                        for c in [q * l + dim, q * l + dim + 1] {
                            k.add(row, c, C::new(0.0, db[p][i] * b[q] * s));
                            if i == 0 && g.axisymmetric {
                                k.add(row, c, C::new(0.0, rinv * b[p] * b[q] * s));
                            }
                        }
                    }
                    k.add(row, vel(q, i), C::new(b[q] * b[p] * s, 0.0));
                    for j in 0..dim {
                        k.add(row, vel(q, i), C::new(0.0, visc * db[q][j] * db[p][j] * s));
                        k.add(row, vel(q, j), C::new(0.0, visc * db[q][i] * db[p][j] * s));
                    }
                    if i == 0 && g.axisymmetric {
                        k.add(row, vel(q, i), C::new(0.0, hoop * b[q] * b[p] * s));
                    }
                }
                f[row] = f[row] - C::new(-load[2 * i + 1], load[2 * i]).r(s * b[p]);
            }
        }
    }
    if nb > 0 {
        condensate(&mut k, &mut f, l * n).ok_or_else(|| SolverError::fatal("ComplexInvertMatrix", "Matrix is singular."))?;
    }
    Ok(to_real(&k, &f, l * n))
}

/// Nodal values of a boundary element: the parent's material, the impedances
/// `Re/Im Specific Acoustic`, `Re/Im Specific Thermal` and the traction
/// `Re/Im Surface Traction i`, interleaved.
pub struct AcousticsBoundary {
    pub specific_heat: Vec<f64>,
    pub heat_ratio: Vec<f64>,
    pub density: Vec<f64>,
    pub conductivity: Vec<f64>,
    pub impedance: [Vec<f64>; 4],
    pub load: [Vec<f64>; 6],
}

/// `LocalMatrixBoundary` (Acoustics.F90:5833); `normals` holds
/// `Normalvector(Element, Nodes, U, V, .TRUE.)` at the points of the rule.
pub fn acoustics_boundary_local(
    g: &Geometry<'_>,
    omega: f64,
    bc: &AcousticsBoundary,
    normals: &[[f64; 3]],
) -> Result<LocalSystem, SolverError> {
    let (n, dim) = (g.xyz.len(), g.dim);
    let l = dim + 2;
    let mut k = Mat::zeros(l * n);
    let mut f = vec![ZERO; l * n];
    let mut ev = BasisEval::default();
    for (qp, normal) in g.rule.iter().zip(normals) {
        g.basis.eval(g.etype, g.xyz, qp.uvw, &mut ev).map_err(|e| SolverError::fatal("ElementInfo", e))?;
        let b = &ev.basis[..n];
        let mut s = qp.weight * ev.det_j;
        if g.axisymmetric {
            s *= g.radius(b);
        }
        let cv = sum(&bc.specific_heat, b);
        let gamma = sum(&bc.heat_ratio, b);
        let rho0 = sum(&bc.density, b);
        let kappa = sum(&bc.conductivity, b);
        let k1 = kappa / (rho0 * omega * (gamma - 1.0) * cv);
        let scale = 1.0 / (omega * rho0);
        let z1 = scale * sum(&bc.impedance[0], b);
        let z2 = scale * sum(&bc.impedance[1], b);
        let thermal = C::new(0.0, k1) * C::new(sum(&bc.impedance[2], b), sum(&bc.impedance[3], b));
        for p in 0..n {
            for i in 0..dim {
                for q in 0..n {
                    for j in 0..dim {
                        k.add(p * l + i, q * l + j, C::new(-z2, z1).r(b[q]).r(normal[j]).r(b[p]).r(normal[i]).r(s));
                    }
                }
                let load = [scale * sum(&bc.load[2 * i], b), scale * sum(&bc.load[2 * i + 1], b)];
                let row = p * l + i;
                f[row] = f[row] - C::new(-load[1], load[0]).r(s * b[p]);
            }
            for q in 0..n {
                k.add(p * l + dim, q * l + dim, -thermal.r(b[q]).r(b[p]).r(s));
            }
        }
    }
    Ok(to_real(&k, &f, l * n))
}

/// The true temperature and pressure of a node from its solved values
/// (Acoustics.F90:1575-1593): `t` and `p` as `(re, im)`.
fn physical(t: C, p: C, omega: f64, density: f64, temperature: f64, pressure: f64, lambda: f64) -> (C, C) {
    let w = C::new(1.0, 0.0).div(C::new(1.0, lambda * omega / pressure));
    let pres = (t + w * p).r(omega * density);
    (t.r(omega * density * temperature / pressure), pres)
}

#[derive(Default)]
struct Acoustics;

fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key) == Some(true)
}

/// Refuses the branches this module does not port.
fn check_supported(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let p = ctx.params();
    for k in ["Bubbles", "Mini Bubbles", "Block Preconditioning", "Utilize Previous Solution"] {
        if flag(p, k) {
            return Err(unsupported(format!("Solver keyword \"{k}\"")));
        }
    }
    if p.integer("relative integration order").is_some_and(|k| k != 0) {
        return Err(unsupported("Solver keyword \"Relative Integration Order\""));
    }
    for k in ["BEM Coupling", "DD Preconditioning"] {
        if flag(ctx.simulation_params(), k) {
            return Err(unsupported(format!("Simulation keyword \"{k}\"")));
        }
    }
    let model = &ctx.sim.model;
    if model.materials.iter().any(|m| m.get("bulk viscosity").is_some()) {
        return Err(unsupported("Material keyword \"Bulk Viscosity\""));
    }
    let mut keys = vec![
        "Acoustic Interface",
        "Potential Flow BC",
        "Slip Boundary",
        "Calculate Fluidic Force",
        "Calculate Acoustic Impedance",
    ];
    // AcousticShellInterface returns at once without the shell's `U`.
    if ctx.variable("u").is_some() {
        keys.extend(["Solid Interaction", "Acoustic Wall Noslip", "Acoustic Wall Isothermal"]);
    }
    for k in keys {
        if model.boundary_conditions.iter().any(|bc| flag(bc, k)) {
            return Err(unsupported(format!("Boundary Condition keyword \"{k}\"")));
        }
    }
    Ok(())
}

/// `CurrentCoordinateSystem()`: Cartesian or `AxisSymmetric` (Acoustics.F90:573).
fn axisymmetric(ctx: &SolverCtx<'_>) -> Result<bool, SolverError> {
    match ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key) {
        None => Ok(false),
        Some(s) if s.starts_with("cartesian") => Ok(false),
        Some(s) if s == "axi symmetric" => Ok(true),
        Some(_) => Err(fatal("Currently only Cartesian or cylindrical coordinates are allowed")),
    }
}

/// A required nodal material value.
fn required(ctx: &SolverCtx<'_>, m: &ParamMap, key: &str, e: ElemId) -> Result<Vec<f64>, SolverError> {
    ctx.real_at_nodes(m, key, e)?
        .ok_or_else(|| SolverError::fatal("ListGetReal", format!("Failed to find \"{key}\"")))
}

/// An optional nodal value, zero when missing.
fn optional(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    Ok(match p {
        Some(p) => ctx.real_at_nodes(p, key, e)?,
        None => None,
    }
    .unwrap_or_else(|| vec![0.0; n]))
}

/// `Re/Im <name> i`, interleaved over the components.
fn loads(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, name: &str, e: ElemId, n: usize) -> Result<[Vec<f64>; 6], SolverError> {
    let mut out: [Vec<f64>; 6] = Default::default();
    for (i, v) in out.iter_mut().enumerate() {
        let part = if i % 2 == 0 { "Re" } else { "Im" };
        *v = optional(ctx, p, &format!("{part} {name} {}", i / 2 + 1), e, n)?;
    }
    Ok(out)
}

/// `ElementInfo`'s basis, `GaussPoints(Element)` and `GetElementNOFBDOFs()`.
type ElementFe = (Box<dyn ElementBasis + Send + Sync>, Vec<QuadPoint>, usize);

fn element_fe(ctx: &SolverCtx<'_>, e: ElemId) -> Result<ElementFe, SolverError> {
    use elmer_core::Quadrature;
    let el = ctx.mesh.element(e);
    let Some(d) = ctx.solver_dofs() else {
        let basis = Box::new(elmer_fe::LagrangeBasis::new(ctx.mesh.dim()));
        return Ok((basis, elmer_fe::ElmerQuadrature.gauss_points(el.etype, None), 0));
    };
    if d.dg_layout().is_some() {
        return Err(unsupported("a discontinuous Galerkin layout"));
    }
    if d.element_nodes(e) != el.nodes {
        return Err(unsupported("a p element whose basis reorders its nodes"));
    }
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let nb = d.local_bubbles(e);
    if slots.len() != el.nodes.len() {
        if nb > 0 || d.element_bdofs(e) > 0 {
            return Err(fatal("The keyword Bubbles in Global System should have the value False"));
        }
        return Err(unsupported("p elements beyond p:1 (edge or face dofs)"));
    }
    Ok((
        d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?,
        d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?,
        nb,
    ))
}

const BOUNDARY_KEYS: [&str; 10] = [
    "Re Specific Acoustic Impedance",
    "Im Specific Acoustic Impedance",
    "Re Specific Thermal Impedance",
    "Im Specific Thermal Impedance",
    "Re Surface Traction 1",
    "Im Surface Traction 1",
    "Re Surface Traction 2",
    "Im Surface Traction 2",
    "Re Surface Traction 3",
    "Im Surface Traction 3",
];

/// The boundary integrals (Acoustics.F90:885-1030). An element whose
/// condition gives none of their keywords adds zeros, and is skipped.
fn boundary(ctx: &mut SolverCtx<'_>, axisymmetric: bool, omega: f64) -> Result<(), SolverError> {
    let dim = ctx.mesh.dim();
    let elems: Vec<ElemId> = ctx.boundary_elements().collect();
    let mut dofs = Vec::new();
    for e in elems {
        let Some(bc) = ctx.bc_params(e).cloned() else { continue };
        if !BOUNDARY_KEYS.iter().any(|k| bc.get(k).is_some()) {
            continue;
        }
        ctx.element_dofs(e, &mut dofs);
        if dofs.contains(&NO_DOF) {
            continue;
        }
        let el = ctx.mesh.element(e);
        let (n, etype, parents) = (el.nodes.len(), el.etype, el.parents);
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let mut pd = Vec::new();
        let parent = parents
            .into_iter()
            .flatten()
            .find(|&p| {
                ctx.element_dofs(p, &mut pd);
                !pd.contains(&NO_DOF)
            })
            .ok_or_else(|| fatal("No parent element can be found for given boundary element"))?;
        let mat = ctx.body_params(parent).and_then(|b| b.material).ok_or_else(|| fatal("the parent element has no material"))?;
        let values = AcousticsBoundary {
            specific_heat: required(ctx, mat, "Specific Heat", e)?,
            heat_ratio: required(ctx, mat, "Specific Heat Ratio", e)?,
            density: required(ctx, mat, "Equilibrium Density", e)?,
            conductivity: required(ctx, mat, "Heat Conductivity", e)?,
            impedance: [
                optional(ctx, Some(&bc), BOUNDARY_KEYS[0], e, n)?,
                optional(ctx, Some(&bc), BOUNDARY_KEYS[1], e, n)?,
                optional(ctx, Some(&bc), BOUNDARY_KEYS[2], e, n)?,
                optional(ctx, Some(&bc), BOUNDARY_KEYS[3], e, n)?,
            ],
            load: loads(ctx, Some(&bc), "Surface Traction", e, n)?,
        };
        let (basis, rule, _) = element_fe(ctx, e)?;
        let mut normals = Vec::with_capacity(rule.len());
        for qp in &rule {
            normals.push(elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [qp.uvw[0], qp.uvw[1]])?);
        }
        let g = Geometry { basis: &*basis, rule: &rule, etype, xyz: &xyz, dim, axisymmetric };
        let local = acoustics_boundary_local(&g, omega, &values, &normals)?;
        ctx.default_update(&local, e)?;
    }
    Ok(())
}

/// `SetDirichletBoundaries` by the names `Re/Im Velocity i` and `Re/Im
/// Temperature` (Acoustics.F90:1252-1267), whatever the components are called.
fn named_dirichlet(ctx: &SolverCtx<'_>, dim: usize) -> Result<Vec<(u32, f64)>, SolverError> {
    let names = (0..2 * dim + 2).map(|k| {
        let part = if k % 2 == 0 { "Re" } else { "Im" };
        if k < 2 * dim { format!("{part} Velocity {}", k / 2 + 1) } else { format!("{part} Temperature") }
    });
    let conditions = &ctx.sim.model.boundary_conditions;
    let by_number = flag(ctx.simulation_params(), "set dirichlet bcs by bc numbering");
    let v = ctx.primary().ok_or_else(|| fatal("the solver has no variable"))?;
    let mut fixed = Vec::new();
    for (k, name) in names.enumerate() {
        if !conditions.iter().any(|bc| bc.get(&name).is_some()) {
            continue;
        }
        if by_number {
            return Err(unsupported("Set Dirichlet BCs by BC Numbering"));
        }
        if conditions.iter().any(|bc| {
            bc.get(&name).is_some() && (bc.get(&format!("{name} Condition")).is_some() || bc.get("Target Nodes").is_some() || bc.get("Target Coordinates").is_some())
        }) {
            return Err(unsupported(format!("\"{name}\" with a Condition or on target nodes")));
        }
        for e in ctx.boundary_elements() {
            let Some(bc) = ctx.bc_params(e) else { continue };
            let Some(vals) = ctx.real_at_nodes(bc, &name, e)? else { continue };
            for (&node, x) in ctx.mesh.element(e).nodes.iter().zip(vals) {
                let slot = v.perm.map_or(node, |p| p[node as usize]);
                if slot != NO_DOF {
                    fixed.push((slot * v.dofs as u32 + k as u32, x));
                }
            }
        }
    }
    Ok(fixed)
}

impl Solver for Acoustics {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        check_supported(ctx)?;
        axisymmetric(ctx)?;
        let dofs = ctx.primary().map(|v| v.dofs);
        let want = 2 * ctx.mesh.dim() + 4;
        if dofs != Some(want) {
            return Err(fatal(format!("Inconsistent number of Variable Dofs: {want} expected, got {dofs:?}")));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        const TWO_PI: f64 = 2.0 * std::f64::consts::PI;
        check_supported(ctx)?;
        let axisymmetric = axisymmetric(ctx)?;
        let dim = ctx.mesh.dim();
        let sim = ctx.simulation_params();
        let omega = match ctx.creal(sim, "angular frequency")? {
            Some(w) => w,
            None => TWO_PI * ctx.creal(sim, "frequency")?.ok_or_else(|| fatal("no \"Frequency\" in Simulation"))?,
        };
        ctx.info(CALLER, " ", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, &format!(" Frequency (Hz): {}", omega / TWO_PI), 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, " ", 4);
        ctx.info(CALLER, "Starting Assembly", 4);

        ctx.default_start()?;
        ctx.default_initialize()?;
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        for e in elems {
            let el = ctx.mesh.element(e);
            let (n, etype) = (el.nodes.len(), el.etype);
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let values = {
                let bp = ctx.body_params(e).ok_or_else(|| fatal(format!("element {} has no body", e.0)))?;
                let m = bp.material.ok_or_else(|| fatal("a body without a material"))?;
                AcousticsBulk {
                    specific_heat: required(ctx, m, "Specific Heat", e)?,
                    heat_ratio: required(ctx, m, "Specific Heat Ratio", e)?,
                    density: required(ctx, m, "Equilibrium Density", e)?,
                    temperature: required(ctx, m, "Equilibrium Temperature", e)?,
                    conductivity: required(ctx, m, "Heat Conductivity", e)?,
                    viscosity: required(ctx, m, "Viscosity", e)?,
                    heat_source: [
                        optional(ctx, bp.body_force, "Re Heat Source", e, n)?,
                        optional(ctx, bp.body_force, "Im Heat Source", e, n)?,
                    ],
                    load: loads(ctx, bp.body_force, "Body Force", e, n)?,
                }
            };
            let (basis, rule, nb) = element_fe(ctx, e)?;
            let g = Geometry { basis: &*basis, rule: &rule, etype, xyz: &xyz, dim, axisymmetric };
            let local = acoustics_bulk_local(&g, nb, omega, &values)?;
            ctx.default_update(&local, e)?;
        }
        ctx.default_finish_bulk_assembly()?;
        boundary(ctx, axisymmetric, omega)?;

        let fixed = named_dirichlet(ctx, dim)?;
        if ctx.variable("u").is_none() {
            ctx.warn("Acoustics", "Could not find variable U for FSI simulation");
        }
        ctx.default_dirichlet_after(&fixed)?;
        ctx.info(CALLER, "Assembly done", 4);
        let norm = ctx.default_solve()?;
        ctx.info(CALLER, " ", 4);
        ctx.info(CALLER, &format!(" Result Norm    : {norm}"), 4);

        self.rescale(ctx, dim, omega)?;
        ctx.sim.model.simulation.insert("res: frequency", Value::real(omega / TWO_PI));
        ctx.info(CALLER, "Exiting the solver...", 4);
        Ok(())
    }
}

impl Acoustics {
    /// The true pressure and temperature at the nodes (Acoustics.F90:1542-1596),
    /// with the material of the first element that holds the node.
    fn rescale(&self, ctx: &mut SolverCtx<'_>, dim: usize, omega: f64) -> Result<(), SolverError> {
        let Some((perm, dofs, len)) = ctx.primary().map(|v| (v.perm.map(<[u32]>::to_vec), v.dofs, v.values.len())) else {
            return Ok(());
        };
        let mut visited = vec![false; len / dofs];
        for e in ctx.equation_elements() {
            let nodes = ctx.mesh.element(e).nodes.to_vec();
            let (cv, gamma, t0, rho, mu) = {
                let m = ctx.body_params(e).and_then(|b| b.material).ok_or_else(|| fatal("a body without a material"))?;
                (
                    required(ctx, m, "Specific Heat", e)?,
                    required(ctx, m, "Specific Heat Ratio", e)?,
                    required(ctx, m, "Equilibrium Temperature", e)?,
                    required(ctx, m, "Equilibrium Density", e)?,
                    required(ctx, m, "Viscosity", e)?,
                )
            };
            let flow = ctx.primary_mut().expect("checked above").values;
            for (i, &node) in nodes.iter().enumerate() {
                let j = perm.as_ref().map_or(node, |p| p[node as usize]);
                if j == NO_DOF || visited[j as usize] {
                    continue;
                }
                visited[j as usize] = true;
                let at = j as usize * dofs + 2 * dim;
                let lambda = -2.0 / 3.0 * mu[i];
                let pressure = (gamma[i] - 1.0) * cv[i] * rho[i] * t0[i];
                let (t, p) = (C::new(flow[at], flow[at + 1]), C::new(flow[at + 2], flow[at + 3]));
                let (t, p) = physical(t, p, omega, rho[i], t0[i], pressure, lambda);
                flow[at..at + 4].copy_from_slice(&[t.re, t.im, p.re, p.im]);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Quadrature;

    fn c(re: f64, im: f64) -> C {
        C::new(re, im)
    }

    #[test]
    fn the_inverse_of_a_pivoting_matrix() {
        let a = [c(0.1, 0.0), c(2.0, 1.0), c(0.0, 1.0), c(1.0, -1.0), c(0.5, 0.0), c(3.0, 0.0), c(0.0, 0.2), c(1.0, 0.0), c(-1.0, 2.0)];
        let mut inv = Mat { m: 3, a: a.to_vec() };
        complex_invert(&mut inv).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let s = (0..3).fold(ZERO, |s, k| s + a[i * 3 + k] * inv.at(k, j));
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((s - c(want, 0.0)).abs() < 1e-14, "{i} {j} {s:?}");
            }
        }
        assert!(complex_invert(&mut Mat::zeros(2)).is_none());
    }

    /// Condensing the last unknown of a 3 x 3 system leaves the solution of
    /// the first two unchanged.
    #[test]
    fn condensation_is_the_schur_complement() {
        let a = [c(4.0, 1.0), c(1.0, 0.0), c(0.0, 2.0), c(1.0, 0.0), c(3.0, -1.0), c(1.0, 1.0), c(0.0, 2.0), c(1.0, 1.0), c(2.0, 5.0)];
        let x = [c(1.0, 2.0), c(-3.0, 0.5), c(0.25, -1.0)];
        let mut f: Vec<C> = (0..3).map(|i| (0..3).fold(ZERO, |s, k| s + a[i * 3 + k] * x[k])).collect();
        let mut k = Mat { m: 3, a: a.to_vec() };
        condensate(&mut k, &mut f, 2).unwrap();
        for i in 0..2 {
            let s = k.at(i, 0) * x[0] + k.at(i, 1) * x[1];
            assert!((s - f[i]).abs() < 1e-13, "{i}");
        }
    }

    fn air(n: usize) -> AcousticsBulk {
        AcousticsBulk {
            specific_heat: vec![717.0; n],
            heat_ratio: vec![1.4; n],
            density: vec![1.21; n],
            temperature: vec![293.0; n],
            conductivity: vec![2.6e-2; n],
            viscosity: vec![1.82e-5; n],
            heat_source: [vec![0.0; n], vec![0.0; n]],
            load: std::array::from_fn(|_| vec![0.0; n]),
        }
    }

    /// A uniform velocity on a Cartesian element: the momentum rows sum to
    /// its integral (no viscous part), and the continuity rows vanish.
    #[test]
    fn a_uniform_velocity_has_mass_and_no_divergence() {
        let xyz = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let etype = ElementType(404);
        let basis = elmer_fe::LagrangeBasis::new(2);
        let rule = elmer_fe::ElmerQuadrature.gauss_points(etype, None);
        let g = Geometry { basis: &basis, rule: &rule, etype, xyz: &xyz, dim: 2, axisymmetric: false };
        let a = acoustics_bulk_local(&g, 0, 100.0, &air(4)).unwrap();
        assert_eq!(a.n, 32);
        // Re v_1 = 1 at every node.
        let row = |r: usize| (0..4).map(|q| a.stiff[r * 32 + 8 * q]).sum::<f64>();
        let momentum: f64 = (0..4).map(|p| row(8 * p)).sum();
        assert!((momentum - 2.0).abs() < 1e-14, "{momentum}");
        for p in 0..4 {
            assert!(row(8 * p + 6).abs() < 1e-14 && row(8 * p + 7).abs() < 1e-14);
        }
    }

    /// `Im p` from `i Im` impedance 1 on a line of length 2 with normal x:
    /// the rows sum to `i Z / (omega rho) * length`; a traction enters the
    /// force as `-i t / (omega rho)` times the length.
    #[test]
    fn the_boundary_terms_integrate_to_their_length() {
        let xyz = [[0.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let etype = ElementType(202);
        let basis = elmer_fe::LagrangeBasis::new(2);
        let rule = elmer_fe::ElmerQuadrature.gauss_points(etype, None);
        let g = Geometry { basis: &basis, rule: &rule, etype, xyz: &xyz, dim: 2, axisymmetric: false };
        let mut bc = AcousticsBoundary {
            specific_heat: vec![717.0; 2],
            heat_ratio: vec![1.4; 2],
            density: vec![2.0; 2],
            conductivity: vec![0.0; 2],
            impedance: std::array::from_fn(|_| vec![0.0; 2]),
            load: std::array::from_fn(|_| vec![0.0; 2]),
        };
        bc.impedance[0] = vec![40.0; 2];
        bc.load[0] = vec![20.0; 2];
        let a = acoustics_boundary_local(&g, 10.0, &bc, &vec![[1.0, 0.0, 0.0]; rule.len()]).unwrap();
        let im: f64 = (0..2).flat_map(|p| (0..2).map(move |q| (8 * p + 1, 8 * q))).map(|(r, q)| a.stiff[r * 16 + q]).sum();
        assert!((im - 4.0).abs() < 1e-14, "{im}");
        assert!((a.force[1] + a.force[9] + 2.0).abs() < 1e-14);
    }

    #[test]
    fn the_physical_values_without_viscosity() {
        let (t, p) = physical(c(1.0, 2.0), c(3.0, -1.0), 2.0, 5.0, 300.0, 100.0, 0.0);
        assert_eq!(p, c(40.0, 10.0));
        assert!((t - c(30.0, 60.0)).abs() < 1e-12);
    }

    #[test]
    fn the_defaults_name_the_components() {
        let mut p = ParamMap::default();
        solver_defaults(&mut p, 3);
        assert_eq!(p.logical("linear system complex"), Some(true));
        assert!(p.string("variable").unwrap().contains("Im Velocity 3:1 Re Temperature:1"));
        p.insert("Variable", Value::Str("Flow".into()));
        solver_defaults(&mut p, 2);
        assert_eq!(p.string("variable"), Some("Flow"));
    }
}
