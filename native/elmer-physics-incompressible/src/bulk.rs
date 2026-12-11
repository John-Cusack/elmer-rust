//! `LocalBulkMatrix` (IncompressibleNS.F90:120) for the equal-order nodal
//! element (`Element = "n:1"`, no bubble) held stable by `Pressure
//! Stabilization`, the Brezzi-Pitkaranta pressure block with the SUPG/PSPG
//! additions for convection and the time derivative.
//!
//! Dofs are node-major: local row `p * (dim + 1) + i` is velocity component
//! `i` (or the pressure, `i = dim`) at element node `p`, as in Elmer.
//!
//! Ported: Stokes and Navier-Stokes (steady and transient mass matrix),
//! Picard and Newton linearization of the convection, the `GradP` and
//! `Div-Curl` forms, element-constant density, nodal viscosity and body
//! forces, the three `Pressure Stabilization Element Size` measures, the
//! `Thermal` and `Perfect Gas` compressibility models
//! ([`Compressibility`]),
//! axisymmetric coordinates without swirl, non-newtonian viscosity
//! ([`ViscosityModel`], Picard and Newton), and p
//! elements: Taylor-Hood (the edge and face pressure dofs pinned,
//! [`pin_pressure`]) and the MINI element (velocity bubbles condensed,
//! [`lcondensate`], [`lcondensate_bdf1`]), and the `ke`, `spalart-allmaras`
//! and `sst k-omega` turbulence viscosities.

// A structural transliteration of Fortran loops over `1:dim` that index several
// arrays by the same component number.
#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint, Quadrature};

use crate::error::IncompressibleError;

/// `Pressure Stabilization Element Size`.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub enum HMode {
    /// `shortest edge` (default): `Element % hK`.
    #[default]
    Default,
    /// `longest edge`: `ElementDiameter(.., UseLongEdge = .TRUE.)`.
    LongestEdge,
    /// `volume`: `(sum of the weighted detJ) ** (1 / element dimension)`.
    Volume,
}

/// The pressure stabilization of the solver section.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct PressureStab {
    /// `Pressure Stabilization Coefficient`.
    pub coeff: f64,
    pub hmode: HMode,
    /// `Element % hK` as `MeshStabParams` fills it.
    pub hk: f64,
}

/// What `LocalBulkMatrix` reads for one element, at its nodes.
pub struct IncompressibleBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// Coordinate system dimension.
    pub dim: usize,
    /// `Density`, constant over the element.
    pub density: f64,
    /// `Viscosity` at the nodes.
    pub viscosity: &'a [f64],
    /// `Flow Bodyforce 1..3` at the nodes.
    pub load: &'a [[f64; 3]],
    /// Velocity and pressure of the previous iterate at the nodes, then at
    /// the other basis functions of a p element (`GetLocalSolution`); `None`
    /// for `Linear Equation = True`.
    pub solution: Option<&'a [[f64; 4]]>,
    pub stokes: bool,
    pub newton: bool,
    /// Also return the mass matrix (a transient, non-Stokes run).
    pub want_mass: bool,
    /// `GradP Discretization`.
    pub gradp: bool,
    /// `Div-Curl Discretization`.
    pub div_curl: bool,
    /// `Specific Load`: the body force is per unit volume, not per mass.
    pub specific_load: bool,
    pub pstab: PressureStab,
    /// Gauss point count, `None` for the element default.
    pub np: Option<usize>,
    /// `Compressibility Model = Thermal` or `Perfect Gas`, steady.
    pub compress: Option<Compressibility<'a>>,
    /// `Coordinate System = Axi Symmetric` (no swirl): `xyz` are `(r, z)`.
    pub axisymmetric: bool,
    /// `Viscosity Model`: the viscosity at the points from the previous
    /// iterate's shear rate, `viscosity` the base value; with `newton` its
    /// derivative enters the Jacobian.
    pub viscosity_model: Option<ViscosityModel>,
    /// The nodal fields of a `glen` model with a temperature-dependent rate
    /// factor.
    pub glen_fields: Option<GlenFields<'a>>,
    /// The nodal fields of a `ke` / `k-epsilon` model
    /// ([`ViscosityModel::Turbulent`]), or K and omega of a `k-omega` one
    /// ([`ViscosityModel::KOmega`]).
    pub ke_fields: Option<KeFields<'a>>,
    /// The nodal `Turbulent Viscosity` of a `spalart-allmaras` model
    /// ([`ViscosityModel::SpalartAllmaras`]).
    pub sa_fields: Option<&'a [f64]>,
    /// The nodal `Kinetic Energy`, `Kinetic Dissipation` and `Wall
    /// distance` of an `sst k-omega` model ([`ViscosityModel::Sst`]).
    pub sst_fields: Option<[&'a [f64]; 3]>,
    /// The body force's `Boussinesq` buoyancy.
    pub boussinesq: Option<Boussinesq<'a>>,
}

/// `Boussinesq = True` in the body force: `-rho g beta (T - Tref)` added to
/// the momentum load, `rho` the `Density`, `T` the temperature at the
/// points.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Boussinesq<'a> {
    /// `Temperature` at the nodes (`Reference Temperature` where it is not
    /// solved).
    pub temperature: &'a [f64],
    /// `Heat Expansion Coefficient`.
    pub beta: f64,
    /// `Reference Temperature`.
    pub t_ref: f64,
    /// `Gravity` of the Constants (direction times magnitude), else
    /// `(0, -9.81, 0)`.
    pub gravity: [f64; 3],
}

/// A non-newtonian `Viscosity Model` of `EffectiveViscosityVec`, with `ss`
/// the squared shear rate `0.5 (du_i/dx_j + du_j/dx_i)^2` of the previous
/// iterate and `mu0` the `Viscosity`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum ViscosityModel {
    /// `power law`: `mu0 ss^((n - 1) / 2)`, `ss` at least `Critical Shear
    /// Rate` squared, divided by `Nominal Shear Rate^(n - 1)` when given.
    PowerLaw { exponent: f64, critical: Option<f64>, nominal: Option<f64> },
    /// `carreau`: `mu0 + d (1 + c^2 ss)^((n - 1) / 2)`.
    Carreau { difference: f64, exponent: f64, transition: f64 },
    /// `cross`: `mu0 + d / (1 + c ss^(n / 2))`.
    Cross { difference: f64, exponent: f64, transition: f64 },
    /// `powell eyring`: `mu0 + d ln(c s + sqrt(c^2 ss + 1)) / (c ss)`,
    /// `mu0 + d` where `c s < 1e-5`.
    PowellEyring { difference: f64, transition: f64 },
    /// `glen`: `0.5 (E A)^(-1/n) s^((1/n - 1) / 2)` with `s = ss / 4` (at
    /// least `Critical Shear Rate` squared), `n` the `Glen Exponent`, `A`
    /// the `Arrhenius Factor` (`Set Arrhenius Factor`) or the Arrhenius law
    /// of the `Relative Temperature`, `E` the `Glen Enhancement Factor`
    /// ([`GlenFields`]).
    Glen(GlenParams),
    /// `ke` / `k-epsilon` (`TurbulentViscosityVec`, MaterialModels.F90):
    /// `mu0 + Cmu rho K^2 / eps`, or with `KE Model = v2-f` `mu0 + Cmu rho V2
    /// max(K / eps, CT sqrt(mu0 / rho / eps))`, `eps` at least 1e-10 and the
    /// fields interpolated from [`KeFields`]; no Newton term.
    Turbulent(KeParams),
    /// `k-omega` (`TurbulentViscosityVec`, MaterialModels.F90:608-611): `mu0
    /// + rho K / omega`, omega at least 1e-10, K and omega interpolated from
    /// [`KeFields`]; no Newton term.
    KOmega,
    /// `spalart-allmaras` (`TurbulentViscosityVec`): `mu0 + T rho Xi^3 /
    /// (Xi^3 + 7.1^3)`, `Xi = T rho / mu0`, `T` the `Turbulent Viscosity`
    /// interpolated from `sa_fields`; no Newton term.
    SpalartAllmaras,
    /// `sst k-omega` (`TurbulentViscosityVec`): `mu0 + 0.31 rho K /
    /// max(0.31 omega, sqrt(ss) F2)`, `F2 = tanh(max(2 sqrt(K) / (0.09 omega
    /// d), 500 mu0 / (rho omega d^2))^2)`, the fields interpolated from
    /// `sst_fields`, omega and d at least 1e-10; no Newton term.
    Sst,
}

/// The constants of the k-epsilon viscosity: `KE Cmu` and, for `KE Model =
/// v2-f`, `V2-F CT`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct KeParams {
    pub cmu: f64,
    pub v2f_ct: Option<f64>,
}

/// The nodal `Kinetic Energy`, `Kinetic Dissipation` and (v2-f) `V2` of the
/// k-epsilon viscosity.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct KeFields<'a> {
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub v2: Option<&'a [f64]>,
}

impl KeParams {
    /// The viscosity at a point: `mu0` the `Viscosity`, `rho` the density,
    /// `k`, `e` and `v2` the interpolated fields (`e` not yet floored).
    pub fn at(&self, mu0: f64, rho: f64, k: f64, e: f64, v2: f64) -> f64 {
        let e = e.max(1.0e-10);
        match self.v2f_ct {
            Some(ct) => mu0 + self.cmu * rho * v2 * (k / e).max(ct * (mu0 / rho / e).sqrt()),
            None => mu0 + self.cmu * rho * (k * k) / e,
        }
    }
}

/// The scalar parameters of the `glen` model.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct GlenParams {
    pub exponent: f64,
    pub critical: Option<f64>,
    /// `Arrhenius Factor` when `Set Arrhenius Factor` is true; else the
    /// rate factor follows the temperature.
    pub arrhenius: Option<f64>,
    /// `Limit Temperature`, `Rate Factor 1/2`, `Activation Energy 1/2` and
    /// the `Gas Constant`.
    pub t_limit: f64,
    pub rate: [f64; 2],
    pub energy: [f64; 2],
    pub gas_constant: f64,
}

/// The nodal fields of the `glen` model: `Relative Temperature` and `Glen
/// Enhancement Factor`, interpolated to the points.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct GlenFields<'a> {
    pub relative_temperature: &'a [f64],
    pub enhancement: &'a [f64],
}

impl GlenParams {
    /// Viscosity and `ViscDerVec` at a point of squared shear rate `ss`,
    /// relative temperature `temp` and enhancement factor `ehf`.
    pub fn at(&self, ss: f64, temp: f64, ehf: f64) -> (f64, f64) {
        let c2 = self.exponent;
        let c3 = self.critical.map_or(0.0, |c| c * c);
        let s = (ss / 4.0).max(if self.critical.is_some() { c3 } else { f64::MIN });
        let factor = match self.arrhenius {
            Some(a) => a,
            None => {
                let k = 273.15;
                let arr = if temp < self.t_limit {
                    self.rate[0] * (-self.energy[0] / (self.gas_constant * (k + temp))).exp()
                } else if temp > 0.0 {
                    self.rate[1] * (-self.energy[1] / (self.gas_constant * k)).exp()
                } else {
                    self.rate[1] * (-self.energy[1] / (self.gas_constant * (k + temp))).exp()
                };
                ehf * arr
            }
        };
        let e = ((1.0 / c2) - 1.0) / 2.0;
        let mu = 0.5 * factor.powf(-1.0 / c2) * s.powf(e);
        let der = if s > c3 { 0.5 * factor.powf(-1.0 / c2) * e * s.powf(e - 1.0) / 4.0 } else { 0.0 };
        (mu, der)
    }
}

impl ViscosityModel {
    /// `ViscDerVec`, the derivative of the viscosity with respect to `ss`
    /// that the Newton linearization uses, as `EffectiveViscosityVec`
    /// writes it.
    pub fn derivative(&self, mu0: f64, ss: f64) -> f64 {
        match *self {
            ViscosityModel::Turbulent(_) | ViscosityModel::KOmega | ViscosityModel::SpalartAllmaras | ViscosityModel::Sst => 0.0,
            ViscosityModel::Glen(g) => g.at(ss, 0.0, 1.0).1,
            ViscosityModel::PowerLaw { exponent, critical, nominal } => {
                let ss = critical.map_or(ss, |c| ss.max(c * c));
                let der = if ss != 0.0 {
                    mu0 * (exponent - 1.0) / 2.0 * ss.powf((exponent - 1.0) / 2.0 - 1.0)
                } else {
                    0.0
                };
                nominal.map_or(der, |c4| der / c4.powf(exponent - 1.0))
            }
            ViscosityModel::Carreau { difference, exponent, transition } => {
                let c2 = transition * transition;
                difference * (exponent - 1.0) / 2.0 * c2 * (1.0 + c2 * ss).powf((exponent - 1.0) / 2.0 - 1.0)
            }
            ViscosityModel::Cross { difference, exponent, transition } => {
                let p = ss.powf(exponent / 2.0);
                -difference * transition * p * exponent / (2.0 * (1.0 + transition * p).powi(2) * ss)
            }
            ViscosityModel::PowellEyring { difference, transition } => {
                let (c1, c2) = (difference, transition);
                let s = ss.sqrt();
                if c2 * s < 1.0e-5 {
                    0.0
                } else {
                    // As written there: sqrt(c2 ss + 1) in the first
                    // denominator, sqrt(c2^2 ss + 1) elsewhere.
                    c1 * (c2 / (2.0 * s) + c2 * c2 / (2.0 * (c2 * c2 * ss + 1.0).sqrt()))
                        / ((c2 * s + (c2 * ss + 1.0).sqrt()) * c2 * s)
                        - c1 * (c2 * s + (c2 * c2 * ss + 1.0).sqrt()).ln() / (c2 * s.powi(3)) / 2.0
                }
            }
        }
    }

    /// The viscosity at a point of base viscosity `mu0` and squared shear
    /// rate `ss`.
    pub fn viscosity(&self, mu0: f64, ss: f64) -> f64 {
        match *self {
            // The fields are needed: see `KeParams::at`.
            ViscosityModel::Turbulent(_) | ViscosityModel::KOmega | ViscosityModel::SpalartAllmaras | ViscosityModel::Sst => mu0,
            ViscosityModel::Glen(g) => g.at(ss, 0.0, 1.0).0,
            ViscosityModel::PowerLaw { exponent, critical, nominal } => {
                let ss = critical.map_or(ss, |c| ss.max(c * c));
                let mu = mu0 * ss.powf((exponent - 1.0) / 2.0);
                nominal.map_or(mu, |c4| mu / c4.powf(exponent - 1.0))
            }
            ViscosityModel::Carreau { difference, exponent, transition } => {
                mu0 + difference * (1.0 + transition * transition * ss).powf((exponent - 1.0) / 2.0)
            }
            ViscosityModel::Cross { difference, exponent, transition } => {
                mu0 + difference / (1.0 + transition * ss.powf(exponent / 2.0))
            }
            ViscosityModel::PowellEyring { difference, transition } => {
                let s = ss.sqrt();
                if transition * s < 1.0e-5 {
                    mu0 + difference
                } else {
                    mu0 + difference * (transition * s + (transition * transition * ss + 1.0).sqrt()).ln()
                        / (transition * ss)
                }
            }
        }
    }
}

/// A `Compressibility Model`: the density at the integration points from
/// the temperature (and, for a perfect gas, the previous iterate's
/// pressure), and the `-(1/rho) d(rho)/dx_i u_i` term of the continuity
/// equation.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Compressibility<'a> {
    /// `Temperature` at the nodes (`Reference Temperature` where it is not
    /// solved).
    pub temperature: &'a [f64],
    pub model: CompressModel,
    /// A transient run: the temperature at the nodes at the previous
    /// timestep and the timestep, for the d(rho)/dt half of the continuity
    /// source (and the pressure mass of a perfect gas).
    pub transient: Option<(&'a [f64], f64)>,
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub enum CompressModel {
    /// `Thermal`: `rho = rho0 (1 - beta (T - Tref))`, `rho0` the `Density`;
    /// `beta` the `Heat Expansion Coefficient`, `t_ref` the `Reference
    /// Temperature`.
    Thermal { beta: f64, t_ref: f64 },
    /// `Perfect Gas`: `rho = (p + p0) / (R T)`, `p` the previous iterate's
    /// pressure, `p0` the `Reference Pressure`, `R = (gamma - 1) / gamma
    /// c_p` from the `Specific Heat Ratio` and `Heat Capacity`.
    PerfectGas { gas_constant: f64, p_ref: f64 },
}

fn check_len(what: &'static str, expected: usize, got: usize) -> Result<(), IncompressibleError> {
    if got == expected {
        Ok(())
    } else {
        Err(IncompressibleError::NodalLength { what, expected, got })
    }
}

/// Element dimension (`Element % Type % Dimension`).
fn element_dim(etype: ElementType) -> usize {
    match etype.family() {
        1 => 0,
        2 => 1,
        3 | 4 => 2,
        _ => 3,
    }
}

/// The per-family stabilization constant of LocalBulkMatrix.
fn family_constant(etype: ElementType) -> f64 {
    match etype.0 / 100 {
        3 => 0.0096,
        4 => 0.0263,
        5 => 0.0029,
        6 => 0.005,
        7 => 0.0090,
        _ => 0.0232,
    }
}

/// `ListGetElementRealVec` of a nodal field at the integration points: the
/// constant itself when the nodal values agree, else the basis interpolation.
/// `bas` holds `nf` functions per point, the `n = vals.len()` nodal ones first.
fn at_points(vals: &[f64], bas: &[f64], nf: usize, ngp: usize) -> Vec<f64> {
    if vals.iter().all(|&v| v == vals[0]) {
        return vec![vals[0]; ngp];
    }
    (0..ngp).map(|t| vals.iter().enumerate().map(|(k, v)| bas[t * nf + k] * v).sum()).collect()
}

/// Local blocks `[i][j]` of `n x n` entries.
struct Blocks {
    n: usize,
    dofs: usize,
    v: Vec<f64>,
}

impl Blocks {
    fn new(n: usize, dofs: usize) -> Self {
        Self {
            n,
            dofs,
            v: vec![0.0; n * n * dofs * dofs],
        }
    }

    fn at(&mut self, i: usize, j: usize) -> &mut [f64] {
        let s = self.n * self.n;
        let o = (i * self.dofs + j) * s;
        &mut self.v[o..o + s]
    }

    /// Node-major scatter: `M(i::dofs, j::dofs) = block(i, j)`.
    fn scatter(&self) -> Vec<f64> {
        let (n, dofs) = (self.n, self.dofs);
        let nd = n * dofs;
        let mut out = vec![0.0; nd * nd];
        for i in 0..dofs {
            for j in 0..dofs {
                let o = (i * dofs + j) * n * n;
                for p in 0..n {
                    for q in 0..n {
                        out[(p * dofs + i) * nd + q * dofs + j] = self.v[o + p * n + q];
                    }
                }
            }
        }
        out
    }
}

/// `LinearForms_UdotV`: `G(p, q) += sum_t U(t, p) V(t, q) w(t) [alpha(t)]`.
pub(crate) fn udotv(g: &mut [f64], n: usize, ngp: usize, u: &[f64], v: &[f64], w: &[f64], alpha: Option<&[f64]>) {
    udotv_strided(g, n, n, ngp, u, v, w, alpha)
}

/// `VECTOR_BLOCK_LENGTH` and `VECTOR_SMALL_THRESH` of Types.F90: the
/// LinearForms routines take the integration points in blocks of 128 and
/// sum a block of fewer than 9 point by point, a larger one through BLAS.
const VECTOR_BLOCK_LENGTH: usize = 128;
const VECTOR_SMALL_THRESH: usize = 9;

/// [`udotv`] on the first `n` of `stride` functions per point
/// (`LinearForms_UdotV(m, n, ...)` on a basis array of more columns). A
/// small block adds `U(l,i) V(l,j) w(l) [alpha(l)]` point by point; a large
/// one forms `wrk(l,j) = w(l) [alpha(l)] V(l,j)` and adds, through the
/// reference BLAS `DGEMM('T','N')` the golden build links, the sum over
/// the block `TEMP = sum_l U(l,i) wrk(l,j)` to `G(i,j)`.
#[allow(clippy::too_many_arguments)]
fn udotv_strided(
    g: &mut [f64],
    n: usize,
    stride: usize,
    ngp: usize,
    u: &[f64],
    v: &[f64],
    w: &[f64],
    alpha: Option<&[f64]>,
) {
    let mut wrk = vec![0.0; VECTOR_BLOCK_LENGTH.min(ngp) * n];
    for ii in (0..ngp).step_by(VECTOR_BLOCK_LENGTH) {
        let iin = (ii + VECTOR_BLOCK_LENGTH).min(ngp);
        if iin - ii < VECTOR_SMALL_THRESH {
            for t in ii..iin {
                for p in 0..n {
                    for q in 0..n {
                        g[p * n + q] += match alpha {
                            None => u[t * stride + p] * v[t * stride + q] * w[t],
                            Some(a) => u[t * stride + p] * v[t * stride + q] * w[t] * a[t],
                        };
                    }
                }
            }
            continue;
        }
        for (l, t) in (ii..iin).enumerate() {
            let wt = match alpha {
                None => w[t],
                Some(a) => w[t] * a[t],
            };
            for q in 0..n {
                wrk[l * n + q] = wt * v[t * stride + q];
            }
        }
        for q in 0..n {
            for p in 0..n {
                let mut temp = 0.0;
                for (l, t) in (ii..iin).enumerate() {
                    temp += u[t * stride + p] * wrk[l * n + q];
                }
                g[p * n + q] += temp;
            }
        }
    }
}

/// `LinearForms_UdotF`: `F(p) += sum_t U(t, p) f(t) w(t)`, a block of 9
/// points or more as `wrk(l) = w(l) f(l)` through the reference BLAS
/// `DGEMV('T')`: `F(p) += sum_l U(l, p) wrk(l)`.
pub(crate) fn udotf(out: &mut [f64], n: usize, ngp: usize, u: &[f64], w: &[f64], f: &[f64]) {
    for ii in (0..ngp).step_by(VECTOR_BLOCK_LENGTH) {
        let iin = (ii + VECTOR_BLOCK_LENGTH).min(ngp);
        if iin - ii < VECTOR_SMALL_THRESH {
            for t in ii..iin {
                for p in 0..n {
                    out[p] += u[t * n + p] * f[t] * w[t];
                }
            }
            continue;
        }
        let wrk: Vec<f64> = (ii..iin).map(|t| w[t] * f[t]).collect();
        for (p, o) in out.iter_mut().enumerate().take(n) {
            let mut temp = 0.0;
            for (l, t) in (ii..iin).enumerate() {
                temp += u[t * n + p] * wrk[l];
            }
            *o += temp;
        }
    }
}

/// The local stiffness matrix, force vector and (if asked) mass matrix of
/// one bulk element. `out` is resized to `n * (dim + 1)`.
pub fn incompressible_bulk_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &IncompressibleBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), IncompressibleError> {
    let points = quad.gauss_points(inp.etype, inp.np);
    incompressible_bulk_local_with(basis, &points, inp.xyz.len(), inp, out)
}

/// [`incompressible_bulk_local`] for `nf >= n` basis functions (the nodal
/// ones first, then the edge, face and bubble functions of a p element:
/// `LocalBulkMatrix(Element, n, nd, ntot)` with `ntot = nf`) on the given
/// rule. `inp.solution` holds `nf` entries; material data and loads are
/// interpolated with the nodal functions. `out` is resized to
/// `nf * (dim + 1)`; see [`pin_pressure`] for the pressure of a
/// Taylor-Hood element.
pub fn incompressible_bulk_local_with(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nf: usize,
    inp: &IncompressibleBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), IncompressibleError> {
    incompressible_bulk_local_sums(basis, points, nf, inp, out, None)
}

/// `Save Viscosity`'s sums of one element at its `n` nodes (zero without a
/// `Viscosity Model`, as `EffectiveViscosityVec` returns before them): the
/// viscosity, the squared shear rate `ss` (before any critical rate) and
/// the weight, each integrated against the nodal functions.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ViscositySums {
    pub viscosity: Vec<f64>,
    pub shear_rate: Vec<f64>,
    pub weight: Vec<f64>,
    /// The effective viscosity and the squared shear rate `ss` at each
    /// integration point (empty without a `Viscosity Model`), for the
    /// elemental and integration point `Viscosity` / `Shearrate` fields.
    pub viscosity_points: Vec<f64>,
    pub shear_rate_points: Vec<f64>,
}

/// [`incompressible_bulk_local_with`], also filling `sums` when given.
pub fn incompressible_bulk_local_sums(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nf: usize,
    inp: &IncompressibleBulkInput<'_>,
    out: &mut LocalSystem,
    sums: Option<&mut ViscositySums>,
) -> Result<(), IncompressibleError> {
    incompressible_bulk_local_full(basis, points, nf, inp, out, sums, None)
}

/// [`incompressible_bulk_local_sums`], also filling `schur = (nd, matrix)`
/// when given: the pressure block of the block preconditioner
/// (`LocalBulkMatrix` with a `SchurSolver`), the `nd` x `nd` mass matrix of
/// the first `nd` functions weighted by `-1 / mu` (`LinearForms_UdotU` with
/// `weight_a = -1 / muvec * detJVec`), row-major.
pub fn incompressible_bulk_local_full(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nf: usize,
    inp: &IncompressibleBulkInput<'_>,
    out: &mut LocalSystem,
    sums: Option<&mut ViscositySums>,
    schur: Option<(usize, &mut Vec<f64>)>,
) -> Result<(), IncompressibleError> {
    let n = inp.xyz.len();
    let dim = inp.dim;
    let dofs = dim + 1;
    check_len("element nodes", inp.etype.n_nodes(), n)?;
    check_len("viscosity", n, inp.viscosity.len())?;
    check_len("load", n, inp.load.len())?;
    if let Some(s) = inp.solution {
        check_len("solution", nf, s.len())?;
    }
    if !(2..=3).contains(&dim) {
        return Err(IncompressibleError::Unsupported(format!("coordinate dimension {dim}")));
    }
    if nf < n {
        return Err(IncompressibleError::Unsupported(format!("{nf} basis functions for {n} nodes")));
    }
    let nd = nf * dofs;
    let stokes = inp.stokes;
    let rho = inp.density;

    let ngp = points.len();
    if ngp == 0 {
        return Err(IncompressibleError::NoQuadrature(inp.etype.0));
    }

    // BasisVec(t, p), dBasisdxVec(t, p, a) as bas / dbs[a], and the weights.
    let mut be = BasisEval::default();
    let mut bas = vec![0.0; ngp * nf];
    let mut dbs = [vec![0.0; ngp * nf], vec![0.0; ngp * nf], vec![0.0; ngp * nf]];
    let mut detj = vec![0.0; ngp];
    for (t, qp) in points.iter().enumerate() {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(IncompressibleError::Basis)?;
        if be.basis.len() < nf {
            return Err(IncompressibleError::Unsupported(format!("{} basis functions for {nf} dofs", be.basis.len())));
        }
        detj[t] = be.det_j * qp.weight;
        for p in 0..nf {
            bas[t * nf + p] = be.basis[p];
            for (a, d) in dbs.iter_mut().enumerate() {
                d[t * nf + p] = be.dbasis_dx[p][a];
            }
        }
    }

    // Axisymmetric: the measure is r dr dz; `plain` keeps dr dz for the hoop
    // terms, which carry one power of r less.
    if inp.axisymmetric && (inp.gradp || inp.div_curl) {
        return Err(IncompressibleError::Unsupported(
            "Axi Symmetric with GradP or Div-Curl Discretization".into(),
        ));
    }
    let plain = detj.clone();
    let mut radius = vec![0.0; ngp];
    if inp.axisymmetric {
        for t in 0..ngp {
            radius[t] = (0..n).map(|k| bas[t * nf + k] * inp.xyz[k][0]).sum();
            detj[t] *= radius[t];
        }
    }

    // Velocity and pressure of the previous iterate at the points: the DGEMM
    // of LocalBulkMatrix runs over the `n` nodal functions only (the
    // velocity gradient below takes all `nf`).
    let mut velopres = vec![[0.0; 4]; ngp];
    if let Some(sol) = inp.solution {
        for (t, vp) in velopres.iter_mut().enumerate() {
            for (k, x) in vp.iter_mut().enumerate().take(dofs) {
                *x = (0..n).map(|p| bas[t * nf + p] * sol[p][k]).sum();
            }
        }
    }

    if let Some(kf) = inp.ke_fields {
        check_len("kinetic energy", n, kf.kinetic_energy.len())?;
        check_len("kinetic dissipation", n, kf.dissipation.len())?;
        if let Some(v2) = kf.v2 {
            check_len("v2", n, v2.len())?;
        }
    }
    if let Some(tv) = inp.sa_fields {
        check_len("turbulent viscosity", n, tv.len())?;
    }
    if let Some(f) = inp.sst_fields {
        for (what, v) in ["kinetic energy", "kinetic dissipation", "wall distance"].into_iter().zip(f) {
            check_len(what, n, v.len())?;
        }
    }
    // sst k-omega: K, omega and F2's TANH argument at the points, the TANH
    // taken over all of them below.
    let mut sst_at = vec![[0.0; 3]; ngp];
    let mut mu = at_points(inp.viscosity, &bas, nf, ngp);
    // ViscDerVec, for the Newton linearization; ss for Save Viscosity.
    let mut mu_der = vec![0.0; ngp];
    let mut ss_at = vec![0.0; ngp];
    if let Some(model) = inp.viscosity_model {
        let Some(sol) = inp.solution else {
            return Err(IncompressibleError::Unsupported("a Viscosity Model with Linear Equation = True".into()));
        };
        for t in 0..ngp {
            let du = |i: usize, j: usize| -> f64 { (0..nf).map(|k| dbs[i][t * nf + k] * sol[k][j]).sum() };
            let mut ss = 0.0;
            for i in 0..dim {
                for j in 0..dim {
                    ss += (du(i, j) + du(j, i)).powi(2);
                }
            }
            ss_at[t] = 0.5 * ss;
            if let ViscosityModel::Turbulent(kp) = model {
                let Some(kf) = inp.ke_fields else {
                    return Err(IncompressibleError::Unsupported("a k-epsilon viscosity without its fields".into()));
                };
                // InterpVar: MATMUL(BasisVec(1:ngp,1:n), values).
                let at = |v: &[f64]| (0..n).fold(0.0, |acc, k| acc + bas[t * nf + k] * v[k]);
                let v2 = kf.v2.map_or(0.0, at);
                mu[t] = kp.at(mu[t], rho, at(kf.kinetic_energy), at(kf.dissipation), v2);
                continue;
            }
            if let ViscosityModel::KOmega = model {
                let Some(kf) = inp.ke_fields else {
                    return Err(IncompressibleError::Unsupported("a k-omega viscosity without its fields".into()));
                };
                // InterpVar: MATMUL(BasisVec(1:ngp,1:n), values).
                let at = |v: &[f64]| (0..n).fold(0.0, |acc, k| acc + bas[t * nf + k] * v[k]);
                let e = at(kf.dissipation).max(1.0e-10);
                mu[t] += rho * at(kf.kinetic_energy) / e;
                continue;
            }
            if let ViscosityModel::Sst = model {
                let Some([kn, en, dn]) = inp.sst_fields else {
                    return Err(IncompressibleError::Unsupported("an SST k-omega viscosity without its fields".into()));
                };
                // InterpVar: MATMUL(BasisVec(1:ngp,1:n), values).
                let at = |v: &[f64]| (0..n).fold(0.0, |acc, k| acc + bas[t * nf + k] * v[k]);
                let k = at(kn);
                let e = at(en).max(1.0e-10);
                let d = at(dn).max(1.0e-10);
                let a = (2.0 * k.sqrt() / (0.09 * e * d)).max(500.0 * mu[t] / (rho * e * (d * d)));
                sst_at[t] = [k, e, a * a];
                continue;
            }
            if let ViscosityModel::SpalartAllmaras = model {
                let Some(tv) = inp.sa_fields else {
                    return Err(IncompressibleError::Unsupported("a Spalart-Allmaras viscosity without its field".into()));
                };
                // InterpVar: MATMUL(BasisVec(1:ngp,1:n), values).
                let tv = (0..n).fold(0.0, |acc, k| acc + bas[t * nf + k] * tv[k]);
                mu[t] = elmer_physics_flow::spalart_allmaras_viscosity(mu[t], rho, tv);
                continue;
            }
            if let ViscosityModel::Glen(g) = model {
                let (temp, ehf) = match inp.glen_fields {
                    Some(gf) => (
                        (0..n).map(|k| bas[t * nf + k] * gf.relative_temperature[k]).sum(),
                        (0..n).map(|k| bas[t * nf + k] * gf.enhancement[k]).sum(),
                    ),
                    None => (0.0, 1.0),
                };
                let (m, dm) = g.at(0.5 * ss, temp, ehf);
                mu[t] = m;
                if inp.newton {
                    mu_der[t] = dm;
                }
                continue;
            }
            if inp.newton {
                mu_der[t] = model.derivative(mu[t], 0.5 * ss);
            }
            mu[t] = model.viscosity(mu[t], 0.5 * ss);
        }
        if let ViscosityModel::Sst = model {
            // F2Vec(1:ngp) = TANH(...): gfortran -O3 vectorizes the loop, a
            // pair of points through libmvec's two-lane tanh and an odd last
            // point through scalar tanh.
            let f2 = elmer_fe::libmvec::tanh_vec_loop(&sst_at.iter().map(|a| a[2]).collect::<Vec<_>>());
            for t in 0..ngp {
                let [k, e, _] = sst_at[t];
                mu[t] += 0.31 * rho * k / (0.31 * e).max(ss_at[t].sqrt() * f2[t]);
            }
        }
    }
    if let Some(sm) = sums {
        let has = inp.viscosity_model.is_some();
        sm.viscosity = vec![0.0; n];
        sm.shear_rate = vec![0.0; n];
        sm.weight = vec![0.0; n];
        sm.viscosity_points = if has { mu.clone() } else { Vec::new() };
        sm.shear_rate_points = if has { ss_at.clone() } else { Vec::new() };
        if has {
            for i in 0..n {
                for t in 0..ngp {
                    let b = bas[t * nf + i] * detj[t];
                    sm.viscosity[i] += b * mu[t];
                    sm.shear_rate[i] += b * ss_at[t];
                    sm.weight[i] += b;
                }
            }
        }
    }
    let mut rhovec = vec![rho; ngp];
    // d(rho)/dx_i of a compressibility model (zero without one).
    let mut drhodx = vec![[0.0; 3]; ngp];
    if let Some(cm) = inp.compress {
        let temps = cm.temperature;
        check_len("temperature", n, temps.len())?;
        for t in 0..ngp {
            let temp: f64 = (0..n).map(|k| bas[t * nf + k] * temps[k]).sum();
            let dtemp: [f64; 3] = std::array::from_fn(|i| match i < dim {
                true => (0..n).map(|k| dbs[i][t * nf + k] * temps[k]).sum(),
                false => 0.0,
            });
            match cm.model {
                CompressModel::Thermal { beta, t_ref } => {
                    rhovec[t] = rho * (1.0 - beta * (temp - t_ref));
                    for i in 0..dim {
                        drhodx[t][i] = -rho * beta * dtemp[i];
                    }
                }
                CompressModel::PerfectGas { gas_constant, p_ref } => {
                    let Some(sol) = inp.solution else {
                        return Err(IncompressibleError::Unsupported(
                            "Compressibility Model = Perfect Gas with Linear Equation = True".into(),
                        ));
                    };
                    // The pressure at the point from the nodal functions (the
                    // velocity DGEMM), its gradient from all of them.
                    let p = velopres[t][dim] + p_ref;
                    rhovec[t] = p / (gas_constant * temp);
                    for i in 0..dim {
                        let dp: f64 = (0..nf).map(|k| dbs[i][t * nf + k] * sol[k][dim]).sum();
                        drhodx[t][i] = rhovec[t] / p * dp - rhovec[t] / temp * dtemp[i];
                    }
                }
            }
        }
    }

    // Body force, with the continuity row empty.
    let mut load_at = vec![[0.0; 4]; ngp];
    for i in 0..dim {
        let col: Vec<f64> = inp.load.iter().map(|l| l[i]).collect();
        let lv = at_points(&col, &bas, nf, ngp);
        for t in 0..ngp {
            load_at[t][i] = if inp.specific_load { lv[t] } else { rhovec[t] * lv[t] };
        }
    }
    if let Some(b) = inp.boussinesq {
        check_len("temperature", n, b.temperature.len())?;
        for t in 0..ngp {
            let temp: f64 = (0..n).map(|k| bas[t * nf + k] * b.temperature[k]).sum();
            for i in 0..dim {
                load_at[t][i] -= rho * b.gravity[i] * b.beta * (temp - b.t_ref);
            }
        }
    }
    // The d(rho)/dt half of a compressible continuity source, as a load.
    if let Some((tprev, dt)) = inp.compress.and_then(|c| c.transient) {
        let cm = inp.compress.expect("transient implies a model");
        check_len("previous temperature", n, tprev.len())?;
        for t in 0..ngp {
            let temp: f64 = (0..n).map(|k| bas[t * nf + k] * cm.temperature[k]).sum();
            let tp: f64 = (0..n).map(|k| bas[t * nf + k] * tprev[k]).sum();
            load_at[t][dim] = match cm.model {
                CompressModel::Thermal { beta, t_ref } => {
                    let rho_prev = rho * (1.0 - beta * (tp - t_ref));
                    (rhovec[t] - rho_prev) / (rhovec[t] * dt)
                }
                CompressModel::PerfectGas { .. } => -(temp - tp) / (temp * dt),
            };
        }
    }

    // GradVec(t, i, j) = d u_i / d x_j of the previous iterate.
    let mut grad = vec![[[0.0; 3]; 3]; ngp];
    if inp.newton {
        let sol = inp.solution;
        for (t, g) in grad.iter_mut().enumerate() {
            for i in 0..dim {
                for j in 0..dim {
                    g[i][j] = sol.map_or(0.0, |s| (0..nf).map(|q| dbs[j][t * nf + q] * s[q][i]).sum());
                }
            }
        }
        if !stokes {
            for t in 0..ngp {
                for i in 0..dim {
                    let s: f64 = (0..dim).map(|j| grad[t][i][j] * velopres[t][j]).sum();
                    load_at[t][i] += rhovec[t] * s;
                }
            }
        }
    }

    let mut so = Blocks::new(nf, dofs);
    let mut mass = if inp.want_mass { Some(Blocks::new(nf, dofs)) } else { None };
    // The viscosity derivative's Jacobian (JacOrd): with the strain rate
    // e = (grad u + grad u^T) / 2 of the previous iterate and
    // g_i(q) = e_ik d phi_q / dx_k, J(j, i) += 8 mu' g_j(p) g_i(q); then
    // STIFF += J and FORCE += J SOL.
    let mut jac_force = vec![[0.0; 3]; nf];
    if inp.newton && mu_der.iter().any(|&d| d != 0.0) {
        let sol = inp.solution.expect("a viscosity model needs the previous iterate");
        let w: Vec<f64> = (0..ngp).map(|t| mu_der[t] * detj[t] * 8.0).collect();
        let mut g = vec![vec![0.0; ngp * nf]; dim];
        for t in 0..ngp {
            for (i, gi) in g.iter_mut().enumerate() {
                for q in 0..nf {
                    gi[t * nf + q] = (0..dim)
                        .map(|k| (grad[t][i][k] + grad[t][k][i]) / 2.0 * dbs[k][t * nf + q])
                        .sum();
                }
            }
        }
        for i in 0..dim {
            for j in 0..dim {
                let mut blk = vec![0.0; nf * nf];
                udotv(&mut blk, nf, ngp, &g[j], &g[i], &w, None);
                for p in 0..nf {
                    jac_force[p][j] += (0..nf).map(|q| blk[p * nf + q] * sol[q][i]).sum::<f64>();
                }
                for (x, b) in so.at(j, i).iter_mut().zip(&blk) {
                    *x += b;
                }
            }
        }
    }
    // A transient perfect gas: the pressure half of d(rho)/dt,
    // -(1/(p + p0)) (dp/dt, q).
    if let (Some(m), Some(cm)) = (mass.as_mut(), inp.compress.filter(|c| c.transient.is_some())) {
        if let CompressModel::PerfectGas { p_ref, .. } = cm.model {
            let w: Vec<f64> = (0..ngp).map(|t| -detj[t] / (velopres[t][dim] + p_ref)).collect();
            udotv(m.at(dim, dim), nf, ngp, &bas, &bas, &w, None);
        }
    }

    let weight_a: Vec<f64> = (0..ngp).map(|t| mu[t] * detj[t]).collect();
    // Viscous terms.
    if inp.div_curl {
        let weight_b: Vec<f64> = weight_a.iter().map(|w| -w).collect();
        let weight_c: Vec<f64> = weight_a.iter().map(|w| 4.0 / 3.0 * w).collect();
        for i in 0..dim {
            for j in 0..dim {
                udotv(so.at(i, j), nf, ngp, &dbs[i], &dbs[j], &weight_c, None);
                if i == j {
                    for k in 0..dim {
                        if k != i {
                            udotv(so.at(i, j), nf, ngp, &dbs[k], &dbs[k], &weight_a, None);
                        }
                    }
                } else {
                    udotv(so.at(i, j), nf, ngp, &dbs[j], &dbs[i], &weight_b, None);
                }
            }
        }
    } else {
        for i in 0..dim {
            for j in 0..dim {
                udotv(so.at(i, i), nf, ngp, &dbs[j], &dbs[j], &weight_a, None);
                udotv(so.at(i, j), nf, ngp, &dbs[j], &dbs[i], &weight_a, None);
            }
        }
        // The hoop stress 2 mu u_r v_r / r of the radial component.
        if inp.axisymmetric {
            let hoop: Vec<f64> = (0..ngp).map(|t| 2.0 * mu[t] * plain[t] / radius[t]).collect();
            udotv(so.at(0, 0), nf, ngp, &bas, &bas, &hoop, None);
        }
    }

    // Pressure gradient and continuity.
    let neg_detj: Vec<f64> = detj.iter().map(|d| -d).collect();
    for i in 0..dim {
        let blk = if inp.gradp {
            udotv(so.at(i, dim), nf, ngp, &bas, &dbs[i], &detj, None);
            so.at(i, dim).to_vec()
        } else {
            udotv(so.at(i, dim), nf, ngp, &dbs[i], &bas, &neg_detj, None);
            // div(v) r = r dv_r/dr + v_r + r dv_z/dz: the -p v_r term.
            if inp.axisymmetric && i == 0 {
                let neg_plain: Vec<f64> = plain.iter().map(|d| -d).collect();
                udotv(so.at(i, dim), nf, ngp, &bas, &bas, &neg_plain, None);
            }
            so.at(i, dim).to_vec()
        };
        let tr = so.at(dim, i);
        for p in 0..nf {
            for q in 0..nf {
                tr[p * nf + q] = blk[q * nf + p];
            }
        }
    }

    // The u.grad(rho) half of a compressible continuity equation:
    // (-(1/rho) d(rho)/dx_i u_i, q).
    if inp.compress.is_some() {
        for i in 0..dim {
            let w: Vec<f64> = (0..ngp).map(|t| -detj[t] * drhodx[t][i] / rhovec[t]).collect();
            udotv(so.at(dim, i), nf, ngp, &bas, &bas, &w, None);
        }
    }

    // Pressure stabilization.
    let mut tau = vec![0.0; ngp];
    let mut conv = vec![0.0; ngp * nf];
    let kfam = family_constant(inp.etype);
    let h_stab = match inp.pstab.hmode {
        HMode::Default => inp.pstab.hk,
        HMode::LongestEdge => elmer_fe::element_diameter(inp.etype, inp.xyz, true),
        HMode::Volume => detj.iter().sum::<f64>().powf(1.0 / element_dim(inp.etype) as f64),
    };
    if h_stab <= 0.0 {
        return Err(IncompressibleError::ZeroElementSize);
    }
    if stokes {
        for t in 0..ngp {
            tau[t] = inp.pstab.coeff * kfam * h_stab.powi(2) / mu[t];
        }
    } else {
        for t in 0..ngp {
            let vnorm = (0..dim).map(|k| velopres[t][k].powi(2)).sum::<f64>().sqrt();
            tau[t] = if rhovec[t] * vnorm * h_stab > 0.0 {
                let pe = (2.0 * kfam * rhovec[t] * vnorm * h_stab / mu[t]).min(1.0);
                h_stab * pe / (2.0 * rhovec[t] * vnorm)
            } else {
                kfam * h_stab.powi(2) / mu[t]
            };
            tau[t] *= inp.pstab.coeff;
        }
        for k in 0..dim {
            for t in 0..ngp {
                for q in 0..nf {
                    conv[t * nf + q] += rhovec[t] * velopres[t][k] * dbs[k][t * nf + q];
                }
            }
        }
    }
    let wa: Vec<f64> = (0..ngp).map(|t| -tau[t] * detj[t]).collect();
    let wb: Vec<f64> = (0..ngp).map(|t| tau[t] * detj[t]).collect();
    for i in 0..dim {
        udotv(so.at(dim, dim), nf, ngp, &dbs[i], &dbs[i], &wa, None);
    }
    if !stokes {
        for j in 0..dim {
            udotv(so.at(dim, j), nf, ngp, &dbs[j], &conv, &wa, None);
        }
        for i in 0..dim {
            udotv(so.at(i, i), nf, ngp, &conv, &conv, &wb, None);
        }
        for i in 0..dim {
            udotv(so.at(i, dim), nf, ngp, &conv, &dbs[i], &wb, None);
        }
        if let Some(m) = mass.as_mut() {
            let mut part = vec![0.0; nf * nf];
            udotv(&mut part, nf, ngp, &conv, &bas, &wb, Some(&rhovec));
            for i in 0..dim {
                for (x, p) in m.at(i, i).iter_mut().zip(&part) {
                    *x += p;
                }
            }
            for i in 0..dim {
                let mut part = vec![0.0; nf * nf];
                udotv(&mut part, nf, ngp, &dbs[i], &bas, &wa, Some(&rhovec));
                for (x, p) in m.at(dim, i).iter_mut().zip(&part) {
                    *x += p;
                }
            }
        }
        if inp.newton {
            for i in 0..dim {
                for j in 0..dim {
                    let al: Vec<f64> = (0..ngp).map(|t| rhovec[t] * grad[t][i][j]).collect();
                    udotv(so.at(i, j), nf, ngp, &conv, &bas, &wb, Some(&al));
                    udotv(so.at(dim, j), nf, ngp, &dbs[i], &bas, &wa, Some(&al));
                }
            }
        }
    }

    // Galerkin mass and convection.
    if !stokes {
        if let Some(m) = mass.as_mut() {
            let mut vm = vec![0.0; nf * nf];
            udotv(&mut vm, nf, ngp, &bas, &bas, &detj, Some(&rhovec));
            for i in 0..dim {
                for (x, p) in m.at(i, i).iter_mut().zip(&vm) {
                    *x += p;
                }
            }
        }
        let mut vm = vec![0.0; nf * nf];
        for k in 0..dim {
            let wk: Vec<f64> = (0..ngp).map(|t| rhovec[t] * velopres[t][k]).collect();
            // weight_a is the first weight of the Fortran call: detJ, with
            // rho*u_k as the extra factor.
            udotv(&mut vm, nf, ngp, &bas, &dbs[k], &detj, Some(&wk));
        }
        for i in 0..dim {
            for (x, p) in so.at(i, i).iter_mut().zip(&vm) {
                *x += p;
            }
        }
        if inp.newton {
            for i in 0..dim {
                for j in 0..dim {
                    let al: Vec<f64> = (0..ngp).map(|t| rhovec[t] * grad[t][i][j]).collect();
                    udotv(so.at(i, j), nf, ngp, &bas, &bas, &detj, Some(&al));
                }
            }
        }
    }

    // Loads.
    let mut force = vec![0.0; nd];
    for i in 0..dofs {
        let f: Vec<f64> = (0..ngp).map(|t| load_at[t][i]).collect();
        let mut part = vec![0.0; nf];
        udotf(&mut part, nf, ngp, &bas, &detj, &f);
        for p in 0..nf {
            force[p * dofs + i] = part[p];
        }
    }
    let mut part = vec![0.0; nf];
    for i in 0..dim {
        let f: Vec<f64> = (0..ngp).map(|t| load_at[t][i]).collect();
        udotf(&mut part, nf, ngp, &dbs[i], &wa, &f);
    }
    for p in 0..nf {
        force[p * dofs + dim] += part[p];
    }
    if !stokes {
        for i in 0..dim {
            let f: Vec<f64> = (0..ngp).map(|t| load_at[t][i]).collect();
            let mut part = vec![0.0; nf];
            udotf(&mut part, nf, ngp, &conv, &wb, &f);
            for p in 0..nf {
                force[p * dofs + i] += part[p];
            }
        }
    }

    for p in 0..nf {
        for i in 0..dim {
            force[p * dofs + i] += jac_force[p][i];
        }
    }

    if let Some((snd, pm)) = schur {
        if snd > nf {
            return Err(IncompressibleError::Unsupported(format!("{snd} pressure functions of {nf}")));
        }
        pm.clear();
        pm.resize(snd * snd, 0.0);
        // LinearForms_UdotU of the first nd functions.
        let w: Vec<f64> = (0..ngp).map(|t| -1.0 / mu[t] * detj[t]).collect();
        udotv_strided(pm, snd, nf, ngp, &bas, &bas, &w, None);
    }

    out.n = nd;
    out.stiff = so.scatter();
    out.force = force;
    out.damp = None;
    out.mass = mass.map(|m| m.scatter());
    Ok(())
}

/// The pressure of a p element without `Pressure Stabilization`
/// (`LocalBulkMatrix` for `nb = 0`): only the nodal pressure dofs are kept,
/// each pressure dof of the functions `n..` gets the row and column of a
/// zero Dirichlet condition. `local` has `nf * dofs` rows, node-major.
pub fn pin_pressure(local: &mut LocalSystem, n: usize, dofs: usize) {
    let m = local.n;
    for p in n..m / dofs {
        let i = p * dofs + dofs - 1;
        local.force[i] = 0.0;
        for j in 0..m {
            local.stiff[i * m + j] = 0.0;
            local.stiff[j * m + i] = 0.0;
        }
        local.stiff[i * m + i] = 1.0;
        if let Some(mass) = local.mass.as_mut() {
            for j in 0..m {
                mass[i * m + j] = 0.0;
                mass[j * m + i] = 0.0;
            }
        }
    }
}

/// `LCondensate(N = nd, nb, dim, M, K, F)` of a steady run: the velocity
/// components of the `nb` bubble functions (local rows `(nd + p) * dofs + i`,
/// `i < dim`) are eliminated against the `nd * dofs` retained rows; the
/// bubble pressure rows are dropped. `local` has `(nd + nb) * dofs` rows,
/// node-major, and is left with `nd * dofs`.
pub fn lcondensate(local: &mut LocalSystem, nd: usize, nb: usize, dim: usize) -> Result<(), IncompressibleError> {
    let dofs = dim + 1;
    let m = local.n;
    if m != (nd + nb) * dofs {
        return Err(IncompressibleError::Unsupported(format!("{m} local rows for {nd} + {nb} functions")));
    }
    let (c, b) = condensed_rows(nd, nb, dim);
    let (nc, nbb) = (c.len(), b.len());
    let k = |i: usize, j: usize| local.stiff[i * m + j];
    let inv = invert_kbb(local, &b)?;
    let kbb = |i: usize, j: usize| inv[i + j * nbb];
    // The MATMULs nest as written, each an inlined sum from the first
    // term: F(cdofs) - MATMUL(Klb, MATMUL(Kbb, Fb)) and
    // K(cdofs,cdofs) - MATMUL(Klb, MATMUL(Kbb, Kbl)).
    let kfb: Vec<f64> = (0..nbb).map(|i| (0..nbb).fold(0.0, |s, l| s + kbb(i, l) * local.force[b[l]])).collect();
    let mut kkbl = vec![0.0; nbb * nc];
    for i in 0..nbb {
        for (s, &cj) in c.iter().enumerate() {
            kkbl[i * nc + s] = (0..nbb).fold(0.0, |acc, l| acc + kbb(i, l) * k(b[l], cj));
        }
    }
    let mut stiff = vec![0.0; nc * nc];
    let mut force = vec![0.0; nc];
    for (r, &ci) in c.iter().enumerate() {
        force[r] = local.force[ci] - (0..nbb).fold(0.0, |acc, l| acc + k(ci, b[l]) * kfb[l]);
        for (s, &cj) in c.iter().enumerate() {
            stiff[r * nc + s] = k(ci, cj) - (0..nbb).fold(0.0, |acc, l| acc + k(ci, b[l]) * kkbl[l * nc + s]);
        }
    }
    local.n = nc;
    local.stiff = stiff;
    local.force = force;
    local.mass = None;
    local.damp = None;
    Ok(())
}

/// LCondensate's retained (`Cdofs`) and bubble velocity (`Bdofs`) rows.
fn condensed_rows(nd: usize, nb: usize, dim: usize) -> (Vec<usize>, Vec<usize>) {
    let dofs = dim + 1;
    let c = (0..nd * dofs).collect();
    let b = (0..nb).flat_map(|p| (0..dim).map(move |i| (nd + p) * dofs + i)).collect();
    (c, b)
}

/// `Kbb = K(Bdofs,Bdofs)` replaced by its inverse (`InvertMatrix`, its
/// `LUDecomp` included), column-major.
fn invert_kbb(local: &LocalSystem, b: &[usize]) -> Result<Vec<f64>, IncompressibleError> {
    let (m, nbb) = (local.n, b.len());
    let mut a = vec![0.0; nbb * nbb];
    for (j, &bj) in b.iter().enumerate() {
        for (i, &bi) in b.iter().enumerate() {
            a[i + j * nbb] = local.stiff[bi * m + bj];
        }
    }
    elmer_fe::invert_matrix(&mut a, nbb)
        .ok_or_else(|| IncompressibleError::Unsupported("a singular bubble block (LCondensate)".into()))?;
    Ok(a)
}

/// LCondensate of a transient run (`xprev`, `x` and the element's bubble
/// history given; "only works for the BDF(1) method"): `K += M / dt` and
/// `F += M xlprev / dt` over the whole local system, `xlprev` being `xprev`
/// (the previous timestep at the `nd` retained functions, node-major) with
/// `bubble_prev` (`dim` velocity components per bubble) at the bubble
/// velocity rows; then [`lcondensate`]. Returns the current bubble values
/// `Kbb^-1 (Fb - Kbl xl)` for the history, `xl` being the current iterate
/// at the retained rows.
#[allow(clippy::too_many_arguments)]
pub fn lcondensate_bdf1(
    local: &mut LocalSystem,
    nd: usize,
    nb: usize,
    dim: usize,
    dt: f64,
    xprev: &[f64],
    bubble_prev: &[f64],
    xl: &[f64],
) -> Result<Vec<f64>, IncompressibleError> {
    let m = local.n;
    let (c, b) = condensed_rows(nd, nb, dim);
    if m != (nd + nb) * (dim + 1) || xprev.len() != c.len() || xl.len() != c.len() || bubble_prev.len() != b.len() {
        return Err(IncompressibleError::Unsupported("LCondensate: inconsistent local sizes".into()));
    }
    let Some(mass) = local.mass.as_ref() else {
        return Err(IncompressibleError::Unsupported("LCondensate: a transient run without a mass matrix".into()));
    };
    let mut xlprev = vec![0.0; m];
    for (&i, &x) in c.iter().zip(xprev) {
        xlprev[i] = x;
    }
    for (&i, &x) in b.iter().zip(bubble_prev) {
        xlprev[i] = x;
    }
    for i in 0..m {
        let mx = (0..m).fold(0.0, |acc, j| acc + mass[i * m + j] * xlprev[j]);
        local.force[i] += mx / dt;
        for j in 0..m {
            local.stiff[i * m + j] += mass[i * m + j] / dt;
        }
    }
    let nbb = b.len();
    let inv = invert_kbb(local, &b)?;
    // MATMUL(Kbb, Fb - MATMUL(Kbl, xl)).
    let r: Vec<f64> = b
        .iter()
        .map(|&bi| local.force[bi] - c.iter().zip(xl).fold(0.0, |acc, (&cj, x)| acc + local.stiff[bi * m + cj] * x))
        .collect();
    let cur = (0..nbb).map(|p| (0..nbb).fold(0.0, |acc, q| acc + inv[p + q * nbb] * r[q])).collect();
    lcondensate(local, nd, nb, dim)?;
    Ok(cur)
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_fe::libmvec::svml_tanh;

    /// `sst k-omega` (TurbulentViscosityVec) at a triangle's three points:
    /// the TANH of the first two through libmvec's two-lane routine, the
    /// last through scalar tanh, as gfortran -O3 vectorizes `F2Vec(1:ngp)`.
    #[test]
    fn sst_viscosity_pairs_the_points() {
        let xyz = [[0.0, 0.0, 0.0], [0.04, 0.0, 0.0], [0.01, 0.03, 0.0]];
        let solution = [[0.0, 0.0, 0.0, 0.0], [0.9, 0.1, 0.0, 0.0], [0.3, -0.2, 0.0, 0.0]];
        let (k, w, d) = ([2.3e-3, 3.1e-3, 1.2e-3], [8.0, 12.0, 10.0], [0.1, 0.12, 0.09]);
        let mu0 = 1.0 / 43000.0;
        let inp = IncompressibleBulkInput {
            etype: ElementType(303),
            xyz: &xyz,
            dim: 2,
            density: 1.2,
            viscosity: &[mu0; 3],
            load: &[[0.0; 3]; 3],
            solution: Some(&solution),
            stokes: false,
            newton: false,
            want_mass: false,
            gradp: false,
            div_curl: false,
            specific_load: false,
            pstab: PressureStab { coeff: 1.0, hmode: HMode::Default, hk: 0.03 },
            np: None,
            compress: None,
            axisymmetric: false,
            viscosity_model: Some(ViscosityModel::Sst),
            glen_fields: None,
            ke_fields: None,
            sa_fields: None,
            sst_fields: Some([&k, &w, &d]),
            boussinesq: None,
        };
        let basis = elmer_fe::ElementInfoVec { cdim: 2 };
        let points = elmer_fe::ElmerQuadrature.gauss_points(ElementType(303), None);
        assert_eq!(points.len(), 3);
        let mut out = LocalSystem::zeros(0);
        let mut sums = ViscositySums::default();
        incompressible_bulk_local_sums(&basis, &points, 3, &inp, &mut out, Some(&mut sums)).unwrap();
        let mut be = BasisEval::default();
        for (t, qp) in points.iter().enumerate() {
            basis.eval(ElementType(303), &xyz, qp.uvw, &mut be).unwrap();
            let at = |v: &[f64; 3]| (0..3).fold(0.0, |acc, i| acc + be.basis[i] * v[i]);
            let (kt, wt, dt) = (at(&k), at(&w).max(1.0e-10), at(&d).max(1.0e-10));
            let a = (2.0 * kt.sqrt() / (0.09 * wt * dt)).max(500.0 * mu0 / (1.2 * wt * (dt * dt)));
            let f2 = if t < 2 { svml_tanh(a * a) } else { (a * a).tanh() };
            let ss = sums.shear_rate_points[t];
            assert!(ss.sqrt() * f2 > 0.31 * wt, "the F2 side of the limiter");
            // Here the two routines round each point's F2 differently.
            assert_ne!(svml_tanh(a * a), (a * a).tanh());
            let want = mu0 + 0.31 * 1.2 * kt / (0.31 * wt).max(ss.sqrt() * f2);
            assert_eq!(sums.viscosity_points[t].to_bits(), want.to_bits(), "point {t}");
        }
    }
}
