//! `HydrostaticNSSolver` (HydrostaticNS.F90, reached also through its
//! `HydrostaticNSVec` front, HydrostaticNSVec.F90): the first order
//! (Blatter-Pattyn) Stokes approximation of ice flow, solving the horizontal
//! velocity `(u_x, u_y)` on a mesh extruded along `z` and integrating the
//! vertical velocity and the hydrostatic pressure along the columns of nodes
//! afterwards (`PopulateDerivedFields`).
//!
//! Ported: the `glen` viscosity with `Set Arrhenius Factor` (Picard and the
//! Newton linearization of `EffectiveViscosityVec`), constant body forces
//! with the third component projected through the gradient of the `Height`
//! (`LocalBulkMatrix`), `Slip Coefficient` and `Surface Traction` on the
//! boundary (`LocalBoundaryMatrix`), elemental `Shearrate` / `Viscosity`
//! fields, `InitializeHeightField`, and `PopulateDerivedFields` with `LocalDuz`
//! into a 3 or 4 component velocity vector (pressure correction and average
//! velocity included). Elements are the `p:1` of `_Init0` without bubbles.
//!
//! Refused: the other viscosity models and the temperature-dependent glen
//! rate factor, the friction laws, normal pressures (`External Pressure`,
//! `Normal Surface Traction`, `Internal Pressure`), `Save Viscosity` / `Save
//! Slip`, line search, varying density or body forces within an element,
//! velocity given as separate component variables, and parallel runs.

// A transliteration of Fortran loops over `1:dofs` and `1:dim` that index
// several arrays by the same component number.
#![allow(clippy::needless_range_loop)]

use std::sync::OnceLock;

use elmer_core::{BasisEval, ElemId, ElementBasis, ElementType, FieldKind, LocalSystem, ParamMap, Params, QuadPoint, Value, NO_DOF};
use elmer_fe::libmvec::pow_vec_loop;
use elmer_solver::{LineSearch, Solver, SolverCtx, SolverError, SolverRegistry};

use crate::bulk::{udotf, udotv};
use crate::solver::{add_new, flag, has_prefix, newton_active, node_xyz, reorder, slot_params_mut};

const CALLER: &str = "HydrostaticNSSolver";
const DERIVED: &str = "HydrostaticNSVec";

/// `Procedure = "HydrostaticNS" "HydrostaticNSSolver"` and its front
/// `"HydrostaticNSVec" "HydrostaticNSSolver"`.
pub const HYDROSTATIC_ENTRIES: [(&str, &str); 2] =
    [("HydrostaticNS", "HydrostaticNSSolver"), ("HydrostaticNSVec", "HydrostaticNSSolver")];

/// `DetectExtrudedStructure(Mesh, Solver, UpNodePointer, DownNodePointer)`
/// for the solver section: the up and down pointers (0-based node indexes,
/// the end of a column pointing at itself).
pub type UpDownPointers = fn(&SolverCtx<'_>, &ParamMap) -> Result<(Vec<usize>, Vec<usize>), SolverError>;

static UP_DOWN: OnceLock<UpDownPointers> = OnceLock::new();

/// Installs the extruded structure detection the solver uses. Returns
/// `false` if one is already installed.
pub fn install_up_down(f: UpDownPointers) -> bool {
    UP_DOWN.set(f).is_ok()
}

/// Registers both procedure names.
pub fn register_hydrostatic(registry: &mut SolverRegistry) {
    for (lib, entry) in HYDROSTATIC_ENTRIES {
        registry.register(lib, entry, |_| Ok(Box::new(HydrostaticNsSolver::default())));
    }
}

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

/// The keywords `HydrostaticNSSolver_Init0` and `_init` add to the solver
/// section (HydrostaticNS.F90:1546-1626, `ListAddNew*`): the `p:1` element,
/// the two-component horizontal velocity, `Active Coordinate = 3` for the
/// extruded structure and the bubbles kept out of the global system. Called
/// before the mesh and the variables are made.
pub fn hydrostatic_defaults(p: &mut ParamMap) {
    add_new(p, "Element", Value::Str("p:1".into()));
    add_new(p, "Variable", Value::Str("HorizontalVelocity[HorizontalVelocity:2]".into()));
    add_new(p, "Active Coordinate", Value::Integer(vec![3]));
    add_new(p, "Bubbles in Global System", Value::Logical(false));
}

/// `EffectiveViscosityVec`'s `glen` model with `Set Arrhenius Factor`
/// (HydrostaticNS.F90:370-386).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct HydroGlen {
    /// `Glen Exponent` (c2).
    pub exponent: f64,
    /// `Critical Shear Rate`, if given.
    pub critical: Option<f64>,
    /// `Arrhenius Factor`.
    pub arrhenius: f64,
}

impl HydroGlen {
    /// `s = ss/4` raised to `c3 = Critical Shear Rate^2` (c3 is
    /// ListGetElementReal's zero when the keyword is not found).
    fn clamped(&self, ss: f64) -> (f64, f64) {
        let mut s = ss / 4.0;
        let mut c3 = 0.0;
        if let Some(c) = self.critical {
            c3 = c * c;
            if s < c3 {
                s = c3;
            }
        }
        (s, c3)
    }

    /// `ViscDerVec` at a point: under `WHERE( s(1:ngp) > c3 )`
    /// (HydrostaticNS.F90:382-383), zero elsewhere. The masked assignment is
    /// not vectorized in the release build, so its `s**(e-1)` is the scalar
    /// `pow`: with libmvec's `pow` here the third (first Newton) linear
    /// solve of HydrostaticNSVec-ISMIP-HOM-C drifts from the pristine
    /// release's residual history, with the scalar one every solve and
    /// field is bitwise golden.
    fn der(&self, s: f64, c3: f64) -> f64 {
        let c2 = self.exponent;
        if s > c3 {
            0.5 * self.arrhenius.powf(-1.0 / c2) * ((1.0 / c2) - 1.0) / 2.0 * s.powf(((1.0 / c2) - 1.0) / 2.0 - 1.0) / 4.0
        } else {
            0.0
        }
    }

    /// The viscosity and `ViscDerVec` at a single point of `ss` (the
    /// squared shear rate with the factor 4 of the Fortran), as a scalar
    /// evaluation computes them.
    pub fn at(&self, ss: f64) -> (f64, f64) {
        let c2 = self.exponent;
        let (s, c3) = self.clamped(ss);
        let mu = 0.5 * self.arrhenius.powf(-1.0 / c2) * s.powf(((1.0 / c2) - 1.0) / 2.0);
        (mu, self.der(s, c3))
    }

    /// The viscosity and `ViscDerVec` at the points of an element, as
    /// EffectiveViscosityVec's `ViscVec(1:ngp) = 0.5_dp *
    /// (ArrheniusFactor)**(-1.0_dp/c2) * s(1:ngp)**(((1.0_dp/c2)-1.0_dp)/2.0_dp)`
    /// (HydrostaticNS.F90:379) runs in the release build: a vectorized
    /// loop, so `s**e` takes libmvec's two-lane `pow` for each pair of
    /// points and the scalar `pow` for an odd last one ([`pow_vec_loop`]).
    /// With it the second linear system of HydrostaticNSVec-ISMIP-HOM-C is
    /// bitwise equal to the pristine release's; scalar `pow` misses about
    /// one point in four by an ulp.
    pub fn at_points(&self, ss: &[f64]) -> Vec<(f64, f64)> {
        let c2 = self.exponent;
        let sc: Vec<(f64, f64)> = ss.iter().map(|&x| self.clamped(x)).collect();
        let s: Vec<f64> = sc.iter().map(|x| x.0).collect();
        let p = pow_vec_loop(&s, &vec![((1.0 / c2) - 1.0) / 2.0; s.len()]);
        let pa = self.arrhenius.powf(-1.0 / c2);
        sc.iter().zip(&p).map(|(&(s, c3), &p)| (0.5 * pa * p, self.der(s, c3))).collect()
    }
}

/// `BasisVec(t, p)`, `dBasisdxVec(t, p, a)` and `DetJVec(t) * IP % s(t)` of
/// an element (`ElementInfoVec`, or `ElementInfo` point by point for a
/// boundary element), `n` functions per point.
struct Points {
    n: usize,
    ngp: usize,
    bas: Vec<f64>,
    dbs: [Vec<f64>; 3],
    detj: Vec<f64>,
    weight: Vec<f64>,
}

impl Points {
    fn eval(basis: &dyn ElementBasis, etype: ElementType, xyz: &[[f64; 3]], points: &[QuadPoint], n: usize) -> Result<Self, SolverError> {
        let ngp = points.len();
        if ngp == 0 {
            return Err(SolverError::fatal(CALLER, format!("no integration points for element type {}", etype.0)));
        }
        let mut be = BasisEval::default();
        let mut out = Self {
            n,
            ngp,
            bas: vec![0.0; ngp * n],
            dbs: [vec![0.0; ngp * n], vec![0.0; ngp * n], vec![0.0; ngp * n]],
            detj: vec![0.0; ngp],
            weight: vec![0.0; ngp],
        };
        for (t, qp) in points.iter().enumerate() {
            basis.eval(etype, xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            if be.basis.len() < n {
                return Err(unsupported(format!("{} basis functions for {n} dofs", be.basis.len())));
            }
            out.detj[t] = be.det_j * qp.weight;
            out.weight[t] = qp.weight;
            for p in 0..n {
                out.bas[t * n + p] = be.basis[p];
                for a in 0..3 {
                    out.dbs[a][t * n + p] = be.dbasis_dx[p][a];
                }
            }
        }
        Ok(out)
    }

    /// `SUM(dBasisdxVec(t, 1:n, a) * f(1:n))`.
    fn grad(&self, a: usize, t: usize, f: impl Fn(usize) -> f64) -> f64 {
        let mut s = 0.0;
        for p in 0..self.n {
            s += self.dbs[a][t * self.n + p] * f(p);
        }
        s
    }

    /// `SUM(BasisVec(t, 1:n) * f(1:n))`.
    fn value(&self, t: usize, f: impl Fn(usize) -> f64) -> f64 {
        let mut s = 0.0;
        for p in 0..self.n {
            s += self.bas[t * self.n + p] * f(p);
        }
        s
    }

    /// The squared shear rate of EffectiveViscosityVec (HydrostaticNS.F90:
    /// 327-337) at each point: `4 (u_x,x^2 + u_y,y^2 + u_x,x u_y,y + 1/2
    /// u_x,y u_y,x + 1/4 (u_x,y^2 + u_x,z^2 + u_y,x^2 + u_y,z^2))`.
    fn shear_rates(&self, velo: &[[f64; 2]]) -> Vec<f64> {
        (0..self.ngp)
            .map(|k| {
                let mut g = [[0.0; 3]; 2];
                for i in 0..2 {
                    for j in 0..3 {
                        g[i][j] = self.grad(j, k, |p| velo[p][i]);
                    }
                }
                4.0 * (g[0][0] * g[0][0]
                    + g[1][1] * g[1][1]
                    + g[0][0] * g[1][1]
                    + 0.5 * g[0][1] * g[1][0]
                    + 0.25 * (g[0][1] * g[0][1] + g[0][2] * g[0][2] + g[1][0] * g[1][0] + g[1][2] * g[1][2]))
            })
            .collect()
    }
}

/// What `LocalBulkMatrix` (HydrostaticNS.F90:520) reads for one element.
pub struct HydroBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `Density`, constant over the element.
    pub density: f64,
    pub specific_load: bool,
    /// `Flow BodyForce 1..3`, constant over the element; `None` where not
    /// given.
    pub load: [Option<f64>; 3],
    pub glen: HydroGlen,
    /// The previous iterate `(u_x, u_y)` at the element's functions.
    pub velocity: &'a [[f64; 2]],
    /// The `Height` at the element's functions.
    pub height: &'a [f64],
    pub newton: bool,
}

/// The element means EffectiveViscosityVec saves to elemental `Shearrate`
/// and `Viscosity` fields: `SUM(ss) / ngp` and `SUM(ViscVec) / ngp`.
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct ElementMeans {
    pub shear_rate: f64,
    pub viscosity: f64,
}

/// `LocalBulkMatrix`: the local stiffness matrix and force vector of the
/// horizontal velocity, node-major (`p * 2 + i`), with the Newton terms of
/// the glen viscosity when `newton` is set.
pub fn hydrostatic_bulk_local(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    inp: &HydroBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<ElementMeans, SolverError> {
    let n = inp.xyz.len();
    if inp.velocity.len() != n || inp.height.len() != n {
        return Err(SolverError::fatal(CALLER, "nodal data of the wrong length"));
    }
    let ip = Points::eval(basis, inp.etype, inp.xyz, points, n)?;
    let ngp = ip.ngp;
    let detj = &ip.detj;

    // EffectiveViscosityVec: the glen viscosity and, for Newton, its
    // derivative (ViscDerVec zeroed first).
    let ss = ip.shear_rates(inp.velocity);
    let mut mu = vec![0.0; ngp];
    let mut der = vec![0.0; ngp];
    let visc = inp.glen.at_points(&ss);
    for t in 0..ngp {
        let (m, d) = visc[t];
        mu[t] = m;
        if inp.newton {
            der[t] = d;
        }
    }
    let means = ElementMeans {
        shear_rate: ss.iter().fold(0.0, |a, &x| a + x) / ngp as f64,
        viscosity: mu.iter().fold(0.0, |a, &x| a + x) / ngp as f64,
    };

    let crho = if inp.specific_load { 1.0 } else { inp.density };
    // LoadAtIpVec: the third component projected to the (x, y) plane through
    // the gradient of the height.
    let mut load = [vec![0.0; ngp], vec![0.0; ngp]];
    for i in 0..3 {
        let Some(f) = inp.load[i] else { continue };
        if i < 2 {
            for t in 0..ngp {
                load[i][t] = crho * f;
            }
        } else {
            for k in 0..2 {
                for t in 0..ngp {
                    load[k][t] += crho * ip.grad(k, t, |p| inp.height[p]) * f;
                }
            }
        }
    }

    // The Newton Jacobian of the viscosity, by blocks (i, j).
    let mut jac = [[vec![0.0; n * n], vec![0.0; n * n]], [vec![0.0; n * n], vec![0.0; n * n]]];
    let use_jac = inp.newton && der.iter().any(|&d| d != 0.0);
    if use_jac {
        // GradVec(t, i, j) for i <= dofs, zero for the vertical velocity.
        let mut grad = vec![[[0.0; 3]; 3]; ngp];
        for (t, g) in grad.iter_mut().enumerate() {
            for i in 0..2 {
                for j in 0..3 {
                    g[i][j] = ip.grad(j, t, |p| inp.velocity[p][i]);
                }
            }
        }
        let mut g = [vec![0.0; ngp * n], vec![0.0; ngp * n]];
        for t in 0..ngp {
            let mut sr = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    sr[i][j] = (grad[t][i][j] + grad[t][j][i]) / 2.0;
                }
            }
            for i in 0..2 {
                for q in 0..n {
                    let mut s = 0.0;
                    for j in 0..3 {
                        s += sr[i][j] * ip.dbs[j][t * n + q];
                    }
                    g[i][t * n + q] = s;
                }
            }
        }
        for t in 0..ngp {
            der[t] = der[t] * detj[t] * 8.0;
        }
        for i in 0..2 {
            for j in 0..2 {
                udotv(&mut jac[i][j], n, ngp, &g[i], &g[j], &der, None);
            }
        }
    }

    let w1: Vec<f64> = (0..ngp).map(|t| mu[t] * detj[t]).collect();
    let w2: Vec<f64> = w1.iter().map(|w| 2.0 * w).collect();
    let w4: Vec<f64> = w1.iter().map(|w| 4.0 * w).collect();
    let [dx, dy, dz] = &ip.dbs;
    let mut stiff = [[vec![0.0; n * n], vec![0.0; n * n]], [vec![0.0; n * n], vec![0.0; n * n]]];
    {
        let [s1, s2] = &mut stiff;
        let [s11, s12] = s1;
        udotv(s11, n, ngp, dx, dx, &w4, None);
        udotv(s11, n, ngp, dy, dy, &w1, None);
        udotv(s11, n, ngp, dz, dz, &w1, None);
        udotv(s12, n, ngp, dx, dy, &w2, None);
        udotv(s12, n, ngp, dy, dx, &w1, None);
        let [s21, s22] = s2;
        udotv(s21, n, ngp, dy, dx, &w2, None);
        udotv(s21, n, ngp, dx, dy, &w1, None);
        udotv(s22, n, ngp, dx, dx, &w1, None);
        udotv(s22, n, ngp, dy, dy, &w4, None);
        udotv(s22, n, ngp, dz, dz, &w1, None);
    }

    let nd = 2 * n;
    out.n = nd;
    out.stiff.clear();
    out.stiff.resize(nd * nd, 0.0);
    out.force.clear();
    out.force.resize(nd, 0.0);
    out.mass = None;
    out.damp = None;
    for i in 0..2 {
        let mut part = vec![0.0; n];
        udotf(&mut part, n, ngp, &ip.bas, detj, &load[i]);
        for p in 0..n {
            out.force[p * 2 + i] = part[p];
        }
    }
    for i in 0..2 {
        for j in 0..2 {
            for p in 0..n {
                for q in 0..n {
                    out.stiff[(p * 2 + i) * nd + q * 2 + j] = stiff[i][j][p * n + q];
                }
            }
        }
    }
    if inp.newton {
        // STIFF = STIFF + JAC; FORCE = FORCE + MATMUL(JAC, SOL).
        let mut full = vec![0.0; nd * nd];
        for i in 0..2 {
            for j in 0..2 {
                for p in 0..n {
                    for q in 0..n {
                        full[(p * 2 + i) * nd + q * 2 + j] = jac[i][j][p * n + q];
                    }
                }
            }
        }
        let sol: Vec<f64> = (0..nd).map(|r| inp.velocity[r / 2][r % 2]).collect();
        for (s, j) in out.stiff.iter_mut().zip(&full) {
            *s += j;
        }
        for r in 0..nd {
            let mut m = 0.0;
            for c in 0..nd {
                m += full[r * nd + c] * sol[c];
            }
            out.force[r] += m;
        }
    }
    Ok(means)
}

/// A boundary keyword at the element: `ListGetElementReal(.., Basis, ..)`
/// takes a constant as is and sums a nodal function against the basis.
#[derive(Clone, Debug, PartialEq)]
pub enum BcValue {
    Constant(f64),
    Nodal(Vec<f64>),
}

impl BcValue {
    fn at(&self, bas: &[f64]) -> f64 {
        match self {
            BcValue::Constant(c) => *c,
            BcValue::Nodal(v) => {
                let mut s = 0.0;
                for (b, x) in bas.iter().zip(v) {
                    s += b * x;
                }
                s
            }
        }
    }
}

/// What `LocalBoundaryMatrix` (HydrostaticNS.F90:807) reads for one
/// boundary element: `Surface Traction i` and `Slip Coefficient i`, `None`
/// where not given.
pub struct HydroBoundaryInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub traction: &'a [Option<BcValue>; 3],
    pub slip: &'a [Option<BcValue>; 3],
}

/// `LocalBoundaryMatrix` without friction or normal pressure: the slip
/// coefficients on the diagonal of each horizontal component and the
/// horizontal traction on the right-hand side (the vertical one is
/// neglected). `false`, and `out` untouched, when the element has neither.
pub fn hydrostatic_boundary_local(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    inp: &HydroBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<bool, SolverError> {
    let have_force = inp.traction.iter().any(Option::is_some);
    let have_slip = inp.slip.iter().any(Option::is_some);
    if !(have_force || have_slip) {
        return Ok(false);
    }
    let n = inp.xyz.len();
    let ip = Points::eval(basis, inp.etype, inp.xyz, points, n)?;
    let nd = 2 * n;
    out.n = nd;
    out.stiff.clear();
    out.stiff.resize(nd * nd, 0.0);
    out.force.clear();
    out.force.resize(nd, 0.0);
    out.mass = None;
    out.damp = None;
    for t in 0..ip.ngp {
        let bas = &ip.bas[t * n..(t + 1) * n];
        let s = ip.detj[t];
        let get = |v: &Option<BcValue>| v.as_ref().map_or(0.0, |v| v.at(bas));
        let traction = [get(&inp.traction[0]), get(&inp.traction[1]), get(&inp.traction[2])];
        let slip = [get(&inp.slip[0]), get(&inp.slip[1]), get(&inp.slip[2])];
        if have_slip {
            for p in 0..n {
                for q in 0..n {
                    for i in 0..2 {
                        out.stiff[(p * 2 + i) * nd + q * 2 + i] += s * slip[i] * bas[q] * bas[p];
                    }
                }
            }
        }
        if have_force {
            for i in 0..2 {
                for q in 0..n {
                    out.force[q * 2 + i] += s * bas[q] * traction[i];
                }
            }
        }
    }
    Ok(true)
}

/// `LocalDuz`'s sums at the element's nodes (HydrostaticNS.F90:1070).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DuzSums {
    /// `-(du_x/dx + du_y/dy)` against the basis.
    pub duz: Vec<f64>,
    /// The weights.
    pub wuz: Vec<f64>,
    /// `u . grad z` against the basis.
    pub ub: Vec<f64>,
    /// The pressure correction `-2 mu (du_x/dx + du_y/dy)`, with a glen
    /// viscosity.
    pub dpr: Option<Vec<f64>>,
}

/// `LocalDuz`: the integration point weights are `Basis * IP % s` (no
/// `DetJ`); `glen` for the pressure correction.
pub fn local_duz(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    etype: ElementType,
    xyz: &[[f64; 3]],
    velocity: &[[f64; 2]],
    glen: Option<HydroGlen>,
) -> Result<DuzSums, SolverError> {
    let n = xyz.len();
    let ip = Points::eval(basis, etype, xyz, points, n)?;
    let mu: Option<Vec<f64>> = glen.map(|g| g.at_points(&ip.shear_rates(velocity)).into_iter().map(|x| x.0).collect());
    let mut out = DuzSums {
        duz: vec![0.0; n],
        wuz: vec![0.0; n],
        ub: vec![0.0; n],
        dpr: mu.as_ref().map(|_| vec![0.0; n]),
    };
    for t in 0..ip.ngp {
        let mut vgrad = [0.0; 2];
        let mut velo = [0.0; 2];
        let mut zgrad = [0.0; 2];
        for i in 0..2 {
            vgrad[i] = ip.grad(i, t, |p| velocity[p][i]);
        }
        for i in 0..2 {
            velo[i] = ip.value(t, |p| velocity[p][i]);
            zgrad[i] = ip.grad(i, t, |p| xyz[p][2]);
        }
        let div = vgrad[0] + vgrad[1];
        let uz = velo[0] * zgrad[0] + velo[1] * zgrad[1];
        for i in 0..n {
            let w = ip.bas[t * n + i] * ip.weight[t];
            out.duz[i] -= w * div;
            out.wuz[i] += w;
            out.ub[i] += w * uz;
            if let (Some(d), Some(mu)) = (out.dpr.as_mut(), mu.as_ref()) {
                d[i] -= w * 2.0 * mu[t] * div;
            }
        }
    }
    Ok(out)
}

/// The hydrostatic first order Stokes solver.
pub struct HydrostaticNsSolver {
    local: LocalSystem,
    /// `UpPointer` / `DownPointer`, detected on the first call.
    up_down: Option<(Vec<usize>, Vec<usize>)>,
}

impl Default for HydrostaticNsSolver {
    fn default() -> Self {
        Self { local: LocalSystem::zeros(0), up_down: None }
    }
}

/// Solver-section options this port does not have.
fn check_params(p: &ParamMap) -> Result<(), SolverError> {
    for (key, what) in [
        ("save viscosity", "Save Viscosity"),
        ("save slip", "Save Slip"),
        ("constant-viscosity start", "Constant-Viscosity Start"),
    ] {
        if flag(p, key) {
            return Err(unsupported(what));
        }
    }
    for (key, what) in [
        ("newtonian viscosity condition", "Newtonian Viscosity Condition"),
        ("number of integration points", "Number of Integration Points"),
        ("element integration points", "Element Integration Points"),
        ("relative integration order", "Relative Integration Order"),
        ("bulk relative integration order", "Bulk Relative Integration Order"),
        ("friction newton relaxation factor", "friction laws"),
        // `ViscDerVec = NewtonRelax * ViscDerVec` (HydrostaticNS.F90:226, 509).
        ("viscosity newton relaxation factor", "Viscosity Newton Relaxation Factor"),
        ("normal vector name", "Normal Vector Name"),
    ] {
        if p.get(key).is_some() {
            return Err(unsupported(what));
        }
    }
    if has_prefix(p, "bulk gauss:") {
        return Err(unsupported("the \"bulk gauss:\" namespace of integration rules"));
    }
    Ok(())
}

/// Boundary options this port does not have.
fn check_bc(bc: &ParamMap) -> Result<(), SolverError> {
    for (prefix, what) in [
        ("weertman", "Weertman friction"),
        ("friction coefficient", "Friction Coefficient"),
        ("friction linear velocity", "Friction Linear Velocity"),
        ("external pressure", "External Pressure"),
        ("normal surface traction", "Normal Surface Traction"),
        ("internal pressure", "Internal Pressure"),
    ] {
        if has_prefix(bc, prefix) {
            return Err(unsupported(what));
        }
    }
    Ok(())
}

/// The glen model of the material (`EffectiveViscosityVec`'s init and
/// element values), its parameters element constants.
fn glen_of(ctx: &SolverCtx<'_>, m: &ParamMap) -> Result<HydroGlen, SolverError> {
    match m.string("viscosity model").map(elmer_core::normalize_key) {
        Some(v) if v == "glen" => {}
        Some(v) => return Err(unsupported(format!("Viscosity Model = {v} (only glen)"))),
        None => return Err(unsupported("a material without a Viscosity Model (only glen)")),
    }
    if m.get("glen enhancement factor function").is_some() {
        return Err(SolverError::fatal("EffectiveViscosityVec", "No Glen function API yet!"));
    }
    if m.logical("set arrhenius factor") != Some(true) {
        return Err(unsupported("the glen rate factor from the temperature (only Set Arrhenius Factor)"));
    }
    let constant = |key: &str| -> Result<Option<f64>, SolverError> {
        match m.get(key) {
            None => Ok(None),
            Some(Value::Dependent(_)) => Err(unsupported(format!("{key} varying in space"))),
            Some(_) => ctx.creal(m, key),
        }
    };
    let Some(arrhenius) = constant("arrhenius factor")? else {
        return Err(unsupported("Set Arrhenius Factor without an Arrhenius Factor"));
    };
    Ok(HydroGlen {
        exponent: constant("glen exponent")?.unwrap_or(3.0),
        critical: constant("critical shear rate")?,
        arrhenius,
    })
}

/// A keyword constant over the element: `None` when not given.
fn element_real(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str) -> Result<Option<f64>, SolverError> {
    let Some(p) = p else { return Ok(None) };
    match p.get(key) {
        None => Ok(None),
        Some(Value::Dependent(_)) => Err(unsupported(format!("{key} varying in space"))),
        Some(_) => ctx.creal(p, key),
    }
}

/// A boundary keyword of element `e` in the order of `nodes`.
fn bc_value(ctx: &SolverCtx<'_>, bc: &ParamMap, key: &str, e: ElemId, nodes: &[u32]) -> Result<Option<BcValue>, SolverError> {
    match bc.get(key) {
        None => Ok(None),
        Some(Value::Dependent(_)) => {
            let v = ctx.real_at_nodes(bc, key, e)?.expect("present");
            Ok(Some(BcValue::Nodal(reorder(v, ctx.mesh.element(e).nodes, nodes))))
        }
        Some(_) => Ok(ctx.creal(bc, key)?.map(BcValue::Constant)),
    }
}

/// `Values(Perm(node))` of a nodal variable at `nodes`, 0 outside it
/// (GetLocalSolution).
fn nodal_values(ctx: &SolverCtx<'_>, name: &str, nodes: &[u32]) -> Result<Vec<f64>, SolverError> {
    let v = ctx.variable(name).ok_or_else(|| SolverError::fatal(CALLER, format!("Could not find variable: {name}")))?;
    Ok(nodes
        .iter()
        .map(|&k| match v.perm.map_or(k, |p| p[k as usize]) {
            NO_DOF => 0.0,
            s => v.values[s as usize * v.dofs],
        })
        .collect())
}

/// The `Height Variable Name` (default `height`).
fn height_name(p: &ParamMap) -> String {
    p.string("height variable name").unwrap_or("height").to_lowercase()
}

/// An elemental `Shearrate` / `Viscosity` field, if one exists; other kinds
/// are refused.
fn elemental(ctx: &SolverCtx<'_>, name: &str) -> Result<bool, SolverError> {
    match ctx.variable(name).map(|v| (v.kind, v.dofs)) {
        None => Ok(false),
        Some((FieldKind::Elemental, 1)) => Ok(true),
        Some((k, d)) => Err(unsupported(format!("a \"{name}\" field of kind {k:?} with {d} dofs (only elemental)"))),
    }
}

impl HydrostaticNsSolver {
    /// `InitializeHeightField` (HydrostaticNS.F90:1477): the `z` of the top of
    /// each column to all its nodes.
    fn initialize_height(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let (up, down) = self.up_down.as_ref().expect("detected first");
        let name = height_name(ctx.params());
        let z: Vec<f64> = (0..ctx.mesh.n_nodes() as u32).map(|k| ctx.mesh.coord(k)[2]).collect();
        if ctx.variable(&name).is_none() {
            return Err(SolverError::fatal(DERIVED, format!("Could not find height variable: {name}")));
        }
        ctx.info(DERIVED, "Integrating for the height on the stuctured direction!", 5);
        let h = ctx.variable_mut(&name).expect("looked up above");
        let perm = h.perm.map(<[u32]>::to_vec);
        let slot = |k: usize| perm.as_ref().map_or(k as u32, |p| p[k]);
        for i in 0..z.len() {
            if down[i] != i {
                continue;
            }
            let mut i1 = i;
            while up[i1] != i1 {
                i1 = up[i1];
            }
            let hloc = z[i1];
            let mut i1 = i;
            loop {
                let k = slot(i1);
                if k != NO_DOF {
                    h.values[k as usize * h.dofs] = hloc;
                }
                if up[i1] == i1 {
                    break;
                }
                i1 = up[i1];
            }
        }
        Ok(())
    }

    /// `PopulateDerivedFields` (HydrostaticNS.F90:1197).
    fn populate_derived_fields(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let (up, down) = self.up_down.as_ref().expect("detected first");
        ctx.info(DERIVED, "Populating derived fields: vertial velocity and pressure", 5);
        let p = ctx.params().clone();
        let name = p
            .string("velocity vector name")
            .or_else(|| p.string("velocity variable name"))
            .unwrap_or("flow solution")
            .to_lowercase();
        let Some(full) = ctx.variable(&name) else {
            return Err(unsupported(format!("the velocity as separate component variables of \"{name}\"")));
        };
        let dofs = full.dofs;
        if !(3..=4).contains(&dofs) {
            return Err(SolverError::fatal(DERIVED, format!("We need 3 or 4 components for velocity field, not {dofs}")));
        }
        let zdof = 3;
        let full_perm = full.perm.map(<[u32]>::to_vec);
        let pres_name = match p.string("pressure variable name") {
            Some(s) => {
                let s = s.to_lowercase();
                if ctx.variable(&s).is_none() {
                    return Err(SolverError::fatal(DERIVED, format!("Could not find full pressure variable: {s}")));
                }
                Some(s)
            }
            None if dofs == 4 => {
                ctx.info(DERIVED, &format!("Assuming Pressure to be last entry of: {name}"), 6);
                Some(name.clone())
            }
            None => None,
        };
        let ave_name = match p.string("average velocity name") {
            Some(s) => {
                let s = s.to_lowercase();
                if ctx.variable(&s).is_none() {
                    return Err(SolverError::fatal(DERIVED, format!("Could not find average velocity variable: {s}")));
                }
                Some(s)
            }
            None => None,
        };
        let pdof = match &pres_name {
            Some(s) => ctx.variable(s).map_or(0, |v| v.dofs),
            None => 0,
        };
        let (g, pressure_corr) = if pdof > 0 {
            let g = match ctx.sim.model.constants.get("gravity") {
                Some(Value::Real { data, .. }) if !data.is_empty() => data[data.len() - 1].abs(),
                Some(_) => return Err(unsupported("Gravity of the Constants other than reals")),
                None => {
                    ctx.warn(DERIVED, "\"Gravity\" not found in Constants section, setting to 1");
                    1.0
                }
            };
            (g, flag(&p, "pressure correction"))
        } else {
            (1.0, false)
        };

        let xy = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        let xy_perm = xy.perm.map(<[u32]>::to_vec);
        let xy_values = xy.values.to_vec();
        let nnodes = ctx.mesh.n_nodes();
        let xy_slot = |k: usize| xy_perm.as_ref().map_or(k as u32, |p| p[k]);
        let full_slot = |k: usize| full_perm.as_ref().map_or(k as u32, |p| p[k]);
        if (0..nnodes).any(|k| xy_slot(k) == NO_DOF || full_slot(k) == NO_DOF) {
            return Err(unsupported("a horizontal velocity or velocity vector not on every node"));
        }

        // VarFull % Values = 0, then the (x, y) components copied.
        {
            let f = ctx.variable_mut(&name).expect("looked up above");
            f.values.iter_mut().for_each(|x| *x = 0.0);
            for i in 0..nnodes {
                let (j, k) = (full_slot(i) as usize, xy_slot(i) as usize);
                f.values[dofs * j] = xy_values[2 * k];
                f.values[dofs * j + 1] = xy_values[2 * k + 1];
            }
        }

        // LocalDuz over the active elements.
        let n = xy_values.len() / 2;
        let mut duz = vec![0.0; n];
        let mut wuz = vec![0.0; n];
        let mut ub = vec![0.0; n];
        let mut dpr = vec![0.0; if pressure_corr { n } else { 0 }];
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut rho = 0.0;
        let mut dofs_buf = Vec::new();
        for (t, &e) in elems.iter().enumerate() {
            let pe = element_setup(ctx, e)?;
            let xyz = node_xyz(ctx.mesh, &pe.nodes);
            let velocity = local_velocity(ctx, e, &mut dofs_buf, pe.nodes.len())?;
            let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
            let glen = match (pressure_corr, bp.material) {
                (true, Some(m)) => Some(glen_of(ctx, m)?),
                (true, None) => return Err(SolverError::fatal(CALLER, format!("element {} has no material", e.0))),
                (false, _) => None,
            };
            let sums = local_duz(&*pe.basis, &pe.rule, ctx.mesh.element(e).etype, &xyz, &velocity, glen)?;
            for (l, &node) in pe.nodes.iter().enumerate() {
                let k = xy_slot(node as usize) as usize;
                duz[k] += sums.duz[l];
                wuz[k] += sums.wuz[l];
                ub[k] += sums.ub[l];
                if let Some(d) = &sums.dpr {
                    dpr[k] += d[l];
                }
            }
            if t == 0 {
                let m = bp.material.ok_or_else(|| SolverError::fatal(CALLER, "the first element has no material"))?;
                rho = element_real(ctx, Some(m), "density")?
                    .ok_or_else(|| SolverError::fatal("ListGetCReal", "Requested property: [Density], not found"))?;
            }
        }
        let eps = f64::EPSILON;
        for k in 0..n {
            if wuz[k] > eps {
                duz[k] /= wuz[k];
            }
        }
        for k in 0..n {
            if wuz[k] > eps {
                ub[k] /= wuz[k];
            }
        }
        if pressure_corr {
            for k in 0..n {
                if wuz[k] > eps {
                    dpr[k] /= wuz[k];
                }
            }
        }
        // An exported `duz` takes the values as they are.
        if let Some(v) = ctx.variable_mut("duz") {
            if v.values.len() != n || v.perm.map(<[u32]>::to_vec) != xy_perm {
                return Err(unsupported("a \"duz\" field on other dofs than the horizontal velocity"));
            }
            v.values.copy_from_slice(&duz);
        }

        let z: Vec<f64> = (0..nnodes as u32).map(|k| ctx.mesh.coord(k)[2]).collect();
        let pres_perm = match &pres_name {
            Some(s) => ctx.variable(s).and_then(|v| v.perm.map(<[u32]>::to_vec)),
            None => None,
        };
        let pres_slot = |k: usize| pres_perm.as_ref().map_or(k as u32, |p| p[k]);
        let mut full_values = ctx.variable(&name).expect("looked up above").values.to_vec();
        let mut pres_values = match &pres_name {
            Some(s) if *s != name => Some(ctx.variable(s).expect("looked up above").values.to_vec()),
            _ => None,
        };
        // Integrate over the structured mesh.
        for i in 0..nnodes {
            let mut i1 = i;
            // At the bedrock: the vertical velocity up the column.
            if down[i] == i {
                let k1 = full_slot(i1) as usize;
                // ub(k1) with the velocity vector's slot, as the Fortran.
                full_values[dofs * k1 + zdof - 1] = 1.0 * ub[k1];
                loop {
                    let i2 = up[i1];
                    if i2 == i1 {
                        break;
                    }
                    let (j1, j2) = (xy_slot(i1) as usize, xy_slot(i2) as usize);
                    let (k1, k2) = (full_slot(i1) as usize, full_slot(i2) as usize);
                    let dz = z[i2] - z[i1];
                    full_values[dofs * k2 + zdof - 1] = full_values[dofs * k1 + zdof - 1] + dz * (duz[j1] + duz[j2]) / 2.0;
                    i1 = i2;
                }
            }
            // At the ice top: the hydrostatic pressure down the column.
            if pdof > 0 && up[i] == i {
                let pv = match pres_values.as_mut() {
                    Some(v) => v,
                    None => &mut full_values,
                };
                let k1 = pres_slot(i1);
                if k1 != NO_DOF {
                    pv[pdof * k1 as usize + pdof - 1] = 0.0;
                }
                loop {
                    let i2 = down[i1];
                    if i2 == i1 {
                        break;
                    }
                    let (k1, k2) = (pres_slot(i1), pres_slot(i2));
                    if k1 != NO_DOF && k2 != NO_DOF {
                        let dz = z[i1] - z[i2];
                        pv[pdof * k2 as usize + pdof - 1] = pv[pdof * k1 as usize + pdof - 1] + g * dz * rho;
                    }
                    i1 = i2;
                }
            }
        }
        if pressure_corr {
            let pv = match pres_values.as_mut() {
                Some(v) => v,
                None => &mut full_values,
            };
            for i in 0..nnodes {
                let (j, k) = (pres_slot(i), xy_slot(i) as usize);
                if j == NO_DOF {
                    return Err(unsupported("a pressure variable not on every node"));
                }
                pv[pdof * j as usize + pdof - 1] += dpr[k];
            }
        }
        ctx.variable_mut(&name).expect("looked up above").values.copy_from_slice(&full_values);
        if let (Some(s), Some(v)) = (&pres_name, pres_values) {
            ctx.variable_mut(s).expect("looked up above").values.copy_from_slice(&v);
        }

        // The average (x, y) velocity of each column.
        if let Some(ave) = ave_name {
            let a = ctx.variable(&ave).expect("looked up above");
            if a.dofs != 2 {
                return Err(unsupported(format!("an average velocity of {} components", a.dofs)));
            }
            let ave_perm = a.perm.map(<[u32]>::to_vec);
            let ave_slot = |k: usize| ave_perm.as_ref().map_or(k as u32, |p| p[k]);
            let mut values = a.values.to_vec();
            for i in 0..nnodes {
                if down[i] != i {
                    continue;
                }
                let mut i1 = i;
                let mut vave = [0.0; 2];
                let mut zint = 0.0;
                loop {
                    let i2 = up[i1];
                    if i2 == i1 {
                        break;
                    }
                    let (j1, j2) = (xy_slot(i1) as usize, xy_slot(i2) as usize);
                    let dz = z[i2] - z[i1];
                    zint += dz;
                    vave[0] += dz * (xy_values[2 * j1] + xy_values[2 * j2]) / 2.0;
                    vave[1] += dz * (xy_values[2 * j1 + 1] + xy_values[2 * j2 + 1]) / 2.0;
                    i1 = i2;
                }
                vave[0] /= zint;
                vave[1] /= zint;
                let mut i1 = i;
                loop {
                    let j1 = ave_slot(i1);
                    if j1 != NO_DOF {
                        values[2 * j1 as usize] = vave[0];
                        values[2 * j1 as usize + 1] = vave[1];
                    }
                    let i2 = i1;
                    i1 = up[i1];
                    if i2 == i1 {
                        break;
                    }
                }
            }
            ctx.variable_mut(&ave).expect("looked up above").values.copy_from_slice(&values);
        }
        Ok(())
    }
}

/// Bulk element `e` from the solver's p dofs: basis (`ElementInfoVec`),
/// rule (`GaussPointsAdapt`) and node order; the `p:1` element without
/// bubbles only.
struct PElement {
    basis: Box<dyn ElementBasis + Send + Sync>,
    rule: Vec<QuadPoint>,
    nodes: Vec<u32>,
}

fn element_setup(ctx: &SolverCtx<'_>, e: ElemId) -> Result<PElement, SolverError> {
    let d = ctx
        .solver_dofs()
        .ok_or_else(|| unsupported("an element other than the p:1 of HydrostaticNSSolver_Init0 (no p dofs)"))?;
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let el = ctx.mesh.element(e);
    if slots.len() != el.nodes.len() || d.local_bubbles(e) > 0 {
        return Err(unsupported("p elements beyond p:1 (edge, face or bubble dofs)"));
    }
    Ok(PElement {
        basis: d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfoVec", m))?,
        rule: d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?,
        nodes: d.element_nodes(e),
    })
}

/// `GetLocalSolution` of the horizontal velocity at element `e`'s dofs.
fn local_velocity(ctx: &SolverCtx<'_>, e: ElemId, dofs: &mut Vec<u32>, n: usize) -> Result<Vec<[f64; 2]>, SolverError> {
    ctx.element_dofs(e, dofs);
    if dofs.len() != 2 * n || dofs.contains(&NO_DOF) {
        return Err(SolverError::fatal(CALLER, format!("active element {} has nodes outside the system", e.0)));
    }
    let values = ctx.primary().expect("checked in init").values;
    Ok((0..n).map(|p| [values[dofs[2 * p] as usize], values[dofs[2 * p + 1] as usize]]).collect())
}

impl Solver for HydrostaticNsSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        const INIT: &str = "HydrostaticNSSolver_init";
        {
            let sp = slot_params_mut(ctx);
            let mut copy = sp.clone();
            hydrostatic_defaults(&mut copy);
            *sp = copy;
        }
        for bc in &ctx.sim.model.boundary_conditions {
            for k in 1..=3 {
                if bc.get(&format!("pressure {k}")).is_some() {
                    return Err(SolverError::fatal(INIT, format!("Use >Surface Traction {k}< instead of >Pressure {k}<")));
                }
            }
        }
        let any_bc = |key: &str| ctx.sim.model.boundary_conditions.iter().any(|b| b.get(key).is_some());
        if any_bc("slip coefficient 2") && !any_bc("slip coefficient 1") {
            return Err(SolverError::fatal(INIT, "This solver expects \"Slip Coefficient i\" for i={1,2}"));
        }
        if ctx.mesh.dim() != 3 {
            return Err(SolverError::fatal(INIT, "This solver in only applicable in 3D!"));
        }
        if let Some(s) = ctx.simulation_params().string("coordinate system") {
            if !elmer_core::normalize_key(s).starts_with("cartesian") {
                return Err(unsupported(format!("Coordinate System = {s}")));
            }
        }
        check_params(ctx.params())?;
        if ctx.primary().map(|f| f.dofs) != Some(2) {
            return Err(unsupported("a horizontal velocity of other than two components"));
        }
        if ctx.node_owned().is_some() {
            return Err(unsupported("a parallel run (ParallelSumNodalVector of PopulateDerivedFields)"));
        }
        for bc in &ctx.sim.model.boundary_conditions {
            check_bc(bc)?;
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        check_params(&p)?;
        if self.up_down.is_none() {
            let detect = UP_DOWN
                .get()
                .ok_or_else(|| unsupported("no DetectExtrudedStructure installed (install_up_down)"))?;
            self.up_down = Some(detect(ctx, &p)?);
        }
        if p.logical("skip height initialization") != Some(true) {
            self.initialize_height(ctx)?;
        }
        let height = height_name(&p);
        if ctx.variable(&height).is_none() {
            return Err(SolverError::fatal(CALLER, format!("Could not find variable: {height}")));
        }

        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let Some(&first) = elems.first() else {
            return Err(SolverError::fatal(CALLER, "no active elements"));
        };
        let np = element_setup(ctx, first)?.rule.len();
        ctx.info(CALLER, &format!("Number of 1st integration points: {np}"), 5);

        if flag(&p, "linear equation") {
            return Err(unsupported("Linear Equation with the glen viscosity"));
        }
        let specific_load = flag(&p, "specific load");
        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(1);
        let save_shear = elemental(ctx, "shearrate")?;
        let save_visc = elemental(ctx, "viscosity")?;
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let mut dofs = Vec::new();

        let mut iter = 0;
        // The line search rejected the step: assemble the iteration again.
        let mut rejected = false;
        while rejected || iter < max_iter {
            if !rejected {
                iter += 1;
            }
            ctx.info(CALLER, "--------------------------------------------------------", 4);
            ctx.info(CALLER, &format!("Nonlinear iteration: {iter}"), 4);
            ctx.info(CALLER, "--------------------------------------------------------", 4);
            ctx.default_initialize()?;
            let newton = newton_active(ctx);
            // EffectiveViscosityVec's init pass zeroes the saved fields.
            for (on, name) in [(save_shear, "shearrate"), (save_visc, "viscosity")] {
                if on {
                    if let Some(v) = ctx.variable_mut(name) {
                        v.values.iter_mut().for_each(|x| *x = 0.0);
                    }
                }
            }
            for &e in &elems {
                let pe = element_setup(ctx, e)?;
                let el = ctx.mesh.element(e);
                let n = pe.nodes.len();
                let xyz = node_xyz(ctx.mesh, &pe.nodes);
                let velocity = local_velocity(ctx, e, &mut dofs, n)?;
                let h = nodal_values(ctx, &height, &pe.nodes)?;
                let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let mat = bp.material.ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?;
                let density = element_real(ctx, Some(mat), "density")?.unwrap_or(0.0);
                let mut load = [None; 3];
                for (i, l) in load.iter_mut().enumerate() {
                    *l = element_real(ctx, bp.body_force, &format!("flow bodyforce {}", i + 1))?;
                }
                let inp = HydroBulkInput {
                    etype: el.etype,
                    xyz: &xyz,
                    density,
                    specific_load,
                    load,
                    glen: glen_of(ctx, mat)?,
                    velocity: &velocity,
                    height: &h,
                    newton,
                };
                let means = hydrostatic_bulk_local(&*pe.basis, &pe.rule, &inp, &mut self.local)?;
                for (on, name, x) in [(save_shear, "shearrate", means.shear_rate), (save_visc, "viscosity", means.viscosity)] {
                    if !on {
                        continue;
                    }
                    let v = ctx.variable_mut(name).expect("checked above");
                    let k = v.perm.map_or(e.0, |p| p.get(e.0 as usize).copied().unwrap_or(NO_DOF));
                    if k == NO_DOF {
                        return Err(SolverError::fatal(CALLER, format!("element {} has no \"{name}\" value", e.0)));
                    }
                    v.values[k as usize] = x;
                }
                ctx.default_update(&self.local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;

            for &e in &bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.is_empty() || dofs.contains(&NO_DOF) {
                    continue;
                }
                let el = ctx.mesh.element(e);
                // GetElementDim() < 2: points and lines.
                if el.etype.family() < 3 {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                check_bc(bc)?;
                let d = ctx.solver_dofs().ok_or_else(|| unsupported("no p dofs"))?;
                let nodes = d.element_nodes(e);
                let mut traction: [Option<BcValue>; 3] = Default::default();
                let mut slip: [Option<BcValue>; 3] = Default::default();
                for i in 0..3 {
                    traction[i] = bc_value(ctx, bc, &format!("surface traction {}", i + 1), e, &nodes)?;
                    slip[i] = bc_value(ctx, bc, &format!("slip coefficient {}", i + 1), e, &nodes)?;
                }
                if traction.iter().chain(slip.iter()).all(Option::is_none) {
                    continue;
                }
                if dofs.len() != 2 * nodes.len() {
                    return Err(unsupported("boundary p elements beyond p:1"));
                }
                let pb = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                let xyz = node_xyz(ctx.mesh, &nodes);
                let inp = HydroBoundaryInput { etype: el.etype, xyz: &xyz, traction: &traction, slip: &slip };
                if hydrostatic_boundary_local(&*pb, &rule, &inp, &mut self.local)? {
                    ctx.default_update(&self.local, e)?;
                }
            }
            ctx.default_finish_boundary_assembly()?;

            let (fixed, rows) = ctx.dirichlet_values_with_rows()?;
            ctx.apply_dirichlet_values_with_rows(&fixed, &rows)?;
            let search = ctx.default_linesearch()?;
            rejected = search == LineSearch::Rejected;
            match search {
                LineSearch::Rejected => continue,
                LineSearch::Converged => break,
                _ => {}
            }
            ctx.default_solve()?;
            if ctx.convergence().is_some_and(|c| c.nonlin_converged == 1) {
                break;
            }
        }

        // The weighted fields normalized where the weight exceeds 1e-20
        // (HydrostaticNS.F90:1810-1833).
        for (w, f) in [
            ("slip weight", "slip coefficient"),
            ("slip weight", "slip speed"),
            ("viscosity weight", "viscosity"),
            ("viscosity weight", "strainrate"),
        ] {
            let weight = ctx.variable(w).map(|v| v.values.to_vec());
            if let (Some(wv), Some(v)) = (weight, ctx.variable_mut(f)) {
                for (x, &wi) in v.values.iter_mut().zip(&wv) {
                    if wi > 1.0e-20 {
                        *x /= wi;
                    }
                }
            }
        }

        self.populate_derived_fields(ctx)?;
        ctx.info(CALLER, "All done", 10);
        Ok(())
    }
}
