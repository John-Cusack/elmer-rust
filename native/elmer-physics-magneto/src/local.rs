//! Element kernels of `WhitneyAVSolver` (steady state, lowest-order
//! Whitney basis without the Piola transform): `LocalMatrix`,
//! `LocalMatrixBC` and `LocalMatrixAirGapBC`.
//!
//! Local DOFs are ordered as Elmer's `GetElementDOFs`: the `np` nodal
//! (scalar potential) DOFs first, then one DOF per element edge in
//! [`crate::topology::edge_map`] order. Matrices are `nd x nd` row-major.
//! Nodal coefficients are interpolated with the basis as the Fortran does
//! (`SUM(Basis(1:n) * c(1:n))`), so a constant keyword still goes through
//! that sum.

use elmer_core::{BasisEval, ElementType};
use elmer_fe::metric::MetricStatus;
use elmer_fe::quadrature::{gauss_points, GaussRule};

use crate::error::MagnetoError;

/// The element integration rule of edge-basis solvers: `GaussPointsAdapt`
/// with `EdgeBasis` for the lowest-order non-Piola basis picks
/// `ElementalNp = [1,2,3,4,4,27,6,8]` by family (SolverBasics.F90:4780),
/// on the standard (non-p) reference element. Boundary elements use
/// `EdgeElementGaussPoints` (Integration.F90:3358), which gives the same
/// counts for families 1-5.
pub fn edge_rule(code: u16) -> Result<GaussRule, MagnetoError> {
    const NP: [usize; 8] = [1, 2, 3, 4, 4, 27, 6, 8];
    let family = (code / 100) as usize;
    if !(1..=8).contains(&family) {
        return Err(MagnetoError::Input(format!("element type {code}")));
    }
    gauss_points(ElementType(code), Some(NP[family - 1])).map_err(|e| MagnetoError::Input(e.to_string()))
}

/// `ElementInfo(..., EdgeBasis=WBasis, RotBasis=RotWBasis)` at one point.
pub struct PointEval {
    pub det_j: f64,
    pub basis: Vec<f64>,
    pub dbasis: Vec<[f64; 3]>,
    pub w: Vec<[f64; 3]>,
    pub curl: Vec<[f64; 3]>,
}

pub fn eval_point(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    uvw: [f64; 3],
    status: &mut MetricStatus,
) -> Result<PointEval, MagnetoError> {
    let def = elmer_fe::element_type(code).map_err(|e| MagnetoError::Input(e.to_string()))?;
    let mut be = BasisEval::default();
    elmer_fe::info::element_info(def, xyz, uvw, 3, status, &mut be).map_err(|e| MagnetoError::Input(e.to_string()))?;
    let ev = elmer_fe_hp::edge::get_edge_basis(ElementType(code), xyz, gindex, uvw, 3).map_err(MagnetoError::Input)?;
    Ok(PointEval {
        det_j: be.det_j,
        basis: be.basis,
        dbasis: be.dbasis_dx,
        w: ev.edge,
        curl: ev.curl,
    })
}

fn interp(basis: &[f64], c: &[f64]) -> f64 {
    let mut s = 0.0;
    for (b, c) in basis.iter().zip(c) {
        s += c * b;
    }
    s
}

pub(crate) fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        s += a[i] * b[i];
    }
    s
}

pub(crate) fn matvec(c: &[[f64; 3]; 3], v: &[f64; 3]) -> [f64; 3] {
    let mut r = [0.0; 3];
    for (i, ri) in r.iter_mut().enumerate() {
        let mut s = 0.0;
        for j in 0..3 {
            s += c[i][j] * v[j];
        }
        *ri = s;
    }
    r
}

/// An element's local system.
pub struct Local {
    pub nd: usize,
    pub stiff: Vec<f64>,
    pub force: Vec<f64>,
}

impl Local {
    pub(crate) fn new(nd: usize) -> Self {
        Self {
            nd,
            stiff: vec![0.0; nd * nd],
            force: vec![0.0; nd],
        }
    }

    fn add(&mut self, p: usize, q: usize, v: f64) {
        self.stiff[p * self.nd + q] += v;
    }

    pub fn at(&self, p: usize, q: usize) -> f64 {
        self.stiff[p * self.nd + q]
    }
}

/// Nodal coefficients of a bulk element (`n` entries each).
pub struct BulkCoeffs {
    /// Reluctivity (`Acoef`).
    pub nu: Vec<f64>,
    /// Conductivity tensor (`Tcoef(:,:,k)`).
    pub sigma: Vec<[[f64; 3]; 3]>,
    /// `LOAD(1:7, k)`: current density, magnetization, electric potential.
    pub load: Vec<[f64; 7]>,
}

/// `LocalMatrix` (WhitneyAVSolver.F90:2068), steady branch, isotropic
/// reluctivity, no laminate stack, coil or velocity terms. `np` is the
/// number of nodal DOFs (`n` with the scalar potential, else 0).
pub fn bulk_matrix(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    np: usize,
    co: &BulkCoeffs,
) -> Result<Local, MagnetoError> {
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let nd = np + ne;
    let mut loc = Local::new(nd);
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        add_bulk_point(&mut loc, &pt.basis[..n], &pt.dbasis[..n], &pt.w[..ne], &pt.curl[..ne], pt.det_j, rule.s[t], np, co);
    }
    Ok(loc)
}

/// A `Reluctivity Function` at point `t` (1-based) with the nodal basis
/// there and `B`: the 3x3 tensor.
pub(crate) type PointFunction<'a> = dyn FnMut(usize, &[f64], &[f64; 3]) -> Result<[[f64; 3]; 3], MagnetoError> + 'a;

/// A body force's `Angular Velocity` and `Lorentz Velocity` at the nodes
/// (`GetRealVector`), each `[component][node]`.
#[derive(Default)]
pub(crate) struct Motion {
    pub omega: Option<[Vec<f64>; 3]>,
    pub lorentz: Option<[Vec<f64>; 3]>,
}

impl Motion {
    /// `v + w x r` at a point (CalcFields.F90:1436-1456 and
    /// WhitneyAVSolver.F90:2203-2221): `SUM_k omega_k x (Basis(k) * x_k)`,
    /// then the interpolated Lorentz velocity.
    pub fn velocity(&self, basis: &[f64], xyz: &[[f64; 3]]) -> [f64; 3] {
        let mut v = [0.0; 3];
        if let Some(w) = &self.omega {
            for (k, bk) in basis.iter().enumerate() {
                let c = cross(&[w[0][k], w[1][k], w[2][k]], &[bk * xyz[k][0], bk * xyz[k][1], bk * xyz[k][2]]);
                for (vi, ci) in v.iter_mut().zip(c) {
                    *vi += ci;
                }
            }
        }
        if let Some(l) = &self.lorentz {
            for (c, vc) in v.iter_mut().enumerate() {
                let mut acc = 0.0;
                for (b, x) in basis.iter().zip(&l[c]) {
                    acc += b * x;
                }
                *vc += acc;
            }
        }
        v
    }
}

/// `CrossProduct`.
pub(crate) fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The steady Lagrange gauge of `LocalMatrix` (`SteadyGauge`,
/// WhitneyAVSolver.F90:444, 520-529): `Lagrange Gauge Coefficient` and,
/// with `HasStabC`, the `Lagrange Gauge Penalization Coefficient` and its
/// `... Mass`.
#[derive(Clone, Copy)]
pub(crate) struct Gauge {
    pub coeff: f64,
    pub penalize: Option<(f64, f64)>,
}

/// What [`bulk_matrix_ext`] takes beyond the reluctivity function and
/// the fixing potential: an `H-B Curve`, the steady Lagrange gauge and the
/// steady motion terms.
#[derive(Default)]
pub(crate) struct ElemExtras<'a> {
    pub hb: Option<&'a crate::material::HbCurve>,
    pub gauge: Option<Gauge>,
    pub motion: Option<&'a Motion>,
}

/// [`bulk_matrix`] of a material with a `Reluctivity Function` (`relfun`
/// with the local solution `aloc`, `Aloc(1:nd)`, and Newton's `newton_eps`)
/// or an `H-B Curve` (`hb`, Newton where `newton_eps` is given), with the
/// solved fixing potential `jfix_pot` (`JFixPot(1:n)`) and the steady
/// Lagrange `gauge`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bulk_matrix_ext(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    np: usize,
    co: &BulkCoeffs,
    mut relfun: Option<&mut PointFunction<'_>>,
    aloc: &[f64],
    newton_eps: Option<f64>,
    jfix_pot: Option<&[f64]>,
    ext: &ElemExtras<'_>,
) -> Result<Local, MagnetoError> {
    let (hb, gauge) = (ext.hb, ext.gauge);
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let nd = np + ne;
    let mut loc = Local::new(nd);
    let newton = (relfun.is_some() || hb.is_some()) && newton_eps.is_some();
    let mut jac = newton.then(|| vec![0.0; nd * nd]);
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let (basis, curl) = (&pt.basis[..n], &pt.curl[..ne]);
        let a_t = match relfun.as_mut() {
            Some(f) => {
                let mut eval = |b: &[f64; 3]| f(t + 1, basis, b);
                let (a_t, d) = crate::reluct::function_point(&mut eval, &aloc[np..nd], curl, newton_eps)?;
                if let (Some(jac), Some(d)) = (jac.as_mut(), d) {
                    add_newton_point(jac, nd, np, curl, &d.a_t_der, &d.b_ip, d.babs, pt.det_j, rule.s[t]);
                }
                Some(a_t)
            }
            None => None,
        };
        // HasHBCurve (WhitneyAVSolver.F90:2157-2166): `mu = H(babs)/babs`
        // and, Newton, `muder = (dH/dB - mu)/babs`.
        let mu = match hb {
            Some(c) => {
                let (b_ip, babs) = b_at_point(&aloc[np..nd], curl);
                if let Some(jac) = jac.as_mut() {
                    let muder = c.dh(babs);
                    let mu = c.h(babs) / babs;
                    let muder = (muder - mu) / babs;
                    add_hb_newton_point(jac, nd, np, curl, muder, &b_ip, babs, pt.det_j, rule.s[t]);
                    Some(mu)
                } else {
                    Some(c.h(babs) / babs)
                }
            }
            None => None,
        };
        let velo = ext.motion.map(|m| m.velocity(basis, xyz));
        let extra = PointExtra { a_t, jfix_pot, mu, gauge, velo, coil: None };
        add_bulk_point_ext(&mut loc, basis, &pt.dbasis[..n], &pt.w[..ne], curl, pt.det_j, rule.s[t], np, co, &extra);
    }
    if let Some(jac) = jac {
        add_newton(&mut loc, &jac, aloc);
    }
    Ok(loc)
}

/// The conductivity `C`, the source `L - C grad(V^s)` and the
/// magnetization `M` at one point of `LocalMatrix` (WhitneyAVSolver.F90:
/// 2229-2256).
pub(crate) fn sources(basis: &[f64], db: &[[f64; 3]], co: &BulkCoeffs) -> ([[f64; 3]; 3], [f64; 3], [f64; 3]) {
    let n = basis.len();
    let mut c = [[0.0; 3]; 3];
    for (i, ci) in c.iter_mut().enumerate() {
        for (j, cij) in ci.iter_mut().enumerate() {
            let mut v = 0.0;
            for k in 0..n {
                v += co.sigma[k][i][j] * basis[k];
            }
            *cij = v;
        }
    }
    let mut l = [0.0; 3];
    let mut m = [0.0; 3];
    for i in 0..3 {
        for k in 0..n {
            l[i] += co.load[k][i] * basis[k];
            m[i] += co.load[k][3 + i] * basis[k];
        }
    }
    // L = L - C grad(V^s).
    let mut gv = [0.0; 3];
    for (j, g) in gv.iter_mut().enumerate() {
        for k in 0..n {
            *g += co.load[k][6] * db[k][j];
        }
    }
    let cg = matvec(&c, &gv);
    for i in 0..3 {
        l[i] -= cg[i];
    }
    (c, l, m)
}

/// One integration point of [`bulk_matrix`]'s `LocalMatrix` loop: nodal
/// `basis` / `db` (`n` of them), the edge-type basis `w` / `curl` (`nd - np`)
/// and the weight `det_j`, `s`. Shared with the Piola path
/// ([`crate::piola`]) so the two accumulate the same way.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_bulk_point(
    loc: &mut Local,
    basis: &[f64],
    db: &[[f64; 3]],
    w: &[[f64; 3]],
    curl: &[[f64; 3]],
    det_j: f64,
    s: f64,
    np: usize,
    co: &BulkCoeffs,
) {
    add_bulk_point_ext(loc, basis, db, w, curl, det_j, s, np, co, &PointExtra::default());
}

/// What one point of `LocalMatrix` takes beyond [`BulkCoeffs`].
#[derive(Default)]
pub(crate) struct PointExtra<'a> {
    /// `A_t`, the reluctivity tensor of `HasTensorReluctivity` or
    /// `HasReluctivityFunction` (WhitneyAVSolver.F90:2168-2199), in place
    /// of the scalar `co.nu`.
    pub a_t: Option<[[f64; 3]; 3]>,
    /// `JFixPot(1:n)` once the fixing potential has been solved: `L = L -
    /// MATMUL(JFixPot(1:n), dBasisdx(1:n,:))` (WhitneyAVSolver.F90:2268).
    pub jfix_pot: Option<&'a [f64]>,
    /// The scalar `mu` of an `H-B Curve` in place of `SUM(Basis * Acoef)`.
    pub mu: Option<f64>,
    /// The steady Lagrange gauge.
    pub gauge: Option<Gauge>,
    /// `velo`, with `HasVelocity` in steady state.
    pub velo: Option<[f64; 3]>,
    /// A coil component's element: the `NONCOIL_CONDUCTOR` gate and the
    /// foil winding's `RotM` (WhitneyAVSolver.F90:2237-2246, 2276).
    pub coil: Option<&'a CoilTerms<'a>>,
}

/// `B_ip = MATMUL(Aloc(np+1:nd), RotWBasis(1:nd-np,:))` and `babs =
/// MAX(SQRT(SUM(B_ip**2)), 1.d-8)` (WhitneyAVSolver.F90:2169-2170):
/// `aloc_e` the edge-type part of the local solution.
pub(crate) fn b_at_point(aloc_e: &[f64], curl: &[[f64; 3]]) -> ([f64; 3], f64) {
    let mut b = [0.0; 3];
    for (c, bc) in b.iter_mut().enumerate() {
        let mut acc = 0.0;
        for (a, r) in aloc_e.iter().zip(curl) {
            acc += a * r[c];
        }
        *bc = acc;
    }
    let mut ss = 0.0;
    for x in &b {
        ss += x * x;
    }
    (b, ss.sqrt().max(1.0e-8))
}

/// The Newton term of a `Reluctivity Function` at one point
/// (WhitneyAVSolver.F90:2423-2428): `JAC(p,q) += SUM(A_t_der(k,:) * B_ip(k)
/// * RotWBasis(j,:)) * SUM(B_ip * RotWBasis(i,:)) * detJ * s / Babs` for
/// `k = 1..3`, `jac` row-major `nd x nd`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_newton_point(
    jac: &mut [f64],
    nd: usize,
    np: usize,
    curl: &[[f64; 3]],
    a_t_der: &[[f64; 3]; 3],
    b_ip: &[f64; 3],
    babs: f64,
    det_j: f64,
    s: f64,
) {
    let ne = curl.len();
    for i in 0..ne {
        let p = np + i;
        for j in 0..ne {
            let q = np + j;
            for k in 0..3 {
                let mut s1 = 0.0;
                for l in 0..3 {
                    s1 += a_t_der[k][l] * b_ip[k] * curl[j][l];
                }
                let s2 = dot(b_ip, &curl[i]);
                jac[p * nd + q] += s1 * s2 * det_j * s / babs;
            }
        }
    }
}

/// The Newton term of an `H-B Curve` at one point (WhitneyAVSolver.F90:
/// 2420-2422): `JAC(p,q) += muder * SUM(B_ip*RotWBasis(j,:)) *
/// SUM(B_ip*RotWBasis(i,:)) * detJ * s / Babs`, `jac` row-major `nd x nd`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_hb_newton_point(jac: &mut [f64], nd: usize, np: usize, curl: &[[f64; 3]], muder: f64, b_ip: &[f64; 3], babs: f64, det_j: f64, s: f64) {
    let ne = curl.len();
    for i in 0..ne {
        let p = np + i;
        for j in 0..ne {
            let q = np + j;
            jac[p * nd + q] += muder * dot(b_ip, &curl[j]) * dot(b_ip, &curl[i]) * det_j * s / babs;
        }
    }
}

/// `STIFF = STIFF + JAC` and `FORCE = FORCE + MATMUL(JAC, Aloc)` after the
/// points (WhitneyAVSolver.F90:2560-2565).
pub(crate) fn add_newton(loc: &mut Local, jac: &[f64], aloc: &[f64]) {
    let nd = loc.nd;
    for (a, j) in loc.stiff.iter_mut().zip(jac) {
        *a += j;
    }
    for p in 0..nd {
        let mut acc = 0.0;
        for q in 0..nd {
            acc += jac[p * nd + q] * aloc[q];
        }
        loc.force[p] += acc;
    }
}

/// [`add_bulk_point`] with the tensor reluctivity and the solved fixing
/// potential of [`PointExtra`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_bulk_point_ext(
    loc: &mut Local,
    basis: &[f64],
    db: &[[f64; 3]],
    w: &[[f64; 3]],
    curl: &[[f64; 3]],
    det_j: f64,
    s: f64,
    np: usize,
    co: &BulkCoeffs,
    extra: &PointExtra<'_>,
) {
    let ne = w.len();
    let mu = extra.mu.unwrap_or_else(|| interp(basis, &co.nu));
    let (mut c, mut l, m) = sources(basis, db, co);
    // A foil winding: C = RotM C RotM^T before the sources (the coil
    // models have no `Electric Potential` source, so `L` keeps its value).
    if let Some(r) = extra.coil.and_then(|k| k.rotm) {
        c = rotate_tensor(&c, r, &basis[..r.len()]);
    }
    let constraint_active = extra.coil.is_none_or(|k| k.constraint_active);
    if let Some(pot) = extra.jfix_pot {
        let mut g = [0.0; 3];
        for (k, gk) in g.iter_mut().enumerate() {
            for (pi, d) in pot.iter().zip(db) {
                *gk += pi * d[k];
            }
        }
        for k in 0..3 {
            l[k] -= g[k];
        }
    }
    // Conductor: <C grad V, grad v> and <C grad V, eta>.
    let csum: f64 = c.iter().flatten().map(|x| x.abs()).sum();
    if constraint_active && csum > elmer_sparse::AEPS {
        for p in 0..np {
            for q in 0..np {
                loc.add(p, q, dot(&matvec(&c, &db[q]), &db[p]) * det_j * s);
            }
            let cdp = matvec(&c, &db[p]);
            for (j, wj) in w.iter().enumerate() {
                loc.add(np + j, p, dot(&cdp, wj) * det_j * s);
            }
        }
    }

    // LORENTZ_EFFECT (WhitneyAVSolver.F90:2354-2391): `- <C (v x curl
    // eta_j), grad v_p>` and `- <eta_i, C (v x curl eta_j)>`.
    if let Some(velo) = extra.velo {
        if csum > elmer_sparse::AEPS {
            for (p, dp) in db.iter().enumerate().take(np) {
                for (j, cj) in curl.iter().enumerate() {
                    loc.add(p, np + j, -(dot(&matvec(&c, &cross(&velo, cj)), dp) * det_j * s));
                }
            }
            for (i, wi) in w.iter().enumerate() {
                for (j, cj) in curl.iter().enumerate() {
                    loc.add(np + i, np + j, -(dot(wi, &matvec(&c, &cross(&velo, cj))) * det_j * s));
                }
            }
        }
    }

    // curl(nu curl A) and the sources.
    for i in 0..ne {
        let p = np + i;
        loc.force[p] += (dot(&l, &w[i]) + dot(&m, &curl[i])) * det_j * s;
        for j in 0..ne {
            match &extra.a_t {
                Some(a_t) => loc.add(p, np + j, dot(&curl[i], &matvec(a_t, &curl[j])) * det_j * s),
                None => loc.add(p, np + j, mu * dot(&curl[i], &curl[j]) * det_j * s),
            }
        }
    }

    // The steady Lagrange gauge (WhitneyAVSolver.F90:2463-2481): `-c
    // <grad v_j, eta_i>` both ways, then the penalization.
    if let Some(g) = extra.gauge {
        for (j, dj) in db.iter().enumerate().take(np) {
            for (i, wi) in w.iter().enumerate() {
                let v = g.coeff * dot(dj, wi) * det_j * s;
                loc.add(j, np + i, -v);
                loc.add(np + i, j, -v);
            }
        }
        if let Some((pc, pm)) = g.penalize {
            for q in 0..np {
                for p in 0..np {
                    loc.add(p, q, pc * dot(&db[q], &db[p]) * det_j * s + pm * basis[q] * basis[p] * det_j * s);
                }
            }
        }
    }
}

/// The transient `MASS` of `LocalMatrix` (WhitneyAVSolver.F90:2068) at one
/// integration point, without electrodynamics, Darwin, coils or laminates:
/// `<C eta_j, grad v_p>` in a conductor and `<C eta_j, eta_i>`, row-major
/// `nd x nd`. The conductivity is interpolated as in [`add_bulk_point`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_mass_point(
    mass: &mut [f64],
    nd: usize,
    basis: &[f64],
    db: &[[f64; 3]],
    w: &[[f64; 3]],
    det_j: f64,
    s: f64,
    np: usize,
    co: &BulkCoeffs,
    coil: Option<&CoilTerms<'_>>,
) {
    let n = basis.len();
    let ne = w.len();
    let mut c = [[0.0; 3]; 3];
    for (i, ci) in c.iter_mut().enumerate() {
        for (j, cij) in ci.iter_mut().enumerate() {
            let mut v = 0.0;
            for k in 0..n {
                v += co.sigma[k][i][j] * basis[k];
            }
            *cij = v;
        }
    }
    if let Some(r) = coil.and_then(|k| k.rotm) {
        c = rotate_tensor(&c, r, &basis[..r.len()]);
    }
    let csum: f64 = c.iter().flatten().map(|x| x.abs()).sum();
    if coil.is_none_or(|k| k.constraint_active) && csum > elmer_sparse::AEPS {
        for p in 0..np {
            for (j, wj) in w.iter().enumerate() {
                mass[p * nd + np + j] += dot(&matvec(&c, wj), &db[p]) * det_j * s;
            }
        }
    }
    // `<C A, eta>` is not used in a stranded coil.
    if coil.is_some_and(|k| k.stranded) {
        return;
    }
    for i in 0..ne {
        for j in 0..ne {
            mass[(np + i) * nd + np + j] += dot(&matvec(&c, &w[j]), &w[i]) * det_j * s;
        }
    }
}

/// The low-frequency laminate stack's eddy term of the transient `MASS`
/// (WhitneyAVSolver.F90:2447-2456), after [`add_mass_point`] at the same
/// point: `LamCond LamThick^2/12 (curl eta_j, curl eta_i)` with the nodal
/// `thick` and `cond` interpolated.
#[allow(clippy::too_many_arguments)]
pub(crate) fn add_laminate_mass_point(
    mass: &mut [f64],
    nd: usize,
    np: usize,
    basis: &[f64],
    curl: &[[f64; 3]],
    det_j: f64,
    s: f64,
    thick: &[f64],
    cond: &[f64],
) {
    let lt = interp(basis, thick);
    let lc = interp(basis, cond);
    for (i, ci) in curl.iter().enumerate() {
        for (j, cj) in curl.iter().enumerate() {
            mass[(np + i) * nd + np + j] += lc * (lt * lt) / 12.0 * dot(ci, cj) * det_j * s;
        }
    }
}

/// `Laminate Stack Model` of a material (WhitneyAVHarmonicSolver.F90:525-551).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaminateModel {
    /// `low-frequency model`.
    LowFrequency,
    /// `wide-frequency-band model`.
    WideFrequencyBand,
}

/// A laminate stack: the model, `Laminate Thickness` and `Laminate Stack
/// Conductivity` (`LamThick`, `LamCond`) at the element nodes, and the
/// element's `Omega`.
pub struct Laminate {
    pub model: LaminateModel,
    pub thick: Vec<f64>,
    pub cond: Vec<f64>,
    pub omega: f64,
}

/// `a * b` of two complex numbers with GCC's Fortran rules (no NaN
/// recovery): `(ar br - ai bi, ar bi + ai br)`.
fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// `a / b` with GCC's Fortran rules (`-fcx-fortran-rules`): Smith's range
/// reduction.
fn cdiv(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    if b.0.abs() < b.1.abs() {
        let ratio = b.0 / b.1;
        let div = b.1 + b.0 * ratio;
        ((a.0 * ratio + a.1) / div, (a.1 * ratio - a.0) / div)
    } else {
        let ratio = b.1 / b.0;
        let div = b.0 + b.1 * ratio;
        ((a.0 + a.1 * ratio) / div, (a.1 - a.0 * ratio) / div)
    }
}

/// glibc `csin` of a finite argument whose imaginary part is below the
/// overflow threshold: `(sin(x) cosh(y), cos(x) sinh(y))`.
fn csin(z: (f64, f64)) -> (f64, f64) {
    (z.0.sin() * z.1.cosh(), z.0.cos() * z.1.sinh())
}

/// glibc `__x2y2m1` (sysdeps/ieee754/dbl-64/x2y2m1.c): `x^2 + y^2 - 1`
/// from the exact products (`mul_split`) summed in order of magnitude
/// (`add_split` and `qsort` by absolute value after each step).
fn x2y2m1(x: f64, y: f64) -> f64 {
    let mul_split = |a: f64, b: f64| {
        let hi = a * b;
        (hi, a.mul_add(b, -hi))
    };
    let (h1, l1) = mul_split(x, x);
    let (h2, l2) = mul_split(y, y);
    let mut v = [l1, h1, l2, h2, -1.0];
    let sort = |s: &mut [f64]| s.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    sort(&mut v);
    for i in 0..=3 {
        let (a, b) = (v[i + 1], v[i]);
        let hi = a + b;
        v[i] = (a - hi) + b;
        v[i + 1] = hi;
        sort(&mut v[i + 1..]);
    }
    v[4] + v[3] + v[2] + v[1] + v[0]
}

/// glibc `clog` (math/s_clog_template.c) of a finite nonzero argument
/// without its scaled branches (a part above `DBL_MAX/2`, or both below
/// `DBL_MIN`), which are refused.
fn clog(z: (f64, f64)) -> Result<(f64, f64), MagnetoError> {
    let (mut ax, mut ay) = (z.0.abs(), z.1.abs());
    if ax < ay {
        std::mem::swap(&mut ax, &mut ay);
    }
    if !ax.is_finite() || !ay.is_finite() || ax > f64::MAX / 2.0 || ax < f64::MIN_POSITIVE {
        return Err(MagnetoError::unsupported("a laminate stack outside the unscaled branches of glibc's clog"));
    }
    let re = if ax == 1.0 {
        (ay * ay).ln_1p() / 2.0
    } else if ax > 1.0 && ax < 2.0 && ay < 1.0 {
        let mut d2m1 = (ax - 1.0) * (ax + 1.0);
        if ay >= f64::EPSILON {
            d2m1 += ay * ay;
        }
        d2m1.ln_1p() / 2.0
    } else if (0.5..1.0).contains(&ax) && ay < f64::EPSILON / 2.0 {
        ((ax - 1.0) * (ax + 1.0)).ln_1p() / 2.0
    } else if (0.5..1.0).contains(&ax) && ax * ax + ay * ay >= 0.5 {
        x2y2m1(ax, ay).ln_1p() / 2.0
    } else {
        ax.hypot(ay).ln()
    };
    Ok((re, z.1.atan2(z.0)))
}

/// `z**2d0`, which gfortran calls `cpow(z, (2, 0))` for: glibc's
/// `cexp((2, 0) * clog(z))`, with `cexp(w) = exp(wr) (cos(wi), sin(wi))`
/// below its overflow threshold (above it, refused).
fn cpow2(z: (f64, f64)) -> Result<(f64, f64), MagnetoError> {
    let w = cmul((2.0, 0.0), clog(z)?);
    if w.0.abs() > (f64::MAX_EXP - 1) as f64 * std::f64::consts::LN_2 {
        return Err(MagnetoError::unsupported("a laminate stack beyond glibc's plain cexp branch"));
    }
    let e = w.0.exp();
    Ok((e * w.1.cos(), e * w.1.sin()))
}

/// The laminate stack reluctivity at an integration point
/// (WhitneyAVHarmonicSolver.F90:1427-1440) from the interpolated real `mu`,
/// in the order of the Fortran expressions; `LamCond` is real (an
/// imaginary conductivity is refused upstream).
pub fn laminate_mu(mu: f64, lam: &Laminate, basis: &[f64]) -> Result<(f64, f64), MagnetoError> {
    // LocalLamThick = SUM(Basis*LamThick), LocalLamCond = SUM(Basis*LamCond).
    let th = interp(basis, &lam.thick);
    let lc = (interp(basis, &lam.cond), 0.0);
    let omega = lam.omega;
    Ok(match lam.model {
        LaminateModel::LowFrequency => {
            // mu = mu + im*Omega*LocalLamCond*LocalLamThick**2/12d0
            let t = cmul((0.0 * omega, omega), lc);
            let th2 = th * th;
            let t = (t.0 * th2 / 12.0, t.1 * th2 / 12.0);
            (mu + t.0, 0.0 + t.1)
        }
        LaminateModel::WideFrequencyBand => {
            // skind = SQRT(2d0*mu/(omega*LocalLamCond)), the real part of
            // the complex square root of a positive real quotient.
            let q = cdiv((2.0 * mu, 0.0), (omega * lc.0, omega * lc.1));
            if q.1 != 0.0 || q.0 <= 0.0 {
                return Err(MagnetoError::unsupported("a laminate stack whose skin depth is not real"));
            }
            let skind = q.0.sqrt();
            // mu = LocalLamCond * LocalLamThick * skind * omega* (1d0 + im)/8d0*
            //      (-im)*SIN(im*(1d0+im)*LocalLamThick/skind)/(-im*SIN(im*(1d0+im)*LocalLamThick/skind/2d0))**2d0
            let mut a = (lc.0 * th, lc.1 * th);
            a = (a.0 * skind, a.1 * skind);
            a = (a.0 * omega, a.1 * omega);
            a = cmul(a, (1.0, 1.0));
            a = (a.0 / 8.0, a.1 / 8.0);
            a = cmul(a, (-0.0, -1.0));
            let i1 = cmul((0.0, 1.0), (1.0, 1.0));
            let z1 = ((i1.0 * th) / skind, (i1.1 * th) / skind);
            a = cmul(a, csin(z1));
            let z2 = (z1.0 / 2.0, z1.1 / 2.0);
            let s2 = cmul((0.0, 1.0), csin(z2));
            let d = cpow2((-s2.0, -s2.1))?;
            cdiv(a, d)
        }
    })
}

/// The harmonic `LocalMatrix` (WhitneyAVHarmonicSolver.F90:1234) for real
/// coefficients and without electrodynamics: the stiffness `K` and damping
/// `D` matrices and the imaginary part of `K` (a laminate stack's complex
/// reluctivity; zero without one), combined by the caller into `K + i omega
/// D` (the `MASS` term is zero). Same layout and coefficients as
/// [`bulk_matrix`]; `D` carries `<C A, eta>` and `<C A, grad v>`.
///
/// The complex source `L` is kept as its real and imaginary parts (its
/// products with the real basis split exactly): `src` gives the imaginary
/// current density and the fixing potential.
pub fn harmonic_bulk_matrix(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    np: usize,
    co: &BulkCoeffs,
    lam: Option<&Laminate>,
    src: &HarmonicSources<'_>,
) -> Result<HarmonicLocal, MagnetoError> {
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let nd = np + ne;
    let mut loc = Local::new(nd);
    let mut damp = vec![0.0; nd * nd];
    let mut mass = vec![0.0; nd * nd];
    let mut stiff_im = vec![0.0; nd * nd];
    let mut force_im = vec![0.0; nd];
    let mut jfix_force = [vec![0.0; n], vec![0.0; n]];
    let mut jfix_vec = [vec![[0.0; 3]; n], vec![[0.0; 3]; n]];
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let (basis, db, s) = (&pt.basis[..n], &pt.dbasis[..n], rule.s[t]);
        let det_j = pt.det_j;
        let mut c = [[0.0; 3]; 3];
        for (i, ci) in c.iter_mut().enumerate() {
            for (j, cij) in ci.iter_mut().enumerate() {
                let mut v = 0.0;
                for k in 0..n {
                    v += co.sigma[k][i][j] * basis[k];
                }
                *cij = v;
            }
        }
        if let Some(r) = src.coil.as_ref().and_then(|c| c.rotm) {
            c = rotate_tensor(&c, r, basis);
        }
        let mu = interp(basis, &co.nu);
        // `Nu(i,j) = SUM(Basis(1:n) * Acoef_t(i,j,1:n))` (:1442-1454).
        let nu_t = src.nu.map(|(re, im)| {
            let ip = |t: &[[f64; 3]; 3]| t.map(|r| r.map(|v| basis.iter().fold(0.0, |acc, b| acc + b * v)));
            (ip(re), ip(im))
        });
        // The laminate stack's complex reluctivity (`mu`, :1427-1440).
        let (mu, mu_im) = match lam {
            Some(lam) => laminate_mu(mu, lam, basis)?,
            None => (mu, 0.0),
        };
        let mut l = [0.0; 3];
        let mut m = [0.0; 3];
        for i in 0..3 {
            for k in 0..n {
                l[i] += co.load[k][i] * basis[k];
                m[i] += co.load[k][3 + i] * basis[k];
            }
        }
        let mut gv = [0.0; 3];
        for (j, g) in gv.iter_mut().enumerate() {
            for k in 0..n {
                *g += co.load[k][6] * db[k][j];
            }
        }
        let cg = matvec(&c, &gv);
        for i in 0..3 {
            l[i] -= cg[i];
        }
        // `AIMAG( MATMUL( LOAD(1:3,1:n), Basis(1:n) ) )` (`Electric
        // Potential im` is refused by the caller).
        let mut l_im = [0.0; 3];
        if let Some(j) = src.current_im {
            for (i, li) in l_im.iter_mut().enumerate() {
                for k in 0..n {
                    *li += j[k][i] * basis[k];
                }
            }
        }
        if src.jfix_collect {
            // `JFixFORCE` and `JFixVec` (WhitneyAVHarmonicSolver.F90:1482-1489).
            for (part, lp) in [&l, &l_im].into_iter().enumerate() {
                for i in 0..n {
                    jfix_force[part][i] += dot(lp, &db[i]) * det_j * s;
                    for c in 0..3 {
                        jfix_vec[part][i][c] += lp[c] * basis[i] * det_j * s;
                    }
                }
            }
        } else if let Some((pre, pim)) = src.jfix_pot {
            // `L = L - MATMUL(JfixPot, dBasisdx(1:n,:))` (:1490-1493).
            for (lp, pot) in [(&mut l, pre), (&mut l_im, pim)] {
                let mut g = [0.0; 3];
                for (k, gk) in g.iter_mut().enumerate() {
                    for (pi, d) in pot.iter().zip(db) {
                        *gk += pi * d[k];
                    }
                }
                for k in 0..3 {
                    lp[k] -= g[k];
                }
            }
        }

        let csum: f64 = c.iter().flatten().map(|x| x.abs()).sum();
        let constraint_active = src.coil.as_ref().is_none_or(|c| c.constraint_active);
        let stranded = src.coil.as_ref().is_some_and(|c| c.stranded);
        // `P_ip = SUM(Permittivity(1:n) * Basis(1:n))` of the
        // `Electrodynamics Model` (:1400).
        let p_ip = src.permittivity.map(|eps| interp(basis, eps));
        if constraint_active && (csum > elmer_sparse::AEPS || p_ip.is_some()) {
            for p in 0..np {
                for q in 0..np {
                    if let Some(pp) = p_ip {
                        damp[p * nd + q] += pp * dot(&db[q], &db[p]) * det_j * s;
                    }
                    loc.add(p, q, dot(&matvec(&c, &db[q]), &db[p]) * det_j * s);
                }
                let cdp = matvec(&c, &db[p]);
                for (j, wj) in pt.w.iter().enumerate().take(ne) {
                    damp[p * nd + np + j] += dot(&matvec(&c, wj), &db[p]) * det_j * s;
                    if let Some(pp) = p_ip {
                        mass[p * nd + np + j] += pp * dot(wj, &db[p]) * det_j * s;
                    }
                    loc.add(np + j, p, dot(&cdp, wj) * det_j * s);
                    if let Some(pp) = p_ip {
                        damp[(np + j) * nd + p] += pp * dot(wj, &db[p]) * det_j * s;
                    }
                }
            }
        }

        for i in 0..ne {
            let p = np + i;
            loc.force[p] += (dot(&l, &pt.w[i]) + dot(&m, &pt.curl[i])) * det_j * s;
            force_im[p] += dot(&l_im, &pt.w[i]) * det_j * s;
            for j in 0..ne {
                let q = np + j;
                let cj = &pt.curl[j];
                if let Some((re, im)) = &nu_t {
                    loc.add(p, q, dot(&matvec(re, cj), &pt.curl[i]) * det_j * s);
                    stiff_im[p * nd + q] += dot(&matvec(im, cj), &pt.curl[i]) * det_j * s;
                } else {
                    loc.add(p, q, dot(&[mu * cj[0], mu * cj[1], mu * cj[2]], &pt.curl[i]) * det_j * s);
                }
                if lam.is_some() {
                    stiff_im[p * nd + q] += dot(&[mu_im * cj[0], mu_im * cj[1], mu_im * cj[2]], &pt.curl[i]) * det_j * s;
                }
                if !stranded {
                    damp[p * nd + q] += dot(&matvec(&c, &pt.w[j]), &pt.w[i]) * det_j * s;
                }
                if let Some(pp) = p_ip {
                    mass[p * nd + q] += pp * dot(&pt.w[j], &pt.w[i]) * det_j * s;
                }
            }
        }
    }
    Ok(HarmonicLocal { loc, damp, mass, stiff_im, force_im, jfix_force, jfix_vec })
}

/// `MATMUL(MATMUL(RotMLoc, C), TRANSPOSE(RotMLoc))` with `RotMLoc` the
/// nodal `rotm` interpolated with `basis`.
pub(crate) fn rotate_tensor(c: &[[f64; 3]; 3], rotm: &[[[f64; 3]; 3]], basis: &[f64]) -> [[f64; 3]; 3] {
    let mut r = [[0.0; 3]; 3];
    for (i, ri) in r.iter_mut().enumerate() {
        for (j, rij) in ri.iter_mut().enumerate() {
            let mut v = 0.0;
            for (m, b) in rotm.iter().zip(basis) {
                v += m[i][j] * b;
            }
            *rij = v;
        }
    }
    let mut rc = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut v = 0.0;
            for k in 0..3 {
                v += r[i][k] * c[k][j];
            }
            rc[i][j] = v;
        }
    }
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut v = 0.0;
            for k in 0..3 {
                v += rc[i][k] * r[j][k];
            }
            out[i][j] = v;
        }
    }
    out
}

/// A complex 3x3 tensor: its real and imaginary parts.
pub type ComplexTensor<'a> = (&'a [[f64; 3]; 3], &'a [[f64; 3]; 3]);

/// The imaginary sources and the fixing potential of one element of the
/// harmonic `LocalMatrix`.
#[derive(Default)]
pub struct HarmonicSources<'a> {
    /// `Current Density im` at the element's nodes.
    pub current_im: Option<&'a [[f64; 3]]>,
    /// `JFixSolve`: collect `JFixFORCE` and `JFixVec`.
    pub jfix_collect: bool,
    /// `JfixPot(1:n)` (real, imaginary parts) once the fixing potential is
    /// solved (`Jfix` without `JFixSolve`).
    pub jfix_pot: Option<(&'a [f64], &'a [f64])>,
    /// A coil component's element (WhitneyAVHarmonicSolver.F90:1326-1361,
    /// 1501, 1590); `None` elsewhere.
    pub coil: Option<CoilTerms<'a>>,
    /// The complex reluctivity (real, imaginary parts) of an array
    /// `Reluctivity` or a `Reluctivity im`, constant over the element, in
    /// place of `co.nu`. Not with a laminate stack.
    pub nu: Option<ComplexTensor<'a>>,
    /// `Electrodynamics Model`: the (real) permittivity at the nodes
    /// (`GetPermittivity`), which adds `<P grad V, grad v>` and `<P A,
    /// eta>`, `<P A, grad v>`, `<P grad V, eta>` (:1501-1540, 1593-1596).
    pub permittivity: Option<&'a [f64]>,
}

/// What a coil body changes in the harmonic `LocalMatrix`.
pub struct CoilTerms<'a> {
    /// `ConstraintActive` (`Activate Constraint`): without it the nodal
    /// conductor block `NONCOIL_CONDUCTOR` is left out.
    pub constraint_active: bool,
    /// A stranded coil: no `<i omega C A, eta>` term.
    pub stranded: bool,
    /// `UseRotM` (a foil winding): `C = RotM C RotM^T`, `RotM` at the nodes.
    pub rotm: Option<&'a [[[f64; 3]; 3]]>,
}

/// One element of the harmonic `LocalMatrix`.
pub struct HarmonicLocal {
    /// The real stiffness `K` and the real part of `FORCE`.
    pub loc: Local,
    /// `D`.
    pub damp: Vec<f64>,
    /// `MASS`, nonzero only with the `Electrodynamics Model`.
    pub mass: Vec<f64>,
    /// The imaginary part of `K`.
    pub stiff_im: Vec<f64>,
    /// The imaginary part of `FORCE`.
    pub force_im: Vec<f64>,
    /// `JFixFORCE(1:n)` (real, imaginary) when collected.
    pub jfix_force: [Vec<f64>; 2],
    /// `JFixVec(:,1:n)` (real, imaginary) when collected.
    pub jfix_vec: [Vec<[f64; 3]>; 2],
}

/// Nodal coefficients of `LocalMatrixBC`.
pub struct BcCoeffs {
    /// `Magnetic Transfer Coefficient` (`Bcoef`).
    pub transfer: Vec<f64>,
    /// `LOAD(1:3)` magnetic field strength, `LOAD(4)` electric current
    /// density, `LOAD(5)` electric transfer coefficient.
    pub load: Vec<[f64; 5]>,
}

/// `LocalMatrixBC` (WhitneyAVSolver.F90:2691) without the perfect electric
/// conductor and outflow terms.
pub fn bc_matrix(code: u16, xyz: &[[f64; 3]], gindex: &[i64], np: usize, co: &BcCoeffs) -> Result<Local, MagnetoError> {
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let mut loc = Local::new(np + ne);
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let (basis, s, det_j) = (&pt.basis[..n], rule.s[t], pt.det_j);
        let b = interp(basis, &co.transfer);
        let mut l = [0.0; 3];
        for (i, li) in l.iter_mut().enumerate() {
            for k in 0..n {
                *li += co.load[k][i] * basis[k];
            }
        }
        let f = interp(basis, &co.load.iter().map(|x| x[3]).collect::<Vec<_>>());
        let tc = interp(basis, &co.load.iter().map(|x| x[4]).collect::<Vec<_>>());
        for p in 0..np {
            loc.force[p] += f * basis[p] * det_j * s;
            for q in 0..np {
                loc.add(p, q, tc * basis[p] * basis[q] * det_j * s);
            }
        }
        for i in 0..ne {
            let p = np + i;
            loc.force[p] -= dot(&l, &pt.w[i]) * det_j * s;
            for j in 0..ne {
                loc.add(p, np + j, b * dot(&pt.w[i], &pt.w[j]) * det_j * s);
            }
        }
    }
    Ok(loc)
}

/// `LocalMatrixAirGapBC` (WhitneyAVSolver.F90:2828):
/// `d / (mu_r mu_0) <curl A, curl eta>` over the gap surface.
pub fn air_gap_matrix(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    np: usize,
    gap_length: &[f64],
    gap_mu: &[f64],
) -> Result<Local, MagnetoError> {
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let mut loc = Local::new(np + ne);
    let mu_vacuum = 4.0 * crate::material::PI * 1e-7;
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let (basis, s, det_j) = (&pt.basis[..n], rule.s[t], pt.det_j);
        let len = interp(basis, gap_length);
        let mu_air = interp(basis, gap_mu);
        for i in 0..ne {
            for j in 0..ne {
                loc.add(
                    np + i,
                    np + j,
                    len / (mu_air * mu_vacuum) * dot(&pt.curl[i], &pt.curl[j]) * det_j * s,
                );
            }
        }
    }
    Ok(loc)
}

/// `LocalMatrixThinSheet` (WhitneyAVHarmonicSolver.F90:1828): a thin
/// conducting, permeable sheet of thickness `d` on a boundary face. Returns
/// the stiffness and the damping matrix (`<d C A, grad v>`, `<d C A, eta>`)
/// the caller combines into `K + i omega D`.
pub fn thin_sheet_matrix(
    code: u16,
    xyz: &[[f64; 3]],
    gindex: &[i64],
    np: usize,
    thickness: &[f64],
    permeability: &[f64],
    conductivity: &[f64],
) -> Result<(Local, Vec<f64>), MagnetoError> {
    let n = (code % 100) as usize;
    let ne = crate::topology::edge_map(code / 100).len();
    let nd = np + ne;
    let mut loc = Local::new(nd);
    let mut damp = vec![0.0; nd * nd];
    let mu_vacuum = 4.0 * crate::material::PI * 1e-7;
    let rule = edge_rule(code)?;
    let mut status = MetricStatus::default();
    for t in 0..rule.len() {
        let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
        let (basis, db, s, det_j) = (&pt.basis[..n], &pt.dbasis[..n], rule.s[t], pt.det_j);
        let d = interp(basis, thickness);
        let mu = interp(basis, permeability);
        let c = interp(basis, conductivity);
        let conductor = c.abs() > elmer_sparse::AEPS;
        if conductor {
            for p in 0..np {
                for q in 0..np {
                    loc.add(p, q, d * c * dot(&db[q], &db[p]) * det_j * s);
                }
                for (j, wj) in pt.w.iter().enumerate().take(ne) {
                    damp[p * nd + np + j] += d * c * dot(wj, &db[p]) * det_j * s;
                    loc.add(np + j, p, d * c * dot(&db[p], wj) * det_j * s);
                }
            }
        }
        for i in 0..ne {
            let p = np + i;
            for j in 0..ne {
                let q = np + j;
                loc.add(p, q, d / (mu * mu_vacuum) * dot(&pt.curl[i], &pt.curl[j]) * det_j * s);
                if conductor {
                    damp[p * nd + q] += d * c * dot(&pt.w[j], &pt.w[i]) * det_j * s;
                }
            }
        }
    }
    Ok((loc, damp))
}

#[cfg(test)]
mod tests {
    use super::*;

    const TET: [[f64; 3]; 4] = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    fn coeffs(nu: f64, sigma: f64) -> BulkCoeffs {
        let mut c = [[0.0; 3]; 3];
        for (i, ci) in c.iter_mut().enumerate() {
            ci[i] = sigma;
        }
        BulkCoeffs {
            nu: vec![nu; 4],
            sigma: vec![c; 4],
            load: vec![[0.0; 7]; 4],
        }
    }

    #[test]
    fn curl_curl_block_is_symmetric_and_kills_gradients() {
        let loc = bulk_matrix(504, &TET, &[1, 2, 3, 4], 0, &coeffs(2.0, 0.0)).unwrap();
        assert_eq!(loc.nd, 6);
        for p in 0..6 {
            for q in 0..6 {
                assert!((loc.at(p, q) - loc.at(q, p)).abs() < 1e-14);
            }
        }
        // A nodal gradient has edge DOFs u_b - u_a along each edge (a -> b
        // towards the larger global number): its curl, and so K x, is zero.
        let phi = [0.3, -1.2, 0.7, 2.0];
        let x: Vec<f64> = crate::topology::edge_map(5)
            .iter()
            .map(|&[a, b]| phi[a.max(b)] - phi[a.min(b)])
            .collect();
        for p in 0..6 {
            let r: f64 = (0..6).map(|q| loc.at(p, q) * x[q]).sum();
            assert!(r.abs() < 1e-13, "row {p}: {r}");
        }
    }

    #[test]
    fn conductor_couples_potential_into_the_edge_rows_only() {
        let loc = bulk_matrix(504, &TET, &[1, 2, 3, 4], 4, &coeffs(1.0, 3.0)).unwrap();
        assert_eq!(loc.nd, 10);
        // <C grad V, grad v> is the P1 Laplacian times sigma: rows sum to 0.
        for p in 0..4 {
            let r: f64 = (0..4).map(|q| loc.at(p, q)).sum();
            assert!(r.abs() < 1e-13);
        }
        // Steady state: the V rows carry no A coupling.
        for p in 0..4 {
            for q in 4..10 {
                assert_eq!(loc.at(p, q), 0.0);
            }
        }
        assert!((4..10).any(|p| (0..4).any(|q| loc.at(p, q) != 0.0)));
    }

    #[test]
    fn current_density_bc_loads_the_potential_rows() {
        let tri = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let co = BcCoeffs {
            transfer: vec![0.0; 3],
            load: vec![[0.0, 0.0, 0.0, 5.0, 0.0]; 3],
        };
        let loc = bc_matrix(303, &tri, &[1, 2, 3], 3, &co).unwrap();
        // J * area = 5 * 2, split evenly over the three nodes.
        let total: f64 = loc.force[..3].iter().sum();
        assert!((total - 10.0).abs() < 1e-13);
        assert!(loc.force[3..].iter().all(|&f| f == 0.0));
    }

    /// The coil terms: without `Activate Constraint` the nodal conductor
    /// block is gone, a stranded coil has no `<C A, eta>` damping, and a
    /// foil winding's RotM turns the conductivity.
    #[test]
    fn coil_terms_of_the_harmonic_matrix() {
        let co = coeffs(1.0, 5.0);
        let plain = harmonic_bulk_matrix(504, &TET, &[1, 2, 3, 4], 4, &co, None, &HarmonicSources::default()).unwrap();
        let src = |constraint_active, stranded| HarmonicSources {
            coil: Some(CoilTerms { constraint_active, stranded, rotm: None }),
            ..Default::default()
        };
        let off = harmonic_bulk_matrix(504, &TET, &[1, 2, 3, 4], 4, &co, None, &src(false, false)).unwrap();
        let nd = 10;
        assert!(plain.loc.at(0, 0) != 0.0 && off.loc.at(0, 0) == 0.0);
        assert!((0..4).all(|p| (4..nd).all(|q| off.damp[p * nd + q] == 0.0)));
        assert_eq!(off.damp[4 * nd + 4], plain.damp[4 * nd + 4]);
        let stranded = harmonic_bulk_matrix(504, &TET, &[1, 2, 3, 4], 4, &co, None, &src(true, true)).unwrap();
        assert!((4..nd).all(|p| (4..nd).all(|q| stranded.damp[p * nd + q] == 0.0)));
        assert_eq!(stranded.loc.at(0, 0), plain.loc.at(0, 0));
        // An isotropic conductivity is unchanged by a rotation.
        let r = [[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]; 4];
        let turned = HarmonicSources { coil: Some(CoilTerms { constraint_active: true, stranded: false, rotm: Some(&r) }), ..Default::default() };
        let rot = harmonic_bulk_matrix(504, &TET, &[1, 2, 3, 4], 4, &co, None, &turned).unwrap();
        for (a, b) in rot.damp.iter().zip(&plain.damp) {
            assert!((a - b).abs() < 1e-12);
        }
    }
}
