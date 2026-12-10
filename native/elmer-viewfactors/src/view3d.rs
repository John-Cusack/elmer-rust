//! View factors of Cartesian geometry: a port of `viewfactors3d` of
//! `fem/src/view3d` (`ViewFactors.c` with `LineUtil.c`, `TriangleUtil.c`,
//! `BiLinearUtil.c` and `RayTrace.c`) for line (202, the Cartesian 2D case),
//! triangle (303) and bilinear quadrilateral (404) surfaces.
//!
//! Every pair of surfaces is integrated by adaptive bisection: a pair whose
//! differential factors (at the centres of the two elements) are below
//! `factor_eps`, or whose areas are below `area_eps`, gets `n_rays` rays
//! between random points of the two; an unblocked pair, or a partly blocked
//! one with small enough factors, is integrated by the Gauss rules and
//! scaled by the fraction of the rays that got through, the others are cut
//! again. Lines and quads always cut on odd levels. Blocking is tested
//! against the radiating surfaces themselves, in 2D against the collinear
//! neighbours combined into single segments (`Combine2DRaytraceElements`).
//!
//! The random points of a pair come from a PCG32 stream seeded by the pair
//! alone (`vrand_seed(vrand_pair_key(i, j, N))`), so the result does not
//! depend on the order the pairs are done in: they are spread over threads.
//!
//! The rays of a pair are tested against the whole box tree
//! (`RayHitGeometry`), or only against the candidates of the pair's shaft
//! (`ShaftCull.c`) when `Nrays * sqrt(N) >= 70` or `Viewfactor Shaft Cull`
//! asks for it, with the same answer. The inner integral in closed form and
//! the visibility by clipping are in [`crate::clip`], the shadow mesh that
//! `Viewfactor Combine Elements` makes of a 3D mesh in [`crate::reduce`].
//!
//! Not ported: the bicubic and biquadratic geometries.

use crate::clip::{visible, Shaft, Target, SC_MAXCAND};
use crate::radiator::{RadiatorParams, Rules};
use crate::Error;

/// `PolyFactors`: coefficients of the coordinates (rows 0-2) and of the
/// normal (rows 3-5) in `1, u` (lines), `1, u, v` (triangles) or
/// `1, u, v, uv` (quads).
pub(crate) type Poly = [[f64; 4]; 6];

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub(crate) enum Kind {
    Line,
    Tri,
    Quad,
}

/// A radiating surface: the indexes of its corner nodes in the coordinate
/// table, in Elmer order (2, 3 or 4 of them), and the unit normal that
/// points where it radiates (`Normals` of the Fortran, after
/// `DirectedNormalVector`).
#[derive(Clone, Debug)]
pub struct CartSurface {
    pub nodes: Vec<usize>,
    pub normal: [f64; 3],
}

/// `ShapeFunctionMatrix2`, `ShapeFunctionMatrix3` and
/// `ShapeFunctionMatrix4` (`elm_4node_quad_shape_functions`): node `k`,
/// coefficient `j`.
const M2: [[f64; 4]; 4] = [[1., -1., 0., 0.], [0., 1., 0., 0.], [0.; 4], [0.; 4]];
const M3: [[f64; 4]; 4] = [[1., -1., -1., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0.; 4]];
const M4: [[f64; 4]; 4] = [
    [1., -1., -1., 1.],
    [0., 1., 0., -1.],
    [0., 0., 0., 1.],
    [0., 0., 1., -1.],
];

impl Kind {
    fn of(n: usize) -> Result<Self, Error> {
        match n {
            2 => Ok(Kind::Line),
            3 => Ok(Kind::Tri),
            4 => Ok(Kind::Quad),
            n => Err(Error::Invalid(format!(
                "view factors of an element of {n} nodes"
            ))),
        }
    }

    fn corners(self) -> usize {
        match self {
            Kind::Line => 2,
            Kind::Tri => 3,
            Kind::Quad => 4,
        }
    }

    fn shape(self) -> &'static [[f64; 4]; 4] {
        match self {
            Kind::Line => &M2,
            Kind::Tri => &M3,
            Kind::Quad => &M4,
        }
    }
}

/// `InitPolyFactors` of one element (no normal for a shadowing element).
pub(crate) fn poly_of(kind: Kind, x: &[[f64; 3]], normal: Option<[f64; 3]>) -> Poly {
    let m = kind.shape();
    let nc = kind.corners();
    let mut p: Poly = [[0.0; 4]; 6];
    for j in 0..nc {
        for k in 0..nc {
            for n in 0..3 {
                p[n][j] += m[k][j] * x[k][n];
                if let Some(nr) = normal {
                    p[n + 3][j] += m[k][j] * nr[n];
                }
            }
        }
    }
    p
}

/// `LinearValue`.
#[inline]
fn lin(u: f64, n: &[f64; 4]) -> f64 {
    n[1] * u + n[0]
}

/// `TriangleValue`.
#[inline]
fn tri(u: f64, v: f64, n: &[f64; 4]) -> f64 {
    n[2] * v + n[1] * u + n[0]
}

/// `BiLinearValue`.
#[inline]
fn bilin(u: f64, v: f64, n: &[f64; 4]) -> f64 {
    (n[3] * u + n[2]) * v + n[1] * u + n[0]
}

/// `FunctionValue`.
#[inline]
pub(crate) fn value(kind: Kind, p: &Poly, u: f64, v: f64, row: usize) -> f64 {
    match kind {
        Kind::Line => lin(u, &p[row]),
        Kind::Tri => tri(u, v, &p[row]),
        Kind::Quad => bilin(u, v, &p[row]),
    }
}

/// `LinearEofA`: the length element (in the plane, as the C has it).
fn eofa_line(p: &Poly) -> f64 {
    let (dxdu, dydu) = (p[0][1], p[1][1]);
    (dxdu * dxdu + dydu * dydu).sqrt()
}

/// `TriangleEofA` and `BiLinearEofA` from the partial derivatives.
fn eofa(d: [[f64; 2]; 3]) -> f64 {
    let [[dxdu, dxdv], [dydu, dydv], [dzdu, dzdv]] = d;
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    (auu * avv - auv * auv).sqrt()
}

fn eofa_tri(p: &Poly) -> f64 {
    eofa([[p[0][1], p[0][2]], [p[1][1], p[1][2]], [p[2][1], p[2][2]]])
}

/// `BiLinearPartialU` and `BiLinearPartialV` of rows 0-2.
fn quad_partials(u: f64, v: f64, p: &Poly) -> [[f64; 2]; 3] {
    [0, 1, 2].map(|r| [p[r][3] * v + p[r][1], p[r][3] * u + p[r][2]])
}

fn eofa_quad(u: f64, v: f64, p: &Poly) -> f64 {
    eofa(quad_partials(u, v, p))
}

/// `LinearArea`, `TriangleArea` and `BiLinearArea`.
fn area(kind: Kind, p: &Poly, r: &Rules) -> f64 {
    let mut a = 0.0;
    match kind {
        Kind::Line => {
            for s in &r.s1 {
                a += s * eofa_line(p);
            }
        }
        Kind::Tri => {
            for s in &r.st {
                a += s * eofa_tri(p);
            }
        }
        Kind::Quad => {
            for i in 0..r.uq.len() {
                a += r.sq[i] * eofa_quad(r.uq[i], r.vq[i], p);
            }
        }
    }
    a
}

/// `BiLinearLength`: the length of the `u` (or `v`) isolines at 0 and 1.
fn quad_length(p: &Poly, u_not_v: bool, r: &Rules) -> f64 {
    let mut len = 0.0;
    for j in 0..2 {
        for i in 0..r.u1.len() {
            let e = if u_not_v {
                let d = quad_partials(r.u1[i], j as f64, p);
                (d[0][0] * d[0][0] + d[1][0] * d[1][0] + d[2][0] * d[2][0]).sqrt()
            } else {
                let d = quad_partials(j as f64, r.u1[i], p);
                (d[0][1] * d[0][1] + d[1][1] * d[1][1] + d[2][1] * d[2][1]).sqrt()
            };
            len += r.s1[i] * e;
        }
    }
    len
}

/// `LinearSubdivide`, `TriangleSubdivide` and `BiLinearSubdivide`.
fn subdivide(kind: Kind, p: &Poly, r: &Rules) -> (Poly, Poly) {
    let mut l: Poly = [[0.0; 4]; 6];
    let mut rt: Poly = [[0.0; 4]; 6];
    match kind {
        Kind::Line => {
            // LinearSubdivideHalfU
            for row in 0..6 {
                let xl = [lin(0.0, &p[row]), lin(0.5, &p[row])];
                let xr = [lin(0.5, &p[row]), lin(1.0, &p[row])];
                for i in 0..2 {
                    for j in 0..2 {
                        l[row][i] += M2[j][i] * xl[j];
                    }
                }
                for i in 0..2 {
                    for j in 0..2 {
                        rt[row][i] += M2[j][i] * xr[j];
                    }
                }
            }
        }
        Kind::Quad => {
            let half_u = quad_length(p, true, r) > quad_length(p, false, r);
            type Corners = [(f64, f64); 4];
            let (lc, rc): (Corners, Corners) = if half_u {
                (
                    [(0.0, 0.0), (0.5, 0.0), (0.5, 1.0), (0.0, 1.0)],
                    [(0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (0.5, 1.0)],
                )
            } else {
                (
                    [(0.0, 0.0), (1.0, 0.0), (1.0, 0.5), (0.0, 0.5)],
                    [(0.0, 0.5), (1.0, 0.5), (1.0, 1.0), (0.0, 1.0)],
                )
            };
            for row in 0..6 {
                let xl = lc.map(|(u, v)| bilin(u, v, &p[row]));
                let xr = rc.map(|(u, v)| bilin(u, v, &p[row]));
                for i in 0..4 {
                    for j in 0..4 {
                        l[row][i] += M4[j][i] * xl[j];
                    }
                }
                for i in 0..4 {
                    for j in 0..4 {
                        rt[row][i] += M4[j][i] * xr[j];
                    }
                }
            }
        }
        Kind::Tri => {
            let at = |u: f64, v: f64| [tri(u, v, &p[0]), tri(u, v, &p[1]), tri(u, v, &p[2])];
            let (x0, x1, x2) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
            let d2 = |a: [f64; 3], b: [f64; 3]| {
                (b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]) + (b[2] - a[2]) * (b[2] - a[2])
            };
            let (l1, l2, l3) = (d2(x0, x1), d2(x0, x2), d2(x1, x2));
            let set = |poly: &mut Poly, o: [f64; 3], e1: [f64; 3], b1: [f64; 3], e2: [f64; 3], b2: [f64; 3]| {
                for n in 0..3 {
                    poly[n][0] = o[n];
                    poly[n][1] = e1[n] - b1[n];
                    poly[n][2] = e2[n] - b2[n];
                }
            };
            if l1 > l2 && l1 > l3 {
                let xn = at(0.5, 0.0);
                set(&mut l, x0, xn, x0, x2, x0);
                set(&mut rt, xn, x1, xn, x2, xn);
            } else if l2 > l3 {
                let xn = at(0.0, 0.5);
                set(&mut l, x0, x1, x0, xn, x0);
                set(&mut rt, xn, x1, xn, x2, xn);
            } else {
                let xn = at(0.5, 0.5);
                set(&mut l, x0, x1, x0, xn, x0);
                set(&mut rt, x0, xn, x0, x2, x0);
            }
            for i in 3..6 {
                for j in 0..3 {
                    l[i][j] = p[i][j];
                    rt[i][j] = p[i][j];
                }
            }
        }
    }
    (l, rt)
}

/// `LinearIntegrateDiffToArea` (no cylinder): the factor from the point `f`
/// with normal `nf` to the line `p`, with the C's normalisations.
fn ida_line(p: &Poly, f: [f64; 3], nf: [f64; 3], r: &Rules) -> f64 {
    let (mut nfx, mut nfy) = (nf[0], nf[1]);
    let rs = nfx * nfx + nfy * nfy;
    if rs != 0.0 && (1.0 - rs).abs() > 1.0e-9 {
        // The C scales by the squared length here, not by its root.
        nfx *= rs;
        nfy *= rs;
    }
    let mut out = 0.0;
    let mut cos_a = 1.0;
    for i in 0..r.u1.len() {
        let u = r.u1[i];
        let dx = lin(u, &p[0]) - f[0];
        let dy = lin(u, &p[1]) - f[1];
        let rr = (dx * dx + dy * dy).sqrt();
        if rs > 0.0 {
            cos_a = (dx * nfx + dy * nfy) / rr;
            if cos_a < 1.0e-9 {
                continue;
            }
        }
        let (mut ntx, mut nty) = (lin(u, &p[3]), lin(u, &p[4]));
        let mut d = ntx * ntx + nty * nty;
        // The C tests the distance, not the normal, here.
        if (1.0 - rr).abs() > 1.0e-9 {
            d = 1.0 / d.sqrt();
            ntx *= d;
            nty *= d;
        }
        let cos_b = (-dx * ntx - dy * nty) / rr;
        if cos_b < 1.0e-9 {
            continue;
        }
        let ea = eofa_line(p);
        out += ea * r.s1[i] * cos_a * cos_b / (2.0 * rr);
    }
    out
}

/// `TriangleIntegrateDiffToArea` (no cylinder, by quadrature) for the triangle `p` of area
/// `area`.
fn ida_tri(p: &Poly, area: f64, f: [f64; 3], nf: [f64; 3], r: &Rules) -> f64 {
    let mut nf = nf;
    let mut rn = nf[0] * nf[0] + nf[1] * nf[1] + nf[2] * nf[2];
    if rn != 0.0 {
        rn = 1.0 / rn.sqrt();
        nf = nf.map(|c| c * rn);
    }
    let rs = rn;
    let (u, v) = (1.0 / 3.0, 1.0 / 3.0);
    let mut nt = [tri(u, v, &p[3]), tri(u, v, &p[4]), tri(u, v, &p[5])];
    let m = 1.0 / (nt[0] * nt[0] + nt[1] * nt[1] + nt[2] * nt[2]).sqrt();
    nt = nt.map(|c| c * m);
    let mut out = 0.0;
    let mut cos_a = 1.0;
    for i in 0..r.ut.len() {
        let (u, v) = (r.ut[i], r.vt[i]);
        let d = [
            tri(u, v, &p[0]) - f[0],
            tri(u, v, &p[1]) - f[1],
            tri(u, v, &p[2]) - f[2],
        ];
        let rr = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if rs != 0.0 {
            cos_a = (d[0] * nf[0] + d[1] * nf[1] + d[2] * nf[2]) / rr;
            if cos_a < 1.0e-8 {
                continue;
            }
        }
        let cos_b = (-d[0] * nt[0] - d[1] * nt[1] - d[2] * nt[2]) / rr;
        if cos_b < 1.0e-8 {
            continue;
        }
        out += 2.0 * area * cos_a * cos_b * r.st[i] / (rr * rr);
    }
    out
}

/// `BiLinearIntegrateDiffToArea` (no cylinder, by quadrature).
fn ida_quad(p: &Poly, f: [f64; 3], nf: [f64; 3], r: &Rules) -> f64 {
    let mut nf = nf;
    let mut rn = nf[0] * nf[0] + nf[1] * nf[1] + nf[2] * nf[2];
    if rn != 0.0 {
        rn = 1.0 / rn.sqrt();
        nf = nf.map(|c| c * rn);
    }
    let rs = rn;
    let mut out = 0.0;
    let mut cos_a = 1.0;
    for i in 0..r.uq.len() {
        let (u, v) = (r.uq[i], r.vq[i]);
        let mut nt = [bilin(u, v, &p[3]), bilin(u, v, &p[4]), bilin(u, v, &p[5])];
        let mut m = nt[0] * nt[0] + nt[1] * nt[1] + nt[2] * nt[2];
        if (1.0 - m).abs() > 1.0e-8 {
            m = 1.0 / m.sqrt();
            nt = nt.map(|c| c * m);
        }
        let d = [
            bilin(u, v, &p[0]) - f[0],
            bilin(u, v, &p[1]) - f[1],
            bilin(u, v, &p[2]) - f[2],
        ];
        let rr = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if rs != 0.0 {
            cos_a = (d[0] * nf[0] + d[1] * nf[1] + d[2] * nf[2]) / rr;
            if cos_a < 1.0e-8 {
                continue;
            }
        }
        let cos_b = (-d[0] * nt[0] - d[1] * nt[1] - d[2] * nt[2]) / rr;
        if cos_b < 1.0e-8 {
            continue;
        }
        let ea = eofa_quad(u, v, p);
        out += ea * cos_a * cos_b * r.sq[i] / (rr * rr);
    }
    out
}

/// `LinearViewFactor`: the crossed strings rule for two lines, zero unless
/// their centres face each other.
fn linear_view_factor(a: &Poly, b: &Poly) -> f64 {
    let eps = 1.0e-8;
    let fx = lin(0.5, &a[0]);
    let fy = lin(0.5, &a[1]);
    let nfx = lin(0.5, &a[3]);
    let nfy = lin(0.5, &a[4]);
    // The C's normalisation of the source normal divides the (not yet set)
    // target normal instead, which is then overwritten: the source normal
    // is used as it is.
    let mut ntx = lin(0.5, &b[3]);
    let mut nty = lin(0.5, &b[4]);
    let mut d = ntx * ntx + nty * nty;
    if (1.0 - d).abs() > eps {
        d = d.sqrt();
        ntx /= d;
        nty /= d;
    }
    let mut dx = lin(0.5, &b[0]) - fx;
    let mut dy = lin(0.5, &b[1]) - fy;
    let mut d = dx * dx + dy * dy;
    if d != 0.0 {
        d = 1.0 / d.sqrt();
        dx *= d;
        dy *= d;
    }
    let cos_a = nfx * dx + nfy * dy;
    let cos_b = -ntx * dx - nty * dy;
    if cos_a < eps || cos_b < eps {
        return 0.0;
    }
    let dist = |ub: f64, ua: f64| {
        let dx = lin(ub, &b[0]) - lin(ua, &a[0]);
        let dy = lin(ub, &b[1]) - lin(ua, &a[1]);
        (dx * dx + dy * dy).sqrt()
    };
    let mut fact = dist(0.0, 0.0);
    fact += dist(1.0, 1.0);
    fact -= dist(0.0, 1.0);
    fact -= dist(1.0, 0.0);
    fact /= 2.0;
    fact.abs()
}

/// `BBox_t`.
#[derive(Copy, Clone, Debug)]
pub(crate) struct BBox {
    pub(crate) xmin: f64,
    pub(crate) ymin: f64,
    pub(crate) zmin: f64,
    pub(crate) xmax: f64,
    pub(crate) ymax: f64,
    pub(crate) zmax: f64,
}

/// The C's `MIN` and `MAX` macros.
#[inline]
pub(crate) fn cmin(x: f64, y: f64) -> f64 {
    if x > y {
        y
    } else {
        x
    }
}

#[inline]
pub(crate) fn cmax(x: f64, y: f64) -> f64 {
    if x > y {
        x
    } else {
        y
    }
}

/// The parameters of the corners of a shadowing element, as `VolumeBBox`
/// and `ShaftInitBoxes` take them.
const CORNER_U: [f64; 4] = [0.0, 1.0, 0.0, 1.0];
const CORNER_V: [f64; 4] = [0.0, 0.0, 1.0, 1.0];

fn corner(e: &(Kind, Poly), j: usize) -> [f64; 3] {
    let (u, v) = (CORNER_U[j], CORNER_V[j]);
    [0, 1, 2].map(|n| value(e.0, &e.1, u, v, n))
}

/// `RayHitBBox`: whether the segment from `f` to `f + t` meets the box.
fn ray_hit_bbox(b: &BBox, f: [f64; 3], t: [f64; 3]) -> bool {
    let [fx, fy, fz] = f;
    let (mut tx, mut ty, mut tz) = (t[0] + fx, t[1] + fy, t[2] + fz);
    if b.xmin > fx && b.xmin > tx
        || b.xmax < fx && b.xmax < tx
        || b.ymin > fy && b.ymin > ty
        || b.ymax < fy && b.ymax < ty
        || b.zmin > fz && b.zmin > tz
        || b.zmax < fz && b.zmax < tz
    {
        return false;
    }
    if fx >= b.xmin && fx <= b.xmax && fy >= b.ymin && fy <= b.ymax && fz >= b.zmin && fz <= b.zmax {
        return true;
    }
    if tx >= b.xmin && tx <= b.xmax && ty >= b.ymin && ty <= b.ymax && tz >= b.zmin && tz <= b.zmax {
        return true;
    }
    tx -= fx;
    ty -= fy;
    tz -= fz;
    if tx.abs() < 1.0e-12 && (fx < b.xmin || fx > b.xmax) {
        return false;
    }
    if ty.abs() < 1.0e-12 && (fy < b.ymin || fy > b.ymax) {
        return false;
    }
    if tz.abs() < 1.0e-12 && (fz < b.zmin || fz > b.zmax) {
        return false;
    }
    let mut lo = -f64::MAX;
    let mut hi = f64::MAX;
    if tx.abs() >= 1.0e-12 {
        tx = 1.0 / tx;
        let mut tmax = (b.xmax - fx) * tx;
        let mut tmin = (b.xmin - fx) * tx;
        if tmin > tmax {
            std::mem::swap(&mut tmin, &mut tmax);
        }
        hi = tmax;
        lo = tmin;
    }
    if ty.abs() >= 1.0e-12 {
        ty = 1.0 / ty;
        let mut tmax = (b.ymax - fy) * ty;
        let mut tmin = (b.ymin - fy) * ty;
        if tmin > tmax {
            std::mem::swap(&mut tmin, &mut tmax);
        }
        if tmin > lo {
            lo = tmin;
        }
        if tmax < hi {
            hi = tmax;
        }
        if lo > hi {
            return false;
        }
    }
    if tz.abs() >= 1.0e-12 {
        tz = 1.0 / tz;
        let mut tmin = (b.zmin - fz) * tz;
        let mut tmax = (b.zmax - fz) * tz;
        if tmin > tmax {
            std::mem::swap(&mut tmin, &mut tmax);
        }
        if tmin > lo {
            lo = tmin;
        }
        if tmax < hi {
            hi = tmax;
        }
    }
    lo <= hi && (0.0..=1.0).contains(&lo)
}

/// `RayHitLine`.
fn ray_hit_line(p: &Poly, f: [f64; 3], d: [f64; 3], eps: f64) -> bool {
    let (x, y) = (&p[0], &p[1]);
    let (a11, a21, a12, a22) = (d[0], d[1], -x[1], -y[1]);
    let det = a11 * a22 - a12 * a21;
    if det.abs() < 1e-9 {
        return false;
    }
    let u = (a22 * (x[0] - f[0]) - a12 * (y[0] - f[1])) / det;
    if u < eps || u > 1.0 - eps {
        return false;
    }
    let u = (-a21 * (x[0] - f[0]) + a11 * (y[0] - f[1])) / det;
    !(u < eps || u > 1.0 - eps)
}

/// `RayHitTriangle`.
fn ray_hit_tri(p: &Poly, f: [f64; 3], d: [f64; 3], eps: f64) -> bool {
    let (x, y, z) = (&p[0], &p[1], &p[2]);
    let (a11, a12, a13) = (x[1], x[2], -d[0]);
    let (a21, a22, a23) = (y[1], y[2], -d[1]);
    let (a31, a32, a33) = (z[1], z[2], -d[2]);
    let mut det = a11 * (a22 * a33 - a32 * a23) + a12 * (a31 * a23 - a21 * a33) + a13 * (a21 * a32 - a31 * a22);
    if det.abs() < 1.0e-9 {
        return false;
    }
    det = 1.0 / det;
    let (px, py, pz) = (f[0] - x[0], f[1] - y[0], f[2] - z[0]);
    let (b31, b32, b33) = (a21 * a32 - a22 * a31, a12 * a31 - a11 * a32, a11 * a22 - a21 * a12);
    let t = det * (b31 * px + b32 * py + b33 * pz);
    if t < eps || t > 1.0 - eps {
        return false;
    }
    let (b11, b12, b13) = (a22 * a33 - a23 * a32, a32 * a13 - a12 * a33, a12 * a23 - a22 * a13);
    let u = det * (b11 * px + b12 * py + b13 * pz);
    if u < 0.0 || u > 1.0 {
        return false;
    }
    let (b21, b22, b23) = (a23 * a31 - a21 * a33, a11 * a33 - a31 * a13, a21 * a13 - a11 * a23);
    let v = det * (b21 * px + b22 * py + b23 * pz);
    if v < 0.0 || v > 1.0 {
        return false;
    }
    (u + v) <= 1.0
}

/// `RayHitBiLinear`.
fn ray_hit_quad(p: &Poly, f: [f64; 3], d: [f64; 3], eps: f64) -> bool {
    let (x, y, z) = (&p[0], &p[1], &p[2]);
    let [fx, fy, fz] = f;
    let [dx, dy, dz] = d;
    let a0 = -dy * x[1] + dx * y[1];
    let b0 = -dy * x[2] + dx * y[2];
    let c0 = -dy * x[3] + dx * y[3];
    let d0 = -dy * (fx - x[0]) + dx * (fy - y[0]);
    let a1 = -dy * z[1] + dz * y[1];
    let b1 = -dy * z[2] + dz * y[2];
    let c1 = -dy * z[3] + dz * y[3];
    let d1 = -dy * (fz - z[0]) + dz * (fy - y[0]);

    let (td, tf, tx) = if dx.abs() > dy.abs() && dx.abs() > dz.abs() {
        (dx, fx, x)
    } else if dy.abs() > dz.abs() {
        (dy, fy, y)
    } else {
        (dz, fz, z)
    };
    let hit_at = |u: f64, v: f64| -> bool {
        let t = (bilin(u, v, tx) - tf) / td;
        t > eps && t < 1.0 - eps
    };
    let inside = |s: f64| (0.0..=1.0).contains(&s);

    if c0.abs() < 1.0e-12 && c1.abs() < 1.0e-12 {
        let a = a0 * b1 - a1 * b0;
        if a.abs() < 1.0e-12 {
            return false;
        }
        let a = 1.0 / a;
        let u = a * (b1 * d0 - b0 * d1);
        if inside(u) {
            let v = a * (a0 * d1 - a1 * d0);
            if inside(v) {
                return hit_at(u, v);
            }
        }
        return false;
    }
    if c0.abs() < 1.0e-12 && a0.abs() < 1.0e-12 {
        let v = d0 / b0;
        if inside(v) {
            let u = (d1 - b1 * v) / (a1 + c1 * v);
            if inside(u) {
                return hit_at(u, v);
            }
        }
        return false;
    }
    if c1.abs() < 1.0e-12 && a1.abs() < 1.0e-12 {
        let v = d1 / b1;
        if inside(v) {
            let u = (d0 - b0 * v) / (a0 + c0 * v);
            if inside(u) {
                return hit_at(u, v);
            }
        }
        return false;
    }
    if c0.abs() < 1.0e-12 && b0.abs() < 1.0e-12 {
        let u = d0 / a0;
        if inside(u) {
            let v = (d1 - a1 * u) / (b1 + c1 * u);
            if inside(v) {
                return hit_at(u, v);
            }
        }
        return false;
    }
    if c1.abs() < 1.0e-12 && b1.abs() < 1.0e-12 {
        let u = d1 / a1;
        if inside(u) {
            let v = (d0 - a0 * u) / (b0 + c0 * u);
            if inside(v) {
                return hit_at(u, v);
            }
        }
        return false;
    }

    let a = c0 * b1 - b0 * c1;
    let b = d0 * c1 - b0 * a1 + a0 * b1 - c0 * d1;
    let c = d0 * a1 - a0 * d1;
    let solve_u = |v: f64| -> f64 {
        if (a0 + c0 * v).abs() < 1.0e-12 {
            (d1 - b1 * v) / (a1 + c1 * v)
        } else {
            (d0 - b0 * v) / (a0 + c0 * v)
        }
    };
    if a.abs() < 1.0e-12 {
        if b.abs() < 1.0e-12 {
            return false;
        }
        let v = -c / b;
        if v < 0.0 || v > 1.0 {
            return false;
        }
        let u = solve_u(v);
        if u < 0.0 || u > 1.0 {
            return false;
        }
        return hit_at(u, v);
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return false;
    }
    let disc = disc.sqrt();
    let v = if b > 0.0 { -2.0 * c / (b + disc) } else { (-b + disc) / (2.0 * a) };
    if inside(v) {
        let u = solve_u(v);
        if inside(u) && hit_at(u, v) {
            return true;
        }
    }
    let v = if b > 0.0 { -(b + disc) / (2.0 * a) } else { 2.0 * c / (-b + disc) };
    if inside(v) {
        let u = solve_u(v);
        if inside(u) && hit_at(u, v) {
            return true;
        }
    }
    false
}

/// `(*RayHit[type])`.
fn ray_hit(e: &(Kind, Poly), f: [f64; 3], d: [f64; 3], eps: f64) -> bool {
    match e.0 {
        Kind::Line => ray_hit_line(&e.1, f, d, eps),
        Kind::Tri => ray_hit_tri(&e.1, f, d, eps),
        Kind::Quad => ray_hit_quad(&e.1, f, d, eps),
    }
}

/// `VolumeBounds_t`: a node of the box tree over the shadowing elements.
struct Volume {
    bbox: BBox,
    kids: Option<[usize; 2]>,
    elements: Vec<usize>,
}

/// `VolumeBBox`.
fn volume_bbox(elements: &[usize], rt: &[(Kind, Poly)]) -> BBox {
    let (mut xmin, mut ymin, mut zmin) = (1.0e20, 1.0e20, 1.0e20);
    let (mut xmax, mut ymax, mut zmax) = (-1.0e20, -1.0e20, -1.0e20);
    for &k in elements {
        for j in 0..rt[k].0.corners() {
            let [x, y, z] = corner(&rt[k], j);
            xmin = cmin(x, xmin);
            ymin = cmin(y, ymin);
            zmin = cmin(z, zmin);
            xmax = cmax(x, xmax);
            ymax = cmax(y, ymax);
            zmax = cmax(z, zmax);
        }
    }
    BBox {
        xmin,
        ymin,
        zmin,
        xmax,
        ymax,
        zmax,
    }
}

fn in_box(b: &BBox, [x, y, z]: [f64; 3]) -> bool {
    x >= b.xmin && x <= b.xmax && y >= b.ymin && y <= b.ymax && z >= b.zmin && z <= b.zmax
}

/// `MAX_LEVEL` of `RayTrace.c`.
const MAX_LEVEL: usize = 16;

/// `VolumeDivide`: split the box in its longest direction; an element goes
/// left when one of its corners is in the left half, else right.
fn volume_divide(vols: &mut Vec<Volume>, at: usize, n_bounds: usize, rt: &[(Kind, Poly)], level: usize) {
    let bb = vols[at].bbox;
    let l1 = bb.xmax - bb.xmin;
    let l2 = bb.ymax - bb.ymin;
    let l3 = bb.zmax - bb.zmin;
    let (mut lb, mut rb) = (bb, bb);
    let axis = if l1 > l2 && l1 > l3 {
        let m = (bb.xmax - bb.xmin) / 2.0 + bb.xmin;
        lb.xmax = m;
        rb.xmin = m;
        0
    } else if l2 > l3 {
        let m = (bb.ymax - bb.ymin) / 2.0 + bb.ymin;
        lb.ymax = m;
        rb.ymin = m;
        1
    } else {
        let m = (bb.zmax - bb.zmin) / 2.0 + bb.zmin;
        lb.zmax = m;
        rb.zmin = m;
        2
    };
    let (mut le, mut re) = (Vec::new(), Vec::new());
    for &k in &vols[at].elements {
        let (mut left, mut right) = (false, false);
        for j in 0..rt[k].0.corners() {
            let x = corner(&rt[k], j);
            left |= in_box(&lb, x);
            right |= in_box(&rb, x);
        }
        if left {
            le.push(k);
        } else if right {
            re.push(k);
        }
    }
    let lbb = volume_bbox(&le, rt);
    let rbb = volume_bbox(&re, rt);
    let (vv, vl, vr) = match axis {
        0 => (l1, lbb.xmax - lbb.xmin, rbb.xmax - rbb.xmin),
        1 => (l2, lbb.ymax - lbb.ymin, rbb.ymax - rbb.ymin),
        _ => (l3, lbb.zmax - lbb.zmin, rbb.zmax - rbb.zmin),
    };
    if vl - vv > -1.0e-12 || vr - vv > -1.0e-12 {
        return;
    }
    let (nl, nr) = (le.len(), re.len());
    let li = vols.len();
    vols.push(Volume {
        bbox: lbb,
        kids: None,
        elements: le,
    });
    let ri = vols.len();
    vols.push(Volume {
        bbox: rbb,
        kids: None,
        elements: re,
    });
    vols[at].kids = Some([li, ri]);
    if nl > n_bounds && level < MAX_LEVEL {
        volume_divide(vols, li, n_bounds, rt, level + 1);
    }
    if nr > n_bounds && level < MAX_LEVEL {
        volume_divide(vols, ri, n_bounds, rt, level + 1);
    }
    for i in [li, ri] {
        let b = &mut vols[i].bbox;
        b.xmin -= 0.001 * (b.xmax - b.xmin);
        b.xmax += 0.001 * (b.xmax - b.xmin);
        b.ymin -= 0.001 * (b.ymax - b.ymin);
        b.ymax += 0.001 * (b.ymax - b.ymin);
        b.zmin -= 0.001 * (b.zmax - b.zmin);
        b.zmax += 0.001 * (b.zmax - b.zmin);
    }
}

/// The PCG32 stream of `vrand()`, seeded per element pair (`vrand_seed`).
struct Pcg {
    state: u64,
    inc: u64,
}

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

impl Pcg {
    /// The stream `vrand_init` sets up for thread 0 of rank 0, which the
    /// serial radiator path draws from without reseeding.
    fn init() -> Self {
        Self {
            state: 0x853c49e6748fea9b,
            inc: 0xda3e39cb94b95bdb,
        }
    }

    /// `vrand_seed(vrand_pair_key(a, b, n))`.
    fn for_pair(a: usize, b: usize, n: usize) -> Self {
        let (lo, hi) = (a.min(b) as u64, a.max(b) as u64);
        let key = lo.wrapping_mul(n as u64).wrapping_add(hi);
        Self {
            state: splitmix64(key.wrapping_add(0x853c49e6748fea9b)),
            inc: splitmix64(key.wrapping_add(0xda3e39cb94b95bdb)),
        }
    }

    /// `vrand()`: `pcg32_random() / (double)UINT32_MAX`.
    fn next(&mut self) -> f64 {
        let old = self.state;
        self.state = old.wrapping_mul(6364136223846793005).wrapping_add(self.inc | 1);
        let x = (((old >> 18) ^ old) >> 27) as u32;
        let r = (old >> 59) as u32;
        x.rotate_right(r) as f64 / u32::MAX as f64
    }
}

/// What every pair shares: the rules, the tolerances, the shadowing
/// elements and their box tree.
struct Shared {
    rules: Rules,
    p: RadiatorParams,
    pi: f64,
    rt: Vec<(Kind, Poly)>,
    volumes: Vec<Volume>,
    /// `ShaftRayCull`: the rays of a pair see its candidates only.
    cull: bool,
    /// `RTElementBBox` and the `ContourPrepare` of every shadowing element
    /// (`None` without a normal), for the shafts.
    rt_shaft: Vec<(BBox, Option<Target>)>,
}

impl Shared {
    /// `RayHitVolumeBounds` from the root (`RayHitGeometry`).
    fn ray_blocked(&self, f: [f64; 3], d: [f64; 3]) -> bool {
        self.hit_volume(0, f, d)
    }

    fn hit_volume(&self, at: usize, f: [f64; 3], d: [f64; 3]) -> bool {
        let v = &self.volumes[at];
        if !ray_hit_bbox(&v.bbox, f, d) {
            return false;
        }
        if let Some([l, r]) = v.kids {
            if self.hit_volume(l, f, d) {
                return true;
            }
            return self.hit_volume(r, f, d);
        }
        v.elements.iter().any(|&j| ray_hit(&self.rt[j], f, d, self.p.ray_eps))
    }

    /// `ShaftCandidates`: the shadowing elements that can block the shaft,
    /// `None` when there are more than `SC_MAXCAND`.
    fn candidates(&self, s: &Shaft) -> Option<Vec<usize>> {
        let mut list = Vec::new();
        self.walk(0, s, &mut list)?;
        Some(list)
    }

    /// `Walk`.
    fn walk(&self, at: usize, s: &Shaft, list: &mut Vec<usize>) -> Option<()> {
        let v = &self.volumes[at];
        if !s.meets(&v.bbox) {
            return Some(());
        }
        if let Some([l, r]) = v.kids {
            self.walk(l, s, list)?;
            return self.walk(r, s, list);
        }
        for &j in &v.elements {
            let (bbox, target) = &self.rt_shaft[j];
            if !s.meets(bbox) || s.cannot_block(target.as_ref()) || list.contains(&j) {
                continue;
            }
            if list.len() >= SC_MAXCAND {
                return None;
            }
            list.push(j);
        }
        Some(())
    }
}

/// A node of the subdivision tree of one element of a pair.
#[derive(Clone)]
struct Node {
    kind: Kind,
    poly: Poly,
    area: f64,
    kids: Option<[usize; 2]>,
    /// The view factors of the `GeometryList_t` links, in the order they
    /// were added (the C prepends them).
    links: Vec<f64>,
}

/// The integration of one pair: the trees of its two elements, `a` the
/// row element (whose links are summed) and `b` the column element.
struct Pair<'a> {
    sh: &'a Shared,
    nodes: Vec<Node>,
    rng: Pcg,
}

impl Pair<'_> {
    /// `(*IntegrateDiffToArea[GB->GeometryType])( GB,NULL,F,N )`.
    fn ida(&self, x: usize, f: [f64; 3], nf: [f64; 3]) -> f64 {
        let n = &self.nodes[x];
        match n.kind {
            Kind::Line => ida_line(&n.poly, f, nf, &self.sh.rules),
            Kind::Tri | Kind::Quad => {
                if self.sh.p.closed_form {
                    let r = nf[0] * nf[0] + nf[1] * nf[1] + nf[2] * nf[2];
                    if let (true, Some(t)) = (r != 0.0, Target::prepare(n.kind, &n.poly)) {
                        let r = 1.0 / r.sqrt();
                        return t.contour(f, nf.map(|c| c * r));
                    }
                }
                if n.kind == Kind::Tri {
                    ida_tri(&n.poly, n.area, f, nf, &self.sh.rules)
                } else {
                    ida_quad(&n.poly, f, nf, &self.sh.rules)
                }
            }
        }
    }

    /// The shaft of the pair: the target `b` and the candidate blockers,
    /// when the cull or the clipping wants them and the pair has one.
    fn shaft(&self, a: usize, b: usize) -> Option<(Target, Vec<usize>)> {
        if !(self.sh.cull || self.sh.p.clip) {
            return None;
        }
        let of = |x: usize| Target::prepare(self.nodes[x].kind, &self.nodes[x].poly);
        let (ta, tb) = (of(a)?, of(b)?);
        let cand = self.sh.candidates(&Shaft::new(&ta, &tb))?;
        Some((tb, cand))
    }

    /// The integral over `a` (points, normals and weights from `points`) of
    /// what is visible of the shaft's target, with the blockers clipped
    /// away; `None` when the pair must be resolved by rays.
    fn clipped(&self, shaft: &(Target, Vec<usize>), points: &[([f64; 3], [f64; 3], f64)]) -> Option<f64> {
        let mut f = 0.0;
        for &(x, n, w) in points {
            let r = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
            if r <= 0.0 {
                return None;
            }
            let r = 1.0 / r.sqrt();
            let blockers = shaft.1.iter().map(|&j| self.sh.rt_shaft[j].1.as_ref());
            f += w * visible(&shaft.0, blockers, x, n.map(|c| c * r), &self.sh.rules, self.sh.p.closed_form)?;
        }
        Some(f)
    }

    /// The integration points of `a`: the point, the normal and `S * EA`.
    fn points(&self, a: usize) -> Vec<([f64; 3], [f64; 3], f64)> {
        let (r, n) = (&self.sh.rules, &self.nodes[a]);
        let (us, vs, ss) = match n.kind {
            Kind::Tri => (&r.ut, &r.vt, &r.st),
            _ => (&r.uq, &r.vq, &r.sq),
        };
        let at = |u: f64, v: f64, r0: usize| [0, 1, 2].map(|c| value(n.kind, &n.poly, u, v, r0 + c));
        (0..us.len())
            .map(|i| {
                let (u, v) = (us[i], vs[i]);
                let w = match n.kind {
                    Kind::Tri => ss[i] * 2.0 * n.area,
                    _ => ss[i] * eofa_quad(u, v, &n.poly),
                };
                (at(u, v, 0), at(u, v, 3), w)
            })
            .collect()
    }

    /// The outer integral of an unclipped pair, the target prepared once
    /// for the closed form.
    fn integrate(&self, a: usize, b: usize) -> f64 {
        let nb = &self.nodes[b];
        let target = if self.sh.p.closed_form { Target::prepare(nb.kind, &nb.poly) } else { None };
        let mut f = 0.0;
        for (x, d, w) in self.points(a) {
            let df = match &target {
                Some(t) => {
                    let r = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                    if r > 0.0 {
                        let r = 1.0 / r.sqrt();
                        t.contour(x, d.map(|c| c * r))
                    } else {
                        0.0
                    }
                }
                None => self.ida(b, x, d),
            };
            f += w * df;
        }
        f
    }

    /// The children of `x`, subdivided (with their areas) on first use.
    fn split(&mut self, x: usize) -> [usize; 2] {
        if let Some(k) = self.nodes[x].kids {
            return k;
        }
        let (kind, poly) = (self.nodes[x].kind, self.nodes[x].poly);
        let (l, r) = subdivide(kind, &poly, &self.sh.rules);
        let li = self.nodes.len();
        for p in [l, r] {
            self.nodes.push(Node {
                kind,
                poly: p,
                area: area(kind, &p, &self.sh.rules),
                kids: None,
                links: Vec::new(),
            });
        }
        self.nodes[x].kids = Some([li, li + 1]);
        [li, li + 1]
    }

    /// The `subdivide:` tail of the `*ComputeViewFactors`.
    fn descend(&mut self, a: usize, b: usize, la: u32, lb: u32, fa: f64, fb: f64) {
        if fa > fb {
            let [l, r] = self.split(b);
            self.compute(a, l, la, lb + 1);
            self.compute(a, r, la, lb + 1);
        } else {
            let [l, r] = self.split(a);
            self.compute(l, b, la + 1, lb);
            self.compute(r, b, la + 1, lb);
        }
    }

    /// `(*ViewFactorCompute[GA->GeometryType])( GA,GB,LevelA,LevelB )`.
    fn compute(&mut self, a: usize, b: usize, la: u32, lb: u32) {
        match self.nodes[a].kind {
            Kind::Line => self.compute_line(a, b, la, lb),
            Kind::Tri => self.compute_tri(a, b, la, lb),
            Kind::Quad => self.compute_quad(a, b, la, lb),
        }
    }

    /// `Fa`, the factor from the point `ca` of `a` to `b`, and `Fb`, from
    /// the centre of `b` to `a` (in the plane for lines).
    fn centre_factors(&self, a: usize, b: usize, ca: (f64, f64), plane: bool) -> (f64, f64) {
        let (pa, kb) = (&self.nodes[a].poly, self.nodes[b].kind);
        let ka = self.nodes[a].kind;
        let pt = |k: Kind, p: &Poly, (u, v): (f64, f64), r0: usize| {
            let mut x = [value(k, p, u, v, r0), value(k, p, u, v, r0 + 1), value(k, p, u, v, r0 + 2)];
            if plane {
                x[2] = 0.0;
            }
            x
        };
        let fa = self.ida(b, pt(ka, pa, ca, 0), pt(ka, pa, ca, 3));
        let cb = match (kb, ka) {
            (Kind::Tri, _) => (1.0 / 3.0, 1.0 / 3.0),
            (_, Kind::Line) => (0.5, 0.0),
            _ => (0.5, 0.5),
        };
        let pb = &self.nodes[b].poly;
        let fb = self.ida(a, pt(kb, pb, cb, 0), pt(kb, pb, cb, 3));
        (fa, fb)
    }

    /// `n_rays` rays from random points of `a` (drawn by `source`) to the
    /// mirrored points of `b`: the number that get through. With `cand` the
    /// rays only meet these shadowing elements.
    fn cast_rays(&mut self, a: usize, b: usize, cand: Option<&[usize]>, source: impl Fn(&mut Pcg, &Poly) -> ([f64; 3], f64, f64)) -> f64 {
        let n_rays = self.sh.p.n_rays;
        let mut hit = n_rays as f64;
        let kb = self.nodes[b].kind;
        for _ in 0..n_rays {
            let (f, u, v) = source(&mut self.rng, &self.nodes[a].poly);
            let w = u;
            let mut u = 1.0 - v;
            let mut v = 1.0 - w;
            if kb == Kind::Tri {
                while u + v > 1.0 {
                    u = 1.0 - u;
                    v = 1.0 - v;
                }
            }
            let pb = &self.nodes[b].poly;
            let mut d = [0.0; 3];
            for (k, dk) in d.iter_mut().enumerate() {
                *dk = value(kb, pb, u, v, k) - f[k];
            }
            if self.nodes[a].kind == Kind::Line {
                d[2] = 0.0;
            }
            let blocked = match cand {
                Some(c) => c.iter().any(|&j| ray_hit(&self.sh.rt[j], f, d, self.sh.p.ray_eps)),
                None => self.sh.ray_blocked(f, d),
            };
            if blocked {
                hit -= 1.0;
            }
        }
        hit
    }

    /// Whether the pair is small enough to integrate (`small`), or small
    /// enough to integrate even when partly shadowed (`half`).
    fn small(&self, a: usize, b: usize, fa: f64, fb: f64, div: f64) -> bool {
        let p = &self.sh.p;
        let (aa, ab) = (self.nodes[a].area, self.nodes[b].area);
        (fa < p.factor_eps / div || ab < p.area_eps / div) && (fb < p.factor_eps / div || aa < p.area_eps / div)
    }

    /// `LinearComputeViewFactors` (GA != GB).
    fn compute_line(&mut self, a: usize, b: usize, la: u32, lb: u32) {
        if la & 1 == 1 {
            return self.descend(a, b, la, lb, 0.0, 1.0);
        }
        if lb & 1 == 1 && self.nodes[b].kind != Kind::Tri {
            return self.descend(a, b, la, lb, 1.0, 0.0);
        }
        let (fa, fb) = self.centre_factors(a, b, (0.5, 0.0), true);
        if fa < 1.0e-10 && fb < 1.0e-10 {
            return;
        }
        if self.small(a, b, fa, fb, 1.0) {
            let hit = self.cast_rays(a, b, None, |rng, p| {
                let u = rng.next();
                let v = rng.next();
                ([lin(u, &p[0]), lin(u, &p[1]), 0.0], u, v)
            });
            if hit == 0.0 {
                return;
            }
            let n_rays = self.sh.p.n_rays as f64;
            if hit == n_rays || self.small(a, b, fa, fb, 2.0) {
                let f = linear_view_factor(&self.nodes[a].poly, &self.nodes[b].poly);
                let f = hit * f / (1.0 * n_rays);
                let fa = f / self.nodes[a].area;
                self.nodes[a].links.push(fa);
                return;
            }
        }
        self.descend(a, b, la, lb, fa, fb)
    }

    /// `TriangleComputeViewFactors` (GA != GB).
    fn compute_tri(&mut self, a: usize, b: usize, la: u32, lb: u32) {
        let (fa, fb) = self.centre_factors(a, b, (1.0 / 3.0, 1.0 / 3.0), false);
        if fa < 1.0e-10 && fb < 1.0e-10 {
            return;
        }
        if self.small(a, b, fa, fb, 1.0) {
            // The shaft of the pair: the blockers it clips away and the
            // only elements its rays can meet.
            let shaft = self.shaft(a, b);
            if let (true, Some(s)) = (self.sh.p.clip, &shaft) {
                if !s.1.is_empty() && !self.small(a, b, fa, fb, 2.0) {
                    return self.descend(a, b, la, lb, fa, fb);
                }
                if let Some(f) = self.clipped(s, &self.points(a)) {
                    let f = f / self.sh.pi;
                    if f > 0.0 {
                        let fa = f / self.nodes[a].area;
                        self.nodes[a].links.push(fa);
                    }
                    return;
                }
            }
            let cand = if self.sh.cull { shaft.as_ref().map(|s| &s.1[..]) } else { None };
            let hit = self.cast_rays(a, b, cand, |rng, p| {
                let mut u = rng.next();
                let mut v = rng.next();
                while u + v > 1.0 {
                    u = 1.0 - u;
                    v = 1.0 - v;
                }
                ([tri(u, v, &p[0]), tri(u, v, &p[1]), tri(u, v, &p[2])], u, v)
            });
            if hit == 0.0 {
                return;
            }
            let n_rays = self.sh.p.n_rays as f64;
            if hit == n_rays || self.small(a, b, fa, fb, 2.0) {
                let hit = hit / n_rays;
                let f = self.integrate(a, b);
                let f = hit * f / self.sh.pi;
                let fa = f / self.nodes[a].area;
                self.nodes[a].links.push(fa);
                return;
            }
        }
        self.descend(a, b, la, lb, fa, fb)
    }

    /// `BiLinearComputeViewFactors` (GA != GB).
    fn compute_quad(&mut self, a: usize, b: usize, la: u32, lb: u32) {
        if la & 1 == 1 {
            return self.descend(a, b, la, lb, 0.0, 1.0);
        }
        if lb & 1 == 1 && self.nodes[b].kind != Kind::Tri {
            return self.descend(a, b, la, lb, 1.0, 0.0);
        }
        let (fa, fb) = self.centre_factors(a, b, (0.5, 0.5), false);
        if fa < 1.0e-10 && fb < 1.0e-10 {
            return;
        }
        if self.small(a, b, fa, fb, 1.0) {
            // The shaft of the pair: the blockers it clips away and the
            // only elements its rays can meet.
            let shaft = self.shaft(a, b);
            if let (true, Some(s)) = (self.sh.p.clip, &shaft) {
                if !s.1.is_empty() && !self.small(a, b, fa, fb, 2.0) {
                    return self.descend(a, b, la, lb, fa, fb);
                }
                if let Some(f) = self.clipped(s, &self.points(a)) {
                    let f = f / self.sh.pi;
                    if f > 0.0 {
                        let fa = f / self.nodes[a].area;
                        self.nodes[a].links.push(fa);
                    }
                    return;
                }
            }
            let cand = if self.sh.cull { shaft.as_ref().map(|s| &s.1[..]) } else { None };
            let hit = self.cast_rays(a, b, cand, |rng, p| {
                let u = rng.next();
                let v = rng.next();
                ([bilin(u, v, &p[0]), bilin(u, v, &p[1]), bilin(u, v, &p[2])], u, v)
            });
            if hit == 0.0 {
                return;
            }
            let n_rays = self.sh.p.n_rays as f64;
            if hit == n_rays || self.small(a, b, fa, fb, 2.0) {
                let f = self.integrate(a, b);
                let f = hit * f / (self.sh.pi * n_rays);
                let fa = f / self.nodes[a].area;
                self.nodes[a].links.push(fa);
                return;
            }
        }
        self.descend(a, b, la, lb, fa, fb)
    }

    /// `ComputeViewFactorValue`: the links of `x` (last added first), then
    /// those below it.
    fn sum(&self, x: usize) -> f64 {
        let n = &self.nodes[x];
        let mut s = 0.0;
        for l in n.links.iter().rev() {
            s += n.area * l;
        }
        if let Some([l, r]) = n.kids {
            s += self.sum(l);
            s += self.sum(r);
        }
        s
    }
}

/// `Combine2DRaytraceElements`: the line elements of `topo` with the
/// collinear neighbours at nodes shared by exactly two of them merged, as
/// the shadowing segments.
fn combine_2d(topo: &[[usize; 2]], coord: &[[f64; 3]]) -> Vec<[usize; 2]> {
    let n = topo.len();
    let flat: Vec<usize> = topo.iter().flat_map(|t| [t[0], t[1]]).collect();
    let maxind = flat.iter().copied().max().unwrap_or(0);
    let mut hits = vec![0usize; maxind + 1];
    for &i in &flat {
        hits[i] += 1;
    }
    let maxhits = hits.iter().copied().max().unwrap_or(0);
    let mut table = vec![0usize; (maxind + 1) * maxhits];
    hits.iter_mut().for_each(|h| *h = 0);
    for (i, t) in topo.iter().enumerate() {
        let (i1, i2) = (t[1], t[0]);
        table[maxhits * i1 + hits[i1]] = i;
        table[maxhits * i2 + hits[i2]] = i;
        hits[i1] += 1;
        hits[i2] += 1;
    }
    let mut rt = flat;
    let eps = 1e-16;
    for ind0 in 0..=maxind {
        if hits[ind0] != 2 {
            continue;
        }
        let other = |rt: &[usize], e: usize| if rt[2 * e + 1] == ind0 { rt[2 * e] } else { rt[2 * e + 1] };
        let e1 = table[maxhits * ind0];
        let ind1 = other(&rt, e1);
        let e2 = table[maxhits * ind0 + 1];
        let ind2 = other(&rt, e2);
        let (x0, y0) = (coord[ind0][0], coord[ind0][1]);
        let (x1, y1) = (coord[ind1][0], coord[ind1][1]);
        let (x2, y2) = (coord[ind2][0], coord[ind2][1]);
        let (dx1, dx2, dy1, dy2) = (x1 - x0, x2 - x0, y1 - y0, y2 - y0);
        let mut dp1 = dx1 * dx2 + dy1 * dy2;
        let ds1 = (dx1 * dx1 + dy1 * dy1).sqrt();
        let ds2 = (dx2 * dx2 + dy2 * dy2).sqrt();
        dp1 /= ds1 * ds2;
        // Only aligned elements are combined.
        if dp1 > eps - 1.0 {
            continue;
        }
        if rt[2 * e1] == ind0 {
            rt[2 * e1] = ind2;
        } else {
            rt[2 * e1 + 1] = ind2;
        }
        rt[2 * e2] = 0;
        rt[2 * e2 + 1] = 0;
        hits[ind0] = 0;
        if table[maxhits * ind2] == e2 {
            table[maxhits * ind2] = e1;
        } else {
            table[maxhits * ind2 + 1] = e1;
        }
    }
    (0..n)
        .filter(|&i| rt[2 * i + 1] != 0 || rt[2 * i] != 0)
        .map(|i| [rt[2 * i], rt[2 * i + 1]])
        .collect()
}

/// `InitStuff`: the shadowing elements (the `shadow` mesh when it has any,
/// else in 2D with `combine` the collinear runs of the surfaces,
/// `Combine2DRaytraceElements`, else the surfaces) and their box tree
/// (`InitVolumeBounds(2, N, RTElements)`).
fn shared(
    surfaces: &[CartSurface],
    coord: &[[f64; 3]],
    elements: &[(Kind, Poly)],
    rules: Rules,
    params: &RadiatorParams,
    combine: bool,
    shadow: &[(Kind, Poly)],
) -> Shared {
    let rt: Vec<(Kind, Poly)> = if !shadow.is_empty() {
        shadow.to_vec()
    } else if combine && elements[0].0 == Kind::Line {
        let topo: Vec<[usize; 2]> = surfaces.iter().map(|s| [s.nodes[0], s.nodes[1]]).collect();
        combine_2d(&topo, coord)
            .into_iter()
            .map(|t| (Kind::Line, poly_of(Kind::Line, &[coord[t[0]], coord[t[1]]], None)))
            .collect()
    } else {
        elements.to_vec()
    };
    let all: Vec<usize> = (0..rt.len()).collect();
    let mut volumes = vec![Volume {
        bbox: volume_bbox(&all, &rt),
        kids: None,
        elements: all,
    }];
    volume_divide(&mut volumes, 0, 2, &rt, 0);
    let rt_shaft = (0..rt.len())
        .map(|j| (volume_bbox(&[j], &rt), Target::prepare(rt[j].0, &rt[j].1)))
        .collect();
    let cull = params
        .shaft_cull
        .unwrap_or(params.n_rays as f64 * (rt.len() as f64).sqrt() >= 70.0);
    Shared {
        rules,
        p: *params,
        pi: 2.0 * 0.0f64.acos(),
        rt,
        volumes,
        cull,
        rt_shaft,
    }
}

/// `LinearComputeRadiatorFactors` and `ComputeViewFactorValue` in one: the
/// sum over the leaves below the line `p` (of length `a`, at `level`) of
/// `Area * ViewFactor` for the point radiator `src`, in the plane.
fn line_radiator(sh: &Shared, rng: &mut Pcg, p: &Poly, a: f64, level: u32, src: [f64; 3]) -> f64 {
    let pr = &sh.p;
    if level & 1 == 0 {
        // Fa = Fb: no normal for a point source.
        let fa = ida_line(p, src, [0.0; 3], &sh.rules);
        if fa < 1.0e-10 {
            return 0.0;
        }
        if fa < pr.factor_eps || a < pr.area_eps {
            let n_rays = pr.n_rays as f64;
            let mut hit = n_rays;
            for _ in 0..pr.n_rays {
                let u = rng.next();
                let f = [lin(u, &p[0]), lin(u, &p[1]), 0.0];
                let g = [src[0] - f[0], src[1] - f[1], 0.0];
                if sh.ray_blocked(f, g) {
                    hit -= 1.0;
                }
            }
            if hit == 0.0 {
                return 0.0;
            }
            if hit == n_rays || fa < pr.factor_eps / 2.0 || a < pr.area_eps / 2.0 {
                let f = hit * fa / (1.0 * n_rays);
                let vf = f / a / sh.pi;
                return a * vf;
            }
        }
    }
    let (l, r) = subdivide(Kind::Line, p, &sh.rules);
    let (al, ar) = (area(Kind::Line, &l, &sh.rules), area(Kind::Line, &r, &sh.rules));
    let s = line_radiator(sh, rng, &l, al, level + 1, src);
    s + line_radiator(sh, rng, &r, ar, level + 1, src)
}

/// `radiatorfactors3d` for the lines (202) of a Cartesian 2D mesh: the raw
/// radiator factors, row-major `radiators.len() * surfaces.len()`, of point
/// radiators (their `z` unused, as in the C), before the normalisation to
/// one that `ViewFactors` applies to a closed set. The rays are drawn from
/// the one stream of `vrand_init`, element after element, radiator after
/// radiator; blocking is tested as for the view factors (`combine` as in
/// [`view_factors_3d`]).
pub fn radiator_factors_2d(
    surfaces: &[CartSurface],
    coord: &[[f64; 3]],
    radiators: &[[f64; 3]],
    params: &RadiatorParams,
    combine: bool,
) -> Result<Vec<f64>, Error> {
    let n = surfaces.len();
    let rules = Rules::new(params)?;
    let mut elements = Vec::with_capacity(n);
    for s in surfaces {
        if s.nodes.len() != 2 {
            return Err(Error::Invalid(format!(
                "2D radiator factors of an element of {} nodes",
                s.nodes.len()
            )));
        }
        let x = [coord[s.nodes[0]], coord[s.nodes[1]]];
        elements.push((Kind::Line, poly_of(Kind::Line, &x, Some(s.normal))));
    }
    let mut out = vec![0.0; radiators.len() * n];
    if n == 0 {
        return Ok(out);
    }
    let sh = shared(surfaces, coord, &elements, rules, params, combine, &[]);
    let areas: Vec<f64> = elements.iter().map(|e| area(Kind::Line, &e.1, &sh.rules)).collect();
    let mut rng = Pcg::init();
    for (i, src) in radiators.iter().enumerate() {
        for (j, e) in elements.iter().enumerate() {
            if areas[j] < 1.0e-10 {
                continue;
            }
            out[i * n + j] = line_radiator(&sh, &mut rng, &e.1, areas[j], 0, *src);
        }
    }
    Ok(out)
}

/// `viewfactors3d` on one process: the `n * n` row-major view factors of
/// the `surfaces` (corner nodes in `coord`), `F[i][j]` the share of what
/// `i` emits that reaches `j`. `combine` is `Viewfactor Combine Elements`
/// of a 2D mesh: the shadowing lines are the collinear runs of the surfaces.
/// The parameters are those of [`RadiatorParams::from_keywords`], with the
/// crossing of the area and factor tolerances that the Fortran call makes.
pub fn view_factors_3d(
    surfaces: &[CartSurface],
    coord: &[[f64; 3]],
    params: &RadiatorParams,
    combine: bool,
) -> Result<Vec<f64>, Error> {
    view_factors_3d_shadowed(surfaces, coord, params, combine, &[])
}

/// [`view_factors_3d`] with the separate `shadow` mesh of a 3D geometry
/// ([`crate::shadow_mesh`]) as the shadowing elements, each its three or four
/// corners; an empty one leaves the surfaces to shadow each other.
pub fn view_factors_3d_shadowed(
    surfaces: &[CartSurface],
    coord: &[[f64; 3]],
    params: &RadiatorParams,
    combine: bool,
    shadow: &[Vec<[f64; 3]>],
) -> Result<Vec<f64>, Error> {
    let n = surfaces.len();
    let rules = Rules::new(params)?;
    let mut elements = Vec::with_capacity(n);
    for s in surfaces {
        let kind = Kind::of(s.nodes.len())?;
        let x: Vec<[f64; 3]> = s.nodes.iter().map(|&k| coord[k]).collect();
        elements.push((kind, poly_of(kind, &x, Some(s.normal))));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut blockers = Vec::with_capacity(shadow.len());
    for x in shadow {
        let kind = Kind::of(x.len())?;
        blockers.push((kind, poly_of(kind, x, None)));
    }
    let sh = shared(surfaces, coord, &elements, rules, params, combine, &blockers);
    let roots: Vec<Node> = elements
        .iter()
        .map(|&(kind, poly)| Node {
            kind,
            poly,
            area: area(kind, &poly, &sh.rules),
            kids: None,
            links: Vec::new(),
        })
        .collect();

    // IntegrateFromGeometry: the upper triangle, each pair once, the row
    // element driving the integration.
    let row = |i: usize, buf: &mut Vec<Node>| -> Vec<f64> {
        let mut out = vec![0.0; n];
        if roots[i].area < 1.0e-10 {
            return out;
        }
        for j in i + 1..n {
            if roots[j].area < 1.0e-10 {
                continue;
            }
            buf.clear();
            buf.push(roots[i].clone());
            buf.push(roots[j].clone());
            let mut pair = Pair {
                sh: &sh,
                nodes: std::mem::take(buf),
                rng: Pcg::for_pair(i, j, n),
            };
            pair.compute(0, 1, 0, 0);
            out[j] = pair.sum(0);
            *buf = pair.nodes;
        }
        out
    };

    // The pair loop is pristine's `#pragma omp parallel for`: as many
    // threads as OMP_NUM_THREADS asks for, else one per core.
    let omp = std::env::var("OMP_NUM_THREADS").ok().and_then(|v| v.split(',').next()?.trim().parse::<usize>().ok());
    let cores = omp.unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |t| t.get()));
    let threads = cores.min(n.div_ceil(8)).max(1);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let rows: Vec<(usize, Vec<f64>)> = std::thread::scope(|s| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let mut mine = Vec::new();
                    let mut buf = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        mine.push((i, row(i, &mut buf)));
                    }
                    mine
                })
            })
            .collect();
        workers.into_iter().flat_map(|w| w.join().expect("a view factor worker panicked")).collect()
    });

    let mut factors = vec![0.0; n * n];
    for (i, fact) in rows {
        for j in i + 1..n {
            if roots[i].area < 1.0e-10 || roots[j].area < 1.0e-10 {
                continue;
            }
            factors[i * n + j] = fact[j] / roots[i].area;
            factors[j * n + i] = fact[j] / roots[j].area;
        }
    }
    Ok(factors)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two parallel unit squares at unit distance: 0.1998 (Hottel).
    #[test]
    fn parallel_squares() {
        let coord = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let s = vec![
            CartSurface {
                nodes: vec![0, 1, 2, 3],
                normal: [0.0, 0.0, 1.0],
            },
            CartSurface {
                nodes: vec![4, 5, 6, 7],
                normal: [0.0, 0.0, -1.0],
            },
        ];
        let p = RadiatorParams::from_keywords(Some(0.01), Some(0.001), None, None, None, None);
        let f = view_factors_3d(&s, &coord, &p, false).unwrap();
        assert!((f[1] - 0.19982).abs() < 2e-3, "{}", f[1]);
        assert_eq!(f[0], 0.0);
        assert!((f[1] - f[2]).abs() < 1e-14);
    }

    /// A unit box of `2 x 2` quads a side around a turned cube of half
    /// width 0.15, all facing the cavity: the surfaces and their coordinates.
    fn cube_in_box() -> (Vec<CartSurface>, Vec<[f64; 3]>) {
        let (mut s, mut x) = (Vec::new(), Vec::new());
        for (h, m, sign) in [(0.5, 2, -1.0), (0.15, 1, 1.0)] {
            let (c, d) = if m == 1 { (0.8, 0.6) } else { (1.0, 0.0) };
            let turn = |p: [f64; 3]| [c * p[0] - d * p[1], d * p[0] + c * p[1], p[2]];
            for axis in 0..3 {
                for side in [-1.0, 1.0] {
                    for k in 0..m * m {
                        let at = |i: usize, j: usize| {
                            let mut p = [0.0; 3];
                            p[axis] = side * h;
                            p[(axis + 1) % 3] = h * (2.0 * i as f64 / m as f64 - 1.0);
                            p[(axis + 2) % 3] = h * (2.0 * j as f64 / m as f64 - 1.0);
                            turn(p)
                        };
                        let (i, j) = (k % m, k / m);
                        let n0 = x.len();
                        x.extend([at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)]);
                        let mut n = [0.0; 3];
                        n[axis] = sign * side;
                        s.push(CartSurface { nodes: (n0..n0 + 4).collect(), normal: turn(n) });
                    }
                }
            }
        }
        (s, x)
    }

    /// `Viewfactor Shaft Cull` does not change a bit of the factors, and the
    /// four combinations of inner integral and shadowing agree without
    /// being equal. The rows of the closed cavity sum to one, best in closed
    /// form with clipping, worst with the quadrature and eight rays.
    #[test]
    fn methods_agree() {
        let (s, x) = cube_in_box();
        let base = RadiatorParams::from_keywords(Some(0.05), Some(0.02), Some(8), None, None, None);
        let run = |p: RadiatorParams| view_factors_3d(&s, &x, &p, false).unwrap();
        let rays = run(RadiatorParams { shaft_cull: Some(false), ..base });
        assert_eq!(rays, run(RadiatorParams { shaft_cull: Some(true), ..base }));
        let mut all = vec![rays];
        for (closed_form, clip) in [(true, false), (true, true), (false, true)] {
            all.push(run(RadiatorParams { closed_form, clip, ..base }));
        }
        let n = s.len();
        for (a, f) in all.iter().enumerate() {
            for (i, row) in f.chunks(n).enumerate() {
                let sum: f64 = row.iter().sum();
                assert!((sum - 1.0).abs() < [0.07, 0.04, 0.01, 0.04][a], "method {a} row {i}: {sum}");
            }
            for g in &all[..a] {
                assert_ne!(f, g);
                for (p, q) in f.iter().zip(g) {
                    assert!((p - q).abs() < 0.03, "method {a}: {p} {q}");
                }
            }
        }
    }

    /// The combined shadowing segments of a square split in eight lines.
    #[test]
    fn combine_collinear() {
        let coord = vec![
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.5, 0.0],
            [1.0, 1.0, 0.0],
            [0.5, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.5, 0.0],
        ];
        let topo: Vec<[usize; 2]> = (0..8).map(|i| [i, (i + 1) % 8]).collect();
        let rt = combine_2d(&topo, &coord);
        assert_eq!(rt.len(), 4);
    }

    /// A point radiator at the centre of a square of eight lines facing in:
    /// each half side takes an eighth of the circle, and the halves of a
    /// side the same share.
    #[test]
    fn radiator_2d_centre_of_square() {
        let coord = vec![
            [0.0, 0.0, 0.0],
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.5, 0.0],
            [1.0, 1.0, 0.0],
            [0.5, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.5, 0.0],
        ];
        let surfaces: Vec<CartSurface> = (0..8)
            .map(|i| {
                let (a, b) = (coord[i], coord[(i + 1) % 8]);
                let (dx, dy): (f64, f64) = (b[0] - a[0], b[1] - a[1]);
                let l = (dx * dx + dy * dy).sqrt();
                CartSurface {
                    nodes: vec![i, (i + 1) % 8],
                    normal: [-dy / l, dx / l, 0.0],
                }
            })
            .collect();
        let params = RadiatorParams::from_keywords(None, None, None, None, None, None);
        let f = radiator_factors_2d(&surfaces, &coord, &[[0.5, 0.5, 0.0]], &params, true).unwrap();
        assert_eq!(f.len(), 8);
        for (j, x) in f.iter().enumerate() {
            assert!((x - 0.125).abs() < 1.0e-3, "{j}: {x}");
        }
        assert!((f[0] - f[1]).abs() < 1.0e-12);
    }
}
