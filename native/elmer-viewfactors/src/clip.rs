//! Visibility of a pair of patches without sampling: ports of
//! `fem/src/view3d/ContourInteg.c` (the closed form inner integral,
//! `Viewfactor Closed Form Integration`), `ClipShadow.c` (`Viewfactor
//! Shadowing = clipping`) and `ShaftCull.c` (the elements that can block a
//! pair at all).
//!
//! * [`Target::prepare`] (`ContourPrepare`) takes the corners and the normal
//!   of a planar triangle or quad, and refuses what the closed form does not
//!   integrate: warped quads and elements whose normal is not the geometric
//!   one. The elements of a separate shadow mesh carry no normals, so they
//!   are refused too, as in the C: a pair they may block is then resolved by
//!   the rays even when clipping is asked for.
//! * [`contour`] (`ContourPoly`) is Lambert's contour formula for a convex
//!   polygon of the target's plane seen from a one-sided point.
//! * [`Shaft`] holds the box and the supporting planes of the convex hull of
//!   the pair.
//! * [`visible`] (`ClipVisible`) removes the shadow wedges of the candidate
//!   blockers from the target and integrates the convex pieces that are
//!   left, in closed form or by the triangle rule.

use crate::radiator::Rules;
use crate::view3d::{cmax, cmin, value, BBox, Kind, Poly};

type V3 = [f64; 3];

/// `CL_MAXV`, the vertices of one clipped fragment, and `CL_MAXPIECE`, the
/// fragments of one target.
const CL_MAXV: usize = 24;
const CL_MAXPIECE: usize = 64;
/// `CI_MAXV`: a fragment and the vertices its half space clip can add.
const CI_MAXV: usize = CL_MAXV + 8;
const CI_PLANAR_TOL: f64 = 1.0e-6;
const CI_NORMAL_TOL: f64 = 1.0e-6;
const CI_EPS: f64 = 1.0e-30;
const CL_EPS: f64 = 1.0e-30;
const CL_AREPS: f64 = 1.0e-14;
/// `SH_MAXPLANE` and `SC_EPS`.
const SH_MAXPLANE: usize = 24;
const SC_EPS: f64 = 1.0e-12;
/// `SC_MAXCAND`: more candidate blockers than this and the pair has no
/// shaft.
pub(crate) const SC_MAXCAND: usize = 256;

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `ContourTarget_t`: the corners of a planar patch and its unit normal.
#[derive(Copy, Clone, Debug)]
pub(crate) struct Target {
    nv: usize,
    v: [V3; 4],
    n: V3,
}

impl Target {
    /// `ContourPrepare`: `None` where the quadrature (or the rays) must be
    /// used instead.
    pub(crate) fn prepare(kind: Kind, p: &Poly) -> Option<Self> {
        let (params, centre): (&[(f64, f64)], (f64, f64)) = match kind {
            Kind::Line => return None,
            Kind::Tri => (&[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)], (1.0 / 3.0, 1.0 / 3.0)),
            Kind::Quad => (&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], (0.5, 0.5)),
        };
        let nv = params.len();
        let mut v = [[0.0; 3]; 4];
        for (x, &(s, t)) in v.iter_mut().zip(params) {
            *x = [0, 1, 2].map(|c| value(kind, p, s, t, c));
        }
        let mut nt = [3, 4, 5].map(|c| value(kind, p, centre.0, centre.1, c));
        let mut d = dot(nt, nt);
        if d <= 0.0 {
            return None;
        }
        d = 1.0 / d.sqrt();
        nt = nt.map(|c| c * d);

        // The Newell normal, of twice the polygon's area in length.
        let mut g = [0.0; 3];
        for i in 0..nv {
            let c = cross(v[i], v[(i + 1) % nv]);
            for k in 0..3 {
                g[k] += c[k];
            }
        }
        let a2 = dot(g, g).sqrt();
        if a2 < CI_EPS {
            return None;
        }
        g = g.map(|c| c / a2);
        let size = a2.sqrt();
        for x in &v[3..nv] {
            if dot(sub(*x, v[0]), g).abs() > CI_PLANAR_TOL * size {
                return None;
            }
        }
        let d = dot(g, nt);
        if d.abs() < 1.0 - CI_NORMAL_TOL {
            return None;
        }
        if d < 0.0 {
            g = g.map(|c| -c);
        }
        Some(Self { nv, v, n: g })
    }

    fn corners(&self) -> &[V3] {
        &self.v[..self.nv]
    }

    /// `ContourEvaluate`: the whole patch, unoccluded.
    pub(crate) fn contour(&self, f: V3, nf: V3) -> f64 {
        contour(self.corners(), self.n, f, nf).expect("a patch of at most four corners")
    }
}

/// `ClipToFrontHalf`: the part of the convex polygon `v` in front of the
/// plane through `f` of normal `n`; `None` when it does not fit.
fn front_half(v: &[V3], f: V3, n: V3) -> Option<Vec<V3>> {
    let dist = |x: &V3| (x[0] - f[0]) * n[0] + (x[1] - f[1]) * n[1] + (x[2] - f[2]) * n[2];
    let mut out: Vec<V3> = Vec::with_capacity(v.len() + 1);
    let mut j = v.len() - 1;
    let mut dc = dist(&v[j]);
    for i in 0..v.len() {
        let dn = dist(&v[i]);
        if (dn >= 0.0) != (dc >= 0.0) {
            if out.len() >= CI_MAXV {
                return None;
            }
            let t = dc / (dc - dn);
            out.push([0, 1, 2].map(|k| v[j][k] + t * (v[i][k] - v[j][k])));
        }
        if dn >= 0.0 {
            if out.len() >= CI_MAXV {
                return None;
            }
            out.push(v[i]);
        }
        dc = dn;
        j = i;
    }
    Some(out)
}

/// `ContourPoly`: `integral cosA cosB / R^2 dA` over the convex polygon `v`
/// of a plane of normal `n`, from the point `f` of unit normal `nf`; `None`
/// when the polygon has too many vertices.
fn contour(v: &[V3], n: V3, f: V3, nf: V3) -> Option<f64> {
    if v.len() < 3 {
        return Some(0.0);
    }
    if (f[0] - v[0][0]) * n[0] + (f[1] - v[0][1]) * n[1] + (f[2] - v[0][2]) * n[2] <= 0.0 {
        return Some(0.0);
    }
    let behind = v
        .iter()
        .any(|x| (x[0] - f[0]) * nf[0] + (x[1] - f[1]) * nf[1] + (x[2] - f[2]) * nf[2] < 0.0);
    let clipped;
    let p: &[V3] = if behind {
        clipped = front_half(v, f, nf)?;
        if clipped.len() < 3 {
            return Some(0.0);
        }
        &clipped
    } else {
        v
    };
    let mut sum = 0.0;
    for i in 0..p.len() {
        let a = sub(p[i], f);
        let b = sub(p[(i + 1) % p.len()], f);
        let r = cross(a, b);
        let s = dot(r, r).sqrt();
        if s < CI_EPS {
            continue;
        }
        let beta = s.atan2(dot(a, b));
        sum += beta * dot(nf, r) / s;
    }
    Some(0.5 * sum.abs())
}

/// `Shaft_t`: what every ray between two patches stays inside of.
pub(crate) struct Shaft {
    bbox: BBox,
    planes: Vec<(V3, f64)>,
    tol: f64,
    a: Target,
    b: Target,
}

impl Shaft {
    /// `ShaftInit`.
    pub(crate) fn new(a: &Target, b: &Target) -> Self {
        let mut lo = [1.0e20; 3];
        let mut hi = [-1.0e20; 3];
        for x in a.corners().iter().chain(b.corners()) {
            for k in 0..3 {
                lo[k] = cmin(x[k], lo[k]);
                hi[k] = cmax(x[k], hi[k]);
            }
        }
        let tol = cmax(hi[0] - lo[0], cmax(hi[1] - lo[1], hi[2] - lo[2]));
        let mut s = Self {
            bbox: BBox {
                xmin: lo[0],
                ymin: lo[1],
                zmin: lo[2],
                xmax: hi[0],
                ymax: hi[1],
                zmax: hi[2],
            },
            planes: Vec::with_capacity(SH_MAXPLANE),
            tol: 1.0e-8 * tol + SC_EPS,
            a: *a,
            b: *b,
        };
        s.try_plane(a.v[0], a.v[1], a.v[2]);
        s.try_plane(b.v[0], b.v[1], b.v[2]);
        for (p, q) in [(a, b), (b, a)] {
            for i in 0..p.nv {
                for &c in q.corners() {
                    s.try_plane(p.v[i], p.v[(i + 1) % p.nv], c);
                }
            }
        }
        s
    }

    /// The corners on each side of a plane: `(above, below)`.
    fn sides(&self, dist: impl Fn(&V3) -> f64) -> (bool, bool) {
        let (mut pos, mut neg) = (false, false);
        for x in self.a.corners().iter().chain(self.b.corners()) {
            let t = dist(x);
            pos |= t > self.tol;
            neg |= t < -self.tol;
        }
        (pos, neg)
    }

    /// `TryHullPlane`: keeps the plane of `p`, `q` and `r` when both patches
    /// lie on one side of it.
    fn try_plane(&mut self, p: V3, q: V3, r: V3) {
        if self.planes.len() >= SH_MAXPLANE {
            return;
        }
        let mut n = cross(sub(q, p), sub(r, p));
        let l = dot(n, n).sqrt();
        if l < SC_EPS {
            return;
        }
        n = n.map(|c| c / l);
        let mut d = dot(n, p);
        let (pos, neg) = self.sides(|x| dot(n, *x) - d);
        if pos == neg {
            return;
        }
        if neg {
            n = n.map(|c| -c);
            d = -d;
        }
        self.planes.push((n, d - self.tol));
    }

    /// `BoxInShaft`: whether the box may hold a blocker.
    pub(crate) fn meets(&self, b: &BBox) -> bool {
        let s = &self.bbox;
        let disjoint = b.xmax < s.xmin
            || b.xmin > s.xmax
            || b.ymax < s.ymin
            || b.ymin > s.ymax
            || b.zmax < s.zmin
            || b.zmin > s.zmax;
        !disjoint
            && !self.planes.iter().any(|(n, d)| {
                let x = if n[0] > 0.0 { b.xmax } else { b.xmin };
                let y = if n[1] > 0.0 { b.ymax } else { b.ymin };
                let z = if n[2] > 0.0 { b.zmax } else { b.zmin };
                n[0] * x + n[1] * y + n[2] * z < *d
            })
    }

    /// `CannotBlock`: both patches lie on one side of the element's plane.
    /// An element without a prepared plane is kept.
    pub(crate) fn cannot_block(&self, e: Option<&Target>) -> bool {
        let Some(t) = e else { return false };
        let (pos, neg) = self.sides(|x| dot(t.n, sub(*x, t.v[0])));
        !(pos && neg)
    }
}

/// `ClipPoly_t`.
#[derive(Copy, Clone)]
struct Piece {
    n: usize,
    v: [V3; CL_MAXV],
}

impl Piece {
    const EMPTY: Self = Self {
        n: 0,
        v: [[0.0; 3]; CL_MAXV],
    };

    fn push(&mut self, x: V3) -> Option<()> {
        *self.v.get_mut(self.n)? = x;
        self.n += 1;
        Some(())
    }

    fn corners(&self) -> &[V3] {
        &self.v[..self.n]
    }

    /// `ClipHalf`: the part on the side `side * (n.p - d) >= 0`; `None`
    /// when it does not fit.
    fn clip(&self, nrm: V3, d: f64, side: f64) -> Option<Self> {
        let mut out = Self::EMPTY;
        if self.n < 3 {
            return Some(out);
        }
        let v = self.corners();
        let dist = |x: &V3| side * (dot(nrm, *x) - d);
        let mut j = v.len() - 1;
        let mut dc = dist(&v[j]);
        for i in 0..v.len() {
            let dn = dist(&v[i]);
            if (dn >= 0.0) != (dc >= 0.0) {
                let t = dc / (dc - dn);
                out.push([0, 1, 2].map(|k| v[j][k] + t * (v[i][k] - v[j][k])))?;
            }
            if dn >= 0.0 {
                out.push(v[i])?;
            }
            dc = dn;
            j = i;
        }
        Some(out)
    }

    /// `PolyArea`.
    fn area(&self) -> f64 {
        if self.n < 3 {
            return 0.0;
        }
        let v = self.corners();
        let mut g = [0.0; 3];
        for i in 0..v.len() {
            let c = cross(v[i], v[(i + 1) % v.len()]);
            for k in 0..3 {
                g[k] += c[k];
            }
        }
        0.5 * dot(g, g).sqrt()
    }
}

/// `ShadowWedge`: the half spaces `n.p >= d` whose intersection is the
/// shadow of `occ` seen from `x`; `None` when it casts none.
fn shadow_wedge(occ: &Target, x: V3) -> Option<Vec<(V3, f64)>> {
    let v = occ.corners();
    let fx = occ.n[0] * (x[0] - v[0][0]) + occ.n[1] * (x[1] - v[0][1]) + occ.n[2] * (x[2] - v[0][2]);
    if fx.abs() < CL_EPS {
        return None;
    }
    let s = if fx > 0.0 { -1.0 } else { 1.0 };
    let mut w = Vec::with_capacity(5);
    w.push((occ.n.map(|c| s * c), s * dot(occ.n, v[0])));
    let mut c = [0.0; 3];
    for p in v {
        for k in 0..3 {
            c[k] += p[k] / v.len() as f64;
        }
    }
    for i in 0..v.len() {
        let mut n = cross(sub(v[i], x), sub(v[(i + 1) % v.len()], x));
        let l = dot(n, n).sqrt();
        if l < CL_EPS {
            return None;
        }
        n = n.map(|a| a / l);
        let s = dot(n, sub(c, x));
        if s.abs() < CL_EPS {
            return None;
        }
        if s < 0.0 {
            n = n.map(|a| -a);
        }
        w.push((n, dot(n, x)));
    }
    Some(w)
}

/// `ConvexDifference`: appends `p` minus the wedge to `out` as disjoint
/// convex pieces; `None` when they do not fit.
fn convex_difference(p: &Piece, wedge: &[(V3, f64)], out: &mut Vec<Piece>) -> Option<()> {
    let mut emit = |q: Piece| {
        (out.len() < CL_MAXPIECE).then(|| out.push(q))
    };
    let mut rest = *p;
    for &(n, dw) in wedge {
        let (mut dmin, mut dmax, mut scale) = (1.0e30f64, -1.0e30f64, 0.0f64);
        for x in rest.corners() {
            let d = dot(n, *x);
            if d.abs() > scale {
                scale = d.abs();
            }
            let d = d - dw;
            if d < dmin {
                dmin = d;
            }
            if d > dmax {
                dmax = d;
            }
        }
        let tol = 1.0e-12 * (scale + dw.abs()) + CL_EPS;
        // The plane contains the polygon, or the polygon lies on the
        // shadowed side: nothing to emit.
        if dmax - dmin <= tol || dmin >= -tol {
            continue;
        }
        // Wholly outside the shadow.
        if dmax <= tol {
            return emit(rest);
        }
        let drop = rest.clip(n, dw, -1.0)?;
        if drop.n >= 3 && drop.area() > CL_AREPS {
            emit(drop)?;
        }
        rest = rest.clip(n, dw, 1.0)?;
        if rest.n < 3 {
            break;
        }
    }
    Some(())
}

/// `PolyIntegNumeric`: the integral of [`contour`] over one fragment by the
/// triangle rule on its fan.
fn numeric(v: &[V3], n: V3, f: V3, nf: V3, r: &Rules) -> f64 {
    if v.len() < 3 {
        return 0.0;
    }
    if (f[0] - v[0][0]) * n[0] + (f[1] - v[0][1]) * n[1] + (f[2] - v[0][2]) * n[2] <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 1..v.len() - 1 {
        let (e1, e2) = (sub(v[i], v[0]), sub(v[i + 1], v[0]));
        let c = cross(e1, e2);
        let a2 = dot(c, c).sqrt();
        if a2 <= 0.0 {
            continue;
        }
        for j in 0..r.ut.len() {
            let (u, w) = (r.ut[j], r.vt[j]);
            let d = [0, 1, 2].map(|k| v[0][k] + u * e1[k] + w * e2[k] - f[k]);
            let r2 = dot(d, d);
            if r2 <= 0.0 {
                continue;
            }
            let rr = r2.sqrt();
            let cos_a = dot(d, nf) / rr;
            if cos_a < 1.0e-8 {
                continue;
            }
            let cos_b = -dot(d, n) / rr;
            if cos_b < 1.0e-8 {
                continue;
            }
            sum += a2 * cos_a * cos_b * r.st[j] / r2;
        }
    }
    sum
}

/// `ClipVisible`: the integral from the point `x` of unit normal `nf` over
/// the part of `target` that the blockers `cand` leave visible; `None` when
/// the caller must cast rays.
pub(crate) fn visible<'a>(
    target: &Target,
    cand: impl Iterator<Item = Option<&'a Target>>,
    x: V3,
    nf: V3,
    rules: &Rules,
    closed_form: bool,
) -> Option<f64> {
    let mut first = Piece::EMPTY;
    for &c in target.corners() {
        first.push(c)?;
    }
    let mut pieces = vec![first];
    for occ in cand {
        let occ = occ?;
        // An occluder in the plane of the target cannot shadow it.
        let (mut dmin, mut dmax, mut scale) = (1.0e30f64, -1.0e30f64, 0.0f64);
        for v in occ.corners() {
            let mut d = 0.0;
            for k in 0..3 {
                d += target.n[k] * (v[k] - target.v[0][k]);
            }
            let s = v[0].abs() + v[1].abs() + v[2].abs();
            if s > scale {
                scale = s;
            }
            if d < dmin {
                dmin = d;
            }
            if d > dmax {
                dmax = d;
            }
        }
        let tol = 1.0e-10 * scale + CL_EPS;
        if dmax - dmin <= tol && dmin.abs() <= tol {
            continue;
        }
        let Some(wedge) = shadow_wedge(occ, x) else { continue };
        let mut left = Vec::with_capacity(pieces.len() + 4);
        for p in &pieces {
            convex_difference(p, &wedge, &mut left)?;
        }
        pieces = left;
        if pieces.is_empty() {
            return Some(0.0);
        }
    }
    let mut sum = 0.0;
    for p in &pieces {
        sum += if closed_form {
            contour(p.corners(), target.n, x, nf)?
        } else {
            numeric(p.corners(), target.n, x, nf, rules)
        };
    }
    Some(sum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::radiator::RadiatorParams;
    use crate::view3d::poly_of;

    fn quad(x: [V3; 4], n: V3) -> Target {
        Target::prepare(Kind::Quad, &poly_of(Kind::Quad, &x, Some(n))).expect("a planar quad")
    }

    /// The unit square at height `z` above (or below) `z = 0`, facing down.
    fn square(z: f64, h: f64) -> Target {
        quad([[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]], [0.0, 0.0, -1.0])
    }

    /// `pi` times the factor from a point to a square of half width `h`
    /// centred above it at height `z` (Howell's configuration B-4, four
    /// times the corner rectangle).
    fn above(z: f64, h: f64) -> f64 {
        let a = h / z;
        let s = (1.0 + a * a).sqrt();
        4.0 * (a / s * (a / s).atan())
    }

    /// The contour formula gives the configuration factor of a square
    /// above the point, and half of it when the point's plane cuts it.
    #[test]
    fn contour_of_a_square() {
        let t = square(1.0, 0.5);
        let up = [0.0, 0.0, 1.0];
        let f = t.contour([0.0; 3], up);
        assert!((f - above(1.0, 0.5)).abs() < 1.0e-14, "{f}");
        // Behind the one-sided target, or facing away from it.
        assert_eq!(t.contour([0.0, 0.0, 2.0], [0.0, 0.0, -1.0]), 0.0);
        assert_eq!(t.contour([0.0; 3], [0.0, 0.0, -1.0]), 0.0);
        // A horizontal normal sees the half in front of it.
        let half = quad([[0.0, -0.5, 1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [0.0, 0.5, 1.0]], [0.0, 0.0, -1.0]);
        let side = [1.0, 0.0, 0.0];
        assert!((t.contour([0.0; 3], side) - half.contour([0.0; 3], side)).abs() < 1.0e-14);
    }

    /// A square blocker halfway hides the middle of the target: what is
    /// left is the whole minus the projected blocker, in closed form and,
    /// to the accuracy of the rule, by quadrature.
    #[test]
    fn clipped_square() {
        let t = square(1.0, 0.5);
        let up = [0.0, 0.0, 1.0];
        let block = square(0.5, 0.125);
        let want = above(1.0, 0.5) - above(1.0, 0.25);
        let rules = Rules::new(&RadiatorParams::from_keywords(None, None, None, None, None, Some(3))).unwrap();
        let f = visible(&t, [Some(&block)].into_iter(), [0.0; 3], up, &rules, true).unwrap();
        assert!((f - want).abs() < 1.0e-14, "{f} {want}");
        let g = visible(&t, [Some(&block)].into_iter(), [0.0; 3], up, &rules, false).unwrap();
        assert!((g - want).abs() < 1.0e-2 && g != f, "{g} {want}");
        // Fully shadowed; a coplanar occluder; one without a normal.
        let wide = square(0.5, 0.3);
        assert_eq!(visible(&t, [Some(&wide)].into_iter(), [0.0; 3], up, &rules, true), Some(0.0));
        let same = square(1.0, 0.1);
        assert_eq!(visible(&t, [Some(&same)].into_iter(), [0.0; 3], up, &rules, true), Some(t.contour([0.0; 3], up)));
        assert_eq!(visible(&t, [None].into_iter(), [0.0; 3], up, &rules, true), None);
    }

    /// The shaft of two facing squares keeps a blocker between them and
    /// drops one beside them, and an element beside is no blocker.
    #[test]
    fn shaft_of_facing_squares() {
        let a = quad([[-0.5, -0.5, 0.0], [0.5, -0.5, 0.0], [0.5, 0.5, 0.0], [-0.5, 0.5, 0.0]], [0.0, 0.0, 1.0]);
        let b = square(1.0, 0.5);
        let s = Shaft::new(&a, &b);
        let cube = |x: f64| BBox { xmin: x, ymin: -0.1, zmin: 0.4, xmax: x + 0.1, ymax: 0.1, zmax: 0.6 };
        assert!(s.meets(&cube(0.0)));
        assert!(!s.meets(&cube(0.7)));
        assert!(!s.cannot_block(Some(&square(0.5, 0.1))));
        // The patch's own element, and a wall of the shaft.
        assert!(s.cannot_block(Some(&a)));
        assert!(!s.cannot_block(None));
        let wall = quad([[0.5, -0.5, 0.0], [0.5, 0.5, 0.0], [0.5, 0.5, 1.0], [0.5, -0.5, 1.0]], [-1.0, 0.0, 0.0]);
        assert!(s.cannot_block(Some(&wall)));
    }
}
