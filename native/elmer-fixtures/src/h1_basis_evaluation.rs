//! `H1BasisEvaluation/H1BasisEvaluation.F90` and its `SD_` copy: a unit
//! test of the vectorised H1 p basis (`H1Basis.F90`, ported in
//! `elmer-fe-hp`) against PElementBase.F90's scalar functions
//! ([`elmer_fe_hp::pelement_base`]). For p = 1..6 on each reference
//! element, both are evaluated at the element's Gauss points with every
//! edge, face and bubble orientation the test permutes through, and
//! `TestBasis` compares values and reference gradients at 1e-12. The
//! variable's value and norm are `1 + errors`.
//!
//! The `SD_` copy (`sd`) uses the serendipity functions for the quad, wedge
//! and brick, tests no pyramid and runs the brick to p = 6; the other stops
//! the brick at p = 5. The timing loops (`NREP`, `ftimer`) and the
//! `VECTOR_BLOCK_LENGTH` blocking do not change any value and are left out;
//! `PrintTestData` prints only from output level 10.

use elmer_core::ParamMap;
use elmer_fe::basis::{nodal_basis_monomials, nodal_first_derivatives_monomials};
use elmer_fe::quadrature::{gauss_points_1d, gauss_points_brick, gauss_points_quad};
use elmer_fe::{element_type, GaussRule};
use elmer_fe_hp::maps::{bubble_dofs, edge_dofs, edge_map, face_dofs, face_map, tetra_edge_direction, tetra_face_direction};
use elmer_fe_hp::pelement_base::{self as pb, ValGrad};
use elmer_fe_hp::types::{EdgeDir, FaceDir, MAX_EDGES, MAX_FACES};
use elmer_fe_hp::{brick, line, pyramid, quad, tetra, triangle, wedge};
use elmer_solver::fortran_fmt::es;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::udf::{list_real, stdout_sink, PrintSink};

const CALLER: &str = "H1BasisEvaluation";
const MAX_P: i32 = 6;
const TOL: f64 = 1e-12;

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(H1BasisEvaluation { sd: false, out: stdout_sink(), ntot: 0 }))
}

/// The `SD_H1BasisEvaluation` copy.
pub fn factory_sd(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(H1BasisEvaluation { sd: true, out: stdout_sink(), ntot: 0 }))
}

pub struct H1BasisEvaluation {
    sd: bool,
    out: PrintSink,
    /// `TestBasis`'s `SAVE ntot`: failures printed so far.
    ntot: usize,
}

/// `Basis(ngp, nbasis)` and `dBasisdx(ngp, nbasis, 3)`, zero-initialised.
struct Table {
    nb: usize,
    val: Vec<f64>,
    grad: Vec<[f64; 3]>,
}

impl Table {
    fn new(ngp: usize, nb: usize) -> Self {
        Table { nb, val: vec![0.0; ngp * nb], grad: vec![[0.0; 3]; ngp * nb] }
    }
}

/// `MAX(maxerr, thiserr)` as the golden shows it: a NaN difference (an
/// `0 * Inf` in a gradient at a point where `Lb = La`) stays in the
/// maximum, which then prints as `NaN`.
fn fortran_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("H1BasisEvaluation: {what} beyond the ported PElementBase degrees"))
}

/// The scalar side, filled column by column (`q`) as the Fortran's loops do.
struct Scalar<'a> {
    gp: &'a GaussRule,
    t: Table,
    q: usize,
}

impl Scalar<'_> {
    /// Column `q + 1` from `f(u, v, w)` at every point.
    fn col(&mut self, f: impl Fn(f64, f64, f64) -> Option<ValGrad>) -> Result<(), SolverError> {
        let q = self.q;
        if q >= self.t.nb {
            return Err(SolverError::fatal(CALLER, "more scalar functions than nbasis"));
        }
        for k in 0..self.gp.u.len() {
            let (v, g) = f(self.gp.u[k], self.gp.v[k], self.gp.w[k]).ok_or_else(|| unsupported("a function"))?;
            self.t.val[k * self.t.nb + q] = v;
            self.t.grad[k * self.t.nb + q] = g;
        }
        self.q += 1;
        Ok(())
    }

    /// `NodalBasisFunctionsnD` / `NodalFirstDerivativesnD` of the element
    /// type into the first columns.
    fn lagrange(&mut self, code: u16) -> Result<(), SolverError> {
        let def = element_type(code).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        let n = def.n_nodes;
        let (mut b, mut d) = (vec![0.0; n], vec![[0.0; 3]; n]);
        for k in 0..self.gp.u.len() {
            let (u, v, w) = (self.gp.u[k], self.gp.v[k], self.gp.w[k]);
            nodal_basis_monomials(def, u, v, w, &mut b);
            nodal_first_derivatives_monomials(def, u, v, w, &mut d);
            for i in 0..n {
                self.t.val[k * self.t.nb + i] = b[i];
                self.t.grad[k * self.t.nb + i] = d[i];
            }
        }
        self.q = n;
        Ok(())
    }
}

/// The vectorised side: at each point the H1Basis routines append their
/// functions after `nbasisvec` / `ndbasisdxvec`.
fn vector(gp: &GaussRule, nb: usize, f: impl Fn(f64, f64, f64, &mut [f64], &mut usize, &mut [[f64; 3]], &mut usize)) -> Table {
    let mut t = Table::new(gp.u.len(), nb);
    // Room for a routine that writes past nbasis; TestBasis compares nbasis.
    let mut val = vec![0.0; nb + 64];
    let mut grad = vec![[0.0; 3]; nb + 64];
    for k in 0..gp.u.len() {
        val.iter_mut().for_each(|x| *x = 0.0);
        grad.iter_mut().for_each(|x| *x = [0.0; 3]);
        let (mut nv, mut nd) = (0, 0);
        f(gp.u[k], gp.v[k], gp.w[k], &mut val, &mut nv, &mut grad, &mut nd);
        t.val[k * nb..(k + 1) * nb].copy_from_slice(&val[..nb]);
        t.grad[k * nb..(k + 1) * nb].copy_from_slice(&grad[..nb]);
    }
    t
}

/// `CSHIFT(a, s)` of the first `n` entries.
fn cshift<const N: usize>(a: [usize; N], n: usize, s: usize) -> [usize; N] {
    let mut out = a;
    for i in 0..n {
        out[i] = a[(i + s) % n];
    }
    out
}

/// `EdgeDir(:,:,1)` from the element's edge map and `EdgeDir(:,:,2)`
/// with each edge reversed.
fn edge_dirs(code: u16) -> Result<[EdgeDir; 2], SolverError> {
    let d = edge_map(code).ok_or_else(|| SolverError::fatal(CALLER, format!("no edge map for {code}")))?;
    let mut r = d;
    for e in r.iter_mut() {
        e.swap(0, 1);
    }
    Ok([d, r])
}

fn face_map_of(code: u16) -> Result<FaceDir, SolverError> {
    face_map(code).ok_or_else(|| SolverError::fatal(CALLER, format!("no face map for {code}")))
}

fn rule(r: Result<GaussRule, impl ToString>) -> Result<GaussRule, SolverError> {
    r.map_err(|e| SolverError::fatal(CALLER, e.to_string()))
}

fn p_rule(r: Result<GaussRule, elmer_pdofs::Error>) -> Result<GaussRule, SolverError> {
    r.map_err(|e| SolverError::fatal(CALLER, e.to_string()))
}

impl H1BasisEvaluation {
    fn print(&self, line: &str) {
        (self.out)(line);
    }

    /// `TestBasis(ngp, nbasis, ndim, Basis1, Basis2, dBasisdx1, dBasisdx2, tol)`.
    fn test_basis(&mut self, ngp: usize, ndim: usize, a: &Table, b: &Table) -> usize {
        let nb = a.nb;
        self.print("TestBasis: Testing basis functions versus reference implementation.");
        self.print(&format!("TestBasis: ngp={ngp}, nbasis={nb}, ndim={ndim}"));
        let (mut nerror, mut maxerr) = (0, 0.0f64);
        for j in 0..nb {
            for i in 0..ngp {
                let e = (a.val[i * nb + j] - b.val[i * nb + j]).abs();
                maxerr = fortran_max(maxerr, e);
                if e >= TOL {
                    nerror += 1;
                    self.ntot += 1;
                    if self.ntot <= 100 {
                        self.print(&format!(
                            " Basis:{:>12}{:>12}{}{}{}",
                            i + 1,
                            j + 1,
                            list_real(a.val[i * nb + j]),
                            list_real(b.val[i * nb + j]),
                            list_real(e)
                        ));
                    }
                }
            }
        }
        for d in 0..ndim {
            for j in 0..nb {
                for i in 0..ngp {
                    let e = (a.grad[i * nb + j][d] - b.grad[i * nb + j][d]).abs();
                    maxerr = fortran_max(maxerr, e);
                    if e >= TOL {
                        nerror += 1;
                        self.ntot += 1;
                        if self.ntot <= 100 {
                            self.print(&format!(
                                " dBasisdx:{:>12}{:>12}{:>12}{}{}{}",
                                i + 1,
                                j + 1,
                                d + 1,
                                list_real(a.grad[i * nb + j][d]),
                                list_real(b.grad[i * nb + j][d]),
                                list_real(e)
                            ));
                        }
                    }
                }
            }
        }
        let verdict = if nerror == 0 { "Passed without errors" } else { "Failed with errors" };
        self.print(&format!("TestBasis: {verdict}, tol={}", es(TOL, 12, 3)));
        self.print(&format!("TestBasis: Maximum error={}", es(maxerr, 12, 3)));
        nerror
    }

    fn line(&mut self, p: i32) -> Result<usize, SolverError> {
        let bdofs = bubble_dofs(202, p, self.sd);
        let nb = 2 + bdofs * 2;
        let gp = rule(gauss_points_1d((p + 1) as usize))?;
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        s.lagrange(202)?;
        if p > 1 {
            for inv in [false, true] {
                for j in 1..=bdofs {
                    s.col(|u, _, _| pb::line_bubble(j + 1, u, inv))?;
                }
            }
        }
        let v = vector(&gp, nb, |u, _, _, val, nv, grad, nd| {
            line::line_nodal(u, val, nv);
            line::d_line_nodal(u, grad, nd);
            if p > 1 {
                for inv in [false, true] {
                    line::line_bubble_p(u, p, val, nv, Some(inv));
                    line::d_line_bubble_p(u, p, grad, nd, Some(inv));
                }
            }
        });
        Ok(self.test_basis(gp.u.len(), 1, &s.t, &v))
    }

    fn triangle(&mut self, p: i32, is_edge: bool) -> Result<usize, SolverError> {
        let nedof = edge_dofs(p);
        let bdofs = bubble_dofs(303, p, self.sd);
        let nbdof = if is_edge { bdofs * 3 } else { bdofs };
        let nb = 3 + 3 * nedof * 2 + nbdof;
        let gp = p_rule(elmer_pdofs::quadrature::p_triangle_rule(((p + 1) * (p + 1)) as usize))?;
        let dirs = edge_dirs(303)?;
        let bubble_dir = |perm: usize| cshift([1, 2, 3], 3, perm);
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        for n in 1..=3 {
            s.col(|u, v, _| Some(pb::triangle_nodal(n, u, v)))?;
        }
        if p > 1 {
            for inv in [false, true] {
                for i in 1..=3 {
                    for d in 1..=nedof {
                        s.col(|u, v, _| pb::triangle_edge(i, d + 1, u, v, inv))?;
                    }
                }
            }
        }
        if p > 2 {
            let p = p as usize;
            let perms = if is_edge { 3 } else { 1 };
            for perm in 0..perms {
                for i in 0..=p - 3 {
                    for j in 0..=p - i - 3 {
                        if is_edge {
                            s.col(|u, v, _| pb::triangle_e_bubble(i, j, u, v, bubble_dir(perm)))?;
                        } else {
                            s.col(|u, v, _| Some(pb::triangle_bubble(i, j, u, v)))?;
                        }
                    }
                }
            }
        }
        let ep = [p; MAX_EDGES];
        let v = vector(&gp, nb, |u, v, _, val, nv, grad, nd| {
            triangle::triangle_nodal_p(u, v, val, nv);
            triangle::d_triangle_nodal_p(u, v, grad, nd);
            if p > 1 {
                for d in &dirs {
                    triangle::triangle_edge_p(u, v, &ep, val, nv, &d[..3]);
                    triangle::d_triangle_edge_p(u, v, &ep, grad, nd, &d[..3]);
                }
            }
            if p > 2 {
                if is_edge {
                    for perm in 0..3 {
                        triangle::triangle_bubble_p(u, v, p, val, nv, Some(bubble_dir(perm)));
                        triangle::d_triangle_bubble_p(u, v, p, grad, nd, Some(bubble_dir(perm)));
                    }
                } else {
                    triangle::triangle_bubble_p(u, v, p, val, nv, None);
                    triangle::d_triangle_bubble_p(u, v, p, grad, nd, None);
                }
            }
        });
        Ok(self.test_basis(gp.u.len(), 2, &s.t, &v))
    }

    fn quad(&mut self, p: i32, is_edge: bool) -> Result<usize, SolverError> {
        let sd = self.sd;
        let nedof = edge_dofs(p);
        let bdofs = bubble_dofs(404, p, sd);
        let nbdof = if is_edge { bdofs * 4 } else { bdofs };
        let nb = 4 + 4 * nedof * 2 + nbdof;
        let gp = rule(gauss_points_quad(((p + 1) * (p + 1)) as usize))?;
        let dirs = edge_dirs(404)?;
        let bubble_dir = |perm: usize| cshift([1, 2, 3, 4], 4, perm);
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        s.lagrange(404)?;
        if p > 1 {
            for inv in [false, true] {
                for i in 1..=4 {
                    for d in 1..=nedof {
                        if sd {
                            s.col(|u, v, _| pb::sd_quad_edge(i, d + 1, u, v, inv))?;
                        } else {
                            s.col(|u, v, _| pb::quad_edge(i, d + 1, u, v, inv))?;
                        }
                    }
                }
            }
        }
        let perms = if is_edge { 4 } else { 1 };
        let local = |perm: usize| is_edge.then(|| bubble_dir(perm));
        let pu = p as usize;
        if sd && p > 3 {
            for perm in 0..perms {
                for i in 2..=pu - 2 {
                    for j in 2..=pu - i {
                        s.col(|u, v, _| pb::sd_quad_bubble(i, j, u, v, local(perm)))?;
                    }
                }
            }
        } else if !sd && p >= 2 {
            for perm in 0..perms {
                for i in 0..=pu - 2 {
                    for j in 0..=pu - 2 {
                        s.col(|u, v, _| pb::quad_bubble(i, j, u, v, local(perm)))?;
                    }
                }
            }
        }
        let ep = [p; MAX_EDGES];
        let v = vector(&gp, nb, |u, v, _, val, nv, grad, nd| {
            quad::quad_nodal(u, v, val, nv);
            quad::d_quad_nodal(u, v, grad, nd);
            if p > 1 {
                for d in &dirs {
                    if sd {
                        quad::sd_quad_edge_p(u, v, &ep, val, nv, &d[..4]);
                        quad::sd_d_quad_edge_p(u, v, &ep, grad, nd, &d[..4]);
                    } else {
                        quad::quad_edge_p(u, v, &ep, val, nv, &d[..4]);
                        quad::d_quad_edge_p(u, v, &ep, grad, nd, &d[..4]);
                    }
                }
            }
            if (sd && p > 3) || (!sd && p >= 2) {
                for perm in 0..perms {
                    if sd {
                        quad::sd_quad_bubble_p(u, v, p, val, nv, local(perm));
                        quad::sd_d_quad_bubble_p(u, v, p, grad, nd, local(perm));
                    } else {
                        quad::quad_bubble_p(u, v, p, val, nv, local(perm));
                        quad::d_quad_bubble_p(u, v, p, grad, nd, local(perm));
                    }
                }
            }
        });
        Ok(self.test_basis(gp.u.len(), 2, &s.t, &v))
    }

    fn tetra(&mut self, p: i32) -> Result<usize, SolverError> {
        let nedof = edge_dofs(p);
        let nfdof = face_dofs(504, p, 0, self.sd);
        let nb = 4 + 6 * nedof * 2 + 4 * nfdof * 2 + bubble_dofs(504, p, self.sd);
        let gp = p_rule(elmer_pdofs::quadrature::p_tetra_rule(((p + 1) * (p + 1) * (p + 1)) as usize, false))?;
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        for n in 1..=4 {
            s.col(|u, v, w| Some(pb::tetra_nodal(n, u, v, w)))?;
        }
        let pu = p as usize;
        if p > 1 {
            for t in [1, 2] {
                for i in 1..=6 {
                    for d in 1..=nedof {
                        s.col(|u, v, w| pb::tetra_edge(i, d + 1, u, v, w, t))?;
                    }
                }
            }
        }
        if p > 2 {
            for t in [1, 2] {
                for i in 1..=4 {
                    for j in 0..=pu - 3 {
                        for k in 0..=pu - j - 3 {
                            s.col(|u, v, w| pb::tetra_face(i, j, k, u, v, w, t))?;
                        }
                    }
                }
            }
        }
        if p > 3 {
            for i in 0..=pu - 4 {
                for j in 0..=pu - i - 4 {
                    for k in 0..=pu - i - j - 4 {
                        s.col(|u, v, w| pb::tetra_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        let (ep, fp) = ([p; MAX_EDGES], [p; MAX_FACES]);
        let v = vector(&gp, nb, |u, v, w, val, nv, grad, nd| {
            tetra::tetra_nodal_p(u, v, w, val, nv);
            tetra::d_tetra_nodal_p(grad, nd);
            if p > 1 {
                for t in [1, 2] {
                    let d = tetra_edge_direction(t);
                    tetra::tetra_edge_p(u, v, w, &ep, val, nv, &d[..6]);
                    tetra::d_tetra_edge_p(u, v, w, &ep, grad, nd, &d[..6]);
                }
            }
            if p > 2 {
                for t in [1, 2] {
                    let d = tetra_face_direction(t);
                    tetra::tetra_face_p(u, v, w, &fp, val, nv, &d[..4]);
                    tetra::d_tetra_face_p(u, v, w, &fp, grad, nd, &d[..4]);
                }
            }
            if p > 3 {
                tetra::tetra_bubble_p(u, v, w, p, val, nv);
                tetra::d_tetra_bubble_p(u, v, w, p, grad, nd);
            }
        });
        Ok(self.test_basis(gp.u.len(), 3, &s.t, &v))
    }

    fn wedge(&mut self, p: i32) -> Result<usize, SolverError> {
        let sd = self.sd;
        let nedof = edge_dofs(p);
        let nfdof = 2 * face_dofs(706, p, 1, sd) + 3 * face_dofs(706, p, 3, sd);
        let nb = 6 + 9 * nedof * 2 + nfdof * 4 + bubble_dofs(706, p, sd);
        let gp = p_rule(elmer_pdofs::quadrature::p_wedge_rule(((p + 1) * (p + 1) * (p + 1)) as usize, false))?;
        let dirs = edge_dirs(706)?;
        let fdirs = Self::face_dirs(706, 2)?;
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        for n in 1..=6 {
            s.col(|u, v, w| Some(pb::wedge_nodal(n, u, v, w)))?;
        }
        if p > 1 {
            for inv in [false, true] {
                for i in 1..=9 {
                    for d in 1..=nedof {
                        s.col(|u, v, w| if sd { pb::sd_wedge_edge(i, d + 1, u, v, w, inv) } else { pb::wedge_edge(i, d + 1, u, v, w, inv) })?;
                    }
                }
            }
        }
        // SD: `P > 2`, squares j, k >= 2 with j + k <= p; full: `P >= 2`,
        // squares 0 <= j, k <= p-2.
        if (sd && p > 2) || (!sd && p >= 2) {
            for fd in &fdirs {
                for i in 1..=2 {
                    for j in 0..=p - 3 {
                        for k in 0..=p - j - 3 {
                            let (j, k) = (j as usize, k as usize);
                            s.col(|u, v, w| if sd { pb::sd_wedge_face(i, j, k, u, v, w, fd[i - 1]) } else { pb::wedge_face(i, j, k, u, v, w, fd[i - 1]) })?;
                        }
                    }
                }
                for i in 3..=5 {
                    let mut dir = fd[i - 1];
                    // `wedgeOrdering` (ElementGeometry.F90:1572).
                    let ordered = (dir[0] <= 3 && dir[1] <= 3) || (dir[0] >= 4 && dir[1] >= 4);
                    if !ordered {
                        dir.swap(1, 3);
                    }
                    let pairs: Vec<(usize, usize)> = if sd {
                        (2..=p - 2).flat_map(|j| (2..=p - j).map(move |k| (j as usize, k as usize))).collect()
                    } else {
                        (0..=p - 2).flat_map(|j| (0..=p - 2).map(move |k| (j as usize, k as usize))).collect()
                    };
                    for (j, k) in pairs {
                        let (a, b) = if ordered { (j, k) } else { (k, j) };
                        s.col(|u, v, w| if sd { pb::sd_wedge_face(i, a, b, u, v, w, dir) } else { pb::wedge_face(i, a, b, u, v, w, dir) })?;
                    }
                }
            }
        }
        if sd && p > 4 {
            let pu = p as usize;
            for i in 0..=pu - 5 {
                for j in 0..=pu - 5 - i {
                    for k in 2..=pu - 3 - i - j {
                        s.col(|u, v, w| pb::sd_wedge_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        if !sd && p >= 3 {
            let pu = p as usize;
            for i in 0..=pu - 3 {
                for j in 0..=pu - i - 3 {
                    for k in 0..=pu - 2 {
                        s.col(|u, v, w| pb::wedge_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        let (ep, fp) = ([p; MAX_EDGES], [p; MAX_FACES]);
        let v = vector(&gp, nb, |u, v, w, val, nv, grad, nd| {
            wedge::wedge_nodal_p(u, v, w, val, nv);
            wedge::d_wedge_nodal_p(u, v, w, grad, nd);
            if sd {
                if p > 1 {
                    for d in &dirs {
                        wedge::sd_wedge_edge_p(u, v, w, &ep, val, nv, &d[..9]);
                        wedge::sd_d_wedge_edge_p(u, v, w, &ep, grad, nd, &d[..9]);
                    }
                }
                if p > 2 {
                    for fd in &fdirs {
                        wedge::sd_wedge_face_p(u, v, w, &fp, val, nv, &fd[..5]);
                        wedge::sd_d_wedge_face_p(u, v, w, &fp, grad, nd, &fd[..5]);
                    }
                }
                if p > 4 {
                    wedge::sd_wedge_bubble_p(u, v, w, p, val, nv);
                    wedge::sd_d_wedge_bubble_p(u, v, w, p, grad, nd);
                }
            } else if p > 1 {
                for d in &dirs {
                    wedge::wedge_edge_p(u, v, w, &ep, val, nv, &d[..9]);
                    wedge::d_wedge_edge_p(u, v, w, &ep, grad, nd, &d[..9]);
                }
                for fd in &fdirs {
                    wedge::wedge_face_p(u, v, w, &fp, val, nv, &fd[..5]);
                    wedge::d_wedge_face_p(u, v, w, &fp, grad, nd, &fd[..5]);
                }
                wedge::wedge_bubble_p(u, v, w, p, val, nv);
                wedge::d_wedge_bubble_p(u, v, w, p, grad, nd);
            }
        });
        Ok(self.test_basis(gp.u.len(), 3, &s.t, &v))
    }

    /// `TestPyramidElement`: the full space only (the `SD_` copy has none).
    fn pyramid(&mut self, p: i32) -> Result<usize, SolverError> {
        let nedof = edge_dofs(p);
        let nfdof = face_dofs(605, p, 1, false) + 4 * face_dofs(605, p, 2, false);
        let nb = 5 + 8 * nedof * 2 + nfdof * 4 + bubble_dofs(605, p, false);
        let gp = p_rule(elmer_pdofs::quadrature::gauss_points_p_pyramid(((p + 1) * (p + 1) * (p + 1)) as usize))?;
        let dirs = edge_dirs(605)?;
        let fdirs = Self::face_dirs(605, 1)?;
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        for n in 1..=5 {
            s.col(|u, v, w| Some(pb::pyramid_nodal(n, u, v, w)))?;
        }
        if p > 1 {
            for inv in [false, true] {
                for i in 1..=8 {
                    for d in 1..=nedof {
                        s.col(|u, v, w| pb::pyramid_edge(i, d + 1, u, v, w, inv))?;
                    }
                }
            }
        }
        if p >= 2 {
            for fd in &fdirs {
                // The square face is never reordered (`invert` stays false).
                for j in 0..=p - 2 {
                    for k in 0..=p - 2 {
                        let (j, k) = (j as usize, k as usize);
                        s.col(|u, v, w| pb::pyramid_face(1, j, k, u, v, w, fd[0]))?;
                    }
                }
                for i in 2..=5 {
                    for j in 0..=p - 3 {
                        for k in 0..=p - j - 3 {
                            let (j, k) = (j as usize, k as usize);
                            s.col(|u, v, w| pb::pyramid_face(i, j, k, u, v, w, fd[i - 1]))?;
                        }
                    }
                }
            }
        }
        if p >= 3 {
            let pu = p as usize;
            for i in 0..=pu - 3 {
                for j in 0..=pu - i - 3 {
                    for k in 0..=pu - i - j - 3 {
                        s.col(|u, v, w| pb::pyramid_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        let (ep, fp) = ([p; MAX_EDGES], [p; MAX_FACES]);
        let v = vector(&gp, nb, |u, v, w, val, nv, grad, nd| {
            pyramid::pyramid_nodal_p(u, v, w, val, nv);
            pyramid::d_pyramid_nodal_p(u, v, w, grad, nd);
            if p > 1 {
                for d in &dirs {
                    pyramid::pyramid_edge_p(u, v, w, &ep, val, nv, &d[..8]);
                    pyramid::d_pyramid_edge_p(u, v, w, &ep, grad, nd, &d[..8]);
                }
                for fd in &fdirs {
                    pyramid::pyramid_face_p(u, v, w, &fp, val, nv, &fd[..5]);
                    pyramid::d_pyramid_face_p(u, v, w, &fp, grad, nd, &fd[..5]);
                }
                pyramid::pyramid_bubble_p(u, v, w, p, val, nv);
                pyramid::d_pyramid_bubble_p(u, v, w, p, grad, nd);
            }
        });
        Ok(self.test_basis(gp.u.len(), 3, &s.t, &v))
    }

    /// `FaceDir(:,:,perm)` of a wedge or pyramid: the face map with each
    /// square's four and each triangle's first three nodes cyclically
    /// shifted. `nlead` leading faces are triangles (wedge: 2) or squares
    /// (pyramid: 1).
    fn face_dirs(code: u16, nlead: usize) -> Result<[FaceDir; 4], SolverError> {
        let base = face_map_of(code)?;
        let lead_is_square = code == 605;
        let mut out = [base; 4];
        for (s, fd) in out.iter_mut().enumerate().skip(1) {
            for i in 0..5 {
                let square = (i < nlead) == lead_is_square;
                if square {
                    fd[i] = cshift(base[i], 4, s);
                } else {
                    fd[i] = cshift(base[i], 3, s);
                    fd[i][3] = 0;
                }
            }
        }
        Ok(out)
    }

    fn brick(&mut self, p: i32) -> Result<usize, SolverError> {
        let sd = self.sd;
        let nedof = edge_dofs(p);
        let nfdof = face_dofs(808, p, 0, sd);
        let nb = 8 + 12 * nedof * 2 + 6 * nfdof * 4 + bubble_dofs(808, p, sd);
        let gp = rule(gauss_points_brick(((p + 1) * (p + 1) * (p + 1)) as usize))?;
        let dirs = edge_dirs(808)?;
        let base = face_map_of(808)?;
        let mut fdirs = [base; 4];
        for (s, fd) in fdirs.iter_mut().enumerate().skip(1) {
            for i in 0..6 {
                fd[i] = cshift(base[i], 4, s);
            }
        }
        let mut s = Scalar { gp: &gp, t: Table::new(gp.u.len(), nb), q: 0 };
        s.lagrange(808)?;
        let pu = p as usize;
        if p > 1 {
            for inv in [false, true] {
                for i in 1..=12 {
                    for d in 1..=nedof {
                        s.col(|u, v, w| if sd { pb::sd_brick_edge(i, d + 1, u, v, w, inv) } else { pb::brick_edge(i, d + 1, u, v, w, inv) })?;
                    }
                }
            }
        }
        if sd && p > 3 {
            for fd in &fdirs {
                for i in 1..=6 {
                    for j in 2..=pu - 2 {
                        for k in 2..=pu - j {
                            s.col(|u, v, w| pb::sd_brick_face(i, j, k, u, v, w, fd[i - 1]))?;
                        }
                    }
                }
            }
        }
        if !sd && p >= 2 {
            for fd in &fdirs {
                for i in 1..=6 {
                    for j in 0..=pu - 2 {
                        for k in 0..=pu - 2 {
                            s.col(|u, v, w| pb::brick_face(j, k, u, v, w, fd[i - 1]))?;
                        }
                    }
                }
            }
        }
        if sd && p > 5 {
            for i in 2..=pu - 4 {
                for j in 2..=pu - i - 2 {
                    for k in 2..=pu - i - j {
                        s.col(|u, v, w| pb::sd_brick_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        if !sd && p >= 2 {
            for i in 0..=pu - 2 {
                for j in 0..=pu - 2 {
                    for k in 0..=pu - 2 {
                        s.col(|u, v, w| pb::brick_bubble(i, j, k, u, v, w))?;
                    }
                }
            }
        }
        let (ep, fp) = ([p; MAX_EDGES], [p; MAX_FACES]);
        let v = vector(&gp, nb, |u, v, w, val, nv, grad, nd| {
            brick::brick_nodal(u, v, w, val, nv);
            brick::d_brick_nodal(u, v, w, grad, nd);
            if sd {
                if p > 1 {
                    for d in &dirs {
                        brick::sd_brick_edge_p(u, v, w, &ep, val, nv, &d[..12]);
                        brick::d_sd_brick_edge_p(u, v, w, &ep, grad, nd, &d[..12]);
                    }
                }
                if p > 3 {
                    for fd in &fdirs {
                        brick::sd_brick_face_p(u, v, w, &fp, val, nv, &fd[..6]);
                        brick::d_sd_brick_face_p(u, v, w, &fp, grad, nd, &fd[..6]);
                    }
                }
                if p > 5 {
                    brick::sd_brick_bubble_p(u, v, w, p, val, nv);
                    brick::d_sd_brick_bubble_p(u, v, w, p, grad, nd);
                }
            } else {
                if p > 1 {
                    for d in &dirs {
                        brick::brick_edge_p(u, v, w, &ep, val, nv, &d[..12]);
                        brick::d_brick_edge_p(u, v, w, &ep, grad, nd, &d[..12]);
                    }
                }
                if p >= 2 {
                    for fd in &fdirs {
                        brick::brick_face_p(u, v, w, &fp, val, nv, &fd[..6]);
                        brick::d_brick_face_p(u, v, w, &fp, grad, nd, &fd[..6]);
                    }
                    brick::brick_bubble_p(u, v, w, p, val, nv);
                    brick::d_brick_bubble_p(u, v, w, p, grad, nd);
                }
            }
        });
        Ok(self.test_basis(gp.u.len(), 3, &s.t, &v))
    }

    fn warn(&self, ctx: &SolverCtx<'_>, what: &str) {
        ctx.warn(CALLER, &format!("{what} contained errors"));
    }

    fn run(&mut self, ctx: &SolverCtx<'_>) -> Result<usize, SolverError> {
        let mut nerror = 0;
        for p in 1..=MAX_P {
            let n = self.line(p)?;
            if n != 0 {
                self.warn(ctx, "Line element");
                break;
            }
            nerror += n;
        }
        for (is_edge, what) in [(false, "Triangle element"), (true, "Triangle face element")] {
            for p in 1..=MAX_P {
                let n = self.triangle(p, is_edge)?;
                if n != 0 {
                    self.warn(ctx, what);
                }
                nerror += n;
            }
        }
        for (is_edge, what) in [(false, "Quad element"), (true, "Quad face element")] {
            for p in 1..=MAX_P {
                let n = self.quad(p, is_edge)?;
                if n != 0 {
                    self.warn(ctx, what);
                }
                nerror += n;
            }
        }
        for p in 1..=MAX_P {
            let n = self.tetra(p)?;
            if n != 0 {
                self.warn(ctx, "Tetra element");
            }
            nerror += n;
        }
        if !self.sd {
            for p in 1..=MAX_P {
                let n = self.pyramid(p)?;
                if n != 0 {
                    self.warn(ctx, "Pyramid element");
                }
                nerror += n;
            }
        }
        for p in 1..=MAX_P {
            let n = self.wedge(p)?;
            if n != 0 {
                self.warn(ctx, "Wedge element");
            }
            nerror += n;
        }
        // The non-SD copy stops at MaxP-1 (a macOS diagnostic).
        let brick_max = if self.sd { MAX_P } else { MAX_P - 1 };
        for p in 1..=brick_max {
            let n = self.brick(p)?;
            if n != 0 {
                self.warn(ctx, "Brick element");
            }
            nerror += n;
        }
        Ok(nerror)
    }
}

impl Solver for H1BasisEvaluation {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let nerror = self.run(ctx)?;
        let x = (1 + nerror) as f64;
        let sid = ctx.solver_id();
        let id = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.id == sid)
            .and_then(|s| s.variable)
            .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        let var = ctx.sim.vars.by_id_mut(id);
        var.values.iter_mut().for_each(|v| *v = x);
        var.conv.norm = x;
        Ok(())
    }
}
