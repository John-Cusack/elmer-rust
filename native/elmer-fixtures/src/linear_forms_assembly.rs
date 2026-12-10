//! `LinearFormsAssembly/LinearFormsAssembly.F90` (and its `SD_` copy): a
//! unit test of the vectorised basis (`ElementInfoVec`) and the forms of
//! `LinearForms.F90` as a solver. For each element type (202, 303, 404, 504,
//! the pyramid 605 in the full copy only, 706, 808) a single p element of
//! degree `P` (the solver's `P`, default 6) is made on its p reference nodes
//! (`AllocateMeshAndPElement`, `GetReferenceElementNodes`), and the local
//! system of `(grad u, grad v) + (grad u . 1, v) + (u, v)` with the load
//! `(1, v)` is assembled twice: `LocalMatrix`, point by point with the
//! scalar `ElementInfo`, and `LocalMatrixVec`, with `ElementInfoVec` and
//! `LinearForms_GradUdotGradU`, `_UdotU`, `_GradUdotU`, `_ProjectToU` and
//! `_UdotF`. Entries differing by `tol` or more are errors (`1e-12`, the
//! pyramid `1e-11`); the variable and its norm become `1 + nerror`.
//!
//! The rule is `GaussPointsQuad((P+1)**2)` on quads, else
//! `GaussPoints(Element, PReferenceElement=.TRUE.)` with `PDefs %
//! GaussPoints = (P+1)**dim`. The element has nodes `1..n`, so its edges and
//! faces take the reference directions; the tetrahedron is of type 1.
//!
//! The scalar `ElementInfo` of `elmer-fe-hp` covers the line, triangle,
//! quadrilateral and tetrahedron; on the pyramid, wedge and brick it is the
//! `ElementInfoVec` basis (`PElementSpec::scalar_element_info`), so those
//! three compare the forms against the point loops on one basis.
//!
//! The timing lines (`ftimer`) report this run's clock.

use std::time::Instant;

use elmer_core::{BasisEval, ElementBasis, ElementType, ParamMap, Params, QuadPoint};
use elmer_fe::linear_forms::{grad_u_dot_grad_u, grad_u_dot_u, project_to_u, u_dot_f, u_dot_v};
use elmer_fe_hp::maps::{bubble_dofs, edge_direction, face_direction, tetra_edge_direction, tetra_face_direction};
use elmer_fe_hp::{PElementBasis, PElementSpec, MAX_EDGES, MAX_FACES};
use elmer_pdofs::pmesh::effective_bubble_p;
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::p2nd_derivatives::ref_p_node;
use crate::udf::list_real;

const CALLER: &str = "LinearFormsAssembly";
/// `NREP`: timed evaluations of each local matrix.
const NREP: usize = 10;

pub struct LinearFormsAssembly {
    /// The `SD_LinearFormsAssembly` copy: no pyramid, and at most 100
    /// `STIFF:` / `FORCE:` lines each (`SAVE ntot`).
    sd_copy: bool,
    stiff_lines: usize,
    force_lines: usize,
}

/// `LinearFormsAssembly/LinearFormsAssembly.F90`.
pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LinearFormsAssembly { sd_copy: false, stiff_lines: 0, force_lines: 0 }))
}

/// `SD_LinearFormsAssembly/LinearFormsAssembly.F90`.
pub fn sd_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LinearFormsAssembly { sd_copy: true, stiff_lines: 0, force_lines: 0 }))
}

fn fatal(msg: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, msg)
}

fn n_nodes(code: u16) -> usize {
    match code {
        605 => 5,
        706 => 6,
        808 => 8,
        c => (c % 100) as usize,
    }
}

fn dimension(code: u16) -> usize {
    match code / 100 {
        2 => 1,
        3 | 4 => 2,
        _ => 3,
    }
}

/// The p basis of the single element of `AllocateMeshAndPElement`: `P - 1`
/// functions on each edge (`Mesh % Edges(i) % BDOFs`), degree `P` faces
/// and `GetBubbleDofs(Element, P)` bubbles at `getEffectiveBubbleP`.
/// `scalar` evaluates as the scalar `ElementInfo` does.
pub(crate) fn single_element_spec(code: u16, p: i32, serendipity: bool, scalar: bool) -> Result<PElementSpec, SolverError> {
    let mut s = PElementSpec::uniform(code, 1, None, None).map_err(fatal)?;
    s.serendipity = serendipity;
    s.edge_degree = [0; MAX_EDGES];
    s.face_degree = [0; MAX_FACES];
    s.bubble_p = 0;
    s.scalar_element_info = scalar;
    s.scalar_face_order = scalar;
    let gind: Vec<i64> = (1..=n_nodes(code) as i64).collect();
    let bdofs = bubble_dofs(code, p, serendipity);
    let (ne, nf) = match code {
        202 => (0, 0),
        303 => (3, 0),
        404 => (4, 0),
        504 => (6, 4),
        605 => (8, 5),
        706 => (9, 5),
        808 => (12, 6),
        _ => return Err(SolverError::Unsupported(format!("{CALLER}: element type {code}"))),
    };
    if code == 605 && serendipity {
        return Err(fatal("ElementInfo: p-Pyramid not implemented for serendipity scheme, please use the full scheme instead."));
    }
    if code == 202 {
        if bdofs > 0 {
            // LineBubblePBasis(i+1), i = 1..BDOFs.
            s.bubble_p = bdofs as i32 + 1;
        }
        return Ok(s);
    }
    if p > 1 {
        s.edge_degree[..ne].fill(p);
    }
    s.edge_dir = if code == 504 {
        tetra_edge_direction(1)
    } else {
        edge_direction(code, ne, &gind).ok_or_else(|| fatal(format!("no edge map for {code}")))?
    };
    if nf > 0 {
        s.face_degree[..nf].fill(p);
        s.face_dir = if code == 504 {
            tetra_face_direction(1)
        } else {
            face_direction(code, nf, &gind).ok_or_else(|| fatal(format!("no face map for {code}")))?
        };
    }
    if bdofs > 0 {
        s.bubble_p = effective_bubble_p(code, p, bdofs, serendipity);
    }
    Ok(s)
}

/// `GaussPointsQuad((P+1)**2)` for quads, else `GaussPoints(Element,
/// PReferenceElement=.TRUE.)` with `PDefs % GaussPoints = (P+1)**dim`.
pub(crate) fn single_element_rule(code: u16, p: i32) -> Result<Vec<QuadPoint>, SolverError> {
    use elmer_fe::quadrature::{gauss_points_1d, gauss_points_brick, gauss_points_quad};
    use elmer_pdofs::quadrature::{gauss_points_p_pyramid, p_tetra_rule, p_triangle_rule, p_wedge_rule};
    let n = ((p + 1) as usize).pow(dimension(code) as u32);
    let fe = |r: Result<elmer_fe::GaussRule, elmer_fe::FeError>| r.map_err(|e| fatal(e.to_string()));
    let pd = |r: Result<elmer_fe::GaussRule, elmer_pdofs::Error>| r.map_err(|e| fatal(e.to_string()));
    let rule = match code / 100 {
        2 => fe(gauss_points_1d(n))?,
        3 => pd(p_triangle_rule(n))?,
        4 => fe(gauss_points_quad(n))?,
        5 => pd(p_tetra_rule(n, false))?,
        6 => pd(gauss_points_p_pyramid(n))?,
        7 => pd(p_wedge_rule(n, false))?,
        8 => fe(gauss_points_brick(n))?,
        _ => return Err(SolverError::Unsupported(format!("{CALLER}: element type {code}"))),
    };
    Ok(rule.points())
}

/// One element's two local systems, row-major `STIFF(p,q)` at `p * nd + q`.
struct Local {
    stiff: Vec<f64>,
    force: Vec<f64>,
}

/// `LocalMatrix`: the point loop with the scalar `ElementInfo`.
fn local_matrix(basis: &PElementBasis, etype: ElementType, xyz: &[[f64; 3]], ip: &[QuadPoint], load: &[f64], nd: usize) -> Result<Local, SolverError> {
    let n = load.len();
    let dim = dimension(etype.0);
    let mut stiff = vec![0.0; nd * nd];
    let mut force = vec![0.0; nd];
    let mut be = BasisEval::default();
    for q in ip {
        basis.eval(etype, xyz, q.uvw, &mut be).map_err(fatal)?;
        let (b, db) = (&be.basis, &be.dbasis_dx);
        let load_at_ip: f64 = (0..n).map(|k| b[k] * load[k]).sum();
        let weight = q.weight * be.det_j;
        // STIFF(1:nd,1:nd) += Weight * MATMUL( dBasisdx, TRANSPOSE(dBasisdx) )
        for i in 0..nd {
            for j in 0..nd {
                let m: f64 = (0..dim).map(|k| db[i][k] * db[j][k]).sum();
                stiff[i * nd + j] += weight * m;
            }
        }
        for i in 0..nd {
            for j in 0..nd {
                let sd: f64 = (0..dim).map(|k| db[j][k]).sum();
                stiff[i * nd + j] += weight * sd * b[i];
                stiff[i * nd + j] += weight * b[j] * b[i];
            }
        }
        for i in 0..nd {
            force[i] += q.weight * be.det_j * load_at_ip * b[i];
        }
    }
    Ok(Local { stiff, force })
}

/// `LocalMatrixVec`: `ElementInfoVec` at all points, then the forms.
fn local_matrix_vec(basis: &PElementBasis, etype: ElementType, xyz: &[[f64; 3]], ip: &[QuadPoint], load: &[f64], nd: usize) -> Result<Local, SolverError> {
    let n = load.len();
    let dim = dimension(etype.0);
    let ngp = ip.len();
    let mut u = vec![0.0; ngp * nd];
    let mut du = vec![0.0; 3 * ngp * nd];
    let mut w = vec![0.0; ngp];
    let mut be = BasisEval::default();
    for (t, q) in ip.iter().enumerate() {
        basis.eval(etype, xyz, q.uvw, &mut be).map_err(fatal)?;
        u[t * nd..(t + 1) * nd].copy_from_slice(&be.basis[..nd]);
        for k in 0..3 {
            for p in 0..nd {
                du[(k * ngp + t) * nd + p] = be.dbasis_dx[p][k];
            }
        }
        // DetJ(i) = IP % s(i) * DetJ(i)
        w[t] = q.weight * be.det_j;
    }
    let ones = vec![1.0; ngp];
    let ones3 = vec![[1.0; 3]; ngp];
    let mut stiff = vec![0.0; nd * nd];
    grad_u_dot_grad_u(ngp, nd, dim, &du, &w, &mut stiff, &ones);
    u_dot_v(ngp, nd, &u, &u, &w, &mut stiff, None);
    grad_u_dot_u(ngp, nd, dim, &du, &u, &w, &mut stiff, &ones, &ones3);
    let mut load_at_ips = vec![0.0; ngp];
    project_to_u(ngp, n, nd, &u, load, &mut load_at_ips);
    let mut force = vec![0.0; nd];
    u_dot_f(ngp, nd, &u, &w, &load_at_ips, &mut force);
    Ok(Local { stiff, force })
}

/// `F12.9` / `F12.2`.
fn f12(x: f64, d: usize) -> String {
    format!("{x:12.d$}")
}

impl LinearFormsAssembly {
    /// `TestElement(Solver, ecode, P, tol)`.
    fn test_element(&mut self, code: u16, p: i32, serendipity: bool, tol: f64) -> Result<usize, SolverError> {
        let etype = ElementType(code);
        let n = n_nodes(code);
        let xyz: Vec<[f64; 3]> = (0..n).map(|k| ref_p_node(code, k)).collect::<Result<_, _>>()?;
        let scalar = PElementBasis::new(single_element_spec(code, p, serendipity, true)?);
        let vector = PElementBasis::new(single_element_spec(code, p, serendipity, false)?);
        let nd = vector.spec.n_basis().map_err(fatal)?;
        if scalar.spec.n_basis().map_err(fatal)? != nd {
            return Err(fatal(format!("element {code}: the scalar and vector bases differ in size")));
        }
        let ip = single_element_rule(code, p)?;
        let load = vec![1.0; n];

        // Warmup, then NREP timed evaluations of each.
        let mut a = local_matrix(&scalar, etype, &xyz, &ip, &load, nd)?;
        let t0 = Instant::now();
        for _ in 0..NREP {
            a = local_matrix(&scalar, etype, &xyz, &ip, &load, nd)?;
        }
        let t_tot = t0.elapsed().as_secs_f64();
        let mut b = local_matrix_vec(&vector, etype, &xyz, &ip, &load, nd)?;
        let t0 = Instant::now();
        for _ in 0..NREP {
            b = local_matrix_vec(&vector, etype, &xyz, &ip, &load, nd)?;
        }
        let t_tot_vec = t0.elapsed().as_secs_f64();

        // TestLocalMatrix, TestLocalForce.
        let mut nerror = 0;
        for j in 0..nd {
            for i in 0..nd {
                let (s1, s2) = (a.stiff[i * nd + j], b.stiff[i * nd + j]);
                if (s1 - s2).abs() >= tol {
                    nerror += 1;
                    if self.sd_copy {
                        self.stiff_lines += 1;
                        if self.stiff_lines <= 100 {
                            println!(" STIFF:{:>12}{:>12}{}{}", i + 1, j + 1, list_real(s1), list_real(s2));
                        }
                    }
                }
            }
        }
        for i in 0..nd {
            let (f1, f2) = (a.force[i], b.force[i]);
            if (f1 - f2).abs() >= tol {
                nerror += 1;
                self.force_lines += 1;
                if !self.sd_copy || self.force_lines <= 100 {
                    println!(" FORCE:{:>12}{}{}", i + 1, list_real(f1), list_real(f2));
                }
            }
        }

        // PrintTestData.
        println!("Element type={code}");
        println!("Element polynomial degree={p}");
        println!("Active P element=T");
        println!("Element number of nodes={n}");
        println!("Element number of nonnodal dofs={}", nd - n);
        // Bubbles in the global system: none left for static condensation.
        println!("Element number of bubble dofs for static condensation=0");
        println!("Number of Gauss points={}", ip.len());
        println!("Nodal basis, number of local matrix evaluations={NREP}");
        println!("Nodal  basis, local matrix assembly t(s):{}", f12(t_tot, 9));
        println!("Nodal  basis, local matrix evaluations/sec:{}", f12(NREP as f64 / t_tot, 2));
        println!("Vector basis, number of local matrix evaluations={NREP}");
        println!("Vector basis, local matrix assembly t(s):{}", f12(t_tot_vec, 9));
        println!("Vector basis, local matrix evaluations/sec:{}", f12(NREP as f64 / t_tot_vec, 2));
        Ok(nerror)
    }
}

impl Solver for LinearFormsAssembly {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if ctx.params().logical("bubbles in global system") == Some(false) {
            return Err(SolverError::Unsupported(format!("{CALLER}: Bubbles in Global System = False (static condensation)")));
        }
        let float_p = ctx.creal(ctx.params(), "p")?.unwrap_or(6.0);
        // NINT
        let p = float_p.round();
        if !(1.0..=i32::MAX as f64).contains(&p) {
            return Err(fatal(format!("P = {float_p} is not a polynomial degree")));
        }
        let p = p as i32;
        // AllocatePDefinitions: `Serendipity P Elements`, by default on.
        let serendipity = ctx.simulation_params().logical("serendipity p elements").unwrap_or(true);
        let (tol1d, tol2d, tol3d) = (1e-12, 1e-12, 1e-12);
        let mut tests: Vec<(u16, f64, &str)> = vec![
            (202, tol1d, "Line"),
            (303, tol2d, "Triangle"),
            (404, tol2d, "Quad"),
            (504, tol3d, "Tetra"),
        ];
        if !self.sd_copy {
            tests.push((605, tol3d * 10.0, "Pyramid"));
        }
        tests.push((706, tol3d, "Wedge"));
        tests.push((808, tol3d, "Brick"));
        let mut nerror = 0usize;
        for (code, tol, name) in tests {
            let netest = self.test_element(code, p, serendipity, tol)?;
            if netest != 0 {
                ctx.warn(CALLER, &format!("{name} element contained errors"));
            }
            nerror += netest;
        }

        // Solver % Variable % Norm = Values = 1 + nerror.
        let value = (1 + nerror) as f64;
        let sid = ctx.solver_id();
        let id = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.id == sid)
            .and_then(|s| s.variable)
            .ok_or_else(|| fatal("solver has no variable"))?;
        let v = ctx.sim.vars.by_id_mut(id);
        v.values.iter_mut().for_each(|x| *x = value);
        v.conv.norm = value;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The dof counts of the golden run's `PrintTestData` at P = 4.
    #[test]
    fn single_element_dofs_match_the_fortran_counts() {
        let full = [(202, 3), (303, 12), (404, 21), (504, 31), (605, 49), (706, 69), (808, 117)];
        for (code, nonnodal) in full {
            let s = single_element_spec(code, 4, false, false).expect("spec");
            assert_eq!(s.n_basis().expect("n") - n_nodes(code), nonnodal, "{code}");
        }
        let sd = [(404, 13), (706, 36), (808, 42)];
        for (code, nonnodal) in sd {
            let s = single_element_spec(code, 4, true, false).expect("spec");
            assert_eq!(s.n_basis().expect("n") - n_nodes(code), nonnodal, "{code}");
        }
    }

    #[test]
    fn single_element_rules_match_the_fortran_point_counts() {
        for (code, p, np) in [(202, 4, 5), (303, 3, 12), (404, 2, 9), (504, 2, 24), (605, 3, 80), (706, 1, 7), (808, 2, 27)] {
            assert_eq!(single_element_rule(code, p).expect("rule").len(), np, "{code} p {p}");
        }
    }

    #[test]
    fn both_assemblies_agree_on_the_p3_triangle() {
        let code = 303;
        let xyz: Vec<[f64; 3]> = (0..3).map(|k| ref_p_node(code, k).expect("node")).collect();
        let s = PElementBasis::new(single_element_spec(code, 3, true, true).expect("spec"));
        let v = PElementBasis::new(single_element_spec(code, 3, true, false).expect("spec"));
        let nd = v.spec.n_basis().expect("n");
        let ip = single_element_rule(code, 3).expect("rule");
        let a = local_matrix(&s, ElementType(code), &xyz, &ip, &[1.0; 3], nd).expect("scalar");
        let b = local_matrix_vec(&v, ElementType(code), &xyz, &ip, &[1.0; 3], nd).expect("vector");
        for (x, y) in a.stiff.iter().zip(&b.stiff).chain(a.force.iter().zip(&b.force)) {
            assert!((x - y).abs() < 1e-12, "{x} {y}");
        }
    }
}
