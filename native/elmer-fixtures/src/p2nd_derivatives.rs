//! `P2ndDerivatives/P2ndDerivativesTest.f90` (and its `SD_` copy): a unit
//! test of the p basis' derivatives as a solver. For each active element,
//! on its reference element's nodal coordinates (`NodeU/V/W`, the p dofs'
//! coordinates zero): the L2 projections of the complete polynomial of
//! degree `qp` (the element's p) and of the basis' first derivatives are
//! formed on `GaussPoints(Element)`; then at each point the projection's
//! value, first and second derivatives (`ElementInfo(.., ddBasisddx,
//! .TRUE.)`) and the derivatives of the projected first derivatives are
//! checked against the polynomial (`CheckValue`, relative tolerances), and
//! the projected derivatives against `ddBasisddx` (1e-8). A failed check
//! stops the run, as the Fortran's `STOP`.
//!
//! The test is rounding-chaotic: on the p:8 tetrahedron (165 dofs, 810
//! points) the L2 projection goes through `InvertMatrix` of a badly
//! conditioned 165x165 mass matrix, and pristine's release build passes the
//! 1e-8 check at 6.24e-9 (its debug build at 4.60e-9). The port is
//! therefore bit-faithful to the release build where it matters: the p
//! reference nodes, the scalar `ElementInfo` basis with analytic second
//! derivatives (`elmer-fe-hp`, for 202, 303, 404 and 504), `FORCE`
//! accumulated term by term and `MATMUL` as the release build inlines it.
//! On those element types every intermediate (`STIFF`, its inverse,
//! `MATMUL(STIFF, FORCE)`, `ddBasisddx`, `ddxFromNodaldx`) and the 6.24e-9
//! equal the golden's bit for bit; the wedge and brick keep H1Basis values
//! and numerically differentiated second derivatives, ~1e-10 from the bar's
//! 1e-8.

use elmer_core::{BasisEval, ElemId, ParamMap, Params};
use elmer_pdofs::PDofsBackend;
use elmer_solver::{DofsBackend, Solver, SolverCtx, SolverDofs, SolverError};

const CALLER: &str = "TestSolver";

/// The checks of one copy of the test.
struct Variant {
    /// The complete polynomial on the line, quad and brick too (`sq`); else
    /// `i+j+k <= qp` everywhere.
    tensor_on_squares: bool,
    /// `ddxFromNodaldx` against `ddBasisddx` skipped on the pyramid and the
    /// wedge (`GetElementFamily()/=6 .AND. GetElementFamily()/=7`).
    skip_ddx_pyramid_wedge: bool,
    /// `CheckValue` returns on `ABS(f1) < 1.d-10` (else on `ABS(f1-f2) < 1.d-12`).
    skip_small_f1: bool,
    /// The tolerances of `fx`, of the first and of the second derivatives,
    /// and of the derivatives of the projected first derivatives (if checked).
    tol: (f64, f64, f64, Option<f64>),
}

/// `SD_P2ndDerivatives/P2ndDerivativesTest.f90`.
const SD: Variant = Variant { tensor_on_squares: false, skip_ddx_pyramid_wedge: false, skip_small_f1: false, tol: (1.0e-8, 4.0e-7, 5.0e-7, Some(7.5e-7)) };

/// `P2ndDerivatives/P2ndDerivativesTest.f90`.
const P2ND: Variant = Variant { tensor_on_squares: true, skip_ddx_pyramid_wedge: true, skip_small_f1: true, tol: (1.0e-7, 2.5e-7, 2.0e-5, None) };

/// The `SD_P2ndDerivatives` copy.
pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TestSolver { layout: None, v: &SD }))
}

/// The `P2ndDerivatives` copy.
pub fn factory_p2nd(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(TestSolver { layout: None, v: &P2ND }))
}

/// The solver has no variable (`No Matrix`), so it lays its p dofs out
/// itself, as `elmer-pdofs` would for its section.
struct TestSolver {
    layout: Option<Box<dyn SolverDofs>>,
    v: &'static Variant,
}

/// `Element % Type % NodeU/V/W` while a p solver runs: `SwapRefElemNodes(.TRUE.)`
/// (MainUtils.F90) puts the p reference nodes of `GetRefPElementNodes`
/// (PElementMaps.F90) there.
fn ref_p_node(code: u16, k: usize) -> Result<[f64; 3], SolverError> {
    let s3 = 3.0f64.sqrt();
    let nodes: &[[f64; 3]] = match code / 100 {
        2 => &[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        3 => &[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, s3, 0.0]],
        4 => &[[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
        5 => &[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, s3, 0.0], [0.0, 1.0 / s3, 2.0 * (2.0f64 / 3.0).sqrt()]],
        6 => &[[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 2.0f64.sqrt()]],
        7 => &[[-1.0, 0.0, -1.0], [1.0, 0.0, -1.0], [0.0, s3, -1.0], [-1.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, s3, 1.0]],
        8 => &[
            [-1.0, -1.0, -1.0],
            [1.0, -1.0, -1.0],
            [1.0, 1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
            [1.0, -1.0, 1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, 1.0],
        ],
        _ => return Err(SolverError::fatal("GetRefPElementNodes", format!("Unknown element type: {code}"))),
    };
    // Higher-order nodes stay zero, as the U = V = W = 0 start.
    Ok(nodes.get(k).copied().unwrap_or([0.0; 3]))
}

/// `CheckValue(f1, f2, eps, str)`.
fn check(v: &Variant, f1: f64, f2: f64, eps: f64, what: &str) -> Result<(), SolverError> {
    if (v.skip_small_f1 && f1.abs() < 1.0e-10) || (!v.skip_small_f1 && (f1 - f2).abs() < 1.0e-12) {
        return Ok(());
    }
    // `REAL :: scal`: single precision.
    let scal = f1.abs().max(f2.abs()) as f32 as f64;
    if (f1 - f2).abs() > scal * eps {
        return Err(SolverError::fatal(CALLER, format!("{what} : {f1} {f2} {} > {}", (f1 - f2).abs(), scal * eps)));
    }
    Ok(())
}

/// `x**n` with a variable integer `n`: gfortran calls libgcc's `__powidf2`
/// (square and multiply), in the debug and the release build alike.
fn powi(x: f64, n: u32) -> f64 {
    let mut n = n;
    let mut x = x;
    let mut y = if n % 2 == 1 { x } else { 1.0 };
    loop {
        n >>= 1;
        if n == 0 {
            return y;
        }
        x *= x;
        if n % 2 == 1 {
            y *= x;
        }
    }
}

/// `MATMUL(A, b)` of an `n`x`n` column-major `A` and a vector as the
/// release build (gfortran `-O3`) inlines it: column by column into the
/// zeroed result, `dest(x) = dest(x) + a(x,k)*b(k)` unfused. (The debug
/// build calls libgfortran's `matmul_r8`, whose AVX2 kernel fuses them.)
fn matvec(a: &[f64], b: impl Fn(usize) -> f64, n: usize) -> Vec<f64> {
    let mut dest = vec![0.0f64; n];
    for k in 0..n {
        let bk = b(k);
        for (x, d) in dest.iter_mut().enumerate() {
            *d += a[x + k * n] * bk;
        }
    }
    dest
}

/// The complete polynomial `sum x^i y^j z^k, i+j+k <= qp` of an `edim`
/// element (every `i, j, k <= qp` if `tensor`) with its gradient and second
/// derivatives.
fn poly(edim: usize, qp: i32, tensor: bool, x: f64, y: f64, z: f64) -> (f64, [f64; 3], [[f64; 3]; 3]) {
    let mut fx = 0.0;
    let mut d = [0.0f64; 3];
    let mut dd = [[0.0f64; 3]; 3];
    let pw = |b: f64, e: i32| if e < 0 { 0.0 } else { powi(b, e as u32) };
    let (jmax, kmax) = match edim {
        1 => (0, 0),
        2 => (qp, 0),
        _ => (qp, qp),
    };
    for i in 0..=qp {
        for j in 0..=jmax {
            for k in 0..=kmax {
                if !tensor && i + j + k > qp {
                    continue;
                }
                let (fi, fj, fk) = (i as f64, j as f64, k as f64);
                fx += pw(x, i) * pw(y, j) * pw(z, k);
                if i > 0 {
                    d[0] += fi * pw(x, i - 1) * pw(y, j) * pw(z, k);
                }
                if j > 0 {
                    d[1] += pw(x, i) * fj * pw(y, j - 1) * pw(z, k);
                }
                if k > 0 {
                    d[2] += pw(x, i) * pw(y, j) * fk * pw(z, k - 1);
                }
                if i > 1 {
                    dd[0][0] += fi * (fi - 1.0) * pw(x, i - 2) * pw(y, j) * pw(z, k);
                }
                if i > 0 && j > 0 {
                    dd[0][1] += fi * pw(x, i - 1) * fj * pw(y, j - 1) * pw(z, k);
                }
                if i > 0 && k > 0 {
                    dd[0][2] += fi * pw(x, i - 1) * pw(y, j) * fk * pw(z, k - 1);
                }
                if j > 1 {
                    dd[1][1] += pw(x, i) * fj * (fj - 1.0) * pw(y, j - 2) * pw(z, k);
                }
                if j > 0 && k > 0 {
                    dd[1][2] += pw(x, i) * fj * pw(y, j - 1) * fk * pw(z, k - 1);
                }
                if k > 1 {
                    dd[2][2] += pw(x, i) * pw(y, j) * fk * (fk - 1.0) * pw(z, k - 2);
                }
            }
        }
    }
    (fx, d, dd)
}

impl Solver for TestSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let active: Vec<ElemId> = ctx.active_elements().collect();
        let layout = PDofsBackend::new()
            .for_solver(ctx.mesh, &ctx.sim.model, ctx.params(), &active, 1)
            .ok_or_else(|| SolverError::Unsupported(format!("{CALLER}: element definition without p dofs")))??;
        self.layout = Some(layout);
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let d = self.layout.as_deref().ok_or_else(|| SolverError::Unsupported(format!("{CALLER}: without p elements")))?;
        // `MAXVAL(Solver % Def_Dofs(:,1,6))`: the p of the definition.
        let qp: i32 = ctx
            .params()
            .string("element")
            .and_then(|e| e.trim().strip_prefix("p:").and_then(|p| p.trim().parse().ok()))
            .ok_or_else(|| SolverError::Unsupported(format!("{CALLER}: an Element other than p:<n>")))?;
        println!(" Testing 2nd derivatives with p({qp})...");
        let active: Vec<ElemId> = ctx.active_elements().collect();
        let mut line = String::new();
        let mut slots = Vec::new();
        let mut ev = BasisEval::default();
        // A failed check stops the run after the elements started so far,
        // as the Fortran's `WRITE(*,'(A)',ADVANCE='NO')` before its `STOP`.
        let run = || -> Result<(), SolverError> {
            for e in active {
                let el = ctx.mesh.element(e);
                let code = el.etype.0;
                line.push_str(&format!("({code})..."));
                let edim = match code / 100 {
                    2 => 1,
                    3 | 4 => 2,
                    _ => 3,
                };
                let v = self.v;
                // `sq = i==202 .or. i==404 .or. i==808`.
                let tensor = v.tensor_on_squares && matches!(code, 202 | 404 | 808);
                let check_ddx = !(v.skip_ddx_pyramid_wedge && matches!(code / 100, 6 | 7));
                d.element_slots(e, &mut slots);
                let nd = slots.len();
                let nodes = d.element_nodes(e);

                // Nodes % x(1:n) = NodeU (in the element's node order), the rest zero.
                let mut xyz = vec![[0.0f64; 3]; nd];
                for (i, k) in nodes.iter().enumerate() {
                    let pos = el.nodes.iter().position(|m| m == k).ok_or_else(|| SolverError::fatal(CALLER, "node order"))?;
                    let r = ref_p_node(code, pos)?;
                    xyz[i] = [r[0], if edim > 1 { r[1] } else { 0.0 }, if edim > 2 { r[2] } else { 0.0 }];
                }
                let basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                let mut stiff = vec![0.0f64; nd * nd];
                let mut force = vec![0.0f64; nd];
                let mut dnodal = vec![[0.0f64; 3]; nd * nd];
                for qpt in rule.iter() {
                    basis.eval(el.etype, &xyz, qpt.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let w = qpt.weight * ev.det_j;
                    let at = |c: usize| (0..nd).fold(0.0, |a, i| a + xyz[i][c] * ev.basis[i]);
                    let (x, y, z) = (at(0), at(1), at(2));
                    for p in 0..nd {
                        for q in 0..nd {
                            stiff[p + q * nd] += w * ev.basis[p] * ev.basis[q];
                            for c in 0..3 {
                                dnodal[p * nd + q][c] += w * ev.dbasis_dx[p][c] * ev.basis[q];
                            }
                        }
                        // Force(p) + s*detJ*Basis(p)*(x**i*y**j*z**k), term by term.
                        for i in 0..=qp {
                            for j in 0..=if edim > 1 { qp } else { 0 } {
                                for k in 0..=if edim > 2 { qp } else { 0 } {
                                    if !tensor && i + j + k > qp {
                                        continue;
                                    }
                                    let t = match edim {
                                        1 => powi(x, i as u32),
                                        2 => powi(x, i as u32) * powi(y, j as u32),
                                        _ => powi(x, i as u32) * powi(y, j as u32) * powi(z, k as u32),
                                    };
                                    force[p] += w * ev.basis[p] * t;
                                }
                            }
                        }
                    }
                }
                // InvertMatrix (LinearAlgebra.F90), STIFF(p, q) at p + q*nd.
                elmer_fe::invert_matrix(&mut stiff, nd).ok_or_else(|| SolverError::fatal("InvertMatrix", "singular matrix"))?;
                let f = matvec(&stiff, |j| force[j], nd);
                // dx(i, :, c) = STIFF^-1 dNodal(i, :, c).
                let mut dxp = vec![[0.0f64; 3]; nd * nd];
                for i in 0..nd {
                    for c in 0..3 {
                        let col = matvec(&stiff, |q| dnodal[i * nd + q][c], nd);
                        for r in 0..nd {
                            dxp[i * nd + r][c] = col[r];
                        }
                    }
                }
                for qpt in rule.iter() {
                    basis.eval(el.etype, &xyz, qpt.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let ddb = basis.second_derivatives(el.etype, &xyz, qpt.uvw).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let at = |c: usize| (0..nd).fold(0.0, |a, i| a + ev.basis[i] * xyz[i][c]);
                    let (x, y, z) = (at(0), at(1), at(2));
                    for i in 0..nd {
                        let mut from = [[0.0f64; 3]; 3];
                        for j in 0..3 {
                            for k in 0..3 {
                                from[j][k] = (0..nd).fold(0.0, |a, r| a + dxp[i * nd + r][j] * ev.dbasis_dx[r][k]);
                            }
                        }
                        let mx = (0..3).flat_map(|j| (0..3).map(move |k| (j, k))).map(|(j, k)| (from[j][k] - ddb[i][j][k]).abs()).fold(0.0, f64::max);
                        if check_ddx && mx > 1.0e-8 {
                            return Err(SolverError::fatal(
                                CALLER,
                                format!("ddx did not match (element {code}, function {} of {nd}, {} points): {:?} vs {:?}", i + 1, rule.len(), from, ddb[i]),
                            ));
                        }
                    }
                    let (fx, diff, ddiff) = poly(edim, qp, tensor, x, y, z);
                    let (tf, td, tdd, tdf) = v.tol;
                    let sum = |g: &dyn Fn(usize) -> f64| (0..nd).fold(0.0, |a, i| a + g(i) * f[i]);
                    check(v, fx, sum(&|i| ev.basis[i]), tf, "fx")?;
                    for (c, name) in ["dx", "dy", "dz"].iter().enumerate() {
                        check(v, diff[c], sum(&|i| ev.dbasis_dx[i][c]), td, name)?;
                    }
                    for (a, b, name, fname) in [(0, 0, "dxx", "dfxx"), (0, 1, "dxy", "dfxy"), (0, 2, "dxz", "dfxz"), (1, 1, "dyy", "dfyy"), (1, 2, "dyz", "dfyz"), (2, 2, "dzz", "dfzz")] {
                        check(v, ddiff[a][b], sum(&|i| ddb[i][a][b]), tdd, name)?;
                        if let Some(tdf) = tdf {
                            let from = |i: usize| (0..nd).fold(0.0, |acc, r| acc + dxp[i * nd + r][a] * ev.dbasis_dx[r][b]);
                            check(v, ddiff[a][b], sum(&from), tdf, fname)?;
                        }
                    }
                }
                line.push_str("PASSED ");
            }
            Ok(())
        };
        let res = run();
        println!("{line}");
        res?;
        println!();
        Ok(())
    }
}
