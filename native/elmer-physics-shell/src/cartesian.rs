//! `ShellLocalMatrixCartesian` (ShellSolver.F90:6921) and
//! `SolveNodesVariables` (:7661): the Cartesian components formulation that
//! ShellSolver switches to when the solver section has a p element
//! definition. The unknowns are the global Cartesian components of the
//! displacement and of the director derivative (six fields); the element
//! map is the isoparametric p approximation of the lines-of-curvature patch
//! (the `L2` projection of the 416 geometry element onto the p basis) and the
//! surface basis comes from the patch's Taylor polynomial, as in the nodal
//! kernel. With `Skip Surface Reconstruction` the mesh is the parameter
//! domain itself and the basis is `SurfaceBasis`'s sphere, cylinder or
//! plane ([`chart_basis`]).
//!
//! Ported: `Variable DOFs = 6` without the `3D Material Law`, `Large
//! Deflection` with `Nonlinear Bending Strains` and the `Normal Pressure`
//! load (the follower load of the deformed normal under large deflection).
//!
//! The release build's `MATMUL`s are reproduced where the sizes make
//! gfortran call libgfortran (`a_rows * a_cols * b_cols > 30**3`, its
//! `-finline-matmul-limit`): on the AMD machine of the golden runs that is
//! the `avx128_fma3` variant, whose dot-product branch (a transposed first
//! argument, `StrainEnergyDensity`) and blocked branch (a contiguous first
//! argument, the transverse shear over the thickness) are modelled in
//! [`lib_dot`] and [`lib_blocked_k2`]. Smaller products are the inlined
//! sequential sums.

use elmer_core::{BasisEval, ElementBasis, ElementType, QuadPoint};

use crate::geom::{cross, dot, geometry_basis, surface_basis, Frame, MAX_PATCH_NODES};
use crate::kernel::{elasticity, M};
use crate::ShellError;

/// gfortran's `-finline-matmul-limit` (30): `MATMUL(A, B)` of runtime
/// sizes is inlined when `SIZE(A,1) * SIZE(A,2) * SIZE(B,2) <= 30**3`,
/// computed in default real.
fn inlined(a1: usize, a2: usize, b2: usize) -> bool {
    (a1 as f32 * a2 as f32) * b2 as f32 <= 2.7e4_f32
}

/// One entry `SUM over l of a(l) * b(l)` of libgfortran's `matmul_r8`
/// (`avx128_fma3`) dot-product loop, as the compiler vectorizes it: a main
/// loop of 16 terms per iteration into eight 2-lane accumulators (fused
/// multiply-add), then fresh accumulators for one chunk each of 8, 4 and 2
/// terms, the accumulators folded lane by lane in that order, the two lanes
/// added, and the terms left over one by one with a fused multiply-add.
pub(crate) fn lib_dot(k: usize, term: impl Fn(usize) -> (f64, f64)) -> f64 {
    const MAIN: usize = 16;
    let mut lanes: Vec<[f64; 2]> = Vec::with_capacity(MAIN / 2 + 7);
    let mut l = 0;
    if k >= MAIN {
        let mut main = [[0.0f64; 2]; MAIN / 2];
        while l + MAIN <= k {
            for x in 0..MAIN {
                let (a, b) = term(l + x);
                let v = &mut main[x / 2][x % 2];
                *v = a.mul_add(b, *v);
            }
            l += MAIN;
        }
        lanes.extend_from_slice(&main);
    }
    let mut size = MAIN / 2;
    while size >= 2 {
        if l + size <= k {
            let mut chunk = vec![[0.0f64; 2]; size / 2];
            for x in 0..size {
                let (a, b) = term(l + x);
                let v = &mut chunk[x / 2][x % 2];
                *v = a.mul_add(b, *v);
            }
            lanes.extend_from_slice(&chunk);
            l += size;
        }
        size /= 2;
    }
    let mut s = match lanes.split_first() {
        Some((first, rest)) => {
            let mut acc = *first;
            for v in rest {
                acc[0] += v[0];
                acc[1] += v[1];
            }
            acc[0] + acc[1]
        }
        None => 0.0,
    };
    for x in l..k {
        let (a, b) = term(x);
        s = a.mul_add(b, s);
    }
    s
}

/// Entry `(i, j)` (0-based) of libgfortran's blocked `matmul_r8`
/// (`avx128_fma3`) for an inner dimension of two and an `n x n` result:
/// inside the 4 x 4 register blocks the sum is fused, `a1*b1 + a2*b2` with
/// one rounding of the second product, except in the first two rows of a
/// block's first column, which the vectorized kernel adds as two rounded
/// products; the remainder rows and columns add two rounded products.
fn lib_blocked_k2(n: usize, i: usize, j: usize, a: [f64; 2], b: [f64; 2]) -> f64 {
    let core = n / 4 * 4;
    if i < core && j < core && !(i % 4 < 2 && j.is_multiple_of(4)) {
        a[1].mul_add(b[1], a[0] * b[0])
    } else {
        a[0] * b[0] + a[1] * b[1]
    }
}

/// `StrainEnergyDensity( Stiff, C, B, m, n, s )` (SolidMechanicsUtils):
/// `Stiff(1:n,1:n) += s * MATMUL( TRANSPOSE(B(1:m,1:n)), MATMUL(C(1:m,1:m),
/// B(1:m,1:n)) )`. `b` holds the rows of `B`, `stiff` is row-major `n x n`.
fn strain_energy_density(stiff: &mut [f64], c: &[[f64; 4]; 4], b: &[Vec<f64>], m: usize, n: usize, s: f64) {
    // The inner product, inlined (m * m * n is small).
    let mut t = vec![vec![0.0f64; n]; m];
    for i in 0..m {
        for j in 0..n {
            let mut acc = 0.0;
            for k in 0..m {
                acc += c[i][k] * b[k][j];
            }
            t[i][j] = acc;
        }
    }
    let inline = inlined(n, m, n);
    for i in 0..n {
        for j in 0..n {
            let r = if inline {
                let mut acc = 0.0;
                for k in 0..m {
                    acc += b[k][i] * t[k][j];
                }
                acc
            } else {
                lib_dot(m, |k| (b[k][i], t[k][j]))
            };
            stiff[i * n + j] += s * r;
        }
    }
}

/// `MATMUL( A(1:r,1:n), x(1:n) )`, inlined: sequential sums.
fn matvec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter().map(|row| dot(row, x)).collect()
}

/// `SolveNodesVariables( Element, Nodes, nd, GElement, PatchNodes )` for a
/// p element on a quadrilateral background element: the corners are the
/// patch nodes, the other p coefficients of the patch coordinates come from
/// the `L2` projection of the 416 geometry element onto the p basis
/// (`LUSolve`). Returns `Nodes % x, y, z` (`z = 0`) over the `nd` dofs.
pub(crate) fn solve_nodes_variables(
    patch: &[[f64; 2]; MAX_PATCH_NODES],
    etype: ElementType,
    n: usize,
    nd: usize,
    basis: &dyn ElementBasis,
    rule: &[QuadPoint],
) -> Result<Vec<[f64; 3]>, ShellError> {
    let mut nodes = vec![[0.0f64; 3]; nd];
    for i in 0..n {
        nodes[i] = [patch[i][0], patch[i][1], 0.0];
    }
    if nd <= n {
        return Ok(nodes);
    }
    // The basis values do not depend on the nodes (`Nodes` is a dummy).
    let mut ev = BasisEval::default();
    let mut pbasis = Vec::with_capacity(rule.len());
    let mut gbasis = Vec::with_capacity(rule.len());
    for qp in rule {
        basis
            .eval(etype, &nodes, qp.uvw, &mut ev)
            .map_err(|m| ShellError::Fatal(format!("ElementInfo: {m}")))?;
        if ev.basis.len() < nd {
            return Err(ShellError::Fatal(format!(
                "ElementInfo gave {} basis functions for {nd} dofs",
                ev.basis.len()
            )));
        }
        pbasis.push(ev.basis[..nd].to_vec());
        gbasis.push(geometry_basis(qp.uvw[0], qp.uvw[1])?);
    }
    for k in 0..2 {
        // STIFF(i,j), column-major for LUDecomp.
        let mut stiff = vec![0.0f64; nd * nd];
        let mut force = vec![0.0f64; nd];
        for (t, qp) in rule.iter().enumerate() {
            let s = qp.weight;
            let pb = &pbasis[t];
            for i in 0..nd {
                for j in 0..nd {
                    stiff[i + j * nd] += s * pb[i] * pb[j];
                }
            }
            let mut yk = 0.0;
            for l in 0..MAX_PATCH_NODES {
                yk += patch[l][k] * gbasis[t][l];
            }
            for i in 0..nd {
                force[i] += s * yk * pb[i];
            }
        }
        let mut pivot = vec![0usize; nd];
        elmer_fe::lu_decomp(&mut stiff, nd, &mut pivot)
            .ok_or_else(|| ShellError::Fatal("LUDecomp: Matrix is singular.".into()))?;
        elmer_fe::lu_solve_pivot(&stiff, nd, &mut force, &pivot);
        for i in 0..nd {
            nodes[i][k] = force[i];
        }
    }
    Ok(nodes)
}

/// Where the surface basis comes from.
#[derive(Clone, Copy)]
pub(crate) enum Surface<'a> {
    /// The reconstructed surface: the element's lines-of-curvature patch
    /// (`SurfaceBasisVectors`).
    Patch(&'a Frame),
    /// `Skip Surface Reconstruction`: the chart of `SurfaceBasis` over the
    /// mesh coordinates, with the body's `Spherical Body` and `Cylindrical
    /// Body`, and the solver's `Benchmark Problem` (the hard-coded load of
    /// the cylinder).
    Chart {
        spherical: bool,
        cylindrical: bool,
        benchmark: bool,
    },
}

/// `SurfaceBasis( y1, y2, A, K1, K2, Spherical, Cylindrical )`
/// (ShellSolver.F90:6834): the columns of `A` and the principal
/// curvatures.
pub(crate) fn chart_basis(y1: f64, y2: f64, spherical: bool, cylindrical: bool) -> ([[f64; 3]; 3], f64, f64) {
    let mut a = [[0.0f64; 3]; 3];
    if spherical {
        let r = 10.0;
        a[0] = [-r * y2.cos() * y1.sin(), r * y2.cos() * y1.cos(), 0.0];
        a[1] = [-r * y2.sin() * y1.cos(), -r * y2.sin() * y1.sin(), r * y2.cos()];
        a[2] = [y2.cos() * y1.cos(), y2.cos() * y1.sin(), y2.sin()];
        (a, -1.0 / r, -1.0 / r)
    } else if cylindrical {
        let r = 1.0;
        a[0] = [(y1 / r).cos(), 0.0, (y1 / r).sin()];
        a[1] = [0.0, 1.0, 0.0];
        a[2] = [-(y1 / r).sin(), 0.0, (y1 / r).cos()];
        (a, 1.0 / r, 0.0)
    } else {
        a[0][0] = 1.0;
        a[1][1] = 1.0;
        a[2][2] = 1.0;
        (a, 0.0, 0.0)
    }
}

/// The data of one element for [`shell_local_matrix_cartesian`].
pub(crate) struct CartesianInput<'a> {
    pub etype: ElementType,
    /// The background element's node count.
    pub n: usize,
    /// `nd`: the p dofs per component.
    pub nd: usize,
    /// `ElementInfo` of the p element.
    pub basis: &'a dyn ElementBasis,
    /// `GaussPoints( BGElement )`.
    pub rule: &'a [QuadPoint],
    /// `Nodes`: [`solve_nodes_variables`]'s patch coordinates of the p
    /// dofs, or the mesh nodes (`GetElementNodes`) on a chart.
    pub nodes: &'a [[f64; 3]],
    pub thickness: &'a [f64],
    pub poisson: &'a [f64],
    pub youngs: &'a [f64],
    /// `Normal Pressure` at the nodes, `None` without the keyword.
    pub pressure: Option<&'a [f64]>,
    /// `LocalSol(k, j)` at `local_sol[j * M + k]`.
    pub local_sol: &'a [f64],
    /// `MassAssembly`: the nodal `Density` and `Rayleigh Damping Alpha`.
    pub mass: Option<(&'a [f64], &'a [f64])>,
}

/// The local system: `Stiff` (row-major), `Force` and the load part
/// `RHSForce`.
pub(crate) struct CartesianOutput {
    pub stiff: Vec<f64>,
    pub force: Vec<f64>,
    pub rhs_force: Vec<f64>,
    /// `Mass` and `Damp` of `MassAssembly` (already in global components).
    pub mass: Option<(Vec<f64>, Vec<f64>)>,
}

/// `ShellLocalMatrixCartesian( BGElement, n, nd, 6, LocalSol, ... )` after
/// the reparametrization (`SkipBlending = .FALSE.`), without the 3D
/// material law.
pub(crate) fn shell_local_matrix_cartesian(
    surface: Surface<'_>,
    inp: &CartesianInput<'_>,
    large_deflection: bool,
    nonlinear_bending: bool,
) -> Result<CartesianOutput, ShellError> {
    let (n, nd) = (inp.n, inp.nd);
    let dofs = M * nd;
    let mut stiff = vec![0.0f64; dofs * dofs];
    let mut force = vec![0.0f64; dofs];
    let mut rhs_force = vec![0.0f64; dofs];
    let mut mass = inp.mass.map(|_| (vec![0.0f64; dofs * dofs], vec![0.0f64; dofs * dofs]));
    let mut ev = BasisEval::default();
    let sum_n = |a: &[f64], b: &[f64]| {
        let mut s = 0.0;
        for i in 0..n {
            s += a[i] * b[i];
        }
        s
    };
    for qp in inp.rule {
        inp.basis
            .eval(inp.etype, inp.nodes, qp.uvw, &mut ev)
            .map_err(|e| ShellError::Fatal(format!("ElementInfo: {e}")))?;
        if ev.basis.len() < nd {
            return Err(ShellError::Fatal(format!(
                "ElementInfo gave {} basis functions for {nd} dofs",
                ev.basis.len()
            )));
        }
        let basis = &ev.basis[..nd];
        let h = sum_n(inp.thickness, basis);
        let mut traction = inp.pressure.map(|p| sum_n(p, basis));
        let (a, a11, a22, sqrt_det_a, k1, k2) = match surface {
            Surface::Chart {
                spherical,
                cylindrical,
                benchmark,
            } => {
                // y1 = SUM( Nodes % x(1:n) * Basis(1:n) )
                let mut y1 = 0.0;
                let mut y2 = 0.0;
                for i in 0..n {
                    y1 += inp.nodes[i][0] * basis[i];
                }
                for i in 0..n {
                    y2 += inp.nodes[i][1] * basis[i];
                }
                let (a, k1, k2) = chart_basis(y1, y2, spherical, cylindrical);
                let a11 = dot(&a[0], &a[0]);
                let a22 = dot(&a[1], &a[1]);
                if cylindrical && benchmark {
                    traction = Some(h * h * h * 1.0e5 * (2.0 * y1).cos());
                }
                (a, a11, a22, (a11 * a22).sqrt(), k1, k2)
            }
            Surface::Patch(frame) => {
                let mut y1 = 0.0;
                let mut y2 = 0.0;
                for i in 0..nd {
                    y1 += inp.nodes[i][0] * basis[i];
                }
                for i in 0..nd {
                    y2 += inp.nodes[i][1] * basis[i];
                }
                let s = surface_basis(y1, y2, frame);
                ([s.a1, s.a2, s.a3], s.a11, s.a22, s.sqrt_det_a, s.b11 / s.a11, s.b22 / s.a22)
            }
        };
        let pt = Point {
            basis,
            db: &ev.dbasis_dx[..nd],
            det_j: ev.det_j,
            sq: qp.weight,
            a,
            a11,
            a22,
            sqrt_det_a,
            k1,
            k2,
            h,
            nu: sum_n(inp.poisson, basis),
            e: sum_n(inp.youngs, basis),
            traction,
        };
        add_point(&pt, inp.local_sol, large_deflection, nonlinear_bending, &mut stiff, &mut force, &mut rhs_force);
        if let (Some((rho, damping)), Some((mm, dd))) = (inp.mass, mass.as_mut()) {
            let data = crate::kernel::MassPoint {
                basis,
                h,
                rho: sum_n(rho, basis),
                damp: sum_n(damping, basis),
                a11,
                a22,
                sqrt_det_a,
                det_j: ev.det_j,
                sq: qp.weight,
            };
            data.add(mm, dd, false);
        }
    }
    Ok(CartesianOutput {
        stiff,
        force,
        rhs_force,
        mass,
    })
}

/// The data of one integration point: `ElementInfo`, the surface basis
/// (`SurfaceBasisVectors`) at the patch point and the interpolated
/// material.
pub(crate) struct Point<'a> {
    pub basis: &'a [f64],
    pub db: &'a [[f64; 3]],
    pub det_j: f64,
    pub sq: f64,
    /// `abasis1`, `abasis2`, `abasis3`.
    pub a: [[f64; 3]; 3],
    pub a11: f64,
    pub a22: f64,
    pub sqrt_det_a: f64,
    pub k1: f64,
    pub k2: f64,
    pub h: f64,
    pub nu: f64,
    pub e: f64,
    /// `NormalTraction` when `Normal Pressure` is given.
    pub traction: Option<f64>,
}

/// One pass of `ShellLocalMatrixCartesian`'s `QUADRATURELOOP`.
pub(crate) fn add_point(
    pt: &Point<'_>,
    local_sol: &[f64],
    ld: bool,
    nb: bool,
    stiff: &mut [f64],
    force: &mut [f64],
    rhs_force: &mut [f64],
) {
    let m = M;
    let nd = pt.basis.len();
    let dofs = m * nd;
    let csize = 4;
    let bsize = 3;
    let prev = &local_sol[..dofs];
    let idx = |r: usize, c: usize| r * dofs + c;
    // LocalSol(k, 1:nd)
    let sol = |k: usize, j: usize| local_sol[j * m + k];
    let zeros = || vec![vec![0.0f64; dofs]; 4];
    let (basis, db, det_j, sq) = (pt.basis, pt.db, pt.det_j, pt.sq);
    let (h, nu, e, k1, k2) = (pt.h, pt.nu, pt.e, pt.k1, pt.k2);
    let (a11, a22, sqrt_det_a) = (pt.a11, pt.a22, pt.sqrt_det_a);
    let mut bm = zeros();
    let mut bb = zeros();
    let mut bs = zeros();
    let mut nl_bm = zeros();
    let mut nl_bs = zeros();
    let mut nl_bb = zeros();
    {
        let a1n = a11.sqrt();
        let a2n = a22.sqrt();
        let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let ab = pt.a;
        let mut q = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                q[i][j] = dot(&ab[i], &unit[j]);
            }
        }
        let (cmat, gmat) = elasticity(a1n, a2n, e, nu);
        let gm = [[gmat[0][0], gmat[0][1], 0.0, 0.0], [gmat[1][0], gmat[1][1], 0.0, 0.0], [0.0; 4], [0.0; 4]];
        // nu/((1-nu)*a11), nu/((1-nu)*a22)
        let ca = nu / ((1.0 - nu) * a11);
        let cb = nu / ((1.0 - nu) * a22);

        // THE MEMBRANE STRAINS
        let weight = h * sqrt_det_a * det_j * sq;
        for p in 0..nd {
            for j in 0..3 {
                bm[0][p * m + j] = q[0][j] * db[p][0];
                bm[1][p * m + j] = q[1][j] * db[p][1];
                bm[2][p * m + j] = q[1][j] * db[p][0] + q[0][j] * db[p][1];
                bm[3][p * m + 3 + j] = -q[2][j] * basis[p];
            }
        }
        for c in 0..dofs {
            bm[3][c] = bm[3][c] + ca * bm[0][c] + cb * bm[1][c];
        }
        let mut strain = [0.0f64; 6];
        let mut stress = [0.0f64; 6];
        let mut prev_grad = [[0.0f64; 2]; 3];
        let mut prev_b = [0.0f64; 3];
        if ld {
            for i in 0..3 {
                for j in 0..2 {
                    let mut acc = 0.0;
                    for k in 0..nd {
                        acc += sol(i, k) * db[k][j];
                    }
                    prev_grad[i][j] = acc;
                }
            }
            for i in 0..3 {
                let mut acc = 0.0;
                for k in 0..nd {
                    acc += sol(3 + i, k) * basis[k];
                }
                prev_b[i] = acc;
            }
            for p in 0..nd {
                for j in 0..3 {
                    nl_bm[0][p * m + j] = prev_grad[j][0] * db[p][0];
                    nl_bm[1][p * m + j] = prev_grad[j][1] * db[p][1];
                    nl_bm[2][p * m + j] = prev_grad[j][1] * db[p][0] + prev_grad[j][0] * db[p][1];
                    nl_bm[3][p * m + 3 + j] = prev_b[j] * basis[p];
                }
            }
            for c in 0..dofs {
                nl_bm[3][c] = nl_bm[3][c] + ca * nl_bm[0][c] + cb * nl_bm[1][c];
            }
            let v = matvec(&nl_bm[..4], prev);
            for i in 0..4 {
                strain[i] = v[i] * 0.5;
            }
        }
        let v = matvec(&bm[..csize], prev);
        for i in 0..csize {
            strain[i] += v[i];
        }
        let bsum: Vec<Vec<f64>> = (0..4)
            .map(|r| (0..dofs).map(|c| bm[r][c] + nl_bm[r][c]).collect())
            .collect();
        strain_energy_density(stiff, &cmat, &bsum, csize, dofs, weight);
        for i in 0..csize {
            let mut acc = 0.0;
            for k in 0..csize {
                acc += cmat[i][k] * strain[k];
            }
            stress[i] = acc;
        }
        residual(force, &bsum[..csize], &stress[..csize], weight);
        if ld {
            let c1 = (stress[0] + ca * stress[3]) * weight;
            let c2 = (stress[1] + cb * stress[3]) * weight;
            let c3 = stress[2] * weight;
            let c4 = stress[3] * weight;
            for p in 0..nd {
                for k in 0..3 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = stiff[at]
                            + c1 * db[p][0] * db[qq][0]
                            + c2 * db[p][1] * db[qq][1]
                            + c3 * (db[p][0] * db[qq][1] + db[p][1] * db[qq][0]);
                    }
                }
            }
            for p in 0..nd {
                for k in 3..6 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = stiff[at] + c4 * basis[p] * basis[qq];
                    }
                }
            }
        }

        // THE TRANSVERSE SHEAR STRAINS
        for p in 0..nd {
            for r in 0..2 {
                bs[r][p * m + 3] = -q[r][0] * basis[p];
                bs[r][p * m + 4] = -q[r][1] * basis[p];
                bs[r][p * m + 5] = -q[r][2] * basis[p];
                bs[r][p * m] = q[2][0] * db[p][r];
                bs[r][p * m + 1] = q[2][1] * db[p][r];
                bs[r][p * m + 2] = q[2][2] * db[p][r];
            }
        }
        if ld {
            for p in 0..nd {
                for j in 0..3 {
                    nl_bs[0][p * m + j] = -prev_b[j] * db[p][0];
                    nl_bs[0][p * m + 3 + j] = -prev_grad[j][0] * basis[p];
                    nl_bs[1][p * m + j] = -prev_b[j] * db[p][1];
                    nl_bs[1][p * m + 3 + j] = -prev_grad[j][1] * basis[p];
                }
            }
            let v = matvec(&nl_bs[..2], prev);
            strain[4] = v[0] * 0.5;
            strain[5] = v[1] * 0.5;
        }
        let v = matvec(&bs[..2], prev);
        strain[4] += v[0];
        strain[5] += v[1];
        let bsum: Vec<Vec<f64>> = (0..4)
            .map(|r| (0..dofs).map(|c| bs[r][c] + nl_bs[r][c]).collect())
            .collect();
        strain_energy_density(stiff, &gm, &bsum, 2, dofs, weight);
        for i in 0..2 {
            let mut acc = 0.0;
            for k in 0..2 {
                acc += gmat[i][k] * strain[4 + k];
            }
            stress[4 + i] = acc;
        }
        residual(force, &bsum[..2], &stress[4..6], weight);
        if ld {
            let c1 = stress[4] * weight;
            let c2 = stress[5] * weight;
            for p in 0..nd {
                for k in 0..3 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + 3 + k);
                        stiff[at] = stiff[at] - c1 * db[p][0] * basis[qq] - c2 * db[p][1] * basis[qq];
                    }
                }
                for k in 0..3 {
                    let r = p * m + 3 + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = stiff[at] - c1 * basis[p] * db[qq][0] - c2 * basis[p] * db[qq][1];
                    }
                }
            }
        }

        // The transverse shear strains linear in the thickness coordinate.
        let weight = h * h / 12.0 * weight;
        for p in 0..nd {
            for r in 0..2 {
                bs[2 + r][p * m + 3] = q[2][0] * db[p][r];
                bs[2 + r][p * m + 4] = q[2][1] * db[p][r];
                bs[2 + r][p * m + 5] = q[2][2] * db[p][r];
            }
            for j in 0..3 {
                bs[2][p * m + j] = -k1 * q[2][j] * db[p][0];
                bs[3][p * m + j] = -k2 * q[2][j] * db[p][1];
            }
        }
        strain[0] = 0.0;
        strain[1] = 0.0;
        let mut prev_grad_b = [[0.0f64; 2]; 3];
        if ld && nb {
            for i in 0..3 {
                for j in 0..2 {
                    let mut acc = 0.0;
                    for k in 0..nd {
                        acc += sol(3 + i, k) * db[k][j];
                    }
                    prev_grad_b[i][j] = acc;
                }
            }
            for p in 0..nd {
                for j in 0..3 {
                    nl_bs[2][p * m + 3 + j] = -prev_b[j] * db[p][0] - prev_grad_b[j][0] * basis[p];
                    nl_bs[3][p * m + 3 + j] = -prev_b[j] * db[p][1] - prev_grad_b[j][1] * basis[p];
                }
            }
            for c in 0..dofs {
                nl_bs[2][c] = nl_bs[2][c] - k1 * nl_bs[0][c];
                nl_bs[3][c] = nl_bs[3][c] - k2 * nl_bs[1][c];
            }
            let v = matvec(&nl_bs[2..4], prev);
            strain[0] = v[0] * 0.5;
            strain[1] = v[1] * 0.5;
        }
        let v = matvec(&bs[2..4], prev);
        strain[0] += v[0];
        strain[1] += v[1];
        let x: Vec<Vec<f64>> = (2..4)
            .map(|r| (0..dofs).map(|c| bs[r][c] + nl_bs[r][c]).collect())
            .collect();
        {
            // Stiff += Weight * MATMUL(TRANSPOSE(X), MATMUL(GMat, X)).
            let mut t = vec![vec![0.0f64; dofs]; 2];
            for i in 0..2 {
                for j in 0..dofs {
                    let mut acc = 0.0;
                    for k in 0..2 {
                        acc += gmat[i][k] * x[k][j];
                    }
                    t[i][j] = acc;
                }
            }
            let inline = inlined(dofs, 2, dofs);
            for i in 0..dofs {
                for j in 0..dofs {
                    let r = if inline {
                        let mut acc = 0.0;
                        for k in 0..2 {
                            acc += x[k][i] * t[k][j];
                        }
                        acc
                    } else {
                        lib_blocked_k2(dofs, i, j, [x[0][i], x[1][i]], [t[0][j], t[1][j]])
                    };
                    stiff[idx(i, j)] += weight * r;
                }
            }
        }
        for i in 0..2 {
            let mut acc = 0.0;
            for k in 0..2 {
                acc += gmat[i][k] * strain[k];
            }
            stress[i] = acc;
        }
        residual(force, &x, &stress[..2], weight);
        if ld && nb {
            let v1 = -k1 * stress[0] * weight;
            let v2 = -k2 * stress[1] * weight;
            let c1 = stress[0] * weight;
            let c2 = stress[1] * weight;
            for p in 0..nd {
                for k in 3..6 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = stiff[at]
                            - c1 * (basis[p] * db[qq][0] + db[p][0] * basis[qq])
                            - c2 * (basis[p] * db[qq][1] + db[p][1] * basis[qq]);
                    }
                }
                for k in 0..3 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + 3 + k);
                        stiff[at] = stiff[at] - v1 * db[p][0] * basis[qq] - v2 * db[p][1] * basis[qq];
                    }
                }
                for k in 0..3 {
                    let r = p * m + 3 + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = stiff[at] - v1 * basis[p] * db[qq][0] - v2 * basis[p] * db[qq][1];
                    }
                }
            }
        }

        // THE BENDING STRAINS
        let weight = h * h * h / 12.0 * sqrt_det_a * det_j * sq;
        for p in 0..nd {
            for j in 0..3 {
                bb[0][p * m + 3 + j] = q[0][j] * db[p][0];
                bb[1][p * m + 3 + j] = q[1][j] * db[p][1];
                bb[2][p * m + 3 + j] = q[1][j] * db[p][0] + q[0][j] * db[p][1];
                bb[2][p * m + j] = -k1 * q[1][j] * db[p][0] - k2 * q[0][j] * db[p][1];
            }
        }
        for c in 0..dofs {
            bb[0][c] = bb[0][c] - k1 * bm[0][c];
            bb[1][c] = bb[1][c] - k2 * bm[1][c];
        }
        for s in strain.iter_mut().take(bsize) {
            *s = 0.0;
        }
        if ld && nb {
            for i in 0..3 {
                for j in 0..2 {
                    let mut acc = 0.0;
                    for k in 0..nd {
                        acc += sol(3 + i, k) * db[k][j];
                    }
                    prev_grad_b[i][j] = acc;
                }
            }
            for p in 0..nd {
                for j in 0..3 {
                    nl_bb[0][p * m + j] = prev_grad_b[j][0] * db[p][0];
                    nl_bb[0][p * m + 3 + j] = prev_grad[j][0] * db[p][0];
                    nl_bb[1][p * m + j] = prev_grad_b[j][1] * db[p][1];
                    nl_bb[1][p * m + 3 + j] = prev_grad[j][1] * db[p][1];
                    nl_bb[2][p * m + j] = prev_grad_b[j][1] * db[p][0] + prev_grad_b[j][0] * db[p][1];
                    nl_bb[2][p * m + 3 + j] = prev_grad[j][1] * db[p][0] + prev_grad[j][0] * db[p][1];
                }
            }
            let kk = k1 + k2;
            for r in 0..3 {
                for c in 0..dofs {
                    nl_bb[r][c] = nl_bb[r][c] - kk * nl_bm[r][c];
                }
            }
            let v = matvec(&nl_bb[..bsize], prev);
            for i in 0..bsize {
                strain[i] = v[i] * 0.5;
            }
        }
        let v = matvec(&bb[..bsize], prev);
        for i in 0..bsize {
            strain[i] += v[i];
        }
        let bsum: Vec<Vec<f64>> = (0..4)
            .map(|r| (0..dofs).map(|c| bb[r][c] + nl_bb[r][c]).collect())
            .collect();
        strain_energy_density(stiff, &cmat, &bsum, bsize, dofs, weight);
        for i in 0..bsize {
            let mut acc = 0.0;
            for k in 0..bsize {
                acc += cmat[i][k] * strain[k];
            }
            stress[i] = acc;
        }
        residual(force, &bsum[..bsize], &stress[..bsize], weight);
        if ld && nb {
            let kk = k1 + k2;
            let c1 = (stress[0] + ca * stress[3]) * weight;
            let c2 = (stress[1] + cb * stress[3]) * weight;
            let v1 = -kk * (stress[0] + ca * stress[3]) * weight;
            let v2 = -kk * (stress[1] + cb * stress[3]) * weight;
            let c3 = stress[2] * weight;
            let v3 = -kk * stress[2] * weight;
            let term = |c1: f64, c2: f64, c3: f64, s: f64, p: usize, qq: usize| {
                s + c1 * db[p][0] * db[qq][0]
                    + c2 * db[p][1] * db[qq][1]
                    + c3 * (db[p][0] * db[qq][1] + db[p][1] * db[qq][0])
            };
            for p in 0..nd {
                for k in 0..3 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + 3 + k);
                        stiff[at] = term(c1, c2, c3, stiff[at], p, qq);
                    }
                }
                for k in 0..3 {
                    let r = p * m + 3 + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = term(c1, c2, c3, stiff[at], p, qq);
                    }
                }
                for k in 0..3 {
                    let r = p * m + k;
                    for qq in 0..nd {
                        let at = idx(r, qq * m + k);
                        stiff[at] = term(v1, v2, v3, stiff[at], p, qq);
                    }
                }
            }
        }

        // RHS vector
        if let Some(traction) = pt.traction {
            if ld {
                let mut n1 = [0.0f64; 3];
                let mut n2 = [0.0f64; 3];
                for i in 0..3 {
                    n1[i] = pt.a[0][i] + prev_grad[i][0];
                    n2[i] = pt.a[1][i] + prev_grad[i][1];
                }
                let d12 = dot(&n1, &n2);
                let new_det_a = dot(&n1, &n1) * dot(&n2, &n2) - d12 * d12;
                let a3 = cross(n1, n2);
                let mut ss = 0.0;
                for x in &a3 {
                    ss += x * x;
                }
                let nr = ss.sqrt();
                let a3 = [a3[0] / nr, a3[1] / nr, a3[2] / nr];
                let weight = new_det_a.sqrt() * det_j * sq;
                for i in 0..3 {
                    for p in 0..nd {
                        rhs_force[p * m + i] += traction * a3[i] * basis[p] * weight;
                    }
                    for p in 0..nd {
                        force[p * m + i] += traction * a3[i] * basis[p] * weight;
                    }
                }
            } else {
                let weight = sqrt_det_a * det_j * sq;
                for p in 0..nd {
                    for j in 0..3 {
                        force[p * m + j] += traction * q[2][j] * basis[p] * weight;
                    }
                }
            }
        }
    }
}

/// `Force(1:DOFs) = Force(1:DOFs) - MATMUL( TRANSPOSE(B), Stress ) * Weight`.
fn residual(force: &mut [f64], b: &[Vec<f64>], stress: &[f64], weight: f64) {
    for (j, f) in force.iter_mut().enumerate() {
        let mut acc = 0.0;
        for (row, s) in b.iter().zip(stress) {
            acc += row[j] * s;
        }
        *f = *f - acc * weight;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn library_dot_of_short_sums() {
        let t = [(0.1, 0.7), (0.2, 0.9), (0.3, 1.1), (0.4, 1.3)];
        assert_eq!(lib_dot(1, |l| t[l]), 0.1 * 0.7);
        assert_eq!(lib_dot(2, |l| t[l]), 0.1 * 0.7 + 0.2 * 0.9);
        assert_eq!(lib_dot(3, |l| t[l]), 0.3f64.mul_add(1.1, 0.1 * 0.7 + 0.2 * 0.9));
        assert_eq!(lib_dot(4, |l| t[l]), (0.1 * 0.7 + 0.3 * 1.1) + (0.2 * 0.9 + 0.4 * 1.3));
    }

    #[test]
    fn inline_limit_is_thirty_cubed() {
        assert!(inlined(24, 4, 24));
        assert!(inlined(102, 2, 102));
        assert!(!inlined(102, 3, 102));
        assert!(!inlined(150, 2, 150));
    }

    #[test]
    fn blocked_k2_fuses_inside_the_register_blocks() {
        let (a, b) = ([0.1, 0.3], [0.7, 1.1]);
        let plain = 0.1 * 0.7 + 0.3 * 1.1;
        let fused = 0.3f64.mul_add(1.1, 0.1 * 0.7);
        assert_eq!(lib_blocked_k2(6, 0, 0, a, b), plain);
        assert_eq!(lib_blocked_k2(6, 2, 0, a, b), fused);
        assert_eq!(lib_blocked_k2(6, 1, 1, a, b), fused);
        assert_eq!(lib_blocked_k2(6, 4, 1, a, b), plain);
        assert_eq!(lib_blocked_k2(6, 1, 5, a, b), plain);
    }

    #[test]
    fn chart_bases_are_orthonormal_on_the_cylinder_and_the_plate() {
        let (a, k1, k2) = chart_basis(0.3, 0.7, false, true);
        assert_eq!((k1, k2), (1.0, 0.0));
        assert_eq!(a[0], [0.3f64.cos(), 0.0, 0.3f64.sin()]);
        assert_eq!(a[1], [0.0, 1.0, 0.0]);
        assert_eq!(a[2], [-(0.3f64.sin()), 0.0, 0.3f64.cos()]);
        let (a, k1, k2) = chart_basis(0.3, 0.7, false, false);
        assert_eq!((k1, k2), (0.0, 0.0));
        assert_eq!(a, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
    }

    #[test]
    fn sphere_chart_has_radius_ten() {
        let (a, k1, k2) = chart_basis(0.4, 0.2, true, true);
        assert_eq!((k1, k2), (-0.1, -0.1));
        assert!((dot(&a[0], &a[0]) - 100.0 * 0.2f64.cos().powi(2)).abs() < 1e-12);
        assert!((dot(&a[1], &a[1]) - 100.0).abs() < 1e-12);
        assert!((dot(&a[2], &a[2]) - 1.0).abs() < 1e-15);
        assert!(dot(&a[0], &a[2]).abs() < 1e-15 && dot(&a[1], &a[2]).abs() < 1e-14);
    }

    #[test]
    fn nodes_variables_reproduce_a_bilinear_patch() {
        // A bilinear patch is in the span of the corner functions, so the L2
        // projection onto them and a bubble gives back the corners and a
        // zero bubble.
        struct WithBubble;
        impl ElementBasis for WithBubble {
            fn eval(&self, _: ElementType, _: &[[f64; 3]], uvw: [f64; 3], out: &mut BasisEval) -> Result<(), String> {
                let [u, v, _] = uvw;
                out.basis = vec![
                    (1.0 - u) * (1.0 - v) / 4.0,
                    (1.0 + u) * (1.0 - v) / 4.0,
                    (1.0 + u) * (1.0 + v) / 4.0,
                    (1.0 - u) * (1.0 + v) / 4.0,
                    (1.0 - u * u) * (1.0 - v * v),
                ];
                out.dbasis_dx = vec![[0.0; 3]; 5];
                out.det_j = 1.0;
                Ok(())
            }
        }
        let corners = [[0.0, 0.0], [2.0, 0.1], [2.2, 1.0], [-0.1, 1.2]];
        let bilinear = |u: f64, v: f64| -> [f64; 2] {
            let w = [
                (1.0 - u) * (1.0 - v) / 4.0,
                (1.0 + u) * (1.0 - v) / 4.0,
                (1.0 + u) * (1.0 + v) / 4.0,
                (1.0 - u) * (1.0 + v) / 4.0,
            ];
            std::array::from_fn(|k| (0..4).map(|i| w[i] * corners[i][k]).sum())
        };
        // The 416 nodes: where its basis is a unit vector.
        let mut patch = [[0.0f64; 2]; MAX_PATCH_NODES];
        let ticks = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
        let mut found = 0;
        for &u in &ticks {
            for &v in &ticks {
                let g = geometry_basis(u, v).unwrap();
                let l = (0..MAX_PATCH_NODES).find(|&l| (g[l] - 1.0).abs() < 1e-12).unwrap();
                patch[l] = bilinear(u, v);
                found += 1;
            }
        }
        assert_eq!(found, MAX_PATCH_NODES);
        let g = 3.0f64.sqrt().recip();
        let rule: Vec<QuadPoint> = [-1.0, 0.0, 1.0]
            .iter()
            .flat_map(|&a| [-1.0, 0.0, 1.0].map(|b| (a, b)))
            .map(|(a, b)| QuadPoint {
                uvw: [a * g * 1.3, b * g * 1.3, 0.0],
                weight: 1.0,
            })
            .collect();
        let nodes = solve_nodes_variables(&patch, ElementType(404), 4, 5, &WithBubble, &rule).unwrap();
        for k in 0..2 {
            for i in 0..4 {
                assert!((nodes[i][k] - corners[i][k]).abs() < 1e-12);
            }
            assert!(nodes[4][k].abs() < 1e-12);
        }
    }

    /// The mass of one point on the sphere chart of radius 10 at latitude 0
    /// (a11 = a22 = 100, sqrt(det a) = 100) with one basis function of value
    /// 1: `h rho` in the tangential components (100/100), `100 h rho` along
    /// the normal, the rotations `h^2/12` of that, and the damping alpha times
    /// the translations (ShellSolver.F90:7578-7602).
    #[test]
    fn cartesian_mass_of_one_point() {
        struct One;
        impl ElementBasis for One {
            fn eval(&self, _: ElementType, _: &[[f64; 3]], _: [f64; 3], out: &mut BasisEval) -> Result<(), String> {
                out.basis = vec![1.0];
                out.dbasis_dx = vec![[0.0; 3]];
                out.det_j = 1.0;
                Ok(())
            }
        }
        let run = |mass| {
            shell_local_matrix_cartesian(
                Surface::Chart { spherical: true, cylindrical: false, benchmark: false },
                &CartesianInput {
                    etype: ElementType(404),
                    n: 1,
                    nd: 1,
                    basis: &One,
                    rule: &[QuadPoint { uvw: [0.0; 3], weight: 1.0 }],
                    nodes: &[[0.0; 3]],
                    thickness: &[0.6],
                    poisson: &[0.3],
                    youngs: &[1.0],
                    pressure: None,
                    local_sol: &[0.0; M],
                    mass,
                },
                false,
                true,
            )
            .unwrap()
        };
        let (m, d) = run(Some((&[5.0][..], &[0.5][..]))).mass.unwrap();
        // h rho = 3, h^2/12 = 0.03.
        let want = [3.0, 3.0, 300.0, 0.09, 0.09, 9.0];
        for r in 0..M {
            for c in 0..M {
                let (wm, wd) = if r != c { (0.0, 0.0) } else { (want[r], if r < 3 { 0.5 * want[r] } else { 0.0 }) };
                assert!((m[r * M + c] - wm).abs() < 1e-11, "{r} {c}");
                assert!((d[r * M + c] - wd).abs() < 1e-11, "{r} {c}");
            }
        }
        assert!(run(None).mass.is_none());
    }
}
