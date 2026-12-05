//! `NavierStokesCylindricalCompose` (NavierStokesCylindrical.F90:58) for
//! `Coordinate System = Cylindric Symmetric` and `Axi Symmetric`: the
//! incompressible Navier-Stokes equations in the (r, z) plane, assembled
//! with `dim = 3`, `c = 4` (`u_r`, `u_z`, `u_phi`, p). Cylindric symmetry
//! keeps the swirl velocity, four dofs per basis function; axisymmetry
//! drops it, three dofs (`IMap = (1, 2, 4)`).
//!
//! Ported: the p-bubble formulation (`Stabilization Method = pbubbles` on
//! p elements whose bubbles are condensed locally), the stabilized one
//! (`Stabilize`, NavierStokesCylindrical.F90:232-245, 393-536 and 708-733:
//! the residual-based `Tau` and `Delta` terms with `Element % hK` and
//! `StabilizationMK`), Stokes and Navier-Stokes with Picard or Newton
//! linearization, the `Gradp Discretization` variant, body forces, mesh
//! velocity; and [`ns_condensate`] (`NSCondensate`, MatrixAssembly.F90:777).
//! The mass matrix (transient runs), the legacy-bubble and P2/P1
//! formulations, compressible and pseudo-compressible models, porous drag,
//! potential and Lorentz forces are refused by the solver.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint};
use elmer_fe::{CoordinateKind, CoordinateSystem};

use crate::error::FlowError;

/// What `NavierStokesCylindricalCompose` reads for one element.
pub struct CylindricBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub density: &'a [f64],
    pub viscosity: &'a [f64],
    /// `Ux, Uy, Uz` at the element nodes (the previous nonlinear iterate;
    /// `Uz` zero without the swirl).
    pub velocity: &'a [[f64; 3]],
    /// `MUx, MUy, MUz`: the `Mesh Velocity` at the nodes, if any.
    pub mesh_velocity: Option<&'a [[f64; 3]]>,
    /// `CylindricSymmetry`: the swirl velocity is a dof (four dofs per
    /// basis function), else axisymmetric (three).
    pub swirl: bool,
    /// `LoadVector(1:4)` at the nodes: the three momentum loads per unit
    /// mass and the continuity load.
    pub load: &'a [[f64; 4]],
    pub convect: bool,
    pub newton: bool,
    /// `Gradp Discretization`.
    pub gradp: bool,
    /// `Element % BDOFs`: the bubble functions after the `n` vertex ones
    /// (`PBubbles`, `NBasis = n + BDOFs`).
    pub bubbles: usize,
    /// `Stabilize`: `(Element % hK, Element % StabilizationMK)`.
    pub stabilize: Option<(f64, f64)>,
}

/// The local stiffness matrix and force vector of one bulk element,
/// `k * (n + bubbles)` square (`k` 4 with the swirl, else 3), the bubbles'
/// pressure rows set to the identity. `basis` and `points` are the
/// element's own (`ElementInfo`, `GaussPointsAdapt(Element)`).
pub fn cylindric_bulk_local(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    inp: &CylindricBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), FlowError> {
    let n = inp.xyz.len();
    let nbasis = n + inp.bubbles;
    if inp.stabilize.is_some() && inp.bubbles > 0 {
        return Err(FlowError::Unsupported("stabilization and p bubbles both".into()));
    }
    // The element matrix's dofs per basis function, and the rows and
    // columns of the 4x4 nodal blocks they take (`IMap`).
    const C: usize = 4;
    let (k_out, imap): (usize, &[usize]) = if inp.swirl { (4, &[0, 1, 2, 3]) } else { (3, &[0, 1, 3]) };
    let nd = k_out * nbasis;
    for (what, got) in [
        ("density", inp.density.len()),
        ("viscosity", inp.viscosity.len()),
        ("velocity", inp.velocity.len()),
        ("load", inp.load.len()),
        ("mesh velocity", inp.mesh_velocity.map_or(n, <[_]>::len)),
    ] {
        if got != n {
            return Err(FlowError::NodalLength { what, expected: n, got });
        }
    }
    if points.is_empty() {
        return Err(FlowError::NoQuadrature(inp.etype.0));
    }
    out.n = nd;
    out.stiff.clear();
    out.stiff.resize(nd * nd, 0.0);
    out.force.clear();
    out.force.resize(nd, 0.0);
    out.mass = None;
    out.damp = None;
    let kind = if inp.swirl { CoordinateKind::CylindricSymmetric } else { CoordinateKind::AxisSymmetric };
    let csys = CoordinateSystem { kind, dim: 2 };
    let mut be = BasisEval::default();
    // dnodal[k][a]: dBasisdx of basis function a at element node k
    // (`dNodalBasisdx(a, k, :)`, NavierStokesCylindrical.F90:236-243).
    let mut dnodal = Vec::new();
    if inp.stabilize.is_some() {
        let def = elmer_fe::element_type(inp.etype.0).map_err(|e| FlowError::Unsupported(e.to_string()))?;
        for k in 0..n {
            let uvw = [def.node_u[k], def.node_v[k], def.node_w[k]];
            basis.eval(inp.etype, inp.xyz, uvw, &mut be).map_err(FlowError::Basis)?;
            dnodal.push(be.dbasis_dx[..n].to_vec());
        }
    }
    let (hk, mk) = inp.stabilize.unwrap_or((0.0, 0.0));
    // SU(p, i, k) and SW(p, i, k), 1-based in i and k as in the Fortran.
    let mut su = vec![[[0.0f64; 5]; 4]; n];
    let mut sw = vec![[[0.0f64; 5]; 4]; n];
    let sum_n = |f: &dyn Fn(usize) -> f64| {
        let mut s = 0.0;
        for k in 0..n {
            s += f(k);
        }
        s
    };

    for qp in points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(FlowError::Basis)?;
        if be.basis.len() < nbasis {
            return Err(FlowError::Basis(format!("{} basis functions, expected {nbasis}", be.basis.len())));
        }
        let phi = &be.basis;
        let dphi = &be.dbasis_dx;
        let x = sum_n(&|k| inp.xyz[k][0] * phi[k]);
        let y = sum_n(&|k| inp.xyz[k][1] * phi[k]);
        let z = sum_n(&|k| inp.xyz[k][2] * phi[k]);
        let ci = csys.info(x, y, z);
        let metric = [ci.metric[0][0], ci.metric[1][1], ci.metric[2][2]];
        // Symb(i,j,k) of the Fortran is symb(i-1, j-1, k-1).
        let symb = |i: usize, j: usize, k: usize| ci.symbols[i - 1][j - 1][k - 1];
        let s = ci.sqrt_metric * be.det_j * qp.weight;

        let density = sum_n(&|k| inp.density[k] * phi[k]);
        let mu = |k: usize, i: usize| inp.mesh_velocity.map_or(0.0, |m| m[k][i]);
        let mut velo = [0.0; 3];
        for (i, v) in velo.iter_mut().enumerate().take(if inp.swirl { 3 } else { 2 }) {
            *v = sum_n(&|k| (inp.velocity[k][i] - mu(k, i)) * phi[k]);
        }
        let mut dvelodx = [[0.0; 3]; 3];
        if inp.newton {
            for i in 0..3 {
                for (a, row) in dvelodx.iter_mut().enumerate().take(if inp.swirl { 3 } else { 2 }) {
                    row[i] = sum_n(&|k| inp.velocity[k][a] * dphi[k][i]);
                }
            }
        }
        // Force(1:4); without the swirl Force(3) = 0 and Force(4) the
        // continuity load.
        let mut force = [0.0; 4];
        for (i, f) in force.iter_mut().enumerate() {
            if i == 2 && !inp.swirl {
                continue;
            }
            *f = sum_n(&|k| inp.load[k][i] * phi[k]);
        }
        let viscosity = sum_n(&|k| inp.viscosity[k] * phi[k]);

        // Stabilization parameters Tau and Delta, the residual SU and the
        // weight terms SW (NavierStokesCylindrical.F90:393-536).
        let (mut tau, mut delta) = (0.0, 0.0);
        if inp.stabilize.is_some() {
            let metric_1 = |i: usize| metric[i - 1];
            let db = |p: usize, i: usize| dphi[p][i - 1];
            let mut dvisc = [0.0; 4];
            for (i, d) in dvisc.iter_mut().enumerate().skip(1) {
                *d = sum_n(&|k| inp.viscosity[k] * dphi[k][i - 1]);
            }
            if inp.convect {
                let mut vnorm = 0.0;
                for i in 1..=3 {
                    vnorm += velo[i - 1] * velo[i - 1] / metric_1(i);
                }
                let vnorm = f64::max(vnorm.sqrt(), 1.0e-12);
                let re = f64::min(1.0, density * mk * hk * vnorm / (4.0 * viscosity));
                tau = 0.0;
                if vnorm != 0.0 {
                    tau = hk * re / (2.0 * density * vnorm);
                }
                // Lambda = 1.
                delta = density * 1.0 * re * hk * vnorm;
            } else {
                delta = 0.0;
                tau = mk * hk * hk / (8.0 * viscosity);
            }
            // SUM(dNodalBasisdx(p,1:n,j) * dBasisdx(1:n,i)).
            let dd = |p: usize, j: usize, i: usize| {
                let mut s = 0.0;
                for (k, dk) in dphi.iter().enumerate().take(n) {
                    s += dnodal[k][p][j - 1] * dk[i - 1];
                }
                s
            };
            let dsymb = |i: usize, j: usize, k: usize, l: usize| ci.dsymbols[i - 1][j - 1][k - 1][l - 1];
            let odd = [1usize, 3];
            for p in 0..n {
                let bp = phi[p];
                let (su, sw) = (&mut su[p], &mut sw[p]);
                *su = [[0.0; 5]; 4];
                *sw = [[0.0; 5]; 4];
                for i in 1..=3 {
                    su[i][4] += metric_1(i) * db(p, i);
                    if inp.convect {
                        for j in 1..=3 {
                            su[i][i] += density * db(p, j) * velo[j - 1];
                            if inp.newton {
                                su[i][j] += density * dvelodx[i - 1][j - 1] * bp;
                            }
                            for k in odd {
                                su[i][k] += density * symb(k, j, i) * bp * velo[j - 1];
                                if inp.newton {
                                    su[i][j] += density * symb(k, j, i) * velo[k - 1] * bp;
                                }
                            }
                        }
                    }
                    // Diffusion.
                    for j in 1..=3 {
                        su[i][i] -= dvisc[j] * metric_1(j) * db(p, j);
                        su[i][j] -= dvisc[j] * metric_1(i) * db(p, i);
                        su[i][i] -= viscosity * metric_1(j) * dd(p, j, j);
                        su[i][j] -= viscosity * metric_1(i) * dd(p, j, i);
                    }
                    for j in odd {
                        for l in odd {
                            su[i][i] += viscosity * metric_1(j) * symb(j, j, l) * db(p, l);
                            su[i][l] -= viscosity * metric_1(j) * symb(l, j, i) * db(p, j);
                            su[i][l] -= viscosity * metric_1(j) * symb(l, j, i) * db(p, j);
                            su[i][l] -= viscosity * metric_1(j) * dsymb(l, j, i, j) * bp;
                            su[i][j] += viscosity * metric_1(i) * symb(j, i, l) * db(p, l);
                            su[i][l] -= viscosity * metric_1(i) * symb(l, j, j) * db(p, i);
                            su[i][l] -= viscosity * metric_1(i) * symb(l, i, j) * db(p, j);
                            su[i][l] -= viscosity * metric_1(i) * dsymb(l, j, j, i) * bp;
                            for m in odd {
                                su[i][l] -= viscosity * metric_1(j) * symb(j, m, i) * symb(l, j, m) * bp;
                                su[i][l] += viscosity * metric_1(j) * symb(j, j, m) * symb(l, m, i) * bp;
                                su[i][l] -= viscosity * metric_1(i) * symb(m, i, j) * symb(l, j, m) * bp;
                                su[i][l] += viscosity * metric_1(i) * symb(j, i, m) * symb(l, m, j) * bp;
                            }
                        }
                        // -mu,_j (g^{jk} U^i_,k + g^{ik} U^j_,k).
                        for l in odd {
                            su[i][l] -= dvisc[j] * (metric_1(j) * bp * symb(j, l, i) + metric_1(i) * bp * symb(i, l, j));
                        }
                    }

                    if inp.convect {
                        sw[i][4] += density * db(p, i);
                        for j in 1..=3 {
                            sw[i][i] += density * db(p, j) * velo[j - 1];
                            for k in odd {
                                sw[i][k] -= density * symb(i, j, k) * bp * velo[j - 1];
                            }
                        }
                    } else {
                        sw[i][4] += db(p, i);
                    }
                    // Diffusion.
                    for j in 1..=3 {
                        sw[i][i] += dvisc[j] * metric_1(j) * db(p, j);
                        sw[i][j] += dvisc[j] * metric_1(j) * db(p, i);
                        sw[i][i] -= viscosity * metric_1(j) * dd(p, j, j);
                        sw[i][j] -= viscosity * metric_1(j) * dd(p, j, i);
                    }
                    for j in odd {
                        for l in odd {
                            sw[i][i] -= viscosity * metric_1(j) * symb(j, j, l) * db(p, l);
                            sw[i][l] -= viscosity * metric_1(j) * symb(i, j, l) * db(p, j);
                            sw[i][l] -= viscosity * metric_1(j) * symb(i, j, l) * db(p, j);
                            sw[i][l] -= viscosity * metric_1(j) * dsymb(i, j, l, j) * bp;
                            sw[i][j] -= viscosity * metric_1(j) * symb(i, j, l) * db(p, l);
                            sw[i][l] -= viscosity * metric_1(j) * symb(i, j, l) * db(p, j);
                            sw[i][l] -= viscosity * metric_1(j) * symb(j, j, l) * db(p, i);
                            sw[i][l] -= viscosity * metric_1(j) * dsymb(i, j, l, j) * bp;
                            for m in odd {
                                sw[i][l] += viscosity * metric_1(j) * symb(i, j, m) * symb(m, j, l) * bp;
                                sw[i][l] += viscosity * metric_1(j) * symb(j, j, m) * symb(m, i, l) * bp;
                                sw[i][l] += viscosity * metric_1(j) * symb(j, j, m) * symb(m, i, l) * bp;
                                sw[i][l] += viscosity * metric_1(j) * symb(i, j, m) * symb(m, j, l) * bp;
                            }
                        }
                        // -mu,_j g^{jk} (w_i,_k + w_k,_i).
                        for l in odd {
                            sw[i][l] += dvisc[j] * (metric_1(j) * bp * symb(i, j, l) + metric_1(i) * bp * symb(j, i, l));
                        }
                    }
                    if !inp.swirl {
                        su[i][3] = 0.0;
                        sw[i][3] = 0.0;
                    }
                }
            }
        }

        for p in 0..nbasis {
            for q in 0..nbasis {
                let (bp, bq) = (phi[p], phi[q]);
                let (dp, dq) = (dphi[p], dphi[q]);
                let base_p = bp;
                let mut a = [[0.0f64; 4]; 4];
                // Diffusive terms.
                for i in 0..3 {
                    for j in 0..3 {
                        a[i][i] += viscosity * metric[j] * dq[j] * dp[j];
                        a[i][j] += viscosity * metric[i] * dq[i] * dp[j];
                    }
                }
                if !inp.swirl {
                    a[0][2] -= 2.0 * viscosity * metric[2] * symb(3, 3, 1) * bp * dq[2];
                    a[2][0] += 2.0 * viscosity * metric[2] * symb(1, 3, 3) * bq * dp[2];
                    a[2][0] -= 2.0 * viscosity * metric[2] * symb(1, 3, 3) * bp * dq[2];
                }
                a[0][0] += 2.0 * viscosity * metric[2] * bq * bp;
                a[2][2] -= 2.0 * viscosity * symb(3, 1, 3) * dq[0] * bp;
                if inp.convect {
                    for (i, row) in a.iter_mut().enumerate().take(3) {
                        for j in 0..3 {
                            row[i] += density * dq[j] * velo[j] * bp;
                        }
                    }
                    a[0][2] += density * symb(3, 3, 1) * bq * velo[2] * bp;
                    a[2][0] += density * symb(1, 3, 3) * bq * velo[2] * bp;
                    a[2][2] += density * symb(3, 1, 3) * bq * velo[0] * bp;
                    if inp.newton {
                        for (i, row) in a.iter_mut().enumerate().take(3) {
                            for j in 0..3 {
                                row[j] += density * dvelodx[i][j] * bq * bp;
                            }
                        }
                        a[0][2] += density * symb(3, 3, 1) * bq * velo[2] * bp;
                        a[2][0] += density * symb(3, 1, 3) * bq * velo[2] * bp;
                        a[2][2] += density * symb(1, 3, 3) * bq * velo[0] * bp;
                    }
                }
                // Pressure terms.
                if inp.gradp {
                    for (i, row) in a.iter_mut().enumerate().take(3) {
                        row[3] += metric[i] * dq[i] * bp;
                    }
                } else {
                    for (i, row) in a.iter_mut().enumerate().take(3) {
                        row[3] -= metric[i] * bq * dp[i];
                    }
                    a[0][3] += metric[2] * bq * symb(3, 3, 1) * bp;
                }
                // Continuity equation.
                for i in 0..3 {
                    a[3][i] += match (inp.convect, inp.gradp) {
                        (true, true) => -(density * bq * dp[i]),
                        (true, false) => density * dq[i] * base_p,
                        (false, true) => -(bq * dp[i]),
                        (false, false) => dq[i] * base_p,
                    };
                }
                if !inp.gradp {
                    if inp.convect {
                        a[3][0] += density * symb(1, 3, 3) * bq * base_p;
                    } else {
                        a[3][0] += symb(1, 3, 3) * bq * base_p;
                    }
                }
                // Stabilization (NavierStokesCylindrical.F90:708-733; the
                // mass terms are left out with the mass matrix).
                if inp.stabilize.is_some() {
                    let metric_1 = |i: usize| metric[i - 1];
                    let (sup, swp) = (&su[q], &sw[p]);
                    for i in 1..=3 {
                        for j in 1..=C {
                            for k in 1..=C {
                                a[j - 1][k - 1] += tau * sup[i][k] * swp[i][j];
                            }
                        }
                        for j in 1..=3 {
                            a[j - 1][i - 1] += delta * dq[i - 1] * metric_1(j) * dp[j - 1];
                            for l in [1usize, 3] {
                                a[l - 1][i - 1] -= delta * dq[i - 1] * metric_1(j) * symb(j, j, l) * bp;
                                a[j - 1][l - 1] += delta * symb(l, i, i) * bq * metric_1(j) * dp[j - 1];
                                for m in [1usize, 3] {
                                    a[m - 1][l - 1] -= delta * symb(l, i, i) * bq * metric_1(j) * symb(j, j, m) * bp;
                                }
                            }
                        }
                    }
                }
                for (i, &ri) in imap.iter().enumerate() {
                    for (j, &cj) in imap.iter().enumerate() {
                        out.stiff[(k_out * p + i) * nd + k_out * q + j] += s * a[ri][cj];
                    }
                }
            }
        }

        if inp.convect && inp.newton {
            let mut uvelo = [0.0; 3];
            for (i, u) in uvelo.iter_mut().enumerate() {
                *u = sum_n(&|k| phi[k] * inp.velocity[k][i]);
            }
            for (i, f) in force.iter_mut().enumerate().take(3) {
                for (j, &u) in uvelo.iter().enumerate() {
                    *f += dvelodx[i][j] * u;
                }
            }
            if inp.swirl {
                force[0] += symb(3, 3, 1) * uvelo[2] * uvelo[2];
                force[2] += symb(3, 1, 3) * uvelo[0] * uvelo[2];
                force[2] += symb(1, 3, 3) * uvelo[2] * uvelo[0];
            }
        }
        for p in 0..nbasis {
            let mut load = [0.0; 4];
            for (l, &f) in load.iter_mut().zip(&force) {
                *l += density * f * phi[p];
            }
            if inp.stabilize.is_some() {
                for i in 1..=3 {
                    for j in 1..=C {
                        load[j - 1] += tau * density * force[i - 1] * sw[p][i][j];
                    }
                }
            }
            for (i, &ri) in imap.iter().enumerate() {
                out.force[k_out * p + i] += s * load[ri];
            }
        }
    }

    // PBubbles: the bubbles carry no pressure.
    for i in n..nbasis {
        let k = k_out * i + k_out - 1;
        for j in 0..nd {
            out.stiff[k * nd + j] = 0.0;
            out.stiff[j * nd + k] = 0.0;
        }
        out.force[k] = 0.0;
        out.stiff[k * nd + k] = 1.0;
    }
    Ok(())
}

/// `NSCondensate( N, Nb, dim, K, F )`: eliminates the `dim` velocity dofs of
/// the `nb` bubbles (local dofs `(dim+1)*(n+p) + i`) from the
/// `(dim+1)*(n+nb)` system, leaving the leading `(dim+1)*n` block. The bubble
/// block is inverted by `InvertMatrix`, the products are `MATMUL`s.
pub fn ns_condensate(n: usize, nb: usize, dim: usize, local: &mut LocalSystem) -> Result<(), FlowError> {
    if nb == 0 {
        return Ok(());
    }
    let c = dim + 1;
    let m = local.n;
    let nl = c * n;
    let nbd = nb * dim;
    let bdofs: Vec<usize> = (0..nb).flat_map(|p| (0..dim).map(move |i| c * p + i + nl)).collect();
    let k = &local.stiff;
    // Kbb column-major, as InvertMatrix takes it.
    let mut kbb = vec![0.0; nbd * nbd];
    for (j, &bj) in bdofs.iter().enumerate() {
        for (i, &bi) in bdofs.iter().enumerate() {
            kbb[i + j * nbd] = k[bi * m + bj];
        }
    }
    elmer_fe::invert_matrix(&mut kbb, nbd)
        .ok_or_else(|| FlowError::Unsupported("NSCondensate: singular bubble block".into()))?;
    let kbb_at = |i: usize, j: usize| kbb[i + j * nbd];
    // MATMUL(Kbb, Fb) and MATMUL(Kbb, Kbl).
    let t: Vec<f64> = (0..nbd)
        .map(|i| {
            let mut s = 0.0;
            for (j, &bj) in bdofs.iter().enumerate() {
                s += kbb_at(i, j) * local.force[bj];
            }
            s
        })
        .collect();
    let mut tk = vec![0.0; nbd * nl];
    for col in 0..nl {
        for i in 0..nbd {
            let mut s = 0.0;
            for (j, &bj) in bdofs.iter().enumerate() {
                s += kbb_at(i, j) * k[bj * m + col];
            }
            tk[i * nl + col] = s;
        }
    }
    let mut stiff = vec![0.0; nl * nl];
    let mut force = vec![0.0; nl];
    for r in 0..nl {
        let mut s = 0.0;
        for (i, &bi) in bdofs.iter().enumerate() {
            s += k[r * m + bi] * t[i];
        }
        force[r] = local.force[r] - s;
        for col in 0..nl {
            let mut s = 0.0;
            for (i, &bi) in bdofs.iter().enumerate() {
                s += k[r * m + bi] * tk[i * nl + col];
            }
            stiff[r * nl + col] = k[r * m + col] - s;
        }
    }
    local.n = nl;
    local.stiff = stiff;
    local.force = force;
    local.mass = None;
    local.damp = None;
    Ok(())
}
