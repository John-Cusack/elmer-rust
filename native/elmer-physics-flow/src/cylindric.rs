//! `NavierStokesCylindricalCompose` (NavierStokesCylindrical.F90:58) for
//! `Coordinate System = Cylindric Symmetric`: the incompressible
//! Navier-Stokes equations in the (r, z) plane with the swirl velocity as a
//! third component, four dofs per basis function (`u_r`, `u_z`, `u_phi`, p).
//!
//! Ported: the p-bubble formulation (`Stabilization Method = pbubbles` on
//! p elements whose bubbles are condensed locally), the stabilized one
//! (`Stabilization Method = stabilized`: the `SU` / `SW` residual and
//! weight terms, `Tau` and `Delta`, NavierStokesCylindrical.F90:229-552,
//! 755-776, 852-858), Stokes and Navier-Stokes with Picard or Newton
//! linearization, the `Gradp Discretization` variant, body forces, the
//! Lorentz force (:340-374); and [`ns_condensate`] (`NSCondensate`,
//! MatrixAssembly.F90:777). The legacy-bubble and P2/P1 formulations,
//! compressible and pseudo-compressible models, porous drag and potential
//! forces are refused by the solver.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint};
use elmer_fe::{CoordinateKind, CoordinateSystem};

use crate::bulk::StabParams;
use crate::error::FlowError;
use crate::lorentz::{lorentz_force, LorentzNodal};

/// What `NavierStokesCylindricalCompose` reads for one element.
pub struct CylindricBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub density: &'a [f64],
    pub viscosity: &'a [f64],
    /// `Ux, Uy, Uz` at the element nodes (the previous nonlinear iterate).
    pub velocity: &'a [[f64; 3]],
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
    /// `Stabilization Method = stabilized`: the element's `hK` and
    /// `StabilizationMK`; `None` for pbubbles.
    pub stab: Option<StabParams>,
    /// `MagneticForce`: the nodal data of `LorentzForce`.
    pub lorentz: Option<LorentzNodal<'a>>,
}

/// The local stiffness matrix and force vector of one bulk element,
/// `4 * (n + bubbles)` square, the bubbles' pressure rows set to the
/// identity. `basis` and `points` are the element's own (`ElementInfo`,
/// `GaussPointsAdapt(Element)`).
pub fn cylindric_bulk_local(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    inp: &CylindricBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), FlowError> {
    let n = inp.xyz.len();
    let nbasis = n + inp.bubbles;
    const C: usize = 4;
    let nd = C * nbasis;
    for (what, got) in [
        ("density", inp.density.len()),
        ("viscosity", inp.viscosity.len()),
        ("velocity", inp.velocity.len()),
        ("load", inp.load.len()),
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
    let csys = CoordinateSystem { kind: CoordinateKind::CylindricSymmetric, dim: 2 };
    let mut be = BasisEval::default();
    let sum_n = |f: &dyn Fn(usize) -> f64| {
        let mut s = 0.0;
        for k in 0..n {
            s += f(k);
        }
        s
    };

    // dNodalBasisdx: dnodal[k][a] is the gradient of basis a at node k.
    let mut dnodal = Vec::new();
    if inp.stab.is_some() {
        let def = elmer_fe::element_type(inp.etype.0).map_err(|e| FlowError::Unsupported(e.to_string()))?;
        for k in 0..n {
            let uvw = [def.node_u[k], def.node_v[k], def.node_w[k]];
            basis.eval(inp.etype, inp.xyz, uvw, &mut be).map_err(FlowError::Basis)?;
            dnodal.push(be.dbasis_dx[..n].to_vec());
        }
    }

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
        let mut velo = [0.0; 3];
        for (i, v) in velo.iter_mut().enumerate() {
            *v = sum_n(&|k| inp.velocity[k][i] * phi[k]);
        }
        let mut dvelodx = [[0.0; 3]; 3];
        if inp.newton {
            for i in 0..3 {
                for (a, row) in dvelodx.iter_mut().enumerate() {
                    row[i] = sum_n(&|k| inp.velocity[k][a] * dphi[k][i]);
                }
            }
        }
        let lrf = inp.lorentz.as_ref().map(|l| lorentz_force(l, &phi[..n], &dphi[..n], inp.xyz, true));
        let mut force = [0.0; 4];
        for (i, f) in force.iter_mut().enumerate() {
            *f = sum_n(&|k| inp.load[k][i] * phi[k]);
        }
        if let Some(lrf) = lrf {
            for i in 0..3 {
                force[i] += lrf[i] / density;
            }
        }
        let viscosity = sum_n(&|k| inp.viscosity[k] * phi[k]);
        let stab = inp.stab.map(|st| {
            stabilization(&StabInput {
                st,
                n,
                phi,
                dphi,
                dnodal: &dnodal,
                viscosity_n: inp.viscosity,
                viscosity,
                density,
                velo,
                dvelodx,
                metric,
                ci: &ci,
                convect: inp.convect,
                newton: inp.newton,
            })
        });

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
                // Stabilization (:755-776); `Mass` only matters transient.
                if let Some(st) = &stab {
                    let (tau, delta) = (st.tau, st.delta);
                    for i in 1..=3 {
                        for j in 1..=4 {
                            for k in 1..=4 {
                                a[j - 1][k - 1] += tau * st.su[q][i - 1][k - 1] * st.sw[p][i - 1][j - 1];
                            }
                        }
                        for j in 1..=3 {
                            a[j - 1][i - 1] += delta * dq[i - 1] * metric[j - 1] * dp[j - 1];
                            for l in [1, 3] {
                                a[l - 1][i - 1] -= delta * dq[i - 1] * metric[j - 1] * symb(j, j, l) * bp;
                                a[j - 1][l - 1] += delta * symb(l, i, i) * bq * metric[j - 1] * dp[j - 1];
                                for m in [1, 3] {
                                    a[m - 1][l - 1] -= delta * symb(l, i, i) * bq * metric[j - 1] * symb(j, j, m) * bp;
                                }
                            }
                        }
                    }
                }
                for (i, row) in a.iter().enumerate() {
                    for (j, &v) in row.iter().enumerate() {
                        out.stiff[(C * p + i) * nd + C * q + j] += s * v;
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
            force[0] += symb(3, 3, 1) * uvelo[2] * uvelo[2];
            force[2] += symb(3, 1, 3) * uvelo[0] * uvelo[2];
            force[2] += symb(1, 3, 3) * uvelo[2] * uvelo[0];
        }
        match &stab {
            None => {
                for p in 0..nbasis {
                    for (i, &f) in force.iter().enumerate() {
                        out.force[C * p + i] += s * (density * f * phi[p]);
                    }
                }
            }
            Some(st) => {
                // :846-866.
                for p in 0..nbasis {
                    let mut load = [0.0; 4];
                    for (l, &f) in load.iter_mut().zip(&force) {
                        *l += density * f * phi[p];
                    }
                    for i in 0..3 {
                        for (j, l) in load.iter_mut().enumerate() {
                            *l += st.tau * density * force[i] * st.sw[p][i][j];
                        }
                    }
                    for (i, &l) in load.iter().enumerate() {
                        out.force[C * p + i] += s * l;
                    }
                }
            }
        }
    }

    // PBubbles: the bubbles carry no pressure.
    for i in n..nbasis {
        let k = C * i + 3;
        for j in 0..nd {
            out.stiff[k * nd + j] = 0.0;
            out.stiff[j * nd + k] = 0.0;
        }
        out.force[k] = 0.0;
        out.stiff[k * nd + k] = 1.0;
    }
    Ok(())
}

/// What the stabilization parameters and `SU` / `SW` take at one point.
struct StabInput<'a> {
    st: StabParams,
    n: usize,
    phi: &'a [f64],
    dphi: &'a [[f64; 3]],
    dnodal: &'a [Vec<[f64; 3]>],
    viscosity_n: &'a [f64],
    viscosity: f64,
    density: f64,
    velo: [f64; 3],
    dvelodx: [[f64; 3]; 3],
    metric: [f64; 3],
    ci: &'a elmer_fe::CoordinateInfo,
    convect: bool,
    newton: bool,
}

/// `Tau`, `Delta`, `SU(p,i,j)` and `SW(p,i,j)` (0-based) at one point.
struct Stab {
    tau: f64,
    delta: f64,
    su: Vec<[[f64; 4]; 4]>,
    sw: Vec<[[f64; 4]; 4]>,
}

/// NavierStokesCylindrical.F90:399-552 with `DIM = 3` and cylindric
/// symmetry; the Fortran's 1-based indices are kept in the loops.
fn stabilization(inp: &StabInput<'_>) -> Stab {
    let StabInput { st, n, phi, dphi, dnodal, viscosity, density, velo, dvelodx, metric, ci, convect, newton, .. } = *inp;
    let (hk, mk) = (st.hk, st.mk);
    let symb = |i: usize, j: usize, k: usize| ci.symbols[i - 1][j - 1][k - 1];
    let dsymb = |i: usize, j: usize, k: usize, l: usize| ci.dsymbols[i - 1][j - 1][k - 1][l - 1];
    let mut dvisc = [0.0; 3];
    for (i, d) in dvisc.iter_mut().enumerate() {
        *d = (0..n).fold(0.0, |acc, k| acc + inp.viscosity_n[k] * dphi[k][i]);
    }
    let (tau, delta);
    if convect {
        let mut vnorm = 0.0;
        for i in 0..3 {
            vnorm += velo[i] * velo[i] / metric[i];
        }
        let vnorm = f64::max(vnorm.sqrt(), 1.0e-12);
        let re = f64::min(1.0, density * mk * hk * vnorm / (4.0 * viscosity));
        tau = if vnorm != 0.0 { hk * re / (2.0 * density * vnorm) } else { 0.0 };
        delta = density * 1.0 * re * hk * vnorm;
    } else {
        delta = 0.0;
        tau = mk * (hk * hk) / (8.0 * viscosity);
    }
    // SUM(dNodalBasisdx(p,1:n,j) * dBasisdx(1:n,i)).
    let nd = |p: usize, j: usize, i: usize| (0..n).fold(0.0, |acc, k| acc + dnodal[k][p][j - 1] * dphi[k][i - 1]);
    let m = |i: usize| metric[i - 1];
    let dv = |i: usize| dvisc[i - 1];
    let mu = viscosity;
    let mut su = vec![[[0.0; 4]; 4]; n];
    let mut sw = vec![[[0.0; 4]; 4]; n];
    for p in 0..n {
        let b = phi[p];
        let db = |i: usize| dphi[p][i - 1];
        let u = &mut su[p];
        for i in 1..=3 {
            u[i - 1][3] += m(i) * db(i);
            if convect {
                for j in 1..=3 {
                    u[i - 1][i - 1] += density * db(j) * velo[j - 1];
                    if newton {
                        u[i - 1][j - 1] += density * dvelodx[i - 1][j - 1] * b;
                    }
                    for k in [1, 3] {
                        u[i - 1][k - 1] += density * symb(k, j, i) * b * velo[j - 1];
                        if newton {
                            u[i - 1][j - 1] += density * symb(k, j, i) * velo[k - 1] * b;
                        }
                    }
                }
            }
            for j in 1..=3 {
                u[i - 1][i - 1] -= dv(j) * m(j) * db(j);
                u[i - 1][j - 1] -= dv(j) * m(i) * db(i);
                u[i - 1][i - 1] -= mu * m(j) * nd(p, j, j);
                u[i - 1][j - 1] -= mu * m(i) * nd(p, j, i);
            }
            for j in [1, 3] {
                for l in [1, 3] {
                    u[i - 1][i - 1] += mu * m(j) * symb(j, j, l) * db(l);
                    u[i - 1][l - 1] -= mu * m(j) * symb(l, j, i) * db(j);
                    u[i - 1][l - 1] -= mu * m(j) * symb(l, j, i) * db(j);
                    u[i - 1][l - 1] -= mu * m(j) * dsymb(l, j, i, j) * b;
                    u[i - 1][j - 1] += mu * m(i) * symb(j, i, l) * db(l);
                    u[i - 1][l - 1] -= mu * m(i) * symb(l, j, j) * db(i);
                    u[i - 1][l - 1] -= mu * m(i) * symb(l, i, j) * db(j);
                    u[i - 1][l - 1] -= mu * m(i) * dsymb(l, j, j, i) * b;
                    for mm in [1, 3] {
                        u[i - 1][l - 1] -= mu * m(j) * symb(j, mm, i) * symb(l, j, mm) * b;
                        u[i - 1][l - 1] += mu * m(j) * symb(j, j, mm) * symb(l, mm, i) * b;
                        u[i - 1][l - 1] -= mu * m(i) * symb(mm, i, j) * symb(l, j, mm) * b;
                        u[i - 1][l - 1] += mu * m(i) * symb(j, i, mm) * symb(l, mm, j) * b;
                    }
                }
                for l in [1, 3] {
                    u[i - 1][l - 1] -= dv(j) * (m(j) * b * symb(j, l, i) + m(i) * b * symb(i, l, j));
                }
            }
        }
        let w = &mut sw[p];
        for i in 1..=3 {
            if convect {
                w[i - 1][3] += density * db(i);
                for j in 1..=3 {
                    w[i - 1][i - 1] += density * db(j) * velo[j - 1];
                    for k in [1, 3] {
                        w[i - 1][k - 1] -= density * symb(i, j, k) * b * velo[j - 1];
                    }
                }
            } else {
                w[i - 1][3] += db(i);
            }
            for j in 1..=3 {
                w[i - 1][i - 1] += dv(j) * m(j) * db(j);
                w[i - 1][j - 1] += dv(j) * m(j) * db(i);
                w[i - 1][i - 1] -= mu * m(j) * nd(p, j, j);
                w[i - 1][j - 1] -= mu * m(j) * nd(p, j, i);
            }
            for j in [1, 3] {
                for l in [1, 3] {
                    w[i - 1][i - 1] -= mu * m(j) * symb(j, j, l) * db(l);
                    w[i - 1][l - 1] -= mu * m(j) * symb(i, j, l) * db(j);
                    w[i - 1][l - 1] -= mu * m(j) * symb(i, j, l) * db(j);
                    w[i - 1][l - 1] -= mu * m(j) * dsymb(i, j, l, j) * b;
                    w[i - 1][j - 1] -= mu * m(j) * symb(i, j, l) * db(l);
                    w[i - 1][l - 1] -= mu * m(j) * symb(i, j, l) * db(j);
                    w[i - 1][l - 1] -= mu * m(j) * symb(j, j, l) * db(i);
                    w[i - 1][l - 1] -= mu * m(j) * dsymb(i, j, l, j) * b;
                    for mm in [1, 3] {
                        w[i - 1][l - 1] += mu * m(j) * symb(i, j, mm) * symb(mm, j, l) * b;
                        w[i - 1][l - 1] += mu * m(j) * symb(j, j, mm) * symb(mm, i, l) * b;
                        w[i - 1][l - 1] += mu * m(j) * symb(j, j, mm) * symb(mm, i, l) * b;
                        w[i - 1][l - 1] += mu * m(j) * symb(i, j, mm) * symb(mm, j, l) * b;
                    }
                }
                for l in [1, 3] {
                    w[i - 1][l - 1] += dv(j) * (m(j) * b * symb(i, j, l) + m(i) * b * symb(j, i, l));
                }
            }
        }
    }
    Stab { tau, delta, su, sw }
}

/// `NSCondensateTransient( N, Nb, dim, dt, M, K, F, xprev, x, BubblePrev,
/// BubbleCur )` (MatrixAssembly.F90:832-906): the backward Euler terms of the
/// whole retained and bubble block, `K + M/dt` and `F + M xfull/dt` with
/// `xfull` the retained dofs' previous timestep values (`xprev`, `dim + 1`
/// per node) and the bubbles' own (`bubble_prev`, `dim` per bubble), then
/// [`ns_condensate`]. `bubble_cur` gets the bubbles recovered from the
/// retained dofs `x` of the current iterate, `Kbb^-1 (Fb - Kbl x)`.
#[allow(clippy::too_many_arguments)]
pub fn ns_condensate_transient(
    n: usize,
    nb: usize,
    dim: usize,
    dt: f64,
    local: &mut LocalSystem,
    xprev: &[f64],
    x: &[f64],
    bubble_prev: &[f64],
    bubble_cur: &mut [f64],
) -> Result<(), FlowError> {
    if nb == 0 {
        return Ok(());
    }
    let c = dim + 1;
    let m = local.n;
    let nl = c * n;
    let nbd = nb * dim;
    let nt = (n + nb) * c;
    if m < nt || xprev.len() != nl || x.len() != nl || bubble_prev.len() != nbd || bubble_cur.len() != nbd {
        return Err(FlowError::Unsupported("NSCondensateTransient: inconsistent block sizes".into()));
    }
    let mass = local
        .mass
        .take()
        .ok_or_else(|| FlowError::Unsupported("NSCondensateTransient without a mass matrix".into()))?;
    let bdofs: Vec<usize> = (0..nb).flat_map(|p| (0..dim).map(move |i| c * p + i + nl)).collect();
    let mut xfull = vec![0.0; nt];
    xfull[..nl].copy_from_slice(xprev);
    for (q, &b) in bdofs.iter().enumerate() {
        xfull[b] = bubble_prev[q];
    }
    // K(1:nt,1:nt) = K + M/dt; F(1:nt) = F + MATMUL(M, xlfull)/dt.
    for r in 0..nt {
        let mut s = 0.0;
        for (col, xc) in xfull.iter().enumerate() {
            s += mass[r * m + col] * xc;
        }
        local.force[r] += s / dt;
        for col in 0..nt {
            local.stiff[r * m + col] += mass[r * m + col] / dt;
        }
    }
    // BubbleCur = MATMUL(Kbb^-1, Fb - MATMUL(Kbl, xl)).
    let k = &local.stiff;
    let mut kbb = vec![0.0; nbd * nbd];
    for (j, &bj) in bdofs.iter().enumerate() {
        for (i, &bi) in bdofs.iter().enumerate() {
            kbb[i + j * nbd] = k[bi * m + bj];
        }
    }
    elmer_fe::invert_matrix(&mut kbb, nbd)
        .ok_or_else(|| FlowError::Unsupported("NSCondensateTransient: singular bubble block".into()))?;
    let v: Vec<f64> = bdofs
        .iter()
        .map(|&bi| {
            let mut s = 0.0;
            for (col, xc) in x.iter().enumerate() {
                s += k[bi * m + col] * xc;
            }
            local.force[bi] - s
        })
        .collect();
    for (i, cur) in bubble_cur.iter_mut().enumerate() {
        let mut s = 0.0;
        for (j, vj) in v.iter().enumerate() {
            s += kbb[i + j * nbd] * vj;
        }
        *cur = s;
    }
    ns_condensate(n, nb, dim, local)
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

#[cfg(test)]
mod tests {
    use super::*;

    /// One node and one bubble of a 1-D velocity: `[u, p, ub, pb]`. The time
    /// terms go on the whole block, the bubble is recovered from the
    /// current iterate and eliminated from the retained block.
    #[test]
    fn transient_condensation_integrates_the_bubble_history() {
        let k = [
            4.0, 1.0, 2.0, 0.0, //
            1.0, 3.0, 1.0, 0.0, //
            2.0, 1.0, 5.0, 0.0, //
            0.0, 0.0, 0.0, 1.0,
        ];
        let m = [
            1.0, 0.0, 0.5, 0.0, //
            0.0, 0.0, 0.0, 0.0, //
            0.5, 0.0, 2.0, 0.0, //
            0.0, 0.0, 0.0, 0.0,
        ];
        let f = [1.0, 2.0, 3.0, 0.0];
        let dt = 0.5;
        let (xprev, x, bprev) = ([0.2, 0.1], [0.3, -0.4], [0.7]);
        let mut local = LocalSystem::zeros(4);
        local.stiff = k.to_vec();
        local.mass = Some(m.to_vec());
        local.force = f.to_vec();
        let mut bcur = [0.0];
        ns_condensate_transient(1, 1, 1, dt, &mut local, &xprev, &x, &bprev, &mut bcur).unwrap();

        let xfull = [xprev[0], xprev[1], bprev[0], 0.0];
        let kk = |r: usize, c: usize| k[r * 4 + c] + m[r * 4 + c] / dt;
        let ff = |r: usize| f[r] + (0..4).map(|c| m[r * 4 + c] * xfull[c]).sum::<f64>() / dt;
        let expect_b = (ff(2) - kk(2, 0) * x[0] - kk(2, 1) * x[1]) / kk(2, 2);
        assert!((bcur[0] - expect_b).abs() < 1e-13);
        assert_eq!(local.n, 2);
        for r in 0..2 {
            assert!((local.force[r] - (ff(r) - kk(r, 2) * ff(2) / kk(2, 2))).abs() < 1e-13);
            for c in 0..2 {
                let want = kk(r, c) - kk(r, 2) * kk(2, c) / kk(2, 2);
                assert!((local.stiff[r * 2 + c] - want).abs() < 1e-13);
            }
        }
    }
}
