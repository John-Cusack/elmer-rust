//! `NavierStokesCylindricalCompose` (NavierStokesCylindrical.F90:58) for
//! `Coordinate System = Cylindric Symmetric` and `Axi Symmetric`: the
//! incompressible Navier-Stokes equations in the (r, z) plane, assembled
//! with `dim = 3`, `c = 4` (`u_r`, `u_z`, `u_phi`, p). Cylindric symmetry
//! keeps the swirl velocity, four dofs per basis function; axisymmetry
//! drops it, three dofs (`IMap = (1, 2, 4)`).
//!
//! Ported: the p-bubble formulation (`Stabilization Method = pbubbles` on
//! p elements whose bubbles are condensed locally), the stabilized one
//! (`Stabilization Method = stabilized`: the `SU` / `SW` residual and
//! weight terms, `Tau` and `Delta` with `Element % hK` and
//! `StabilizationMK`, NavierStokesCylindrical.F90:229-552, 755-776,
//! 852-858), Stokes and Navier-Stokes with Picard or Newton linearization,
//! the `Gradp Discretization` variant, body forces, mesh velocity, the
//! Lorentz force (:340-374), the mass matrix of a transient run (:571-576,
//! 750, 780-791), artificial compressibility (`PseudoCompressible`,
//! :310-313, 738-740, 833-835); and [`ns_condensate`] (`NSCondensate`,
//! MatrixAssembly.F90:777); and [`cylindric_boundary_local`]
//! (`NavierStokesCylindricalBoundary`, :903-1124). The legacy-bubble and
//! P2/P1 formulations,
//! compressible models, porous drag and potential forces are refused by the
//! solver.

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
    /// `Stabilization Method = stabilized`: the element's `hK` and
    /// `StabilizationMK`; `None` for pbubbles.
    pub stab: Option<StabParams>,
    /// `MagneticForce`: the nodal data of `LorentzForce`.
    pub lorentz: Option<LorentzNodal<'a>>,
    /// Assemble `MassMatrix` too (a transient run).
    pub want_mass: bool,
    /// `PseudoCompressible`: the nodal pressure and compressibility.
    pub pseudo: Option<PseudoCompressible<'a>>,
}

/// Artificial compressibility (`Compressibility Model = Artificial
/// Compressible`): the continuity equation gets `Compress (p - P)` with
/// `Compress = Density * NodalCompressibility` at the point and `P` the
/// `NodalPressure` FlowSolve passes (its PseudoPressure, or the material's
/// `Artificial Pressure`).
pub struct PseudoCompressible<'a> {
    pub pressure: &'a [f64],
    pub compressibility: &'a [f64],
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
    if inp.lorentz.is_some() && !inp.swirl {
        // The Lorentz force's azimuthal component without the swirl dof
        // has no verifying case.
        return Err(FlowError::Unsupported("Axi Symmetric FlowSolve with the Lorentz force".into()));
    }
    if inp.stab.is_some() && inp.bubbles > 0 {
        return Err(FlowError::Unsupported("stabilization and p bubbles both".into()));
    }
    // The element matrix's dofs per basis function, and the rows and
    // columns of the 4x4 nodal blocks they take (`IMap`).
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
    out.mass = inp.want_mass.then(|| vec![0.0; nd * nd]);
    out.damp = None;
    if let Some(ps) = &inp.pseudo {
        for (what, got) in [("pressure", ps.pressure.len()), ("compressibility", ps.compressibility.len())] {
            if got != n {
                return Err(FlowError::NodalLength { what, expected: n, got });
            }
        }
    }
    let kind = if inp.swirl { CoordinateKind::CylindricSymmetric } else { CoordinateKind::AxisSymmetric };
    let csys = CoordinateSystem { kind, dim: 2 };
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
        // :310-313: the point's pressure and `Compress`.
        let (pressure, compress) = match &inp.pseudo {
            Some(ps) => (sum_n(&|k| ps.pressure[k] * phi[k]), density * sum_n(&|k| ps.compressibility[k] * phi[k])),
            None => (0.0, 0.0),
        };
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
        let lrf = inp.lorentz.as_ref().map(|l| lorentz_force(l, &phi[..n], &dphi[..n], inp.xyz, true));
        // Force(1:4); without the swirl Force(3) = 0 and Force(4) the
        // continuity load.
        let mut force = [0.0; 4];
        for (i, f) in force.iter_mut().enumerate() {
            if i == 2 && !inp.swirl {
                continue;
            }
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
                swirl: inp.swirl,
            })
        });

        for p in 0..nbasis {
            for q in 0..nbasis {
                let (bp, bq) = (phi[p], phi[q]);
                let (dp, dq) = (dphi[p], dphi[q]);
                let base_p = bp;
                // Mass(i,i) = Density Basis(q) Basis(p), i = 1..DIM (3).
                let mut mass = [[0.0f64; 4]; 4];
                for (i, row) in mass.iter_mut().enumerate().take(3) {
                    row[i] = density * bq * bp;
                }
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
                // Artificial compressibility (:738-740).
                if inp.pseudo.is_some() {
                    a[3][3] += compress * bq * bp;
                }
                // Stabilization (:755-776); `Mass` only matters transient.
                if let Some(st) = &stab {
                    let (tau, delta) = (st.tau, st.delta);
                    for i in 1..=3 {
                        for j in 1..=4 {
                            mass[j - 1][i - 1] += tau * density * bq * st.sw[p][i - 1][j - 1];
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
                for (i, &ri) in imap.iter().enumerate() {
                    for (j, &cj) in imap.iter().enumerate() {
                        out.stiff[(k_out * p + i) * nd + k_out * q + j] += s * a[ri][cj];
                    }
                }
                if let Some(m) = out.mass.as_mut() {
                    for (i, &ri) in imap.iter().enumerate() {
                        for (j, &cj) in imap.iter().enumerate() {
                            m[(k_out * p + i) * nd + k_out * q + j] += s * mass[ri][cj];
                        }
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
        match &stab {
            None => {
                for p in 0..nbasis {
                    let mut load = [0.0; 4];
                    for (l, &f) in load.iter_mut().zip(&force) {
                        *l = density * f * phi[p];
                    }
                    // :833-835.
                    if inp.pseudo.is_some() {
                        load[3] += pressure * phi[p] * compress;
                    }
                    for (i, &ri) in imap.iter().enumerate() {
                        out.force[k_out * p + i] += s * load[ri];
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
                    if inp.pseudo.is_some() {
                        load[3] += pressure * phi[p] * compress;
                    }
                    for i in 0..3 {
                        for (j, l) in load.iter_mut().enumerate() {
                            *l += st.tau * density * force[i] * st.sw[p][i][j];
                        }
                    }
                    for (i, &ri) in imap.iter().enumerate() {
                        out.force[k_out * p + i] += s * load[ri];
                    }
                }
            }
        }
    }

    // PBubbles: the bubbles carry no pressure.
    for i in n..nbasis {
        let k = k_out * i + k_out - 1;
        for j in 0..nd {
            out.stiff[k * nd + j] = 0.0;
            out.stiff[j * nd + k] = 0.0;
            if let Some(m) = out.mass.as_mut() {
                m[k * nd + j] = 0.0;
                m[j * nd + k] = 0.0;
            }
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
    /// `CylindricSymmetry`: without it the `u_phi` columns of `SU` and `SW`
    /// are zero.
    swirl: bool,
}

/// `Tau`, `Delta`, `SU(p,i,j)` and `SW(p,i,j)` (0-based) at one point.
struct Stab {
    tau: f64,
    delta: f64,
    su: Vec<[[f64; 4]; 4]>,
    sw: Vec<[[f64; 4]; 4]>,
}

/// NavierStokesCylindrical.F90:399-552 with `DIM = 3`, cylindric or axi
/// symmetry; the Fortran's 1-based indices are kept in the loops.
fn stabilization(inp: &StabInput<'_>) -> Stab {
    let StabInput { st, n, phi, dphi, dnodal, viscosity, density, velo, dvelodx, metric, ci, convect, newton, swirl, .. } = *inp;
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
    if !swirl {
        for (u, w) in su.iter_mut().zip(sw.iter_mut()) {
            for i in 0..3 {
                u[i][2] = 0.0;
                w[i][2] = 0.0;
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

/// What `NavierStokesCylindricalBoundary` reads for one boundary element,
/// at its nodes.
pub struct CylindricBoundaryInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `CylindricSymmetric`: `dim = 3`, four dofs per node; else the
    /// axisymmetric `dim = 2`, three.
    pub swirl: bool,
    /// `Pressure 1..3`: `LoadVector(1:3)`. (`Mass Flux`, `LoadVector(4)`,
    /// goes to `Force(c)`, which nothing assembles.)
    pub traction: &'a [[f64; 3]],
    /// `External Pressure` (or `Normal Pressure`).
    pub ext_pressure: &'a [f64],
    /// `Surface Tension Coefficient` (`NodalAlpha`).
    pub alpha: &'a [f64],
    /// `NodalBeta`, whose tangential derivative is a force.
    pub beta: &'a [f64],
    /// `Slip Coefficient 1..3`.
    pub slip: &'a [[f64; 3]],
    pub normal_tangential: bool,
    /// A point inside the parent element, for `NormalVector(..., .TRUE.)`.
    pub parent_center: Option<[f64; 3]>,
}

/// `NavierStokesCylindricalBoundary` (NavierStokesCylindrical.F90:903-
/// 1124): the traction, normal force, slip and surface tension terms of a
/// boundary element in `Axi Symmetric` or `Cylindric Symmetric`
/// coordinates, `s = SqrtMetric detJ w` on `GaussPoints(Element)`. `out`
/// is `n * c` square (`c = dim + 1`), with no mass matrix.
pub fn cylindric_boundary_local(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    inp: &CylindricBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), FlowError> {
    let n = inp.xyz.len();
    let dim = if inp.swirl { 3 } else { 2 };
    let c = dim + 1;
    for (what, got) in [
        ("traction", inp.traction.len()),
        ("external pressure", inp.ext_pressure.len()),
        ("surface tension coefficient", inp.alpha.len()),
        ("surface tension beta", inp.beta.len()),
        ("slip coefficient", inp.slip.len()),
    ] {
        if got != n {
            return Err(FlowError::NodalLength { what, expected: n, got });
        }
    }
    if points.is_empty() {
        return Err(FlowError::NoQuadrature(inp.etype.0));
    }
    let nd = n * c;
    *out = LocalSystem::zeros(nd);
    let kind = if inp.swirl { CoordinateKind::CylindricSymmetric } else { CoordinateKind::AxisSymmetric };
    let csys = CoordinateSystem { kind, dim: 2 };
    let has_slip = inp.slip.iter().any(|v| v[..dim].iter().any(|&x| x != 0.0));
    let nt = inp.normal_tangential;
    // The normal enters through the normal force and the n-t directions.
    let need_normal = nt || inp.ext_pressure.iter().any(|&p| p != 0.0);
    let parent_center = match (need_normal, inp.parent_center) {
        (true, None) => {
            return Err(FlowError::Unsupported(
                "a normal force on a boundary element with no parent (normal orientation)".into(),
            ))
        }
        (_, pc) => pc,
    };
    let mut be = BasisEval::default();
    for qp in points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(FlowError::Basis)?;
        let phi = &be.basis[..n];
        let dphi = &be.dbasis_dx[..n];
        let sum_n = |f: &dyn Fn(usize) -> f64| (0..n).fold(0.0, |acc, k| acc + f(k));
        let x = sum_n(&|k| inp.xyz[k][0] * phi[k]);
        let y = sum_n(&|k| inp.xyz[k][1] * phi[k]);
        let z = sum_n(&|k| inp.xyz[k][2] * phi[k]);
        let ci = csys.info(x, y, z);
        let s = ci.sqrt_metric * be.det_j * qp.weight;
        let mut tangent_force = [0.0; 3];
        for (i, t) in tangent_force.iter_mut().enumerate().take(dim) {
            *t = sum_n(&|k| inp.beta[k] * dphi[k][i]);
        }
        let mut force = [0.0; 3];
        for (i, f) in force.iter_mut().enumerate().take(dim) {
            *f += sum_n(&|k| inp.traction[k][i] * phi[k]);
        }
        let mut normal = [0.0; 3];
        let mut vects = [[0.0; 3]; 3];
        if let Some(pc) = parent_center.filter(|_| need_normal) {
            normal = crate::boundary::outward_normal(inp.etype, inp.xyz, qp.uvw, pc)?;
            vects[0] = normal;
            if inp.etype.family() == 2 {
                vects[1] = [normal[1], -normal[0], 0.0];
            } else {
                let (t1, t2) = crate::boundary::tangent_directions(normal);
                vects[1] = t1;
                vects[2] = t2;
            }
        }
        let ext = sum_n(&|k| inp.ext_pressure[k] * phi[k]);
        if nt {
            force[0] += ext;
        } else {
            for i in 0..dim {
                force[i] += ext * normal[i];
            }
        }
        let alpha = sum_n(&|k| inp.alpha[k] * phi[k]);
        if has_slip {
            for p in 0..n {
                for q in 0..n {
                    for i in 0..dim {
                        let slip = sum_n(&|k| inp.slip[k][i] * phi[k]);
                        if nt {
                            let vect = vects[i];
                            for j in 0..dim {
                                for k in 0..dim {
                                    out.stiff[(p * c + j) * nd + q * c + k] +=
                                        s * slip * phi[q] * phi[p] * vect[j] * vect[k];
                                }
                            }
                        } else {
                            out.stiff[(p * c + i) * nd + q * c + i] += s * slip * phi[q] * phi[p];
                        }
                    }
                }
            }
        }
        let symb313 = ci.symbols[2][0][2];
        for q in 0..n {
            for i in 0..dim {
                let k = q * c + i;
                if nt {
                    for j in 0..dim {
                        out.force[q * c + j] += s * phi[q] * force[i] * vects[i][j];
                    }
                } else {
                    out.force[k] += s * phi[q] * force[i];
                }
                out.force[k] -= s * alpha * dphi[q][i];
                out.force[k] += s * tangent_force[i] * phi[q];
            }
            out.force[q * c] -= s * alpha * phi[q] * symb313;
        }
    }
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
