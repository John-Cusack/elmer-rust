//! `MagneticSolver` of the `MagneticSolve` module
//! (fem/src/modules/MagneticSolve/MagneticSolve.F90): the MHD induction
//! equation for the three components of the `Magnetic Field` `B`,
//! `curl(curl(B) / (sigma mu)) - curl(u x (B + B_applied)) = f`, the
//! velocity `u` taken from FlowSolve's `Velocity 1..3`. After the
//! iterations the exported `Lorentz Force` gets the nodal Lorentz force
//! (`LorentzForceNodal`).
//!
//! Ported: Cartesian coordinates (`MaxwellCompose`, Maxwell.F90:57) and
//! `Cylindric Symmetric` ones (`MaxwellAxiSCompose`, MaxwellAxiS.F90:60),
//! `Magnetic Bodyforce` loads, steady and transient runs (the mass matrix
//! and `Default1stOrderTime`), and in Cartesian coordinates the `Electric
//! Current` output (`Curl`, Differentials.F90:553).
//!
//! Refused: other coordinate systems (`MaxwellGeneralCompose`), `Magnetic
//! Force BC`, `Relative Permeability`, `User Defined Velocity`, `Mesh
//! Velocity`, `Magnetic Flux Density` fields, the `Electric Current` output
//! in axial symmetry (`AxiSCurl`), the `E Field` output
//! (`ComputeNodalField`) and `Averaged Lorentz Force`.

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

use crate::lorentz::{lorentz_force, LorentzNodal};

const CALLER: &str = "MagneticSolve";

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m)
}

pub fn factory(_p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(MagneticSolver))
}

pub struct MagneticSolver;

/// `GetScalarLocalSolution(x, name)`: the field at the element nodes, zero
/// off its permutation or when there is no such field.
fn local(ctx: &SolverCtx<'_>, name: &str, nodes: &[u32]) -> Vec<f64> {
    let Some(c) = ctx.component(name) else { return vec![0.0; nodes.len()] };
    nodes
        .iter()
        .map(|&k| {
            let s = c.perm.map_or(k, |p| p.get(k as usize).copied().unwrap_or(NO_DOF));
            if s == NO_DOF {
                0.0
            } else {
                c.get(s as usize)
            }
        })
        .collect()
}

fn nodal(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    Ok(match p {
        Some(p) => ctx.real_at_nodes(p, key, e)?.unwrap_or_else(|| vec![0.0; n]),
        None => vec![0.0; n],
    })
}

/// The coordinate systems the solver assembles in.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Coords {
    Cartesian,
    CylindricSymmetric,
}

/// `CurrentCoordinateSystem()` of the simulation, refused beyond
/// Cartesian and `Cylindric Symmetric`.
pub fn coords(sim: &ParamMap) -> Result<Coords, SolverError> {
    match sim.string("coordinate system").map(elmer_core::normalize_key).as_deref() {
        None => Ok(Coords::Cartesian),
        Some(c) if c.starts_with("cartesian") => Ok(Coords::Cartesian),
        Some("cylindric symmetric") => Ok(Coords::CylindricSymmetric),
        Some(c) => Err(unsupported(format!("Coordinate System = {c} (MaxwellGeneralCompose)"))),
    }
}

/// The nodal data of one element of `MaxwellCompose` / `MaxwellAxiSCompose`.
pub struct MaxwellInput<'a> {
    /// `Conductivity * Permeability` at the nodes.
    pub conductivity: &'a [f64],
    /// `Mx, My, Mz`: the applied field at the nodes.
    pub applied: &'a [[f64; 3]],
    /// `U, V, W`: the velocity at the nodes.
    pub velocity: &'a [[f64; 3]],
    /// `LoadVector(1:3, 1:n)`: the `Magnetic Bodyforce` at the nodes.
    pub load: &'a [[f64; 3]],
}

/// One Gauss point: the weight `s = detJ * w`, basis, gradients and the
/// point's coordinates.
pub struct Point<'a> {
    pub s: f64,
    pub basis: &'a [f64],
    pub dbasis: &'a [[f64; 3]],
}

fn sum(n: usize, f: impl Fn(usize) -> f64) -> f64 {
    (0..n).fold(0.0, |acc, k| acc + f(k))
}

/// The mass term of one Gauss point of `MaxwellCompose` (Maxwell.F90:
/// 247-249) and `MaxwellAxiSCompose` (MaxwellAxiS.F90:225-227), `M(i,i) +=
/// s Basis(q) Basis(p)`, added to `mass` (`3n` square, dof `3p + i`).
pub fn maxwell_mass_point(s: f64, basis: &[f64], mass: &mut [f64]) {
    const DIM: usize = 3;
    let n = basis.len();
    let nd = DIM * n;
    for p in 0..n {
        for q in 0..n {
            for i in 0..DIM {
                mass[(DIM * p + i) * nd + DIM * q + i] += s * basis[q] * basis[p];
            }
        }
    }
}

/// One Gauss point of `MaxwellCompose` (Maxwell.F90:120-270), added to
/// `local` (`3n` square, dof `3p + i`).
pub fn maxwell_point(pt: &Point<'_>, inp: &MaxwellInput<'_>, local: &mut LocalSystem) {
    const DIM: usize = 3;
    let n = inp.conductivity.len();
    let nd = DIM * n;
    let (s, b, db) = (pt.s, pt.basis, pt.dbasis);
    let mfield: [f64; 3] = std::array::from_fn(|c| sum(n, |k| inp.applied[k][c] * b[k]));
    let mut dmf = [[0.0; 3]; 3];
    let mut dv = [[0.0; 3]; 3];
    for i in 0..3 {
        for c in 0..3 {
            dmf[c][i] = sum(n, |k| inp.applied[k][c] * db[k][i]);
        }
    }
    let velo: [f64; 3] = std::array::from_fn(|c| sum(n, |k| inp.velocity[k][c] * b[k]));
    for i in 0..3 {
        for c in 0..3 {
            dv[c][i] = sum(n, |k| inp.velocity[k][c] * db[k][i]);
        }
    }
    let force: [f64; 3] = std::array::from_fn(|i| sum(n, |k| inp.load[k][i] * b[k]));
    let cond = sum(n, |k| inp.conductivity[k] * b[k]);
    for p in 0..n {
        for q in 0..n {
            let a = |i: usize, j: usize| (DIM * p + i) * nd + DIM * q + j;
            for i in 0..DIM {
                for j in 0..DIM {
                    local.stiff[a(i, i)] += s * db[q][j] * db[p][j] / cond;
                }
            }
            for i in 0..DIM {
                for j in 0..DIM {
                    local.stiff[a(i, j)] -= s * b[q] * dv[i][j] * b[p];
                    local.stiff[a(i, i)] += s * velo[j] * db[q][j] * b[p];
                }
            }
        }
    }
    for (p, &bp) in b.iter().enumerate().take(n) {
        let r = |i: usize| DIM * p + i;
        for i in 0..DIM {
            local.force[r(i)] += s * force[i] * bp;
        }
        for i in 0..DIM {
            for j in 0..DIM {
                local.force[r(i)] += s * mfield[j] * dv[i][j] * bp;
                local.force[r(i)] -= s * velo[j] * dmf[i][j] * bp;
            }
        }
    }
}

/// One Gauss point of `MaxwellAxiSCompose` (MaxwellAxiS.F90:150-285),
/// `r` the point's radius and `pt.s` its `r * detJ * w`.
pub fn maxwell_axis_point(pt: &Point<'_>, r: f64, inp: &MaxwellInput<'_>, local: &mut LocalSystem) {
    const DIM: usize = 3;
    let n = inp.conductivity.len();
    let nd = DIM * n;
    let (s, b, db) = (pt.s, pt.basis, pt.dbasis);
    let mfield: [f64; 3] = std::array::from_fn(|c| sum(n, |k| inp.applied[k][c] * b[k]));
    let mut dmf = [[0.0; 3]; 3];
    for i in 0..3 {
        for c in 0..3 {
            dmf[c][i] = sum(n, |k| inp.applied[k][c] * db[k][i]);
        }
    }
    let mut velo: [f64; 3] = std::array::from_fn(|c| sum(n, |k| inp.velocity[k][c] * b[k]));
    let mut dv = [[0.0; 3]; 3];
    for i in 0..3 {
        dv[0][i] = sum(n, |k| inp.velocity[k][0] * db[k][i]);
        dv[1][i] = sum(n, |k| inp.velocity[k][1] * db[k][i]);
        dv[2][i] = r * sum(n, |k| inp.velocity[k][2] * db[k][i]);
    }
    // `dVelodx(3,1) = Velo(3) + dVelodx(3,1)`.
    dv[2][0] += velo[2];
    velo[2] *= r;
    let force: [f64; 3] = std::array::from_fn(|i| sum(n, |k| inp.load[k][i] * b[k]));
    let cond = sum(n, |k| inp.conductivity[k] * b[k]);
    for p in 0..n {
        for q in 0..n {
            let a = |i: usize, j: usize| (DIM * p + i) * nd + DIM * q + j;
            for i in 0..DIM {
                local.stiff[a(i, i)] += (s * (db[q][0] * db[p][0] + db[q][1] * db[p][1])) / cond;
                if i != 1 {
                    local.stiff[a(i, i)] += (s * b[q] * b[p] / (r * r)) / cond;
                }
            }
            for i in 0..DIM {
                local.stiff[a(i, 0)] -= s * b[q] * dv[i][0] * b[p];
                local.stiff[a(i, 1)] -= s * b[q] * dv[i][1] * b[p];
                local.stiff[a(i, i)] += s * (velo[0] * db[q][0] + velo[1] * db[q][1]) * b[p];
            }
            local.stiff[a(2, 2)] -= s * b[q] * velo[0] * b[p] / r;
            local.stiff[a(2, 0)] += s * b[q] * velo[2] * b[p] / r;
        }
    }
    for (p, &bp) in b.iter().enumerate().take(n) {
        let rr = |i: usize| DIM * p + i;
        for i in 0..DIM {
            local.force[rr(i)] += s * force[i] * bp;
        }
        for i in 0..DIM {
            local.force[rr(i)] +=
                s * (mfield[0] * dv[i][0] + mfield[1] * dv[i][1] - velo[0] * dmf[i][0] - velo[1] * dmf[i][1]) * bp;
        }
        local.force[rr(2)] += s * (mfield[2] * velo[0] - mfield[0] * velo[2]) * bp / r;
    }
}

impl Solver for MagneticSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let cs = coords(ctx.simulation_params())?;
        let (dofs, perm) = {
            let v = ctx.primary().ok_or_else(|| fatal("no variable"))?;
            (v.dofs, v.perm.map(|q| q.to_vec()))
        };
        if dofs != 3 {
            return Err(fatal("the magnetic field needs 3 dofs (Variable DOFs = 3)"));
        }
        for name in ["e field", "magnetic flux density 1", "mesh velocity 1"] {
            if ctx.component(name).is_some() {
                return Err(unsupported(format!("a {name} field")));
            }
        }
        let current = ctx.variable("electric current").map(|v| v.dofs);
        if current.is_some() && cs == Coords::CylindricSymmetric {
            return Err(unsupported("the Electric Current output in axial symmetry (AxiSCurl)"));
        }
        if current.is_some_and(|d| d != 3) {
            return Err(unsupported("an Electric Current without 3 dofs"));
        }
        let model = &ctx.sim.model;
        if model.materials.iter().any(|m| m.get("relative permeability").is_some()) {
            return Err(unsupported("Relative Permeability"));
        }
        if model.equations.iter().any(|q| q.logical("user defined velocity") == Some(true)) {
            return Err(unsupported("User Defined Velocity"));
        }
        if model.boundary_conditions.iter().any(|b| b.logical("magnetic force bc") == Some(true)) {
            return Err(unsupported("Magnetic Force BC"));
        }
        if model.body_forces.iter().any(|b| b.logical("averaged lorentz force") == Some(true)) {
            return Err(unsupported("Averaged Lorentz Force"));
        }
        let p = ctx.params().clone();
        let force_name = p.string("force variable name").map_or_else(|| "lorentz force".to_string(), elmer_core::normalize_key);
        let velo_name = p.string("velocity solution name").map_or_else(|| "velocity".to_string(), elmer_core::normalize_key);
        let nonlinear_tol = p.real("nonlinear system convergence tolerance").unwrap_or(0.0);
        let nonlinear_iter = p.integer("nonlinear system max iterations").unwrap_or(0);
        let mut unorm = ctx.convergence().map_or(0.0, |c| c.norm);
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut be = BasisEval::default();
        for iter in 1..=nonlinear_iter {
            ctx.info(CALLER, " ", 4);
            ctx.info(CALLER, " ", 4);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, &format!(" Magnetic induction iteration: {iter:>11}"), 4);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, " ", 4);
            ctx.default_initialize()?;
            for &e in &elems {
                let el = ctx.mesh.element(e);
                let nodes = el.nodes.to_vec();
                let etype = el.etype;
                let n = nodes.len();
                let (mat, bf) = {
                    let bp = ctx.body_params(e).ok_or_else(|| fatal("an element without a body"))?;
                    (bp.material.cloned(), bp.body_force.cloned())
                };
                let mat = mat.as_ref();
                let permeability = nodal(ctx, mat, "magnetic permeability", e, n)?;
                let conductivity = match mat.and_then(|m| ctx.real_at_nodes(m, "electrical conductivity", e).transpose()) {
                    Some(c) => {
                        ctx.warn(CALLER, "Use electric conductivity instead of electrical");
                        c?
                    }
                    None => nodal(ctx, mat, "electric conductivity", e, n)?,
                };
                let am: [Vec<f64>; 3] = [
                    nodal(ctx, mat, "applied magnetic field 1", e, n)?,
                    nodal(ctx, mat, "applied magnetic field 2", e, n)?,
                    nodal(ctx, mat, "applied magnetic field 3", e, n)?,
                ];
                // `Mx(1:n) = Mx(1:n) + ExBx(1:n)`, the (refused, so zero)
                // `Magnetic Flux Density`.
                let applied: Vec<[f64; 3]> = (0..n).map(|k| [am[0][k] + 0.0, am[1][k] + 0.0, am[2][k] + 0.0]).collect();
                let uv: [Vec<f64>; 3] = std::array::from_fn(|c| local(ctx, &format!("{velo_name} {}", c + 1), &nodes));
                let velocity: Vec<[f64; 3]> = (0..n).map(|k| [uv[0][k], uv[1][k], uv[2][k]]).collect();
                let mut load = vec![[0.0; 3]; n];
                if let Some(bf) = &bf {
                    for c in 0..3 {
                        if let Some(f) = ctx.real_at_nodes(bf, &format!("magnetic bodyforce {}", c + 1), e)? {
                            for (l, v) in load.iter_mut().zip(f) {
                                l[c] += v;
                            }
                        }
                    }
                }
                let cp: Vec<f64> = conductivity.iter().zip(&permeability).map(|(c, m)| c * m).collect();
                let inp = MaxwellInput { conductivity: &cp, applied: &applied, velocity: &velocity, load: &load };
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| fatal("no FE backend"))?;
                let mut lsys = LocalSystem::zeros(3 * n);
                let mut mass = vec![0.0; 9 * n * n];
                for qp in fe.quadrature.gauss_points(etype, None) {
                    fe.basis.eval(etype, &xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let (basis, dbasis) = (&be.basis[..n], &be.dbasis_dx[..n]);
                    match cs {
                        Coords::Cartesian => {
                            let s = be.det_j * qp.weight;
                            maxwell_mass_point(s, basis, &mut mass);
                            maxwell_point(&Point { s, basis, dbasis }, &inp, &mut lsys)
                        }
                        Coords::CylindricSymmetric => {
                            let r = (0..n).fold(0.0, |acc, k| acc + basis[k] * xyz[k][0]);
                            let s = r * be.det_j * qp.weight;
                            maxwell_mass_point(s, basis, &mut mass);
                            maxwell_axis_point(&Point { s, basis, dbasis }, r, &inp, &mut lsys);
                        }
                    }
                }
                if transient {
                    lsys.mass = Some(mass);
                    ctx.default_first_order_time(&mut lsys, e, dt)?;
                }
                ctx.default_update(&lsys, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.info(CALLER, "Assembly done", 4);
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            let prev = unorm;
            unorm = ctx.default_solve()?;
            let change = if prev + unorm != 0.0 { 2.0 * (prev - unorm).abs() / (unorm + prev) } else { 0.0 };
            let es = |x: f64| elmer_solver::elmer_saveio::fortran::fortran_es(x, 25, 16);
            ctx.info(CALLER, &format!(" Result Norm     : {}", es(unorm)), 4);
            ctx.info(CALLER, &format!(" Relative Change : {}", es(change)), 4);
            if change < nonlinear_tol {
                break;
            }
        }
        if current.is_some() {
            curl(ctx, perm.as_deref())?;
        }
        lorentz_force_nodal(ctx, &force_name, perm.as_deref(), cs)
    }
}

/// `Curl(M1, M2, M3, E1, E2, E3, Perm)` (Differentials.F90:553-707) in
/// Cartesian coordinates, into the `Electric Current` (MagneticSolve.F90:
/// 461-474): at each node of each bulk element inside the permutation the
/// curl of the field from the element's derivatives at that node, averaged
/// over the elements, at the magnetic field's own index.
fn curl(ctx: &mut SolverCtx<'_>, perm: Option<&[u32]>) -> Result<(), SolverError> {
    let field = ctx.primary().expect("checked").values.to_vec();
    let nb = ctx.mesh.n_bulk();
    let len = ctx.variable("electric current").expect("checked").values.len() / 3;
    let mut out = vec![[0.0; 3]; len];
    let mut visited = vec![0u32; ctx.mesh.n_nodes()];
    let mut be = BasisEval::default();
    let slot = |k: u32| perm.map_or(k, |p| p.get(k as usize).copied().unwrap_or(NO_DOF));
    let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| fatal("no FE backend"))?;
    for t in 0..nb {
        let el = ctx.mesh.element(ElemId(t as u32));
        let nodes = el.nodes.to_vec();
        let etype = el.etype;
        let n = nodes.len();
        if nodes.iter().any(|&k| slot(k) == NO_DOF) {
            continue;
        }
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let def = elmer_fe::element_type(etype.0).map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?;
        let a: Vec<[f64; 3]> = nodes
            .iter()
            .map(|&k| {
                let s = slot(k) as usize;
                [field[3 * s], field[3 * s + 1], field[3 * s + 2]]
            })
            .collect();
        for (p, &node) in nodes.iter().enumerate() {
            let q = slot(node) as usize;
            let w = if def.dim == 3 { def.node_w[p] } else { 0.0 };
            fe.basis.eval(etype, &xyz, [def.node_u[p], def.node_v[p], w], &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let db = &be.dbasis_dx[..n];
            // dx(c, k) = SUM(dBasisdx(1:n,k) * A_c(Reorder(NodeIndexes))).
            let dx = |c: usize, k: usize| (0..n).fold(0.0, |acc, j| acc + db[j][k] * a[j][c]);
            let o = out.get_mut(q).ok_or_else(|| fatal("a magnetic field index beyond the Electric Current"))?;
            o[0] += dx(2, 1) - dx(1, 2);
            o[1] += dx(0, 2) - dx(2, 0);
            o[2] += dx(1, 0) - dx(0, 1);
            *visited.get_mut(q).ok_or_else(|| fatal("a magnetic field index beyond the mesh nodes"))? += 1;
        }
    }
    for (o, &v) in out.iter_mut().zip(&visited) {
        if v > 0 {
            for x in o.iter_mut() {
                *x /= v as f64;
            }
        }
    }
    let var = ctx.variable_mut("electric current").expect("checked");
    for (q, o) in out.iter().enumerate() {
        var.values[3 * q..3 * q + 3].copy_from_slice(o);
    }
    Ok(())
}

/// `LorentzForceNodal` (MagneticSolve.F90:688-800): the Lorentz force at
/// each node of the bulk elements whose body force has `Lorentz Force`,
/// averaged over the elements sharing the node, into `<force>` at the
/// magnetic field's own index.
fn lorentz_force_nodal(ctx: &mut SolverCtx<'_>, force_name: &str, perm: Option<&[u32]>, cs: Coords) -> Result<(), SolverError> {
    let Some(stride) = ctx.variable(force_name).map(|v| v.dofs) else { return Ok(()) };
    if stride != 3 {
        return Err(fatal(format!("{force_name} should have 3 dofs")));
    }
    let field = ctx.primary().expect("checked").values.to_vec();
    let nb = ctx.mesh.n_bulk();
    let n_nodes = ctx.mesh.n_nodes();
    let mut lrf = vec![[0.0; 3]; n_nodes];
    let mut visited = vec![0u32; n_nodes];
    let mut be = BasisEval::default();
    let slot = |k: u32| perm.map_or(k, |p| p[k as usize]);
    for t in 0..nb {
        let e = ElemId(t as u32);
        let Some(bp) = ctx.body_params(e) else { continue };
        let Some(bf) = bp.body_force else { continue };
        if bf.logical("lorentz force") != Some(true) {
            continue;
        }
        let mat = bp.material.cloned();
        let el = ctx.mesh.element(e);
        let nodes = el.nodes.to_vec();
        let etype = el.etype;
        let n = nodes.len();
        if nodes.iter().any(|&k| slot(k) == NO_DOF) {
            continue;
        }
        let nodal_field: Vec<[f64; 3]> = nodes.iter().map(|&k| {
            let s = slot(k) as usize;
            [field[3 * s], field[3 * s + 1], field[3 * s + 2]]
        }).collect();
        let lin = lorentz_inputs(ctx, mat.as_ref(), e, n)?;
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let def = elmer_fe::element_type(etype.0).map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?;
        let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| fatal("no FE backend"))?;
        for (j, &node) in nodes.iter().enumerate() {
            let q = slot(node) as usize;
            let w = if def.dim == 3 { def.node_w[j] } else { 0.0 };
            fe.basis.eval(etype, &xyz, [def.node_u[j], def.node_v[j], w], &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let l = LorentzNodal { field: &nodal_field, applied: &lin.0, permeability: &lin.1 };
            let f = lorentz_force(&l, &be.basis[..n], &be.dbasis_dx[..n], &xyz, cs == Coords::CylindricSymmetric);
            let o = lrf.get_mut(q).ok_or_else(|| fatal("a magnetic field index beyond the mesh nodes"))?;
            for c in 0..3 {
                o[c] += f[c];
            }
            visited[q] += 1;
        }
    }
    for (o, &v) in lrf.iter_mut().zip(&visited) {
        if v > 1 {
            for x in o.iter_mut() {
                *x /= v as f64;
            }
        }
    }
    let out = ctx.variable_mut(force_name).expect("checked");
    for (q, o) in lrf.iter().enumerate() {
        if 3 * q + 2 < out.values.len() {
            out.values[3 * q..3 * q + 3].copy_from_slice(o);
        }
    }
    Ok(())
}

/// The material data of `LorentzForce` at the element nodes: `Applied
/// Magnetic Field 1..3` and `Magnetic Permeability` (zero when absent).
pub fn lorentz_inputs(
    ctx: &SolverCtx<'_>,
    mat: Option<&ParamMap>,
    e: ElemId,
    n: usize,
) -> Result<(Vec<[f64; 3]>, Vec<f64>), SolverError> {
    let permeability = nodal(ctx, mat, "magnetic permeability", e, n)?;
    let am: [Vec<f64>; 3] = [
        nodal(ctx, mat, "applied magnetic field 1", e, n)?,
        nodal(ctx, mat, "applied magnetic field 2", e, n)?,
        nodal(ctx, mat, "applied magnetic field 3", e, n)?,
    ];
    Ok(((0..n).map(|k| [am[0][k], am[1][k], am[2][k]]).collect(), permeability))
}

/// The `Magnetic Field 1..3` of `LorentzForce` at the nodes of `e`: empty
/// when there is no such field or a node is outside it (Differentials.F90:
/// 96-99). Refused: a `Magnetic Flux Density` field.
pub fn magnetic_field_at(ctx: &SolverCtx<'_>, nodes: &[u32]) -> Result<Vec<[f64; 3]>, SolverError> {
    if ctx.component("magnetic flux density 1").is_some() {
        return Err(unsupported("a Magnetic Flux Density field in the Lorentz force"));
    }
    let comps: Vec<_> = (1..=3).map(|c| ctx.component(&format!("magnetic field {c}"))).collect();
    let Some(mx) = comps[0] else { return Ok(Vec::new()) };
    let (Some(my), Some(mz)) = (comps[1], comps[2]) else {
        return Err(unsupported("a Magnetic Field without three components in the Lorentz force"));
    };
    let mut out = Vec::with_capacity(nodes.len());
    for &k in nodes {
        let mut v = [0.0; 3];
        for (c, f) in [mx, my, mz].iter().enumerate() {
            let s = f.perm.map_or(k, |p| p.get(k as usize).copied().unwrap_or(NO_DOF));
            if s == NO_DOF {
                return Ok(Vec::new());
            }
            v[c] = f.get(s as usize);
        }
        out.push(v);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// At rest and without applied field the operator is `grad . grad /
    /// (sigma mu)` on each component, symmetric, rows summing to zero.
    #[test]
    fn maxwell_at_rest_is_a_scaled_laplacian() {
        let b = [0.5, 0.5];
        let db = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let pt = Point { s: 2.0, basis: &b, dbasis: &db };
        let inp = MaxwellInput {
            conductivity: &[4.0, 4.0],
            applied: &[[0.0; 3]; 2],
            velocity: &[[0.0; 3]; 2],
            load: &[[1.0, 0.0, 0.0]; 2],
        };
        let mut l = LocalSystem::zeros(6);
        maxwell_point(&pt, &inp, &mut l);
        // Component 1 of node 1 against node 2: -2 * 1 / 4.
        assert_eq!(l.stiff[3], -0.5);
        assert_eq!(l.stiff[0], 0.5);
        assert_eq!(l.stiff[6 + 4], -0.5);
        assert_eq!(l.stiff[6 + 3], 0.0);
        assert_eq!(l.force, vec![1.0, 0.0, 0.0, 1.0, 0.0, 0.0]);
    }

    /// Axisymmetric, at rest: the `B_r` and `B_phi` diagonals gain
    /// `s phi_q phi_p / r^2`, `B_z` does not.
    #[test]
    fn maxwell_axis_hoop_terms() {
        let b = [0.5, 0.5];
        let db = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let pt = Point { s: 2.0, basis: &b, dbasis: &db };
        let inp = MaxwellInput {
            conductivity: &[1.0, 1.0],
            applied: &[[0.0; 3]; 2],
            velocity: &[[0.0; 3]; 2],
            load: &[[0.0; 3]; 2],
        };
        let mut l = LocalSystem::zeros(6);
        maxwell_axis_point(&pt, 2.0, &inp, &mut l);
        // p = q = 0: diffusion 2 * 1 = 2, hoop 2 * 0.25 / 4 = 0.125.
        assert_eq!(l.stiff[0], 2.125);
        assert_eq!(l.stiff[6 + 1], 2.0);
        assert_eq!(l.stiff[2 * 6 + 2], 2.125);
    }

    /// A uniform velocity convects each component: `+ s u_j dphi_q/dx_j
    /// phi_p` on the diagonal blocks.
    #[test]
    fn maxwell_convection() {
        let b = [0.5, 0.5];
        let db = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let pt = Point { s: 1.0, basis: &b, dbasis: &db };
        let inp = MaxwellInput {
            conductivity: &[1.0e300, 1.0e300],
            applied: &[[0.0; 3]; 2],
            velocity: &[[2.0, 0.0, 0.0]; 2],
            load: &[[0.0; 3]; 2],
        };
        let mut l = LocalSystem::zeros(6);
        maxwell_point(&pt, &inp, &mut l);
        // p = 0, q = 1, component 2: u * dphi_1/dx * phi_0 = 2 * 1 * 0.5.
        assert_eq!(l.stiff[6 + 4], 1.0);
    }
}
