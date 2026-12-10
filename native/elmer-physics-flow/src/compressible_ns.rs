//! `CompressibleNS` (fem/src/modules/CompressibleNS.F90): the linearized
//! compressible Navier-Stokes equations about an equilibrium state, the
//! velocity, the temperature and the density perturbations in one
//! `dim + 2` dof variable, on p elements whose bubbles are in the global
//! system (`Element = "p:1 b:1"`, `Bubbles in Global System = True`). The
//! temperature and density rows of the bubble dofs are the identity.
//!
//! Ported: the whole solver (Picard iteration; `ExplicitStabilization` and
//! `PicardIteration` are fixed by `LocalMatrix`, so nothing else is
//! reachable). Refused: nodal (non-p) elements, locally condensed bubbles,
//! and p elements whose dofs reorder the element's nodes.

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "NavierStokesSolver";

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("CompressibleNS: {what}"))
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(CompressibleNs::default()))
}

/// The SAVEd state of `CompressibleNS` (CompressibleNS.F90:92-95).
#[derive(Default)]
pub struct CompressibleNs {
    /// `CurrentDoneTime`: the timesteps this solver has seen.
    current_done_time: usize,
}

/// The material constants of one element (CompressibleNS.F90:203-211).
#[derive(Clone, Copy, Debug)]
pub struct Material {
    pub gamma: f64,
    pub cv: f64,
    pub k: f64,
    /// `lambda = bulkvisc - 2/3 mu(1)`.
    pub la: f64,
    pub t0: f64,
    pub rho0: f64,
}

/// One element's data for [`local_matrix`].
pub struct ElementInput<'a> {
    pub dim: usize,
    /// `GetElementNOFNodes`.
    pub n: usize,
    /// `GetElementDOFs`: nodes and bubbles.
    pub nd: usize,
    pub axi: bool,
    /// The node coordinates (the first `n` basis functions' nodes).
    pub x: &'a [f64],
    /// `LOAD(1:n, 1:5)`, columns `Body Force 1..3` and two zero columns.
    pub load: &'a [[f64; 5]],
    pub temperature: &'a [f64],
    pub rho: &'a [f64],
    pub mu: &'a [f64],
    /// `Velocity(i, 1:nd)`, `i <= dim`.
    pub velocity: &'a [[f64; 3]],
    pub mat: Material,
}

/// One integration point: weight, basis values and gradients (`nd` each).
pub struct Point<'a> {
    pub weight: f64,
    pub basis: &'a [f64],
    pub dbasis: &'a [[f64; 3]],
}

/// `LocalMatrix` (CompressibleNS.F90:303-550), one integration point at a
/// time into `stiff`, `mass` and `force` (row-major, `(dim+2) * nd` square).
pub fn local_matrix_point(inp: &ElementInput<'_>, pt: &Point<'_>, stiff: &mut [f64], mass: &mut [f64], force: &mut [f64]) {
    let (dim, n, nd) = (inp.dim, inp.n, inp.nd);
    let c = dim + 2;
    let m = c * nd;
    let b = pt.basis;
    let g = pt.dbasis;
    let mat = &inp.mat;
    // R = (gamma - 1) * cv.
    let r = (mat.gamma - 1.0) * mat.cv;
    let mut s = pt.weight;
    let mut rpos = 0.0;
    // :356-359, `CoordSys == AxisSymmetric` only.
    if inp.axi {
        rpos = (0..n).fold(0.0, |a, p| a + b[p] * inp.x[p]);
        s *= rpos;
    }
    // Velo = MATMUL( NodalVelo(1:dim,1:nd), Basis(1:nd) ).
    let mut velo = [0.0; 3];
    for (i, v) in velo.iter_mut().enumerate().take(dim) {
        *v = (0..nd).fold(0.0, |a, p| a + inp.velocity[p][i] * b[p]);
    }
    let mu = (0..n).fold(0.0, |a, p| a + b[p] * inp.mu[p]);
    let rho = (0..nd).fold(0.0, |a, p| a + b[p] * inp.rho[p]) + mat.rho0;
    let prev_t = (0..nd).fold(0.0, |a, p| a + b[p] * inp.temperature[p]) + mat.t0;
    // LoadAtIP(1:dim+2) = MATMUL( Basis(1:n), LOAD(1:n,1:dim+2) ).
    let mut load_ip = [0.0; 5];
    for (j, l) in load_ip.iter_mut().enumerate().take(c) {
        *l = (0..n).fold(0.0, |a, p| a + b[p] * inp.load[p][j]);
    }
    let (la, k, cv) = (mat.la, mat.k, mat.cv);
    for p in 0..nd {
        for q in 0..nd {
            let at = |i: usize, j: usize| (c * p + i) * m + c * q + j;
            // :394-444.
            for i in 0..dim {
                let test = if inp.axi && i == 0 { g[p][i] + b[p] / rpos } else { g[p][i] };
                for j in 0..dim {
                    stiff[at(i, i)] += s * mu * g[q][j] * g[p][j];
                    stiff[at(i, j)] += s * mu * g[q][i] * g[p][j];
                    stiff[at(i, j)] += s * la * g[q][j] * test;
                    if inp.axi && j == 0 {
                        stiff[at(i, j)] += s * la * 1.0 / rpos * b[q] * test;
                    }
                }
                if inp.axi && i == 0 {
                    stiff[at(i, i)] += s * 2.0 * mu * 1.0 / (rpos * rpos) * b[q] * b[p];
                }
                mass[at(i, i)] += s * rho * b[p] * b[q];
                if q < n {
                    stiff[at(i, dim)] -= s * r * rho * b[q] * g[p][i];
                    stiff[at(i, dim + 1)] -= s * r * prev_t * b[q] * g[p][i];
                    if inp.axi && i == 0 {
                        stiff[at(i, dim)] -= s * r * rho * b[q] * b[p] / rpos;
                        stiff[at(i, dim + 1)] -= s * r * prev_t * b[q] * b[p] / rpos;
                    }
                }
                if p < n {
                    stiff[at(dim, i)] += s * r * rho * g[q][i] * b[p];
                    stiff[at(dim + 1, i)] += s * rho * g[q][i] * b[p];
                    if inp.axi && i == 0 {
                        stiff[at(dim, i)] += s * r * rho * b[q] / rpos * b[p];
                        stiff[at(dim + 1, i)] += s * rho * b[q] / rpos * b[p];
                    }
                }
            }
            // :446-461.
            mass[at(dim, dim)] += s * rho * cv / prev_t * b[p] * b[q];
            mass[at(dim + 1, dim + 1)] += s * b[p] * b[q];
            let gg = (0..dim).fold(0.0, |a, l| a + g[p][l] * g[q][l]);
            stiff[at(dim, dim)] += s * k / prev_t * gg;
            stiff[at(dim, dim)] += s * rho * cv / prev_t * (velo[0] * g[q][0] + velo[1] * g[q][1]) * b[p];
            stiff[at(dim + 1, dim + 1)] += s * (velo[0] * g[q][0] + velo[1] * g[q][1]) * b[p];
            if dim == 3 {
                stiff[at(dim, dim)] += s * rho * cv / prev_t * velo[2] * g[q][2] * b[p];
                stiff[at(dim + 1, dim + 1)] += s * velo[2] * g[q][2] * b[p];
            }
            // The convection of the velocity (:474-505, the ELSE branch of :463).
            stiff[at(0, 0)] += rho * s * velo[1] * g[q][1] * b[p];
            stiff[at(0, 0)] += rho * s * velo[0] * g[q][0] * b[p];
            stiff[at(1, 1)] += rho * s * velo[0] * g[q][0] * b[p];
            stiff[at(1, 1)] += rho * s * velo[1] * g[q][1] * b[p];
            if dim > 2 {
                stiff[at(0, 0)] += rho * s * velo[2] * g[q][2] * b[p];
                stiff[at(1, 1)] += rho * s * velo[2] * g[q][2] * b[p];
                stiff[at(2, 2)] += rho * s * velo[0] * g[q][0] * b[p];
                stiff[at(2, 2)] += rho * s * velo[1] * g[q][1] * b[p];
                stiff[at(2, 2)] += rho * s * velo[2] * g[q][2] * b[p];
            }
        }
        // F = F + s * LoadAtIP * Basis(p) (:509-510).
        for (i, l) in load_ip.iter().enumerate().take(c) {
            force[c * p + i] += s * l * b[p];
        }
    }
}

/// The temperature and density rows and columns of the bubble dofs become
/// the identity (CompressibleNS.F90:528-545, `Stabilization` being false).
pub fn nullify_bubbles(dim: usize, n: usize, nd: usize, stiff: &mut [f64], mass: &mut [f64], force: &mut [f64]) {
    let c = dim + 2;
    let m = c * nd;
    for p in n + 1..=nd {
        let i = c * p - 1;
        for row in [i, i - 1] {
            force[row] = 0.0;
            for j in 0..m {
                mass[j * m + row] = 0.0;
                mass[row * m + j] = 0.0;
                stiff[row * m + j] = 0.0;
                stiff[j * m + row] = 0.0;
            }
        }
        stiff[i * m + i] = 1.0;
        stiff[(i - 1) * m + i - 1] = 1.0;
    }
}

impl Solver for CompressibleNs {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        // :99-110: FirstSolve before this visit's step is counted.
        let first_solve = self.current_done_time == 0;
        let done_time = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).map_or(0, |s| s.done_time);
        let mut new_time_step = false;
        if self.current_done_time != done_time {
            new_time_step = true;
            self.current_done_time += 1;
        }
        let dim = ctx.mesh.dim();
        if !(2..=3).contains(&dim) {
            return Err(unsupported(&format!("coordinate dimension {dim}")));
        }
        let c = dim + 2;
        // `CoordSys == AxisSymmetric`: cylindric symmetric is not.
        let axi = ctx
            .simulation_params()
            .string("coordinate system")
            .is_some_and(|s| elmer_core::normalize_key(s) == "axi symmetric");
        let dofs = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?.dofs;
        let name = ctx.variable_name().unwrap_or_default().to_string();
        if dofs != c {
            return Err(unsupported("a variable without dim + 2 dofs"));
        }
        let p = ctx.params().clone();
        // :162-165: `Nonlinear System Max Iterations`.
        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(0).max(0) as usize;

        ctx.default_start()?;
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut slots = Vec::new();
        let mut be = BasisEval::default();
        for iter in 1..=max_iter {
            ctx.default_initialize()?;
            for &e in &elems {
                let d = ctx.solver_dofs().ok_or_else(|| unsupported("nodal elements (it needs Element = p:k)"))?;
                d.element_slots(e, &mut slots);
                let nd = slots.len();
                if d.local_bubbles(e) > 0 {
                    return Err(unsupported("bubbles outside the global system"));
                }
                let order = d.element_nodes(e);
                let basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                let el = ctx.mesh.element(e);
                if order != el.nodes {
                    return Err(unsupported("p elements whose dofs reorder the nodes"));
                }
                let etype = el.etype;
                let n = el.nodes.len();
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let bp = ctx.body_params(e);
                let (mat_sec, bf) = (bp.and_then(|b| b.material).cloned(), bp.and_then(|b| b.body_force).cloned());
                // :191-197.
                let mut load = vec![[0.0; 5]; n];
                if let Some(bf) = &bf {
                    for k in 0..3 {
                        if let Some(v) = ctx.real_at_nodes(bf, &format!("Body Force {}", k + 1), e)? {
                            for (l, x) in load.iter_mut().zip(v) {
                                l[k] = x;
                            }
                        }
                    }
                }
                let mat_sec = mat_sec.ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no material", e.0)))?;
                // :202-211: GetReal and ListGetConstReal, zero when absent.
                let mu = ctx.real_at_nodes(&mat_sec, "Viscosity", e)?.unwrap_or_else(|| vec![0.0; n]);
                let cr = |ctx: &SolverCtx<'_>, key: &str| -> Result<f64, SolverError> { Ok(ctx.creal(&mat_sec, key)?.unwrap_or(0.0)) };
                let cv = cr(ctx, "specific heat")?;
                let kcoeff = cr(ctx, "heat conductivity")?;
                let gamma = cr(ctx, "specific heat ratio")?;
                let bulkvisc = cr(ctx, "bulk viscosity")?;
                let la = bulkvisc - 2.0 / 3.0 * mu[0];
                let t0 = cr(ctx, "equilibrium temperature")?;
                let rho0 = cr(ctx, "equilibrium density")?;

                // :216-252: the previous iterate, or the last step's solution
                // at a new step's first iterate.
                let mut temperature = vec![0.0; nd];
                let mut rho = vec![0.0; nd];
                let mut velocity = vec![[0.0; 3]; nd];
                if !(first_solve && iter == 1) {
                    let var = ctx.sim.vars.get(&name).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
                    let src: &[f64] = if new_time_step && iter == 1 {
                        var.prev_values.first().ok_or_else(|| SolverError::fatal(CALLER, "no previous time level"))?
                    } else {
                        &var.values
                    };
                    for (k, &sl) in slots.iter().enumerate() {
                        if sl == elmer_core::NO_DOF {
                            return Err(SolverError::fatal(CALLER, "an element dof outside the system"));
                        }
                        let base = c * sl as usize;
                        velocity[k][..dim].copy_from_slice(&src[base..base + dim]);
                        temperature[k] = src[base + dim];
                        rho[k] = src[base + dim + 1];
                    }
                }

                let x: Vec<f64> = xyz.iter().map(|q| q[0]).collect();
                let inp = ElementInput {
                    dim,
                    n,
                    nd,
                    axi,
                    x: &x,
                    load: &load,
                    temperature: &temperature,
                    rho: &rho,
                    mu: &mu,
                    velocity: &velocity,
                    mat: Material { gamma, cv, k: kcoeff, la, t0, rho0 },
                };
                let m = c * nd;
                let mut local = LocalSystem::zeros(m);
                let mut mass = vec![0.0; m * m];
                for qp in &rule {
                    basis.eval(etype, &xyz, qp.uvw, &mut be).map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
                    if be.basis.len() < nd {
                        return Err(SolverError::fatal("ElementInfo", "fewer basis functions than element dofs"));
                    }
                    let pt = Point { weight: qp.weight * be.det_j, basis: &be.basis[..nd], dbasis: &be.dbasis_dx[..nd] };
                    local_matrix_point(&inp, &pt, &mut local.stiff, &mut mass, &mut local.force);
                }
                nullify_bubbles(dim, n, nd, &mut local.stiff, &mut mass, &mut local.force);
                if transient {
                    local.mass = Some(mass);
                    ctx.default_first_order_time(&mut local, e, dt)?;
                }
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }
        ctx.default_finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input<'a>(axi: bool, x: &'a [f64], load: &'a [[f64; 5]], z: &'a [f64], mu: &'a [f64], v: &'a [[f64; 3]]) -> ElementInput<'a> {
        ElementInput {
            dim: 2,
            n: 1,
            nd: 2,
            axi,
            x,
            load,
            temperature: z,
            rho: z,
            mu,
            velocity: v,
            mat: Material { gamma: 1.4, cv: 717.0, k: 0.026, la: -2.0 / 3.0 * 1.0, t0: 293.0, rho0: 1.21 },
        }
    }

    /// Hand-evaluated entries of one point with one node and one bubble.
    #[test]
    fn local_matrix_point_terms() {
        let (x, load, z, mu, v) = ([0.5], [[1.0, 2.0, 3.0, 0.0, 0.0]], [0.0, 0.0], [1.0], [[0.0; 3]; 2]);
        let inp = input(false, &x, &load, &z, &mu, &v);
        let (b, g) = ([1.0, 0.5], [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]]);
        let pt = Point { weight: 2.0, basis: &b, dbasis: &g };
        let m = 8;
        let (mut k, mut mm, mut f) = (vec![0.0; m * m], vec![0.0; m * m], vec![0.0; m]);
        local_matrix_point(&inp, &pt, &mut k, &mut mm, &mut f);
        // A(1,1) for p = q = 1: s mu |g|^2 + s mu g1 g1 + s la g1 g1.
        assert!((k[0] - (2.0 + 2.0 + 2.0 * (-2.0 / 3.0))).abs() < 1e-14);
        // M(1,1) = s rho0 b b.
        assert!((mm[0] - 2.0 * 1.21).abs() < 1e-14);
        // M(4,4) = s b b; the temperature mass s rho cv / T b b.
        assert!((mm[3 * m + 3] - 2.0).abs() < 1e-14);
        assert!((mm[2 * m + 2] - 2.0 * 1.21 * 717.0 / 293.0).abs() < 1e-12);
        // A(1,3) = -s R rho b(q) g(p,1), q = 1 <= n.
        let r = 0.4 * 717.0;
        assert!((k[2] + 2.0 * r * 1.21).abs() < 1e-10);
        // The bubble column q = 2 > n has no pressure coupling.
        assert_eq!(k[4 + 2], 0.0);
        // F = s LoadAtIP b(p): the third row takes `Body Force 3`.
        assert_eq!(&f[..4], &[2.0, 4.0, 6.0, 0.0]);
        assert_eq!(&f[4..], &[1.0, 2.0, 3.0, 0.0]);
    }

    #[test]
    fn axisymmetric_weight_and_hoop_term() {
        let (x, load, z, mu, v) = ([0.5], [[0.0; 5]], [0.0, 0.0], [1.0], [[0.0; 3]; 2]);
        let inp = input(true, &x, &load, &z, &mu, &v);
        let (b, g) = ([1.0, 0.0], [[0.0; 3], [0.0; 3]]);
        let pt = Point { weight: 1.0, basis: &b, dbasis: &g };
        let m = 8;
        let (mut k, mut mm, mut f) = (vec![0.0; m * m], vec![0.0; m * m], vec![0.0; m]);
        local_matrix_point(&inp, &pt, &mut k, &mut mm, &mut f);
        // s = r = 0.5; A(1,1) = s la / r b TestTerm + s 2 mu / r^2 b b, TestTerm = b / r.
        let s = 0.5;
        let want = s * (-2.0 / 3.0) / 0.5 * (1.0 / 0.5) + s * 2.0 / 0.25;
        assert!((k[0] - want).abs() < 1e-12, "{} vs {want}", k[0]);
        assert!((mm[0] - s * 1.21).abs() < 1e-14);
    }

    #[test]
    fn bubble_rows_become_identity() {
        let m = 8;
        let (mut k, mut mm, mut f) = (vec![1.0; m * m], vec![1.0; m * m], vec![1.0; m]);
        nullify_bubbles(2, 1, 2, &mut k, &mut mm, &mut f);
        for r in [6, 7] {
            assert_eq!(f[r], 0.0);
            for j in 0..m {
                assert_eq!(mm[r * m + j], 0.0);
                assert_eq!(mm[j * m + r], 0.0);
                assert_eq!(k[r * m + j], if j == r { 1.0 } else { 0.0 });
                assert_eq!(k[j * m + r], if j == r { 1.0 } else { 0.0 });
            }
        }
        assert_eq!(k[5 * m + 5], 1.0);
        assert_eq!(f[5], 1.0);
    }
}
