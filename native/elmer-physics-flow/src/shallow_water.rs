//! `ShallowWaterNSSolver` (fem/src/modules/ShallowWaterNS.F90): the shallow
//! water equations for the depth-averaged velocity `U` and the surface
//! elevation `F` (variable `dim + 1` components, `U 1..dim` then `F`),
//!
//! ```text
//!   dU/dt + (U.grad)U - div(nu grad U) + g grad F + g/C^2 |U| U
//!       + w U/(h+F) + f k x U = w Uwind/(h+F)
//!   dF/dt + div((h+F) U) = 0
//! ```
//!
//! with the depth `h = -Ground` (the `Ground` variable), and from the
//! Material `Graviational Acceleration` (sic) `g`, `Inverse Chezy
//! Coefficient`, `Wind-Stress Coefficient` `w`, `Wind 1/2`, `Coriolis
//! Coefficient` `f` and `Viscosity Coefficient` `nu`.
//!
//! The Picard linearisation turns to Newton after `Nonlinear System Newton
//! After Iterations` or below `... Newton After Tolerance`, and stays Newton
//! for the rest of the run (the Fortran flag is saved). In each element the
//! `F` dofs above the nodes (and in 1D those beyond `nd-2`) are fixed to
//! zero, so `F` stays of the nodal order on p elements.
//!
//! Refused: `Mass Flux Discretization` (the boundary flux needs the normal
//! in 2D) and coordinate systems other than Cartesian.

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "ShallowWaterNSSolver";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(ShallowWaterNs::default()))
}

#[derive(Default)]
struct ShallowWaterNs {
    /// `NewtonLinearization`, saved between calls as in the Fortran.
    newton: bool,
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

/// Material values of one element.
struct Coeffs {
    g: f64,
    icz: f64,
    wcoeff: f64,
    f: f64,
    /// `Wind 1`, `Wind 2` and `Viscosity Coefficient` at the nodes.
    wind: [Vec<f64>; 2],
    diff: Vec<f64>,
}

/// One element's local system, as `LocalMatrix`: `dim + 1` dofs per basis
/// function, `sol[c][k]` the previous iterate of component `c` at dof `k`,
/// `depth` the nodal `-Ground`.
#[allow(clippy::too_many_arguments)]
fn local_matrix(
    basis: &dyn elmer_core::ElementBasis,
    rule: &[elmer_core::QuadPoint],
    etype: elmer_core::ElementType,
    xyz: &[[f64; 3]],
    n: usize,
    nd: usize,
    dim: usize,
    sol: &[Vec<f64>],
    depth: &[f64],
    c: &Coeffs,
    newton: bool,
    out: &mut LocalSystem,
) -> Result<(), SolverError> {
    let l = dim + 1;
    let m = l * nd;
    *out = LocalSystem::zeros(m);
    let mut mass = vec![0.0; m * m];
    let stiff = &mut out.stiff;
    let force = &mut out.force;
    let mut ev = BasisEval::default();
    for qp in rule {
        basis.eval(etype, xyz, qp.uvw, &mut ev).map_err(|e| SolverError::fatal("ElementInfo", e))?;
        let b = &ev.basis[..nd];
        let db = &ev.dbasis_dx[..nd];
        let s = qp.weight * ev.det_j;
        let mut u = [0.0; 3];
        for (i, ui) in u.iter_mut().enumerate().take(l) {
            let mut acc = 0.0;
            for k in 0..nd {
                acc += sol[i][k] * b[k];
            }
            *ui = acc;
        }
        let mut grad_u = [[0.0; 2]; 2];
        for (i, row) in grad_u.iter_mut().enumerate().take(dim) {
            for (j, x) in row.iter_mut().enumerate().take(dim) {
                let mut acc = 0.0;
                for k in 0..nd {
                    acc += sol[i][k] * db[k][j];
                }
                *x = acc;
            }
        }
        let mut grad_f = [0.0; 2];
        let mut grad_h = [0.0; 2];
        let mut uwind = [0.0; 2];
        for i in 0..dim {
            let mut acc = 0.0;
            for k in 0..nd {
                acc += sol[l - 1][k] * db[k][i];
            }
            grad_f[i] = acc;
        }
        let mut speed_sq = 0.0;
        for x in &u[..dim] {
            speed_sq += x * x;
        }
        let speed = c.icz.powi(2) * speed_sq.sqrt();
        let mut h = 0.0;
        for k in 0..n {
            h += depth[k] * b[k];
        }
        for i in 0..dim {
            let mut acc = 0.0;
            for k in 0..n {
                acc += depth[k] * db[k][i];
            }
            grad_h[i] = acc;
        }
        for i in 0..dim {
            let mut acc = 0.0;
            for k in 0..n {
                acc += b[k] * c.wind[i][k];
            }
            uwind[i] = acc;
        }
        let mut diff = 0.0;
        for k in 0..n {
            diff += b[k] * c.diff[k];
        }
        let hf = h + u[l - 1];
        for p in 0..nd {
            let i = l * p;
            for q in 0..nd {
                let j0 = l * q;
                let at = |r: usize, cc: usize| (i + r) * m + j0 + cc;
                for j in 0..l {
                    mass[at(j, j)] += s * b[q] * b[p];
                }
                for j in 0..dim {
                    let dd = db[q][0] * db[p][0] + db[q][1] * db[p][1] + db[q][2] * db[p][2];
                    stiff[at(j, j)] += s * diff * dd;
                    for k in 0..dim {
                        stiff[at(j, j)] += s * u[k] * db[q][k] * b[p];
                        if newton {
                            stiff[at(j, k)] += s * b[q] * grad_u[j][k] * b[p];
                        }
                    }
                    stiff[at(j, j)] += s * c.g * speed * b[q] * b[p];
                    stiff[at(j, l - 1)] -= s * c.g * b[q] * db[p][j];
                    stiff[at(j, j)] += s * c.wcoeff * b[q] / hf * b[p];
                    stiff[at(l - 1, j)] += s * (db[q][j] * hf + b[q] * (grad_h[j] + grad_f[j])) * b[p];
                    if newton {
                        stiff[at(l - 1, l - 1)] += s * (grad_u[j][j] * b[q] + u[j] * db[q][j]) * b[p];
                    }
                }
                if dim == 2 {
                    stiff[at(0, 1)] += s * c.f * b[q] * b[p];
                    stiff[at(1, 0)] += s * c.f * b[q] * b[p];
                }
            }
            for j in 0..dim {
                if newton {
                    force[i + l - 1] += s * (u[l - 1] * grad_u[j][j] + u[j] * grad_f[j]) * b[p];
                    for k in 0..dim {
                        force[i + j] += s * u[k] * grad_u[j][k] * b[p];
                    }
                }
            }
            for j in 0..dim {
                force[i + j] += s * c.wcoeff * uwind[j] / hf * b[p];
            }
        }
    }
    // The F dofs above the nodes (in 1D from nd-2 on) are fixed to zero.
    let mut first = n + 1;
    if dim == 1 {
        first = first.max(nd.saturating_sub(2));
    }
    for i in first..=nd {
        let q = l * (i - 1) + l - 1;
        for k in 0..m {
            stiff[q * m + k] = 0.0;
            stiff[k * m + q] = 0.0;
            mass[q * m + k] = 0.0;
            mass[k * m + q] = 0.0;
        }
        stiff[q * m + q] = 1.0;
        force[q] = 0.0;
    }
    out.mass = Some(mass);
    Ok(())
}

impl Solver for ShallowWaterNs {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params();
        if p.logical("mass flux discretization") == Some(true) {
            return Err(unsupported("Mass Flux Discretization"));
        }
        if ctx
            .simulation_params()
            .string("coordinate system")
            .is_some_and(|c| !c.trim().eq_ignore_ascii_case("cartesian"))
        {
            return Err(unsupported("a coordinate system other than Cartesian"));
        }
        let dim = ctx.mesh.dim();
        if !(1..=2).contains(&dim) {
            return Err(unsupported("a mesh of dimension other than 1 or 2"));
        }
        if ctx.primary().is_none_or(|f| f.dofs != dim + 1) {
            return Err(SolverError::fatal(CALLER, "the variable must have dimension + 1 components"));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        let newton_iter = p.integer("nonlinear system newton after iterations").unwrap_or(0);
        let newton_tol = ctx.creal(&p, "nonlinear system newton after tolerance")?.unwrap_or(0.0);
        let nonlin_iter = p.integer("nonlinear system max iterations").unwrap_or(1);
        let nonlin_tol = ctx.creal(&p, "nonlinear system convergence tolerance")?.unwrap_or(0.0);
        let dim = ctx.mesh.dim();
        let l = dim + 1;
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut idx = Vec::new();
        let mut local = LocalSystem::zeros(0);
        let mut iter = 1;
        while iter <= nonlin_iter {
            ctx.default_initialize()?;
            for &e in &elems {
                let el = ctx.mesh.element(e);
                let etype = el.etype;
                let nodes = el.nodes.to_vec();
                let n = nodes.len();
                let (basis, rule, nd) = match ctx.solver_dofs() {
                    Some(d) => {
                        if d.element_nodes(e) != nodes {
                            return Err(unsupported("a p element whose basis reorders its nodes"));
                        }
                        let mut slots = Vec::new();
                        d.element_slots(e, &mut slots);
                        let basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                        (basis, rule, slots.len())
                    }
                    None => return Err(unsupported("nodal elements (only the p element path is ported)")),
                };
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let bp = ctx
                    .body_params(e)
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let mat = bp.material.cloned().unwrap_or_default();
                let creal = |k: &str| -> Result<f64, SolverError> { Ok(ctx.creal(&mat, k)?.unwrap_or(0.0)) };
                let nodal = |k: &str| -> Result<Vec<f64>, SolverError> {
                    Ok(ctx.real_at_nodes(&mat, k, e)?.unwrap_or_else(|| vec![0.0; n]))
                };
                let coeffs = Coeffs {
                    g: creal("graviational acceleration")?,
                    icz: creal("inverse chezy coefficient")?,
                    wcoeff: creal("wind-stress coefficient")?,
                    f: creal("coriolis coefficient")?,
                    wind: [nodal("wind 1")?, nodal("wind 2")?],
                    diff: nodal("viscosity coefficient")?,
                };
                // GetVectorLocalSolution and GetScalarLocalSolution('Ground').
                ctx.element_dofs(e, &mut idx);
                let prim = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no solver variable"))?;
                let sol: Vec<Vec<f64>> = (0..l)
                    .map(|c| {
                        (0..nd)
                            .map(|k| match idx.get(k * l + c) {
                                Some(&i) if i != NO_DOF => prim.values[i as usize],
                                _ => 0.0,
                            })
                            .collect()
                    })
                    .collect();
                let depth: Vec<f64> = match ctx.variable("ground") {
                    Some(g) => nodes
                        .iter()
                        .map(|&k| {
                            let slot = match g.perm {
                                Some(pm) => pm.get(k as usize).copied().unwrap_or(NO_DOF),
                                None => k,
                            };
                            if slot == NO_DOF {
                                0.0
                            } else {
                                -g.values[slot as usize]
                            }
                        })
                        .collect(),
                    None => vec![0.0; n],
                };
                local_matrix(&*basis, &rule, etype, &xyz, n, nd, dim, &sol, &depth, &coeffs, self.newton, &mut local)?;
                if transient {
                    ctx.default_first_order_time(&mut local, e, dt)?;
                }
                local.mass = None;
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            let norm = ctx.default_solve()?;
            let change = ctx.convergence().map_or(0.0, |c| c.nonlin_change);
            ctx.info(CALLER, &format!("Result Norm   : {norm:.17}"), 4);
            ctx.info(CALLER, &format!("Relative Change : {change:.17}"), 4);
            if change < newton_tol || iter >= newton_iter {
                self.newton = true;
            }
            if change < nonlin_tol {
                break;
            }
            iter += 1;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{ElementType, QuadPoint};

    /// The 1D linear basis on `[0, 1]`.
    struct Line;
    impl elmer_core::ElementBasis for Line {
        fn eval(&self, _: ElementType, x: &[[f64; 3]], uvw: [f64; 3], out: &mut BasisEval) -> Result<(), String> {
            let len = x[1][0] - x[0][0];
            let u = uvw[0];
            out.basis = vec![(1.0 - u) / 2.0, (1.0 + u) / 2.0];
            out.dbasis_dx = vec![[-1.0 / len, 0.0, 0.0], [1.0 / len, 0.0, 0.0]];
            out.det_j = len / 2.0;
            Ok(())
        }
    }

    fn coeffs() -> Coeffs {
        Coeffs { g: 0.0, icz: 0.0, wcoeff: 1.0, f: 0.0, wind: [vec![1.0; 2], vec![0.0; 2]], diff: vec![1.0; 2] }
    }

    #[test]
    fn wind_drag_and_mass_on_a_line() {
        let rule = [QuadPoint { uvw: [0.0, 0.0, 0.0], weight: 2.0 }];
        let xyz = [[0.0; 3], [1.0, 0.0, 0.0]];
        let sol = vec![vec![0.0; 2], vec![0.0; 2]];
        let depth = [0.5, 0.5];
        let mut out = LocalSystem::zeros(0);
        local_matrix(&Line, &rule, ElementType(202), &xyz, 2, 2, 1, &sol, &depth, &coeffs(), false, &mut out).unwrap();
        // U row of dof 1: diffusion 1 * (-1)(-1) + drag 1/(h=0.5) * 1/4.
        assert!((out.stiff[0] - (1.0 + 0.5)).abs() < 1e-15);
        // Wind force 1/0.5 * 1/2 on each U dof.
        assert!((out.force[0] - 1.0).abs() < 1e-15);
        assert!((out.force[2] - 1.0).abs() < 1e-15);
        // F row of dof 1 from div(h U): dB(q)*h*B(p) at q = 1.
        assert!((out.stiff[4] - (-1.0 * 0.5 * 0.5)).abs() < 1e-15);
        let mass = out.mass.unwrap();
        assert!((mass[0] - 0.25).abs() < 1e-15 && (mass[5] - 0.25).abs() < 1e-15);
    }

    #[test]
    fn f_dofs_above_the_nodes_are_fixed() {
        // Three dofs on two nodes: the third F dof is the identity row.
        struct Quad;
        impl elmer_core::ElementBasis for Quad {
            fn eval(&self, t: ElementType, x: &[[f64; 3]], uvw: [f64; 3], out: &mut BasisEval) -> Result<(), String> {
                Line.eval(t, x, uvw, out)?;
                out.basis.push(0.25);
                out.dbasis_dx.push([0.0; 3]);
                Ok(())
            }
        }
        let rule = [QuadPoint { uvw: [0.0, 0.0, 0.0], weight: 2.0 }];
        let xyz = [[0.0; 3], [1.0, 0.0, 0.0]];
        let sol = vec![vec![0.0; 3], vec![0.0; 3]];
        let mut out = LocalSystem::zeros(0);
        local_matrix(&Quad, &rule, ElementType(202), &xyz, 2, 3, 1, &sol, &[0.5, 0.5], &coeffs(), true, &mut out).unwrap();
        let q = 5;
        for k in 0..6 {
            let want = if k == q { 1.0 } else { 0.0 };
            assert_eq!(out.stiff[q * 6 + k], want);
            if k != q {
                assert_eq!(out.stiff[k * 6 + q], 0.0);
            }
        }
        assert_eq!(out.force[q], 0.0);
        assert!(out.mass.unwrap()[q * 6 + q] == 0.0);
    }
}
