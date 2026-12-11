//! `FreeSurfaceSolver` (fem/src/modules/FreeSurfaceSolver.F90): the
//! kinematic free-surface equation `dz/dt + u dz/dx (+ v dz/dy) = w + a`
//! on the surface elements (a `Body Id` boundary in 2D), with the velocity
//! of `Flow Solution Name` (`Convection = Computed`), constant
//! (`Convection Velocity i`) or none, the accumulation `<var>
//! Accumulation` (times `sqrt(1 + |grad z|^2)`) or the flux `<var>
//! Accumulation Flux i`, and residual-squared (SUPG) stabilization. The
//! element is projected to the horizontal plane (the vertical coordinate
//! set to zero) before the integration.
//!
//! Ported: the `stabilized` method, the residual-free bubbles (the
//! default without a `Stabilization Method`), the Eulerian and the horizontal ALE
//! formulation (`ALE Formulation`, the mesh velocity subtracted),
//! `Velocity Implicity`, the nonlinear iterations, transient runs through
//! `Default1stOrderTime` (the predictor-corrector Adams schemes
//! included), `Relaxation Factor` and `Maximum Displacement` in transient
//! runs, the `Apply Dirichlet` limiters. Refused: the limiters in parallel
//! or on quadratic elements, `Compute Local Maximum Displacement`,
//! relaxation in a steady run, rotated free surfaces, `Use linear elements`
//! on quadratic elements.

use std::sync::atomic::{AtomicBool, Ordering};

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "FreeSurfaceSolver";

/// FreeSurfaceSolver's `Bubbles` (declared `= .TRUE.`, so SAVEd across
/// calls and instances): set by `Stabilization Method = stabilized` or
/// `bubbles`, otherwise left as the last call set it.
static BUBBLES: AtomicBool = AtomicBool::new(true);

/// `CondensateP( N, N, K, F )` (MatrixAssembly.F90:937) on the row-major
/// `2n`-square `stiff` and `force`: the trailing `n` bubble dofs are
/// eliminated, `Kbb` inverted by `InvertMatrix` and the products nested as
/// the `MATMUL`s; returns the leading `n x n` block and `n` entries.
fn condensate(n: usize, stiff: &[f64], force: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
    let m = 2 * n;
    let k = |i: usize, j: usize| stiff[i * m + j];
    // Kbb column-major, as InvertMatrix takes it.
    let mut kbb = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..n {
            kbb[i + j * n] = k(n + i, n + j);
        }
    }
    elmer_fe::invert_matrix(&mut kbb, n)?;
    let kbb_at = |i: usize, j: usize| kbb[i + j * n];
    let kfb: Vec<f64> = (0..n).map(|i| (0..n).fold(0.0, |s, j| s + kbb_at(i, j) * force[n + j])).collect();
    let mut kkbl = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            kkbl[i * n + j] = (0..n).fold(0.0, |s, l| s + kbb_at(i, l) * k(n + l, j));
        }
    }
    let mut ks = vec![0.0; n * n];
    let mut fs = vec![0.0; n];
    for i in 0..n {
        fs[i] = force[i] - (0..n).fold(0.0, |s, l| s + k(i, n + l) * kfb[l]);
        for j in 0..n {
            ks[i * n + j] = k(i, j) - (0..n).fold(0.0, |s, l| s + k(i, n + l) * kkbl[l * n + j]);
        }
    }
    Some((ks, fs))
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

/// The relaxation after each solve (FreeSurfaceSolver.F90:928): with
/// `Maximum Displacement` the factor is first scaled by `MaxDisp / maxdh`
/// when the largest change from the previous step, `maxdh` (the maximum
/// over the ranks), exceeds it; then each surface value becomes `Relax *
/// new + (1 - Relax) * previous`. Returns the factor, which the later
/// iterations keep.
fn relax_towards_previous(
    ctx: &mut SolverCtx<'_>,
    caller: &str,
    name: &str,
    perm: &[u32],
    mut relax: f64,
    max_disp: Option<f64>,
) -> Result<f64, SolverError> {
    let v = ctx.sim.vars.get(name).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
    let prev = v.prev_values.first().ok_or_else(|| SolverError::fatal(CALLER, "no history"))?.clone();
    if let Some(max_disp) = max_disp {
        let mut b = [max_change(&v.values, &prev, perm)];
        ctx.comm.max_f64(&mut b);
        let maxdh = b[0];
        relax = limited(relax, max_disp, maxdh);
        ctx.info(caller, &format!("Maximum displacement {maxdh:9.2E}"), 4);
    }
    ctx.info(caller, &format!("pp Relaxation factor{relax:9.2}"), 4);
    let v = ctx.sim.vars.get_mut(name).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
    relax_values(&mut v.values, &prev, perm, relax);
    Ok(relax)
}

/// `maxdh`: the largest `|new - previous|` over the surface nodes, `-HUGE`
/// without any.
fn max_change(values: &[f64], prev: &[f64], perm: &[u32]) -> f64 {
    perm.iter()
        .filter(|&&j| j != NO_DOF)
        .fold(-f64::MAX, |m, &j| m.max((values[j as usize] - prev[j as usize]).abs()))
}

/// The factor scaled by `MaxDisp / maxdh` when `maxdh` exceeds the limit.
fn limited(relax: f64, max_disp: f64, maxdh: f64) -> f64 {
    if maxdh > max_disp {
        relax * max_disp / maxdh
    } else {
        relax
    }
}

/// `FreeSurf(j) = Relax * FreeSurf(j) + (1-Relax) * PreFreeSurf(j,1)` at
/// each surface node.
fn relax_values(values: &mut [f64], prev: &[f64], perm: &[u32], relax: f64) {
    for &j in perm.iter().filter(|&&j| j != NO_DOF) {
        let j = j as usize;
        values[j] = relax * values[j] + (1.0 - relax) * prev[j];
    }
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(FreeSurfaceSolver::default()))
}

/// The `Apply Dirichlet` limiters' SAVEd state, per mesh node:
/// `LimitedSolution` (a `Min` / `Max <var>` given), `LowerLimit`,
/// `UpperLimit` and `ActiveNode` (kept across calls unless `Reset Limiter`).
#[derive(Default)]
pub struct FreeSurfaceSolver {
    limited: Vec<[bool; 2]>,
    limits: Vec<[f64; 2]>,
    active: Vec<[bool; 2]>,
}

impl Solver for FreeSurfaceSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let p = ctx.params().clone();
        let name = ctx.variable_name().unwrap_or_default().to_string();
        let caller = format!("{CALLER} ({name})");
        ctx.info(&caller, "Solving for free surface", 5);
        let (perm, nvals) = {
            let v = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "Variable values not associated"))?;
            (v.perm.map(|p| p.to_vec()), v.values.len())
        };
        let perm = perm.ok_or_else(|| SolverError::fatal(CALLER, "no permutation"))?;
        if !perm.iter().any(|&s| s != NO_DOF) {
            if ctx.comm.size() <= 1 {
                ctx.warn(&caller, "A serial run without a free surface, but the solver switched in - weird!");
                return Ok(());
            }
            // FreeSurfaceSolver.F90:318-327 returns here too, but the other
            // partitions then solve and reduce over `ParEnv % ActiveComm`,
            // which this one is not part of. Here every reduction is over all
            // the ranks, so a partition without a free surface goes on with
            // no elements and no dofs.
            ctx.warn(&caller, &format!("Partition {} has no free surface", ctx.comm.rank()));
        }
        let dim = ctx.mesh.dim();
        if !(2..=3).contains(&dim) {
            return Err(SolverError::fatal(CALLER, format!("It is not possible to compute free-surface problems in DIM={dim} dimensions. Aborting")));
        }
        let cv = ctx.creal(&p, "velocity implicity")?.unwrap_or(1.0);
        if p.real("linear system convergence tolerance").is_none() {
            return Err(SolverError::fatal(CALLER, "No > Linear System Convergence Tolerance < found"));
        }
        let nonlinear_tol = p.real("nonlinear system convergence tolerance").unwrap_or(0.0);
        let nonlinear_iter = p.integer("nonlinear system max iterations").unwrap_or(1).max(1);
        if p.get("compute local maximum displacement").is_some() {
            return Err(unsupported("Compute Local Maximum Displacement"));
        }
        // `Maximum Displacement` (LimitDisp) and `Relaxation Factor`
        // (Relax, read once per call: the limit scales it for the later
        // iterations too); NeedOldValues relaxes towards PrevValues(:,1).
        let max_disp = p.real("maximum displacement");
        let relax_given = ctx.creal(&p, "relaxation factor")?;
        let mut relax = relax_given.unwrap_or(1.0);
        let need_old = relax_given.is_some_and(|r| r < 1.0) || max_disp.is_some();
        if need_old && !transient {
            // PrevValues is not allocated in a steady run.
            return Err(unsupported("Relaxation Factor or Maximum Displacement in a steady run"));
        }
        let linear_tol = p.real("linear system convergence tolerance").unwrap_or(0.0);
        let apply_dirichlet = p.logical("apply dirichlet") == Some(true);
        if apply_dirichlet {
            if ctx.comm.size() > 1 {
                return Err(unsupported("Apply Dirichlet (the limiters) in a parallel run"));
            }
            if nonlinear_iter < 2 {
                ctx.warn(
                    &caller,
                    "Keyword > Apply Dirichlet < set, but > Nonlinear System Max Iterations < set to lower than 2",
                );
            }
            if ctx.variable(&format!("{name} residual")).is_none() {
                return Err(SolverError::fatal(CALLER, format!(">{name} Residual < not associated")));
            }
            let nn = ctx.mesh.n_nodes();
            if self.active.len() != nn {
                self.limited = vec![[false; 2]; nn];
                self.limits = vec![[0.0; 2]; nn];
                self.active = vec![[false; 2]; nn];
            }
            // ResetLimiters: once per call, before the nonlinear iterations.
            if p.logical("reset limiter") == Some(true) {
                self.active.iter_mut().for_each(|a| *a = [false; 2]);
            }
        }
        if p.logical("use linear elements") == Some(true) {
            return Err(unsupported("Use linear elements"));
        }
        let ale = p.logical("ale formulation") == Some(true);
        match p.string("stabilization method").map(elmer_core::normalize_key).as_deref() {
            Some("stabilized") => BUBBLES.store(false, Ordering::Relaxed),
            Some("bubbles") => BUBBLES.store(true, Ordering::Relaxed),
            _ => {}
        }
        let bubbles = BUBBLES.load(Ordering::Relaxed);
        // Add1stOrderTime's Timestepping Method, from the solver or the
        // Simulation section.
        let bdf = p
            .string("timestepping method")
            .or_else(|| ctx.sim.model.simulation.string("timestepping method"))
            .is_some_and(|m| m.trim().eq_ignore_ascii_case("bdf"));
        if bubbles
            && transient
            && (p.logical("use global mass matrix") == Some(true) || p.logical("lumped mass matrix") == Some(true))
        {
            return Err(unsupported("bubbles with a global or lumped mass matrix"));
        }
        if ctx.variable(&format!("{name} orientation")).is_some() {
            return Err(unsupported("rotated free surfaces (Orientation)"));
        }
        ctx.info(&caller, &format!("Size of problem: {nvals}"), 8);

        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut be = BasisEval::default();
        let mut prev_norm;
        for iter in 1..=nonlinear_iter {
            ctx.info(&caller, &format!("Non-linear Iteration {iter} out of max. {nonlinear_iter}"), 4);
            ctx.default_initialize()?;
            for &e in &elems {
                let el = ctx.mesh.element(e);
                if el.etype.family() == 1 {
                    continue;
                }
                let nodes = el.nodes.to_vec();
                let etype = el.etype;
                let n = nodes.len();
                // The element in the horizontal plane.
                let xyz: Vec<[f64; 3]> = nodes
                    .iter()
                    .map(|&k| {
                        let c = ctx.mesh.coord(k);
                        if dim == 2 {
                            [c[0], 0.0, 0.0]
                        } else {
                            [c[0], c[1], 0.0]
                        }
                    })
                    .collect();
                let bp = ctx.body_params(e).ok_or_else(|| SolverError::fatal(CALLER, "a surface element without a body"))?;
                let (mat, bf, eq) = (bp.material.cloned(), bp.body_force.cloned(), bp.equation.cloned());
                if apply_dirichlet {
                    // Quadratic elements with an active limiter switch to
                    // linear ones (UseLinear), which is not ported.
                    let degree = elmer_fe::element_type(etype.0).map_or(1, |d| d.basis_degree);
                    if degree == 2 {
                        return Err(unsupported("Apply Dirichlet (the limiters) on quadratic elements"));
                    }
                    // `Min <var>` and `Max <var>` of the Material, LimitedSolution = Found.
                    for (j, key) in ["min", "max"].iter().enumerate() {
                        let v = match &mat {
                            Some(m) => ctx.real_at_nodes(m, &format!("{key} {name}"), e)?,
                            None => None,
                        };
                        for (a, &k) in nodes.iter().enumerate() {
                            self.limited[k as usize][j] = v.is_some();
                            self.limits[k as usize][j] = v.as_ref().map_or(0.0, |v| v[a]);
                        }
                    }
                }
                let flag = eq
                    .as_ref()
                    .and_then(|q| q.string("convection"))
                    .map(elmer_core::normalize_key)
                    .ok_or_else(|| SolverError::fatal(CALLER, "No string for keyword > Convection < found in Equation"))?;
                let mut velo = vec![[0.0; 3]; n];
                match flag.as_str() {
                    "constant" => {
                        for i in 0..3 {
                            let key = format!("convection velocity {}", i + 1);
                            let v = match mat.as_ref().and_then(|m| m.get(&key)).is_some() {
                                true => ctx.real_at_nodes(mat.as_ref().expect("checked"), &key, e)?,
                                false => match &eq {
                                    Some(q) => ctx.real_at_nodes(q, &key, e)?,
                                    None => None,
                                },
                            };
                            if let Some(v) = v {
                                for (o, x) in velo.iter_mut().zip(v) {
                                    o[i] = x;
                                }
                            }
                        }
                    }
                    "computed" => {
                        let fname = eq
                            .as_ref()
                            .and_then(|q| q.string("flow solution name"))
                            .map_or_else(|| "flow solution".to_string(), elmer_core::normalize_key);
                        let f = ctx.variable(&fname).ok_or_else(|| {
                            SolverError::fatal(CALLER, format!("Convection flag set to > computed <, but no variable >{fname}< found"))
                        })?;
                        let ns = f.dofs;
                        if !(dim == 2 && ns == 3 || dim == 3 && ns == 4) {
                            return Err(SolverError::fatal(CALLER, format!("DIM={dim} NSDOFs={ns} does not combine. Aborting")));
                        }
                        let fperm = f.perm.map(|p| p.to_vec());
                        let prev: Option<Vec<f64>> = ctx
                            .sim
                            .vars
                            .get(&fname)
                            .and_then(|v| v.prev_values.first().cloned());
                        let fv = ctx.variable(&fname).expect("checked").values.to_vec();
                        for (o, &k) in velo.iter_mut().zip(&nodes) {
                            let s = fperm.as_ref().map_or(k, |p| p[k as usize]);
                            if s == NO_DOF {
                                return Err(SolverError::fatal(CALLER, "a surface node outside the flow solution"));
                            }
                            let j = s as usize * ns;
                            for i in 0..dim {
                                o[i] = if transient && (cv - 1.0).abs() > 0.001 {
                                    let pv = prev.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no previous flow solution"))?;
                                    cv * fv[j + i] + (1.0 - cv) * pv[j + i]
                                } else {
                                    fv[j + i]
                                };
                            }
                        }
                    }
                    _ => {}
                }
                // GetVectorLocalSolution(MeshVelocity, 'Mesh Velocity').
                let mut mesh_velo = vec![[0.0; 3]; n];
                if ale {
                    if let Some(mv) = ctx.variable("mesh velocity") {
                        let mperm = mv.perm.map(|p| p.to_vec());
                        for (o, &k) in mesh_velo.iter_mut().zip(&nodes) {
                            let s = mperm.as_ref().map_or(k, |p| p[k as usize]);
                            if s != NO_DOF {
                                for i in 0..mv.dofs.min(3) {
                                    o[i] = mv.values[s as usize * mv.dofs + i];
                                }
                            }
                        }
                    }
                }
                // The accumulation (a normal flux) or a flux vector.
                let mut source = vec![0.0; n];
                let mut flux = vec![[0.0; 3]; n];
                let mut normal_flux = false;
                let substantial = bf.is_none();
                if let Some(b) = &bf {
                    match ctx.real_at_nodes(b, &format!("{name} accumulation"), e)? {
                        Some(v) => {
                            source = v;
                            normal_flux = true;
                        }
                        None => {
                            for i in 0..dim {
                                if let Some(v) = ctx.real_at_nodes(b, &format!("{name} accumulation flux {}", i + 1), e)? {
                                    for (o, x) in flux.iter_mut().zip(v) {
                                        o[i] = x;
                                    }
                                }
                            }
                        }
                    }
                }
                // ElemFreeSurf: the previous step's surface.
                let old: Vec<f64> = if transient {
                    let v = ctx.sim.vars.get(&name).ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
                    let h = v.prev_values.first().ok_or_else(|| SolverError::fatal(CALLER, "no history"))?;
                    nodes.iter().map(|&k| h[perm[k as usize] as usize]).collect()
                } else {
                    vec![0.0; n]
                };

                // LocalMatrix.
                let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| SolverError::fatal(CALLER, "no FE backend"))?;
                let hk = elmer_fe::element_diameter(etype, &xyz, false);
                // With bubbles: 2n basis functions (the nodal ones times the
                // element bubble after them) on the gausspoints2 rule; SU and
                // SW stay zero, so the Tau terms vanish.
                let nb = if bubbles { 2 * n } else { n };
                let np = if bubbles {
                    Some(elmer_fe::element_type(etype.0).map_err(|m| SolverError::fatal("GaussPoints", m.to_string()))?.gauss_points2)
                } else {
                    None
                };
                let mut stiff = vec![0.0; nb * nb];
                let mut force = vec![0.0; nb];
                let mut mass = vec![0.0; nb * nb];
                for qp in fe.quadrature.gauss_points(etype, np) {
                    fe.basis.eval(etype, &xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    let (bb, gb) = if bubbles {
                        crate::bulk::bubble_basis(etype, &be.basis[..n], &be.dbasis_dx[..n])
                            .map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?
                    } else {
                        (be.basis[..n].to_vec(), be.dbasis_dx[..n].to_vec())
                    };
                    let (b, g) = (&bb[..], &gb[..]);
                    let s = qp.weight * be.det_j;
                    let mut grad_fs = [0.0; 3];
                    for (i, gi) in grad_fs.iter_mut().enumerate().take(dim - 1) {
                        *gi = (0..n).fold(0.0, |acc, k| acc + g[k][i] * old[k]);
                    }
                    grad_fs[dim - 1] = 1.0;
                    let mut vg = [0.0; 3];
                    for (i, v) in vg.iter_mut().enumerate().take(dim) {
                        *v = if ale && i < dim - 1 {
                            (0..n).fold(0.0, |acc, k| acc + b[k] * (velo[k][i] - mesh_velo[k][i]))
                        } else {
                            (0..n).fold(0.0, |acc, k| acc + b[k] * velo[k][i])
                        };
                    }
                    let norm_grad = if dim == 3 {
                        (1.0 + grad_fs[0].powi(2) + grad_fs[1].powi(2)).sqrt()
                    } else {
                        (1.0 + grad_fs[0].powi(2)).sqrt()
                    };
                    let unorm = vg[..dim - 1].iter().map(|v| v * v).sum::<f64>().sqrt();
                    let tau = if unorm != 0.0 { hk / (2.0 * unorm) } else { 0.0 };
                    let su: Vec<f64> = if bubbles {
                        vec![0.0; nb]
                    } else {
                        (0..n).map(|p| (0..dim - 1).fold(0.0, |acc, i| acc + vg[i] * g[p][i])).collect()
                    };
                    let sw = su.clone();
                    for pp in 0..nb {
                        for q in 0..nb {
                            let a = &mut stiff[pp * nb + q];
                            for i in 0..dim - 1 {
                                *a += s * vg[i] * g[q][i] * b[pp];
                            }
                            *a += s * tau * su[q] * sw[pp];
                        }
                    }
                    if transient {
                        for pp in 0..nb {
                            for q in 0..nb {
                                mass[pp * nb + q] += s * b[q] * (b[pp] + tau * sw[pp]);
                            }
                        }
                    }
                    let src = if substantial {
                        0.0
                    } else if normal_flux {
                        norm_grad * (0..n).fold(0.0, |acc, k| acc + source[k] * b[k])
                    } else {
                        (0..dim).fold(0.0, |acc, i| acc + (0..n).fold(0.0, |a2, k| a2 + b[k] * flux[k][i]) * grad_fs[i])
                    };
                    for pp in 0..nb {
                        force[pp] += (vg[dim - 1] + src) * (b[pp] + tau * sw[pp]) * s;
                    }
                }
                // Default1stOrderTime, then Condensate. Add1stOrderTime
                // takes the element's n dofs, but BDFLocal and VBDFLocal
                // loop over the whole local matrix (SIZE(StiffMatrix)), the
                // force over the first n columns of the mass: with bubbles
                // and BDF the other three blocks get the same treatment.
                let block = |m: &[f64], r0: usize, c0: usize| -> Vec<f64> {
                    (0..n).flat_map(|pp| m[(r0 + pp) * nb + c0..(r0 + pp) * nb + c0 + n].to_vec()).collect()
                };
                let mut local = LocalSystem::zeros(n);
                local.stiff = block(&stiff, 0, 0);
                local.force = force[..n].to_vec();
                if transient {
                    local.mass = Some(block(&mass, 0, 0));
                    ctx.default_first_order_time(&mut local, e, dt)?;
                    if bubbles && bdf {
                        for (r0, c0) in [(n, 0), (0, n), (n, n)] {
                            let mut blk = LocalSystem::zeros(n);
                            blk.stiff = block(&stiff, r0, c0);
                            blk.mass = Some(block(&mass, r0, c0));
                            if (r0, c0) == (n, 0) {
                                blk.force = force[n..].to_vec();
                            }
                            ctx.default_first_order_time(&mut blk, e, dt)?;
                            for pp in 0..n {
                                stiff[(r0 + pp) * nb + c0..(r0 + pp) * nb + c0 + n].copy_from_slice(&blk.stiff[pp * n..(pp + 1) * n]);
                            }
                            if (r0, c0) == (n, 0) {
                                force[n..].copy_from_slice(&blk.force);
                            }
                        }
                    }
                }
                local.mass = None;
                if bubbles {
                    for pp in 0..n {
                        force[pp] = local.force[pp];
                        stiff[pp * nb..pp * nb + n].copy_from_slice(&local.stiff[pp * n..(pp + 1) * n]);
                    }
                    let (ks, fs) = condensate(n, &stiff, &force)
                        .ok_or_else(|| SolverError::fatal("InvertMatrix", "singular bubble block"))?;
                    local.stiff = ks;
                    local.force = fs;
                }
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.default_dirichlet()?;
            // The limiters: an active node's row becomes the identity with
            // its limit on the right-hand side; the system is kept for the
            // residual.
            let mut kept = None;
            if apply_dirichlet {
                let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
                kept = Some((sys.matrix.values.clone(), sys.rhs.clone()));
                for (i, a) in self.active.iter().enumerate() {
                    if a[0] && a[1] {
                        return Err(SolverError::fatal(CALLER, "Upper as well as lower limiter active - this is a deadlock"));
                    }
                    let k = perm.get(i).copied().unwrap_or(NO_DOF);
                    if (a[0] || a[1]) && k != NO_DOF {
                        let k = k as usize;
                        let m = &mut sys.matrix;
                        for v in &mut m.values[m.row_ptr[k]..m.row_ptr[k + 1]] {
                            *v = 0.0;
                        }
                        let d = (m.row_ptr[k]..m.row_ptr[k + 1])
                            .find(|&t| m.col_idx[t] as usize == k)
                            .ok_or_else(|| SolverError::fatal(CALLER, "no diagonal entry"))?;
                        m.values[d] = 1.0;
                        sys.rhs[k] = if a[0] { self.limits[i][0] } else { self.limits[i][1] };
                    }
                }
            }
            prev_norm = ctx.primary().map_or(0.0, |_| ctx.convergence().map_or(0.0, |c| c.norm));
            let norm = ctx.default_solve()?;
            let change = if prev_norm + norm != 0.0 { 2.0 * (prev_norm - norm).abs() / (prev_norm + norm) } else { 0.0 };
            ctx.info(&caller, &format!(" Result Norm   : {norm:>25.17E}"), 4);
            ctx.info(&caller, &format!(" Relative Change : {change:>25.17E}"), 4);
            if let Some((values, rhs)) = kept {
                self.update_limiters(ctx, &name, &perm, values, rhs, linear_tol, iter)?;
            }
            if need_old {
                relax = relax_towards_previous(ctx, &caller, &name, &perm, relax, max_disp)?;
            }
            if change < nonlinear_tol {
                ctx.info(&caller, &format!("Converged after{iter} iterations"), 4);
                break;
            }
        }
        Ok(())
    }
}

impl FreeSurfaceSolver {
    /// After the solve (FreeSurfaceSolver.F90:878-920): the residual
    /// `A x - b` of the system before the limiters, a node going active when
    /// its value passes a limit, inactive again (from the second iteration)
    /// when the residual pulls it back past the linear tolerance; `<var>
    /// Residual` is the residual on the active nodes and zero elsewhere.
    #[allow(clippy::too_many_arguments)]
    fn update_limiters(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        name: &str,
        perm: &[u32],
        values: Vec<f64>,
        rhs: Vec<f64>,
        linear_tol: f64,
        iter: i32,
    ) -> Result<(), SolverError> {
        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(CALLER, "no linear system"))?;
        sys.matrix.values = values;
        sys.rhs = rhs;
        let x = ctx.primary().ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?.values.to_vec();
        let sys = ctx.system().expect("checked above");
        let mut r = vec![0.0; sys.rhs.len()];
        // CRS_MatrixVectorMultiply (FreeSurfaceSolver.F90:888) of a one-dof
        // variable's matrix.
        elmer_solver::crs_matrix_vector_multiply(&sys.matrix, 1, &x, &mut r);
        for (ri, bi) in r.iter_mut().zip(&sys.rhs) {
            *ri -= bi;
        }
        let mut out = Vec::new();
        for (i, &l) in perm.iter().enumerate() {
            if l == NO_DOF {
                continue;
            }
            let l = l as usize;
            let (lim, val) = (self.limited[i], self.limits[i]);
            let a = &mut self.active[i];
            if lim[0] && x[l] - val[0] < 0.0 {
                a[0] = true;
            }
            if lim[1] && x[l] - val[1] > 0.0 {
                a[1] = true;
            }
            if lim[0] && r[l] < -linear_tol && iter > 1 {
                a[0] = false;
            }
            if lim[1] && r[l] > linear_tol && iter > 1 {
                a[1] = false;
            }
            out.push((i, if !a[0] && !a[1] { 0.0 } else { r[l] }));
        }
        let rname = format!("{name} residual");
        let rv = ctx
            .sim
            .vars
            .get_mut(&rname)
            .ok_or_else(|| SolverError::fatal(CALLER, format!(">{name} Residual < not associated")))?;
        for (i, v) in out {
            let s = match rv.perm.as_deref() {
                Some(p) => p.get(i).copied().unwrap_or(NO_DOF),
                None => i as u32,
            };
            if s != NO_DOF {
                rv.values[s as usize] = v;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The surface moved by 0.04 at most, against a limit of 0.01: the
    /// factor drops to a quarter and every surface node moves a quarter of
    /// its way; the node off the surface keeps its value.
    #[test]
    fn the_largest_change_scales_the_relaxation_to_the_limit() {
        let perm = [1, NO_DOF, 0];
        let prev = [1.0, 2.0];
        let mut values = vec![1.02, 2.04];
        let maxdh = max_change(&values, &prev, &perm);
        assert!((maxdh - 0.04).abs() < 1e-15);
        let relax = limited(1.0, 0.01, maxdh);
        assert!((relax - 0.25).abs() < 1e-14);
        relax_values(&mut values, &prev, &perm, relax);
        assert!((values[0] - 1.005).abs() < 1e-15 && (values[1] - 2.01).abs() < 1e-15);
        assert_eq!(limited(0.5, 0.1, 0.04), 0.5, "under the limit the factor stays");
        assert_eq!(max_change(&values, &prev, &[NO_DOF]), -f64::MAX);
    }

    #[test]
    fn the_condensed_system_keeps_the_nodal_solution_of_the_full_one() {
        // A 4 x 4 system, two nodal and two bubble dofs, with solution x.
        let k = [4.0, 1.0, 0.5, 0.2, 1.0, 3.0, 0.3, 0.1, 0.5, 0.3, 2.0, 0.4, 0.2, 0.1, 0.4, 5.0];
        let x = [1.0, -2.0, 0.5, 3.0];
        let f: Vec<f64> = (0..4).map(|i| (0..4).map(|j| k[i * 4 + j] * x[j]).sum()).collect();
        let (ks, fs) = condensate(2, &k, &f).expect("regular bubble block");
        for i in 0..2 {
            let r = ks[i * 2] * x[0] + ks[i * 2 + 1] * x[1];
            assert!((r - fs[i]).abs() < 1e-12, "row {i}: {r} != {}", fs[i]);
        }
    }
}
