//! `ForceCompute` (fem/src/modules/FluidicForce.F90): the force of the flow
//! on the boundaries with `Calculate Fluidic Force`. At each integration
//! point of a boundary element the stress `mu (grad u + grad u^T) - p I`
//! (less `2/3 mu div u` for a compressible material) is taken in the
//! element's parent from the flow field (`Velocity Field Name`, default
//! `Flow Solution`: the velocity components and the pressure last) and
//! integrated against the parent-oriented normal (`NormalVector(..,
//! Check = .TRUE.)`), with the area and, given `Moment About`, the moment.
//! Per boundary condition (or summed, `Sum Forces`) they go to the
//! Simulation as `res: fluid force [1-3|area] bc <k>` (`res: fluid moment
//! i bc <k>`).
//!
//! The parent is the left one if the field covers its first nodes, else the
//! right one; its material gives `Viscosity` at its nodes. In the
//! axisymmetric systems the weight is `2 pi r` (FluidicForce.F90:405-415)
//! and the compressible divergence has the `u_r / r` term (:461-467).
//! Refused: `Shear Stress Output` (a file of its own) and the coordinate
//! systems other than Cartesian, axisymmetric and cylindric symmetric.

#![allow(clippy::needless_range_loop)]

use elmer_core::{BasisEval, ElemId, ElementBasis, MeshView, Params, Value};
use elmer_fe::{CoordinateKind, CoordinateSystem, LagrangeBasis};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "ForceCompute";
const PROCEDURE: (&str, &str) = ("FluidicForce", "ForceCompute");

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(ForceCompute)));
}

struct ForceCompute;

fn unsupported(m: impl Into<String>) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {}", m.into()))
}

/// `Element % TYPE % NodeU/V/W` of node `k`.
fn node_uvw(code: u16, k: usize) -> Result<[f64; 3], SolverError> {
    let d = elmer_fe::element_type(code).map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
    let at = |v: &Vec<f64>| v.get(k).copied().unwrap_or(0.0);
    Ok([at(&d.node_u), at(&d.node_v), at(&d.node_w)])
}

fn coords(mesh: &dyn MeshView, nodes: &[u32]) -> Vec<[f64; 3]> {
    nodes.iter().map(|&k| mesh.coord(k)).collect()
}

/// `Moment About` (a constant array, `mWork(1:dim,1)`) or `Moment About
/// i`, and whether any was given.
fn moment_about(ctx: &SolverCtx<'_>, bc: &elmer_core::ParamMap, dim: usize) -> Result<([f64; 3], bool), SolverError> {
    let mut about = [0.0f64; 3];
    if let Some(Value::Real { data, .. }) = bc.get("moment about") {
        let m = dim.min(data.len());
        about[..m].copy_from_slice(&data[..m]);
        return Ok((about, true));
    }
    let mut found = false;
    for i in 0..3 {
        if let Some(x) = ctx.creal(bc, &format!("moment about {}", i + 1))? {
            about[i] = x;
            found = true;
        }
    }
    Ok((about, found))
}

impl Solver for ForceCompute {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-------------------------------------", 4);
        ctx.info(CALLER, "Computing Fluidic Force:  ", 4);
        ctx.info(CALLER, "-------------------------------------", 4);
        let params = ctx.params().clone();
        let csys = ctx.simulation_params().string("coordinate system");
        let cs = CoordinateSystem::from_keyword(csys, ctx.mesh.dim())
            .ok_or_else(|| SolverError::fatal("SetCoordinateSystem", "Unknown Coordinate System"))?;
        if cs.kind != CoordinateKind::Cartesian && !cs.is_axisymmetric() {
            return Err(unsupported("coordinate systems other than Cartesian and the axisymmetric ones"));
        }
        let cartesian = cs.kind == CoordinateKind::Cartesian;
        let dim = cs.dim;
        if params.logical("shear stress output") == Some(true) && dim != 3 {
            return Err(unsupported("Shear Stress Output"));
        }
        if params.logical("shear stress output") == Some(true) {
            ctx.warn("FluidicForce", "Shear stress output not implemented for 3D cases");
        }
        let viscous = params.logical("calculate viscous force").unwrap_or(true);
        let sum_forces = params.logical("sum forces") == Some(true);
        let var_name = params.string("velocity field name").unwrap_or("flow solution").to_string();
        let var = ctx
            .sim
            .vars
            .get(&var_name)
            .ok_or_else(|| SolverError::fatal("VariableGet", format!("variable not found: {var_name}")))?;
        let (perm, values, dofs) = (var.perm.clone(), var.values.clone(), var.dofs);
        let slot = |k: u32| -> Option<usize> {
            match &perm {
                Some(p) => p.get(k as usize).copied().filter(|&s| s != elmer_core::NO_DOF).map(|s| s as usize),
                None => Some(k as usize),
            }
        };

        let nbc = ctx.sim.model.boundary_conditions.len();
        let mut forces = vec![[0.0f64; 3]; nbc];
        let mut moments = vec![[0.0f64; 3]; nbc];
        let mut areas = vec![0.0f64; nbc];
        let mut calc_moment = false;
        let basis = LagrangeBasis::new(dim);
        let (mut ev, mut pev) = (BasisEval::default(), BasisEval::default());
        let nb = ctx.mesh.n_bulk();
        for t in nb..nb + ctx.mesh.n_boundary() {
            let e = ElemId(t as u32);
            let el = ctx.mesh.element(e);
            if el.etype.0 == 101 {
                continue;
            }
            let Some(k) = ctx.sim.model.bc_of_tag(el.tag) else { continue };
            let bc = ctx.sim.model.boundary_conditions[k - 1].clone();
            if bc.logical("calculate fluidic force") != Some(true) {
                continue;
            }
            let nodes = el.nodes.to_vec();
            let n = nodes.len();
            // `ALL(Var % Perm(Parent % NodeIndexes(1:n)) > 0)`: the parent's
            // first n nodes.
            let covers = |p: ElemId| ctx.mesh.element(p).nodes.iter().take(n).all(|&q| slot(q).is_some());
            let [left, right] = el.parents;
            let parent = match (left.filter(|&p| covers(p)), right.filter(|&p| covers(p))) {
                (Some(p), _) | (None, Some(p)) => p,
                _ => return Err(SolverError::fatal(CALLER, "No flow solution available for specified boundary")),
            };
            let material = ctx.body_params(parent).and_then(|b| b.material).cloned().unwrap_or_default();
            let compressible = material
                .string("compressibility model")
                .is_some_and(|m| elmer_core::normalize_key(m) != "incompressible");
            let pel = ctx.mesh.element(parent);
            let pnodes = pel.nodes.to_vec();
            let pn = pnodes.len();
            let visc_nodes = ctx.real_at_nodes(&material, "viscosity", parent)?.unwrap_or_else(|| vec![0.0; pn]);
            let (about, moment) = moment_about(ctx, &bc, dim)?;
            calc_moment = moment;
            let mut velocity = vec![[0.0f64; 3]; pn];
            let mut pressure = vec![0.0f64; pn];
            for (i, &q) in pnodes.iter().enumerate() {
                let s = slot(q).ok_or_else(|| SolverError::fatal(CALLER, "No flow solution available for specified boundary"))?;
                for j in 0..dim {
                    velocity[i][j] = values[dofs * s + j];
                }
                pressure[i] = values[dofs * s + dofs - 1];
            }
            let xyz = coords(ctx.mesh, &nodes);
            let pxyz = coords(ctx.mesh, &pnodes);
            // The boundary nodes' reference coordinates in the parent.
            let mut loc = vec![[0.0f64; 3]; n];
            for (i, &q) in nodes.iter().enumerate() {
                if let Some(j) = pnodes.iter().position(|&r| r == q) {
                    loc[i] = node_uvw(pel.etype.0, j)?;
                }
            }
            let viscosity_model = material.get("viscosity model").is_some();

            // ForceIntegrate.
            let def = elmer_fe::element_type(el.etype.0).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(el.etype, Some(def.gauss_points))
                .map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let (mut force, mut moment, mut area) = ([0.0f64; 3], [0.0f64; 3], 0.0f64);
            for l in 0..rule.len() {
                let uvw = [rule.u[l], rule.v[l], rule.w[l]];
                basis.eval(el.etype, &xyz, uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let b = ev.basis[..n].to_vec();
                // s = 2*PI off Cartesian; s * SqrtMetric * detJ * S_Integ(t).
                let xpos = (0..n).fold(0.0, |a, i| a + xyz[i][0] * b[i]);
                let s = if cartesian {
                    ev.det_j * rule.s[l]
                } else {
                    let ypos = (0..n).fold(0.0, |a, i| a + xyz[i][1] * b[i]);
                    let zpos = (0..n).fold(0.0, |a, i| a + xyz[i][2] * b[i]);
                    2.0 * std::f64::consts::PI * cs.sqrt_metric(xpos, ypos, zpos) * ev.det_j * rule.s[l]
                };
                let normal = elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [uvw[0], uvw[1]])?;
                let puvw: [f64; 3] = std::array::from_fn(|c| (0..n).fold(0.0, |a, i| a + b[i] * loc[i][c]));
                basis.eval(pel.etype, &pxyz, puvw, &mut pev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let pb = &pev.basis[..pn];
                let pdb = &pev.dbasis_dx[..pn];
                let mut stress = [[0.0f64; 3]; 3];
                let (mut div, mut visc) = (0.0f64, 0.0f64);
                if viscous {
                    // Grad = MATMUL(Velocity(:,1:pn), ParentdBasisdx).
                    let mut grad = [[0.0f64; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            grad[i][j] = (0..pn).fold(0.0, |a, q| a + velocity[q][i] * pdb[q][j]);
                        }
                    }
                    visc = (0..pn).fold(0.0, |a, q| a + visc_nodes[q] * pb[q]);
                    if viscosity_model {
                        ctx.warn("FluidicForce", "Viscosity models ignored in fluidic force computation");
                    }
                    if compressible && cartesian {
                        for i in 0..dim {
                            div += grad[i][i];
                        }
                    } else if compressible {
                        let s1 = (0..pn).fold(0.0, |a, q| a + velocity[q][0] * pdb[q][0]);
                        let s2 = (0..pn).fold(0.0, |a, q| a + velocity[q][0] * pb[q]);
                        let s3 = (0..pn).fold(0.0, |a, q| a + velocity[q][1] * pdb[q][1]);
                        div = s1 + s2 / xpos + s3;
                    }
                    for i in 0..3 {
                        for j in 0..3 {
                            stress[i][j] = visc * (grad[i][j] + grad[j][i]);
                        }
                    }
                }
                let p = (0..pn).fold(0.0, |a, q| a + pressure[q] * pb[q]);
                for i in 0..dim {
                    stress[i][i] = stress[i][i] - p - (2.0 / 3.0) * visc * div;
                }
                // LForce = -MATMUL(Stress, Normal).
                let lforce: [f64; 3] = std::array::from_fn(|i| -(0..3).fold(0.0, |a, j| a + stress[i][j] * normal[j]));
                for i in 0..3 {
                    force[i] += s * lforce[i];
                }
                if calc_moment {
                    let r: [f64; 3] = std::array::from_fn(|c| (0..n).fold(0.0, |a, i| a + (xyz[i][c] - about[c]) * b[i]));
                    let lm = [
                        r[1] * lforce[2] - r[2] * lforce[1],
                        r[2] * lforce[0] - r[0] * lforce[2],
                        r[0] * lforce[1] - r[1] * lforce[0],
                    ];
                    for i in 0..3 {
                        moment[i] += s * lm[i];
                    }
                }
                area += s;
            }
            for i in 0..3 {
                forces[k - 1][i] += force[i];
                moments[k - 1][i] += moment[i];
            }
            areas[k - 1] += area;
        }

        let fmt = |v: f64| elmer_solver::fortran_fmt::es(v, 17, 6);
        for k in 0..nbc {
            let name = if sum_forces {
                if k > 0 {
                    break;
                }
                areas[0] = areas.iter().sum();
                for i in 0..3 {
                    forces[0][i] = forces.iter().map(|f| f[i]).sum();
                    moments[0][i] = moments.iter().map(|m| m[i]).sum();
                }
                String::new()
            } else {
                if ctx.sim.model.boundary_conditions[k].logical("calculate fluidic force") != Some(true) {
                    continue;
                }
                format!("bc {}", k + 1)
            };
            ctx.info(CALLER, &format!("Forces on Boundary {name}"), 4);
            let shown: String = forces[k].iter().map(|&f| fmt(f)).collect();
            ctx.info(CALLER, &format!("Fluidic Force:{shown}"), 4);
            let resultant = (forces[k][0].powi(2) + forces[k][1].powi(2) + forces[k][2].powi(2)).sqrt();
            ctx.info(CALLER, &format!("Resultant Force:{}", fmt(resultant)), 4);
            ctx.info(CALLER, &format!("Contact Area:   {}", fmt(areas[k])), 4);
            let key = |what: &str| format!("res: {what} {name}").trim_end().to_string();
            let sim = &mut ctx.sim.model.simulation;
            if calc_moment {
                for i in [3, 2, 1] {
                    elmer_solver::results::add_result(sim, &key(&format!("fluid moment {i}")), moments[k][i - 1]);
                }
            }
            elmer_solver::results::add_result(sim, &key("fluid force area"), areas[k]);
            elmer_solver::results::add_result(sim, &key("fluid force"), resultant);
            if dim > 2 {
                elmer_solver::results::add_result(sim, &key("fluid force 3"), forces[k][2]);
            }
            elmer_solver::results::add_result(sim, &key("fluid force 2"), forces[k][1]);
            elmer_solver::results::add_result(sim, &key("fluid force 1"), forces[k][0]);
        }
        Ok(())
    }
}
