//! `DistributeSource` (DistributeSource.F90): a current density given on a
//! local mesh (`Local Current Density` of the local bodies' body force) is
//! integrated against the edge basis of the run's first mesh, into the
//! right-hand side vector `g` of the solver owning it (and the nodal
//! `g fix` of its fixing potential). The solver runs on the local mesh
//! (`Mesh = "..."`); `WhitneyAVSolver` adds `g` and `g fix` with
//! `Precomputed Source Term` and `Precomputed Fixing Term`.
//!
//! Each integration point of a local element is located in the first mesh
//! with its quadrant tree (`BuildQuadrantTree`, `FindLeafElements`,
//! `PointInElement` with its default tolerances), or by a linear search
//! when the point is in no leaf. The edge basis is evaluated with the
//! first two local coordinates swapped (`vb = LocalCoordinates(1); ub =
//! LocalCoordinates(2)`, DistributeSource.F90:296-298), as Elmer does.
//!
//! Serial runs and the lowest-order (non-Piola) Whitney basis of the
//! owning solver, on tetrahedral and hexahedral local elements; the rest
//! is refused.

use elmer_core::{ElemId, MeshView};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::octree::{padded_bounding_box, QuadrantTree};
use elmer_interp::shape::Shape;
use elmer_physics_magneto::error::MagnetoError;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "IntegrateSource";
pub(crate) const PROCEDURE: (&str, &str) = ("DistributeSource", "DistributeSource");

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(DistributeSource)));
}

struct DistributeSource;

fn magneto(e: MagnetoError) -> SolverError {
    e.into()
}

/// `MATMUL( A(1:k,:), x )` of a `k x 3` matrix, each row summed in order.
fn row_dot(a: &[f64; 3], x: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for c in 0..3 {
        s += a[c] * x[c];
    }
    s
}

impl Solver for DistributeSource {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let Some(global) = ctx.main_mesh() else {
            return Err(SolverError::fatal("DistributeSource", "Meshes are the same!"));
        };
        if ctx.comm.size() > 1 {
            return Err(SolverError::Unsupported("DistributeSource in parallel".into()));
        }
        ctx.log.info(CALLER, "Projecting current sources between meshes", 4);
        let gmesh: &dyn MeshView = global.mesh;
        let dim = ctx.mesh.dim().max(gmesh.dim());

        // `GlobalMesh % RootQuadrant` (DistributeSource.F90:100-117).
        let tree = padded_bounding_box(gmesh).map(|bb| QuadrantTree::build(gmesh, bb, dim));

        // `RhsSol` and its solver (:146-160).
        let rhs = global.variable("g").ok_or_else(|| SolverError::fatal(CALLER, "Could not find variable: g"))?;
        let owner = global
            .owner("g")
            .ok_or_else(|| SolverError::fatal(CALLER, "Could not associate r.h.s. vector to any solver!"))?;
        let rperm = rhs.perm.as_deref().ok_or_else(|| SolverError::Unsupported("DistributeSource: a 'g' without a Perm".into()))?;
        let n_nodes = gmesh.n_nodes();
        let edge_basis = rperm.len() > n_nodes && rperm[n_nodes..].iter().any(|&k| k != elmer_core::NO_DOF);
        if !edge_basis {
            return Err(SolverError::fatal(CALLER, "Currently we assume edge basis!"));
        }
        ctx.log.info(CALLER, "Projecting source to edge basis functions", 4);
        // `EdgeElementStyle( GSolver % Values, PiolaT, ... )`.
        if elmer_physics_magneto::piola::is_piola(owner.params) {
            return Err(SolverError::Unsupported("DistributeSource onto the Piola edge basis".into()));
        }
        // `RhsSol % Perm( Elementb % EdgeIndexes + nNodes )` is the edge part
        // of the owner's `GetElementDOFs` when `g` has its `Perm`.
        let dofs = owner
            .dofs
            .ok_or_else(|| SolverError::Unsupported("DistributeSource: a 'g' of a nodal solver".into()))?;
        let dperm = dofs.perm();
        if rhs.dofs != 1 || dperm.perm.as_slice() != rperm {
            return Err(SolverError::Unsupported("DistributeSource: a 'g' with another Perm than its solver".into()));
        }
        let fix = global.variable("g fix");
        if fix.is_none() {
            ctx.log.warn(CALLER, "Could not find variable: g fix");
        }
        let fix_perm: Option<Vec<u32>> = match fix {
            Some(f) if f.dofs != 1 => return Err(SolverError::Unsupported("DistributeSource: a 'g fix' of several components".into())),
            Some(f) => Some(f.perm.as_deref().map_or_else(|| (0..n_nodes as u32).collect(), <[u32]>::to_vec)),
            None => None,
        };
        let mut rhs_values = vec![0.0; rhs.values.len()];
        let mut fix_values = fix.map(|f| vec![0.0; f.values.len()]);

        // The first mesh's elements: nodes, coordinates and edge DOF slots.
        let gbulk = gmesh.n_bulk();
        let mut gslots: Vec<Option<Vec<u32>>> = vec![None; gbulk];
        let mut slots = Vec::new();
        let edge_slots = |e: usize, slots: &mut Vec<u32>| -> Result<Vec<u32>, SolverError> {
            let el = gmesh.element(ElemId(e as u32));
            let ne = match el.etype.0 {
                504 => 6,
                808 => 12,
                706 => 9,
                605 => 8,
                c => return Err(SolverError::Unsupported(format!("DistributeSource: element type {c} of the first mesh"))),
            };
            dofs.element_slots(ElemId(e as u32), slots);
            let n = el.nodes.len();
            if slots.len() != ne && slots.len() != ne + n {
                return Err(SolverError::Unsupported("DistributeSource: an edge solver with other DOFs than nodes and edges".into()));
            }
            Ok(slots[slots.len() - ne..].to_vec())
        };

        let tol = PointTol::default();
        let mut status = elmer_fe::metric::MetricStatus::default();
        let mut be = elmer_core::BasisEval::default();
        let (mut no_fails, mut no_found) = (0usize, 0usize);
        for i in 0..ctx.mesh.n_bulk() {
            let e = ElemId(i as u32);
            let Some(bf) = ctx.body_params(e).and_then(|b| b.body_force) else { continue };
            let bf = bf.clone();
            let Some(curr) = elmer_physics_magneto::piola::nodal_vector(ctx, &bf, "local current density", e)? else { continue };
            let el = ctx.mesh.element(e);
            let code = el.etype.0;
            // `EdgeElementGaussPoints(family, .FALSE., 1)`: the standard
            // rules of `edge_rule` for these families.
            if !matches!(code, 504 | 808) {
                return Err(SolverError::Unsupported(format!("DistributeSource: local element type {code}")));
            }
            let rule = elmer_physics_magneto::local::edge_rule(code).map_err(magneto)?;
            let def = elmer_fe::element_type(code).map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let n = xyz.len();
            for t in 0..rule.len() {
                elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be)
                    .map_err(|err| SolverError::fatal(CALLER, err.to_string()))?;
                let det_j = be.det_j;
                let basis = &be.basis[..n];
                let mut point = [0.0; 3];
                let mut cd = [0.0; 3];
                for c in 0..3 {
                    point[c] = (0..n).fold(0.0, |s, k| s + basis[k] * xyz[k][c]);
                    cd[c] = (0..n).fold(0.0, |s, k| s + basis[k] * curr[k][c]);
                }

                let probe = |b: u32| {
                    let elb = gmesh.element(ElemId(b));
                    let xb: Vec<[f64; 3]> = elb.nodes.iter().map(|&k| gmesh.coord(k)).collect();
                    let shape = Shape::get(elb.etype.0)?;
                    let p = point_in_element(shape, &xb, point, tol, false, dim);
                    p.inside.then_some((b, p.uvw))
                };
                let hit = match tree.as_ref().map(|tr| tr.leaf_elements(point)) {
                    Some(Some(leaf)) => leaf.iter().find_map(|&b| probe(b)),
                    Some(None) => (0..gbulk as u32).find_map(probe),
                    None => None,
                };
                let Some((b, lc)) = hit else {
                    ctx.log.info(CALLER, &format!("Point {} was not found in any of the elements!", i + 1), 15);
                    no_fails += 1;
                    continue;
                };
                no_found += 1;
                let b = b as usize;
                if gslots[b].is_none() {
                    gslots[b] = Some(edge_slots(b, &mut slots)?);
                }
                let rhs_ind = gslots[b].as_deref().expect("set above");
                let elb = gmesh.element(ElemId(b as u32));
                let xb: Vec<[f64; 3]> = elb.nodes.iter().map(|&k| gmesh.coord(k)).collect();
                let gindex: Vec<i64> = elb.nodes.iter().map(|&k| k as i64 + 1).collect();
                // `vb = LocalCoordinates(1); ub = LocalCoordinates(2)`.
                let pt = elmer_physics_magneto::local::eval_point(elb.etype.0, &xb, &gindex, [lc[1], lc[0], lc[2]], &mut status)
                    .map_err(magneto)?;
                let s = rule.s[t];
                if rhs_ind.iter().all(|&k| k != elmer_core::NO_DOF) {
                    for (j, &k) in rhs_ind.iter().enumerate() {
                        rhs_values[k as usize] += row_dot(&pt.w[j], &cd) * det_j * s;
                    }
                }
                if let (Some(fp), Some(fv)) = (fix_perm.as_deref(), fix_values.as_mut()) {
                    let ind: Vec<u32> = elb.nodes.iter().map(|&k| fp.get(k as usize).copied().unwrap_or(elmer_core::NO_DOF)).collect();
                    if ind.iter().all(|&k| k != elmer_core::NO_DOF) {
                        for (j, &k) in ind.iter().enumerate() {
                            fv[k as usize] += row_dot(&pt.dbasis[j], &cd) * det_j * s;
                        }
                    }
                }
            }
        }
        ctx.log.info(CALLER, "Integration finished", 15);
        if no_fails == 0 {
            ctx.log.info(CALLER, &format!("Found all nodes {no_found} in the target mesh"), 6);
        } else {
            ctx.log.warn(CALLER, &format!("Points not found: {no_fails} (found {no_found})"));
        }
        let sums = |v: &[f64]| (v.iter().fold(0.0, |s, x| s + x), v.iter().fold(0.0, |s, x| s + x.abs()));
        let list = elmer_fixtures::udf::list_real;
        let (a, b) = sums(&rhs_values);
        println!(" Global source sum:{}{}", list(a), list(b));
        if let Some(fv) = &fix_values {
            let (a, b) = sums(fv);
            println!(" Global fixing sum:{}{}", list(a), list(b));
        }
        ctx.set_main_mesh_values("g", rhs_values)?;
        if let Some(fv) = fix_values {
            ctx.set_main_mesh_values("g fix", fv)?;
        }
        Ok(())
    }
}
