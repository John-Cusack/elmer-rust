//! `SaveSTLSurface` (SaveUtils.F90:1439): ResultOutputSolver's `STL Format`.
//! The triangles and quadrilaterals (split in two) of the surface are
//! written as ASCII STL, one `solid` per body with `STL Separate Bodies`
//! (a 3D mesh's boundary elements by the body of the parent on that side).
//! `OrientFacets` winds every connected patch consistently and turns it so
//! that it agrees with its elements' votes.
//!
//! Ported: serial runs, `STL Separate Bodies`, the whole-mesh form, `STL
//! Filename`, and `Reference Values` (the six checksums of the written
//! facets, compared by `AscBinCompareNorm` into the solver's norm).
//! Refused: `STL Separate BCs` and `STL Min/Max Entity`.

use std::path::PathBuf;

use elmer_core::{ElemId, MeshView, ParamMap, Params};
use elmer_solver::stl::{orient_facets, write_solid, Facet};
use elmer_solver::{Solver, SolverCtx, SolverError};

/// `NormalVector( Boundary, Nodes [, Parent] )` of a surface element (no
/// orientation check without `parent`).
fn normal(ctx: &SolverCtx<'_>, e: ElemId, parent: Option<ElemId>) -> Result<[f64; 3], SolverError> {
    let el = ctx.mesh.element(e);
    let def = elmer_fe::element_type(el.etype.0).map_err(|m| SolverError::fatal("NormalVector", m.to_string()))?;
    let n = def.n_nodes;
    let xyz: Vec<[f64; 3]> = el.nodes[..n].iter().map(|&k| ctx.mesh.coord(k)).collect();
    let (u, v) = if el.etype.0 / 100 == 3 { (1.0 / 3.0, 1.0 / 3.0) } else { (0.0, 0.0) };
    let mut dl = vec![[0.0f64; 3]; n];
    elmer_fe::basis::nodal_first_derivatives(def, u, v, 0.0, &mut dl);
    let dot = |k: usize, c: usize| {
        let mut s = 0.0;
        for i in 0..n {
            s += dl[i][k] * xyz[i][c];
        }
        s
    };
    let (dxdu, dydu, dzdu) = (dot(0, 0), dot(0, 1), dot(0, 2));
    let (dxdv, dydv, dzdv) = (dot(1, 0), dot(1, 1), dot(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det = 1.0 / (auu * avv - auv * auv).sqrt();
    let mut nrm = [
        (dydu * dzdv - dydv * dzdu) * det,
        (dxdv * dzdu - dxdu * dzdv) * det,
        (dxdu * dydv - dxdv * dydu) * det,
    ];
    let Some(p) = parent else { return Ok(nrm) };
    // `CheckNormalDirectionParent`: the point at the element's centre,
    // the parent's centre.
    let mut b = vec![0.0f64; n];
    elmer_fe::basis::nodal_basis(def, u, v, 0.0, &mut b);
    let mut c = [0.0f64; 3];
    for (k, ck) in c.iter_mut().enumerate() {
        for i in 0..n {
            *ck += b[i] * xyz[i][k];
        }
    }
    let pel = ctx.mesh.element(p);
    let pdef = elmer_fe::element_type(pel.etype.0).map_err(|m| SolverError::fatal("NormalVector", m.to_string()))?;
    let (pu, pv, pw) = match pel.etype.0 / 100 {
        2 | 4 | 8 => (0.0, 0.0, 0.0),
        3 | 7 => (1.0 / 3.0, 1.0 / 3.0, 0.0),
        5 => (1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0),
        6 => (0.0, 0.0, 1.0 / 3.0),
        _ => return Err(SolverError::fatal("CheckNormalDirection", "Invalid elementcode for parent element!")),
    };
    let pn = pdef.n_nodes;
    let mut pb = vec![0.0f64; pn];
    elmer_fe::basis::nodal_basis(pdef, pu, pv, pw, &mut pb);
    let mut d = [0.0f64; 3];
    for (k, dk) in d.iter_mut().enumerate() {
        let mut s = 0.0;
        for i in 0..pn {
            s += pb[i] * ctx.mesh.coord(pel.nodes[i])[k];
        }
        *dk = s - c[k];
    }
    if d[0] * nrm[0] + d[1] * nrm[1] + d[2] * nrm[2] > 0.0 {
        nrm = [-nrm[0], -nrm[1], -nrm[2]];
    }
    Ok(nrm)
}

/// The ResultOutputSolver section with `STL Format`.
pub struct StlSolver {
    pub params: ParamMap,
    pub case_dir: PathBuf,
}

impl StlSolver {
    pub fn check(params: &ParamMap) -> Result<(), SolverError> {
        for k in ["stl separate bcs", "stl min entity", "stl max entity"] {
            if params.get(k).is_some() {
                return Err(SolverError::Unsupported(format!("STL output: '{k}'")));
            }
        }
        Ok(())
    }
}

impl Solver for StlSolver {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if ctx.comm.size() > 1 {
            return Err(SolverError::Unsupported("STL output in parallel".into()));
        }
        // ResultOutputSolver saves every mesh in the list, each to the same
        // file: an isosurface mesh's would replace this one's.
        if ctx.sim.extra_meshes.iter().any(|m| m.geometry.is_some()) {
            return Err(SolverError::Unsupported("STL output with an isosurface mesh in the mesh list".into()));
        }
        let file = self.params.string("stl filename").unwrap_or("mesh.stl").to_string();
        let nb = ctx.mesh.n_bulk();
        let three_d = nb > 0 && ctx.mesh.element(ElemId(0)).etype.0 > 500;
        let bodies = three_d && self.params.logical("stl separate bodies") == Some(true);
        let n_bodies = ctx.sim.model.bodies.len();
        let (range, groups): (std::ops::Range<usize>, Vec<usize>) = if bodies {
            (nb..nb + ctx.mesh.n_boundary(), (1..=n_bodies).collect())
        } else {
            (0..nb, vec![1])
        };
        let body_of = |e: ElemId| ctx.sim.model.body_of_tag(ctx.mesh.element(e).tag);
        let mut out = String::new();
        // `This Values`: solids, facets, sum of the normals, sums of the
        // first vertex's coordinates.
        let mut this = [0.0f64; 6];
        for &body in &groups {
            let name = if bodies {
                match ctx.sim.model.bodies[body - 1].string("name") {
                    Some(s) => s.to_lowercase(),
                    None => format!("body{body}"),
                }
            } else {
                "body".to_string()
            };
            let mut facets: Vec<Facet> = Vec::new();
            for i in range.clone() {
                let e = ElemId(i as u32);
                let el = ctx.mesh.element(e);
                let n = (el.etype.0 / 100) as usize;
                let kmax = match n {
                    3 => 1,
                    4 => 2,
                    _ => continue,
                };
                let xyz: Vec<[f64; 3]> = el.nodes[..n].iter().map(|&k| ctx.mesh.coord(k)).collect();
                let (nrm, vote) = if bodies {
                    let [l, r] = el.parents;
                    let parent = match (l, r) {
                        (Some(l), _) if body_of(l) == Some(body) => l,
                        (_, Some(r)) if body_of(r) == Some(body) => r,
                        _ => continue,
                    };
                    let np = normal(ctx, e, Some(parent))?;
                    let nrm = normal(ctx, e, None)?;
                    (nrm, nrm[0] * np[0] + nrm[1] * np[1] + nrm[2] * np[2])
                } else {
                    // `MeshCenter` is zero by then (SaveUtils.F90).
                    let mut c = [0.0f64; 3];
                    for (k, ck) in c.iter_mut().enumerate() {
                        let mut s = 0.0;
                        for p in &xyz {
                            s += p[k];
                        }
                        *ck = s / n as f64;
                    }
                    let nrm = normal(ctx, e, None)?;
                    (nrm, nrm[0] * c[0] + nrm[1] * c[1] + nrm[2] * c[2])
                };
                for k in 0..kmax {
                    let ix = if k == 0 { [0, 1, 2] } else { [0, 2, 3] };
                    let mut fa: Facet = [0.0; 13];
                    fa[..3].copy_from_slice(&nrm);
                    for (j, &v) in ix.iter().enumerate() {
                        fa[3 * j + 3..3 * j + 6].copy_from_slice(&xyz[v]);
                    }
                    fa[12] = vote;
                    facets.push(fa);
                }
            }
            if facets.is_empty() {
                continue;
            }
            orient_facets(&mut facets, false);
            this[0] += 1.0;
            for fa in &facets {
                this[1] += 1.0;
                let mut s = 0.0;
                for &x in &fa[..3] {
                    s += x;
                }
                this[2] += s;
                this[3] += fa[3];
                this[4] += fa[4];
                this[5] += fa[5];
            }
            write_solid(&mut out, &name, &facets);
        }
        std::fs::write(self.case_dir.join(&file), out).map_err(|e| SolverError::fatal("SaveSTLSurface", format!("{file}: {e}")))?;
        // ResultOutputSolver.F90:351: `Solver % Variable % Norm =
        // AscBinCompareNorm(RefResults, This Values)`.
        if let Some(v) = self.params.get("reference values") {
            let reference = crate::output::reference_values(v)
                .ok_or_else(|| SolverError::Unsupported("STL output: Reference Values with fewer than 6 values".into()))?;
            let nrm = crate::output::asc_bin_compare_norm(&reference, &this);
            let id = ctx.solver_id();
            if let Some(slot) = ctx.sim.slots.iter_mut().find(|s| s.id == id) {
                match slot.variable {
                    Some(v) => ctx.sim.vars.by_id_mut(v).conv.norm = nrm,
                    None => slot.null_norm = nrm,
                }
            }
        }
        Ok(())
    }
}

#[allow(dead_code)]
fn _mesh(_: &dyn MeshView) {}

#[cfg(test)]
mod tests {
    use elmer_solver::fortran_fmt::es;

    #[test]
    fn es_matches_gfortran() {
        assert_eq!(es(0.0, 15, 6), "   0.000000E+00");
        assert_eq!(es(-0.0, 15, 6), "  -0.000000E+00");
        assert_eq!(es(-1.0, 15, 6), "  -1.000000E+00");
        assert_eq!(es(0.25, 15, 6), "   2.500000E-01");
    }
}
