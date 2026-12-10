//! `OpenFoam2ElmerFit` (fem/src/modules/OpenFoam2ElmerIO.F90): a scalar
//! OpenFOAM field, given at the cell centres of one or more mesh blocks,
//! fitted to a continuous nodal Elmer field.
//!
//! Each cell value is shared to the nodes of the Elmer element containing
//! the centre with the basis functions as weights (`DataAssembly`), and the
//! fit is regularised by a diffusion term (`DiffusionAssembly`):
//!
//! ```text
//!   (c W + K) fit = c sum_t phi(x_t) f_t,   W = diag(sum_t phi(x_t))
//! ```
//!
//! with `c` the `Fit Coefficient` and `K` the stiffness of the `Diffusion
//! Coefficient`, or else of the material's `Diffusivity Name` (default
//! `Heat Conductivity`).
//!
//! The centres come from `<OpenFOAM Directory>/0/C`, or from every
//! `<OpenFOAM Directory>/0/*/C` (`OpenFOAMBlocks`), and the field from the
//! same path with `0` replaced by the `OpenFOAM Timestep` and `C` by the
//! `OpenFOAM Field`. A block whose field file is missing or not a
//! nonuniform list is skipped, as in the Fortran.
//!
//! Refused: `OpenFOAM Mesh i` lists given in the section (the Fortran's
//! block count is then the uninitialised `SAVE`d `NoDir`), parallel runs,
//! centre or field lists written inline with `internalField`, centres that
//! are not a nonuniform list, and a 2-D Cartesian Elmer mesh with centres
//! off its plane (no `Passive OpenFOAM Coordinate` flattening them), whose
//! octree search the locator here does not reproduce.

use std::path::{Path, PathBuf};

use elmer_core::{BasisEval, ElemId, ElementBasis, LocalSystem, MeshView, ParamMap, Params, Quadrature, NO_DOF};
use elmer_fe::{CoordinateSystem, ElmerQuadrature, LagrangeBasis};
use elmer_interp::geom::{point_in_element, PointTol};
use elmer_interp::octree::QuadrantTree;
use elmer_interp::shape::Shape;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

pub(crate) const PROCEDURE: (&str, &str) = ("OpenFoam2ElmerIO", "OpenFoam2ElmerFit");
const CALLER: &str = "OpenFoam2ElmerFit";

pub(crate) fn is_section(p: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(p)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| {
        Ok(Box::new(OpenFoam2ElmerFit { case_dir: PathBuf::new(), blocks: None }))
    });
}

pub(crate) struct OpenFoam2ElmerFit {
    pub case_dir: PathBuf,
    /// `OpenFOAM Mesh i` found by `OpenFOAMBlocks` on the first visit (the
    /// Fortran adds them to the section and reuses them later).
    pub blocks: Option<Vec<String>>,
}

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m)
}

fn unsupported(m: &str) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {m}"))
}

/// `OpenFOAMBlocks`: `<base>/0/` when it holds the centres `C`, otherwise
/// each `<base>/0/<dir>/` that does, in name order (`ls -d <base>/0/*/`).
/// The names are as the Fortran builds them, relative to the case.
fn openfoam_blocks(case_dir: &Path, base: &str) -> Result<Vec<String>, SolverError> {
    if !case_dir.join(base).exists() {
        return Err(fatal(format!("OpenFOAM directory does not exist: {base}")));
    }
    let dir_name = format!("{base}/0/");
    let zero = case_dir.join(&dir_name);
    if !zero.exists() {
        return Err(fatal(format!("OpenFOAM mesh does not exist: {dir_name}")));
    }
    if zero.join("C").is_file() {
        return Ok(vec![dir_name]);
    }
    let mut names: Vec<String> = std::fs::read_dir(&zero)
        .map_err(|e| fatal(format!("Could not list {dir_name}: {e}")))?
        .filter_map(|d| d.ok())
        .filter(|d| d.path().is_dir())
        .filter_map(|d| d.file_name().into_string().ok())
        .filter(|n| !n.starts_with('.'))
        .collect();
    names.sort();
    let blocks: Vec<String> =
        names.into_iter().map(|n| format!("{dir_name}{n}/")).filter(|d| case_dir.join(d).join("C").is_file()).collect();
    if blocks.is_empty() {
        return Err(fatal("No OpenFOAM mesh blocks found!"));
    }
    Ok(blocks)
}

/// `LocateParticleInMeshOctree` (ParticleUtils.F90:3785) over the bulk
/// elements of a mesh: the previous hit first, then the elements of the
/// quadrant tree's leaf in order, each with `PointInElement`'s default
/// tolerances. The tree spans the node bounding box grown by `1e-3` of its
/// largest side.
struct OctreeLocator<'a> {
    mesh: &'a dyn MeshView,
    tree: QuadrantTree,
    coord_dim: usize,
}

impl<'a> OctreeLocator<'a> {
    fn new(mesh: &'a dyn MeshView, coord_dim: usize) -> Result<Self, SolverError> {
        for e in 0..mesh.n_bulk() {
            let code = mesh.element(ElemId(e as u32)).etype.0;
            if Shape::get(code).is_none() {
                return Err(unsupported(&format!("locating points in element type {code}")));
            }
        }
        let mut bb = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
        for i in 0..mesh.n_nodes() {
            let c = mesh.coord(i as u32);
            for d in 0..3 {
                bb[d] = bb[d].min(c[d]);
                bb[d + 3] = bb[d + 3].max(c[d]);
            }
        }
        let eps2 = 1.0e-3 * (0..3).map(|d| bb[d + 3] - bb[d]).fold(f64::NEG_INFINITY, f64::max);
        for d in 0..3 {
            bb[d] -= eps2;
            bb[d + 3] += eps2;
        }
        // `BuildQuadrantTree` and `FindLeafElements` with `Mesh % MeshDim`.
        let tree = QuadrantTree::build(mesh, bb, mesh.dim());
        Ok(OctreeLocator { mesh, tree, coord_dim })
    }

    fn probe(&self, e: u32, p: [f64; 3]) -> Option<[f64; 3]> {
        let el = self.mesh.element(ElemId(e));
        let shape = Shape::get(el.etype.0)?;
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| self.mesh.coord(n)).collect();
        let r = point_in_element(shape, &xyz, p, PointTol::default(), false, self.coord_dim);
        r.inside.then_some(r.uvw)
    }

    /// The element holding `p` and the local coordinates there, with `hit`
    /// (`ElementIndex`) updated: `None` when no element holds it.
    fn locate(&self, hit: &mut Option<u32>, p: [f64; 3]) -> Option<(u32, [f64; 3])> {
        if let Some(e) = *hit {
            if let Some(uvw) = self.probe(e, p) {
                return Some((e, uvw));
            }
        }
        *hit = None;
        for &e in self.tree.leaf_elements(p)? {
            if let Some(uvw) = self.probe(e, p) {
                *hit = Some(e);
                return Some((e, uvw));
            }
        }
        None
    }
}

/// `ReadFOAMField`'s file name: the first `/0/` of the centres' path
/// becomes `/<nstep>/` and the trailing `C` the field name.
fn field_path(centres: &str, nstep: i32, field: &str) -> String {
    let j = centres.find("/0/").map_or(0, |j| j + 1);
    let head = &centres[..j];
    let tail = centres.get(j + 1..centres.len().saturating_sub(1)).unwrap_or("");
    format!("{head}{nstep}{tail}{field}")
}

/// The line among the first 100 holding `internalField`.
fn header_line(lines: &[&str]) -> Option<usize> {
    lines.iter().take(100).position(|l| l.contains("internalField"))
}

/// What `ReadFOAMField` makes of a field file: `None` where the Fortran
/// warns and skips the block, else the first `n` values.
fn read_field(text: &str, n: usize) -> Result<Option<Vec<f64>>, SolverError> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(h) = header_line(&lines) else { return Ok(None) };
    let head = lines[h];
    if head.contains("<vector>") {
        return Err(fatal("Currently implemented only for scalar fields!"));
    }
    if !head.contains("nonuniform") {
        return Ok(None);
    }
    if head.contains('(') {
        return Err(unsupported("field values inline with internalField"));
    }
    lines
        .get(h + 1)
        .and_then(|l| l.split_whitespace().next())
        .and_then(|t| t.parse::<i64>().ok())
        .ok_or_else(|| fatal("Could not read number of nodes!"))?;
    // The `(` line, then one value per line.
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let l = lines.get(h + 3 + i).ok_or_else(|| fatal(format!("Could not read coordinate line: {}", i + 1)))?;
        let v = l
            .split(|c: char| c.is_whitespace() || c == ',')
            .find(|t| !t.is_empty())
            .and_then(|t| t.replace(['d', 'D'], "e").parse::<f64>().ok())
            .ok_or_else(|| fatal(format!("Could not read field values: {}", i + 1)))?;
        out.push(v);
    }
    Ok(Some(out))
}

/// `ListGetRealArray` of the diffusivity at the nodes as the Fortran's
/// `DataDiffusivity(3,3,n)`: one row is isotropic (its first entry), one
/// column a diagonal, else the full tensor.
fn diffusivity_tensor(rows: usize, cols: usize, vals: &[f64], n: usize) -> Vec<[[f64; 3]; 3]> {
    let per = rows * cols;
    (0..n)
        .map(|k| {
            let h = &vals[k * per..(k + 1) * per];
            let mut d = [[0.0; 3]; 3];
            if rows == 1 {
                for (i, row) in d.iter_mut().enumerate() {
                    row[i] = h[0];
                }
            } else if cols == 1 {
                for i in 0..rows.min(3) {
                    d[i][i] = h[i];
                }
            } else {
                for i in 0..rows.min(3) {
                    for j in 0..cols.min(3) {
                        d[i][j] = h[i * cols + j];
                    }
                }
            }
            d
        })
        .collect()
}

impl Solver for OpenFoam2ElmerFit {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        ctx.info(CALLER, "-----------------------------------------", 4);
        ctx.info(CALLER, "Projecting OpenFOAM data to Elmer mesh", 4);
        let p = ctx.params().clone();
        if ctx.comm.size() > 1 {
            return Err(unsupported("parallel run"));
        }
        let var_name =
            ctx.variable_name().ok_or_else(|| fatal("Variable must exist for the solver!"))?.to_string();
        let perm: Vec<u32> = {
            let v = ctx.variable(&var_name).ok_or_else(|| fatal("Variable must exist for the solver!"))?;
            v.perm.map_or_else(|| (0..ctx.mesh.n_nodes() as u32).collect(), <[u32]>::to_vec)
        };

        let passive = p.integer("passive openfoam coordinate").unwrap_or(0);
        let mesh_dim = ctx.mesh.dim();
        let csys = ctx.simulation_params().string("coordinate system");
        let coords = CoordinateSystem::from_keyword(csys, mesh_dim)
            .ok_or_else(|| fatal(format!("unknown coordinate system: {}", csys.unwrap_or(""))))?;
        let cyl_symm = coords.is_axisymmetric();
        if mesh_dim < 3 && passive == 0 && !cyl_symm {
            ctx.warn("OpenFOAM2Elmer", "Dimension of Elmer mesh is reduced, and OpenFOAM not?!");
        }

        let base = p
            .string("openfoam directory")
            .ok_or_else(|| fatal("> OpenFOAM Directory < must exist for the solver!"))?
            .to_string();
        if self.blocks.is_none() {
            if p.get("openfoam mesh 1").is_some() {
                return Err(unsupported("OpenFOAM Mesh lists given in the section"));
            }
            self.blocks = Some(openfoam_blocks(&self.case_dir, &base)?);
        }
        let blocks = self.blocks.clone().unwrap_or_default();
        ctx.info("OpenFOAM2ElmerFit", &format!("Number of active OpenFOAM blocks: {}", blocks.len()), 5);
        let field = p.string("openfoam field").ok_or_else(|| fatal("Give OpenFOAM field name!"))?.to_string();
        let nstep = p.integer("openfoam timestep");

        ctx.default_initialize()?;
        let n_dofs = ctx.system_mut().ok_or_else(|| fatal("no linear system"))?.rhs.len();
        let mut rhs = vec![0.0; n_dofs];
        let mut weight = vec![0.0; n_dofs];

        let basis = LagrangeBasis::new(mesh_dim);
        let mut ev = BasisEval::default();
        let locator = OctreeLocator::new(ctx.mesh, coords.dim)?;
        for (i, dir) in blocks.iter().enumerate() {
            if blocks.len() > 1 {
                ctx.info("OpenFOAM2ElmerFit", &format!("Treating OpenFOAM block: {}", i + 1), 5);
            }
            // CreateFOAMMesh.
            let c_name = format!("{dir}C");
            ctx.info(CALLER, &format!("Reading OpenFOAM cell center from file: {c_name}"), 5);
            let text = std::fs::read_to_string(self.case_dir.join(&c_name))
                .map_err(|e| fatal(format!("Could not open file for reading: {c_name}: {e}")))?;
            let lines: Vec<&str> = text.lines().collect();
            if header_line(&lines).is_some_and(|h| !lines[h].contains("nonuniform")) {
                return Err(unsupported("cell centres that are not a nonuniform list"));
            }
            let mut centres = crate::openfoam::read_centres(&text, p.integer("number of cells"))?;
            ctx.info(CALLER, &format!("Number of OpenFOAM nodes: {}", centres.len()), 5);
            if (1..=3).contains(&passive) {
                for c in &mut centres {
                    c[passive as usize - 1] = 0.0;
                }
            }
            if mesh_dim < 3 && !cyl_symm && centres.iter().any(|c| c[2] != 0.0) {
                return Err(unsupported("OpenFOAM centres off the plane of a 2-D mesh"));
            }

            // ReadFOAMField.
            if let Some(k) = nstep {
                ctx.info(CALLER, &format!("Replacing 0 with timestep {k}"), 5);
            }
            let t_name = field_path(&c_name, nstep.unwrap_or(0), &field);
            let values = match std::fs::read_to_string(self.case_dir.join(&t_name)) {
                Err(_) => {
                    ctx.warn(CALLER, &format!("Could not open file for reading: {t_name}"));
                    None
                }
                Ok(t) => {
                    let v = read_field(&t, centres.len())?;
                    if v.is_none() {
                        ctx.warn(CALLER, &format!("No nonuniform internalField in: {t_name}"));
                    }
                    v
                }
            };
            let Some(values) = values else { continue };

            // DataAssembly.
            // `ElementIndex = 0` for each block; each search starts from the last hit.
            let mut hit = None;
            for (x, &val) in centres.iter().zip(&values) {
                let g = if cyl_symm { [(x[0] * x[0] + x[1] * x[1]).sqrt(), x[2], 0.0] } else { *x };
                let Some((at, uvw)) = locator.locate(&mut hit, g) else {
                    ctx.warn("LocateParticleInMeshOctree", "Could not locate particle in the mesh!");
                    continue;
                };
                let el = ctx.mesh.element(ElemId(at));
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                basis.eval(el.etype, &xyz, uvw, &mut ev).map_err(fatal)?;
                for (k, &node) in el.nodes.iter().enumerate() {
                    let j = perm[node as usize];
                    if j == NO_DOF {
                        continue;
                    }
                    rhs[j as usize] += ev.basis[k] * val;
                    weight[j as usize] += ev.basis[k];
                }
            }
        }

        let coeff = ctx.creal(&p, "fit coefficient")?.unwrap_or(1.0);
        {
            let sys = ctx.system_mut().ok_or_else(|| fatal("no linear system"))?;
            for (r, v) in sys.rhs.iter_mut().zip(&rhs) {
                *r = coeff * (*r + v);
            }
            // `Amat % Values( Amat % Diag ) = Coeff * WeightVector`.
            let m = &mut sys.matrix;
            for (j, w) in weight.iter().enumerate() {
                let k = (m.row_ptr[j]..m.row_ptr[j + 1])
                    .find(|&k| m.col_idx[k] as usize == j)
                    .ok_or_else(|| fatal(format!("row {j} has no diagonal")))?;
                m.values[k] = coeff * w;
            }
        }

        // DiffusionAssembly.
        let global = ctx.creal(&p, "diffusion coefficient")?;
        let diff_name = p.string("diffusivity name").unwrap_or("Heat Conductivity").to_string();
        let dim = coords.dim;
        let quad = ElmerQuadrature;
        for e in ctx.active_elements().collect::<Vec<_>>() {
            let el = ctx.mesh.element(e);
            let nodes = el.nodes.to_vec();
            let etype = el.etype;
            let n = nodes.len();
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let local_d = match global {
                Some(_) => None,
                None => match ctx.body_params(e).and_then(|b| b.material) {
                    Some(m) => ctx
                        .real_array_at_nodes(m, &diff_name, e)?
                        .map(|(rows, cols, vals)| diffusivity_tensor(rows, cols, &vals, n)),
                    None => None,
                },
            };
            let mut local = LocalSystem::zeros(n);
            if global.is_some() || local_d.is_some() {
                for qp in quad.gauss_points(etype, None) {
                    basis.eval(etype, &xyz, qp.uvw, &mut ev).map_err(fatal)?;
                    let s = qp.weight * ev.det_j;
                    let mut dm = [[0.0; 3]; 3];
                    if let Some(d) = &local_d {
                        for a in 0..dim {
                            for b in 0..dim {
                                dm[a][b] = (0..n).map(|k| d[k][a][b] * ev.basis[k]).sum();
                            }
                        }
                    }
                    for i in 0..n {
                        let gi = ev.dbasis_dx[i];
                        for j in 0..n {
                            let gj = ev.dbasis_dx[j];
                            let k = if let Some(c) = global {
                                c * (0..dim).map(|a| gi[a] * gj[a]).sum::<f64>()
                            } else {
                                (0..dim).map(|a| (0..dim).map(|b| dm[a][b] * gj[b]).sum::<f64>() * gi[a]).sum::<f64>()
                            };
                            local.stiff[i * n + j] += s * k;
                        }
                    }
                }
            }
            ctx.default_update(&local, e)?;
        }

        ctx.default_finish_bulk_assembly()?;
        ctx.default_finish_boundary_assembly()?;
        ctx.default_dirichlet()?;
        ctx.default_solve()?;
        ctx.info(CALLER, "All done", 4);
        ctx.info(CALLER, "-----------------------------------------", 4);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_path_replaces_the_time_directory() {
        assert_eq!(field_path("ofdir/0/A1/C", 15000, "T"), "ofdir/15000/A1/T");
        assert_eq!(field_path("ofdir/0/C", 0, "T"), "ofdir/0/T");
    }

    #[test]
    fn field_file_values_and_skips() {
        let t = "FoamFile\n{\n}\ninternalField   nonuniform List<scalar> \n3\n(\n1.5\n2\n3e1\n)\n;\n";
        assert_eq!(read_field(t, 2).unwrap(), Some(vec![1.5, 2.0]));
        assert_eq!(read_field("internalField   uniform 300;\n", 2).unwrap(), None);
        assert_eq!(read_field("dimensions [0 0 0 1 0 0 0];\n", 2).unwrap(), None);
        assert!(read_field("internalField   nonuniform List<vector> \n1\n(\n(1 2 3)\n)\n", 1).is_err());
    }

    #[test]
    fn diffusivity_shapes() {
        let d = diffusivity_tensor(1, 1, &[2.0, 3.0], 2);
        assert_eq!((d[0][0][0], d[0][2][2], d[1][1][1], d[1][0][1]), (2.0, 2.0, 3.0, 0.0));
        let d = diffusivity_tensor(2, 1, &[1.0, 4.0], 1);
        assert_eq!((d[0][0][0], d[0][1][1], d[0][2][2]), (1.0, 4.0, 0.0));
        let d = diffusivity_tensor(2, 2, &[1.0, 5.0, 6.0, 4.0], 1);
        assert_eq!((d[0][0][1], d[0][1][0]), (5.0, 6.0));
    }
}
