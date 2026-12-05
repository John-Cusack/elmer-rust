//! `GetNodalElementSize(Model, expo, noweight, h)` (ModelDescription.F90:
//! 6224-6429) and the `Mesh Keep Grading` levels loop of `LoadModel`
//! (ModelDescription.F90:3063-3079) that uses it.
//!
//! The nodal size is the L2 projection of `detJ ** (1/expo)` onto the
//! nodal basis: a mass matrix weighted by `detJ` (`noweight` false; the
//! loop never asks for `noweight`), every bulk element, the identity
//! numbering of the nodes, solved by `IterSolver` directly (no scaling)
//! with CG + ILU0 to 1e-9 from zero and IterSolver's own matrix product.

use elmer_core::{BasisEval, Communicator, CsrMatrix, ElemId, ElementBasis, Logger, MeshView, ParamMap, Params, Quadrature, Value};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_mesh_levels::{split_mesh_equal_h, Mesh as LevelsMesh, MeshLevelsError};
use elmer_solver::backend::LinearSolverChoice;
use elmer_solver::fortran_fmt::es;
use elmer_solver::SolverError;

const CALLER: &str = "GetNodalElementSize";

/// `GetNodalElementSize(Model, expo, .FALSE., h)` on `mesh`, whose
/// coordinate system has dimension `cdim`.
pub(crate) fn nodal_element_size(
    mesh: &dyn MeshView,
    cdim: usize,
    expo: f64,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<Vec<f64>, SolverError> {
    log.info(CALLER, "Computing nodal element size indicator", 4);
    let nn = mesh.n_nodes();
    let (nb, nbnd) = (mesh.n_bulk(), mesh.n_boundary());
    // CreateMatrix(.., NodalDofsOnly): the node pairs of every element.
    let mut rows: Vec<std::collections::BTreeSet<u32>> = vec![Default::default(); nn];
    for t in 0..nb + nbnd {
        let nodes = mesh.element(ElemId(t as u32)).nodes;
        for &r in nodes {
            rows[r as usize].extend(nodes.iter().copied());
        }
    }
    let mut row_ptr = vec![0usize];
    let mut col_idx = Vec::new();
    for r in &rows {
        col_idx.extend(r.iter().copied());
        row_ptr.push(col_idx.len());
    }
    let mut a = CsrMatrix { nrows: nn, ncols: nn, values: vec![0.0; col_idx.len()], row_ptr, col_idx, diag: None };
    let at = |a: &CsrMatrix<f64>, r: usize, c: u32| -> usize {
        let s = &a.col_idx[a.row_ptr[r]..a.row_ptr[r + 1]];
        a.row_ptr[r] + s.binary_search(&c).expect("in the pattern")
    };
    let mut rhs = vec![0.0; nn];
    let basis = LagrangeBasis::new(cdim);
    let quad = ElmerQuadrature;
    let mut be = BasisEval::default();
    let power = 1.0 / expo;
    let (mut elem_min, mut elem_max) = (f64::MAX, -f64::MAX);
    for t in 0..nb {
        let el = mesh.element(ElemId(t as u32));
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
        let mut stiff = vec![0.0; n * n];
        let mut force = vec![0.0; n];
        // LocalMatrix (ModelDescription.F90:6368-6427).
        for qp in quad.gauss_points(el.etype, None) {
            basis.eval(el.etype, &xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let load = be.det_j.powf(power);
            let weight = qp.weight * be.det_j;
            elem_min = elem_min.min(load);
            elem_max = elem_max.max(load);
            for i in 0..n {
                for j in 0..n {
                    stiff[i * n + j] += weight * be.basis[i] * be.basis[j];
                }
                force[i] += weight * be.basis[i] * load;
            }
        }
        for i in 0..n {
            for j in 0..n {
                let ix = at(&a, el.nodes[i] as usize, el.nodes[j]);
                a.values[ix] += stiff[i * n + j];
            }
            rhs[el.nodes[i] as usize] += force[i];
        }
    }
    a.diag = Some((0..nn).map(|r| at(&a, r, r as u32)).collect());
    let mut p = ParamMap::new();
    p.insert("Linear System Solver", Value::Str("Iterative".into()));
    p.insert("Linear System Iterative Method", Value::Str("CG".into()));
    p.insert("Linear System Symmetric", Value::Logical(true));
    p.insert("Linear System Max Iterations", Value::Integer(vec![5000]));
    p.insert("Linear System Preconditioning", Value::Str("ILU0".into()));
    p.insert("Linear System Residual Output", Value::Integer(vec![1]));
    p.insert("Linear System Convergence Tolerance", Value::real(1.0e-9));
    let mut h = vec![0.0; nn];
    let registry = elmer_solver::linsys::elmer_registry();
    match registry.select_for(&p, &a, log)? {
        LinearSolverChoice::Iterative { mut solver, precond } => {
            let m: Box<dyn elmer_core::Preconditioner<f64> + Send> = match precond {
                Some(f) => f(&p, &a)?,
                None => Box::new(elmer_core::IdentityPrecond),
            };
            // IterSolver's product is CRS_MatrixVectorProd: the matrix of
            // `CreateMatrix(.., 1, ..)` has `A % ndeg = 1`, so
            // CRS_MatrixVectorMultiply's default branch, each row unrolled by
            // four (CRSMatrix.F90:1648), not a plain row sum.
            solver.solve(&ElmerProduct(&a), &*m, &rhs, &mut h, comm).map_err(SolverError::from)?;
        }
        LinearSolverChoice::Direct(_) => return Err(SolverError::fatal(CALLER, "CG selected a direct solver")),
    }
    let hmin = h.iter().copied().fold(f64::MAX, f64::min);
    let hmax = h.iter().copied().fold(-f64::MAX, f64::max);
    let f = |x: f64| es(x, 12, 4);
    log.info(CALLER, &format!("Minimum Element Size: {}{}", f(elem_min), f(hmin)), 4);
    log.info(CALLER, &format!("Maximum Element Size: {}{}", f(elem_max), f(hmax)), 4);
    log.info(CALLER, &format!("Element Size Ratio: {}{}", f(elem_max / elem_min), f(hmax / hmin)), 4);
    Ok(h)
}

/// The system matrix with IterSolver's product, `CRS_MatrixVectorMultiply`
/// for `A % ndeg = 1`.
struct ElmerProduct<'a>(&'a CsrMatrix<f64>);

impl elmer_core::LinearOperator<f64> for ElmerProduct<'_> {
    fn nrows(&self) -> usize {
        self.0.nrows
    }

    fn ncols(&self) -> usize {
        self.0.ncols
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        elmer_solver::crs_matrix_vector_multiply(self.0, 1, x, y);
    }
}

/// `LoadModel`'s `Mesh Levels` loop with `Mesh Keep Grading`
/// (ModelDescription.F90:3063-3079): before each split the nodal element
/// size of the current mesh (`Mesh Grading Power`, default 0), then
/// `SplitMeshEqual(OldMesh, h)`.
pub(crate) fn graded_mesh_levels(
    mesh: &dyn MeshView,
    simulation: &ParamMap,
    cdim: usize,
    log: &dyn Logger,
    comm: &dyn Communicator,
) -> Result<LevelsMesh, SolverError> {
    let err = |e: MeshLevelsError| match e {
        MeshLevelsError::Unsupported(m) => SolverError::Unsupported(m),
        MeshLevelsError::Invalid(m) => SolverError::fatal("SplitMeshEqual", m),
    };
    elmer_mesh_levels::split::check_prepare_mesh(simulation).map_err(err)?;
    let levels = simulation.integer("mesh levels").unwrap_or(1);
    let power = simulation.real("mesh grading power").unwrap_or(0.0);
    let mut cur = LevelsMesh::from_view(mesh);
    for level in 2..=levels {
        log.info("LoadModel", &format!("Performing splitting at level: {level}"), 4);
        let h = nodal_element_size(&cur, cdim, power, log, comm)?;
        cur = split_mesh_equal_h(&cur, Some(&h)).map_err(err)?;
    }
    Ok(cur)
}
