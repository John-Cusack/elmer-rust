// SPDX-License-Identifier: LGPL-2.1-or-later
//! The nodal auxiliary-space solvers of the edge-element preconditioner
//! (`fem/src/modules/AmsPrecSolver.F90`): `AmsVectorSolver` and
//! `AmsScalarSolver`, which `WhitneyAVSolver` runs as its `Prec Solvers`
//! (elmer-solver's `slaveprec`), and the assembly of their matrices on the
//! side of WhitneyAVSolver's bulk loop ([`Aux`], WhitneyAVSolver.F90:736-779,
//! 826-827, 985-997, 2502-2556).
//!
//! Each takes the edge residual `ams res` to the nodes with the transposed
//! interpolation matrix, solves its nodal system and takes the solution
//! back to the edges in `ams update`. The vector solver does it for one
//! component at a time with one matrix, the scalar one in the gradient
//! space.
//!
//! Ported for a real system, the lowest-order edge basis of the first kind
//! without face DOFs, in serial. Refused: `Monolithic Solver`, complex
//! systems, `Extruded Solution`, `Zero Mortar Fix`, conforming periodic
//! pairs, nodal DOFs in the edge variable, body-force Dirichlet values of
//! the vector components, `AmsVSolver`.

use elmer_core::{CsrMatrix, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const LIBRARY: &str = "AmsPrecSolver";
const VECTOR: &str = "AmsVectorSolver";
const SCALAR: &str = "AmsScalarSolver";

pub fn register(registry: &mut SolverRegistry) {
    registry.register(LIBRARY, VECTOR, |_| Ok(Box::new(AmsSolver { vector: true, proj: None })));
    registry.register(LIBRARY, SCALAR, |_| Ok(Box::new(AmsSolver { vector: false, proj: None })));
}

fn unsupported(caller: &str, what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{caller}: {what}"))
}

/// Whether the section runs `AmsVectorSolver` (`Some(true)`) or
/// `AmsScalarSolver` (`Some(false)`).
fn kind(p: &ParamMap) -> Option<bool> {
    let (lib, entry) = elmer_solver::solver::procedure_of(p)?;
    if !lib.eq_ignore_ascii_case(LIBRARY) {
        None
    } else if entry.eq_ignore_ascii_case(VECTOR) {
        Some(true)
    } else if entry.eq_ignore_ascii_case(SCALAR) {
        Some(false)
    } else {
        None
    }
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(&key.to_ascii_lowercase()).is_none() {
        p.insert(key, v);
    }
}

/// `ListAddString(Params, NextFreeKeyword('Exported Variable', Params), v)`.
fn export(p: &mut ParamMap, v: &str) {
    let k = (1..).find(|k| p.get(&format!("exported variable {k}")).is_none()).unwrap_or(1);
    p.insert(&format!("Exported Variable {k}"), Value::Str(v.into()));
}

/// `AmsVectorSolver_Init` (AmsPrecSolver.F90:43-105) and
/// `AmsScalarSolver_Init` of a real system. The variants the solvers refuse
/// keep what the section gives.
pub fn init_section(p: &mut ParamMap) {
    let Some(vector) = kind(p) else { return };
    p.insert(if vector { "AMS Vector Solver" } else { "AMS Scalar Solver" }, Value::Logical(true));
    add_new(p, "Apply Mortar BCs", Value::Logical(true));
    add_new(p, "Exec Solver", Value::Str("never".into()));
    add_new(p, "Skip Compute Nonlinear Change", Value::Logical(true));
    add_new(p, "Nonlinear System Max Iterations", Value::Integer(vec![1]));
    if vector {
        // Component by component: the primary variable is a temporary one.
        add_new(p, "Variable Output", Value::Logical(false));
        add_new(p, "Variable", Value::Str("amstmp".into()));
        export(p, "AmsVec[amsx:1 amsy:1 amsz:1]");
        export(p, "-dofs 3 nodal amsa rhs");
    } else {
        add_new(p, "Variable", Value::Str("amss".into()));
    }
}

/// `WhitneyAVSolver_Init` (WhitneyAVSolver.F90:307-316): the residual and
/// the update of the auxiliary space preconditioner.
pub fn whitney_init(p: &mut ParamMap) {
    if p.string("linear system preconditioning").is_none_or(|s| elmer_core::normalize_key(s) != "auxiliary space solver") {
        return;
    }
    for (key, name) in [("Preconditioning Residual", "ams res"), ("Preconditioning Update", "ams update")] {
        export(p, name);
        p.insert(key, Value::Str(name.into()));
    }
}

/// The slaves whose matrices WhitneyAVSolver assembles: `AmsMat` and
/// `AmsScalMat`, by slot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Aux {
    vector: Option<usize>,
    scalar: Option<usize>,
}

/// `AmsSTIFF` and `AmsSTIFF2` of one element, `n x n` row-major.
pub(crate) struct AuxLocal {
    n: usize,
    stiff: Vec<f64>,
    stiff2: Vec<f64>,
}

impl AuxLocal {
    pub(crate) fn new(n: usize) -> Self {
        AuxLocal { n, stiff: vec![0.0; n * n], stiff2: vec![0.0; n * n] }
    }

    /// One integration point (WhitneyAVSolver.F90:2502-2556), `weight =
    /// detJ * IP % s(t)`: the Laplacian of `mu` summed into `AmsSTIFF`,
    /// while `AmsSTIFF2` is assigned, so the last point's stays.
    pub(crate) fn add_point(&mut self, dbasis: &[[f64; 3]], mu: f64, weight: f64) {
        for p in 0..self.n {
            for q in 0..self.n {
                let (a, b) = (dbasis[p], dbasis[q]);
                let am = mu * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
                self.stiff[p * self.n + q] += weight * am;
                self.stiff2[p * self.n + q] = weight * am;
            }
        }
    }
}

impl Aux {
    /// `GetAuxSolverInfo` (WhitneyAVSolver.F90:736-779); `None` without
    /// `AMS Vector Solver` / `AMS Scalar Solver` slaves.
    pub(crate) fn find(ctx: &SolverCtx<'_>) -> Result<Option<Aux>, SolverError> {
        let mut aux = Aux { vector: None, scalar: None };
        let Some(Value::Integer(ids)) = ctx.params().get("prec solvers") else { return Ok(None) };
        for &id in ids {
            let Some(ix) = ctx.sim.slots.iter().position(|s| i64::try_from(s.id) == Ok(i64::from(id))) else { continue };
            let p = &ctx.sim.slots[ix].params;
            if p.logical("ams vector solver") == Some(true) {
                if p.logical("monolithic solver") == Some(true) {
                    return Err(unsupported(VECTOR, "'Monolithic Solver'"));
                }
                aux.vector = Some(ix);
            }
            if p.logical("ams scalar solver") == Some(true) {
                aux.scalar = Some(ix);
            }
        }
        Ok((aux.vector.is_some() || aux.scalar.is_some()).then_some(aux))
    }

    /// `AmsMat % Values = 0` and `AmsScalMat % Values = 0`, the matrices
    /// made at the first call.
    pub(crate) fn begin(&self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        for ix in [self.vector, self.scalar].into_iter().flatten() {
            SolverCtx::new(&mut *ctx.sim, ix, ctx.mesh, ctx.log, ctx.comm).default_initialize()?;
        }
        Ok(())
    }

    /// `DefaultUpdateEquations(AmsSTIFF, AmsFORCE, Element, AmsSolver)` and
    /// the scalar one's (WhitneyAVSolver.F90:985-997), `AmsFORCE` zero.
    pub(crate) fn update(&self, ctx: &mut SolverCtx<'_>, e: ElemId, loc: AuxLocal) -> Result<(), SolverError> {
        for (ix, stiff) in [(self.vector, loc.stiff), (self.scalar, loc.stiff2)] {
            let Some(ix) = ix else { continue };
            let ls = LocalSystem { n: loc.n, stiff, mass: None, damp: None, force: vec![0.0; loc.n] };
            SolverCtx::new(&mut *ctx.sim, ix, ctx.mesh, ctx.log, ctx.comm).default_update(&ls, e)?;
        }
        Ok(())
    }
}

/// The edge of a mesh edge row: its nodes and the slot of its DOF.
type EdgeRow = ([u32; 2], u32);

/// `NodalToNedelecPiMatrix(PiMat, Edge, Mesh, 3)` (Interpolation.F90:635) of
/// the first kind: the integrals of `N_i e_k . t` along the edge, `t` its
/// unit tangent from the node of the smaller global index on. Returns
/// `PiMat(1,3*(i-1)+k)`.
fn pi_matrix(xyz: &[[f64; 3]; 2], sgn: f64) -> Result<[f64; 6], String> {
    let t = tangent(xyz);
    let mut pi = [0.0; 6];
    let ip = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| e.to_string())?;
    for p in 0..ip.len() {
        let ev = elmer_fe_hp::edge::line_edge_element_info(xyz, ip.u[p], false)?;
        let s = ip.s[p] * ev.det;
        for k in 0..3 {
            for i in 0..2 {
                pi[3 * i + k] += s * sgn * (ev.basis[i] * t[k]);
            }
        }
    }
    Ok(pi)
}

/// `NodalGradientToNedelecPiMatrix` (Interpolation.F90:1084) of the first
/// kind: the integrals of `grad N_i . t`.
fn gradient_pi_matrix(xyz: &[[f64; 3]; 2], sgn: f64) -> Result<[f64; 2], String> {
    let t = tangent(xyz);
    let mut pi = [0.0; 2];
    let ip = elmer_fe::quadrature::gauss_points_1d(2).map_err(|e| e.to_string())?;
    for p in 0..ip.len() {
        let ev = elmer_fe_hp::edge::line_edge_element_info(xyz, ip.u[p], false)?;
        let s = ip.s[p] * ev.det;
        for (i, v) in pi.iter_mut().enumerate() {
            let d = ev.dbasis[i];
            *v += s * sgn * (d[0] * t[0] + d[1] * t[1] + d[2] * t[2]);
        }
    }
    Ok(pi)
}

fn tangent(xyz: &[[f64; 3]; 2]) -> [f64; 3] {
    let t: [f64; 3] = std::array::from_fn(|k| xyz[1][k] - xyz[0][k]);
    let l = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
    t.map(|v| v / l)
}

/// `NodalToNedelecInterpolation_GlobalMatrix` (Interpolation.F90:862,
/// `vector`: three columns per node) and `NodalGradientToNedelec...`
/// (:1293, one) over the mesh edges, columns by the nodal variable's
/// `perm`, sorted as `List_toCRSMatrix` leaves them.
fn projection(
    edges: &[EdgeRow],
    nrows: usize,
    ncols: usize,
    perm: &dyn Fn(u32) -> Option<usize>,
    coord: &dyn Fn(u32) -> [f64; 3],
    vector: bool,
) -> Result<CsrMatrix<f64>, String> {
    let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nrows];
    for &(nodes, slot) in edges {
        let xyz = nodes.map(coord);
        // Serial: the global index is the node's own.
        let sgn = if nodes[1] < nodes[0] { -1.0 } else { 1.0 };
        let row = rows.get_mut(slot as usize).ok_or("an edge DOF outside the edge variable")?;
        let k = [0, 1].map(|i| perm(nodes[i]));
        let [Some(k1), Some(k2)] = k else { return Err("a node of an edge is not in the nodal variable".into()) };
        if vector {
            let pi = pi_matrix(&xyz, sgn)?;
            for c in 0..3 {
                row.push(((3 * k1 + c) as u32, pi[c]));
                row.push(((3 * k2 + c) as u32, pi[3 + c]));
            }
        } else {
            let pi = gradient_pi_matrix(&xyz, sgn)?;
            row.push((k1 as u32, pi[0]));
            row.push((k2 as u32, pi[1]));
        }
    }
    let mut m = CsrMatrix { nrows, ncols, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    for mut r in rows {
        r.sort_by_key(|&(c, _)| c);
        for (c, v) in r {
            m.col_idx.push(c);
            m.values.push(v);
        }
        m.row_ptr.push(m.col_idx.len());
    }
    Ok(m)
}

/// `ParallelProjTransposeMultiply` (AmsPrecSolver.F90:127) of a serial run.
fn transpose_multiply(a: &CsrMatrix<f64>, u: &[f64], v: &mut [f64]) {
    v.fill(0.0);
    for (i, ui) in u.iter().enumerate().take(a.nrows) {
        for j in a.row_ptr[i]..a.row_ptr[i + 1] {
            v[a.col_idx[j] as usize] += ui * a.values[j];
        }
    }
}

struct AmsSolver {
    vector: bool,
    /// `Proj`, SAVEd.
    proj: Option<CsrMatrix<f64>>,
}

impl AmsSolver {
    fn caller(&self) -> &'static str {
        if self.vector {
            VECTOR
        } else {
            SCALAR
        }
    }

    fn check(&self, ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
        let caller = self.caller();
        if ctx.comm.size() > 1 {
            return Err(unsupported(caller, "a parallel run"));
        }
        for k in ["monolithic solver", "linear system complex", "extruded solution", "zero mortar fix"] {
            if ctx.params().logical(k) == Some(true) {
                return Err(unsupported(caller, format!("'{k}'")));
            }
        }
        let model = &ctx.sim.model;
        if ctx.periodic_flip().is_some() || ctx.params().logical("apply conforming bcs") == Some(true) {
            return Err(unsupported(caller, "conforming periodic boundaries"));
        }
        if self.vector && model.body_forces.iter().any(|b| ["amsx", "amsy", "amsz"].iter().any(|k| b.get(k).is_some())) {
            return Err(unsupported(caller, "body-force Dirichlet values"));
        }
        Ok(())
    }

    /// `VariableGet(Mesh % Variables, sname, UnfoundFatal)` of the keyword
    /// `key` or `default`.
    fn field(&self, ctx: &SolverCtx<'_>, key: &str, default: &str) -> Result<elmer_solver::VarId, SolverError> {
        let name = if key.is_empty() { default } else { ctx.params().string(key).unwrap_or(default) };
        ctx.sim.vars.id(&elmer_core::normalize_key(name)).ok_or_else(|| SolverError::fatal("VariableGet", format!("Could not find variable: {name}")))
    }

    /// `Proj` from the mesh edges that carry a DOF of the solver which
    /// exports `res`.
    fn create_projection(
        &self,
        ctx: &SolverCtx<'_>,
        res: elmer_solver::VarId,
        nodal: elmer_solver::VarId,
    ) -> Result<CsrMatrix<f64>, SolverError> {
        let caller = self.caller();
        let name = ctx.sim.vars.by_id(res).name.clone();
        let own = ctx
            .sim
            .slots
            .iter()
            .position(|s| {
                (1..)
                    .map_while(|k| s.params.string(&format!("exported variable {k}")))
                    .any(|v| elmer_core::normalize_key(v.split_whitespace().skip_while(|w| w.starts_with('-')).collect::<Vec<_>>().join(" ").as_str()) == name)
            })
            .ok_or_else(|| unsupported(caller, format!("'{name}' exported by no solver")))?;
        // EdgeElementStyle of the edge solver.
        let ep = &ctx.sim.slots[own].params;
        for k in ["quadratic approximation", "second kind basis", "use piola transform"] {
            if ep.logical(k) == Some(true) {
                return Err(unsupported(caller, format!("an edge solver with '{k}'")));
            }
        }
        let dofs = ctx.solver_dofs_of(ctx.sim.slots[own].id).ok_or_else(|| unsupported(caller, "an edge solver without edge DOFs"))?;
        let mut edges: Vec<EdgeRow> = Vec::new();
        let mut slots = Vec::new();
        for &e in ctx.sim.slots[own].active.iter().filter(|e| (e.0 as usize) < ctx.mesh.n_bulk()) {
            let el = ctx.mesh.element(e);
            dofs.element_slots(e, &mut slots);
            let map = crate::topology::edge_map(el.etype.0 / 100);
            if slots.len() != map.len() {
                return Err(unsupported(caller, format!("an element with {} DOFs on {} edges", slots.len(), map.len())));
            }
            for (m, &s) in map.iter().zip(&slots) {
                if s != NO_DOF {
                    edges.push(([el.nodes[m[0]], el.nodes[m[1]]], s));
                }
            }
        }
        edges.sort_unstable_by_key(|&(_, s)| s);
        edges.dedup_by_key(|&mut (_, s)| s);
        ctx.info(caller, "Creating projection matrix to map a nodal solution into vector element space", 10);
        let v = ctx.sim.vars.by_id(nodal);
        projection(&edges, ctx.sim.vars.by_id(res).values.len(), v.values.len(), &|n| v.slot(n), &|n| ctx.mesh.coord(n), self.vector)
            .map_err(|e| SolverError::fatal(caller, e))
    }

    /// `A % ConstrainedDOF = .FALSE.`, `SetDirichletBoundaries` of `fixed`,
    /// `EnforceDirichletConditions` and `DefaultSolve` with the right-hand
    /// side `rhs`.
    fn solve_with(&self, ctx: &mut SolverCtx<'_>, rhs: &[f64], fixed: &[(u32, f64)]) -> Result<(), SolverError> {
        let sys = ctx.system_mut().ok_or_else(|| SolverError::fatal(self.caller(), "the matrix has not been assembled"))?;
        sys.rhs.copy_from_slice(rhs);
        ctx.apply_dirichlet_values(fixed)?;
        ctx.default_solve()?;
        Ok(())
    }
}

impl Solver for AmsSolver {
    /// `AmsVectorSolver` (AmsPrecSolver.F90:180-397) and `AmsScalarSolver`.
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let caller = self.caller();
        ctx.info(caller, &format!("Solving preconditioning equation for AMS {}", if self.vector { "vector" } else { "scalar" }), 6);
        self.check(ctx)?;
        let own = self.field(ctx, "", ctx.variable_name().unwrap_or("amss").to_string().as_str())?;
        let nodal = if self.vector { self.field(ctx, "", "amsvec")? } else { own };
        ctx.sim.vars.by_id_mut(nodal).values.fill(0.0);
        let upd = self.field(ctx, "edge update name", "ams update")?;
        ctx.sim.vars.by_id_mut(upd).values.fill(0.0);
        let res = self.field(ctx, "edge residual name", "ams res")?;
        if self.proj.is_none() {
            self.proj = Some(self.create_projection(ctx, res, nodal)?);
        }
        let proj = self.proj.as_ref().expect("made above");
        let mut allrhs = vec![0.0; proj.ncols];
        transpose_multiply(proj, &ctx.sim.vars.by_id(res).values, &mut allrhs);
        // `CreateNodeSkipMask` (SolveCore.F90:1141-1184; AmsPrecSolver.F90:
        // 308-331): no residual on the nodes of the boundaries with `Edge
        // Skip Mask`.
        let dofs = if self.vector { 3 } else { 1 };
        for b in ctx.boundary_elements() {
            if ctx.bc_params(b).and_then(|bc| bc.logical("edge skip mask")) != Some(true) {
                continue;
            }
            for &n in ctx.mesh.element(b).nodes {
                if let Some(k) = ctx.sim.vars.by_id(nodal).slot(n) {
                    allrhs[dofs * k..dofs * (k + 1)].fill(0.0);
                }
            }
        }
        if self.vector {
            let keep = self.field(ctx, "", "nodal amsa rhs")?;
            ctx.sim.vars.by_id_mut(keep).values.copy_from_slice(&allrhs);
            let bulk = ctx
                .system()
                .ok_or_else(|| SolverError::fatal(caller, "the matrix has not been assembled"))?
                .matrix
                .values
                .clone();
            // SetDirichletBoundaries of `ComponentName(AVar % Name, compi)`.
            let fixed = ctx.dirichlet_values_of(nodal, 0)?;
            for c in 0..3 {
                ctx.system_mut().expect("checked above").matrix.values.copy_from_slice(&bulk);
                let rhs: Vec<f64> = allrhs.iter().skip(c).step_by(3).copied().collect();
                let own_rows: Vec<(u32, f64)> = fixed.iter().filter(|f| f.0 as usize % 3 == c).map(|f| (f.0 / 3, f.1)).collect();
                self.solve_with(ctx, &rhs, &own_rows)?;
                let x = ctx.sim.vars.by_id(own).values.clone();
                for (v, x) in ctx.sim.vars.by_id_mut(nodal).values.iter_mut().skip(c).step_by(3).zip(x) {
                    *v = x;
                }
            }
            ctx.system_mut().expect("checked above").matrix.values.copy_from_slice(&bulk);
        } else {
            let fixed = ctx.dirichlet_values()?;
            self.solve_with(ctx, &allrhs, &fixed)?;
        }
        ctx.info(caller, "Projecting nodal solution to vector element space", 20);
        let mut out = vec![0.0; proj.nrows];
        elmer_sparse::spmv(proj, &ctx.sim.vars.by_id(nodal).values, &mut out);
        ctx.sim.vars.by_id_mut(upd).values.copy_from_slice(&out);
        for id in [nodal, upd] {
            ctx.sim.vars.by_id_mut(id).values_changed = true;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const X: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [1.0, 2.0, -1.0], [3.0, 1.0, 0.5]];

    /// The edges of a triangle, one of them stored against the global order.
    fn edges() -> Vec<EdgeRow> {
        vec![([0, 1], 2), ([2, 1], 0), ([0, 2], 1)]
    }

    /// A constant field `g` gives `g . (x2 - x1)` from the smaller node on,
    /// and a linear potential the difference of its nodal values.
    #[test]
    fn interpolation_matrices_give_line_integrals() {
        let g = [0.7, -1.3, 2.0];
        let dot = |x: [f64; 3]| g[0] * x[0] + g[1] * x[1] + g[2] * x[2];
        let perm = |n: u32| Some([1usize, 2, 0][n as usize]);
        let want = [dot(X[2]) - dot(X[1]), dot(X[2]) - dot(X[0]), dot(X[1]) - dot(X[0])];
        let p = projection(&edges(), 3, 9, &perm, &|n| X[n as usize], true).unwrap();
        let field: Vec<f64> = (0..9).map(|k| g[k % 3]).collect();
        let mut y = vec![0.0; 3];
        elmer_sparse::spmv(&p, &field, &mut y);
        for (a, b) in y.iter().zip(&want) {
            assert!((a - b).abs() < 1e-14, "{y:?} {want:?}");
        }
        let q = projection(&edges(), 3, 3, &perm, &|n| X[n as usize], false).unwrap();
        let mut phi = vec![0.0; 3];
        for (n, x) in X.iter().enumerate() {
            phi[perm(n as u32).unwrap()] = dot(*x);
        }
        elmer_sparse::spmv(&q, &phi, &mut y);
        for (a, b) in y.iter().zip(&want) {
            assert!((a - b).abs() < 1e-14, "{y:?} {want:?}");
        }
        // <Q^T u, phi> = <u, Q phi>.
        let u = [0.3, -0.4, 1.1];
        let mut v = vec![0.0; 3];
        transpose_multiply(&q, &u, &mut v);
        let (l, r): (f64, f64) = (v.iter().zip(&phi).map(|(a, b)| a * b).sum(), u.iter().zip(&y).map(|(a, b)| a * b).sum());
        assert!((l - r).abs() < 1e-14);
        assert!(projection(&edges(), 3, 3, &|_| None, &|n| X[n as usize], false).is_err());
    }

    /// `AmsSTIFF` sums the points, `AmsSTIFF2` keeps the last one.
    #[test]
    fn the_scalar_matrix_is_the_last_points() {
        let mut l = AuxLocal::new(2);
        l.add_point(&[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]], 2.0, 0.5);
        l.add_point(&[[2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]], 1.0, 0.25);
        assert_eq!(l.stiff, vec![2.0, -2.0, -2.0, 2.0]);
        assert_eq!(l.stiff2, vec![1.0, -1.0, -1.0, 1.0]);
    }

    #[test]
    fn init_gives_the_sections_their_variables() {
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("AmsPrecSolver AmsVectorSolver".into()));
        init_section(&mut p);
        assert_eq!(p.string("variable"), Some("amstmp"));
        assert_eq!(p.string("exported variable 2"), Some("-dofs 3 nodal amsa rhs"));
        let mut w = ParamMap::new();
        whitney_init(&mut w);
        assert!(w.0.is_empty());
        w.insert("Linear System Preconditioning", Value::Str("auxiliary space solver".into()));
        w.insert("Exported Variable 1", Value::Str("other".into()));
        whitney_init(&mut w);
        assert_eq!(w.string("exported variable 3"), Some("ams update"));
        assert_eq!(w.string("preconditioning residual"), Some("ams res"));
    }
}
