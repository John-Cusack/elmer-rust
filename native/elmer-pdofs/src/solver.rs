//! `elmer-solver` wiring: [`PSetup`] as the framework's
//! [`SolverDofs`], [`PDofsBackend`] to install in `Backends::dofs`, and the
//! PoissonPFEM test plugin as a [`Solver`].
//!
//! Install with
//! `sim.backends.dofs = Some(Box::new(PDofsBackend::new()))` (plus
//! [`PDofsBackend::with_matc`] for `p:%function` degrees); every solver
//! whose section has a non-nodal `Element` keyword then gets its Perm,
//! pattern, element dofs and edge Dirichlet rows from here, and its kernel
//! finds the basis through `SolverCtx::solver_dofs`.

use std::sync::Arc;

use elmer_assembly::initialize_matrix;
use elmer_assembly::ListMatrix;
use elmer_core::{
    BasisEval, CsrMatrix, ElemId, ElementBasis, LocalSystem, MeshView, ParamMap, Params, QuadPoint,
    NO_DOF,
};
use elmer_solver::backend::Topology;
use elmer_solver::{
    PFace,
    DofsBackend, Model, Perm, Solver, SolverCtx, SolverDofs, SolverError, SolverRegistry,
};

use crate::setup::{is_p_section, ModelFacts, OtherSolver, PSetup};
use crate::Error;

fn unsupported(e: Error) -> SolverError {
    SolverError::Unsupported(e.to_string())
}

/// The block pattern of `a` (`from` components per slot) expanded to
/// `dofs` components.
fn reexpand(a: &CsrMatrix<f64>, from: usize, dofs: usize) -> CsrMatrix<f64> {
    let n = a.nrows / from;
    let mut list = ListMatrix::new(n);
    for i in 0..n {
        let r = from * i;
        let cols: Vec<u32> = a.col_idx[a.row_ptr[r]..a.row_ptr[r + 1]]
            .iter()
            .filter(|&&c| (c as usize).is_multiple_of(from))
            .map(|&c| c / from as u32)
            .collect();
        list.add_sorted(i, &cols);
    }
    initialize_matrix(&list, None, dofs)
}

impl SolverDofs for PSetup {
    fn perm(&self) -> Perm {
        let p = PSetup::perm(self);
        Perm {
            perm: p.perm.clone(),
            n_slots: p.n_dofs,
        }
    }

    fn create_matrix(&self, dofs: usize) -> CsrMatrix<f64> {
        if dofs == self.dofs {
            self.matrix().clone()
        } else {
            reexpand(self.matrix(), self.dofs, dofs)
        }
    }

    fn element_slots(&self, e: ElemId, out: &mut Vec<u32>) {
        PSetup::element_slots(self, e, out);
    }

    fn boundary_extra_slots(&self, e: ElemId, out: &mut Vec<u32>) {
        PSetup::boundary_extra_slots(self, e, out);
    }

    fn is_p_element(&self, e: ElemId) -> bool {
        PSetup::is_p_element(self, e)
    }

    fn element_edges(&self, e: ElemId) -> Option<Vec<(u32, [u32; 2])>> {
        let el = self.mesh.elements.get(e.0 as usize)?;
        if el.edges.is_empty() {
            return None;
        }
        Some(el.edges.iter().map(|&k| (k, self.mesh.edges[k as usize].nodes)).collect())
    }

    fn n_edges(&self) -> usize {
        self.mesh.edges.len()
    }

    fn edge_layout(&self) -> (usize, usize) {
        (self.mesh.max_ndofs * self.mesh.n_nodes(), self.mesh.max_edge_dofs)
    }

    fn element_faces(&self, e: ElemId) -> Option<Vec<(u32, Vec<u32>)>> {
        let el = self.mesh.elements.get(e.0 as usize)?;
        if el.faces.is_empty() {
            return None;
        }
        Some(el.faces.iter().map(|&f| (f, self.mesh.faces[f as usize].nodes.clone())).collect())
    }

    fn n_faces(&self) -> usize {
        self.mesh.n_faces
    }

    fn face_layout(&self) -> (usize, usize) {
        let lay = self.layout();
        (lay.nodal_offset() + lay.edge_offset(), self.mesh.max_face_dofs)
    }

    fn face_bdofs(&self, f: usize) -> usize {
        self.mesh.faces.get(f).map_or(0, |face| face.bdofs)
    }

    fn bubble_layout(&self) -> Option<(usize, usize)> {
        let lay = self.layout();
        self.global_bubbles
            .then(|| (lay.nodal_offset() + lay.edge_offset() + lay.face_offset(), self.mesh.max_bdofs))
    }

    fn boundary_face(&self, e: ElemId) -> Option<(Vec<u32>, Vec<u32>)> {
        let m = &self.mesh;
        let el = m.elements.get(e.0 as usize)?;
        let parent = el.parents[0].or(el.parents[1])?;
        let mut want: Vec<u32> = el.nodes.clone();
        want.sort_unstable();
        m.elements[parent as usize].faces.iter().find_map(|&f| {
            let face = &m.faces[f as usize];
            let mut have = face.nodes.clone();
            have.sort_unstable();
            (have == want).then(|| (face.nodes.clone(), face.edges.clone()))
        })
    }

    fn p_face(&self, e: ElemId) -> Result<PFace, String> {
        let m = &self.mesh;
        let k = e.0 as usize;
        let el = &m.elements[k];
        let parent = el.parents[0].or(el.parents[1]).ok_or("a boundary element without a parent")? as usize;
        let mut want = el.nodes.clone();
        want.sort_unstable();
        let (local, face) = m.elements[parent]
            .faces
            .iter()
            .enumerate()
            .find_map(|(j, &f)| {
                let mut have = m.faces[f as usize].nodes.clone();
                have.sort_unstable();
                (have == want).then_some((j + 1, f as usize))
            })
            .ok_or("a boundary element without its mesh face")?;
        let layout = self.layout();
        let mut dofs = Vec::new();
        layout.face_dofs(k, face, parent, local, &mut dofs);
        let mut spec = layout.face_spec(k, &m.faces[face].nodes).map_err(|err| err.to_string())?;
        spec.scalar_element_info = true;
        let weight = self.gauss_rule(e).map_err(|err| err.to_string())?.points().iter().map(|q| q.weight).sum();
        Ok(PFace { dofs, basis: Box::new(elmer_fe_hp::PElementBasis::new(spec)), weight })
    }

    fn max_edge_face_dofs(&self) -> (usize, usize) {
        (self.mesh.max_edge_dofs, self.mesh.max_face_dofs)
    }

    fn ndeg_parts(&self) -> (usize, usize) {
        let m = &self.mesh;
        let bdofs = m.elements[..m.n_bulk].iter().map(|e| e.bdofs).max().unwrap_or(0);
        (bdofs * m.n_bulk, m.max_edge_dofs * m.edges.len() + m.max_face_dofs * m.n_faces)
    }

    /// The p basis of an active p element; for any other element (a
    /// boundary element without a p parent, say) `ElementInfo`'s nodal
    /// Lagrange basis, as Elmer evaluates it there.
    fn element_basis(&self, e: ElemId) -> Result<Box<dyn ElementBasis + Send + Sync>, String> {
        if !self.is_p_element(e) {
            return Ok(Box::new(elmer_fe::LagrangeBasis::new(self.mesh.dim.max(1))));
        }
        PSetup::element_basis(self, e)
            .map(|b| Box::new(b) as Box<dyn ElementBasis + Send + Sync>)
            .map_err(|err| err.to_string())
    }

    /// As [`Self::element_basis`], with the p basis evaluated on the scalar
    /// `ElementInfo` path (`PElementSpec::scalar_element_info`).
    fn element_basis_scalar(&self, e: ElemId) -> Result<Box<dyn ElementBasis + Send + Sync>, String> {
        if !self.is_p_element(e) {
            return elmer_solver::SolverDofs::element_basis(self, e);
        }
        let mut spec = self.layout().element_spec(e.0 as usize).map_err(|err| err.to_string())?;
        spec.scalar_element_info = true;
        Ok(Box::new(elmer_fe_hp::PElementBasis::new(spec)))
    }

    fn element_edge_basis(
        &self,
        mesh: &dyn MeshView,
        e: ElemId,
        uvw: [f64; 3],
        (piola, degree): (bool, u8),
        gids: Option<&[u64]>,
    ) -> Result<(Vec<[f64; 3]>, Vec<f64>), String> {
        let el = mesh.element(e);
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| mesh.coord(n)).collect();
        let gindex: Vec<i64> = el.nodes.iter().map(|&n| gids.map_or(i64::from(n) + 1, |g| g[n as usize] as i64)).collect();
        let cdim = mesh.dim();
        if piola {
            let (ev, basis, _) = elmer_fe_hp::edge::edge_element_info_nodal(el.etype, &xyz, &gindex, uvw, degree, cdim)?;
            return Ok((ev.edge[..ev.dofs].to_vec(), basis));
        }
        if degree != 1 {
            return Err(format!("the edge basis of degree {degree} without the Piola transform"));
        }
        let mut nodal = BasisEval::default();
        elmer_fe::LagrangeBasis::new(cdim.max(1)).eval(el.etype, &xyz, uvw, &mut nodal)?;
        let ev = elmer_fe_hp::edge::get_edge_basis(el.etype, &xyz, &gindex, uvw, cdim)?;
        Ok((ev.edge[..ev.dofs].to_vec(), nodal.basis))
    }

    fn element_rule(&self, e: ElemId) -> Result<Vec<QuadPoint>, String> {
        self.gauss_rule(e)
            .map(|r| r.points())
            .map_err(|err| err.to_string())
    }

    fn element_rule_np(&self, e: ElemId, np: usize) -> Result<Vec<QuadPoint>, String> {
        self.gauss_rule_np(e, np)
            .map(|r| r.points())
            .map_err(|err| err.to_string())
    }

    fn element_rule_rel(&self, e: ElemId, rel: i32) -> Result<Vec<QuadPoint>, String> {
        self.layout()
            .gauss_rule_rel(e.0 as usize, rel)
            .map(|r| r.points())
            .map_err(|err| err.to_string())
    }

    fn element_nodes(&self, e: ElemId) -> Vec<u32> {
        PSetup::element_nodes(self, e).to_vec()
    }

    fn local_bubbles(&self, e: ElemId) -> usize {
        PSetup::local_bubbles(self, e)
    }
    fn element_bdofs(&self, e: ElemId) -> usize {
        self.mesh.elements.get(e.0 as usize).map_or(0, |el| el.bdofs)
    }

    /// `ElementBasisDegree(Element, BasisDegree)` (ElementBasis.F90): a
    /// nodal element's functions have the type's `BasisFunctionDegree`
    /// (only the linear types, degree 1, are served); a p element's nodal
    /// functions are linear, the `k`-th function of an edge has degree
    /// `k + 1` (`DO k=1,Edge % BDOFs`), and the quadrilateral's bubbles
    /// (`CASE(404)`) have degree `2+i+j` for `i,j = 0..p-2` in the full
    /// scheme and `i+j` for `i = 2..p-2`, `j = 2..p-i` in the serendipity
    /// one. Other p element types are refused.
    fn element_basis_degree(&self, e: ElemId) -> Result<Vec<u32>, String> {
        let mut slots = Vec::new();
        PSetup::element_slots(self, e, &mut slots);
        let nd = slots.len();
        let el = &self.mesh.elements[e.0 as usize];
        let n = el.nodes.len();
        let mut deg = vec![1u32; n];
        if !PSetup::is_p_element(self, e) {
            // BasisDegree(1:n) = Element % Type % BasisFunctionDegree.
            if !matches!(el.code, 101 | 202 | 303 | 404 | 504 | 605 | 706 | 808) {
                return Err(format!("ElementBasisDegree of the higher-order nodal element type {}", el.code));
            }
            return if nd == n { Ok(deg) } else { Err(format!("element {} has {nd} dofs on {n} nodes", e.0)) };
        }
        let spec = self.layout().element_spec(e.0 as usize).map_err(|err| err.to_string())?;
        if el.code != 404 {
            return Err(format!("ElementBasisDegree of p element type {}", el.code));
        }
        for &d in &spec.edge_degree[..4] {
            deg.extend((2..=d.max(1)).map(|k| k as u32));
        }
        let p = spec.bubble_p;
        if p > 0 {
            if spec.serendipity {
                for i in 2..=p - 2 {
                    deg.extend((2..=p - i).map(|j| (i + j) as u32));
                }
            } else {
                for i in 0..=p - 2 {
                    deg.extend((0..=p - 2).map(|j| (2 + i + j) as u32));
                }
            }
        }
        if deg.len() != nd {
            return Err(format!("ElementBasisDegree: {} degrees for the {nd} dofs of element {}", deg.len(), e.0));
        }
        Ok(deg)
    }
}

/// MATC for `p:%function` degrees: evaluates the command (`function(cx)`)
/// with the MATC variable `cx` = `[body, x, y, z]`.
pub type MatcFn = dyn Fn(&str, [f64; 4]) -> Result<f64, String> + Send + Sync;

/// The [`DofsBackend`] serving, from [`PSetup`], every solver that a
/// non-nodal definition applies to: its own `Element`, a body's `Solver
/// id: Element`, an equation's `Element{id}`, or (without its own) an
/// equation `Element`.
#[derive(Clone, Default)]
pub struct PDofsBackend {
    matc: Option<Arc<MatcFn>>,
}

impl PDofsBackend {
    pub fn new() -> Self {
        Self::default()
    }

    /// Evaluates `p:%function` degrees with `matc`.
    pub fn with_matc(mut self, matc: Arc<MatcFn>) -> Self {
        self.matc = Some(matc);
        self
    }
}

/// The element definitions a solver sees outside its own section, by its
/// 1-based id (0 when unknown: only the solver section and plain equation
/// `Element`s count).
struct OtherDefs<'m> {
    model: &'m Model,
    id: usize,
}

impl OtherDefs<'_> {
    fn equation_element(&self, q: usize) -> Option<String> {
        self.model
            .equations
            .get(q.checked_sub(1)?)?
            .string("element")
            .map(str::to_owned)
    }
    /// `Element{id}` of equation `q`.
    fn equation_solver_element(&self, q: usize) -> Option<String> {
        if self.id == 0 {
            return None;
        }
        let eq = self.model.equations.get(q.checked_sub(1)?)?;
        eq.string(&format!("element{{{}}}", self.id))
            .map(str::to_owned)
    }
    /// `Solver id: Element` of body `b`.
    fn body_solver_element(&self, b: usize) -> Option<String> {
        if self.id == 0 {
            return None;
        }
        let body = self.model.bodies.get(b.checked_sub(1)?)?;
        body.string(&format!("solver {}: element", self.id))
            .map(str::to_owned)
    }
    fn body_equation(&self, b: usize) -> Option<usize> {
        let eq = self
            .model
            .bodies
            .get(b.checked_sub(1)?)?
            .integer("equation")?;
        usize::try_from(eq)
            .ok()
            .filter(|&q| q >= 1 && q <= self.model.equations.len())
    }
    fn equation_activates(&self, q: usize) -> Option<bool> {
        let eq = self.model.equations.get(q.checked_sub(1)?)?;
        match eq.get("active solvers")? {
            elmer_core::Value::Integer(v) => Some(v.iter().any(|&s| s as usize == self.id)),
            _ => Some(false),
        }
    }

    /// Whether any definition other than plain nodal `n:1` applies to the
    /// solver: its own `Element`, a body's `Solver id: Element`, an
    /// equation's `Element{id}`, or (without its own) an equation
    /// `Element`, which Elmer applies to every such solver.
    fn has_p_definitions(&self, solver: &ParamMap) -> bool {
        if solver.string("element").is_some() {
            return is_p_section(solver);
        }
        let nodal = |d: &str| d.trim().to_lowercase() == "n:1";
        (1..=self.model.bodies.len())
            .any(|b| self.body_solver_element(b).is_some_and(|d| !nodal(&d)))
            || (1..=self.model.equations.len()).any(|q| {
                self.equation_solver_element(q).is_some_and(|d| !nodal(&d))
                    || self.equation_element(q).is_some_and(|d| !nodal(&d))
            })
    }
}

impl DofsBackend for PDofsBackend {
    /// Without a solver id only the solver section and plain equation
    /// `Element`s are seen; the framework calls
    /// [`for_solver_id`](DofsBackend::for_solver_id).
    fn for_solver(
        &self,
        mesh: &dyn MeshView,
        model: &Model,
        solver: &ParamMap,
        active: &[ElemId],
        dofs: usize,
    ) -> Option<Result<Box<dyn SolverDofs>, SolverError>> {
        self.for_solver_id(mesh, model, 0, solver, active, dofs)
    }

    fn for_solver_id(
        &self,
        mesh: &dyn MeshView,
        model: &Model,
        solver_id: usize,
        solver: &ParamMap,
        active: &[ElemId],
        dofs: usize,
    ) -> Option<Result<Box<dyn SolverDofs>, SolverError>> {
        let other = OtherDefs {
            model,
            id: solver_id,
        };
        if solver.logical("discontinuous galerkin") == Some(true) {
            if other.has_p_definitions(solver) {
                // The p basis and rules of the same definitions; the DG
                // numbering is DgDofs' (an explicit `d:` sets DGDOFs).
                let mut nodal = solver.clone();
                nodal.insert("Discontinuous Galerkin", elmer_core::Value::Logical(false));
                return Some(self.setup(mesh, &other, &nodal, active, dofs, None).and_then(|p| {
                    crate::dg::DgPDofs::build(mesh, model, solver, active, p).map(|d| Box::new(d) as Box<dyn SolverDofs>)
                }));
            }
            return Some(
                crate::dg::DgDofs::build(mesh, model, solver, active).map(|d| Box::new(d) as Box<dyn SolverDofs>),
            );
        }
        if !other.has_p_definitions(solver) {
            return None;
        }
        Some(self.build(mesh, &other, solver, active, dofs, None))
    }

    /// The periodic projectors' couplings (`topology`) go into the graph of
    /// a continuous p solver; a DG one takes [`Self::for_solver_id`].
    fn for_solver_id_with_topology(
        &self,
        mesh: &dyn MeshView,
        model: &Model,
        solver_id: usize,
        solver: &ParamMap,
        active: &[ElemId],
        dofs: usize,
        topology: Topology<'_>,
    ) -> Option<Result<Box<dyn SolverDofs>, SolverError>> {
        let other = OtherDefs { model, id: solver_id };
        if solver.logical("discontinuous galerkin") == Some(true) || !other.has_p_definitions(solver) {
            return self.for_solver_id(mesh, model, solver_id, solver, active, dofs);
        }
        Some(self.build(mesh, &other, solver, active, dofs, Some(topology)))
    }
}

impl PDofsBackend {
    fn build(
        &self,
        mesh: &dyn MeshView,
        other: &OtherDefs<'_>,
        solver: &ParamMap,
        active: &[ElemId],
        dofs: usize,
        topology: Option<Topology<'_>>,
    ) -> Result<Box<dyn SolverDofs>, SolverError> {
        Ok(Box::new(self.setup(mesh, other, solver, active, dofs, topology)?))
    }

    fn setup(
        &self,
        mesh: &dyn MeshView,
        other: &OtherDefs<'_>,
        solver: &ParamMap,
        active: &[ElemId],
        dofs: usize,
        topology: Option<Topology<'_>>,
    ) -> Result<PSetup, SolverError> {
        let model = other.model;
        // MapBodiesAndBCs (MeshLoad.F90:448): a BC's `Body Id` is the
        // `BodyId` of its boundary elements, which then count as elements of
        // that body (here for Def_Dofs, the basis degree and the active set).
        let n_bulk = mesh.n_bulk();
        let boundary_body = |i: usize| {
            let tag = mesh.element(ElemId((n_bulk + i) as u32)).tag;
            model.boundary_body(tag).map_or(0, |b| b as i32)
        };
        let mut is_active = vec![false; mesh.n_bulk() + mesh.n_boundary()];
        for &e in active {
            is_active[e.0 as usize] = true;
        }
        let matc = self.matc.clone();
        let mut matc_degree = move |f: &str, cx: [f64; 4]| -> Result<f64, Error> {
            match &matc {
                Some(m) => m(f, cx).map_err(Error::BadDefinition),
                None => Err(Error::Unsupported(format!(
                    "MATC degree function {f}: no MATC engine"
                ))),
            }
        };
        // The other solvers on this mesh (LoadModel's Def_Dofs of each feed
        // NonNodalElements' inDofs); solvers with their own `Mesh` are not.
        let others: Vec<(usize, OtherDefs<'_>)> = model
            .solvers
            .iter()
            .enumerate()
            .map(|(i, _)| i + 1)
            .filter(|&id| id != other.id && model.solvers[id - 1].get("mesh").is_none())
            .map(|id| (id, OtherDefs { model, id }))
            .collect();
        let eq_fns: Vec<Box<dyn Fn(usize) -> Option<String> + '_>> = others
            .iter()
            .map(|(_, o)| {
                Box::new(move |q| o.equation_solver_element(q))
                    as Box<dyn Fn(usize) -> Option<String>>
            })
            .collect();
        let body_fns: Vec<Box<dyn Fn(usize) -> Option<String> + '_>> = others
            .iter()
            .map(|(_, o)| {
                Box::new(move |b| o.body_solver_element(b)) as Box<dyn Fn(usize) -> Option<String>>
            })
            .collect();
        let other_solvers: Vec<OtherSolver<'_>> = others
            .iter()
            .zip(eq_fns.iter().zip(&body_fns))
            .map(|((id, _), (eq, body))| OtherSolver {
                id: *id,
                section: &model.solvers[id - 1],
                equation_element: &**eq,
                body_element: &**body,
            })
            .collect();
        let setup = PSetup::new_with(
            mesh,
            solver,
            &model.simulation,
            ModelFacts {
                n_bodies: model.bodies.len(),
                n_equations: model.equations.len(),
                body_equation: &|b| other.body_equation(b),
                equation_element: &|q| other.equation_element(q),
                equation_solver_element: &|q| other.equation_solver_element(q),
                body_solver_element: &|b| other.body_solver_element(b),
                equation_activates: &|q| other.equation_activates(q),
                active: &|e: ElemId| is_active[e.0 as usize],
                boundary_body: &boundary_body,
                bulk_body: &|t| model.body_of_tag(t).map_or(0, |b| b as i32),
                matc_degree: &mut matc_degree,
                solver_id: other.id,
                other_solvers: &other_solvers,
            },
            dofs,
            topology,
        )
        .map_err(unsupported)?;
        Ok(setup)
    }
}

/// `fem/tests/PoissonPFEM/Poisson.f90`, the case's own plugin
/// (`Procedure = "./Poisson" "PoissonSolver"`): `-div grad u = Source` with
/// the source interpolated by the nodal basis only, bubbles condensed with
/// `LCondensate` when they are not global. A test-local fixture (strategy
/// D12: it lets the case run, it is not product code).
///
/// Refuses a solver without p dofs: the plugin is only ported for p
/// elements.
pub struct PoissonPfem;

/// [`PoissonPfem`] as a solver factory.
pub fn poisson_pfem(_: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(PoissonPfem))
}

/// Registers [`PoissonPfem`] under the name PoissonPFEM's `case.sif` uses.
/// Other cases ship different `Poisson.f90` plugins under the same name;
/// register it only for this case.
pub fn register_poisson_pfem(reg: &mut SolverRegistry) {
    reg.register("Poisson", "PoissonSolver", poisson_pfem);
}

/// `InvertMatrix` of a small dense matrix (Gauss-Jordan with partial
/// pivoting), row-major `n * n`.
fn invert(a: &mut [f64], n: usize) -> Result<(), SolverError> {
    let mut inv = vec![0.0; n * n];
    for i in 0..n {
        inv[i * n + i] = 1.0;
    }
    for c in 0..n {
        let p = (c..n)
            .max_by(|&i, &j| a[i * n + c].abs().total_cmp(&a[j * n + c].abs()))
            .expect("non-empty");
        if a[p * n + c] == 0.0 {
            return Err(SolverError::fatal("InvertMatrix", "Matrix is singular"));
        }
        for k in 0..n {
            a.swap(c * n + k, p * n + k);
            inv.swap(c * n + k, p * n + k);
        }
        let d = a[c * n + c];
        for k in 0..n {
            a[c * n + k] /= d;
            inv[c * n + k] /= d;
        }
        for r in 0..n {
            if r != c {
                let f = a[r * n + c];
                if f != 0.0 {
                    for k in 0..n {
                        a[r * n + k] -= f * a[c * n + k];
                        inv[r * n + k] -= f * inv[c * n + k];
                    }
                }
            }
        }
    }
    a.copy_from_slice(&inv);
    Ok(())
}

/// `LCondensate(N, Nb, K, F)`: eliminates the last `nb` of `n + nb`
/// local dofs (`K` row-major, size `m = n + nb`), leaving `K(1:n,1:n)` and
/// `F(1:n)`.
fn condensate(
    n: usize,
    nb: usize,
    k: &[f64],
    f: &[f64],
) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let m = n + nb;
    let mut kbb: Vec<f64> = (0..nb * nb)
        .map(|ij| k[(n + ij / nb) * m + n + ij % nb])
        .collect();
    invert(&mut kbb, nb)?;
    // X = Kbb^-1 Kbl, y = Kbb^-1 Fb
    let mut x = vec![0.0; nb * n];
    let mut y = vec![0.0; nb];
    for i in 0..nb {
        for l in 0..nb {
            let s = kbb[i * nb + l];
            for j in 0..n {
                x[i * n + j] += s * k[(n + l) * m + j];
            }
            y[i] += s * f[n + l];
        }
    }
    let mut ks = vec![0.0; n * n];
    let mut fs = vec![0.0; n];
    for i in 0..n {
        fs[i] = f[i];
        for j in 0..n {
            ks[i * n + j] = k[i * m + j];
        }
        for l in 0..nb {
            let klb = k[i * m + n + l];
            fs[i] -= klb * y[l];
            for j in 0..n {
                ks[i * n + j] -= klb * x[l * n + j];
            }
        }
    }
    Ok((ks, fs))
}

impl Solver for PoissonPfem {
    fn solve(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        _dt: f64,
        _transient: bool,
    ) -> Result<(), SolverError> {
        ctx.default_initialize()?;
        let active: Vec<ElemId> = ctx.active_elements().collect();
        let mut slots = Vec::new();
        let mut ev = BasisEval::default();
        for e in active {
            // The p elements' basis, rule and bubbles; on nodal elements
            // (`GetElementNOFDOFs = n`, no bubbles) ElementInfo's Lagrange
            // basis and the element's default rule.
            let nodal_basis;
            let p_basis;
            let (basis, rule, nb, nodes): (&dyn elmer_core::ElementBasis, Vec<elmer_core::QuadPoint>, usize, Vec<u32>) =
                match ctx.solver_dofs() {
                    Some(d) => {
                        d.element_slots(e, &mut slots);
                        p_basis = d.element_basis_scalar(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                        (&*p_basis, rule, d.local_bubbles(e), d.element_nodes(e))
                    }
                    None => {
                        ctx.element_slots(e, &mut slots);
                        let fe = ctx
                            .sim
                            .backends
                            .fe
                            .as_ref()
                            .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
                        nodal_basis = &*fe.basis;
                        let etype = ctx.mesh.element(e).etype;
                        (nodal_basis, fe.quadrature.gauss_points(etype, None), 0, ctx.mesh.element(e).nodes.to_vec())
                    }
                };
            let nd = slots.len();
            let n = nodes.len();
            let etype = ctx.mesh.element(e).etype;
            let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            // Load(1:n) = GetReal(BodyForce, 'Source')
            let load = match ctx.body_params(e).and_then(|b| b.body_force) {
                Some(bf) => ctx
                    .real_at_nodes(bf, "source", e)?
                    .unwrap_or_else(|| vec![0.0; n]),
                None => vec![0.0; n],
            };
            // LocalMatrix(STIFF, FORCE, LOAD, Element, n, nd+nb)
            let m = nd + nb;
            let mut stiff = vec![0.0; m * m];
            let mut force = vec![0.0; m];
            for qp in &rule {
                basis
                    .eval(etype, &xyz, qp.uvw, &mut ev)
                    .map_err(|msg| SolverError::fatal("ElementInfo", msg))?;
                if ev.basis.len() < m {
                    return Err(SolverError::fatal(
                        "PoissonSolver",
                        format!(
                            "element {} has {} basis functions, {m} dofs",
                            e.0,
                            ev.basis.len()
                        ),
                    ));
                }
                let w = qp.weight * ev.det_j;
                let load_at_ip: f64 = ev.basis[..n].iter().zip(&load).map(|(b, l)| b * l).sum();
                for i in 0..m {
                    let gi = ev.dbasis_dx[i];
                    for j in 0..m {
                        let gj = ev.dbasis_dx[j];
                        stiff[i * m + j] += w * (gi[0] * gj[0] + gi[1] * gj[1] + gi[2] * gj[2]);
                    }
                    force[i] += w * load_at_ip * ev.basis[i];
                }
            }
            let mut local = LocalSystem::zeros(nd);
            if nb > 0 {
                let (k, f) = condensate(nd, nb, &stiff, &force)?;
                local.stiff = k;
                local.force = f;
            } else {
                local.stiff = stiff;
                local.force = force;
            }
            debug_assert!(slots.iter().all(|&s| s != NO_DOF));
            ctx.default_update(&local, e)?;
        }
        ctx.default_dirichlet()?;
        ctx.default_solve()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pattern_reexpands_to_other_component_counts() {
        let mut list = ListMatrix::new(3);
        list.add_clique(&mut [0, 2]);
        list.add_clique(&mut [1, 2]);
        let one = initialize_matrix(&list, None, 1);
        let three = initialize_matrix(&list, None, 3);
        let r = reexpand(&three, 3, 1);
        assert_eq!(
            (r.row_ptr.clone(), r.col_idx.clone()),
            (one.row_ptr.clone(), one.col_idx.clone())
        );
        let r = reexpand(&one, 1, 3);
        assert_eq!((r.row_ptr, r.col_idx), (three.row_ptr, three.col_idx));
    }

    #[test]
    fn condensation_matches_the_schur_complement() {
        // K = [[4, 1, 2], [1, 3, 0], [2, 0, 5]], F = [1, 2, 3]; condense the last dof.
        let k = [4.0, 1.0, 2.0, 1.0, 3.0, 0.0, 2.0, 0.0, 5.0];
        let f = [1.0, 2.0, 3.0];
        let (ks, fs) = condensate(2, 1, &k, &f).unwrap();
        let close = |a: f64, b: f64| (a - b).abs() < 1e-15;
        assert!(
            close(ks[0], 4.0 - 4.0 / 5.0)
                && close(ks[1], 1.0)
                && close(ks[2], 1.0)
                && close(ks[3], 3.0)
        );
        assert!(close(fs[0], 1.0 - 6.0 / 5.0) && close(fs[1], 2.0));
    }
}
