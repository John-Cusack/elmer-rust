//! [`PeriodicAssembly`]: `elmer-solver`'s default assembly backend with the
//! periodic projectors wired in, so a `Simulation` runs `Periodic BC` cases
//! without changes to the framework.
//!
//! - [`build_perm_for`](AssemblyBackend::build_perm_for) and
//!   [`create_matrix`](AssemblyBackend::create_matrix) add the projector
//!   couplings to the node graph before the bandwidth decision and the CSR
//!   pattern (`MakeListMatrix` with `DoProjectors`, the default for every
//!   solver).
//! - [`try_apply_dirichlet`](AssemblyBackend::try_apply_dirichlet) applies
//!   [`set_periodic_boundaries`] to every component of the solver's variable,
//!   then the Dirichlet values, as `SetDirichletBoundaries` sets the periodic
//!   rows before `EnforceDirichletConditions`.
//!
//! The solver's bulk (`Calculate Loads`) copy gets Pass 1 too
//! ([`try_apply_dirichlet_rows_bulk`](AssemblyBackend::try_apply_dirichlet_rows_bulk)).
//! A block system whose size does not match its variable's permutation is
//! refused when periodic.

use std::collections::HashMap;
use std::sync::Mutex;

use elmer_assembly::{
    bandwidth, bandwidth_reordered, initial_permutation_ndeg, list_matrix, rcm_order, ListMatrix,
    Perm as AsmPerm,
};
use elmer_core::{CsrMatrix, ElemId, LocalSystem, MeshView, ParamMap, Params, NO_DOF};
use elmer_solver::assembly::perm_options;
use elmer_solver::sim::parse_variable_spec;
use elmer_solver::{AssemblyBackend, ElmerAssembly, Perm, SolverError};

use crate::constrain::{
    add_projector_topology, explicit_periodic_values, periodic_active, set_periodic_boundaries,
    PeriodicTarget,
};
use crate::projector::Projector;
use crate::MortarError;

impl From<MortarError> for SolverError {
    fn from(e: MortarError) -> Self {
        match e {
            MortarError::Unsupported(s) => SolverError::Unsupported(s),
            e => SolverError::fatal("SetPeriodicBoundaries", e.to_string()),
        }
    }
}

/// The default assembly plus the boundary projectors of one mesh.
pub struct PeriodicAssembly {
    inner: ElmerAssembly,
    bcs: Vec<ParamMap>,
    projectors: Vec<Option<Projector>>,
    n_nodes: usize,
    /// Solver `Variable` keyword -> its node permutation, recorded by
    /// `build_perm_for` for the Dirichlet step, which only sees the solver
    /// section.
    perms: Mutex<HashMap<String, Vec<u32>>>,
    /// Variable name (lower case) -> `CalculateNodalWeights` of its
    /// `Periodic BC Coefficient`, by permutation slot.
    jump_weights: Mutex<HashMap<String, Vec<f64>>>,
}

impl PeriodicAssembly {
    /// `bcs[i]` and `projectors[i]` belong to boundary condition `i + 1`
    /// (the output of [`crate::generate_periodic_projectors`]).
    pub fn new(bcs: Vec<ParamMap>, projectors: Vec<Option<Projector>>, n_nodes: usize) -> Self {
        PeriodicAssembly {
            inner: ElmerAssembly,
            bcs,
            projectors,
            n_nodes,
            perms: Mutex::new(HashMap::new()),
            jump_weights: Mutex::new(HashMap::new()),
        }
    }

    fn bc_views(&self) -> Vec<&dyn Params> {
        self.bcs.iter().map(|b| b as &dyn Params).collect()
    }

    fn graph(
        &self,
        mesh: &dyn MeshView,
        active: &dyn Fn(ElemId) -> bool,
        reorder: &AsmPerm,
    ) -> ListMatrix {
        let mut list = list_matrix(mesh, active, reorder);
        add_projector_topology(&mut list, &reorder.perm, &self.bc_views(), &self.projectors);
        list
    }
}

/// `active(e)` from the slot's element list, as `ElmerAssembly` builds it.
fn active_mask(mesh: &dyn MeshView, active: &[ElemId]) -> Vec<bool> {
    let mut m = vec![false; mesh.n_bulk() + mesh.n_boundary()];
    for e in active {
        m[e.0 as usize] = true;
    }
    m
}

impl AssemblyBackend for PeriodicAssembly {
    /// The `Periodic BC Offset <var>` of a later `RUN` block, read where
    /// the constraint rows are built. The pairing and projectors stay (a
    /// block changing them is refused before the run).
    fn reload_boundary_conditions(&mut self, bcs: &[ParamMap]) {
        self.bcs = bcs.to_vec();
    }

    fn build_perm(&self, mesh: &dyn MeshView, active: &[ElemId], optimize_bandwidth: bool) -> Perm {
        let mut params = ParamMap::new();
        params.insert(
            "optimize bandwidth",
            elmer_core::Value::Logical(optimize_bandwidth),
        );
        self.build_perm_for(mesh, active, &params)
            .expect("build_perm without Optimize Bandwidth Use Always cannot fail")
    }

    fn build_perm_for(
        &self,
        mesh: &dyn MeshView,
        active: &[ElemId],
        params: &ParamMap,
    ) -> Result<Perm, SolverError> {
        self.build_perm_ndeg(mesh, active, params, mesh.n_nodes())
    }

    /// `CreateMatrix`'s permutation (`OptimizeBandwidth` over the graph
    /// including the projector couplings) with `SIZE(Perm) = ndeg`.
    fn build_perm_ndeg(
        &self,
        mesh: &dyn MeshView,
        active: &[ElemId],
        params: &ParamMap,
        ndeg: usize,
    ) -> Result<Perm, SolverError> {
        let m = active_mask(mesh, active);
        let act = |e: ElemId| m[e.0 as usize];
        let init = initial_permutation_ndeg(mesh, &act, ndeg);
        let list = self.graph(mesh, &act, &init);
        let opts = perm_options(params);
        let mut perm = init.perm;
        let n_slots = init.n_dofs;
        if opts.optimize_bandwidth && n_slots > 0 {
            let new_index = rcm_order(&list);
            let initial = bandwidth(&list) + 1;
            let optimized = bandwidth_reordered(&list, &new_index) + 1;
            if !(initial < optimized && !opts.use_optimized_always) {
                for p in perm.iter_mut().filter(|p| **p != NO_DOF) {
                    *p = new_index[*p as usize];
                }
            }
        }
        if let Some(v) = params.string("variable") {
            self.perms
                .lock()
                .unwrap()
                .insert(v.to_string(), perm.clone());
        }
        Ok(Perm { perm, n_slots })
    }

    fn create_matrix(
        &self,
        mesh: &dyn MeshView,
        active: &[ElemId],
        perm: &Perm,
        dofs: usize,
    ) -> CsrMatrix<f64> {
        let m = active_mask(mesh, active);
        let p = AsmPerm::from_perm(perm.perm.clone());
        let list = self.graph(mesh, &|e: ElemId| m[e.0 as usize], &p);
        elmer_assembly::initialize_matrix(&list, None, dofs)
    }

    fn add_local(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        slots: &[u32],
        local: &LocalSystem,
    ) {
        self.inner.add_local(a, rhs, slots, local);
    }

    fn apply_dirichlet(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) {
        if let Err(e) = self.try_apply_dirichlet(a, rhs, fixed, params) {
            panic!("apply_dirichlet: {e}");
        }
    }

    fn try_apply_dirichlet(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) -> Result<(), SolverError> {
        self.try_apply_dirichlet_rows(a, rhs, &[], fixed, params)
    }

    fn try_apply_dirichlet_rows(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        rows: &[elmer_solver::backend::DirectRow],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) -> Result<(), SolverError> {
        self.try_apply_dirichlet_rows_bulk(a, rhs, (None, None), rows, fixed, params)
    }

    fn try_apply_dirichlet_rows_bulk(
        &self,
        a: &mut CsrMatrix<f64>,
        rhs: &mut [f64],
        mut bulk: (Option<&mut [f64]>, Option<&mut [f64]>),
        rows: &[elmer_solver::backend::DirectRow],
        fixed: &[(u32, f64)],
        params: &ParamMap,
    ) -> Result<(), SolverError> {
        if let Some(var) = params.string("variable") {
            let spec = parse_variable_spec(var, params.integer("variable dofs"))?;
            let names = if spec.components.is_empty() {
                vec![spec.name.clone()]
            } else {
                spec.components
            };
            let bcs = self.bc_views();
            let periodic = names
                .iter()
                .any(|n| bcs.iter().any(|bc| periodic_active(*bc, n)));
            if periodic {
                let perms = self.perms.lock().unwrap();
                let perm = perms.get(var).ok_or_else(|| {
                    SolverError::fatal(
                        "SetPeriodicBoundaries",
                        format!("no permutation recorded for {var}"),
                    )
                })?;
                let n_slots = perm.iter().filter(|&&p| p != NO_DOF).count();
                if n_slots * names.len() != a.nrows {
                    return Err(SolverError::Unsupported(format!(
                        "periodic BCs on a {}-row system for {var} ({n_slots} nodes x {} dofs)",
                        a.nrows,
                        names.len()
                    )));
                }
                let weights = self.jump_weights.lock().unwrap();
                for (dof, name) in names.iter().enumerate() {
                    let t = PeriodicTarget {
                        name,
                        dof,
                        ndofs: names.len(),
                        perm,
                        jump_weights: weights.get(&name.to_ascii_lowercase()).map(Vec::as_slice),
                    };
                    set_periodic_boundaries(
                        a,
                        rhs,
                        (bulk.0.as_deref_mut(), bulk.1.as_deref_mut()),
                        &bcs,
                        &self.projectors,
                        &t,
                        self.n_nodes,
                    )?;
                }
            }
        }
        elmer_solver::backend::set_direct_rows(a, rhs, rows)?;
        self.inner.try_apply_dirichlet(a, rhs, fixed, params)
    }

    /// `Periodic BC Explicit` slave values from the field's current values.
    fn explicit_periodic_values(&self, params: &ParamMap, values: &[f64]) -> Result<Vec<(u32, f64)>, SolverError> {
        let Some(var) = params.string("variable") else { return Ok(Vec::new()) };
        let spec = parse_variable_spec(var, params.integer("variable dofs"))?;
        let names = if spec.components.is_empty() { vec![spec.name.clone()] } else { spec.components };
        let bcs = self.bc_views();
        let explicit = |n: &str| bcs.iter().any(|bc| periodic_active(*bc, n) && bc.logical("periodic bc explicit") == Some(true));
        if !names.iter().any(|n| explicit(n)) {
            return Ok(Vec::new());
        }
        // `Var % Values(NDOFs*(Perm-1)+DOF)` of the component variable,
        // which strides past it for a vector field: refused.
        if names.len() != 1 {
            return Err(SolverError::Unsupported(format!("Periodic BC Explicit on the multi-component field {var}")));
        }
        let perms = self.perms.lock().unwrap();
        let perm = perms
            .get(var)
            .ok_or_else(|| SolverError::fatal("SetPeriodicBoundariesPass1", format!("no permutation recorded for {var}")))?;
        let t = PeriodicTarget { name: &names[0], dof: 0, ndofs: 1, perm, jump_weights: None };
        Ok(explicit_periodic_values(&bcs, &self.projectors, &t, values))
    }

    /// `MakeListMatrix`'s projector couplings in a p solver's graph.
    fn add_topology(&self, list: &mut ListMatrix, reorder: &[u32]) {
        add_projector_topology(list, reorder, &self.bc_views(), &self.projectors);
    }

    /// A p solver's Perm, for its periodic rows.
    fn record_perm(&self, variable: &str, perm: &[u32]) {
        self.perms.lock().unwrap().insert(variable.to_string(), perm.to_vec());
    }

    fn set_periodic_jump_weights(&self, name: &str, weights: &[f64]) {
        self.jump_weights
            .lock()
            .unwrap()
            .insert(name.to_ascii_lowercase(), weights.to_vec());
    }

    fn nodal_periodic_projectors(&self) -> Vec<elmer_solver::backend::NodalProjectorView> {
        self.projectors
            .iter()
            .enumerate()
            .filter_map(|(i, p)| {
                let p = p.as_ref().filter(|p| !p.galerkin)?;
                Some(elmer_solver::backend::NodalProjectorView {
                    bc: i + 1,
                    inv_perm: p.inv_perm.clone(),
                    rows: p.rows.clone(),
                    cols: p.cols.clone(),
                    values: p.values.clone(),
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two bulk segments on three nodes, numbered against the node order.
    struct Line([[u32; 2]; 2]);

    impl MeshView for Line {
        fn dim(&self) -> usize {
            1
        }
        fn n_nodes(&self) -> usize {
            3
        }
        fn coord(&self, node: u32) -> [f64; 3] {
            [f64::from(node), 0.0, 0.0]
        }
        fn n_bulk(&self) -> usize {
            2
        }
        fn n_boundary(&self) -> usize {
            0
        }
        fn element(&self, e: ElemId) -> elmer_core::ElementRef<'_> {
            elmer_core::ElementRef { etype: elmer_core::ElementType(202), nodes: &self.0[e.0 as usize], tag: 1, parents: [None, None] }
        }
    }

    /// CreateMatrix (ElementUtils.F90:2178): the identity replaces the
    /// element order only when the slots fill `SIZE(Perm)`, which other
    /// solvers' edge and p dofs on the mesh enlarge.
    #[test]
    fn perm_keeps_the_element_order_below_ndeg() {
        let mesh = Line([[2, 1], [1, 0]]);
        let active = [ElemId(0), ElemId(1)];
        let mut p = ParamMap::new();
        p.insert("Optimize Bandwidth", elmer_core::Value::Logical(false));
        let b = PeriodicAssembly::new(Vec::new(), Vec::new(), 3);
        assert_eq!(b.build_perm_ndeg(&mesh, &active, &p, 3).unwrap().perm, [0, 1, 2]);
        assert_eq!(b.build_perm_for(&mesh, &active, &p).unwrap().perm, [0, 1, 2]);
        assert_eq!(b.build_perm_ndeg(&mesh, &active, &p, 5).unwrap().perm, [2, 1, 0]);
    }
}
