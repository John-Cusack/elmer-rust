//! The model-wide state of Elmer's circuit package (CircuitUtils.F90):
//! `CircuitModel_t` per circuit solver, its `Circuit_t`s with their
//! `CircuitVariable_t`s and `Component_t`s, and the circuit rows a circuit
//! solver hands its FEM solver (`ASolver % Matrix % AddMatrix`).
//!
//! The circuit procedures (`CircuitsAndDynamicsHarmonic`, `CircuitsOutput`)
//! fill these in; the FEM solver's [`SolverCtx::default_solve`] merges the
//! `AddMatrix` into its system as `SolveWithLinearRestriction` does
//! (SolveCore.F90:5561, [`collection`]) and keeps the circuit unknowns in
//! its `Lagrange Multiplier` variable.
//!
//! [`SolverCtx::default_solve`]: crate::SolverCtx::default_solve

use std::collections::BTreeMap;

use elmer_core::{CsrMatrix, ElemId, Logger, ParamMap, Params};

use crate::fortran_fmt::i2s;

/// `Matrix % AddMatrix` (a CRS matrix and its `RHS`): rows `0..n` add to
/// the system's own rows, rows `n..` are new unknowns (the circuit
/// variables). `matrix.nrows` is `n` plus the new rows.
#[derive(Clone, Debug)]
pub struct AddMatrix {
    pub matrix: CsrMatrix<f64>,
    pub rhs: Vec<f64>,
    /// `CM % RowOwner` of the rows past the system's, in a partitioned run
    /// (`SetCircuitsParallelInfo`, CircuitUtils.F90:3037): the partition
    /// that owns each circuit unknown, every partition holding a copy.
    /// Empty in a serial run.
    pub row_owner: Vec<usize>,
}

/// `CircuitVariable_t`.
#[derive(Clone, Debug, Default)]
pub struct CircuitVariable {
    pub is_ivar: bool,
    pub is_vvar: bool,
    /// Index of the component in [`Circuit::components`] (`Cvar % Component`).
    pub component: Option<usize>,
    pub body_id: i32,
    pub dofs: usize,
    pub pdofs: usize,
    /// `ValueId`, 1-based as in Elmer: the circuit row is `nm + ValueId`.
    pub value_id: usize,
    /// `ImValueId` of a harmonic circuit (`ValueId + 1`).
    pub im_value_id: usize,
    /// `Owner`: the partition of the row.
    pub owner: i32,
    /// `SourceRe(i)`, `SourceIm(i)` of variable `i` (the only entries used).
    pub source_re: f64,
    pub source_im: f64,
}

/// `Component_t`.
#[derive(Clone, Debug, Default)]
pub struct Component {
    /// 1-based `Component <id>` section.
    pub component_id: usize,
    /// Index of `Comp % ivar` / `Comp % vvar` in [`Circuit::variables`].
    pub ivar: Option<usize>,
    pub vvar: Option<usize>,
    /// `Coil Type` (lower case), empty when not a coil.
    pub coil_type: String,
    /// `coil`, or the `Component Type` (lower case).
    pub component_type: String,
    /// `Body`, else `Master Bodies` (`GetComponentBodyIds`).
    pub body_ids: Option<Vec<i32>>,
    pub el_boundaries: Option<Vec<i32>>,
    pub i_multiplier_re: f64,
    pub i_multiplier_im: f64,
    pub voltage_factor: f64,
    pub nofturns: f64,
    pub el_area: f64,
    pub coil_thickness: f64,
    pub symmetry_coeff: f64,
    pub n_j: f64,
    pub polord: i32,
    /// `Comp % ElemIdx`: the circuit solver's active elements of the
    /// component, ascending (`BuildComponentElementLists`).
    pub elem_idx: Vec<ElemId>,
    /// `Comp % BCElemIdx`: its boundary elements, ascending.
    pub bc_elem_idx: Vec<ElemId>,
    pub resistance: f64,
    pub conductance: f64,
    pub use_coil_resistance: bool,
}

/// `Circuit_t`. The coefficient matrices are `n x n`, row-major:
/// `a[i * n + j]` is Elmer's `Circuit % A(i+1, j+1)`.
#[derive(Clone, Debug, Default)]
pub struct Circuit {
    pub n: usize,
    pub names: Vec<String>,
    pub source: Vec<String>,
    pub perm: Vec<i64>,
    pub use_perm: bool,
    pub harmonic: bool,
    pub parallel: bool,
    pub a: Vec<f64>,
    pub b: Vec<f64>,
    pub mre: Vec<f64>,
    pub mim: Vec<f64>,
    pub variables: Vec<CircuitVariable>,
    pub components: Vec<Component>,
}

/// `CircuitModel_t`: the circuits one circuit solver builds on its FEM
/// solver (`ASolver`).
#[derive(Clone, Debug, Default)]
pub struct CircuitModel {
    /// The circuit solver's 1-based id (`Ckt % SolverId`).
    pub solver_id: usize,
    /// The FEM solver's 1-based id (`Ckt % ASolver`), once built.
    pub asolver_id: Option<usize>,
    pub harmonic: bool,
    pub parallel: bool,
    /// `LagrangeMultiplierName(ASolver)`.
    pub mult_name: String,
    /// `Ckt % MatcPrefix` (`Circuit Namespace`).
    pub matc_prefix: String,
    pub circuit_tot_n: usize,
    pub circuits: Vec<Circuit>,
    /// `Ckt % BuiltNm`: the FEM matrix size the model was built for.
    pub built_nm: Option<usize>,
    /// The structure `Circuits_MatrixInit` created: per row of the
    /// `nm + circuit_tot_n` rows, its columns (0-based, sorted). `None` when
    /// it has no entries (`CM % NumberOfRows = 0`).
    pub pattern: Option<Vec<Vec<u32>>>,
}

/// The circuit models of the run, by circuit solver id
/// (`CurrentModel % CircuitModels`), and the active one
/// (`CurrentModel % CircuitModel`).
#[derive(Clone, Debug, Default)]
pub struct Circuits {
    pub models: BTreeMap<usize, CircuitModel>,
    pub active: Option<usize>,
}

impl Circuits {
    /// `GetCircuitModel(Solver)`: the solver's model, created on first use.
    pub fn get_or_create(&mut self, solver_id: usize) -> &mut CircuitModel {
        self.models.entry(solver_id).or_insert_with(|| CircuitModel { solver_id, ..Default::default() })
    }

    /// `GetCircuitModelOfASolver`: the model built on FEM solver `asolver_id`.
    pub fn of_asolver(&self, asolver_id: usize) -> Option<&CircuitModel> {
        self.models.values().find(|m| m.asolver_id == Some(asolver_id))
    }
}

/// A complex `AddToCmplxMatrixElement` target: the `nm + circuit_tot_n`
/// rows of [`CircuitModel::pattern`] with their values and the right-hand
/// side. Adding to an entry outside the structure is an error.
pub struct CircuitMatrix {
    rows: Vec<BTreeMap<u32, f64>>,
    pub rhs: Vec<f64>,
}

impl CircuitMatrix {
    /// The structure with zero values (`CM % Values = 0`, `CM % RHS = 0`).
    pub fn zeroed(pattern: &[Vec<u32>]) -> Self {
        let rows = pattern.iter().map(|cols| cols.iter().map(|&c| (c, 0.0)).collect()).collect();
        CircuitMatrix { rows, rhs: vec![0.0; pattern.len()] }
    }

    /// `AddToMatrixElement` with 1-based `row`, `col` as Elmer gives them.
    pub fn add(&mut self, row: usize, col: usize, v: f64) -> Result<(), crate::SolverError> {
        let entry = self
            .rows
            .get_mut(row.wrapping_sub(1))
            .and_then(|r| r.get_mut(&((col.wrapping_sub(1)) as u32)))
            .ok_or_else(|| {
                crate::SolverError::fatal(
                    "CircuitMatrix",
                    format!("entry ({}, {}) is not in the circuit matrix structure", i2s(row as i64), i2s(col as i64)),
                )
            })?;
        *entry += v;
        Ok(())
    }

    /// `AddToCmplxMatrixElement(CM, row, col, re, im)`: the 2x2 block
    /// `[re -im; im re]` at 1-based `(row, col)`.
    pub fn add_cmplx(&mut self, row: usize, col: usize, re: f64, im: f64) -> Result<(), crate::SolverError> {
        self.add(row, col, re)?;
        self.add(row, col + 1, -im)?;
        self.add(row + 1, col, im)?;
        self.add(row + 1, col + 1, re)
    }

    /// The CRS matrix (`MATRIX_CRS`, columns sorted) and its right-hand side.
    pub fn into_add_matrix(self) -> AddMatrix {
        let n = self.rows.len();
        let mut m = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for r in self.rows {
            for (c, v) in r {
                m.col_idx.push(c);
                m.values.push(v);
            }
            m.row_ptr.push(m.values.len());
        }
        AddMatrix { matrix: m, rhs: self.rhs, row_owner: Vec::new() }
    }
}

/// `SolveWithLinearRestriction` (SolveCore.F90:5561) with an `AddMatrix`
/// and no `ConstraintMatrix`: the collection matrix of `max(n, rows of
/// add)` rows, the `AddMatrix` put in first (:5904-5943, last row first;
/// with `Enforce Exact Dirichlet BCs`, default on, a constrained row of the
/// system takes none of it; a row without its diagonal gets a zero one,
/// and its complex partner's), then the stiffness matrix and the force
/// vector (:5948-5956). The list matrix keeps every entry it was given,
/// zeros included.
pub(crate) fn collection(
    a: &CsrMatrix<f64>,
    b: &[f64],
    add: &AddMatrix,
    fixed: &[(u32, f64)],
    p: &ParamMap,
    log: &dyn Logger,
) -> (CsrMatrix<f64>, Vec<f64>) {
    const CALLER: &str = "SolveWithLinearRestriction";
    let n = a.nrows;
    let nrows = n.max(add.matrix.nrows);
    let enforce = p.logical("enforce exact dirichlet bcs").unwrap_or(true);
    let mut constrained = vec![false; n];
    if enforce {
        for &(d, _) in fixed {
            if let Some(c) = constrained.get_mut(d as usize) {
                *c = true;
            }
        }
    }
    let complex = p.logical("linear system complex") == Some(true);
    let mut rows: Vec<BTreeMap<u32, f64>> = vec![BTreeMap::new(); nrows];
    let mut rhs = vec![0.0; nrows];
    log.info(CALLER, "Adding AddMatrix into CollectionMatrix", 12);
    log.info(
        CALLER,
        &format!(
            "Number of Rows / Nonzeros in additional matrix: {} / {}",
            i2s(add.matrix.nrows as i64),
            i2s(add.matrix.values.len() as i64)
        ),
        12,
    );
    let m = &add.matrix;
    for i in (0..m.nrows).rev() {
        if i < n && constrained[i] {
            continue;
        }
        let mut diag = false;
        for j in (m.row_ptr[i]..m.row_ptr[i + 1]).rev() {
            let col = m.col_idx[j];
            *rows[i].entry(col).or_insert(0.0) += m.values[j];
            diag |= col as usize == i;
        }
        rhs[i] += add.rhs[i];
        if !diag {
            rows[i].entry(i as u32).or_insert(0.0);
            if complex {
                // 1-based `MOD(i,2) == 0`: the partner is the row before.
                let partner = if (i + 1).is_multiple_of(2) { i - 1 } else { i + 1 };
                rows[i].entry(partner as u32).or_insert(0.0);
            }
        }
    }
    log.info(CALLER, "Finished Adding AddMatrix", 12);
    log.info(CALLER, "Adding Stiffness Matrix into CollectionMatrix", 12);
    for i in (0..n).rev() {
        for j in (a.row_ptr[i]..a.row_ptr[i + 1]).rev() {
            *rows[i].entry(a.col_idx[j]).or_insert(0.0) += a.values[j];
        }
        rhs[i] += b[i];
    }
    log.info(CALLER, "Reverting CollectionMatrix back to CRS matrix", 10);
    let mut out = CsrMatrix { nrows, ncols: nrows, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut diag = Vec::with_capacity(nrows);
    for (i, r) in rows.into_iter().enumerate() {
        let mut d = None;
        for (col, v) in r {
            if col as usize == i {
                d = Some(out.values.len());
            }
            out.col_idx.push(col);
            out.values.push(v);
        }
        diag.push(d);
        out.row_ptr.push(out.values.len());
    }
    out.diag = diag.into_iter().collect();
    log.info(CALLER, "CollectionMatrix done", 12);
    log.info(
        CALLER,
        &format!(
            "Collection matrix increased with {} rows and {} non-zeros",
            i2s((nrows - n) as i64),
            i2s(out.values.len() as i64 - a.values.len() as i64)
        ),
        8,
    );
    (out, rhs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn csr(n: usize, entries: &[(u32, u32, f64)]) -> CsrMatrix<f64> {
        let mut rows: Vec<BTreeMap<u32, f64>> = vec![BTreeMap::new(); n];
        for &(i, j, v) in entries {
            rows[i as usize].insert(j, v);
        }
        let mut m = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
        for r in rows {
            for (c, v) in r {
                m.col_idx.push(c);
                m.values.push(v);
            }
            m.row_ptr.push(m.values.len());
        }
        m
    }

    /// The circuit rows extend the system, their coupling columns land in
    /// the system's rows, a Dirichlet row takes none of the AddMatrix, and
    /// a circuit row without a diagonal gets a zero one with its partner.
    #[test]
    fn add_matrix_extends_the_system() {
        let a = csr(2, &[(0, 0, 2.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 2.0)]);
        let pattern = vec![vec![2], vec![2], vec![0, 1], vec![]];
        let mut cm = CircuitMatrix::zeroed(&pattern);
        cm.add(1, 3, 5.0).unwrap();
        cm.add(2, 3, 7.0).unwrap();
        cm.add(3, 1, 1.0).unwrap();
        cm.add(3, 2, 3.0).unwrap();
        cm.rhs[2] = 4.0;
        cm.rhs[1] = 9.0;
        assert!(cm.add(4, 4, 1.0).is_err());
        let add = cm.into_add_matrix();
        let mut p = ParamMap::new();
        p.insert("Linear System Complex", elmer_core::Value::Logical(true));
        let (c, rhs) = collection(&a, &[1.0, 1.0], &add, &[(1, 0.5)], &p, &elmer_core::NullLogger);
        assert_eq!(c.nrows, 4);
        let row = |i: usize| -> Vec<(u32, f64)> { (c.row_ptr[i]..c.row_ptr[i + 1]).map(|k| (c.col_idx[k], c.values[k])).collect() };
        assert_eq!(row(0), vec![(0, 2.0), (1, -1.0), (2, 5.0)]);
        // Row 1 is constrained: neither its coupling nor its rhs is added.
        assert_eq!(row(1), vec![(0, -1.0), (1, 2.0)]);
        // Row 2 lacks its diagonal: a zero one and the partner (row 3).
        assert_eq!(row(2), vec![(0, 1.0), (1, 3.0), (2, 0.0), (3, 0.0)]);
        // Row 3 is empty: its diagonal and its partner (row 2).
        assert_eq!(row(3), vec![(2, 0.0), (3, 0.0)]);
        assert_eq!(rhs, vec![1.0, 1.0, 4.0, 0.0]);
    }
}
