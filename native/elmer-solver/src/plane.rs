//! `<var> Plane` of `SetDirichletBoundaries` (BoundaryConditionUtils.F90:
//! 1505-1595, `SetRigidRows` 1883-1960): a boundary of a vector field kept
//! plane. `dim` base nodes of the boundary span it (`FindExtremumNodes`,
//! MeshBasics.F90:3281); every other node of it is tied to them, each
//! component a fixed linear combination of the base nodes' by the node's
//! position in that span, its row added to theirs with the same weights.
//! DefaultDirichletBCs does this in its whole-vector call (`DOF = -1`),
//! before the components' own.

use std::collections::BTreeMap;

use elmer_core::{CsrMatrix, ElemId, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::i2s;
use crate::follow_p::{lu_decomp, lu_solve};
use crate::solver::SolverCtx;

const CALLER: &str = "SetDirichletBoundaries";

/// `FindExtremumNodes(Mesh, CandNodes, n, Inds)`: the candidate with the
/// least `x + y + z`, then each next the candidate farthest (in its least
/// squared distance) from those chosen; the first in node order on ties.
fn extremum_nodes(coords: &[[f64; 3]], cand: &[bool], n: usize) -> Vec<Option<usize>> {
    let mut inds = vec![None; n];
    let mut set = vec![[0.0f64; 3]; n];
    let mut min = f64::MAX;
    for (i, c) in coords.iter().enumerate() {
        if !cand[i] {
            continue;
        }
        let d = c[0] + c[1] + c[2];
        if d < min {
            inds[0] = Some(i);
            min = d;
            set[0] = *c;
        }
    }
    for j in 1..n {
        let mut max = 0.0f64;
        for (i, c) in coords.iter().enumerate() {
            if !cand[i] {
                continue;
            }
            let mut min = f64::MAX;
            for s in &set[..j] {
                let d = [s[0] - c[0], s[1] - c[1], s[2] - c[2]];
                min = min.min(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            }
            if max < min {
                max = min;
                inds[j] = Some(i);
                set[j] = *c;
            }
        }
    }
    inds
}

/// `SUM(a * b)` over three components, in order.
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The weights of a node at `c` on the base nodes `base` (`SetRigidRows`).
fn weights(base: &[[f64; 3]], c: &[f64; 3]) -> Result<Vec<f64>, SolverError> {
    let dim = base.len();
    let r1 = sub(&base[1], &base[0]);
    let dc = sub(c, &base[0]);
    if dim == 2 {
        let w2 = dot(&dc, &r1) / dot(&r1, &r1);
        return Ok(vec![1.0 - w2, w2]);
    }
    let r2 = sub(&base[2], &base[0]);
    // Amat, column-major (it is symmetric).
    let mut a = [dot(&r1, &r1), dot(&r1, &r2), dot(&r1, &r2), dot(&r2, &r2)];
    let mut x = [dot(&dc, &r1), dot(&dc, &r2)];
    let mut pivot = [0usize; 2];
    if !lu_decomp(&mut a, 2, &mut pivot) {
        return Err(SolverError::fatal("LUSolve", "LU-decomposition fails"));
    }
    lu_solve(&a, 2, &mut x, &pivot);
    Ok(vec![1.0 - (x[0] + x[1]), x[0], x[1]])
}

impl SolverCtx<'_> {
    /// `<name> Plane` on the assembled system, before the Dirichlet
    /// conditions are enforced.
    pub(crate) fn plane_rows(&mut self) -> Result<(), SolverError> {
        let ix = self.slot;
        let Some(id) = self.sim.slots[ix].variable else { return Ok(()) };
        let (name, dofs) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs)
        };
        let key = format!("{name} plane");
        let model = &self.sim.model;
        if !model.boundary_conditions.iter().any(|s| s.get(&key).is_some()) {
            return Ok(());
        }
        let dim = self.mesh.dim();
        let cartesian = model
            .simulation
            .string("coordinate system")
            .is_none_or(|c| elmer_core::normalize_key(c) == "cartesian");
        if dofs < 2 || dofs < dim || !(2..=3).contains(&dim) || !cartesian {
            return Err(SolverError::Unsupported(format!(
                "{name} Plane for a field of {dofs} components in {dim} dimensions"
            )));
        }
        if self.comm.size() > 1 {
            return Err(SolverError::Unsupported(format!("{name} Plane in parallel")));
        }
        self.info(CALLER, &format!("Found BC constraint: {name} Plane"), 6);
        let nb = self.mesh.n_bulk() as u32;
        let boundary: Vec<ElemId> = (nb..nb + self.mesh.n_boundary() as u32).map(ElemId).collect();
        let bc_of = |e: ElemId| model.bc_of_tag(self.mesh.element(e).tag);
        let coords: Vec<[f64; 3]> = (0..self.mesh.n_nodes() as u32).map(|k| self.mesh.coord(k)).collect();
        let slot_of = |k: usize| self.sim.vars.by_id(id).slot(k as u32);

        let Some(sys) = self.sim.slots[ix].system.as_ref() else {
            return Err(SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"));
        };
        let n = sys.matrix.nrows;
        let mut rows: Vec<BTreeMap<u32, f64>> = (0..n)
            .map(|i| {
                (sys.matrix.row_ptr[i]..sys.matrix.row_ptr[i + 1])
                    .map(|j| (sys.matrix.col_idx[j], sys.matrix.values[j]))
                    .collect()
            })
            .collect();
        let mut b = sys.rhs.clone();

        for (i, s) in model.boundary_conditions.iter().enumerate() {
            if s.logical(&key) != Some(true) {
                continue;
            }
            let bc = i + 1;
            let mine: Vec<ElemId> = boundary.iter().copied().filter(|&e| bc_of(e) == Some(bc)).collect();
            let base: Vec<usize> = match s.get(&format!("{key} node indices")) {
                Some(Value::Integer(v)) if v.len() >= dim && v[..dim].iter().all(|&k| k >= 1) => {
                    v[..dim].iter().map(|&k| k as usize - 1).collect()
                }
                Some(_) => {
                    return Err(SolverError::Unsupported(format!("{name} Plane Node Indices other than {dim} node numbers")));
                }
                None => {
                    // The nodes of this boundary only, none shared with another.
                    let mut cand = vec![false; coords.len()];
                    for &e in &mine {
                        for &k in self.mesh.element(e).nodes {
                            cand[k as usize] = true;
                        }
                    }
                    for &e in boundary.iter().filter(|&&e| bc_of(e) != Some(bc)) {
                        for &k in self.mesh.element(e).nodes {
                            cand[k as usize] = false;
                        }
                    }
                    extremum_nodes(&coords, &cand, dim)
                        .into_iter()
                        .collect::<Option<Vec<usize>>>()
                        .ok_or_else(|| SolverError::fatal(CALLER, format!("too few nodes to span {name} Plane")))?
                }
            };
            let base_slots: Vec<usize> = base
                .iter()
                .map(|&k| slot_of(k).ok_or_else(|| SolverError::fatal(CALLER, format!("{name} Plane: a base node without a dof"))))
                .collect::<Result<_, _>>()?;
            let base_xyz: Vec<[f64; 3]> = base.iter().map(|&k| coords[k]).collect();
            let mut set = vec![false; coords.len()];
            for &k in &base {
                set[k] = true;
            }
            for &e in &mine {
                for &node in self.mesh.element(e).nodes {
                    let node = node as usize;
                    if set[node] {
                        continue;
                    }
                    set[node] = true;
                    let w = weights(&base_xyz, &coords[node])?;
                    let Some(p) = slot_of(node) else {
                        return Err(SolverError::fatal(CALLER, format!("{name} Plane: a node without a dof")));
                    };
                    for l in 0..dim {
                        let k = dofs * p + l;
                        for m in 0..dim {
                            let k0 = dofs * base_slots[m] + l;
                            b[k0] += w[m] * b[k];
                            // MoveRow(A, k, k0, w): row k0 += w row k; the
                            // last also nullifies row k.
                            let moved: Vec<(u32, f64)> = rows[k].iter().map(|(&c, &v)| (c, v)).collect();
                            for (c, v) in moved {
                                *rows[k0].entry(c).or_insert(0.0) += w[m] * v;
                            }
                            if m + 1 == dim {
                                rows[k].values_mut().for_each(|v| *v *= 0.0);
                                b[k] = 0.0;
                            }
                        }
                        for m in 0..dim {
                            let k0 = dofs * base_slots[m] + l;
                            *rows[k].entry(k0 as u32).or_insert(0.0) += -w[m];
                        }
                        *rows[k].entry(k as u32).or_insert(0.0) += 1.0;
                    }
                }
            }
            let count = set.iter().filter(|&&x| x).count();
            self.info(CALLER, &format!("Number of lumped nodes set: {}", i2s(count as i64)), 10);
        }

        let slot = &mut self.sim.slots[ix];
        let sys = slot.system.as_mut().expect("checked above");
        let old = std::mem::replace(&mut sys.matrix, to_csr(rows));
        sys.rhs = b;
        // CRS_ChangeTopology: the kept bulk values follow the new structure.
        if let Some((bulk, _)) = slot.asm.bulk.as_mut() {
            let mut moved = vec![0.0; sys.matrix.values.len()];
            for i in 0..old.nrows {
                for j in old.row_ptr[i]..old.row_ptr[i + 1] {
                    let c = old.col_idx[j];
                    let span = sys.matrix.row_ptr[i]..sys.matrix.row_ptr[i + 1];
                    let at = span.start + sys.matrix.col_idx[span].binary_search(&c).expect("structure only grows");
                    moved[at] = bulk[j];
                }
            }
            *bulk = moved;
        }
        Ok(())
    }
}

/// Rows with sorted columns as a CSR matrix with its diagonal index.
fn to_csr(rows: Vec<BTreeMap<u32, f64>>) -> CsrMatrix<f64> {
    let n = rows.len();
    let mut a = CsrMatrix { nrows: n, ncols: n, row_ptr: vec![0], col_idx: Vec::new(), values: Vec::new(), diag: None };
    let mut diag = Vec::with_capacity(n);
    for (i, r) in rows.into_iter().enumerate() {
        let mut d = None;
        for (c, v) in r {
            if c as usize == i {
                d = Some(a.values.len());
            }
            a.col_idx.push(c);
            a.values.push(v);
        }
        diag.push(d);
        a.row_ptr.push(a.values.len());
    }
    a.diag = diag.into_iter().collect();
    a
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extremum_nodes_take_the_lowest_corner_then_the_farthest() {
        let c = [[0.5, 0.5, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 1.0]];
        let cand = [true; 5];
        // (0,0) least; (1,1) farthest from it; then (1,0), first of the two
        // equally far corners.
        assert_eq!(extremum_nodes(&c, &cand, 3), vec![Some(1), Some(4), Some(2)]);
    }

    #[test]
    fn weights_reproduce_the_point_in_the_span() {
        let base = [[0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [1.0, 0.0, 1.0]];
        let p = [0.25, 0.5, 1.0];
        let w = weights(&base, &p).unwrap();
        for d in 0..3 {
            let x: f64 = (0..3).map(|m| w[m] * base[m][d]).sum();
            assert!((x - p[d]).abs() < 1e-14, "{w:?}");
        }
        let w2 = weights(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], &[0.5, 0.0, 0.0]).unwrap();
        assert_eq!(w2, vec![0.75, 0.25]);
    }
}
