//! `<var> Curve` and `<var> Hinge` of `SetDirichletBoundaries`
//! (BoundaryConditionUtils.F90:1304-1503): the nodes of such a boundary
//! of a vector field are kept on a curve `f(x + d) = 0`, linearized at the
//! current displacement `d`. At each node the row of its most sensitive
//! component `c1` is moved onto the next one `c2` (`MoveRow`) and becomes
//! `grad f . u = grad f . d - f`. `<var> Curve` gives `f` as a function of
//! the displaced coordinates; `<var> Hinge` takes the circle (2D) or
//! cylinder (3D) `CylinderFit` fits to the boundary. DefaultDirichletBCs
//! does this in its whole-vector call (`DOF = -1`), before the components'
//! own.
//!
//! Refused: `<var> Curve Components`, a curve that is not a MATC function
//! of the coordinates, parallel runs, and a 3D hinge without `Cylinder
//! Normal` (the axis fit of CylinderFit).

use elmer_core::{CsrMatrix, DependentKind, ElemId, Params, Value};

use crate::error::SolverError;
use crate::fortran_fmt::i2s;
use crate::geometry_fit::{fit_circle, Serial};
use crate::solver::SolverCtx;

const CALLER: &str = "SetDirichletBoundaries";

/// `GetMatrixElement(A, i, j)`: 0 where `A` has no entry.
fn matrix_element(a: &CsrMatrix<f64>, i: usize, j: usize) -> f64 {
    (a.row_ptr[i]..a.row_ptr[i + 1]).find(|&l| a.col_idx[l] as usize == j).map_or(0.0, |l| a.values[l])
}

/// `CRS_AddToMatrixElement(A, i, j, v)` on an existing entry. The Fortran
/// turns the matrix into a list matrix for a missing one; that is refused.
fn add_to_element(a: &mut CsrMatrix<f64>, i: usize, j: usize, v: f64) -> Result<(), SolverError> {
    let l = (a.row_ptr[i]..a.row_ptr[i + 1])
        .find(|&l| a.col_idx[l] as usize == j)
        .ok_or_else(|| SolverError::Unsupported(format!("curve constraint: no matrix entry ({}, {})", i + 1, j + 1)))?;
    a.values[l] += v;
    Ok(())
}

/// `CRS_MoveRow(A, n1, n2, Coeff)` (CRSMatrix.F90:648): every entry of row
/// `n1` above `TINY` is added, times `coeff`, to row `n2` and set to
/// `0 * val`.
fn move_row(a: &mut CsrMatrix<f64>, n1: usize, n2: usize, coeff: f64) -> Result<(), SolverError> {
    for l in a.row_ptr[n1]..a.row_ptr[n1 + 1] {
        let val = a.values[l];
        if val.abs() > f64::MIN_POSITIVE {
            a.values[l] = 0.0 * val;
            let j = a.col_idx[l] as usize;
            add_to_element(a, n2, j, coeff * val)?;
        }
    }
    Ok(())
}

/// `SIGN(1.0_dp, x)`, with the sign of a signed zero.
fn sign1(x: f64) -> f64 {
    1.0f64.copysign(x)
}

impl SolverCtx<'_> {
    /// `ListGetFunVec(List, Name, x, dofs, dFdx = dfdx)` (Lists.F90:6090) of
    /// a `Variable ... Real MATC` value: `tx` set to `x`, and the central
    /// differences with `eps = 1e-6`, each setting only `tx(i-1)`, so the
    /// components before `i` keep their `+ eps` (the Fortran does not put
    /// them back).
    fn fun_vec(&self, key: &str, v: &Value, x: &[f64], dfdx: &mut [f64]) -> Result<f64, SolverError> {
        let expr = match v {
            Value::Dependent(d) => match &d.kind {
                DependentKind::Matc(e) => e,
                _ => return Err(SolverError::Unsupported(format!("{key} other than a MATC function"))),
            },
            _ => return Err(SolverError::fatal("ListGetFunVec", "LIST_TYPE not implemented!")),
        };
        let matc = self.sim.backends.matc.as_deref().ok_or_else(|| SolverError::NotWired("MATC engine".into()))?;
        let first = |r: Result<Vec<f64>, String>| -> Result<f64, SolverError> {
            r.map_err(|m| SolverError::fatal("ListGetFunVec", m))?
                .first()
                .copied()
                .ok_or_else(|| SolverError::fatal("ListGetFunVec", format!("no value from {expr}")))
        };
        let f = first(matc.eval(expr, x))?;
        let xeps = 1.0e-6;
        for (i, d) in dfdx.iter_mut().enumerate().take(x.len()) {
            let var = format!("tx({i})");
            let f1 = first(matc.eval_with(&var, expr, &[x[i] - xeps]))?;
            let f2 = first(matc.eval_with(&var, expr, &[x[i] + xeps]))?;
            *d = (f2 - f1) / (2.0 * xeps);
        }
        Ok(f)
    }

    /// `CylinderFit(Mesh, ValueList, bc, dim, FitParams)` in BC mode: the
    /// circle's centre and radius (2D), or the cylinder's centre, axis and
    /// radius (3D), as `FitParams`. A fit is kept in the BC (`Cylinder
    /// Center`, `Cylinder Radius`) so the later calls reuse it.
    fn hinge_fit(&mut self, bc: usize, dim: usize, elems: &[ElemId]) -> Result<[f64; 7], SolverError> {
        let Some(&e0) = elems.first() else {
            return Err(SolverError::Unsupported(format!("Boundary Condition {bc}: a hinge without boundary elements")));
        };
        let cdim = if self.mesh.element(e0).etype.0 < 300 { 2 } else { 3 };
        if cdim != dim {
            return Err(SolverError::Unsupported(format!(
                "Boundary Condition {bc}: a hinge of {cdim}D boundary elements in {dim} dimensions"
            )));
        }
        let params = &self.sim.model.boundary_conditions[bc - 1];
        let reals = |k: &str| match params.get(k) {
            Some(Value::Real { data, .. }) => Some(data.clone()),
            _ => None,
        };
        let normal = if cdim == 2 {
            Some([0.0, 0.0, 1.0])
        } else {
            match reals("cylinder normal") {
                Some(v) if v.len() >= 3 => Some([v[0], v[1], v[2]]),
                Some(_) => return Err(SolverError::Unsupported("Cylinder Normal of fewer than 3 components".into())),
                None => None,
            }
        };
        let Some(normal) = normal else {
            return Err(SolverError::Unsupported(format!(
                "Boundary Condition {bc}: a hinge without Cylinder Normal (the axis fit of CylinderFit)"
            )));
        };
        let center = match reals("cylinder center") {
            Some(v) if v.len() >= cdim => Some(v),
            Some(_) => return Err(SolverError::Unsupported(format!("Cylinder Center of fewer than {cdim} components"))),
            None => None,
        };
        let radius = params.real("cylinder radius");
        let mut fit = [0.0; 7];
        let (c, rad) = match (center, radius) {
            (Some(c), Some(r)) => {
                self.info("CylinderFit", "Using cylinder parameters from list", 25);
                let mut cc = [0.0; 3];
                cc[..cdim].copy_from_slice(&c[..cdim]);
                (cc, r)
            }
            _ => {
                let mut active = vec![false; self.mesh.n_nodes()];
                for &e in elems {
                    for &k in self.mesh.element(e).nodes {
                        active[k as usize] = true;
                    }
                }
                let x: Vec<[f64; 3]> = (0..self.mesh.n_nodes() as u32).map(|k| self.mesh.coord(k)).collect();
                let (c, rad) = fit_circle(&x, &active, normal, &Serial)?;
                let bcp = &mut self.sim.model.boundary_conditions[bc - 1];
                bcp.insert("Cylinder Center", Value::Real { rows: 3, cols: 1, data: c.to_vec() });
                bcp.insert("Cylinder Radius", Value::real(rad));
                (c, rad)
            }
        };
        if cdim == 2 {
            fit[..2].copy_from_slice(&c[..2]);
            fit[2] = rad;
        } else {
            fit[..3].copy_from_slice(&c);
            fit[3..6].copy_from_slice(&normal);
            fit[6] = rad;
        }
        Ok(fit)
    }

    /// `<name> Curve` and `<name> Hinge` on the assembled system, before
    /// the Dirichlet conditions are enforced.
    pub(crate) fn curve_rows(&mut self) -> Result<(), SolverError> {
        let ix = self.slot;
        let Some(id) = self.sim.slots[ix].variable else { return Ok(()) };
        let (name, var_dofs) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs)
        };
        let key = elmer_core::normalize_key(&format!("{name} curve"));
        let hinge_key = elmer_core::normalize_key(&format!("{name} hinge"));
        let bcs = &self.sim.model.boundary_conditions;
        let any_single = bcs.iter().any(|s| s.get(&key).is_some());
        let any_hinge = bcs.iter().any(|s| s.logical(&hinge_key) == Some(true));
        if !any_single && !any_hinge {
            return Ok(());
        }
        if any_single {
            self.info(CALLER, &format!("Found BC constraint for curve: {name} Curve"), 6);
            // As the Fortran: the hinge message goes with the curve too.
            self.info(CALLER, &format!("Found BC constraint for hinge: {name} Hinge"), 6);
        }
        if self.comm.size() > 1 {
            return Err(SolverError::Unsupported(format!("{name} Curve or Hinge in parallel")));
        }
        if bcs.iter().any(|s| s.get(&format!("{key} components")).is_some()) {
            return Err(SolverError::Unsupported(format!("{name} Curve Components")));
        }
        let dim = self.mesh.dim();
        let dofs = dim.min(var_dofs);
        if dofs < 2 {
            return Err(SolverError::fatal(CALLER, "Curve constraint only makes sense for vector fields!"));
        }
        if self.sim.slots[ix].system.is_none() {
            return Err(SolverError::fatal("DefaultDirichletBCs", "call default_initialize first"));
        }
        let nb = self.mesh.n_bulk() as u32;
        let boundary: Vec<ElemId> = (nb..nb + self.mesh.n_boundary() as u32).map(ElemId).collect();
        let mut done = vec![false; self.mesh.n_nodes()];
        let nbc = self.sim.model.boundary_conditions.len();
        for bc in 1..=nbc {
            let s = &self.sim.model.boundary_conditions[bc - 1];
            let hinge = any_hinge && s.logical(&hinge_key) == Some(true);
            let curve = s.get(&key).cloned();
            if !hinge && curve.is_none() {
                continue;
            }
            let model = &self.sim.model;
            let mine: Vec<ElemId> =
                boundary.iter().copied().filter(|&e| model.bc_of_tag(self.mesh.element(e).tag) == Some(bc)).collect();
            let (cfit, tan) = if hinge {
                let cfit = self.hinge_fit(bc, dim, &mine)?;
                let tan = (dim == 3).then(|| crate::nt::tangent_directions([cfit[3], cfit[4], cfit[5]]));
                (cfit, tan)
            } else {
                ([0.0; 7], None)
            };
            let comps: Vec<usize> = (1..=dofs).collect();
            for &e in &mine {
                for &j in self.mesh.element(e).nodes {
                    let j = j as usize;
                    if done[j] {
                        continue;
                    }
                    done[j] = true;
                    let v = self.sim.vars.by_id(id);
                    let Some(k) = v.slot(j as u32) else { continue };
                    let l = var_dofs * k;
                    let mut d = [0.0; 3];
                    d[..dofs].copy_from_slice(&v.values[l..l + dofs]);
                    let c = self.mesh.coord(j as u32);
                    let mut x = [c[0] + d[0], c[1] + d[1], c[2] + d[2]];
                    let mut dfdx = [0.0; 3];
                    let f = if hinge {
                        if dim == 2 {
                            x[0] -= cfit[0];
                            x[1] -= cfit[1];
                            dfdx[0] = 2.0 * x[0];
                            dfdx[1] = 2.0 * x[1];
                            x[0] * x[0] + x[1] * x[1] - cfit[2] * cfit[2]
                        } else {
                            let (t1, t2) = tan.expect("3D hinge");
                            for a in 0..3 {
                                x[a] -= cfit[a];
                            }
                            let xt1 = x[0] * t1[0] + x[1] * t1[1] + x[2] * t1[2];
                            let xt2 = x[0] * t2[0] + x[1] * t2[1] + x[2] * t2[2];
                            for a in 0..3 {
                                dfdx[a] = 2.0 * xt1 * t1[a] + 2.0 * xt2 * t2[a];
                            }
                            xt1 * xt1 + xt2 * xt2 - cfit[6] * cfit[6]
                        }
                    } else {
                        let val = curve.as_ref().expect("curve or hinge");
                        self.fun_vec(&key, val, &x[..dofs], &mut dfdx[..dofs])?
                    };
                    // An n-t node (`NT % BoundaryReorder(j) > 0`).
                    let nt = self.sim.slots[ix].nt.as_ref().filter(|n| !n.normals.is_empty());
                    let m = nt.map_or(0, |n| n.reorder.get(j).copied().unwrap_or(0));
                    let sys = self.sim.slots[ix].system.as_mut().expect("checked above");
                    let (c1, c2, coeff) = if m == 0 {
                        // The most sensitive component carries the constraint.
                        let mut c1 = comps[0];
                        for &ci in &comps[1..dofs] {
                            if dfdx[ci - 1].abs() > dfdx[c1 - 1].abs() {
                                c1 = ci;
                            }
                        }
                        let c2 = *comps.iter().find(|&&ci| ci != c1).expect("two components");
                        let a11 = matrix_element(&sys.matrix, l + c1 - 1, l + c1 - 1);
                        let a22 = matrix_element(&sys.matrix, l + c2 - 1, l + c2 - 1);
                        let coeff = -sign1(a11) * sign1(a22) * sign1(dfdx[c1 - 1]) * sign1(dfdx[c2 - 1]);
                        (c1, c2, coeff)
                    } else {
                        (1, 2, 1.0)
                    };
                    let (r1, r2) = (l + c1 - 1, l + c2 - 1);
                    move_row(&mut sys.matrix, r1, r2, coeff)?;
                    sys.rhs[r2] += coeff * sys.rhs[r1];
                    // `b = -f`, then `b = b + DfDx(1)*d(1) + DfDx(2)*d(2)`.
                    let mut b = -f + dfdx[0] * d[0] + dfdx[1] * d[1];
                    if dofs == 3 {
                        b += dfdx[2] * d[2];
                    }
                    sys.rhs[r1] = b;
                    if m > 0 {
                        let nt = self.sim.slots[ix].nt.as_ref().expect("n-t node");
                        dfdx = nt.rotate_vector(dfdx, j as u32, dim);
                    }
                    let sys = self.sim.slots[ix].system.as_mut().expect("checked above");
                    add_to_element(&mut sys.matrix, r1, l, dfdx[0])?;
                    add_to_element(&mut sys.matrix, r1, l + 1, dfdx[1])?;
                    if dofs == 3 {
                        add_to_element(&mut sys.matrix, r1, l + 2, dfdx[2])?;
                    }
                }
            }
        }
        let n = done.iter().filter(|&&x| x).count();
        self.info(CALLER, &format!("Number of curved nodes set: {}", i2s(n as i64)), 10);
        Ok(())
    }

    /// Refuses `<name> Curve` and `<name> Hinge` for a solver that takes
    /// the Dirichlet values to apply them itself: they change the rows of
    /// the system, which only [`default_dirichlet`](Self::default_dirichlet)
    /// does.
    pub(crate) fn refuse_curve_rows(&self) -> Result<(), SolverError> {
        let Some(id) = self.sim.slots[self.slot].variable else { return Ok(()) };
        let name = elmer_core::normalize_key(&self.sim.vars.by_id(id).name);
        for suffix in ["curve", "hinge"] {
            let key = format!("{name} {suffix}");
            if self.sim.model.boundary_conditions.iter().any(|s| s.get(&key).is_some()) {
                return Err(SolverError::Unsupported(format!("{key} outside DefaultDirichletBCs")));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// [[1, 2, 0], [0, 3, 4], [5, 0, 6]] with every row's diagonal stored.
    fn mat() -> CsrMatrix<f64> {
        CsrMatrix {
            nrows: 3,
            ncols: 3,
            row_ptr: vec![0, 2, 4, 6],
            col_idx: vec![0, 1, 1, 2, 0, 2],
            values: vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            diag: None,
        }
    }

    #[test]
    fn a_missing_entry_reads_as_zero_and_is_refused_on_add() {
        let mut a = mat();
        assert_eq!(matrix_element(&a, 0, 1), 2.0);
        assert_eq!(matrix_element(&a, 0, 2), 0.0);
        add_to_element(&mut a, 1, 2, 0.5).unwrap();
        assert_eq!(matrix_element(&a, 1, 2), 4.5);
        assert!(add_to_element(&mut a, 0, 2, 1.0).is_err());
    }

    #[test]
    fn move_row_adds_the_scaled_row_and_zeroes_it() {
        // Row 1 onto row 2 needs (2, 1), which is missing: refused.
        assert!(move_row(&mut mat(), 1, 2, 1.0).is_err());
        // Row 0 onto row 1: only the entry above TINY moves.
        let mut b = mat();
        b.values[0] = 0.0;
        b.col_idx[0] = 1;
        b.col_idx[1] = 2;
        b.values[1] = 2.0;
        // Row 0 is now (0, 1) = 0, (0, 2) = 2 and row 1 holds (1, 1), (1, 2).
        move_row(&mut b, 0, 1, -0.5).unwrap();
        assert_eq!(matrix_element(&b, 0, 2), 0.0);
        assert_eq!(matrix_element(&b, 1, 1), 3.0);
        assert_eq!(matrix_element(&b, 1, 2), 3.0);
        // A zeroed negative entry keeps its sign, as `0 * val` does.
        let mut c = mat();
        c.values[1] = -2.0;
        c.col_idx[0] = 1;
        c.col_idx[1] = 2;
        c.values[0] = 0.0;
        move_row(&mut c, 0, 1, 1.0).unwrap();
        assert!(c.values[1] == 0.0 && c.values[1].is_sign_negative());
        assert_eq!(matrix_element(&c, 1, 2), 2.0);
    }

    #[test]
    fn sign1_follows_the_sign_bit() {
        assert_eq!(sign1(3.0), 1.0);
        assert_eq!(sign1(-1e-300), -1.0);
        assert_eq!(sign1(0.0), 1.0);
        assert_eq!(sign1(-0.0), -1.0);
    }
}
