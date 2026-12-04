//! `<var> Curve` and `<var> Hinge` of `SetDirichletBoundaries`
//! (BoundaryConditionUtils.F90:1303-1500): the nodes of a boundary kept on
//! a curve `f(x) = 0` of their displaced position `x = X + u`. Each node's
//! row of its most sensitive component (or of the normal component on an
//! n-t boundary) is moved onto another component's row and replaced by the
//! linearised constraint `grad f . u = grad f . u_old - f`. `<var> Curve`
//! gives `f` (a function of the coordinates, its gradient by central
//! differences, `ListGetFunVec`); `<var> Hinge` takes the circle that
//! `CylinderFit` puts through the boundary's nodes, in 2D. DefaultDirichletBCs
//! does this in its whole-vector call (`DOF = -1`).

use std::collections::BTreeMap;

use elmer_core::{CsrMatrix, ElemId, Params, Value};
use elmer_core::params::DependentKind;

use crate::error::SolverError;
use crate::fortran_fmt::i2s;
use crate::solver::SolverCtx;

const CALLER: &str = "SetDirichletBoundaries";

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `Det3x3` (LinearAlgebra.F90:883), `a[row][col]`.
fn det3x3(a: [[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

/// `CylinderFit(Mesh, BC, bc, 2, FitParams)` (GeometryFitting.F90:68) for a
/// boundary of line elements: the axis is z, and `TangentDirections` of it
/// gives `Tangent1 = (0, -1, 0)`, `Tangent2 = (1, 0, -0)`. The extremes along
/// `Tangent1` and the node farthest from both fix the circle. Returns the
/// centre and radius.
pub(crate) fn circle_fit_2d(x: &[[f64; 3]], active: &[bool]) -> Result<([f64; 2], f64), SolverError> {
    let (t1, t2, axis) = ([0.0, -1.0, 0.0], [1.0, 0.0, -0.0], [0.0, 0.0, 1.0]);
    let (mut min_d, mut max_d) = (f64::MAX, -f64::MAX);
    let mut ind = [0usize; 3];
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let d1 = dot(t1, *p);
        if d1 < min_d {
            min_d = d1;
            ind[0] = i;
        }
        if d1 > max_d {
            max_d = d1;
            ind[1] = i;
        }
    }
    let mut cc = [[0.0f64; 3]; 3];
    for j in 0..2 {
        let p = x[ind[j]];
        cc[j] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    }
    let mut maxdist = 0.0;
    for (i, p) in x.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let mut mind = f64::MAX;
        for c in cc.iter().take(2) {
            let (d1, d2) = (dot(t1, *p), dot(t2, *p));
            mind = mind.min((d1 - c[0]).powi(2) + (d2 - c[1]).powi(2));
        }
        if maxdist < mind {
            maxdist = mind;
            ind[2] = i;
        }
    }
    let p = x[ind[2]];
    cc[2] = [dot(t1, p), dot(t2, p), dot(axis, p)];
    let sq = |k: usize| cc[k][0].powi(2) + cc[k][1].powi(2);
    let m11 = det3x3(std::array::from_fn(|k| [cc[k][0], cc[k][1], 1.0]));
    let m12 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][1], 1.0]));
    let m13 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], 1.0]));
    let m14 = det3x3(std::array::from_fn(|k| [sq(k), cc[k][0], cc[k][1]]));
    if m11.abs() < f64::EPSILON {
        return Err(SolverError::fatal("CylinderFit", "Points cannot be an a circle"));
    }
    let x0 = 0.5 * m12 / m11;
    let y0 = -0.5 * m13 / m11;
    let rad = (x0.powi(2) + y0.powi(2) + m14 / m11).sqrt();
    // `Coord = x0 Tangent1 + y0 Tangent2`.
    let c: [f64; 3] = std::array::from_fn(|a| x0 * t1[a] + y0 * t2[a]);
    Ok(([c[0], c[1]], rad))
}

/// `ListGetFunVec(List, Name, x, dofs, DfDx = ..)` (Lists.F90:6090) of a
/// `Real MATC` entry: `f(x)` with `tx = x`, then for each `i` the central
/// difference with `eps = 1e-6`, setting only `tx(i-1)` each time, so the
/// earlier components stay at their `+ eps` values, as MATC's `tx` does.
fn fun_vec(matc: &dyn elmer_expr::MatcEngine, expr: &str, x: &[f64]) -> Result<(f64, Vec<f64>), SolverError> {
    let eval = |t: &[f64]| -> Result<f64, SolverError> {
        matc.eval(expr, t)
            .map_err(|e| SolverError::fatal("ListGetFunVec", e))?
            .first()
            .copied()
            .ok_or_else(|| SolverError::fatal("ListGetFunVec", "MATC gave no value"))
    };
    let f = eval(x)?;
    let eps = 1.0e-6;
    let mut tx = x.to_vec();
    let mut dfdx = vec![0.0; x.len()];
    for i in 0..x.len() {
        tx[i] = x[i] - eps;
        let f1 = eval(&tx)?;
        tx[i] = x[i] + eps;
        let f2 = eval(&tx)?;
        dfdx[i] = (f2 - f1) / (2.0 * eps);
    }
    Ok((f, dfdx))
}

/// `SIGN(1.0_dp, x)`: the sign bit of `x`.
fn sign1(x: f64) -> f64 {
    1.0f64.copysign(x)
}

impl SolverCtx<'_> {
    /// `<name> Curve` and `<name> Hinge` on the assembled system, before
    /// the Dirichlet conditions are enforced.
    pub(crate) fn curve_rows(&mut self) -> Result<(), SolverError> {
        let ix = self.slot;
        let Some(id) = self.sim.slots[ix].variable else { return Ok(()) };
        let (name, var_dofs) = {
            let v = self.sim.vars.by_id(id);
            (v.name.clone(), v.dofs)
        };
        let (curve_key, hinge_key) = (format!("{name} curve"), format!("{name} hinge"));
        let model = &self.sim.model;
        let any_curve = model.boundary_conditions.iter().any(|s| s.get(&curve_key).is_some());
        let any_hinge = model.boundary_conditions.iter().any(|s| s.logical(&hinge_key) == Some(true));
        if !any_curve && !any_hinge {
            return Ok(());
        }
        if var_dofs < 2 {
            return Err(SolverError::fatal(CALLER, "Curve constraint only makes sense for vector fields!"));
        }
        if any_curve {
            self.info(CALLER, &format!("Found BC constraint for curve: {name} Curve"), 6);
            self.info(CALLER, &format!("Found BC constraint for hinge: {name} Hinge"), 6);
        }
        let cartesian = model
            .simulation
            .string("coordinate system")
            .is_none_or(|c| elmer_core::normalize_key(c).starts_with("cartesian"));
        let dim = self.mesh.dim();
        if !cartesian || !(2..=3).contains(&dim) {
            return Err(SolverError::Unsupported(format!("{name} Curve / Hinge outside 2D or 3D Cartesian coordinates")));
        }
        if any_hinge && dim != 2 {
            return Err(SolverError::Unsupported(format!("{name} Hinge in 3D (CylinderFit of a surface)")));
        }
        if self.comm.size() > 1 {
            return Err(SolverError::Unsupported(format!("{name} Curve / Hinge in parallel")));
        }
        let mut dofs = dim.min(var_dofs);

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

        let coords: Vec<[f64; 3]> = (0..self.mesh.n_nodes() as u32).map(|k| self.mesh.coord(k)).collect();
        let nb = self.mesh.n_bulk() as u32;
        let boundary: Vec<ElemId> = (nb..nb + self.mesh.n_boundary() as u32).map(ElemId).collect();
        let bc_of = |e: ElemId| model.bc_of_tag(self.mesh.element(e).tag);
        let var = self.sim.vars.by_id(id);
        let nt = self.sim.slots[ix].nt.as_ref();
        let matc = self.sim.backends.matc.as_deref();
        let mut done = vec![false; coords.len()];

        for (i, s) in model.boundary_conditions.iter().enumerate() {
            let bc = i + 1;
            let hinge = any_hinge && s.logical(&hinge_key) == Some(true);
            let mine: Vec<ElemId> = boundary.iter().copied().filter(|&e| bc_of(e) == Some(bc)).collect();
            let fit = if hinge {
                let (c, r) = match (s.get("cylinder center"), s.real("cylinder radius")) {
                    (Some(Value::Real { data, .. }), Some(r)) if data.len() >= 2 => ([data[0], data[1]], r),
                    _ => {
                        let mut active = vec![false; coords.len()];
                        for &e in &mine {
                            for &k in self.mesh.element(e).nodes {
                                active[k as usize] = true;
                            }
                        }
                        circle_fit_2d(&coords, &active)?
                    }
                };
                Some((c, r))
            } else {
                if s.get(&curve_key).is_none() {
                    continue;
                }
                None
            };
            let expr = if hinge {
                None
            } else {
                match s.get(&curve_key) {
                    Some(Value::Dependent(d)) => match &d.kind {
                        DependentKind::Matc(e) => Some(e.clone()),
                        _ => return Err(SolverError::Unsupported(format!("{name} Curve other than a MATC function"))),
                    },
                    _ => return Err(SolverError::Unsupported(format!("{name} Curve other than a MATC function"))),
                }
            };
            let mut comps = [0usize; 3];
            match s.get(&format!("{curve_key} components")) {
                Some(Value::Integer(g)) => {
                    dofs = dofs.min(g.len());
                    for (c, &v) in comps.iter_mut().zip(g.iter()).take(dofs) {
                        if v < 1 || v as usize > dofs.max(dim) {
                            return Err(SolverError::fatal(CALLER, format!("{name} Curve Components: component {v}")));
                        }
                        *c = v as usize;
                    }
                }
                _ => {
                    for (c, k) in comps.iter_mut().zip(1..=dofs) {
                        *c = k;
                    }
                }
            }
            for &e in &mine {
                for &node in self.mesh.element(e).nodes {
                    let j = node as usize;
                    if done[j] {
                        continue;
                    }
                    done[j] = true;
                    let Some(k) = var.slot(node) else { continue };
                    let l = var_dofs * k;
                    let mut d = [0.0f64; 3];
                    d[..dofs].copy_from_slice(&var.values[l..l + dofs]);
                    let mut x = [coords[j][0] + d[0], coords[j][1] + d[1], coords[j][2] + d[2]];
                    let (f, mut dfdx) = match fit {
                        Some((c, r)) => {
                            x[0] -= c[0];
                            x[1] -= c[1];
                            let f = x[0].powi(2) + x[1].powi(2) - r.powi(2);
                            (f, [2.0 * x[0], 2.0 * x[1], 0.0])
                        }
                        None => {
                            let m = matc.ok_or_else(|| SolverError::NotWired("MATC for a Curve function".into()))?;
                            let (f, g) = fun_vec(m, expr.as_deref().expect("a curve"), &x[..dofs])?;
                            let mut dfdx = [0.0; 3];
                            dfdx[..dofs].copy_from_slice(&g);
                            (f, dfdx)
                        }
                    };
                    let m = nt.map_or(0, |nt| nt.reorder.get(j).copied().unwrap_or(0));
                    let (c1, c2, coeff) = if m == 0 {
                        // The component the curve is most sensitive to takes
                        // the constraint; the next one in order its row.
                        let mut c1 = comps[0];
                        for &c in &comps[1..dofs] {
                            if dfdx[c - 1].abs() > dfdx[c1 - 1].abs() {
                                c1 = c;
                            }
                        }
                        let c2 = comps[..dofs].iter().copied().find(|&c| c != c1).expect("two components");
                        let a11 = rows[l + c1 - 1].get(&((l + c1 - 1) as u32)).copied().unwrap_or(0.0);
                        let a22 = rows[l + c2 - 1].get(&((l + c2 - 1) as u32)).copied().unwrap_or(0.0);
                        let coeff = -sign1(a11) * sign1(a22) * sign1(dfdx[c1 - 1]) * sign1(dfdx[c2 - 1]);
                        (c1, c2, coeff)
                    } else {
                        (1, 2, 1.0)
                    };
                    let (r1, r2) = (l + c1 - 1, l + c2 - 1);
                    // MoveRow(A, r1, r2, Coeff): row r2 += Coeff row r1,
                    // row r1 nullified.
                    let moved: Vec<(u32, f64)> = rows[r1].iter().map(|(&c, &v)| (c, v)).collect();
                    for (c, v) in moved {
                        *rows[r2].entry(c).or_insert(0.0) += coeff * v;
                    }
                    rows[r1].values_mut().for_each(|v| *v *= 0.0);
                    b[r2] += coeff * b[r1];
                    b[r1] = -f;
                    b[r1] = b[r1] + dfdx[0] * d[0] + dfdx[1] * d[1];
                    if dofs == 3 {
                        b[r1] += dfdx[2] * d[2];
                    }
                    if m > 0 {
                        dfdx = nt.expect("n-t node").rotate_vector(dfdx, node, dim);
                    }
                    *rows[r1].entry(l as u32).or_insert(0.0) += dfdx[0];
                    *rows[r1].entry(l as u32 + 1).or_insert(0.0) += dfdx[1];
                    if dofs == 3 {
                        *rows[r1].entry(l as u32 + 2).or_insert(0.0) += dfdx[2];
                    }
                }
            }
        }
        let count = done.iter().filter(|&&x| x).count();
        self.info(CALLER, &format!("Number of curved nodes set: {}", i2s(count as i64)), 10);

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
    fn circle_through_the_boundary_nodes() {
        let pts: Vec<[f64; 3]> = (0..8)
            .map(|k| {
                let a = k as f64 * std::f64::consts::PI / 4.0;
                [1.0 + 0.5 * a.cos(), 1.0 + 0.5 * a.sin(), 0.0]
            })
            .collect();
        let (c, r) = circle_fit_2d(&pts, &[true; 8]).unwrap();
        assert!((c[0] - 1.0).abs() < 1e-12 && (c[1] - 1.0).abs() < 1e-12 && (r - 0.5).abs() < 1e-12, "{c:?} {r}");
    }

    struct Quad;
    impl elmer_expr::MatcEngine for Quad {
        // f = tx(0)^2 + 3 tx(1)
        fn eval(&self, _expr: &str, args: &[f64]) -> Result<Vec<f64>, String> {
            Ok(vec![args[0] * args[0] + 3.0 * args[1]])
        }
    }

    #[test]
    fn central_differences_keep_the_earlier_components_shifted() {
        let (f, g) = fun_vec(&Quad, "", &[2.0, 1.0]).unwrap();
        assert_eq!(f, 7.0);
        assert!((g[0] - 4.0).abs() < 1e-8 && (g[1] - 3.0).abs() < 1e-8, "{g:?}");
    }
}
