//! `UpdateDependentComponents` (LumpingUtils.F90:759): after a solver with
//! `Update Components`, each listed `Component` section's `Operator k` on
//! its `Variable k` is reduced over the component's `Master Bodies` (or
//! `Master Boundaries`), with `ComponentNodalReduction` and
//! `ComponentIntegralReduction`, and saved as `res: ...` keywords in the
//! component section and in the Simulation. Refused: the `force`, `moment`
//! and `torque` operators and elemental (DG) variables.
//!
//! In parallel the nodal reductions visit the nodes this rank owns and the
//! sums, minima and maxima are then reduced over the ranks
//! (`ParallelReduction`), as are the integrals.

use elmer_core::{Communicator, ElemId, FieldKind, Logger, MeshView, Params, Value};

use crate::error::SolverError;
use crate::expr::SimFields;
use crate::sim::Simulation;
use crate::variable::{VarHandle, Variable, VariableStore};


const CALLER: &str = "UpdateDependentComponents";

/// `VariableGet(Mesh % Variables, name)` of a component's field: a
/// variable, or one component of a multi-dof one (`Flow Solution Loads 1`),
/// which Elmer adds as a 1-dof variable over the same Perm
/// (`ComponentName`, MainUtils.F90:2366-2373).
struct CompVar<'a> {
    v: &'a Variable,
    comp: Option<usize>,
}

fn comp_var<'a>(vars: &'a VariableStore, name: &str) -> Option<CompVar<'a>> {
    Some(match vars.resolve(name)? {
        VarHandle::Primary(id) => CompVar { v: vars.by_id(id), comp: None },
        VarHandle::Component { parent, component } => CompVar { v: vars.by_id(parent), comp: Some(component) },
    })
}

impl CompVar<'_> {
    fn dofs(&self) -> usize {
        if self.comp.is_some() {
            1
        } else {
            self.v.dofs
        }
    }

    /// Dof `k` (0-based) at Perm slot `slot`.
    fn at(&self, slot: usize, k: usize) -> f64 {
        self.v.values[self.v.dofs * slot + self.comp.unwrap_or(k)]
    }
}

/// The master entities of a component: `(ids, boundary mode)`.
fn masters(comp: &elmer_core::ParamMap) -> Option<(Vec<i32>, bool)> {
    if let Some(Value::Integer(v)) = comp.get("master bodies") {
        return Some((v.clone(), false));
    }
    if let Some(Value::Integer(v)) = comp.get("master boundaries") {
        return Some((v.clone(), true));
    }
    None
}

impl Simulation {
    /// Whether element `e` belongs to the component's master entities.
    fn in_component(&self, mesh: &dyn MeshView, e: ElemId, ids: &[i32], bc_mode: bool) -> bool {
        let tag = mesh.element(e).tag;
        if bc_mode {
            // Element % BoundaryInfo % Constraint: the boundary condition.
            self.model.bc_of_tag(tag).is_some_and(|b| ids.contains(&(b as i32)))
        } else {
            self.model.body_of_tag(tag).is_some_and(|b| ids.contains(&(b as i32)))
        }
    }

    fn elements(&self, mesh: &dyn MeshView, bc_mode: bool) -> std::ops::Range<u32> {
        let nb = mesh.n_bulk() as u32;
        if bc_mode {
            nb..nb + mesh.n_boundary() as u32
        } else {
            0..nb
        }
    }

    /// `ComponentNodalReduction`.
    fn component_nodal_reduction(
        &self,
        mesh: &dyn MeshView,
        comp: &elmer_core::ParamMap,
        var: &str,
        oper: &str,
        comm: &dyn Communicator,
    ) -> Result<f64, SolverError> {
        let Some((ids, bc_mode)) = masters(comp) else { return Ok(0.0) };
        let cv = comp_var(&self.vars, var).ok_or_else(|| SolverError::fatal(CALLER, format!("no variable {var}")))?;
        let v = cv.v;
        if v.kind != FieldKind::Nodal {
            return Err(SolverError::Unsupported(format!("component reduction of the {:?} variable {var}", v.kind)));
        }
        let dofs = cv.dofs();
        let mut visited = vec![false; mesh.n_nodes()];
        let (mut sumi, mut sumx, mut sumxx, mut sumabsx) = (0usize, 0.0f64, 0.0f64, 0.0f64);
        let (mut maximum, mut minimum, mut absmax, mut absmin) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut initialized = false;
        let owned = self.node_owned();
        for t in self.elements(mesh, bc_mode) {
            let e = ElemId(t);
            if !self.in_component(mesh, e, &ids, bc_mode) {
                continue;
            }
            for &j in mesh.element(e).nodes {
                let Some(k) = v.slot(j) else { continue };
                if visited[j as usize] {
                    continue;
                }
                visited[j as usize] = true;
                // Only the owner counts a shared node.
                if owned.is_some_and(|o| !o[j as usize]) {
                    continue;
                }
                let x = if dofs <= 1 {
                    cv.at(k, 0)
                } else {
                    let mut x = 0.0;
                    for l in 0..dofs {
                        x += cv.at(k, l) * cv.at(k, l);
                    }
                    x.sqrt()
                };
                if !initialized {
                    initialized = true;
                    (maximum, minimum, absmax, absmin) = (x, x, x, x);
                }
                sumi += 1;
                sumx += x;
                sumxx += x * x;
                sumabsx += x.abs();
                maximum = x.max(maximum);
                minimum = x.min(minimum);
                if x.abs() > absmax.abs() {
                    absmax = x;
                }
                if x.abs() < absmin.abs() {
                    absmin = x;
                }
            }
        }
        let sum = |x: f64| {
            let mut b = [x];
            comm.sum_f64(&mut b);
            b[0]
        };
        let min = |x: f64| {
            let mut b = [-x];
            comm.max_f64(&mut b);
            -b[0]
        };
        let max = |x: f64| {
            let mut b = [x];
            comm.max_f64(&mut b);
            b[0]
        };
        let n = sum(sumi as f64);
        if n == 0.0 {
            return Ok(0.0);
        }
        // `sum abs` and `mean abs` reduce into `sumx` and then read the
        // rank's own `sumabsx`, as LumpingUtils.F90:486-488 and :514-516 do.
        Ok(match oper {
            "sum" => sum(sumx),
            "sum abs" => {
                sum(sumabsx);
                sumabsx
            }
            "min" => min(minimum),
            "max" => max(maximum),
            "min abs" => min(absmin),
            "max abs" => max(absmax),
            "range" => {
                let lo = min(minimum);
                max(maximum) - lo
            }
            "mean" => sum(sumx) / n,
            "mean abs" => {
                sum(sumabsx);
                sumabsx / n
            }
            "variance" => {
                let (sx, sxx) = (sum(sumx), sum(sumxx));
                (sxx / n - (sx * sx) / (n * n)).sqrt()
            }
            _ => 0.0,
        })
    }

    /// `ComponentIntegralReduction`.
    fn component_integral_reduction(
        &self,
        mesh: &dyn MeshView,
        comp: &elmer_core::ParamMap,
        var: &str,
        oper: &str,
        coeff: Option<&str>,
        comm: &dyn Communicator,
    ) -> Result<f64, SolverError> {
        let Some((ids, bc_mode)) = masters(comp) else { return Ok(0.0) };
        let cv = comp_var(&self.vars, var).ok_or_else(|| SolverError::fatal(CALLER, format!("no variable {var}")))?;
        let v = cv.v;
        if v.kind != FieldKind::Nodal {
            return Err(SolverError::Unsupported(format!("component integral of the {:?} variable {var}", v.kind)));
        }
        let fe = self
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature for component integrals (elmer-fe)".into()))?;
        let fields = SimFields { vars: &self.vars, mesh, dg: self.dg_indexes.as_ref() };
        let dofs = cv.dofs();
        let (mut integral, mut vol) = (0.0f64, 0.0f64);
        let mut ev = elmer_core::BasisEval::default();
        for t in self.elements(mesh, bc_mode) {
            let e = ElemId(t);
            if !self.in_component(mesh, e, &ids, bc_mode) {
                continue;
            }
            let el = mesh.element(e);
            let n = el.nodes.len();
            let Some(perm) = el.nodes.iter().map(|&j| v.slot(j)).collect::<Option<Vec<usize>>>() else { continue };
            let c: Option<Vec<f64>> = match coeff {
                Some(name) => {
                    let mat = self
                        .model
                        .body_of_tag(el.tag)
                        .and_then(|b| self.model.bodies.get(b - 1))
                        .and_then(|b| b.integer("material"))
                        .and_then(|m| self.model.materials.get((m as usize).wrapping_sub(1)));
                    Some(match mat.and_then(|m| m.get(name)) {
                        Some(val) => crate::expr::eval_at_nodes_with(val, el.nodes, &fields, self.backends.matc.as_deref(), &self.backends.udfs)?,
                        None => vec![0.0; n],
                    })
                }
                None => None,
            };
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
            for qp in fe.quadrature.gauss_points(el.etype, None) {
                fe.basis.eval(el.etype, &xyz, qp.uvw, &mut ev).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let s = ev.det_j * qp.weight;
                let coef = match &c {
                    Some(c) => {
                        let mut x = 0.0;
                        for i in 0..n {
                            x += c[i] * ev.basis[i];
                        }
                        x
                    }
                    None => 1.0,
                };
                vol += s;
                let interp = |k: usize| -> f64 {
                    let mut f = 0.0;
                    for i in 0..n {
                        f += cv.at(perm[i], k) * ev.basis[i];
                    }
                    f
                };
                match oper {
                    "volume" => integral += coef * s,
                    "int" | "int mean" => integral += s * coef * interp(0),
                    "int abs" | "int abs mean" => integral += s * coef * interp(0).abs(),
                    "diffusive energy" => {
                        let mut g = [0.0f64; 3];
                        for (j, gj) in g.iter_mut().enumerate() {
                            let mut x = 0.0;
                            for i in 0..n {
                                // `Var % Values(Perm(i))`, whatever its dofs.
                                x += ev.dbasis_dx[i][j] * if cv.comp.is_some() { cv.at(perm[i], 0) } else { v.values[perm[i]] };
                            }
                            *gj = x;
                        }
                        integral += s * coef * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
                    }
                    "convective energy" => {
                        for k in 0..dofs {
                            let f = interp(k);
                            integral += s * coef * (f * f);
                        }
                    }
                    "potential energy" => integral += s * coef * interp(0),
                    _ => {}
                }
            }
        }
        let sum = |x: f64| {
            let mut b = [x];
            comm.sum_f64(&mut b);
            b[0]
        };
        let integral = sum(integral);
        Ok(match oper {
            "int mean" | "int abs mean" => integral / sum(vol),
            "diffusive energy" | "convective energy" => 0.5 * integral,
            _ => integral,
        })
    }

    /// `UpdateDependentComponents(ComponentList)`.
    pub(crate) fn update_dependent_components(
        &mut self,
        list: &[i32],
        mesh: &dyn MeshView,
        log: &dyn Logger,
        comm: &dyn Communicator,
    ) -> Result<(), SolverError> {
        log.info("UpdateDepedentComponents", "Updating Components to reflect new solution", 6);
        for j in 1..=self.model.components.len() {
            if !list.contains(&(j as i32)) {
                continue;
            }
            log.info("UpdateDepedentComponents", &format!("Updating component: {j}"), 4);
            for k in 1.. {
                let comp = self.model.components[j - 1].clone();
                let oper = comp.string(&format!("operator {k}")).map(str::to_string);
                let mut var = comp.string(&format!("variable {k}")).map(str::to_string);
                let mut coeff = comp.string(&format!("coefficient {k}")).map(str::to_string);
                if var.is_none() && oper.as_deref() == Some("electric resistance") {
                    var = Some("Potential".into());
                }
                let (Some(oper), Some(var)) = (oper, var) else { break };
                let oper = oper.trim().to_ascii_lowercase();
                if self.vars.resolve(&var).is_none() {
                    log.info(CALLER, &format!("Variable not available: {var}"), 4);
                    continue;
                }
                let value = match oper.as_str() {
                    "electric resistance" => {
                        let coeff = coeff.get_or_insert_with(|| "electric conductivity".into()).clone();
                        let power = self.component_integral_reduction(mesh, &comp, &var, "diffusive energy", Some(&coeff), comm)?;
                        let voltage = self.component_nodal_reduction(mesh, &comp, &var, "range", comm)?;
                        let r = voltage * voltage / power;
                        self.model.components[j - 1].insert(&format!("res: {oper}"), Value::real(r));
                        r
                    }
                    "sum" | "sum abs" | "min" | "max" | "min abs" | "max abs" | "range" | "mean" | "mean abs" | "variance" => {
                        let x = self.component_nodal_reduction(mesh, &comp, &var, &oper, comm)?;
                        self.model.components[j - 1].insert(&format!("res: {oper} {var}"), Value::real(x));
                        x
                    }
                    "volume" | "int" | "int abs" | "int mean" | "int abs mean" | "diffusive energy" | "convective energy" | "potential energy" => {
                        let x = self.component_integral_reduction(mesh, &comp, &var, &oper, coeff.as_deref(), comm)?;
                        self.model.components[j - 1].insert(&format!("res: {oper} {var}"), Value::real(x));
                        x
                    }
                    "force" | "moment" | "torque" => {
                        return Err(SolverError::Unsupported(format!("the \"{oper}\" component operator (ComponentNodalForceReduction)")));
                    }
                    _ => return Err(SolverError::fatal(CALLER, format!("Uknown operator: {oper}"))),
                };
                log.info(CALLER, &format!("comp {j}: {oper}: {var}: {}", crate::fortran_fmt::es(value, 15, 6)), 5);
                self.model.simulation.insert(&format!("res: comp {j}: {oper} {var}"), Value::real(value));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Flow Solution Loads 2` reads the second dof of `Flow Solution Loads`
    /// as a scalar; the parent reads all three.
    #[test]
    fn a_component_of_a_vector_variable_is_a_scalar_over_its_perm() {
        let mut vars = VariableStore::new();
        let vals: Vec<f64> = (0..6).map(f64::from).collect();
        vars.add(Variable::new("Flow Solution Loads", FieldKind::Nodal, 3, None, vals)).unwrap();
        let get = |name: &str| comp_var(&vars, name).unwrap();
        let c = get("flow solution loads 2");
        assert_eq!((c.dofs(), c.at(0, 0), c.at(1, 0)), (1, 1.0, 4.0));
        let p = get("Flow Solution Loads");
        assert_eq!((p.dofs(), p.at(1, 0), p.at(1, 2)), (3, 3.0, 5.0));
    }
}
