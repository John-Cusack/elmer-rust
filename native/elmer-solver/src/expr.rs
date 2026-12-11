//! Keyword values that are not plain constants (tables, MATC, procedures),
//! evaluated with `elmer-expr` against the simulation's fields.
//!
//! `Procedure` values resolve against the simulation's own
//! [`UdfRegistry`] ([`crate::Backends::udfs`]) first, then the process-wide
//! one. MATC values go to the installed [`MatcEngine`]
//! ([`crate::Backends::matc`]); without one they fail.

use std::rc::Rc;

use elmer_core::{MeshView, ParamMap, Params, Value};
use elmer_expr::{compile, compile_with, CompileOptions, Compiled, FieldLookup, MatcEngine, UdfRegistry};

use crate::error::SolverError;
use crate::variable::{VarHandle, VariableStore};

/// The fields of a simulation as `elmer-expr` reads them: a variable or
/// component alias at a node through its perm, a global's first value,
/// mesh coordinates and the `time` global.
pub struct SimFields<'a> {
    pub vars: &'a VariableStore,
    pub mesh: &'a dyn MeshView,
    /// The mesh's DG indexes, through which a DG variable is read at a node
    /// of `Model % CurrentElement` ([`elmer_expr::current_element`]).
    pub dg: Option<&'a crate::exported::DgIndexes>,
}

/// `VariableGet` + `Perm` at one node: `None` where the variable has no dof.
/// A multi-dof variable answers with its first component.
pub(crate) fn lookup(vars: &VariableStore, var: &str, node: u32) -> Option<f64> {
    component(vars, var, 0, node, None)
}

/// Components a dependency on `var` passes (`ListParseStrToValues`): every
/// dof of a multi-dof field, one for a global or a single component.
pub(crate) fn dependency_dofs(vars: &VariableStore, var: &str) -> usize {
    match vars.resolve(var) {
        Some(VarHandle::Primary(id)) => {
            let v = vars.by_id(id);
            if v.kind == elmer_core::FieldKind::Global || v.values.len() == v.dofs {
                1
            } else {
                v.dofs.max(1)
            }
        }
        _ => 1,
    }
}

/// Component `k` of `var` at `node`: dof `k` of slot `Perm(node)`, as
/// `Values(DOFs*(k1-1)+l)` in `ListParseStrToValues`. A component alias
/// (`velocity 2`) is its parent's dof. A DG variable is read at the DG
/// index the node has in `Model % CurrentElement` (`Perm(DGIndexes(j))`)
/// when `dg` is given and the node is one of that element's.
pub(crate) fn component(
    vars: &VariableStore,
    var: &str,
    k: usize,
    node: u32,
    dg: Option<&crate::exported::DgIndexes>,
) -> Option<f64> {
    let (v, offset) = match vars.resolve(var)? {
        VarHandle::Primary(id) => (vars.by_id(id), k),
        VarHandle::Component { parent, component } if k == 0 => (vars.by_id(parent), component),
        VarHandle::Component { .. } => return None,
    };
    let stride = v.dofs.max(1);
    let dg_index = match (v.kind, dg) {
        (elmer_core::FieldKind::Dg, Some(dg)) => elmer_expr::current_element().and_then(|ce| {
            let pos = ce.nodes.iter().position(|&n| n == node)?;
            dg.index.get(ce.index as usize)?.get(pos).copied().filter(|&d| d != elmer_core::NO_DOF)
        }),
        _ => None,
    };
    match v.perm.as_deref() {
        Some(perm) => {
            let s = *perm.get(dg_index.unwrap_or(node) as usize)?;
            if s == elmer_core::NO_DOF {
                None
            } else {
                v.values.get(s as usize * stride + offset).copied()
            }
        }
        // Globals: their value (a component alias, its component);
        // perm-less fields are node-indexed.
        None if v.values.len() <= stride => v.values.get(offset).copied(),
        None => v.values.get(node as usize * stride + offset).copied(),
    }
}

impl FieldLookup for SimFields<'_> {
    fn value(&self, var: &str, node: u32) -> Option<f64> {
        component(self.vars, var, 0, node, self.dg)
    }

    fn dofs(&self, var: &str) -> usize {
        dependency_dofs(self.vars, var)
    }

    fn component_values(&self, var: &str, k: usize, nodes: &[u32], out: &mut [f64]) {
        for (o, &n) in out.iter_mut().zip(nodes) {
            *o = component(self.vars, var, k, n, self.dg).unwrap_or(elmer_expr::MISSING);
        }
    }

    fn coord(&self, node: u32) -> [f64; 3] {
        self.mesh.coord(node)
    }

    fn time(&self) -> f64 {
        self.vars.scalar("time").unwrap_or(0.0)
    }
}

/// Stand-in until a MATC binding is installed in [`crate::Backends::matc`]:
/// every MATC value fails.
pub struct NoMatc;

impl MatcEngine for NoMatc {
    fn eval(&self, expr: &str, _args: &[f64]) -> Result<Vec<f64>, String> {
        Err(format!("no MATC engine installed for: {expr}"))
    }
}

/// A MATC engine shared with its other users. MATC keeps one evaluator per
/// process (variables defined while the `.sif` is read stay visible to the
/// keyword values evaluated later), so the front end and the solver hold the
/// same non-`Send` handle; this forwards to it.
#[derive(Clone)]
pub struct SharedMatc(pub Rc<dyn MatcEngine>);

impl MatcEngine for SharedMatc {
    fn eval(&self, expr: &str, args: &[f64]) -> Result<Vec<f64>, String> {
        self.0.eval(expr, args)
    }

    fn eval_with(&self, var: &str, expr: &str, args: &[f64]) -> Result<Vec<f64>, String> {
        self.0.eval_with(var, expr, args)
    }
}

/// A [`MatcEngine`] over a text MATC evaluator such as
/// `elmer_sif::matc::matc_eval` (Elmer's `matc_c`, Load.c). Arguments are
/// bound the way `SetGetMatcParams` (Lists.F90:128) does through
/// `MatcSetParams`: the array `tx` (or `st`) becomes the 1 x n row of
/// argument values, here by an assignment whose numbers round-trip
/// exactly; no arguments bind nothing (`GetMatcReal`). The printed result
/// is read back as `READ(res,*)` does, so values carry MATC's 12 printed
/// digits, as in Elmer.
///
/// Binding and evaluating are two calls into one process-wide evaluator:
/// install it in one simulation at a time ([`crate::Simulation::set_matc`]
/// takes a non-`Send` handle for that reason).
pub struct TextMatc<F>(pub F);

impl<F: Fn(&str) -> Result<String, String>> MatcEngine for TextMatc<F> {
    fn eval(&self, expr: &str, args: &[f64]) -> Result<Vec<f64>, String> {
        self.eval_with("tx", expr, args)
    }

    fn eval_with(&self, var: &str, expr: &str, args: &[f64]) -> Result<Vec<f64>, String> {
        if !args.is_empty() {
            // `{:e}` is the shortest exact form and never has a space after a
            // sign, so MATC reads one row element per number.
            let row: Vec<String> = args.iter().map(|a| format!("{a:e}")).collect();
            (self.0)(&format!("{var} = {}", row.join(" ")))?;
        }
        let out = (self.0)(expr)?;
        out.split_whitespace()
            .map(|t| t.parse::<f64>().map_err(|_| format!("MATC result {out:?} of {expr:?} is not numeric")))
            .collect()
    }
}

/// [`compile_with`] against `udfs`, falling back to the process-wide
/// registry for procedures `udfs` does not know. Any other compile error
/// comes back from the property's evaluation, as with [`compile`].
pub fn compile_value(v: &Value, udfs: &UdfRegistry) -> Compiled {
    compile_with(v, udfs, &CompileOptions::default()).unwrap_or_else(|_| compile(v))
}

/// `ListGetReal` of a scalar keyword at `nodes`, procedures resolved in the
/// process-wide registry only. See [`eval_at_nodes_with`].
pub fn eval_at_nodes(
    v: &Value,
    nodes: &[u32],
    fields: &SimFields<'_>,
    matc: Option<&dyn MatcEngine>,
) -> Result<Vec<f64>, SolverError> {
    eval_at_nodes_with(v, nodes, fields, matc, UdfRegistry::global())
}

/// `ListGetReal` of a scalar keyword at `nodes`.
pub fn eval_at_nodes_with(
    v: &Value,
    nodes: &[u32],
    fields: &dyn FieldLookup,
    matc: Option<&dyn MatcEngine>,
    udfs: &UdfRegistry,
) -> Result<Vec<f64>, SolverError> {
    if let Value::Real { data, .. } = v {
        if data.len() == 1 {
            return Ok(vec![data[0]; nodes.len()]);
        }
    }
    let c = compile_value(v, udfs);
    if c.ncomp() != 1 {
        return Err(SolverError::Unsupported(format!("{}x{} value where a scalar is expected", c.rows(), c.cols())));
    }
    let mut out = vec![0.0; nodes.len()];
    c.eval_nodes(nodes, fields, matc.unwrap_or(&NoMatc), &mut out)?;
    Ok(out)
}

/// `ListGetRealArray` of a keyword at `nodes`: `(rows, cols, values)`, the
/// values node-major and row-major within a node.
pub fn eval_array_at_nodes_with(
    v: &Value,
    nodes: &[u32],
    fields: &dyn FieldLookup,
    matc: Option<&dyn MatcEngine>,
    udfs: &UdfRegistry,
) -> Result<(usize, usize, Vec<f64>), SolverError> {
    let c = compile_value(v, udfs);
    let mut out = vec![0.0; nodes.len() * c.ncomp()];
    c.eval_nodes(nodes, fields, matc.unwrap_or(&NoMatc), &mut out)?;
    Ok((c.rows(), c.cols(), out))
}

/// The fields a keyword of `section` sees: a dependency that names no field
/// but another keyword of the section is that keyword at the same node
/// (`VarTable % Keyword`, `ListGetRealInside`, Lists.F90:5008), so a
/// material can depend on its own `LinX`.
pub struct SectionFields<'a> {
    pub inner: &'a dyn FieldLookup,
    pub section: &'a ParamMap,
    pub matc: Option<&'a dyn MatcEngine>,
    pub udfs: &'a UdfRegistry,
    /// Nesting of keyword lookups (a keyword depending on itself stops).
    pub depth: usize,
}

impl SectionFields<'_> {
    fn keyword(&self, var: &str, node: u32) -> Option<f64> {
        if self.depth >= 8 {
            return None;
        }
        let v = self.section.get(var)?;
        let nested = SectionFields { depth: self.depth + 1, ..*self };
        eval_at_nodes_with(v, &[node], &nested, self.matc, self.udfs).ok().map(|o| o[0])
    }
}

impl FieldLookup for SectionFields<'_> {
    fn value(&self, var: &str, node: u32) -> Option<f64> {
        self.inner.value(var, node).or_else(|| self.keyword(var, node))
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.inner.coord(node)
    }
    fn time(&self) -> f64 {
        self.inner.time()
    }
    fn values(&self, var: &str, nodes: &[u32], out: &mut [f64]) {
        self.inner.values(var, nodes, out);
        for (o, &n) in out.iter_mut().zip(nodes) {
            if *o == elmer_expr::MISSING {
                if let Some(x) = self.keyword(var, n) {
                    *o = x;
                }
            }
        }
    }
    fn dofs(&self, var: &str) -> usize {
        self.inner.dofs(var)
    }
    fn component_values(&self, var: &str, k: usize, nodes: &[u32], out: &mut [f64]) {
        self.inner.component_values(var, k, nodes, out)
    }
}

/// `ListGetConstReal` of a scalar keyword, procedures resolved in the
/// process-wide registry only.
pub fn eval_const(v: &Value, matc: Option<&dyn MatcEngine>) -> Result<f64, SolverError> {
    eval_const_with(v, matc, UdfRegistry::global())
}

/// `ListGetConstReal` of a scalar keyword: a constant, a MATC expression
/// evaluated once with no arguments, or a constant procedure at the origin.
pub fn eval_const_with(v: &Value, matc: Option<&dyn MatcEngine>, udfs: &UdfRegistry) -> Result<f64, SolverError> {
    if let Value::Real { data, .. } = v {
        if data.len() == 1 {
            return Ok(data[0]);
        }
    }
    Ok(compile_value(v, udfs).eval_const(matc.unwrap_or(&NoMatc), [0.0; 3])?)
}

/// `ListGetCReal` (Lists.F90:4591): `ListGetReal` at node 1, so a value may
/// depend on `time` (a MATC expression with no `Variable` binds it as `st`)
/// or on a field's first node. `None` when the section lacks the keyword.
pub fn eval_creal(
    section: &ParamMap,
    key: &str,
    fields: &dyn FieldLookup,
    matc: Option<&dyn MatcEngine>,
    udfs: &UdfRegistry,
) -> Result<Option<f64>, SolverError> {
    let Some(v) = section.get(key) else { return Ok(None) };
    if let Value::Real { data, .. } = v {
        if let [x] = data.as_slice() {
            return Ok(Some(*x));
        }
    }
    Ok(Some(eval_at_nodes_with(v, &[0], fields, matc, udfs)?[0]))
}

/// `section` with each of `keys` that holds a non-constant value replaced
/// by its [`eval_creal`] value, for code that reads those keywords with
/// [`Params::real`]. Borrows `section` when nothing needs evaluating.
pub fn resolve_creals<'p>(
    section: &'p ParamMap,
    keys: &[&str],
    fields: &dyn FieldLookup,
    matc: Option<&dyn MatcEngine>,
    udfs: &UdfRegistry,
) -> Result<std::borrow::Cow<'p, ParamMap>, SolverError> {
    let dependent = |k: &str| matches!(section.get(k), Some(Value::Dependent(_)));
    if !keys.iter().any(|k| dependent(k)) {
        return Ok(std::borrow::Cow::Borrowed(section));
    }
    let mut p = section.clone();
    for k in keys.iter().filter(|k| dependent(k)) {
        let x = eval_creal(section, k, fields, matc, udfs)?.expect("present: dependent");
        p.insert(k, Value::real(x));
    }
    Ok(std::borrow::Cow::Owned(p))
}

/// The keywords the time control reads with `ListGetConstReal` (Simulation
/// or solver section; ElmerSolver.F90:2595-3027, SolverBasics.F90:2652-2751,
/// TimeIntegrate.F90:640-644) and `ReadPredCorrParams` with `ListGetCReal`.
const TIME_CONST_REALS: &[&str] = &[
    "adaptive time error",
    "adaptive max timestep",
    "adaptive min timestep",
    "adaptive increase coefficient",
    "adaptive decrease coefficient",
    "adaptive error measure",
    "predictor-corrector control tolerance",
    "predictor-corrector control beta 1",
    "predictor-corrector control beta 2",
    "restart time",
    "reference norm tolerance",
    "reference solution tolerance",
    "newmark beta",
    "bossak alpha",
    "generalized-alpha rinf",
    "fsstep",
    "fstheta",
    "fsdtheta",
    "fsalpha",
    "fsbeta",
];

/// Puts the number in place of each [`TIME_CONST_REALS`] entry of `section`
/// given as a MATC expression or a procedure without variables, for code
/// that reads them with [`Params::real`]. One that depends on a variable is
/// an error, as in `ListGetConstReal` (Lists.F90:4496); for the predictor-
/// corrector keywords, which Elmer evaluates, a refusal. The entries of a
/// namespace (`time 2: adaptive ...`) count too; MarchingODESolver evaluates
/// its `Newmark Beta` itself.
pub(crate) fn fix_time_constants(section: &mut ParamMap, matc: Option<&dyn MatcEngine>, udfs: &UdfRegistry) -> Result<(), SolverError> {
    let marching = section.string("procedure").is_some_and(|s| s.to_ascii_lowercase().contains("marchingodesolver"));
    for (k, v) in section.0.iter_mut() {
        let name = k.rsplit(": ").next().unwrap_or(k);
        if !TIME_CONST_REALS.contains(&name) || (marching && name == "newmark beta") {
            continue;
        }
        let Value::Dependent(d) = &*v else { continue };
        if !d.variables.is_empty() {
            return Err(SolverError::Unsupported(format!("{k} that depends on {}", d.variables.join(", "))));
        }
        *v = Value::real(eval_const_with(v, matc, udfs)?);
    }
    Ok(())
}

#[cfg(test)]
mod component_tests {
    use super::*;
    use crate::variable::Variable;
    use elmer_core::FieldKind;
    use std::sync::Arc;

    /// `Values(DOFs*(Perm(node)-1)+l)`: dof `k` of the node's slot, also for
    /// a permuted two-component field; a component alias reads its dof.
    #[test]
    fn components_follow_perm_and_dofs() {
        let mut vars = VariableStore::new();
        // Node 0 -> slot 1, node 1 -> slot 0.
        let perm: Arc<[u32]> = Arc::from(vec![1u32, 0]);
        vars.add_with_components(
            Variable::new("pressure", FieldKind::Nodal, 2, Some(perm), vec![10.0, 11.0, 20.0, 21.0]),
            &["pressure re".into(), "pressure im".into()],
        )
        .unwrap();
        vars.add(Variable::global("frequency", 5.0)).unwrap();
        assert_eq!(dependency_dofs(&vars, "pressure"), 2);
        assert_eq!(dependency_dofs(&vars, "pressure im"), 1);
        assert_eq!(dependency_dofs(&vars, "frequency"), 1);
        assert_eq!(component(&vars, "pressure", 0, 0, None), Some(20.0));
        assert_eq!(component(&vars, "pressure", 1, 0, None), Some(21.0));
        assert_eq!(component(&vars, "pressure", 1, 1, None), Some(11.0));
        assert_eq!(lookup(&vars, "pressure", 1), Some(10.0));
        assert_eq!(lookup(&vars, "pressure im", 0), Some(21.0));
        assert_eq!(lookup(&vars, "frequency", 7), Some(5.0));
    }
}
