//! `ScannedFieldSolver` (ScannedFieldSolver.F90): keeps each scan's copy of
//! the named fields of a `Scanning Loops` solver and their sum, which
//! replaces the field after the last scan.
//!
//! `_Init` adds `Scan <k> <field>` for each scan and `-nooutput <field>
//! Dummy` (the running sum) as exported variables; the solver call copies
//! the field into its scan's variable, adds it to the sum, and at the last
//! scan writes the sum back into the field. Both variables take the
//! field's permutation, DOF count and type (`MakeVarSimilarToModelVar`); a
//! component (`a re`) is read and written through its parent's values, as
//! Elmer's component variables point into them.

use elmer_core::{ParamMap, Params, Value};
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

const CALLER: &str = "ScannedFieldSolver";
pub(crate) const PROCEDURE: (&str, &str) = ("ScannedFieldSolver", "ScannedFieldSolver");

pub(crate) fn is_section(params: &ParamMap) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(l, e)| l.eq_ignore_ascii_case(PROCEDURE.0) && e.eq_ignore_ascii_case(PROCEDURE.1))
}

/// `ScannedFieldSolver_Init` of every section running it (`Scan Solver`
/// names the solver whose `Scanning Loops` gives `Scan Max`).
pub(crate) fn init_sections(solvers: &mut [ParamMap]) -> Result<(), SolverError> {
    for ix in 0..solvers.len() {
        if !is_section(&solvers[ix]) {
            continue;
        }
        let p = &solvers[ix];
        let mut i = 1;
        while p.get(&format!("exported variable {i}")).is_some() {
            i += 1;
        }
        let mut n_fields = 1;
        while p.get(&format!("field name {n_fields}")).is_some() {
            n_fields += 1;
        }
        n_fields -= 1;
        let scan_solver = p
            .integer("scan solver")
            .ok_or_else(|| SolverError::fatal("ScannedFieldSolver_Init", "Scan Solver not found."))?;
        let scan_max = (scan_solver as usize)
            .checked_sub(1)
            .and_then(|k| solvers.get(k))
            .and_then(|s| s.integer("scanning loops"))
            .ok_or_else(|| SolverError::fatal("ScannedFieldSolver_Init", "Scan Loops not found."))?;
        let mut names = Vec::with_capacity(n_fields);
        for f in 1..=n_fields {
            let name = solvers[ix].string(&format!("field name {f}")).ok_or_else(|| {
                SolverError::fatal("ScannedFieldSolver_Init", format!("Field Name {f} not found."))
            })?;
            names.push(name.trim().to_string());
        }
        let p = &mut solvers[ix];
        p.insert("Variable", Value::Str("-nooutput SF_dummy".into()));
        p.insert("Number of Fields", Value::Integer(vec![n_fields as i32]));
        p.insert("Scan Max", Value::Integer(vec![scan_max]));
        for name in &names {
            for scan in 1..=scan_max {
                p.insert(&format!("Exported Variable {i}"), Value::Str(format!("Scan {scan} {name}")));
                i += 1;
            }
            p.insert(&format!("Exported Variable {i}"), Value::Str(format!("-nooutput {name} Dummy")));
            i += 1;
        }
    }
    Ok(())
}

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, |_| Ok(Box::new(ScannedFieldSolver { fields: None })));
}

pub(crate) struct ScannedFieldSolver {
    /// `FieldNames`, read at the first call (`SAVE`).
    fields: Option<Vec<String>>,
}

/// The field's values (a component's own, gathered from its parent), the
/// permutation, DOF count and type `MakeVarSimilarToModelVar` copies.
fn field_values(ctx: &SolverCtx<'_>, name: &str) -> Option<(Vec<f64>, elmer_solver::Variable)> {
    use elmer_solver::variable::VarHandle;
    let vars = &ctx.sim.vars;
    let (parent, dofs) = match vars.resolve(name)? {
        VarHandle::Primary(id) => (vars.by_id(id), vars.by_id(id).dofs),
        VarHandle::Component { parent, .. } => (vars.by_id(parent), 1),
    };
    let s = vars.strided(name)?;
    let values: Vec<f64> = if dofs == parent.dofs { parent.values.clone() } else { s.iter().collect() };
    let shape = elmer_solver::Variable::new(name, parent.kind, dofs, parent.perm.clone(), Vec::new());
    Some((values, shape))
}

/// `MakeVarSimilarToModelVar(Var, ModelVar)`: the size, `Perm`, `DOFs` and
/// `TYPE` of the field. A new allocation's values are overwritten by the
/// caller.
fn make_similar(var: &mut elmer_solver::Variable, shape: &elmer_solver::Variable, len: usize) {
    if var.values.len() != len {
        var.values = vec![0.0; len];
    }
    var.perm = shape.perm.clone();
    var.dofs = shape.dofs;
    var.kind = shape.kind;
}

impl Solver for ScannedFieldSolver {
    fn init(&mut self, _ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        if self.fields.is_none() {
            let n = ctx
                .params()
                .integer("number of fields")
                .ok_or_else(|| SolverError::fatal(CALLER, "Number of Fields not found."))?;
            let mut names = Vec::new();
            for f in 1..=n {
                let name = ctx.params().string(&format!("field name {f}")).unwrap_or("").trim().to_string();
                if ctx.sim.vars.resolve(&name).is_none() {
                    return Err(SolverError::fatal(CALLER, format!("{name} not associated!")));
                }
                names.push(name);
            }
            self.fields = Some(names);
        }
        ctx.info(CALLER, "-------------------------------------------", 6);
        ctx.info(CALLER, "Computing the scan field solutions. ", 5);
        ctx.info(CALLER, "-------------------------------------------", 6);
        let scan = ctx
            .sim
            .vars
            .scalar("scan")
            .ok_or_else(|| SolverError::fatal(CALLER, "Scan variable not found."))?;
        // ScanInt = INT(ScanVar % Values(1)).
        let scan = scan.trunc() as i64;
        let scan_max = ctx
            .params()
            .integer("scan max")
            .ok_or_else(|| SolverError::fatal(CALLER, "The maximum number of scan loops not found."))?;
        let names = self.fields.clone().unwrap_or_default();
        for name in &names {
            ctx.info(CALLER, &format!("Field {name}."), 5);
            let (values, shape) =
                field_values(ctx, name).ok_or_else(|| SolverError::fatal(CALLER, format!("{name} not associated!")))?;
            let scan_name = format!("scan {scan} {name}");
            let scan_var = ctx
                .sim
                .vars
                .get_mut(&scan_name)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("{scan_name} not associated!")))?;
            make_similar(scan_var, &shape, values.len());
            // ScanFieldVar % Values = FieldVar % Values.
            scan_var.values.copy_from_slice(&values);
            scan_var.values_changed = true;
            let sum_name = format!("{name} Dummy");
            // The Fortran checks ScanFieldVar again here, so a missing sum
            // variable fails on its first use.
            let sum_var = ctx
                .sim
                .vars
                .get_mut(&sum_name)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("{sum_name} not associated")))?;
            make_similar(sum_var, &shape, values.len());
            if scan == 1 {
                sum_var.values.copy_from_slice(&values);
            } else {
                for (s, v) in sum_var.values.iter_mut().zip(&values) {
                    *s += v;
                }
            }
            sum_var.values_changed = true;
            if scan == i64::from(scan_max) {
                // FieldVar % Values = SumFieldVar % Values, through the
                // parent of a component.
                let sum = sum_var.values.clone();
                let mut f = ctx
                    .sim
                    .vars
                    .strided_mut(name)
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("{name} not associated!")))?;
                for (i, v) in sum.into_iter().enumerate() {
                    f.set(i, v);
                }
                if let Some(id) = ctx.sim.vars.id(name).or_else(|| match ctx.sim.vars.resolve(name) {
                    Some(elmer_solver::variable::VarHandle::Component { parent, .. }) => Some(parent),
                    _ => None,
                }) {
                    ctx.sim.vars.by_id_mut(id).values_changed = true;
                }
            }
        }
        Ok(())
    }
}
