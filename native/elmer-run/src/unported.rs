//! Refusal of model features no provider implements. `Simulation` and the
//! physics kernels never read these keywords, so a case naming one runs to
//! a wrong answer instead of failing; each is refused before setup with the
//! feature it needs. Every rule here was found by a test that ran and
//! missed its reference norm; the quick-suite ones were confirmed by
//! running the pristine ElmerSolver without the keyword, which then
//! reproduced the native norm.

use elmer_core::{normalize_key, FieldKind, ParamMap, Params, Value};
use elmer_solver::sim::parse_variable_spec;
use elmer_solver::{Model, SolverError};

enum Test {
    Present,
    True,
}

struct Rule {
    key: &'static str,
    test: Test,
    reason: &'static str,
}

const fn present(key: &'static str, reason: &'static str) -> Rule {
    Rule { key, test: Test::Present, reason }
}

const fn flag(key: &'static str, reason: &'static str) -> Rule {
    Rule { key, test: Test::True, reason }
}

const SIMULATION: &[Rule] = &[
    // ModelDescription.F90:3118 (SplitMeshLevelset).
    flag("Mesh Split Levelset", "splitting the mesh along a levelset is not implemented"),
    // MeshTagging.F90:1101, 1121: the conditions are numbered from 1.
    present("Body Define Condition 1", "bodies defined by geometric conditions are not implemented"),
    // ElmerSolver.F90:468 (RigidMeshMapping).
    flag("Internal Rigid Mesh Mapping", "use the RigidMeshMapper solver"),
];

/// Read by the solver's own procedure; skipped for `Exec Solver = Never`.
const SOLVER: &[Rule] = &[
    flag("Adaptive Mesh Refinement", "mesh refinement is not implemented"),
    // CompleteModelKeywords (ModelDescription.F90:3669-3724) adds the block
    // keywords of the coupling.
    flag("Automated Structure-Structure Coupling", "the coupling keywords it stands for are not added"),
    flag("Automated Fluid-Structure Coupling", "the coupling keywords it stands for are not added"),
];

/// `Solver i :: Mesh`: a solver of its own mesh (`elmer_solver::multimesh`)
/// names one mesh directory under the `Mesh DB`, optionally after
/// `-single` ([`elmer_solver::multimesh::solver_mesh_name`]). Not composed:
/// the keyword's other forms.
fn check_solver_mesh(i: usize, s: &ParamMap) -> Result<(), SolverError> {
    if s.get("mesh").is_none() {
        return Ok(());
    }
    let refuse = |what: &str| Err(SolverError::Unsupported(format!("Solver {i}: Mesh: {what}")));
    let Some(name) = s.string("mesh") else { return refuse("not a mesh name") };
    if elmer_solver::multimesh::solver_mesh_name(name).is_none() {
        return refuse("a mesh with options or a directory and a name");
    }
    Ok(())
}

/// DefaultSolve's BlockSolveExt (`Linear System Block Mode`): ported for
/// the blocks of `Block Solvers`, the other solvers' matrices, and for the
/// split of the solver's own matrix by component, by node and edge dofs
/// (`Block A-V System`), by horizontal and
/// vertical edges, by edge order, and as the (1,1) block with the
/// constraint rows (`elmer_solver`'s block mode, which refuses what it does
/// not reach at run time). The other splittings of the own matrix are not
/// implemented.
fn check_block_mode(i: usize, s: &ParamMap) -> Result<(), SolverError> {
    if s.logical("linear system block mode") != Some(true) || s.get("block solvers").is_some() {
        return Ok(());
    }
    for (k, what) in [
        ("block hdiv system", "Block Hdiv System"),
        ("block re-im system", "Block Re-Im System"),
        ("block nodal system", "Block Nodal System"),
        ("block cartesian system", "Block Cartesian System"),
        ("block domain system", "Block Domain System"),
        ("block complex system", "Block Complex System"),
    ] {
        if s.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!(
                "Solver {i}: Linear System Block Mode: the {what} split of the solver's own matrix is not implemented"
            )));
        }
    }
    Ok(())
}

const BODY_FORCE: &[Rule] = &[];

const BOUNDARY: &[Rule] = &[];

fn scan(section: &str, i: usize, params: &ParamMap, rules: &[Rule]) -> Result<(), SolverError> {
    for r in rules {
        let hit = match r.test {
            Test::Present => params.get(r.key).is_some(),
            Test::True => params.logical(r.key) == Some(true),
        };
        if hit {
            return Err(SolverError::Unsupported(format!("{section} {i}: {}: {}", r.key, r.reason)));
        }
    }
    Ok(())
}

fn runs(solver: &ParamMap) -> bool {
    !solver.0.is_empty() && !solver.string("exec solver").is_some_and(|s| s.eq_ignore_ascii_case("never"))
}

/// Refuses the first unimplemented feature `model` names.
pub fn check(model: &Model) -> Result<(), SolverError> {
    scan("Simulation", 1, &model.simulation, SIMULATION)?;
    for (i, s) in model.solvers.iter().enumerate().filter(|(_, s)| runs(s)) {
        check_block_mode(i + 1, s)?;
        // HeatSolve, ElasticSolve, StressSolve, StatElecSolve, StatCurrentSolve and FlowSolve refine through elmer-adaptive (its own checks refuse
        // the remeshing paths); the other solvers do not yet.
        let heat = elmer_solver::solver::procedure_of(s).is_some_and(|(l, e)| {
(l.eq_ignore_ascii_case("heatsolve") && e.eq_ignore_ascii_case("heatsolver"))
                || (l.eq_ignore_ascii_case("elasticsolve") && e.eq_ignore_ascii_case("elasticsolver"))
                || (l.eq_ignore_ascii_case("stresssolve") && e.eq_ignore_ascii_case("stresssolver"))
                || (l.eq_ignore_ascii_case("statelecsolve") && e.eq_ignore_ascii_case("statelecsolver"))
                || (l.eq_ignore_ascii_case("statcurrentsolve") && e.eq_ignore_ascii_case("statcurrentsolver"))
                || (l.eq_ignore_ascii_case("flowsolve") && e.eq_ignore_ascii_case("flowsolver"))
        });
        if heat && s.logical("adaptive mesh refinement") == Some(true) {
            let mut s2 = s.clone();
            s2.insert("Adaptive Mesh Refinement", Value::Logical(false));
            scan("Solver", i + 1, &s2, SOLVER)?;
            continue;
        }
        // A CutFEM solver's `Project Variable k` names the fields of its cut
        // mesh (`CreateCutFEMMesh`), not an integration-point projection.
        if s.logical("cutfem") == Some(true) && s.get("project variable 1").is_some() {
            let mut s2 = s.clone();
            s2.0.remove("project variable 1");
            scan("Solver", i + 1, &s2, SOLVER)?;
            check_solver_mesh(i + 1, s)?;
            continue;
        }
        scan("Solver", i + 1, s, SOLVER)?;
        check_solver_mesh(i + 1, s)?;
    }
    for (i, b) in model.body_forces.iter().enumerate() {
        scan("Body Force", i + 1, b, BODY_FORCE)?;
    }
    for (i, b) in model.boundary_conditions.iter().enumerate() {
        scan("Boundary Condition", i + 1, b, BOUNDARY)?;
    }

    // An `-ip` exported variable read by a boundary condition: Elmer
    // evaluates it at the boundary element's own Gauss points
    // (`InterpolateIPVariableToBoundary`). HeatSolver's `Heat Flux` does
    // (`SolverCtx::boundary_real_at_ips`); other keys read it at the nodes.
    let ip_vars: Vec<String> = model
        .solvers
        .iter()
        .flat_map(|s| s.0.iter())
        .filter(|(k, _)| k.starts_with("exported variable") && k.split(' ').count() == 3)
        .filter_map(|(_, v)| match v {
            Value::Str(t) => parse_variable_spec(&t.replace('"', " "), None).ok(),
            _ => None,
        })
        .filter(|spec| spec.kind == FieldKind::Ip)
        .map(|spec| spec.name)
        .collect();
    let heat_solver = model.solvers.iter().any(|s| {
        elmer_solver::solver::procedure_of(s)
            .is_some_and(|(l, e)| l.eq_ignore_ascii_case("heatsolve") && e.eq_ignore_ascii_case("heatsolver"))
    });
    for (i, bc) in model.boundary_conditions.iter().enumerate() {
        for (key, v) in &bc.0 {
            if heat_solver && key == "heat flux" {
                continue;
            }
            let Value::Dependent(d) = v else { continue };
            let mut names = d.variables.iter().flat_map(|v| v.split(',')).map(normalize_key);
            if let Some(var) = names.find(|x| ip_vars.contains(x)) {
                return Err(SolverError::Unsupported(format!(
                    "Boundary Condition {}: {key} depends on the -ip variable {var}: boundary evaluation of integration-point variables is not implemented",
                    i + 1
                )));
            }
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::{Dependent, DependentKind, Value};

    fn pm(entries: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in entries {
            p.insert(k, v.clone());
        }
        p
    }

    fn st(s: &str) -> Value {
        Value::Str(s.into())
    }

    fn heat(extra: &[(&str, Value)]) -> ParamMap {
        let mut p = pm(&[("procedure", st("\"HeatSolve\" \"HeatSolver\"")), ("variable", st("Temperature"))]);
        for (k, v) in extra {
            p.insert(k, v.clone());
        }
        p
    }

    fn equals(var: &str) -> Value {
        Value::Dependent(Dependent {
            variables: vec![var.into()],
            kind: DependentKind::Table { x: vec![1.0], y: vec![1.0], cubic: false, monotone: false },
            rows: 1,
            cols: 1,
        })
    }

    #[test]
    fn plain_heat_case_passes() {
        let model = Model {
            solvers: vec![heat(&[])],
            boundary_conditions: vec![pm(&[("temperature", Value::Real { rows: 1, cols: 1, data: vec![0.0] })])],
            ..Model::default()
        };
        assert!(check(&model).is_ok());
    }

    #[test]
    fn keyword_rules() {
        let model = Model {
            simulation: pm(&[("set dirichlet bcs by bc numbering", Value::Logical(true))]),
            ..Model::default()
        };
        // Dirichlet conditions in BC numbering order are elmer-solver's.
        assert!(check(&model).is_ok());

        let model = Model {
            solvers: vec![heat(&[])],
            boundary_conditions: vec![pm(&[("default internal bc", Value::Logical(true))])],
            ..Model::default()
        };
        assert!(check(&model).is_ok());
    }

    /// Keywords whose effect would be missing without a word.
    #[test]
    fn mesh_and_coupling_keywords_are_refused_by_name() {
        let on = Value::Logical(true);
        for (key, v) in [
            ("Mesh Split Levelset", on.clone()),
            ("Body Define Condition 1", Value::real(1.0)),
            ("Internal Rigid Mesh Mapping", on.clone()),
        ] {
            let model = Model { simulation: pm(&[(key, v)]), ..Model::default() };
            assert!(check(&model).unwrap_err().to_string().contains(key), "{key}");
        }
        for key in ["Automated Structure-Structure Coupling", "Automated Fluid-Structure Coupling"] {
            let model = Model { solvers: vec![heat(&[(key, on.clone())])], ..Model::default() };
            assert!(check(&model).unwrap_err().to_string().contains(key), "{key}");
        }
        let off = Value::Logical(false);
        let model = Model {
            simulation: pm(&[("Mesh Split Levelset", off.clone()), ("Internal Rigid Mesh Mapping", off.clone())]),
            solvers: vec![heat(&[("Automated Fluid-Structure Coupling", off)])],
            ..Model::default()
        };
        assert!(check(&model).is_ok());
    }

    #[test]
    fn block_mode_own_split_refusals() {
        // The own matrix's split is elmer-solver's; only the unported
        // splittings are refused here.
        let model = Model { solvers: vec![heat(&[("linear system block mode", Value::Logical(true))])], ..Model::default() };
        assert!(check(&model).is_ok());
        let hdiv = [("linear system block mode", Value::Logical(true)), ("block hdiv system", Value::Logical(true))];
        let model = Model { solvers: vec![heat(&hdiv)], ..Model::default() };
        assert!(matches!(check(&model), Err(SolverError::Unsupported(m)) if m.contains("Block Hdiv System")));
        let model = Model { solvers: vec![heat(&[("linear system block mode", Value::Logical(false))])], ..Model::default() };
        assert!(check(&model).is_ok());
        let with_slaves = [("linear system block mode", Value::Logical(true)), ("block solvers", Value::Integer(vec![1, 2]))];
        let model = Model { solvers: vec![heat(&with_slaves)], ..Model::default() };
        assert!(check(&model).is_ok());
    }

    #[test]
    fn nonlinear_timestepping_is_accepted() {
        // Ported in elmer-solver (the bulk residual of NewmarkBeta_CRS).
        let model = Model { solvers: vec![heat(&[("nonlinear timestepping", Value::Logical(true))])], ..Model::default() };
        assert!(check(&model).is_ok());
    }

    #[test]
    fn variable_named_keywords() {
        let model = Model {
            solvers: vec![heat(&[])],
            boundary_conditions: vec![pm(&[("temperature load", equals("tempb loads"))])],
            ..Model::default()
        };
        // Nodal loads are elmer-solver's (SetNodalLoads).
        assert!(check(&model).is_ok());

        let model = Model {
            solvers: vec![heat(&[])],
            body_forces: vec![pm(&[]), pm(&[("temperature passive", Value::Logical(true))])],
            ..Model::default()
        };
        // Passive elements are elmer-solver's (CheckPassiveElement).
        assert!(check(&model).is_ok());
    }

    #[test]
    fn dirichlet_variants() {
        let real = Value::Real { rows: 1, cols: 1, data: vec![1.0] };
        let bf = |k: &str| Model {
            solvers: vec![heat(&[])],
            body_forces: vec![pm(&[(k, real.clone())])],
            ..Model::default()
        };
        // Body-force Dirichlet values are elmer-solver's (SetDirichletBoundaries).
        assert!(check(&bf("temperature")).is_ok());
        assert!(check(&bf("heat source")).is_ok());

        let model = Model {
            solvers: vec![heat(&[])],
            boundary_conditions: vec![pm(&[("target nodes", Value::Integer(vec![100])), ("temperature", real.clone())])],
            ..Model::default()
        };
        // Point Dirichlet conditions are elmer-solver's.
        assert!(check(&model).is_ok());

        let model = Model {
            solvers: vec![heat(&[])],
            materials: vec![pm(&[("heat conductivity normalize by volume", Value::Logical(true))])],
            ..Model::default()
        };
        // Keyword normalisation is elmer-solver's (SetNormalizedKeywords).
        assert!(check(&model).is_ok());
    }
}
