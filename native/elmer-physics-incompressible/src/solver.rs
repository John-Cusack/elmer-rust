//! `IncompressibleNSSolver` (IncompressibleNS.F90:2509): the
//! `Procedure = "IncompressibleNS" "IncompressibleNSSolver"` solver, driving
//! the element kernels through [`SolverCtx`] with the nonlinear loop of the
//! Fortran (Picard, switching to Newton as `ComputeChange` decides).

use std::sync::OnceLock;

use elmer_core::{ElemId, ElementBasis, FieldKind, LocalSystem, ParamMap, Params, Quadrature, Value, NO_DOF};
use elmer_solver::sim::parse_variable_spec;
use elmer_solver::{LineSearch, Solver, SolverCtx, SolverError, SolverRegistry};

use crate::boundary::{
    incompressible_boundary_local, incompressible_boundary_local_sums, incompressible_wall_law, IncompressibleBoundaryInput,
    SlipSums, WallLawInput,
};
use crate::bulk::{
    incompressible_bulk_local_full, lcondensate, lcondensate_bdf1, pin_pressure, Boussinesq, HMode, ViscositySums,
    Compressibility, CompressModel, GlenFields, GlenParams, IncompressibleBulkInput, KeFields, KeParams, PressureStab,
    ViscosityModel,
};
use crate::error::IncompressibleError;

const CALLER: &str = "IncompressibleNSSolver";
/// The child solver of `Block Preconditioner` (`CreateChildSolver(Solver,
/// 'schur', 1, 'schur:')`).
const SCHUR: &str = "schur";

/// Builds the element basis and quadrature the solver integrates with, in
/// place of the `elmer-fe` defaults.
pub type FeProvider = fn() -> (Box<dyn ElementBasis + Send>, Box<dyn Quadrature + Send>);

static FE: OnceLock<FeProvider> = OnceLock::new();

/// Installs a basis and quadrature provider for [`factory`]-built solvers.
/// Returns `false` if one is already installed.
pub fn install_fe(provider: FeProvider) -> bool {
    FE.set(provider).is_ok()
}

/// Registers `("IncompressibleNS", "IncompressibleNSSolver")` and its
/// `IncompressibleNSVec` front.
pub fn register(registry: &mut SolverRegistry) {
    for (lib, entry) in crate::REGISTRY_ENTRIES {
        registry.register(lib, entry, factory);
    }
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`IncompressibleNsSolver`].
pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(match FE.get() {
        Some(provider) => {
            let (basis, quad) = provider();
            IncompressibleNsSolver::new(basis, quad)
        }
        None => IncompressibleNsSolver::default(),
    }))
}

impl From<IncompressibleError> for SolverError {
    fn from(e: IncompressibleError) -> Self {
        match e {
            IncompressibleError::Unsupported(_) => SolverError::Unsupported(format!("{CALLER}: {e}")),
            e => SolverError::fatal(CALLER, e.to_string()),
        }
    }
}

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

pub(crate) fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key).unwrap_or(false)
}

pub(crate) fn has_prefix(p: &ParamMap, prefix: &str) -> bool {
    p.0.keys().any(|k| k.starts_with(prefix))
}

/// `ListAddString(NextFreeKeyword('Exported Variable'), spec)`, unless the
/// section exports that variable already.
pub(crate) fn add_exported(p: &mut ParamMap, spec: &str) {
    let name = spec.split_whitespace().filter(|w| !w.starts_with('-')).collect::<Vec<_>>().join(" ").to_lowercase();
    for l in 1.. {
        let key = format!("exported variable {l}");
        match p.string(&key) {
            Some(s) => {
                let have = s.split_whitespace().filter(|w| !w.starts_with('-')).collect::<Vec<_>>().join(" ");
                if have.to_lowercase() == name {
                    return;
                }
            }
            None => {
                p.insert(&key, Value::Str(spec.into()));
                return;
            }
        }
    }
}

/// `Save Viscosity`'s nodal fields (`Viscosity`, `Shearrate`, `Viscosity
/// Weight`): zeroed before each assembly, accumulated element by element.
const SAVED_VISCOSITY: [&str; 3] = ["viscosity", "shearrate", "viscosity weight"];

/// `Save Slip`'s nodal fields (`Slip Coefficient`, `Slip Speed`, `Slip
/// Weight`), the same way on the boundary.
const SAVED_SLIP: [&str; 3] = ["slip coefficient", "slip speed", "slip weight"];

/// The `Viscosity` / `Shearrate` fields EffectiveViscosityVec fills, by
/// their kind, wherever such a variable exists (`Save Viscosity` creates
/// nodal ones; an `Exported Variable` may be elemental or on integration
/// points), and whether a nodal one comes with `Viscosity Weight`.
struct ViscFields {
    viscosity: Option<FieldKind>,
    shear_rate: Option<FieldKind>,
    weight: bool,
}

impl ViscFields {
    fn of(ctx: &SolverCtx<'_>) -> Result<Self, SolverError> {
        let kind = |name: &str| -> Result<Option<FieldKind>, SolverError> {
            match ctx.variable(name).map(|v| (v.kind, v.dofs)) {
                None => Ok(None),
                Some((k @ (FieldKind::Nodal | FieldKind::Elemental | FieldKind::Ip), 1)) => Ok(Some(k)),
                Some((k, d)) => Err(SolverError::fatal(
                    CALLER,
                    format!("Invalid field type for \"{name}\"! ({k:?}, {d} dofs)"),
                )),
            }
        };
        let (viscosity, shear_rate) = (kind(SAVED_VISCOSITY[0])?, kind(SAVED_VISCOSITY[1])?);
        let nodal = [viscosity, shear_rate].contains(&Some(FieldKind::Nodal));
        let weight = nodal
            && match ctx.variable(SAVED_VISCOSITY[2]) {
                None => false,
                Some(w) if w.kind == FieldKind::Nodal => true,
                Some(_) => return Err(SolverError::fatal(CALLER, "Invalid field type for \"Viscosity Weight\"!")),
            };
        if weight && viscosity.is_some_and(|k| k != FieldKind::Nodal) {
            return Err(unsupported("Viscosity Weight with a non-nodal Viscosity field"));
        }
        Ok(Self { viscosity, shear_rate, weight })
    }

    fn any(&self) -> bool {
        self.viscosity.is_some() || self.shear_rate.is_some()
    }

    /// The fields zeroed at the start of each assembly.
    fn names(&self) -> impl Iterator<Item = &'static str> + '_ {
        [self.viscosity.is_some(), self.shear_rate.is_some(), self.weight]
            .into_iter()
            .zip(SAVED_VISCOSITY)
            .filter(|(on, _)| *on)
            .map(|(_, n)| n)
    }
}

/// EffectiveViscosityVec's save of element `e`: nodal fields get the
/// integrals against the nodal functions (and the weight), an elemental
/// field the mean over the integration points, an integration point field
/// the values at the points (its slice must have as many). Nothing without
/// a `Viscosity Model`.
fn save_viscosity_fields(
    ctx: &mut SolverCtx<'_>,
    fields: &ViscFields,
    sums: &ViscositySums,
    nodes: &[u32],
    e: ElemId,
) -> Result<(), SolverError> {
    if sums.viscosity_points.is_empty() {
        return Ok(());
    }
    let ngp = sums.viscosity_points.len();
    let saves = [
        (fields.viscosity, SAVED_VISCOSITY[0], &sums.viscosity, &sums.viscosity_points, "Viscosity"),
        (fields.shear_rate, SAVED_VISCOSITY[1], &sums.shear_rate, &sums.shear_rate_points, "Shearrate"),
        (fields.weight.then_some(FieldKind::Nodal), SAVED_VISCOSITY[2], &sums.weight, &Vec::new(), ""),
    ];
    for (kind, name, nodal, points, what) in saves {
        let Some(kind) = kind else { continue };
        let Some(v) = ctx.variable_mut(name) else { continue };
        match kind {
            FieldKind::Nodal => {
                for (&node, x) in nodes.iter().zip(nodal.iter()) {
                    let k = v.perm.map_or(node, |p| p[node as usize]);
                    if k != NO_DOF {
                        v.values[k as usize] += x;
                    }
                }
            }
            FieldKind::Elemental => {
                let k = v.perm.map_or(e.0, |p| p.get(e.0 as usize).copied().unwrap_or(NO_DOF));
                if k == NO_DOF {
                    return Err(SolverError::fatal(CALLER, format!("element {} has no \"{what}\" value", e.0)));
                }
                v.values[k as usize] = points.iter().sum::<f64>() / ngp as f64;
            }
            FieldKind::Ip => {
                let p = v.perm.ok_or_else(|| SolverError::fatal(CALLER, format!("\"{what}\" has no IP table")))?;
                let (a, b) = (p[e.0 as usize] as usize, p[e.0 as usize + 1] as usize);
                if b - a != ngp {
                    return Err(SolverError::fatal(
                        CALLER,
                        format!("Expected {} gauss point for \"{what}\" got {ngp}", b - a),
                    ));
                }
                v.values[a..b].copy_from_slice(points);
            }
            _ => unreachable!("checked in ViscFields::of"),
        }
    }
    Ok(())
}

pub(crate) fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `GetStabilizeFlag`: `Stabilize`, overridden by `Stabilization Method`.
fn stabilize_flag(p: &ParamMap) -> bool {
    let mut s = flag(p, "stabilize");
    if let Some(m) = p.string("stabilization method") {
        match elmer_core::normalize_key(m).as_str() {
            "stabilized" => s = true,
            "bubbles" | "none" => s = false,
            _ => {}
        }
    }
    s
}

/// `Pressure Stabilization`, or its synonym.
fn pressure_stabilization(p: &ParamMap) -> bool {
    flag(p, "pressure stabilization") || stabilize_flag(p)
}

/// The keywords `IncompressibleNSSolver_Init0` and `_init` add to the solver
/// section (`ListAddNew*`: a keyword already there wins). The `Variable`
/// keyword and the `Element` string must be in the section before the mesh
/// and the solver variable are created, so a caller building the model calls
/// this before [`Simulation::setup`](elmer_solver::Simulation::setup);
/// `init` repeats it for the keywords that still take effect afterwards.
pub fn solver_defaults(p: &mut ParamMap, dim: usize, transient: bool) {
    solver_defaults_with(p, dim, transient, true);
}

/// [`solver_defaults`] with the simulation's `Serendipity P Elements`
/// (default true), which picks the bubble count of the MINI element
/// `_Init0` adds without stabilization.
pub fn solver_defaults_with(p: &mut ParamMap, dim: usize, transient: bool, serendipity: bool) {
    if pressure_stabilization(p) {
        add_new(p, "Element", Value::Str("n:1".into()));
    } else {
        let mini = if serendipity {
            "p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:4 -prism b:4 -pyramid b:4"
        } else {
            "p:1 -tri b:1 -tetra b:1 -quad b:4 -brick b:8 -prism b:9 -pyramid b:4"
        };
        add_new(p, "Element", Value::Str(mini.into()));
    }
    // _Init: a bubble element gets its tetra and prism rules.
    if p.string("element").is_some_and(|e| e.contains("b:")) {
        add_new(p, "Element Integration Points", Value::Str("-tetra 24 -prism 85".into()));
    }
    add_new(
        p,
        "Variable",
        Value::Str(format!("Flow Solution[Velocity:{dim} Pressure:1]")),
    );
    add_new(p, "Nonlinear System Norm DOFs", Value::Integer(vec![dim as i32]));
    add_new(p, "Relative Pressure Relaxation", Value::Logical(true));
    add_new(p, "GradP Discretization", Value::Logical(false));
    add_new(p, "Div-Curl Discretization", Value::Logical(false));
    add_new(p, "Bubbles in Global System", Value::Logical(false));
    if let Some(m) = p.string("flow model").map(elmer_core::normalize_key) {
        if m == "stokes" {
            add_new(p, "Stokes Flow", Value::Logical(true));
        }
    }
    // _Init: Save Viscosity exports the viscosity, the shear rate and the
    // weight that normalizes the former.
    if flag(p, "save viscosity") {
        for name in ["Viscosity", "Shearrate", "-nooutput Viscosity Weight"] {
            add_exported(p, name);
        }
    }
    if flag(p, "save slip") {
        for name in ["Slip Coefficient", "Slip Speed", "-nooutput Slip Weight"] {
            add_exported(p, name);
        }
    }
    // _Init: a transient Navier-Stokes run with condensed bubbles takes at
    // least two nonlinear iterations.
    let bubbles = p.string("element").is_some_and(|e| e.contains("b:"));
    if bubbles && transient && !flag(p, "stokes flow") && !flag(p, "bubbles in global system") {
        add_new(p, "Nonlinear System Min Iterations", Value::Integer(vec![2]));
        add_new(p, "Nonlinear System Max Iterations", Value::Integer(vec![2]));
    }
}

/// The incompressible stabilized equal-order solver.
pub struct IncompressibleNsSolver {
    basis: Option<Box<dyn ElementBasis + Send>>,
    quad: Option<Box<dyn Quadrature + Send>>,
    local: LocalSystem,
    /// The condensed bubble velocities per element (`BubbleHistorySetCur`),
    /// `dim` per bubble, and those of the previous timestep.
    bubbles: std::collections::BTreeMap<u32, Vec<f64>>,
    bubbles_prev: std::collections::BTreeMap<u32, Vec<f64>>,
    /// The timestep `bubbles_prev` belongs to.
    bubble_step: Option<i64>,
}

impl Default for IncompressibleNsSolver {
    /// A solver on the `elmer-fe` basis and Gauss rules.
    fn default() -> Self {
        Self {
            basis: None,
            quad: None,
            local: LocalSystem::zeros(0),
            bubbles: Default::default(),
            bubbles_prev: Default::default(),
            bubble_step: None,
        }
    }
}

impl IncompressibleNsSolver {
    pub fn new(basis: Box<dyn ElementBasis + Send>, quad: Box<dyn Quadrature + Send>) -> Self {
        Self {
            basis: Some(basis),
            quad: Some(quad),
            ..Self::default()
        }
    }
}

/// Solver-section options this crate does not port. `pdofs`: the solver
/// has p element dofs (`SolverCtx::solver_dofs`).
fn check_solver_params(p: &ParamMap, pdofs: bool) -> Result<(), SolverError> {
    let element = p.string("element").map(|e| e.trim().to_ascii_lowercase());
    if pressure_stabilization(p) {
        // `p:1` from SolverDofs is the nodal element as well.
        if element.as_deref().is_some_and(|e| e != "n:1" && !(pdofs && e == "p:1")) {
            return Err(unsupported(format!(
                "Element = \"{}\" with Pressure Stabilization (only the nodal \"n:1\" or \"p:1\" element)",
                element.unwrap_or_default()
            )));
        }
    } else {
        // p elements from SolverDofs: Taylor-Hood (the pressure pinned to the
        // nodal one) and the MINI element (velocity bubbles, condensed).
        let Some(e) = element.filter(|e| pdofs && !e.contains("n:1")) else {
            return Err(unsupported(
                "p elements without p dofs (SolverDofs): the default MINI element (condensed velocity \
                 bubbles), Taylor-Hood; only Pressure Stabilization (Element = \"n:1\") is ported then",
            ));
        };
        if !e.starts_with("p:") || (e.split_whitespace().next() == Some("p:1") && !e.contains("b:")) {
            return Err(unsupported(format!("Element = \"{e}\" without Pressure Stabilization")));
        }
    }
    for (key, what) in [
        ("newtonian viscosity condition", "Newtonian Viscosity Condition"),
        ("constant-viscosity start", "Constant-Viscosity Start"),
        ("bubbles in global system", "bubbles in the global system"),
        ("create schur matrix approximation", "Schur matrix approximation"),
    ] {
        if flag(p, key) {
            return Err(unsupported(what));
        }
    }
    if has_prefix(p, "schur operator") {
        return Err(unsupported("Schur operators"));
    }
    if p.get("implicit friction coefficient").is_some() {
        return Err(unsupported("implicit friction"));
    }
    if let Some(s) = p.string("pressure stabilization element size") {
        parse_hmode(s)?;
    }
    IntegrationPoints::from_params(p)?;
    Ok(())
}

/// The rule `GaussPointsAdapt` takes from the solver section for bulk
/// elements: `Element Integration Points` (one count per element family,
/// `ParseElementalGaussRules`) over `Number of Integration Points`, and
/// without a count `Bulk Relative Integration Order` over `Relative
/// Integration Order`. Zero leaves the element its own rule.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct IntegrationPoints {
    base: usize,
    family: [usize; 9],
    rel: i32,
}

impl IntegrationPoints {
    fn from_params(p: &ParamMap) -> Result<Self, SolverError> {
        for (key, what) in [
            ("element relative integration order", "Element Relative Integration Order"),
            ("adaptive integration variable", "adaptive integration"),
        ] {
            if p.get(key).is_some() {
                return Err(unsupported(what));
            }
        }
        if has_prefix(p, "bulk gauss:") {
            return Err(unsupported("the \"bulk gauss:\" namespace of integration rules"));
        }
        let rel = match p.get("bulk relative integration order") {
            Some(_) => p.integer("bulk relative integration order"),
            None => p.integer("relative integration order"),
        };
        let mut out = Self {
            base: p.integer("number of integration points").filter(|&n| n > 0).map_or(0, |n| n as usize),
            rel: rel.unwrap_or(0),
            ..Self::default()
        };
        if let Some(def) = p.string("element integration points") {
            let def = def.to_ascii_lowercase();
            let names = ["-line", "-tri", "-quad", "-tetra", "-pyramid", "-prism", "-brick"];
            for (k, name) in names.iter().enumerate() {
                let Some(j) = def.find(name) else { continue };
                let rest = def[j + name.len()..].trim_start();
                let num: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
                out.family[k + 2] = num.parse().map_err(|_| {
                    SolverError::fatal("ParseElementalGaussRules", format!("Problems reading integer from: {rest}"))
                })?;
            }
        }
        Ok(out)
    }

    /// The count for an element of type `etype`, `None` for its own rule.
    fn for_type(&self, etype: elmer_core::ElementType) -> Option<usize> {
        let n = match self.family.get(etype.0 as usize / 100) {
            Some(&n) if n > 0 => n,
            _ => self.base,
        };
        (n > 0).then_some(n)
    }

    /// `GaussPoints(Element, RelOrder = rel)` of a nodal element when no
    /// count applies: `GaussPoints0` / `GaussPoints2` of elements.def.
    fn nodal_rule(&self, etype: elmer_core::ElementType) -> Result<Option<Vec<elmer_core::QuadPoint>>, SolverError> {
        if self.rel == 0 || self.for_type(etype).is_some() {
            return Ok(None);
        }
        let rule = elmer_fe::gauss_points_rel(etype, self.rel).map_err(|e| SolverError::fatal("GaussPoints", e.to_string()))?;
        Ok(Some(rule.points()))
    }

    /// The point count `GaussPoints(Element, RelOrder = rel)` gives a p
    /// element whose own rule has `n` points: `p1d = NINT(n ** (1/dim)) +
    /// rel` points per direction, a serendipity quadrilateral's tensor count
    /// then mapped to its economic one. Only the tensor families (line,
    /// quadrilateral, brick) are ported, which take the same rule for that
    /// count as for `np` points; the others do not.
    fn p_count(&self, etype: elmer_core::ElementType, n: usize, serendipity: bool) -> Result<Option<usize>, SolverError> {
        if self.rel == 0 || self.for_type(etype).is_some() {
            return Ok(None);
        }
        let dim = match etype.family() {
            2 => 1,
            4 => 2,
            8 => 3,
            _ => {
                return Err(unsupported(format!(
                    "Relative Integration Order on p elements of type {} (simplices, pyramids, prisms)",
                    etype.0
                )))
            }
        };
        let p1d = (n as f64).powf(1.0 / dim as f64).round() as i32 + self.rel;
        if p1d < 1 {
            return Err(SolverError::fatal("GaussPoints", "Number of integration points must remain positive!"));
        }
        let n = (p1d as usize).pow(dim);
        if serendipity && etype.family() == 4 {
            // A tensor product rule mapped to the corresponding economic one.
            let economic = match n {
                9 => 8,
                16 => 12,
                25 => 20,
                36 => 25,
                49 => 36,
                64 => 45,
                81 => 60,
                n => n,
            };
            return Ok(Some(economic));
        }
        Ok(Some(n))
    }
}

fn parse_hmode(s: &str) -> Result<HMode, SolverError> {
    match elmer_core::normalize_key(s).as_str() {
        "shortest edge" => Ok(HMode::Default),
        "longest edge" => Ok(HMode::LongestEdge),
        "volume" => Ok(HMode::Volume),
        other => Err(SolverError::fatal(
            CALLER,
            format!("Unknown \"Pressure Stabilization Element Size\": {other}. Use \"shortest edge\", \"longest edge\" or \"volume\""),
        )),
    }
}

/// Material and body force options this crate does not port.
fn check_body(mat: Option<&ParamMap>, _bf: Option<&ParamMap>) -> Result<(), SolverError> {
    if let Some(m) = mat {
        if let Some(c) = m.string("compressibility model") {
            let c = elmer_core::normalize_key(c);
            if !["incompressible", "thermal", "perfect gas", "perfect gas equation 1"].contains(&c.as_str()) {
                return Err(unsupported(format!("Compressibility Model = {c}")));
            }
        }
        if let Some(v) = m.string("viscosity model") {
            let v = elmer_core::normalize_key(v);
            if !["power law", "carreau", "cross", "powell eyring", "glen", "ke", "k-epsilon", "k-omega", "spalart-allmaras", "sst k-omega"]
                .contains(&v.as_str())
            {
                return Err(unsupported(format!(
                    "Viscosity Model = {v} (only power law, carreau, cross, powell eyring, glen, ke, k-omega, spalart-allmaras, sst k-omega)"
                )));
            }
            // Fatal in the pristine solver ("Parameter > Basis < is required").
            if m.get("yasuda exponent").is_some() {
                return Err(unsupported("yasuda exponent of a Viscosity Model"));
            }
            if v != "power law" && m.get("nominal shear rate").is_some() {
                return Err(unsupported(format!("nominal shear rate of Viscosity Model = {v}")));
            }
        } else if m.get("viscosity model").is_some() {
            return Err(unsupported("Viscosity Model given as other than a string"));
        }
        if m.get("turbulence model").is_some() {
            return Err(unsupported("turbulence model viscosity"));
        }
    }
    Ok(())
}

/// `Gravity` of the Constants as `GravityWork(1:3) * GravityWork(4)` (a
/// direction and a magnitude), else `(0, -9.81, 0)`.
fn gravity(constants: &ParamMap) -> Result<[f64; 3], SolverError> {
    match constants.get("gravity") {
        None => Ok([0.0, -9.81, 0.0]),
        Some(Value::Real { data, .. }) if data.len() >= 4 => Ok(std::array::from_fn(|i| data[i] * data[3])),
        Some(_) => Err(unsupported("Gravity of the Constants other than four reals")),
    }
}

/// The `Temperature` field at `nodes`, `t_ref` where it is not solved
/// (`NodalTemp` of LocalBulkMatrix).
fn nodal_temperature(ctx: &SolverCtx<'_>, nodes: &[u32], t_ref: f64, what: &str) -> Result<Vec<f64>, SolverError> {
    let Some(tv) = ctx.variable("temperature") else {
        return Err(SolverError::fatal(CALLER, format!("{what} requires a solved \"Temperature\" field")));
    };
    Ok(nodes
        .iter()
        .map(|&nn| match tv.perm.map_or(nn, |p| p[nn as usize]) {
            NO_DOF => t_ref,
            k => tv.values[k as usize * tv.dofs],
        })
        .collect())
}

/// The material's `Compressibility Model`, `"thermal"` or `"perfect gas"`
/// (also `Perfect Gas Equation 1`); `None` for an incompressible one.
fn compress_model(mat: Option<&ParamMap>) -> Option<&'static str> {
    match mat.and_then(|m| m.string("compressibility model")).map(elmer_core::normalize_key).as_deref() {
        Some("thermal") => Some("thermal"),
        Some("perfect gas" | "perfect gas equation 1") => Some("perfect gas"),
        _ => None,
    }
}

/// The material's non-newtonian `Viscosity Model` (`EffectiveViscosityVec`),
/// its parameters element constants.
fn viscosity_model(ctx: &SolverCtx<'_>, m: &ParamMap, e: ElemId) -> Result<Option<ViscosityModel>, SolverError> {
    let Some(v) = m.string("viscosity model").map(elmer_core::normalize_key) else { return Ok(None) };
    let c = |key: &str| element_constant(ctx, m, key, e);
    Ok(Some(match v.as_str() {
        "power law" => ViscosityModel::PowerLaw {
            exponent: c("viscosity exponent")?,
            critical: match m.get("critical shear rate") {
                Some(_) => Some(c("critical shear rate")?),
                None => None,
            },
            nominal: match m.get("nominal shear rate") {
                Some(_) => Some(c("nominal shear rate")?),
                None => None,
            },
        },
        "carreau" => ViscosityModel::Carreau {
            difference: c("viscosity difference")?,
            exponent: c("viscosity exponent")?,
            transition: c("viscosity transition")?,
        },
        "cross" => ViscosityModel::Cross {
            difference: c("viscosity difference")?,
            exponent: c("viscosity exponent")?,
            transition: c("viscosity transition")?,
        },
        "powell eyring" => ViscosityModel::PowellEyring {
            difference: c("viscosity difference")?,
            transition: c("viscosity transition")?,
        },
        // TurbulentViscosityVec: `KE Cmu` and `V2-F CT` are ListGetConstReal.
        "ke" | "k-epsilon" => {
            let v2f = m.string("ke model").is_some_and(|s| elmer_core::normalize_key(s) == "v2-f");
            let cmu = ctx.creal(m, "ke cmu")?.unwrap_or(if v2f { 0.22 } else { 0.09 });
            let v2f_ct = match v2f {
                true => Some(ctx.creal(m, "v2-f ct")?.unwrap_or(6.0)),
                false => None,
            };
            ViscosityModel::Turbulent(KeParams { cmu, v2f_ct })
        }
        "spalart-allmaras" => ViscosityModel::SpalartAllmaras,
        "k-omega" => ViscosityModel::KOmega,
        "sst k-omega" => ViscosityModel::Sst,
        "glen" => {
            if m.get("glen enhancement factor function").is_some() {
                return Err(SolverError::fatal(CALLER, "No Glen function API yet!"));
            }
            let or = |key: &str, default: f64| -> Result<f64, SolverError> {
                match m.get(key) {
                    Some(_) => c(key),
                    None => Ok(default),
                }
            };
            let set_arrhenius = m.logical("set arrhenius factor").unwrap_or(false);
            if !set_arrhenius && m.get("relative temperature").is_none() {
                return Err(SolverError::fatal(CALLER, ">Relative Temperature< not given for viscosity model \"glen\""));
            }
            // `ViscDerVec = NewtonRelax * ViscDerVec` (IncompressibleNS.F90:1290, 1569),
            // read with the glen model only.
            if ctx.params().get("viscosity newton relaxation factor").is_some() {
                return Err(unsupported("Viscosity Newton Relaxation Factor"));
            }
            ViscosityModel::Glen(GlenParams {
                exponent: or("glen exponent", 3.0)?,
                critical: match m.get("critical shear rate") {
                    Some(_) => Some(c("critical shear rate")?),
                    None => None,
                },
                arrhenius: match set_arrhenius {
                    true => Some(c("arrhenius factor")?),
                    false => None,
                },
                t_limit: or("limit temperature", -10.0)?,
                rate: [or("rate factor 1", 3.985e-13)?, or("rate factor 2", 1.916e3)?],
                energy: [or("activation energy 1", 60.0e3)?, or("activation energy 2", 139.0e3)?],
                gas_constant: ctx.sim.model.constants.real("gas constant").unwrap_or(8.314),
            })
        }
        other => return Err(unsupported(format!("Viscosity Model = {other}"))),
    }))
}

/// `ListGetElementReal` of a keyword constant over the element (zero when
/// absent).
/// A variable of `TurbulentViscosityVec`'s `InterpVar` at the element's
/// nodes (`Values(Perm(NodeIndexes))`).
fn ke_nodal(ctx: &SolverCtx<'_>, name: &str, e: ElemId) -> Result<Vec<f64>, SolverError> {
    const FROM: &str = "TurbulentViscosityVec";
    let v = ctx.component(name).ok_or_else(|| SolverError::fatal(FROM, format!("Variable not defined: {name}")))?;
    ctx.mesh
        .element(e)
        .nodes
        .iter()
        .map(|&k| {
            let slot = match v.perm {
                Some(p) => p.get(k as usize).copied().unwrap_or(NO_DOF),
                None => k,
            };
            if slot == NO_DOF {
                Err(SolverError::fatal(FROM, format!("element {} has a node outside {name}", e.0)))
            } else {
                Ok(v.get(slot as usize))
            }
        })
        .collect()
}

fn element_constant(ctx: &SolverCtx<'_>, p: &ParamMap, key: &str, e: ElemId) -> Result<f64, SolverError> {
    let v = ctx.real_at_nodes(p, key, e)?.unwrap_or_else(|| vec![0.0]);
    if v.iter().any(|&x| x != v[0]) {
        return Err(unsupported(format!("{key} varying within an element")));
    }
    Ok(v[0])
}

/// Boundary options this crate does not port.
fn check_bc(bc: &ParamMap, var_name: &str) -> Result<(), SolverError> {
    // LocalBoundaryMatrix's Wall Law is ported as the tests reach it: no
    // slip coefficient (which would switch it off), no linear velocity and
    // the normal velocity removed, in Cartesian components.
    if flag(bc, "wall law") {
        for (prefix, what) in [
            ("slip coefficient", "Slip Coefficient"),
            ("friction linear velocity", "Friction Linear Velocity"),
            ("weertman linear velocity", "Weertman Linear Velocity"),
        ] {
            if has_prefix(bc, prefix) {
                return Err(unsupported(format!("Wall Law with {what}")));
            }
        }
        if flag(bc, "friction normal velocity zero") {
            return Err(unsupported("Wall Law with Friction Normal Velocity Zero"));
        }
        if flag(bc, "normal-tangential velocity") || flag(bc, &format!("normal-tangential {var_name}")) {
            return Err(unsupported("Wall Law in normal-tangential coordinates"));
        }
    }
    for (prefix, what) in [
        ("normal slip coefficient", "Normal Slip Coefficient"),
        ("friction coefficient", "Friction Coefficient"),
        ("weertman friction coefficient", "Weertman friction"),
        ("fssa", "FSSA"),
        ("implicit friction", "implicit friction"),
    ] {
        if has_prefix(bc, prefix) {
            return Err(unsupported(what));
        }
    }
    for k in 1..=3 {
        if bc.get(&format!("pressure {k}")).is_some() {
            return Err(unsupported(format!("Pressure {k} (use Surface Traction {k})")));
        }
    }
    Ok(())
}

pub(crate) fn slot_params_mut<'b>(ctx: &'b mut SolverCtx<'_>) -> &'b mut ParamMap {
    let id = ctx.solver_id();
    &mut ctx
        .sim
        .slots
        .iter_mut()
        .find(|s| s.id == id)
        .expect("the running solver has a slot")
        .params
}

pub(crate) fn newton_active(ctx: &SolverCtx<'_>) -> bool {
    let id = ctx.solver_id();
    ctx.sim.slots.iter().find(|s| s.id == id).is_some_and(|s| s.state.newton_active)
}

/// A boundary element of a `Wall Law` BC: its node order (the p element's
/// for p dofs) and its dofs.
struct WallBoundary<'a> {
    e: ElemId,
    nodes: &'a [u32],
    dofs: &'a [u32],
    nsdofs: usize,
    dim: usize,
}

/// `LocalBoundaryMatrix`'s `Wall Law` (IncompressibleNS.F90) added to
/// `local`, which holds the element's other boundary terms: the velocity of
/// the current iterate at the nodes, the parent's `Density` and `Viscosity`
/// (`ListGetElementRealParent`, the left parent else the right) and the
/// `Boundary Layer Thickness`, all element constants.
fn wall_law_local(
    ctx: &SolverCtx<'_>,
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    w: &WallBoundary<'_>,
    local: &mut LocalSystem,
) -> Result<(), SolverError> {
    let e = w.e;
    // ConsistentNormalVector reads a `Normal Vector` variable; without one
    // the normal is NormalVector's.
    let normal_name = ctx.params().string("normal vector name").unwrap_or("normal vector").to_string();
    if ctx.component(&normal_name).is_some() {
        return Err(unsupported("Wall Law with a Normal Vector variable (ConsistentNormalVector)"));
    }
    let el = ctx.mesh.element(e);
    let parent = el.parents.into_iter().flatten().next().ok_or_else(|| unsupported("Wall Law on a boundary with no parent"))?;
    let mat = ctx
        .body_params(parent)
        .and_then(|b| b.material)
        .ok_or_else(|| unsupported("Wall Law on a boundary whose parent has no material"))?;
    let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
    let constant = |p: &ParamMap, key: &str, what: &str| -> Result<f64, SolverError> {
        if p.get(key).is_none() {
            return Err(unsupported(format!("Wall Law without {what}")));
        }
        element_constant(ctx, p, key, e)
    };
    let density = constant(mat, "density", "the parent's Density")?;
    let viscosity = constant(mat, "viscosity", "the parent's Viscosity")?;
    let thickness = constant(bc, "boundary layer thickness", "Boundary Layer Thickness")?;
    let n = el.nodes.len();
    let values = ctx.primary().expect("checked in init").values;
    let velocity: Vec<[f64; 3]> = (0..n)
        .map(|k| std::array::from_fn(|i| if i < w.dim { values[w.dofs[k * w.nsdofs + i] as usize] } else { 0.0 }))
        .collect();
    let xyz = node_xyz(ctx.mesh, w.nodes);
    let inp = WallLawInput { etype: el.etype, xyz: &xyz, dim: w.dim, velocity: &velocity, density, viscosity, thickness };
    let nd = w.dofs.len() / w.nsdofs;
    match ctx.solver_dofs() {
        Some(d) => {
            let pb = d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
            let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
            incompressible_wall_law(&*pb, &rule, nd, &inp, local)?;
        }
        None => incompressible_wall_law(basis, &quad.gauss_points(el.etype, None), nd, &inp, local)?,
    }
    Ok(())
}

/// Parent whose centre orients a boundary normal (`CheckNormalDirection`):
/// the only parent, or at a body-body boundary the one with the higher body.
fn normal_parent(ctx: &SolverCtx<'_>, e: ElemId) -> Option<ElemId> {
    let [left, right] = ctx.mesh.element(e).parents;
    match (left, right) {
        (Some(l), Some(r)) => {
            let body = |x: ElemId| ctx.sim.model.body_of_tag(ctx.mesh.element(x).tag);
            match body(l).cmp(&body(r)) {
                std::cmp::Ordering::Greater => Some(l),
                std::cmp::Ordering::Less => Some(r),
                std::cmp::Ordering::Equal => None,
            }
        }
        (Some(l), None) => Some(l),
        (None, r) => r,
    }
}

/// The basis, rule, node order and dof count of bulk element `e` from the
/// solver's p dofs (`ElementInfo`, `GaussPointsAdapt`, `GetElementNOFDOFs`).
struct PElement {
    basis: Box<dyn ElementBasis + Send + Sync>,
    rule: Vec<elmer_core::QuadPoint>,
    nodes: Vec<u32>,
    nd: usize,
    /// Local bubbles (`GetElementNOFBDOFs`), condensed.
    nb: usize,
}

/// `values` (at `mesh_nodes`) at `nodes` instead.
pub(crate) fn reorder<T: Copy>(values: Vec<T>, mesh_nodes: &[u32], nodes: &[u32]) -> Vec<T> {
    if mesh_nodes == nodes {
        return values;
    }
    nodes
        .iter()
        .map(|n| values[mesh_nodes.iter().position(|m| m == n).expect("same node set")])
        .collect()
}

fn p_element(
    d: &dyn elmer_solver::SolverDofs,
    e: ElemId,
    etype: elmer_core::ElementType,
    rules: &IntegrationPoints,
    serendipity: bool,
) -> Result<PElement, SolverError> {
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let gauss = |m| SolverError::fatal("GaussPoints", m);
    let rule = match rules.for_type(etype) {
        Some(np) => d.element_rule_np(e, np).map_err(gauss)?,
        None => {
            let own = d.element_rule(e).map_err(gauss)?;
            match rules.p_count(etype, own.len(), serendipity)? {
                Some(np) => d.element_rule_np(e, np).map_err(gauss)?,
                None => own,
            }
        }
    };
    Ok(PElement {
        basis: d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?,
        rule,
        nodes: d.element_nodes(e),
        nd: slots.len(),
        nb: d.local_bubbles(e),
    })
}

pub(crate) fn node_xyz(mesh: &dyn elmer_core::MeshView, nodes: &[u32]) -> Vec<[f64; 3]> {
    nodes.iter().map(|&n| mesh.coord(n)).collect()
}

/// `GetElementFamily`.
fn family(etype: elmer_core::ElementType) -> usize {
    etype.family() as usize
}

fn component_names(ctx: &SolverCtx<'_>) -> Result<Vec<String>, SolverError> {
    let spec = ctx
        .params()
        .string("variable")
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no 'Variable'"))?;
    Ok(parse_variable_spec(spec, ctx.params().integer("variable dofs"))?.components)
}

/// The noslip wall code of IncompressibleNSSolver (as FlowSolve.F90:1416):
/// a `Noslip Wall BC` section gets `Velocity i = 0` for the velocity
/// components, which `DefaultDirichletBCs` then applies.
fn noslip_walls(ctx: &mut SolverCtx<'_>, comps: &[String], dim: usize) {
    for bc in ctx.sim.model.boundary_conditions.iter_mut() {
        if flag(bc, "noslip wall bc") {
            for key in comps.iter().take(dim) {
                bc.insert(key, Value::real(0.0));
            }
        }
    }
}

/// `AddEquationBasics` (MainUtils.F90:1241) fills the variable of an
/// `Equation = Navier-Stokes` solver with 1e-6, which initial conditions
/// overwrite; elmer-solver creates it zeroed.
fn navier_stokes_init_value(ctx: &mut SolverCtx<'_>, comps: &[String]) -> Result<(), SolverError> {
    const INIT_VALUE: f64 = 1.0e-6;
    let is_ns = ctx
        .params()
        .string("equation")
        .is_some_and(|e| elmer_core::normalize_key(e) == "navier-stokes");
    if !is_ns {
        return Ok(());
    }
    let dofs = comps.len();
    let n = ctx.primary().map_or(0, |f| f.values.len());
    let mut set = vec![false; n];
    let mut slots = Vec::new();
    let elems: Vec<ElemId> = ctx.active_elements().collect();
    for e in elems {
        let Some(ic) = ctx.body_params(e).and_then(|b| b.initial_condition) else { continue };
        ctx.element_slots(e, &mut slots);
        for (k, key) in comps.iter().enumerate() {
            if ic.get(key).is_some() {
                for &s in &slots {
                    if s != NO_DOF {
                        set[s as usize * dofs + k] = true;
                    }
                }
            }
        }
    }
    let var = ctx
        .primary_mut()
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    for (x, done) in var.values.iter_mut().zip(set) {
        if !done {
            *x = INIT_VALUE;
        }
    }
    Ok(())
}

fn nodal(ctx: &SolverCtx<'_>, p: Option<&ParamMap>, key: &str, e: ElemId, n: usize) -> Result<Vec<f64>, SolverError> {
    Ok(match p {
        Some(p) => ctx.real_at_nodes(p, key, e)?.unwrap_or_else(|| vec![0.0; n]),
        None => vec![0.0; n],
    })
}

impl Solver for IncompressibleNsSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        match ctx.simulation_params().string("coordinate system") {
            None => {}
            Some(s) => {
                let s = elmer_core::normalize_key(s);
                if !s.starts_with("cartesian") && s != "axi symmetric" {
                    return Err(unsupported(format!("Coordinate System = {s} (only Cartesian and Axi Symmetric)")));
                }
            }
        }
        let dim = ctx.mesh.dim();
        let transient = ctx.simulation_params().string("simulation type").is_some_and(|s| {
            elmer_core::normalize_key(s) == "transient"
        });
        {
            let sp = slot_params_mut(ctx);
            let mut copy = sp.clone();
            solver_defaults(&mut copy, dim, transient);
            *sp = copy;
        }
        check_solver_params(ctx.params(), ctx.solver_dofs().is_some())?;
        let dofs = ctx.primary().map(|f| f.dofs);
        if dofs != Some(dim + 1) {
            return Err(unsupported(format!(
                "a flow variable with {dofs:?} dofs in {dim}D (expected velocity components and pressure)"
            )));
        }
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut bodies = Vec::new();
        for e in elems {
            let b = ctx
                .body_params(e)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
            if !bodies.contains(&b.body_id) {
                bodies.push(b.body_id);
                if b.material.is_none() {
                    return Err(SolverError::fatal(CALLER, format!("body {} has no material", b.body_id)));
                }
                check_body(b.material, b.body_force)?;
            }
            if ctx.mesh.element(e).etype.n_nodes() != ctx.mesh.element(e).nodes.len() {
                return Err(unsupported("elements with more nodes than their type"));
            }
        }
        let var_name = ctx.variable_name().unwrap_or_default().to_string();
        for bc in &ctx.sim.model.boundary_conditions {
            check_bc(bc, &var_name)?;
        }
        let comps = component_names(ctx)?;
        navier_stokes_init_value(ctx, &comps)?;
        if self.basis.is_none() {
            self.basis = Some(Box::new(elmer_fe::LagrangeBasis::new(dim)));
        }
        if self.quad.is_none() {
            self.quad = Some(Box::new(elmer_fe::ElmerQuadrature));
        }
        Ok(())
    }

    fn solve(&mut self, ctx: &mut SolverCtx<'_>, dt: f64, transient: bool) -> Result<(), SolverError> {
        let pdofs = ctx.solver_dofs().is_some();
        check_solver_params(ctx.params(), pdofs)?;
        let p = ctx.params().clone();
        let pstab = pressure_stabilization(&p);
        let dim = ctx.mesh.dim();
        let comps = component_names(ctx)?;
        let nsdofs = comps.len();
        if nsdofs != dim + 1 {
            return Err(unsupported(format!("{nsdofs} flow dofs in {dim}D")));
        }

        let linear_assembly = flag(&p, "linear equation");
        let stokes = flag(&p, "stokes flow");
        let gradp = flag(&p, "gradp discretization");
        let div_curl = flag(&p, "div-curl discretization");
        let specific_load = flag(&p, "specific load");
        // Without Pressure Stabilization (Taylor-Hood) LocalBulkMatrix skips the
        // stabilization terms, which a zero tau does exactly.
        let coeff = match pstab {
            true => ctx.creal(&p, "pressure stabilization coefficient")?.unwrap_or(1.0),
            false => 0.0,
        };
        let hmode = match p.string("pressure stabilization element size") {
            Some(s) => parse_hmode(s)?,
            None => HMode::Default,
        };
        let long_edge = flag(ctx.simulation_params(), "stabilization use longest element edge");
        let visc_fields = ViscFields::of(ctx)?;
        let save_slip = flag(&p, "save slip");
        let axisymmetric = ctx
            .simulation_params()
            .string("coordinate system")
            .is_some_and(|s| elmer_core::normalize_key(s) == "axi symmetric");
        let rule_np = IntegrationPoints::from_params(&p)?;
        // `PDefs % Serendipity`: `Serendipity P Elements`, default true.
        let serendipity = ctx.simulation_params().logical("serendipity p elements").unwrap_or(true);

        let max_iter = p.integer("nonlinear system max iterations").unwrap_or(1);
        let mut min_iter = p.integer("nonlinear system min iterations").unwrap_or(1);
        if min_iter > max_iter {
            ctx.warn(CALLER, &format!("\"Nonlinear System Min Iterations\" exceeds max, using: {max_iter}"));
            min_iter = max_iter;
        }

        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();
        let var_name = ctx.variable_name().unwrap_or_default().to_string();
        let mut dofs = Vec::new();
        let (Some(basis), Some(quad)) = (self.basis.as_deref(), self.quad.as_deref()) else {
            return Err(SolverError::fatal(CALLER, "solve before init"));
        };
        // LocalBulkMatrix's basis for the nodal bulk elements.
        let info_vec = elmer_fe::ElementInfoVec { cdim: dim };

        if transient {
            let step = ctx.scalar("timestep").map_or(-1, |t| t.round() as i64);
            if self.bubble_step != Some(step) {
                self.bubbles_prev = self.bubbles.clone();
                self.bubble_step = Some(step);
            }
        }
        // `Block Preconditioner`: the pressure block goes to the child solver
        // `schur`, which the block solver takes as the last block's
        // preconditioning matrix. `Create Schur Matrix Approximation` and
        // `Schur Operator` (refused above) would turn it off.
        let block_prec = flag(&p, "block preconditioner");
        if block_prec {
            ctx.info(CALLER, "Creating pressure block for block preconditioner", 4);
            add_new(slot_params_mut(ctx), "block matrix schur variable", Value::Str(SCHUR.into()));
        }
        let mut pressure_mass = Vec::new();
        let mut schur_local = LocalSystem::zeros(0);
        let mut iter = 0;
        // The line search rejected the step: assemble the iteration again.
        let mut rejected = false;
        while rejected || iter < max_iter {
            if !rejected {
                iter += 1;
            }
            ctx.info(CALLER, "--------------------------------------------------------", 4);
            ctx.info(CALLER, &format!("Nonlinear iteration: {iter:>4}"), 4);
            ctx.info(CALLER, "--------------------------------------------------------", 4);
            ctx.default_initialize()?;
            if block_prec {
                ctx.child_initialize(SCHUR, 1)?;
            }
            // EffectiveViscosityVec zeroes the `Viscosity` / `Shearrate` fields
            // that exist (and `Viscosity Weight` with a nodal one of them);
            // the slip fields go with `Save Slip`.
            let mut zeroed: Vec<&str> = visc_fields.names().collect();
            if save_slip {
                zeroed.extend(SAVED_SLIP);
            }
            for name in zeroed {
                if let Some(v) = ctx.variable_mut(name) {
                    v.values.iter_mut().for_each(|x| *x = 0.0);
                }
            }
            let newton = newton_active(ctx);

            for &e in &elems {
                let el = ctx.mesh.element(e);
                let n = el.nodes.len();
                let pe = match ctx.solver_dofs() {
                    Some(d) => Some(p_element(d, e, el.etype, &rule_np, serendipity)?),
                    None => None,
                };
                let nf = pe.as_ref().map_or(n, |p| p.nd + p.nb);
                // A p element's basis takes its nodes in the order of its dofs
                // (p tetrahedra are reordered); the nodal data follows them.
                let nodes = pe.as_ref().map_or(el.nodes, |p| &p.nodes[..]);
                let xyz = node_xyz(ctx.mesh, nodes);
                let bp = ctx
                    .body_params(e)
                    .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
                let (mat, bf) = (bp.material, bp.body_force);
                check_body(mat, bf)?;

                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    return Err(SolverError::fatal(CALLER, format!("active element {} has nodes outside the system", e.0)));
                }
                let values = ctx.primary().expect("checked in init").values;
                // GetLocalSolution: the condensed bubbles read as zero.
                let solution: Vec<[f64; 4]> = (0..nf)
                    .map(|k| {
                        std::array::from_fn(|i| match dofs.get(k * nsdofs + i) {
                            Some(&d) if i < nsdofs => values[d as usize],
                            _ => 0.0,
                        })
                    })
                    .collect();

                let density = nodal(ctx, mat, "density", e, n)?;
                if density.iter().any(|&d| d != density[0]) {
                    return Err(unsupported("Density varying within an element"));
                }
                let viscosity = reorder(nodal(ctx, mat, "viscosity", e, n)?, el.nodes, nodes);
                let viscosity_model = match mat {
                    Some(m) => viscosity_model(ctx, m, e)?,
                    None => None,
                };
                // The glen model's rate factor from the temperature.
                let glen_fields = match (&viscosity_model, mat) {
                    (Some(ViscosityModel::Glen(g)), Some(m)) if g.arrhenius.is_none() => {
                        let t = reorder(nodal(ctx, Some(m), "relative temperature", e, n)?, el.nodes, nodes);
                        let ehf = match m.get("glen enhancement factor") {
                            Some(_) => reorder(nodal(ctx, Some(m), "glen enhancement factor", e, n)?, el.nodes, nodes),
                            None => vec![1.0; n],
                        };
                        Some((t, ehf))
                    }
                    _ => None,
                };
                // The k-epsilon fields (InterpVar: Values(Perm(NodeIndexes))).
                let ke_fields = match &viscosity_model {
                    Some(ViscosityModel::Turbulent(kp)) => {
                        let at = |name: &str| ke_nodal(ctx, name, e).map(|v| reorder(v, el.nodes, nodes));
                        let v2 = match kp.v2f_ct {
                            Some(_) => Some(at("v2")?),
                            None => None,
                        };
                        Some((at("kinetic energy")?, at("kinetic dissipation")?, v2))
                    }
                    Some(ViscosityModel::KOmega) => {
                        let at = |name: &str| ke_nodal(ctx, name, e).map(|v| reorder(v, el.nodes, nodes));
                        Some((at("kinetic energy")?, at("kinetic dissipation")?, None))
                    }
                    _ => None,
                };
                // The Spalart-Allmaras `Turbulent Viscosity` (InterpVar).
                let sa_fields = match &viscosity_model {
                    Some(ViscosityModel::SpalartAllmaras) => {
                        Some(ke_nodal(ctx, "turbulent viscosity", e).map(|v| reorder(v, el.nodes, nodes))?)
                    }
                    _ => None,
                };
                // The SST k-omega `Kinetic Energy`, `Kinetic Dissipation`
                // and `Wall distance` (InterpVar).
                let sst_fields = match &viscosity_model {
                    Some(ViscosityModel::Sst) => {
                        let at = |name: &str| ke_nodal(ctx, name, e).map(|v| reorder(v, el.nodes, nodes));
                        Some([at("kinetic energy")?, at("kinetic dissipation")?, at("wall distance")?])
                    }
                    _ => None,
                };
                if viscosity_model.is_some() && linear_assembly {
                    return Err(unsupported("Linear Equation with a non-newtonian Viscosity Model"));
                }
                // Body Force `Boussinesq`: the buoyancy of the temperature.
                let boussinesq = match (bf.is_some_and(|b| flag(b, "boussinesq")), mat) {
                    (true, Some(m)) => {
                        let t_ref = element_constant(ctx, m, "reference temperature", e)?;
                        let beta = element_constant(ctx, m, "heat expansion coefficient", e)?;
                        let temp = nodal_temperature(ctx, nodes, t_ref, "Body Force \"Boussinesq\"")?;
                        Some((temp, beta, t_ref, gravity(&ctx.sim.model.constants)?))
                    }
                    (true, None) => return Err(SolverError::fatal(CALLER, "Boussinesq without a material")),
                    _ => None,
                };
                let compress = match (compress_model(mat), mat) {
                    (Some(model), Some(m)) => {
                        if pstab || (transient && stokes) {
                            return Err(unsupported(format!(
                                "Compressibility Model = {model} with Pressure Stabilization or in a transient \
                                 Stokes run"
                            )));
                        }
                        let t_ref = element_constant(ctx, m, "reference temperature", e)?;
                        let model = if model == "thermal" {
                            let beta = element_constant(ctx, m, "heat expansion coefficient", e)?;
                            CompressModel::Thermal { beta, t_ref }
                        } else {
                            if linear_assembly {
                                return Err(unsupported(
                                    "Compressibility Model = Perfect Gas with Linear Equation = True",
                                ));
                            }
                            let gamma = match m.get("specific heat ratio") {
                                Some(_) => element_constant(ctx, m, "specific heat ratio", e)?,
                                None => 5.0 / 3.0,
                            };
                            let cp = element_constant(ctx, m, "heat capacity", e)?;
                            let p_ref = element_constant(ctx, m, "reference pressure", e)?;
                            CompressModel::PerfectGas { gas_constant: (gamma - 1.0) / gamma * cp, p_ref }
                        };
                        let Some(tv) = ctx.variable("temperature") else {
                            return Err(SolverError::fatal(
                                CALLER,
                                "\"Compressibility Model = Thermal\"/\"Perfect Gas\" requires a solved \
                                 \"Temperature\" field",
                            ));
                        };
                        let temp: Vec<f64> = nodes
                            .iter()
                            .map(|&nn| match tv.perm.map_or(nn, |p| p[nn as usize]) {
                                NO_DOF => t_ref,
                                k => tv.values[k as usize * tv.dofs],
                            })
                            .collect();
                        // TempVar % PrevValues(:, 1) at a transient run.
                        let prev = match transient {
                            false => None,
                            true => {
                                let tvar = ctx.sim.vars.get("temperature").expect("looked up above");
                                let Some(pv) = tvar.prev_values.first() else {
                                    return Err(SolverError::fatal(
                                        CALLER,
                                        "a transient compressible run needs the previous Temperature",
                                    ));
                                };
                                let tperm = tvar.perm.as_deref();
                                let p: Vec<f64> = nodes
                                    .iter()
                                    .map(|&nn| match tperm.map_or(nn, |p| p[nn as usize]) {
                                        NO_DOF => t_ref,
                                        k => pv[k as usize * tvar.dofs],
                                    })
                                    .collect();
                                Some(p)
                            }
                        };
                        Some((temp, model, prev))
                    }
                    _ => None,
                };
                let mut load = vec![[0.0; 3]; n];
                if let Some(b) = bf {
                    for i in 0..dim {
                        if let Some(f) = ctx.real_at_nodes(b, &format!("flow bodyforce {}", i + 1), e)? {
                            for (l, v) in load.iter_mut().zip(reorder(f, el.nodes, nodes)) {
                                l[i] = v;
                            }
                        }
                    }
                }

                let (_mk, hk) = { let st = ctx.stab_element(e, dim); elmer_fe::stab_param(st.etype, &st.xyz, st.cdim, long_edge) }
                    .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
                let inp = IncompressibleBulkInput {
                    etype: el.etype,
                    xyz: &xyz,
                    dim,
                    density: density[0],
                    viscosity: &viscosity,
                    load: &load,
                    solution: if linear_assembly { None } else { Some(&solution) },
                    stokes,
                    newton,
                    want_mass: transient && !stokes,
                    gradp,
                    div_curl,
                    specific_load,
                    pstab: PressureStab { coeff, hmode, hk },
                    np: rule_np.for_type(el.etype),
                    axisymmetric,
                    viscosity_model,
                    boussinesq: boussinesq.as_ref().map(|(temperature, beta, t_ref, gravity)| Boussinesq {
                        temperature,
                        beta: *beta,
                        t_ref: *t_ref,
                        gravity: *gravity,
                    }),
                    glen_fields: glen_fields
                        .as_ref()
                        .map(|(t, ehf)| GlenFields { relative_temperature: t, enhancement: ehf }),
                    ke_fields: ke_fields.as_ref().map(|(k, d, v2)| KeFields {
                        kinetic_energy: k,
                        dissipation: d,
                        v2: v2.as_deref(),
                    }),
                    sa_fields: sa_fields.as_deref(),
                    sst_fields: sst_fields.as_ref().map(|[k, w, d]| [&k[..], &w[..], &d[..]]),
                    compress: compress.as_ref().map(|(temperature, model, prev)| Compressibility {
                        temperature,
                        model: *model,
                        transient: prev.as_deref().map(|p| (p, dt)),
                    }),
                };
                let mut sums = ViscositySums::default();
                let want_sums = visc_fields.any().then_some(&mut sums);
                let nd = pe.as_ref().map_or(n, |p| p.nd);
                let want_schur = block_prec.then_some((nd, &mut pressure_mass));
                match &pe {
                    None => {
                        let points = match rule_np.nodal_rule(el.etype)? {
                            Some(points) => points,
                            None => quad.gauss_points(el.etype, inp.np),
                        };
                        let local = &mut self.local;
                        // LocalBulkMatrix takes the basis from ElementInfoVec,
                        // whose metric multiplies by the reciprocal of the
                        // determinant (LocalBoundaryMatrix's ElementInfo
                        // divides). Ported for its path of at most
                        // VECTOR_SMALL_THRESH (9) points.
                        let bulk: &dyn ElementBasis = if points.len() <= 9 { &info_vec } else { basis };
                        incompressible_bulk_local_full(bulk, &points, n, &inp, local, want_sums, want_schur)?
                    }
                    Some(p) => {
                        let local = &mut self.local;
                        incompressible_bulk_local_full(&*p.basis, &p.rule, nf, &inp, local, want_sums, want_schur)?;
                        // LocalBulkMatrix: a Stokes run with bubbles condenses
                        // them and pins nothing; otherwise the pressure is
                        // pinned to the nodal one first.
                        if !(stokes && p.nb > 0) && !pstab {
                            pin_pressure(&mut self.local, n, nsdofs);
                        }
                        if p.nb > 0 && transient && !stokes {
                            // LCondensate with the bubble history (BDF1, whatever
                            // the timestepping method): in place of
                            // Default1stOrderTime.
                            let prev = &ctx.sim.vars.get(&var_name).expect("the primary variable").prev_values;
                            let Some(prev) = prev.first() else {
                                return Err(SolverError::fatal(CALLER, "transient run without a previous timestep"));
                            };
                            let retained = &dofs[..p.nd * nsdofs];
                            let xprev: Vec<f64> = retained.iter().map(|&d| prev[d as usize]).collect();
                            let xl: Vec<f64> = retained.iter().map(|&d| values[d as usize]).collect();
                            let zero = vec![0.0; dim * p.nb];
                            let bprev = self.bubbles_prev.get(&e.0).unwrap_or(&zero);
                            let cur = lcondensate_bdf1(&mut self.local, p.nd, p.nb, dim, dt, &xprev, bprev, &xl)?;
                            self.bubbles.insert(e.0, cur);
                        } else if p.nb > 0 {
                            lcondensate(&mut self.local, p.nd, p.nb, dim)?;
                        }
                    }
                }
                if visc_fields.any() {
                    save_viscosity_fields(ctx, &visc_fields, &sums, nodes, e)?;
                }
                if transient && !stokes && pe.as_ref().is_none_or(|p| p.nb == 0) {
                    ctx.default_first_order_time(&mut self.local, e, dt)?;
                }
                ctx.default_update(&self.local, e)?;
                if block_prec {
                    schur_local.n = nd;
                    schur_local.stiff.clone_from(&pressure_mass);
                    schur_local.force.clear();
                    schur_local.force.resize(nd, 0.0);
                    ctx.child_update(SCHUR, &schur_local, e)?;
                }
            }
            ctx.default_finish_bulk_assembly()?;

            for &e in &bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let el = ctx.mesh.element(e);
                // Skip 101 elements in 2D, and additionally 202's in 3D.
                if family(el.etype) < dim {
                    continue;
                }
                let bc = ctx.bc_params(e).expect("boundary_elements filters on BC");
                check_bc(bc, &var_name)?;
                let n = el.nodes.len();
                let bc = Some(bc);
                let mut ext = nodal(ctx, bc, "normal surface traction", e, n)?;
                if bc.is_some_and(|b| b.get("normal surface traction").is_none()) {
                    ext = nodal(ctx, bc, "external pressure", e, n)?;
                }
                let mut traction = vec![[0.0; 3]; n];
                let mut slip = vec![[0.0; 3]; n];
                for i in 0..3 {
                    let t = nodal(ctx, bc, &format!("surface traction {}", i + 1), e, n)?;
                    let s = nodal(ctx, bc, &format!("slip coefficient {}", i + 1), e, n)?;
                    for k in 0..n {
                        traction[k][i] = t[k];
                        slip[k][i] = s[k];
                    }
                }
                let any = |v: &[f64]| v.iter().any(|&x| x != 0.0);
                // LocalBoundaryMatrix returns before its Save Slip sums only when
                // none of the keywords is given at all.
                let given = |prefix: &str| bc.is_some_and(|b| has_prefix(b, prefix));
                let keyed = ["surface traction", "external pressure", "normal surface traction", "slip coefficient"]
                    .into_iter()
                    .any(given);
                let wall_law = bc.is_some_and(|b| flag(b, "wall law"));
                if !wall_law
                    && !(save_slip && keyed)
                    && !any(&ext)
                    && !traction.iter().any(|t| any(t))
                    && !slip.iter().any(|s| any(s))
                {
                    continue;
                }
                // LocalBoundaryMatrix's n-t form: `Normal-Tangential
                // Velocity`, else `Normal-Tangential <var>`. Its normal is
                // ConsistentNormalVector's, which reads a `Normal Vector`
                // variable when there is one; without, NormalVector's.
                let normal_tangential = bc.is_some_and(|b| match b.logical("normal-tangential velocity") {
                    Some(v) => v,
                    None => flag(b, &format!("normal-tangential {var_name}")),
                });
                if normal_tangential {
                    let normal_name = ctx.params().string("normal vector name").unwrap_or("normal vector").to_string();
                    if ctx.component(&normal_name).is_some() {
                        return Err(unsupported(
                            "normal-tangential boundary loads or slip with a Normal Vector variable (ConsistentNormalVector)",
                        ));
                    }
                }
                let parent_center = normal_parent(ctx, e)
                    .map(|pe| elmer_physics_flow::boundary::element_center(&node_xyz(ctx.mesh, ctx.mesh.element(pe).nodes)));
                // A p boundary element lists its nodes in its parent's edge or
                // face order; its values follow that order.
                let p_nodes = ctx.solver_dofs().map(|d| d.element_nodes(e));
                let nodes = p_nodes.as_deref().unwrap_or(el.nodes);
                let (ext, traction, slip) = (
                    reorder(ext, el.nodes, nodes),
                    reorder(traction, el.nodes, nodes),
                    reorder(slip, el.nodes, nodes),
                );
                let xyz = node_xyz(ctx.mesh, nodes);
                let inp = IncompressibleBoundaryInput {
                    etype: el.etype,
                    xyz: &xyz,
                    dim,
                    traction: &traction,
                    ext_pressure: &ext,
                    slip: &slip,
                    parent_center,
                    np: None,
                    axisymmetric,
                    normal_tangential,
                };
                let mut sums = SlipSums::default();
                match ctx.solver_dofs() {
                    Some(d) => {
                        let pb = d.element_basis(e).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                        let rule = d.element_rule(e).map_err(|m| SolverError::fatal("GaussPoints", m))?;
                        let nd = dofs.len() / nsdofs;
                        let want = save_slip.then_some(&mut sums);
                        incompressible_boundary_local_sums(&*pb, &rule, nd, &inp, &mut self.local, want)?;
                    }
                    None if save_slip => {
                        let points = quad.gauss_points(el.etype, None);
                        incompressible_boundary_local_sums(basis, &points, n, &inp, &mut self.local, Some(&mut sums))?;
                    }
                    None => incompressible_boundary_local(basis, quad, &inp, &mut self.local)?,
                }
                if save_slip {
                    for (name, vals) in [("slip coefficient", &sums.slip), ("slip weight", &sums.weight)] {
                        let Some(v) = ctx.variable_mut(name) else { continue };
                        for (&node, x) in nodes.iter().zip(vals.iter()) {
                            let k = v.perm.map_or(node, |p| p[node as usize]);
                            if k != NO_DOF {
                                v.values[k as usize] += x;
                            }
                        }
                    }
                }
                if wall_law {
                    if save_slip {
                        return Err(unsupported("Wall Law with Save Slip (the slip coefficient sums)"));
                    }
                    if axisymmetric {
                        return Err(unsupported("Wall Law in Axi Symmetric coordinates"));
                    }
                    let wall = WallBoundary { e, nodes, dofs: &dofs, nsdofs, dim };
                    wall_law_local(ctx, basis, quad, &wall, &mut self.local)?;
                }
                ctx.default_update(&self.local, e)?;
            }
            ctx.default_finish_boundary_assembly()?;

            // DefaultDirichletBCs, with the n-t rows; `Noslip Wall BC`
            // sections get `Velocity i = 0` first, as the Fortran adds them.
            noslip_walls(ctx, &comps, dim);
            let (fixed, rows) = ctx.dirichlet_values_with_rows()?;
            ctx.apply_dirichlet_values_with_rows(&fixed, &rows)?;
            if block_prec {
                ctx.child_dirichlet(SCHUR)?;
            }
            let search = ctx.default_linesearch()?;
            rejected = search == LineSearch::Rejected;
            match search {
                LineSearch::Rejected => continue,
                LineSearch::Converged if iter >= min_iter => break,
                _ => {}
            }
            ctx.default_solve()?;

            if ctx.convergence().is_some_and(|c| c.nonlin_converged == 1) && iter >= min_iter {
                break;
            }
        }
        // The saved viscosity as a weighted average where the weight exceeds
        // 1e-20 (the Shearrate is left as summed: the Fortran normalizes a
        // "Strainrate").
        let normalized =
            [("slip weight", "slip coefficient"), ("slip weight", "slip speed"), ("viscosity weight", "viscosity")];
        for (wname, name) in normalized {
            let on = if wname == "slip weight" { save_slip } else { visc_fields.weight };
            if !on {
                continue;
            }
            let weight = ctx.variable(wname).map(|w| w.values.to_vec());
            if let (Some(w), Some(v)) = (weight, ctx.variable_mut(name)) {
                for (x, &wi) in v.values.iter_mut().zip(&w) {
                    if wi > 1.0e-20 {
                        *x /= wi;
                    }
                }
            }
        }
        Ok(())
    }
}
