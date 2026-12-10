//! BatterySolver (`elmerfem/fem/src/modules/BatterySolver/`): the
//! pseudo-two-dimensional lithium battery model of P. Raback and T. Uimonen.
//! Four coupled fields on the cell's 1D (here: line elements in a 2D
//! coordinate system) mesh:
//!
//! * `SolidPhasePot` (SolidPhasePot.F90): the solid phase potential `Phis`
//!   in the electrodes;
//! * `ElectrolytePot` (ElectrolytePot.F90): the electrolyte potential
//!   `Phie`;
//! * `ElectrolyteCons` (ElectrolyteCons.F90): the electrolyte concentration
//!   `Ce`;
//! * `SolidPhaseCons` (SolidPhaseCons.F90): the solid phase concentration,
//!   a 1D radial diffusion problem in a particle at every electrode node,
//!   solved on a line mesh of its own (`1D Mesh Create`, CreateLineMesh of
//!   MeshBasics.F90:7307) whose surface value is `Cs`;
//!
//! coupled through the Butler-Volmer reaction flux `Jli`
//! (`ButlerVolmerUpdate`, BatteryUtils.F90:614), plus `BatteryPost`
//! (BatteryPost.F90): the averages, state of charge and cell voltage.
//!
//! The module's globals (`BatteryModule`, BatteryUtils.F90:60) and the
//! routines' `SAVE` variables are [`State`], one per run. The fields live in
//! the first mesh's variable list, `Cs OneDim` in the line mesh's; the
//! solvers reach the other mesh's list through
//! [`elmer_solver::Simulation::mesh_vars_mut`].
//!
//! Material, boundary and constant keywords are read as constants: a
//! keyword given as a function of other fields is refused. Refused too:
//! `Use Time Average Flux`, `Use Time Average Diffusion` (time histories
//! the module keeps of `Jli` and `Ce`), the 1D mesh of `SolidPhaseCons`
//! read from a file (no `1D Mesh Create`), and a coordinate system other
//! than Cartesian.

mod cons;
mod post;
mod pot;

use std::cell::RefCell;

use elmer_core::{ElemId, ElementRef, ElementType, FieldKind, MeshView, ParamMap, Params, Value, NO_DOF};
use elmer_fe::{element_info, element_info_second, element_type, gauss_points, GaussRule, MetricStatus};
use elmer_fixtures::udf::list_real;
use elmer_solver::{Model, SolverCtx, SolverError, SolverRegistry, Variable, VariableStore};

pub(crate) const LIBRARY: &str = "BatterySolver";

pub(crate) fn register(registry: &mut SolverRegistry) {
    registry.register(LIBRARY, "SolidphasePot", pot::solid_factory);
    registry.register(LIBRARY, "ElectrolytePot", pot::electrolyte_factory);
    registry.register(LIBRARY, "ElectrolyteCons", cons::electrolyte_factory);
    registry.register(LIBRARY, "SolidphaseCons", cons::solid_factory);
    registry.register(LIBRARY, "BatteryPost", post::factory);
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("BatterySolver: {what}"))
}

/// The BatterySolver entry a solver section calls, lowercased.
fn entry_of(section: &ParamMap) -> Option<String> {
    let proc = section.string("procedure")?;
    let mut words = proc.split_whitespace().map(|w| w.trim_matches('"'));
    let lib = words.next()?;
    let entry = words.next()?;
    (lib.eq_ignore_ascii_case(LIBRARY)).then(|| entry.to_ascii_lowercase())
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

/// `ListAddString( Params, NextFreeKeyword('Exported Variable ',Params), name )`.
fn add_exported(p: &mut ParamMap, name: &str) {
    let mut i = 1;
    while p.get(&format!("exported variable {i}")).is_some() {
        i += 1;
    }
    p.insert(&format!("Exported Variable {i}"), Value::Str(name.to_string()));
}

/// `ListGetLogicalAnySolver( Model, key )`.
fn any_solver(model: &Model, key: &str) -> bool {
    model.solvers.iter().any(|s| s.logical(key) == Some(true))
}

/// The `_Init` routines of the BatterySolver procedures, on the solver
/// sections before the run: the variable names, the exported fields, the
/// sensitivities `Linearize Flux` asks for and SolidPhaseCons' own line
/// mesh, which joins `meshes` under its name (`Mesh % Name`).
pub(crate) fn init_sections(
    model: &mut Model,
    meshes: &mut Vec<(String, Box<dyn MeshView>)>,
    log: &dyn elmer_core::Logger,
) -> Result<(), SolverError> {
    STATE.with(|s| *s.borrow_mut() = State::default());
    let save_diff = any_solver(model, "save solid phase diff");
    let study = any_solver(model, "study jli balance");
    let mut have = false;
    for i in 0..model.solvers.len() {
        let Some(entry) = entry_of(&model.solvers[i]) else { continue };
        have = true;
        let p = &mut model.solvers[i];
        let linearize = p.logical("linearize flux") == Some(true);
        match entry.as_str() {
            // SolidPhasePot_Init (SolidPhasePot.F90:8).
            "solidphasepot" => {
                add_new(p, "Variable", Value::Str("PhiS".into()));
                for name in ["Cs", "Cs Ave", "SOC", "Eta", "Jli"] {
                    add_exported(p, name);
                }
                if save_diff {
                    add_exported(p, "Cs Diff");
                }
                if study {
                    for name in ["Jli integral", "Cs init", "Cs err"] {
                        add_exported(p, name);
                    }
                }
                if linearize {
                    add_new(p, "Calculate Phis Sensitivity", Value::Logical(true));
                }
            }
            // ElectrolytePot_init (ElectrolytePot.F90:8).
            "electrolytepot" => {
                add_new(p, "Variable", Value::Str("phiE".into()));
                if linearize {
                    add_new(p, "Calculate Phie Sensitivity", Value::Logical(true));
                }
            }
            // ElectrolyteCons_init (ElectrolyteCons.F90:6).
            "electrolytecons" => {
                add_new(p, "Variable", Value::Str("Ce".into()));
                if linearize {
                    add_new(p, "Calculate Ce Sensitivity", Value::Logical(true));
                }
            }
            // SolidPhaseCons_Init (SolidPhaseCons.F90:11).
            "solidphasecons" => {
                p.insert("1D Active Direction", Value::Integer(vec![1]));
                add_new(p, "1D Mesh Length", Value::real(1.0));
                if p.logical("1d mesh create") != Some(true) {
                    return Err(unsupported("SolidPhaseCons without `1D Mesh Create` (a 1D mesh of its own from a file)"));
                }
                if p.get("mesh").is_some() {
                    return Err(unsupported("SolidPhaseCons with both `Mesh` and `1D Mesh Create`"));
                }
                log.info("SolidPhaseCons_init", "Creating internal 1D mesh", 4);
                let mesh = LineMesh::create(p, log)?;
                p.insert("Mesh", Value::Str(mesh.name.clone()));
                add_new(p, "Variable", Value::Str("Cs OneDim".into()));
                p.insert("Optimize Bandwidth", Value::Logical(false));
                p.insert("Use Global Mass Matrix", Value::Logical(true));
                add_new(p, "Skip Compute Nonlinear Change", Value::Logical(true));
                add_new(p, "Skip Compute Steady State Change", Value::Logical(true));
                if linearize {
                    add_new(p, "Calculate Cs Sensitivity", Value::Logical(true));
                }
                STATE.with(|s| {
                    let mut st = s.borrow_mut();
                    st.sub_x = (0..mesh.x.len()).map(|i| mesh.x[i][0]).collect();
                    st.sub_elems = mesh.elems.clone();
                });
                // `Element % BodyId = BodyId` (MeshBasics.F90:7399) is the body
                // itself, but the run maps element tags through `Target Bodies`.
                if model.body_of_tag(mesh.body) != Some(mesh.body as usize) {
                    return Err(unsupported(&format!("1D Body Id {} with bodies mapped by Target Bodies", mesh.body)));
                }
                meshes.push((mesh.name.clone(), Box::new(mesh)));
            }
            "batterypost" => {}
            other => return Err(unsupported(&format!("procedure {other}"))),
        }
    }
    if have {
        for key in ["use time average flux", "use time average diffusion"] {
            if any_solver(model, key) {
                return Err(unsupported(key));
            }
        }
    }
    Ok(())
}

/// `CreateLineMesh( Params )` (MeshBasics.F90:7307): `1D Number Of
/// Elements` elements of order `1D Element Order` along the axis `1D
/// Active Direction` over `1D Mesh Length`, all of body `1D Body Id`, with
/// no boundary elements. The nodes are equally spaced (`UnitSegmentDivision`
/// without its grading keywords, which are refused).
pub(crate) struct LineMesh {
    name: String,
    x: Vec<[f64; 3]>,
    elems: Vec<Vec<u32>>,
    code: u16,
    body: i32,
}

impl LineMesh {
    fn create(p: &ParamMap, log: &dyn elmer_core::Logger) -> Result<Self, SolverError> {
        log.info("CreateLineMesh", "Creating 1D mesh on-the-fly", 4);
        let order = p.integer("1d element order").unwrap_or(0);
        if !(1..=2).contains(&order) {
            return Err(SolverError::fatal("CreateLineMesh", "1D Element Order should be 1 or 2"));
        }
        let ne = p
            .integer("1d number of elements")
            .filter(|&n| n >= 1)
            .ok_or_else(|| SolverError::fatal("CreateLineMesh", "1D Number Of Elements is missing or < 1"))?;
        let length = p.real("1d mesh length").unwrap_or(1.0);
        let dir = p.integer("1d active direction").unwrap_or(1);
        if dir == 0 || !(-3..=3).contains(&dir) {
            return Err(SolverError::fatal("CreateLineMesh", "1D Active Direction out of range"));
        }
        let body = p.integer("1d body id").unwrap_or(1).max(1);
        let name = p.string("1d mesh name").unwrap_or("1d_mesh").trim().to_string();
        // UnitSegmentDivision's non-uniform divisions (MeshBasics.F90:
        // 9118-9135).
        for key in ["extruded mesh density", "1d mesh density", "extruded mesh ratio", "1d mesh ratio"] {
            if p.get(key).is_some() {
                return Err(unsupported(&format!("CreateLineMesh with {key}")));
            }
        }
        let (order, ne) = (order as usize, ne as usize);
        let nn = ne + 1 + ne * (order - 1);
        let mut v = [0.0; 3];
        v[dir.unsigned_abs() as usize - 1] = 1.0;
        if dir < 0 {
            v = v.map(|c| -c);
        }
        let v = v.map(|c| c * length);
        // UnitSegmentDivision: w(i) = i / n.
        let x = (0..nn)
            .map(|i| {
                let w = i as f64 / (nn - 1) as f64;
                [v[0] * w, v[1] * w, v[2] * w]
            })
            .collect();
        let elems = (0..ne)
            .map(|i| {
                let mut nodes = vec![(i * order) as u32, ((i + 1) * order) as u32];
                for j in 3..=order + 1 {
                    nodes.push((i * order + j - 2) as u32);
                }
                nodes
            })
            .collect();
        log.info("CreateLineMesh", &format!("Number of elements created: {ne}"), 4);
        log.info("CreateLineMesh", &format!("Number of nodes created: {nn}"), 4);
        Ok(LineMesh { name, x, elems, code: 200 + order as u16 + 1, body })
    }
}

impl MeshView for LineMesh {
    fn dim(&self) -> usize {
        1
    }
    fn n_nodes(&self) -> usize {
        self.x.len()
    }
    fn coord(&self, node: u32) -> [f64; 3] {
        self.x[node as usize]
    }
    fn n_bulk(&self) -> usize {
        self.elems.len()
    }
    fn n_boundary(&self) -> usize {
        0
    }
    fn element(&self, e: ElemId) -> ElementRef<'_> {
        ElementRef { etype: ElementType(self.code), nodes: &self.elems[e.0 as usize], tag: self.body, parents: [None, None] }
    }
}

/// The first mesh as the module's routines loop over it (`MainMesh`).
#[derive(Default)]
struct MainMesh {
    x: Vec<f64>,
    elems: Vec<(u16, Vec<u32>, i32)>,
    coords: Vec<[f64; 3]>,
}

/// `BatteryModule`'s globals and the `SAVE` variables of its routines.
#[derive(Default)]
pub(crate) struct State {
    initialized: bool,
    faraday: f64,
    gas: f64,
    use_mean_flux: bool,
    main: MainMesh,
    /// The line mesh (`SubMesh`): node `x` and element nodes.
    sub_x: Vec<f64>,
    sub_elems: Vec<Vec<u32>>,
    anode_weight: Vec<f64>,
    anode_weight_sum: f64,
    cathode_weight_sum: f64,
    mass_mult_1d: Vec<f64>,
    /// `Jli0` of `Use Mean Flux`.
    jli0: Vec<f64>,
    /// ButlerVolmerUpdate's `prevtimestep`.
    bv_prev_timestep: i64,
    /// CellVoltage's `iLeft`, `iRight`.
    cell_nodes: Option<(u32, u32)>,
    spc: cons::SpcSaved,
    post: post::PostSaved,
}

thread_local! {
    static STATE: RefCell<State> = RefCell::new(State::default());
}

fn with_state<R>(f: impl FnOnce(&mut State) -> R) -> R {
    STATE.with(|s| f(&mut s.borrow_mut()))
}

/// `InfoActive( level )`.
fn info_active(ctx: &SolverCtx<'_>, level: i32) -> bool {
    ctx.simulation_params().integer("max output level").unwrap_or(10) >= level
}

/// The first mesh's variable list.
fn main_vars<'a>(ctx: &'a mut SolverCtx<'_>) -> &'a mut VariableStore {
    ctx.sim.mesh_vars_mut(0).expect("the first mesh's variables")
}

fn var<'a>(vars: &'a VariableStore, name: &str) -> Result<&'a Variable, SolverError> {
    vars.get(name).ok_or_else(|| SolverError::fatal("InitializeBattery", format!("Variable \"{name}\" not present!")))
}

fn var_mut<'a>(vars: &'a mut VariableStore, name: &str) -> Result<&'a mut Variable, SolverError> {
    vars.get_mut(name).ok_or_else(|| SolverError::fatal("InitializeBattery", format!("Variable \"{name}\" not present!")))
}

/// `Var % Perm(node)`, 0-based; `None` for 0.
fn perm(v: &Variable, node: u32) -> Option<usize> {
    v.slot(node)
}

/// A constant real keyword (`ListGetCReal`); a non-constant one is refused.
fn creal(p: &ParamMap, key: &str) -> Result<Option<f64>, SolverError> {
    match p.get(key) {
        None => Ok(None),
        Some(Value::Real { data, .. }) if data.len() == 1 => Ok(Some(data[0])),
        Some(Value::Integer(v)) if v.len() == 1 => Ok(Some(f64::from(v[0]))),
        Some(_) => Err(unsupported(&format!("`{key}` given other than as a constant real"))),
    }
}

fn creal_or0(p: &ParamMap, key: &str) -> Result<f64, SolverError> {
    Ok(creal(p, key)?.unwrap_or(0.0))
}

/// The material of the first mesh's body `tag` (`GetMaterial`).
fn material_of(model: &Model, tag: i32) -> Option<&ParamMap> {
    let b = model.body_of_tag(tag)?;
    model.body_params(b)?.material
}

/// One integration point: basis, global gradients, `s * detJ`, and the
/// second derivatives when asked.
struct Ip {
    basis: Vec<f64>,
    dbasis: Vec<[f64; 3]>,
    dd: Vec<[[f64; 3]; 3]>,
    weight: f64,
}

/// `GaussPoints( Element )` and `ElementInfo` at each point
/// (`CoordinateSystemDimension() = cdim`).
fn integration_points(code: u16, xyz: &[[f64; 3]], cdim: usize, second: bool) -> Result<Vec<Ip>, SolverError> {
    let rule = gauss_points(ElementType(code), None).map_err(|e| SolverError::fatal("GaussPoints", e.to_string()))?;
    integration_points_rule(code, xyz, cdim, &rule, second)
}

/// `ElementInfo` at each point of `rule`.
fn integration_points_rule(code: u16, xyz: &[[f64; 3]], cdim: usize, rule: &GaussRule, second: bool) -> Result<Vec<Ip>, SolverError> {
    let def = element_type(code).map_err(|e| SolverError::fatal("ElementInfo", e.to_string()))?;
    let mut status = MetricStatus::default();
    let mut out = elmer_core::BasisEval::default();
    let mut dd = Vec::new();
    let mut ips = Vec::with_capacity(rule.u.len());
    for t in 0..rule.u.len() {
        let uvw = [rule.u[t], rule.v[t], rule.w[t]];
        let r = if second {
            element_info_second(def, xyz, uvw, cdim, &mut status, &mut out, &mut dd)
        } else {
            element_info(def, xyz, uvw, cdim, &mut status, &mut out)
        };
        r.map_err(|e| SolverError::fatal("ElementInfo", e.to_string()))?;
        ips.push(Ip {
            basis: out.basis.clone(),
            dbasis: out.dbasis_dx.clone(),
            dd: if second { dd.clone() } else { Vec::new() },
            weight: rule.s[t] * out.det_j,
        });
    }
    Ok(ips)
}

/// `CoordinateSystemDimension()`, refusing other than Cartesian systems.
fn coordinate_dim(ctx: &SolverCtx<'_>) -> Result<usize, SolverError> {
    let cs = ctx.simulation_params().string("coordinate system").map(elmer_core::normalize_key);
    match cs.as_deref() {
        Some("cartesian 1d") => Ok(1),
        Some("cartesian 2d") => Ok(2),
        Some("cartesian 3d") | Some("cartesian") | None => Ok(3),
        Some(other) => Err(unsupported(&format!("Coordinate System {other}"))),
    }
}

/// `InitializeBattery` (BatteryUtils.F90:82), on the first visit of any
/// BatterySolver procedure, which must run on the first mesh (`MainMesh =>
/// GetMesh()`).
fn initialize_battery(ctx: &mut SolverCtx<'_>, st: &mut State) -> Result<(), SolverError> {
    if st.initialized {
        return Ok(());
    }
    const CALLER: &str = "InitializeBattery";
    let consts = &ctx.sim.model.constants;
    if consts.get("universal gas constant").is_some() {
        return Err(SolverError::fatal(CALLER, "Use keyword \"Gas Constant\", no \"Universal\""));
    }
    st.gas = creal(consts, "gas constant")?.unwrap_or(8.31446261815324);
    st.faraday = creal(consts, "faraday constant")?.unwrap_or(96485.33212);
    st.use_mean_flux = any_solver(&ctx.sim.model, "use mean flux");
    if st.use_mean_flux {
        ctx.info(CALLER, "Using iteration-averaged relaxed Jli flux", 7);
    }
    if ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).is_none_or(|s| s.mesh_ix != 0) {
        return Err(unsupported("a BatterySolver procedure on the 1D mesh visited before those of the first mesh"));
    }
    if st.sub_x.is_empty() {
        return Err(SolverError::fatal(CALLER, "Could not define the 1D submesh!"));
    }
    let mesh = ctx.mesh;
    st.main.x = (0..mesh.n_nodes() as u32).map(|i| mesh.coord(i)[0]).collect();
    st.main.coords = (0..mesh.n_nodes() as u32).map(|i| mesh.coord(i)).collect();
    st.main.elems = (0..mesh.n_bulk() as u32)
        .map(|e| {
            let el = mesh.element(ElemId(e));
            (el.etype.0, el.nodes.to_vec(), el.tag)
        })
        .collect();
    // SetVariablePointers.
    let vars = main_vars(ctx);
    for name in ["phis", "phie", "cs", "ce", "eta", "jli", "cs ave", "soc"] {
        var(vars, name)?;
    }
    // `SubMesh`: the mesh of the solver whose variable is `cs onedim`.
    let n1d = (1..=ctx.sim.model.solvers.len()).find_map(|m| ctx.sim.mesh_vars_mut(m).and_then(|v| v.get("cs onedim")).map(|v| v.values.len()));
    let n1d = n1d.ok_or_else(|| SolverError::fatal(CALLER, "Variable \"Cs Onedim\" not present!"))?;
    st.mass_mult_1d = vec![0.0; n1d];
    calculate_anode_weight(ctx, st)?;
    if st.use_mean_flux {
        st.jli0 = vec![0.0; main_vars(ctx).get("jli").map_or(0, |v| v.values.len())];
    }
    st.initialized = true;
    Ok(())
}

/// `CalculateAnodeWeight` (BatteryUtils.F90:211): the nodal integration
/// weights of the electrodes, positive in the anode, negative in the
/// cathode.
fn calculate_anode_weight(ctx: &mut SolverCtx<'_>, st: &mut State) -> Result<(), SolverError> {
    let cdim = coordinate_dim(ctx)?;
    let jli = var(main_vars(ctx), "jli")?;
    let jperm = jli.perm.clone();
    let mut aw = vec![0.0; jli.values.len()];
    let p = |n: u32| jperm.as_ref().map_or(Some(n as usize), |pm| (pm[n as usize] != NO_DOF).then(|| pm[n as usize] as usize));
    for (code, nodes, tag) in &st.main.elems {
        if nodes.iter().any(|&n| p(n).is_none()) {
            continue;
        }
        let m = material_of(&ctx.sim.model, *tag).ok_or_else(|| SolverError::fatal("CalculateAnodeWeight", "element without a material"))?;
        let anode = m.logical("anode") == Some(true);
        let xyz: Vec<[f64; 3]> = nodes.iter().map(|&n| st.main.coords[n as usize]).collect();
        for ip in integration_points(*code, &xyz, cdim, false)? {
            let w = if anode { ip.weight } else { -ip.weight };
            for (i, &n) in nodes.iter().enumerate() {
                let k = p(n).expect("checked");
                aw[k] += w * ip.basis[i];
            }
        }
    }
    st.anode_weight_sum = masked_sum(aw.iter().copied(), aw.iter().map(|&w| w > 0.0));
    st.cathode_weight_sum = masked_sum(aw.iter().map(|&w| -w), aw.iter().map(|&w| w < 0.0));
    st.anode_weight = aw;
    Ok(())
}

/// `SUM( a, mask )` in array order.
fn masked_sum(a: impl Iterator<Item = f64>, mask: impl Iterator<Item = bool>) -> f64 {
    a.zip(mask).fold(0.0, |s, (x, m)| if m { s + x } else { s })
}

/// `PRINT *` with list-directed reals.
fn print_reals(text: &str, xs: &[f64], tail: &str) {
    let mut line = format!(" {text}");
    for &x in xs {
        line.push_str(&list_real(x));
    }
    line.push_str(tail);
    println!("{line}");
}

/// `VariableRange( Var, Level, AWeight )` (BatteryUtils.F90:269).
fn variable_range(ctx: &SolverCtx<'_>, v: &Variable, level: i32, aw: Option<&[f64]>) {
    if !info_active(ctx, level) {
        return;
    }
    let vals = &v.values;
    match aw {
        Some(aw) => {
            let pos = || vals.iter().zip(aw).filter(|(_, &w)| w > 0.0).map(|(x, w)| x * w);
            let neg = || vals.iter().zip(aw).filter(|(_, &w)| w < 0.0).map(|(x, w)| x * w);
            let mut r = [0.0; 8];
            r[0] = pos().fold(f64::MAX, f64::min);
            r[1] = pos().fold(-f64::MAX, f64::max);
            r[2] = pos().fold(0.0, |s, x| s + x);
            r[3] = r[2] / masked_sum(aw.iter().copied(), aw.iter().map(|&w| w > 0.0));
            print_reals(&format!("Anode range {} (min,max,int,ave):", v.name.to_ascii_lowercase()), &r[..4], "");
            r[4] = neg().fold(f64::MAX, f64::min);
            r[5] = neg().fold(-f64::MAX, f64::max);
            r[6] = -neg().fold(0.0, |s, x| s + x);
            r[7] = -r[6] / masked_sum(aw.iter().copied(), aw.iter().map(|&w| w < 0.0));
            print_reals(&format!("Cathode range for {} (int, ave):", v.name.to_ascii_lowercase()), &r[4..8], "");
        }
        None => {
            let min = vals.iter().copied().fold(f64::MAX, f64::min);
            let max = vals.iter().copied().fold(-f64::MAX, f64::max);
            let ave = vals.iter().fold(0.0, |s, x| s + x) / vals.len() as f64;
            print_reals(&format!("Range for {} (min, max, ave):", v.name.to_ascii_lowercase()), &[min, max, ave], "");
        }
    }
}

/// `ExtremeLeftNode` / `ExtremeRightNode` (BatteryUtils.F90:302, :318),
/// 0-based.
fn extreme_nodes(x: &[f64]) -> (u32, u32) {
    let (mut l, mut r) = (0, 0);
    for i in 1..x.len() {
        if x[i] < x[l] {
            l = i;
        }
    }
    for i in 1..x.len() {
        if x[i] > x[r] {
            r = i;
        }
    }
    (l as u32, r as u32)
}

/// A single-precision literal of the Fortran (`8.0029` is `REAL(4)`).
fn sp(x: f32) -> f64 {
    f64::from(x)
}

/// `y**115` as gfortran `-O2`/`-O3` expands it (`__builtin_powi` with a
/// constant exponent, GCC's `powi_table` chain, checked against
/// `-fdump-tree-optimized`): `y2 y3 y5 y10 y13 y23 y46 y69 y115`.
fn pow115(y: f64) -> f64 {
    let y2 = y * y;
    let y3 = y * y2;
    let y5 = y2 * y3;
    let y10 = y5 * y5;
    let y13 = y10 * y3;
    let y23 = y10 * y13;
    let y46 = y23 * y23;
    let y69 = y46 * y23;
    y46 * y69
}

/// `Uneg(x)` (BatteryUtils.F90:334): the anode equilibrium potential.
fn uneg(x: f64) -> f64 {
    let sqrtx = x.sqrt();
    sp(8.0029) + sp(5.0647) * x - sp(12.578) * sqrtx - sp(8.6322e-4) / x + sp(2.1765e-5) * x * sqrtx
        - sp(0.46016) * (15.0 * (sp(0.06) - x)).exp()
        - sp(0.55364) * (-(sp(2.4326) * (x - sp(0.92)))).exp()
}

/// `Upos(y)` (BatteryUtils.F90:348): the cathode equilibrium potential.
fn upos(y: f64) -> f64 {
    let y2 = y * y;
    let y4 = y2 * y2;
    let y6 = y2 * y4;
    sp(85.6781) * y6 - sp(357.7) * y * y4 + sp(613.89) * y4 - sp(555.65) * y * y2 + sp(281.06) * y2 - sp(76.648) * y
        - sp(0.30987) * (sp(5.657) * pow115(y)).exp()
        + sp(13.1983)
}

/// The material constants of `ButlerVolmer` (its `NewMaterial` block).
struct BvMaterial {
    anode: bool,
    cs_max: f64,
    alpha_a: f64,
    alpha_c: f64,
    k0: f64,
    a_s: f64,
    beta_a: f64,
    beta_c: f64,
}

impl BvMaterial {
    fn read(model: &Model, st: &State, m: &ParamMap) -> Result<Self, SolverError> {
        let t = creal_or0(&model.constants, "ambient temperature")?;
        let anode = m.logical("anode") == Some(true);
        let cathode = m.logical("cathode") == Some(true);
        if !anode && !cathode {
            return Err(unsupported("ButlerVolmer in a material that is neither `Anode` nor `Cathode`"));
        }
        let alpha_a = creal(m, "anodic charge transfer coefficient")?.unwrap_or(0.5);
        let alpha_c = creal(m, "cathodic charge transfer coefficient")?.unwrap_or(0.5);
        Ok(BvMaterial {
            anode,
            cs_max: creal_or0(m, "maximum solid phase concentration")?,
            alpha_a,
            alpha_c,
            k0: creal_or0(m, "kinetic constant")?,
            a_s: interface_surface_area(m)?,
            beta_a: alpha_a * st.faraday / (st.gas * t),
            beta_c: alpha_c * st.faraday / (st.gas * t),
        })
    }
}

/// The derivative `ButlerVolmer` returns besides the flux.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Deriv {
    None,
    Cs,
    Ce,
    Phis,
    Phie,
}

/// `ButlerVolmer(Material, node, Phis, Phie, Cs, Ce, Eta, EtaFixed, dj..)`
/// (BatteryUtils.F90:365): the reaction flux and the derivative asked for
/// (by central differences of 1e-3 relative for `Cs` and `Ce`). Without
/// `eta_fixed` `eta` becomes `Phis - Phie - U(Cs / Cs_max)`.
#[allow(clippy::too_many_arguments)]
fn butler_volmer(m: &BvMaterial, phis: f64, phie: f64, cs: f64, ce: f64, eta: &mut f64, eta_fixed: bool, d: Deriv) -> Result<(f64, f64), SolverError> {
    let eps = 1.0e-3;
    if !eta_fixed {
        let u = if m.anode { uneg(cs / m.cs_max) } else { upos(cs / m.cs_max) };
        *eta = phis - phie - u;
    }
    let c0 = m.a_s * m.k0 * ce.powf(m.alpha_a) * (m.cs_max - cs).powf(m.alpha_a) * cs.powf(m.alpha_c);
    let j = c0 * ((*eta * m.beta_a).exp() - (-*eta * m.beta_c).exp());
    if j.is_nan() {
        return Err(SolverError::fatal("ButlerVolmer", format!("jli {} {c0} {} {} {ce} {cs} {j}", m.a_s, m.k0, m.cs_max - cs)));
    }
    let both = || m.beta_a * (*eta * m.beta_a).exp() + m.beta_c * (-*eta * m.beta_c).exp();
    let der = match d {
        Deriv::None => 0.0,
        Deriv::Phis => c0 * both(),
        Deriv::Phie => -(c0 * both()),
        Deriv::Cs | Deriv::Ce => {
            let x = if d == Deriv::Cs { cs } else { ce };
            let dx = eps * x;
            let eta0 = *eta;
            let (f1, f2) = if d == Deriv::Cs {
                (
                    butler_volmer(m, phis, phie, cs + dx, ce, eta, eta_fixed, Deriv::None)?.0,
                    butler_volmer(m, phis, phie, cs - dx, ce, eta, eta_fixed, Deriv::None)?.0,
                )
            } else {
                (
                    butler_volmer(m, phis, phie, cs, ce + dx, eta, eta_fixed, Deriv::None)?.0,
                    butler_volmer(m, phis, phie, cs, ce - dx, eta, eta_fixed, Deriv::None)?.0,
                )
            };
            *eta = eta0;
            (f1 - f2) / (2.0 * dx)
        }
    };
    Ok((j, der))
}

/// `SolidFluxScaling( Material )` (BatteryUtils.F90:499).
fn solid_flux_scaling(st: &State, m: &ParamMap) -> Result<f64, SolverError> {
    let eps_s = creal_or0(m, "active particle volume fraction")?;
    Ok(1.0 / (3.0 * eps_s * st.faraday))
}

/// `InterfaceSurfaceArea( Material )` (BatteryUtils.F90:523).
fn interface_surface_area(m: &ParamMap) -> Result<f64, SolverError> {
    let r_s = creal_or0(m, "particle radius")?;
    let eps_s = creal_or0(m, "active particle volume fraction")?;
    Ok(3.0 * eps_s / r_s)
}

/// `t_plus`: `Transference Number`, 0.363 by default.
fn transference(model: &Model) -> Result<f64, SolverError> {
    Ok(creal(&model.constants, "transference number")?.unwrap_or(0.363))
}

/// `ElectrolyteFluxScaling` (BatteryUtils.F90:546).
fn electrolyte_flux_scaling(model: &Model, st: &State) -> Result<f64, SolverError> {
    Ok((1.0 - transference(model)?) / st.faraday)
}

/// `EffIonConductivity( Material, Ce )` (BatteryUtils.F90:566).
fn eff_ion_conductivity(m: &ParamMap, ce: f64) -> Result<f64, SolverError> {
    let eps_e = creal_or0(m, "electrolyte volume fraction")?;
    Ok(eps_e * sp(15.8e-4) * ce * (sp(0.85) * (sp(1.0e-3) * ce).powf(sp(1.4))).exp())
}

/// `EffDiffConductivity( Material, Ce )` (BatteryUtils.F90:584).
fn eff_diff_conductivity(model: &Model, st: &State, m: &ParamMap, ce: f64) -> Result<f64, SolverError> {
    let t = creal_or0(&model.constants, "ambient temperature")?;
    let t_plus = transference(model)?;
    let keff_ion = eff_ion_conductivity(m, ce)?;
    Ok(keff_ion * (2.0 * t * st.gas / st.faraday) * (t_plus - 1.0))
}

/// `ButlerVolmerUpdate( Solver )` (BatteryUtils.F90:614): `Jli` (and `Eta`
/// unless `Fixed Overpotential`) at every electrode node, relaxed by
/// `Butler Volmer Relaxation Factor`, with the sensitivities `dJli d<x>`
/// the calling solver's `Calculate <x> Sensitivity` asks for.
fn butler_volmer_update(ctx: &mut SolverCtx<'_>, st: &mut State) -> Result<(), SolverError> {
    const CALLER: &str = "ButlerVolmerUpdate";
    let params = ctx.params().clone();
    if params.logical("skip butler volmer") == Some(true) {
        ctx.info(CALLER, "Skipping update for this solver", 8);
        return Ok(());
    }
    ctx.info(CALLER, "Precomputing flux \"Jli\"", 8);
    let timestep = ctx.sim.vars.scalar("timestep").unwrap_or(0.0) as i64;
    if timestep != st.bv_prev_timestep {
        st.bv_prev_timestep = timestep;
    }
    let eta_fixed = params.logical("fixed overpotential") == Some(true);
    if eta_fixed {
        ctx.info(CALLER, "Using previously computed overpotential", 8);
    }
    let eta_relax = creal(&params, "overpotential relaxation factor")?.unwrap_or(1.0);
    let relax = creal(&params, "butler volmer relaxation factor")?.unwrap_or(1.0);
    const STRS: [(&str, Deriv); 4] = [("Cs", Deriv::Cs), ("Ce", Deriv::Ce), ("Phis", Deriv::Phis), ("Phie", Deriv::Phie)];
    let calc: Vec<bool> = STRS
        .iter()
        .map(|(s, _)| params.logical(&format!("calculate {s} sensitivity")) == Some(true))
        .collect();
    let mut created = Vec::new();
    {
        let vars = main_vars(ctx);
        let jli = var(vars, "jli")?;
        let (n, jperm) = (jli.values.len(), jli.perm.clone());
        for (v, (s, _)) in STRS.iter().enumerate() {
            let name = format!("djli d{}", s.to_ascii_lowercase());
            if calc[v] && vars.get(&name).is_none() {
                let mut sv = Variable::new(&name, FieldKind::Nodal, 1, jperm.clone(), vec![0.0; n]);
                sv.secondary = true;
                vars.add(sv)?;
                created.push(name);
            }
        }
    }
    for name in created {
        ctx.info("ButlerVolmer", &format!("Created sensitivity variable: {name}"), 4);
    }
    // The loop, on copies of the fields it reads and writes.
    // The material constants of each body tag, read before the fields are
    // borrowed (ButlerVolmer's `NewMaterial` block).
    let mut tags: Vec<i32> = st.main.elems.iter().map(|e| e.2).collect();
    tags.sort_unstable();
    tags.dedup();
    let mut mats = Vec::with_capacity(tags.len());
    for &tag in &tags {
        let model = &ctx.sim.model;
        let m = material_of(model, tag).map(|m| BvMaterial::read(model, st, m));
        mats.push((tag, m));
    }
    let vars = ctx.sim.mesh_vars_mut(0).expect("the first mesh's variables");
    let take = |vars: &VariableStore, n: &str| var(vars, n).map(|v| v.values.clone());
    let (phis, phie, cs, ce) = (take(vars, "phis")?, take(vars, "phie")?, take(vars, "cs")?, take(vars, "ce")?);
    let (mut eta, mut jli) = (take(vars, "eta")?, take(vars, "jli")?);
    let mut sens: Vec<Option<Vec<f64>>> = (0..4)
        .map(|v| if calc[v] { vars.get(&format!("djli d{}", STRS[v].0.to_ascii_lowercase())).map(|x| x.values.clone()) } else { None })
        .collect();
    let (jv, csv, phiev, cev) = (var(vars, "jli")?, var(vars, "cs")?, var(vars, "phie")?, var(vars, "ce")?);
    let mut done = vec![false; st.main.x.len()];
    for (_, nodes, tag) in &st.main.elems {
        if nodes.iter().any(|&n| perm(csv, n).is_none()) {
            continue;
        }
        let m = match mats.iter_mut().find(|(t, _)| t == tag).map(|(_, m)| m) {
            Some(Some(Ok(m))) => &*m,
            Some(Some(Err(e))) => return Err(std::mem::replace(e, SolverError::fatal(CALLER, "material error"))),
            _ => return Err(SolverError::fatal(CALLER, "element without a material")),
        };
        for &j in nodes {
            if done[j as usize] {
                continue;
            }
            done[j as usize] = true;
            let k = perm(jv, j).ok_or_else(|| SolverError::fatal(CALLER, "electrode node without Jli"))?;
            let p = |v: &Variable, x: &[f64]| perm(v, j).map(|i| x[i]).ok_or_else(|| SolverError::fatal(CALLER, format!("electrode node without {}", v.name)));
            let (vphis, vphie, vcs, vce) = (phis[k], p(phiev, &phie)?, cs[k], p(cev, &ce)?);
            let mut e = eta[k];
            let mut flux = 0.0;
            if !calc.iter().any(|&c| c) {
                flux = butler_volmer(m, vphis, vphie, vcs, vce, &mut e, eta_fixed, Deriv::None)?.0;
            } else {
                for (v, (_, d)) in STRS.iter().enumerate() {
                    if !calc[v] {
                        continue;
                    }
                    let (f, der) = butler_volmer(m, vphis, vphie, vcs, vce, &mut e, eta_fixed, *d)?;
                    flux = f;
                    let s = sens[v].as_mut().expect("created");
                    s[k] = (1.0 - relax) * s[k] + relax * der;
                }
            }
            jli[k] = (1.0 - relax) * jli[k] + relax * flux;
            if !eta_fixed {
                eta[k] = (1.0 - eta_relax) * eta[k] + eta_relax * e;
            }
        }
    }
    var_mut(vars, "jli")?.values = jli;
    var_mut(vars, "eta")?.values = eta;
    for (v, s) in sens.into_iter().enumerate() {
        if let Some(s) = s {
            var_mut(vars, &format!("djli d{}", STRS[v].0.to_ascii_lowercase()))?.values = s;
        }
    }
    butler_volmer_imbalance(ctx, st, &params, &calc)
}

/// `ButlerVolmerImbalance` (BatteryUtils.F90:785).
fn butler_volmer_imbalance(ctx: &mut SolverCtx<'_>, st: &State, params: &ParamMap, calc: &[bool]) -> Result<(), SolverError> {
    let eta = var(main_vars(ctx), "eta")?.clone();
    variable_range(ctx, &eta, 7, None);
    let correct = params.logical("correct butler volmer fluxes") == Some(true);
    if !(info_active(ctx, 7) || correct) {
        return Ok(());
    }
    let aw = &st.anode_weight;
    let jli = var(main_vars(ctx), "jli")?.values.clone();
    let tot_a = masked_sum(jli.iter().zip(aw).map(|(j, w)| j * w), aw.iter().map(|&w| w > 0.0));
    let tot_c = masked_sum(jli.iter().zip(aw).map(|(j, w)| -j * w), aw.iter().map(|&w| w < 0.0));
    let eq = params.string("equation").unwrap_or("").trim().to_string();
    let flags: String = calc.iter().map(|&c| if c { " T" } else { " F" }).collect();
    print_reals(&format!("Imbalance:{eq}:"), &[(tot_a + tot_c) / (tot_a.abs() + tot_c.abs()), tot_a, tot_c], &flags);
    if correct {
        if tot_a * tot_c >= -1.0e-8 {
            print_reals("Cannot correct flux disbalance:", &[tot_a, tot_c], "");
            return Ok(());
        }
        let corr = (-tot_c / tot_a).sqrt();
        print_reals("Correcting fluxes with coefficients:", &[corr], "");
        let j = &mut var_mut(main_vars(ctx), "jli")?.values;
        for (x, &w) in j.iter_mut().zip(aw) {
            if w > 0.0 {
                *x *= corr;
            } else {
                *x /= corr;
            }
        }
    }
    Ok(())
}

/// `CellVoltage( Solver )` (BatteryUtils.F90:838).
fn cell_voltage(ctx: &mut SolverCtx<'_>, st: &mut State) -> Result<f64, SolverError> {
    let (il, ir) = *st.cell_nodes.get_or_insert_with(|| extreme_nodes(&st.main.x));
    let rf = creal(&ctx.sim.model.constants, "current collector resistance")?
        .ok_or_else(|| SolverError::fatal("CellVoltage", "Requested property \"Current Collector Resistance\" not found"))?;
    let mut cd = None;
    for bc in &ctx.sim.model.boundary_conditions {
        if let Some(c) = creal(bc, "current density")? {
            cd = Some(c);
            break;
        }
    }
    let cd = cd.ok_or_else(|| SolverError::fatal("CellVoltage", "Could not find \"Current Density\" in any BC"))?.abs();
    let average = ctx.params().logical("use average cell voltage") == Some(true);
    let phis = var(main_vars(ctx), "phis")?;
    let (p0, pl) = if average {
        let aw = &st.anode_weight;
        (
            masked_sum(phis.values.iter().zip(aw).map(|(p, w)| p * w), aw.iter().map(|&w| w > 0.0)) / st.anode_weight_sum,
            -masked_sum(phis.values.iter().zip(aw).map(|(p, w)| p * w), aw.iter().map(|&w| w < 0.0)) / st.cathode_weight_sum,
        )
    } else {
        let at = |n: u32| perm(phis, n).map(|k| phis.values[k]).ok_or_else(|| SolverError::fatal("CellVoltage", "end node outside Phis"));
        (at(il)?, at(ir)?)
    };
    Ok(pl - p0 - rf * cd)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The keywords of UnitSegmentDivision that grade the nodes.
    #[test]
    fn graded_line_mesh_is_refused() {
        for key in ["1D Mesh Ratio", "1D Mesh Density", "Extruded Mesh Ratio", "Extruded Mesh Density"] {
            let mut p = ParamMap::new();
            p.insert("1D Element Order", Value::Integer(vec![1]));
            p.insert("1D Number Of Elements", Value::Integer(vec![3]));
            p.insert(key, Value::real(2.0));
            assert!(LineMesh::create(&p, &elmer_core::NullLogger).is_err(), "{key}");
        }
    }

    #[test]
    fn line_mesh_numbers_its_midnodes_last() {
        let mut p = ParamMap::new();
        p.insert("1D Element Order", Value::Integer(vec![2]));
        p.insert("1D Number Of Elements", Value::Integer(vec![3]));
        let m = LineMesh::create(&p, &elmer_core::NullLogger).unwrap();
        assert_eq!(m.n_nodes(), 7);
        assert_eq!(m.elems[1], vec![2, 4, 3]);
        assert_eq!(m.code, 203);
        assert_eq!(m.coord(6), [1.0, 0.0, 0.0]);
        assert!((m.coord(3)[0] - 0.5).abs() < 1e-15);
    }

    #[test]
    fn powi_chain_of_115_is_a_power() {
        let y: f64 = 0.97;
        let rel = (pow115(y) - y.powi(115)).abs() / y.powi(115);
        assert!(rel < 1e-14, "{rel}");
    }

    #[test]
    fn equilibrium_potentials_are_in_range() {
        // The thesis' curves: about 0.1 V on the anode, about 4 V on the cathode.
        assert!((0.0..0.5).contains(&uneg(0.676)));
        assert!((3.5..4.5).contains(&upos(0.442)));
    }

    #[test]
    fn butler_volmer_derivatives_match_differences() {
        let m = BvMaterial { anode: true, cs_max: 16.1e3, alpha_a: 0.5, alpha_c: 0.5, k0: 1.38e-4, a_s: 1.74e6, beta_a: 20.0, beta_c: 20.0 };
        let mut eta = 0.0;
        let (j, d) = butler_volmer(&m, 2.0, 1.9, 8000.0, 1200.0, &mut eta, false, Deriv::Phis).unwrap();
        let mut e2 = 0.0;
        let (j2, _) = butler_volmer(&m, 2.0 + 1e-7, 1.9, 8000.0, 1200.0, &mut e2, false, Deriv::None).unwrap();
        assert!(((j2 - j) / 1e-7 - d).abs() < 1e-4 * d.abs());
        // j goes as ce^alpha_a, so dj/dce = alpha_a*j/ce (the central
        // difference is off by O(1e-6) relative).
        let (_, dce) = butler_volmer(&m, 2.0, 1.9, 8000.0, 1200.0, &mut eta, false, Deriv::Ce).unwrap();
        let want = 0.5 * j / 1200.0;
        assert!((dce - want).abs() < 1e-5 * want.abs(), "{dce} {want}");
    }
}
