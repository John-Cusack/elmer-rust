//! `RichardsSolver` and `RichardsPostprocess` of the `RichardsSolver`
//! module (fem/src/modules/RichardsSolver.F90): the Richards equation for
//! variably saturated porous flow, solved for the total head `H`,
//! `-div(K(psy) grad H) = source`, the matric suction `psy = z - H` taken
//! along the `Active Coordinate` (default the coordinate dimension).
//!
//! **RichardsSolver** (RichardsSolver.F90:283-733): the nonlinear
//! iterations reassemble `LocalBulkMatrix` with the hydraulic conductivity
//! of the `van Genuchten` porosity model (`HydraulicConductivity`, :60) at
//! the matric suction of the previous iterate, until `NonlinConverged`. The
//! exported `Matric Suction` is updated after each unconverged iteration
//! only (:537-541), so it lags the converged head by one iterate, as in the
//! Fortran. `Saturated Initial Guess` runs the first iteration of the first
//! visit with `Nonlinear System Relaxation Factor = 1` (:409-423, :514-517);
//! in a steady run that is all it does.
//!
//! **RichardsPostprocess** (:790): only its `_Init` is ported (the
//! `Richards Flux` variable and the linear system defaults), as the cases
//! that use it never execute it.
//!
//! Refused: transient runs (`WaterContentDerivative`), `Bubbles`,
//! `Discontinuous Galerkin`, the `Brooks and Corey` and default
//! (`Hydraulic Conductivity`) porosity models, a `Richards Flux` boundary
//! condition (whose `LocalBoundaryMatrix`, :676, integrates over an
//! uninitialised `IntegStuff`), non-Cartesian coordinates, p elements, and
//! executing `RichardsPostprocess`.

use std::time::Instant;

use elmer_core::{BasisEval, ElemId, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_solver::{Solver, SolverCtx, SolverError};

const CALLER: &str = "RichardsSolver";
const POST: &str = "RichardsPostprocess";

/// `Procedure = File "RichardsSolver" "RichardsSolver"`.
pub const PROCEDURE: (&str, &str) = ("RichardsSolver", "RichardsSolver");
/// `Procedure = File "RichardsSolver" "RichardsPostprocess"`.
pub const POST_PROCEDURE: (&str, &str) = ("RichardsSolver", "RichardsPostprocess");

fn fatal(m: impl Into<String>) -> SolverError {
    SolverError::fatal(CALLER, m)
}

fn unsupported(what: impl std::fmt::Display) -> SolverError {
    SolverError::Unsupported(format!("{CALLER}: {what}"))
}

fn is(params: &ParamMap, (l, e): (&str, &str)) -> bool {
    elmer_solver::solver::procedure_of(params)
        .is_some_and(|(lib, entry)| lib.eq_ignore_ascii_case(l) && entry.eq_ignore_ascii_case(e))
}

/// `RichardsSolver_Init` (RichardsSolver.F90:243) and
/// `RichardsPostprocess_Init` (:744) on a solver section of either; other
/// sections are left alone. `cdim` is `CoordinateSystemDimension()`.
pub fn solver_defaults(params: &mut ParamMap, cdim: usize) {
    if is(params, PROCEDURE) {
        // :262-265: the DG nodal field is refused by the solver.
        if params.logical("discontinuous galerkin") == Some(true) {
            params.insert("Exported Variable 1", Value::Str("Nodal PressureHead".into()));
        }
        let k = (1..).find(|k| params.get(&format!("exported variable {k}")).is_none()).expect("a free index");
        params.insert(&format!("Exported Variable {k}"), Value::Str("Matric Suction".into()));
        // :271: the sign of the total head equation is opposite to the
        // diffusion convention, and so are the limiter's loads.
        if params.get("limiter load sign negative").is_none() {
            params.insert("Limiter Load Sign Negative", Value::Logical(true));
        }
    } else if is(params, POST_PROCEDURE) {
        if params.get("variable").is_none() {
            params.insert("Variable DOFs", Value::Integer(vec![1]));
            params.insert("Variable", Value::Str("-nooutput flux_temp".into()));
            if cdim == 2 || cdim == 3 {
                params.insert("Exported Variable 1", Value::Str(format!("Richards Flux[Richards Flux:{cdim}]")));
            }
        }
        params.insert("Time derivative order", Value::Integer(vec![0]));
        for (key, value) in [
            ("Linear System Solver", Value::Str("Iterative".into())),
            ("Linear System Iterative Method", Value::Str("cg".into())),
            ("Linear System Preconditioning", Value::Str("diagonal".into())),
            ("Linear System Max Iterations", Value::Integer(vec![500])),
            ("Linear System Residual Output", Value::Integer(vec![10])),
            ("Linear System Convergence Tolerance", Value::real(1.0e-10)),
        ] {
            if params.get(key).is_none() {
                params.insert(key, value);
            }
        }
    }
}

pub fn solver_factory(p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    for key in ["bubbles", "discontinuous galerkin"] {
        if p.logical(key) == Some(true) {
            return Err(unsupported(key));
        }
    }
    Ok(Box::new(Richards { visited: false }))
}

pub fn post_factory(_p: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(RichardsPost))
}

/// `RichardsSolver`; `visited` is its `SAVE`d `SubroutineVisited`.
pub struct Richards {
    visited: bool,
}

pub struct RichardsPost;

/// The `van Genuchten` parameters of `HydraulicConductivity`
/// (`GetConstReal`, zero when absent).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VanGenuchten {
    pub kwsat: f64,
    pub a: f64,
    pub n: f64,
    pub m: f64,
}

impl VanGenuchten {
    /// `HydraulicConductivity` of the van Genuchten model
    /// (RichardsSolver.F90:113-119) at the matric suction `psy`.
    pub fn conductivity(&self, psy: f64) -> f64 {
        let VanGenuchten { kwsat, a, n, m } = *self;
        if psy <= 0.0 {
            kwsat
        } else {
            let x = 1.0 - (a * psy).powf(n * m) * (1.0 + (a * psy).powf(n)).powf(-m);
            kwsat * (x * x) * (1.0 + (a * psy).powf(n)).powf(-m / 2.0)
        }
    }
}

/// The porosity model of a material, read when the material changes
/// (`PrevMaterial` in `HydraulicConductivity`).
fn porosity(ctx: &SolverCtx<'_>, mat: &ParamMap) -> Result<VanGenuchten, SolverError> {
    let model = mat.string("porosity model").map(elmer_core::normalize_key).unwrap_or_default();
    match model.trim_matches('"') {
        "van genuchten" => {
            let get = |k: &str| ctx.creal(mat, k).map(|v| v.unwrap_or(0.0));
            Ok(VanGenuchten {
                kwsat: get("saturated hydraulic conductivity")?,
                a: get("van genuchten alpha")?,
                n: get("van genuchten n")?,
                m: get("van genuchten m")?,
            })
        }
        "brooks and corey" => Err(unsupported("Porosity Model = Brooks and Corey")),
        _ => Err(unsupported("a Porosity Model other than van Genuchten (nodal Hydraulic Conductivity)")),
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |s, (x, y)| s + x * y)
}

/// The weight `s * detJ`, basis and its gradient at one Gauss point.
pub struct GaussPoint {
    pub s: f64,
    pub basis: Vec<f64>,
    pub dbasis: Vec<[f64; 3]>,
}

/// `LocalBulkMatrix` (RichardsSolver.F90:589) of a steady run without
/// bubbles: `STIFF = -K grad(q).grad(p)`, `FORCE = source p`, summed over
/// the element's default Gauss points.
pub fn local_bulk(
    gauss: &[GaussPoint],
    dim: usize,
    model: &VanGenuchten,
    matric: &[f64],
    source: &[f64],
    local: &mut LocalSystem,
) {
    let n = matric.len();
    for GaussPoint { s, basis: b, dbasis: g } in gauss {
        let s = *s;
        let ip_cond = model.conductivity(dot(&b[..n], matric));
        let ip_source = dot(&source[..n], &b[..n]);
        for p in 0..n {
            for q in 0..n {
                let sum = (0..dim).fold(0.0, |acc, i| acc + g[q][i] * g[p][i]);
                local.stiff[p * n + q] -= s * ip_cond * sum;
            }
            local.force[p] += s * ip_source * b[p];
        }
    }
}

impl Solver for Richards {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, transient: bool) -> Result<(), SolverError> {
        let vname = ctx.variable_name().unwrap_or_default().to_string();
        ctx.info(CALLER, &format!("RichardsSolver for variable {vname}"), 3);
        if transient {
            return Err(unsupported("transient runs (WaterContentDerivative)"));
        }
        if ctx.simulation_params().string("coordinate system").is_some_and(|c| !elmer_core::normalize_key(c).starts_with("cartesian")) {
            return Err(unsupported("non-Cartesian coordinates"));
        }
        let p = ctx.params().clone();
        let cdim = ctx.mesh.dim();
        let dim = elmer_fe::CoordinateSystem::from_keyword(ctx.simulation_params().string("coordinate system"), cdim)
            .map_or(cdim, |c| c.dim);
        // :351-359: x, y or z; anything else is z.
        let active = match p.integer("active coordinate").unwrap_or(dim as i32) {
            1 => 0,
            2 => 1,
            _ => 2,
        };
        let (dofs, perm) = {
            let v = ctx.primary().ok_or_else(|| fatal("no variable"))?;
            (v.dofs, v.perm.map(|q| q.to_vec()))
        };
        if dofs != 1 {
            return Err(fatal("RichardsSolver is for a scalar variable"));
        }
        if ctx.variable("matric suction").is_none_or(|v| v.dofs != 1) {
            return Err(fatal("Matric Suction is missing"));
        }
        if ctx.solver_dofs().is_some() {
            return Err(unsupported("p elements (GetElementNOFDOFs > nodes)"));
        }
        if ctx.sim.model.boundary_conditions.iter().any(|b| b.get("richards flux").is_some()) {
            return Err(unsupported("a Richards Flux boundary condition (LocalBoundaryMatrix without Gauss points)"));
        }
        let iterations = match p.integer("nonlinear system max iterations") {
            Some(i) => i,
            None => {
                ctx.warn(CALLER, "No >Nonlinear System Max Iterations< found. Setting 1");
                1
            }
        };
        let hcoord: Vec<f64> = (0..ctx.mesh.n_nodes() as u32).map(|k| ctx.mesh.coord(k)[active]).collect();
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let mut be = BasisEval::default();
        let (mut totat, mut totst) = (0.0, 0.0);
        for iter in 1..=iterations {
            let at0 = Instant::now();
            ctx.info(CALLER, " ", 6);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, &format!("Nonlinear iteration no.{iter:>4} of{iterations:>4}"), 4);
            ctx.info(CALLER, "-------------------------------------", 4);
            ctx.info(CALLER, " ", 6);
            ctx.info(CALLER, "Starting Assembly...", 6);

            let init_solution = iter == 1 && !self.visited && p.logical("saturated initial guess") == Some(true);
            let mut reset_relax = None;
            if init_solution {
                let key = "nonlinear system relaxation factor";
                if let Some(relax) = ctx.creal(ctx.params(), key)? {
                    ctx.set_param(key, Value::real(1.0));
                    reset_relax = Some(relax);
                }
            }

            ctx.default_initialize()?;
            let head_all: Vec<f64> = ctx.primary().expect("checked").values.to_vec();
            let mut mat_old: Option<usize> = None;
            let mut model = VanGenuchten { kwsat: 0.0, a: 0.0, n: 0.0, m: 0.0 };
            for &e in &elems {
                let el = ctx.mesh.element(e);
                let nodes = el.nodes.to_vec();
                let etype = el.etype;
                let n = nodes.len();
                let (mat_id, mat, bf) = {
                    let bp = ctx.body_params(e).ok_or_else(|| fatal("an element without a body"))?;
                    let mat = bp.material.cloned().ok_or_else(|| fatal("a body without a Material"))?;
                    let mat_id = bp.body.integer("material").unwrap_or(0) as usize;
                    (mat_id, mat, bp.body_force.cloned())
                };
                let source = match &bf {
                    Some(bf) => ctx.real_at_nodes(bf, "richards source", e)?.unwrap_or_else(|| vec![0.0; n]),
                    None => vec![0.0; n],
                };
                // GetScalarLocalSolution: zero off the permutation.
                let head: Vec<f64> = nodes
                    .iter()
                    .map(|&k| {
                        let s = perm.as_ref().map_or(k, |q| q[k as usize]);
                        if s == NO_DOF {
                            0.0
                        } else {
                            head_all[s as usize]
                        }
                    })
                    .collect();
                let matric: Vec<f64> = nodes.iter().zip(&head).map(|(&k, h)| hcoord[k as usize] - h).collect();
                if mat_old != Some(mat_id) {
                    mat_old = Some(mat_id);
                    model = porosity(ctx, &mat)?;
                }
                let xyz: Vec<[f64; 3]> = nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
                let fe = ctx.sim.backends.fe.as_ref().ok_or_else(|| fatal("no FE backend"))?;
                let mut gauss: Vec<GaussPoint> = Vec::new();
                for qp in fe.quadrature.gauss_points(etype, None) {
                    fe.basis.eval(etype, &xyz, qp.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                    gauss.push(GaussPoint { s: qp.weight * be.det_j, basis: be.basis[..n].to_vec(), dbasis: be.dbasis_dx[..n].to_vec() });
                }
                let mut local = LocalSystem::zeros(n);
                local_bulk(&gauss, dim, &model, &matric, &source, &mut local);
                ctx.default_update(&local, e)?;
            }
            ctx.default_finish_bulk_assembly()?;
            ctx.default_finish_boundary_assembly()?;
            ctx.info(CALLER, "Assembly done", 6);
            ctx.default_dirichlet()?;
            ctx.info(CALLER, "Dirichlet conditions done", 6);

            let at = at0.elapsed().as_secs_f64();
            let st0 = Instant::now();
            ctx.default_solve()?;
            if let Some(relax) = reset_relax {
                ctx.set_param("nonlinear system relaxation factor", Value::real(relax));
            }
            let st = st0.elapsed().as_secs_f64();
            totat += at;
            totst += st;
            ctx.info(CALLER, &format!("iter: {iter:>4} Assembly: (s){at:>8.2}{totat:>8.2}"), 4);
            ctx.info(CALLER, &format!("iter: {iter:>4} Solve:    (s){st:>8.2}{totst:>8.2}"), 4);

            if ctx.convergence().is_some_and(|c| c.nonlin_converged == 1) {
                ctx.info(
                    CALLER,
                    &format!("Nonlinear iteration converged after {iter:>6} out of max {iterations:>6} iterations"),
                    4,
                );
                break;
            }

            // :537-541: the matric suction of this iterate, for the next,
            // at the total head's own index `j`.
            let head_all: Vec<f64> = ctx.primary().expect("checked").values.to_vec();
            let ms = ctx.variable_mut("matric suction").expect("checked");
            for (i, &y) in hcoord.iter().enumerate() {
                let j = perm.as_ref().map_or(i as u32, |q| q[i]);
                if j == NO_DOF {
                    continue;
                }
                let slot = ms.values.get_mut(j as usize).ok_or_else(|| fatal("Matric Suction is shorter than the total head"))?;
                *slot = y - head_all[j as usize];
            }
            self.visited = true;
        }
        if ctx.convergence().is_some_and(|c| c.nonlin_converged == 0) {
            ctx.warn(CALLER, "Maximum nonlinear iterations reached, but system not converged");
        }
        Ok(())
    }
}

impl Solver for RichardsPost {
    fn solve(&mut self, _ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        Err(SolverError::Unsupported(format!("{POST}: computing the flux (only its _Init is ported)")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const VG: VanGenuchten = VanGenuchten { kwsat: 5.0e-7, a: 100.0, n: 1.4, m: 0.3 };

    /// Saturated (`psy <= 0`): the saturated conductivity; unsaturated: the
    /// van Genuchten curve, below it and decreasing.
    #[test]
    fn van_genuchten_conductivity() {
        assert_eq!(VG.conductivity(0.0), 5.0e-7);
        assert_eq!(VG.conductivity(-3.0), 5.0e-7);
        let (k1, k2) = (VG.conductivity(0.01), VG.conductivity(0.1));
        assert!(k1 < 5.0e-7 && k2 < k1 && k2 > 0.0, "{k1} {k2}");
        // a psy = 1: (1 - 1 * 2^-0.3)^2 * 2^-0.15.
        let x: f64 = 1.0 - 2f64.powf(-0.3);
        let want = 5.0e-7 * (x * x) * 2f64.powf(-0.15);
        assert!((VG.conductivity(0.01) - want).abs() <= 1e-22, "{} {want}", VG.conductivity(0.01));
    }

    /// One Gauss point of a two-node element: `STIFF = -s K g g^T` with
    /// rows summing to zero, `FORCE = s source b`.
    #[test]
    fn bulk_matrix_is_minus_k_laplacian() {
        let gauss = [GaussPoint { s: 2.0, basis: vec![0.5, 0.5], dbasis: vec![[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]] }];
        let mut local = LocalSystem::zeros(2);
        local_bulk(&gauss, 1, &VG, &[-1.0, -1.0], &[3.0, 3.0], &mut local);
        assert_eq!(local.stiff, vec![-1.0e-6, 1.0e-6, 1.0e-6, -1.0e-6]);
        assert_eq!(local.force, vec![3.0, 3.0]);
    }

    /// The `_Init` keywords of both entry points.
    #[test]
    fn init_adds_exports_and_defaults() {
        let mut p = ParamMap::new();
        p.insert("Procedure", Value::Str("\"RichardsSolver\" \"RichardsSolver\"".into()));
        p.insert("Exported Variable 1", Value::Str("x".into()));
        solver_defaults(&mut p, 2);
        assert_eq!(p.string("exported variable 2"), Some("Matric Suction"));
        assert_eq!(p.logical("limiter load sign negative"), Some(true));

        let mut q = ParamMap::new();
        q.insert("Procedure", Value::Str("\"RichardsSolver\" \"RichardsPostprocess\"".into()));
        q.insert("Linear System Convergence Tolerance", Value::real(1.0e-12));
        solver_defaults(&mut q, 2);
        assert_eq!(q.string("variable"), Some("-nooutput flux_temp"));
        assert_eq!(q.string("exported variable 1"), Some("Richards Flux[Richards Flux:2]"));
        assert_eq!(q.real("linear system convergence tolerance"), Some(1.0e-12));
        assert_eq!(q.string("linear system iterative method"), Some("cg"));
    }
}
