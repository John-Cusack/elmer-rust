//! `StatElecSolver`: the `Procedure = "StatElecSolve" "StatElecSolver"`
//! solver, driving the kernels of [`crate::statelec`] through [`SolverCtx`]
//! the way `StatElecSolver` (StatElecSolve.F90:252) drives its assembly and
//! `StatElecSolver_post` (:1010) drives the field recovery.

use std::sync::Arc;

use elmer_core::{
    ElemId, ElementBasis, FieldKind, LocalSystem, ParamMap, Params, Quadrature, Value, NO_DOF,
};
use elmer_solver::sim::node_order_perm;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry, Variable};

use crate::common::{
    axisymmetric, fe_provider, init_dirichlet, real_at_nodes, slot_mut, unsupported,
};
use crate::post::{self, Derived, PostField, PostSpec};
use crate::potential::{Coefficient, PostConfig, PotentialPostLocal};
use crate::statelec::{
    stat_elec_boundary_local, stat_elec_boundary_local_with, stat_elec_bulk_local, stat_elec_bulk_local_piezo,
    stat_elec_bulk_local_with, PiezoAtNodes, StatElecAtNodes, StatElecBcAtNodes, StatElecConfig, StatElecInfinity, PHYSICAL_EPS0,
};
use crate::{STAT_ELEC_PROCEDURE, STAT_ELEC_VEC_PROCEDURE};

const CALLER: &str = "StatElecSolver";

/// Registers `("StatElecSolve", "StatElecSolver")`.
pub fn register(registry: &mut SolverRegistry) {
    registry.register(
        STAT_ELEC_PROCEDURE.0,
        STAT_ELEC_PROCEDURE.1,
        stat_elec_factory,
    );
    // StatElecSolveVec is a thin front for StatElecSolve that injects the
    // physical vacuum permittivity, which this solver defaults to anyway.
    registry.register(
        STAT_ELEC_VEC_PROCEDURE.0,
        STAT_ELEC_VEC_PROCEDURE.1,
        stat_elec_factory,
    );
}

/// [`SolverFactory`](elmer_solver::SolverFactory) for [`StatElecSolver`]. Fails
/// with `NotWired` until [`install_fe`](crate::install_fe) has been called.
pub fn stat_elec_factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    let (basis, quad) = fe_provider()?();
    Ok(Box::new(StatElecSolver::new(basis, quad)))
}

pub struct StatElecSolver {
    basis: Box<dyn ElementBasis + Send>,
    quad: Box<dyn Quadrature + Send>,
    local: LocalSystem,
    post: PotentialPostLocal,
    /// RefineMesh's state (`Adaptive Mesh Refinement`).
    refine: elmer_adaptive::RefineState,
    /// `StatElecSolver_post` owed to the mesh RefineMesh moved to: the
    /// core runs it after the solver, on the new mesh (MainUtils.F90:5504).
    post_pending: bool,
}

impl StatElecSolver {
    pub fn new(basis: Box<dyn ElementBasis + Send>, quad: Box<dyn Quadrature + Send>) -> Self {
        Self {
            basis,
            quad,
            local: LocalSystem::zeros(0),
            post: PotentialPostLocal::default(),
            refine: Default::default(),
            post_pending: false,
        }
    }
}

const POST_FIELDS: [PostField; 5] = [
    PostField {
        name: "nodal energy density",
        flag: "calculate nodal energy",
        field_type: 1,
        nodal: true,
    },
    PostField {
        name: "electric energy density",
        flag: "calculate electric energy",
        field_type: 1,
        nodal: false,
    },
    PostField {
        name: "nodal electric flux",
        flag: "calculate nodal flux",
        field_type: 2,
        nodal: true,
    },
    PostField {
        name: "electric flux",
        flag: "calculate electric flux",
        field_type: 2,
        nodal: false,
    },
    PostField {
        name: "electric field",
        flag: "calculate electric field",
        field_type: 3,
        nodal: false,
    },
];

const POST: PostSpec = PostSpec {
    caller: "StatElecSolver_post",
    fields: &POST_FIELDS,
    total_factor: 0.5,
    total_key: "res: Electric Energy",
    potential_difference_key: Some("res: Potential Difference"),
    derived: Derived::Capacitance("RES: Effective Capacitance"),
    weight_eps: f64::MIN_POSITIVE,
    control_total: "energy control",
    control_flux: "charge control",
    scaling_key: "RES: StatElec Scaling",
    scale_on_control: false,
};

fn flag(p: &ParamMap, key: &str) -> bool {
    p.logical(key) == Some(true)
}

/// Refuses what this port does not implement, instead of dropping it.
fn check_supported(ctx: &SolverCtx<'_>) -> Result<(), SolverError> {
    let p = ctx.params();
    for (key, reason) in [
        (
            "legacy assembly",
            "the legacy StatElecSolveLegacy assembly is not ported",
        ),
        (
            "calculate elemental fields",
            "elemental (-dg) fields are not ported",
        ),
        (
            "average within materials",
            "DG body averaging is not ported",
        ),
    ] {
        if flag(p, key) {
            return Err(unsupported(format!("Solver keyword \"{key}\""), reason));
        }
    }
    if p.integer("relative integration order")
        .is_some_and(|n| n != 0)
    {
        return Err(unsupported(
            "Solver keyword \"Relative Integration Order\"",
            "the quadrature takes a point count, not an order",
        ));
    }
    if p.integer("variable dofs") == Some(2) {
        return Err(unsupported(
            "complex-valued potential (Variable DOFs = 2)",
            "the complex assembly needs Linear System Complex in DefaultSolve",
        ));
    }
    let model = &ctx.sim.model;
    for m in &model.materials {
        if m.get("relative permittivity im").is_some() {
            return Err(unsupported(
                "Material keyword \"Relative Permittivity Im\"",
                "the complex assembly needs Linear System Complex in DefaultSolve",
            ));
        }
    }
    for bc in &model.boundary_conditions {
        // StatElecSolver_init (StatElecSolve.F90:233).
        if bc.get("infinity bc").is_some() {
            return Err(SolverError::fatal(
                "StatElecSolver_init",
                "Use \"Electric Infinity BC\" instead of \"Infinity BC\"",
            ));
        }
        // CheckNormalDirection's `OutBody` is not set by this port.
        if flag(bc, "electric infinity bc") && bc.get("normal target body").is_some() {
            return Err(unsupported(
                "Boundary Condition \"Electric Infinity BC\" with \"Normal Target Body\"",
                "the normal is turned away from the parent with the larger body id",
            ));
        }
    }
    Ok(())
}

fn eps0(ctx: &SolverCtx<'_>) -> f64 {
    ctx.constants()
        .real("permittivity of vacuum")
        .unwrap_or(PHYSICAL_EPS0)
}

impl Solver for StatElecSolver {
    /// `StatElecSolver_init` (StatElecSolve.F90:129): the `Variable` default,
    /// the exported postprocessing fields on the solver's permutation, and
    /// `Time Derivative Order = 0`. The framework has no hook ahead of
    /// variable creation, so the variable and the time order are settled here.
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        // StatElecSolve.F90:211: `Calculate Capacitance Matrix` is the
        // library's constraint-mode lumping (`Capacitance Body`).
        if ctx.params().logical("calculate capacitance matrix") == Some(true) {
            ctx.info(
                "StatElecSolver_init",
                "Using Constraint Modes functionality for Capacitance Matrix",
                4,
            );
            elmer_solver::constraint_modes_lumping(ctx, &elmer_solver::CAPACITANCE);
        }
        check_supported(ctx)?;
        axisymmetric(ctx)?;
        let dim = ctx.mesh.dim();

        if ctx.params().get("variable").is_none() {
            if ctx
                .params()
                .string("element")
                .is_some_and(|e| elmer_core::normalize_key(e) != "n:1")
            {
                return Err(unsupported(
                    "Element without a Variable keyword",
                    "the default potential variable is created nodal",
                ));
            }
            let mesh = ctx.mesh;
            let id = ctx.solver_id();
            let sim = &mut *ctx.sim;
            let slot = sim
                .slots
                .iter()
                .find(|s| s.id == id)
                .expect("the running solver has a slot");
            let perm = match &sim.backends.assembly {
                Some(b) => b.build_perm_for(mesh, &slot.active, &slot.params)?,
                None => node_order_perm(mesh, &slot.active),
            };
            let perm_arc: Arc<[u32]> = perm.perm.into();
            let v = Variable::new(
                "potential",
                FieldKind::Nodal,
                1,
                Some(perm_arc.clone()),
                vec![0.0; perm.n_slots],
            );
            let id = ctx.sim.vars.add(v)?;
            let slot = slot_mut(ctx);
            slot.variable = Some(id);
            slot.perm = Some(perm_arc);
        }

        {
            let v = ctx
                .primary()
                .ok_or_else(|| SolverError::fatal(CALLER, "solver has no potential variable"))?;
            if v.dofs != 1 {
                return Err(unsupported(
                    format!("variable \"{}\" with {} dofs", v.name, v.dofs),
                    "only the real single-potential path is ported",
                ));
            }
        }
        post::create_fields(ctx, &POST, dim)?;
        init_dirichlet(ctx)?;

        let slot = slot_mut(ctx);
        slot.params
            .insert("Time derivative order", Value::Integer(vec![0]));
        slot.time_order = 0;
        if let Some(id) = slot.variable {
            ctx.sim.vars.by_id_mut(id).prev_values.clear();
        }
        Ok(())
    }

    fn solve(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        _dt: f64,
        _transient: bool,
    ) -> Result<(), SolverError> {
        check_supported(ctx)?;
        // StatElecSolve.F90:363.
        if ctx.params().logical("follow p curvature") == Some(true) {
            elmer_solver::follow_p::follow_p_curvature(ctx)?;
        }
        let axi = axisymmetric(ctx)?;
        let dim = ctx.mesh.dim();
        let cfg = StatElecConfig {
            dim,
            axisymmetric: axi,
            eps0: eps0(ctx),
            quad_points: None,
        };
        // The previous visit's postprocessing, owed to this (new) mesh with
        // its interpolated potential.
        if std::mem::take(&mut self.post_pending) {
            self.run_post(ctx, dim, axi, cfg.eps0)?;
        }
        let maxiter = ctx
            .params()
            .integer("nonlinear system max iterations")
            .map_or(1, |n| n.max(1));
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let bnd: Vec<ElemId> = ctx.boundary_elements().collect();

        ctx.info(
            CALLER,
            "------------------------------------------------",
            4,
        );
        ctx.info(CALLER, "Solving static electric field for insulators", 4);

        if ctx.solver_dofs().is_some() && post::post_active(ctx.params(), &POST) {
            return Err(unsupported(
                "field and energy postprocessing on p elements",
                "the potential post-processing integrates with the nodal basis only",
            ));
        }
        let mut dofs = Vec::new();
        for _ in 1..=maxiter {
            ctx.default_initialize()?;

            for &e in &elems {
                let el = ctx.mesh.element(e);
                let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                let mat = bulk_inputs(ctx, e, xyz.len())?;
                let piezo = piezo_inputs(ctx, e, dim)?;
                match ctx.solver_dofs() {
                    Some(_) if piezo.is_some() => {
                        return Err(unsupported(
                            "Body Force keyword \"Piezo Material\" on p elements",
                            "AddPiezoForce is ported for the nodal basis only",
                        ));
                    }
                    Some(d) => {
                        // LocalMatrix(Element, n, nd+nb, nb), then CondensateP(nd, nb).
                        // The basis takes the nodes in the order of the dofs (p
                        // tetrahedra are reordered); the values follow them.
                        // `VecAsm` is `Vector Assembly` here (no colours or
                        // threads); without it the scalar ElementInfo.
                        let vec_asm = ctx.params().logical("vector assembly") == Some(true);
                        let p = p_element(d, e, !vec_asm)?;
                        let xyz: Vec<[f64; 3]> =
                            p.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                        let mat = mat.reordered(el.nodes, &p.nodes);
                        // `Follow P Curvature`: the dofs past the nodes carry
                        // coordinates (`GetElementNodes` fills them), so the
                        // element maps with all its functions.
                        let geometry = ctx.p_geometry();
                        let curved = geometry.as_ref().map(|g| {
                            let mut slots = Vec::new();
                            d.element_slots(e, &mut slots);
                            let mut ext = xyz.clone();
                            ext.extend(slots[xyz.len().min(slots.len())..].iter().map(|s| g.get(s).copied().unwrap_or([0.0; 3])));
                            IsoBasis { inner: &*p.basis, xyz: ext }
                        });
                        let basis: &dyn elmer_core::ElementBasis = match &curved {
                            Some(c) => c,
                            None => &*p.basis,
                        };
                        stat_elec_bulk_local_with(
                            basis,
                            &p.rule,
                            el.etype,
                            &xyz,
                            &mat,
                            &cfg,
                            p.nd + p.nb,
                            &mut self.local,
                        )?;
                        condense(&mut self.local, p.nd, p.nb)?;
                    }
                    None => match &piezo {
                        Some(pz) => stat_elec_bulk_local_piezo(
                            &*self.basis,
                            &*self.quad,
                            el.etype,
                            &xyz,
                            &mat,
                            pz,
                            &cfg,
                            &mut self.local,
                        )?,
                        None => stat_elec_bulk_local(
                            &*self.basis,
                            &*self.quad,
                            el.etype,
                            &xyz,
                            &mat,
                            &cfg,
                            &mut self.local,
                        )?,
                    },
                }
                ctx.default_update(&self.local, e)?;
            }
            // StatElecSolve.F90:459.
            ctx.default_finish_bulk_assembly()?;

            for &e in &bnd {
                ctx.element_dofs(e, &mut dofs);
                if dofs.contains(&NO_DOF) {
                    continue;
                }
                let Some(bc) = bc_inputs(ctx, e)? else {
                    continue;
                };
                let el = ctx.mesh.element(e);
                match ctx.solver_dofs() {
                    Some(d) => {
                        // A p boundary element lists its nodes in the parent's
                        // edge order (AssignLocalNumber); its values follow it.
                        // LocalMatrixBC always calls the scalar ElementInfo.
                        let p = p_element(d, e, true)?;
                        let xyz: Vec<[f64; 3]> =
                            p.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                        let mut bc = bc.reordered(el.nodes, &p.nodes);
                        if let Some(inf) = &mut bc.infinity {
                            // NormalVector on the p element's own node order.
                            if p.nodes.as_slice() != el.nodes {
                                return Err(unsupported(
                                    "Boundary Condition \"Electric Infinity BC\" on a reordered p boundary element",
                                    "NormalVector would take the parent's edge order",
                                ));
                            }
                            inf.normals = infinity_normals(ctx, e, &p.rule)?;
                        }
                        stat_elec_boundary_local_with(
                            &*p.basis,
                            &p.rule,
                            el.etype,
                            &xyz,
                            &bc,
                            &cfg,
                            dofs.len(),
                            &mut self.local,
                        )?;
                    }
                    None => {
                        let xyz: Vec<[f64; 3]> =
                            el.nodes.iter().map(|&n| ctx.mesh.coord(n)).collect();
                        let mut bc = bc;
                        if let Some(inf) = &mut bc.infinity {
                            let ips = self.quad.gauss_points(el.etype, cfg.quad_points);
                            inf.normals = infinity_normals(ctx, e, &ips)?;
                        }
                        stat_elec_boundary_local(
                            &*self.basis,
                            &*self.quad,
                            el.etype,
                            &xyz,
                            &bc,
                            &cfg,
                            &mut self.local,
                        )?;
                    }
                }
                ctx.default_update(&self.local, e)?;
            }

            ctx.default_dirichlet()?;
            ctx.default_solve()?;
            if ctx.default_converged() {
                break;
            }
        }

        // StatElecSolve.F90: RefineMesh after DefaultFinish, then the core's
        // `StatElecSolver_post` (on the new mesh when RefineMesh made one).
        let p = ctx.params();
        if p.logical("adaptive mesh refinement") == Some(true) && p.logical("library adaptivity") != Some(true) {
            let mut est = elmer_adaptive::diffusion::DiffusionEstimator::STAT_ELEC;
            est.check(ctx)?;
            elmer_adaptive::refine_mesh(ctx, &mut self.refine, &mut est)?;
        }
        if post::post_active(ctx.params(), &POST) {
            if ctx.sim.has_pending_mesh() {
                self.post_pending = true;
            } else {
                self.run_post(ctx, dim, axi, cfg.eps0)?;
            }
        }
        Ok(())
    }
}

impl StatElecSolver {
    /// `StatElecSolver_post`: the field postprocessing.
    fn run_post(&mut self, ctx: &mut SolverCtx<'_>, dim: usize, axi: bool, eps0: f64) -> Result<(), SolverError> {
        let pcfg = PostConfig {
            dim,
            axisymmetric: axi,
            quad_points: None,
        };
        let coef_of = |c: &SolverCtx<'_>, e: ElemId, n: usize| -> Result<Coefficient, SolverError> {
            Ok(Coefficient::Scalar(bulk_inputs(c, e, n)?.relative_permittivity))
        };
        post::postprocess(ctx, &*self.basis, &*self.quad, &mut self.post, &POST, &pcfg, eps0, &coef_of)
    }
}

/// A p basis evaluated on the element's coordinates at all its dofs.
struct IsoBasis<'a> {
    inner: &'a dyn elmer_core::ElementBasis,
    xyz: Vec<[f64; 3]>,
}

impl elmer_core::ElementBasis for IsoBasis<'_> {
    fn eval(&self, etype: elmer_core::ElementType, _nodal_xyz: &[[f64; 3]], uvw: [f64; 3], out: &mut elmer_core::BasisEval) -> Result<(), String> {
        self.inner.eval(etype, &self.xyz, uvw, out)
    }
}

/// An element's basis, rule, node order, dof count and local bubble count
/// from the solver's p dofs.
struct PElement {
    basis: Box<dyn elmer_core::ElementBasis + Send + Sync>,
    rule: Vec<elmer_core::QuadPoint>,
    nodes: Vec<u32>,
    nd: usize,
    nb: usize,
}

///
/// `scalar`: the basis of the scalar `ElementInfo` (PElementBase.F90 and
/// `ElementMetric`), which `LocalMatrix` and `LocalMatrixBC` call; otherwise
/// that of `ElementInfoVec`, as `LocalMatrixVec` uses under `Vector
/// Assembly` (StatElecSolve.F90: `VecAsm`).
fn p_element(d: &dyn elmer_solver::SolverDofs, e: ElemId, scalar: bool) -> Result<PElement, SolverError> {
    let mut slots = Vec::new();
    d.element_slots(e, &mut slots);
    let basis = if scalar { d.element_basis_scalar(e) } else { d.element_basis(e) };
    Ok(PElement {
        basis: basis.map_err(|m| SolverError::fatal("ElementInfo", m))?,
        rule: d
            .element_rule(e)
            .map_err(|m| SolverError::fatal("GaussPoints", m))?,
        nodes: d.element_nodes(e),
        nd: slots.len(),
        nb: d.local_bubbles(e),
    })
}

/// `CondensateP(nd, nb, STIFF, FORCE)`: eliminates the last `nb` of the
/// `nd + nb` local dofs, leaving an `nd`-square system.
fn condense(local: &mut LocalSystem, nd: usize, nb: usize) -> Result<(), SolverError> {
    if nb == 0 {
        return Ok(());
    }
    let m = nd + nb;
    let k = &local.stiff;
    let f = &local.force;
    // Kbb^-1 by Gauss-Jordan with partial pivoting.
    let mut a: Vec<f64> = (0..nb * nb)
        .map(|ij| k[(nd + ij / nb) * m + nd + ij % nb])
        .collect();
    let mut inv = vec![0.0; nb * nb];
    for i in 0..nb {
        inv[i * nb + i] = 1.0;
    }
    for c in 0..nb {
        let piv = (c..nb)
            .max_by(|&x, &y| a[x * nb + c].abs().total_cmp(&a[y * nb + c].abs()))
            .unwrap_or(c);
        if a[piv * nb + c] == 0.0 {
            return Err(SolverError::fatal(
                CALLER,
                "CondensateP: singular bubble block",
            ));
        }
        for j in 0..nb {
            a.swap(c * nb + j, piv * nb + j);
            inv.swap(c * nb + j, piv * nb + j);
        }
        let dg = a[c * nb + c];
        for j in 0..nb {
            a[c * nb + j] /= dg;
            inv[c * nb + j] /= dg;
        }
        for i in 0..nb {
            if i != c {
                let fac = a[i * nb + c];
                if fac != 0.0 {
                    for j in 0..nb {
                        a[i * nb + j] -= fac * a[c * nb + j];
                        inv[i * nb + j] -= fac * inv[c * nb + j];
                    }
                }
            }
        }
    }
    let mut ks = vec![0.0; nd * nd];
    let mut fs = vec![0.0; nd];
    for i in 0..nd {
        // Klb Kbb^-1, row i.
        let g: Vec<f64> = (0..nb)
            .map(|j| (0..nb).map(|l| k[i * m + nd + l] * inv[l * nb + j]).sum())
            .collect();
        fs[i] = f[i] - (0..nb).map(|j| g[j] * f[nd + j]).sum::<f64>();
        for c in 0..nd {
            ks[i * nd + c] =
                k[i * m + c] - (0..nb).map(|j| g[j] * k[(nd + j) * m + c]).sum::<f64>();
        }
    }
    local.n = nd;
    local.stiff = ks;
    local.force = fs;
    Ok(())
}

fn bulk_inputs(ctx: &SolverCtx<'_>, e: ElemId, n: usize) -> Result<StatElecAtNodes, SolverError> {
    let bp = ctx
        .body_params(e)
        .ok_or_else(|| SolverError::fatal(CALLER, format!("element {} has no body", e.0)))?;
    Ok(StatElecAtNodes {
        relative_permittivity: real_at_nodes(ctx, bp.material, "Relative Permittivity", e)?
            .unwrap_or_else(|| vec![0.0; n]),
        charge_density: real_at_nodes(ctx, bp.body_force, "Charge Density", e)?,
    })
}

/// `GetPiezoElementData`: when the element's body force sets `Piezo
/// Material`, the material's `Piezo Material Coefficients` (a constant
/// `dim x 2*dim` array) and the element's nodal `Displacement`.
fn piezo_inputs(ctx: &SolverCtx<'_>, e: ElemId, dim: usize) -> Result<Option<PiezoAtNodes>, SolverError> {
    let Some(bp) = ctx.body_params(e) else { return Ok(None) };
    if !bp.body_force.is_some_and(|bf| flag(bf, "piezo material")) {
        return Ok(None);
    }
    let coeff = match bp.material.and_then(|m| m.get("piezo material coefficients")) {
        Some(Value::Real { rows, cols, data }) if *rows == dim && *cols == 2 * dim => data.clone(),
        Some(_) => {
            return Err(unsupported(
                "Material keyword \"Piezo Material Coefficients\" other than a constant dim x 2*dim array",
                "GetRealArray of dependent values is not ported here",
            ))
        }
        None => return Err(SolverError::fatal(CALLER, "No > Piezo Material Coefficients < defined!")),
    };
    let v = ctx.sim.vars.get("displacement").ok_or_else(|| {
        SolverError::fatal(CALLER, "\"Piezo Material\" requires a \"Displacement\" field from a coupled elasticity solver")
    })?;
    let nodes = ctx.mesh.element(e).nodes;
    let mut displ = vec![[0.0f64; 3]; nodes.len()];
    for (k, &n) in nodes.iter().enumerate() {
        let s = v
            .slot(n)
            .ok_or_else(|| unsupported("\"Piezo Material\" where the Displacement is not defined", "the Fortran reads outside its permutation"))?;
        for i in 0..v.dofs.min(3) {
            displ[k][i] = v.values[s * v.dofs + i];
        }
    }
    Ok(Some(PiezoAtNodes { coeff, displ }))
}

/// The boundary inputs of element `e`, or `None` when its condition sets
/// none of the keywords `LocalMatrixBC` reads.
fn bc_inputs(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Option<StatElecBcAtNodes>, SolverError> {
    let p = ctx.bc_params(e);
    let mut electric_flux = real_at_nodes(ctx, p, "Electric Flux", e)?;
    if electric_flux.is_none() {
        electric_flux = real_at_nodes(ctx, p, "Surface Charge Density", e)?;
    }
    let bc = StatElecBcAtNodes {
        electric_flux,
        layer_relative_permittivity: real_at_nodes(ctx, p, "Layer Relative Permittivity", e)?,
        layer_thickness: real_at_nodes(ctx, p, "Layer Thickness", e)?,
        electrode_potential: real_at_nodes(ctx, p, "Electrode Potential", e)?,
        layer_charge_density: real_at_nodes(ctx, p, "Layer Charge Density", e)?,
        infinity: match p {
            Some(bp) if flag(bp, "electric infinity bc") => Some(StatElecInfinity {
                farfield: real_at_nodes(ctx, p, "Farfield Potential", e)?,
                normals: Vec::new(),
            }),
            _ => None,
        },
    };
    Ok((bc.electric_flux.is_some() || bc.layer_relative_permittivity.is_some() || bc.infinity.is_some())
        .then_some(bc))
}

/// `NormalVector(Element, Nodes, IP % u(t), IP % v(t), .TRUE.)`
/// (ElementGeometry.F90:634) at each point of `ips`, the normal turned away
/// from the parent by `CheckNormalDirection`.
fn infinity_normals(ctx: &SolverCtx<'_>, e: ElemId, ips: &[elmer_core::QuadPoint]) -> Result<Vec<[f64; 3]>, SolverError> {
    ips.iter()
        .map(|qp| elmer_solver::boundary_normal(ctx.mesh, &ctx.sim.model, e, [qp.uvw[0], qp.uvw[1]]))
        .collect()
}
