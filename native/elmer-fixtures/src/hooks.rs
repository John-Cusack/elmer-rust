//! The ported kernels behind `elmer-solver`'s hooks: [`PoissonAssembly`] as
//! the [`ElementAssembly`] routines `Bulk Assembly Procedure` and `Boundary
//! Assembly Procedure` name, fed the way the Fortran's `DefUtils` calls feed
//! it, and integrated with `elmer-fe`.

use elmer_core::{ElemId, ElementBasis, ElementType, LocalSystem, MeshView, ParamMap, Params, QuadPoint, Quadrature};
use elmer_fe::{CoordinateSystem, ElmerQuadrature, LagrangeBasis};
use elmer_solver::{ElementAssembly, SolverCtx, SolverError};

use crate::poisson_assembly::{BoundaryProps, BulkProps, Element, PoissonAssembly};

/// `ElementInfo` for `CoordinateSystemDimension()`: the case's `Coordinate
/// System` on its mesh, as `elmer-run` installs `elmer-fe` for the physics
/// crates.
pub(crate) fn lagrange_basis(ctx: &SolverCtx<'_>) -> Result<LagrangeBasis, SolverError> {
    Ok(LagrangeBasis::new(coordinate_system(ctx)?.dim))
}

/// `SetCoordinateSystem`: the case's `Coordinate System` on its mesh.
pub(crate) fn coordinate_system(ctx: &SolverCtx<'_>) -> Result<CoordinateSystem, SolverError> {
    let keyword = ctx.simulation_params().string("coordinate system");
    CoordinateSystem::from_keyword(keyword, ctx.mesh.dim()).ok_or_else(|| {
        SolverError::fatal("SetCoordinateSystem", format!("Unknown Coordinate System: {}", keyword.unwrap_or("")))
    })
}

/// `GetElementNodes`: the element's node coordinates in Elmer order.
pub(crate) fn element_nodes(mesh: &dyn MeshView, e: ElemId) -> Vec<[f64; 3]> {
    mesh.element(e).nodes.iter().map(|&n| mesh.coord(n)).collect()
}

/// One element as the routines see it.
pub(crate) struct Elem {
    pub etype: ElementType,
    /// Mesh nodes in the order the basis expects.
    pub nodes: Vec<u32>,
    pub basis: Box<dyn ElementBasis>,
    pub rule: Vec<QuadPoint>,
    /// `GetElementNOFDOFs()`: dofs in the global system.
    pub nd: usize,
    /// `GetElementNOFBDOFs()`: local bubbles.
    pub nb: usize,
}

/// The element as `ElementInfo` and `GaussPoints` see it: from the
/// solver's dof layout (`SolverCtx::solver_dofs`) on p elements, else the
/// nodal Lagrange element.
pub(crate) fn element(ctx: &SolverCtx<'_>, e: ElemId) -> Result<Elem, SolverError> {
    let el = ctx.mesh.element(e);
    let etype = el.etype;
    match ctx.solver_dofs() {
        Some(d) => {
            let fatal = |m: String| SolverError::fatal("ElementInfo", m);
            let mut slots = Vec::new();
            d.element_slots(e, &mut slots);
            Ok(Elem {
                etype,
                nodes: d.element_nodes(e),
                // The test plugins call the scalar ElementInfo.
                basis: d.element_basis_scalar(e).map_err(fatal)?,
                rule: d.element_rule(e).map_err(fatal)?,
                nd: slots.len(),
                nb: d.local_bubbles(e),
            })
        }
        None => Ok(Elem {
            etype,
            nodes: el.nodes.to_vec(),
            basis: Box::new(lagrange_basis(ctx)?),
            rule: ElmerQuadrature.gauss_points(etype, None),
            nd: el.nodes.len(),
            nb: 0,
        }),
    }
}

/// `GetReal(list, key)` at the element's nodes, in the basis's node order;
/// zeros when absent.
pub(crate) fn nodal(ctx: &SolverCtx<'_>, list: Option<&ParamMap>, key: &str, e: ElemId, order: &[u32]) -> Result<Vec<f64>, SolverError> {
    let mesh_nodes = ctx.mesh.element(e).nodes;
    let Some(values) = list.map(|p| ctx.real_at_nodes(p, key, e)).transpose()?.flatten() else {
        return Ok(vec![0.0; order.len()]);
    };
    order
        .iter()
        .map(|n| {
            mesh_nodes
                .iter()
                .position(|m| m == n)
                .map(|i| values[i])
                .ok_or_else(|| SolverError::fatal("GetReal", "basis node order is not the element's node set"))
        })
        .collect()
}

/// `GetReal(list, key)` at element `e`'s nodes; `None` for an absent keyword
/// or list, which `GetReal` answers with zeros.
fn real(ctx: &SolverCtx<'_>, list: Option<&ParamMap>, key: &str, e: ElemId) -> Result<Option<Vec<f64>>, SolverError> {
    match list {
        Some(p) => ctx.real_at_nodes(p, key, e),
        None => Ok(None),
    }
}

/// `PoissonAssembly.f90`'s `BulkAssembly`: `Conductivity`, `Source` and
/// `Reaction` of the element's material (`GetMaterial`).
#[derive(Default)]
pub struct PoissonBulk(PoissonAssembly);

impl ElementAssembly for PoissonBulk {
    fn assemble(
        &mut self,
        ctx: &SolverCtx<'_>,
        e: ElemId,
        _dt: f64,
        _transient: bool,
        local: &mut LocalSystem,
    ) -> Result<(), SolverError> {
        let el = ctx.mesh.element(e);
        let xyz = element_nodes(ctx.mesh, e);
        let material = ctx.body_params(e).and_then(|b| b.material);
        let cond = real(ctx, material, "conductivity", e)?;
        let source = real(ctx, material, "source", e)?;
        let reaction = real(ctx, material, "reaction", e)?;
        let props = BulkProps { conductivity: cond.as_deref(), source: source.as_deref(), reaction: reaction.as_deref() };
        self.0
            .bulk(
                Element { etype: el.etype, nodes: &xyz },
                props,
                &lagrange_basis(ctx)?,
                &ElmerQuadrature,
                ctx.log,
                local,
            )
            .map_err(|err| SolverError::fatal("PoissonBulkAssembly", err.to_string()))
    }
}

/// `BlockPoisson3`'s `BlockPoissonAssembly.f90` `BulkAssembly`: the
/// arithmetic of [`PoissonBulk`] with the block's own coefficients,
/// `Conductivity ij`, `Reaction ij` and, on the diagonal only, `Source i`
/// (zero off it), block `(i, j)` being the solver's `Block Matrix Row` /
/// `Column`.
#[derive(Default)]
pub struct BlockPoissonBulk(PoissonAssembly);

impl ElementAssembly for BlockPoissonBulk {
    fn assemble(
        &mut self,
        ctx: &SolverCtx<'_>,
        e: ElemId,
        _dt: f64,
        _transient: bool,
        local: &mut LocalSystem,
    ) -> Result<(), SolverError> {
        let p = ctx.params();
        let (i, j) = (p.integer("block matrix row").unwrap_or(0), p.integer("block matrix column").unwrap_or(0));
        // WRITE(str,'(A,I1,I1)'): one digit each.
        if !(0..=9).contains(&i) || !(0..=9).contains(&j) {
            return Err(SolverError::Unsupported("BlockPoissonAssembly: a block index past 9".into()));
        }
        let el = ctx.mesh.element(e);
        let xyz = element_nodes(ctx.mesh, e);
        let material = ctx.body_params(e).and_then(|b| b.material);
        let cond = real(ctx, material, &format!("conductivity {i}{j}"), e)?;
        let reaction = real(ctx, material, &format!("reaction {i}{j}"), e)?;
        let source = if i == j { real(ctx, material, &format!("source {i}"), e)? } else { None };
        let props = BulkProps { conductivity: cond.as_deref(), source: source.as_deref(), reaction: reaction.as_deref() };
        self.0
            .bulk(
                Element { etype: el.etype, nodes: &xyz },
                props,
                &lagrange_basis(ctx)?,
                &ElmerQuadrature,
                ctx.log,
                local,
            )
            .map_err(|err| SolverError::fatal("PoissonBulkAssembly", err.to_string()))
    }
}

/// `PoissonAssembly.f90`'s `BoundaryAssembly`: `Flux`, `Coefficient` and
/// `External` of the element's boundary condition (`GetBC`).
#[derive(Default)]
pub struct PoissonBoundary(PoissonAssembly);

impl ElementAssembly for PoissonBoundary {
    fn assemble(
        &mut self,
        ctx: &SolverCtx<'_>,
        e: ElemId,
        _dt: f64,
        _transient: bool,
        local: &mut LocalSystem,
    ) -> Result<(), SolverError> {
        let el = ctx.mesh.element(e);
        let xyz = element_nodes(ctx.mesh, e);
        let bc = ctx.bc_params(e);
        let flux = real(ctx, bc, "flux", e)?;
        let coefficient = real(ctx, bc, "coefficient", e)?;
        let external = real(ctx, bc, "external", e)?;
        let props = BoundaryProps {
            flux: flux.as_deref(),
            coefficient: coefficient.as_deref(),
            external: external.as_deref(),
        };
        self.0
            .boundary(
                Element { etype: el.etype, nodes: &xyz },
                props,
                &lagrange_basis(ctx)?,
                &ElmerQuadrature,
                ctx.log,
                local,
            )
            .map(|_| ())
            .map_err(|err| SolverError::fatal("PoissonBoundaryAssembly", err.to_string()))
    }
}
