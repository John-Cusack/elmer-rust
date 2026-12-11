//! The `ShellSolver` procedure: `ShellSolver_Init0` and the solver of
//! ShellSolver.F90:154 for triangular and quadrilateral shells described by the mesh
//! (the blending surface of the element normals and the curved edges).

use std::collections::HashMap;

use elmer_core::{normalize_key, ElemId, ElementBasis, LocalSystem, ParamMap, Params, Value, NO_DOF};
use elmer_fe::basis::{nodal_basis, nodal_first_derivatives};
use elmer_fe::element_type;
use elmer_solver::{Solver, SolverCtx, SolverError, SolverRegistry};

use crate::geom::{cross, dot, element_frame, hermite_form, norm, surface_basis, Frame, V3};
use crate::kernel::{shell_local_matrix, KernelInput, KernelOpts, M};
use crate::ShellError;

/// `Procedure = "ShellSolver" "ShellSolver"`.
pub const PROCEDURE: (&str, &str) = ("ShellSolver", "ShellSolver");

const CALLER: &str = "ShellSolver";
/// `AEPS = 10 * EPSILON(1.0_dp)`.
const AEPS: f64 = 10.0 * f64::EPSILON;

pub fn register(registry: &mut SolverRegistry) {
    registry.register(PROCEDURE.0, PROCEDURE.1, factory);
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(ShellSolver::default()))
}

fn flag(p: &dyn Params, k: &str) -> bool {
    p.logical(k).unwrap_or(false)
}

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(format!("ShellSolver: {what}"))
}

impl From<ShellError> for SolverError {
    fn from(e: ShellError) -> Self {
        match e {
            ShellError::Unsupported(m) => unsupported(&m),
            ShellError::Fatal(m) => SolverError::fatal(CALLER, m),
        }
    }
}

fn add_new(p: &mut ParamMap, key: &str, v: Value) {
    if p.get(key).is_none() {
        p.insert(key, v);
    }
}

fn real(x: f64) -> Value {
    Value::Real {
        rows: 1,
        cols: 1,
        data: vec![x],
    }
}

/// `ShellSolver_Init0`: the six-component `Deflection[U:3 DNU:3]`
/// variable, `Large Deflection` (default on, with 50 nonlinear iterations
/// to 1e-5), `Time Derivative Order = 2`, `Skip Compute Nonlinear Change`
/// and the Simulation's `Initialize Dirichlet Conditions = False`. Call it
/// before the variables are created.
pub fn solver_defaults(p: &mut ParamMap, simulation: &mut ParamMap) {
    add_new(p, "Variable DOFs", Value::Integer(vec![6]));
    p.insert("Bubbles in Global System", Value::Logical(true));
    simulation.insert("Initialize Dirichlet Conditions", Value::Logical(false));
    if flag(p, "rotate dofs") {
        add_new(p, "Variable", Value::Str("Deflection[U:3 Theta:3]".into()));
    } else {
        add_new(p, "Variable", Value::Str("Deflection[U:3 DNU:3]".into()));
    }
    if flag(p, "eigen analysis") {
        p.insert("Large Deflection", Value::Logical(false));
    } else {
        add_new(p, "Large Deflection", Value::Logical(true));
        add_new(
            p,
            "Nonlinear System Max Iterations",
            Value::Integer(vec![50]),
        );
        add_new(p, "Nonlinear System Convergence Tolerance", real(1.0e-5));
    }
    add_new(p, "Time derivative order", Value::Integer(vec![2]));
    add_new(p, "Skip Compute Nonlinear Change", Value::Logical(true));
    p.insert("Shell Solver", Value::Logical(true));
}

/// The `SAVE` state of ShellSolver: `TotalSol` exists from the first
/// visit on, so later visits move a displaced mesh back first.
#[derive(Default)]
pub struct ShellSolver {
    visited: bool,
}

/// `GetRealVector( BC, F(1:k,1:n), name, Found )`: the array keyword, or
/// its components `name 1` ... `name k`, at the element's nodes.
fn vector_at_nodes(
    ctx: &SolverCtx<'_>,
    p: &ParamMap,
    name: &str,
    k: usize,
    e: ElemId,
) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
    let n = ctx.mesh.element(e).nodes.len();
    if p.logical(&format!("{name} property rotate")) == Some(true) {
        return Err(unsupported(&format!("{name} Property Rotate")));
    }
    match p.get(name) {
        None => {}
        // LIST_TYPE_CONSTANT_TENSOR (Lists.F90:9415): one column for all nodes.
        Some(Value::Real { rows, cols: 1, data }) if *rows == k => {
            return Ok(Some(data.iter().map(|&v| vec![v; n]).collect()));
        }
        Some(_) => return Err(unsupported(&format!("{name} as an array keyword that is not a constant of {k} components"))),
    }
    let mut out = vec![vec![0.0; n]; k];
    let mut found = false;
    for (i, row) in out.iter_mut().enumerate() {
        if let Some(v) = ctx.real_at_nodes(p, &format!("{name} {}", i + 1), e)? {
            *row = v;
            found = true;
        }
    }
    Ok(found.then_some(out))
}

/// `ShellBoundaryMatrix`: the dead `Resultant Force`, `Resultant Couple`
/// and `Spring` of an edge (or point) element. Returns the local system and
/// `RHSForce`, `None` when the boundary has none of them. With p elements
/// (`pversion`) the edge's p basis and rule come from the solver's dof
/// layout and the local system covers its `nd` dofs; `local_sol` is
/// `LocalSol(k, j)` at `j * M + k`. With `mass_assembly` the `Mass` of the
/// boundary condition gives the third value, `Mass` for `DefaultUpdateMass`
/// (ShellSolver.F90:4756-4760, :4895-4919).
#[allow(clippy::type_complexity)]
fn boundary_matrix(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    ld: bool,
    local_sol: &[f64],
    pversion: bool,
    live: Option<&LiveData<'_>>,
    mass_assembly: bool,
) -> Result<Option<(LocalSystem, Vec<f64>, Option<Vec<f64>>)>, SolverError> {
    let Some(bc) = ctx.bc_params(e) else {
        return Ok(None);
    };
    let force = vector_at_nodes(ctx, bc, "resultant force", 3, e)?;
    let couple = vector_at_nodes(ctx, bc, "resultant couple", 3, e)?;
    let springs = vector_at_nodes(ctx, bc, "spring", 6, e)?;
    let masses = if mass_assembly { vector_at_nodes(ctx, bc, "mass", 6, e)? } else { None };
    if force.is_none() && couple.is_none() && springs.is_none() && masses.is_none() {
        return Ok(None);
    }
    let el = ctx.mesh.element(e);
    // LiveLoads: `Dead Loads = False` under large deflection, with a parent.
    let parent = el.parents[0].or(el.parents[1]);
    let live = match (bc.logical("dead loads") == Some(false) && ld, parent) {
        (true, Some(parent)) => {
            let live = live.ok_or_else(|| unsupported("live edge loads (Dead Loads = False) without p elements"))?;
            let pe = live
                .pelems
                .get(&parent.0)
                .ok_or_else(|| unsupported("live edge loads on a parent outside the shell elements"))?;
            if ctx.mesh.element(parent).etype.0 != 404 {
                return Err(unsupported("live edge loads on a parent other than a quadrilateral"));
            }
            Some((live, parent, pe))
        }
        _ => None,
    };
    let n = el.nodes.len();
    let fe = ctx
        .sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
    // The basis, its node order, the rule and the dof count.
    let (owned, order, rule, nd) = if pversion {
        let d = ctx
            .solver_dofs()
            .ok_or_else(|| SolverError::NotWired("p element dofs (elmer-pdofs)".into()))?;
        let fatal = |m: String| SolverError::fatal("ElementInfo", m);
        let mut slots = Vec::new();
        d.element_slots(e, &mut slots);
        (
            Some(d.element_basis_scalar(e).map_err(fatal)?),
            d.element_nodes(e),
            d.element_rule(e).map_err(fatal)?,
            slots.len(),
        )
    } else {
        (
            None,
            el.nodes.to_vec(),
            fe.quadrature.gauss_points(el.etype, None),
            n,
        )
    };
    let basis: &dyn ElementBasis = match &owned {
        Some(b) => b.as_ref(),
        None => fe.basis.as_ref(),
    };
    // The keyword values in the basis's node order.
    let reorder = |v: Vec<Vec<f64>>| -> Result<Vec<Vec<f64>>, SolverError> {
        let pos: Vec<usize> = order
            .iter()
            .map(|k| {
                el.nodes.iter().position(|m| m == k).ok_or_else(|| {
                    SolverError::fatal("ShellBoundaryMatrix", "basis node order is not the element's node set")
                })
            })
            .collect::<Result<_, _>>()?;
        Ok(v.into_iter().map(|row| pos.iter().map(|&i| row[i]).collect()).collect())
    };
    let force = force.map(reorder).transpose()?;
    let couple = couple.map(reorder).transpose()?;
    let springs = springs.map(reorder).transpose()?;
    let masses = masses.map(reorder).transpose()?;
    let dofs = M * nd;
    let xyz: Vec<V3> = order.iter().map(|&k| ctx.mesh.coord(k)).collect();
    let zero = vec![vec![0.0; n]; 3];
    let fz = force.unwrap_or_else(|| zero.clone());
    let cz = couple.unwrap_or(zero);
    let mut stiff = vec![0.0f64; dofs * dofs];
    let mut mass = masses.as_ref().map(|_| vec![0.0f64; dofs * dofs]);
    let mut f = vec![0.0f64; dofs];
    let mut ev = elmer_core::BasisEval::default();
    for qp in &rule {
        basis
            .eval(el.etype, &xyz, qp.uvw, &mut ev)
            .map_err(|m| SolverError::fatal("ElementInfo", m))?;
        let b = &ev.basis[..nd];
        let bn = &b[..n];
        let res = |m: &[Vec<f64>]| -> V3 { std::array::from_fn(|k| dot(&m[k], bn)) };
        let (mut rf, mut rc) = (res(&fz), res(&cz));
        let w = qp.weight * ev.det_j;
        if let Some((live, parent, pe)) = live {
            let rot = live_rotation(ctx, live, parent, pe, &order[..n], bn)?;
            let turn = |v: V3| -> V3 {
                std::array::from_fn(|i| {
                    let mut acc = 0.0;
                    for k in 0..3 {
                        acc += rot[i][k] * v[k];
                    }
                    acc
                })
            };
            rf = turn(rf);
            rc = turn(rc);
        }
        for i in 0..nd {
            for k in 0..3 {
                f[i * M + k] += w * rf[k] * b[i];
            }
            for k in 0..3 {
                f[i * M + 3 + k] += w * rc[k] * b[i];
            }
        }
        if let Some(sp) = &springs {
            add_diagonal(&mut stiff, std::array::from_fn(|k| dot(&sp[k], bn)), b, w);
        }
        if let (Some(ms), Some(mass)) = (&masses, mass.as_mut()) {
            add_diagonal(mass, std::array::from_fn(|k| dot(&ms[k], bn)), b, w);
        }
    }
    let rhs = f.clone();
    if ld && springs.is_some() {
        for i in 0..dofs {
            let mut s = 0.0;
            for j in 0..dofs {
                s += stiff[i * dofs + j] * local_sol[j];
            }
            f[i] -= s;
        }
    }
    Ok(Some((
        LocalSystem {
            n: dofs,
            stiff,
            mass: None,
            damp: None,
            force: f,
        },
        rhs,
        mass,
    )))
}

/// The `Spring` and `Mass` terms of `ShellBoundaryMatrix` at one point
/// (ShellSolver.F90:4881-4909): `A((i-1)m+k, (j-1)m+k) += v(k) Basis(i)
/// Basis(j) Weight` for the six components `k`.
fn add_diagonal(a: &mut [f64], v: [f64; M], b: &[f64], w: f64) {
    let nd = b.len();
    let dofs = M * nd;
    for (k, vk) in v.iter().enumerate() {
        for i in 0..nd {
            for j in 0..nd {
                a[(i * M + k) * dofs + j * M + k] += vk * b[i] * b[j] * w;
            }
        }
    }
}

/// What the live edge loads of p elements need from the solve.
struct LiveData<'a> {
    pelems: &'a HashMap<u32, PElement>,
    geometry: &'a HashMap<u32, ElementGeometry>,
    /// The current solution (`GetVectorLocalSolution( ParentSol, UElement=Parent )`).
    total: &'a [f64],
}

/// The live loads' turn of `ShellBoundaryMatrix` at one point: the parent's
/// point (`GetParentUVW` from the boundary basis `basis` at its nodes
/// `bnodes`), the surface basis there deformed by the current solution and
/// normalized, column by column (`NewCovariantBasis`).
fn live_rotation(
    ctx: &SolverCtx<'_>,
    live: &LiveData<'_>,
    parent: ElemId,
    pe: &PElement,
    bnodes: &[u32],
    basis: &[f64],
) -> Result<[V3; 3], SolverError> {
    let pel = ctx.mesh.element(parent);
    let pdef = element_type(pel.etype.0).map_err(|m| SolverError::fatal("GetParentUVW", m.to_string()))?;
    let mut uvw = [0.0f64; 3];
    for (i, b) in bnodes.iter().enumerate() {
        let j = pel
            .nodes
            .iter()
            .position(|p| p == b)
            .ok_or_else(|| SolverError::fatal("GetParentUVW", "a boundary node is not in the parent"))?;
        uvw[0] += basis[i] * pdef.node_u[j];
        uvw[1] += basis[i] * pdef.node_v[j];
        uvw[2] += basis[i] * pdef.node_w[j];
    }
    let mut ev = elmer_core::BasisEval::default();
    pe.basis
        .eval(pel.etype, &pe.nodes, uvw, &mut ev)
        .map_err(|m| SolverError::fatal("ElementInfo", m))?;
    let nd = pe.slots.len();
    let (pb, db) = (&ev.basis[..nd], &ev.dbasis_dx[..nd]);
    let (a1, a2) = match live.geometry.get(&parent.0) {
        Some(g) => {
            let (mut y1, mut y2) = (0.0, 0.0);
            for i in 0..nd {
                y1 += pe.nodes[i][0] * pb[i];
            }
            for i in 0..nd {
                y2 += pe.nodes[i][1] * pb[i];
            }
            let s = surface_basis(y1, y2, &g.frame);
            (s.a1, s.a2)
        }
        None => {
            // `ParentNodes % x(n+1:nd_parent)` are zeros.
            let k = pe.nodes.len().min(nd);
            let (mut y1, mut y2) = (0.0, 0.0);
            for i in 0..k {
                y1 += pe.nodes[i][0] * pb[i];
            }
            for i in 0..k {
                y2 += pe.nodes[i][1] * pb[i];
            }
            let crate::cartesian::Surface::Chart { spherical, cylindrical, .. } = chart(ctx, parent, false) else {
                unreachable!("chart() gives a chart")
            };
            let (a, _, _) = crate::cartesian::chart_basis(y1, y2, spherical, cylindrical);
            (a[0], a[1])
        }
    };
    // PrevGrad = MATMUL( ParentSol(1:3,1:nd_parent), dParentBasis(1:nd_parent,1:2) )
    let mut grad = [[0.0f64; 2]; 3];
    for i in 0..3 {
        for j in 0..2 {
            let mut acc = 0.0;
            for k in 0..nd {
                acc += live.total[pe.slots[k] as usize * M + i] * db[k][j];
            }
            grad[i][j] = acc;
        }
    }
    let c1: V3 = std::array::from_fn(|i| a1[i] + grad[i][0]);
    let c2: V3 = std::array::from_fn(|i| a2[i] + grad[i][1]);
    let c3 = cross(c1, c2);
    let unit = |c: V3| -> V3 {
        let nr = norm(&c);
        [c[0] / nr, c[1] / nr, c[2] / nr]
    };
    let cols = [unit(c1), unit(c2), unit(c3)];
    // NewCovariantBasis(i, k): row i of the columns.
    Ok(std::array::from_fn(|i| [cols[0][i], cols[1][i], cols[2][i]]))
}

/// `BeamStiffnessMatrix( BGElement, 2, 3, 1, ..., CombineWithShell=.TRUE.,
/// ApplyRotation=.NOT.RotateDOFs, DrillingDOFs )` of a beam section:
/// `Stiff`, `Force`, `RHSForce` and, with `mass`, the mass matrix.
#[allow(clippy::type_complexity)]
fn beam_matrix(
    ctx: &SolverCtx<'_>,
    e: ElemId,
    ld: bool,
    prev: &[f64],
    rotate: bool,
    mass: bool,
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Option<Vec<f64>>), SolverError> {
    let el = ctx.mesh.element(e);
    let bp = ctx.body_params(e);
    let mat = bp
        .and_then(|b| b.material)
        .ok_or_else(|| SolverError::fatal("BeamStiffnessMatrix", "no material"))?;
    let offset = [ctx.creal(mat, "beam axis offset 2")?, ctx.creal(mat, "beam axis offset 3")?];
    let offset = offset.iter().any(|o| o.is_some()).then(|| offset.map(|o| o.unwrap_or(0.0)));
    let inp = crate::beam::beam_input(ctx, e, mat, bp.and_then(|b| b.body_force), mass)?;
    let xyz = [ctx.mesh.coord(el.nodes[0]), ctx.mesh.coord(el.nodes[1])];
    let fe = ctx
        .sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
    let points: Vec<(f64, f64)> = fe
        .quadrature
        .gauss_points(el.etype, Some(3))
        .iter()
        .map(|q| (q.uvw[0], q.weight))
        .collect();
    let etype = el.etype;
    let basis = |u: f64, l: f64| -> Result<([f64; 3], [f64; 3], f64), ShellError> {
        let mut ev = elmer_core::BasisEval::default();
        fe.basis
            .eval(
                etype,
                &[[0.0, 0.0, 0.0], [l, 0.0, 0.0]],
                [u, 0.0, 0.0],
                &mut ev,
            )
            .map_err(ShellError::Fatal)?;
        let (b2, db2) = (
            [ev.basis[0], ev.basis[1]],
            [ev.dbasis_dx[0][0], ev.dbasis_dx[1][0]],
        );
        // The bubble: Basis(3) = B1 B2, its derivative by the product rule.
        Ok((
            [b2[0], b2[1], b2[0] * b2[1]],
            [db2[0], db2[1], db2[0] * b2[1] + b2[0] * db2[1]],
            ev.det_j,
        ))
    };
    let opts = crate::beam::BeamOpts {
        combine_with_shell: Some(crate::beam::ShellSection { offset, rotate }),
        large_deflection: ld,
    };
    let out = crate::beam::beam_stiffness(xyz, &inp, &points, &basis, &opts, prev)?;
    Ok((out.stiff, out.force, out.rhs, out.mass))
}

/// `SetSolidCouplingBCs`: on the `Structure Interface` boundaries, the
/// shell's displacement is the 3-D solid's at the node and its director
/// derivative `-(U_upper - U_lower) / h` from the solid nodes that span the
/// director best among the node's matrix neighbours. Returns the shell dofs
/// and their values (`DValues`, `ConstrainedDOF`), `None` without coupling.
fn solid_coupling(
    ctx: &SolverCtx<'_>,
    perm: &[u32],
    shells: &[ElemId],
    directors: Option<&HashMap<u32, V3>>,
) -> Result<Vec<(u32, f64)>, SolverError> {
    const CALLER_C: &str = "SetSolidCouplingBCs";
    let mut out = Vec::new();
    // SolidShellCoupling: a `Displacement` with nodes in common.
    let Some(did) = ctx.sim.vars.id("displacement") else {
        return Ok(out);
    };
    let disp = ctx.sim.vars.by_id(did);
    let Some(dperm) = disp.perm.as_deref() else {
        return Ok(out);
    };
    let common = dperm
        .iter()
        .zip(perm)
        .any(|(&a, &b)| a != NO_DOF && b != NO_DOF);
    if !common {
        return Ok(out);
    }
    let bcs = &ctx.sim.model.boundary_conditions;
    if !bcs
        .iter()
        .any(|b| b.logical("structure interface") == Some(true))
    {
        return Ok(out);
    }
    if disp.dofs != 3 {
        ctx.warn(CALLER_C, "Structure coupling possible in 3D only");
        return Ok(out);
    }
    const DOFS: usize = 3;
    let a = ctx
        .sim
        .slots
        .iter()
        .find(|s| s.variable == Some(did))
        .and_then(|s| s.system.as_ref())
        .map(|s| &s.matrix)
        .ok_or_else(|| {
            SolverError::fatal(
                CALLER_C,
                "The solver pointer of displacement variable is not associated",
            )
        })?;
    ctx.info(CALLER_C, "Creating BCs for solid-shell coupling", 9);
    let mut inv = vec![NO_DOF; a.nrows / DOFS];
    for (i, &k) in dperm.iter().enumerate() {
        if k != NO_DOF {
            inv[k as usize] = i as u32;
        }
    }
    let shell_set: std::collections::HashSet<ElemId> = shells.iter().copied().collect();
    let nb = ctx.mesh.n_bulk();
    let x = |n: u32| ctx.mesh.coord(n);
    for (bi, bc) in bcs.iter().enumerate() {
        if bc.logical("structure interface") != Some(true) {
            continue;
        }
        if bc.get("target nodes").is_some() {
            return Err(unsupported("Structure Interface with Target Nodes"));
        }
        // The nodes of the BC's active edges, with the parent's director.
        let mut targets: Vec<(u32, V3)> = Vec::new();
        for t in nb..nb + ctx.mesh.n_boundary() {
            let e = ElemId(t as u32);
            let el = ctx.mesh.element(e);
            if el.etype.0 / 100 != 2 || el.nodes.iter().any(|&k| perm[k as usize] == NO_DOF) {
                continue;
            }
            if ctx.bc_id(e) != Some(bi + 1) {
                continue;
            }
            let parent = el
                .parents
                .iter()
                .flatten()
                .copied()
                .find(|p| shell_set.contains(p));
            let (Some(parent), Some(dirs)) = (parent, directors) else {
                return Err(SolverError::fatal(
                    CALLER_C,
                    "Director cannot be found from parent elements",
                ));
            };
            let pnodes = ctx.mesh.element(parent).nodes;
            for &n in el.nodes {
                if pnodes.contains(&n) {
                    let d = *dirs.get(&n).ok_or_else(|| {
                        SolverError::fatal(
                            CALLER_C,
                            "Director cannot be found from parent elements",
                        )
                    })?;
                    targets.push((n, d));
                }
            }
        }
        for (node, d) in targets {
            let ti = dperm[node as usize];
            if ti == NO_DOF {
                continue;
            }
            // The third component's row; every DOFS-th entry from its third.
            let row = ti as usize * DOFS + DOFS - 1;
            let (lo, hi) = (a.row_ptr[row], a.row_ptr[row + 1]);
            let near: Vec<u32> = (lo + DOFS - 1..hi)
                .step_by(DOFS)
                .map(|i| inv[a.col_idx[i] as usize / DOFS])
                .collect();
            let x0 = x(node);
            let nd = norm(&d);
            let e3 = [d[0] / nd, d[1] / nd, d[2] / nd];
            let (mut maxres, mut minres) = (0.0f64, 0.0f64);
            let (mut jz, mut lz) = (None, None);
            for &m in &near {
                if m == node {
                    continue;
                }
                let xm = x(m);
                let c = [xm[0] - x0[0], xm[1] - x0[1], xm[2] - x0[2]];
                let res = dot(&e3, &c) / dot(&c, &c).sqrt();
                if res.abs() < 2.0e-2 {
                    continue;
                }
                if res > 0.0 {
                    if res > maxres {
                        jz = Some(m);
                        maxres = res;
                    }
                } else if res < minres {
                    lz = Some(m);
                    minres = res;
                }
            }
            let jz = jz.unwrap_or(node);
            let lz = lz.unwrap_or(node);
            if jz == lz {
                return Err(SolverError::fatal(
                    CALLER_C,
                    "No solid nodes to span the director",
                ));
            }
            let u = |n: u32| -> V3 {
                let k = dperm[n as usize] as usize * DOFS;
                [disp.values[k], disp.values[k + 1], disp.values[k + 2]]
            };
            let (ul, uu, um) = (u(lz), u(jz), u(node));
            let (xj, xl) = (x(jz), x(lz));
            let v = [xj[0] - xl[0], xj[1] - xl[1], xj[2] - xl[2]];
            let h = dot(&v, &v).sqrt();
            let dnu: V3 = std::array::from_fn(|i| -1.0 / h * (uu[i] - ul[i]));
            let hv = dot(&v, &v).sqrt();
            let dh = [v[0] / hv, v[1] / hv, v[2] / hv];
            if dot(&dh, &e3).abs() < 0.98 {
                ctx.warn(
                    CALLER_C,
                    "A BC omitted: Solid-model nodes does not span the director",
                );
                continue;
            }
            let k = perm[node as usize];
            if k == NO_DOF {
                continue;
            }
            let k = k * M as u32;
            for i in 0..3 {
                out.push((k + i as u32, um[i]));
                out.push((k + 3 + i as u32, dnu[i]));
            }
        }
    }
    Ok(out)
}

/// `DisplaceMesh` by the solver's six components, `sgn` times.
fn displace(ctx: &SolverCtx<'_>, sgn: f64) {
    let Some(v) = ctx.primary() else { return };
    let Some(perm) = v.perm else { return };
    let coords: Vec<V3> = (0..ctx.mesh.n_nodes() as u32)
        .map(|i| ctx.mesh.coord(i))
        .collect();
    let n = coords.len().min(perm.len());
    let _ = crate::motion::displace_mesh(&coords, v.values, sgn, &perm[..n], M);
}

/// `ReadSurfaceDirector`: the unit nodal directors of `mesh.director`
/// (`k d1 d2 d3` per line, `k` 1-based), by node.
fn read_directors(path: &str) -> Result<HashMap<u32, V3>, SolverError> {
    let text = std::fs::read_to_string(path).map_err(|e| {
        SolverError::fatal(
            "ReadSurfaceDirector",
            format!("Opening mesh.director file failed: {e}"),
        )
    })?;
    let mut out = HashMap::new();
    for line in text.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() < 4 {
            continue;
        }
        let bad = || {
            SolverError::fatal(
                "ReadSurfaceDirector",
                format!("bad line in mesh.director: {line}"),
            )
        };
        let k: u32 = w[0].parse().map_err(|_| bad())?;
        let mut d = [0.0f64; 3];
        for i in 0..3 {
            d[i] = w[1 + i]
                .replace(['d', 'D'], "E")
                .parse()
                .map_err(|_| bad())?;
        }
        let nr = norm(&d);
        out.insert(k.saturating_sub(1), [d[0] / nr, d[1] / nr, d[2] / nr]);
    }
    Ok(out)
}

/// `ReadSurfaceDirector` with `UseFieldVariable` (ShellSolver.F90:962-969,
/// 1036-1040): the nodal directors are the field `Director`'s values at the
/// nodes it has (taken as they are, not normalised).
fn field_directors(ctx: &SolverCtx<'_>) -> Result<HashMap<u32, V3>, SolverError> {
    ctx.info("ReadSurfaceDirector", "Using the field Director to define the mid-surface normal", 4);
    let v = ctx.sim.vars.get("director").ok_or_else(|| SolverError::fatal("ReadSurfaceDirector", "no Director"))?;
    if v.dofs != 3 {
        return Err(SolverError::fatal("ReadSurfaceDirector", "The director field should have three components"));
    }
    let perm = v
        .perm
        .as_deref()
        .ok_or_else(|| SolverError::fatal("ReadSurfaceDirector", "The director solution is not associated"))?;
    let mut out = HashMap::new();
    for (node, &j) in perm.iter().enumerate() {
        if j == elmer_core::NO_DOF {
            continue;
        }
        let j = 3 * j as usize;
        if let Some(d) = v.values.get(j..j + 3) {
            out.insert(node as u32, [d[0], d[1], d[2]]);
        }
    }
    Ok(out)
}

/// The geometry of one background element.
struct ElementGeometry {
    frame: Frame,
}

/// `NormalVector( Element, Nodes, Check=.TRUE. )` of a three- or four-node
/// face: the unit normal at the centre (`(1/3, 1/3)` of a triangle,
/// ElementGeometry.F90:744-755), turned away from the parent body
/// (`CheckNormalDirection`, the boundary's centre likewise).
fn checked_normal(ctx: &SolverCtx<'_>, e: ElemId) -> Result<V3, SolverError> {
    let mesh = ctx.mesh;
    let el = mesh.element(e);
    let def =
        element_type(el.etype.0).map_err(|m| SolverError::fatal("NormalVector", m.to_string()))?;
    let n = el.nodes.len();
    let xyz: Vec<V3> = el.nodes.iter().map(|&k| mesh.coord(k)).collect();
    let (u0, v0) = if el.etype.0 / 100 == 3 { (1.0 / 3.0, 1.0 / 3.0) } else { (0.0, 0.0) };
    let mut d = vec![[0.0f64; 3]; n];
    nodal_first_derivatives(def, u0, v0, 0.0, &mut d);
    let col = |k: usize, c: usize| -> f64 {
        let mut s = 0.0;
        for i in 0..n {
            s += d[i][k] * xyz[i][c];
        }
        s
    };
    let (dxdu, dydu, dzdu) = (col(0, 0), col(0, 1), col(0, 2));
    let (dxdv, dydv, dzdv) = (col(1, 0), col(1, 1), col(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let deta = 1.0 / (auu * avv - auv * auv).sqrt();
    let mut normal = [
        (dydu * dzdv - dydv * dzdu) * deta,
        (dxdv * dzdu - dxdu * dzdv) * deta,
        (dxdu * dydv - dxdv * dydu) * deta,
    ];
    // The boundary's centre.
    let mut basis = vec![0.0f64; n];
    nodal_basis(def, u0, v0, 0.0, &mut basis);
    let centre = |pts: &[V3], b: &[f64]| -> V3 {
        let mut c = [0.0f64; 3];
        for k in 0..3 {
            let mut s = 0.0;
            for i in 0..pts.len() {
                s += b[i] * pts[i][k];
            }
            c[k] = s;
        }
        c
    };
    let x = centre(&xyz, &basis);
    // CheckNormalDirection: the parent the normal points away from.
    let model = &ctx.sim.model;
    let out_body = model
        .bc_of_tag(el.tag)
        .and_then(|b| model.boundary_conditions[b - 1].integer("normal target body"))
        .unwrap_or(0) as usize;
    let body = |p: ElemId| model.body_of_tag(mesh.element(p).tag).unwrap_or(0);
    let parent = match el.parents {
        [Some(l), Some(r)] => {
            let (bl, br) = (body(l), body(r));
            if out_body > 0 {
                Some(if bl == out_body { r } else { l })
            } else if bl > br {
                Some(l)
            } else if bl < br {
                Some(r)
            } else {
                return Err(unsupported(
                    "director of a face between elements of one body",
                ));
            }
        }
        [Some(l), None] => Some(l),
        [None, r] => r,
    };
    let Some(parent) = parent else {
        return Ok(normal);
    };
    let pel = mesh.element(parent);
    let pdef = element_type(pel.etype.0)
        .map_err(|m| SolverError::fatal("CheckNormalDirection", m.to_string()))?;
    let uvw = match pel.etype.0 / 100 {
        2 | 4 | 8 => [0.0, 0.0, 0.0],
        3 | 7 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        5 => [1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0],
        6 => [0.0, 0.0, 1.0 / 3.0],
        _ => {
            return Err(SolverError::fatal(
                "CheckNormalDirection",
                "Invalid elementcode for parent element!",
            ))
        }
    };
    let pxyz: Vec<V3> = pel.nodes.iter().map(|&k| mesh.coord(k)).collect();
    let mut pb = vec![0.0f64; pel.nodes.len()];
    nodal_basis(pdef, uvw[0], uvw[1], uvw[2], &mut pb);
    let pc = centre(&pxyz, &pb);
    let dc = [pc[0] - x[0], pc[1] - x[1], pc[2] - x[2]];
    let mut s = 0.0;
    for k in 0..3 {
        s += dc[k] * normal[k];
    }
    let pbody = body(parent);
    if (s > 0.0 && pbody != out_body) || (s <= 0.0 && pbody == out_body) {
        normal = [-normal[0], -normal[1], -normal[2]];
    }
    Ok(normal)
}

/// The geometry of every active triangle and quadrilateral:
/// `GetElementalDirector` (the face normal at every node),
/// `CheckSurfaceOrientation`, `CreateCurvedEdges`, `AverageDirector` and the
/// lines-of-curvature frame.
fn element_geometry(
    ctx: &SolverCtx<'_>,
    elems: &[ElemId],
    directors: Option<&HashMap<u32, V3>>,
) -> Result<HashMap<u32, ElementGeometry>, SolverError> {
    let mut out = HashMap::new();
    for &e in elems {
        let el = ctx.mesh.element(e);
        // CreateCurvedEdges: three- and four-node background elements only.
        if el.etype.0 != 404 && el.etype.0 != 303 {
            return Err(unsupported(&format!(
                "background element type {}",
                el.etype.0
            )));
        }
        let n = el.nodes.len();
        let nodes: Vec<V3> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
        let dirs: Vec<V3> = match directors {
            Some(map) => {
                let mut d = vec![[0.0f64; 3]; n];
                for i in 0..n {
                    d[i] = *map.get(&el.nodes[i]).ok_or_else(|| {
                        SolverError::fatal(
                            "ReadSurfaceDirector",
                            format!("no director for node {}", el.nodes[i] + 1),
                        )
                    })?;
                }
                d
            }
            None => vec![checked_normal(ctx, e)?; n],
        };
        // CheckSurfaceOrientation: the directors on one side of the face.
        let e1 = {
            let v = [
                nodes[1][0] - nodes[0][0],
                nodes[1][1] - nodes[0][1],
                nodes[1][2] - nodes[0][2],
            ];
            let nr = norm(&v);
            [v[0] / nr, v[1] / nr, v[2] / nr]
        };
        // From node 1 to 3 on a triangle, 2 to 3 on a quadrilateral.
        let i = if n == 3 { 0 } else { 1 };
        let e2 = [
            nodes[2][0] - nodes[i][0],
            nodes[2][1] - nodes[i][1],
            nodes[2][2] - nodes[i][2],
        ];
        let e3 = cross(e1, e2);
        let nr = norm(&e3);
        let e3 = [e3[0] / nr, e3[1] / nr, e3[2] / nr];
        let c = dot(&dirs[0], &e3);
        if dirs.iter().skip(1).any(|d| c * dot(d, &e3) < 0.0) {
            return Err(SolverError::fatal(
                "CheckSurfaceOrientation",
                "Director data does not define a unique upper/lower surface.",
            ));
        }
        // CreateCurvedEdges: the Hermite curves of the edges
        // (ShellSolver.F90:1340-1395).
        let pairs: &[(usize, usize)] = if n == 3 { &[(0, 1), (1, 2), (2, 0)] } else { &[(0, 1), (1, 2), (3, 2), (0, 3)] };
        let edge: Vec<[f64; 6]> = pairs
            .iter()
            .map(|&(i, j)| hermite_form(nodes[i], nodes[j], dirs[i], dirs[j]))
            .collect();
        // AverageDirector with the plate check.
        let mut d = [0.0f64; 3];
        for dir in &dirs {
            for k in 0..3 {
                d[k] += dir[k];
            }
        }
        let c = 1.0 / n as f64;
        let d = [c * d[0], c * d[1], c * d[2]];
        let eps = f32::EPSILON as f64;
        let mut plate = true;
        for dir in dirs.iter().skip(1) {
            let m = (0..3)
                .map(|k| (dirs[0][k] - dir[k]).abs())
                .fold(0.0f64, f64::max);
            // `.NOT. MAXVAL(...) > EPSILON(1.0)`, NaN included.
            #[allow(clippy::neg_cmp_op_on_partial_ord)]
            {
                plate = !(m > eps);
            }
            if !plate {
                break;
            }
        }
        let spherical = ctx
            .body_params(e)
            .is_some_and(|b| b.body.logical("spherical body") == Some(true));
        let frame = element_frame(&nodes, &edge, d, plate, spherical)?;
        out.insert(e.0, ElementGeometry { frame });
    }
    Ok(out)
}

/// The keyword at the element's nodes, `0` when the section lacks it.
fn at_nodes(
    ctx: &SolverCtx<'_>,
    p: Option<&ParamMap>,
    key: &str,
    e: ElemId,
) -> Result<Option<Vec<f64>>, SolverError> {
    match p {
        Some(p) => ctx.real_at_nodes(p, key, e),
        None => Ok(None),
    }
}

/// `INDEX(ElementDef, 'p:') > 0`: the p version (and the Cartesian
/// formulation).
fn pversion(p: &ParamMap) -> bool {
    p.string("element").is_some_and(|s| s.contains("p:"))
}

/// The p element data of one shell element, fixed over the solve.
struct PElement {
    /// `Perm(Indexes(1:nd))`.
    slots: Vec<u32>,
    /// The node order of the basis.
    order: Vec<u32>,
    basis: Box<dyn ElementBasis + Send + Sync>,
    rule: Vec<elmer_core::QuadPoint>,
    /// `SolveNodesVariables`: the patch coordinates of the dofs.
    nodes: Vec<V3>,
}

/// The p elements of `shells`: the layout's slots, basis and rule, and the
/// patch coordinates of their dofs.
fn p_elements(
    ctx: &SolverCtx<'_>,
    shells: &[ElemId],
    geometry: &HashMap<u32, ElementGeometry>,
    skip: bool,
) -> Result<HashMap<u32, PElement>, SolverError> {
    let d = ctx
        .solver_dofs()
        .ok_or_else(|| SolverError::NotWired("p element dofs (elmer-pdofs)".into()))?;
    let fatal = |m: String| SolverError::fatal("ElementInfo", m);
    let mut out = HashMap::new();
    for &e in shells {
        let el = ctx.mesh.element(e);
        if d.local_bubbles(e) > 0 {
            return Err(SolverError::fatal(
                CALLER,
                "Static condensation for p-bubbles is not supported",
            ));
        }
        let mut slots = Vec::new();
        d.element_slots(e, &mut slots);
        if slots.contains(&NO_DOF) {
            return Err(SolverError::fatal(CALLER, "an element dof without a Perm slot"));
        }
        let basis = d.element_basis_scalar(e).map_err(fatal)?;
        let rule = d.element_rule(e).map_err(fatal)?;
        let order = d.element_nodes(e);
        let nodes = if skip {
            // GetElementNodes: the mesh nodes.
            order.iter().map(|&k| ctx.mesh.coord(k)).collect()
        } else {
            crate::cartesian::solve_nodes_variables(
                &geometry[&e.0].frame.patch,
                el.etype,
                el.nodes.len(),
                slots.len(),
                basis.as_ref(),
                &rule,
            )?
        };
        out.insert(
            e.0,
            PElement {
                slots,
                order,
                basis,
                rule,
                nodes,
            },
        );
    }
    Ok(out)
}

/// `SurfaceBasis`'s chart for element `e`: its body's `Spherical Body` and
/// `Cylindrical Body`.
fn chart(ctx: &SolverCtx<'_>, e: ElemId, benchmark: bool) -> crate::cartesian::Surface<'static> {
    let body = |k: &str| ctx.body_params(e).is_some_and(|b| b.body.logical(k) == Some(true));
    crate::cartesian::Surface::Chart {
        spherical: body("spherical body"),
        cylindrical: body("cylindrical body"),
        benchmark,
    }
}

/// Nodal values `v` (in the element's node order) in the node order `order`.
fn in_order(ctx: &SolverCtx<'_>, e: ElemId, order: &[u32], v: Vec<f64>) -> Result<Vec<f64>, SolverError> {
    let nodes = ctx.mesh.element(e).nodes;
    order
        .iter()
        .map(|k| {
            nodes
                .iter()
                .position(|m| m == k)
                .map(|i| v[i])
                .ok_or_else(|| SolverError::fatal(CALLER, "basis node order is not the element's node set"))
        })
        .collect()
}

impl ShellSolver {
    /// `ShellLocalMatrixCartesian` of one p element, assembled, with its
    /// load part added to `bulk_rhs` on the first nonlinear iteration.
    #[allow(clippy::too_many_arguments)]
    fn p_element(
        &self,
        ctx: &mut SolverCtx<'_>,
        e: ElemId,
        pe: &PElement,
        surface: crate::cartesian::Surface<'_>,
        total: &[f64],
        ld: bool,
        opts: &KernelOpts,
        iter: usize,
        bulk_rhs: &mut [f64],
        mass: bool,
    ) -> Result<(), SolverError> {
        let nd = pe.slots.len();
        let mut sol = vec![0.0f64; M * nd];
        if ld {
            for (j, &s) in pe.slots.iter().enumerate() {
                for c in 0..M {
                    sol[j * M + c] = total[s as usize * M + c];
                }
            }
        }
        let bp = ctx.body_params(e);
        let material = bp.and_then(|b| b.material);
        if material.is_some_and(|m| m.logical("3d material law") == Some(true)) {
            return Err(unsupported("3D Material Law"));
        }
        let get = |key: &str| -> Result<Option<Vec<f64>>, SolverError> {
            at_nodes(ctx, material, key, e)?
                .map(|v| in_order(ctx, e, &pe.order, v))
                .transpose()
        };
        let need = |key: &str| -> Result<Vec<f64>, SolverError> {
            get(key)?.ok_or_else(|| SolverError::fatal("ShellLocalMatrixCartesian", format!("{key} not found")))
        };
        let poisson = need("poisson ratio")?;
        let youngs = need("youngs modulus")?;
        let thickness = match get("shell thickness")? {
            Some(t) => t,
            None => get("thickness")?.ok_or_else(|| {
                SolverError::fatal("ShellLocalMatrixCartesian", "Shell Thickness/Thickness undefined")
            })?,
        };
        let pressure = at_nodes(ctx, bp.and_then(|b| b.body_force), "normal pressure", e)?
            .map(|v| in_order(ctx, e, &pe.order, v))
            .transpose()?;
        // ShellSolver.F90:7051-7054.
        let mass_data = if mass {
            Some((need("density")?, get("rayleigh damping alpha")?.unwrap_or_else(|| vec![0.0; pe.order.len()])))
        } else {
            None
        };
        let el = ctx.mesh.element(e);
        let out = crate::cartesian::shell_local_matrix_cartesian(
            surface,
            &crate::cartesian::CartesianInput {
                etype: el.etype,
                n: el.nodes.len(),
                nd,
                basis: pe.basis.as_ref(),
                rule: &pe.rule,
                nodes: &pe.nodes,
                thickness: &thickness,
                poisson: &poisson,
                youngs: &youngs,
                pressure: pressure.as_deref(),
                local_sol: &sol,
                mass: mass_data.as_ref().map(|(r, d)| (&r[..], &d[..])),
            },
            ld,
            opts.nonlinear_bending,
        )?;
        if let Some((m, d)) = &out.mass {
            ctx.default_update_mass(m, e)?;
            ctx.default_update_damp(d, e)?;
        }
        let ls = LocalSystem {
            n: M * nd,
            stiff: out.stiff,
            mass: None,
            damp: None,
            force: out.force,
        };
        ctx.default_update(&ls, e)?;
        if ld && iter == 1 {
            for (j, &s) in pe.slots.iter().enumerate() {
                for c in 0..M {
                    bulk_rhs[s as usize * M + c] += out.rhs_force[j * M + c];
                }
            }
        }
        Ok(())
    }
}

/// The largest magnitude and the 2-norm of a load vector
/// (ShellSolver.F90:745-802). Partitioned, the vector is first summed onto
/// the owners of the shared dofs (`ParallelUpdateRHS`) and both run over the
/// owned rows of all ranks (`ParallelReduction`). Collective.
fn load_norms(ctx: &SolverCtx<'_>, perm: &[u32], v: &[f64]) -> Result<(f64, f64), SolverError> {
    let summed;
    let rows: &[f64] = if ctx.comm.size() > 1 {
        let owned = ctx
            .node_owned()
            .ok_or_else(|| SolverError::fatal(CALLER, "a partitioned run without node owners"))?;
        let mut full = vec![0.0f64; v.len()];
        for c in 0..M {
            let mut nodal: Vec<f64> = perm
                .iter()
                .map(|&s| if s == NO_DOF { 0.0 } else { v[s as usize * M + c] })
                .collect();
            ctx.nodes_sum(&mut nodal)?;
            for ((&s, x), &own) in perm.iter().zip(&nodal).zip(owned) {
                if s != NO_DOF && own {
                    full[s as usize * M + c] = *x;
                }
            }
        }
        summed = full;
        &summed
    } else {
        v
    };
    let mut mx = [rows.iter().fold(0.0f64, |m, x| m.max(x.abs()))];
    let mut s = [0.0];
    for x in rows {
        s[0] += x.powi(2);
    }
    ctx.comm.max_f64(&mut mx);
    ctx.comm.sum_f64(&mut s);
    Ok((mx[0], s[0].sqrt()))
}

impl Solver for ShellSolver {
    fn init(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        let p = ctx.params();
        // A p element definition switches to the Cartesian components
        // formulation unless `Cartesian Formulation` is given.
        let cartesian = p.logical("cartesian formulation");
        if pversion(p) && cartesian == Some(false) {
            return Err(unsupported("Cartesian Formulation = False with a p element definition"));
        }
        if !pversion(p) && cartesian == Some(true) {
            return Err(unsupported("Cartesian Formulation without a p element definition"));
        }
        // ShellSolver.F90:3561-3565: `UseBubbles = Bubbles .AND. .NOT.
        // LargeDeflection`, of ShellLocalMatrix only.
        if flag(p, "bubbles") && !pversion(p) && !flag(p, "large deflection") {
            return Err(unsupported("Bubbles in a linear analysis"));
        }
        if flag(p, "skip surface reconstruction") && !pversion(p) {
            return Err(unsupported("skip surface reconstruction without p elements"));
        }
        for k in [
            "mesh reparametrization",
            "principal axes output",
            "harmonic mode",
            "harmonic analysis",
            "stability analysis",
            "geometric stiffness",
        ] {
            if flag(p, k) {
                return Err(unsupported(k));
            }
        }
        // ShellSolver.F90:355-367: every operator but `NoStrainReduction`
        // (0) is the automated choice; the membrane's defaults to the other
        // one. ShellLocalMatrixCartesian reads neither.
        let bending = p.integer("strain reduction operator");
        let membrane = p.integer("membrane strain reduction operator").or(bending);
        for (k, v) in [("Strain Reduction Operator", bending), ("Membrane Strain Reduction Operator", membrane)] {
            match v {
                Some(v) if !(0..=4).contains(&v) => {
                    return Err(SolverError::fatal("ListGetInteger", format!("{k} = {v} is not in 0..4")));
                }
                Some(0) if !pversion(p) => return Err(unsupported(&format!("{k} = 0 (no strain reduction)"))),
                _ => {}
            }
        }
        if p.integer("variable dofs").unwrap_or(6) != 6 {
            return Err(unsupported("Variable DOFs other than 6"));
        }
        let simtype = ctx
            .simulation_params()
            .string("simulation type")
            .map(normalize_key);
        if simtype.as_deref() == Some("transient") {
            return Err(unsupported("transient shells (mass matrix)"));
        }
        // The nodal lines-of-curvature shells run partitioned; the mesh's
        // director files have no parallel format (ShellSolver.F90:936).
        if ctx.comm.size() > 1 {
            if pversion(p) {
                return Err(unsupported("p elements on more than one partition"));
            }
            if flag(p, "eigen analysis") {
                return Err(unsupported("eigen analysis on more than one partition"));
            }
            if p.get("mesh director file").is_some() {
                return Err(unsupported("a mesh.director file on more than one partition"));
            }
        }
        Ok(())
    }

    fn solve(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        _dt: f64,
        _transient: bool,
    ) -> Result<(), SolverError> {
        ctx.default_start()?;
        let p = ctx.params().clone();
        // `Displace Mesh`: back to the reference position from the second
        // visit on (TotalSol associated).
        let displace_on = flag(&p, "displace mesh");
        if self.visited && displace_on {
            ctx.info(CALLER, "Returning the mesh to its reference position", 4);
            displace(ctx, -1.0);
        }
        self.visited = true;
        let ld = flag(&p, "large deflection");
        let max_iters = if ld {
            p.integer("nonlinear system max iterations")
                .unwrap_or(0)
                .max(0) as usize
        } else {
            0
        };
        let tol = ctx
            .creal(&p, "nonlinear system convergence tolerance")?
            .unwrap_or(0.0);
        let relaxation = ctx.creal(&p, "nonlinear system relaxation factor")?;
        let relax = relaxation.filter(|r| (r - 1.0).abs() > f64::EPSILON);
        let opts = KernelOpts {
            large_deflection: ld,
            nonlinear_bending: p.logical("nonlinear bending strains").unwrap_or(true),
            shear_alpha: ctx.creal(&p, "shear relaxation alpha")?.unwrap_or(1.0),
            membrane_alpha: ctx.creal(&p, "membrane relaxation alpha")?.unwrap_or(0.0),
            stretch_alpha: ctx.creal(&p, "stretch relaxation alpha")?.unwrap_or(0.0),
            benchmark: !ld && flag(&p, "benchmark problem"),
            drilling: None,
            rotate: flag(&p, "rotate dofs"),
        };
        // ShellSolver.F90:310-318, 333-334: `Drilling DOFs` and its
        // `Drilling Stabilization Parameter` (default 1).
        let mut opts = opts;
        if flag(&p, "drilling dofs") {
            ctx.warn(
                CALLER,
                "Drilling DOFs do not support all options and alters the meaning of all rotational DOFs/BCs",
            );
            if ld {
                return Err(SolverError::fatal(
                    CALLER,
                    "Drilling DOFs cannot yet be combined with Large Deflection",
                ));
            }
            opts.drilling = Some(ctx.creal(&p, "drilling stabilization parameter")?.unwrap_or(1.0));
        }
        let (perm, nsize) = {
            let v = ctx
                .primary()
                .ok_or_else(|| SolverError::fatal(CALLER, "no variable"))?;
            (
                v.perm
                    .ok_or_else(|| SolverError::fatal(CALLER, "no Perm"))?
                    .to_vec(),
                v.values.len(),
            )
        };
        let elems: Vec<ElemId> = ctx.active_elements().collect();
        let beams: Vec<ElemId> = elems
            .iter()
            .copied()
            .filter(|&e| ctx.mesh.element(e).etype.0 / 100 == 2)
            .collect();
        for &e in &beams {
            if ctx.mesh.element(e).nodes.len() != 2 {
                return Err(SolverError::fatal(
                    CALLER,
                    "An unsupported 1-D element type or definition",
                ));
            }
        }
        let shells: Vec<ElemId> = elems
            .iter()
            .copied()
            .filter(|&e| matches!(ctx.mesh.element(e).etype.0 / 100, 3 | 4))
            .collect();
        let pv = pversion(&p);
        if pv && shells.iter().any(|&e| ctx.mesh.element(e).etype.0 / 100 == 3) {
            return Err(unsupported("triangles with p elements (ShellLocalMatrixCartesian)"));
        }
        // ShellSolver.F90:347-349: `MassAssembly` of an eigen analysis
        // (transient and harmonic systems are refused at init).
        let mass_assembly = flag(&p, "eigen analysis");
        // SKIP_BLENDING: no directors and no reparametrization.
        let skip = pv && flag(&p, "skip surface reconstruction");
        // ReadSurfaceDirector: the field `Director` of the mesh when there is
        // one (`VariableGet( Mesh % Variables, 'Director', .TRUE. )`), else
        // `mesh.director`.
        let directors = if skip {
            None
        } else if ctx.sim.vars.get("director").is_some() {
            Some(field_directors(ctx)?)
        } else {
            match p.string("mesh director file") {
                Some(f) => Some(read_directors(f)?),
                None => None,
            }
        };
        let geometry = if skip {
            HashMap::new()
        } else {
            element_geometry(ctx, &shells, directors.as_ref())?
        };
        let pelems = if pv {
            ctx.info(CALLER, "APPLYING CARTESIAN COMPONENTS FORMULATION", 3);
            ctx.info(CALLER, "USE HIGH-ORDER BASIS FUNCTIONS TO HANDLE LOCKING", 3);
            if !beams.is_empty() {
                return Err(unsupported("beam sections with p elements"));
            }
            p_elements(ctx, &shells, &geometry, skip)?
        } else {
            HashMap::new()
        };
        let fe = ctx
            .sim
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature (elmer-fe)".into()))?;
        // `GaussPoints( BGElement )`: the default rule of each family.
        let rule = |code: u16| -> Vec<(f64, f64, f64)> {
            fe.quadrature
                .gauss_points(elmer_core::ElementType(code), None)
                .iter()
                .map(|q| (q.uvw[0], q.uvw[1], q.weight))
                .collect()
        };
        let (quad_points, tri_points) = (rule(404), rule(303));

        // SetSolidCouplingBCs: the solid is not solved meanwhile.
        let coupling = solid_coupling(ctx, &perm, &shells, directors.as_ref())?;
        let parallel = ctx.comm.size() > 1;
        if parallel && !coupling.is_empty() {
            return Err(unsupported("the solid coupling on more than one partition"));
        }
        let mut bulk_rhs = vec![0.0f64; nsize];
        let mut res0 = 1.0;
        for iter in 1..=max_iters + 1 {
            if iter < max_iters + 1 {
                ctx.info(CALLER, &format!("Nonlinear iteration: {iter:4}"), 4);
            }
            let total: Vec<f64> = ctx.primary().expect("checked").values.to_vec();
            ctx.default_initialize()?;
            for &e in &shells {
                if pv {
                    let surface = match geometry.get(&e.0) {
                        Some(g) => crate::cartesian::Surface::Patch(&g.frame),
                        None => chart(ctx, e, flag(&p, "benchmark problem")),
                    };
                    self.p_element(ctx, e, &pelems[&e.0], surface, &total, ld, &opts, iter, &mut bulk_rhs, mass_assembly)?;
                    continue;
                }
                let nodes = ctx.mesh.element(e).nodes.to_vec();
                let mut sol = vec![0.0f64; M * nodes.len()];
                if ld {
                    for (i, &k) in nodes.iter().enumerate() {
                        let s = perm[k as usize];
                        if s == NO_DOF {
                            continue;
                        }
                        for c in 0..M {
                            sol[i * M + c] = total[s as usize * M + c];
                        }
                    }
                }
                let bp = ctx.body_params(e);
                let material = bp.and_then(|b| b.material);
                let need = |key: &str| -> Result<Vec<f64>, SolverError> {
                    at_nodes(ctx, material, key, e)?.ok_or_else(|| {
                        SolverError::fatal("ShellLocalMatrix", format!("{key} not found"))
                    })
                };
                let poisson = need("poisson ratio")?;
                let youngs = need("youngs modulus")?;
                let thickness = match at_nodes(ctx, material, "shell thickness", e)? {
                    Some(t) => t,
                    None => at_nodes(ctx, material, "thickness", e)?.ok_or_else(|| {
                        SolverError::fatal(
                            "ShellLocalMatrix",
                            "Shell Thickness/Thickness undefined",
                        )
                    })?,
                };
                let pressure = at_nodes(ctx, bp.and_then(|b| b.body_force), "normal pressure", e)?
                    .unwrap_or_else(|| vec![0.0; nodes.len()]);
                // ShellSolver.F90:3642-3645: `Density` and `Rayleigh
                // Damping Alpha` of the material.
                let mass_data = if mass_assembly {
                    let rho = need("density")?;
                    let damping = at_nodes(ctx, material, "rayleigh damping alpha", e)?
                        .unwrap_or_else(|| vec![0.0; nodes.len()]);
                    Some((rho, damping))
                } else {
                    None
                };
                let g = &geometry[&e.0];
                let out = shell_local_matrix(
                    &g.frame,
                    &KernelInput {
                        thickness: &thickness,
                        poisson: &poisson,
                        youngs: &youngs,
                        pressure: &pressure,
                        local_sol: &sol,
                        points: if nodes.len() == 3 { &tri_points } else { &quad_points },
                        mass: mass_data.as_ref().map(|(r, d)| (&r[..], &d[..])),
                    },
                    &opts,
                )?;
                // ShellSolver.F90:4677-4679: DefaultUpdateMass, DefaultUpdateDamp.
                if let Some((m, d)) = &out.mass {
                    ctx.default_update_mass(m, e)?;
                    ctx.default_update_damp(d, e)?;
                }
                let n = out.force.len();
                let ls = LocalSystem {
                    n,
                    stiff: out.stiff,
                    mass: None,
                    damp: None,
                    force: out.force,
                };
                ctx.default_update(&ls, e)?;
                if ld && iter == 1 {
                    for (i, &k) in nodes.iter().enumerate() {
                        let s = perm[k as usize];
                        if s == NO_DOF {
                            continue;
                        }
                        for c in 0..M {
                            bulk_rhs[s as usize * M + c] += out.rhs_force[i * M + c];
                        }
                    }
                }
            }
            // ASSEMBLE_BEAMS
            for &e in &beams {
                let nodes = ctx.mesh.element(e).nodes.to_vec();
                let mut sol = vec![0.0f64; M * 2];
                if ld {
                    for (i, &k) in nodes.iter().enumerate() {
                        let s = perm[k as usize] as usize;
                        for c in 0..M {
                            sol[i * M + c] = total[s * M + c];
                        }
                    }
                }
                let (k, f, rhs, mass) = beam_matrix(ctx, e, ld, &sol, !opts.rotate && opts.drilling.is_none(), mass_assembly)?;
                if let Some(m) = &mass {
                    ctx.default_update_mass(m, e)?;
                }
                let ls = LocalSystem {
                    n: f.len(),
                    stiff: k,
                    mass: None,
                    damp: None,
                    force: f,
                };
                ctx.default_update(&ls, e)?;
                if ld && iter == 1 {
                    for (i, &k) in nodes.iter().enumerate() {
                        let s = perm[k as usize] as usize;
                        for c in 0..M {
                            bulk_rhs[s * M + c] += rhs[i * M + c];
                        }
                    }
                }
            }
            ctx.default_finish_bulk_assembly()?;
            let live = pv.then(|| LiveData {
                pelems: &pelems,
                geometry: &geometry,
                total: &total,
            });
            // BOUNDARY_ASSEMBLY: edges and points whose nodes all have dofs.
            let nb = ctx.mesh.n_bulk();
            for t in nb..nb + ctx.mesh.n_boundary() {
                let e = ElemId(t as u32);
                let el = ctx.mesh.element(e);
                if el.etype.0 / 100 > 2 {
                    continue;
                }
                // ActiveBoundaryElement: every dof in the system; the
                // slots of Perm(Indexes(1:nd)).
                let slots: Vec<u32> = if pv {
                    let mut v = Vec::new();
                    ctx.element_slots(e, &mut v);
                    v
                } else {
                    el.nodes.iter().map(|&k| perm[k as usize]).collect()
                };
                if slots.is_empty() || slots.contains(&NO_DOF) {
                    continue;
                }
                let mut sol = vec![0.0f64; M * slots.len()];
                if ld {
                    for (i, &s) in slots.iter().enumerate() {
                        let s = s as usize;
                        for c in 0..M {
                            sol[i * M + c] = total[s * M + c];
                        }
                    }
                }
                let Some((ls, rhs, mass)) = boundary_matrix(ctx, e, ld, &sol, pv, live.as_ref(), mass_assembly)? else {
                    continue;
                };
                if let Some(m) = &mass {
                    ctx.default_update_mass(m, e)?;
                }
                ctx.default_update(&ls, e)?;
                if ld && iter == 1 {
                    for (i, &s) in slots.iter().enumerate() {
                        let s = s as usize;
                        for c in 0..M {
                            bulk_rhs[s * M + c] += rhs[i * M + c];
                        }
                    }
                }
            }
            ctx.default_finish_boundary_assembly()?;
            // DefaultDirichletBCs, then DValues - Values: the increment.
            let (mut values, rows) = ctx.dirichlet_values_with_rows()?;
            for &(k, v) in &coupling {
                match values.iter_mut().find(|(j, _)| *j == k) {
                    Some(e) => e.1 = v,
                    None => values.push((k, v)),
                }
            }
            let cur = ctx.primary().expect("checked").values.to_vec();
            let fixed: Vec<(u32, f64)> = values
                .iter()
                .map(|&(k, v)| (k, v - cur[k as usize]))
                .collect();
            if parallel {
                // DefaultDirichletBCs enforced the conditions once already:
                // every holder of a shared row then has the summed diagonal,
                // which the second EnforceDirichletConditions sums again.
                ctx.apply_dirichlet_values_with_rows(&values, &rows)?;
                ctx.apply_dirichlet_values(&fixed)?;
            } else {
                ctx.apply_dirichlet_values_with_rows(&fixed, &rows)?;
            }
            if mass_assembly {
                // DefaultDirichletBCs on `Matrix % MassValues`.
                ctx.dirichlet_mass(&fixed)?;
            }
            if ld {
                if iter == 1 {
                    let (mx, norm) = load_norms(ctx, &perm, &bulk_rhs)?;
                    if mx < AEPS {
                        ctx.info(CALLER, "No distributed loads ... ", 4);
                        res0 = 1.0;
                    } else {
                        res0 = norm;
                    }
                }
                let rhs = ctx.system().map(|s| s.rhs.clone()).unwrap_or_default();
                let res = load_norms(ctx, &perm, &rhs)?.1 / res0;
                ctx.info(
                    CALLER,
                    &format!(
                        "Residual for nonlinear iterate{:4}{}",
                        iter - 1,
                        elmer_solver::fortran_fmt::es(res, 12, 3)
                    ),
                    3,
                );
                if res < tol {
                    ctx.info(CALLER, "Nonlinear iteration is terminated succesfully", 3);
                    break;
                } else if iter > max_iters {
                    if flag(&p, "nonlinear system abort not converged") {
                        return Err(SolverError::fatal(
                            CALLER,
                            "Nonlinear iteration did not converge to tolerance",
                        ));
                    }
                    ctx.info(
                        CALLER,
                        "Nonlinear iteration did not converge to tolerance",
                        6,
                    );
                    break;
                }
                ctx.primary_mut().expect("checked").values.fill(0.0);
            }
            ctx.default_solve()?;
            if ld {
                let v = ctx.primary_mut().expect("checked");
                for (x, t) in v.values.iter_mut().zip(&total) {
                    *x = match relax {
                        Some(r) => t + r * *x,
                        None => t + *x,
                    };
                }
            }
            if !ld {
                break;
            }
        }
        if displace_on {
            ctx.info(
                CALLER,
                "Displacing the mesh with computed displacement field",
                4,
            );
            displace(ctx, 1.0);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A `Mass` (or `Spring`) of one value per component on a 2-node edge of
    /// length 3: each component's block is `v L/6 [2 1; 1 2]`, and the
    /// components do not couple.
    #[test]
    fn boundary_mass_of_an_edge() {
        let len = 3.0;
        let v = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let mut a = vec![0.0; 144];
        let g = 1.0 / 3.0f64.sqrt();
        for u in [-g, g] {
            add_diagonal(&mut a, v, &[(1.0 - u) / 2.0, (1.0 + u) / 2.0], len / 2.0);
        }
        for r in 0..12 {
            for c in 0..12 {
                let want = match (r % M == c % M, r / M == c / M) {
                    (true, true) => v[r % M] * len / 3.0,
                    (true, false) => v[r % M] * len / 6.0,
                    _ => 0.0,
                };
                assert!((a[r * 12 + c] - want).abs() < 1e-14, "{r} {c}");
            }
        }
    }
}
