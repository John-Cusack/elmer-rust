//! Boundary element matrix and force of the linear small-strain path of
//! `ElasticSolve.F90` `LocalBoundaryMatrix` (`:5318`): surface traction,
//! normal traction (pressure) and spring conditions.
//!
//! Not covered: FSI traction, large-deflection cofactor terms, lumping loads
//! and `Normal-Tangential` rotation (the assembler's job). The normal is
//! `NormalVector`'s, and the load is multiplied by its length
//! (`MetricTerm`) as LocalBoundaryMatrix does.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint, Quadrature};

use crate::bulk::CoordSystem;
use crate::error::StressError;

/// Spring condition of a boundary, per element node.
#[derive(Clone, Debug)]
pub enum Spring<'a> {
    None,
    /// `Spring`: `k (u.n) n` against the reference normal.
    Normal(&'a [f64]),
    /// `Spring i` / `Spring ij`: `K(i,j)` per node.
    Tensor(&'a [[[f64; 3]; 3]]),
}

#[derive(Clone, Debug)]
pub struct StressBoundaryInput<'a> {
    /// Boundary element type (202, 303, 404, ...).
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub cdim: usize,
    pub coord: CoordSystem,
    /// `Surface Traction i` / `Force i`, per node.
    pub traction: &'a [[f64; 3]],
    /// `Normal Surface Traction` / `Normal Force`, per node (positive along the
    /// outward normal).
    pub normal_traction: &'a [f64],
    pub spring: Spring<'a>,
    /// Centre of the parent element Elmer chose for the boundary (left parent,
    /// else right), as `NodalBasisFunctions` at `u = 1/3 | 0` gives it. The
    /// normal is turned to point away from it (`CheckNormalDirectionParent`).
    pub parent_center: [f64; 3],
    /// Gauss points per element; `None` is the Elmer default rule.
    pub np: Option<usize>,
    /// Dofs per basis function in the local system (`cdim`, or `cdim + 1`
    /// under `Incompressible`); 0 means `cdim`.
    pub stride: usize,
    /// `Pseudo-Traction` (the BC's, else the solver's): the load is not
    /// multiplied by the length of the normal (`MetricTerm`).
    pub pseudo_traction: bool,
}

/// `NormalVector(Boundary, Nodes, u, v)` (ElementGeometry.F90:634) before its
/// direction check, in its arithmetic: the tangents `dx/du`, `dx/dv` as
/// `DOT_PRODUCT(dLBasisdx, x)` of the nodal derivatives, then a line in 2-D
/// gives `(-dydu, dxdu) / SQRT(dxdu**2 + dydu**2)` and a face in 3-D the
/// cross product times `1 / SQRT(Auu*Avv - Auv*Auv)` of the metric. The
/// result is a unit vector only to rounding, which `MetricTerm` carries.
fn normal_vector(etype: ElementType, xyz: &[[f64; 3]], uvw: [f64; 3], edim: usize) -> Result<[f64; 3], StressError> {
    let def = elmer_fe::element_type(etype.0).map_err(|e| StressError::Basis(e.to_string()))?;
    let n = def.n_nodes;
    let mut dl = vec![[0.0; 3]; n];
    elmer_fe::basis::nodal_first_derivatives(def, uvw[0], uvw[1], 0.0, &mut dl);
    let dot = |c: usize, a: usize| (0..n).fold(0.0, |s, k| s + dl[k][c] * xyz[k][a]);
    if edim == 1 {
        let (dxdu, dydu) = (dot(0, 0), dot(0, 1));
        let deta = dxdu * dxdu + dydu * dydu;
        if deta <= 0.0 {
            return Ok([0.0; 3]);
        }
        let deta = 1.0 / deta.sqrt();
        return Ok([-dydu * deta, dxdu * deta, 0.0]);
    }
    let (dxdu, dydu, dzdu) = (dot(0, 0), dot(0, 1), dot(0, 2));
    let (dxdv, dydv, dzdv) = (dot(1, 0), dot(1, 1), dot(1, 2));
    let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
    let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
    let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
    let det = auu * avv - auv * auv;
    if det <= 0.0 {
        return Err(StressError::Basis("degenerate boundary element".into()));
    }
    let deta = 1.0 / det.sqrt();
    Ok([
        (dydu * dzdv - dydv * dzdu) * deta,
        (dxdv * dzdu - dxdu * dzdv) * deta,
        (dxdu * dydv - dxdv * dydu) * deta,
    ])
}

/// Boundary element force and spring matrix. Overwrites `out`.
pub fn stress_boundary_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &StressBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    let points = quad.gauss_points(inp.etype, inp.np);
    boundary_impl(basis, &points, inp.etype.n_nodes(), inp, out)
}

/// [`stress_boundary_local`] for `nd >= n` basis functions per component on
/// the given rule (`StressBoundary(..., n, ntot, ...)`): loads, springs and
/// the normal come from the nodal functions; `out` is `nd * cdim` square.
pub fn stress_boundary_local_p(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &StressBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    if nd < inp.etype.n_nodes() {
        return Err(StressError::Input(format!("{nd} basis functions for {} nodes", inp.etype.n_nodes())));
    }
    boundary_impl(basis, points, nd, inp, out)
}

fn boundary_impl(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &StressBoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    let n = inp.etype.n_nodes();
    let cdim = inp.cdim;
    let axi = inp.coord == CoordSystem::AxiSymmetric;
    let edim = match inp.etype.family() {
        2 => 1,
        3 | 4 => 2,
        f => {
            return Err(StressError::Unsupported(format!(
                "boundary element family {f}"
            )))
        }
    };
    if edim + 1 != cdim {
        return Err(StressError::Unsupported(format!(
            "{}D boundary element in a {cdim}D mesh",
            edim
        )));
    }
    if inp.xyz.len() != n || inp.traction.len() != n || inp.normal_traction.len() != n {
        return Err(StressError::Input(format!(
            "element {} needs {n} nodal values",
            inp.etype.0
        )));
    }
    // `ndim`: the pressure of `Incompressible` follows the displacement.
    let st = inp.stride.max(cdim);
    let ndof = nd * st;
    *out = LocalSystem::zeros(ndof);

    // CheckNormalDirection: the element's centre (NodalBasisFunctions at
    // u = 1/3 | 0) against the parent's; the normal at each point is turned
    // to point away from the parent.
    let centre_uvw = if inp.etype.family() == 3 {
        [1.0 / 3.0, 1.0 / 3.0, 0.0]
    } else {
        [0.0; 3]
    };
    let mut be = BasisEval::default();
    basis
        .eval(inp.etype, inp.xyz, centre_uvw, &mut be)
        .map_err(StressError::Basis)?;
    let centre: [f64; 3] =
        std::array::from_fn(|a| (0..n).map(|k| be.basis[k] * inp.xyz[k][a]).sum());
    let dcoord: [f64; 3] = std::array::from_fn(|a| inp.parent_center[a] - centre[a]);

    for qp in points {
        basis
            .eval(inp.etype, inp.xyz, qp.uvw, &mut be)
            .map_err(StressError::Basis)?;
        if be.basis.len() < nd {
            return Err(StressError::Input(format!("{} basis functions for {nd} dofs", be.basis.len())));
        }
        let bas = &be.basis;
        let mut s = be.det_j * qp.weight;
        if axi {
            let r: f64 = (0..n).map(|k| bas[k] * inp.xyz[k][0]).sum();
            s *= r;
        }
        // LocalBoundaryMatrix (ElasticSolve.F90:5499-5505), small displacements:
        // `RefNormal = NormalVector(Element, Nodes, u, v, .TRUE.)`, `Normal`
        // the same (CofDefG = I) and `MetricTerm = SQRT(SUM(Normal**2))`.
        let mut normal = normal_vector(inp.etype, inp.xyz, qp.uvw, edim)?;
        if (0..3).map(|a| dcoord[a] * normal[a]).sum::<f64>() > 0.0 {
            for v in &mut normal {
                *v = -*v;
            }
        }
        let metric = (0..cdim).map(|i| normal[i] * normal[i]).sum::<f64>().sqrt();

        // `Force = SUM(NodalBeta*Basis) * Normal` is added first, then
        // `Force(i) = SUM(LoadVector(i,:)*Basis)` times `MetricTerm` unless
        // `Pseudo-Traction`.
        let beta: f64 = (0..n).map(|k| inp.normal_traction[k] * bas[k]).sum();
        let fb: [f64; 3] = std::array::from_fn(|i| beta * normal[i]);
        for q in 0..nd {
            for i in 0..cdim {
                out.force[q * st + i] += s * bas[q] * fb[i];
            }
        }
        let force: [f64; 3] = std::array::from_fn(|i| {
            if i < cdim {
                (0..n).map(|k| inp.traction[k][i] * bas[k]).sum::<f64>()
            } else {
                0.0
            }
        });
        for q in 0..nd {
            for i in 0..cdim {
                out.force[q * st + i] += if inp.pseudo_traction {
                    s * bas[q] * force[i]
                } else {
                    s * bas[q] * force[i] * metric
                };
            }
        }

        match &inp.spring {
            Spring::None => {}
            Spring::Normal(k) => {
                let kc: f64 = (0..n).map(|m| bas[m] * k[m]).sum();
                for p in 0..nd {
                    for i in 0..cdim {
                        for q in 0..nd {
                            for j in 0..cdim {
                                out.stiff[(p * st + i) * ndof + q * st + j] +=
                                    kc * bas[q] * normal[j] * bas[p] * normal[i] * s;
                            }
                        }
                    }
                }
            }
            Spring::Tensor(k) => {
                let mut kc = [[0.0; 3]; 3];
                for (i, row) in kc.iter_mut().enumerate().take(cdim) {
                    for (j, v) in row.iter_mut().enumerate().take(cdim) {
                        *v = (0..n).map(|m| bas[m] * k[m][i][j]).sum();
                    }
                }
                for p in 0..nd {
                    for i in 0..cdim {
                        for q in 0..nd {
                            for j in 0..cdim {
                                out.stiff[(p * st + i) * ndof + q * st + j] +=
                                    kc[i][j] * bas[q] * bas[p] * s;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
