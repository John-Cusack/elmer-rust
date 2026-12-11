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

/// The side `CheckNormalDirection` (ElementGeometry.F90:455-565) turns the
/// normal of a boundary element to.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NormalSide {
    /// Away from the element with this centre.
    Away([f64; 3]),
    /// Into the element with this centre (the `Normal Target Body`).
    Into([f64; 3]),
    /// Between two elements of one body: as the boundary element's node order
    /// gives it.
    AsIs,
}

impl NormalSide {
    /// Which of a boundary element's parents (the left, then the right; each
    /// its body number) `CheckNormalDirection` measures the normal against, and
    /// whether the normal points into it: `out_body` is the condition's `Normal
    /// Target Body` (0 without one), `passive` tells a parent's
    /// `CheckPassiveElement`.
    pub fn parent(left: Option<usize>, right: Option<usize>, out_body: usize, passive: [bool; 2]) -> Option<(usize, bool)> {
        let (side, body) = match (left, right) {
            (Some(l), Some(r)) if out_body > 0 => {
                if l == out_body {
                    (1, r)
                } else {
                    (0, l)
                }
            }
            (Some(l), Some(r)) if l > r => (0, l),
            (Some(l), Some(r)) if l < r => (1, r),
            (Some(l), Some(r)) => match passive {
                [true, false] => (1, r),
                [false, true] => (0, l),
                _ => return None,
            },
            (Some(l), None) => (0, l),
            (None, Some(r)) => (1, r),
            (None, None) => return None,
        };
        Some((side, out_body > 0 && body == out_body))
    }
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
    /// The orientation of the boundary normal.
    pub side: NormalSide,
    /// Gauss points per element; `None` is the Elmer default rule.
    pub np: Option<usize>,
    /// Dofs per basis function in the local system (`cdim`, or `cdim + 1`
    /// under `Incompressible`); 0 means `cdim`.
    pub stride: usize,
    /// `Pseudo-Traction` (the BC's, else the solver's): the load is not
    /// multiplied by the length of the normal (`MetricTerm`).
    pub pseudo_traction: bool,
    /// The boundary element is an active p element ([`normal_vector`]).
    pub p_element: bool,
}

/// `NormalVector(Boundary, Nodes, u, v)` (ElementGeometry.F90:634-751)
/// before its orientation check: of a line in a 2-D mesh `(-dy/du, dx/du,
/// 0) / SQRT(dx/du**2 + dy/du**2)`, of a surface `dx/du x dx/dv` times
/// `1/SQRT(Auu*Avv - Auv*Auv)`, the tangents `DOT_PRODUCT`s of the local
/// derivatives (`NodalFirstDerivatives`) with the nodes. `p_element`: an
/// active p element, whose triangle has the derivatives on the p reference
/// triangle (`dTriangleNodalPBasisAll`, PElementBase.F90:1629, through
/// ElementBasis.F90:2276); the normal is the same but for rounding. `None`
/// for other elements and where Elmer would divide by zero.
pub fn normal_vector(etype: ElementType, xyz: &[[f64; 3]], u: f64, v: f64, p_element: bool) -> Option<[f64; 3]> {
    let def = elmer_fe::element_type(etype.0).ok()?;
    let n = def.n_nodes;
    if xyz.len() < n {
        return None;
    }
    let mut dl = vec![[0.0f64; 3]; n];
    let dot = |dl: &[[f64; 3]], k: usize, c: usize| (0..n).fold(0.0, |acc, i| acc + dl[i][k] * xyz[i][c]);
    match def.dim {
        1 => {
            elmer_fe::basis::nodal_first_derivatives(def, u, 0.0, 0.0, &mut dl);
            let (dxdu, dydu) = (dot(&dl, 0, 0), dot(&dl, 0, 1));
            let det = dxdu * dxdu + dydu * dydu;
            if det <= 0.0 {
                return None;
            }
            let det = 1.0 / det.sqrt();
            Some([-dydu * det, dxdu * det, 0.0])
        }
        2 => {
            if p_element && etype.0 == 303 {
                let (half, c6) = (1.0 / 2.0, 3f64.sqrt() / 6.0);
                dl.copy_from_slice(&[[-half, -c6, 0.0], [half, -c6, 0.0], [0.0, 2.0 * c6, 0.0]]);
            } else {
                elmer_fe::basis::nodal_first_derivatives(def, u, v, 0.0, &mut dl);
            }
            let (dxdu, dydu, dzdu) = (dot(&dl, 0, 0), dot(&dl, 0, 1), dot(&dl, 0, 2));
            let (dxdv, dydv, dzdv) = (dot(&dl, 1, 0), dot(&dl, 1, 1), dot(&dl, 1, 2));
            let auu = dxdu * dxdu + dydu * dydu + dzdu * dzdu;
            let auv = dxdu * dxdv + dydu * dydv + dzdu * dzdv;
            let avv = dxdv * dxdv + dydv * dydv + dzdv * dzdv;
            let a = auu * avv - auv * auv;
            if a <= 0.0 {
                return None;
            }
            let det = 1.0 / a.sqrt();
            Some([
                (dydu * dzdv - dydv * dzdu) * det,
                (dxdv * dzdu - dxdu * dzdv) * det,
                (dxdu * dydv - dxdv * dydu) * det,
            ])
        }
        _ => None,
    }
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
    // to its side.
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
    // Whether a normal points to the wrong side (`SUM( dCoord * Normal ) > 0`).
    let wrong = |normal: &[f64; 3]| {
        let towards = |c: &[f64; 3]| (0..3).map(|a| (c[a] - centre[a]) * normal[a]).sum::<f64>() > 0.0;
        match &inp.side {
            NormalSide::Away(c) => towards(c),
            NormalSide::Into(c) => !towards(c),
            NormalSide::AsIs => false,
        }
    };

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
        let mut normal = normal_vector(inp.etype, inp.xyz, qp.uvw[0], qp.uvw[1], inp.p_element)
            .ok_or_else(|| StressError::Basis("degenerate boundary element".into()))?;
        if wrong(&normal) {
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
