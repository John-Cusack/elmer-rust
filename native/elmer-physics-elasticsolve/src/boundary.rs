//! Boundary element system of `ElasticSolve.F90` `LocalBoundaryMatrix` (`:5318`):
//! surface traction, normal traction (pressure) and spring conditions, with the
//! cofactor terms of `Large Deflection` and `Pseudo-Traction`.
//!
//! The `FSI BC` traction of the adjacent flow element (`LocalBoundaryMatrix`,
//! ElasticSolve.F90:5396-5521) is in [`FsiInput`].
//!
//! Not covered: lumping loads, the mixed formulation and the
//! `Normal-Tangential` rotation (the assembler's job).

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};
use elmer_physics_elastic::{CoordSystem, Spring};

use crate::error::ElasticError;
use crate::tensor::{self as t3, identity, T3, ZERO};

/// The parent element the boundary element's displacement gradient is read from
/// (`GetElementNodes( ParentNodes, ParentElement )`).
#[derive(Clone, Debug)]
pub struct ParentInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// Parent displacement at its nodes, `cdim` components used.
    pub disp: &'a [[f64; 3]],
    /// Local coordinates of each boundary node in the parent, in the boundary
    /// element's node order (`Parent % TYPE % NodeU/V/W` of the matching node).
    pub node_uvw: &'a [[f64; 3]],
    /// Centre of the parent: the fluid normal of an `FSI BC` points away from
    /// it (`CheckNormalDirectionParent`).
    pub center: [f64; 3],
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

/// The flow element of an `FSI BC` (`FlowElement`, ElasticSolve.F90:2565-2630):
/// its nodes displaced by the displacement the solver call started from
/// (`PrevSOL`), the flow solution and the (drag-scaled) viscosity at them.
#[derive(Clone, Debug)]
pub struct FsiInput<'a> {
    pub etype: ElementType,
    /// `FlowNodes`: the flow element's nodes plus `PrevSOL` where the
    /// displacement has a dof.
    pub xyz: &'a [[f64; 3]],
    /// Velocity at the flow element's nodes (`FlowSol % DOFs - 1` components).
    pub velocity: &'a [[f64; 3]],
    pub pressure: &'a [f64],
    /// `Viscosity` of the flow material times `FSI Drag Multiplier`.
    pub viscosity: &'a [f64],
    /// Local coordinates of each boundary node in the flow element, in the
    /// boundary element's node order (`fx`, `fy`, `fz`).
    pub node_uvw: &'a [[f64; 3]],
    /// `CompressibilityDefined`: any `Compressibility Model` given (the
    /// Fortran test `/= 'incompressible' .OR. /= 'artificial compressible'`
    /// holds for every value).
    pub compressible: bool,
}

/// `FlowStress` at boundary local point `uvw` (ElasticSolve.F90:5466-5488):
/// `mu (grad u + grad u^T) - p I`, less `2/3 mu tr(grad u)` on the diagonal
/// when compressible; `bas` is the boundary basis at the point.
fn flow_stress(
    basis: &dyn ElementBasis,
    f: &FsiInput<'_>,
    bas: &[f64],
    cdim: usize,
    fbe: &mut BasisEval,
) -> Result<T3, ElasticError> {
    let n = f.node_uvw.len();
    let fuvw: [f64; 3] = std::array::from_fn(|a| (0..n).map(|k| bas[k] * f.node_uvw[k][a]).sum());
    basis.eval(f.etype, f.xyz, fuvw, fbe).map_err(ElasticError::Basis)?;
    let fnn = f.xyz.len();
    // Grad = MATMUL( Velocity(:,1:fn), FdBasisdx )
    let mut grad = ZERO;
    for (a, row) in grad.iter_mut().enumerate() {
        for (b, g) in row.iter_mut().enumerate() {
            *g = (0..fnn).map(|k| f.velocity[k][a] * fbe.dbasis_dx[k][b]).sum();
        }
    }
    // EffectiveViscosity's value is overwritten by the plain one (:5476-5478).
    let mu: f64 = (0..fnn).map(|k| f.viscosity[k] * fbe.basis[k]).sum();
    let p: f64 = (0..fnn).map(|k| f.pressure[k] * fbe.basis[k]).sum();
    let mut st = ZERO;
    for a in 0..3 {
        for b in 0..3 {
            st[a][b] = mu * (grad[a][b] + grad[b][a]);
        }
    }
    let tr: f64 = (0..cdim).map(|i| grad[i][i]).sum();
    for (i, row) in st.iter_mut().enumerate().take(cdim) {
        row[i] -= p;
        if f.compressible {
            row[i] -= mu * (2.0 / 3.0) * tr;
        }
    }
    Ok(st)
}

#[derive(Clone, Debug)]
pub struct BoundaryInput<'a> {
    /// Boundary element type (202, 303, 404, ...).
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    pub cdim: usize,
    pub coord: CoordSystem,
    pub large_deflection: bool,
    /// `Pseudo-Traction`: the traction is a force per reference area, so it is
    /// not scaled by the deformed-to-reference area ratio.
    pub pseudo_traction: bool,
    /// `Surface Traction i` / `Force i`, per node.
    pub traction: &'a [[f64; 3]],
    /// `Normal Surface Traction` / `Normal Force`, per node.
    pub normal_traction: &'a [f64],
    pub spring: Spring<'a>,
    pub parent: ParentInput<'a>,
    /// The orientation of the boundary normal.
    pub side: NormalSide,
    /// Gauss points per element; `None` is the Elmer default rule.
    pub np: Option<usize>,
    /// `DOFs` per basis function in the local system: `cdim`, or `cdim + 1`
    /// with the pressure of `Incompressible` (its rows get no load).
    pub stride: usize,
    /// The flow traction of an `FSI BC`.
    pub fsi: Option<FsiInput<'a>>,
    /// The boundary element is an active p element (`NormalVector`).
    pub p_element: bool,
}

/// The unit normal of a boundary element at a point, unoriented:
/// `NormalVector(Element, Nodes, u, v, .TRUE.)` (ElasticSolve.F90:5499),
/// [`elmer_physics_elastic::normal_vector`]; the orientation is applied
/// by the caller.
fn boundary_normal(inp: &BoundaryInput<'_>, uvw: [f64; 3]) -> Result<[f64; 3], ElasticError> {
    elmer_physics_elastic::normal_vector(inp.etype, inp.xyz, uvw[0], uvw[1], inp.p_element)
        .ok_or_else(|| ElasticError::Basis("degenerate boundary element".into()))
}

/// Boundary element force and spring matrix. Overwrites `out`.
pub fn elastic_boundary_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &BoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), ElasticError> {
    let points = quad.gauss_points(inp.etype, inp.np);
    elastic_boundary_local_p(basis, &points, inp.etype.n_nodes(), inp, out)
}

/// [`elastic_boundary_local`] over the `ntot >= n` basis functions of a p
/// boundary element on the given rule (`LocalBoundaryMatrix` with `ntot`):
/// the loads are interpolated with the nodal functions and act on every
/// basis function. The parent's deformation (`Large Deflection`) is not
/// available on p elements; it is needed only for a normal traction or a
/// traction that is not a `Pseudo-Traction` (the deformed normal and its
/// metric), so the other loads are assembled as Fortran's (`beta = 0` adds
/// exact zeros).
pub fn elastic_boundary_local_p(
    basis: &dyn ElementBasis,
    points: &[elmer_core::QuadPoint],
    ntot: usize,
    inp: &BoundaryInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), ElasticError> {
    let n = inp.etype.n_nodes();
    let deformed_normal = !inp.pseudo_traction || inp.normal_traction.iter().any(|&b| b != 0.0);
    let use_parent = inp.large_deflection && (ntot == n || deformed_normal);
    if ntot > n && inp.large_deflection && deformed_normal {
        return Err(ElasticError::Unsupported(
            "Large Deflection normal or non-pseudo traction loads on p elements".into(),
        ));
    }
    let cdim = inp.cdim;
    let axi = inp.coord == CoordSystem::AxiSymmetric;
    let edim = match inp.etype.family() {
        2 => 1,
        3 | 4 => 2,
        f => return Err(ElasticError::Unsupported(format!("boundary element family {f}"))),
    };
    if edim + 1 != cdim {
        return Err(ElasticError::Unsupported(format!("{edim}D boundary element in a {cdim}D mesh")));
    }
    if inp.xyz.len() != n || inp.traction.len() != n || inp.normal_traction.len() != n || inp.parent.node_uvw.len() != n {
        return Err(ElasticError::Input(format!("element {} needs {n} nodal values", inp.etype.0)));
    }
    let dofs = inp.stride.max(cdim);
    let ndof = ntot * dofs;
    *out = LocalSystem::zeros(ndof);
    let eye = identity(cdim);

    // Orientation is a property of the element: decided at its centre.
    let centre_uvw = if inp.etype.family() == 3 { [1.0 / 3.0, 1.0 / 3.0, 0.0] } else { [0.0; 3] };
    let mut be = BasisEval::default();
    basis.eval(inp.etype, inp.xyz, centre_uvw, &mut be).map_err(ElasticError::Basis)?;
    let centre: [f64; 3] = std::array::from_fn(|a| (0..n).map(|k| be.basis[k] * inp.xyz[k][a]).sum());
    let n_centre = boundary_normal(inp, centre_uvw)?;
    let towards = |c: &[f64; 3]| (0..3).map(|a| (c[a] - centre[a]) * n_centre[a]).sum::<f64>() > 0.0;
    let sign = match &inp.side {
        NormalSide::Away(c) if towards(c) => -1.0,
        NormalSide::Into(c) if !towards(c) => -1.0,
        _ => 1.0,
    };
    // `SUM( RefNormal * FluidNormal ) > 0` (ElasticSolve.F90:5518).
    let fluid_sign = if (sign < 0.0) == towards(&inp.parent.center) { 1.0 } else { -1.0 };

    if let Some(f) = &inp.fsi {
        if ntot != n {
            return Err(ElasticError::Unsupported("FSI BC on p elements".into()));
        }
        if f.node_uvw.len() != n || f.velocity.len() != f.xyz.len() || f.pressure.len() != f.xyz.len() || f.viscosity.len() != f.xyz.len() {
            return Err(ElasticError::Input("FSI flow element data of the wrong size".into()));
        }
    }
    let mut pbe = BasisEval::default();
    let mut fbe = BasisEval::default();
    for qp in points {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(ElasticError::Basis)?;
        let bas = &be.basis;
        let mut s = be.det_j * qp.weight;
        let mut r = 0.0;
        if axi {
            r = (0..n).map(|k| bas[k] * inp.xyz[k][0]).sum();
            s *= r;
        }

        let mut ref_normal = boundary_normal(inp, qp.uvw)?;
        for v in &mut ref_normal {
            *v *= sign;
        }

        // Cofactor of the deformation gradient at the point, from the parent.
        let cof: T3 = if use_parent {
            let puvw: [f64; 3] =
                std::array::from_fn(|a| (0..n).map(|k| bas[k] * inp.parent.node_uvw[k][a]).sum());
            basis.eval(inp.parent.etype, inp.parent.xyz, puvw, &mut pbe).map_err(ElasticError::Basis)?;
            let np = inp.parent.xyz.len();
            let mut grad = ZERO;
            for a in 0..cdim {
                for b in 0..cdim {
                    grad[a][b] = (0..np).map(|k| inp.parent.disp[k][a] * pbe.dbasis_dx[k][b]).sum();
                }
            }
            let defg = t3::add(&eye, &grad);
            let mut det = t3::det(&defg, cdim);
            if axi {
                det *= 1.0 + (0..np).map(|k| pbe.basis[k] * inp.parent.disp[k][0]).sum::<f64>() / r;
            }
            let inv = t3::invert(&defg, cdim)
                .ok_or_else(|| ElasticError::Numerical("singular deformation gradient at the boundary".into()))?;
            t3::scale(&t3::transpose(&inv), det)
        } else {
            eye
        };
        let normal: [f64; 3] =
            std::array::from_fn(|a| if a < cdim { (0..cdim).map(|b| cof[a][b] * ref_normal[b]).sum() } else { 0.0 });
        let metric = (0..cdim).map(|a| normal[a] * normal[a]).sum::<f64>().sqrt();

        let beta: f64 = (0..n).map(|k| inp.normal_traction[k] * bas[k]).sum();
        let mut pressure_force: [f64; 3] = std::array::from_fn(|a| beta * normal[a]);
        if let Some(f) = &inp.fsi {
            // `FluidNormal = NormalVector( ..., Parent=Parent )` points out of
            // the structural parent: `Force = Force +- MATMUL( FlowStress,
            // Normal )` by the side `RefNormal` is on.
            let st = flow_stress(basis, f, bas, cdim, &mut fbe)?;
            for (a, pf) in pressure_force.iter_mut().enumerate() {
                let v = (0..3).map(|b| st[a][b] * normal[b]).sum::<f64>();
                if fluid_sign > 0.0 {
                    *pf += v;
                } else {
                    *pf -= v;
                }
            }
        }
        let traction: [f64; 3] =
            std::array::from_fn(|a| if a < cdim { (0..n).map(|k| inp.traction[k][a] * bas[k]).sum() } else { 0.0 });
        let scale = if inp.pseudo_traction { 1.0 } else { metric };
        // LocalBoundaryMatrix adds the normal traction, then the traction:
        // `s * Basis(q) * Force(i)` and `s * Basis(q) * Force(i) * MetricTerm`.
        for q in 0..ntot {
            for i in 0..cdim {
                out.force[q * dofs + i] += s * bas[q] * pressure_force[i];
            }
        }
        for q in 0..ntot {
            for i in 0..cdim {
                out.force[q * dofs + i] += if inp.pseudo_traction {
                    s * bas[q] * traction[i]
                } else {
                    s * bas[q] * traction[i] * scale
                };
            }
        }

        match &inp.spring {
            Spring::None => {}
            Spring::Normal(k) => {
                let kc: f64 = (0..n).map(|m| bas[m] * k[m]).sum();
                for p in 0..ntot {
                    for i in 0..cdim {
                        for q in 0..ntot {
                            for j in 0..cdim {
                                out.stiff[(p * dofs + i) * ndof + q * dofs + j] +=
                                    kc * bas[q] * ref_normal[j] * bas[p] * ref_normal[i] * s;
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
                for p in 0..ntot {
                    for i in 0..cdim {
                        for q in 0..ntot {
                            for j in 0..cdim {
                                out.stiff[(p * dofs + i) * ndof + q * dofs + j] += kc[i][j] * bas[q] * bas[p] * s;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

pub use elmer_physics_elastic::nodes::node_uvw;
