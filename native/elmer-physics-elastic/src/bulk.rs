//! Bulk element matrix and force of the linear small-strain path of
//! `ElasticSolve.F90` `LocalMatrix` (`:3716`), which is what `StressSolve`
//! delegates to unless `Legacy Assembly` is set (`StressSolve.F90:213`).
//!
//! DOF layout is node-major, component-minor: row `cdim*p + i` is component
//! `i` of node `p` (Elmer's `DOFs*(p-1)+i`).

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, QuadPoint, Quadrature};

use crate::error::StressError;
use crate::material::{
    condense_plane, rotate_c, ElasticLaw, PointLaw, Tensor3, Voigt6, I1, I2, ZERO3,
};

/// `CurrentCoordinateSystem()`: only the two systems the linear solver supports.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum CoordSystem {
    Cartesian,
    /// `Coordinate System = Axi Symmetric`: x is the radius, y the axis.
    AxiSymmetric,
}

/// Material and load data asked for at the integration points rather than
/// interpolated from the nodes (`Youngs Modulus at IP`, `Poisson Ratio at IP`,
/// `Heat Expansion Coefficient IP`, `Stress Bodyforce at IP`). Each vector has one
/// entry per Gauss point, in the order of `Quadrature::gauss_points`; a quantity
/// left `None` is interpolated from the nodes as usual. Isotropic materials only,
/// as in `ElasticSolve.F90`.
#[derive(Clone, Debug, Default)]
pub struct IpProps {
    pub young: Option<Vec<f64>>,
    pub poisson: Option<Vec<f64>>,
    /// One value, applied to the three diagonal entries of the expansion tensor.
    pub beta: Option<Vec<f64>>,
    /// `Stress Bodyforce 1..3` per point; replaces the nodal load.
    pub load: Option<Vec<[f64; 3]>>,
    /// `Stress Pressure` per point; read with the load, as `LoadIP_h(4)` is.
    pub pressure: Option<Vec<f64>>,
}

/// Everything `LocalMatrix` reads for one bulk element, already evaluated at
/// the element nodes (`n` values each; Lagrange elements, so `ntot == n`).
#[derive(Clone, Debug)]
pub struct StressBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// `CoordinateSystemDimension()`: 2 or 3 (2 for axisymmetric as well).
    pub cdim: usize,
    pub coord: CoordSystem,
    /// `Plane Stress` of the Equation section. Meaningful for `cdim == 2`
    /// Cartesian only, as in Elmer.
    pub plane_stress: bool,
    pub law: &'a ElasticLaw,
    /// `Density`, per node. Used for the mass matrix only.
    pub density: &'a [f64],
    /// `Damping`, per node.
    pub damping: Option<&'a [f64]>,
    /// `Stress Bodyforce 1..3`, per node.
    pub load: &'a [[f64; 3]],
    /// `Stress Pressure`: enters as `p div(v)`, per node.
    pub pressure_load: Option<&'a [f64]>,
    /// `Stress Load` in Voigt form (xx yy zz xy yz xz), per node.
    pub stress_load: Option<&'a [Voigt6]>,
    /// `GPA Coeff` at the nodes when the body force sets `Gravitational
    /// Prestress Advection` (rho g of the advected prestress).
    pub gpa: Option<&'a [f64]>,
    /// `Strain Load` in Voigt form with engineering shear, per node.
    pub strain_load: Option<&'a [Voigt6]>,
    /// Temperature minus `Reference Temperature`, per node.
    pub temperature: Option<&'a [f64]>,
    /// Diagonal of `Heat Expansion Coefficient`, per node.
    pub heat_expansion: Option<&'a [[f64; 3]]>,
    /// Assemble `out.mass` (and `out.damp` when `damping` is given).
    pub want_mass: bool,
    /// Gauss points per element; `None` is the Elmer default rule.
    pub np: Option<usize>,
    /// Quantities given at the integration points.
    pub ip: Option<&'a IpProps>,
    /// The geometric stiffness of the prestressed state (the second pass of
    /// `Geometric Stiffness` / `Stability Analysis`).
    pub geometric: Option<Geometric<'a>>,
    /// StressSolve's `Incompressible`: a pressure unknown after the `cdim`
    /// displacement components of each dof (`ndim = dim + 1`).
    pub incompressible: bool,
    /// `Maxwell material` at this element.
    pub maxwell: Option<Maxwell<'a>>,
    /// `LocalDisplacement`: the current iterate at the element's dofs (`nd`
    /// of them), zero under `Elasticity Solver Linear` (ElasticSolve.F90:
    /// 2301-2308). The force is assembled in residual form, `- dphi :
    /// (C:eps(u) + offset) + dphi : C:eps(u)` (:4593-4624), which is the
    /// offset alone in exact arithmetic but rounds with `u`. `None` is zero.
    pub displacement: Option<&'a [[f64; 3]]>,
}

/// The geometric stiffness term of ElasticSolve's `LocalMatrix`
/// (ElasticSolve.F90:4759): `INT sigma_ij dphi_p/dx_i dphi_q/dx_j`, the same
/// for each displacement component, with `sigma` the constitutive stress of
/// the current displacement (`GeomStress`: `C : sym(grad u)`, without the
/// thermal or load offsets). Added to the stiffness, or with `stability`
/// subtracted from the mass slot, where no density mass is then assembled.
#[derive(Clone, Copy, Debug)]
pub struct Geometric<'a> {
    /// The displacement at the element nodes.
    pub displacement: &'a [[f64; 3]],
    pub stability: bool,
}

/// The Maxwell viscoelastic law of StressSolve's `StressCompose`
/// (Stress.F90:289-327, :527-549, `ViscoElasticLoad` :747) and ElasticSolve's
/// `LocalMatrix` (ElasticSolve.F90:3964-4468): the response is relaxed by
/// `xPhi = 1 / (1 + mu/eta dt)` and the lag stress of the previous step
/// enters as `-xPhi sigma_lag` in the stress offset.
#[derive(Clone, Copy, Debug)]
pub struct Maxwell<'a> {
    /// `Viscosity` at the nodes (a Newtonian one: no `Viscosity Model`).
    pub viscosity: &'a [f64],
    /// `GetTimestepSize()`.
    pub dt: f64,
    /// `ve_stress % PrevValues` of the element's points, `nve` per point in
    /// the `Vector62Tensor` packing.
    pub lag: &'a [f64],
    /// Receives `ve_stress % Values` of the element's points.
    pub new_lag: &'a std::cell::RefCell<Vec<f64>>,
    /// StressSolve's `SOL`: the current displacement at the nodes, whose
    /// elastic stress advances the lag stress (ElasticSolve uses its own).
    pub disp: &'a [[f64; 3]],
    /// With `Incompressible`: the pressure at the nodes, `SOL(ndim,:)` now
    /// and `PSOL(ndim,:)` of the previous timestep.
    pub pressure: Option<(&'a [f64], &'a [f64])>,
}

/// `SymTensorComponents(dim, AxialSymmetry)`.
pub fn sym_tensor_components(cdim: usize, axi: bool) -> usize {
    match (cdim, axi) {
        (2, true) => 4,
        (2, false) => 3,
        (3, _) => 6,
        _ => 1,
    }
}

/// `Tensor26Vector` (Stress.F90:1951), the packing of `voigt_to_tensor`.
pub fn tensor_to_packed(x: &[[f64; 3]; 3], cdim: usize, axi: bool, out: &mut [f64]) {
    let (i1, i2): (&[usize], &[usize]) = match (cdim, axi) {
        (2, true) => (&[0, 1, 2, 0], &[0, 1, 2, 1]),
        (2, false) => (&[0, 1, 0], &[0, 1, 1]),
        _ => (&[0, 1, 2, 0, 1, 0], &[0, 1, 2, 1, 2, 2]),
    };
    for (k, o) in out.iter_mut().enumerate().take(i1.len()) {
        *o = (x[i1[k]][i2[k]] + x[i2[k]][i1[k]]) / 2.0;
    }
}

/// `Vector62Tensor` (Stress.F90:1908): the packing of [`tensor_to_packed`].
pub fn packed_to_tensor(v: &[f64], cdim: usize, axi: bool) -> Tensor3 {
    let (i1, i2): (&[usize], &[usize]) = match (cdim, axi) {
        (2, true) => (&[0, 1, 2, 0], &[0, 1, 2, 1]),
        (2, false) => (&[0, 1, 0], &[0, 1, 1]),
        _ => (&[0, 1, 2, 0, 1, 0], &[0, 1, 2, 1, 2, 2]),
    };
    let mut x = ZERO3;
    for k in 0..i1.len() {
        x[i1[k]][i2[k]] = v[k];
        x[i2[k]][i1[k]] = v[k];
    }
    x
}

/// Shape function values at each Gauss point of the element's rule, `n_ip` rows
/// of `n` values, row-major: what `elmer_expr::Compiled::eval_ips` interpolates
/// its dependencies with.
pub fn shape_at_points(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    etype: ElementType,
    xyz: &[[f64; 3]],
    np: Option<usize>,
) -> Result<Vec<f64>, StressError> {
    let mut be = BasisEval::default();
    let mut out = Vec::new();
    for qp in quad.gauss_points(etype, np) {
        basis.eval(etype, xyz, qp.uvw, &mut be).map_err(StressError::Basis)?;
        out.extend_from_slice(&be.basis[..xyz.len()]);
    }
    Ok(out)
}

fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `Stress.F90:1908` `Vector62Tensor`.
fn voigt_to_tensor(v: &Voigt6, cdim: usize, axi: bool) -> Tensor3 {
    let n = match (cdim, axi) {
        (2, true) => 4,
        (2, false) => 3,
        (3, _) => 6,
        _ => 1,
    };
    // The axisymmetric 2D packing is 11, 22, 33, 12.
    let (i1, i2): ([usize; 6], [usize; 6]) = if cdim == 2 && axi {
        ([0, 1, 2, 0, 0, 0], [0, 1, 2, 1, 0, 0])
    } else {
        (I1, I2)
    };
    let mut x = ZERO3;
    for i in 0..n {
        x[i1[i]][i2[i]] = v[i];
        x[i2[i]][i1[i]] = v[i];
    }
    x
}

fn symmetrize(g: &Tensor3) -> Tensor3 {
    let mut e = ZERO3;
    for i in 0..3 {
        for j in 0..3 {
            e[i][j] = (g[i][j] + g[j][i]) / 2.0;
        }
    }
    e
}

/// Bulk element matrix and force. Overwrites `out`.
pub fn stress_bulk_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &StressBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    let points = quad.gauss_points(inp.etype, inp.np);
    bulk_impl(basis, &points, inp.etype.n_nodes(), inp, out)
}

/// [`stress_bulk_local`] for `nd >= n` basis functions per component (the
/// nodal ones first, then the edge, face and bubble functions of a p
/// element) on the given rule, as `StressCompose(..., n, ntot, ...)`:
/// material values and loads are interpolated with the nodal functions only.
/// `out` is `nd * cdim` square, interleaved by component. Integration-point
/// properties (`inp.ip`) are refused: they are tabulated on the default rule.
pub fn stress_bulk_local_p(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &StressBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    if inp.ip.is_some() {
        return Err(StressError::Unsupported(
            "integration point properties on p elements".into(),
        ));
    }
    if nd < inp.etype.n_nodes() {
        return Err(StressError::Input(format!("{nd} basis functions for {} nodes", inp.etype.n_nodes())));
    }
    bulk_impl(basis, points, nd, inp, out)
}

fn bulk_impl(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &StressBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    let n = inp.etype.n_nodes();
    let cdim = inp.cdim;
    let axi = inp.coord == CoordSystem::AxiSymmetric;
    if cdim != 2 && cdim != 3 {
        return Err(StressError::Unsupported(format!(
            "coordinate system dimension {cdim}"
        )));
    }
    if inp.incompressible {
        return incompressible_impl(basis, points, nd, inp, out);
    }
    if axi && cdim != 2 {
        return Err(StressError::Unsupported(
            "axisymmetric elasticity needs a 2D mesh".into(),
        ));
    }
    if inp.xyz.len() != n || inp.load.len() != n || inp.density.len() != n {
        return Err(StressError::Input(format!(
            "element {} needs {n} nodal values, got xyz {} load {} density {}",
            inp.etype.0,
            inp.xyz.len(),
            inp.load.len(),
            inp.density.len()
        )));
    }
    // Dimension of the state of stress: three for axisymmetry (r, z, hoop).
    let dim = if axi { 3 } else { cdim };
    // The Lame1 of an isotropic law takes "Plane Stress" in 3D and under axial
    // symmetry too (ElasticSolve.F90:3835, 4128); the rest asks for `dim == 2`.
    let plane_stress = inp.plane_stress;
    let ndof = nd * cdim;

    *out = LocalSystem::zeros(ndof);
    let geometric = inp.geometric;
    if let Some(g) = geometric {
        if axi {
            return Err(StressError::Input(
                "The geometric stiffness is implemented in cartesian coordinates only".into(),
            ));
        }
        if g.displacement.len() != n || nd != n {
            return Err(StressError::Input(format!("geometric stiffness needs {n} nodal displacements")));
        }
    }
    // Stability analysis: the mass slot carries minus the geometric
    // stiffness and no density mass.
    let density_mass = inp.want_mass && !geometric.is_some_and(|g| g.stability);
    if inp.want_mass || geometric.is_some_and(|g| g.stability) {
        out.mass = Some(vec![0.0; ndof * ndof]);
        if inp.damping.is_some() {
            out.damp = Some(vec![0.0; ndof * ndof]);
        }
    }

    // Lame parameters are interpolated from nodal values, as Elmer does.
    let (lame1_n, lame2_n): (Vec<f64>, Vec<f64>) = match inp.law {
        ElasticLaw::Isotropic { young, poisson } => {
            if young.len() != n || poisson.len() != n {
                return Err(StressError::Input("nodal moduli length".into()));
            }
            (0..n)
                .map(|k| {
                    let (e, nu) = (young[k], poisson[k]);
                    let l1 = if plane_stress {
                        e * nu / (1.0 - nu * nu)
                    } else {
                        e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
                    };
                    (l1, e / (2.0 * (1.0 + nu)))
                })
                .unzip()
        }
        ElasticLaw::Anisotropic { c, .. } => {
            if c.len() != n {
                return Err(StressError::Input("nodal moduli length".into()));
            }
            (Vec::new(), Vec::new())
        }
    };

    let ip = inp.ip;
    let beta_ip = ip.is_some_and(|p| p.beta.is_some());
    let has_heat = match (inp.temperature, inp.heat_expansion) {
        (Some(t), b) => {
            t.iter().any(|x| *x != 0.0)
                && (beta_ip || b.is_some_and(|b| b.iter().any(|v| v.iter().any(|x| *x != 0.0))))
        }
        _ => false,
    };
    let has_voigt = inp
        .stress_load
        .is_some_and(|s| s.iter().any(|v| v.iter().any(|x| *x != 0.0)))
        || inp
            .strain_load
            .is_some_and(|s| s.iter().any(|v| v.iter().any(|x| *x != 0.0)));
    let maxwell = inp.maxwell;
    let got_offset = has_voigt || has_heat || maxwell.is_some();
    let nve = sym_tensor_components(cdim, axi);
    if let Some(m) = maxwell {
        if m.lag.len() != nve * points.len() {
            return Err(StressError::Input(format!(
                "Inconsistent number of gauss points: {} and \"ve_stress\" {}",
                points.len(),
                m.lag.len() / nve
            )));
        }
        if !matches!(inp.law, ElasticLaw::Isotropic { .. }) || has_heat || m.disp.len() != nd {
            return Err(StressError::Input("a Maxwell material needs an isotropic law without heat expansion".into()));
        }
        m.new_lag.borrow_mut().resize(nve * points.len(), 0.0);
    }

    if let Some(p) = ip {
        let np = points.len();
        let lens = [
            p.young.as_ref().map(Vec::len),
            p.poisson.as_ref().map(Vec::len),
            p.beta.as_ref().map(Vec::len),
            p.load.as_ref().map(Vec::len),
            p.pressure.as_ref().map(Vec::len),
        ];
        if lens.iter().flatten().any(|&l| l != np) {
            return Err(StressError::Input(format!("integration point data must have {np} entries")));
        }
    }
    if inp.displacement.is_some_and(|u| u.len() != nd) {
        return Err(StressError::Input(format!("{nd} nodal displacements expected")));
    }
    let mut be = BasisEval::default();
    // Reused across points and trial functions.
    let mut dstress: Vec<Tensor3> = vec![ZERO3; ndof];
    let mut ddefg: Vec<Tensor3> = vec![ZERO3; ndof];

    for (ipt, qp) in points.iter().enumerate() {
        basis
            .eval(inp.etype, inp.xyz, qp.uvw, &mut be)
            .map_err(StressError::Basis)?;
        if be.basis.len() < nd {
            return Err(StressError::Input(format!("{} basis functions for {nd} dofs", be.basis.len())));
        }
        let bas = &be.basis;
        let gpa_ip = inp.gpa.map(|g| {
            let mut acc = 0.0;
            for k in 0..n {
                acc += g[k] * bas[k];
            }
            acc
        });
        let db = &be.dbasis_dx;
        let mut s = be.det_j * qp.weight;
        let mut r = 0.0;
        if axi {
            r = (0..n).map(|k| bas[k] * inp.xyz[k][0]).sum();
            s *= r;
        }

        let mut force = [0.0; 3];
        for (i, f) in force.iter_mut().enumerate().take(cdim) {
            *f = (0..n).map(|k| inp.load[k][i] * bas[k]).sum();
        }
        if let Some(l) = ip.and_then(|p| p.load.as_ref()) {
            force[..cdim].copy_from_slice(&l[ipt][..cdim]);
        }
        let density: f64 = (0..n).map(|k| inp.density[k] * bas[k]).sum();
        let damping: f64 = inp
            .damping
            .map_or(0.0, |d| (0..n).map(|k| d[k] * bas[k]).sum());
        let mut pressure: f64 = inp
            .pressure_load
            .map_or(0.0, |p| (0..n).map(|k| p[k] * bas[k]).sum());
        if let Some(p) = ip.and_then(|p| p.pressure.as_ref()) {
            pressure = p[ipt];
        }

        // Constitutive law at the point.
        let mut heat_exp = ZERO3;
        let mut temperature = 0.0;
        if has_heat {
            let t = inp.temperature.unwrap();
            temperature = (0..n).map(|k| t[k] * bas[k]).sum();
            if let Some(b) = ip.and_then(|p| p.beta.as_ref()) {
                for (i, row) in heat_exp.iter_mut().enumerate() {
                    row[i] = b[ipt];
                }
            } else if let Some(b) = inp.heat_expansion {
                for i in 0..3 {
                    heat_exp[i][i] = (0..n).map(|k| b[k][i] * bas[k]).sum();
                }
            }
        }
        let law = match inp.law {
            ElasticLaw::Isotropic { young, poisson } => {
                let mut lame1 = (0..n).map(|k| lame1_n[k] * bas[k]).sum();
                let mut lame2 = (0..n).map(|k| lame2_n[k] * bas[k]).sum();
                if let Some(p) = ip.filter(|p| p.young.is_some() || p.poisson.is_some()) {
                    let e = p.young.as_ref().map_or_else(|| (0..n).map(|k| young[k] * bas[k]).sum(), |v| v[ipt]);
                    let nu: f64 =
                        p.poisson.as_ref().map_or_else(|| (0..n).map(|k| poisson[k] * bas[k]).sum(), |v| v[ipt]);
                    lame1 = if plane_stress {
                        e * nu / (1.0 - nu * nu)
                    } else {
                        e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
                    };
                    lame2 = e / (2.0 * (1.0 + nu));
                }
                PointLaw::Iso { lame1, lame2 }
            }
            ElasticLaw::Anisotropic { c, rotation } => {
                let mut g = [[0.0; 6]; 6];
                for (i, row) in g.iter_mut().enumerate() {
                    for (j, v) in row.iter_mut().enumerate() {
                        *v = (0..n).map(|k| bas[k] * c[k][i][j]).sum();
                    }
                }
                if let Some(t) = rotation {
                    g = rotate_c(&g, t, dim);
                }
                if has_heat && dim == 2 && !plane_stress {
                    let det = g[0][0] * g[1][1] - g[0][1] * g[1][0];
                    let b33 = heat_exp[2][2];
                    heat_exp[0][0] += b33 * (g[1][1] * g[0][2] - g[0][1] * g[1][2]) / det;
                    heat_exp[1][1] += b33 * (g[0][0] * g[1][2] - g[0][1] * g[0][2]) / det;
                }
                if dim == 2 {
                    g = condense_plane(g, plane_stress).0;
                }
                PointLaw::Aniso { g: Box::new(g) }
            }
        };

        // Stress.F90:527-549, `ViscoElasticLoad`: `xPhi` with the shear modulus
        // and (Newtonian) viscosity at the point; the lag stress advanced with
        // the elastic stress of the current displacement (`LocalStress`).
        let mut x_phi = 1.0;
        let mut lag = ZERO3;
        if let (Some(m), PointLaw::Iso { lame2, .. }) = (maxwell, &law) {
            let visc: f64 = (0..n).map(|k| m.viscosity[k] * bas[k]).sum();
            x_phi = 1.0 / (1.0 + *lame2 / visc * m.dt);
            lag = packed_to_tensor(&m.lag[nve * ipt..nve * (ipt + 1)], cdim, axi);
            // `LocalStress(..., n, ntot)`: the strain of all the element's dofs.
            let mut grad = ZERO3;
            for a in 0..cdim {
                for b in 0..cdim {
                    grad[a][b] = (0..nd).map(|k| m.disp[k][a] * db[k][b]).sum();
                }
            }
            if axi {
                grad[2][2] = (0..nd).map(|k| m.disp[k][0] * bas[k]).sum::<f64>() / r;
            }
            let elastic = law.stress(dim, false, &symmetrize(&grad));
            let mut new = ZERO3;
            for i in 0..3 {
                for j in 0..3 {
                    new[i][j] = (1.0 - x_phi) * elastic[i][j] + x_phi * lag[i][j];
                }
            }
            tensor_to_packed(&new, cdim, axi, &mut m.new_lag.borrow_mut()[nve * ipt..nve * (ipt + 1)]);
        }
        // Stress offset: sigma = C(eps - eps0) + sigma0 at zero displacement.
        let mut stress_offset = ZERO3;
        if got_offset {
            let interp = |v: Option<&[Voigt6]>| -> Voigt6 {
                let mut o = [0.0; 6];
                if let Some(v) = v {
                    for (i, oi) in o.iter_mut().enumerate() {
                        *oi = (0..n).map(|k| v[k][i] * bas[k]).sum();
                    }
                }
                o
            };
            let sl = interp(inp.stress_load);
            let el = interp(inp.strain_load);
            stress_offset = voigt_to_tensor(&sl, cdim, axi);
            let mut eigen = voigt_to_tensor(&el, cdim, axi);
            for (i, row) in eigen.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    if i != j {
                        *v /= 2.0;
                    }
                }
            }
            if has_heat {
                for i in 0..dim {
                    eigen[i][i] += heat_exp[i][i] * temperature;
                }
            }
            let resp = law.stress(dim, false, &eigen);
            for i in 0..3 {
                for j in 0..3 {
                    // ElasticSolve.F90:4268,4310: `StressOffset - Stress`, then
                    // `- xPhi * LagStress`.
                    stress_offset[i][j] = stress_offset[i][j] - resp[i][j] - x_phi * lag[i][j];
                }
            }
        }

        // ElasticSolve.F90:4317-4421 without Large Deflection (DefG = I):
        // `Stress2` of the current iterate's strain, `xPhi`-relaxed, plus the
        // offset; `dStress1U` the same stress without the offset.
        let mut stress_u = ZERO3;
        if let Some(u) = inp.displacement {
            let mut grad = ZERO3;
            let sum = |f: &dyn Fn(usize) -> f64| {
                let mut acc = 0.0;
                for k in 0..nd {
                    acc += f(k);
                }
                acc
            };
            if axi {
                grad[0][0] = sum(&|k| u[k][0] * db[k][0]);
                grad[0][1] = sum(&|k| u[k][0] * db[k][1]);
                grad[2][2] = 1.0 / r * sum(&|k| u[k][0] * bas[k]);
                grad[1][0] = sum(&|k| u[k][1] * db[k][0]);
                grad[1][1] = sum(&|k| u[k][1] * db[k][1]);
            } else {
                for a in 0..dim {
                    for b in 0..dim {
                        grad[a][b] = sum(&|k| u[k][a] * db[k][b]);
                    }
                }
            }
            let mut strain = ZERO3;
            for i in 0..3 {
                for j in 0..3 {
                    strain[i][j] = (grad[j][i] + grad[i][j]) / 2.0;
                }
            }
            stress_u = law.stress(dim, false, &strain);
            if maxwell.is_some() {
                for row in stress_u.iter_mut() {
                    for v in row.iter_mut() {
                        *v *= x_phi;
                    }
                }
            }
        }
        let mut stress2 = stress_u;
        if got_offset {
            for i in 0..3 {
                for j in 0..3 {
                    stress2[i][j] = stress_u[i][j] + stress_offset[i][j];
                }
            }
        }

        // Trial strain fields, one per (node, component).
        for p in 0..nd {
            for i in 0..cdim {
                let k = cdim * p + i;
                let mut d = ZERO3;
                if axi {
                    match i {
                        0 => {
                            d[0][0] = db[p][0];
                            d[0][1] = db[p][1];
                            d[2][2] = bas[p] / r;
                        }
                        _ => {
                            d[1][0] = db[p][0];
                            d[1][1] = db[p][1];
                        }
                    }
                } else {
                    d[i] = db[p];
                }
                ddefg[k] = d;
                dstress[k] = law.stress(dim, true, &symmetrize(&d));
                // `A = MATMUL(G, B) * xPhi`.
                if maxwell.is_some() {
                    for row in dstress[k].iter_mut() {
                        for v in row.iter_mut() {
                            *v *= x_phi;
                        }
                    }
                }
            }
        }

        for p in 0..nd {
            for i in 0..cdim {
                let k = cdim * p + i;
                // `- DDOTPROD(dDefG, Stress1) + DDOTPROD(dDefG, dStress1U)`, or
                // the DOT_PRODUCTs with `dBasisdx(p,:)` in cartesian coordinates.
                let (stress_term, du_term) = if axi {
                    let ddot = |t: &Tensor3| {
                        let mut c = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                c += ddefg[k][a][b] * t[a][b];
                            }
                        }
                        c
                    };
                    (ddot(&stress2), ddot(&stress_u))
                } else {
                    (dot3(&db[p], &stress2[i]), dot3(&db[p], &stress_u[i]))
                };
                out.force[k] +=
                    (bas[p] * force[i] + pressure * db[p][i] - stress_term + du_term) * s;
                let ds = &dstress[k];
                if !axi && gpa_ip.is_none() {
                    // The cartesian case without GPA: the same `dot3(dB(q), dS(j))
                    // * s` added to each entry, the row taken `cdim` columns
                    // (one node q) at a time.
                    let row = &mut out.stiff[k * ndof..k * ndof + nd * cdim];
                    for (dbq, cols) in db[..nd].iter().zip(row.chunks_exact_mut(cdim)) {
                        for (a, dsj) in cols.iter_mut().zip(ds) {
                            *a += dot3(dbq, dsj) * s;
                        }
                    }
                    continue;
                }
                for q in 0..nd {
                    for j in 0..cdim {
                        let col = cdim * q + j;
                        let v = if axi {
                            match j {
                                0 => db[q][0] * ds[0][0] + db[q][1] * ds[0][1] + bas[q] / r * ds[2][2],
                                _ => db[q][0] * ds[1][0] + db[q][1] * ds[1][1],
                            }
                        } else {
                            dot3(&db[q], &ds[j])
                        };
                        // Stress.F90:634: A(i,dim) += GPA_ip dBasisdx(q,i) Basis(p).
                        let v = match gpa_ip {
                            Some(g) if j == cdim - 1 => v + g * db[q][i] * bas[p],
                            _ => v,
                        };
                        out.stiff[k * ndof + col] += v * s;
                    }
                }
            }
        }

        if density_mass {
            for p in 0..nd {
                for q in 0..nd {
                    for i in 0..cdim {
                        let idx = (cdim * p + i) * ndof + cdim * q + i;
                        let mm = out.mass.as_mut().unwrap();
                        mm[idx] += bas[p] * bas[q] * density * s;
                        if let Some(dm) = out.damp.as_mut() {
                            dm[idx] += bas[p] * bas[q] * damping * s;
                        }
                    }
                }
            }
        }

        if let Some(g) = geometric {
            // Grad(1:dim,1:dim) = MATMUL(LocalDisplacement, dBasisdx);
            // Strain = (Grad' + Grad)/2; GeomStress = the law's stress of it.
            let u = g.displacement;
            let mut grad = ZERO3;
            for i in 0..cdim {
                for j in 0..cdim {
                    let mut acc = 0.0;
                    for k in 0..n {
                        acc += u[k][i] * db[k][j];
                    }
                    grad[i][j] = acc;
                }
            }
            let mut strain = ZERO3;
            for i in 0..3 {
                for j in 0..3 {
                    strain[i][j] = (grad[j][i] + grad[i][j]) / 2.0;
                }
            }
            let gs = law.stress(dim, false, &strain);
            for p in 0..nd {
                for q in 0..nd {
                    let mut inner = 0.0;
                    for i in 0..cdim {
                        for j in 0..cdim {
                            inner += db[p][i] * db[q][j] * gs[i][j];
                        }
                    }
                    for k in 0..cdim {
                        let idx = (cdim * p + k) * ndof + cdim * q + k;
                        if g.stability {
                            let mm = out.mass.as_mut().unwrap();
                            mm[idx] -= s * inner;
                        } else {
                            out.stiff[idx] += s * inner;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// `StressCompose` with `Incompressible` (Stress.F90:572-740): for each
/// pair of basis functions `A(i,i) += Y/3 dq.dp`, `A(i,j) += Y/3 dq_i dp_j`
/// and the pressure couplings `A(i,ndim) -= N_q dp_i`, `A(ndim,i) -=
/// dq_i N_p`; the loads as without it. The pressure lives on the nodal
/// functions: higher pressure dofs are eliminated with a unit diagonal,
/// and `STIFF = (STIFF + STIFF^T)/2`. Isotropic, Cartesian, without thermal
/// or prestress loads, mass or `GPA`.
fn incompressible_impl(
    basis: &dyn ElementBasis,
    points: &[QuadPoint],
    nd: usize,
    inp: &StressBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), StressError> {
    let n = inp.etype.n_nodes();
    let cdim = inp.cdim;
    let ElasticLaw::Isotropic { young, .. } = inp.law else {
        return Err(StressError::Unsupported("\"Incompressible\" with an anisotropic material".into()));
    };
    let unsupported = inp.coord == CoordSystem::AxiSymmetric
        || inp.gpa.is_some()
        || inp.geometric.is_some()
        || inp.ip.is_some()
        || inp.stress_load.is_some()
        || inp.strain_load.is_some()
        || inp.temperature.is_some_and(|t| t.iter().any(|x| *x != 0.0));
    if unsupported {
        return Err(StressError::Unsupported(
            "\"Incompressible\" with axial symmetry, GPA, geometric stiffness, integration point data, prestress or thermal loads".into(),
        ));
    }
    if inp.xyz.len() != n || inp.load.len() != n || young.len() != n || (inp.want_mass && inp.density.len() != n) {
        return Err(StressError::Input(format!("element {} needs {n} nodal values", inp.etype.0)));
    }
    let ndim = cdim + 1;
    let ndof = nd * ndim;
    *out = LocalSystem::zeros(ndof);
    // `NeedMass`: the density and damping on the displacement components
    // (Stress.F90:579-586), none on the pressure.
    if inp.want_mass {
        out.mass = Some(vec![0.0; ndof * ndof]);
        if inp.damping.is_some() {
            out.damp = Some(vec![0.0; ndof * ndof]);
        }
    }
    let maxwell = inp.maxwell;
    let nve = sym_tensor_components(cdim, false);
    if let Some(m) = maxwell {
        if m.lag.len() != nve * points.len() {
            return Err(StressError::Input(format!(
                "Inconsistent number of gauss points: {} and \"ve_stress\" {}",
                points.len(),
                m.lag.len() / nve
            )));
        }
        let pressure_ok = m.pressure.is_some_and(|(p, p0)| p.len() >= n && p0.len() >= n);
        if m.disp.len() != nd || m.viscosity.len() < n || !pressure_ok {
            return Err(StressError::Input("a Maxwell material needs the nodal displacement, pressure and viscosity".into()));
        }
        m.new_lag.borrow_mut().resize(nve * points.len(), 0.0);
    }
    let mut be = BasisEval::default();
    for (ipt, qp) in points.iter().enumerate() {
        basis.eval(inp.etype, inp.xyz, qp.uvw, &mut be).map_err(StressError::Basis)?;
        let bas = &be.basis;
        let db = &be.dbasis_dx;
        let s = be.det_j * qp.weight;
        let y: f64 = (0..n).map(|k| bas[k] * young[k]).sum();
        let mut force = [0.0; 3];
        for (i, f) in force.iter_mut().enumerate().take(cdim) {
            *f = (0..n).map(|k| inp.load[k][i] * bas[k]).sum();
        }
        let pressure: f64 = inp.pressure_load.map_or(0.0, |p| (0..n).map(|k| p[k] * bas[k]).sum());
        if let Some(mm) = out.mass.as_mut() {
            let density: f64 = (0..n).map(|k| inp.density[k] * bas[k]).sum();
            let damping: f64 = inp.damping.map_or(0.0, |d| (0..n).map(|k| d[k] * bas[k]).sum());
            for p in 0..nd {
                for q in 0..nd {
                    for i in 0..cdim {
                        let idx = (ndim * p + i) * ndof + ndim * q + i;
                        mm[idx] += s * density * bas[p] * bas[q];
                        if let Some(dm) = out.damp.as_mut() {
                            dm[idx] += s * damping * bas[p] * bas[q];
                        }
                    }
                }
            }
        }
        // Stress.F90:527-549 and `ViscoElasticLoad` (:747) with
        // `Incompressible`: the shear modulus `Young/3`, the lag stress less
        // the previous pressure relaxed by xPhi as the load, and the new lag
        // stress `(1-xPhi) C:u + xPhi (d_prev - p0 I) + p I`.
        let mut x_phi = 1.0;
        let mut ve_load = [0.0; 6];
        if let Some(m) = maxwell {
            let visc: f64 = (0..n).map(|k| m.viscosity[k] * bas[k]).sum();
            let (pn, p0n) = m.pressure.expect("checked above");
            let pres: f64 = (0..n).map(|k| bas[k] * pn[k]).sum();
            let pres0: f64 = (0..n).map(|k| bas[k] * p0n[k]).sum();
            x_phi = 1.0 / (1.0 + y / 3.0 / visc * m.dt);
            let prev = packed_to_tensor(&m.lag[nve * ipt..nve * (ipt + 1)], cdim, false);
            let mut relaxed = ZERO3;
            for i in 0..3 {
                for j in 0..3 {
                    let id = if i == j && i < cdim { 1.0 } else { 0.0 };
                    relaxed[i][j] = x_phi * (prev[i][j] - pres0 * id);
                }
            }
            tensor_to_packed(&relaxed, cdim, false, &mut ve_load[..nve]);
            let mut grad = ZERO3;
            for a in 0..cdim {
                for b in 0..cdim {
                    grad[a][b] = (0..nd).map(|k| m.disp[k][a] * db[k][b]).sum();
                }
            }
            // `LocalStress(..., ApplyPressure = .FALSE.)` under `Incompressible`
            // (Stress.F90): `Stress = 2 Young Strain / 3`, the strain of all
            // the element's dofs, no pressure.
            let eps = symmetrize(&grad);
            let elastic = eps.map(|row| row.map(|v| 2.0 * y * v / 3.0));
            let mut new = ZERO3;
            for i in 0..3 {
                for j in 0..3 {
                    let id = if i == j && i < cdim { 1.0 } else { 0.0 };
                    new[i][j] = (1.0 - x_phi) * elastic[i][j] + x_phi * (prev[i][j] - pres0 * id) + pres * id;
                }
            }
            tensor_to_packed(&new, cdim, false, &mut m.new_lag.borrow_mut()[nve * ipt..nve * (ipt + 1)]);
        }
        for p in 0..nd {
            // `BuildGMatrix`: the trial function's strain operator, which
            // carries the lag load (`LoadAtIp(i) += VeLoad(j) G(i,j)`).
            let mut lat = [0.0; 3];
            if maxwell.is_some() {
                let mut g = [[0.0; 6]; 3];
                if cdim == 2 {
                    g[0][0] = db[p][0];
                    g[0][2] = db[p][1];
                    g[1][1] = db[p][1];
                    g[1][2] = db[p][0];
                } else {
                    g[0][0] = db[p][0];
                    g[1][1] = db[p][1];
                    g[2][2] = db[p][2];
                    g[0][3] = db[p][1];
                    g[1][3] = db[p][0];
                    g[1][4] = db[p][2];
                    g[2][4] = db[p][1];
                    g[0][5] = db[p][2];
                    g[2][5] = db[p][0];
                }
                for i in 0..cdim {
                    for j in 0..6 {
                        lat[i] += ve_load[j] * g[i][j];
                    }
                }
            }
            for q in 0..nd {
                let mut a = [[0.0; 4]; 4];
                for i in 0..cdim {
                    for j in 0..cdim {
                        a[i][i] += y / 3.0 * db[q][j] * db[p][j];
                        a[i][j] += y / 3.0 * db[q][i] * db[p][j];
                    }
                    for v in a[i].iter_mut() {
                        *v *= x_phi;
                    }
                    a[i][cdim] -= bas[q] * db[p][i];
                    a[cdim][i] -= db[q][i] * bas[p];
                }
                for (i, row) in a.iter().enumerate().take(ndim) {
                    for (j, v) in row.iter().enumerate().take(ndim) {
                        out.stiff[(ndim * p + i) * ndof + ndim * q + j] += s * v;
                    }
                }
            }
            for i in 0..cdim {
                let l = lat[i] + force[i] * bas[p] + pressure * db[p][i];
                out.force[ndim * p + i] += s * l;
            }
        }
    }
    for p in n..nd {
        let j = ndim * p + cdim;
        out.force[j] = 0.0;
        for k in 0..ndof {
            out.stiff[j * ndof + k] = 0.0;
            out.stiff[k * ndof + j] = 0.0;
        }
        out.stiff[j * ndof + j] = 1.0;
    }
    for i in 0..ndof {
        for j in i + 1..ndof {
            let v = (out.stiff[i * ndof + j] + out.stiff[j * ndof + i]) / 2.0;
            out.stiff[i * ndof + j] = v;
            out.stiff[j * ndof + i] = v;
        }
    }
    Ok(())
}
