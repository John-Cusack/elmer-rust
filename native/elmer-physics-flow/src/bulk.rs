//! `NavierStokesCompose` (NavierStokes.F90:59): the local matrices of the
//! incompressible Navier-Stokes equations in cartesian coordinates with
//! equal-order (P1/P1, Q1/Q1) velocity and pressure and the residual-based
//! stabilization of Franca et al. (`Stabilization Method = Stabilized`).
//!
//! Dofs are node-major: local row `p * (dim + 1) + i` is velocity component
//! `i` (or the pressure, `i = dim`) at element node `p`, as in Elmer.
//!
//! Ported: Stokes and Navier-Stokes with Picard or Newton linearization of
//! the convection term, the `Div`, `Gradp` and `Laplace Discretization`
//! variants, mesh velocity, and the mass matrix for a transient solve.
//! A rotating frame (`Angular Velocity`) adds its centrifugal force and
//! Coriolis term; artificial compressibility is in. P2/P1 (`Stabilization
//! Method = p2/p1`): the pressure on the linear element's basis, the other
//! pressure dofs held at zero. Bubbles, VMS, other compressible models, porous drag,
//! Lorentz and potential forces, anisotropic and non-newtonian viscosity are
//! not ported; the solver refuses cases that ask for them. Of the latter the
//! power law, the k-epsilon viscosity (`ke`, `k-epsilon`), the
//! Spalart-Allmaras one (`spalart-allmaras`) and the SST k-omega one (`sst
//! k-omega`) are.

use elmer_core::{BasisEval, ElementBasis, ElementType, LocalSystem, Quadrature};

use crate::error::FlowError;

/// `Element % hK` (already multiplied by `H scale`) and
/// `Element % StabilizationMK` of the element, as `elmer_fe::stab_param`
/// computes them; `mk = 0` when the mesh is not stabilized
/// (`Mesh % Stabilize`), which turns the stabilization off.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct StabParams {
    pub hk: f64,
    pub mk: f64,
}

/// The discretization switches of the solver section.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct Discretization {
    /// `Div Discretization`: the viscous term in divergence form.
    pub div: bool,
    /// `Gradp Discretization`: the pressure gradient is not integrated by parts.
    pub gradp: bool,
    /// `Laplace Discretization`: the viscous term as a vector Laplacian.
    pub laplace: bool,
}

/// What `NavierStokesCompose` reads for one element, at its nodes.
pub struct FlowBulkInput<'a> {
    pub etype: ElementType,
    pub xyz: &'a [[f64; 3]],
    /// Coordinate system dimension.
    pub dim: usize,
    pub density: &'a [f64],
    pub viscosity: &'a [f64],
    /// Velocity of the previous nonlinear iterate.
    pub velocity: &'a [[f64; 3]],
    /// `Mesh Velocity`, subtracted from the convecting velocity.
    pub mesh_velocity: Option<&'a [[f64; 3]]>,
    /// Body force per unit mass: components `0..dim` load the momentum
    /// equations, component `dim` the continuity equation (Elmer's
    /// `LoadVector`, multiplied by density inside the kernel).
    pub load: &'a [[f64; 4]],
    pub convect: bool,
    pub newton: bool,
    pub stab: StabParams,
    pub discretization: Discretization,
    /// Also return the mass matrix (transient solves).
    pub want_mass: bool,
    /// Gauss point count, `None` for the element default.
    pub np: Option<usize>,
    /// `Angular Velocity` of a rotating frame: the centrifugal force
    /// `-omega x (omega x x)` in the load and the Coriolis term `2 rho omega
    /// x u` in the matrix.
    pub omega: Option<[f64; 3]>,
    /// `Viscosity Model = power law` (EffectiveViscosity,
    /// MaterialModels.F90), `None` for a Newtonian viscosity.
    pub power_law: Option<PowerLaw<'a>>,
    /// `Viscosity Model = ke` (or `k-epsilon`): the turbulent viscosity of
    /// `TurbulentViscosityVec` (MaterialModels.F90), `None` otherwise.
    pub ke: Option<KeViscosity<'a>>,
    /// `Viscosity Model = spalart-allmaras`: the nodal `Turbulent Viscosity`
    /// of [`spalart_allmaras_viscosity`], `None` otherwise.
    pub spalart_allmaras: Option<&'a [f64]>,
    /// `Viscosity Model = sst k-omega`: the nodal fields of
    /// [`sst_viscosity`], `None` otherwise.
    pub sst: Option<SstViscosity<'a>>,
    /// Legacy bubbles (`Stabilization Method = bubbles`): `2n` basis
    /// functions, the nodal ones times the element bubble (ElementInfo's
    /// `EvalBubbleBasis`), on the `GaussPoints2` rule, without
    /// stabilization. `out` is `2n * (dim + 1)`; FlowSolve condenses the
    /// bubbles (`NSCondensate`).
    pub bubbles: bool,
    /// p element bubbles (`PBubbles`, NavierStokes.F90:287-290): `basis`
    /// is the p element's, of `n + p_bubbles` functions, the bubbles after
    /// the vertex ones; `NBasis = n + Element % BDOFs`, on the rule `quad`
    /// gives, without stabilization. `out` is `(n + p_bubbles) * (dim +
    /// 1)`; FlowSolve condenses the bubbles. 0 otherwise.
    pub p_bubbles: usize,
    /// `Porous Media`: `Porous Resistivity` at the nodes, the drag `mu *
    /// Drag(i) * u_i` in momentum equation `i`.
    pub porous: Option<&'a [[f64; 3]]>,
    /// `Potential Force` (electrokinetic flow): the nodal `Potential Field`
    /// and `Potential Coefficient`; the force `-coefficient * grad(field)`.
    pub potential: Option<(&'a [f64], &'a [f64])>,
    /// `Compressibility Model = Thermal` (`Compressible`, `Cmodel ==
    /// Thermal`): `density` is the thermal density at the nodes; the
    /// viscous term gets `-2/3 mu div`, continuity is weighted by `rho` and
    /// gains `grad(rho) . u`.
    pub thermal: bool,
    /// `Lorentz Force` of the body force (`MagneticForce`): the nodal data
    /// of `LorentzForce`, whose force per unit mass `LrF / rho` is added to
    /// the momentum load (NavierStokes.F90:476-479).
    pub lorentz: Option<crate::lorentz::LorentzNodal<'a>>,
    /// `Compressibility Model = pressure dependent` (`Cmodel ==
    /// UserDefined2`): the nodal pressure and `drho/dp`. Compressible as
    /// `thermal` is (`-2/3 mu div`, continuity weighted by `rho`); the
    /// continuity gains `drho/dp u . grad p`, half on the pressure and half
    /// on the velocity (NavierStokes.F90:892-901), and the pressure mass is
    /// `drho/dp` (:942-958).
    pub pressure_dependent: Option<PressureDependent<'a>>,
    /// `Stabilization Method = p2/p1` on a higher-order element: the
    /// pressure test and trial functions are those of the linear element of
    /// the same family (`pBasis` of NavierStokes.F90:392), without
    /// stabilization; the rows and columns of the pressure at the other
    /// nodes are zeroed with a unit diagonal (NavierStokes.F90:1290).
    pub p2p1: bool,
    /// `Compressibility Model = Artificial Compressible`, `None` otherwise.
    pub pseudo: Option<PseudoCompressible<'a>>,
}

/// `PseudoCompressible` of `NavierStokesCompose` (NavierStokes.F90:440-443,
/// 960-969, 1223-1225): continuity gains `rho c (p - p0)`, with `p0` the
/// nodal pressure the solve started from and `c` the nodal `Artificial
/// Compressibility` times its scaling.
#[derive(Clone, Copy)]
pub struct PseudoCompressible<'a> {
    pub pressure: &'a [f64],
    pub compressibility: &'a [f64],
}

/// The nodal values `Compressibility Model = pressure dependent` reads.
#[derive(Clone, Copy)]
pub struct PressureDependent<'a> {
    /// `NodalPressure`: the flow solution's pressure.
    pub pressure: &'a [f64],
    /// `drhodp_n`: `drho/dp` of the material, zero when not given.
    pub drhodp: &'a [f64],
}

/// `LinearCode(3:8)` of NavierStokesCompose: the linear element of a family.
fn linear_code(family: u16) -> Result<u16, FlowError> {
    Ok(match family {
        3 => 303,
        4 => 404,
        5 => 504,
        6 => 605,
        7 => 706,
        8 => 808,
        f => return Err(FlowError::Unsupported(format!("P2/P1 on element family {f}"))),
    })
}

/// The nodal parameters of the power-law viscosity `mu = Viscosity *
/// s^((c2-1)/2) / c4^(c2-1)`, `s` half the second invariant of the strain
/// rate, clamped below at `c3^2`.
#[derive(Clone, Copy)]
pub struct PowerLaw<'a> {
    /// `Viscosity Exponent` (c2).
    pub exponent: &'a [f64],
    /// `Critical Shear Rate` (c3).
    pub critical: Option<&'a [f64]>,
    /// `Nominal Shear Rate` (c4).
    pub nominal: Option<&'a [f64]>,
}

/// The nodal fields and constants of the k-epsilon viscosity `mu + Cmu rho
/// K^2 / eps` (`KE Model = v2-f`: `mu + Cmu rho V2 max(K/eps, CT
/// sqrt(mu/rho/eps))`), `eps` at least 1e-10, of `TurbulentViscosityVec`.
#[derive(Clone, Copy)]
pub struct KeViscosity<'a> {
    /// `Kinetic Energy` and `Kinetic Dissipation` at the element nodes.
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    /// `V2` at the nodes and `V2-F CT` for `KE Model = v2-f`.
    pub v2f: Option<(&'a [f64], f64)>,
    /// `KE Cmu`.
    pub cmu: f64,
}

/// The nodal `Kinetic Energy`, `Kinetic Dissipation` (omega) and `Wall
/// Distance` of the SST k-omega viscosity of `TurbulentViscosityVec`.
#[derive(Clone, Copy)]
pub struct SstViscosity<'a> {
    pub kinetic_energy: &'a [f64],
    pub dissipation: &'a [f64],
    pub wall_distance: &'a [f64],
}

fn check_len(what: &'static str, expected: usize, got: usize) -> Result<(), FlowError> {
    if got == expected {
        Ok(())
    } else {
        Err(FlowError::NodalLength { what, expected, got })
    }
}

/// The local stiffness matrix, force vector and (if asked) mass matrix of
/// one bulk element. `out` is resized to `n * (dim + 1)`.
pub fn flow_bulk_local(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    inp: &FlowBulkInput<'_>,
    out: &mut LocalSystem,
) -> Result<(), FlowError> {
    let n = inp.xyz.len();
    let dim = inp.dim;
    let c = dim + 1;
    check_len("element nodes", inp.etype.n_nodes(), n)?;
    check_len("density", n, inp.density.len())?;
    check_len("viscosity", n, inp.viscosity.len())?;
    check_len("velocity", n, inp.velocity.len())?;
    check_len("load", n, inp.load.len())?;
    if let Some(m) = inp.mesh_velocity {
        check_len("mesh velocity", n, m.len())?;
    }
    if let Some(pc) = &inp.pseudo {
        check_len("artificial pressure", n, pc.pressure.len())?;
        check_len("artificial compressibility", n, pc.compressibility.len())?;
    }
    if !(2..=3).contains(&dim) {
        return Err(FlowError::Unsupported(format!("coordinate dimension {dim}")));
    }

    if let Some(ke) = &inp.ke {
        check_len("kinetic energy", n, ke.kinetic_energy.len())?;
        check_len("kinetic dissipation", n, ke.dissipation.len())?;
        if let Some((v2, _)) = ke.v2f {
            check_len("v2", n, v2.len())?;
        }
        if inp.power_law.is_some() {
            return Err(FlowError::Unsupported("both a power-law and a k-epsilon viscosity".into()));
        }
    }
    if let Some(tv) = inp.spalart_allmaras {
        check_len("turbulent viscosity", n, tv.len())?;
        if inp.power_law.is_some() || inp.ke.is_some() {
            return Err(FlowError::Unsupported("a Spalart-Allmaras viscosity with another viscosity model".into()));
        }
    }
    if let Some(sst) = &inp.sst {
        check_len("kinetic energy", n, sst.kinetic_energy.len())?;
        check_len("kinetic dissipation", n, sst.dissipation.len())?;
        check_len("wall distance", n, sst.wall_distance.len())?;
        if inp.power_law.is_some() || inp.ke.is_some() || inp.spalart_allmaras.is_some() {
            return Err(FlowError::Unsupported("an SST k-omega viscosity with another viscosity model".into()));
        }
    }
    // Cmodel /= Incompressible.
    let compressible = inp.thermal || inp.pressure_dependent.is_some();
    if let Some(pd) = inp.pressure_dependent {
        check_len("pressure", n, pd.pressure.len())?;
        check_len("drho/dp", n, pd.drhodp.len())?;
        if inp.thermal {
            return Err(FlowError::Unsupported("two compressibility models at once".into()));
        }
    }
    if inp.p2p1 && (inp.bubbles || compressible) {
        return Err(FlowError::Unsupported("P2/P1 with bubbles or a compressibility model".into()));
    }
    if inp.bubbles && inp.power_law.is_some() {
        return Err(FlowError::Unsupported("a power-law viscosity with legacy bubbles".into()));
    }
    if inp.p_bubbles > 0 && (inp.bubbles || inp.power_law.is_some()) {
        return Err(FlowError::Unsupported("p element bubbles with legacy bubbles or a power-law viscosity".into()));
    }
    // Bubbles of either kind: `Stabilize = .FALSE.`.
    let condensed = inp.bubbles || inp.p_bubbles > 0 || inp.p2p1;
    if let Some(d) = inp.porous {
        check_len("porous resistivity", n, d.len())?;
    }
    if let Some((f, k)) = inp.potential {
        check_len("potential field", n, f.len())?;
        check_len("potential coefficient", n, k.len())?;
    }
    // NBasis.
    let nbs = if inp.bubbles { 2 * n } else { n + inp.p_bubbles };
    let nd = nbs * c;
    out.n = nd;
    out.stiff.clear();
    out.stiff.resize(nd * nd, 0.0);
    out.force.clear();
    out.force.resize(nd, 0.0);
    out.damp = None;
    let mut mass = if inp.want_mass { Some(vec![0.0; nd * nd]) } else { None };

    let at = |p: usize, i: usize| p * c + i;
    let ij = |r: usize, s: usize| r * nd + s;

    // dnodal[k][a]: gradient of basis function a at element node k.
    let mut be = BasisEval::default();
    let def = elmer_fe::element_type(inp.etype.0).map_err(|e| FlowError::Unsupported(e.to_string()))?;
    let mut dnodal = vec![vec![[0.0; 3]; n]; n];
    for k in 0..n {
        let uvw = [def.node_u[k], def.node_v[k], def.node_w[k]];
        basis
            .eval(inp.etype, inp.xyz, uvw, &mut be)
            .map_err(FlowError::Basis)?;
        dnodal[k].copy_from_slice(&be.dbasis_dx[..n]);
    }

    // LinearType and LinearBasis of a P2/P1 element.
    let (ltype, nlin) = if inp.p2p1 {
        let lt = ElementType(linear_code(inp.etype.family())?);
        (Some(lt), lt.n_nodes())
    } else {
        (None, n)
    };
    let mut lbe = BasisEval::default();

    let np = if inp.bubbles { Some(def.gauss_points2) } else { inp.np };
    let points = quad.gauss_points(inp.etype, np);
    if points.is_empty() {
        return Err(FlowError::NoQuadrature(inp.etype.0));
    }
    let (hk, mk) = (inp.stab.hk, inp.stab.mk);
    let mut su = vec![[[0.0; 4]; 4]; n];
    let mut sw = vec![[[0.0; 4]; 4]; n];
    // second[p][i][j] = sum_k (d phi_p / d x_i at node k) * d phi_k / d x_j.
    let mut second = vec![[[0.0; 3]; 3]; n];
    // The viscosity Jacobian (`JacM`) of a Newton iteration on a power-law
    // viscosity, and whether the last integration point asked for it
    // (`ViscNewtonLin` is the last point's value when it is applied).
    let mut jac = vec![0.0; if inp.power_law.is_some() && inp.newton { nd * nd } else { 0 }];
    let mut visc_newton = false;

    for qp in &points {
        basis
            .eval(inp.etype, inp.xyz, qp.uvw, &mut be)
            .map_err(FlowError::Basis)?;
        let s = be.det_j * qp.weight;
        // pBasis, pdBasisdx: ElementInfo with Element % TYPE => LinearType.
        if let Some(lt) = ltype {
            basis
                .eval(lt, &inp.xyz[..nlin], qp.uvw, &mut lbe)
                .map_err(FlowError::Basis)?;
        }
        let phi = &be.basis[..n];
        let dphi = &be.dbasis_dx[..n];
        // The basis of the assembly loops: the nodal one, then the bubbles.
        let (bphi, bdphi) = if inp.bubbles {
            bubble_basis(inp.etype, phi, dphi)?
        } else if inp.p_bubbles > 0 {
            if be.basis.len() < nbs || be.dbasis_dx.len() < nbs {
                return Err(FlowError::Unsupported(format!("a p element basis of fewer than {nbs} functions")));
            }
            (be.basis[..nbs].to_vec(), be.dbasis_dx[..nbs].to_vec())
        } else {
            (phi.to_vec(), dphi.to_vec())
        };

        let interp = |v: &dyn Fn(usize) -> f64| (0..n).map(|k| v(k) * phi[k]).sum::<f64>();
        let rho = interp(&|k| inp.density[k]);
        // drhodx(i) = SUM(Nodalrho(1:n) * dBasisdx(1:n,i)).
        let drhodx: [f64; 3] = std::array::from_fn(|i| (0..n).fold(0.0, |acc, k| acc + inp.density[k] * dphi[k][i]));
        let mut mu = interp(&|k| inp.viscosity[k]);
        // UserDefined2: dPressuredx and drhodp at the point.
        let (dpdx, drhodp) = match inp.pressure_dependent {
            Some(pd) => (
                std::array::from_fn::<f64, 3, _>(|i| (0..n).fold(0.0, |acc, k| acc + pd.pressure[k] * dphi[k][i])),
                (0..n).fold(0.0, |acc, k| acc + pd.drhodp[k] * phi[k]),
            ),
            None => ([0.0; 3], 0.0),
        };
        // Pressure and Compress of the artificial compressibility.
        let pseudo = inp.pseudo.map(|pc| (interp(&|k| pc.pressure[k]), rho * interp(&|k| pc.compressibility[k])));

        let mut velo = [0.0; 3];
        let mut uvelo = [0.0; 3];
        let mut grad = [[0.0; 3]; 3];
        for i in 0..dim {
            for k in 0..n {
                let mv = inp.mesh_velocity.map_or(0.0, |m| m[k][i]);
                velo[i] += (inp.velocity[k][i] - mv) * phi[k];
                uvelo[i] += inp.velocity[k][i] * phi[k];
                for j in 0..3 {
                    grad[i][j] += inp.velocity[k][i] * dphi[k][j];
                }
            }
        }
        if let Some(ke) = &inp.ke {
            mu = ke_viscosity(ke, phi, mu, rho);
        }
        if let Some(tv) = inp.spalart_allmaras {
            // InterpVar: MATMUL(Basis(1:n), values).
            let t = (0..n).fold(0.0, |acc, k| acc + phi[k] * tv[k]);
            mu = spalart_allmaras_viscosity(mu, rho, t);
        }
        if let Some(sst) = &inp.sst {
            mu = sst_viscosity(sst, phi, &grad, mu, rho);
        }
        if let Some(pl) = inp.power_law {
            let muder = power_law(&pl, phi, &grad, &mut mu);
            visc_newton = inp.newton && muder != 0.0;
            if visc_newton {
                // StrainS(p, j) = SUM(Strain(j,:) * dBasisdx(p,:)).
                let strain: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| (grad[i][j] + grad[j][i]) / 2.0));
                let ss: Vec<[f64; 3]> = (0..n)
                    .map(|p| std::array::from_fn(|j| (0..3).fold(0.0, |acc, k| acc + strain[j][k] * dphi[p][k])))
                    .collect();
                for i in 0..dim {
                    for j in 0..dim {
                        for q in 0..n {
                            for p in 0..n {
                                jac[ij(at(p, j), at(q, i))] += s * 2.0 * muder * 4.0 * ss[q][i] * ss[p][j];
                            }
                        }
                    }
                }
            }
        }

        let mut force = [0.0; 4];
        for (i, f) in force.iter_mut().enumerate().take(c) {
            *f = interp(&|k| inp.load[k][i]);
        }
        if let Some(l) = &inp.lorentz {
            let lrf = crate::lorentz::lorentz_force(l, phi, dphi, inp.xyz, false);
            for i in 0..dim {
                force[i] += lrf[i] / rho;
            }
        }
        if let Some(om) = inp.omega {
            // omega x (omega x coord) = omega (omega . coord) - coord (omega . omega),
            // multiplied by density later on.
            let coord: [f64; 3] = std::array::from_fn(|a| (0..n).map(|k| phi[k] * inp.xyz[k][a]).sum());
            let oc: f64 = (0..3).map(|a| om[a] * coord[a]).sum();
            let oo: f64 = (0..3).map(|a| om[a] * om[a]).sum();
            for i in 0..dim {
                force[i] -= om[i] * oc;
            }
            for i in 0..dim {
                force[i] += coord[i] * oo;
            }
        }
        // Force(i) = Force(i) - SUM(PotentialCoefficient(1:n) * Basis(1:n)) *
        //     SUM(PotentialField(1:n) * dBasisdx(1:n,i)).
        if let Some((pf, pc)) = inp.potential {
            for i in 0..dim {
                let coeff = (0..n).fold(0.0, |acc, k| acc + pc[k] * phi[k]);
                let dfield = (0..n).fold(0.0, |acc, k| acc + pf[k] * dphi[k][i]);
                force[i] -= coeff * dfield;
            }
        }
        if inp.convect && inp.newton {
            for i in 0..dim {
                for j in 0..dim {
                    force[i] += grad[i][j] * uvelo[j];
                }
            }
        }

        // Stabilization: Tau, Delta and the residual (SU) and weight (SW)
        // operators of each basis function.
        // Drag(i) = SUM(NodalDrag(i,1:n) * Basis(1:n)).
        let drag: [f64; 3] = match inp.porous {
            Some(d) => std::array::from_fn(|i| (0..n).fold(0.0, |acc, k| acc + d[k][i] * phi[k])),
            None => [0.0; 3],
        };
        let mut dmudx = [0.0; 3];
        for (i, d) in dmudx.iter_mut().enumerate() {
            *d = (0..n).map(|k| inp.viscosity[k] * dphi[k][i]).sum();
        }
        let (tau, delta) = if condensed {
            (0.0, 0.0)
        } else if inp.convect {
            let vnorm = velo[..dim].iter().map(|v| v * v).sum::<f64>().sqrt().max(1.0e-12);
            let re = (rho * mk * hk * vnorm / (4.0 * mu)).min(1.0);
            (hk * re / (2.0 * rho * vnorm), rho * re * hk * vnorm)
        } else {
            // `Tau = mK * hK**2 / (8 * mu)`: the square first.
            (mk * (hk * hk) / (8.0 * mu), 0.0)
        };
        for p in 0..n {
            for i in 0..3 {
                for j in 0..3 {
                    second[p][i][j] = (0..n).map(|k| dnodal[k][p][i] * dphi[k][j]).sum();
                }
            }
        }
        for p in 0..n {
            let (u, w) = (&mut su[p], &mut sw[p]);
            *u = [[0.0; 4]; 4];
            *w = [[0.0; 4]; 4];
            for i in 0..dim {
                u[i][dim] += dphi[p][i];
                if inp.porous.is_some() {
                    u[i][i] += mu * drag[i] * phi[p];
                }
                // `SU(p,i,i) + rho * dBasisdx(p,j) * Velo(j)`, one j at a time.
                if inp.convect {
                    for j in 0..dim {
                        u[i][i] += rho * dphi[p][j] * velo[j];
                    }
                }
                for j in 0..dim {
                    u[i][i] -= dmudx[j] * dphi[p][j];
                    u[i][j] -= dmudx[j] * dphi[p][i];
                    u[i][i] -= mu * second[p][j][j];
                    u[i][j] -= mu * second[p][i][j];
                }
                if inp.convect && inp.newton {
                    for j in 0..dim {
                        u[i][j] += rho * grad[i][j] * phi[p];
                    }
                }

                if inp.convect {
                    w[dim][i] += rho * dphi[p][i];
                    for j in 0..dim {
                        w[i][i] += rho * dphi[p][j] * velo[j];
                    }
                } else {
                    w[dim][i] += dphi[p][i];
                }
                for j in 0..dim {
                    w[i][i] -= dmudx[j] * dphi[p][j];
                    w[j][i] -= dmudx[j] * dphi[p][i];
                    w[i][i] -= mu * second[p][j][j];
                    w[j][i] -= mu * second[p][i][j];
                }
            }
        }

        let a = &mut out.stiff;
        let disc = inp.discretization;
        for p in 0..nbs {
            for q in 0..nbs {
                // Viscous term.
                for i in 0..dim {
                    for j in 0..dim {
                        a[ij(at(p, i), at(q, i))] += s * mu * bdphi[q][j] * bdphi[p][j];
                        if disc.div {
                            a[ij(at(p, i), at(q, j))] += s * mu * bdphi[q][j] * bdphi[p][i];
                        } else if !disc.laplace {
                            a[ij(at(p, i), at(q, j))] += s * mu * bdphi[q][i] * bdphi[p][j];
                        }
                        if compressible {
                            a[ij(at(p, i), at(q, j))] -= s * (2.0 / 3.0) * mu * bdphi[q][j] * bdphi[p][i];
                        }
                    }
                }
                // Convection, Picard and Newton parts.
                // NavierStokes.F90 adds the convection term one direction j at
                // a time, the Newton term of the same j after it.
                if inp.convect {
                    for i in 0..dim {
                        for j in 0..dim {
                            a[ij(at(p, i), at(q, i))] += s * rho * bdphi[q][j] * velo[j] * bphi[p];
                            if inp.newton {
                                a[ij(at(p, i), at(q, j))] += s * rho * grad[i][j] * bphi[q] * bphi[p];
                            }
                        }
                    }
                }
                // Pressure gradient and continuity.
                // ComprConvConst.
                let cont = if inp.convect || compressible { rho } else { 1.0 };
                // P2/P1: the pressure columns of the momentum equations run
                // over the linear basis only (P2P1stop = LinearBasis), and the
                // continuity rows are weighted by BasePVec.
                let pq = q < nlin;
                let base_p = if inp.p2p1 && p < nlin { lbe.basis[p] } else { bphi[p] };
                for i in 0..dim {
                    if disc.gradp {
                        if !inp.p2p1 {
                            a[ij(at(p, i), at(q, dim))] += s * bdphi[q][i] * bphi[p];
                        } else if pq {
                            a[ij(at(p, i), at(q, dim))] += s * lbe.dbasis_dx[q][i] * bphi[p];
                        }
                        a[ij(at(p, dim), at(q, i))] -= s * rho * bphi[q] * bdphi[p][i];
                    } else {
                        if !inp.p2p1 {
                            a[ij(at(p, i), at(q, dim))] -= s * bphi[q] * bdphi[p][i];
                        } else if pq {
                            a[ij(at(p, i), at(q, dim))] -= s * lbe.basis[q] * bdphi[p][i];
                        }
                        a[ij(at(p, dim), at(q, i))] += s * cont * bdphi[q][i] * base_p;
                    }
                }
                // Cmodel == Thermal: drhodx(i) * Basis(q) * BasePVec(p).
                if inp.thermal && !disc.gradp {
                    for i in 0..dim {
                        a[ij(at(p, dim), at(q, i))] += s * drhodx[i] * bphi[q] * bphi[p];
                    }
                }
                // Cmodel == UserDefined2: A(c,c) and A(c,i).
                if inp.pressure_dependent.is_some() && !disc.gradp {
                    for i in 0..dim {
                        a[ij(at(p, dim), at(q, dim))] += s * drhodp * bdphi[q][i] * velo[i] * base_p / 2.0;
                        a[ij(at(p, dim), at(q, i))] += s * drhodp * dpdx[i] * bphi[q] * base_p / 2.0;
                    }
                }
                if inp.porous.is_some() {
                    for i in 0..dim {
                        a[ij(at(p, i), at(q, i))] += s * mu * drag[i] * bphi[q] * bphi[p];
                    }
                }
                if let Some(m) = mass.as_mut() {
                    for i in 0..dim {
                        m[ij(at(p, i), at(q, i))] += s * rho * bphi[q] * bphi[p];
                    }
                    // M(c,c) with CmodelConst = drhodp.
                    if inp.pressure_dependent.is_some() {
                        m[ij(at(p, dim), at(q, dim))] += s * drhodp * bphi[q] * base_p;
                    }
                }
                if let Some((_, compress)) = pseudo {
                    a[ij(at(p, dim), at(q, dim))] += s * compress * bphi[q] * bphi[p];
                }
                // Coriolis (NavierStokes.F90:971-1002). The Fortran's last 3D
                // update writes A(1,3) once more where A(3,1) is meant, so
                // A(1,3) nets out and A(3,1) stays unset; kept as it is.
                if let Some(om) = inp.omega {
                    let mc = 2.0 * s * rho * bphi[q] * bphi[p];
                    a[ij(at(p, 0), at(q, 1))] -= mc * om[2];
                    a[ij(at(p, 1), at(q, 0))] += mc * om[2];
                    if dim == 3 {
                        a[ij(at(p, 0), at(q, 2))] += mc * om[1];
                        a[ij(at(p, 1), at(q, 2))] -= mc * om[0];
                        a[ij(at(p, 2), at(q, 1))] += mc * om[0];
                        a[ij(at(p, 0), at(q, 2))] -= mc * om[1];
                    }
                }

                // Stabilization.
                if condensed {
                    continue;
                }
                for i in 0..c {
                    for j in 0..c {
                        let swsu: f64 = (0..dim).map(|k| sw[p][i][k] * su[q][k][j]).sum();
                        a[ij(at(p, i), at(q, j))] += s * tau * swsu;
                    }
                }
                if let Some(m) = mass.as_mut() {
                    for j in 0..c {
                        for i in 0..dim {
                            m[ij(at(p, j), at(q, i))] += s * tau * rho * bphi[q] * sw[p][j][i];
                        }
                    }
                }
                for i in 0..dim {
                    for j in 0..dim {
                        a[ij(at(p, j), at(q, i))] += s * delta * bdphi[q][i] * bdphi[p][j];
                    }
                }
            }
        }

        for p in 0..nbs {
            for (i, f) in force.iter().enumerate().take(c) {
                out.force[at(p, i)] += s * rho * f * bphi[p];
            }
            if let Some((pressure, compress)) = pseudo {
                out.force[at(p, dim)] += s * pressure * bphi[p] * compress;
            }
            if condensed {
                continue;
            }
            for i in 0..dim {
                for j in 0..c {
                    out.force[at(p, j)] += s * tau * rho * force[i] * sw[p][j][i];
                }
            }
        }
    }
    if visc_newton {
        // StiffMatrix += JacM; FORCE += MATMUL(JacM, SOL), SOL the nodal
        // velocity with zero pressure.
        let mut sol = vec![0.0; nd];
        for p in 0..n {
            sol[at(p, 0)..at(p, 0) + dim].copy_from_slice(&inp.velocity[p][..dim]);
        }
        for (a, j) in out.stiff.iter_mut().zip(&jac) {
            *a += j;
        }
        for r in 0..nd {
            out.force[r] += (0..nd).fold(0.0, |acc, k| acc + jac[ij(r, k)] * sol[k]);
        }
    }
    // P2/P1: zero pressure at the nodes the linear pressure does not use;
    // FlowSolve interpolates them after the nonlinear iteration.
    if inp.p2p1 {
        for i in nlin..nbs {
            let r = at(i, dim);
            for k in 0..nd {
                out.stiff[ij(r, k)] = 0.0;
                out.stiff[ij(k, r)] = 0.0;
                if let Some(m) = mass.as_mut() {
                    m[ij(r, k)] = 0.0;
                    m[ij(k, r)] = 0.0;
                }
            }
            out.force[r] = 0.0;
            out.stiff[ij(r, r)] = 1.0;
        }
    }
    out.mass = mass;
    Ok(())
}

/// `EvalBubbleBasis` (ElemInfo.F90): the `n` bubble functions `Basis(i) *
/// Bubble` after the nodal ones, `Bubble` the product of the linear
/// element's functions at opposite corners (all of them on a simplex).
#[allow(clippy::type_complexity)]
pub(crate) fn bubble_basis(etype: ElementType, phi: &[f64], dphi: &[[f64; 3]]) -> Result<(Vec<f64>, Vec<[f64; 3]>), FlowError> {
    let n = phi.len();
    // The factors of the bubble: LinBasis indices (0-based).
    let f: &[usize] = match etype.0 {
        202 => &[0, 1],
        303 => &[0, 1, 2],
        404 => &[0, 2],
        504 => &[0, 1, 2, 3],
        808 => &[0, 6],
        t => {
            return Err(FlowError::Unsupported(format!(
                "legacy bubbles on element type {t} (only linear elements; ElementInfo would evaluate the linear sub-element)"
            )))
        }
    };
    let bubble = f.iter().skip(1).fold(phi[f[0]], |acc, &k| acc * phi[k]);
    let mut b = phi.to_vec();
    let mut db = dphi.to_vec();
    for i in 0..n {
        b.push(phi[i] * bubble);
        let mut g = [0.0; 3];
        for (j, gj) in g.iter_mut().enumerate() {
            *gj = dphi[i][j] * bubble;
            // + Basis(i) * dLinBasisdx(f_m, j) * (product of the other factors).
            for m in 0..f.len() {
                let others = f.iter().enumerate().filter(|&(l, _)| l != m).map(|(_, &k)| phi[k]);
                let mut t = phi[i] * dphi[f[m]][j];
                for o in others {
                    t *= o;
                }
                *gj += t;
            }
        }
        db.push(g);
    }
    Ok((b, db))
}

/// `EffectiveViscosity` for `ke` / `k-epsilon` (`TurbulentViscosityVec`
/// with one point): `visc` the interpolated `Viscosity`, `rho` the density
/// at the point; the fields interpolated as `MATMUL(Basis, values)`.
fn ke_viscosity(ke: &KeViscosity<'_>, phi: &[f64], visc: f64, rho: f64) -> f64 {
    let at_ip = |v: &[f64]| (0..phi.len()).fold(0.0, |acc, k| acc + phi[k] * v[k]);
    let k = at_ip(ke.kinetic_energy);
    let e = at_ip(ke.dissipation).max(1.0e-10);
    match ke.v2f {
        Some((v2, ct)) => {
            let v2 = at_ip(v2);
            visc + ke.cmu * rho * v2 * (k / e).max(ct * (visc / rho / e).sqrt())
        }
        None => visc + ke.cmu * rho * (k * k) / e,
    }
}

/// `TurbulentViscosityVec` (MaterialModels.F90) for `spalart-allmaras` at
/// one point: `mu0 + T rho Xi^3 / (Xi^3 + 7.1^3)`, `Xi = T rho / mu0`, `T`
/// the interpolated `Turbulent Viscosity`, `mu0` the `Viscosity` and `rho`
/// the density there.
pub fn spalart_allmaras_viscosity(mu0: f64, rho: f64, t: f64) -> f64 {
    let xi = t * rho / mu0;
    // XiVec**3: gfortran's xi*(xi*xi).
    let xi3 = xi * (xi * xi);
    // 7.1_dp**3, folded to the correctly rounded cube: the bits of
    // (7.1*7.1)*7.1.
    let cv1_3 = 7.1 * 7.1 * 7.1;
    mu0 + t * rho * xi3 / (xi3 + cv1_3)
}

/// `EffectiveViscosity` for `sst k-omega` (`TurbulentViscosityVec` with
/// one point, Cartesian): `mu0 + 0.31 rho K / max(0.31 omega, sqrt(ss)
/// F2)`, `F2 = tanh(max(2 sqrt(K) / (0.09 omega d), 500 mu0 / (rho omega
/// d^2))^2)`, `ss` half the second invariant of the velocity gradient
/// `grad`, omega and the wall distance `d` at least 1e-10; the fields
/// interpolated as `MATMUL(Basis, values)`. One point is the vectorized
/// loop's scalar epilogue: the scalar `tanh`.
pub fn sst_viscosity(sst: &SstViscosity<'_>, phi: &[f64], grad: &[[f64; 3]; 3], mu0: f64, rho: f64) -> f64 {
    let at_ip = |v: &[f64]| (0..phi.len()).fold(0.0, |acc, k| acc + phi[k] * v[k]);
    // SecondInvariant (Cartesian): sum of (dV(i,j) + dV(j,i))^2.
    let mut sec = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let s = grad[i][j] + grad[j][i];
            sec += s * s;
        }
    }
    let ss = 0.5 * sec;
    let k = at_ip(sst.kinetic_energy);
    let e = at_ip(sst.dissipation).max(1.0e-10);
    let d = at_ip(sst.wall_distance).max(1.0e-10);
    let a = (2.0 * k.sqrt() / (0.09 * e * d)).max(500.0 * mu0 / (rho * e * (d * d)));
    let f2 = (a * a).tanh();
    mu0 + 0.31 * rho * k / (0.31 * e).max(ss.sqrt() * f2)
}

/// `EffectiveViscosity` for `power law` in cartesian coordinates: replaces
/// `mu` (the interpolated `Viscosity`) by the effective viscosity and
/// returns its derivative `muder` with respect to `s`.
pub(crate) fn power_law(pl: &PowerLaw<'_>, phi: &[f64], grad: &[[f64; 3]; 3], mu: &mut f64) -> f64 {
    let at_ip = |v: &[f64]| (0..phi.len()).fold(0.0, |acc, k| acc + phi[k] * v[k]);
    // SecondInvariant (Cartesian): sum of (dV(i,j) + dV(j,i))^2.
    let mut sec = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let s = grad[i][j] + grad[j][i];
            sec += s * s;
        }
    }
    let visc = *mu;
    let c2 = at_ip(pl.exponent);
    let mut s = 0.5 * sec;
    let mut muder = if s != 0.0 { visc * (c2 - 1.0) / 2.0 * s.powf((c2 - 1.0) / 2.0 - 1.0) } else { 0.0 };
    if let Some(c3) = pl.critical.map(at_ip) {
        if s < c3 * c3 {
            s = c3 * c3;
            muder = 0.0;
        }
    }
    *mu = visc * s.powf((c2 - 1.0) / 2.0);
    if let Some(c4) = pl.nominal.map(at_ip) {
        *mu /= c4.powf(c2 - 1.0);
        muder /= c4.powf(c2 - 1.0);
    }
    muder
}
