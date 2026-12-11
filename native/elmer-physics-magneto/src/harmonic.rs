//! `WhitneyAVHarmonicSolver` (WhitneyAVHarmonicSolver.F90:194): the
//! time-harmonic AV equations
//!
//! ```text
//!   curl(nu curl A) + i omega sigma A + sigma grad V = J^s + curl M^s - sigma grad V^s
//!   -div(sigma (i omega A + grad V)) = 0
//! ```
//!
//! on the lowest-order Whitney basis (`Element = "n:1 e:1"`), for real
//! conductivities and a real or complex reluctivity, solved as a native complex system the way
//! `SolveLinearSystem` treats `Linear System Complex`. The norm is
//! `ComputeNorm` over all real components of the interleaved variable
//! (`[re, im]` per slot), as this solver sets no `Norm Permutation`.

use elmer_core::{CsrMatrix, IterativeSolver, NullLogger, ParamMap, Params, Preconditioner, SerialComm, Value};
use num_complex::Complex64;

use crate::case::{has_prefix, Case};
use crate::error::MagnetoError;
use crate::layout::{geometry, glue, AvLayout};
use crate::local::{self, BcCoeffs, BulkCoeffs};
use crate::material::{conductivity, const_real, const_vector, reluctivity, PI};
use crate::steady::{REFUSED_BC_PREFIXES, REFUSED_SOLVER_KEYS};

/// A solved harmonic AV system.
pub struct HarmonicSolution {
    pub n_nodal: usize,
    pub n_edges: usize,
    /// `[V (nodal slots) | A (edge slots)]`, complex.
    pub values: Vec<Complex64>,
    pub node_slot: Vec<u32>,
    /// The edge numbering behind the edge slots.
    pub edges: crate::topology::Edges,
    /// The angular frequency used.
    pub omega: f64,
    /// Iterations and final residual of the linear solve.
    pub stats: elmer_core::SolveStats,
    /// `ComputeNorm` over the interleaved real values.
    pub norm: f64,
    /// The fixing potential solved here: `Perm`, `Jfix` and `Jfix Im`.
    pub jfix: Option<(Vec<u32>, Vec<f64>, Vec<f64>)>,
}

/// `Variable = P[P re:1 P im:1]`: the two component names.
pub(crate) fn components(sp: &ParamMap) -> Result<(String, String), MagnetoError> {
    let spec = sp.string("variable").unwrap_or("AV[AV re:1 AV im:1]");
    let (_, inner) = spec
        .split_once('[')
        .ok_or_else(|| MagnetoError::Input(format!("harmonic variable needs two components: {spec}")))?;
    let inner = inner.trim_end().trim_end_matches(']');
    let comps: Vec<String> = inner
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .split(':')
        .filter_map(|part| {
            // "P re:1 P im:1" splits into "P re", "1 P im", "1".
            let words: Vec<&str> = part.split_whitespace().filter(|w| w.parse::<i32>().is_err()).collect();
            (!words.is_empty()).then(|| elmer_core::normalize_key(&words.join(" ")))
        })
        .collect();
    match comps.as_slice() {
        [re, im] => Ok((re.clone(), im.clone())),
        _ => Err(MagnetoError::Input(format!(
            "Variable is not properly defined for time harmonic AV solver: {spec}"
        ))),
    }
}

/// `ListGetAngularFrequency` (Lists.F90:10543) for an element of `body`:
/// `Frequency` (times 2 pi) or `Angular Frequency` from the body's
/// equation, then its material, the simulation and the solver section.
fn angular_frequency(case: &Case, sp: &ParamMap, body: i32) -> Result<Option<f64>, MagnetoError> {
    let lists = [case.equation(body), case.material(body), Some(&case.simulation), Some(sp)];
    for p in lists.into_iter().flatten() {
        if let Some(f) = const_real(p, "frequency")? {
            return Ok(Some(2.0 * PI * f));
        }
        if let Some(w) = const_real(p, "angular frequency")? {
            return Ok(Some(w));
        }
    }
    Ok(None)
}

/// `GetPermittivity` (MagnetoDynamicsUtils.F90:530-570) of a material, a
/// constant: `Relative Permittivity` times `Permittivity of Vacuum`
/// (default 8.854187817e-12), else `Permittivity`, else the vacuum's (the
/// imaginary parts are refused in `check`).
fn permittivity(material: &ParamMap, constants: &ParamMap) -> Result<f64, MagnetoError> {
    let pvac = const_real(constants, "permittivity of vacuum")?.unwrap_or(8.854187817e-12);
    if let Some(r) = const_real(material, "relative permittivity")? {
        return Ok(pvac * r);
    }
    Ok(const_real(material, "permittivity")?.unwrap_or(pvac))
}

/// Boundary conditions of `WhitneyAVSolver` (WhitneyAVSolver.F90:1091-1120)
/// that the harmonic boundary loop (WhitneyAVHarmonicSolver.F90:603-677)
/// does not read. Nor does it read `Component` without `Layer Electric
/// Conductivity`, which is refused.
pub(crate) const UNREAD_BCS: [&str; 3] = ["perfect electric conductor", "outflow bc", "thin line crossection area"];

fn check(case: &Case, sp: &ParamMap) -> Result<(), MagnetoError> {
    for k in REFUSED_SOLVER_KEYS.iter().chain(&["h-b curve variable", "use lagrange gauge"]) {
        // `Electrodynamics Model`: the permittivity terms of `LocalMatrix`.
        // Read for a system that is not complex only (IterSolve.F90:743).
        if matches!(*k, "electrodynamics model" | "linear system pseudo complex") {
            continue;
        }
        match sp.get(k) {
            None | Some(Value::Logical(false)) => {}
            Some(v) if crate::steady::inert(k, v) => {}
            Some(_) => return Err(MagnetoError::unsupported(format!("WhitneyAVHarmonicSolver option '{k}'"))),
        }
    }
    // `_Init0`'s own `n:1 e:1` (elmer-run sets it) is the basis ported.
    let element = sp.string("element").map(|e| e.split_whitespace().collect::<Vec<_>>().join(" ").to_ascii_lowercase());
    if element.is_some_and(|e| e != "n:1 e:1") {
        return Err(MagnetoError::unsupported("an explicit 'Element' definition"));
    }
    if sp.logical("linear system complex") == Some(false) {
        return Err(MagnetoError::unsupported("Linear System Complex = False"));
    }
    if sp.string("linear system solver").map(elmer_core::normalize_key).as_deref() != Some("iterative") {
        // A direct solve defaults to the tree gauge (WhitneyAVHarmonicSolver.F90:679).
        return Err(MagnetoError::unsupported("a non-iterative linear solver"));
    }
    if case.components.iter().any(Option::is_some) {
        return Err(MagnetoError::unsupported("Component sections (coils)"));
    }
    for bf in case.body_forces.iter().flatten() {
        for k in ["angular velocity", "lorentz velocity", "current density multiplier"] {
            if has_prefix(bf, k) {
                return Err(MagnetoError::unsupported(format!("body force '{k}'")));
            }
        }
        // `Current Density im 1..3` is read by the driver ([`HarmonicInputs`]).
        if bf.0.keys().any(|k| (k.ends_with(" im") || k.contains(" im ")) && !is_current_im(k)) {
            return Err(MagnetoError::unsupported("imaginary body force values"));
        }
    }
    for m in case.materials.iter().flatten() {
        for k in ["magnetization", "h-b curve", "electric permittivity"] {
            if has_prefix(m, k) {
                return Err(MagnetoError::unsupported(format!("material '{k}'")));
            }
        }
        // `Reluctivity im` is read with the reluctivity.
        if m.0.keys().any(|k| (k.ends_with(" im") || k.contains(" im ")) && !matches!(k.as_str(), "reluctivity im" | "relative reluctivity im")) {
            return Err(MagnetoError::unsupported("imaginary material values"));
        }
    }
    for bc in case.bcs.iter().flatten() {
        for k in REFUSED_BC_PREFIXES.iter().chain(&["layer electric conductivity"]) {
            if UNREAD_BCS.contains(k) {
                continue;
            }
            if has_prefix(bc, k) {
                return Err(MagnetoError::unsupported(format!("boundary condition '{k}'")));
            }
        }
        if bc.0.keys().any(|k| {
            (k.starts_with("magnetic") || k.starts_with("electric")) && (k.ends_with(" im") || k.contains(" im "))
        }) {
            return Err(MagnetoError::unsupported("imaginary boundary values"));
        }
    }
    Ok(())
}

/// `Current Density im 1..3`, the imaginary part `GetComplexVector` reads
/// as `ListGetRealVector(..., 'Current Density im', ...)` (DefUtils.F90:1774).
pub(crate) fn is_current_im(k: &str) -> bool {
    matches!(k, "current density im 1" | "current density im 2" | "current density im 3")
}

/// What the driver evaluates for one nonlinear iteration of
/// [`solve_harmonic_ext`].
#[derive(Default)]
pub struct HarmonicInputs<'a> {
    /// `Current Density 1..3` at the nodes of each bulk element where they
    /// are not constants (`None`: the constant `Current Density`).
    pub current: &'a [Option<Vec<[f64; 3]>>],
    /// `Current Density im 1..3` at the nodes of each bulk element.
    pub current_im: &'a [Option<Vec<[f64; 3]>>],
    /// The previous solution in layout order, the initial guess of the
    /// linear solve (`Solver % Variable % Values`).
    pub prev: Option<&'a [Complex64]>,
    /// The fixing potential solved at the first iteration (`JFixSolve =
    /// .FALSE.` after it): `Perm`, `Jfix` and `Jfix Im`.
    pub jfix_pot: Option<(&'a [u32], &'a [f64], &'a [f64])>,
    /// `VectorElementEdgeDOFs` of the `<re> {e}` and `<im> {e}` values that
    /// are not a constant zero, by the edge's sorted node pair (as
    /// [`crate::steady::SteadyInputs::edge_values`]).
    pub edge_values: [Option<&'a std::collections::HashMap<(u32, u32), f64>>; 2],
    /// `Solver % Matrix % COMPLEX` when `DefaultDirichletBCs` runs: `.FALSE.`
    /// (the `Matrix_t` default) until the first `SolveLinearSystem` sets it
    /// from `Linear System Complex` (SolveCore.F90:1258-1260). It picks the
    /// diagonal `EnforceDirichletConditions` scales the Dirichlet rows by.
    pub complex_matrix: bool,
}

/// The variable's own name (`Variable = "a[a re:1 a im:1]"` gives `a`),
/// the name of DefaultDirichletBCs' whole-variable call.
pub(crate) fn base_name(sp: &ParamMap) -> String {
    let spec = sp.string("variable").unwrap_or("AV[AV re:1 AV im:1]");
    elmer_core::normalize_key(spec.split('[').next().unwrap_or(spec))
}

/// `Laminate Stack Model` of a material (WhitneyAVHarmonicSolver.F90:525-551):
/// `Laminate Thickness` and `Laminate Stack Conductivity` (constants) at the
/// `n` nodes, with `omega`. An unknown model only warns in Elmer and adds
/// nothing; that is refused here.
fn laminate(material: &ParamMap, n: usize, omega: f64) -> Result<Option<local::Laminate>, MagnetoError> {
    let Some(model) = material.string("laminate stack model") else {
        if material.get("laminate stack model").is_some() {
            return Err(MagnetoError::unsupported("a 'Laminate Stack Model' that is not a string"));
        }
        return Ok(None);
    };
    let model = match elmer_core::normalize_key(model).as_str() {
        "low-frequency model" => local::LaminateModel::LowFrequency,
        "wide-frequency-band model" => local::LaminateModel::WideFrequencyBand,
        _ => return Err(MagnetoError::unsupported(format!("Laminate Stack Model '{model}'"))),
    };
    let fatal = |m: &str| MagnetoError::Input(format!("WhitneyAVHarmonicSolver: {m}"));
    let thick = const_real(material, "laminate thickness")?.ok_or_else(|| fatal("Laminate Thickness not found!"))?;
    let cond = const_real(material, "laminate stack conductivity")?.ok_or_else(|| fatal("Laminate Stack Conductivity not found!"))?;
    Ok(Some(local::Laminate { model, thick: vec![thick; n], cond: vec![cond; n], omega }))
}

/// `WhitneyAVHarmonicSolver` for solver section `solver_id`, one
/// nonlinear iteration (exact for linear materials).
pub fn solve_harmonic(case: &Case, solver_id: usize) -> Result<HarmonicSolution, MagnetoError> {
    solve_harmonic_ordered(case, solver_id, None)
}

/// [`solve_harmonic`] with the system renumbered before the Dirichlet and
/// solve steps: `order[i]` is Elmer's slot of layout slot `i` (`Element =
/// n:1 e:1`, InitialPermutation + OptimizeBandwidth), so the solve sees
/// Elmer's row order. The returned values are in layout order.
pub fn solve_harmonic_ordered(case: &Case, solver_id: usize, order: Option<&[u32]>) -> Result<HarmonicSolution, MagnetoError> {
    solve_harmonic_ext(case, solver_id, order, &HarmonicInputs::default())
}

/// `Fix Input Current Density`, by default on when a body force gives a
/// `Current Density` (WhitneyAVHarmonicSolver.F90:334-339).
pub(crate) fn jfix(case: &Case, sp: &ParamMap) -> bool {
    sp.logical("fix input current density")
        .unwrap_or_else(|| case.body_forces.iter().flatten().any(|bf| has_prefix(bf, "current density")))
}

/// One `DoSolve` of [`solve_harmonic_ordered`] with the driver's `inputs`.
/// Without `inputs.jfix_pot`, `Fix Input Current Density` runs
/// `JfixPotentialSolver` on the complex source (`JFixSolve`): phase 1, the
/// collection of `JFixFORCE` and `JFixVec`, phase 2 and `LocalFixMatrixC`
/// (WhitneyAVHarmonicSolver.F90:341-354, 570-596); the solved potential is
/// returned in [`HarmonicSolution::jfix`].
pub fn solve_harmonic_ext(
    case: &Case,
    solver_id: usize,
    order: Option<&[u32]>,
    inputs: &HarmonicInputs<'_>,
) -> Result<HarmonicSolution, MagnetoError> {
    let sp = case
        .solver(solver_id)
        .ok_or_else(|| MagnetoError::Input(format!("no Solver {solver_id}")))?;
    check(case, sp)?;
    if inputs.current_im.is_empty() && case.body_forces.iter().flatten().any(|bf| bf.0.keys().any(|k| is_current_im(k))) {
        return Err(MagnetoError::unsupported("'Current Density im' without its evaluation at the nodes"));
    }
    if case.mesh.dim != 3 {
        return Err(MagnetoError::Input("Solver requires 3D mesh!".into()));
    }
    let electro = sp.logical("electrodynamics model") == Some(true);
    let (name_re, name_im) = components(sp)?;
    let whole = base_name(sp);

    let lay = AvLayout::build(case, solver_id, true)?;
    let (n, n_nodal) = (lay.n(), lay.n_nodal);
    let mut a = lay.matrix::<Complex64>();
    let mut rhs = vec![Complex64::new(0.0, 0.0); n];
    let mut omega_used = None;
    // `JfixPotentialSolver` phase 1 (WhitneyAVHarmonicSolver.F90:341-343).
    let mut fix = if jfix(case, sp) && inputs.jfix_pot.is_none() {
        Some(crate::jfix::Jfix::setup(case, sp, &lay.active, case.mesh.nodes.len() + lay.edges.n, None)?.complex())
    } else {
        None
    };

    for (k, &e) in lay.active.iter().enumerate() {
        let el = &case.mesh.bulk[e];
        let nn = el.nodes.len();
        let material = case
            .material(el.body)
            .ok_or_else(|| MagnetoError::Input(format!("body {} has no material", el.body)))?;
        let nu_c = crate::material::complex_reluctivity(material, &case.constants)?;
        let nu = if nu_c.is_some() { 0.0 } else { reluctivity(material, &case.constants)? };
        let sigma = conductivity(material)?;
        let mut load = [0.0; 7];
        let current = inputs.current.get(e).and_then(|c| c.as_ref());
        if let Some(bf) = case.body_force(el.body) {
            if current.is_some() {
                // Given at the nodes below.
            } else if let Some(j) = const_vector(bf, "current density")? {
                load[..3].copy_from_slice(&j);
            }
            if let Some(m) = const_vector(bf, "magnetization")? {
                load[3..6].copy_from_slice(&m);
            }
            if let Some(v) = const_real(bf, "electric potential")? {
                load[6] = v;
            }
        }
        let omega = angular_frequency(case, sp, el.body)?
            .ok_or_else(|| MagnetoError::Input("Harmonic solution requires frequency!".into()))?;
        // The module-level Omega the boundary kernels read is the last
        // bulk element's.
        omega_used = Some(omega);
        let mut loads = vec![load; nn];
        if let Some(j) = current {
            for (l, jk) in loads.iter_mut().zip(j) {
                l[..3].copy_from_slice(jk);
            }
        }
        let co = BulkCoeffs {
            nu: vec![nu; nn],
            sigma: vec![sigma; nn],
            load: loads,
        };
        let lam = laminate(material, nn, omega)?;
        if nu_c.is_some() && lam.is_some() {
            return Err(MagnetoError::unsupported("a laminate stack with a tensor or complex reluctivity"));
        }
        let eps = if electro { Some(vec![permittivity(material, &case.constants)?; nn]) } else { None };
        let (xyz, gindex) = geometry(case, &el.nodes);
        // `JfixPot(1:n)` (WhitneyAVHarmonicSolver.F90:1293).
        let gather = |perm: &[u32], v: &[f64]| -> Vec<f64> {
            el.nodes
                .iter()
                .map(|&i| match perm.get(i as usize) {
                    Some(&slot) if slot != u32::MAX => v[slot as usize],
                    _ => 0.0,
                })
                .collect()
        };
        let pot = inputs.jfix_pot.map(|(perm, re, im)| (gather(perm, re), gather(perm, im)));
        let src = local::HarmonicSources {
            current_im: inputs.current_im.get(e).and_then(|c| c.as_deref()),
            jfix_collect: fix.is_some(),
            jfix_pot: pot.as_ref().map(|(re, im)| (&re[..], &im[..])),
            coil: None,
            nu: nu_c.as_ref().map(|(re, im)| (re, im)),
            permittivity: eps.as_deref(),
        };
        let h = local::harmonic_bulk_matrix(el.code, &xyz, &gindex, nn, &co, lam.as_ref(), &src)?;
        let (loc, damp, mass, stiff_im) = (h.loc, h.damp, h.mass, h.stiff_im);
        if let Some(f) = fix.as_mut() {
            f.add_local(&el.nodes, &h.jfix_force[0], &h.jfix_vec[0]);
            f.add_local_im(&el.nodes, &h.jfix_force[1], &h.jfix_vec[1]);
        }
        // STIFF = -omega^2 MASS + i omega DAMP + STIFF, MASS = 0 but with
        // the Electrodynamics Model.
        let stiff: Vec<Complex64> = loc
            .stiff
            .iter()
            .zip(&damp)
            .zip(&stiff_im)
            .zip(&mass)
            .map(|(((&k, &d), &ki), &m)| {
                if electro {
                    Complex64::new(-(omega * omega * m) + k, omega * d + ki)
                } else {
                    Complex64::new(k, omega * d + ki)
                }
            })
            .collect();
        let force: Vec<Complex64> = loc.force.iter().zip(&h.force_im).map(|(&f, &fi)| Complex64::new(f, fi)).collect();
        glue(&mut a, &mut rhs, &lay.elem_dofs[k], &stiff, &force);
    }

    // Phase 2 and `LocalFixMatrixC` (WhitneyAVHarmonicSolver.F90:581-596).
    if let Some(f) = fix.as_mut() {
        f.solve(case, None)?;
        for (k, &e) in lay.active.iter().enumerate() {
            let el = &case.mesh.bulk[e];
            let np = el.nodes.len();
            let dofs = &lay.elem_dofs[k];
            let (xyz, gindex) = geometry(case, &el.nodes);
            let re = f.fix_force(el.code, &el.nodes, &xyz, &gindex, dofs.len() - np)?;
            let im = f.fix_force_im(el.code, &el.nodes, &xyz, &gindex, dofs.len() - np)?;
            for i in 0..dofs.len() - np {
                let v = Complex64::new(re.as_ref().map_or(0.0, |r| r[i]), im.as_ref().map_or(0.0, |r| r[i]));
                rhs[dofs[np + i] as usize] += v;
            }
        }
    }

    let is_active = |p: Option<usize>| p.is_some_and(|p| case.solver_active_in(solver_id, case.mesh.bulk[p].body));
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        if b.code / 100 == 1 {
            continue;
        }
        let h = const_vector(bc, "magnetic field strength")?;
        let transfer = const_real(bc, "magnetic transfer coefficient")?;
        let jn = match const_real(bc, "electric current density")? {
            Some(j) => Some(j),
            None => const_real(bc, "electric flux")?,
        };
        let etc = const_real(bc, "electric transfer coefficient")?;
        let gap = const_real(bc, "air gap length")?;
        let sheet = const_real(bc, "thin sheet thickness")?;
        if gap.is_none() && sheet.is_none() && h.is_none() && transfer.is_none() && jn.is_none() && etc.is_none() {
            // LocalMatrixBC with all-zero coefficients adds nothing.
            continue;
        }
        if b.code / 100 == 2 {
            return Err(MagnetoError::unsupported("boundary conditions on line elements"));
        }
        if !is_active(b.parents[0]) && !is_active(b.parents[1]) {
            continue;
        }
        // `Mesh % Faces(k)`: the mesh face's node order.
        let fnodes = crate::layout::face_nodes(case, b);
        let eids = lay
            .edges
            .of_element(b.code, &fnodes)
            .ok_or_else(|| MagnetoError::Input("boundary element outside the active elements".into()))?;
        let nn = fnodes.len();
        let (xyz, gindex) = geometry(case, &fnodes);
        let (loc, damp) = if let Some(gap) = gap {
            let mu = const_real(bc, "air gap relative permeability")?.unwrap_or(1.0);
            (local::air_gap_matrix(b.code, &xyz, &gindex, nn, &vec![gap; nn], &vec![mu; nn])?, None)
        } else if let Some(d) = sheet {
            let mu = const_real(bc, "thin sheet relative permeability")?.unwrap_or(1.0);
            let sigma = const_real(bc, "thin sheet electric conductivity")?.unwrap_or(1.0);
            let (loc, damp) =
                local::thin_sheet_matrix(b.code, &xyz, &gindex, nn, &vec![d; nn], &vec![mu; nn], &vec![sigma; nn])?;
            (loc, Some(damp))
        } else {
            let h = h.unwrap_or([0.0; 3]);
            let co = BcCoeffs {
                transfer: vec![transfer.unwrap_or(0.0); nn],
                load: vec![[h[0], h[1], h[2], jn.unwrap_or(0.0), etc.unwrap_or(0.0)]; nn],
            };
            (local::bc_matrix(b.code, &xyz, &gindex, nn, &co)?, None)
        };
        let omega = omega_used.unwrap_or(0.0);
        let stiff: Vec<Complex64> = match damp {
            // STIFF = -omega^2 MASS + i omega DAMP + STIFF, MASS = 0.
            Some(d) => loc.stiff.iter().zip(&d).map(|(&k, &d)| Complex64::new(k, omega * d)).collect(),
            None => loc.stiff.iter().map(|&v| Complex64::new(v, 0.0)).collect(),
        };
        let force: Vec<Complex64> = loc.force.iter().map(|&v| Complex64::new(v, 0.0)).collect();
        glue(&mut a, &mut rhs, &lay.dofs_of(&fnodes, &eids), &stiff, &force);
    }

    // DefaultDirichletBCs, per component: nodal values and edge values.
    let mut fixed_re: Vec<Option<f64>> = vec![None; n];
    let mut fixed_im: Vec<Option<f64>> = vec![None; n];
    for name in [&name_re, &name_im, &whole] {
        crate::avdirichlet::check_own(case, name)?;
    }
    // Of the two-component variable itself: the `DOF = -1` call's body force
    // and single node values, and the condition of both calls.
    let (single, cond) = (format!("{whole} single node"), format!("{whole} condition"));
    for (list, what, k) in [
        (&case.bcs, "boundary condition", &single),
        (&case.bcs, "boundary condition", &cond),
        (&case.body_forces, "body force", &single),
        (&case.body_forces, "body force", &whole),
    ] {
        if list.iter().flatten().any(|p| p.get(k).is_some()) {
            return Err(MagnetoError::unsupported(format!("{what} '{k}'")));
        }
    }
    // First, for all boundary elements, so that a component's own value wins.
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        // The whole-variable call (`SetDirichletBoundaries(..., GetVarName(x),
        // -1, x % DOFs, ...)`, DefUtils.F90:6349): `ListGetRealArray` of the
        // variable's own name sets the first `MIN(DOFs, SIZE(WorkA,1))`
        // components at the nodes (BoundaryConditionUtils.F90,
        // SetElementValues).
        if let Some(v) = bc.get(&whole) {
            let vals = match v {
                Value::Real { rows, cols: 1, data } if *rows <= 2 && data.len() == *rows => data.clone(),
                _ => return Err(MagnetoError::unsupported(format!("a non-constant whole-variable Dirichlet value '{whole}'"))),
            };
            for &i in &b.nodes {
                let s = lay.node_slot[i as usize];
                if s == u32::MAX {
                    continue;
                }
                fixed_re[s as usize] = Some(vals[0]);
                if let Some(&im) = vals.get(1) {
                    fixed_im[s as usize] = Some(im);
                }
            }
        }
    }
    for b in &case.mesh.boundary {
        let Some(bc) = case.bc(b.constraint) else { continue };
        for ((name, fixed), ev) in [(&name_re, &mut fixed_re), (&name_im, &mut fixed_im)].into_iter().zip(inputs.edge_values) {
            // `{e}` values look at the whole variable's condition
            // (DefUtils.F90:6759).
            for c in [format!("{name} condition"), format!("{whole} condition")] {
                if bc.get(&c).is_some() {
                    return Err(MagnetoError::unsupported(format!("'{c}'")));
                }
            }
            if let Some(v) = const_real(bc, name)? {
                for &i in &b.nodes {
                    let s = lay.node_slot[i as usize];
                    if s != u32::MAX {
                        fixed[s as usize] = Some(v);
                    }
                }
            }
            let edge_key = format!("{name} {{e}}");
            if has_prefix(bc, &edge_key) {
                let mut zero = true;
                for (k, _) in bc.0.iter().filter(|(k, _)| k.starts_with(&edge_key)) {
                    if const_real(bc, k)? != Some(0.0) {
                        zero = false;
                        if ev.is_none() {
                            return Err(MagnetoError::unsupported(format!("a nonzero edge Dirichlet value '{k}'")));
                        }
                    }
                }
                if !is_active(b.parents[0]) && !is_active(b.parents[1]) {
                    continue;
                }
                // The lowest-order basis: edge DOFs only, no face DOFs to
                // SolveLocalFaceDOFs for.
                if !zero && !matches!(b.code / 100, 3 | 4) {
                    return Err(MagnetoError::unsupported(format!("a nonzero '{edge_key}' on element type {}", b.code)));
                }
                if let Some(eids) = lay.edges.of_element(b.code, &b.nodes) {
                    let pairs = crate::topology::edge_map(b.code / 100);
                    for (e, &[i, j]) in eids.into_iter().zip(pairs) {
                        let v = if zero {
                            0.0
                        } else {
                            let key = (b.nodes[i].min(b.nodes[j]), b.nodes[i].max(b.nodes[j]));
                            *ev.and_then(|m| m.get(&key))
                                .ok_or_else(|| MagnetoError::Input(format!("no '{edge_key}' value of an edge")))?
                        };
                        fixed[n_nodal + e as usize] = Some(v);
                    }
                }
            }
        }
    }
    for (name, fixed) in [(&name_re, &mut fixed_re), (&name_im, &mut fixed_im)] {
        for (i, v) in crate::steady::nodal_values(case, &lay, name)? {
            fixed[lay.node_slot[i as usize] as usize] = Some(v);
        }
        for s in crate::avdirichlet::released(case, &lay, solver_id, &whole, name) {
            fixed[s] = None;
        }
    }
    let on_points = |bc: &ParamMap| bc.get("target nodes").is_some() || bc.get("target coordinates").is_some();
    if case.bcs.iter().flatten().any(|bc| bc.get(&whole).is_some() && on_points(bc)) {
        return Err(MagnetoError::unsupported(format!("the whole-variable value '{whole}' on target nodes")));
    }
    let mut fixed: Vec<Option<Complex64>> = Vec::with_capacity(n);
    // Rows with only the real part constrained (see [`enforce_dirichlet`]).
    let mut fixed_re_only: Vec<Option<f64>> = vec![None; n];
    for r in 0..n {
        fixed.push(match (fixed_re[r], fixed_im[r]) {
            (None, None) => None,
            (Some(re), Some(im)) => Some(Complex64::new(re, im)),
            (Some(re), None) => {
                fixed_re_only[r] = Some(re);
                None
            }
            (None, Some(_)) => {
                return Err(MagnetoError::unsupported(
                    "a Dirichlet condition on only the imaginary part",
                ))
            }
        });
    }
    if fixed_re_only.iter().any(Option::is_some) && sp.logical("linear system symmetric") == Some(true) {
        return Err(MagnetoError::unsupported(
            "a Dirichlet condition on only the real part with Linear System Symmetric",
        ));
    }

    if let Some(order) = order {
        a = crate::layout::permute_matrix(&a, order);
        rhs = crate::layout::to_order(&rhs, order);
        fixed = crate::layout::to_order(&fixed, order);
        fixed_re_only = crate::layout::to_order(&fixed_re_only, order);
    }

    // ConstrainUnused (WhitneyAVHarmonicSolver.F90:795).
    let diag = a.diag.clone().expect("diagonal");
    for r in 0..n {
        if a.values[diag[r]].norm() == 0.0 {
            a.values[a.row_ptr[r]..a.row_ptr[r + 1]].fill(Complex64::new(0.0, 0.0));
            a.values[diag[r]] = Complex64::new(1.0, 0.0);
            rhs[r] = Complex64::new(0.0, 0.0);
            fixed[r].get_or_insert(Complex64::new(0.0, 0.0));
        }
    }
    for (r, f) in fixed_re_only.iter_mut().enumerate() {
        if fixed[r].is_some() {
            *f = None;
        }
    }
    enforce_dirichlet(&mut a, &mut rhs, &fixed, &fixed_re_only, sp, inputs.complex_matrix)?;

    // `Solver % Variable % Values` as the initial guess. Without it (the
    // crate's own entry points, or a variable not numbered yet), zeros.
    let mut x: Vec<Complex64> = match (inputs.prev.filter(|p| p.len() == n), order) {
        (Some(p), Some(order)) => crate::layout::to_order(p, order),
        (Some(p), None) => p.to_vec(),
        (None, _) => vec![Complex64::new(0.0, 0.0); n],
    };
    let stats = solve_complex(sp, &mut a, &mut rhs, &mut x)?;
    if let Some(order) = order {
        x = crate::layout::from_order(&x, order);
    }

    let mut s = 0.0;
    for v in &x {
        s += v.re * v.re;
        s += v.im * v.im;
    }
    let norm = (s / (2 * n) as f64).sqrt();
    Ok(HarmonicSolution {
        n_nodal,
        n_edges: lay.edges.n,
        values: x,
        node_slot: lay.node_slot,
        edges: lay.edges,
        omega: omega_used.unwrap_or(0.0),
        stats,
        norm,
        jfix: fix.map(|f| {
            let im = f.im.map(|i| i.values).unwrap_or_default();
            (f.perm, f.values, im)
        }),
    })
}

/// `EnforceDirichletConditions` (BoundaryConditionUtils.F90:3269) on the
/// complex system: with `Linear System Symmetric`, move the constrained
/// columns of the other rows to the right-hand side; then each constrained
/// row becomes `s x = s v`, `s = 1 / DiagScaling(k)**2` under the default
/// diagonal scaling, 1 without it.
///
/// `DiagScaling` is `ScaleLinearSystem(ApplyScaling=.FALSE.)`'s
/// (MatrixScaling.F90:118-215). With `complex_matrix` (`A % COMPLEX`) it
/// is `1/SQRT(ABS(a_kk))` of the complex diagonal. Without it, which is
/// the first solve's `DefaultDirichletBCs` (see
/// [`HarmonicInputs::complex_matrix`]), it is the real one of Elmer's
/// interleaved system: rows `2k-1` and `2k` both hold `Re a_kk` on the
/// diagonal, so `1/SQRT(ABS(Re a_kk))`; when any such diagonal is at most
/// `TINY`, those rows take the sum of the row's absolute values instead
/// (`|Re| + |Im|` of each complex entry, the same for both real rows).
///
/// With row equilibration `s` is the row's absolute sum instead.
///
/// `re_only` rows have only their real part constrained (the real row
/// `2k-1` of Elmer's real-block system). The complex system the iterative
/// solver sees takes its rows from the real rows `2k-1` and its
/// right-hand side from both (`CMPLX(b(2k-1), b(2k))`), so such a row
/// becomes `s x = s v + i b_im` with the imaginary right-hand side kept.
fn enforce_dirichlet(
    a: &mut CsrMatrix<Complex64>,
    b: &mut [Complex64],
    fixed: &[Option<Complex64>],
    re_only: &[Option<f64>],
    sp: &ParamMap,
    complex_matrix: bool,
) -> Result<(), MagnetoError> {
    let n = a.nrows;
    if fixed.iter().all(Option::is_none) && re_only.iter().all(Option::is_none) {
        return Ok(());
    }
    let diag = a.diag.clone().expect("diagonal");
    let scaled = sp
        .logical("linear system dirichlet scaling")
        .or_else(|| sp.logical("linear system scaling"))
        .unwrap_or(true);
    // MatrixScaling.F90:84-108.
    let method = match sp.logical("linear system row equilibration") {
        Some(true) => elmer_sparse::ScalingMethod::RowEquilibration,
        _ => elmer_sparse::ScalingMethod::from_keyword(sp.string("linear system scaling method").unwrap_or("diagonal"))?,
    };
    let scaled = scaled && method != elmer_sparse::ScalingMethod::None;
    let row_sum = scaled && method == elmer_sparse::ScalingMethod::RowEquilibration;
    if scaled && method == elmer_sparse::ScalingMethod::Constant {
        return Err(MagnetoError::unsupported("Linear System Scaling Method = constant with Dirichlet conditions"));
    }
    let scale: Vec<f64> = if !scaled {
        vec![1.0; n]
    } else if row_sum {
        // RowEquilibration(ApplyScaling=.FALSE.) (MatrixScaling.F90:
        // 525-601): the moduli of a complex matrix, the absolute values of
        // the interleaved real one before `A % COMPLEX` is set.
        (0..n)
            .map(|k| {
                let row = &a.values[a.row_ptr[k]..a.row_ptr[k + 1]];
                let s = if complex_matrix {
                    row.iter().fold(0.0, |s, v| s + v.re.hypot(v.im))
                } else {
                    row.iter().fold(0.0, |s, v| s + v.re.abs() + v.im.abs())
                };
                if s > f64::MIN_POSITIVE { 1.0 / s } else { 1.0 }
            })
            .collect()
    } else if complex_matrix {
        <Complex64 as elmer_sparse::ElmerScalar>::diagonal_scaling(a)
    } else {
        // The real branch of ScaleLinearSystemDiagonal (MatrixScaling.F90:
        // 179-205) on the interleaved system.
        let tiny = f64::MIN_POSITIVE;
        let mut d: Vec<f64> = (0..n).map(|k| a.values[diag[k]].re).collect();
        if d.iter().any(|v| v.abs() <= tiny) {
            for (k, dk) in d.iter_mut().enumerate() {
                if dk.abs() <= tiny {
                    let mut s = 0.0;
                    for v in &a.values[a.row_ptr[k]..a.row_ptr[k + 1]] {
                        s += v.re.abs();
                        s += v.im.abs();
                    }
                    *dk = s;
                }
            }
        }
        d.iter().map(|&v| if v.abs() > tiny { 1.0 / v.abs().sqrt() } else { 1.0 }).collect()
    };
    // BoundaryConditionUtils.F90:3364-3376.
    let diagonal_of = |k: usize| {
        if !scaled {
            return 1.0;
        }
        if row_sum {
            return 1.0 / scale[k];
        }
        let d = if scale[k].abs() <= f64::MIN_POSITIVE { 1.0 } else { scale[k] };
        1.0 / (d * d)
    };
    if sp.logical("linear system symmetric") == Some(true) {
        for r in 0..n {
            if fixed[r].is_some() {
                continue;
            }
            for k in a.row_ptr[r]..a.row_ptr[r + 1] {
                if let Some(v) = fixed[a.col_idx[k] as usize] {
                    b[r] -= a.values[k] * v;
                    a.values[k] = Complex64::new(0.0, 0.0);
                }
            }
        }
    }
    for k in 0..n {
        let Some(v) = fixed[k] else { continue };
        let s = diagonal_of(k);
        a.values[a.row_ptr[k]..a.row_ptr[k + 1]].fill(Complex64::new(0.0, 0.0));
        a.values[diag[k]] = Complex64::new(s, 0.0);
        b[k] = v * s;
    }
    for k in 0..n {
        let Some(v) = re_only[k] else { continue };
        let s = diagonal_of(k);
        a.values[a.row_ptr[k]..a.row_ptr[k + 1]].fill(Complex64::new(0.0, 0.0));
        a.values[diag[k]] = Complex64::new(s, 0.0);
        b[k] = Complex64::new(v * s, b[k].im);
    }
    Ok(())
}

/// `SolveLinearSystem` for `Linear System Complex`: diagonal scaling of the
/// complex system, then the iterative method and preconditioner of the
/// section (elmer-solver's complex path: `BiCGStabl`, `GCR` and `IDRS` from
/// `elmer-itermethods`, the HUTI methods otherwise; `none`, `diagonal`,
/// `ILUn` and `ILUT` preconditioning).
fn solve_complex(
    sp: &ParamMap,
    a: &mut CsrMatrix<Complex64>,
    b: &mut [Complex64],
    x: &mut [Complex64],
) -> Result<elmer_core::SolveStats, MagnetoError> {
    let log = NullLogger;
    let bnorm = b.iter().fold(0.0, |s, v| s + v.re * v.re + v.im * v.im).sqrt();
    if bnorm <= f64::MIN_POSITIVE && sp.logical("skip zero rhs test") != Some(true) {
        x.fill(Complex64::new(0.0, 0.0));
        return Ok(elmer_core::SolveStats {
            iterations: 0,
            residual: 0.0,
            status: elmer_core::SolveStatus::Converged,
        });
    }
    let scale = sp.logical("linear system skip scaling") != Some(true) && sp.logical("linear system scaling").unwrap_or(true);
    let scaling = if scale {
        let method = if sp.logical("linear system row equilibration") == Some(true) {
            elmer_sparse::ScalingMethod::RowEquilibration
        } else {
            elmer_sparse::ScalingMethod::from_keyword(sp.string("linear system scaling method").unwrap_or("diagonal"))?
        };
        let opts = elmer_sparse::ScaleOptions {
            method,
            apply: true,
            rhs_scaling: bnorm != 0.0,
        };
        Some(elmer_sparse::scale_system(a, Some(&mut *b), Some(&mut *x), &opts))
    } else {
        None
    };
    let method = sp
        .string("linear system iterative method")
        .map(elmer_core::normalize_key)
        .unwrap_or_else(|| "bicgstab".into());
    let mut solver: Box<dyn IterativeSolver<Complex64>> = match method.as_str() {
        // IterSolve.F90:753-760: "The complex BiCGStab2 does not convince,
        // use BiCGStabl instead" (its `BiCGstabl polynomial degree`).
        "bicgstabl" | "bicgstab2" | "gcr" | "idrs" => {
            let cfg = elmer_itermethods::IterMethodsConfig::from_params(sp)?;
            match method.as_str() {
                "bicgstabl" | "bicgstab2" => Box::new(elmer_itermethods::BiCgStabL::<Complex64>::new(&cfg)),
                "gcr" => Box::new(elmer_itermethods::Gcr::<Complex64>::new(&cfg)),
                _ => Box::new(elmer_itermethods::Idrs::<Complex64>::new(&cfg)),
            }
        }
        "jacobi" | "richardson" | "sgs" => {
            return Err(MagnetoError::unsupported(format!("complex iterative method {method}")))
        }
        _ => Box::new(elmer_krylov::Huti::<Complex64>::new(
            elmer_krylov::HutiConfig::from_params_with(sp, true, &log)?,
        )),
    };
    let pre = elmer_core::normalize_key(sp.string("linear system preconditioning").unwrap_or("none"));
    let precond: Box<dyn Preconditioner<Complex64>> = match pre.as_str() {
        "none" => Box::new(elmer_core::IdentityPrecond),
        "diagonal" => Box::new(elmer_sparse::Ilu::diagonal(a)),
        p if p.starts_with("ilu") && p != "ilut" && sp.get("linear system ilu order").is_none() => {
            let level = p.as_bytes().get(3).map_or(0, |&c| i32::from(c) - i32::from(b'0'));
            let level = level.clamp(0, 9) as usize;
            // `Edge Basis`: the ILU of the identity, as there are no
            // constraint rows here (IterSolve.F90:1136-1200).
            if sp.logical("edge basis") == Some(true) {
                Box::new(elmer_sparse::Ilu::ilu_n(&elmer_sparse::null_edges_matrix(a, 0), level)?)
            } else {
                Box::new(elmer_sparse::Ilu::ilu_n(a, level)?)
            }
        }
        other => return Err(MagnetoError::unsupported(format!("complex preconditioner {other}"))),
    };
    // IterSolver's complex product: CRS_BlockComplexMatrixVectorMultiply on
    // the block view (four accumulators per row), as elmer-solver's own
    // complex path applies it.
    let solved = solver.solve(&elmer_solver::ElmerComplexMatvec::new(a), &*precond, b, x, &SerialComm);
    if let Some(rs) = scaling {
        rs.unscale(a, Some(b), Some(x));
    }
    Ok(solved?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// BoundaryConditionUtils.F90:3373 with `Linear System Row
    /// Equilibration`: the sum of moduli once the matrix is complex, of the
    /// real and imaginary parts before that.
    #[test]
    fn row_equilibration_writes_the_absolute_row_sum() {
        for (complex, want) in [(true, 10.0), (false, 14.0)] {
            let c = Complex64::new;
            let t = vec![(0, 0, c(3.0, 4.0)), (0, 1, c(-3.0, 4.0)), (1, 0, c(1.0, 0.0)), (1, 1, c(2.0, 0.0))];
            let mut a = elmer_sparse::from_triplets(2, 2, t);
            let mut b = vec![c(0.0, 0.0); 2];
            let mut p = ParamMap::new();
            p.insert("Linear System Row Equilibration", Value::Logical(true));
            enforce_dirichlet(&mut a, &mut b, &[Some(c(0.5, 1.0)), None], &[None, None], &p, complex).unwrap();
            assert_eq!(a.values, [c(want, 0.0), c(0.0, 0.0), c(1.0, 0.0), c(2.0, 0.0)]);
            assert_eq!(b[0], c(0.5 * want, want));
        }
    }

    #[test]
    fn component_names_of_the_variable_spec() {
        let mut p = ParamMap::new();
        p.insert("Variable", Value::Str("P[P re:1 P im:1]".into()));
        assert_eq!(components(&p).unwrap(), ("p re".into(), "p im".into()));
        assert_eq!(components(&ParamMap::new()).unwrap(), ("av re".into(), "av im".into()));
        p.insert("Variable", Value::Str("P".into()));
        assert!(components(&p).is_err());
    }
}
