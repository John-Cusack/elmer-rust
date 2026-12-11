//! `Fix Input Current Density` of the steady `WhitneyAVSolver`
//! (`JfixPotentialSolver`, JfixPotentialSolver.F90): the source current
//! density is made divergence free by the gradient of a nodal fixing
//! potential `Jfix`, the solution of
//!
//! ```text
//! (grad Jfix, grad v) = (J, grad v)
//! ```
//!
//! on the solver's elements.
//!
//! * Phase 1: the Laplacian on its own nodal permutation (`CreateMatrix`
//!   with `NodalDofsOnly`, `Optimize Bandwidth` in the `jfix:` namespace)
//!   and the outer surface nodes (`MarkOuterNodes`, MagnetoDynamics
//!   Utils.F90:648).
//! * While the AV system is assembled, each element adds `(J, grad v)` to
//!   the right-hand side and `J v` to the surface source vector
//!   (WhitneyAVSolver.F90:1003, 2258).
//! * Phase 2: the boundary conditions (`JfixBCs`: automated, Dirichlet,
//!   Neumann, hybrid or `Stat Current` style), the solve with the `jfix:`
//!   linear system keywords, then `LocalFixMatrix` adds
//!   `(-grad Jfix, eta)` to the AV right-hand side.
//!
//! Linear elements only. In a partitioned run ([`JfixPar`]) the faces on
//! the partition interface are no outer faces (`MarkOuterNodes`), the
//! Dirichlet conditions are communicated and the system is solved as a
//! distributed one; the Neumann, hybrid and `Stat Current` styles, which
//! communicate their zeroed sources (`CommunicateParallelSystemTag`), are
//! refused there.

use elmer_assembly::{build_perm_with_ndeg, create_matrix, PermOptions};
use elmer_core::{CsrMatrix, ElemId, ElementType, ParamMap, Params, Value, NO_DOF};
use elmer_fe::metric::MetricStatus;
use elmer_fe::quadrature::gauss_points;

use crate::case::{has_prefix, Case};
use crate::error::MagnetoError;
use crate::layout::geometry;
use crate::local::{edge_rule, eval_point};

/// `ListPushNameSpace('jfix:')` over the solver section: a `jfix: <key>`
/// entry wins over `<key>`, and the keywords `JfixPotentialSolver` adds
/// with `ListAddNew*` (as `jfix: <key>`) win over the plain ones.
pub(crate) fn namespace(sp: &ParamMap) -> ParamMap {
    let mut ns = sp.clone();
    let mut prefixed = Vec::new();
    for (k, v) in &sp.0 {
        if let Some(rest) = k.strip_prefix("jfix:") {
            prefixed.push(rest.trim().to_string());
            ns.insert(rest.trim(), v.clone());
        }
    }
    // `1.0e-8` is a default-kind literal (JfixPotentialSolver.F90:111-113).
    let default_eps = f64::from(1.0e-8_f32);
    let eps = match sp.real("linear system convergence tolerance") {
        Some(e) => (0.001 * e).min(default_eps),
        None => default_eps,
    };
    let defaults: [(&str, Value); 7] = [
        ("linear system solver", Value::Str("Iterative".into())),
        ("linear system max iterations", Value::Integer(vec![1000])),
        ("linear system iterative method", Value::Str("BiCGStabl".into())),
        ("linear system preconditioning", Value::Str("Ilu0".into())),
        ("linear system convergence tolerance", Value::real(eps)),
        ("linear system residual output", Value::Integer(vec![20])),
        ("linear system complex", Value::Logical(false)),
    ];
    for (k, v) in defaults {
        if !prefixed.iter().any(|p| p == k) {
            ns.insert(k, v);
        }
    }
    ns
}

/// The source `L` at a point from its nodal basis and derivatives.
pub(crate) type SourceAt<'a> = dyn Fn(&[f64], &[[f64; 3]]) -> [f64; 3] + 'a;

/// Keywords of the fixing potential that are not ported.
const REFUSED: &[&str] = &["single node projection bc", "jfix surface source save", "jfix rhs save"];

/// The partitioned-run parts of phase 2, from the solver framework.
pub(crate) struct JfixPar<'a> {
    /// `ParallelReduction(x, 2)`.
    pub max: &'a dyn Fn(f64) -> f64,
    /// `DefaultDirichletBCs` of the partitioned matrix
    /// (`CommunicateDirichletBCs`, then `EnforceDirichletConditions`).
    #[allow(clippy::type_complexity)]
    pub dirichlet: &'a dyn Fn(&mut CsrMatrix<f64>, &mut [f64], &[(u32, f64)], &ParamMap) -> Result<(), MagnetoError>,
    /// `SolveSystem` of the partitioned matrix with the `jfix:` keywords.
    #[allow(clippy::type_complexity)]
    pub solve: &'a dyn Fn(&ParamMap, &mut CsrMatrix<f64>, &mut [f64], &mut [f64]) -> Result<(), MagnetoError>,
}

/// The fixing potential of one steady solve.
pub(crate) struct Jfix {
    /// `Perm` of `Jfix` (mesh node to slot, [`NO_DOF`] outside).
    pub perm: Vec<u32>,
    a: CsrMatrix<f64>,
    /// `JfixRhs`.
    rhs: Vec<f64>,
    /// `JfixSurfacePerm`, 1-based (0 off the surface).
    surface_perm: Vec<u32>,
    /// `JfixSurfaceVec`, three components per surface node.
    surface_vec: Vec<f64>,
    /// The solved potential, per slot.
    pub values: Vec<f64>,
    /// The imaginary parts of a complex (harmonic) system: `AIMAG` of
    /// `JfixRhsC` and `JfixSurfaceVecC`, and `Jfix Im`.
    pub im: Option<JfixIm>,
    ns: ParamMap,
}

/// The imaginary half of `JfixRhsC`, `JfixSurfaceVecC` and the `Jfix Im`
/// variable (`ComplexSystem`, JfixPotentialSolver.F90:84, 163-170).
pub(crate) struct JfixIm {
    rhs: Vec<f64>,
    surface_vec: Vec<f64>,
    pub values: Vec<f64>,
}

/// Faces of a linear 3D element (corner nodes, 0-based), any order.
fn faces(code: u16) -> Result<&'static [&'static [usize]], MagnetoError> {
    Ok(match code {
        504 => &[&[0, 1, 2], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]],
        605 => &[&[0, 1, 2, 3], &[0, 1, 4], &[1, 2, 4], &[2, 3, 4], &[3, 0, 4]],
        706 => &[&[0, 1, 2], &[3, 4, 5], &[0, 1, 4, 3], &[2, 1, 4, 5], &[2, 0, 3, 5]],
        808 => &[&[0, 1, 2, 3], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]],
        _ => return Err(MagnetoError::unsupported(format!("Fix Input Current Density on element type {code}"))),
    })
}

/// `NormalVector(Element, Nodes)` of a linear boundary face at its default
/// point, up to orientation: only `|n . J|` is used (hybrid BCs, which use
/// its sign, are refused).
fn normal(code: u16, x: &[[f64; 3]]) -> Result<[f64; 3], MagnetoError> {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let (xu, xv) = match code {
        303 => (sub(x[1], x[0]), sub(x[2], x[0])),
        404 => {
            let mut xu = [0.0; 3];
            let mut xv = [0.0; 3];
            for c in 0..3 {
                xu[c] = (-x[0][c] + x[1][c] + x[2][c] - x[3][c]) / 4.0;
                xv[c] = (-x[0][c] - x[1][c] + x[2][c] + x[3][c]) / 4.0;
            }
            (xu, xv)
        }
        _ => return Err(MagnetoError::unsupported(format!("Fix Input Current Density with boundary element type {code}"))),
    };
    let n = [xu[1] * xv[2] - xu[2] * xv[1], xu[2] * xv[0] - xu[0] * xv[2], xu[0] * xv[1] - xu[1] * xv[0]];
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    Ok([n[0] / len, n[1] / len, n[2] / len])
}

impl Jfix {
    /// Phase 1 for the active bulk elements `active` of the solver section `sp`.
    /// `ndeg` is the size of the AV variable's `Perm` (nodes and edges),
    /// which `JfixPotentialSolver` gives its own `Perm`: `CreateMatrix`
    /// then keeps the element order even when every node is used.
    ///
    /// `interface` holds, in a partitioned run, the faces on the partition
    /// interface (`FaceInterface`), each as its sorted local nodes.
    pub(crate) fn setup(
        case: &Case,
        sp: &ParamMap,
        active: &[usize],
        ndeg: usize,
        interface: Option<&std::collections::HashSet<Vec<u32>>>,
    ) -> Result<Self, MagnetoError> {
        let ns = namespace(sp);
        for k in REFUSED {
            if matches!(ns.get(k), Some(v) if *v != Value::Logical(false)) {
                return Err(MagnetoError::unsupported(format!("Fix Input Current Density with '{k}'")));
            }
        }
        let mesh = &case.mesh;
        let mut is_active = vec![false; mesh.bulk.len()];
        for &e in active {
            is_active[e] = true;
        }
        let opts = PermOptions {
            // `CreateMatrix(..., OptimizeBW = .TRUE., ...)`: not the keyword.
            optimize_bandwidth: true,
            use_optimized_always: ns.logical("optimize bandwidth use always").unwrap_or(false),
        };
        let act = |e: ElemId| is_active.get(e.0 as usize).copied().unwrap_or(false);
        let (p, _) = build_perm_with_ndeg(mesh, &act, opts, ndeg);
        let mut a = create_matrix(mesh, &act, &p, 1);
        let perm = p.perm;
        let n = a.nrows;

        // `JfixBulkAssembly`: the nodal Laplacian.
        let mut status = MetricStatus::default();
        let mut be = elmer_core::BasisEval::default();
        for &e in active {
            let el = &mesh.bulk[e];
            let nn = el.nodes.len();
            let def = elmer_fe::element_type(el.code).map_err(|err| MagnetoError::Input(err.to_string()))?;
            let rule = gauss_points(ElementType(el.code), None).map_err(|err| MagnetoError::Input(err.to_string()))?;
            let (xyz, _) = geometry(case, &el.nodes);
            let mut stiff = vec![0.0; nn * nn];
            for t in 0..rule.len() {
                elmer_fe::info::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], 3, &mut status, &mut be)
                    .map_err(|err| MagnetoError::Input(err.to_string()))?;
                let weight = rule.s[t] * be.det_j;
                let d = &be.dbasis_dx;
                for p in 0..nn {
                    for q in 0..nn {
                        stiff[p * nn + q] += weight * (d[q][0] * d[p][0] + d[q][1] * d[p][1] + d[q][2] * d[p][2]);
                    }
                }
            }
            let dofs: Vec<u32> = el.nodes.iter().map(|&i| perm[i as usize]).collect();
            for (p, &r) in dofs.iter().enumerate() {
                let r = r as usize;
                let (lo, hi) = (a.row_ptr[r], a.row_ptr[r + 1]);
                for (q, &c) in dofs.iter().enumerate() {
                    let k = lo + a.col_idx[lo..hi].binary_search(&c).map_err(|_| MagnetoError::Input("Jfix pattern".into()))?;
                    a.values[k] += stiff[p * nn + q];
                }
            }
        }

        // `MarkOuterNodes`: the nodes of faces with exactly one parent all
        // of whose nodes are in the system, kept only on boundary elements
        // unless `Jfix without boundaries`. A partition interface face is
        // skipped (Utils.F90:686-689).
        let mut face_parents: std::collections::HashMap<Vec<u32>, usize> = std::collections::HashMap::new();
        let mut face_list: Vec<Vec<u32>> = Vec::new();
        for el in &mesh.bulk {
            let in_system = el.nodes.iter().all(|&i| perm[i as usize] != NO_DOF);
            for f in faces(el.code)? {
                let mut key: Vec<u32> = f.iter().map(|&l| el.nodes[l]).collect();
                key.sort_unstable();
                let count = face_parents.entry(key.clone()).or_insert_with(|| {
                    face_list.push(key);
                    0
                });
                if in_system {
                    *count += 1;
                }
            }
        }
        let mut surface = vec![false; mesh.nodes.len()];
        for key in &face_list {
            if interface.is_some_and(|f| f.contains(key)) {
                continue;
            }
            if face_parents[key] == 1 {
                for &i in key {
                    surface[i as usize] = true;
                }
            }
        }
        if ns.logical("jfix without boundaries") != Some(true) {
            let mut bc_node = vec![false; mesh.nodes.len()];
            for b in &mesh.boundary {
                for &i in &b.nodes {
                    bc_node[i as usize] = true;
                }
            }
            for (s, b) in surface.iter_mut().zip(bc_node) {
                *s = *s && b;
            }
        }
        let mut surface_perm = vec![0u32; mesh.nodes.len()];
        let mut snodes = 0u32;
        for (i, s) in surface.iter().enumerate() {
            if *s {
                snodes += 1;
                surface_perm[i] = snodes;
            }
        }
        Ok(Jfix {
            perm,
            a,
            rhs: vec![0.0; n],
            surface_perm,
            surface_vec: vec![0.0; 3 * snodes as usize],
            values: vec![0.0; n],
            im: None,
            ns,
        })
    }

    /// The initial guess of the solve: `Jfix` is a mesh variable created on
    /// the first call only (JfixPotentialSolver.F90:92, 148-153), so a later
    /// time step starts from the last potential. Ignored when `perm` is not
    /// this system's.
    pub(crate) fn start_from(&mut self, perm: &[u32], values: &[f64]) {
        if perm == self.perm.as_slice() && values.len() == self.values.len() {
            self.values.copy_from_slice(values);
        }
    }

    /// `ComplexSystem` (`dofs == 2`): the complex `JfixRhsC` and
    /// `JfixSurfaceVecC` and the second variable `Jfix Im`
    /// (JfixPotentialSolver.F90:163-170, 214-215).
    pub(crate) fn complex(mut self) -> Self {
        self.im = Some(JfixIm {
            rhs: vec![0.0; self.rhs.len()],
            surface_vec: vec![0.0; self.surface_vec.len()],
            values: vec![0.0; self.values.len()],
        });
        self
    }

    /// The imaginary parts of one element's `JFixFORCE` and `JFixVec`
    /// (WhitneyAVHarmonicSolver.F90:570-577), the real ones going through
    /// [`Jfix::add_local`].
    pub(crate) fn add_local_im(&mut self, nodes: &[u32], force: &[f64], vec: &[[f64; 3]]) {
        let Some(im) = self.im.as_mut() else { return };
        for (i, &node) in nodes.iter().enumerate() {
            let k = self.perm[node as usize];
            if k != NO_DOF {
                im.rhs[k as usize] += force[i];
            }
            let j = self.surface_perm[node as usize];
            if j > 0 {
                let j = 3 * (j as usize - 1);
                for c in 0..3 {
                    im.surface_vec[j + c] += vec[i][c];
                }
            }
        }
    }

    /// `JVec` of surface slot `k2` (1-based): `JfixSurfaceVec`, or
    /// `ABS( JfixSurfaceVecC )` componentwise for a complex system
    /// (JfixPotentialSolver.F90:506-510).
    fn surface_j(&self, k2: usize) -> [f64; 3] {
        let j = 3 * (k2 - 1);
        let re = &self.surface_vec[j..j + 3];
        match &self.im {
            Some(im) => {
                let v = &im.surface_vec[j..j + 3];
                [re[0].hypot(v[0]), re[1].hypot(v[1]), re[2].hypot(v[2])]
            }
            None => [re[0], re[1], re[2]],
        }
    }

    /// `JFixFORCE` and `JFixVec` of one element (`nodes`, coordinates `xyz`,
    /// global node numbers `gindex`) with source `l_of(basis, dbasis)` at
    /// each integration point of the AV assembly, added to `JfixRhs` and
    /// `JfixSurfaceVec`.
    pub(crate) fn add_element(
        &mut self,
        code: u16,
        nodes: &[u32],
        xyz: &[[f64; 3]],
        gindex: &[i64],
        l_of: &SourceAt<'_>,
    ) -> Result<(), MagnetoError> {
        let n = nodes.len();
        let rule = edge_rule(code)?;
        let mut status = MetricStatus::default();
        let mut force = vec![0.0; n];
        let mut vec = vec![[0.0; 3]; n];
        for t in 0..rule.len() {
            let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
            let l = l_of(&pt.basis[..n], &pt.dbasis[..n]);
            let s = rule.s[t];
            for i in 0..n {
                let d = pt.dbasis[i];
                force[i] += (l[0] * d[0] + l[1] * d[1] + l[2] * d[2]) * pt.det_j * s;
                for c in 0..3 {
                    vec[i][c] += l[c] * pt.basis[i] * pt.det_j * s;
                }
            }
        }
        self.add_local(nodes, &force, &vec);
        Ok(())
    }

    /// The scatter of one element's `JFixFORCE` (into `JfixRhs`) and
    /// `JFixVec` (into `JfixSurfaceVec`), WhitneyAVSolver.F90:1003-1010;
    /// the Piola assembly ([`crate::piola`]) computes them at its own points.
    pub(crate) fn add_local(&mut self, nodes: &[u32], force: &[f64], vec: &[[f64; 3]]) {
        for (i, &node) in nodes.iter().enumerate() {
            let k = self.perm[node as usize];
            if k != NO_DOF {
                self.rhs[k as usize] += force[i];
            }
            let j = self.surface_perm[node as usize];
            if j > 0 {
                let j = 3 * (j as usize - 1);
                for c in 0..3 {
                    self.surface_vec[j + c] += vec[i][c];
                }
            }
        }
    }

    /// `JFixRhs = JfixRhs + Var % Values` of `g fix` (`Precomputed Fixing
    /// Term`, WhitneyAVSolver.F90:1027-1031), whose `perm` (node to slot)
    /// Elmer takes to be that of `Jfix`: both number the nodes of the same
    /// elements with `OptimizeBandwidth`. The values are added node by node,
    /// which is that sum when the two agree; `g fix` on other nodes is
    /// refused.
    pub(crate) fn add_precomputed(&mut self, perm: &[u32], values: &[f64]) -> Result<(), MagnetoError> {
        let nodes = self.surface_perm.len();
        let beyond = |p: &[u32]| p.get(nodes..).is_some_and(|r| r.iter().any(|&k| k != NO_DOF));
        if perm.len() < nodes || beyond(perm) || beyond(&self.perm) {
            return Err(MagnetoError::unsupported("a 'g fix' with another Perm than Jfix"));
        }
        for (&k, &f) in self.perm[..nodes].iter().zip(perm) {
            if (k == NO_DOF) != (f == NO_DOF) {
                return Err(MagnetoError::unsupported("a 'g fix' on other nodes than Jfix"));
            }
            if k != NO_DOF {
                let v = values.get(f as usize).ok_or_else(|| MagnetoError::Input("g fix shorter than its Perm".into()))?;
                self.rhs[k as usize] += v;
            }
        }
        Ok(())
    }

    /// Phase 2: `JfixBCs`, the Dirichlet conditions and the solve.
    pub(crate) fn solve(&mut self, case: &Case, par: Option<&JfixPar<'_>>) -> Result<(), MagnetoError> {
        let ns = &self.ns;
        let mesh = &case.mesh;
        let neu = ns.logical("jfix neumann bcs").unwrap_or(false);
        let dir = ns.logical("jfix dirichlet bcs").unwrap_or(false);
        let hybrid = ns.logical("jfix hybrid bcs").unwrap_or(false);
        let (mut auto, mut found) = match ns.logical("jfix automated bcs") {
            Some(b) => (b, true),
            None => (false, false),
        };
        if !found {
            if let Some(b) = ns.logical("automated source projection bcs") {
                auto = b;
                found = true;
            }
        }
        let mut stat_curr = false;
        if found {
            stat_curr = !auto;
        } else if !(neu || dir || hybrid) {
            auto = true;
        }
        if hybrid && !dir {
            // The sign of `J . n` needs `NormalVector(..., Check=.TRUE.)`'s
            // outward orientation, which `normal` does not give.
            return Err(MagnetoError::unsupported("Jfix Hybrid BCs"));
        }
        if par.is_some() && !dir && (neu || stat_curr || hybrid) {
            return Err(MagnetoError::unsupported(
                "Jfix Neumann, hybrid or Stat Current style BCs in parallel (CommunicateParallelSystemTag)",
            ));
        }
        for bc in case.bcs.iter().flatten() {
            if bc.get("jfix").is_some() || bc.get("jfix condition").is_some() {
                return Err(MagnetoError::unsupported("a 'Jfix' boundary condition"));
            }
        }

        let mut fixed: Vec<u32> = Vec::new();
        let mut zero = vec![false; self.rhs.len()];
        if dir {
            for j in 0..mesh.nodes.len() {
                let (k1, k2) = (self.perm[j], self.surface_perm[j]);
                if k1 != NO_DOF && k2 != 0 {
                    fixed.push(k1);
                }
            }
        } else {
            if neu {
                for j in 0..mesh.nodes.len() {
                    let (k1, k2) = (self.perm[j], self.surface_perm[j]);
                    if k1 != NO_DOF && k2 != 0 {
                        zero[k1 as usize] = true;
                    }
                }
            }
            let on_surface = |nodes: &[u32]| {
                nodes.iter().all(|&i| self.perm[i as usize] != NO_DOF) && nodes.iter().all(|&i| self.surface_perm[i as usize] != 0)
            };
            if stat_curr {
                for b in &mesh.boundary {
                    if (b.code / 100) < 3 || !on_surface(&b.nodes) {
                        continue;
                    }
                    if let Some(bc) = case.bc(b.constraint) {
                        let doit = bc.logical("jfix neumann bc").unwrap_or_else(|| has_prefix(bc, "current density"));
                        if doit {
                            for &i in &b.nodes {
                                zero[self.perm[i as usize] as usize] = true;
                            }
                        }
                    }
                }
            }
            if auto || hybrid {
                let nrm_eps = ns.real("jfix norm eps").unwrap_or(0.5);
                let jrel = ns.real("jfix relative eps").unwrap_or(f64::from(1.0e-6_f32));
                let jabs = ns.real("jfix absolute eps").unwrap_or(f64::EPSILON);
                // `MAXVAL( ABS( JfixSurfaceVec(C) ) )`, then
                // `ParallelReduction( MaxJVec, 2 )`.
                let mut max_j = match &self.im {
                    Some(im) => self.surface_vec.iter().zip(&im.surface_vec).fold(0.0f64, |m, (r, i)| m.max(r.hypot(*i))),
                    None => self.surface_vec.iter().fold(0.0f64, |m, v| m.max(v.abs())),
                };
                if let Some(par) = par {
                    max_j = (par.max)(max_j);
                }
                let jeps = jabs.max(jrel * max_j);
                for b in &mesh.boundary {
                    if (b.code / 100) < 3 || !on_surface(&b.nodes) {
                        continue;
                    }
                    let (xyz, _) = geometry(case, &b.nodes);
                    let nrm = normal(b.code, &xyz)?;
                    for &i in &b.nodes {
                        let k1 = self.perm[i as usize];
                        let k2 = self.surface_perm[i as usize] as usize;
                        let jv = self.surface_j(k2);
                        let jlen = (jv[0] * jv[0] + jv[1] * jv[1] + jv[2] * jv[2]).sqrt();
                        if jlen < jeps {
                            continue;
                        }
                        let jnrm = nrm[0] * jv[0] + nrm[1] * jv[1] + nrm[2] * jv[2];
                        if hybrid && jnrm < 0.0 {
                            zero[k1 as usize] = true;
                        } else if jnrm.abs() / jlen > nrm_eps {
                            fixed.push(k1);
                        }
                    }
                }
            }
            if neu || stat_curr || hybrid {
                for (r, z) in self.rhs.iter_mut().zip(&zero) {
                    if *z {
                        *r = 0.0;
                    }
                }
                if let Some(im) = self.im.as_mut() {
                    for (r, z) in im.rhs.iter_mut().zip(&zero) {
                        if *z {
                            *r = 0.0;
                        }
                    }
                }
            }
        }

        fixed.sort_unstable();
        fixed.dedup();
        let list: Vec<(u32, f64)> = fixed.iter().map(|&k| (k, 0.0)).collect();
        // `A % Symmetric` is the Jfix matrix's own flag, `.FALSE.` from
        // `CreateMatrix` (GeneralUtils.F90:2222): `Linear System Symmetric`
        // is only ever set on `Solver % Matrix` (MainUtils.F90:2685). So the
        // Dirichlet columns stay in the other rows
        // (BoundaryConditionUtils.F90:3353).
        let mut dir_params = ns.clone();
        dir_params.insert("linear system symmetric", Value::Logical(false));
        let mode = elmer_solver::assembly::dirichlet_mode(&dir_params)?;
        // A complex system solves the same matrix for `REAL( JfixRhsC )`
        // and then `AIMAG( JfixRhsC )`, zero on the constrained rows
        // (JfixPotentialSolver.F90:259-280).
        // Each solve starts from the variable as it stands (`jfixpot %
        // Values`, :268), zeros unless [`Jfix::start_from`] gave a previous one.
        let solve_one = |rhs: &[f64], x0: &[f64]| -> Result<Vec<f64>, MagnetoError> {
            let mut a = self.a.clone();
            let mut rhs = rhs.to_vec();
            let mut x = x0.to_vec();
            if let Some(par) = par {
                (par.dirichlet)(&mut a, &mut rhs, &list, &dir_params)?;
                (par.solve)(ns, &mut a, &mut rhs, &mut x)?;
            } else {
                elmer_assembly::apply_dirichlet(&mut a, &mut rhs, &list, mode)?;
                crate::steady::solve_linear(ns, &mut a, &mut rhs, &mut x)?;
            }
            Ok(x)
        };
        let x = solve_one(&self.rhs, &self.values)?;
        let x_im = match &self.im {
            Some(im) => Some(solve_one(&im.rhs, &im.values)?),
            None => None,
        };
        self.values = x;
        if let (Some(im), Some(x)) = (self.im.as_mut(), x_im) {
            im.values = x;
        }
        Ok(())
    }

    /// `LocalFixMatrix`: the AV right-hand side of one element,
    /// `(-grad Jfix, eta_i)` for its `ne` edge functions; `None` when the
    /// potential vanishes on the element.
    pub(crate) fn fix_force(
        &self,
        code: u16,
        nodes: &[u32],
        xyz: &[[f64; 3]],
        gindex: &[i64],
        ne: usize,
    ) -> Result<Option<Vec<f64>>, MagnetoError> {
        let Some(pot) = self.nodal_potential(nodes) else {
            return Ok(None);
        };
        Self::fix_force_of(&pot, code, xyz, gindex, ne).map(Some)
    }

    /// The imaginary part of `LocalFixMatrixC` (WhitneyAVHarmonicSolver.F90:
    /// 1620-1670), `(-grad Jfix Im, eta_i)`, the real part being
    /// [`Jfix::fix_force`] (the complex product with the real basis splits
    /// into the two parts exactly); `None` when `Jfix Im` vanishes on the
    /// element (adding zeros changes nothing).
    pub(crate) fn fix_force_im(
        &self,
        code: u16,
        nodes: &[u32],
        xyz: &[[f64; 3]],
        gindex: &[i64],
        ne: usize,
    ) -> Result<Option<Vec<f64>>, MagnetoError> {
        let Some(im) = &self.im else { return Ok(None) };
        let Some(pot) = Self::potential_of(&self.perm, &im.values, nodes) else {
            return Ok(None);
        };
        Self::fix_force_of(&pot, code, xyz, gindex, ne).map(Some)
    }

    fn fix_force_of(pot: &[f64], code: u16, xyz: &[[f64; 3]], gindex: &[i64], ne: usize) -> Result<Vec<f64>, MagnetoError> {
        let n = pot.len();
        let rule = edge_rule(code)?;
        let mut status = MetricStatus::default();
        let mut force = vec![0.0; ne];
        for t in 0..rule.len() {
            let pt = eval_point(code, xyz, gindex, [rule.u[t], rule.v[t], rule.w[t]], &mut status)?;
            let mut l = [0.0; 3];
            for (c, lc) in l.iter_mut().enumerate() {
                for i in 0..n {
                    *lc += -pot[i] * pt.dbasis[i][c];
                }
            }
            for (i, f) in force.iter_mut().enumerate() {
                let w = pt.w[i];
                *f += (l[0] * w[0] + l[1] * w[1] + l[2] * w[2]) * pt.det_j * rule.s[t];
            }
        }
        Ok(force)
    }

    /// The fixing potential's matrix (its pattern, for the partitioned
    /// numbering).
    pub(crate) fn matrix(&self) -> &CsrMatrix<f64> {
        &self.a
    }

    /// `JFixPot(1:n)` of an element's nodes (0 off the potential's
    /// permutation); `None` when `SUM(ABS(JFixPot)) < TINY(DetJ)`, which
    /// leaves `LocalFixMatrix` without a force.
    pub(crate) fn nodal_potential(&self, nodes: &[u32]) -> Option<Vec<f64>> {
        Self::potential_of(&self.perm, &self.values, nodes)
    }

    fn potential_of(perm: &[u32], values: &[f64], nodes: &[u32]) -> Option<Vec<f64>> {
        let pot: Vec<f64> = nodes
            .iter()
            .map(|&i| {
                let k = perm[i as usize];
                if k == NO_DOF {
                    0.0
                } else {
                    values[k as usize]
                }
            })
            .collect();
        (pot.iter().map(|v| v.abs()).sum::<f64>() >= f64::MIN_POSITIVE).then_some(pot)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Jfix {
        Jfix {
            // Nodes 0 and 2 in the potential's system, node 1 outside.
            perm: vec![1, NO_DOF, 0],
            a: CsrMatrix { nrows: 2, ncols: 2, row_ptr: vec![0, 0, 0], col_idx: vec![], values: vec![], diag: None },
            rhs: vec![0.0; 2],
            // Node 2 alone on the outer surface.
            surface_perm: vec![0, 0, 1],
            surface_vec: vec![0.0; 3],
            values: vec![0.0; 2],
            im: None,
            ns: ParamMap::default(),
        }
    }

    /// `JfixRhs(Perm(nodes)) += JFixFORCE`, `JfixSurfaceVec` of the surface
    /// nodes `+= JFixVec`; a node off the permutation adds nothing.
    #[test]
    fn add_local_scatters_force_and_surface_vector() {
        let mut f = fixture();
        f.add_local(&[0, 1, 2], &[1.0, 2.0, 3.0], &[[1.0, 1.0, 1.0], [2.0, 2.0, 2.0], [0.5, -0.5, 4.0]]);
        f.add_local(&[2], &[10.0], &[[1.0, 0.0, 0.0]]);
        assert_eq!(f.rhs, vec![13.0, 1.0]);
        assert_eq!(f.surface_vec, vec![1.5, -0.5, 4.0]);
    }

    /// A previous potential is the initial guess only on the same `Perm`.
    #[test]
    fn start_from_takes_a_potential_of_the_same_perm() {
        let mut f = fixture();
        f.start_from(&[0, NO_DOF, 1], &[5.0, 6.0]);
        assert_eq!(f.values, vec![0.0, 0.0]);
        f.start_from(&[1, NO_DOF, 0], &[5.0, 6.0]);
        assert_eq!(f.values, vec![5.0, 6.0]);
    }

    /// `JFixPot(1:n)` through the permutation, 0 off it, and no force at
    /// all when it vanishes on the element.
    #[test]
    fn nodal_potential_is_none_where_the_potential_vanishes() {
        let mut f = fixture();
        assert_eq!(f.nodal_potential(&[0, 1, 2]), None);
        f.values = vec![0.25, -2.0];
        assert_eq!(f.nodal_potential(&[0, 1, 2]), Some(vec![-2.0, 0.0, 0.25]));
        assert_eq!(f.nodal_potential(&[1]), None);
    }
}
