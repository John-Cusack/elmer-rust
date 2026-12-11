//! `Linear System FCT`: flux corrected transport at the matrix level
//! (Kuzmin's algebraic FCT). `DefaultFinishAssembly` turns the assembled
//! matrix into its low-order form (`CRS_FCTLowOrder`, CRSMatrix.F90:3205)
//! before the global time terms, which then take the lumped mass
//! (`NewmarkBeta_CRS`); `DefaultSolve` limits and adds the antidiffusive
//! correction to the low-order solution (`FCT_Correction`,
//! SolveCore.F90:7520). One dof, serial.

use elmer_core::{CsrMatrix, ParamMap, Params, Value};

use crate::error::SolverError;
use crate::solver::SolverCtx;

/// What `CRS_FCTLowOrder` keeps on the matrix for `FCT_Correction`.
#[derive(Clone, Debug)]
pub(crate) struct FctData {
    /// `A % FCT_D`: the artificial diffusion added to the matrix.
    pub fct_d: Vec<f64>,
    /// `A % BulkValues`: the assembled matrix before the low-order change.
    pub bulk_values: Vec<f64>,
    /// `A % MassValues` at the same point: Elmer's Dirichlet conditions
    /// leave the mass rows alone outside eigen and harmonic analysis (the
    /// `isMass` of `CRS_ZeroRow`), which the Rust Dirichlet pass does not.
    pub mass: Vec<f64>,
    /// `A % MassValuesLumped`: the row sums of the mass matrix.
    pub lumped: Vec<f64>,
}

/// Whether the solver section asks for FCT.
pub(crate) fn active(p: &ParamMap) -> bool {
    p.logical("linear system fct") == Some(true)
}

/// `CRS_FCTLowOrder( A )` (CRSMatrix.F90:3205-3346) for `DefaultFinishAssembly`
/// (DefUtils.F90:7988-7995): for each symmetric pair of entries between
/// nodes of the active elements, `Dij = MIN(-Aij, -Aji, 0)` (`Positive`
/// is always true) added at `(i,j)`, `(j,i)` and subtracted on both
/// diagonals; `BulkValues` keeps the matrix before, and `MassValuesLumped`
/// becomes the mass matrix row sums.
pub(crate) fn low_order(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "CRS_FCTLowOrder";
    let slot_ix = ctx.slot;
    let id = ctx.sim.slots[slot_ix]
        .variable
        .ok_or_else(|| SolverError::fatal("DefaultFinishAssembly", "solver has no variable"))?;
    let var = ctx.sim.vars.by_id(id);
    if var.dofs != 1 {
        return Err(SolverError::fatal("DefaultFinishAssembly", "FCT scheme implemented only for one dof"));
    }
    if ctx.comm.size() > 1 {
        return Err(SolverError::Unsupported("Linear System FCT in parallel (HaloValues)".into()));
    }
    ctx.info(CALLER, "Making low order FCT correction to matrix", 5);
    let perm = var.perm.clone();
    let sys = ctx.sim.slots[slot_ix]
        .system
        .as_ref()
        .ok_or_else(|| SolverError::fatal(CALLER, "call default_initialize first"))?;
    let n = sys.matrix.nrows;
    let mut active = vec![false; n];
    for e in ctx.active_elements().collect::<Vec<_>>() {
        for &k in ctx.mesh.element(e).nodes {
            let r = match &perm {
                Some(p) => p.get(k as usize).copied().unwrap_or(elmer_core::NO_DOF),
                None => k,
            };
            if r != elmer_core::NO_DOF {
                if let Some(a) = active.get_mut(r as usize) {
                    *a = true;
                }
            }
        }
    }
    let sys = ctx.sim.slots[slot_ix].system.as_mut().expect("checked above");
    if sys.mass.is_none() {
        return Err(SolverError::fatal(CALLER, "the FCT lumped mass needs the global mass matrix"));
    }
    let a = &mut sys.matrix;
    let diag = match &a.diag {
        Some(d) => d.clone(),
        None => elmer_sparse::ops::find_diag(a),
    };
    if diag.contains(&elmer_sparse::ops::NO_DIAG) {
        return Err(SolverError::fatal(CALLER, "a matrix row without a diagonal entry"));
    }
    let mut fct_d = vec![0.0; a.values.len()];
    let bulk_values = a.values.clone();
    let mut pcount = 0usize;
    for i in 0..n {
        if !active[i] {
            continue;
        }
        if a.values[diag[i]] > 0.0 {
            pcount += 1;
        }
        for k in a.row_ptr[i]..a.row_ptr[i + 1] {
            let j = a.col_idx[k] as usize;
            if !active[j] || i >= j {
                continue;
            }
            let Some(k2) = (a.row_ptr[j]..a.row_ptr[j + 1]).find(|&k2| a.col_idx[k2] as usize == i) else {
                return Err(SolverError::fatal(CALLER, "Entry not found, matrix topology not symmetric!?"));
            };
            let (aij, aji) = (a.values[k], a.values[k2]);
            // Formula (30) of Kuzmin's paper, Elmer's sign: MIN(-Aij,-Aji,0).
            let dij = (-aij).min(-aji).min(0.0);
            if dij.abs() > 0.0 {
                fct_d[k] += dij;
                fct_d[k2] += dij;
                fct_d[diag[i]] -= dij;
                fct_d[diag[j]] -= dij;
            }
        }
    }
    ctx.info(
        CALLER,
        &format!("Positive diagonals {pcount} (out of {n})"),
        8,
    );
    let sys = ctx.sim.slots[slot_ix].system.as_mut().expect("checked above");
    for (v, d) in sys.matrix.values.iter_mut().zip(&fct_d) {
        *v += d;
    }
    let mass = sys.mass.as_ref().expect("checked above");
    let lumped: Vec<f64> = (0..n)
        .map(|i| {
            let mut msum = 0.0;
            for v in &mass.values[mass.row_ptr[i]..mass.row_ptr[i + 1]] {
                msum += v;
            }
            msum
        })
        .collect();
    let mass = mass.values.clone();
    ctx.info(CALLER, "Creating lumped mass matrix", 10);
    ctx.sim.slots[slot_ix].fct = Some(FctData { fct_d, bulk_values, mass, lumped });
    Ok(())
}

/// `SolveLinearSystem( A, ku, udot, Norm, 1, Solver )` with `A % Values
/// => M_C` (SolveCore.F90:7735-7741), from `udot = 0`. `M_C` is `A %
/// MassValues` itself, so the diagonal `ScaleLinearSystem`
/// (MatrixScaling.F90) scales it twice by `Diag(i) * Diag(j)`, once as
/// `Values` and once as `MassValues`, while the right-hand side and the
/// solution are scaled once; `BackScaleLinearSystem` divides it twice
/// again. The solve itself is the section's linear solver on that system,
/// unscaled. Only the default diagonal scaling (or none) is ported.
fn mass_solve(
    ctx: &mut SolverCtx<'_>,
    ps: &ParamMap,
    mc: &mut CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
) -> Result<(), SolverError> {
    const CALLER: &str = "FCT_Correction";
    let n = mc.nrows;
    let scale = ps.logical("linear system skip scaling") != Some(true) && ps.logical("linear system scaling").unwrap_or(true);
    let method = if ps.logical("linear system row equilibration") == Some(true) {
        "row equilibration".to_string()
    } else {
        ps.string("linear system scaling method").map_or("diagonal".to_string(), elmer_core::normalize_key)
    };
    if scale && method != "diagonal" && method != "none" {
        return Err(SolverError::Unsupported(format!("Linear System FCT with Linear System Scaling Method = {method}")));
    }
    let bnorm = b.iter().map(|v| v * v).sum::<f64>().sqrt();
    if bnorm <= f64::MIN_POSITIVE && ps.logical("skip zero rhs test") != Some(true) {
        // SolveLinearSystem's trivially zero branch also zeroes the solver
        // variable's norm and advances `nonlin iter`.
        return Err(SolverError::Unsupported("Linear System FCT with a zero time derivative right-hand side".into()));
    }
    let mut p = ps.clone();
    if !(scale && method == "diagonal") {
        return crate::solver::solve_other_matrix(
            &ctx.sim.backends.linear,
            &ctx.sim.model.simulation,
            &p,
            mc,
            b,
            x,
            None,
            ctx.log,
            ctx.comm,
        )
        .map(|_| ());
    }
    // ScaleLinearSystemDiagonal.
    let diag_pos = match &mc.diag {
        Some(d) => d.clone(),
        None => elmer_sparse::ops::find_diag(mc),
    };
    let mut d: Vec<f64> = (0..n)
        .map(|i| if diag_pos[i] != elmer_sparse::ops::NO_DIAG { mc.values[diag_pos[i]] } else { 0.0 })
        .collect();
    if d.iter().any(|v| v.abs() <= f64::MIN_POSITIVE) {
        for i in 0..n {
            if d[i].abs() <= f64::MIN_POSITIVE {
                d[i] = mc.values[mc.row_ptr[i]..mc.row_ptr[i + 1]].iter().map(|v| v.abs()).sum();
            }
        }
    }
    for v in d.iter_mut() {
        *v = if v.abs() > f64::MIN_POSITIVE { 1.0 / v.abs().sqrt() } else { 1.0 };
    }
    for _ in 0..2 {
        for i in 0..n {
            for k in mc.row_ptr[i]..mc.row_ptr[i + 1] {
                mc.values[k] *= d[i] * d[mc.col_idx[k] as usize];
            }
        }
    }
    for (bi, di) in b.iter_mut().zip(&d) {
        *bi *= di;
    }
    let mut rhs_scaling = 1.0;
    let bn = b.iter().map(|v| v * v).sum::<f64>().sqrt();
    if bn >= f64::MIN_POSITIVE.sqrt() {
        rhs_scaling = bn;
        for bi in b.iter_mut() {
            *bi /= bn;
        }
    }
    for (xi, di) in x.iter_mut().zip(&d) {
        *xi /= di * rhs_scaling;
    }
    p.insert("linear system scaling", Value::Logical(false));
    p.insert("skip zero rhs test", Value::Logical(true));
    let converged = crate::solver::solve_other_matrix(
        &ctx.sim.backends.linear,
        &ctx.sim.model.simulation,
        &p,
        mc,
        b,
        x,
        None,
        ctx.log,
        ctx.comm,
    );
    // BackScaleLinearSystemDiagonal, `Values` then `MassValues`.
    for (xi, di) in x.iter_mut().zip(&d) {
        *xi = *xi * di * rhs_scaling;
    }
    for _ in 0..2 {
        for i in 0..n {
            for k in mc.row_ptr[i]..mc.row_ptr[i + 1] {
                mc.values[k] /= d[i] * d[mc.col_idx[k] as usize];
            }
        }
    }
    converged.map(|_| ()).map_err(|e| match e {
        SolverError::Unsupported(m) => SolverError::Unsupported(format!("{CALLER}: {m}")),
        e => e,
    })
}

/// The lumped mass of the last `CRS_FCTLowOrder`, for the global time terms.
pub(crate) fn lumped(ctx: &SolverCtx<'_>) -> Option<Vec<f64>> {
    ctx.sim.slots[ctx.slot].fct.as_ref().map(|f| f.lumped.clone())
}

/// `FCT_Correction( Solver )` (SolveCore.F90:7520-7909), serial: the nodal
/// time derivatives `M_C udot = K ulow` (`K` the matrix before the low-order
/// change) solved in the `fct:` namespace from `udot = 0`; the raw
/// antidiffusive fluxes `f_ij = -(m_ij (udot_i - udot_j) + d_ij (u_i -
/// u_j))`, prelimited where they point down the gradient; Zalesak's nodal
/// factors from the sums `pp`, `pm` and the increments `qp`, `qm`; and
/// `u += CorrCoeff * sum_j c_ij f_ij / M_L(i)` unless `FCT Correction
/// Skip`. The auxiliary fields (`<var> fctku`, `fctudot`, ...) are not
/// created: they are not output unless `FCT Correction Save`, which is
/// refused.
pub(crate) fn correction(ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
    const CALLER: &str = "FCT_Correction";
    let p = ctx.params().clone();
    let skip = p.logical("fct correction skip") == Some(true);
    if p.logical("fct correction save") == Some(true) {
        return Err(SolverError::Unsupported("FCT Correction Save (the FCT fields as output)".into()));
    }
    if skip {
        ctx.info(CALLER, "Skipping the computation of FCT correction", 5);
    }
    ctx.info(CALLER, "Computing corrector for the low order solution", 5);
    let slot_ix = ctx.slot;
    let Some(fct) = ctx.sim.slots[slot_ix].fct.take() else {
        return Err(SolverError::fatal(CALLER, "no low order matrix (CRS_FCTLowOrder) for this solve"));
    };
    let id = ctx.sim.slots[slot_ix]
        .variable
        .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
    let pattern = {
        let sys = ctx.sim.slots[slot_ix]
            .system
            .as_ref()
            .ok_or_else(|| SolverError::fatal(CALLER, "call default_initialize first"))?;
        CsrMatrix { values: Vec::new(), ..sys.matrix.clone() }
    };
    let (rows, cols) = (&pattern.row_ptr, &pattern.col_idx);
    let n = pattern.nrows;
    let u = ctx.sim.vars.by_id(id).values.clone();
    if u.len() != n || fct.bulk_values.len() != cols.len() || fct.mass.len() != cols.len() {
        return Err(SolverError::fatal(CALLER, "the low order matrix does not fit the system"));
    }

    // 1) M_C udot = K ulow.
    ctx.info(CALLER, "Compute nodal time derivatives", 10);
    let mut ku: Vec<f64> = (0..n)
        .map(|i| {
            let mut rsum = 0.0;
            for k in rows[i]..rows[i + 1] {
                rsum += fct.bulk_values[k] * u[cols[k] as usize];
            }
            rsum
        })
        .collect();
    // ListPushNameSpace('fct:'), with `fct: Skip Compute Nonlinear Change`
    // (this solve computes no change either way).
    let mut ps = p.clone();
    for (k, v) in &p.0 {
        if let Some(key) = k.strip_prefix("fct:") {
            ps.0.insert(key.trim_start().to_string(), v.clone());
        }
    }
    ps.insert("skip compute nonlinear change", Value::Logical(true));
    let mut mc = CsrMatrix { values: fct.mass, ..pattern.clone() };
    let mut udot = vec![0.0; n];
    mass_solve(ctx, &ps, &mut mc, &mut ku, &mut udot)?;
    // The mass matrix as the solve left it (scaled and scaled back).
    let mmc = mc.values;
    let fct_d = &fct.fct_d;
    let m_l = &fct.lumped;

    // 2) Zalesak's limiter.
    ctx.info(CALLER, "Compute correction factors", 10);
    let flux = |k: usize, i: usize, j: usize| -(mmc[k] * (udot[i] - udot[j]) + fct_d[k] * (u[i] - u[j]));
    let (mut pp, mut pm, mut qp, mut qm) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        for (k, &cj) in cols.iter().enumerate().take(rows[i + 1]).skip(rows[i]) {
            let j = cj as usize;
            let f_ij = flux(k, i, j);
            let du = u[j] - u[i];
            // Prelimiting: the flux and du of the same sign.
            if f_ij * du < f64::MIN_POSITIVE {
                pp[i] += f64::max(0.0, f_ij);
                pm[i] += f64::min(0.0, f_ij);
            }
            qp[i] = f64::max(qp[i], du);
            qm[i] = f64::min(qm[i], du);
        }
    }
    let corr_coeff = ctx.creal(&p, "fct correction coefficient")?.unwrap_or(1.0);
    let ceps = ctx.creal(&p, "fct correction epsilon")?.unwrap_or(f64::EPSILON);
    let rp = |i: usize| if pp[i] > ceps { f64::min(1.0, m_l[i] * qp[i] / pp[i]) } else { 0.0 };
    let rm = |i: usize| if pm[i] < -ceps { f64::min(1.0, m_l[i] * qm[i] / pm[i]) } else { 0.0 };
    let mut corr = vec![0.0; n];
    for i in 0..n {
        let (rpi, rmi) = (rp(i), rm(i));
        let mut c = 0.0;
        for (k, &cj) in cols.iter().enumerate().take(rows[i + 1]).skip(rows[i]) {
            let j = cj as usize;
            let f_ij = flux(k, i, j);
            let c_ij = if f_ij > 0.0 { f64::min(rpi, rm(j)) } else { f64::min(rmi, rp(j)) };
            c += c_ij * f_ij;
        }
        corr[i] = corr_coeff * c / m_l[i];
    }

    if skip {
        ctx.info(CALLER, "Skipping Applying corrector", 6);
    } else {
        ctx.info(CALLER, "Applying corrector for the low order solution", 10);
        let var = ctx.sim.vars.by_id_mut(id);
        for (x, c) in var.values.iter_mut().zip(&corr) {
            *x += c;
        }
    }
    Ok(())
}
