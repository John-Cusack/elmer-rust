//! `Linear System Block Mode` with `Block Solvers` (SolveSystem,
//! SolveCore.F90:3242-3270, and `BlockSolveExt` / `BlockSolveInt`,
//! BlockSolve.F90:5007, :5397): the diagonal blocks are the matrices of
//! the solvers listed in `Block Solvers` (the solver itself first, the
//! others typically assembled as its `Pre Solvers` with their own solve
//! disabled), the off-diagonal blocks are the coupling matrices of
//! `StructureCouplingBlocks` (`Structure-Structure Coupling`), and the
//! system goes to `BlockKrylovIter` under the `outer:` namespace. Each
//! block's inner solve reads the section of the solver whose matrix it is.
//! SolveSystem calls BlockSolveExt in place of SolveLinearSystem: no
//! scaling of the whole system and no `ComputeChange`; the solution is
//! written back into every block solver's variable. Without `Block
//! Solvers` the solver's own matrix is split ([`crate::block_own`]).
//!
//! A slave with `Harmonic Mode` and its own solve disabled stands with the
//! harmonic system ChangeToHarmonicSystem left in its place
//! ([`crate::harmonic::HarmonicSystem`]); the inner solves are then those
//! of [`crate::block_harmonic`], complex where the block's `A % COMPLEX` is.
//!
//! Refused: parallel runs, linear constraints and AddMatrices, the residual
//! mode, constraint modes, `Before/After Linsolve`, a harmonic system other
//! than a disabled slave's, nested block systems (`Linear System Solver =
//! Block` of a block) and every block strategy `elmer-block` does not port.

use elmer_core::{ParamMap, Params, Value};

use crate::coupling_assembly::{
    fsi_coupling_assembly, read_directors, structure_coupling_assembly, FsiInput, Side, StructureInput, StructureKind,
};
use crate::error::SolverError;
use crate::harmonic::{HarmonicInfo, HarmonicSystem};
use crate::sim::LinearSystem;
use crate::solver::SolverCtx;

const CALLER: &str = "BlockSolveInt";

/// Whether `default_solve` goes through [`solve`].
pub(crate) fn active(p: &ParamMap) -> bool {
    p.logical("linear system block mode") == Some(true)
}

/// The block solve of `ctx`'s system with the blocks of `Block Solvers`.
/// Returns the solver variable's norm, untouched (no `ComputeChange`).
pub(crate) fn solve(ctx: &mut SolverCtx<'_>) -> Result<f64, SolverError> {
    let (mesh, log, comm, master) = (ctx.mesh, ctx.log, ctx.comm, ctx.slot);
    let p = ctx.params().clone();
    if comm.size() > 1 {
        return Err(SolverError::Unsupported("Linear System Block Mode in parallel".into()));
    }
    let ids: Vec<i32> = match p.get("block solvers") {
        Some(Value::Integer(v)) => v.clone(),
        Some(_) => return Err(SolverError::fatal(CALLER, "Block Solvers is not an integer array")),
        // BlockSolveInt splitting the solver's own matrix.
        None => return crate::block_own::solve(ctx),
    };
    for k in [
        "linear system residual mode",
        "constraint modes analysis",
        "eliminate linear constraints",
        "harmonic mode",
        "harmonic analysis",
    ] {
        if p.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
        }
    }
    for k in ["before linsolve", "after linsolve"] {
        if p.get(k).is_some() {
            return Err(SolverError::Unsupported(format!("{k} with Linear System Block Mode")));
        }
    }
    if crate::harmonic::active(ctx) {
        return Err(SolverError::Unsupported("a harmonic system with Linear System Block Mode".into()));
    }
    // An eigen system goes through BlockMonolithicSolve's eigen branch only.
    let eigen = crate::eigen::active(ctx);
    if eigen && p.logical("block monolithic") != Some(true) {
        return Err(SolverError::Unsupported(
            "an eigen system with Linear System Block Mode without Block Monolithic".into(),
        ));
    }
    if eigen && p.logical("block scaling") == Some(true) {
        return Err(SolverError::Unsupported("Block Scaling of a monolithic block eigen system".into()));
    }
    let sim = &mut *ctx.sim;
    if sim.block_tot.is_some_and(|o| o.slot != master) {
        return Err(SolverError::Unsupported(
            "Linear System Block Mode after the block system of another solver (shared TotMatrix)".into(),
        ));
    }
    // The slots of the blocks.
    let mut slots = Vec::with_capacity(ids.len());
    for &k in &ids {
        let ix = sim
            .slots
            .iter()
            .position(|s| s.id as i64 == k as i64)
            .ok_or_else(|| SolverError::fatal(CALLER, format!("Block Solvers: no solver {k}")))?;
        if slots.contains(&ix) {
            return Err(SolverError::fatal(CALLER, format!("Block Solvers: solver {k} given twice")));
        }
        slots.push(ix);
    }
    if slots.first() != Some(&master) {
        return Err(SolverError::Unsupported(
            "Block Solvers whose first entry is not the solver itself".into(),
        ));
    }
    for &ix in &slots {
        let s = &sim.slots[ix];
        if s.constraints.is_some() || s.own_constraints.is_some() || s.add_matrix.is_some() || s.cmodes.is_some() {
            return Err(SolverError::Unsupported(
                "constraint or add matrices in a Linear System Block Mode system".into(),
            ));
        }
        let harmonic = ix != master && s.harmonic.is_some();
        if harmonic && s.params.logical("eigen analysis") == Some(true) {
            return Err(SolverError::Unsupported(format!("Solver {}: an eigen analysis of a harmonic block system", s.id)));
        }
        for k in ["harmonic mode", "harmonic analysis", "eigen analysis"] {
            // The harmonic system the disabled slave left in place.
            if k == "harmonic mode" && harmonic {
                continue;
            }
            // A slave's `Eigen Analysis` makes it assemble its mass matrix
            // for the master's monolithic eigen system.
            if k == "eigen analysis" && (eigen || ix == master) {
                continue;
            }
            if s.params.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!(
                    "Solver {}: a block solver with {k} in Linear System Block Mode (its harmonic or eigen system as a block)",
                    s.id
                )));
            }
        }
        if s.nt.is_some() {
            return Err(SolverError::Unsupported("normal-tangential systems in Linear System Block Mode".into()));
        }
        if s.variable.is_none() || s.system.is_none() {
            return Err(SolverError::fatal(
                CALLER,
                format!("Block Solvers: solver {} has no variable or matrix", s.id),
            ));
        }
        if ix != master {
            let q = &s.params;
            // The inner SolveLinearSystem of another solver's block runs its
            // ComputeChange (unless `Skip Compute Nonlinear Change`) and its
            // loads; only the change's norm bookkeeping is left out here.
            if q.logical("skip compute nonlinear change") != Some(true) {
                let relax = q.real("nonlinear system relaxation factor").unwrap_or(1.0);
                if relax != 1.0 || q.get("nonlinear system convergence measure").is_some() {
                    return Err(SolverError::Unsupported(format!(
                        "Solver {}: a block solver's nonlinear relaxation or convergence measure in Linear System Block Mode",
                        s.id
                    )));
                }
            }
            for k in ["calculate loads", "calculate residual", "linear system complex"] {
                // A harmonic system has its `A % COMPLEX` from the key.
                if q.logical(k) == Some(true) && !(harmonic && k == "linear system complex") {
                    return Err(SolverError::Unsupported(format!(
                        "Solver {}: {k} of a block solver in Linear System Block Mode",
                        s.id
                    )));
                }
            }
        }
    }
    let any_harmonic = slots.iter().any(|&ix| ix != master && sim.slots[ix].harmonic.is_some());
    if any_harmonic {
        for k in ["block monolithic", "structure-structure coupling"] {
            if p.logical(k) == Some(true) {
                return Err(SolverError::Unsupported(format!("{k} of a harmonic block system")));
            }
        }
        if eigen || sim.slots[master].asm.prec.is_some() {
            return Err(SolverError::Unsupported(
                "an eigen analysis or A % PrecValues with a harmonic block system".into(),
            ));
        }
    } else if p.logical("linear system complex") == Some(true) {
        return Err(SolverError::Unsupported("a complex block system of other solvers without a harmonic block".into()));
    }
    let nb = slots.len();
    log.info(CALLER, "---------------------------------------", 5);
    log.info("BlockInitMatrix", "Inheriting blocks from variable dofs", 8);
    log.info("BlockInitMatrix", &format!("Inheriting block count {nb} from variable dofs"), 8);
    log.info("BlockInitMatrix", &format!("Block matrix will be of size {nb}"), 6);
    log.info("BlockInitMatrix", &format!("Number of field components: {nb}"), 4);

    // The block systems and variables, taken out of their slots for the
    // solve and put back after it.
    let (mut systems, harmonics): (Vec<LinearSystem>, Vec<Option<HarmonicInfo>>) = slots
        .iter()
        .map(|&ix| match sim.slots[ix].harmonic.take().filter(|_| ix != master) {
            Some(h) => (h.system, Some(h.info)),
            None => (sim.slots[ix].system.take().expect("checked"), None),
        })
        .unzip();
    // `HarmVar` of a harmonic block has both parts of every value.
    let parts = |i: usize| -> usize { if harmonics[i].is_some() { 2 } else { 1 } };
    let r = (|| -> Result<(), SolverError> {
        let var_ids: Vec<_> = slots.iter().map(|&ix| sim.slots[ix].variable.expect("checked")).collect();
        for (i, &id) in var_ids.iter().enumerate() {
            let v = sim.vars.by_id(id);
            let complex = if harmonics[i].is_some() { " complex" } else { "" };
            log.info("BlockInitMatrix", &format!("Using existing variable > {}{complex} <", v.name), 4);
            let size = parts(i) * v.values.len();
            let a = &systems[i].matrix;
            if a.nrows != a.ncols || a.nrows != size || systems[i].rhs.len() < a.nrows {
                return Err(SolverError::Unsupported(format!(
                    "block {}: a matrix of {} rows for a variable of {} values",
                    i + 1,
                    a.nrows,
                    size
                )));
            }
        }
        let mut blocks: Vec<Option<elmer_core::CsrMatrix<f64>>> = vec![None; nb * nb];
        // `MassValues` of the coupling blocks.
        let mut block_mass: Vec<Option<Vec<f64>>> = vec![None; nb * nb];
        if p.logical("structure-structure coupling") == Some(true) {
            structure_coupling_blocks(sim, &p, &slots, &var_ids, &mut systems, &mut blocks, &mut block_mass, mesh, log)?;
        } else {
            fsi_coupling_blocks(sim, &p, &slots, &var_ids, &systems, &harmonics, &mut blocks, mesh, log)?;
        }
        log.info("BlockPrecMatrix", "Checking for tailored preconditioning matrices", 6);
        for (i, sys) in systems.iter().enumerate() {
            blocks[i * nb + i] = Some(sys.matrix.clone());
        }
        let mut bsys = elmer_block::BlockSystem::from_blocks(nb, blocks).map_err(crate::solver::block_error)?;
        // Each diagonal block is its solver's own matrix, from
        // CRS_CreateMatrix with `ndeg` the dofs of its variable; the
        // coupling blocks come from List_ToCRSMatrix (`ndeg` -1). The
        // products in BlockMatrixVectorProd, the Gauss-Seidel updates and
        // the inner solves (CRS_MatrixVectorMultiply) sum in that order.
        // So does a harmonic system (CRS_CreateChildMatrix).
        let ndeg: Vec<usize> =
            var_ids.iter().zip(&harmonics).map(|(&id, h)| if h.is_some() { 0 } else { sim.vars.by_id(id).dofs }).collect();
        for (i, &d) in ndeg.iter().enumerate() {
            bsys.set_ndeg(i, i, d);
        }
        let mut b = Vec::with_capacity(bsys.size());
        let mut x = Vec::with_capacity(bsys.size());
        for (i, &id) in var_ids.iter().enumerate() {
            let n = systems[i].matrix.nrows;
            b.extend_from_slice(&systems[i].rhs[..n]);
            if harmonics[i].is_some() {
                x.extend(crate::harmonic::harmonic_values(&sim.vars, id, n / 2));
            } else {
                x.extend_from_slice(&sim.vars.by_id(id).values);
            }
        }
        // CheckLinearSolverOptions (MainUtils.F90:164-183, called for every
        // solver with a matrix at :1727): a serial direct solve
        // without `Linear System Direct Method` is UMFPACK, which the block
        // solves of each section read (the slaves' and the master's own).
        let sections: Vec<Option<ParamMap>> = slots
            .iter()
            .map(|&ix| {
                (ix != master).then(|| {
                    let q = &sim.slots[ix].params;
                    crate::linsys::serial_direct_default(q, comm).unwrap_or_else(|| q.clone())
                })
            })
            .collect();
        let p_inner = crate::linsys::serial_direct_default(&p, comm).unwrap_or_else(|| p.clone());
        let sim_p = &sim.model.simulation;
        let global_abort = sim_p.logical("global abort not converged").unwrap_or(true);
        // `A % COMPLEX` as CreateBlockMatrixScaling finds it: the solver's
        // own matrix gets it from its first SolveLinearSystem (SolveCore.
        // F90:1260), which the first block solve has not reached yet.
        let own_complex = p.logical("linear system complex") == Some(true);
        let scaling_complex: Vec<bool> = harmonics
            .iter()
            .map(|h| h.as_ref().map_or(own_complex && sim.slots[master].block_matrix, |h| h.complex))
            .collect();
        let opts = elmer_block::BlockOptions {
            additive_namespaces: sim_p.logical("additive namespaces") == Some(true),
            outer_scaling: None,
            global_abort,
            schur: None,
            sections: Some(&sections),
            complex: any_harmonic.then_some(&scaling_complex[..]),
            own: false,
            prec: None,
        };
        if p.get("block matrix schur variable").is_some() {
            return Err(SolverError::Unsupported(
                "Block Matrix Schur Variable in Linear System Block Mode".into(),
            ));
        }
        if eigen {
            let (mut a, _) = elmer_block::block_monolithic_system(&p, &bsys, &b, &opts, log, comm)
                .map_err(crate::solver::block_error)?;
            for (i, sys) in systems.iter().enumerate() {
                if let Some(m) = &sys.mass {
                    block_mass[i * nb + i] = Some(m.values.clone());
                }
            }
            let result = monolithic_eigen(sim, &p, &bsys, &block_mass, &mut a, log, comm)?;
            // BlockSolve.F90:4945-4985: the first mode is the solution;
            // each block variable gets its part of every mode.
            let mut off = 0;
            for &id in &var_ids {
                let v = sim.vars.by_id_mut(id);
                let n = v.values.len();
                for (xi, z) in x[off..off + n].iter_mut().zip(&result.vectors[0][off..off + n]) {
                    *xi = z.re;
                }
                v.eigen_values = result.values.clone();
                v.eigen_vectors = result.vectors.iter().map(|m| m[off..off + n].to_vec()).collect();
                off += n;
            }
        } else if p.logical("block monolithic") == Some(true) {
            let (mut a, mut b) = elmer_block::block_monolithic_system(&p, &bsys, &b, &opts, log, comm)
                .map_err(crate::solver::block_error)?;
            monolithic_solve(sim, &p, &mut a, &mut b, &mut x, log, comm)?;
        } else if any_harmonic {
            let complex = harmonics.iter().map(|h| h.as_ref().map_or(own_complex, |h| h.complex)).collect();
            let inner = crate::block_harmonic::HarmonicInner::new(&sim.backends.linear, sim_p, log, comm, global_abort, ndeg, complex);
            elmer_block::block_solve_system(&p_inner, &bsys, &b, &mut x, &opts, Box::new(inner), log, comm)
                .map_err(crate::solver::block_error)?;
        } else {
            let inner = elmer_block::ElmerInner::new(log, comm, global_abort).with_ndeg(ndeg);
            elmer_block::block_solve_system(&p_inner, &bsys, &b, &mut x, &opts, Box::new(inner), log, comm)
                .map_err(crate::solver::block_error)?;
        }
        let mut off = 0;
        for (&id, h) in var_ids.iter().zip(&harmonics) {
            if h.is_some() {
                let n = 2 * sim.vars.by_id(id).values.len();
                crate::harmonic::store_harmonic_values(&mut sim.vars, id, &x[off..off + n])?;
                off += n;
                continue;
            }
            let v = sim.vars.by_id_mut(id);
            let n = v.values.len();
            v.values.copy_from_slice(&x[off..off + n]);
            v.values_changed = true;
            off += n;
        }
        Ok(())
    })();
    for ((&ix, sys), h) in slots.iter().zip(systems).zip(harmonics) {
        match h {
            Some(info) => sim.slots[ix].harmonic = Some(HarmonicSystem { system: sys, info }),
            None => sim.slots[ix].system = Some(sys),
        }
    }
    r?;
    log.info(CALLER, "All done", 4);
    log.info(CALLER, "-------------------------------------------------", 5);
    // BlockSolveInt allocated the solver's block matrix (TotMatrix).
    if !sim.slots[master].block_matrix {
        sim.slots[master].block_matrix = true;
        sim.block_tot = Some(crate::block_alias::BlockOwner { slot: master, components: false });
    }
    sim.slots[master].lin_converged = true;
    let id = sim.slots[master].variable.expect("checked");
    let n = sim.vars.by_id(id).values.len();
    sim.update_2nd_order(master, n)?;
    sim.publish_live();
    sim.run_slave_solvers(master, "Nonlinear Post Solvers", mesh, log, comm)?;
    Ok(sim.vars.by_id(id).conv.norm)
}

/// The eigen branch of BlockMonolithicSolve (BlockSolve.F90:4677-4990, not
/// `Eigen System Complex`): `CollMat % MassValues` from the blocks' mass
/// values (zero where a block has none), then the eigen solve of
/// SolveLinearSystem under `outer:`.
fn monolithic_eigen(
    sim: &mut crate::sim::Simulation,
    p: &ParamMap,
    bsys: &elmer_block::BlockSystem,
    block_mass: &[Option<Vec<f64>>],
    a: &mut elmer_core::CsrMatrix<f64>,
    log: &dyn elmer_core::Logger,
    comm: &dyn elmer_core::Communicator,
) -> Result<elmer_eigen::EigenResult, SolverError> {
    const CALLER_M: &str = "BlockMonolithicSolve";
    let nb = bsys.nblocks();
    if block_mass.iter().all(Option::is_none) {
        return Err(SolverError::fatal(CALLER_M, "no mass values in the block matrix for the eigen system"));
    }
    for i in 0..nb {
        if block_mass[i * nb + i].is_none() {
            log.warn(CALLER_M, &format!("MassValues are missing for block: {}", 11 * (i + 1)));
        }
    }
    log.info(CALLER_M, "Creating real valued system for eigen values!", 8);
    log.info(CALLER_M, &format!("Size of monolithic matrix: {}", a.nrows), 7);
    let mut mblocks = Vec::with_capacity(nb * nb);
    for i in 0..nb {
        for j in 0..nb {
            mblocks.push(match bsys.block(i, j) {
                Some(b) => {
                    let values = match &block_mass[i * nb + j] {
                        Some(v) if v.len() == b.values.len() => v.clone(),
                        Some(_) => {
                            return Err(SolverError::fatal(CALLER_M, format!("block {}{} mass is not on its pattern", i + 1, j + 1)))
                        }
                        None => vec![0.0; b.values.len()],
                    };
                    Some(elmer_core::CsrMatrix { values, ..b.clone() })
                }
                None => None,
            });
        }
    }
    let msys = elmer_block::BlockSystem::from_blocks(nb, mblocks).map_err(crate::solver::block_error)?;
    let mut mass = elmer_block::monolithic_matrix(&msys);
    log.info(CALLER_M, &format!("True number of nonzeros in monolithic matrix: {}", a.values.len()), 7);
    let additive = sim.model.simulation.logical("additive namespaces") == Some(true);
    let q = elmer_block::namespace::resolve(p, &["outer:"], additive);
    crate::eigen::solve_matrix_pair(sim, &q, a, &mut mass, log, comm)
}

/// BlockMonolithicSolve's `SolveLinearSystem(CollMat, CollMat % rhs, CollX,
/// TotNorm, 1, Solver)` (BlockSolve.F90:4935) under `outer:`, `x` holding
/// the block solutions on entry (`CollX`). SolveLinearSystem's
/// `ComputeChange` of the monolithic variable only reports its change
/// unless it relaxes: a relaxation is refused.
fn monolithic_solve(
    sim: &crate::sim::Simulation,
    p: &ParamMap,
    a: &mut elmer_core::CsrMatrix<f64>,
    b: &mut [f64],
    x: &mut [f64],
    log: &dyn elmer_core::Logger,
    comm: &dyn elmer_core::Communicator,
) -> Result<(), SolverError> {
    let additive = sim.model.simulation.logical("additive namespaces") == Some(true);
    let q = elmer_block::namespace::resolve(p, &["outer:"], additive);
    if q.real("nonlinear system relaxation factor").is_some_and(|r| r != 1.0) {
        return Err(SolverError::Unsupported(
            "a nonlinear relaxation of a monolithic block system (Block Monolithic)".into(),
        ));
    }
    for k in ["linear system nullify first guess", "linear system residual mode", "linear system complex"] {
        if q.logical(k) == Some(true) {
            return Err(SolverError::Unsupported(format!("{k} with Block Monolithic")));
        }
    }
    let q = crate::linsys::serial_direct_default(&q, comm).unwrap_or(q);
    let mut bb = [b.iter().fold(0.0, |s, b| s + b * b)];
    comm.sum_f64(&mut bb);
    let bnorm = bb[0].sqrt();
    // SolveCore.F90:1502-1527.
    if bnorm <= f64::MIN_POSITIVE && q.logical("skip zero rhs test") != Some(true) {
        log.info("SolveLinearSystem", "Solution trivially zero!", 5);
        x.iter_mut().for_each(|v| *v = 0.0);
        return Ok(());
    }
    let nullify = q.logical("linear system nullify guess") == Some(true);
    // CollMat comes from AllocateMatrix: ndeg -1.
    let env = crate::solver::BlockEnv {
        dofs: 1,
        ndeg: 0,
        simulation: &sim.model.simulation,
        schur: None,
        multigrid: None,
        alias: None,
        precond: None,
        prec_values: None,
        limits: None,
        p_degrees: None,
        vanka: None,
    };
    crate::solver::solve_linear(&sim.backends.linear, &env, &q, a, b, x, bnorm, nullify, log, comm)?;
    Ok(())
}

/// `StructureCouplingBlocks` (BlockSolve.F90:2760): the master structure is
/// the first block; each other block solver is coupled to it by
/// `StructureCouplingAssembly`, blocks `(j, 1)` and `(1, j)`.
#[allow(clippy::too_many_arguments)]
fn structure_coupling_blocks(
    sim: &crate::sim::Simulation,
    p: &ParamMap,
    slots: &[usize],
    var_ids: &[crate::VarId],
    systems: &mut [LinearSystem],
    blocks: &mut [Option<elmer_core::CsrMatrix<f64>>],
    block_mass: &mut [Option<Vec<f64>>],
    mesh: &dyn elmer_core::MeshView,
    log: &dyn elmer_core::Logger,
) -> Result<(), SolverError> {
    const CALLER_C: &str = "StructureCouplingBlocks";
    let nb = slots.len();
    let constrained = |i: usize, n: usize| -> Vec<bool> {
        let mut c = vec![false; n];
        for &(k, _) in &sim.slots[slots[i]].asm.constrained {
            if let Some(x) = c.get_mut(k as usize) {
                *x = true;
            }
        }
        c
    };
    let fe = sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature for StructureCouplingAssembly (elmer-fe)".into()))?;
    let sv = sim.vars.by_id(var_ids[0]);
    let s_perm = sv
        .perm
        .clone()
        .ok_or_else(|| SolverError::fatal(CALLER_C, "Master structure variable not present!"))?;
    let constrained_s = constrained(0, sv.values.len());
    for j in 1..nb {
        let q = &sim.slots[slots[j]].params;
        let kind = StructureKind::of(q);
        log.info(
            CALLER_C,
            &format!("Generating coupling between solvers {} and {}", sim.slots[slots[0]].id, sim.slots[slots[j]].id),
            4,
        );
        if kind.shell && q.logical("drilling dofs") == Some(true) {
            return Err(SolverError::Unsupported("StructureCouplingAssembly with Drilling DOFs".into()));
        }
        let fv = sim.vars.by_id(var_ids[j]);
        let f_perm = fv
            .perm
            .clone()
            .ok_or_else(|| SolverError::fatal(CALLER_C, "Slave structure variable not present!"))?;
        let directors = match q.string("mesh director file") {
            Some(path) if kind.shell => Some(read_directors(path)?),
            _ => None,
        };
        let constrained_f = constrained(j, fv.values.len());
        let inp = StructureInput {
            mesh,
            log,
            master_params: p,
            f: Side { perm: &f_perm, dofs: fv.dofs, n: fv.values.len() },
            s: Side { perm: &s_perm, dofs: sv.dofs, n: sv.values.len() },
            kind,
            constrained_f: &constrained_f,
            constrained_s: &constrained_s,
            directors: directors.as_ref(),
            fe,
        };
        let (head, tail) = systems.split_at_mut(j);
        let LinearSystem { rhs, mass, .. } = &mut head[0];
        let c = structure_coupling_assembly(&inp, &mut tail[0], rhs, mass.as_mut())?;
        blocks[j * nb] = Some(c.fs);
        blocks[j] = Some(c.sf);
        block_mass[j] = c.sf_mass;
    }
    Ok(())
}

/// `FsiCouplingBlocks` (BlockSolve.F90:2613): the structure and the fluid
/// are two of the first two `Block Solvers` (`Structure`/`Plate`/`Shell
/// Solver Index`, `Fluid`/`NS`/`Pressure Solver Index`, the other one by
/// elimination); `FsiCouplingAssembly` makes blocks `(fluid, structure)`
/// and `(structure, fluid)`.
#[allow(clippy::too_many_arguments)]
fn fsi_coupling_blocks(
    sim: &crate::sim::Simulation,
    p: &ParamMap,
    slots: &[usize],
    var_ids: &[crate::VarId],
    systems: &[LinearSystem],
    harmonics: &[Option<HarmonicInfo>],
    blocks: &mut [Option<elmer_core::CsrMatrix<f64>>],
    mesh: &dyn elmer_core::MeshView,
    log: &dyn elmer_core::Logger,
) -> Result<(), SolverError> {
    const CALLER_F: &str = "FsiCouplingBlocks";
    let nb = slots.len();
    let solver_params = |id: i32| -> Option<&ParamMap> {
        sim.slots.iter().find(|s| s.id as i64 == id as i64).map(|s| &s.params)
    };
    let (mut is_plate, mut is_shell, mut is_ns, mut is_pres) = (false, false, false, false);
    let mut i = 0i32;
    if let Some(k) = p.integer("structure solver index") {
        i = k;
        if let Some(q) = solver_params(k) {
            is_plate = q.logical("plate solver") == Some(true);
            is_shell = q.logical("shell solver") == Some(true);
        }
    } else if let Some(k) = p.integer("plate solver index") {
        i = k;
        is_plate = true;
    } else if let Some(k) = p.integer("shell solver index") {
        i = k;
        is_shell = true;
    }
    // The positions in `Block Solvers`, 1-based.
    let ids: Vec<i32> = slots.iter().map(|&ix| sim.slots[ix].id as i32).collect();
    let position = |k: i32, what: &str| -> Result<i32, SolverError> {
        if k <= 0 {
            return Ok(k);
        }
        let pos = ids
            .iter()
            .position(|&x| x == k)
            .ok_or_else(|| SolverError::fatal(CALLER_F, format!("{what} Solver Index is not an entry in the Block Solvers array")))?;
        if pos + 1 > 2 {
            return Err(SolverError::fatal(CALLER_F, "Use the first two entries of Block Solvers to define FSI coupling"));
        }
        Ok(pos as i32 + 1)
    };
    let mut i = position(i, "Structure/Plate/Shell")?;
    let mut j = 0i32;
    if let Some(k) = p.integer("fluid solver index") {
        j = k;
    } else if let Some(k) = p.integer("ns solver index") {
        j = k;
        is_ns = true;
    } else if let Some(k) = p.integer("pressure solver index") {
        j = k;
        is_pres = true;
    }
    let mut j = position(j, "Fluid/NS/Pressure")?;
    if j == 0 && i > 1 && nb == 2 {
        j = 3 - i;
    }
    if i == 0 && j > 1 && nb == 2 {
        i = 3 - j;
    }
    if i <= 0 || j <= 0 {
        if i > 0 {
            log.warn(CALLER_F, "Structure solver given but not fluid!");
        }
        if j > 0 {
            log.warn(CALLER_F, "Fluid solver given but not structure!");
        }
        return Ok(());
    }
    let (si, fj) = (i as usize - 1, j as usize - 1);
    let constrained = |b: usize, n: usize| -> Vec<bool> {
        let mut c = vec![false; n];
        let rows = harmonics[b].as_ref().map_or(&sim.slots[slots[b]].asm.constrained, |h| &h.fixed);
        for &(k, _) in rows {
            if let Some(x) = c.get_mut(k as usize) {
                *x = true;
            }
        }
        c
    };
    let sv = sim.vars.by_id(var_ids[si]);
    let fv = sim.vars.by_id(var_ids[fj]);
    if !(is_ns || is_pres) {
        is_pres = harmonics[fj].as_ref().map_or(fv.dofs, |h| h.dofs) <= 2;
        is_ns = !is_pres;
    }
    let _ = is_pres;
    let s_perm = sv.perm.clone().ok_or_else(|| SolverError::fatal(CALLER_F, "Structure variable not present!"))?;
    let f_perm = fv.perm.clone().ok_or_else(|| SolverError::fatal(CALLER_F, "Fluid variable not present!"))?;
    let fe = sim
        .backends
        .fe
        .as_ref()
        .ok_or_else(|| SolverError::NotWired("basis and quadrature for FsiCouplingAssembly (elmer-fe)".into()))?;
    // `HarmVar` of a harmonic system in place of the solver's variable.
    let side = |b: usize, v: &crate::Variable| match &harmonics[b] {
        Some(h) => (h.dofs, 2 * v.values.len()),
        None => (v.dofs, v.values.len()),
    };
    let ((f_dofs, f_n), (s_dofs, s_n)) = (side(fj, fv), side(si, sv));
    let constrained_f = constrained(fj, f_n);
    let constrained_s = constrained(si, s_n);
    let inp = FsiInput {
        mesh,
        log,
        fe,
        model: &sim.model,
        master_params: p,
        f: Side { perm: &f_perm, dofs: f_dofs, n: f_n },
        s: Side { perm: &s_perm, dofs: s_dofs, n: s_n },
        is_plate,
        is_shell,
        is_ns,
        use_density: sim.slots[slots[fj]].params.logical("use density") == Some(true),
        constrained_f: &constrained_f,
        constrained_s: &constrained_s,
        structure_mass: systems[si].mass.is_some(),
    };
    let c = fsi_coupling_assembly(&inp)?;
    blocks[fj * nb + si] = Some(c.fs);
    blocks[si * nb + fj] = Some(c.sf);
    Ok(())
}
