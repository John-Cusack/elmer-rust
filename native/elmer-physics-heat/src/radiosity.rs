//! HeatSolve's radiosity model (`Radiosity Model = True`, or `Spectral
//! Model = True`, which implies it): instead of Gebhart factors, the
//! radiosity of every diffuse gray surface is solved anew at the start of
//! each nonlinear iteration from the view factors and the surface
//! temperatures (`RadiationFactors( Solver, .FALSE., Newton )` in
//! HeatSolver's loop), and `LocalMatrixDiffuseGray`'s radiosity branch
//! turns it into a boundary load.
//!
//! The parts of RadiationFactors.F90 ported here: `CalculateRadiosity`,
//! `ConstantRadiosity`, `SpectralRadiosity`, `TabulateSurfaceTemperatures`,
//! `TabulateSpectralEmissivity` (the generic `ListGetReal` branch),
//! `CheckForRadiators`, `RadiosityAssembly`, `CreateRadiationMatrix`,
//! `RadiationLinearSolver` (serial), `RadiationCG` and
//! `UpdateRadiosityFactors`; of HeatSolve.F90 the radiosity branch of
//! `LocalMatrixDiffuseGray` and `CalculateRadiosityFields`.
//!
//! Refused: `Accurate Spectral Newton`, `Radiosity Simple Temperature
//! Dependence`, `Use Full Matrix for Radiation`, a DG solver and more than
//! one `Radiation Boundary`. A partitioned run solves on rank 0 for all
//! ranks (`RadiationLinearSolver`'s first active task).

use std::collections::HashMap;
use std::sync::Arc;

use elmer_core::{BasisEval, CsrMatrix, ElemId, ElementBasis, FieldKind, ParamMap, Params, Quadrature, Value, NO_DOF};
use elmer_solver::{SolverCtx, SolverError, Variable};

use crate::radiation::{add_entry, optical, radiation_slots, tabulate_emissivity};
use crate::radiators::Radiators;

const CALLER: &str = "RadiationFactors";

fn unsupported(what: &str) -> SolverError {
    SolverError::Unsupported(what.to_string())
}

/// HeatSolver's `Radiosity` and `Spectral` flags: `Spectral Model` implies
/// `Radiosity Model`.
pub(crate) fn model_flags(p: &ParamMap) -> (bool, bool) {
    let spectral = p.logical("Spectral Model") == Some(true);
    (spectral || p.logical("Radiosity Model") == Some(true), spectral)
}

/// `CalculateRadiosityFields`' nodal fields on the nodes of the radiation
/// boundaries.
const FIELDS: [&str; 5] = [
    "Radiation Weight",
    "Radiation Flux",
    "Absorptivity",
    "Emissivity",
    "Radiation Temperature",
];

/// The radiosity model of one set of radiating surfaces.
pub(crate) struct Radiosity {
    spectral: bool,
    /// `ElementNumbers`: the radiating boundary elements, in boundary order.
    surfaces: Vec<ElemId>,
    rel_areas: Vec<f64>,
    /// `ViewFactors(i)`: `(surface, factor * RelAreas(i))` as read.
    rows: Vec<Vec<(usize, f64)>>,
    /// `CreateRadiationMatrix`: the sorted pattern of the factors and the
    /// diagonal, and where each factor of `rows` and each diagonal sits.
    row_ptr: Vec<usize>,
    cols: Vec<usize>,
    at: Vec<Vec<usize>>,
    diag_at: Vec<usize>,
    /// `IterSolveFactors`: `RadiationCG`, else the direct solver.
    iterative: bool,
    direct_method: String,
    /// `Linear System Convergence Tolerance` and `Max Iterations` of the
    /// heat solver itself, as `RadiationLinearSolver` reads them.
    eps: f64,
    max_iter: usize,
    /// `Radiosity Newton Relaxation Factor`.
    relax: Option<f64>,
    /// `Element % BoundaryInfo % RadiationFactors % Factors(1:4)`: the
    /// radiosity, its temperature derivative, the effective absorptivity and
    /// the effective temperature (the last two of the spectral model).
    fact: HashMap<u32, [f64; 4]>,
    /// `CalculateRadiosityFields`: not looked at yet, off, or the fields'
    /// node permutation.
    fields: Option<Option<Arc<[u32]>>>,
}

impl Radiosity {
    /// `CalculateRadiation`'s setup for the radiosity model, from the view
    /// factors of `surfaces` already scaled by `RelAreas` as
    /// `ReadViewFactorsFromFile` leaves them.
    pub(crate) fn new(
        ctx: &SolverCtx<'_>,
        surfaces: Vec<ElemId>,
        rows: Vec<Vec<(usize, f64)>>,
        rel_areas: Vec<f64>,
    ) -> Result<Self, SolverError> {
        let p = ctx.params();
        let (_, spectral) = model_flags(p);
        if ctx.solver_dofs().and_then(|d| d.dg_layout()).is_some() {
            return Err(unsupported("the radiosity model of a DG solver"));
        }
        for key in ["Accurate Spectral Newton", "Radiosity Simple Temperature Dependence"] {
            if p.logical(key) == Some(true) {
                return Err(unsupported(&format!("solver keyword \"{key}\"")));
            }
        }
        // RadiationFactors' IterSolveFactors.
        let iterative = [
            "Radiation Factors Solver Iterative",
            "Gebhart Factors Solver Iterative",
            "Gebhardt Factors Solver Iterative",
        ]
        .iter()
        .find_map(|k| p.logical(k))
        .unwrap_or_else(|| {
            p.string("radiation: Linear System Solver")
                .is_some_and(|s| s.eq_ignore_ascii_case("iterative"))
        });
        if iterative && p.logical("Use Full Matrix for Radiation") == Some(true) {
            return Err(unsupported("solver keyword \"Use Full Matrix for Radiation\""));
        }
        let direct_method = p
            .string("radiation: Linear System Direct Method")
            .unwrap_or("umfpack")
            .to_string();
        let eps = p.real("Linear System Convergence Tolerance").unwrap_or(1.0e-8);
        let max_iter = p.integer("Linear System Max Iterations").map_or(100, |m| m.max(0) as usize);
        let relax = ctx.creal(p, "Radiosity Newton Relaxation Factor")?;

        // CreateRadiationMatrix: the factors' columns and the diagonal,
        // sorted (CRS_SortMatrix).
        let n = surfaces.len();
        let mut row_ptr = Vec::with_capacity(n + 1);
        let mut cols = Vec::new();
        row_ptr.push(0);
        for (i, row) in rows.iter().enumerate() {
            let mut c: Vec<usize> = row.iter().map(|&(j, _)| j).chain([i]).collect();
            c.sort_unstable();
            c.dedup();
            cols.extend(c);
            row_ptr.push(cols.len());
        }
        let find = |i: usize, j: usize| -> usize {
            let lo = row_ptr[i];
            lo + cols[lo..row_ptr[i + 1]]
                .binary_search(&j)
                .expect("an entry of the radiation matrix")
        };
        let at = rows
            .iter()
            .enumerate()
            .map(|(i, row)| row.iter().map(|&(j, _)| find(i, j)).collect())
            .collect();
        let diag_at = (0..n).map(|i| find(i, i)).collect();
        ctx.info(
            "CreateRadiationMatrix",
            &format!("Number of entries in radiation matrix: {}", cols.len()),
            5,
        );
        Ok(Self {
            spectral,
            surfaces,
            rel_areas,
            rows,
            row_ptr,
            cols,
            at,
            diag_at,
            iterative,
            direct_method,
            eps,
            max_iter,
            relax,
            fact: HashMap::new(),
            fields: None,
        })
    }

    /// `CalculateRadiosity` (`RadiationFactors` with the radiosity model, at
    /// the start of a nonlinear iteration): the radiosities of the current
    /// surface temperatures, and with `newton` their derivatives.
    pub(crate) fn compute(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        newton: bool,
        radiators: Option<&Radiators>,
    ) -> Result<(), SolverError> {
        ctx.info(CALLER, "----------------------------------------------------", 5);
        ctx.info(CALLER, "Computing radiation factors for heat transfer", 5);
        let sigma = ctx
            .constants()
            .real("Stefan Boltzmann")
            .ok_or_else(|| SolverError::fatal("ListGetConstReal", "Requested property: [Stefan Boltzmann], not found".to_string()))?;
        sync_imported_temperatures(ctx, &self.surfaces)?;
        let temps = self.surface_temperatures(ctx)?;
        // TabulateEmissivity.
        let n = self.surfaces.len();
        let mut emis = Vec::with_capacity(n);
        let mut abso = Vec::with_capacity(n);
        for &e in &self.surfaces {
            let (em, ab, _) = tabulate_emissivity(ctx, e, &["Absorptivity"])?;
            emis.push(em);
            abso.push(ab);
        }
        if self.spectral {
            self.spectral_radiosity(ctx, newton, radiators, sigma, &temps)?;
        } else {
            self.constant_radiosity(ctx, newton, radiators, sigma, &temps, &emis, &abso)?;
        }
        ctx.info(CALLER, "----------------------------------------------------", 5);
        Ok(())
    }

    /// `TabulateSurfaceTemperatures`: the mean of the nodal temperatures of
    /// each surface.
    fn surface_temperatures(&self, ctx: &SolverCtx<'_>) -> Result<Vec<f64>, SolverError> {
        let mut slots = Vec::new();
        let mut out = Vec::with_capacity(self.surfaces.len());
        for &e in &self.surfaces {
            radiation_slots(ctx, e, &mut slots)?;
            let f = ctx.primary().expect("heat solver has a variable");
            let (mut s, mut m) = (0.0, 0usize);
            for &k in slots.iter().filter(|&&k| k != NO_DOF) {
                s += f.values[k as usize];
                m += 1;
            }
            if m == 0 {
                return Err(unsupported("a radiating surface without temperature dofs"));
            }
            out.push(s / m as f64);
        }
        Ok(out)
    }

    /// `RadiosityAssembly`: `G = D (rF - 1/D^2...)` as the Fortran fills it,
    /// row by row, the diagonal `-RelAreas (r/a)^2` returned in `diag`.
    fn assembly(&self, abso: &[f64], vals: &mut [f64], diag: &mut [f64]) {
        vals.iter_mut().for_each(|v| *v = 0.0);
        for (i, row) in self.rows.iter().enumerate() {
            let a = abso[i];
            let r = 1.0 - a;
            let ra = r / a;
            let c = self.rel_areas[i] * (ra * ra);
            for (&(j, v), &k) in row.iter().zip(&self.at[i]) {
                let aj = abso[j];
                let rj = 1.0 - aj;
                vals[k] += r * v * (ra * rj / aj);
            }
            diag[i] = -c;
            vals[self.diag_at[i]] += diag[i];
        }
    }

    /// `ConstantRadiosity`.
    #[allow(clippy::too_many_arguments)]
    fn constant_radiosity(
        &mut self,
        ctx: &SolverCtx<'_>,
        newton: bool,
        radiators: Option<&Radiators>,
        sigma: f64,
        temps: &[f64],
        emis: &[f64],
        abso: &[f64],
    ) -> Result<(), SolverError> {
        let n = self.surfaces.len();
        let mut vals = vec![0.0; self.cols.len()];
        let mut diag = vec![0.0; n];
        self.assembly(abso, &mut vals, &mut diag);
        let mut rhs = vec![0.0; n];
        let mut rhs_d = vec![0.0; n];
        for i in 0..n {
            let (e, a) = (emis[i], abso[i]);
            let r = 1.0 - a;
            let c = self.rel_areas[i] * (r / a);
            let t = temps[i];
            let black = sigma * t.powi(4);
            rhs[i] = -(c * e * black);
            if newton {
                rhs_d[i] = rhs[i] * (4.0 / t);
            }
        }
        if let Some(rad) = radiators {
            let (powers, _) = check_for_radiators(ctx, false)?;
            for (i, &el) in self.surfaces.iter().enumerate() {
                if let Some(f) = rad.factors(el) {
                    let a = abso[i];
                    let r = 1.0 - a;
                    let c = self.rel_areas[i] * (r / a);
                    let mut s = 0.0;
                    for (x, p) in f.iter().zip(&powers) {
                        s += x * p;
                    }
                    rhs[i] -= c * r * s;
                }
            }
        }
        let mut sol = vec![0.0; n];
        self.linear_solve(Some(ctx.comm), &mut vals, &mut diag, &mut sol, &mut rhs, true)?;
        let sol_d = if newton {
            let mut x = vec![0.0; n];
            self.linear_solve(Some(ctx.comm), &mut vals, &mut diag, &mut x, &mut rhs_d, false)?;
            Some(x)
        } else {
            None
        };
        self.update(&sol, sol_d.as_deref(), None);
        Ok(())
    }

    /// `TabulateSpectralEmissivity` (not `SimpleTdep`): the emissivities
    /// and absorptivities with every value of `Temperature` set to `trad`.
    fn spectral_emissivity(
        &self,
        ctx: &mut SolverCtx<'_>,
        trad: f64,
        radiator: bool,
    ) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
        let missing = || SolverError::fatal("TabulateSpectralEmissivity", "no variable Temperature".to_string());
        let saved = {
            let t = ctx.variable_mut("Temperature").ok_or_else(missing)?;
            let saved = t.values.to_vec();
            t.values.iter_mut().for_each(|v| *v = trad);
            saved
        };
        let keys: &[&str] = if radiator {
            &["Radiator Absorptivity", "Absorptivity"]
        } else {
            &["Absorptivity"]
        };
        let mut out = (Vec::new(), Vec::new());
        let mut res = Ok(());
        for &e in &self.surfaces {
            match tabulate_emissivity(ctx, e, keys) {
                Ok((em, ab, _)) => {
                    out.0.push(em);
                    out.1.push(ab);
                }
                Err(err) => {
                    res = Err(err);
                    break;
                }
            }
        }
        ctx.variable_mut("Temperature")
            .ok_or_else(missing)?
            .values
            .copy_from_slice(&saved);
        res.map(|()| out)
    }

    /// `SpectralRadiosity`: the radiosity summed over temperature intervals
    /// of `Spectral dT`, each surface weighted by its distance to the
    /// interval's temperature, then over the radiator temperatures.
    fn spectral_radiosity(
        &mut self,
        ctx: &mut SolverCtx<'_>,
        newton: bool,
        radiators: Option<&Radiators>,
        sigma: f64,
        temps: &[f64],
    ) -> Result<(), SolverError> {
        const SR: &str = "SpectralRadiosity";
        let n = self.surfaces.len();
        let tmin = temps.iter().copied().fold(f64::INFINITY, f64::min);
        let tmax = temps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if tmin < 0.0 {
            return Err(SolverError::fatal(SR, "Negative temperature not a good starting point!".to_string()));
        }
        let dt = ctx
            .creal(ctx.params(), "Spectral dT")?
            .ok_or_else(|| SolverError::fatal("ListGetCReal", "Requested property: [Spectral dT], not found".to_string()))?;
        let kmin = (tmin / dt).floor() as i64;
        let kmax = (tmax / dt).ceil() as i64;
        ctx.info(SR, &format!("Going through discrete intervals: {kmin}-{kmax}"), 4);

        let mut sol = vec![0.0; n];
        let mut sol_d = vec![0.0; n];
        let mut eff_abs = vec![0.0; n];
        let mut eff_temp = vec![0.0; n];
        let mut tmp = vec![0.0; n];
        let mut vals = vec![0.0; self.cols.len()];
        let mut diag = vec![0.0; n];
        let mut rhs = vec![0.0; n];
        let mut totsum = 0.0;
        for k in kmin..=kmax {
            let kf = k as f64;
            let mut qsum = 0.0;
            for &t in temps {
                let q = t / dt - kf;
                if q.abs() < 1.0 {
                    qsum += 1.0 - q.abs();
                }
            }
            if qsum < 1.0e-6 {
                continue;
            }
            diag.iter_mut().for_each(|d| *d = 0.0);
            rhs.iter_mut().for_each(|r| *r = 0.0);
            let trad = kf * dt;
            let (emis, abso) = self.spectral_emissivity(ctx, trad, false)?;
            self.assembly(&abso, &mut vals, &mut diag);
            for i in 0..n {
                let t = temps[i];
                let q = t / dt - kf;
                if q.abs() < 1.0 {
                    let black = sigma * t.powi(4);
                    let (e, a) = (emis[i], abso[i]);
                    let r = 1.0 - a;
                    let c = self.rel_areas[i] * (r / a);
                    let q = 1.0 - q.abs();
                    rhs[i] = -(q * c * e * black);
                    let s = -(q * e * a / r * black);
                    sol[i] += s;
                    if newton {
                        sol_d[i] += 4.0 * s / t;
                    }
                    eff_temp[i] += trad * s;
                    eff_abs[i] += emis[i] * s;
                }
            }
            totsum += qsum;
            self.linear_solve(Some(ctx.comm), &mut vals, &mut diag, &mut tmp, &mut rhs, true)?;
            // ApproxNewton: only the surface's own dependence.
            let w = 4.0 / trad;
            for i in 0..n {
                sol[i] += tmp[i];
                if newton {
                    sol_d[i] += w * tmp[i];
                }
                eff_temp[i] += trad * tmp[i];
                eff_abs[i] += emis[i] * tmp[i];
            }
        }
        ctx.info(
            SR,
            &format!("Checksum for radiosity sources: {}", totsum / n as f64),
            5,
        );

        if let Some(rad) = radiators {
            let (powers, rtemps) = check_for_radiators(ctx, true)?;
            // The radiators in sets of equal temperature.
            let mut set = vec![0usize; rtemps.len()];
            let mut nsets = 0;
            for i in 0..rtemps.len() {
                if set[i] > 0 {
                    continue;
                }
                nsets += 1;
                set[i] = nsets;
                for j in i + 1..rtemps.len() {
                    if (rtemps[i] - rtemps[j]).abs() < 1.0e-6 {
                        set[j] = set[i];
                    }
                }
            }
            for k in 1..=nsets {
                let trad = rtemps[set.iter().rposition(|&s| s == k).expect("a radiator of the set")];
                diag.iter_mut().for_each(|d| *d = 0.0);
                rhs.iter_mut().for_each(|r| *r = 0.0);
                let (emis, abso) = self.spectral_emissivity(ctx, trad, true)?;
                self.assembly(&abso, &mut vals, &mut diag);
                for (i, &el) in self.surfaces.iter().enumerate() {
                    if let Some(f) = rad.factors(el) {
                        let a = abso[i];
                        let r = 1.0 - a;
                        let c = self.rel_areas[i] * (r / a);
                        for j in (0..set.len()).filter(|&j| set[j] == k) {
                            rhs[i] -= c * r * f[j] * powers[j];
                        }
                    }
                }
                self.linear_solve(Some(ctx.comm), &mut vals, &mut diag, &mut tmp, &mut rhs, true)?;
                for i in 0..n {
                    sol[i] += tmp[i];
                    eff_temp[i] += trad * tmp[i];
                    eff_abs[i] += emis[i] * tmp[i];
                }
            }
        }

        for i in 0..n {
            eff_abs[i] /= sol[i];
            eff_temp[i] /= sol[i];
        }
        self.update(&sol, newton.then_some(&sol_d[..]), Some((&eff_abs, &eff_temp)));
        Ok(())
    }

    /// `RadiationLinearSolver` (serial): scale the matrix to a unit
    /// diagonal (`scale`, else reuse the scaled `vals` and the square roots
    /// in `diag`) and the right-hand side to unit norm, solve, unscale.
    ///
    /// In a partitioned run every rank holds all the surfaces (the imported
    /// ones too, in the same global order); Elmer solves on the first
    /// active task and sends its solution to the others (by global element
    /// index), which here is rank 0's `x` summed with zeros.
    fn linear_solve(
        &self,
        comm: Option<&dyn elmer_core::Communicator>,
        vals: &mut [f64],
        diag: &mut [f64],
        x: &mut [f64],
        b: &mut [f64],
        scale: bool,
    ) -> Result<(), SolverError> {
        let n = diag.len();
        if scale {
            diag.iter_mut().for_each(|d| *d = (1.0 / d.abs()).sqrt());
            for i in 0..n {
                for k in self.row_ptr[i]..self.row_ptr[i + 1] {
                    vals[k] = vals[k] * diag[i] * diag[self.cols[k]];
                }
            }
        }
        for i in 0..n {
            b[i] *= diag[i];
        }
        let mut ss = 0.0;
        for v in b.iter() {
            ss += v * v;
        }
        let bscal = ss.sqrt();
        b.iter_mut().for_each(|v| *v /= bscal);
        x.iter_mut().for_each(|v| *v = 0.0);
        if self.iterative {
            radiation_cg(&self.row_ptr, &self.cols, vals, x, b, self.eps, self.max_iter)?;
        } else {
            // DirectSolver with the radiation solver's `Linear System Direct
            // Method` (InitRadiationSolver: Umfpack unless given).
            let mut rp = ParamMap::default();
            rp.insert("Linear System Direct Method", Value::Str(self.direct_method.clone()));
            let mut direct = elmer_solver::linsys::direct_solver(&rp)?;
            let a = CsrMatrix {
                nrows: n,
                ncols: n,
                row_ptr: self.row_ptr.clone(),
                col_idx: self.cols.iter().map(|&c| c as u32).collect(),
                values: vals.to_vec(),
                diag: None,
            };
            direct
                .factor(&a)
                .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
            x.copy_from_slice(b);
            direct
                .solve_in_place(x)
                .map_err(|e| SolverError::fatal(CALLER, e.to_string()))?;
        }
        for i in 0..n {
            x[i] = x[i] * bscal * diag[i];
        }
        if let Some(c) = comm.filter(|c| c.size() > 1) {
            if c.rank() != 0 {
                x.iter_mut().for_each(|v| *v = 0.0);
            }
            c.sum_f64(x);
        }
        Ok(())
    }

    /// `UpdateRadiosityFactors`.
    fn update(&mut self, sol: &[f64], sol_d: Option<&[f64]>, eff: Option<(&[f64], &[f64])>) {
        for (i, &e) in self.surfaces.iter().enumerate() {
            let f = self.fact.entry(e.0).or_insert([0.0; 4]);
            f[0] = sol[i];
            if let Some(d) = sol_d {
                f[1] = d[i];
            }
            if let Some((a, t)) = eff {
                f[2] = a[i];
                f[3] = t[i];
            }
        }
    }

    /// `CalculateRadiosityFields(Pre=.TRUE.)`: on the first call the
    /// fields of `Calculate Radiosity Fields` are made, later the
    /// accumulated ones are zeroed.
    pub(crate) fn pre_fields(&mut self, ctx: &mut SolverCtx<'_>) -> Result<(), SolverError> {
        match &self.fields {
            None => {
                self.fields = Some(None);
                if ctx.params().logical("Calculate Radiosity Fields") != Some(true) {
                    return Ok(());
                }
                let mut mark = vec![false; ctx.mesh.n_nodes()];
                // The mesh's boundary elements: in a partitioned run with the
                // imported radiating surfaces (RadiationParallelMeshDistribute).
                let bnd: Vec<ElemId> = ctx.boundary_elements().chain(ctx.foreign_boundary_elements()).collect();
                for e in bnd {
                    let Some(bc) = ctx.bc_params(e) else {
                        continue;
                    };
                    if bc.get("Radiation").is_some() || bc.get("Radiator").is_some() {
                        for &k in ctx.mesh.element(e).nodes {
                            mark[k as usize] = true;
                        }
                    }
                }
                let mut size = 0u32;
                let perm: Vec<u32> = mark
                    .iter()
                    .map(|&m| {
                        if m {
                            size += 1;
                            size - 1
                        } else {
                            NO_DOF
                        }
                    })
                    .collect();
                if size == 0 {
                    return Ok(());
                }
                let perm: Arc<[u32]> = perm.into();
                for (k, name) in FIELDS.iter().enumerate() {
                    if ctx.variable(name).is_some() {
                        return Err(unsupported(&format!("Calculate Radiosity Fields with a variable \"{name}\" already present")));
                    }
                    let mut v = Variable::new(name, FieldKind::Nodal, 1, Some(perm.clone()), vec![0.0; size as usize]);
                    v.output = k > 0;
                    v.secondary = k > 0;
                    ctx.sim.vars.add(v)?;
                }
                self.fields = Some(Some(perm));
            }
            Some(Some(_)) => {
                let names: &[&str] = if self.spectral { &FIELDS } else { &FIELDS[..2] };
                for name in names {
                    if let Some(v) = ctx.variable_mut(name) {
                        v.values.iter_mut().for_each(|x| *x = 0.0);
                    }
                }
            }
            Some(None) => {}
        }
        Ok(())
    }

    /// `CalculateRadiosityFields(Pre=.FALSE.)`: the accumulated fields
    /// divided by their weights.
    pub(crate) fn post_fields(&self, ctx: &mut SolverCtx<'_>) {
        if !matches!(self.fields, Some(Some(_))) {
            return;
        }
        let weight = match ctx.variable("Radiation Weight") {
            Some(w) => w.values.to_vec(),
            None => return,
        };
        let names: &[&str] = if self.spectral { &FIELDS[1..] } else { &FIELDS[1..2] };
        for name in names {
            if let Some(v) = ctx.variable_mut(name) {
                for (x, &w) in v.values.iter_mut().zip(&weight) {
                    if w > f64::EPSILON {
                        *x /= w;
                    }
                }
            }
        }
    }

    /// The radiosity branch of `LocalMatrixDiffuseGray` for boundary
    /// element `e`: the radiosity `Fact(1)` as the load and the surface's
    /// own emission as the coefficient (Newton: with their linearisation
    /// and `Fact(2)`), added straight to the system; and the sums of
    /// `CalculateRadiosityFields`.
    pub(crate) fn assemble(
        &self,
        ctx: &mut SolverCtx<'_>,
        basis: &dyn ElementBasis,
        quad: &dyn Quadrature,
        e: ElemId,
        newton: bool,
        stefan: f64,
    ) -> Result<(), SolverError> {
        const HS: &str = "HeatSolver";
        let fact = *self
            .fact
            .get(&e.0)
            .ok_or_else(|| SolverError::fatal(HS, "Radiation factors not calculated for boundary!".to_string()))?;
        let (emis, _, refl) = optical(ctx, e)?;
        let bc = ctx.bc_params(e).expect("radiating elements have a condition");
        if bc.logical("Radiation Boundary Open") == Some(true) {
            return Err(SolverError::fatal(HS, "Radiosity model not yet working with open boundaries!".to_string()));
        }
        if refl < f64::EPSILON {
            return Err(SolverError::fatal(
                HS,
                "Radiosity Model does not work for zero reflectivity (emissivity one)!".to_string(),
            ));
        }
        let emis1 = if self.spectral { emis } else { emis / refl };

        let el = ctx.mesh.element(e);
        let n = el.nodes.len();
        let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&nd| ctx.mesh.coord(nd)).collect();
        let mut slots = Vec::new();
        radiation_slots(ctx, e, &mut slots)?;
        let temps: Vec<f64> = {
            let f = ctx.primary().expect("heat solver has a variable");
            slots.iter().map(|&s| f.values[s as usize]).collect()
        };
        let axisym = ctx.simulation_params().string("coordinate system").is_some_and(|c| {
            let c = elmer_core::normalize_key(c);
            c == "axi symmetric" || c == "cylindric symmetric"
        });

        let t = temps.iter().sum::<f64>() / n as f64;
        let t3 = t.powi(3);
        let (load, coeff) = if newton {
            let mut load = (3.0 * emis1 * t3 * stefan - fact[1]) * t + fact[0];
            let mut coeff = 4.0 * emis1 * t3 * stefan - fact[1];
            if let Some(rx) = self.relax {
                load = rx * load + (1.0 - rx) * fact[0];
                coeff = rx * coeff + (1.0 - rx) * emis1 * stefan * t3;
            }
            (load, coeff)
        } else {
            (fact[0], emis1 * stefan * t3)
        };

        let mut stiff = vec![0.0; n * n];
        let mut force = vec![0.0; n];
        let mut base = vec![0.0; n];
        let mut be = BasisEval::default();
        for qp in &quad.gauss_points(el.etype, None) {
            basis
                .eval(el.etype, &xyz, qp.uvw, &mut be)
                .map_err(|err| SolverError::fatal(HS, format!("{err:?}")))?;
            let mut s = be.det_j * qp.weight;
            if axisym {
                s *= be.basis[..n].iter().zip(&xyz).map(|(b, x)| b * x[0]).sum::<f64>();
            }
            let phi = &be.basis[..n];
            for p in 0..n {
                for q in 0..n {
                    stiff[p * n + q] += s * phi[p] * phi[q] * coeff;
                }
                force[p] += s * phi[p] * load;
                base[p] += s * phi[p];
            }
        }

        // CalculateRadiosityFields' sums (PostCalc).
        if let Some(Some(perm)) = &self.fields {
            let ep: Vec<u32> = el.nodes.iter().map(|&k| perm[k as usize]).collect();
            if ep.iter().all(|&k| k != NO_DOF) {
                if let Some(v) = ctx.variable_mut(FIELDS[0]) {
                    for (&k, b) in ep.iter().zip(&base) {
                        v.values[k as usize] += b;
                    }
                }
                let mut add = |name: &str, f: f64| {
                    if let Some(v) = ctx.variable_mut(name) {
                        for (&k, b) in ep.iter().zip(&base) {
                            v.values[k as usize] += f * b;
                        }
                    }
                };
                add(FIELDS[1], fact[0]);
                if self.spectral {
                    add(FIELDS[3], emis);
                    add(FIELDS[2], fact[2]);
                    add(FIELDS[4], fact[3]);
                }
            }
        }

        let sys = ctx
            .system_mut()
            .ok_or_else(|| SolverError::fatal(CALLER, "no assembled system".to_string()))?;
        for p in 0..n {
            for q in 0..n {
                add_entry(&mut sys.matrix, slots[p] as usize, slots[q] as usize, stiff[p * n + q])?;
            }
            sys.rhs[slots[p] as usize] += force[p];
        }
        Ok(())
    }
}

/// `CheckForRadiators`: the radiator powers (`Radiator Power`, one value
/// or one per radiator, else `Radiator Power i`) and, with `temps`, the
/// radiator temperatures likewise, from the first body force with
/// `Radiator Coordinates`, else the solver section.
/// In a partitioned run every rank holds the imported surfaces' nodes,
/// shared with the partition that owns them, which RadiationFactors reads
/// with the owners' temperatures (the imported nodes carry their owners'
/// initial condition and solution). The owners' values are written into
/// this rank's copies of the imported surfaces' nodes: the sum over the
/// holders of each node's owned copy, the others zero. Collective.
fn sync_imported_temperatures(ctx: &mut SolverCtx<'_>, surfaces: &[ElemId]) -> Result<(), SolverError> {
    let Some(owned) = ctx.node_owned().map(<[bool]>::to_vec) else { return Ok(()) };
    let imported: Vec<ElemId> = ctx.foreign_boundary_elements().filter(|e| surfaces.contains(e)).collect();
    let f = ctx.primary().expect("heat solver has a variable");
    if f.dofs != 1 {
        return Err(unsupported("the radiosity model of a partitioned run with more than one dof per node"));
    }
    let slot = |n: usize| -> Option<usize> {
        match f.perm {
            Some(p) => (p[n] != NO_DOF).then(|| p[n] as usize),
            None => Some(n),
        }
    };
    let mut v = vec![0.0; owned.len()];
    for (n, x) in v.iter_mut().enumerate() {
        if owned[n] {
            if let Some(k) = slot(n) {
                *x = f.values[k];
            }
        }
    }
    let mut nodes: Vec<u32> = imported.iter().flat_map(|&e| ctx.mesh.element(e).nodes.iter().copied()).collect();
    nodes.sort_unstable();
    nodes.dedup();
    let slots: Vec<(usize, Option<usize>)> = nodes.iter().map(|&n| (n as usize, slot(n as usize))).collect();
    ctx.nodes_sum(&mut v)?;
    let f = ctx.primary_mut().expect("heat solver has a variable");
    for (n, k) in slots {
        if let (Some(k), false) = (k, owned[n]) {
            f.values[k] = v[n];
        }
    }
    Ok(())
}

fn check_for_radiators(ctx: &SolverCtx<'_>, temps: bool) -> Result<(Vec<f64>, Vec<f64>), SolverError> {
    let list = ctx
        .sim
        .model
        .body_forces
        .iter()
        .find(|b| b.get("Radiator Coordinates").is_some())
        .unwrap_or_else(|| ctx.params());
    let Some(Value::Real { rows: n, .. }) = list.get("Radiator Coordinates") else {
        return Ok((Vec::new(), Vec::new()));
    };
    let n = *n;
    let values = |base: &str, caller: &str| -> Result<Vec<f64>, SolverError> {
        if let Some(Value::Real { rows, cols, data }) = list.get(base) {
            return if *rows == 1 {
                Ok(vec![data[0]; n])
            } else if *rows == n {
                Ok((0..n).map(|i| data[i * cols]).collect())
            } else {
                Err(SolverError::fatal(
                    caller,
                    "Mismatch between size of \"Radiator Coordinates\" and \"Radiator Power\"".to_string(),
                ))
            };
        }
        (1..=n)
            .map(|t| {
                let key = format!("{base} {t}");
                ctx.creal(list, &key)?.ok_or_else(|| {
                    SolverError::fatal("ListGetCReal", format!("Requested property: [{key}], not found"))
                })
            })
            .collect()
    };
    let powers = values("Radiator Power", "ConstantRadiosity")?;
    let t = if temps {
        values("Radiator Temperature", "SpectralRadiosity")?
    } else {
        Vec::new()
    };
    Ok((powers, t))
}

/// `CRS_MatrixVectorMultiply`: `v = A u` for the radiation matrix, whose
/// `ndeg` is 1 (`CRS_CreateMatrix(n, ..., 1, ...)`): each row's entries in
/// groups of four into four accumulators, the tail into the first, summed
/// as `((r1 + r2) + r3) + r4` (the loop of `elmer_sparse::spmv`).
fn matvec(row_ptr: &[usize], cols: &[usize], a: &[f64], u: &[f64], v: &mut [f64]) {
    for (i, out) in v.iter_mut().enumerate() {
        let (lo, hi) = (row_ptr[i], row_ptr[i + 1]);
        let mut r = [0.0; 4];
        let mut k = lo;
        while k + 4 <= hi {
            for (q, rq) in r.iter_mut().enumerate() {
                *rq += u[cols[k + q]] * a[k + q];
            }
            k += 4;
        }
        while k < hi {
            r[0] += u[cols[k]] * a[k];
            k += 1;
        }
        *out = r[0] + r[1] + r[2] + r[3];
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b) {
        s += x * y;
    }
    s
}

/// `RadiationCG`: plain conjugate gradients from `x`, to `|r|^2 < eps^2`,
/// at most `max_iter` steps; prints the iteration count and the true
/// residual norm as `'(I8,E11.4)'` unless `x` already solves the system.
fn radiation_cg(
    row_ptr: &[usize],
    cols: &[usize],
    a: &[f64],
    x: &mut [f64],
    b: &[f64],
    eps: f64,
    max_iter: usize,
) -> Result<(), SolverError> {
    let n = b.len();
    let eps2 = eps * eps;
    let mut r = vec![0.0; n];
    matvec(row_ptr, cols, a, x, &mut r);
    for (ri, bi) in r.iter_mut().zip(b) {
        *ri = bi - *ri;
    }
    if dot(&r, &r) < eps2 {
        return Ok(());
    }
    let mut p = vec![0.0; n];
    let mut q = vec![0.0; n];
    let mut oldrho = 0.0;
    let mut iter = 1;
    while iter <= max_iter {
        let rho = dot(&r, &r);
        if rho == 0.0 {
            return Err(SolverError::fatal("RadiationCG", "CG, rho=0".to_string()));
        }
        if iter == 1 {
            p.copy_from_slice(&r);
        } else {
            let beta = rho / oldrho;
            for (pi, ri) in p.iter_mut().zip(&r) {
                *pi = ri + beta * *pi;
            }
        }
        matvec(row_ptr, cols, a, &p, &mut q);
        let alpha = rho / dot(&p, &q);
        for i in 0..n {
            x[i] += alpha * p[i];
        }
        for i in 0..n {
            r[i] -= alpha * q[i];
        }
        if dot(&r, &r) < eps2 {
            break;
        }
        oldrho = rho;
        iter += 1;
    }
    matvec(row_ptr, cols, a, x, &mut r);
    for (ri, bi) in r.iter_mut().zip(b) {
        *ri = bi - *ri;
    }
    let residual = dot(&r, &r).sqrt();
    println!("{}", elmer_solver::elmer_krylov::iteration_line(iter, residual));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// CG on a small SPD system reaches the solution and leaves the
    /// matrix-free residual below the tolerance.
    #[test]
    fn radiation_cg_solves_spd_system() {
        // [4 1 0; 1 3 1; 0 1 2]
        let row_ptr = vec![0, 2, 5, 7];
        let cols = vec![0, 1, 0, 1, 2, 1, 2];
        let a = vec![4.0, 1.0, 1.0, 3.0, 1.0, 1.0, 2.0];
        let b = vec![1.0, 2.0, 3.0];
        let mut x = vec![0.0; 3];
        radiation_cg(&row_ptr, &cols, &a, &mut x, &b, 1.0e-12, 100).unwrap();
        let mut r = vec![0.0; 3];
        matvec(&row_ptr, &cols, &a, &x, &mut r);
        for (ri, bi) in r.iter().zip(&b) {
            assert!((ri - bi).abs() < 1.0e-11, "{r:?}");
        }
    }

    /// CRS_MatrixVectorMultiply's order: a row of five entries is
    /// `(a1 + a5) + a2 + a3 + a4`, not a left to right sum.
    #[test]
    fn matvec_four_accumulators() {
        let row_ptr = vec![0, 5];
        let cols = vec![0, 1, 2, 3, 4];
        let a = vec![1.0, 1.0e16, -1.0e16, 0.0, 1.0];
        let u = vec![1.0; 5];
        let mut v = vec![0.0];
        matvec(&row_ptr, &cols, &a, &u, &mut v);
        let left_to_right = 1.0 + 1.0e16 - 1.0e16 + 0.0 + 1.0;
        assert_eq!(v[0], (((1.0 + 1.0) + 1.0e16) + -1.0e16) + 0.0);
        assert_ne!(v[0], left_to_right);
    }

    /// An initial guess that already solves the system returns at once.
    #[test]
    fn radiation_cg_exact_start() {
        let row_ptr = vec![0, 1, 2];
        let cols = vec![0, 1];
        let a = vec![2.0, 4.0];
        let b = vec![2.0, 4.0];
        let mut x = vec![1.0, 1.0];
        radiation_cg(&row_ptr, &cols, &a, &mut x, &b, 1.0e-8, 10).unwrap();
        assert_eq!(x, vec![1.0, 1.0]);
    }

    fn two_surfaces() -> Radiosity {
        Radiosity {
            spectral: false,
            surfaces: vec![ElemId(0), ElemId(1)],
            rel_areas: vec![1.0, 0.5],
            rows: vec![vec![(1, 0.5)], vec![(0, 0.25), (1, 0.25)]],
            row_ptr: vec![0, 2, 4],
            cols: vec![0, 1, 0, 1],
            at: vec![vec![1], vec![2, 3]],
            diag_at: vec![0, 3],
            iterative: true,
            direct_method: "umfpack".into(),
            eps: 1.0e-12,
            max_iter: 100,
            relax: None,
            fact: HashMap::new(),
            fields: None,
        }
    }

    /// RadiosityAssembly: `r F (r/a)(rj/aj)` off the diagonal, the self
    /// view plus `-RelAreas (r/a)^2` on it.
    #[test]
    fn radiosity_assembly_entries() {
        let rad = two_surfaces();
        let abso = [0.5, 0.8];
        let mut vals = vec![0.0; 4];
        let mut diag = vec![0.0; 2];
        rad.assembly(&abso, &mut vals, &mut diag);
        let (r0, r1) = (0.5, 1.0 - 0.8);
        let (ra0, ra1) = (r0 / 0.5, r1 / 0.8);
        assert_eq!(diag, vec![-(1.0 * (ra0 * ra0)), -(0.5 * (ra1 * ra1))]);
        assert_eq!(vals[0], diag[0]);
        assert_eq!(vals[1], r0 * 0.5 * (ra0 * r1 / 0.8));
        assert_eq!(vals[2], r1 * 0.25 * (ra1 * r0 / 0.5));
        assert_eq!(vals[3], r1 * 0.25 * (ra1 * r1 / 0.8) + diag[1]);
    }

    /// RadiationLinearSolver: the scaled solve gives the solution of the
    /// unscaled system, and the unscaled second solve reuses the scaling.
    #[test]
    fn scaled_solve_matches_unscaled_system() {
        let rad = two_surfaces();
        let abso = [0.5, 0.8];
        let mut vals = vec![0.0; 4];
        let mut diag = vec![0.0; 2];
        rad.assembly(&abso, &mut vals, &mut diag);
        // Make it symmetric negative definite as the radiosity matrix is.
        vals[2] = vals[1];
        let orig = vals.clone();
        let b = vec![-1.0, -2.0];
        let mut rhs = b.clone();
        let mut x = vec![0.0; 2];
        rad.linear_solve(None, &mut vals, &mut diag, &mut x, &mut rhs, true).unwrap();
        let mut ax = vec![0.0; 2];
        matvec(&rad.row_ptr, &rad.cols, &orig, &x, &mut ax);
        for (u, v) in ax.iter().zip(&b) {
            assert!((u - v).abs() < 1.0e-10 * v.abs(), "{ax:?}");
        }
        let mut rhs2 = b.clone();
        let mut x2 = vec![0.0; 2];
        rad.linear_solve(None, &mut vals, &mut diag, &mut x2, &mut rhs2, false).unwrap();
        for (u, v) in x.iter().zip(&x2) {
            assert!((u - v).abs() < 1.0e-10 * v.abs());
        }
    }
}
