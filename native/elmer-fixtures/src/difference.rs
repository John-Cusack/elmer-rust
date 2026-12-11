//! `L2norm/Difference.f90`: `SUBROUTINE DifferenceSolver`, the difference
//! of two scalar fields (`F1`, `F2`, read with `VariableGet( Solver % Mesh %
//! Variables, Name )`, so a field of another mesh comes interpolated onto
//! the solver's mesh) and the L2 / H1-seminorms of the fields and of their
//! difference, printed.
//!
//! [`init_section`] lists `F1` and `F2` under the section's internal
//! [`elmer_solver::multimesh::INTERPOLATED_FIELD_KEY`] `1..2`, for which
//! the framework keeps the interpolated copies of fields of other meshes.
//!
//! `Difference % Values = F1 % Values - F2 % Values` subtracts the value
//! arrays as they are stored, whatever their permutations (Difference.f90:
//! 112); the norms take each field at the element's nodes through its own
//! `Perm` (`GetScalarLocalSolution`) on `GaussPoints(Element)`.

use elmer_core::{BasisEval, ElemId, ElementType, ParamMap, Params, Value};
use elmer_solver::{Solver, SolverCtx, SolverError, VarHandle};

use crate::udf::list_real;

const CALLER: &str = "DifferenceSolve";

/// The section edit: `F1`, `F2` under `INTERPOLATED_FIELD_KEY 1..2`.
pub fn init_section(p: &mut ParamMap) {
    for (k, key) in ["f1", "f2"].iter().enumerate() {
        if let Some(name) = p.string(key).map(str::to_string) {
            p.insert(&format!("{} {}", elmer_solver::multimesh::INTERPOLATED_FIELD_KEY, k + 1), Value::Str(name));
        }
    }
}

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(Difference))
}

struct Difference;

/// A scalar field's values in storage order and its `Perm`.
struct Field {
    values: Vec<f64>,
    perm: Option<Vec<u32>>,
}

impl Field {
    /// `GetScalarLocalSolution` at node `k`: zero without a dof.
    fn at(&self, k: u32) -> f64 {
        let j = match &self.perm {
            Some(p) => match p.get(k as usize) {
                Some(&j) if j != elmer_core::NO_DOF => j as usize,
                _ => return 0.0,
            },
            None => k as usize,
        };
        self.values.get(j).copied().unwrap_or(0.0)
    }
}

/// `VariableGet( Solver % Mesh % Variables, name )`.
fn field(ctx: &SolverCtx<'_>, key: &str, label: &str) -> Result<Field, SolverError> {
    let name = ctx
        .params()
        .string(key)
        .map(str::to_string)
        .ok_or_else(|| SolverError::fatal(CALLER, format!(" {label} not found (name unspecified)")))?;
    let vars = &ctx.sim.vars;
    let not_found = || SolverError::fatal(CALLER, format!(" {label} not found: {}", name.trim()));
    let f = match vars.resolve(&name).ok_or_else(not_found)? {
        VarHandle::Primary(id) => {
            let v = vars.by_id(id);
            if v.dofs != 1 {
                return Err(SolverError::Unsupported(format!("{CALLER}: '{name}' with {} components", v.dofs)));
            }
            Field { values: v.values.to_vec(), perm: v.perm.as_deref().map(<[u32]>::to_vec) }
        }
        VarHandle::Component { parent, component } => {
            let v = vars.by_id(parent);
            let d = v.dofs;
            Field {
                values: (0..v.values.len() / d).map(|i| v.values[d * i + component]).collect(),
                perm: v.perm.as_deref().map(<[u32]>::to_vec),
            }
        }
    };
    Ok(f)
}

impl Solver for Difference {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        let mesh_name = ctx.params().string("mesh").unwrap_or("").trim_matches('"').trim().to_string();
        ctx.info(CALLER, &format!(" Functions are interpolated using mesh: {mesh_name}"), 4);
        let f1 = field(ctx, "f1", "F1")?;
        let n1 = ctx.params().string("f1").unwrap_or("").to_ascii_lowercase();
        ctx.info(CALLER, &format!(" F1: \"{}\" interpolated on {mesh_name}", n1.trim()), 4);
        let f2 = field(ctx, "f2", "F2")?;
        let n2 = ctx.params().string("f2").unwrap_or("").to_ascii_lowercase();
        ctx.info(CALLER, &format!(" F2: \"{}\" interpolated on {mesh_name}", n2.trim()), 4);

        // Difference % Values = F1 % Values - F2 % Values.
        let sid = ctx.solver_id();
        let id = ctx
            .sim
            .slots
            .iter()
            .find(|s| s.id == sid)
            .and_then(|s| s.variable)
            .ok_or_else(|| SolverError::fatal(CALLER, "solver has no variable"))?;
        {
            let d = ctx.sim.vars.by_id_mut(id);
            let n = d.values.len();
            if f1.values.len() != n || f2.values.len() != n {
                return Err(SolverError::fatal(CALLER, "fields of different sizes"));
            }
            for i in 0..n {
                d.values[i] = f1.values[i] - f2.values[i];
            }
            d.values_changed = true;
        }

        // The norms.
        let mut l2 = [0.0f64; 3];
        let mut h1 = [0.0f64; 3];
        let nbulk = ctx.mesh.n_bulk();
        let active: Vec<ElemId> = ctx.active_elements().filter(|e| (e.0 as usize) < nbulk).collect();
        let cdim = ctx.mesh.dim();
        let mut st = elmer_fe::MetricStatus::default();
        let mut be = BasisEval::default();
        for &e in &active {
            let el = ctx.mesh.element(e);
            let n = el.nodes.len();
            let xyz: Vec<[f64; 3]> = el.nodes.iter().map(|&k| ctx.mesh.coord(k)).collect();
            let a: Vec<f64> = el.nodes.iter().map(|&k| f1.at(k)).collect();
            let b: Vec<f64> = el.nodes.iter().map(|&k| f2.at(k)).collect();
            let def = elmer_fe::element_type(el.etype.0).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let rule = elmer_fe::quadrature::gauss_points(ElementType(el.etype.0), None).map_err(|m| SolverError::fatal(CALLER, m.to_string()))?;
            let mut l2loc = [0.0f64; 3];
            let mut h1loc = [0.0f64; 3];
            for t in 0..rule.len() {
                elmer_fe::element_info(def, &xyz, [rule.u[t], rule.v[t], rule.w[t]], cdim, &mut st, &mut be)
                    .map_err(|m| SolverError::fatal("ElementInfo", m.to_string()))?;
                let (mut fa, mut fb) = (0.0, 0.0);
                for i in 0..n {
                    fa += a[i] * be.basis[i];
                }
                for i in 0..n {
                    fb += b[i] * be.basis[i];
                }
                let grad = |f: &[f64]| -> [f64; 3] {
                    std::array::from_fn(|c| {
                        let mut s = 0.0;
                        for i in 0..n {
                            s += be.dbasis_dx[i][c] * f[i];
                        }
                        s
                    })
                };
                let (ga, gb) = (grad(&a), grad(&b));
                let w = rule.s[t] * be.det_j;
                l2loc[0] += (fa - fb).powi(2) * w;
                l2loc[1] += fa.powi(2) * w;
                l2loc[2] += fb.powi(2) * w;
                for c in 0..3 {
                    h1loc[0] += (ga[c] - gb[c]).powi(2) * w;
                    h1loc[1] += ga[c].powi(2) * w;
                    h1loc[2] += gb[c].powi(2) * w;
                }
            }
            for k in 0..3 {
                l2[k] += l2loc[k];
                h1[k] += h1loc[k];
            }
        }
        let [l2d, l2a, l2b] = l2.map(f64::sqrt);
        let [h1d, h1a, h1b] = h1.map(f64::sqrt);
        for (label, x) in [
            (" || F1 - F2 || =", l2d),
            (" || F1 || =", l2a),
            (" || F2 || =", l2b),
            (" || grad(F1 - F2) || =", h1d),
            (" || grad F1 || =", h1a),
            (" || grad F2 || =", h1b),
        ] {
            ctx.info(CALLER, &format!("{label}{}", list_real(x)), 4);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use elmer_solver::multimesh::INTERPOLATED_FIELD_KEY;

    /// A sif that spells the key (UTF-8 `→` inside quotes) reads as
    /// Latin-1 and gives another key.
    #[test]
    fn a_sif_cannot_spell_the_interpolated_field_key() {
        let dir = std::env::temp_dir().join(format!("elmer-interp-key-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sif = dir.join("case.sif");
        std::fs::write(&sif, format!("Header\nEnd\nSolver 1\n  \"{INTERPOLATED_FIELD_KEY} 1\" = String \"u\"\nEnd\n")).unwrap();
        let parsed = elmer_sif::parse_file(sif.to_str().unwrap()).unwrap();
        let p = elmer_sif::section_to_param_map(&parsed.sif.runs[0].solvers[0]);
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(p.0.len(), 1);
        assert!(p.0.keys().all(|k| !k.starts_with(INTERPOLATED_FIELD_KEY)));
    }
}
