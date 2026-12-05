//! `GaussPointsAdapt` (SolverBasics.F90:4530-5008) for the nodal elements
//! of a solver: `Number of Integration Points`, `Relative Integration
//! Order` (`Bulk` / `Boundary` over the plain one), `Element Integration
//! Points`, and the adaptive rule of `Adaptive Integration Variable`: an
//! element whose corner values of that nodal variable reach into `[Lower
//! Limit, Upper Limit]` takes `Adaptive Integration Points`, else
//! `Adaptive Integration Order` (default 1) as its relative order; the
//! others take the element's own rule.
//!
//! Not ported: the `bulk gauss:` / `bc gauss:` namespaces, `Element
//! Relative Integration Order`, p elements and edge bases (callers keep
//! their own rules there).

use elmer_core::{normalize_key, ElemId, FieldKind, MeshView, ParamMap, Params, QuadPoint};

use crate::error::SolverError;
use crate::sim::Simulation;

const CALLER: &str = "GaussPointsAdapt";

/// Whether `params` asks `GaussPointsAdapt` for the adaptive rule.
pub fn uses_adaptive(params: &ParamMap) -> bool {
    params.get("adaptive integration variable").is_some()
}

/// The adaptive part of the rule (SolverBasics.F90:4714-4742).
struct Adapt {
    var: String,
    split: bool,
    min: f64,
    max: f64,
    np: usize,
    order: i32,
}

impl Adapt {
    fn read(params: &ParamMap) -> Option<Self> {
        let var = params.string("adaptive integration variable")?.to_string();
        let split = params.logical("adaptive integration split") == Some(true);
        let (min, max) = if split {
            let l = params.real("adaptive integration split limit").unwrap_or(0.0);
            (l, l)
        } else {
            (
                params.real("adaptive integration lower limit").unwrap_or(0.0),
                params.real("adaptive integration upper limit").unwrap_or(0.0),
            )
        };
        let np = params.integer("adaptive integration points").filter(|&n| n > 0).map_or(0, |n| n as usize);
        let order = if params.get("adaptive integration points").is_some() {
            0
        } else {
            params.integer("adaptive integration order").unwrap_or(1)
        };
        Some(Adapt { var, split, min, max, np, order })
    }
}

/// The corner count `GaussPointsAdapt` scans (`ElementCode / 100`, one
/// less for the pyramid, wedge and the 7xx family).
pub(crate) fn corner_count(code: u16) -> usize {
    let n = (code / 100) as usize;
    if n > 4 && n < 8 {
        n - 1
    } else {
        n
    }
}

impl Simulation {
    /// `GaussPointsAdapt(Element, Solver)` of nodal element `e` for the
    /// solver whose section is `params`. The adaptive split rule (`Adaptive
    /// Integration Split`) is refused.
    pub fn gauss_points_adapt(&self, mesh: &dyn MeshView, params: &ParamMap, e: ElemId) -> Result<Vec<QuadPoint>, SolverError> {
        let fe = self
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature for GaussPointsAdapt (elmer-fe)".into()))?;
        let is_bc = (e.0 as usize) >= mesh.n_bulk();
        if params.0.keys().any(|k| k.starts_with("bulk gauss:") || k.starts_with("bc gauss:")) {
            return Err(SolverError::Unsupported("GaussPointsAdapt: the bulk gauss: / bc gauss: namespaces".into()));
        }
        if params.get("element relative integration order").is_some() {
            return Err(SolverError::Unsupported("GaussPointsAdapt: Element Relative Integration Order".into()));
        }
        let mut rel = params.integer("relative integration order").unwrap_or(0);
        let side = if is_bc { "boundary relative integration order" } else { "bulk relative integration order" };
        if let Some(r) = params.integer(side) {
            rel = r;
        }
        let mut np = params.integer("number of integration points").filter(|&n| n > 0).map_or(0, |n| n as usize);
        let elemental = match params.string("element integration points") {
            Some(def) => Some(crate::exported::parse_elemental_gauss_rules(def)?),
            None => None,
        };
        let el = mesh.element(e);
        let etype = el.etype;
        if let Some(rules) = elemental {
            // ElementalGaussNp: a zero leaves the base count.
            if let Some(&k) = rules.get(etype.family() as usize).filter(|&&k| k > 0) {
                np = k;
            }
        } else if let Some(a) = Adapt::read(params) {
            rel = 0;
            np = 0;
            let var = self
                .vars
                .get(&normalize_key(&a.var))
                .ok_or_else(|| SolverError::fatal(CALLER, "> Adaptive Integration Variable < does not exist"))?;
            if var.kind != FieldKind::Nodal {
                return Err(SolverError::fatal(CALLER, "Wrong type of integration variable!"));
            }
            let n = corner_count(etype.0);
            let phi: Vec<f64> = el.nodes[..n].iter().map(|&j| var.slot(j).map_or(0.0, |s| var.values[s])).collect();
            let min_v = phi.iter().copied().fold(f64::INFINITY, f64::min);
            let max_v = phi.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if !(max_v < a.min || min_v > a.max) {
                if a.split {
                    return Err(SolverError::Unsupported("Adaptive Integration Split (CutSingleElement)".into()));
                }
                rel = a.order;
                np = a.np;
            }
        }
        if np > 0 {
            Ok(fe.quadrature.gauss_points(etype, Some(np)))
        } else if rel != 0 {
            fe.quadrature.gauss_points_rel(etype, rel).ok_or_else(|| {
                SolverError::fatal(
                    "GaussPoints",
                    format!("Relative Integration Order = {rel} but a non-p element only has rules for {{-1,0,1}}"),
                )
            })
        } else {
            Ok(fe.quadrature.gauss_points(etype, None))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn corner_counts_skip_the_mid_nodes_of_the_middle_families() {
        assert_eq!(corner_count(303), 3);
        assert_eq!(corner_count(404), 4);
        assert_eq!(corner_count(409), 4);
        assert_eq!(corner_count(504), 4);
        assert_eq!(corner_count(605), 5);
        assert_eq!(corner_count(706), 6);
        assert_eq!(corner_count(808), 8);
    }

    #[test]
    fn adaptive_order_defaults_to_one_and_points_take_over() {
        let mut p = ParamMap::new();
        p.insert("adaptive integration variable", elmer_core::Value::Str("field".into()));
        p.insert("adaptive integration lower limit", elmer_core::Value::real(-0.5));
        p.insert("adaptive integration upper limit", elmer_core::Value::real(0.5));
        let a = Adapt::read(&p).expect("adaptive");
        assert_eq!((a.min, a.max, a.order, a.np, a.split), (-0.5, 0.5, 1, 0, false));
        p.insert("adaptive integration points", elmer_core::Value::Integer(vec![9]));
        assert_eq!(Adapt::read(&p).expect("adaptive").np, 9);
        p.insert("adaptive integration split", elmer_core::Value::Logical(true));
        p.insert("adaptive integration split limit", elmer_core::Value::real(0.25));
        let a = Adapt::read(&p).expect("adaptive");
        assert_eq!((a.min, a.max, a.split), (0.25, 0.25, true));
    }
}
