//! The options of `EdgeElementStyle` (ElemInfo.F90:252-320) a solver's edge
//! basis has to honour.

use elmer_core::{ParamMap, Params};

use crate::SolverError;

/// Refuses the bases `EdgeElementStyle` can select in section `p` that the
/// caller would replace by another one:
///
/// * `Cubic Approximation` (ElemInfo.F90:266-289): `BasisDegree = 3`, unless
///   `Quadratic Approximation` goes before it;
/// * without `gradient`, `Gradient Basis Functions` or `Simplicial Mesh`
///   (ElemInfo.F90:296-299) of the second-order basis. The first-order basis
///   does not depend on them.
pub fn check_edge_style(p: &ParamMap, gradient: bool, caller: &str) -> Result<(), SolverError> {
    let on = |k: &str| p.logical(k) == Some(true);
    let quadratic = on("quadratic approximation");
    if !quadratic && on("cubic approximation") {
        return Err(SolverError::Unsupported(format!("{caller}: 'Cubic Approximation' edge elements")));
    }
    if quadratic && !gradient {
        for k in ["gradient basis functions", "simplicial mesh"] {
            if on(k) {
                return Err(SolverError::Unsupported(format!("{caller}: '{k}' with 'Quadratic Approximation'")));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use elmer_core::Value;

    fn section(keys: &[&str]) -> ParamMap {
        let mut p = ParamMap::new();
        for k in keys {
            p.insert(k, Value::Logical(true));
        }
        p
    }

    #[test]
    fn unported_edge_bases_are_refused() {
        let ok = |keys: &[&str], gradient| check_edge_style(&section(keys), gradient, "t").is_ok();
        assert!(ok(&["Use Piola Transform", "Gradient Basis Functions"], false));
        assert!(ok(&["Quadratic Approximation"], false));
        assert!(ok(&["Quadratic Approximation", "Cubic Approximation"], false));
        assert!(!ok(&["Cubic Approximation"], true));
        assert!(!ok(&["Quadratic Approximation", "Simplicial Mesh"], false));
        assert!(ok(&["Quadratic Approximation", "Gradient Basis Functions"], true));
    }
}
