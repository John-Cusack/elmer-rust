// SPDX-License-Identifier: LGPL-2.1-or-later
//! The parts of `DefaultDirichletBCs` (DefUtils.F90:6231-7145) that go past
//! the values of the boundary elements and target nodes, for the solves of
//! this crate that assemble their own system (serial `WhitneyAVSolver` and
//! `WhitneyAVHarmonicSolver`, and the fixing potential): body force values,
//! `<name> Single Node` and `release <name> {e}`. Constant values only; the
//! keywords that are not ported are refused by name ([`refused`]).

use elmer_core::{ParamMap, Params, Value};

use crate::case::{has_prefix, Case};
use crate::error::MagnetoError;
use crate::layout::AvLayout;
use crate::material::const_real;

/// Who sets the Dirichlet conditions of a solve.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Path {
    /// This crate, with [`body_values`], [`single_nodes`] and [`released`].
    Own,
    /// elmer-solver's `default_dirichlet`.
    Framework,
}

/// The first keyword of the boundary conditions or body forces that gives
/// the variable `name` a condition the solve does not have, as `"boundary
/// condition 'key'"`. A logical `False` does not count.
pub(crate) fn refused<'a>(
    bcs: impl Iterator<Item = &'a ParamMap>,
    body_forces: impl Iterator<Item = &'a ParamMap>,
    name: &str,
    path: Path,
) -> Option<String> {
    let set = |p: &ParamMap, k: &str| p.get(k).is_some_and(|v| *v != Value::Logical(false));
    for bc in bcs {
        // `{n}`: the nodal values of DefUtils.F90:6414-6470, which replace
        // SetDirichletBoundaries. `{f}`: the face DOFs of :6914-7044.
        for k in ["{f}", "{n}"] {
            let k = format!("{name} {k}");
            if has_prefix(bc, &k) {
                return Some(format!("boundary condition '{k}'"));
            }
        }
        // `<name> DOFs`: the value of every DOF of the element
        // (BoundaryConditionUtils.F90:474, 1729).
        let mut keys = vec![format!("{name} dofs")];
        if path == Path::Own {
            for k in ["load", "constant", "profile", "single node index"] {
                keys.push(format!("{name} {k}"));
            }
            for k in ["anti periodic bc", "periodic bc scale", "friction bc"] {
                keys.push(format!("{k} {name}"));
            }
        }
        if let Some(k) = keys.into_iter().find(|k| set(bc, k)) {
            return Some(format!("boundary condition '{k}'"));
        }
    }
    for bf in body_forces {
        let mut keys = vec![format!("{name} dofs")];
        if path == Path::Own {
            for k in ["load", "constant", "profile", "single node index", "passive"] {
                keys.push(format!("{name} {k}"));
            }
            // Read with a value only (BoundaryConditionUtils.F90:725-780).
            if bf.get(name).is_some() {
                keys.push(format!("{name} condition"));
                keys.push(format!("{name} condition passive"));
            }
        }
        if let Some(k) = keys.into_iter().find(|k| set(bf, k)) {
            return Some(format!("body force '{k}'"));
        }
    }
    None
}

/// [`refused`] of an own assembly, as an error.
pub(crate) fn check_own(case: &Case, name: &str) -> Result<(), MagnetoError> {
    if let Some(k) = refused(case.bcs.iter().flatten(), case.body_forces.iter().flatten(), name, Path::Own) {
        return Err(MagnetoError::unsupported(k));
    }
    if case.simulation.logical("set dirichlet bcs by bc numbering") == Some(true) {
        return Err(MagnetoError::unsupported("'Set Dirichlet BCs by BC Numbering' in this solver's own assembly"));
    }
    Ok(())
}

/// The body force values of `name` (BoundaryConditionUtils.F90:702-800): at
/// the nodes of every bulk element whose body force gives one, whether the
/// solver is active there or not (`GotIt = CheckElementEquation(...)` is not
/// used). They follow the boundary elements' values and win over them.
pub(crate) fn body_values(case: &Case, name: &str) -> Result<Vec<(u32, f64)>, MagnetoError> {
    let mut out = Vec::new();
    if !case.body_forces.iter().flatten().any(|bf| bf.get(name).is_some()) {
        return Ok(out);
    }
    for el in &case.mesh.bulk {
        let Some(bf) = case.body_force(el.body) else { continue };
        if let Some(v) = const_real(bf, name)? {
            out.extend(el.nodes.iter().map(|&i| (i, v)));
        }
    }
    Ok(out)
}

/// `<name> Single Node` (BoundaryConditionUtils.F90:836-940), the last of the
/// values: each boundary condition, then each body force, that gives it fixes
/// the first node, in element order, that `in_system` holds. Serial.
pub(crate) fn single_nodes(case: &Case, name: &str, in_system: &dyn Fn(u32) -> bool) -> Result<Vec<(u32, f64)>, MagnetoError> {
    let key = format!("{name} single node");
    let mut out = Vec::new();
    for (i, bc) in case.bcs.iter().enumerate() {
        let Some(v) = bc.as_ref().map(|bc| const_real(bc, &key)).transpose()?.flatten() else { continue };
        let of = case.mesh.boundary.iter().filter(|b| b.constraint == i as i32 + 1);
        out.extend(of.flat_map(|b| &b.nodes).copied().find(|&n| in_system(n)).map(|n| (n, v)));
    }
    for (i, bf) in case.body_forces.iter().enumerate() {
        let Some(v) = bf.as_ref().map(|bf| const_real(bf, &key)).transpose()?.flatten() else { continue };
        let of = case.mesh.bulk.iter().filter(|e| case.body(e.body).and_then(|b| b.integer("body force")) == Some(i as i32 + 1));
        out.extend(of.flat_map(|e| &e.nodes).copied().find(|&n| in_system(n)).map(|n| (n, v)));
    }
    Ok(out)
}

/// The edge slots (layout order) of the boundary faces with `release <name>
/// {e}`, which no condition then sets (DefUtils.F90:6662-6726, 7107-7121).
/// `whole` is the variable's own name: without some `release <whole> {e}`
/// nothing is released (`ReleaseAny`, :6326), not even by component. The
/// parent is the left one where there is one, and must be active.
pub(crate) fn released(case: &Case, lay: &AvLayout, solver_id: usize, whole: &str, name: &str) -> Vec<usize> {
    let any = format!("release {whole} {{e}}");
    if !case.bcs.iter().flatten().any(|bc| has_prefix(bc, &any)) {
        return Vec::new();
    }
    let key = format!("release {name} {{e}}");
    let mut out = Vec::new();
    for b in &case.mesh.boundary {
        if !matches!(b.code / 100, 3 | 4) || case.bc(b.constraint).and_then(|bc| bc.logical(&key)) != Some(true) {
            continue;
        }
        let Some(parent) = b.parents[0].or(b.parents[1]) else { continue };
        if !case.solver_active_in(solver_id, case.mesh.bulk[parent].body) {
            continue;
        }
        if let Some(edges) = lay.edges.of_element(b.code, &b.nodes) {
            out.extend(edges.into_iter().map(|e| lay.n_nodal + e as usize));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn list(kv: &[(&str, Value)]) -> ParamMap {
        let mut p = ParamMap::new();
        for (k, v) in kv {
            p.insert(k, v.clone());
        }
        p
    }

    #[test]
    fn unported_conditions_are_named() {
        let r = |bc: &[(&str, Value)], bf: &[(&str, Value)], path| {
            let (bc, bf) = (list(bc), list(bf));
            refused([&bc].into_iter(), [&bf].into_iter(), "av", path)
        };
        let one = Value::real(1.0);
        for path in [Path::Own, Path::Framework] {
            assert_eq!(r(&[("AV {f} 1", one.clone())], &[], path).unwrap(), "boundary condition 'av {f}'");
            assert_eq!(r(&[("AV {n}", one.clone())], &[], path).unwrap(), "boundary condition 'av {n}'");
            assert_eq!(r(&[("AV DOFs", one.clone())], &[], path).unwrap(), "boundary condition 'av dofs'");
            assert_eq!(r(&[], &[("AV DOFs", one.clone())], path).unwrap(), "body force 'av dofs'");
            assert_eq!(r(&[("AV", one.clone()), ("AV {e}", one.clone())], &[("AV", one.clone())], path), None);
        }
        assert_eq!(r(&[("AV Load", one.clone())], &[], Path::Own).unwrap(), "boundary condition 'av load'");
        assert_eq!(r(&[("AV Load", one.clone())], &[], Path::Framework), None);
        assert_eq!(r(&[], &[("AV Passive", one.clone())], Path::Own).unwrap(), "body force 'av passive'");
        assert_eq!(r(&[("AV Constant", Value::Logical(false))], &[], Path::Own), None);
        assert!(r(&[("AV Constant", Value::Logical(true))], &[], Path::Own).is_some());
        // The condition is read with a value only.
        assert_eq!(r(&[], &[("AV Condition", one.clone())], Path::Own), None);
        assert!(r(&[], &[("AV Condition", one.clone()), ("AV", one)], Path::Own).is_some());
    }
}
