//! Refusal of HeatSolve features this crate does not implement.
//!
//! The kernels would silently ignore these keywords, so the driver calls
//! [`check_supported`] before assembling and fails the case instead.

use elmer_core::{Params, Value};

use crate::error::HeatError;

/// Procedure the solver registry binds to this crate: `Procedure = "HeatSolve"
/// "HeatSolver"`.
pub const PROCEDURE: (&str, &str) = ("HeatSolve", "HeatSolver");

/// The SIF sections one heat solve reads. Absent sections are skipped.
pub struct HeatSections<'a> {
    pub solver: &'a dyn Params,
    pub equation: Option<&'a dyn Params>,
    pub material: Option<&'a dyn Params>,
    pub body_force: Option<&'a dyn Params>,
    pub boundaries: Vec<&'a dyn Params>,
}

enum Test {
    Present,
    True,
}

struct Rule {
    key: &'static str,
    test: Test,
    reason: &'static str,
}

const fn present(key: &'static str, reason: &'static str) -> Rule {
    Rule {
        key,
        test: Test::Present,
        reason,
    }
}

const fn flag(key: &'static str, reason: &'static str) -> Rule {
    Rule {
        key,
        test: Test::True,
        reason,
    }
}

const SOLVER: &[Rule] = &[
    flag(
        "Nonlinear System Linesearch",
        "DefaultLinesearch is not implemented",
    ),
];

const MATERIAL: &[Rule] = &[
    present("Draw Velocity", "draw velocity is not implemented"),
    present("Effective Heat Capacity", "phase change is not implemented"),
    flag("Heat Conductivity At IP", AT_IP),
    flag("Density At IP", AT_IP),
    flag("Heat Capacity At IP", AT_IP),
    flag("Heat Transfer Multiplier At IP", AT_IP),
];

/// `ListInitElementKeyword`'s `<name> At IP`: evaluate the property at the
/// integration points instead of interpolating its nodal values.
const AT_IP: &str = "evaluation at integration points is not implemented";

const BODY_FORCE: &[Rule] = &[
    present("Integral Heat Source", "not implemented"),
    present("Friction Heat", "not implemented"),
    present("Perfusion Rate", "perfusion is not implemented"),
    flag("Heat Source At IP", AT_IP),
    flag("Volumetric Heat Source At IP", AT_IP),
];

const BOUNDARY: &[Rule] = &[
    present(
        "Farfield Temperature",
        "far-field condition is not implemented",
    ),
    present("Temperature Nitsche", "weak conditions are not implemented"),
];

fn scan(params: &dyn Params, section: &'static str, rules: &[Rule]) -> Result<(), HeatError> {
    for r in rules {
        let hit = match r.test {
            Test::Present => params.get(r.key).is_some(),
            Test::True => params.logical(r.key) == Some(true),
        };
        if hit {
            return Err(HeatError::Unsupported {
                section,
                keyword: r.key.to_string(),
                reason: r.reason,
            });
        }
    }
    Ok(())
}

/// The BC `Phase Change` flag adds `L rho (n . Phase Velocity)` to the heat
/// flux (HeatSolve.F90's `PhaseChangeBC`), which is exactly zero without
/// `Phase Velocity i`: then the flag only marks the interface for another
/// solver (SteadyPhaseChange, whose `MeltingHeat` gives the flux), and the
/// assembly is unchanged. With a velocity the term is not implemented.
fn check_phase_change_bc(bc: &dyn Params) -> Result<(), HeatError> {
    if bc.logical("phase change") != Some(true) {
        return Ok(());
    }
    if let Some(i) = (1..=3).find(|i| bc.get(&format!("phase velocity {i}")).is_some()) {
        return Err(HeatError::Unsupported {
            section: "boundary condition",
            keyword: format!("Phase Velocity {i}"),
            reason: "the phase change interface flux is not implemented",
        });
    }
    Ok(())
}

/// `Phase Change Model` of an equation or material: HeatSolver's `Spatial
/// 2` (PhaseChangeElementSetup, HeatSolve.F90:1588) and `None`. `Spatial 1`
/// and `Temporal` are not ported, nor is the legacy assembly's phase change
/// (its `Check Latent Heat Release` too).
fn check_phase_change_model(p: &dyn Params, section: &'static str, legacy: bool) -> Result<(), HeatError> {
    let refuse = |reason| {
        Err(HeatError::Unsupported {
            section,
            keyword: "Phase Change Model".into(),
            reason,
        })
    };
    if legacy && section == "equation" && p.get("Check Latent Heat Release").is_some() {
        return Err(HeatError::Unsupported {
            section,
            keyword: "Check Latent Heat Release".into(),
            reason: "the legacy assembly's latent heat check is not implemented",
        });
    }
    match p.get("Phase Change Model") {
        None => Ok(()),
        Some(Value::Str(s)) => match elmer_core::normalize_key(s).as_str() {
            "none" => Ok(()),
            _ if legacy => refuse("the legacy assembly's phase change is not implemented"),
            "spatial 2" => Ok(()),
            _ => refuse("only Spatial 2 is implemented"),
        },
        Some(_) => refuse("not a string"),
    }
}

/// `Radiation`: `Idealized` is the Newton-linearised grey radiation to a given
/// external temperature, which the legacy path implements; `Diffuse Gray`
/// (view factors, then Gebhart factors) the default path does, for
/// axisymmetric geometry.
fn check_radiation(bc: &dyn Params, legacy: bool) -> Result<(), HeatError> {
    let Some(v) = bc.get("Radiation") else {
        return Ok(());
    };
    let ok = match v {
        Value::Str(s) => {
            let s = s.to_ascii_lowercase();
            s == "none" || (legacy && s == "idealized") || (!legacy && s == "diffuse gray")
        }
        _ => false,
    };
    if ok {
        Ok(())
    } else {
        Err(HeatError::Unsupported {
            section: "boundary condition",
            keyword: "Radiation".into(),
            reason: "radiation is not implemented",
        })
    }
}

/// Elmer's `GetStabilizeFlag`: `Stabilize`, overridden by `Stabilization
/// Method` (`stabilized` on, `bubbles` and `none` off).
pub(crate) fn stabilized(solver: &dyn Params) -> bool {
    let mut s = solver.logical("Stabilize").unwrap_or(false);
    if let Some(m) = solver.string("Stabilization Method") {
        match m.to_ascii_lowercase().as_str() {
            "stabilized" => s = true,
            "bubbles" | "none" => s = false,
            _ => {}
        }
    }
    s
}

/// Fails with the first unsupported keyword found in `sections`.
///
/// Without SUPG (`Stabilize = True`) convection takes Elmer's residual-free
/// bubble: the p element [`crate::solver_defaults`] adds, condensed by the
/// solver. The legacy assembly's own bubble is not implemented.
pub fn check_supported(sections: &HeatSections<'_>) -> Result<(), HeatError> {
    let legacy = sections.solver.logical("Legacy Assembly") == Some(true);
    scan(sections.solver, "solver", SOLVER)?;
    let dg = sections.solver.logical("Discontinuous Galerkin") == Some(true);
    let db = sections.solver.logical("DG Reduced Basis") == Some(true);
    if (dg || db) && legacy {
        return Err(HeatError::Unsupported {
            section: "solver",
            keyword: "Discontinuous Galerkin".into(),
            reason: "DG heat with the legacy assembly is not implemented",
        });
    }
    if db && !dg {
        return Err(HeatError::Unsupported {
            section: "solver",
            keyword: "DG Reduced Basis".into(),
            reason: "a reduced basis without Discontinuous Galerkin is not implemented",
        });
    }
    if legacy {
        // The radiosity model is HeatSolver's (LocalMatrixDiffuseGray).
        for key in ["Radiosity Model", "Spectral Model"] {
            if sections.solver.logical(key) == Some(true) {
                return Err(HeatError::Unsupported {
                    section: "solver",
                    keyword: key.into(),
                    reason: "the legacy assembly has no radiosity model",
                });
            }
        }
        // HeatSolveLegacy: "For radiative point sources use HeatSolveVec".
        let radiators = sections.solver.get("Radiator Coordinates").is_some()
            || sections
                .body_force
                .is_some_and(|b| b.get("Radiator Coordinates").is_some());
        if radiators {
            return Err(HeatError::Unsupported {
                section: "solver",
                keyword: "Radiator Coordinates".into(),
                reason: "the legacy assembly has no radiative point sources",
            });
        }
    }
    if let Some(e) = sections.equation {
        check_phase_change_model(e, "equation", legacy)?;
        if let Some(c) = e.string("Convection") {
            match c.to_ascii_lowercase().as_str() {
                "none" => {}
                "constant" | "computed" => {
                    if legacy && !stabilized(sections.solver) {
                        return Err(HeatError::Unsupported {
                            section: "solver",
                            keyword: "Stabilize".into(),
                            reason: "the legacy assembly's convection without SUPG \
                                     (its residual-free bubble) is not implemented",
                        });
                    }
                }
                _ => {
                    return Err(HeatError::Unsupported {
                        section: "equation",
                        keyword: "Convection".into(),
                        reason: "only none, constant and computed are implemented",
                    })
                }
            }
        }
    }
    if let Some(m) = sections.material {
        scan(m, "material", MATERIAL)?;
        check_phase_change_model(m, "material", legacy)?;
    }
    if let Some(b) = sections.body_force {
        scan(b, "body force", BODY_FORCE)?;
        if legacy && b.logical("Joule Heat") == Some(true) {
            return Err(HeatError::Unsupported {
                section: "body force",
                keyword: "Joule Heat".into(),
                reason: "the legacy assembly's Joule heating is not implemented",
            });
        }
        if b.get("Smart Heater Control").is_some() && !legacy {
            // HeatSolver_init: `ListWarnUnsupportedKeyword` with FatalFound.
            return Err(HeatError::Unsupported {
                section: "body force",
                keyword: "Smart Heater Control".into(),
                reason: "only the Legacy Assembly path implements it",
            });
        }
    }
    for bc in &sections.boundaries {
        scan(*bc, "boundary condition", BOUNDARY)?;
        check_phase_change_bc(*bc)?;
        check_radiation(*bc, legacy)?;
        // HeatSolver_init: a gap needs DG (Fatal otherwise); the legacy
        // assembly has its own.
        if !legacy && !dg && bc.get("Heat Gap").is_some() {
            return Err(HeatError::Unsupported {
                section: "boundary condition",
                keyword: "Heat Gap".into(),
                reason: "Keyword supported only with DG active",
            });
        }
    }
    Ok(())
}
