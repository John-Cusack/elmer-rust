// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! `LevelSetTimestep` (LevelSetTimestep.F90): the `Real Procedure` of
//! `Timestep Size` that limits the time step so that the interface moves
//! at most `LevelSet Courant Number` elements per step: over the Gauss
//! points of the elements the zero level crosses, the largest speed
//! `|v| / sqrt(detJ)` (or with `LevelSet Timestep Directional` its normal
//! component) gives `dt = Courant / speed` when that is below the first
//! `Timestep Sizes`; a step that grows again is averaged with the previous
//! one. The step is added as `res: Levelset timestep`.
//!
//! The function reads `Surface` and the material's `Levelset Velocity i`
//! through the live model (the fields as the previous step left them), so
//! it is installed by the case runner with those.

use std::sync::{Arc, Mutex, PoisonError};

use elmer_core::{BasisEval, ElementBasis, ElementType, ParamMap, Params, Quadrature};
use elmer_fe::{ElmerQuadrature, LagrangeBasis};
use elmer_solver::elmer_expr::{
    compile_with, set_current_element, CompileOptions, FieldLookup, MatcEngine, Udf, UdfRegistry,
};
use elmer_solver::LiveModel;

use super::{dot, AEPS, TIMESTEP_FUNCTION};

/// One bulk element as the function sees it.
#[derive(Clone, Debug)]
pub struct TimestepElement {
    pub etype: ElementType,
    pub nodes: Vec<u32>,
    pub xyz: Vec<[f64; 3]>,
    /// The 0-based material of its body (`None`: the Fortran would index
    /// `Model % Materials(0)`).
    pub material: Option<usize>,
}

/// The model data `LevelSetTimestep` reads. A node of an element without
/// a `Surface` value skips the element (`ANY(SurfPerm(NodeIndexes) ==
/// 0)`); without the variable no element counts and the step is `dt0`
/// (the Fortran warns and returns an undefined `dt`).
pub struct TimestepModel {
    pub elements: Vec<TimestepElement>,
    pub materials: Vec<ParamMap>,
    /// `CoordinateSystemDimension()`.
    pub dim: usize,
    /// `Timestep Sizes`.
    pub timestep_sizes: Vec<f64>,
    /// `LevelSet Courant Number` (default 1).
    pub courant: f64,
    /// `LevelSet Timestep Directional`.
    pub directional: bool,
}

impl TimestepModel {
    /// Reads the Simulation section's keywords.
    pub fn new(simulation: &ParamMap, elements: Vec<TimestepElement>, materials: Vec<ParamMap>, dim: usize) -> Self {
        let timestep_sizes = match simulation.get("timestep sizes") {
            Some(elmer_core::Value::Real { data, .. }) => data.clone(),
            _ => Vec::new(),
        };
        Self {
            elements,
            materials,
            dim,
            timestep_sizes,
            courant: simulation.real("levelset courant number").unwrap_or(1.0),
            directional: simulation.logical("levelset timestep directional") == Some(true),
        }
    }
}

/// The largest absolute and normal speeds of one element (`MaxAbsVelo`,
/// `MaxNormVelo` folded over its Gauss points), from the level set `surf`
/// and the velocity components `velo` at its nodes.
#[allow(clippy::too_many_arguments)]
pub fn element_speeds(
    basis: &dyn ElementBasis,
    quad: &dyn Quadrature,
    el: &TimestepElement,
    dim: usize,
    surf: &[f64],
    velo: &[Vec<f64>; 3],
    max_norm: &mut f64,
    max_abs: &mut f64,
) -> Result<(), String> {
    let n = el.nodes.len();
    let mut ev = BasisEval::default();
    let mut grad = [0.0f64; 3];
    let mut v = [0.0f64; 3];
    for qp in quad.gauss_points(el.etype, None) {
        basis.eval(el.etype, &el.xyz, qp.uvw, &mut ev)?;
        let b = &ev.basis[..n];
        let db = &ev.dbasis_dx[..n];
        for i in 0..dim {
            let mut g = 0.0;
            for k in 0..n {
                g += db[k][i] * surf[k];
            }
            grad[i] = g;
            v[i] = dot(b, &velo[i]);
        }
        let grad_abs = dot(&grad[..dim], &grad[..dim]).sqrt();
        if grad_abs > 10.0 * AEPS {
            let normal_velo = dot(&grad[..dim], &v[..dim]) / grad_abs;
            let normal_velo = normal_velo / ev.det_j.sqrt();
            *max_norm = fmax(*max_norm, normal_velo.abs());
        }
        let abs_velo = dot(&v[..dim], &v[..dim]).sqrt();
        let abs_velo = abs_velo / ev.det_j.sqrt();
        *max_abs = fmax(*max_abs, abs_velo.abs());
    }
    Ok(())
}

/// `MAX(a, b)` of two non-NaN values.
fn fmax(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}

/// The step from the speeds: `dt0` unless the Courant number limits it,
/// averaged with `prevdt` when it grows below `dt0`.
pub fn limited_step(dt0: f64, max_speed: f64, courant: f64, prevdt: f64) -> f64 {
    let mut dt = dt0;
    if max_speed * dt0 > courant {
        dt = courant / max_speed;
    }
    if dt < dt0 && dt > prevdt {
        dt = 0.5 * (dt + prevdt);
    }
    dt
}

struct State {
    model: TimestepModel,
    live: Arc<LiveModel>,
    matc: Arc<dyn MatcEngine + Send + Sync>,
    udfs: Arc<UdfRegistry>,
    /// `prevdt`, set to `dt0` on the first call.
    prevdt: Mutex<Option<f64>>,
}

impl State {
    /// `ListGetReal( Material, key, n, NodeIndexes, GotIt )`: zeros when
    /// absent.
    fn at_nodes(&self, list: &ParamMap, key: &str, nodes: &[u32]) -> Result<Vec<f64>, String> {
        let mut out = vec![0.0; nodes.len()];
        let Some(v) = list.get(key) else { return Ok(out) };
        let c = compile_with(v, &self.udfs, &CompileOptions::default()).map_err(|e| format!("{key}: {e}"))?;
        let fields: &dyn FieldLookup = &*self.live;
        c.eval_nodes(nodes, fields, &*self.matc, &mut out).map_err(|e| format!("{key}: {e}"))?;
        Ok(out)
    }

    fn timestep(&self) -> Result<f64, String> {
        let m = &self.model;
        if m.timestep_sizes.len() > 1 {
            eprintln!("WARNING:: LevelSetTimestep: Implemented only for one Time Interval");
        }
        let dt0 = *m.timestep_sizes.first().ok_or("LevelSetTimestep: no Timestep Sizes")?;
        let mut prev = self.prevdt.lock().unwrap_or_else(PoisonError::into_inner);
        let prevdt = *prev.get_or_insert(dt0);

        let basis = LagrangeBasis::new(m.dim);
        let quad = ElmerQuadrature;
        let (mut max_norm, mut max_abs) = (0.0f64, 0.0f64);
        for (t, el) in m.elements.iter().enumerate() {
            let surf: Option<Vec<f64>> = el.nodes.iter().map(|&n| self.live.value("surface", n)).collect();
            let Some(surf) = surf else { continue };
            if surf.iter().all(|&s| s < 0.0) || surf.iter().all(|&s| s > 0.0) {
                continue;
            }
            set_current_element(t as u32, &el.nodes);
            let mat = el
                .material
                .and_then(|k| m.materials.get(k))
                .ok_or_else(|| format!("LevelSetTimestep: element {} has no material", t + 1))?;
            let mut velo = [vec![0.0; el.nodes.len()], vec![0.0; el.nodes.len()], vec![0.0; el.nodes.len()]];
            velo[0] = self.at_nodes(mat, "levelset velocity 1", &el.nodes)?;
            velo[1] = self.at_nodes(mat, "levelset velocity 2", &el.nodes)?;
            if m.dim == 3 {
                velo[2] = self.at_nodes(mat, "levelset velocity 3", &el.nodes)?;
            }
            element_speeds(&basis, &quad, el, m.dim, &surf, &velo, &mut max_norm, &mut max_abs)?;
        }
        let speed = if m.directional { max_norm } else { max_abs };
        let dt = limited_step(dt0, speed, m.courant, prevdt);
        *prev = Some(dt);
        self.live.add_result("res: Levelset timestep", dt);
        Ok(dt)
    }
}

/// Registers `LevelSetTimestep` in `into`; `udfs` resolves the procedures
/// of the velocity keywords, `live` and `matc` evaluate them. A failure is
/// NaN, which the step-size check refuses.
pub fn register(
    into: &UdfRegistry,
    model: TimestepModel,
    live: Arc<LiveModel>,
    matc: Arc<dyn MatcEngine + Send + Sync>,
    udfs: Arc<UdfRegistry>,
) {
    let state = Arc::new(State { model, live, matc, udfs, prevdt: Mutex::new(None) });
    into.register_fortran(
        TIMESTEP_FUNCTION.0,
        TIMESTEP_FUNCTION.1,
        Udf::Node(Arc::new(move |_node, _args| match state.timestep() {
            Ok(dt) => dt,
            Err(e) => {
                eprintln!("ERROR:: {e}");
                f64::NAN
            }
        })),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn courant_limit_and_averaging() {
        // Speed 20 with dt0 0.1: Courant 1 limits the step to 0.05.
        assert_eq!(limited_step(0.1, 20.0, 1.0, 0.1), 0.05);
        // Growing again below dt0: averaged with the previous step.
        assert_eq!(limited_step(0.1, 12.5, 1.0, 0.05), 0.5 * (0.08 + 0.05));
        // Slow: dt0.
        assert_eq!(limited_step(0.1, 1.0, 1.0, 0.05), 0.1);
    }

    #[test]
    fn speeds_of_a_crossed_element() {
        let el = TimestepElement {
            etype: ElementType(404),
            nodes: vec![0, 1, 2, 3],
            xyz: vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]],
            material: Some(0),
        };
        let surf = [-1.0, 1.0, 1.0, -1.0];
        let velo = [vec![2.0; 4], vec![0.0; 4], vec![0.0; 4]];
        let (mut mn, mut ma) = (0.0, 0.0);
        let basis = LagrangeBasis::new(2);
        element_speeds(&basis, &ElmerQuadrature, &el, 2, &surf, &velo, &mut mn, &mut ma).unwrap();
        // detJ = 1/16: the speed per element size is 2 / (1/4).
        assert!((ma - 8.0).abs() < 1e-13);
        assert!((mn - 8.0).abs() < 1e-13);
    }
}
