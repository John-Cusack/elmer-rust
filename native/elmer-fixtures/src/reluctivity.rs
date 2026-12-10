// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/tests/mgdyn_anisotropic_rel*, mgdyn_bh_relfun, mgdyn2D_bh_relfun), LGPL-2.1-or-later.
//! The `reluctivity.F90` tensor functions of the anisotropic magnetostatic
//! tests, each returning a 3x3 reluctivity row-major:
//!
//! - `mgdyn_anisotropic_rel`'s `reluct`, of `Reluctivity(3,3) = Variable
//!   coordinate`: `diag(0.001, 1/(1e3 sqrt(x^2 + z^2) + 1e5), 0.001)`;
//! - `mgdyn_anisotropic_rel2`'s `reluctfun`, of `Reluctivity Function(3,3) =
//!   Variable B1_dummy, B2_dummy, B3_dummy, coordinate`: the same of the
//!   coordinates after the three `B` values;
//! - `mgdyn_bh_relfun`'s `reluctfun`, of `Reluctivity Function(3,3) =
//!   Variable B1_dummy, B2_dummy, B3_dummy`: `nu = H(|B|)/|B|` on the
//!   diagonal, `H` the material's `my h-b curve` (`ListGetFun`), the value
//!   also stored in the integration-point variable `nu`;
//! - `mgdyn2D_bh_relfun`'s `reluctfun`, of `Reluctivity Function(2,2) =
//!   Variable B1_dummy, B2_dummy`: the same of the two `B` values, returning
//!   `diag(nu, 1.5 nu)` (2x2).

use std::sync::{Arc, OnceLock};

use elmer_core::{ElemId, MeshView, Params};
use elmer_expr::{Compiled, MatcEngine, Udf};
use elmer_solver::Simulation;

use crate::ModelView;

/// `Y(2,2) = 1/(SQRT(x**2 + z**2)*1e3 + 1e5)`.
fn y22(x: f64, z: f64) -> f64 {
    1.0 / ((x * x + z * z).sqrt() * 1e3 + 1e5)
}

/// `SUBROUTINE reluct(Model, n, X, Y)` (mgdyn_anisotropic_rel).
pub fn reluct() -> Udf {
    Udf::Array(Arc::new(|_, x, y| {
        y.fill(0.0);
        y[0] = 0.001;
        y[4] = y22(x[0], x[2]);
        y[8] = 0.001;
    }))
}

/// `SUBROUTINE reluctfun(Model, n, X, Y)` (mgdyn_anisotropic_rel2): the
/// coordinates follow the three `B` values (`i = 3`).
pub fn reluctfun_coord() -> Udf {
    Udf::Array(Arc::new(|_, x, y| {
        let i = 3;
        y.fill(0.0);
        y[0] = 0.001;
        y[4] = y22(x[i], x[i + 2]);
        y[8] = 0.001;
    }))
}

/// No MATC in a test function: a MATC-valued `my h-b curve` stops it.
struct NoMatc;

impl MatcEngine for NoMatc {
    fn eval(&self, expr: &str, _args: &[f64]) -> Result<Vec<f64>, String> {
        Err(format!("MATC expression {expr:?} in a test function"))
    }
}

/// `SUBROUTINE reluctfun(Model, n, X, Y)` (mgdyn_bh_relfun). The material
/// is `GetMaterial()` of the first call's element (`SAVE`d); without its
/// `my h-b curve` `ListGetFun` gives zero. `n < 0` (an integration point)
/// is required: `nuVar % Values(nuVar % Perm(el) + |n|) = nu`.
pub fn reluctfun_hb(model: Arc<dyn ModelView>, sim: &Simulation, mesh: &dyn MeshView) -> Udf {
    reluctfun_hb_dim(model, sim, mesh, 3)
}

/// `SUBROUTINE reluctfun(Model, n, X, Y)` (mgdyn2D_bh_relfun): `B(1:2) =
/// X(1:2)`, `Y(1,1) = nu`, `Y(2,2) = 1.5*nu`; otherwise as
/// [`reluctfun_hb`].
pub fn reluctfun_hb_2d(model: Arc<dyn ModelView>, sim: &Simulation, mesh: &dyn MeshView) -> Udf {
    reluctfun_hb_dim(model, sim, mesh, 2)
}

fn reluctfun_hb_dim(model: Arc<dyn ModelView>, sim: &Simulation, mesh: &dyn MeshView, dim: usize) -> Udf {
    let m = &sim.model;
    let curves: Vec<Option<Compiled>> = m
        .materials
        .iter()
        .map(|mat| mat.get("my h-b curve").map(|v| elmer_solver::expr::compile_value(v, &sim.backends.udfs)))
        .collect();
    let nb = mesh.n_bulk();
    let element_material: Vec<Option<usize>> = (0..nb + mesh.n_boundary())
        .map(|t| {
            let tag = mesh.element(ElemId(t as u32)).tag;
            let body = if t < nb { m.body_of_tag(tag)? } else { m.boundary_body(tag)? };
            let mat = m.bodies.get(body - 1)?.integer("material")?;
            (mat >= 1).then(|| mat as usize - 1)
        })
        .collect();
    let material: OnceLock<Option<usize>> = OnceLock::new();
    Udf::Array(Arc::new(move |node, x, y| {
        let ce = elmer_expr::current_element();
        let mat = *material.get_or_init(|| ce.as_ref().and_then(|c| element_material.get(c.index as usize).copied().flatten()));
        // `SQRT(SUM(B**2))`; `1.0e-8` is a default-kind real.
        let babs = if dim == 2 { (x[0] * x[0] + x[1] * x[1]).sqrt() } else { (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() };
        let babs = babs.max(1.0e-8_f32 as f64);
        let habs = match mat.and_then(|k| curves.get(k)).and_then(|c| c.as_ref()) {
            Some(c) => {
                let mut h = [0.0];
                if let Err(e) = c.eval_fun(babs, &NoMatc, &mut h) {
                    panic!("reluctfun: my h-b curve: {e}");
                }
                h[0]
            }
            None => 0.0,
        };
        let nu = habs / babs;
        match (node, elmer_expr::current_gauss_point(), &ce) {
            (u32::MAX, Some(t), Some(c)) => model.assign_at("nu", c.index, t, nu),
            _ => panic!("relucfun: Expecting negative n for gauss point!"),
        }
        y.fill(0.0);
        if dim == 2 {
            y[0] = nu;
            y[3] = 1.5 * nu;
        } else {
            y[0] = nu;
            y[4] = nu;
            y[8] = nu;
        }
    }))
}
