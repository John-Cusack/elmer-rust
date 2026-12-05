//! `HydrostaticNSVec-ISMIP-HOM-C/ismip_c.F90`: the shallow-ice initial
//! guesses `uSIAB`, `wSIAB` and `pSIAB` and the basal `Sliding` coefficient
//! of the ISMIP-HOM experiment C, all functions of the node's coordinates
//! (`Model % Nodes % x(nodenumber)`); the argument is unused.
//!
//! `uSIAB`, `wSIAB` and `Sliding` `SAVE` the domain length `L = MAXVAL(Model
//! % Nodes % x)` (and `tanalpha`, `omega`) on their first call; the mesh does
//! not move in this case, so each is taken once per fixture.

use std::f64::consts::PI;
use std::sync::{Arc, OnceLock};

use elmer_expr::NodeFn;

use crate::udf::{list_real, PrintSink};
use crate::ModelView;

/// `TAN(0.1_dp*Pi/180.0_dp)`: the surface slope.
fn tan_alpha() -> f64 {
    (0.1 * PI / 180.0).tan()
}

/// `MAXVAL(Model % Nodes % x)`.
fn domain_length(model: &dyn ModelView) -> f64 {
    (0..model.n_nodes() as u32).map(|n| model.coord(n)[0]).fold(f64::NEG_INFINITY, f64::max)
}

fn node_xyz(model: &dyn ModelView, node: u32, caller: &str) -> [f64; 3] {
    if node == u32::MAX {
        panic!("{caller}: called at an integration point; the Fortran indexes Model % Nodes % x(nodenumber)");
    }
    model.coord(node)
}

/// `uSIAB` (ismip_c.F90:4): `u = ub + 9.45699e-14 ((S - y)^4 - H^4)` with `S
/// = -tan(alpha) x`, `H = 1000` and `ub = 14.760702 / MAX(1 + SIN(2 Pi x /
/// L), 0.1)`.
pub fn u_siab_fn(model: Arc<dyn ModelView>) -> NodeFn {
    let l = OnceLock::new();
    Arc::new(move |node, _| {
        let [x, y, _] = node_xyz(&*model, node, "uSIAB");
        let l = *l.get_or_init(|| domain_length(&*model));
        let s = -tan_alpha() * x;
        let h = 1000.0_f64;
        let beta = (1.0 + (2.0 * PI * x / l).sin()).max(0.1);
        let ub = 14.760702 / beta;
        ub + 9.45699e-14 * ((s - y).powf(4.0) - h.powf(4.0))
    })
}

/// `wSIAB` (ismip_c.F90:44): `v = -9.45699e-14 (tan(alpha) ((S - z)^4 - H^4)
/// + 4 dHx (z - B) H^3)` with `B = S - H` and `dHx = 0`.
pub fn w_siab_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _| {
        let [x, _, z] = node_xyz(&*model, node, "wSIAB");
        let tanalpha = tan_alpha();
        let s = -tanalpha * x;
        let h = 1000.0_f64;
        let b = s - h;
        let dhx = 0.0;
        -(9.45699e-14 * (tanalpha * ((s - z).powf(4.0) - h.powf(4.0)) + 4.0 * dhx * (z - b) * h.powf(3.0)))
    })
}

/// `pSIAB` (ismip_c.F90:79): `p = 0.0089271 (S - z)`.
pub fn p_siab_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _| {
        let [x, _, z] = node_xyz(&*model, node, "pSIAB");
        let s = -tan_alpha() * x;
        0.0089271 * (s - z)
    })
}

/// `Sliding` (ismip_c.F90:105): `C = 1e-3 (1 + SIN(omega x) SIN(omega y))`
/// with `omega = 2 Pi / L`, reporting the length and the frequency on its
/// first call (`Info` at level 1).
pub fn sliding_fn(model: Arc<dyn ModelView>, out: PrintSink) -> NodeFn {
    let omega = OnceLock::new();
    Arc::new(move |node, _| {
        let [x, y, _] = node_xyz(&*model, node, "Sliding");
        let omega = *omega.get_or_init(|| {
            let l = domain_length(&*model);
            let omega = 2.0 * PI / l;
            out(&format!(
                "ISMIP_C(Sliding):  Length of domain:{}  Corresponding wavefrequency:{}",
                list_real(l),
                list_real(omega)
            ));
            omega
        });
        1.0e-03 * (1.0 + (omega * x).sin() * (omega * y).sin())
    })
}
