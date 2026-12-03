//! `RigidMeshMapperCatenary/CatenaryCurve.F90`: the y displacement that
//! bends a straight edge into a catenary of given sag.
//!
//! On its first call it reads `Catenary Start | End | Height` from the
//! Simulation section (`GetCReal`, a missing keyword gives 0) and solves
//! `a (cosh(dx/a) - 1) = dy` for the catenary parameter by Newton from
//! `a = dx` (at most 100 steps, until `|da| < 1e-10`); `dx` is the half
//! span and `xm` its middle. A node at `x` gets `a (cosh((x-xm)/a) -
//! cosh(dx/a))` within the span and 0 outside. The argument is unused.

use std::sync::Arc;

use elmer_expr::NodeFn;

use crate::ModelView;

/// The `SAVE`d values: the middle, half span and parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Catenary {
    pub xm: f64,
    pub dx: f64,
    pub a: f64,
}

/// The curve, or the message of a `GetCReal` that failed.
pub type Curve = Result<Catenary, String>;

pub fn read(mut creal: impl FnMut(&str) -> Result<Option<f64>, String>) -> Curve {
    let mut get = |k: &str| creal(&format!("catenary {k}")).map(|v| v.unwrap_or(0.0));
    let (x1, x2, dy) = (get("start")?, get("end")?, get("height")?);
    Ok(solve(x1, x2, dy))
}

/// The Newton iteration of the first call.
pub fn solve(x1: f64, x2: f64, dy: f64) -> Catenary {
    let dx = (x2 - x1) / 2.0;
    let xm = (x1 + x2) / 2.0;
    let mut a = dx;
    for _ in 0..100 {
        let fa = a * ((dx / a).cosh() - 1.0) - dy;
        let dfa = (dx / a).cosh() - 1.0 - (dx / a) * (dx / a).sinh();
        let da = -fa / dfa;
        a += da;
        if da.abs() < 1.0e-10 {
            break;
        }
    }
    Catenary { xm, dx, a }
}

pub fn function(model: Arc<dyn ModelView>, curve: Arc<Curve>) -> NodeFn {
    Arc::new(move |node, _args| {
        if node == u32::MAX {
            panic!("CatenaryCurve: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
        }
        let c = match curve.as_ref() {
            Ok(c) => c,
            Err(e) => panic!("CatenaryCurve: {e}"),
        };
        let x = model.coord(node)[0] - c.xm;
        if x.abs() > c.dx {
            return 0.0;
        }
        c.a * ((x / c.a).cosh() - (c.dx / c.a).cosh())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_catenary_sags_by_its_height() {
        let c = solve(1.0, 4.0, 0.3);
        assert_eq!((c.xm, c.dx), (2.5, 1.5));
        let sag = c.a * (1.0 - (c.dx / c.a).cosh());
        assert!((sag + 0.3).abs() < 1e-9, "sag {sag}");
    }
}
