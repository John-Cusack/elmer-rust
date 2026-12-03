//! `bodydir2/Blowers.f90`: velocities fixed inside two circular "blowers"
//! of a 2D flow, as body-force Dirichlet conditions.
//!
//! `InsideBlower(Model, n)` reads `Blower k x|y|r|vx|vy` (k = 1, 2) from the
//! Simulation section with `GetCReal` on its first call (`SAVE`d, so later
//! changes are not seen) and gives the first blower whose open disc holds
//! node `n`, or 0. `BlowerVelox` / `BlowerVeloy` give that blower's
//! velocity (0 outside), `BlowerVeloCond` 1 inside and -1 outside.

use std::sync::Arc;

use elmer_expr::NodeFn;

use crate::ModelView;

/// The `SAVE`d Simulation values of one blower: `x y r vx vy`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Blower {
    pub x: f64,
    pub y: f64,
    pub r: f64,
    pub vx: f64,
    pub vy: f64,
}

/// The two blowers, or the message of a `GetCReal` that failed; the
/// functions panic with it, as Elmer would stop at their first call.
pub type Blowers = Result<[Blower; 2], String>;

/// `Blower <k> <what>` for k = 1, 2 through `creal` (`GetCReal`: a missing
/// keyword gives 0).
pub fn read(mut creal: impl FnMut(&str) -> Result<Option<f64>, String>) -> Blowers {
    let mut out = [Blower::default(); 2];
    for (k, b) in out.iter_mut().enumerate() {
        let mut get = |what: &str| creal(&format!("blower {} {what}", k + 1)).map(|v| v.unwrap_or(0.0));
        *b = Blower { x: get("x")?, y: get("y")?, r: get("r")?, vx: get("vx")?, vy: get("vy")? };
    }
    Ok(out)
}

/// `InsideBlower` at a point: 1 or 2, else 0.
pub fn inside(b: &[Blower; 2], x: f64, y: f64) -> usize {
    for (k, b) in b.iter().enumerate() {
        if (x - b.x).powi(2) + (y - b.y).powi(2) < b.r.powi(2) {
            return k + 1;
        }
    }
    0
}

#[derive(Clone, Copy)]
pub enum What {
    Vx,
    Vy,
    Cond,
}

pub fn function(model: Arc<dyn ModelView>, blowers: Arc<Blowers>, what: What) -> NodeFn {
    Arc::new(move |node, _t| {
        if node == u32::MAX {
            panic!("Blowers: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
        }
        let b = match blowers.as_ref() {
            Ok(b) => b,
            Err(e) => panic!("Blowers: {e}"),
        };
        let c = model.coord(node);
        let ind = inside(b, c[0], c[1]);
        match (what, ind) {
            (What::Cond, 0) => -1.0,
            (What::Cond, _) => 1.0,
            (_, 0) => 0.0,
            (What::Vx, i) => b[i - 1].vx,
            (What::Vy, i) => b[i - 1].vy,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_blower_wins_and_the_rim_is_outside() {
        let b = [
            Blower { x: 3.5, y: 2.5, r: 0.2, vx: 1.0, vy: 0.0 },
            Blower { x: 3.5, y: 2.5, r: 1.0, vx: 0.0, vy: 2.0 },
        ];
        assert_eq!(inside(&b, 3.5, 2.6), 1);
        assert_eq!(inside(&b, 3.5, 2.7), 2);
        assert_eq!(inside(&b, 3.5, 3.5), 0);
        let none = read(|_| Ok(None)).unwrap();
        assert_eq!(none, [Blower::default(); 2]);
        assert_eq!(inside(&none, 0.0, 0.0), 0);
    }
}
