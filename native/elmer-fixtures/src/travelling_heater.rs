//! `TravellingHeater*/HeatSource.F90`: a Gaussian heat flux that sweeps to
//! and fro along x (`TravellingHeatSource`), the same flux standing still
//! (`FixedHeatSource`), and the matching ±speed convection velocity
//! (`TravellingSlabVelo`).
//!
//! Each reads `Heat Source Width | Coefficient | Speed | Distance | Initial
//! Position` from the Simulation section with `GetCReal` (a missing keyword
//! gives 0) and `GetTime()`. The SIFs call them as `Variable time`, so the
//! time is the argument; the Simulation values are constant reals, read once
//! here where the Fortran rereads them at every new timestep.
//! `TravellingSlabVelo` never sets its `SAVE`d `Dist0`, which static storage
//! leaves 0.

use std::sync::Arc;

use elmer_expr::NodeFn;

use crate::ModelView;

/// The Simulation values the functions read.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Source {
    pub width: f64,
    pub coeff: f64,
    pub speed: f64,
    pub dist: f64,
    pub dist0: f64,
}

/// The values, or the message of a `GetCReal` that failed; the functions
/// panic with it, as Elmer would stop at their first call.
pub type Sources = Result<Source, String>;

pub fn read(mut creal: impl FnMut(&str) -> Result<Option<f64>, String>) -> Sources {
    let mut get = |k: &str| creal(&format!("heat source {k}")).map(|v| v.unwrap_or(0.0));
    Ok(Source {
        width: get("width")?,
        coeff: get("coefficient")?,
        speed: get("speed")?,
        dist: get("distance")?,
        dist0: get("initial position")?,
    })
}

/// gfortran's real `MODULO(a, p)`: `fmod`, moved to the sign of `p`.
fn modulo(a: f64, p: f64) -> f64 {
    let r = a % p;
    if r != 0.0 && (r < 0.0) != (p < 0.0) {
        r + p
    } else {
        r
    }
}

/// The source position folded into `[0, Dist]` and whether it is on its
/// way back (`sper > Dist` before the fold).
fn position(s: &Source, time: f64) -> (f64, bool) {
    let pos = s.dist0 + time * s.speed;
    let sper = modulo(pos, 2.0 * s.dist);
    if sper > s.dist {
        (2.0 * s.dist - sper, true)
    } else {
        (sper, false)
    }
}

/// `Coeff * EXP( -2*r**2 / Alpha**2 )`.
fn gauss(s: &Source, r: f64) -> f64 {
    s.coeff * (-(2.0 * (r * r) / (s.width * s.width))).exp()
}

#[derive(Clone, Copy)]
pub enum What {
    Travelling,
    Fixed,
    SlabVelo,
}

pub fn function(model: Arc<dyn ModelView>, source: Arc<Sources>, what: What) -> NodeFn {
    Arc::new(move |node, args| {
        if node == u32::MAX {
            panic!("HeatSource: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
        }
        let s = match source.as_ref() {
            Ok(s) => s,
            Err(e) => panic!("HeatSource: {e}"),
        };
        let time = args.first().copied().unwrap_or(0.0);
        match what {
            What::Travelling => gauss(s, model.coord(node)[0] - position(s, time).0),
            What::Fixed => gauss(s, model.coord(node)[0] - s.dist0),
            What::SlabVelo => {
                let s0 = Source { dist0: 0.0, ..*s };
                if position(&s0, time).1 {
                    s.speed
                } else {
                    -s.speed
                }
            }
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_source_folds_back_at_the_far_end() {
        let s = Source { width: 0.01, coeff: 1.0, speed: 1.0, dist: 0.5, dist0: 0.0 };
        assert_eq!(position(&s, 0.25), (0.25, false));
        assert_eq!(position(&s, 0.75), (0.25, true));
        assert_eq!(position(&s, 1.25), (0.25, false));
        assert_eq!(modulo(-0.25, 1.0), 0.75);
        assert_eq!(gauss(&s, 0.0), 1.0);
        let none = read(|_| Ok(None)).unwrap();
        assert_eq!(none, Source::default());
    }
}
