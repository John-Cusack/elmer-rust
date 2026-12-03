//! `LimitDisplacement2/ContactBC.f90`'s `SphereBottom`: the height of the
//! lower half of a sphere above node `n`, the upper displacement limit of a
//! block pressed against it.
//!
//! `Sphere Radius` and `Sphere Z` come from the Simulation section with
//! `ListGetCReal` (0 when missing); the Fortran reads them on every call,
//! constants here. Outside the sphere's shadow the limit is `HUGE(f)`. The
//! argument is unused.

use std::sync::Arc;

use elmer_expr::NodeFn;

use crate::ModelView;

/// The sphere's radius and the height of its centre.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sphere {
    pub r: f64,
    pub h: f64,
}

/// The sphere, or the message of a `ListGetCReal` that failed.
pub type Spheres = Result<Sphere, String>;

pub fn read(mut creal: impl FnMut(&str) -> Result<Option<f64>, String>) -> Spheres {
    let mut get = |k: &str| creal(k).map(|v| v.unwrap_or(0.0));
    Ok(Sphere { r: get("sphere radius")?, h: get("sphere z")? })
}

/// `H - SQRT(R**2 - x**2 - y**2)`, or `HUGE` where the root is negative.
pub fn bottom(s: &Sphere, x: f64, y: f64) -> f64 {
    let disc = s.r * s.r - x * x - y * y;
    if disc < 0.0 {
        f64::MAX
    } else {
        s.h - disc.sqrt()
    }
}

pub fn function(model: Arc<dyn ModelView>, sphere: Arc<Spheres>) -> NodeFn {
    Arc::new(move |node, _args| {
        if node == u32::MAX {
            panic!("SphereBottom: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
        }
        let s = match sphere.as_ref() {
            Ok(s) => s,
            Err(e) => panic!("SphereBottom: {e}"),
        };
        let c = model.coord(node);
        bottom(s, c[0], c[1])
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_limit_is_the_sphere_bottom_or_huge() {
        let s = Sphere { r: 2.0, h: 3.0 };
        assert_eq!(bottom(&s, 0.0, 0.0), 1.0);
        assert_eq!(bottom(&s, 3.0, 0.0), f64::MAX);
    }
}
