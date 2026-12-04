// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! The user functions of the level-set tests (`fem/tests/levelset1`,
//! `levelset2`, `LevelsetFallingDrop` and `ParticleAdvectorZalesak`):
//!
//! * `levelset1/InitSquare.f90`'s `InitSquare`: the signed distance to the
//!   square `[1/4, 3/4]^2`, negative outside;
//! * `LevelsetFallingDrop/DropStuff.F90`'s `InitCircle` (the signed
//!   distance to the circle of radius 1/4 around the centre, positive
//!   inside) and `FrameVelo` (the velocity of a frame that follows the
//!   drop's centre, from the `res: levelset center 2` LevelSetIntegrate
//!   leaves);
//! * the `Viscosity` of `levelset2/MyStuff.f90` and of `DropStuff.F90`, a
//!   smoothed step between the material's `Outside Viscosity` and `Inside
//!   Viscosity` over its `Levelset Bandwidth` (both cases also use it for
//!   `Density`);
//! * `ParticleAdvectorZalesak/Zalesak.f90`'s `InitZalesak` (Zalesak's
//!   slotted disk) and `RotateVeloX` / `RotateVeloY` (rigid rotation about
//!   the domain centre).
//!
//! The expressions keep the Fortran's literals: `(3.0/20.0)` is folded in
//! single precision, the other single-precision constants are exact.

use std::sync::{Arc, Mutex, PoisonError};

use elmer_expr::NodeFn;

use crate::ModelView;

/// `Model % Nodes % x(n)`, `y(n)` of node `n`; at an integration point the
/// Fortran would index the nodes with `-gauss point`.
fn node_xy(model: &dyn ModelView, node: u32, caller: &str) -> (f64, f64) {
    if node == u32::MAX {
        panic!("{caller}: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
    }
    let c = model.coord(node);
    (c[0], c[1])
}

/// `SQRT( (x-a)**2.0 + (y-b)**2.0 )`; gfortran expands the real power 2 to
/// a product.
fn dist(x: f64, a: f64, y: f64, b: f64) -> f64 {
    ((x - a) * (x - a) + (y - b) * (y - b)).sqrt()
}

/// The unsigned distance to the rectangle `[a1, a2] x [b1, b2]` as
/// `InitSquare` and `InitZalesak` compute it: `MINVAL( ABS( dist ) )` of
/// the distances to the four sides.
fn rectangle_distance(x: f64, y: f64, a1: f64, a2: f64, b1: f64, b2: f64) -> f64 {
    let mut d = [0.0f64; 4];
    // distance from horizontal lines
    if x < a1 {
        d[0] = dist(x, a1, y, b1);
        d[1] = dist(x, a1, y, b2);
    } else if x > a2 {
        d[0] = dist(x, a2, y, b1);
        d[1] = dist(x, a2, y, b2);
    } else {
        d[0] = (y - b1).abs();
        d[1] = (y - b2).abs();
    }
    // distance from vertical lines
    if y < b1 {
        d[2] = dist(x, a1, y, b1);
        d[3] = dist(x, a2, y, b1);
    } else if y > b2 {
        d[2] = dist(x, a1, y, b2);
        d[3] = dist(x, a2, y, b2);
    } else {
        d[2] = (x - a1).abs();
        d[3] = (x - a2).abs();
    }
    let mut f = d[0].abs();
    for v in &d[1..] {
        if v.abs() < f {
            f = v.abs();
        }
    }
    f
}

/// `InitSquare` at `(x, y)`: the distance to the sides of the square
/// `[0.25, 0.75]^2`, negative outside its interior.
pub fn init_square(x: f64, y: f64) -> f64 {
    let (lx, ly) = (1.0f64, 1.0f64);
    let (a1, a2, b1, b2) = (0.25 * lx, 0.75 * lx, 0.25 * ly, 0.75 * ly);
    let f = rectangle_distance(x, y, a1, a2, b1, b2);
    if !(x > a1 && x < a2 && y > b1 && y < b2) {
        -f
    } else {
        f
    }
}

pub fn init_square_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        let (x, y) = node_xy(&*model, node, "InitSquare");
        init_square(x, y)
    })
}

/// `InitCircle` at `(x, y)`: `0.25 - |(x, y) - (0.5, 0.5)|`, positive inside.
pub fn init_circle(x: f64, y: f64) -> f64 {
    let (lx, ly) = (1.0f64, 1.0f64);
    let (a1, b1, r1) = (0.5 * lx, 0.5 * ly, 0.25 * lx);
    r1 - dist(x, a1, y, b1)
}

pub fn init_circle_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        let (x, y) = node_xy(&*model, node, "InitCircle");
        init_circle(x, y)
    })
}

/// The material constants `Viscosity` reads on its first call with
/// `ListGetConstReal` (0 when missing): `Inside Viscosity`, `Outside
/// Viscosity` and `Levelset Bandwidth`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Step {
    pub inside: f64,
    pub outside: f64,
    pub bandwidth: f64,
}

/// `Viscosity( Model, n, fii )` with the constants of the first call:
/// `(visc0 - visc1) * fstep + visc1` where `fstep` rises smoothly from 0 at
/// `fii = -dfii` to 1 at `fii = dfii`.
pub fn viscosity(s: &Step, fii: f64) -> f64 {
    let t = fii / s.bandwidth;
    let fstep = if t < -1.0 {
        0.0
    } else if t > 1.0 {
        1.0
    } else {
        0.75 * (t - t.powf(3.0) / 3.0) + 0.5
    };
    (s.inside - s.outside) * fstep + s.outside
}

/// `Viscosity` bound to the constants of each material (`None` for a
/// missing one) and the material of each element: the first call reads the
/// material of `Model % CurrentElement`'s body and keeps its constants
/// (`SAVE`d).
pub fn viscosity_fn(materials: Vec<Option<Step>>, element_material: Vec<Option<usize>>) -> NodeFn {
    let saved: Mutex<Option<Step>> = Mutex::new(None);
    Arc::new(move |_node, args| {
        let mut s = saved.lock().unwrap_or_else(PoisonError::into_inner);
        let step = *s.get_or_insert_with(|| {
            let Some(ce) = elmer_expr::current_element() else {
                panic!("Viscosity: called without a current element");
            };
            let Some(m) = element_material.get(ce.index as usize).copied().flatten() else {
                panic!("Viscosity: element {} has no material", ce.index + 1);
            };
            materials.get(m).copied().flatten().unwrap_or_default()
        });
        let fii = *args.first().unwrap_or_else(|| panic!("Viscosity: needs its argument"));
        viscosity(&step, fii)
    })
}

/// `FrameVelo`'s `SAVE`d state: the velocity and the cumulative distance,
/// and the `DoneTime` they were computed at.
#[derive(Default)]
struct Frame {
    v1: f64,
    dist: f64,
    done_time: i64,
}

/// `FrameVelo( Model, n, dt )`: once per timestep (when `Model % Solver %
/// DoneTime` changes; the solver that evaluates it counts the steps as the
/// `timestep` global does) the velocity `relax * (0.5 - dy) / dt` that
/// moves the frame by a fraction `Frame Velocity Relaxation Factor` of the
/// distance of the drop's centre `dy = res: levelset center 2` from the
/// middle, and the `res: cumulative distance` it adds to the Simulation.
pub fn frame_velo_fn(model: Arc<dyn ModelView>) -> NodeFn {
    let state = Mutex::new(Frame::default());
    Arc::new(move |_node, args| {
        let dt = *args.first().unwrap_or_else(|| panic!("FrameVelo: needs the timestep size argument"));
        let done_time = model.value("timestep", 0).unwrap_or(0.0) as i64;
        let mut s = state.lock().unwrap_or_else(PoisonError::into_inner);
        if done_time != s.done_time {
            let relax = model.simulation_real("frame velocity relaxation factor").unwrap_or(0.0);
            s.done_time = done_time;
            let dy = model.simulation_real("res: levelset center 2").unwrap_or(0.0);
            s.v1 = relax * (0.5 - dy) / dt;
            s.dist += s.v1 * dy;
            model.add_result("res: cumulative distance", s.dist);
        }
        s.v1
    })
}

/// The domain size of `Zalesak.f90`: `Zalesak Lx` / `Zalesak Ly` of the
/// Simulation, else the largest node coordinate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZalesakSize {
    pub lx: f64,
    pub ly: f64,
}

/// Reads the size: `ListGetConstReal(Model % Simulation, 'Zalesak Lx',
/// GotIt)`, else `MAXVAL( Model % Nodes % x )` (serial `ParallelReduction`
/// is the identity).
pub fn zalesak_size(
    model: &dyn ModelView,
    mut creal: impl FnMut(&str) -> Result<Option<f64>, String>,
) -> Result<ZalesakSize, String> {
    let max = |a: usize| {
        (0..model.n_nodes() as u32).map(|n| model.coord(n)[a]).fold(f64::MIN, |m, x| if x > m { x } else { m })
    };
    let lx = match creal("zalesak lx")? {
        Some(v) => v,
        None => max(0),
    };
    let ly = match creal("zalesak ly")? {
        Some(v) => v,
        None => max(1),
    };
    Ok(ZalesakSize { lx, ly })
}

/// `InitZalesak` at `(x, y)`: the signed distance to Zalesak's disk, the
/// circle of radius `0.15 Lx` around `(0.5 Lx, 0.75 Ly)` minus a slot of
/// width `r0/3` reaching up to `r0 - w0` above its centre; positive inside.
pub fn init_zalesak(s: &ZalesakSize, x: f64, y: f64) -> f64 {
    let x0 = 0.5 * s.lx;
    let y0 = 0.75 * s.ly;
    // `(3.0/20.0)` is a single-precision constant.
    let r0 = f64::from(3.0f32 / 20.0f32) * s.lx;
    let w0 = r0 / 3.0;
    let a1 = x0 - w0 / 2.0;
    let a2 = x0 + w0 / 2.0;
    let b1 = -1.0;
    let b2 = y0 + r0 - w0;
    let mut f1 = rectangle_distance(x, y, a1, a2, b1, b2);
    // set negative sign inside the rectangle
    if x > a1 && x < a2 && y > b1 && y < b2 {
        f1 = -f1;
    }
    // inside of a circle
    let f2 = r0 - dist(x, x0, y, y0);
    // take a union of the rectangle and circle
    let min = |a: f64, b: f64| if b < a { b } else { a };
    if f2 > 0.0 {
        if f1 < 0.0 {
            f1
        } else {
            min(f1, f2)
        }
    } else if f1 > 0.0 {
        f2
    } else {
        min(f1, f2)
    }
}

fn zalesak_or_panic(s: &Result<ZalesakSize, String>, caller: &str) -> ZalesakSize {
    match s {
        Ok(s) => *s,
        Err(e) => panic!("{caller}: {e}"),
    }
}

pub fn init_zalesak_fn(model: Arc<dyn ModelView>, size: Arc<Result<ZalesakSize, String>>) -> NodeFn {
    Arc::new(move |node, _t| {
        let s = zalesak_or_panic(&size, "InitZalesak");
        let (x, y) = node_xy(&*model, node, "InitZalesak");
        init_zalesak(&s, x, y)
    })
}

/// `RotateVeloX` (`x == true`, `-(y - y0)`) and `RotateVeloY` (`x - x0`):
/// rotation about the centre `(Lx/2, Ly/2)` at unit angular velocity.
pub fn rotate_velo_fn(model: Arc<dyn ModelView>, size: Arc<Result<ZalesakSize, String>>, x_component: bool) -> NodeFn {
    Arc::new(move |node, _t| {
        let caller = if x_component { "RotateVeloX" } else { "RotateVeloY" };
        let s = zalesak_or_panic(&size, caller);
        let (x, y) = node_xy(&*model, node, caller);
        let x0 = s.lx / 2.0;
        let y0 = s.ly / 2.0;
        if x_component {
            -(y - y0)
        } else {
            x - x0
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_is_positive_inside() {
        assert_eq!(init_square(0.5, 0.5), 0.25);
        assert_eq!(init_square(0.3, 0.5), 0.04999999999999999);
        assert_eq!(init_square(0.0, 0.5), -0.25);
        // Outside a corner: the distance to the corner.
        assert_eq!(init_square(1.0, 1.0), -(2.0f64 * 0.0625).sqrt());
    }

    #[test]
    fn circle_and_step() {
        assert_eq!(init_circle(0.5, 0.5), 0.25);
        assert_eq!(init_circle(0.5, 1.0), -0.25);
        let s = Step { inside: 1.0, outside: 0.1, bandwidth: 0.5 };
        assert_eq!(viscosity(&s, -1.0), 0.1);
        assert_eq!(viscosity(&s, 1.0), 1.0);
        assert_eq!(viscosity(&s, 0.0), (1.0 - 0.1) * 0.5 + 0.1);
    }

    #[test]
    fn zalesak_disk() {
        let s = ZalesakSize { lx: 1.0, ly: 1.0 };
        let r0 = f64::from(3.0f32 / 20.0f32);
        assert_ne!(r0, 0.15);
        // Above the slot, inside the disk: the distance to the slot's top.
        let w0 = r0 / 3.0;
        let top = 0.75 + r0 - w0;
        let f = init_zalesak(&s, 0.5, 0.75 + r0 - 0.5 * w0 / 2.0);
        assert!(f > 0.0 && f <= top);
        // In the slot: outside.
        assert!(init_zalesak(&s, 0.5, 0.7) < 0.0);
        // Far away: the distance to the circle.
        assert_eq!(init_zalesak(&s, 0.5, 0.0), r0 - 0.75);
    }
}
