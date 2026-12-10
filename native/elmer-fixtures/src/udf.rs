//! Scalar `Procedure` fixtures: functions with Elmer's `ExecRealFunction`
//! shape `FUNCTION F(Model, n, t)`.
//!
//! Each fixture has a plain Rust core returning `Result` and an adapter
//! that fits [`elmer_expr::NodeFn`]. The adapter turns a Fortran `Fatal`
//! into a panic: `NodeFn` has no error channel, and Elmer halts the run at
//! that point too.

use std::sync::{Arc, Mutex, PoisonError};

use elmer_expr::NodeFn;

use crate::{FixtureError, ModelView};

/// `ConstantParamFunc/MySource.F90`: `f = SIN(tx(1)+tx(2))`.
///
/// The case calls it as `Variable "time, 3"`, so `tx(1)` is time and `tx(2)`
/// the constant parameter. The function reads neither `Model` nor `n`.
pub fn my_source(tx: [f64; 2]) -> f64 {
    (tx[0] + tx[1]).sin()
}

/// [`my_source`] as a registry function. The node is ignored, so it also
/// works for integration-point evaluation (`u32::MAX`).
pub fn my_source_fn() -> NodeFn {
    Arc::new(|_node, tx| match tx {
        [t, c, ..] => my_source([*t, *c]),
        _ => panic!("MySource: needs two arguments (time and a constant), got {}", tx.len()),
    })
}

/// The squared cylinder radius of `AdvDiffFCT/InitDist.f90` as the Fortran
/// compares it. `0.3**2` is written without a `_dp` suffix, so gfortran folds
/// it in single precision and widens the result for the comparison with a
/// double; the pristine `InitDist.so` stores `0x3FB70A3D80000000`, not the
/// double `0.09`. Boundary points depend on the difference.
pub const INIT_DIST_RADIUS_SQ: f64 = (0.3_f32 * 0.3_f32) as f64;

/// `AdvDiffFCT/InitDist.f90` at a point: `1` strictly inside the cylinder of
/// radius `0.3` around `(0.5, 0)`, else `0`. Points on the rim give `0`.
pub fn init_dist(x: f64, y: f64) -> f64 {
    let dx = x - 0.5;
    if dx * dx + y * y < INIT_DIST_RADIUS_SQ {
        1.0
    } else {
        0.0
    }
}

/// `InitDist` bound to a model: the Fortran reads `Model % Nodes % x(n)` and
/// `y(n)`; the time argument is unused.
///
/// The Fortran also `SAVE`s `Visited`, `a1` and `a2` and sets them on the
/// first call. Nothing reads them, so no state is kept here.
pub fn init_dist_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        if node == u32::MAX {
            panic!("InitDist: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
        }
        let c = model.coord(node);
        init_dist(c[0], c[1])
    })
}

/// `SourceFun` of `RaviartThomas2D/Source.F90` and `BDM2D/Source.F90` at
/// node `n`: `f = 32 (yq - yq**2 + xq - xq**2)`.
pub fn mixed_source_2d_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        if node == u32::MAX {
            panic!("SourceFun: called at an integration point; the Fortran indexes Mesh % Nodes % x(n)");
        }
        let c = model.coord(node);
        let (xq, yq) = (c[0], c[1]);
        32.0 * (yq - yq * yq + xq - xq * xq)
    })
}

/// `SourceFun` of `RaviartThomas3D/Source.F90` at node `n`: `f = 128 *
/// ((yq**2 - 1/4)(zq**2 - 1/4) + (xq**2 - 1/4)(zq**2 - 1/4) + (xq**2 -
/// 1/4)(yq**2 - 1/4))`.
pub fn mixed_source_3d_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        if node == u32::MAX {
            panic!("SourceFun: called at an integration point; the Fortran indexes Mesh % Nodes % x(n)");
        }
        let c = model.coord(node);
        let (xq, yq, zq) = (c[0], c[1], c[2]);
        128.0
            * ((yq * yq - 1.0 / 4.0) * (zq * zq - 1.0 / 4.0)
                + (xq * xq - 1.0 / 4.0) * (zq * zq - 1.0 / 4.0)
                + (xq * xq - 1.0 / 4.0) * (yq * yq - 1.0 / 4.0))
    })
}

/// Tolerances `1dtests/Source.f90` and `1dtests_MeshLevels/Source.f90`
/// check the polynomial steps against; they are the only difference between
/// the two sources.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OneDTolerances {
    /// Step 3 (parabola) and step 4 (cubic).
    pub polynomial: f64,
    /// Step 5 (sine).
    pub sine: f64,
}

impl OneDTolerances {
    /// `1dtests`.
    pub const ONE_D_TESTS: Self = Self { polynomial: 1.0e-10, sine: 1.0e-4 };
    /// `1dtests_MeshLevels`, whose multigrid-level mesh solves less exactly.
    pub const MESH_LEVELS: Self = Self { polynomial: 1.0e-8, sine: 1.0e-4 };
}

/// `1dtests/Source.f90`: the right-hand side of a five-step Poisson check,
/// with the Fortran's checks of the previous step's solution.
///
/// One instance is one Fortran process: `OldStep` (`INTEGER :: OldStep = -1`,
/// implicitly `SAVE`d) lives in the instance, so two instances never share
/// it.
pub struct OneDSource {
    model: Arc<dyn ModelView>,
    tol: OneDTolerances,
    old_step: Mutex<i64>,
}

impl OneDSource {
    pub fn new(model: Arc<dyn ModelView>, tol: OneDTolerances) -> Self {
        Self { model, tol, old_step: Mutex::new(-1) }
    }

    /// The step the last successful check ran for (`OldStep`; `-1` before).
    pub fn old_step(&self) -> i64 {
        *self.old_step.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// `FUNCTION Source(Model, n, f)`: `node` is 0-based, `f` the value of
    /// `Variable Potential` there.
    ///
    /// On steps 2 to 5 the first call of a step checks the solution of the
    /// previous step at every node against its analytic form and fails with
    /// the Fortran's `Fatal` text if it is off. `OldStep` moves only after a
    /// clean check, so a failed check fails again on the next call.
    pub fn eval(&self, node: u32, f: f64) -> Result<f64, FixtureError> {
        const CALLER: &str = "Source";
        if node == u32::MAX {
            return Err(FixtureError::Undefined {
                caller: CALLER,
                what: "called at an integration point; the Fortran indexes Nodes % x(-gauss point)".into(),
            });
        }
        // NINT rounds half away from zero, as f64::round does.
        let step = self.model.time().round() as i64;

        let mut old_step = self.old_step.lock().unwrap_or_else(PoisonError::into_inner);
        if step > 1 && step != *old_step {
            for i in 0..self.model.n_nodes() as u32 {
                let x = self.model.coord(i)[0];
                let s = self.model.value("potential", i).ok_or_else(|| FixtureError::Undefined {
                    caller: CALLER,
                    what: format!("node {} has no Potential value; the Fortran reads P % Values(0)", i + 1),
                })?;
                check_previous_solution(step, x, s, self.tol)?;
            }
            *old_step = step;
        }

        let x = self.model.coord(node)[0];
        match step {
            1 => Ok(0.0),
            2 => Ok(1.0),
            3 => Ok(x),
            4 | 5 => Ok(f),
            _ => Err(FixtureError::Undefined {
                caller: CALLER,
                what: format!("step {step} is outside 1..=5 and the Fortran leaves h unset"),
            }),
        }
    }

    /// Adapter for the registry; see the module note on `Fatal`.
    pub fn into_fn(self) -> NodeFn {
        Arc::new(move |node, deps| {
            let f = deps.first().copied().unwrap_or_else(|| {
                panic!("Source: needs the Potential value as its argument (Variable Potential)")
            });
            self.eval(node, f).unwrap_or_else(|e| panic!("{e}"))
        })
    }
}

/// The `SELECT CASE(Step)` of the previous-result check at one node.
fn check_previous_solution(step: i64, x: f64, s: f64, tol: OneDTolerances) -> Result<(), FixtureError> {
    use std::f64::consts::PI;
    let fatal = |message| Err(FixtureError::Fatal { caller: "Source", message });
    match step {
        2 if s != 0.0 => fatal("Not able to integrate a zero field ?"),
        3 if (s + (x * x - PI * x) / 2.0).abs() > tol.polynomial => fatal("Not able to integrate parabola ?"),
        4 if (s + (x * x * x - PI * PI * x) / 6.0).abs() > tol.polynomial => {
            fatal("Not able to integrate 3d deg polynomial?")
        }
        5 if (s - 2.0 * x.sin()).abs() > tol.sine => fatal("Not able to integrate sine?"),
        _ => Ok(()),
    }
}

/// Where a fixture's `PRINT *` goes: one record per call, without the
/// newline.
pub type PrintSink = Arc<dyn Fn(&str) + Send + Sync>;

/// `PRINT *` to standard output, as the Fortran does.
pub fn stdout_sink() -> PrintSink {
    Arc::new(|line| println!("{line}"))
}

/// A `REAL(dp)` as gfortran's list-directed output writes it after an
/// earlier item: a separator blank, then `G25.17E3` (`F` form with five
/// trailing blanks for `0.1 <= |x| < 1e17`, `1PE` form otherwise).
pub fn list_real(x: f64) -> String {
    const SIG: usize = 17;
    // The decimal exponent after rounding to 17 digits picks the form.
    let e = format!("{:.*e}", SIG - 1, x.abs());
    let (mantissa, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let sign = if x.is_sign_negative() && x != 0.0 { "-" } else { "" };
    if x == 0.0 {
        return format!(" {:>20}{:5}", format!("{:.*}", SIG - 1, 0.0), "");
    }
    if (-1..SIG as i32 - 1).contains(&exp) {
        let decimals = (SIG as i32 - 1 - exp) as usize;
        let f = format!("{sign}{:.*}", decimals, x.abs());
        format!(" {f:>20}{:5}", "")
    } else {
        let es = format!("{sign}{mantissa}E{}{:03}", if exp < 0 { '-' } else { '+' }, exp.abs());
        format!(" {es:>25}")
    }
}

/// `HeatControlExplicit/AlternatingSource.F90`: a heat source of `+1` or
/// `-1` whose sign flips when the control value crosses `+-0.07`.
///
/// The case calls it as `Variable "cpar, time"`: `x(1)` is the control
/// value at the centre point, `x(2)` the time. `sgn` (`INTEGER :: sgn = 1`,
/// `SAVE`d) lives in the instance. Each flip prints `Neg source:` or `Pos
/// source:` with the time and the control value; the Fortran prints on
/// rank 0 only (`ParEnv % MyPe == 0`), which `rank0` says.
pub struct AlternatingSource {
    sgn: Mutex<i32>,
    rank0: bool,
    out: PrintSink,
}

impl AlternatingSource {
    /// `tlim`.
    pub const LIMIT: f64 = 0.07;

    pub fn new(rank0: bool, out: PrintSink) -> Self {
        Self { sgn: Mutex::new(1), rank0, out }
    }

    /// The current sign (`sgn`).
    pub fn sign(&self) -> i32 {
        *self.sgn.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// `f = sgn * 1.0` after the switching checks for `x = (tcenter, time)`.
    pub fn eval(&self, tcenter: f64, time: f64) -> f64 {
        let mut sgn = self.sgn.lock().unwrap_or_else(PoisonError::into_inner);
        if *sgn == 1 && tcenter > Self::LIMIT {
            if self.rank0 {
                (self.out)(&format!(" Neg source:{}{}", list_real(time), list_real(tcenter)));
            }
            *sgn = -1;
        }
        if *sgn == -1 && tcenter < -Self::LIMIT {
            if self.rank0 {
                (self.out)(&format!(" Pos source:{}{}", list_real(time), list_real(tcenter)));
            }
            *sgn = 1;
        }
        f64::from(*sgn)
    }

    /// Adapter for the registry: the arguments are `(cpar, time)`.
    pub fn into_fn(self) -> NodeFn {
        Arc::new(move |_node, x| match x {
            [tcenter, time, ..] => self.eval(*tcenter, *time),
            _ => panic!("AlternatingSource: needs two arguments (control value and time), got {}", x.len()),
        })
    }
}

/// `fsi_beam/FsiStuff.f90`'s `Youngs` at a point: `1 / |(x, y) - (11,
/// 4.9)|`. `4.9` is a default-real literal, so gfortran widens the single
/// precision `4.9` (`4.900000095367432`).
pub fn fsi_youngs(x: f64, y: f64) -> f64 {
    let y0 = 4.9_f32 as f64;
    1.0 / ((x - 11.0).powi(2) + (y - y0).powi(2)).sqrt()
}

/// `FsiStuff.f90`'s `InFlow` at height `y` and time `t`: the parabolic
/// profile `(10 y - y^2) / 25`, ramped linearly over the first 8 time units.
pub fn fsi_inflow(y: f64, t: f64) -> f64 {
    let v0 = (-(y * y) + 10.0 * y) / 25.0;
    let vt = if t < 8.0 { t / 8.0 } else { 1.0 };
    v0 * vt
}

fn node_coord(model: &dyn ModelView, node: u32, caller: &str) -> [f64; 3] {
    if node == u32::MAX {
        panic!("{caller}: called at an integration point; the Fortran indexes Nodes % x(-gauss point)");
    }
    model.coord(node)
}

/// [`fsi_youngs`] bound to a model; the argument (time) is unused.
pub fn fsi_youngs_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _t| {
        let c = node_coord(&*model, node, "Youngs");
        fsi_youngs(c[0], c[1])
    })
}

/// [`fsi_inflow`] bound to a model; the argument is time.
pub fn fsi_inflow_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, t| {
        let c = node_coord(&*model, node, "InFlow");
        let time = *t.first().unwrap_or_else(|| panic!("InFlow: needs the time argument"));
        fsi_inflow(c[1], time)
    })
}

/// `ModelPDEipadapt/Capacity.F90`: `1` where `|t / Width| > 1`, else `1 +
/// 0.5 (1 + cos(pi x)) / Width`, `Width` being the Simulation's `Bandwidth
/// Parameter`; prints it on the first call.
pub fn capacity(t: f64, width: f64) -> f64 {
    let x = (t / width).abs();
    if x > 1.0 {
        1.0
    } else {
        1.0 + 0.5 * (1.0 + (std::f64::consts::PI * x).cos()) / width
    }
}

/// [`capacity`] with its `SAVE`d first-call print.
pub fn capacity_fn(width: f64, out: PrintSink) -> NodeFn {
    let visited = std::sync::atomic::AtomicBool::new(false);
    Arc::new(move |_, args| {
        if !visited.swap(true, std::sync::atomic::Ordering::Relaxed) {
            out(&format!(" Bandwidth Parameter:{}", list_real(width)));
        }
        capacity(args.first().copied().unwrap_or(0.0), width)
    })
}

/// `MeshSolverCubeToSphere/SphereDistance.F90`: the distance of node `n`
/// of the (current) mesh from the origin; the argument is unused.
pub fn sphere_distance_fn(model: Arc<dyn ModelView>) -> NodeFn {
    Arc::new(move |node, _| {
        let [x, y, z] = node_coord(&*model, node, "SphereDistance");
        (x * x + y * y + z * z).sqrt()
    })
}

/// `fsi_beam_optimize/WallProfiles.f90`'s `LeftWall` (`left`) and
/// `RightWall`: the wall's x displacement at node `n` from the parameters
/// of the global `opt` (FindOptimum's variable, read live): with `s = 1 -
/// y`, `Opt(1) s` (`Opt(2) s` for the right wall without `Fixed Area`)
/// plus `Opt(j) ((i+1) s^i - i s^(i-1))` for `i = 2, 3, ...` over every
/// second parameter from `nstart` (2 with `Fixed Area`, else 3), the right
/// wall taking the next one.
pub fn wall_profile_fn(model: Arc<dyn ModelView>, fixed_area: bool, left: bool) -> NodeFn {
    Arc::new(move |node, _| {
        let [_, y, _] = node_coord(&*model, node, if left { "LeftWall" } else { "RightWall" });
        let mut opt = Vec::new();
        for k in 0.. {
            let mut v = [0.0];
            model.component_values("opt", k, &[0], &mut v);
            if v[0] == elmer_expr::MISSING || k >= 64 {
                break;
            }
            opt.push(v[0]);
        }
        if opt.is_empty() {
            panic!("WallProfiles: no 'opt' variable (the LB1 ... RB5 Simulation fallback is not ported)");
        }
        let nopt = opt.len();
        let nstart = if fixed_area { 2 } else { 3 };
        let y = 1.0 - y;
        let mut f = 0.0;
        f += if left || fixed_area { opt[0] * y } else { opt[1] * y };
        for (i, j) in (2i32..).zip((nstart..=nopt).step_by(2)) {
            let fi = f64::from(i + 1) * y.powi(i) - f64::from(i) * y.powi(i - 1);
            f += if left { opt[j - 1] } else { opt[j] } * fi;
        }
        f
    })
}

/// `ArteryOutlet/Motion.f90`: the pump's displacement at time `t`, rising
/// as `umax/2 (sin((2 t - tpulse/2)/tpulse pi) + 1)` to `umax = 0.05` over
/// the first half of `tpulse = 0.6`, then held. The node's `x`, which the
/// Fortran reads, is unused.
pub fn artery_motion(t: f64) -> f64 {
    let (umax, tpulse) = (0.05_f64, 0.6_f64);
    if t < tpulse / 2.0 {
        (umax / 2.0) * (((2.0 * t - tpulse / 2.0) / tpulse * std::f64::consts::PI).sin() + 1.0)
    } else {
        umax
    }
}
