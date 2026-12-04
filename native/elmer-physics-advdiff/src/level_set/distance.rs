// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of Elmer FEM (fem/src/modules/LevelSet and the level-set tests), LGPL-2.1-or-later.
//! `LevelSetDistance` (LevelSetDistance.F90): every `Extract Interval`
//! visits the zero level of the level-set function is extracted as line
//! segments (`ExtractZeroLevel`: each element split into triangles,
//! `TriangleIsoLineWeights`), optionally saved to `Filename` with every
//! scalar field interpolated at the segment ends; every `Reinitialize
//! Interval` visits the function is replaced by the signed distance to
//! those segments (`ComputeDistance`), the previous time levels shifted by
//! the same amount.
//!
//! Refused: `Levelset Convect` (the advection of the segments with
//! `ComputeDistanceWithDirection`) and partitioned runs (the Fortran's MPI
//! exchange is compiled out: `Fatal`).

use std::io::Write;

use elmer_core::{ElemId, ParamMap, Params};
use elmer_solver::fortran_fmt::es;
use elmer_solver::{Solver, SolverCtx, SolverError, VarHandle};

use super::{element_geometry, slot_of, AEPS};

const CALLER: &str = "LevelSetDistance";

pub fn factory(_params: &ParamMap) -> Result<Box<dyn Solver>, SolverError> {
    Ok(Box::new(LevelSetDistance::default()))
}

/// The `SAVE`d state of the Fortran.
#[derive(Default)]
pub struct LevelSetDistance {
    /// `TimesVisited`.
    times_visited: i64,
    /// `ExtractZeroLevel`'s `VisitedTimes`.
    extract_visits: i64,
    /// `ExtractZeroLevel`'s `NumberOfFields`.
    number_of_fields: usize,
    /// `Distance` allocated by the solver when it has no variable.
    own_distance: Option<Vec<f64>>,
}

/// The node weights `(w0, w1)` of the two ends of a zero line.
pub type IsoLineWeights = ([f64; 3], [f64; 3]);

/// `TriangleIsoLineWeights( NX, NY, NZ, S, w0, w1, Found )`: the weights of
/// the triangle's nodes at the two ends of its zero line of `s`; `None`
/// when the triangle has none. A sign pattern the Fortran cannot handle
/// (it `STOP`s) is an error.
pub fn triangle_iso_line_weights(s: [f64; 3]) -> Result<Option<IsoLineWeights>, String> {
    let mut w0 = [0.0f64; 3];
    let mut w1 = [0.0f64; 3];
    if s[0].abs() < AEPS && s[1].abs() < AEPS {
        w0[0] = 1.0;
        w1[1] = 1.0;
    } else if s[0].abs() < AEPS && s[2].abs() < AEPS {
        w0[0] = 1.0;
        w1[2] = 1.0;
    } else if s[1].abs() < AEPS && s[2].abs() < AEPS {
        w0[1] = 1.0;
        w1[2] = 1.0;
    } else if s.iter().all(|&x| x <= 0.0) || s.iter().all(|&x| x >= 0.0) {
        return Ok(None);
    } else if (s[0] >= 0.0 && s[1] >= 0.0) || (s[0] <= 0.0 && s[1] <= 0.0) {
        let t = -s[0] / (s[2] - s[0]);
        w0[2] = t;
        w0[0] = 1.0 - t;
        let t = -s[1] / (s[2] - s[1]);
        w1[2] = t;
        w1[1] = 1.0 - t;
    } else if (s[0] >= 0.0 && s[2] >= 0.0) || (s[0] <= 0.0 && s[2] <= 0.0) {
        let t = -s[0] / (s[1] - s[0]);
        w0[1] = t;
        w0[0] = 1.0 - t;
        let t = -s[2] / (s[1] - s[2]);
        w1[1] = t;
        w1[2] = 1.0 - t;
    } else if (s[1] >= 0.0 && s[2] >= 0.0) || (s[1] <= 0.0 && s[2] <= 0.0) {
        let t = -s[1] / (s[0] - s[1]);
        w0[0] = t;
        w0[1] = 1.0 - t;
        let t = -s[2] / (s[0] - s[2]);
        w1[0] = t;
        w1[2] = 1.0 - t;
    } else {
        return Err(format!("TriangleIsoLineWeights: this should not occur {} {} {}", s[0], s[1], s[2]));
    }
    Ok(Some((w0, w1)))
}

/// `SUM( w * a )` of three.
fn sum3(w: &[f64; 3], a: &[f64; 3]) -> f64 {
    let mut s = 0.0;
    for k in 0..3 {
        s += w[k] * a[k];
    }
    s
}

/// `ComputeDistance( xp, yp, zp )`: the distance of `(xp, yp)` to the
/// nearest of the segments `[x0, y0, x1, y1]`, `HUGE` without any.
pub fn compute_distance(segments: &[[f64; 4]], xp: f64, yp: f64) -> f64 {
    let mut dist = f64::MAX;
    for z in segments {
        let (x0, y0, x1, y1) = (z[0], z[1], z[2], z[3]);
        let a = xp - x0;
        let b = x0 - x1;
        let d = y0 - y1;
        let c = yp - y0;
        let mut s = b * b + d * d;
        let mut x = x0;
        let mut y = y0;
        if s > 10.0 * AEPS {
            let t = -(a * b + c * d) / s;
            // MIN( MAX( t, 0 ), 1 )
            let t = if t > 0.0 { t } else { 0.0 };
            s = if t < 1.0 { t } else { 1.0 };
            x = (1.0 - s) * x0 + s * x1;
            y = (1.0 - s) * y0 + s * y1;
        }
        let r = ((xp - x) * (xp - x) + (yp - y) * (yp - y)).sqrt();
        if r < dist {
            dist = r;
        }
    }
    dist
}

/// `ES20.11E3`.
fn es_e3(x: f64) -> String {
    let s = es(x, 40, 11);
    let s = s.trim();
    let out = match s.rfind(['E', 'e']) {
        Some(i) if x.is_finite() => {
            let (mant, exp) = s.split_at(i);
            let exp = &exp[1..];
            let (sign, digits) = match exp.as_bytes().first() {
                Some(b'-') => ('-', &exp[1..]),
                Some(b'+') => ('+', &exp[1..]),
                _ => ('+', exp),
            };
            format!("{mant}E{sign}{digits:0>3}")
        }
        _ => s.to_string(),
    };
    if out.len() > 20 {
        "*".repeat(20)
    } else {
        format!("{out:>20}")
    }
}

/// `I4`.
fn i4(i: i64) -> String {
    let s = i.to_string();
    if s.len() > 4 {
        "****".into()
    } else {
        format!("{s:>4}")
    }
}

/// A scalar field of `Model % Variables` as `ExtractZeroLevel` saves it:
/// output on, more than one value, one dof. Components of vector fields
/// are listed after their parent, as Elmer keeps them as variables of
/// their own.
struct SavedField {
    name: String,
    values: Vec<f64>,
    perm: Option<Vec<u32>>,
}

fn saved_fields(ctx: &SolverCtx<'_>) -> Vec<SavedField> {
    let vars = &ctx.sim.vars;
    let mut out = Vec::new();
    for (name, h) in vars.names_in_order() {
        let (v, values) = match h {
            VarHandle::Primary(id) => {
                let v = vars.by_id(id);
                if v.dofs != 1 {
                    continue;
                }
                (v, v.values.clone())
            }
            VarHandle::Component { parent, component } => {
                let v = vars.by_id(parent);
                (v, v.values.iter().skip(component).step_by(v.dofs.max(1)).copied().collect())
            }
        };
        if !v.output || values.len() == 1 {
            continue;
        }
        out.push(SavedField { name, values, perm: v.perm.as_deref().map(<[u32]>::to_vec) });
    }
    out
}

impl LevelSetDistance {
    /// `ExtractZeroLevel()`: the zero-level segments, written to
    /// `Filename` when given.
    fn extract_zero_level(
        &mut self,
        ctx: &SolverCtx<'_>,
        surface: &[f64],
        surf_perm: Option<&[u32]>,
    ) -> Result<Vec<[f64; 4]>, SolverError> {
        self.extract_visits += 1;
        let p = ctx.params();
        let mut file = None;
        let mut filename = String::new();
        let mut append = false;
        if let Some(f) = p.string("filename") {
            filename = f.trim().to_string();
            let numbering = p.logical("filename numbering") == Some(true);
            append = p.logical("file append") == Some(true);
            let open = |name: &str, app: bool| -> Result<std::fs::File, SolverError> {
                let r = if app {
                    std::fs::OpenOptions::new().append(true).create(true).open(name)
                } else {
                    std::fs::File::create(name)
                };
                r.map_err(|e| SolverError::fatal(CALLER, format!("cannot open {name}: {e}")))
            };
            if numbering {
                filename = format!("{filename}{}", self.extract_visits);
                file = Some(open(&filename, false)?);
            } else if append && self.extract_visits > 1 {
                file = Some(open(&filename, true)?);
            } else {
                file = Some(open(&filename, false)?);
            }
        }
        let fields = if file.is_some() { saved_fields(ctx) } else { Vec::new() };
        let done_time = ctx.sim.slots.iter().find(|s| s.id == ctx.solver_id()).map_or(0, |s| s.done_time);
        let mut out = String::new();

        let mut segments = Vec::new();
        let surf_at = |n: u32| -> Result<f64, SolverError> {
            slot_of(surf_perm, n)
                .and_then(|s| surface.get(s).copied())
                .ok_or_else(|| SolverError::fatal(CALLER, format!("the level set has no value at node {}", n + 1)))
        };
        for t in 0..ctx.mesh.n_bulk() {
            let e = ElemId(t as u32);
            let (etype, nodes, _) = element_geometry(ctx, e);
            let srf_el: Vec<f64> = nodes.iter().map(|&n| surf_at(n)).collect::<Result<_, _>>()?;
            if srf_el.iter().all(|&s| s < 0.0) || srf_el.iter().all(|&s| s > 0.0) {
                continue;
            }
            let corners = etype.0 / 100;
            if !(3..=4).contains(&corners) {
                ctx.warn("ExtractZeroLevel", "Implemented only for triangles and quads");
                if corners > 4 {
                    return Err(SolverError::Unsupported(format!(
                        "{CALLER}: zero level of element type {} (triangles and quadrilaterals only)",
                        etype.0
                    )));
                }
            }
            for div in 1..=(corners as i32 - 2) {
                let local: [usize; 3] = match (corners, div) {
                    (3, _) => [0, 1, 2],
                    (_, 1) => [0, 1, 3],
                    _ => [1, 2, 3],
                };
                let tri = local.map(|k| nodes[k]);
                let srf = [surf_at(tri[0])?, surf_at(tri[1])?, surf_at(tri[2])?];
                if srf.iter().all(|&s| s < 0.0) || srf.iter().all(|&s| s > 0.0) {
                    continue;
                }
                let c = tri.map(|n| ctx.mesh.coord(n));
                let nx = [c[0][0], c[1][0], c[2][0]];
                let ny = [c[0][1], c[1][1], c[2][1]];
                let Some((w0, w1)) = triangle_iso_line_weights(srf).map_err(|m| SolverError::fatal(CALLER, m))? else {
                    continue;
                };
                let x0 = sum3(&w0, &nx);
                let y0 = sum3(&w0, &ny);
                let x1 = sum3(&w1, &nx);
                let y1 = sum3(&w1, &ny);
                let r1x = x1 - x0;
                let r1y = y1 - y0;
                let ds1 = (r1x * r1x + r1y * r1y).sqrt();
                if ds1 < AEPS {
                    continue;
                }
                segments.push([x0, y0, x1, y1]);
                if file.is_some() {
                    for w in [&w0, &w1] {
                        if append {
                            out.push_str(&i4(done_time as i64));
                        }
                        for f in &fields {
                            let mut fval = 0.0;
                            for k in 0..3 {
                                let l = match &f.perm {
                                    Some(p) => p.get(tri[k] as usize).copied().filter(|&s| s != elmer_core::NO_DOF),
                                    None => Some(tri[k]),
                                };
                                if let Some(l) = l {
                                    fval += w[k] * f.values[l as usize];
                                }
                            }
                            out.push_str(&es_e3(fval));
                        }
                        out.push_str(" \n");
                    }
                }
            }
        }

        if let Some(mut f) = file {
            let io = |e: std::io::Error| SolverError::fatal(CALLER, format!("writing {filename}: {e}"));
            f.write_all(out.as_bytes()).map_err(io)?;
            let m = fields.len();
            if m != self.number_of_fields {
                if self.number_of_fields > 0 {
                    ctx.warn("ExtractZeroLevel", "Mismacth in number of fields");
                    println!("{m:>12}  vs. {:>12}", self.number_of_fields);
                }
                self.number_of_fields = m;
                let names = format!("{filename}.names");
                let mut s = format!("Variables in file: {filename}\n");
                s.push_str(&format!("{:>3}: timestep\n", 1));
                for (j, f) in fields.iter().enumerate() {
                    s.push_str(&format!("{:>3}: {}\n", j + 2, f.name));
                }
                std::fs::write(&names, s).map_err(|e| SolverError::fatal(CALLER, format!("writing {names}: {e}")))?;
            }
        }
        Ok(segments)
    }
}

impl Solver for LevelSetDistance {
    fn solve(&mut self, ctx: &mut SolverCtx<'_>, _dt: f64, _transient: bool) -> Result<(), SolverError> {
        self.times_visited += 1;
        let p = ctx.params().clone();
        let reinit_interval = i64::from(p.integer("reinitialize interval").unwrap_or(1));
        let extract_interval = p.integer("extract interval").map_or(reinit_interval, i64::from);
        let reinitialize = reinit_interval != 0 && self.times_visited % reinit_interval == 0;
        let extract = if extract_interval == 0 {
            reinitialize
        } else {
            reinitialize || self.times_visited % extract_interval == 0
        };
        if !extract {
            ctx.info(CALLER, "--------------------------------------", 4);
            ctx.info(CALLER, "Doing nothing this time", 4);
            ctx.info(CALLER, "--------------------------------------", 4);
            return Ok(());
        }

        // The variable that should be reinitialized.
        let surf_name = p
            .string("levelset variable")
            .map(elmer_core::normalize_key)
            .unwrap_or_else(|| "surface".into());
        let Some(surf) = ctx.sim.vars.get(&surf_name) else {
            ctx.warn(CALLER, &format!("SurfSol does not exist: {surf_name}"));
            return Ok(());
        };
        let surface = surf.values.clone();
        let surf_perm: Option<Vec<u32>> = surf.perm.as_deref().map(<[u32]>::to_vec);

        if p.logical("levelset convect") == Some(true) {
            return Err(SolverError::Unsupported(format!(
                "{CALLER}: Levelset Convect (ComputeDistanceWithDirection) is not ported"
            )));
        }
        if ctx.comm.size() > 1 {
            return Err(SolverError::fatal(CALLER, "Subroutine not compiled with MPI!"));
        }

        ctx.info(CALLER, "--------------------------------------", 4);
        ctx.info(CALLER, "Extracting the zero levelset", 4);
        ctx.info(CALLER, "--------------------------------------", 4);
        let segments = self.extract_zero_level(ctx, &surface, surf_perm.as_deref())?;
        if segments.is_empty() {
            ctx.warn(CALLER, "The does not seem to be a zero level-set present, exiting...");
            return Ok(());
        }
        if !reinitialize {
            ctx.info(CALLER, "Exiting without reinitialization", 4);
            return Ok(());
        }

        ctx.info(CALLER, "--------------------------------------", 4);
        ctx.info(CALLER, "Computing the signed distance function", 4);
        ctx.info(CALLER, "--------------------------------------", 4);

        // `DistanceSol => Solver % Variable`, else an array of the size of
        // the level set on its permutation.
        let own_var = ctx.variable_name().map(str::to_string);
        let (mut distance, dist_perm): (Vec<f64>, Option<Vec<u32>>) = match &own_var {
            Some(name) => {
                let v = ctx.sim.vars.get(name).ok_or_else(|| SolverError::NoVariable(name.clone()))?;
                (v.values.clone(), v.perm.as_deref().map(<[u32]>::to_vec))
            }
            None => {
                let d = self.own_distance.get_or_insert_with(|| vec![0.0; surface.len()]);
                (std::mem::take(d), surf_perm.clone())
            }
        };
        for i in 0..ctx.mesh.n_nodes() as u32 {
            let Some(k) = slot_of(dist_perm.as_deref(), i) else { continue };
            let c = ctx.mesh.coord(i);
            if k >= distance.len() {
                return Err(SolverError::fatal(CALLER, "the distance permutation exceeds its values"));
            }
            distance[k] = compute_distance(&segments, c[0], c[1]);
        }
        // WHERE( Surface < 0 ) Distance = -Distance
        if distance.len() != surface.len() {
            return Err(SolverError::fatal(
                CALLER,
                "the distance and the level set have different sizes (WHERE of non-conformable arrays)",
            ));
        }
        for (d, s) in distance.iter_mut().zip(&surface) {
            if *s < 0.0 {
                *d = -*d;
            }
        }

        let n = ctx.mesh.n_nodes() as f64;
        let mut sum = 0.0;
        for d in &distance {
            sum += d * d;
        }
        let norm = (sum / n).sqrt();

        // Apply the reinitialization to the primary levelset field.
        if p.logical("reinitialize passive") == Some(true) {
            ctx.info(CALLER, "Reinitialization not applied to Levelset function", 4);
        } else {
            let v = ctx.sim.vars.get_mut(&surf_name).ok_or_else(|| SolverError::NoVariable(surf_name.clone()))?;
            // Update also the previous timesteps so that the differentials
            // remain unchanged.
            if !v.prev_values.is_empty() {
                let j = v.prev_values.len().min(2);
                if reinit_interval > j as i64 {
                    for prev in v.prev_values.iter_mut().take(j) {
                        for ((pv, d), s) in prev.iter_mut().zip(&distance).zip(&surface) {
                            *pv = *pv + d - s;
                        }
                    }
                }
            }
            v.values.copy_from_slice(&distance);
            v.values_changed = true;
        }

        match &own_var {
            Some(name) => {
                let v = ctx.sim.vars.get_mut(name).ok_or_else(|| SolverError::NoVariable(name.clone()))?;
                v.values.copy_from_slice(&distance);
                v.values_changed = true;
                v.conv.norm = norm;
            }
            None => self.own_distance = Some(distance),
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iso_line_of_a_triangle() {
        // Node 3 alone on the positive side: the line cuts edges 1-3 and 2-3.
        let (w0, w1) = triangle_iso_line_weights([-1.0, -1.0, 1.0]).unwrap().unwrap();
        assert_eq!(w0, [0.5, 0.0, 0.5]);
        assert_eq!(w1, [0.0, 0.5, 0.5]);
        // Two zero nodes: the edge between them.
        let (w0, w1) = triangle_iso_line_weights([0.0, 1.0, 0.0]).unwrap().unwrap();
        assert_eq!(w0, [1.0, 0.0, 0.0]);
        assert_eq!(w1, [0.0, 0.0, 1.0]);
        assert!(triangle_iso_line_weights([1.0, 2.0, 0.0]).unwrap().is_none());
    }

    #[test]
    fn distance_to_segments() {
        let seg = [[0.0, 0.0, 1.0, 0.0]];
        assert_eq!(compute_distance(&seg, 0.5, 2.0), 2.0);
        // Beyond an end: the distance to the end point.
        assert_eq!(compute_distance(&seg, 4.0, 4.0), 5.0);
        assert_eq!(compute_distance(&[], 0.0, 0.0), f64::MAX);
    }

    #[test]
    fn fortran_formats() {
        assert_eq!(es_e3(1.0), "  1.00000000000E+000");
        assert_eq!(es_e3(-0.25), " -2.50000000000E-001");
        assert_eq!(i4(5), "   5");
    }
}
