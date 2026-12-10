//! `GaussPointsAdapt` (SolverBasics.F90:4530-5008) for the nodal elements
//! of a solver: `Number of Integration Points`, `Relative Integration
//! Order` (`Bulk` / `Boundary` over the plain one), `Element Integration
//! Points`, and the adaptive rule of `Adaptive Integration Variable`: an
//! element whose corner values of that nodal variable reach into `[Lower
//! Limit, Upper Limit]` takes `Adaptive Integration Points`, else
//! `Adaptive Integration Order` (default 1) as its relative order; the
//! others take the element's own rule.
//!
//! With `Adaptive Integration Split` an element the zero level of the
//! variable (less `Adaptive Integration Split Limit`) cuts is split into
//! pieces on either side (`CutSingleElement`, `SplitSingleElement`), and
//! the rule is the pieces' own rules mapped back into the element
//! (`GlobalToLocal`), the weights scaled to the element rule's total.
//!
//! Not ported: the `bulk gauss:` / `bc gauss:` namespaces, `Element
//! Relative Integration Order`, p elements and edge bases (callers keep
//! their own rules there), the split of anything but a linear triangle,
//! and the split's `CutInterp` values on cut-edge nodes.

use elmer_core::{normalize_key, BasisEval, ElemId, ElementType, FieldKind, MeshView, ParamMap, Params, QuadPoint};

use crate::error::SolverError;
use crate::sim::Simulation;

const CALLER: &str = "GaussPointsAdapt";

/// Whether `params` asks `GaussPointsAdapt` for the adaptive rule.
pub fn uses_adaptive(params: &ParamMap) -> bool {
    params.get("adaptive integration variable").is_some()
}

/// The adaptive part of the rule (SolverBasics.F90:4714-4742).
struct Adapt {
    var: String,
    split: bool,
    min: f64,
    max: f64,
    np: usize,
    order: i32,
}

impl Adapt {
    /// `creal` is `ListGetCReal` of a limit: it may follow `time` or MATC.
    fn read(params: &ParamMap, creal: &dyn Fn(&str) -> Result<Option<f64>, SolverError>) -> Result<Option<Self>, SolverError> {
        let Some(var) = params.string("adaptive integration variable") else { return Ok(None) };
        let var = var.to_string();
        let limit = |key: &str| creal(key).map(|v| v.unwrap_or(0.0));
        let split = params.logical("adaptive integration split") == Some(true);
        let (min, max) = if split {
            let l = limit("adaptive integration split limit")?;
            (l, l)
        } else {
            (
                limit("adaptive integration lower limit")?,
                limit("adaptive integration upper limit")?,
            )
        };
        let np = params.integer("adaptive integration points").filter(|&n| n > 0).map_or(0, |n| n as usize);
        let order = if params.get("adaptive integration points").is_some() {
            0
        } else {
            params.integer("adaptive integration order").unwrap_or(1)
        };
        Ok(Some(Adapt { var, split, min, max, np, order }))
    }
}

/// The corner count `GaussPointsAdapt` scans (`ElementCode / 100`, one
/// less for the pyramid, wedge and the 7xx family).
pub(crate) fn corner_count(code: u16) -> usize {
    let n = (code / 100) as usize;
    if n > 4 && n < 8 {
        n - 1
    } else {
        n
    }
}

impl Simulation {
    /// `GaussPointsAdapt(Element, Solver)` of nodal element `e` for the
    /// solver whose section is `params`.
    pub fn gauss_points_adapt(&self, mesh: &dyn MeshView, params: &ParamMap, e: ElemId) -> Result<Vec<QuadPoint>, SolverError> {
        let fe = self
            .backends
            .fe
            .as_ref()
            .ok_or_else(|| SolverError::NotWired("basis and quadrature for GaussPointsAdapt (elmer-fe)".into()))?;
        let is_bc = (e.0 as usize) >= mesh.n_bulk();
        if params.0.keys().any(|k| k.starts_with("bulk gauss:") || k.starts_with("bc gauss:")) {
            return Err(SolverError::Unsupported("GaussPointsAdapt: the bulk gauss: / bc gauss: namespaces".into()));
        }
        if params.get("element relative integration order").is_some() {
            return Err(SolverError::Unsupported("GaussPointsAdapt: Element Relative Integration Order".into()));
        }
        let mut rel = params.integer("relative integration order").unwrap_or(0);
        let side = if is_bc { "boundary relative integration order" } else { "bulk relative integration order" };
        if let Some(r) = params.integer(side) {
            rel = r;
        }
        let mut np = params.integer("number of integration points").filter(|&n| n > 0).map_or(0, |n| n as usize);
        let elemental = match params.string("element integration points") {
            Some(def) => Some(crate::exported::parse_elemental_gauss_rules(def)?),
            None => None,
        };
        let el = mesh.element(e);
        let etype = el.etype;
        if let Some(rules) = elemental {
            // ElementalGaussNp: a zero leaves the base count.
            if let Some(&k) = rules.get(etype.family() as usize).filter(|&&k| k > 0) {
                np = k;
            }
        } else if let Some(a) = Adapt::read(params, &|k| self.creal(params, k, mesh))? {
            rel = 0;
            np = 0;
            let var = self
                .vars
                .get(&normalize_key(&a.var))
                .ok_or_else(|| SolverError::fatal(CALLER, "> Adaptive Integration Variable < does not exist"))?;
            if var.kind != FieldKind::Nodal {
                return Err(SolverError::fatal(CALLER, "Wrong type of integration variable!"));
            }
            let n = corner_count(etype.0);
            let phi: Vec<f64> = el.nodes[..n].iter().map(|&j| var.slot(j).map_or(0.0, |s| var.values[s])).collect();
            let min_v = phi.iter().copied().fold(f64::INFINITY, f64::min);
            let max_v = phi.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if !(max_v < a.min || min_v > a.max) {
                if a.split {
                    if let Some(rule) = self.split_rule(fe, mesh, e, &phi, a.min)? {
                        return Ok(rule);
                    }
                } else {
                    rel = a.order;
                    np = a.np;
                }
            }
        }
        if np > 0 {
            Ok(fe.quadrature.gauss_points(etype, Some(np)))
        } else if rel != 0 {
            fe.quadrature.gauss_points_rel(etype, rel).ok_or_else(|| {
                SolverError::fatal(
                    "GaussPoints",
                    format!("Relative Integration Order = {rel} but a non-p element only has rules for {{-1,0,1}}"),
                )
            })
        } else {
            Ok(fe.quadrature.gauss_points(etype, None))
        }
    }
}

/// `CutSingleElement(Element, ElemNodes, ElemPhi, ElemCut)`
/// (ElementGeometry.F90:1638): the corners and edge midpoints (`n + i`, the
/// edge from corner `i` to the next) where the zero level of `phi` cuts the
/// element; a cut edge's point is written into the coordinates. A cut
/// within `Eps` of a corner marks the corner instead.
pub(crate) fn cut_single_element(phi: &[f64], ex: &mut [f64], ey: &mut [f64], ez: &mut [f64]) -> Vec<bool> {
    // `REAL(KIND=dp), PARAMETER :: Eps=1.0e-3`: a default-real literal.
    let eps = 1.0e-3_f32 as f64;
    let n = phi.len();
    let mut cut = vec![false; 2 * n];
    let h1 = phi.iter().copied().fold(f64::INFINITY, f64::min);
    let h2 = phi.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if h1 * h2 >= 0.0 {
        return cut;
    }
    for i in 0..n {
        let i2 = (i + 1) % n;
        let (h1, h2) = (phi[i], phi[i2]);
        let hprod = h1 * h2;
        if hprod < 0.0 {
            let r = h2.abs() / (h1.abs() + h2.abs());
            if r <= eps {
                cut[i2] = true;
            } else if 1.0 - r < eps {
                cut[i] = true;
            } else {
                cut[n + i] = true;
                ex[n + i] = (1.0 - r) * ex[i2] + r * ex[i];
                ey[n + i] = (1.0 - r) * ey[i2] + r * ey[i];
                ez[n + i] = (1.0 - r) * ez[i2] + r * ez[i];
            }
        } else if hprod.abs() < 1.0e-20 {
            if h1.abs() < 1.0e-20 {
                cut[i] = true;
            }
            if h2.abs() < 1.0e-20 {
                cut[i2] = true;
            }
        }
    }
    cut
}

impl Simulation {
    /// The `AdaptSplit` branch of `GaussPointsAdapt` (SolverBasics.F90:
    /// 4877-4977) for element `e` with corner values `phi`: `None` when
    /// fewer than two cut marks leave the element whole (the caller then
    /// takes its own rule).
    fn split_rule(
        &self,
        fe: &crate::backend::FeBackend,
        mesh: &dyn MeshView,
        e: ElemId,
        phi: &[f64],
        limit: f64,
    ) -> Result<Option<Vec<QuadPoint>>, SolverError> {
        let el = mesh.element(e);
        let code = el.etype.0;
        if code != 303 {
            return Err(SolverError::Unsupported(format!("Adaptive Integration Split of element type {code}")));
        }
        let n = phi.len();
        let phi: Vec<f64> = phi.iter().map(|p| p - limit).collect();
        let (mut ex, mut ey, mut ez) = (vec![0.0; 2 * n], vec![0.0; 2 * n], vec![0.0; 2 * n]);
        for (k, &node) in el.nodes[..n].iter().enumerate() {
            let x = mesh.coord(node);
            (ex[k], ey[k], ez[k]) = (x[0], x[1], x[2]);
        }
        let cut = cut_single_element(&phi, &mut ex, &mut ey, &mut ez);
        if cut.iter().filter(|&&c| c).count() <= 1 {
            return Ok(None);
        }
        // IntegStuff = GaussPoints( Element ): its total weight.
        let whole = fe.quadrature.gauss_points(el.etype, None);
        let ssum0: f64 = whole.iter().map(|q| q.weight).sum();
        let enodes: Vec<[f64; 3]> = (0..n).map(|k| [ex[k], ey[k], ez[k]]).collect();
        // SplitSingleElement starts each element afresh at its first
        // piece (every triangle case sets its SAVEd counters there).
        let mut st = crate::cutfem::SplitState::default();
        let mut pts: Vec<QuadPoint> = Vec::new();
        let mut be = BasisEval::default();
        for cnt in 1..=10 {
            let sp = crate::cutfem::split_single_element(&mut st, code, &cut, &ex, &ey, &ez, cnt)?;
            if !sp.is_cut {
                // RETURN with IntegStuff, the element's own rule. The
                // PRINT and Warn('This should be cut?') before it are not
                // logged: no logger reaches GaussPointsAdapt here.
                return Ok(Some(whole));
            }
            let m = sp.local.iter().filter(|&&k| k > 0).count();
            if !(3..=4).contains(&m) {
                return Err(SolverError::fatal(CALLER, "This is neither triangle or quad?"));
            }
            let ptype = ElementType(101 * m as u16);
            let pxyz: Vec<[f64; 3]> = sp.local[..m].iter().map(|&k| [ex[k - 1], ey[k - 1], ez[k - 1]]).collect();
            // `GlobalToLocal( u, v, w, x, y, z, pElement, ElemNodes )` takes
            // the piece's type over the element's first nodes.
            if ptype != el.etype {
                return Err(SolverError::Unsupported("Adaptive Integration Split into a quadrilateral piece".into()));
            }
            let gshape = elmer_interp::shape::Shape::get(ptype.0)
                .ok_or_else(|| SolverError::fatal(CALLER, format!("no shape for {}", ptype.0)))?;
            for q in fe.quadrature.gauss_points(ptype, None) {
                fe.basis.eval(ptype, &pxyz, q.uvw, &mut be).map_err(|m| SolverError::fatal("ElementInfo", m))?;
                let x: [f64; 3] = std::array::from_fn(|d| (0..m).map(|k| be.basis[k] * pxyz[k][d]).sum());
                let uvw = elmer_interp::geom::global_to_local(gshape, &enodes, x, mesh.dim());
                pts.push(QuadPoint { uvw, weight: be.det_j * q.weight });
            }
            if !sp.is_more {
                break;
            }
        }
        let ssum: f64 = pts.iter().map(|q| q.weight).sum();
        for q in &mut pts {
            q.weight *= ssum0 / ssum;
        }
        Ok(Some(pts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cut_triangle_marks_its_two_crossed_edges() {
        let (mut x, mut y, mut z) = (vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0], vec![0.0, 0.0, 1.0, 0.0, 0.0, 0.0], vec![0.0; 6]);
        let cut = cut_single_element(&[-1.0, 1.0, 1.0], &mut x, &mut y, &mut z);
        assert_eq!(cut, vec![false, false, false, true, false, true]);
        // Edge 1 (corners 1-2) at its midpoint, edge 3 (corners 3-1) too.
        assert_eq!((x[3], y[3]), (0.5, 0.0));
        assert_eq!((x[5], y[5]), (0.0, 0.5));
        // A crossing within Eps of a corner marks the corner.
        let cut = cut_single_element(&[-1.0e-4, 1.0, 1.0], &mut x, &mut y, &mut z);
        assert_eq!(cut, vec![true, false, false, false, false, false]);
    }

    #[test]
    fn corner_counts_skip_the_mid_nodes_of_the_middle_families() {
        assert_eq!(corner_count(303), 3);
        assert_eq!(corner_count(404), 4);
        assert_eq!(corner_count(409), 4);
        assert_eq!(corner_count(504), 4);
        assert_eq!(corner_count(605), 5);
        assert_eq!(corner_count(706), 6);
        assert_eq!(corner_count(808), 8);
    }

    #[test]
    fn adaptive_order_defaults_to_one_and_points_take_over() {
        let read = |p: &ParamMap| Adapt::read(p, &|k| Ok(p.real(k))).unwrap().expect("adaptive");
        let mut p = ParamMap::new();
        p.insert("adaptive integration variable", elmer_core::Value::Str("field".into()));
        p.insert("adaptive integration lower limit", elmer_core::Value::real(-0.5));
        p.insert("adaptive integration upper limit", elmer_core::Value::real(0.5));
        let a = read(&p);
        assert_eq!((a.min, a.max, a.order, a.np, a.split), (-0.5, 0.5, 1, 0, false));
        p.insert("adaptive integration points", elmer_core::Value::Integer(vec![9]));
        assert_eq!(read(&p).np, 9);
        p.insert("adaptive integration split", elmer_core::Value::Logical(true));
        p.insert("adaptive integration split limit", elmer_core::Value::real(0.25));
        let a = read(&p);
        assert_eq!((a.min, a.max, a.split), (0.25, 0.25, true));
    }
}
