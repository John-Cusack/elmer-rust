//! `TimeProfileBC/TimeProfile.F90`: a boundary profile along `tx` (the
//! case passes `coordinate 1`) interpolated from the boundary condition's
//! `Timeprofile` table, whose values are replaced on the first call of each
//! timestep by the boundary condition's `Timeprofile point i` (functions of
//! time, `ListGetCReal`).

use std::sync::{Arc, Mutex, PoisonError};

use elmer_core::{DependentKind, ParamMap, Params, Value};
use elmer_expr::{MatcEngine, NodeFn, UdfRegistry};

use crate::udf::{list_real, PrintSink};
use crate::ModelView;

const CALLER: &str = "TimeProfile";
const NAME: &str = "timeprofile";

/// The `SAVE`d state: `tn0` and the table `ptr` points at, its values as
/// last updated.
struct State {
    tn0: Option<i64>,
    table: Option<(usize, Vec<f64>, Vec<f64>)>,
}

/// `TimeProfile( Model, n, tx )`. `bcs` are the boundary condition
/// sections and `bc_of[e]` the 0-based one of mesh element `e` (`GetBC()`
/// of the current element); `matc` and `udfs` evaluate `Timeprofile point
/// i` at the live model's time.
pub fn time_profile_fn(
    model: Arc<dyn ModelView>,
    bcs: Vec<ParamMap>,
    bc_of: Vec<Option<usize>>,
    matc: Arc<dyn MatcEngine + Send + Sync>,
    udfs: Arc<UdfRegistry>,
    print: PrintSink,
) -> NodeFn {
    let state = Mutex::new(State { tn0: None, table: None });
    Arc::new(move |_node, args| {
        let tx = *args.first().unwrap_or_else(|| panic!("{CALLER}: needs one argument"));
        // BC => GetBC()
        let bc = elmer_expr::current_element()
            .and_then(|ce| bc_of.get(ce.index as usize).copied().flatten())
            .unwrap_or_else(|| panic!("{CALLER}: called outside a boundary element (GetBC() is unassociated)"));
        let tn = model.value("timestep", 0).unwrap_or(0.0) as i64;
        let mut s = state.lock().unwrap_or_else(PoisonError::into_inner);
        // TimeProfile.F90:31-55: the first call of a timestep refills the
        // table from `Timeprofile point i`.
        if s.tn0 != Some(tn) {
            s.tn0 = Some(tn);
            let p = &bcs[bc];
            let (x, y) = match p.get(NAME) {
                None => panic!("{CALLER}: Could not find item: Timeprofile"),
                Some(Value::Dependent(d)) => match &d.kind {
                    // A cubic table would interpolate with the spline of
                    // the values it was read with (`CubicCoeff`).
                    DependentKind::Table { cubic: true, .. } => {
                        panic!("{CALLER}: a cubic Timeprofile table is not ported")
                    }
                    DependentKind::Table { x, y, .. } if d.variables.len() == 1 => (x.clone(), y.clone()),
                    DependentKind::Procedure { .. } => panic!("{CALLER}: Item should not be a function: Timeprofile"),
                    _ => panic!("{CALLER}: Item should be variable scalar: Timeprofile"),
                },
                Some(_) => panic!("{CALLER}: Item should be variable scalar: Timeprofile"),
            };
            // The Fortran writes into the list entry, so a table already
            // updated keeps its values between timesteps.
            let mut f = match s.table.take() {
                Some((b, _, f)) if b == bc => f,
                _ => y,
            };
            for (i, fi) in f.iter_mut().enumerate() {
                let key = format!("{NAME} point {}", i + 1);
                *fi = elmer_solver::expr::eval_creal(p, &key, &*model, Some(&*matc), &udfs)
                    .unwrap_or_else(|e| panic!("{CALLER}: {key}: {e}"))
                    .unwrap_or_else(|| panic!("ListGetCReal: Failed to find: {key}"));
            }
            let mut line = String::from(" Updated temperature profile: ");
            for &v in &f {
                line.push_str(&list_real(v));
            }
            print(&line);
            s.table = Some((bc, x, f));
        }
        let (_, x, f) = s.table.as_ref().expect("set above");
        elmer_expr::curve::interpolate_curve(x, f, tx, None)
    })
}
