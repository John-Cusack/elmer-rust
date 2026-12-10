//! `OptimizeSimplexFourHeatersInt`: `CostFunction.f90`, the cost of the
//! simplex search (`Cost Function = Variable Time; Real Procedure
//! "CostFunction" "CostFunction"` in the `Run Control` section).
//!
//! At its first call it finds, for each heater centre (2,2), (6,2), (2,6)
//! and (6,6), the mesh node nearest to it (strictly nearer than the best so
//! far, starting from node 1), and keeps them (`SAVE i0`). The cost is
//! `|T1-20| + |T2-30| + |T3-40| + |T4-50|` of the `Temperature` at those
//! nodes.

use std::sync::{Arc, Mutex, PoisonError};

use elmer_expr::NodeFn;

use crate::ModelView;

/// `FUNCTION CostFunction(Model, n, x)`.
pub struct CostFunction {
    model: Arc<dyn ModelView>,
    /// `SAVE i0, Visited`: the nodes (0-based), once found.
    nodes: Mutex<Option<[u32; 4]>>,
}

/// The heater centres.
const CENTRES: [[f64; 2]; 4] = [[2.0, 2.0], [6.0, 2.0], [2.0, 6.0], [6.0, 6.0]];
/// The desired temperatures.
const TARGETS: [f64; 4] = [20.0, 30.0, 40.0, 50.0];

impl CostFunction {
    pub fn new(model: Arc<dyn ModelView>) -> Self {
        Self { model, nodes: Mutex::new(None) }
    }

    fn temperature(&self, node: u32) -> f64 {
        self.model
            .value("temperature", node)
            .unwrap_or_else(|| panic!("CostFunction: variable Temperature not found at node {}", node + 1))
    }

    /// The node search of the first call.
    fn find_nodes(&self) -> [u32; 4] {
        let c0 = self.model.coord(0);
        let mut x0 = [c0[0]; 4];
        let mut y0 = [c0[1]; 4];
        let mut i0 = [0u32; 4];
        for i in 0..self.model.n_nodes() as u32 {
            let [xx, yy, _] = self.model.coord(i);
            for (k, c) in CENTRES.iter().enumerate() {
                // (xx-c)**2.0: a real power of an integer value, exact as x*x.
                let d = (xx - c[0]).powi(2) + (yy - c[1]).powi(2);
                let d0 = (x0[k] - c[0]).powi(2) + (y0[k] - c[1]).powi(2);
                if d < d0 {
                    x0[k] = xx;
                    y0[k] = yy;
                    i0[k] = i;
                }
            }
        }
        let list = |v: &[f64]| v.iter().map(|x| format!("{x:>25.16E}")).collect::<String>();
        println!(" Node indexes{}", i0.iter().map(|i| format!("{:>12}", i + 1)).collect::<String>());
        println!(" X-coords{}", list(&x0));
        println!(" Y-coords{}", list(&y0));
        for (k, &n) in i0.iter().enumerate() {
            println!(" T{}{:>25.16E}", k + 1, self.temperature(n));
        }
        i0
    }

    pub fn eval(&self) -> f64 {
        let mut st = self.nodes.lock().unwrap_or_else(PoisonError::into_inner);
        let i0 = *st.get_or_insert_with(|| self.find_nodes());
        let mut cost = 0.0;
        for (k, &n) in i0.iter().enumerate() {
            cost += (self.temperature(n) - TARGETS[k]).abs();
        }
        cost
    }

    pub fn into_fn(self) -> NodeFn {
        Arc::new(move |_, _| self.eval())
    }
}
