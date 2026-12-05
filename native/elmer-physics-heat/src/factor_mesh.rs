//! The boundary node order the radiation factors are computed in.
//!
//! A test that runs the `ViewFactors` or `Radiators` program between two
//! ElmerGrid calls has its factor files computed from `mesh.boundary` as it
//! was then; the second ElmerGrid may rewrite the file with each element's
//! nodes in another order (reversed lines, rotated triangles), which
//! changes the factors (the normals of lines, view3d's per-pair ray
//! endpoints). The test harness keeps the earlier file beside the mesh as
//! [`SNAPSHOT_FILE`]; the front end names the mesh directory in the heat
//! solver's [`FACTORS_MESH_KEY`] when it is there. The factor computations
//! then see each radiating element in the snapshot's node order, matched by
//! its set of global node numbers; everything else keeps the mesh's own
//! order, as RadiationFactors does when it reads the factor files.

use std::collections::HashMap;
use std::path::Path;

use elmer_core::{ElemId, Params};
use elmer_solver::{SolverCtx, SolverError};

/// The snapshot of `mesh.boundary` taken where the factor program ran.
pub const SNAPSHOT_FILE: &str = "mesh.boundary.factors";

/// The heat solver keyword holding the `Mesh DB` directory whose
/// [`SNAPSHOT_FILE`] the factors follow (set by the front end only when the
/// file exists; a partitioned run's snapshot is in the Mesh DB directory,
/// not in `partitioning.N`).
pub const FACTORS_MESH_KEY: &str = "Radiation Factors Mesh Directory";

const CALLER: &str = "RadiationFactors";

/// Each boundary element of the snapshot: its sorted global node numbers
/// and the order the file lists them in, `None` where two elements of the
/// same node set list them differently.
pub(crate) struct FactorOrder {
    file: String,
    by_set: HashMap<Vec<u64>, Option<Vec<u64>>>,
}

impl FactorOrder {
    /// The snapshot the solver section names, or `None` without one.
    pub(crate) fn load(ctx: &SolverCtx<'_>) -> Result<Option<Self>, SolverError> {
        let Some(dir) = ctx.params().string(FACTORS_MESH_KEY) else {
            return Ok(None);
        };
        let path = Path::new(dir).join(SNAPSHOT_FILE);
        if !path.is_file() {
            return Ok(None);
        }
        let text = std::fs::read_to_string(&path)
            .map_err(|e| SolverError::fatal(CALLER, format!("cannot read {}: {e}", path.display())))?;
        Self::parse(&text, &path.to_string_lossy()).map(Some)
    }

    /// Parses `mesh.boundary` lines: `id tag left right type node...`.
    pub(crate) fn parse(text: &str, file: &str) -> Result<Self, SolverError> {
        let mut by_set: HashMap<Vec<u64>, Option<Vec<u64>>> = HashMap::new();
        for (j, line) in text.lines().enumerate() {
            let words: Vec<&str> = line.split_whitespace().collect();
            if words.is_empty() {
                continue;
            }
            let bad = || SolverError::fatal(CALLER, format!("{file} line {}: not a mesh.boundary element: \"{line}\"", j + 1));
            if words.len() < 6 {
                return Err(bad());
            }
            let mut nodes = Vec::with_capacity(words.len() - 5);
            for w in &words[5..] {
                match w.parse::<u64>() {
                    Ok(k) if k > 0 => nodes.push(k),
                    _ => return Err(bad()),
                }
            }
            let mut set = nodes.clone();
            set.sort_unstable();
            match by_set.get_mut(&set) {
                None => {
                    by_set.insert(set, Some(nodes));
                }
                Some(seen) => {
                    if seen.as_ref().is_some_and(|s| *s != nodes) {
                        *seen = None;
                    }
                }
            }
        }
        Ok(Self { file: file.to_string(), by_set })
    }

    /// The nodes of the element of global node numbers `gids` in the
    /// snapshot's order, as positions in `gids`.
    pub(crate) fn order_of(&self, gids: &[u64]) -> Result<Vec<usize>, String> {
        let mut set = gids.to_vec();
        set.sort_unstable();
        if set.windows(2).any(|w| w[0] == w[1]) {
            return Err(format!("the element of nodes {gids:?} repeats a node"));
        }
        match self.by_set.get(&set) {
            None => Err(format!("no element of nodes {gids:?} in {}", self.file)),
            Some(None) => Err(format!("elements of nodes {gids:?} in {} list them in different orders", self.file)),
            Some(Some(order)) => Ok(order
                .iter()
                .map(|g| gids.iter().position(|h| h == g).expect("the same node set"))
                .collect()),
        }
    }

    /// The local nodes of boundary element `e` in the snapshot's order.
    pub(crate) fn nodes(&self, ctx: &SolverCtx<'_>, e: ElemId) -> Result<Vec<u32>, SolverError> {
        let nodes = ctx.mesh.element(e).nodes;
        let gids: Vec<u64> = nodes.iter().map(|&k| ctx.node_gid(k)).collect();
        let order = self.order_of(&gids).map_err(|msg| {
            SolverError::fatal(
                CALLER,
                format!(
                    "the radiation factors follow the mesh of the factor program ({SNAPSHOT_FILE}), \
                     but boundary element {} does not match it: {msg}",
                    ctx.element_gid(e)
                ),
            )
        })?;
        Ok(order.into_iter().map(|i| nodes[i]).collect())
    }
}

/// The nodes of boundary element `e` the factor computations see: in the
/// snapshot's order with one, else the mesh's.
pub(crate) fn factor_nodes(ctx: &SolverCtx<'_>, order: Option<&FactorOrder>, e: ElemId) -> Result<Vec<u32>, SolverError> {
    match order {
        Some(o) => o.nodes(ctx, e),
        None => Ok(ctx.mesh.element(e).nodes.to_vec()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reversed lines and rotated triangles map back to the snapshot's
    /// order; a missing or ambiguous node set is an error.
    #[test]
    fn snapshot_order() {
        let text = "1 1 1 0 202 5 7\n\n 2 2 3 4 303 10 11 12\n3 2 4 0 303 20 21 22\n4 2 5 0 303 22 20 21\n";
        let o = FactorOrder::parse(text, "mesh.boundary.factors").unwrap();
        // The final mesh has the line reversed: the snapshot's first node
        // (5) is its second.
        assert_eq!(o.order_of(&[7, 5]).unwrap(), vec![1, 0]);
        assert_eq!(o.order_of(&[5, 7]).unwrap(), vec![0, 1]);
        // A rotated triangle.
        assert_eq!(o.order_of(&[11, 12, 10]).unwrap(), vec![2, 0, 1]);
        assert!(o.order_of(&[5, 8]).unwrap_err().contains("no element"));
        assert!(o.order_of(&[10, 11]).unwrap_err().contains("no element"));
        assert!(o.order_of(&[21, 22, 20]).unwrap_err().contains("different orders"));
        assert!(FactorOrder::parse("1 1 1 0 202 5 x\n", "f").is_err());
        assert!(FactorOrder::parse("1 1 1 0 202\n", "f").is_err());
    }
}
