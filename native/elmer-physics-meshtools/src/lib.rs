//! Mesh utility solvers of Elmer's `fem/src/modules`: `MeshChecksum`
//! (MeshChecksum.F90), `RigidMeshMapper` (RigidMeshMapper.F90),
//! `StructuredMeshMapper` (StructuredMeshMapper.F90) and
//! `StructuredProjectToPlane` (StructuredProjectToPlane.F90), and
//! `MarchingODESolver` (MarchingODESolver.F90), which marches an ODE along
//! the same extruded structure; `PartitionMeshSolver` (PartitionMesh.F90),
//! Elmer's internal serial mesh partitioning; `SteadyPhaseChange`
//! (SteadyPhaseChange.F90), which moves a solid-liquid interface onto the
//! melting-point isotherm; `TransientPhaseChange`
//! (TransientPhaseChange.F90), which moves it by the Stefan condition.
//!
//! [`register`] binds them to their `Procedure = "Lib" "Entry"` names.
#![forbid(unsafe_code)]
// The ports index several parallel node arrays with the Fortran loop variable.
#![allow(clippy::needless_range_loop)]

mod checksum;
mod flow_line;
mod marching;
pub mod partition;
pub mod mesh_solve;
pub mod motion;
mod nonphysical;
mod phase_change;
mod transient_phase;
mod project;
mod rigid;
mod structure;
mod structured;
mod util;

pub use checksum::{checksum, pseudo_norm, MeshChecksum};
pub use flow_line::{flow_line_defaults, PROCEDURE as STRUCTURED_FLOW_LINE};
pub use marching::{marching_defaults, MarchingOde};
pub use project::StructuredProjectToPlane;
pub use rigid::RigidMeshMapper;
pub use structure::{detect_extruded_structure, up_down_pointers, Structure, Want};
pub use structured::StructuredMeshMapper;
pub use transient_phase::transient_defaults;

/// `Procedure = "TransientPhaseChange" "TransientPhaseChange"`.
pub const TRANSIENT_PHASE_CHANGE: (&str, &str) = ("TransientPhaseChange", "TransientPhaseChange");

use elmer_solver::SolverRegistry;

/// Registers every solver of this crate.
pub fn register(registry: &mut SolverRegistry) {
    registry.register("MeshChecksum", "MeshChecksum", checksum::factory);
    registry.register("MarchingODESolver", "MarchingODESolver", marching::factory);
    registry.register("MeshSolve", "MeshSolver", mesh_solve::factory);
    registry.register(nonphysical::PROCEDURE.0, nonphysical::PROCEDURE.1, nonphysical::factory);
    registry.register(flow_line::PROCEDURE.0, flow_line::PROCEDURE.1, flow_line::factory);
    registry.register("PartitionMesh", "PartitionMeshSolver", partition::factory);
    registry.register("SteadyPhaseChange", "SteadyPhaseChange", phase_change::factory);
    registry.register(TRANSIENT_PHASE_CHANGE.0, TRANSIENT_PHASE_CHANGE.1, transient_phase::factory);
    registry.register("RigidMeshMapper", "RigidMeshMapper", rigid::factory);
    registry.register(
        "StructuredProjectToPlane",
        "StructuredProjectToPlane",
        project::factory,
    );
    registry.register(
        "StructuredMeshMapper",
        "StructuredMeshMapper",
        structured::factory,
    );
}
