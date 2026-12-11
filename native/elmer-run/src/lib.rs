//! Serial end-to-end composition of the Rust-native Elmer: a parsed case and
//! its mesh go through `elmer-solver`'s `Simulation` with the merged
//! providers installed, and come out as solver norms, the
//! `CompareToReferenceSolution` verdict (`TEST.PASSED`) and the `Post File`
//! VTU.
//!
//! * [`compose`]: the solver registry (HeatSolve, FluxSolver, StressSolver,
//!   ElasticSolve, FlowSolve, IncompressibleNS, StatElecSolve, StatCurrentSolve, HelmholtzSolve,
//!   AdvectionDiffusion, ModelPDE, the mesh tools (MeshChecksum,
//!   RigidMeshMapper, StructuredMeshMapper, StructuredProjectToPlane),
//!   ThermoElectricSolver, WhitneyAVSolver, WhitneyAVHarmonicSolver,
//!   SaveScalars, SaveLine) and `elmer-fe` as
//!   their shared element library;
//!   assembly, time and linear solvers are `elmer-solver`'s default backends.
//! * [`matc`]: [`SifMatc`], run-time MATC on `elmer-sif`'s binding.
//! * [`case`]: [`run_case`], the `ExecSimulation` path from a [`Case`] to an
//!   [`Outcome`], refusing unsupported input before any side effect.
//! * `mortar`: `Apply Mortar BCs` through `elmer-mortar`'s constraint matrix.
//! * `motion`: node coordinates the mesh mappers move.
//! * [`output`]: the `Post File = *.vtu` auto-solver, written with `elmer-vtu`.
//! * [`result_file`]: the `Output File` (`.result`) writer, one file per rank.
//! * [`sif`]: [`SifFrontend`], `elmer-sif` as the case reader, with the mesh
//!   reader pluggable until `elmer-mesh` merges.
//! * [`unported`]: keywords whose feature no provider implements, refused
//!   before setup so they cannot turn into a wrong answer.
//! * [`engine`]: [`NativeEngine`], the `elmer-cli` [`Engine`] over a
//!   [`Frontend`] that parses the `.sif` and loads the mesh (S1's
//!   `elmer-sif`/`elmer-mesh`).
//!
//! This crate owns no numerics; anything a provider lacks is refused here
//! rather than filled in.
//!
//! [`Engine`]: elmer_cli::driver::Engine
#![forbid(unsafe_code)]

pub mod case;
pub mod compose;
pub mod engine;
mod find_optimum;
mod nonphysical_mesh;
mod lagrange;
pub mod matc;
pub mod mesh_db;
pub mod mortar;
mod motion;
mod nodal_size;
mod compressibility_scale;
mod elec_force;
mod fluidic_force;
mod artery_outlet;
mod free_surface_reduced;
mod flow_amr;
mod gmsh_reader;
mod openfoam;
mod openfoam_fit;
mod saveprojection;
mod scanned_field;
mod distribute_source;
pub mod follow;
mod energy_release;
mod battery;
pub use motion::{MotionGuard, MovableMesh};
pub mod result_file;
pub mod run_control;
pub mod output;
pub mod sif;
mod stl;
pub mod unported;

pub use case::{conforming_map, fixture_case, lumped_matrix_inits, run_case, run_case_with, Case, Outcome, RunEnv};
/// The test-local plugin ports, for runners built on this crate.
pub use elmer_physics_datatofield;
pub use elmer_fixtures;
/// `PartitionMeshSerial`, for a run that partitions its mesh itself.
pub use elmer_physics_meshtools::partition as mesh_partition;
/// The p and DG dofs backend, for the partitioned runner.
pub use elmer_pdofs;
pub use compose::{coordinate_system, fe_backend, fe_provider, install_fe, solver_registry, solver_registry_for};
pub use matc::SifMatc;
pub use engine::{Frontend, LoadedCase, NativeEngine};
pub use sif::{MeshLoader, SifFrontend};
