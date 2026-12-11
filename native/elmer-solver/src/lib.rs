//! Solver framework for the Rust-native Elmer: the [`Simulation`] that owns
//! the model sections, the field registry and the solver slots; the
//! [`Solver`] trait physics crates implement and the [`SolverCtx`] they get;
//! Elmer's norm and change semantics (`ComputeNorm`, `ComputeChange`); the
//! coupled-system scheduler; and `CompareToReferenceSolution`.
//!
//! Matrix structure/assembly, local time discretisation and linear solvers
//! are pluggable backends ([`backend`]). Assembly defaults to
//! `elmer-assembly` ([`ElmerAssembly`]) and local time discretisation to
//! `elmer-timeint` ([`ElmerTime`]); keyword values that are not constants
//! are evaluated with `elmer-expr` ([`expr`]): `Procedure` values through the
//! simulation's function registry, with [`LiveModel`] as the model view user
//! functions read, and MATC values through one shared engine
//! ([`Simulation::set_matc`]). `Assembly Solver` sections run [`AssemblySolver`]
//! over a registered `Bulk Assembly Procedure` ([`ElementAssembly`]).
//! Ported behaviour cites the Fortran it
//! follows; options not ported yet are refused with
//! [`SolverError::Unsupported`] or [`SolverError::NotWired`], never
//! approximated.
#![forbid(unsafe_code)]

pub mod assembly;
mod adjoint;
mod anderson;
pub mod backend;
mod components;
mod block_alias;
mod block_harmonic;
mod block_mode;
mod block_own;
mod block_driver;
mod block_system;
pub mod change;
pub mod conforming;
mod child;
mod nt;
pub mod geometry_fit;
pub use nt::{boundary_normal, boundary_normal_from_derivatives, boundary_normal_out_body, tangent_directions};
mod amg;
pub mod pmg;
mod slaveprec;
mod constraint_modes;
pub mod craig_bampton;
pub mod circuits;
mod constraints;
mod coupling_assembly;
mod eigen;
mod harmonic;
mod control;
pub mod cutfem;
mod limiter;
mod linesearch;
pub use control::lu_solve;
pub mod coupled;
pub mod edge_style;
pub mod error;
mod exported;
mod fct;
pub mod follow_p;
pub mod gauss_adapt;
/// `RANDOM_NUMBER` of the run's seeded stream (`EvenRandom`).
pub use elmer_itermethods::even_random;
pub use exported::{dg_edges, dg_interfaces, ip_to_dg_in_element, parse_elemental_gauss_rules, DgIndexes};
mod global_time;
pub mod expr;
pub mod fortran_fmt;
pub mod lin_status;
pub mod linsys;
pub mod live;
mod loads;
mod lumped;
mod mesh_pieces;
mod plane;
mod cyclic;
mod curve;
mod matvec;
mod monolithic;
mod cmg;
mod multigrid;
pub mod model;
pub mod node_mover;
pub mod norm;
mod normalize;
pub mod reference;
pub mod remesh;
pub mod multimesh;
pub mod mesh2mesh;
pub mod restart;
pub mod results;
pub mod sim;
pub mod solver;
pub mod stab;
pub mod stl;
pub mod time;
pub mod variable;
mod vanka;
pub mod zirka;

pub use assembly::ElmerAssembly;
/// Elmer's file formats and Fortran edit descriptors, for the run's writers.
pub use elmer_saveio;
pub use elmer_interp;
/// User functions and the current element they see, for solver crates.
pub use elmer_expr;
pub use restart::{load_restart, restart, restart_partitioned};
/// The dense symmetric eigensolver (`DSYEV`) and the eigen analysis, for
/// solver crates that depend on this one only.
pub use elmer_eigen;
pub use elmer_krylov;
pub use backend::{
    AssemblyBackend, Backends, ComplexParallelSolve, ContactBackend, DofsBackend, FeBackend, LinearSolverRegistry, NodeInterface, ParCollection, ParEigenBackend, ParMatrixVector, Perm, PFace, PointExchange, SolverDofs,
    TimeBackend, TimeTerms,
};
pub use coupled::{AssemblySolver, CoupledSystem};
pub use constraint_modes::{
    constraint_modes_lumping, finalize_run_control, lumping_init, run_control_mode_count, Lumping, WaveFlux, WaveFluxFn, CAPACITANCE,
    CONDUCTANCE, CONDUCTIVITY,
};
pub use constraints::ConstraintMatrix;
pub use change::{compute_change, ChangeEnv, ChangeReport, SolverState};
pub use error::SolverError;
pub use expr::{SharedMatc, TextMatc};
pub use live::LiveModel;
pub use linesearch::{linesearch_requested, LineSearch};
pub use matvec::{crs_matrix_vector_multiply, ElmerMatvec};
pub use matvec::{crs_complex_matrix_vector_multiply, ElmerComplexMatvec};
pub use model::{BodyParams, Model};
pub use norm::{compute_norm, NormSpec};
pub use reference::{compare_to_reference, finalize_reference, ReferenceTally};
pub use time::ElmerTime;
pub use sim::{ExecWhen, LinearSystem, RunReport, SaveCurrent, Simulation, SolverSlot, StabSource};
pub use solver::{solve_given_matrix, solve_other_matrix, PrecondCache, AssemblyFactory, ElementAssembly, Solver, SolverCtx, SolverFactory, SolverRegistry};
pub use variable::{FieldMut, Strided, StridedMut, VarHandle, VarId, Variable, VariableStore};
