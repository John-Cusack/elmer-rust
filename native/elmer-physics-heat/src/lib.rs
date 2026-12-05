//! HeatSolve element kernels: the local matrices of Elmer's `HeatSolver`
//! (`fem/src/modules/HeatSolve.F90`, vectorised path `LocalMatrixVec` and
//! `LocalMatrixBC`) for one scalar temperature degree of freedom per node.
//!
//! The kernels are pure functions of element geometry and *nodal* property
//! values, so they run without a mesh, a solver context or a property
//! evaluator: whoever drives them (the `Solver` impl, or a test-local glue
//! loop) evaluates keywords at the element nodes, as Elmer's
//! `ListGetElementReal` does, and the kernels interpolate to integration
//! points with the element basis.
//!
//! Time integration is not applied here. Transient elements return the mass
//! matrix in [`LocalSystem::mass`] next to the stiffness and force, and the
//! time-integration lane forms `M/dt` itself (Elmer's `Default1stOrderTime`).
//!
//! [`HeatSolver`] wires the kernels into `elmer-solver`'s `Solver` trait and
//! [`register`] binds it to `Procedure = "HeatSolve" "HeatSolver"`; it
//! evaluates properties with `elmer-expr` each nonlinear iteration, so
//! temperature-dependent properties converge by Picard iteration.
//!
//! Supported: scalar, diagonal and full-tensor conductivity, constant
//! convection velocity or `Convection = Computed` (the velocity of the flow
//! solution, less any `Mesh Velocity`) with plain Galerkin or SUPG weighting,
//! `Compressibility Model = Thermal` and `Perfect Gas` (the density law and,
//! with computed convection, the pressure work of the flow pressure),
//! volumetric and per-mass heat source, heat transfer multiplier,
//! axisymmetric weighting, heat flux and Robin (heat transfer coefficient and
//! external temperature) boundary terms. With `Legacy Assembly = True` (the
//! HeatSolveLegacy path, see `legacy`) also `Smart Heater Control` and
//! `Radiation = Idealized` and the `Heat Gap` boundary condition (nodes across
//! the gap are found by position and coupled by `-STIFF`). `Radiation = Diffuse Gray` on axisymmetric
//! two-node boundaries runs through `elmer-viewfactors` (view factors,
//! normalisation, Gebhart factors, computed on the first solve) and widens
//! the matrix pattern by the factors' couplings. Everything else HeatSolve can do is refused by
//! [`check_supported`] instead of being approximated; the legacy path's
//! `Convection = Computed` and `Compressibility Model` wait for the solve, so
//! a solver with `Exec Solver = Never` passes setup as it does in Elmer.
//!
//! The k-epsilon, V2-F, Spalart-Allmaras, SST k-omega and k-omega turbulence
//! solvers (`KESolver`, `V2F_LDM`, `SpalartAllmaras`, `SSTKomega`, `KOmega`,
//! fem/src/modules/TurbulenceModels) live here too, in [`KeSolver`],
//! [`V2fSolver`], [`SaSolver`], [`SstSolver`] and [`KoSolver`]: their vectorised
//! assembly shares `LinearForms` and `CondensateP` with HeatSolveVec. So
//! does the `Wall Distance` they read, `DistanceSolver1`
//! (DistanceSolve.F90, [`DistanceSolver1`]).
#![forbid(unsafe_code)]

mod adaptive;
mod boundary;
mod bulk;
mod bulk_vec;
mod condense;
mod distance;
mod error;
mod factor_mesh;
mod legacy;
mod legacy_compose;
use elmer_fe::linear_forms;
mod material;
mod preflight;
mod radiation;
mod radiosity;
mod radiators;
mod solver;
mod turbulence;
mod turbulence_solver;
mod walls;

pub use boundary::heat_boundary_local;
pub use bulk::heat_bulk_local;
pub use bulk_vec::heat_bulk_local_vec;
pub use distance::{DistanceSolver1, DISTANCE1_PROCEDURE};
pub use error::HeatError;
pub use factor_mesh::{FACTORS_MESH_KEY, SNAPSHOT_FILE};
pub use elmer_fe::ElementInfoVec;
pub use material::{
    CompressModel, Compressibility, Conductivity, HeatBcAtNodes, HeatBcConstants, HeatBoundaryConfig, InfinityBc,
    HeatBulkConfig, HeatMaterialAtNodes, JouleHeat, PhaseChange, Stabilization,
};
pub use preflight::{check_supported, HeatSections, PROCEDURE};
pub use solver::{factory, install_fe, register, solver_defaults, FeProvider, HeatSolver};
pub use turbulence::{
    ke_bulk_local_vec, ko_bulk_local_vec, sa_bulk_local_vec, sst_bulk_local_vec, v2f_bulk_local_vec, KeBulkInput,
    KoBulkInput, SaBulkInput, SstBulkInput, V2fBulkInput,
};
pub use turbulence_solver::{
    ke_solver_defaults, ko_solver_defaults, sa_solver_defaults, sst_solver_defaults, v2f_solver_defaults, KeSolver,
    KoSolver, SaSolver, SstSolver, V2fSolver, KE_PROCEDURE, KO_PROCEDURE, SA_PROCEDURE, SST_PROCEDURE, V2F_PROCEDURE,
};
