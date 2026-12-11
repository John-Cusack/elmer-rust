//! FlowSolve for the Rust-native Elmer rewrite: the steady incompressible
//! Navier-Stokes equations with equal-order (P1/P1, Q1/Q1) velocity and
//! pressure and the residual-based stabilization of FlowSolve's default
//! `Stabilization Method = Stabilized` (`fem/src/modules/FlowSolve.F90`,
//! element matrices from `NavierStokesCompose` and `NavierStokesBoundary`
//! in `fem/src/NavierStokes.F90`).
//!
//! [`flow_bulk_local`] and [`flow_boundary_local`] are pure functions of the
//! element geometry and nodal values. Element sizes and the stabilization
//! constant come from `elmer-fe` (`StabParam`), as do the default basis and
//! Gauss rules. [`FlowSolver`] drives them through
//! `elmer-solver`'s `Solver` trait with FlowSolve's nonlinear loop: Picard
//! iteration, switching to Newton after `Nonlinear System Newton After
//! Iterations` or `... Newton After Tolerance`. [`register`] binds it to
//! `Procedure = "FlowSolve" "FlowSolver"`.
//!
//! Supported: Stokes, no-convection and full Navier-Stokes flow models in
//! cartesian 2D and 3D, Lagrange elements (validated on linear ones), constant or field-dependent density
//! and viscosity, body forces and hydrostatic gravity, traction, normal
//! pressure, mass flux and slip-coefficient boundaries, Dirichlet and
//! no-slip-wall conditions, and transient runs through `Default1stOrderTime`
//! (`elmer-timeint`), rotating frames and normal-tangential boundaries.
//! `Coordinate System = Cylindric Symmetric` assembles with
//! [`cylindric_bulk_local`] (`NavierStokesCylindricalCompose`), for the
//! p-bubble formulation (`Stabilization Method = pbubbles`, bubbles condensed
//! by [`ns_condensate`]). Legacy bubbles, P2/P1, VMS, compressible models,
//! porous media, non-newtonian viscosity and free-surface boundaries are
//! refused instead of approximated.
//!
//! [`shallow_water`] ports `ShallowWaterNSSolver` (ShallowWaterNS.F90) on p
//! elements, and [`acoustics`] `AcousticsSolver` (Acoustics.F90), the
//! time-harmonic Navier-Stokes equations of an ideal gas.
#![forbid(unsafe_code)]

pub mod acoustics;
pub mod boundary;
pub mod bulk;
pub mod compressible_ns;
pub mod cylindric;
pub mod error;
pub mod fix_tangent;
pub mod free_surface;
pub mod fs_solver;
pub mod lorentz;
pub mod magnetic;
pub mod adv_react;
pub mod parstokes;
pub mod poisson_dg;
pub mod reynolds;
pub mod richards;
pub mod shallow_water;
pub mod solver;
pub mod stokes;
pub mod stream;
pub mod walls;

pub use boundary::{flow_boundary_local, outward_normal, FlowBoundaryInput};
pub use bulk::{
    flow_bulk_local, spalart_allmaras_viscosity, sst_viscosity, Discretization, FlowBulkInput, KeViscosity, PressureDependent,
    PseudoCompressible,
    SstViscosity, StabParams,
};
pub use cylindric::{
    cylindric_boundary_local, cylindric_bulk_local, ns_condensate, ns_condensate_transient, CylindricBoundaryInput,
    CylindricBulkInput,
};
pub use error::FlowError;
pub use solver::{factory, install_fe, register, solver_defaults, FeProvider, FlowSolver};

/// Registry entry: `Procedure = "FlowSolve" "FlowSolver"`.
pub const REGISTRY_ENTRY: (&str, &str) = ("FlowSolve", "FlowSolver");
