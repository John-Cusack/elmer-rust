//! Magnetodynamics on Whitney edge elements: the steady-state branch of
//! `WhitneyAVSolver` (`fem/src/modules/MagnetoDynamics/WhitneyAVSolver.F90`,
//! [`steady`]) and `WhitneyAVHarmonicSolver` (`WhitneyAVHarmonicSolver.F90`,
//! [`harmonic`]) for the lowest-order (non-Piola) Whitney basis, and the
//! nodal-field part of `MagnetoDynamicsCalcFields` (`CalcFields.F90`,
//! [`calcfields`]) for a real potential. [`register`] installs all three
//! under their `.sif` procedure names, together with the nodal 2D
//! `MagnetoDynamics2DHarmonic` ([`mgdyn2d`], `MagnetoDynamics2D.F90`).
//!
//! The solver couples the vector potential `A` (one DOF per mesh edge) with
//! the electric scalar potential `V` (one DOF per node, only with `Static
//! Conductivity`, which a boundary `Electric Current Density` also turns on):
//!
//! ```text
//!   curl(nu curl A) + sigma grad V = J^s + curl M^s - sigma grad V^s
//!   -div(sigma grad V) = 0
//! ```
//!
//! The system layout follows Elmer's `Perm` without bandwidth optimisation:
//! the nodal DOFs of the active elements come first in node order, then one
//! DOF per edge in first-use order over the active elements. The steady
//! system is not gauged, so the `A` part of the solution depends on the
//! Krylov path; methods without a preconditioner see the same path under any
//! DOF permutation, an ILU preconditioner does not (see [`steady`]).
//!
//! Everything this port does not cover (Piola and second-order bases,
//! transient runs, imaginary material and source values, gauges, coils,
//! H-B curves, the `JFix`
//! source fixing, ...) is refused with [`MagnetoError::Unsupported`], never
//! approximated.
#![forbid(unsafe_code)]

pub mod amsprec;
pub mod avharmonic;
pub(crate) mod avdirichlet;
pub mod bsolver;
pub mod calcfields;
pub mod calcfields2d;
pub mod case;
pub mod circuits;
pub mod coordinate_transform;
pub mod dcrcomplex;
pub mod direction;
pub mod emport;
pub mod emwave;
pub mod error;
pub mod fluxbc;
pub mod fourierloss;
pub mod harmonic;
pub mod harmonic_signals;
pub(crate) mod jfix;
pub mod helmholtz_bem;
pub mod helmproj;
pub mod poisson_bem;
pub mod layout;
pub mod lumped3d;
pub mod local;
pub mod material;
pub mod mgdyn2d;
pub mod mgdyn2d_steady;
pub mod nedelec;
pub mod piola;
pub(crate) mod reluct;
pub mod solver;
pub mod statmag;
pub mod steady;
#[cfg(test)]
mod test2d;
pub mod topology;
pub mod zlapack;
pub mod vectorhelmholtz;
pub mod vhnodal;
pub mod wsolve;
pub(crate) mod zirka;

pub use calcfields::{calc_fields, CalcFieldsResult, Potential};
pub use case::Case;
pub use error::MagnetoError;
pub use harmonic::{solve_harmonic, HarmonicSolution};
pub use solver::register;
pub use steady::{solve_steady, AvSolution};
