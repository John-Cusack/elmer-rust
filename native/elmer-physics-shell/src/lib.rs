//! `ShellSolver` (ShellSolver.F90): Reissner-Mindlin shells of the
//! curvature-adapted formulation. Each background quadrilateral is
//! replaced by a blending surface through its edges' Hermite curves (built
//! from the element directors), reparametrised along the lines of
//! curvature with a Taylor polynomial; the element matrix uses the reduced
//! membrane (curl kernel with edge DOFs) and MITC shear strains and the
//! large-deflection terms, solved incrementally as in the Fortran. A
//! background triangle blends its three edges and reduces both strains by
//! `DoubleReduction` (MITC DOFs transformed to a constant strain).
//!
//! Ported: three-node triangles and four-node quadrilaterals with the directors of `mesh.director`
//! (`ReadSurfaceDirector`) or else the face normals, `Large Deflection` (default on, its nonlinear
//! iterations and residuals), `Nonlinear Bending Strains`, `Normal
//! Pressure`, the dead edge loads of `ShellBoundaryMatrix` (`Resultant
//! Force`, `Resultant Couple`, `Spring`), `Displace Mesh`, `Shear /
//! Membrane / Stretch Relaxation Alpha`, `Benchmark Problem` and `Spherical
//! Body`, and two-node beam sections (`BeamStiffnessMatrix` with the shell's
//! rotations).
//!
//! Refused: other element types, p elements (`Cartesian
//! Formulation`) and triangles with them, a `Director` field, beam axis offsets, live edge loads, `Structure
//! Interface` with `Target Nodes`, `Drilling
//! DOFs`, `Rotate DOFs`, bubbles, explicit strain reduction operators,
//! mass (transient, harmonic, eigen). On more than one partition also p
//! elements, the eigen mass, the solid coupling and `mesh.director` files.
//!
//! Also `SmitcSolver` (Smitc.F90, module `smitc`): the Reissner-Mindlin
//! plate equations with MITC shear on linear triangles and quadrilaterals,
//! the facet shell `ShellSolver` of FacetShellSolve.F90 (module
//! `facetshell`) and BeamSolver3D's `TimoshenkoSolver` (module
//! `timoshenko`).
#![forbid(unsafe_code)]
// The ports index several parallel arrays with the Fortran loop variables.
// The expressions keep the Fortran's shape (and so its rounding order).
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::assign_op_pattern,
    clippy::type_complexity,
    clippy::manual_memcpy
)]

mod beam;
mod cartesian;
mod facetshell;
mod geom;
mod kernel;
pub mod motion;
mod smitc;
mod solver;
mod timoshenko;

pub use facetshell::{facet_defaults, facet_factory, register_facet, FacetShellSolver, FACET_PROCEDURE};
pub use smitc::{register_smitc, smitc_defaults, smitc_factory, SmitcSolver, SMITC_PROCEDURE};
pub use solver::{factory, register, solver_defaults, ShellSolver, PROCEDURE};
pub use timoshenko::{
    register_timoshenko, timoshenko_defaults, timoshenko_factory, TimoshenkoSolver, TIMOSHENKO_PROCEDURE,
};

#[derive(Debug, thiserror::Error)]
pub enum ShellError {
    #[error("{0}")]
    Unsupported(String),
    #[error("{0}")]
    Fatal(String),
}
