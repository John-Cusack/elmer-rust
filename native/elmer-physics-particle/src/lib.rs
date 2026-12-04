//! `ParticleDynamics` (ParticleDynamics.F90) on the particle machinery of
//! ParticleUtils.F90: particles initialised in the mesh's bounding box
//! (`box random` from the run's `RANDOM_NUMBER` stream, or `box uniform
//! cubic`), located by marching face to face through a 2-D mesh, moved by
//! gravity, damping and the electric (`Potential Variable Name`) and
//! magnetic (`Magnetic Field Variable Name`) fields, wrapped in a periodic
//! box, with path integrals of body-force sources and the particle data
//! summed to nodal `Particle <field>` variables (`Particle To Field`).
//!
//! `Number Of Particle Groups` initialises each group from its own
//! `groupN:` namespace, appended in group order; the per-group particle
//! properties must then be single values, and groups set by domain or by
//! condition are refused.
//!
//! Refused: collisions and contacts, walls and the particle
//! boundary conditions, scattering, Runge-Kutta, variable particle steps,
//! velocity fields (drag), release schedules, masks and weights, the other
//! initialisation methods, `Output Interval` (SaveParticleData in the
//! solver), 3-D meshes and more than one partition. `ParticleStatistics`
//! and `ParticleInformation` only write Info lines and are not ported.
//!
//! `ParticleAdvector` (ParticleAdvector.F90, module `advector`) traces a
//! particle per node, DG node or Gauss point backwards through the
//! velocity field and writes the advected fields.
//!
//! `ParticleOutputSolver` (SaveGridData.F90) writes the particles as VTK
//! XML vertices, raw appended binary, without fields.
#![forbid(unsafe_code)]
// The ports keep the Fortran's loops and status tests.
#![allow(clippy::needless_range_loop, clippy::manual_range_contains)]

mod advector;
mod faces;
mod output;
mod particles;
mod solver;

pub use output::{
    output_factory, register_output, ParticleOutput, MESH_DIRECTORY_KEY, OUTPUT_PROCEDURE,
};
pub use advector::{advector_defaults, advector_factory, ParticleAdvector, ADVECTOR_PROCEDURE};
pub use solver::{factory, solver_defaults, ParticleDynamics, PROCEDURE};

/// Registers `ParticleDynamics` and `ParticleAdvector`.
pub fn register(registry: &mut elmer_solver::SolverRegistry) {
    solver::register(registry);
    advector::register(registry);
}
