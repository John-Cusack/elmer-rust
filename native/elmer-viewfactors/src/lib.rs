//! View factors and Gebhart factors of diffuse gray radiation for the
//! Rust-native Elmer: the numerics of the `ViewFactors` program
//! (`fem/src/ViewFactors.F90`, `fem/src/viewaxis`) and of
//! `RadiationFactors.F90`, without the files in between.
//!
//! * [`view_factors_axis`]: factors of axisymmetric boundaries;
//! * [`view_factors_3d`]: factors of Cartesian 2D and 3D boundaries;
//! * [`shadow_mesh`]: the shadowing elements `Viewfactor Combine Elements`
//!   makes of a 3D mesh;
//! * [`normalize_factors`]: the normalisation `ViewFactors` applies before it
//!   writes them, and [`saved_rows`] what it keeps;
//! * [`gebhart_factors`]: `RadiationFactors`' Gebhart factors from them.
//!
//! The mesh side (which boundary elements radiate, their orientation, areas
//! and emissivities) belongs to the caller.
#![forbid(unsafe_code)]

mod axisym;
mod clip;
mod gebhart;
mod normalize;
mod orient;
mod radiator;
mod reduce;
mod view3d;

pub use axisym::view_factors_axis;
pub use gebhart::{gebhart_factors, gebhart_factors_with, Gebhart, GebhartInput, GebhartMatrix, GebhartSolve};
pub use normalize::{normalize_factors, normalize_factors_with, saved_rows, IterSolv};
pub use orient::{line_direction, surface_direction, ParentInfo};
pub use radiator::{radiator_factors, radiator_factors_shadowed, surface_areas, Radiator, RadiatorParams, RadiatorSurface};
pub use reduce::shadow_mesh;
pub use view3d::{radiator_factors_2d, view_factors_3d, view_factors_3d_shadowed, CartSurface};

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{0}")]
    Invalid(String),
    #[error("the radiation matrix is singular at row {0}")]
    Singular(usize),
}
