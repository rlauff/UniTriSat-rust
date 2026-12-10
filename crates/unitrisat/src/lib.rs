//! Exact SAT-based search for unimodular, regular, flag and quadratic
//! triangulations of lattice polytopes.
//!
//! Give the vertices as a [`Matrix`], choose [`Settings`], and run a
//! [`Search`]. The [`Report`] says how the search ended ([`Outcome`]) and
//! what it counted ([`Counts`]); only what you ask for is computed or kept.
//!
//! ```
//! use unitrisat::{Matrix, Retain, Search, Settings};
//! let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
//! let report = Search::new(&square, &Settings::default())
//!     .retain(Retain::First)
//!     .run()?;
//! let triangulation = report.retained().next().unwrap();
//! assert_eq!(triangulation.simplices().len(), 2);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! With the `cuda` feature, [`IntersectionBackend::Gpu`] computes simplex
//! intersections on the GPU, falling back to the exact CPU implementation
//! when CUDA is unavailable.

#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::todo,
        clippy::unimplemented,
        clippy::unreachable,
        clippy::disallowed_macros,
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        clippy::panic_in_result_fn,
        clippy::assertions_on_constants
    )
)]
#![cfg_attr(
    test,
    allow(
        clippy::disallowed_macros,
        reason = "tests may assert; production code may not"
    )
)]
#![deny(unused_crate_dependencies)]

pub use unitrisat_core::matrix::{MAX_VALUES, Matrix, ShapeError};

/// Vertex sets of standard polytope families.
pub mod families {
    pub use unitrisat_core::families::*;
}

/// Reading polytopes from text files, one vertex list per line.
pub mod input {
    pub use unitrisat_core::input::*;
    pub use unitrisat_core::io::LineError;
}

mod error;
mod geometry;
#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
pub mod low_level;
mod search;
mod settings;

pub use error::{Error, ErrorKind};
pub use geometry::{Geometry, Heights, Simplex, Triangulation};
pub use search::{
    Candidate, Counts, Outcome, Progress, Report, Retain, Search, StageTimes, StopToken,
};
pub use settings::{
    Goal, IntersectionBackend, Mode, ParseValueError, Settings, SettingsError, Simplices, Solver,
};

/// Searches with `settings` and retains every target found:
/// `Search::new(vertices, settings).retain(Retain::All).run()`.
///
/// # Errors
///
/// As [`Search::run`].
///
/// # Examples
///
/// ```
/// use unitrisat::{Goal, Settings, families, triangulate};
/// let cube = families::hypercube(3)?;
/// let report = triangulate(&cube, &Settings::default().with_goal(Goal::All))?;
/// assert_eq!(report.triangulations.len(), 72);
/// for t in report.retained() {
///     assert_eq!(t.simplices().len(), 6);
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn triangulate(vertices: &Matrix, settings: &Settings) -> Result<Report, Error> {
    Search::new(vertices, settings).retain(Retain::All).run()
}
