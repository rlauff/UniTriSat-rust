//! The pipeline stages behind [`Search`](crate::Search), for experiments.
//!
//! # Stability
//!
//! **No semver promise.** Everything here may change or disappear in any
//! release, including patch releases, and the re-exported modules document
//! implementation details. Enable it with the non-default `unstable`
//! feature, and pin an exact version (`unitrisat = "=0.1.0"`) if you depend
//! on it.
//!
//! The stable API covers running searches and checking triangulations; use
//! this module only to call a stage directly, for example to build a formula
//! without solving it.
//!
//! # Example
//!
//! [`parts`] hands out what a [`Geometry`] already computed, so the stage
//! functions need not recompute it:
//!
//! ```
//! use unitrisat::{Geometry, Simplices, families, low_level};
//! let geometry = Geometry::new(&families::hypercube(2)?, Simplices::Unimodular)?;
//! let parts = low_level::parts(&geometry);
//! let width = parts.dimension + 1;
//! assert_eq!(parts.simplices.len(), geometry.simplex_count() * width);
//! let central = low_level::lattice::central(parts.points, parts.simplices, parts.faces)?;
//! // Each triangulation has exactly one simplex around a generic point.
//! assert_eq!(central.simplices().len(), 2);
//! let formula = low_level::cnf::compact(geometry.simplex_count(), parts.faces, &central)?;
//! assert_eq!(formula.simplex_variables(), 4);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use crate::{Geometry, Matrix};

pub use unitrisat_core::{cnf, enumerate, flag, hull, lattice, quadratic, regular, solve};

/// Borrowed stage inputs of a [`Geometry`], all in projected coordinates.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Parts<'g> {
    /// The dimension `d` of the polytope; each simplex has `d + 1` points.
    pub dimension: usize,
    /// The lattice points, projected to full dimension (one row each).
    pub points: &'g Matrix,
    /// The facets of the convex hull of `points`.
    pub facets: &'g [hull::Facet],
    /// The simplices as consecutive groups of `dimension + 1` point
    /// indices, sorted within each group.
    pub simplices: &'g [u32],
    /// The boundary faces of the simplices, as used by the covering clauses.
    pub faces: &'g lattice::Faces,
}

/// Returns the stage inputs `geometry` already holds, borrowed.
#[must_use]
pub fn parts(geometry: &Geometry) -> Parts<'_> {
    Parts {
        dimension: geometry.dimension(),
        points: geometry.projected_points(),
        facets: geometry.hull_facets(),
        simplices: geometry.labels(),
        faces: geometry.faces(),
    }
}
