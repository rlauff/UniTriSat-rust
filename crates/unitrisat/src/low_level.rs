//! The pipeline stages behind [`Search`](crate::Search), for experiments.
//!
//! **No semver promise:** everything here may change in any release,
//! including patch releases. Enable it with the non-default `unstable`
//! feature. The stable API covers running searches; use this module only to
//! call a stage directly, for example to build a formula without solving it.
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
//! let pairs = low_level::intersect::intersecting_pairs(
//!     parts.points.values(),
//!     parts.dimension,
//!     parts.simplices,
//! )?;
//! // Each triangle of one diagonal overlaps both triangles of the other.
//! assert_eq!(pairs.len(), 4);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use crate::{Geometry, Matrix};

pub use unitrisat_core::{
    cnf, enumerate, flag, hull, intersect, lattice, quadratic, regular, solve,
};
/// GPU simplex intersection with exact CPU fallback (`cuda` feature).
pub use unitrisat_gpu as gpu;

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

/// The stage inputs `geometry` already holds.
#[must_use]
pub fn parts(geometry: &Geometry) -> Parts<'_> {
    Parts {
        dimension: geometry.dimension(),
        points: geometry.projected_points(),
        facets: geometry.facets(),
        simplices: geometry.labels(),
        faces: geometry.faces(),
    }
}
