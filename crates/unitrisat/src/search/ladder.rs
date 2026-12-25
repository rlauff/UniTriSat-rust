//! The growing candidate sets of [`Settings::short_first`].
//!
//! A search restricted to some of the simplices is much smaller, and any
//! triangulation it finds is one of the polytope. If it finds no target the
//! next rung offers more candidates, and the last rung offers all of them, so
//! that a search which exhausts the ladder is exact.
//!
//! A new source of candidates is a new [`Rung`]: list them in
//! [`Ladder::climb`] and say there which rung follows.
//!
//! [`Settings::short_first`]: crate::Settings::short_first

use crate::{error::Inner, geometry::Geometry};
use unitrisat_core::lattice::{self, Near, NearError, Restriction};

/// Where the next candidates come from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rung {
    /// The unimodular simplices with edges among this many shortest ones;
    /// repeated with more edges until these are all edges.
    Near { edges: usize },
    /// Every unimodular simplex, for inputs beyond the range of [`Near`].
    Complete,
}

/// A candidate set.
pub(super) struct Candidates {
    /// Point labels, as in [`lattice::simplices()`].
    pub(super) labels: Vec<u32>,
    /// Whether these are all simplices.
    pub(super) complete: bool,
}

/// The sequence of candidate sets of one search.
pub(super) struct Ladder {
    rung: Rung,
}

/// Average number of short edges at a point on the first rung. Small sets
/// without a target cost little, so the exact value matters little.
const FIRST_DEGREE: usize = 9;

/// Edges of a rung in percent of those of the last one, for polytopes of this
/// dimension. The number of cliques grows about with the power `dimension` of
/// the number of edges, so these factors, `100 * 2^(1 / dimension)`, about
/// double it. The sets without a target then cost less in total than the last
/// one, which is not much larger than needed.
fn growth_percent(dimension: usize) -> usize {
    match dimension {
        0..=2 => 142,
        3 => 126,
        4 => 119,
        5 => 115,
        6 => 113,
        _ => 110,
    }
}

impl Ladder {
    /// The ladder for the points of `geometry`.
    pub(super) fn new(geometry: &Geometry) -> Self {
        let points = geometry.projected_points().rows();
        // Every edge has two ends.
        let edges = points.saturating_mul(FIRST_DEGREE).div_ceil(2);
        Self {
            rung: Rung::Near { edges },
        }
    }

    /// The next candidates for `geometry`, or `None` if `interrupted`
    /// returned `true`. Sets without any simplex are skipped, except for a
    /// complete one. Not to be called after a complete set.
    pub(super) fn climb(
        &mut self,
        geometry: &Geometry,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<Candidates>, Inner> {
        let points = geometry.projected_points();
        loop {
            match self.rung {
                Rung::Near { edges } => {
                    let found = Near::new(points, geometry.hull_facets())
                        .and_then(|near| near.simplices(edges, interrupted));
                    match found {
                        Ok(None) => return Ok(None),
                        Ok(Some(found)) => {
                            self.rung = Rung::Near {
                                edges: more(found.edges, geometry.dimension()),
                            };
                            if found.complete || !found.labels.is_empty() {
                                return Ok(Some(Candidates {
                                    labels: found.labels,
                                    complete: found.complete,
                                }));
                            }
                        }
                        Err(NearError::Overflow) => self.rung = Rung::Complete,
                        Err(error) => return Err(error.into()),
                    }
                }
                Rung::Complete => {
                    return Ok(Some(Candidates {
                        labels: lattice::simplices(points, Restriction::Unimodular)?,
                        complete: true,
                    }));
                }
            }
        }
    }
}

/// The number of edges after `edges`: strictly more, so that every rung adds
/// edges.
fn more(edges: usize, dimension: usize) -> usize {
    edges
        .saturating_mul(growth_percent(dimension))
        .div_ceil(100)
        .max(edges.saturating_add(1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Matrix, Simplices, families};
    use std::collections::BTreeSet;

    /// The candidate sets of a polytope, up to the complete one.
    fn sets(vertices: &Matrix) -> Vec<BTreeSet<Vec<u32>>> {
        let geometry = Geometry::new(vertices, Simplices::Unimodular).unwrap();
        let mut ladder = Ladder::new(&geometry);
        let mut sets = Vec::new();
        loop {
            let found = ladder.climb(&geometry, &|| false).unwrap().unwrap();
            let width = geometry.dimension() + 1;
            sets.push(found.labels.chunks(width).map(<[u32]>::to_vec).collect());
            if found.complete {
                let all = geometry.simplices().map(|s| s.points().to_vec());
                assert_eq!(sets.last(), Some(&all.collect()));
                return sets;
            }
        }
    }

    #[test]
    fn rungs_grow_to_all_simplices() {
        let sets = sets(&families::scaled_simplex(3, 4).unwrap());
        assert!(sets.len() > 1);
        assert!(!sets[0].is_empty());
        assert!(sets.windows(2).all(|w| w[0].is_subset(&w[1])));
    }

    #[test]
    fn inputs_beyond_the_edge_lengths_get_all_simplices_at_once() {
        // The parallelogram spanned by (1, 0) and (2^40, 1).
        let big = 1_i64 << 40;
        let thin = Matrix::new(2, vec![0, 0, 1, 0, big, 1, big + 1, 1]).unwrap();
        let sets = sets(&thin);
        assert_eq!(sets.len(), 1);
        assert_eq!(sets[0].len(), 4);
    }

    #[test]
    fn an_interruption_ends_the_climb() {
        let geometry =
            Geometry::new(&families::hypercube(3).unwrap(), Simplices::Unimodular).unwrap();
        let mut ladder = Ladder::new(&geometry);
        assert!(ladder.climb(&geometry, &|| true).unwrap().is_none());
        // Nothing was lost: the same rung is still next.
        assert!(ladder.climb(&geometry, &|| false).unwrap().is_some());
    }

    #[test]
    fn every_step_adds_edges() {
        assert_eq!(more(0, 3), 1);
        assert_eq!(more(1, 3), 2);
        assert_eq!(more(100, 3), 126);
        for dimension in 1..=10 {
            assert_eq!(more(usize::MAX, dimension), usize::MAX);
            assert!(more(1000, dimension) >= 1100);
        }
    }
}
