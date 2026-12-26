//! The growing candidate sets of [`Settings::small_sets_first`].
//!
//! A search restricted to some of the simplices is much smaller, and any
//! triangulation it finds is one of the polytope. If it finds no target the
//! next rung offers more candidates, and the last rung offers all of them, so
//! that a search which exhausts the ladder is exact.
//!
//! The first rung for 100 points or more, if the search asked for it
//! ([`Ladder::rescue`]), offers a triangulation that repeated projection gives
//! without a search ([`heights::Projection`]). The next one ([`front`]) offers
//! the simplices of one regular triangulation that needed no search. It goes
//! through the same formula, classifiers and visitors as every other set, so
//! nothing depends on where the candidates came from; the formula of a single
//! triangulation is solved by propagation.
//!
//! If the fronts fail, a longer search for a lattice point that shows that
//! there is no unimodular triangulation follows
//! ([`idp`](unitrisat_core::idp)); a short one came before the ladder.
//!
//! Then a search that asked for it ([`Ladder::rescue`]) tries the arrangement
//! of the facet normals ([`dicing`]), which gives a triangulation whenever
//! these are unimodular and costs next to nothing otherwise. Then it tries the
//! height search for a quadratic triangulation ([`heights`]) before the sets
//! that list simplices: for smooth polytopes with many points these need far
//! more time and memory. The results of both are candidate sets like a front.
//!
//! A new source of candidates is a new [`Rung`]: list them in
//! [`Ladder::climb`] and say there which rung follows.
//!
//! [`Settings::small_sets_first`]: crate::Settings::small_sets_first

use crate::{error::Inner, geometry::Geometry};
use rug::Integer;
use unitrisat_core::{
    dicing, front, heights,
    lattice::{self, Near, NearError, NearSimplices, Restriction},
};

/// Where the next candidates come from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rung {
    /// A regular unimodular triangulation by repeated projection, with this
    /// many attempts of [`Rung::Front`] to follow.
    Projection { attempts: usize },
    /// A regular unimodular triangulation, with this many attempts left.
    Front { attempts: usize },
    /// No candidates, but maybe a proof that there is no unimodular
    /// triangulation ([`Ladder::is_refuted`]).
    Decomposition,
    /// A regular unimodular triangulation from the facet normals.
    Dicing,
    /// A quadratic triangulation from the height search.
    Heights,
    /// The unimodular simplices with edges among this many shortest ones;
    /// repeated with more edges until these are all edges.
    Near { edges: usize },
    /// Every unimodular simplex, for small inputs and for those beyond the
    /// range of [`Near`].
    Complete,
}

/// A candidate set.
pub(super) struct Candidates {
    /// Point labels, as in [`lattice::simplices()`].
    pub(super) labels: Vec<u32>,
    /// Whether these are all simplices.
    pub(super) complete: bool,
    /// If the candidates are exactly the simplices of one regular
    /// triangulation: heights that prove it, one per point.
    pub(super) heights: Option<Vec<Integer>>,
    /// With heights: whether the triangulation is proven to be flag as well.
    pub(super) flag: bool,
}

/// The sequence of candidate sets of one search.
pub(super) struct Ladder {
    rung: Rung,
    /// Edges of the first [`Rung::Near`].
    edges: usize,
    /// The first set of [`Rung::Near`], if a front needed its simplices
    /// before that rung was reached.
    listed: Option<NearSimplices>,
    /// State of the random choices of the fronts.
    random: u64,
    /// Whether [`Rung::Dicing`] and [`Rung::Heights`] follow the fronts.
    rescue: bool,
    /// Whether [`Rung::Decomposition`] found a proof.
    refuted: bool,
}

/// Inputs with at most this many sets of `dimension + 1` points start with the
/// complete set: listing it costs no more than a front.
const COMPLETE_BELOW: u64 = 10_000;

/// Fronts tried before the short simplices. More find a triangulation of a few
/// more polytopes, but cost all those without one.
const FRONTS: usize = 4;

/// Inputs with at least this many lattice points restart a failed front
/// [`RESTARTS`] times before it counts as one of the [`FRONTS`].
const LARGE: usize = 200;

/// Most fronts that fail do so on the way from the seed to their first
/// simplex, after `20 (d + 1)` simplices. In large boxes that happens to more
/// than half of them, while the other candidate sets cost seconds and
/// gigabytes, so it pays to try again.
const RESTARTS: usize = 7;

/// Rays of the height search after the fronts. It never shows that there is
/// no triangulation, so it must end; the number is not tuned.
const RESCUE_RAYS: u64 = 50_000;

/// The least number of lattice points for the height search after the
/// fronts. The candidate sets of fewer points are small.
const RESCUE_FROM: usize = 100;

/// The least dimension for the height search after the fronts. It solved
/// smooth polytopes of dimension 5 and 6 whose candidate sets need minutes or
/// too much memory; where it fails it costs time (2.3 s on one polytope of
/// dimension 3 whose candidate sets take 3.4 s).
const RESCUE_DIMENSION: usize = 5;

/// The least number of lattice points for the projections before the fronts.
/// For fewer, a front takes milliseconds.
const PROJECT_FROM: usize = 100;

/// Simplices of one front at most. Fronts end at their first defect, so only
/// triangulations with more simplices are given up.
const FRONT_CAP: usize = 40_000_000;

/// Short simplices offered to the fronts as seeds, for polytopes without a
/// unimodular corner.
const SEEDS: usize = 64;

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
        let small = is_small(geometry);
        #[cfg(test)]
        let small = super::tests::instrument::small(small);
        let fronts = FRONTS;
        #[cfg(test)]
        let fronts = super::tests::instrument::fronts(fronts);
        Self::starting(
            geometry,
            if small {
                Rung::Complete
            } else {
                Rung::Front { attempts: fronts }
            },
        )
    }

    fn starting(geometry: &Geometry, rung: Rung) -> Self {
        let points = geometry.projected_points().rows();
        Self {
            rung,
            // Every edge has two ends.
            edges: points.saturating_mul(FIRST_DEGREE).div_ceil(2),
            listed: None,
            random: 0,
            rescue: false,
            refuted: false,
        }
    }

    /// Projections are tried before the fronts, and after these the facet
    /// normals and the height search before simplices are listed. For searches
    /// that are content with any unimodular or any regular unimodular
    /// triangulation, and do not run the height search themselves.
    pub(super) fn rescue(&mut self, geometry: &Geometry) {
        self.rescue = true;
        if let Rung::Front { attempts } = self.rung
            && attempts > 0
            && geometry.projected_points().rows() >= PROJECT_FROM
        {
            self.rung = Rung::Projection { attempts };
        }
    }

    /// Whether there is no unimodular triangulation, so that
    /// [`Self::climb`] has no candidates.
    pub(super) fn is_refuted(&self) -> bool {
        self.refuted
    }

    /// The next candidates for `geometry`, or `None` if `interrupted`
    /// returned `true` or [`Self::is_refuted`]. Sets without any simplex are
    /// skipped, except for a complete one. Not to be called after a complete
    /// set.
    pub(super) fn climb(
        &mut self,
        geometry: &Geometry,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<Candidates>, Inner> {
        loop {
            if interrupted() {
                return Ok(None);
            }
            match self.rung {
                Rung::Projection { attempts } => {
                    let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
                    let mut projection = heights::Projection::new(points, facets, 1);
                    let found = projection.advance(false, 0, &mut || interrupted());
                    if found.is_none() && interrupted() {
                        return Ok(None);
                    }
                    self.rung = Rung::Front { attempts };
                    if let Some(found) = found {
                        return Ok(Some(Candidates {
                            labels: found.simplices,
                            complete: false,
                            heights: Some(found.heights),
                            flag: false,
                        }));
                    }
                }
                Rung::Front { attempts } => {
                    let Some(left) = attempts.checked_sub(1) else {
                        self.rung = Rung::Decomposition;
                        continue;
                    };
                    let found = self.front(geometry, interrupted);
                    if interrupted() {
                        return Ok(None);
                    }
                    self.rung = Rung::Front {
                        // Another attempt would fail in the same way.
                        attempts: if found.is_err() { 0 } else { left },
                    };
                    // Every failure only means that this rung has no
                    // candidates; the later ones do not depend on it.
                    if let Ok(Some(found)) = found {
                        return Ok(Some(found));
                    }
                }
                Rung::Decomposition => {
                    let [_, work] = super::DECOMPOSITION_WORK;
                    self.refuted = super::is_undecomposable(geometry, work, interrupted);
                    if self.refuted || interrupted() {
                        return Ok(None);
                    }
                    self.rung = if self.rescue {
                        Rung::Dicing
                    } else {
                        Rung::Near { edges: self.edges }
                    };
                }
                Rung::Dicing => {
                    let found = self.dicing(geometry, interrupted);
                    if interrupted() {
                        return Ok(None);
                    }
                    self.rung = Rung::Heights;
                    // A failure only means that this rung has no candidates.
                    if let Ok(Some(found)) = found {
                        return Ok(Some(found));
                    }
                }
                Rung::Heights => {
                    let found = quadratic(geometry, interrupted);
                    if interrupted() {
                        return Ok(None);
                    }
                    self.rung = Rung::Near { edges: self.edges };
                    if let Some(found) = found {
                        return Ok(Some(found));
                    }
                }
                Rung::Near { edges } => {
                    let found = match self.listed.take() {
                        Some(found) => Ok(Some(found)),
                        None => near(geometry, edges, interrupted),
                    };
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
                                    heights: None,
                                    flag: false,
                                }));
                            }
                        }
                        Err(NearError::Overflow) => self.rung = Rung::Complete,
                        Err(error) => return Err(error.into()),
                    }
                }
                Rung::Complete => {
                    let points = geometry.projected_points();
                    let labels =
                        lattice::simplices_until(points, Restriction::Unimodular, interrupted)?;
                    return Ok(labels.map(|labels| Candidates {
                        labels,
                        complete: true,
                        heights: None,
                        flag: false,
                    }));
                }
            }
        }
    }

    /// One attempt at a regular unimodular triangulation. `None` if it failed
    /// or was interrupted.
    fn front(
        &mut self,
        geometry: &Geometry,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<Candidates>, FrontFailure> {
        let points = geometry.projected_points();
        let facets = geometry.hull_facets();
        let width = points.columns().saturating_add(1);
        let random = &mut self.random;
        let mut choose = |k: usize| below(random, k);
        if self.listed.is_none() && front::corner_seed(points, facets, 16, &mut choose)?.is_none() {
            // No unimodular corner to start from: start from short simplices,
            // which are also the first set after the fronts.
            let mut edges = self.edges;
            let found = loop {
                let Some(found) = near(geometry, edges, interrupted)? else {
                    return Ok(None);
                };
                if found.complete || !found.labels.is_empty() {
                    break found;
                }
                edges = more(found.edges, geometry.dimension());
            };
            self.listed = Some(found);
        }
        let seeds = self.listed.as_ref().map_or(&[][..], |near| {
            let end = near.labels.len().min(SEEDS.saturating_mul(width));
            near.labels.get(..end).unwrap_or_default()
        });
        let tries = if points.rows() < LARGE {
            1
        } else {
            RESTARTS.saturating_add(1)
        };
        let found = front::regular_triangulation(
            points,
            facets,
            seeds,
            tries,
            FRONT_CAP,
            &mut choose,
            &mut || interrupted(),
        )?;
        Ok(found.map(|found| regular(found, width)))
    }

    /// The triangulation from the facet normals. `None` if these are not
    /// unimodular, or if it was interrupted.
    fn dicing(
        &mut self,
        geometry: &Geometry,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<Candidates>, front::FrontError> {
        let points = geometry.projected_points();
        let random = &mut self.random;
        let found = dicing::regular_triangulation(
            points,
            geometry.hull_facets(),
            FRONT_CAP,
            &mut |k| below(random, k),
            &mut || interrupted(),
        )?;
        let width = points.columns().saturating_add(1);
        Ok(found.map(|found| regular(found, width)))
    }
}

/// The candidate set of a regular triangulation.
fn regular(found: front::Regular, width: usize) -> Candidates {
    // In the order of the other candidate sets.
    let mut simplices: Vec<&[u32]> = found.simplices.chunks_exact(width).collect();
    simplices.sort_unstable();
    Candidates {
        labels: simplices.concat(),
        complete: false,
        heights: Some(found.heights),
        flag: false,
    }
}

/// A quadratic triangulation from the height search, within [`RESCUE_RAYS`].
/// It is regular and unimodular, and its heights prove that.
fn quadratic(geometry: &Geometry, interrupted: &(dyn Fn() -> bool + Sync)) -> Option<Candidates> {
    let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
    if points.rows() < RESCUE_FROM || points.columns() < RESCUE_DIMENSION {
        return None;
    }
    let mut session = heights::Session::new(points, facets, heights::Start::Facets, 1);
    let found = session.advance(RESCUE_RAYS, &mut || interrupted())?;
    Some(Candidates {
        labels: found.simplices,
        complete: false,
        heights: Some(found.heights),
        flag: true,
    })
}

/// Why an attempt of [`Rung::Front`] cannot be made for this input.
#[derive(Debug, thiserror::Error)]
enum FrontFailure {
    #[error(transparent)]
    Front(#[from] front::FrontError),
    #[error(transparent)]
    Near(#[from] NearError),
}

fn near(
    geometry: &Geometry,
    edges: usize,
    interrupted: &(dyn Fn() -> bool + Sync),
) -> Result<Option<NearSimplices>, NearError> {
    Near::new(geometry.projected_points(), geometry.hull_facets())?.simplices(edges, interrupted)
}

/// Whether all simplices are listed at once.
pub(super) fn is_small(geometry: &Geometry) -> bool {
    // A segment has fewer unimodular simplices than points.
    geometry.dimension() <= 1 || simplex_bound(geometry) <= COMPLETE_BELOW
}

/// The number of sets of `dimension + 1` lattice points, or `u64::MAX` if it
/// is larger.
fn simplex_bound(geometry: &Geometry) -> u64 {
    let points = u64::try_from(geometry.projected_points().rows()).unwrap_or(u64::MAX);
    let width = u64::try_from(geometry.dimension()).map_or(u64::MAX, |d| d.saturating_add(1));
    let mut sets = 1u64;
    for chosen in 0..width.min(points) {
        // The product is `chosen + 1` times the next binomial coefficient.
        let next = sets
            .checked_mul(points.saturating_sub(chosen))
            .and_then(|product| product.checked_div(chosen.saturating_add(1)));
        let Some(next) = next else {
            return u64::MAX;
        };
        sets = next;
    }
    if width > points { 0 } else { sets }
}

/// A pseudorandom number below `k` (0 for `k = 0`), by splitmix64.
fn below(state: &mut u64, k: usize) -> usize {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    u64::try_from(k)
        .ok()
        .and_then(|k| z.checked_rem(k))
        .and_then(|z| usize::try_from(z).ok())
        .unwrap_or(0)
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

    fn geometry(vertices: &Matrix) -> Geometry {
        Geometry::new(vertices, Simplices::Unimodular).unwrap()
    }

    /// Without simplices, for many points.
    fn points(vertices: &Matrix) -> Geometry {
        let simplices = Simplices::Unimodular;
        let geometry =
            Geometry::without_candidates::<false>(vertices, simplices, &|| false, &mut |_| {});
        geometry.unwrap().unwrap()
    }

    /// The ladder without its shortcut for small inputs and without fronts.
    fn near_only(geometry: &Geometry) -> Ladder {
        Ladder::starting(geometry, Rung::Front { attempts: 0 })
    }

    /// The candidate sets of a polytope after the fronts, up to the complete
    /// one.
    fn sets(vertices: &Matrix) -> Vec<BTreeSet<Vec<u32>>> {
        let geometry = geometry(vertices);
        let mut ladder = near_only(&geometry);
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
        let geometry = geometry(&families::hypercube(3).unwrap());
        for rung in [
            Rung::Front { attempts: 1 },
            Rung::Near { edges: 20 },
            Rung::Complete,
        ] {
            let mut ladder = Ladder::starting(&geometry, rung);
            assert!(ladder.climb(&geometry, &|| true).unwrap().is_none());
            // Nothing was lost: the same rung is still next.
            assert_eq!(ladder.rung, rung);
            assert!(ladder.climb(&geometry, &|| false).unwrap().is_some());
        }
    }

    #[test]
    fn small_inputs_start_with_all_simplices() {
        // 20 points in dimension 3 are 4845 sets of 4, 35 points are 52360.
        for (side, bound, rung) in [
            (3, 4845, Rung::Complete),
            (4, 52360, Rung::Front { attempts: FRONTS }),
        ] {
            let geometry = geometry(&families::scaled_simplex(3, side).unwrap());
            assert_eq!(simplex_bound(&geometry), bound);
            assert_eq!(Ladder::new(&geometry).rung, rung);
        }
        let segment = Matrix::new(1, vec![0, 5]).unwrap();
        assert_eq!(simplex_bound(&geometry(&segment)), 15);
        let long = geometry(&Matrix::new(1, vec![0, 500]).unwrap());
        assert!(simplex_bound(&long) > COMPLETE_BELOW);
        assert_eq!(Ladder::new(&long).rung, Rung::Complete);
    }

    #[test]
    fn fronts_are_regular_triangulations_and_then_the_ladder_goes_on() {
        let geometry = geometry(&families::scaled_simplex(3, 4).unwrap());
        let mut ladder = Ladder::new(&geometry);
        let mut fronts = 0;
        loop {
            let found = ladder.climb(&geometry, &|| false).unwrap().unwrap();
            let Some(heights) = found.heights else {
                assert!(!found.labels.is_empty() && fronts >= 1);
                break;
            };
            fronts += 1;
            assert!(!found.complete);
            assert_eq!(heights.len(), 35);
            assert_eq!(found.labels.len(), 64 * 4);
            let simplices: Vec<&[u32]> = found.labels.chunks(4).collect();
            assert!(simplices.is_sorted());
            let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
            assert!(front::is_triangulation(points, facets, &found.labels).unwrap());
        }
        assert!(fronts <= FRONTS);
    }

    #[test]
    fn polytopes_without_a_unimodular_corner_seed_the_front_with_short_simplices() {
        // Every corner of this octahedron has four facets, any three of which
        // have determinant 4.
        let geometry = geometry(&families::cross_polytope(3).unwrap());
        let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
        let mut choose = |_: usize| 0;
        let corner = front::corner_seed(points, facets, 16, &mut choose).unwrap();
        assert_eq!(corner, None);
        let mut ladder = Ladder::starting(&geometry, Rung::Front { attempts: 1 });
        let found = ladder.climb(&geometry, &|| false).unwrap().unwrap();
        assert!(found.heights.is_some());
        assert_eq!(found.labels.len(), 8 * 4);
        // The listed simplices are the next set.
        assert!(ladder.listed.is_some());
        let next = ladder.climb(&geometry, &|| false).unwrap().unwrap();
        assert!(ladder.listed.is_none() && next.heights.is_none());
    }

    #[test]
    fn the_height_search_offers_quadratic_triangulations() {
        // 126 points in dimension 5; the alcoved triangulation is quadratic.
        let large = points(&families::scaled_simplex(5, 4).unwrap());
        let mut ladder = Ladder::starting(&large, Rung::Heights);
        let found = ladder.climb(&large, &|| false).unwrap().unwrap();
        assert_eq!(
            ladder.rung,
            Rung::Near {
                edges: ladder.edges
            }
        );
        assert!(found.heights.is_some() && !found.complete);
        assert_eq!(found.labels.len(), 1024 * 6);
        // An interruption leaves the rung for the next call.
        let mut ladder = Ladder::starting(&large, Rung::Heights);
        assert!(ladder.climb(&large, &|| true).unwrap().is_none());
        assert_eq!(ladder.rung, Rung::Heights);
        // Not for few points (56) and not in a low dimension (105 points in
        // the plane).
        let few = points(&families::scaled_simplex(5, 3).unwrap());
        let flat = geometry(&families::scaled_simplex(2, 13).unwrap());
        assert!(quadratic(&few, &|| false).is_none());
        assert!(quadratic(&flat, &|| false).is_none());
    }

    #[test]
    fn the_facet_normals_follow_failed_fronts_if_asked_for() {
        // The normals of the triangle are unimodular, those of the kite are
        // not.
        let plane = |vertices: &[i64]| geometry(&Matrix::new(2, vertices.to_vec()).unwrap());
        let triangle = geometry(&families::scaled_simplex(2, 13).unwrap());
        let kite = plane(&[0, 0, 7, 1, 14, 0, 7, 13]);
        for (geometry, rescue, found) in [
            (&triangle, false, false),
            (&triangle, true, true),
            (&kite, true, false),
        ] {
            let mut ladder = near_only(geometry);
            if rescue {
                ladder.rescue(geometry);
            }
            assert!(ladder.climb(geometry, &|| true).unwrap().is_none());
            let candidates = ladder.climb(geometry, &|| false).unwrap().unwrap();
            assert_eq!(candidates.heights.is_some(), found);
            if found {
                assert_eq!(candidates.labels.len(), 169 * 3);
                assert_eq!(ladder.rung, Rung::Heights);
            }
        }
    }

    #[test]
    fn a_point_that_is_no_sum_ends_the_ladder_after_the_fronts() {
        let reeve = vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2];
        let geometry = geometry(&Matrix::new(3, reeve).unwrap());
        let mut ladder = Ladder::starting(&geometry, Rung::Front { attempts: FRONTS });
        assert!(ladder.climb(&geometry, &|| true).unwrap().is_none());
        assert!(!ladder.is_refuted());
        assert!(ladder.climb(&geometry, &|| false).unwrap().is_none());
        assert!(ladder.is_refuted());
    }

    #[test]
    fn projections_come_before_the_fronts_if_asked_for() {
        // 126 points in dimension 5.
        let large = points(&families::scaled_simplex(5, 4).unwrap());
        let next = Rung::Front { attempts: FRONTS };
        let mut ladder = Ladder::new(&large);
        assert_eq!(ladder.rung, next);
        ladder.rescue(&large);
        let first = Rung::Projection { attempts: FRONTS };
        assert_eq!(ladder.rung, first);
        assert!(ladder.climb(&large, &|| true).unwrap().is_none());
        assert_eq!(ladder.rung, first);
        let found = ladder.climb(&large, &|| false).unwrap().unwrap();
        assert_eq!(ladder.rung, next);
        assert!(found.heights.is_some() && !found.complete);
        assert_eq!(found.labels.len(), 1024 * 6);
        // Few points start with a front, or with all simplices.
        for side in [2, 3] {
            let few = points(&families::scaled_simplex(5, side).unwrap());
            let mut ladder = Ladder::new(&few);
            let rung = ladder.rung;
            ladder.rescue(&few);
            assert_eq!(ladder.rung, rung);
        }
    }

    #[test]
    fn inputs_without_triangulation_fall_through_to_all_simplices() {
        // An empty Reeve tetrahedron, alone and with a unit simplex on one
        // facet, without the check that would end the ladder.
        let _ladder = super::super::tests::instrument::ladder(false, FRONTS);
        let reeve = vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2];
        let mixed = [&reeve[..], &[0, 0, -1]].concat();
        for (vertices, simplices) in [(reeve, 0), (mixed, 4)] {
            let geometry = geometry(&Matrix::new(3, vertices).unwrap());
            let mut ladder = Ladder::starting(&geometry, Rung::Front { attempts: FRONTS });
            let found = loop {
                let found = ladder.climb(&geometry, &|| false).unwrap().unwrap();
                assert!(found.heights.is_none());
                if found.complete {
                    break found;
                }
            };
            assert_eq!(found.labels.len(), 4 * simplices);
        }
    }

    #[test]
    fn large_boxes_get_a_front_although_many_walks_fail() {
        // The box of side 3 in dimension 5 (1024 points). The first four
        // walks of this generator fail.
        let unit = families::hypercube(5).unwrap();
        let vertices = Matrix::new(5, unit.values().iter().map(|x| 3 * x).collect()).unwrap();
        let geometry = Geometry::without_candidates::<false>(
            &vertices,
            Simplices::Unimodular,
            &|| false,
            &mut |_| {},
        )
        .unwrap()
        .unwrap();
        let found = Ladder::new(&geometry).climb(&geometry, &|| false);
        let found = found.unwrap().unwrap();
        assert!(found.heights.is_some());
        assert_eq!(found.labels.len(), 243 * 120 * 6);
    }

    #[test]
    fn random_choices_are_in_range() {
        let mut state = 0;
        assert_eq!(below(&mut state, 0), 0);
        let seen: BTreeSet<usize> = (0..200).map(|_| below(&mut state, 7)).collect();
        assert_eq!(seen, (0..7).collect());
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
