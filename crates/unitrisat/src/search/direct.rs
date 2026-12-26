//! Searches for a flag or quadratic (regular and flag) triangulation that list
//! no simplices, before and between the candidate sets of the
//! [`ladder`](super::ladder).
//!
//! After a short attempt with the first of them, [`heights::Projection`] gives
//! a quadratic triangulation without any search for nearly all smooth
//! reflexive polytopes and many others: it projects them down to a segment and
//! lifts. Where a polytope of larger dimension is left that needs a search, it
//! takes turns with the sessions of [`heights`].
//!
//! Two searches take turns, short attempts of both before long ones:
//!
//! - [`heights`] changes heights until they induce a quadratic triangulation,
//!   which it certifies exactly. It finds most triangulations within
//!   milliseconds, but never shows that there is none. Two sessions with
//!   different start heights alternate: from the squared norm, which is best
//!   for most small point sets, and from forms in the facet normals, which
//!   solve smooth polytopes with thousands of points.
//! - [`fibre`] is a SAT search over the edges, for small point sets. It is
//!   complete: its [`fibre::Answer::None`] holds for all triangulations.
//!   Solvers with different clauses alternate: without symmetry breaking they
//!   are better at finding, with it at refuting. If a quadratic triangulation
//!   is asked for, the facets help to refute, and order variables help both on
//!   most inputs that get this far, but on some they are far slower, so one
//!   solver does without.
//!
//! All of them can be interrupted and go on, so no limit on their time is
//! needed: after [`Direct::begin`] they alternate with the ladder in growing
//! turns ([`Direct::turn`]), and whichever would answer first does so after a
//! constant multiple of its own time.
//!
//! A triangulation is returned as a candidate set like those of the ladder,
//! so that it passes the same formula, classifiers and visitors. Failures and
//! limits only mean that the ladder has to answer.
//!
//! [`heights`] looks for a quadratic triangulation also if a flag one is
//! enough, [`fibre`] for exactly what is asked for.

use super::ladder::Candidates;
use crate::{
    geometry::Geometry,
    settings::{Goal, Mode, Settings, Simplices},
};
use rug::Integer;
use std::{
    sync::{Arc, atomic::AtomicBool},
    time::{Duration, Instant},
};
use unitrisat_core::{enumerate::Cancel, fibre, front, heights};

/// Rays of the first attempt with [`heights`], which suffice for most inputs.
const FIRST_RAYS: u64 = 2_000;

/// Time for [`heights`] in [`Direct::begin`]. Inputs that need more have 150
/// points or more in dimension 5 or 6, as far as measured.
const HEIGHTS_TIME: Duration = Duration::from_secs(1);

/// Time of [`fibre`] before and after the longer attempt with [`heights`]. All
/// solvers have a turn before.
const FIBRE_TIMES: [Duration; 2] = [Duration::from_millis(700), Duration::from_secs(30)];

/// The same for a quadratic triangulation. The ladder, which needs far more
/// memory, has not answered first on any measured input that gets this far.
const QUADRATIC_TIMES: [Duration; 2] = [Duration::from_millis(700), Duration::from_secs(120)];

/// The first turn of the ladder, with and without [`fibre`]. What [`fibre`]
/// did not answer in its longer time is slow for all searches.
const LADDER_TIMES: [Duration; 2] = [Duration::from_secs(30), Duration::from_secs(2)];

/// Growth of the turns of the ladder. What it does in an interrupted turn is
/// lost, at most a third of the next one.
const GROWTH: u32 = 4;

/// Turns of the two sessions of [`heights`].
const START_TURN: Duration = Duration::from_millis(250);

/// The share of [`heights`] in a turn with [`fibre`].
const HEIGHTS_SHARE: u32 = 4;

/// Largest point set for [`fibre`].
const FIBRE_POINTS: usize = 100;

/// Edges on which [`fibre`] breaks symmetries.
const BROKEN_EDGES: usize = 100;

/// Turns of the solvers for a flag triangulation: without and with symmetry
/// breaking. What [`heights`] did not find rarely exists, so most
/// of the time is for the refutation.
const FLAG_TURNS: [Duration; 2] = [Duration::from_millis(50), Duration::from_millis(400)];

/// Turns of the solvers for a quadratic triangulation: without order variables,
/// with these, symmetry breaking and facets, and with order variables only.
/// The first one is only for the rare inputs where these hurt a lot.
const QUADRATIC_TURNS: [Duration; 3] = [
    Duration::from_millis(50),
    Duration::from_millis(200),
    Duration::from_millis(200),
];

/// The turns grow with the time a solver has used, divided by this, as it
/// starts again after an interruption.
const TURN_SHARE: u32 = 4;

/// What the searches of this module say about all targets.
pub(super) enum Answer {
    /// The simplices of one.
    Found(Candidates),
    /// There is none.
    None,
    /// Nothing.
    Unknown,
}

/// Whether a search with these settings, for the first target and with
/// candidate sets that may be incomplete, looks for exactly the flag or
/// exactly the quadratic triangulations and may answer without a candidate
/// set.
///
/// `flag` and `flag_sat` have the same targets.
/// No option concerns the use of points: a unimodular simplex contains no
/// lattice points but its vertices, so all are used.
/// A limit on encountered triangulations refers to the candidate sets, so with
/// it only the ladder applies, as in every mode that
/// was asked for by name.
pub(super) fn applies(settings: &Settings) -> bool {
    settings.mode == Mode::Auto
        && settings.goal == Goal::First
        && settings.simplices == Simplices::Unimodular
        && (settings.flag || settings.flag_sat)
        && settings.max_solutions.is_none()
}

/// Whether a search with these settings is content with any unimodular or
/// any regular unimodular triangulation, so that the ladder may offer it a
/// quadratic one from [`heights`] after its fronts failed.
pub(super) fn rescues(settings: &Settings) -> bool {
    settings.mode == Mode::Auto
        && settings.goal == Goal::First
        && settings.simplices == Simplices::Unimodular
        && !(settings.flag || settings.flag_sat)
        && settings.max_solutions.is_none()
}

/// The limits of the whole search.
#[derive(Clone, Copy)]
pub(super) struct Bounds<'s> {
    pub(super) deadline: Option<Instant>,
    /// Must become true with `cancel`, which stops the SAT solver, and at the
    /// deadline.
    pub(super) interrupted: &'s dyn Fn() -> bool,
    pub(super) cancel: Option<&'s Cancel>,
}

impl Bounds<'_> {
    /// The end of a part that takes at most `time`.
    fn end(&self, time: Duration) -> Option<Instant> {
        match (Instant::now().checked_add(time), self.deadline) {
            (Some(end), Some(deadline)) => Some(end.min(deadline)),
            (end, deadline) => end.or(deadline),
        }
    }
}

/// The searches with their state.
pub(super) struct Direct<'g> {
    geometry: &'g Geometry,
    /// Whether a quadratic triangulation is asked for, not only a flag one.
    regular: bool,
    heights: [heights::Session<'g>; 2],
    projection: heights::Projection<'g>,
    /// Made when first needed; `None` in the end for large point sets.
    arms: Option<Arms<'g>>,
    /// The next turn of the ladder.
    ladder: Duration,
}

impl<'g> Direct<'g> {
    /// The searches for a quadratic triangulation if `regular`, otherwise for
    /// a flag one.
    pub(super) fn new(geometry: &'g Geometry, regular: bool) -> Self {
        let session = |start| {
            let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
            heights::Session::new(points, facets, start, 1)
        };
        let [small, large] = LADDER_TIMES;
        let mut direct = Self {
            geometry,
            regular,
            heights: [heights::Start::Norm, heights::Start::Facets].map(session),
            projection: heights::Projection::new(
                geometry.projected_points(),
                geometry.hull_facets(),
                1,
            ),
            arms: None,
            ladder: large,
        };
        if direct.has_fibre() {
            direct.ladder = small;
        }
        direct
    }

    fn has_fibre(&self) -> bool {
        let points = self.geometry.projected_points();
        points.columns() > 0 && points.rows() <= FIBRE_POINTS
    }

    /// Whether further turns are useless.
    fn is_over(&self) -> bool {
        self.heights.iter().all(heights::Session::is_over)
            && self.projection.is_over()
            && (!self.has_fibre() || self.arms.as_ref().is_some_and(Arms::is_empty))
    }

    /// The searches before the ladder, for at most half of what is left until
    /// the deadline, except for the projections.
    pub(super) fn begin(&mut self, bounds: Bounds<'_>) -> Answer {
        #[cfg(test)]
        if let Some(first) = super::tests::instrument::first_turn() {
            self.ladder = first;
            return Answer::Unknown;
        }
        // Most inputs are solved by one of these two within a moment. The time
        // of the projections is for the certificate of what they found, and
        // the other searches are far slower for as many simplices.
        let quick = self
            .heights(HEIGHTS_TIME, FIRST_RAYS, bounds)
            .or_else(|| self.project(0, bounds.interrupted));
        if let Some(found) = quick {
            return found;
        }
        let half = bounds.deadline.map(|deadline| {
            let now = Instant::now();
            let left = deadline.saturating_duration_since(now);
            now.checked_add(left.checked_div(2).unwrap_or_default())
                .unwrap_or(now)
        });
        let bounds = Bounds {
            deadline: half,
            ..bounds
        };
        let [first, second] = if self.regular {
            QUADRATIC_TIMES
        } else {
            FIBRE_TIMES
        };
        self.fibre(first, bounds)
            .or_else(|| self.decomposition(bounds))
            .or_else(|| self.heights(HEIGHTS_TIME, u64::MAX, bounds))
            .or_else(|| self.fibre(second, bounds))
            .unwrap_or(Answer::Unknown)
    }

    /// The longer search for a lattice point that shows that there is no
    /// unimodular triangulation; the [`ladder`](super::ladder) has the same one.
    fn decomposition(&self, bounds: Bounds<'_>) -> Option<Answer> {
        let [_, work] = super::DECOMPOSITION_WORK;
        let interrupted = || (bounds.interrupted)() || passed(bounds.deadline);
        super::is_undecomposable(self.geometry, work, &interrupted).then_some(Answer::None)
    }

    /// How long the ladder may take before the next [`Self::turn`]; `None` if
    /// there is none.
    pub(super) fn ladder_time(&self) -> Option<Duration> {
        (!self.is_over()).then_some(self.ladder)
    }

    /// Goes on after the ladder has taken a turn.
    pub(super) fn turn(&mut self, bounds: Bounds<'_>) -> Answer {
        let last = self.ladder;
        self.ladder = last.saturating_mul(GROWTH);
        #[cfg(test)]
        if super::tests::instrument::first_turn().is_some() {
            return Answer::Unknown;
        }
        if self.has_fibre() {
            // As long as the ladder, so that it loses little.
            let heights = last.checked_div(HEIGHTS_SHARE).unwrap_or_default();
            self.heights(heights, u64::MAX, bounds)
                .or_else(|| self.fibre(last.saturating_sub(heights), bounds))
        } else {
            // As long as the next turn of the ladder: on large point sets it
            // rarely finds a flag triangulation.
            self.heights(self.ladder, u64::MAX, bounds)
        }
        .unwrap_or(Answer::Unknown)
    }

    /// The projections, with at most `rays` rays in the last polytopes.
    fn project(&mut self, rays: u64, stopped: &dyn Fn() -> bool) -> Option<Answer> {
        let found = self.projection.advance(true, rays, &mut || stopped())?;
        Some(Answer::Found(quadratic(found)))
    }

    /// The sessions of [`heights`] in turns for `time`, or the first one along
    /// `rays` rays.
    fn heights(&mut self, time: Duration, rays: u64, bounds: Bounds<'_>) -> Option<Answer> {
        let limit = bounds.end(time);
        let mut length = START_TURN;
        while !passed(limit) && !(bounds.interrupted)() {
            let mut active = false;
            for session in &mut self.heights {
                let turn = bounds.end(length);
                let mut stopped = || (bounds.interrupted)() || passed(limit) || passed(turn);
                if let Some(found) = session.advance(rays, &mut stopped) {
                    return Some(Answer::Found(quadratic(found)));
                }
                if rays != u64::MAX {
                    return None;
                }
                active |= !session.is_over();
            }
            if !self.projection.is_over() {
                let turn = bounds.end(length);
                let stopped = || (bounds.interrupted)() || passed(limit) || passed(turn);
                if let Some(found) = self.project(rays, &stopped) {
                    return Some(found);
                }
                active |= !self.projection.is_over();
            }
            if !active {
                break;
            }
            // A certificate has to fit into one turn.
            length = length.saturating_mul(2);
        }
        None
    }

    /// The solvers of [`fibre`] in turns for `time`.
    fn fibre(&mut self, time: Duration, bounds: Bounds<'_>) -> Option<Answer> {
        if !self.has_fibre() || (bounds.interrupted)() {
            return None;
        }
        let limit = bounds.end(time);
        let stop = Arc::new(AtomicBool::new(false));
        let _registration = bounds.cancel.map(|cancel| cancel.register(&stop));
        let (geometry, regular) = (self.geometry, self.regular);
        let arms = self.arms.get_or_insert_with(|| Arms::new(regular));
        while !passed(limit) && !(bounds.interrupted)() {
            match arms.turn(geometry, &stop, limit)? {
                fibre::Answer::Found(found) => {
                    let heights = found
                        .heights
                        .and_then(|heights| certificate(geometry, &found.simplices, &heights));
                    return Some(Answer::Found(candidates(found.simplices, heights)));
                }
                fibre::Answer::None => return Some(Answer::None),
                fibre::Answer::Unknown => {}
            }
        }
        None
    }
}

fn passed(end: Option<Instant>) -> bool {
    end.is_some_and(|end| Instant::now() >= end)
}

fn candidates(labels: Vec<u32>, heights: Option<Vec<Integer>>) -> Candidates {
    Candidates {
        labels,
        complete: false,
        heights,
        flag: false,
    }
}

fn quadratic(found: heights::Found) -> Candidates {
    Candidates {
        labels: found.simplices,
        complete: false,
        heights: Some(found.heights),
        flag: true,
    }
}

/// The heights, if they prove that the triangulation is regular. Otherwise
/// the regularity test of the search decides.
fn certificate(
    geometry: &Geometry,
    simplices: &[u32],
    heights: &[Integer],
) -> Option<Vec<Integer>> {
    let level = heights.iter().map(Integer::to_i64).collect::<Option<_>>()?;
    front::regular_heights(geometry.projected_points(), simplices, &[level])
        .ok()
        .flatten()
}

/// The solvers of [`fibre`].
struct Arms<'g> {
    /// Those not dropped.
    arms: Vec<Arm<'g>>,
}

struct Arm<'g> {
    options: fibre::Options,
    /// Time of the first turns.
    time: Duration,
    /// Time used.
    used: Duration,
    /// Made in the first turn.
    session: Option<fibre::Session<'g>>,
}

impl<'g> Arms<'g> {
    fn new(regular: bool) -> Self {
        let plain = fibre::Options {
            regular,
            ..fibre::Options::default()
        };
        let ordered = fibre::Options {
            order: true,
            ..plain
        };
        let refuting = fibre::Options {
            order: regular,
            faces: regular,
            symmetry: fibre::Break::Lex(BROKEN_EDGES),
            ..plain
        };
        let arm = |(options, time)| Arm {
            options,
            time,
            used: Duration::ZERO,
            session: None,
        };
        let arms = if regular {
            let options = [plain, refuting, ordered];
            options.into_iter().zip(QUADRATIC_TURNS).map(arm).collect()
        } else {
            [plain, refuting]
                .into_iter()
                .zip(FLAG_TURNS)
                .map(arm)
                .collect()
        };
        Self { arms }
    }

    fn is_empty(&self) -> bool {
        self.arms.is_empty()
    }

    /// One turn of every solver, not much beyond `limit`; `None` if none is
    /// left. A solver that fails, or does the same as another, is dropped.
    fn turn(
        &mut self,
        geometry: &'g Geometry,
        stop: &Arc<AtomicBool>,
        limit: Option<Instant>,
    ) -> Option<fibre::Answer> {
        let mut answer = None;
        self.arms.retain_mut(|arm| {
            if matches!(answer, Some(fibre::Answer::Found(_) | fibre::Answer::None))
                || passed(limit)
            {
                answer.get_or_insert(fibre::Answer::Unknown);
                return true;
            }
            let start = Instant::now();
            // All turns start with their shares and grow alike.
            let turn = arm
                .time
                .max(arm.used.checked_div(TURN_SHARE).unwrap_or_default());
            let end = start.checked_add(turn);
            let end = match (end, limit) {
                (Some(end), Some(limit)) => Some(end.min(limit)),
                (end, limit) => end.or(limit),
            };
            let found = arm.advance(geometry, stop, end);
            arm.used = arm.used.saturating_add(start.elapsed());
            match found {
                Some(found) => {
                    answer = Some(found);
                    true
                }
                None => false,
            }
        });
        answer
    }
}

impl<'g> Arm<'g> {
    /// `None` if the solver is of no use.
    fn advance(
        &mut self,
        geometry: &'g Geometry,
        stop: &Arc<AtomicBool>,
        end: Option<Instant>,
    ) -> Option<fibre::Answer> {
        if self.session.is_none() {
            let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
            let session = fibre::Session::new(points, facets, &self.options).ok()?;
            // The solver that breaks symmetries is always kept. If there are
            // none, it does what the others do, except that for a quadratic
            // triangulation the first one has no order variables. If these
            // are too many, the one that only adds them equals the first one.
            let same = session.stats().symmetries <= 1;
            let useless = match (self.options.regular, self.options.order) {
                (true, true) => same || !session.has_order(),
                (true, false) => false,
                (false, _) => same,
            };
            if useless && self.options.symmetry == fibre::Break::None {
                return None;
            }
            self.session = Some(session);
        }
        self.session.as_mut()?.advance(stop, end).ok()
    }
}

#[cfg(test)]
mod tests;
