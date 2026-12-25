//! Searches for a flag or quadratic (regular and flag) triangulation that list
//! no simplices, before the [`ladder`](super::ladder) of candidate sets.
//!
//! Two searches take turns, short attempts of both before long ones:
//!
//! - [`heights`] changes heights until they induce a quadratic triangulation,
//!   which it certifies exactly. It finds most triangulations within
//!   milliseconds, but never shows that there is none.
//! - [`fibre`] is a SAT search over the edges, for small point sets. It is
//!   complete: its [`fibre::Answer::None`] holds for all triangulations. One
//!   solver without symmetry breaking, which is better at finding, alternates
//!   with one that breaks the symmetries, which is better at refuting.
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

/// Rays of the first and the second attempt with [`heights`]. The first
/// suffices for most inputs that need no more than the second.
const RAYS: [u64; 2] = [2_000, 100_000];

/// Time of one attempt with [`heights`]; all measured inputs that need more
/// have 150 points or more in dimension 5 or 6.
const HEIGHTS_TIME: Duration = Duration::from_secs(1);

/// Time of [`fibre`] before and after the second attempt with [`heights`].
/// The limit is for inputs that the ladder solves and [`fibre`] does not.
const FIBRE_TIMES: [Duration; 2] = [Duration::from_millis(250), Duration::from_secs(30)];

/// Largest point set for [`fibre`].
const FIBRE_POINTS: usize = 100;

/// Edges on which [`fibre`] breaks symmetries.
const BROKEN_EDGES: usize = 100;

/// Turns of the solver without and with symmetry breaking. What [`heights`]
/// did not find rarely exists, so most of the time is for the refutation.
const TURNS: [Duration; 2] = [Duration::from_millis(50), Duration::from_millis(400)];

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
/// `flag`, `flag_sat` and `flag_carrier` have the same targets, and
/// `regular_learn` and `break_symmetries` keep the existence of a target.
/// No option concerns the use of points: a unimodular simplex contains no
/// lattice points but its vertices, so all are used.
/// Limits on encountered triangulations or regularity tests refer to the
/// candidate sets, so with them only the ladder applies, as in every mode that
/// was asked for by name.
pub(super) fn applies(settings: &Settings) -> bool {
    settings.mode == Mode::Auto
        && settings.goal == Goal::First
        && settings.simplices == Simplices::Unimodular
        && (settings.checks_flag() || settings.restricts_to_flag())
        && settings.max_solutions.is_none()
        && settings.max_regularity_tests.is_none()
}

/// Runs the searches until one has an answer, their time is over (at most
/// half of what is left until `deadline`), or `interrupted` returns true.
/// `regular` asks for a quadratic triangulation, otherwise for a flag one.
/// `interrupted` must become true with `cancel`, which stops the SAT solver.
pub(super) fn search(
    geometry: &Geometry,
    regular: bool,
    deadline: Option<Instant>,
    cancel: Option<&Cancel>,
    interrupted: &dyn Fn() -> bool,
) -> Answer {
    let points = geometry.projected_points();
    let facets = geometry.hull_facets();
    if points.columns() == 0 {
        return Answer::Unknown;
    }
    let half = deadline.map(|deadline| {
        let now = Instant::now();
        let left = deadline.saturating_duration_since(now);
        now.checked_add(left.checked_div(2).unwrap_or_default())
            .unwrap_or(now)
    });
    // The end of a part that takes at most `time`.
    let end = |time: Duration| {
        let end = Instant::now().checked_add(time);
        match (end, half) {
            (Some(end), Some(half)) => Some(end.min(half)),
            (end, half) => end.or(half),
        }
    };
    let passed = |end: Option<Instant>| end.is_some_and(|end| Instant::now() >= end);
    let stop = Arc::new(AtomicBool::new(false));
    let _registration = cancel.map(|cancel| cancel.register(&stop));
    let mut arms = None;
    for (attempt, (rays, time)) in (1u64..).zip(RAYS.into_iter().zip(FIBRE_TIMES)) {
        let limit = end(HEIGHTS_TIME);
        let mut stopped = || interrupted() || passed(limit);
        if let Some(found) = heights::search(points, facets, rays, attempt, &mut stopped) {
            return Answer::Found(candidates(found.simplices, Some(found.heights)));
        }
        if points.rows() > FIBRE_POINTS {
            continue;
        }
        let limit = end(time);
        let arms = arms.get_or_insert_with(|| Arms::new(geometry, regular));
        while !passed(limit) && !interrupted() {
            match arms.turn(&stop, limit) {
                Some(fibre::Answer::Found(found)) => {
                    let heights = found
                        .heights
                        .and_then(|heights| certificate(geometry, &found.simplices, &heights));
                    return Answer::Found(candidates(found.simplices, heights));
                }
                Some(fibre::Answer::None) => return Answer::None,
                Some(fibre::Answer::Unknown) => {}
                None => break,
            }
        }
    }
    Answer::Unknown
}

fn candidates(labels: Vec<u32>, heights: Option<Vec<Integer>>) -> Candidates {
    Candidates {
        labels,
        complete: false,
        heights,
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

/// The two solvers of [`fibre`].
struct Arms<'g> {
    /// Each with its time per turn; empty after errors.
    sessions: Vec<(fibre::Session<'g>, Duration)>,
}

impl<'g> Arms<'g> {
    fn new(geometry: &'g Geometry, regular: bool) -> Self {
        let symmetries = [fibre::Break::None, fibre::Break::Lex(BROKEN_EDGES)];
        let mut sessions: Vec<(fibre::Session<'g>, Duration)> = Vec::new();
        for (symmetry, time) in symmetries.into_iter().zip(TURNS) {
            // Without symmetries both would be the same.
            if sessions.iter().any(|(s, _)| s.stats().symmetries <= 1) {
                break;
            }
            let options = fibre::Options {
                regular,
                symmetry,
                ..fibre::Options::default()
            };
            let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
            if let Ok(session) = fibre::Session::new(points, facets, &options) {
                sessions.push((session, time));
            }
        }
        Self { sessions }
    }

    /// One turn of every solver, not much beyond `limit`; `None` if none is
    /// left. A solver that fails is dropped.
    fn turn(&mut self, stop: &Arc<AtomicBool>, limit: Option<Instant>) -> Option<fibre::Answer> {
        let mut answer = None;
        self.sessions.retain_mut(|(session, time)| {
            if matches!(answer, Some(fibre::Answer::Found(_) | fibre::Answer::None)) {
                return true;
            }
            let end = Instant::now().checked_add(*time);
            let end = match (end, limit) {
                (Some(end), Some(limit)) => Some(end.min(limit)),
                (end, limit) => end.or(limit),
            };
            match session.advance(stop, end) {
                Ok(found) => {
                    answer = Some(found);
                    true
                }
                Err(_) => false,
            }
        });
        answer
    }
}

#[cfg(test)]
mod tests;
