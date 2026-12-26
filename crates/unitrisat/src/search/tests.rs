//! Tests of the search API. The regression suite of the pre-0.1 job API
//! lives in `legacy_tests`, on a small shim over [`Search`].

use super::*;

mod legacy_tests;

/// Test-only instrumentation: what the pipeline built on this thread.
pub(super) mod instrument {
    use std::cell::{Cell, RefCell};
    use std::time::Duration;
    use unitrisat_core::enumerate::Keep;

    thread_local! {
        static KEEPS: RefCell<Vec<Keep>> = const { RefCell::new(Vec::new()) };
        static REGULARITY: Cell<usize> = const { Cell::new(0) };
        static SMALL: Cell<Option<bool>> = const { Cell::new(None) };
        static FRONTS: Cell<Option<usize>> = const { Cell::new(None) };
        static TURNS: Cell<Option<Duration>> = const { Cell::new(None) };
        static DECOMPOSITION: Cell<Option<u64>> = const { Cell::new(None) };
    }

    /// Replaces the start of every ladder on this thread until the guard is
    /// dropped: whether inputs count as small, and the number of fronts. No
    /// lattice point ends a search before.
    pub(crate) fn ladder(small: bool, fronts: usize) -> LadderGuard {
        SMALL.set(Some(small));
        FRONTS.set(Some(fronts));
        DECOMPOSITION.set(Some(0));
        LadderGuard
    }

    pub(crate) struct LadderGuard;

    impl Drop for LadderGuard {
        fn drop(&mut self) {
            SMALL.set(None);
            FRONTS.set(None);
            DECOMPOSITION.set(None);
        }
    }

    /// The work on the search for a lattice point that is no sum.
    pub(crate) fn decomposition_work(work: u64) -> u64 {
        DECOMPOSITION.get().unwrap_or(work)
    }

    /// Lets the direct searches of this thread find nothing until the guard is
    /// dropped, and makes this the first turn of the ladder.
    pub(crate) fn turns(first: Duration) -> TurnsGuard {
        TURNS.set(Some(first));
        TurnsGuard
    }

    pub(crate) struct TurnsGuard;

    impl Drop for TurnsGuard {
        fn drop(&mut self) {
            TURNS.set(None);
        }
    }

    pub(crate) fn first_turn() -> Option<Duration> {
        TURNS.get()
    }

    pub(crate) fn small(small: bool) -> bool {
        SMALL.get().unwrap_or(small)
    }

    pub(crate) fn fronts(fronts: usize) -> usize {
        FRONTS.get().unwrap_or(fronts)
    }

    /// Records the retention passed to the core enumeration.
    pub(crate) fn keep(keep: Keep) {
        KEEPS.with(|keeps| keeps.borrow_mut().push(keep));
    }

    /// Records the construction of a regularity classifier.
    pub(crate) fn regularity_built() {
        REGULARITY.with(|count| count.set(count.get() + 1));
    }

    /// The retentions and regularity classifiers recorded since the last call.
    pub(crate) fn take() -> (Vec<Keep>, usize) {
        (
            KEEPS.with(|keeps| std::mem::take(&mut *keeps.borrow_mut())),
            REGULARITY.with(|count| count.replace(0)),
        )
    }
}

use crate::{
    error::ErrorKind,
    geometry::Heights,
    settings::{Simplices, Solver},
};
use rug::Rational;
use std::sync::{
    Mutex,
    atomic::{AtomicUsize, Ordering},
};
use unitrisat_core::families;

const MODES: [Mode; 2] = [Mode::Split, Mode::Compact];

fn all() -> Settings {
    Settings::default().with_goal(Goal::All)
}

#[test]
fn default_runs_retain_nothing_and_build_no_regularity_classifier() {
    let cube = families::hypercube(3).unwrap();
    instrument::take();
    for mode in MODES {
        for settings in [
            all().with_mode(mode),
            all().with_mode(mode).with_flag(true),
            all().with_mode(mode).with_flag_sat(true),
        ] {
            let report = Search::new(&cube, &settings).run().unwrap();
            assert_eq!(report.outcome, Outcome::Complete);
            assert!(report.counts.triangulations > 0);
            assert!(report.triangulations.is_empty());
            assert!(report.geometry.is_none(), "geometry dropped");
            assert_eq!(report.counts.regular, None);
            assert_eq!(report.counts.regularity_tests, None);
            // The core enumeration was told to keep nothing, and no
            // regularity LP classifier was built.
            assert_eq!(instrument::take(), (vec![Keep::None], 0), "{settings:?}");
        }
        // A visitor alone still retains nothing.
        let visits = AtomicUsize::new(0);
        let report = Search::new(&cube, &all().with_mode(mode))
            .for_each_candidate(|_| {
                visits.fetch_add(1, Ordering::SeqCst);
                ControlFlow::Continue(())
            })
            .run()
            .unwrap();
        assert_eq!(visits.load(Ordering::SeqCst), 72);
        assert!(report.triangulations.is_empty());
        assert_eq!(instrument::take(), (vec![Keep::None], 0));
        // Regularity builds exactly one classifier.
        let regular = Search::new(&cube, &all().with_mode(mode).with_regular(true))
            .run()
            .unwrap();
        assert_eq!(regular.counts.regular, Some(72));
        assert_eq!(regular.counts.regularity_tests, Some(72));
        assert_eq!(instrument::take(), (vec![Keep::None], 1));
    }
}

#[test]
fn retention_keeps_targets_with_their_geometry() {
    let cube = families::hypercube(3).unwrap();
    let first = Search::new(&cube, &all())
        .retain(Retain::First)
        .run()
        .unwrap();
    assert_eq!(first.triangulations.len(), 1);
    assert_eq!(first.retained().count(), 1);
    let every = Search::new(&cube, &all())
        .retain(Retain::All)
        .run()
        .unwrap();
    assert_eq!(every.triangulations.len(), 72);
    assert!(
        every.triangulations.windows(2).all(|w| w[0] < w[1]),
        "sorted"
    );
    let geometry = every.geometry.as_ref().unwrap();
    for t in every.retained() {
        assert_eq!(t.simplices().len(), 6);
        assert!(std::ptr::eq(t.geometry(), geometry));
    }
    let kept = Search::new(&cube, &all()).keep_geometry().run().unwrap();
    assert!(kept.triangulations.is_empty());
    assert_eq!(
        kept.geometry.unwrap().simplex_count(),
        geometry.simplex_count()
    );
    assert_eq!(
        crate::triangulate(&cube, &all())
            .unwrap()
            .triangulations
            .len(),
        72
    );
}

/// Whether integer `heights` (by point) lift every simplex of `t` to a
/// lower facet of the lifted vertices, in projected coordinates: each other
/// vertex lies strictly above the affine function through the simplex.
fn induces_lower_hull(t: &Triangulation<'_>, heights: &Heights) -> bool {
    let geometry = t.geometry();
    let points: Vec<&[i64]> = geometry.projected_points().iter_rows().collect();
    let heights = heights.to_strings();
    let height = |p: u32| -> Rational {
        heights[p as usize]
            .as_deref()
            .unwrap()
            .parse::<rug::Integer>()
            .unwrap()
            .into()
    };
    let vertices: std::collections::BTreeSet<u32> =
        t.simplices().flat_map(|s| s.points().to_vec()).collect();
    let row = |p: u32, lifted: bool| {
        let mut row: Vec<Rational> = points[p as usize].iter().map(|&x| x.into()).collect();
        row.push(1.into());
        if lifted {
            row.push(height(p));
        }
        row
    };
    let det = |mut m: Vec<Vec<Rational>>| {
        let n = m.len();
        let mut det = Rational::from(1);
        for k in 0..n {
            let Some(pivot) = (k..n).find(|&r| m[r][k] != 0) else {
                return Rational::new();
            };
            if pivot != k {
                m.swap(pivot, k);
                det = -det;
            }
            det *= &m[k][k];
            for r in k + 1..n {
                let factor = Rational::from(&m[r][k] / &m[k][k]);
                let (upper, lower) = m.split_at_mut(r);
                for (x, y) in lower[0].iter_mut().zip(&upper[k]).skip(k) {
                    *x -= Rational::from(&factor * y);
                }
            }
        }
        det
    };
    t.simplices().all(|simplex| {
        let base = det(simplex.points().iter().map(|&v| row(v, false)).collect());
        vertices
            .iter()
            .filter(|v| !simplex.points().contains(v))
            .all(|&p| {
                let mut lifted: Vec<_> = simplex.points().iter().map(|&v| row(v, true)).collect();
                lifted.push(row(p, true));
                det(lifted) / &base > 0
            })
    })
}

#[test]
fn candidates_carry_search_facts_and_lazy_checks_agree() {
    let cube = families::hypercube(3).unwrap();
    for mode in MODES {
        let settings = all().with_mode(mode).with_regular(true).with_flag(true);
        let seen = Mutex::new(Vec::new());
        let report = Search::new(&cube, &settings)
            .for_each_candidate(|c| {
                let t = c.triangulation();
                let regular = t.is_regular().unwrap();
                let flag = t.is_flag().unwrap();
                if let Some(known) = c.regular() {
                    assert_eq!(known, regular);
                }
                assert_eq!(c.flag(), Some(flag));
                assert_eq!(c.is_target(), regular && flag);
                if let Some(quadratic) = c.quadratic() {
                    assert_eq!(quadratic, regular && flag);
                }
                let witness = t.regularity_witness().unwrap();
                assert_eq!(witness.is_some(), regular);
                if let Some(heights) = witness {
                    assert!(induces_lower_hull(&t, &heights), "{t:?} {heights:?}");
                }
                seen.lock().unwrap().push((c.regular(), c.is_target()));
                ControlFlow::Continue(())
            })
            .run()
            .unwrap();
        let seen = seen.into_inner().unwrap();
        assert_eq!(seen.len() as u64, report.counts.triangulations);
        let targets = seen.iter().filter(|(_, target)| *target).count() as u64;
        assert_eq!(Some(targets), report.counts.quadratic);
        // Non-flag candidates go untested once a regular one is seen.
        assert!(
            seen.iter().any(|(regular, _)| regular.is_none()),
            "{mode:?}"
        );
    }
}

#[test]
fn witnesses_induce_triangulations_of_projected_and_nondegenerate_inputs() {
    // A lower-dimensional input (a lattice hexagon-like polygon in the
    // plane x + y + z = 2 of Z^3) and the nondegenerate 3-cube.
    let tilted = Matrix::new(3, vec![2, 0, 0, 0, 2, 0, 0, 0, 2]).unwrap();
    for (vertices, simplices) in [
        (tilted, Simplices::Unimodular),
        (families::hypercube(3).unwrap(), Simplices::Nondegenerate),
    ] {
        let geometry = Geometry::new(&vertices, simplices).unwrap();
        let settings = all().with_simplices(simplices);
        let checked = AtomicUsize::new(0);
        Search::on(&geometry, &settings)
            .for_each_target(|c| {
                let t = c.triangulation();
                if let Some(heights) = t.regularity_witness().unwrap() {
                    assert_eq!(heights.len(), geometry.points().rows());
                    assert!(induces_lower_hull(&t, &heights));
                    // Coprime integers.
                    let gcd = heights
                        .to_strings()
                        .into_iter()
                        .flatten()
                        .map(|h| h.parse::<rug::Integer>().unwrap())
                        .fold(rug::Integer::new(), |g, h| g.gcd(&h));
                    assert!(gcd == 1 || gcd == 0);
                    checked.fetch_add(1, Ordering::SeqCst);
                }
                ControlFlow::Continue(())
            })
            .run()
            .unwrap();
        assert!(checked.load(Ordering::SeqCst) > 0);
    }
}

#[test]
fn flag_restricted_candidates_are_flag_and_plain_ones_unknown() {
    let cube = families::hypercube(3).unwrap();
    let flags = Mutex::new(Vec::new());
    Search::new(&cube, &all().with_flag_sat(true))
        .for_each_candidate(|c| {
            flags
                .lock()
                .unwrap()
                .push((c.flag(), c.regular(), c.quadratic()));
            ControlFlow::Continue(())
        })
        .run()
        .unwrap();
    let flags = flags.into_inner().unwrap();
    assert_eq!(flags.len(), 64);
    assert!(flags.iter().all(|f| *f == (Some(true), None, None)));
    Search::new(&cube, &all())
        .for_each_target(|c| {
            assert_eq!((c.flag(), c.regular(), c.is_target()), (None, None, true));
            ControlFlow::Continue(())
        })
        .run()
        .unwrap();
}

#[test]
fn a_visitor_break_stops_without_stopping_the_token() {
    let cube = families::hypercube(3).unwrap();
    let token = StopToken::new();
    for mode in MODES {
        let visits = AtomicUsize::new(0);
        let report = Search::new(&cube, &all().with_mode(mode))
            .stop_token(&token)
            .for_each_target(|_| {
                visits.fetch_add(1, Ordering::SeqCst);
                ControlFlow::Break(())
            })
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::Stopped, "{mode:?}");
        assert!(report.outcome.is_lower_bound());
        assert!(report.counts.triangulations >= 1);
        assert!(visits.load(Ordering::SeqCst) < 72);
        assert!(!token.is_stopped(), "the visitor's stop is local");
    }
}

#[test]
fn stop_tokens_end_searches_from_other_threads() {
    let cube = families::hypercube(3).unwrap();
    let stopped = StopToken::new();
    stopped.stop();
    let report = Search::new(&cube, &all().with_regular(true))
        .stop_token(&stopped)
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Stopped);
    assert_eq!(report.counts.triangulations, 0);
    assert_eq!(report.counts.regular, Some(0));
    for mode in MODES {
        for solver in [Solver::PicoSat, Solver::Cadical] {
            let token = StopToken::new();
            let remote = token.clone();
            let settings = all().with_mode(mode).with_solver(solver);
            let report = std::thread::scope(|scope| {
                scope.spawn(move || {
                    std::thread::sleep(Duration::from_millis(30));
                    remote.stop();
                });
                Search::new(&cube, &settings)
                    .stop_token(&token)
                    .for_each_candidate(|_| {
                        std::thread::sleep(Duration::from_millis(5));
                        ControlFlow::Continue(())
                    })
                    .run()
                    .unwrap()
            });
            assert_eq!(report.outcome, Outcome::Stopped, "{mode:?} {solver:?}");
            assert!(report.counts.triangulations < 72);
        }
    }
}

#[test]
fn searches_on_a_shared_geometry_match_searches_from_vertices() {
    let cube = families::hypercube(3).unwrap();
    let geometry = Geometry::new(&cube, Simplices::Unimodular).unwrap();
    for settings in [all(), all().with_regular(true), all().with_flag(true)] {
        let on = Search::on(&geometry, &settings)
            .retain(Retain::All)
            .keep_geometry()
            .run()
            .unwrap();
        let new = Search::new(&cube, &settings)
            .retain(Retain::All)
            .run()
            .unwrap();
        assert_eq!(on.counts, new.counts);
        assert_eq!(on.triangulations, new.triangulations);
        assert_eq!(on.timings.lattice, Duration::ZERO);
        assert!(on.geometry.is_none() && on.retained().count() == 0);
        for t in &on.triangulations {
            assert!(geometry.triangulation(t).unwrap().is_regular().is_ok());
        }
    }
    let mismatch = Search::on(&geometry, &all().with_simplices(Simplices::Nondegenerate))
        .run()
        .unwrap_err();
    assert_eq!(mismatch.settings(), Some(&SettingsError::SimplicesMismatch));
}

#[test]
fn progress_events_arrive_in_stage_order_on_the_caller() {
    let square = families::hypercube(2).unwrap();
    let caller = std::thread::current().id();
    let mut events = Vec::new();
    Search::new(&square, &all())
        .progress(|event| {
            assert_eq!(std::thread::current().id(), caller);
            events.push(event);
        })
        .run()
        .unwrap();
    assert!(matches!(
        events.as_slice(),
        [
            Progress::Points { count: 4 },
            Progress::Simplices { count: 4 },
            Progress::Formula { .. },
            Progress::Solving,
            Progress::Finished { .. },
        ]
    ));
}

#[test]
fn failures_are_typed_errors() {
    let point = Matrix::new(2, vec![1, 1]).unwrap();
    let error = Search::new(&point, &Settings::default()).run().unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Input);
    let square = families::hypercube(2).unwrap();
    let error = Search::new(
        &square,
        &Settings::default()
            .with_goal(Goal::All)
            .with_solver(Solver::Kissat),
    )
    .run()
    .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Settings);
    let error = Search::new(&square, &all())
        .for_each_target(|_| panic!("visitor failed"))
        .run()
        .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Internal);
    assert_eq!(error.to_string(), "panic: visitor failed");
    let geometry = Geometry::new(&square, Simplices::Unimodular).unwrap();
    for bad in [&[1, 0][..], &[0, 9][..], &[0, 0][..]] {
        assert_eq!(
            geometry.triangulation(bad).unwrap_err().kind(),
            ErrorKind::Input
        );
    }
}

#[test]
fn geometry_reports_input_and_projected_coordinates() {
    let square = Matrix::new(3, vec![0, 0, 5, 1, 0, 5, 0, 1, 5, 1, 1, 5]).unwrap();
    let geometry = Geometry::new(&square, Simplices::Unimodular).unwrap();
    assert_eq!((geometry.dimension(), geometry.ambient_dimension()), (2, 3));
    assert_eq!(geometry.points().rows(), 4);
    assert_eq!(geometry.projected_points().columns(), 2);
    assert_eq!(geometry.simplices().len(), geometry.simplex_count());
    for simplex in geometry.simplices() {
        assert_eq!(
            geometry.simplex(simplex.index()).unwrap().points(),
            simplex.points()
        );
        for coordinates in simplex.coordinates() {
            assert_eq!(coordinates.len(), 3);
            assert_eq!(coordinates[2], 5);
        }
    }
    assert!(geometry.simplex(4).is_none());
    let full = Geometry::new(&families::hypercube(2).unwrap(), Simplices::Unimodular).unwrap();
    assert_eq!(full.points(), full.projected_points());
}

#[test]
fn heights_scale_to_coprime_integers_and_convert() {
    let heights = Heights::new(
        4,
        vec![
            (0, Rational::from((1, 2))),
            (2, Rational::from((3, 4))),
            (3, Rational::from(-1)),
        ],
    );
    assert_eq!(heights.len(), 4);
    assert_eq!(
        heights.to_i64(),
        Some(vec![Some(2), None, Some(3), Some(-4)])
    );
    assert_eq!(
        heights.to_strings(),
        vec![Some("2".into()), None, Some("3".into()), Some("-4".into())]
    );
    let big: rug::Integer = rug::Integer::from(1) << 70;
    let huge = Heights::new(
        2,
        vec![(0, Rational::from(big.clone())), (1, Rational::from(1))],
    );
    assert_eq!(huge.to_i64(), None);
    assert_eq!(
        huge.to_strings(),
        vec![Some(big.to_string()), Some("1".into())]
    );
}

#[test]
fn every_formula_step_can_be_interrupted() {
    let cube = families::hypercube(3).unwrap();
    let geometry = Geometry::new(&cube, Simplices::Unimodular).unwrap();
    let restricted = Settings::default().with_flag_sat(true);
    for mode in MODES {
        for settings in [Settings::default(), restricted] {
            let settings = settings.with_mode(mode);
            let calls = AtomicUsize::new(0);
            let never = || {
                calls.fetch_add(1, Ordering::SeqCst);
                false
            };
            assert!(
                Formula::build(&geometry, &settings, &never)
                    .unwrap()
                    .is_some()
            );
            let checks = calls.into_inner();
            assert!(checks >= 2, "{mode:?}: {checks} checks");
            // Stopping at any check ends the build.
            for allowed in 0..checks {
                let calls = AtomicUsize::new(0);
                let after = || calls.fetch_add(1, Ordering::SeqCst) >= allowed;
                let formula = Formula::build(&geometry, &settings, &after).unwrap();
                assert!(formula.is_none(), "{mode:?} {settings:?}: check {allowed}");
            }
        }
    }
}

#[test]
fn stops_and_timeouts_before_solving_return_zero_counts() {
    let cube = families::hypercube(3).unwrap();
    for mode in MODES {
        // Stopped once the geometry is built: nothing after it runs.
        let token = StopToken::new();
        let mut events = Vec::new();
        let report = Search::new(&cube, &all().with_mode(mode).with_regular(true))
            .stop_token(&token)
            .keep_geometry()
            .progress(|event| {
                if matches!(event, Progress::Simplices { .. }) {
                    token.stop();
                }
                events.push(event);
            })
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::Stopped, "{mode:?}");
        let zero = Counts {
            regular: Some(0),
            regularity_tests: Some(0),
            ..Counts::default()
        };
        assert_eq!(report.counts, zero);
        assert!(report.geometry.is_some(), "the geometry is still kept");
        assert!(
            !events
                .iter()
                .any(|e| matches!(e, Progress::Formula { .. } | Progress::Solving)),
            "{events:?}"
        );
        assert!(matches!(events.last(), Some(Progress::Finished { .. })));
        // A deadline that passed before solving.
        let tiny = all()
            .with_mode(mode)
            .with_timeout(Some(Duration::from_nanos(1)));
        let report = Search::new(&cube, &tiny).run().unwrap();
        assert_eq!(report.outcome, Outcome::TimedOut, "{mode:?}");
        assert_eq!(report.counts.triangulations, 0);
        let geometry = Geometry::new(&cube, Simplices::Unimodular).unwrap();
        let report = Search::on(&geometry, &tiny).run().unwrap();
        assert_eq!(report.outcome, Outcome::TimedOut, "{mode:?}");
    }
}

#[test]
fn flag_restricted_searches_report_regular_flag_ones_as_quadratic() {
    let cube = families::hypercube(3).unwrap();
    let plain = Search::new(&cube, &all().with_regular(true).with_flag(true))
        .run()
        .unwrap()
        .counts;
    for settings in [
        all().with_regular(true).with_flag_sat(true),
        all().with_regular(true).with_flag_sat(true).with_flag(true),
    ] {
        let counts = Search::new(&cube, &settings).run().unwrap().counts;
        assert_eq!(counts.regular, None, "{settings:?}");
        assert_eq!(counts.quadratic, plain.quadratic, "{settings:?}");
        assert!(counts.regularity_tests.is_some());
        let stopped = StopToken::new();
        stopped.stop();
        let report = Search::new(&cube, &settings)
            .stop_token(&stopped)
            .run()
            .unwrap();
        assert_eq!(report.counts.regular, None);
        assert_eq!(report.counts.quadratic, Some(0));
    }
}

/// Point labels of the simplices of the one retained triangulation, checked
/// against all triangulations of the polytope.
fn assert_known(report: &Report, vertices: &Matrix) {
    let labels = |t: Triangulation<'_>| -> Vec<Vec<u32>> {
        t.simplices().map(|s| s.points().to_vec()).collect()
    };
    let every = crate::triangulate(vertices, &all()).unwrap();
    let every: std::collections::BTreeSet<_> = every.retained().map(labels).collect();
    let found = report.retained().next().unwrap();
    assert!(every.contains(&labels(found)), "{found:?}");
    let geometry = report.geometry.as_ref().unwrap();
    for simplex in found.simplices() {
        for (&label, row) in simplex.points().iter().zip(simplex.coordinates()) {
            assert_eq!(geometry.points().iter_rows().nth(label as usize), Some(row));
        }
    }
}

/// `settings` for small candidate sets first and, because of the limit, which
/// is never reached, without the direct searches for flag triangulations.
fn small_sets(settings: Settings) -> Settings {
    settings
        .with_mode(Mode::Auto)
        .with_max_solutions(std::num::NonZeroU64::new(1 << 40))
}

#[test]
fn regular_triangulations_from_fronts_need_not_be_flag() {
    let _ladder = instrument::ladder(false, 4);
    let _turns = instrument::turns(Duration::from_secs(60));
    // One point inside: the only triangulation is regular but not flag.
    let vertices = Matrix::new(2, vec![1, 0, 0, 1, -1, -1]).unwrap();
    for (flag, outcome) in [(false, Outcome::Found), (true, Outcome::Complete)] {
        for regular in [false, true] {
            let settings = Settings::default().with_regular(regular).with_flag(flag);
            let report = Search::new(&vertices, &settings).run().unwrap();
            assert_eq!(report.outcome, outcome, "{settings:?}");
        }
    }
}

#[test]
fn small_sets_agree_with_complete_searches() {
    let _ladder = instrument::ladder(false, 0);
    // A lower-dimensional triangle, and the empty Reeve tetrahedron without
    // unimodular simplices.
    let tilted = Matrix::new(3, vec![3, 0, 0, 0, 3, 0, 0, 0, 3]).unwrap();
    let reeve = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]).unwrap();
    // Has unimodular simplices but no unimodular triangulation: a Reeve
    // tetrahedron with a unit simplex on one facet.
    let mixed = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2, 0, 0, -1]).unwrap();
    for vertices in [
        families::hypercube(3).unwrap(),
        families::scaled_simplex(2, 3).unwrap(),
        families::cross_polytope(3).unwrap(),
        tilted,
        reeve,
        mixed,
    ] {
        for mode in MODES {
            for (regular, flag) in [(false, false), (true, false), (false, true), (true, true)] {
                let plain = Settings::default()
                    .with_mode(mode)
                    .with_regular(regular)
                    .with_flag(flag);
                let expected = Search::new(&vertices, &plain).run().unwrap();
                let report = Search::new(&vertices, &small_sets(plain))
                    .retain(Retain::First)
                    .run()
                    .unwrap();
                assert_eq!(report.outcome, expected.outcome, "{plain:?}");
                let geometry = report.geometry.as_ref().unwrap();
                if report.outcome == Outcome::Found {
                    assert_known(&report, &vertices);
                } else {
                    assert_eq!(report.outcome, Outcome::Complete);
                    assert!(geometry.has_all_simplices());
                    assert_eq!(report.counts, expected.counts);
                }
            }
        }
    }
}

#[test]
fn small_sets_keep_existence_with_every_constraint() {
    let _ladder = instrument::ladder(false, 0);
    // Each option builds clauses from the candidate simplices.
    let reeve = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]).unwrap();
    let mixed = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2, 0, 0, -1]).unwrap();
    let tetrahedron = families::scaled_simplex(3, 3).unwrap();
    let plain = Settings::default();
    for vertices in [
        families::hypercube(3).unwrap(),
        families::scaled_simplex(2, 5).unwrap(),
        tetrahedron.clone(),
        families::cross_polytope(4).unwrap(),
        reeve,
        mixed,
    ] {
        for settings in [
            plain.with_flag_sat(true),
            plain.with_flag(true),
            plain.with_regular(true).with_flag(true),
            plain.with_regular(true).with_flag_sat(true),
        ] {
            if !settings.flag_sat && vertices == tetrahedron {
                continue; // too many triangulations to test one by one
            }
            let settings = settings.with_mode(Mode::Compact);
            let expected = Search::new(&vertices, &settings).run().unwrap();
            let short = small_sets(settings);
            let report = Search::new(&vertices, &short).run().unwrap();
            assert_eq!(report.outcome, expected.outcome, "{settings:?}");
        }
    }
}

/// The empty simplex of dimension 3 and volume `q`, alone and
/// with a unit simplex on one facet, and the first one in a space of
/// dimension 5.
fn without_decomposition(q: i64) -> [Matrix; 3] {
    let alone = vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, q];
    let mixed = [&alone[..], &[0, 0, -1]].concat();
    let embedded = alone
        .chunks(3)
        .flat_map(|x| [x[0] + 2, x[1] - x[2], 7, x[2] + 3 * x[0], x[0] + x[1]])
        .collect();
    [(3, alone), (3, mixed), (5, embedded)].map(|(d, values)| Matrix::new(d, values).unwrap())
}

#[test]
fn a_point_that_is_no_sum_settles_every_unimodular_search() {
    for vertices in without_decomposition(3) {
        for goal in [Goal::First, Goal::All] {
            for (regular, flag, flag_sat) in [
                (false, false, false),
                (true, false, false),
                (false, true, false),
                (true, true, false),
                (false, false, true),
                (true, false, true),
            ] {
                let settings = Settings::default()
                    .with_goal(goal)
                    .with_regular(regular)
                    .with_flag(flag)
                    .with_flag_sat(flag_sat);
                let listed = std::cell::Cell::new(false);
                let report = Search::new(&vertices, &settings)
                    .retain(Retain::First)
                    .progress(|event| {
                        listed.set(listed.get() || matches!(event, Progress::Simplices { .. }));
                    })
                    .run()
                    .unwrap();
                assert!(!listed.get(), "{settings:?}");
                assert_eq!(report.outcome, Outcome::Complete);
                let geometry = report.geometry.unwrap();
                assert!(!geometry.has_all_simplices());
                assert_eq!(geometry.points().columns(), vertices.columns());
                let compact = settings.with_mode(Mode::Compact);
                let complete = Search::new(&vertices, &compact).run().unwrap();
                assert_eq!(report.outcome, complete.outcome);
                assert_eq!(report.counts, complete.counts);
            }
        }
        // Not where other simplices are allowed, nor for a complete geometry.
        let other = Settings::default().with_simplices(Simplices::Nondegenerate);
        let report = Search::new(&vertices, &other).run().unwrap();
        assert_eq!(report.outcome, Outcome::Found);
        let settings = Settings::default().with_goal(Goal::All);
        let report = Search::new(&vertices, &settings).keep_geometry().run();
        let report = report.unwrap();
        assert_eq!(report.outcome, Outcome::Complete);
        assert!(report.geometry.unwrap().has_all_simplices());
    }
}

#[test]
fn polytopes_whose_points_are_sums_are_left_to_the_search() {
    // W. Bruns and J. Gubeladze, "Normality and covering properties of affine
    // semigroups" (1999): ten points of dimension 5.
    let points = [
        [0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
        [1, 0, 2, 1, 1],
        [1, 2, 0, 2, 1],
        [1, 1, 2, 0, 2],
        [1, 1, 1, 2, 0],
        [1, 2, 1, 1, 2],
    ];
    let vertices = Matrix::new(5, points.concat()).unwrap();
    for goal in [Goal::First, Goal::All] {
        let settings = Settings::default().with_goal(goal);
        let report = Search::new(&vertices, &settings).retain(Retain::All).run();
        let report = report.unwrap();
        assert_eq!(report.outcome, Outcome::Complete);
        assert_eq!(report.counts.triangulations, 0);
        assert!(report.geometry.unwrap().has_all_simplices());
    }
}

#[test]
fn settled_searches_agree_with_complete_ones() {
    // Pseudorandom 0/1/2 polytopes; both answers must occur.
    let mut state = 1u64;
    let mut below = |k: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        i64::try_from((state >> 33) % k).unwrap()
    };
    let mut answers = [0, 0];
    for round in 0..200 {
        let d = 3 + round % 3;
        let top = if d == 5 { 2 } else { 3 };
        let values = (0..d * (d + 2)).map(|_| below(top)).collect();
        let vertices = Matrix::new(d, values).unwrap();
        let compact = Settings::default().with_mode(Mode::Compact);
        let Ok(expected) = Search::new(&vertices, &compact).run() else {
            continue; // a single point
        };
        let report = Search::new(&vertices, &Settings::default()).run().unwrap();
        assert_eq!(report.outcome, expected.outcome, "{vertices:?}");
        answers[usize::from(report.outcome == Outcome::Found)] += 1;
    }
    assert!(answers.iter().all(|&n| n > 20), "{answers:?}");
}

#[test]
fn a_stopped_search_is_not_settled() {
    let [vertices, ..] = without_decomposition(3);
    let token = StopToken::new();
    token.stop();
    for goal in [Goal::First, Goal::All] {
        let settings = Settings::default().with_goal(goal);
        let search = Search::new(&vertices, &settings).stop_token(&token);
        assert_eq!(search.run().unwrap().outcome, Outcome::Stopped);
    }
}

#[test]
fn unimodular_facet_normals_give_a_triangulation_without_fronts() {
    // The order polytope of seven elements with four relations, in sheared
    // coordinates.
    let _ladder = instrument::ladder(false, 0);
    let relations = [(0, 1), (0, 2), (3, 4), (5, 6)];
    let values = (0..128u32)
        .filter(|set| relations.iter().all(|&(a, b)| set >> a & 1 <= set >> b & 1))
        .flat_map(|set| {
            let x = [0, 1, 2, 3, 4, 5, 6].map(|i| i64::from(set >> i & 1));
            [
                x[0] + 2 * x[6],
                x[1] - x[0],
                x[2],
                x[3] + x[1],
                x[4],
                x[5] - x[3],
                x[6],
            ]
        })
        .collect();
    let vertices = Matrix::new(7, values).unwrap();
    for regular in [false, true] {
        let settings = Settings::default().with_regular(regular);
        let search = Search::new(&vertices, &settings).retain(Retain::First);
        let report = search.run().unwrap();
        assert_eq!(report.outcome, Outcome::Found);
        assert_eq!(report.counts.regular, regular.then_some(1));
        assert!(report.heights.is_some());
        let geometry = report.geometry.as_ref().unwrap();
        let (points, facets) = (geometry.projected_points(), geometry.hull_facets());
        let triangulation = report.retained().next().unwrap();
        let labels: Vec<u32> = triangulation
            .simplices()
            .flat_map(|simplex| simplex.points().to_vec())
            .collect();
        assert!(unitrisat_core::front::is_triangulation(points, facets, &labels).unwrap());
        assert!(triangulation.is_regular().unwrap());
        // The linear extensions of the order.
        assert_eq!(triangulation.simplices().count(), 420);
    }
}

#[test]
fn small_sets_grow_past_sets_without_target() {
    let _ladder = instrument::ladder(false, 0);
    // The first set for the cube of side 4 has edges and face diagonals of
    // unit cubes only, and no unimodular triangulation of a cube uses just
    // these: the next one is needed.
    let unit = families::hypercube(3).unwrap();
    let cube = Matrix::new(3, unit.values().iter().map(|x| 4 * x).collect()).unwrap();
    let events = std::cell::RefCell::new((Vec::new(), 0));
    let settings = small_sets(Settings::default());
    let report = Search::new(&cube, &settings)
        .progress(|event| match event {
            Progress::Simplices { count } => events.borrow_mut().0.push(count),
            Progress::Solving => events.borrow_mut().1 += 1,
            _ => {}
        })
        .retain(Retain::First)
        .run()
        .unwrap();
    let (sets, solved) = events.into_inner();
    assert_eq!(report.outcome, Outcome::Found);
    assert!(sets.len() > 1, "{sets:?}");
    assert_eq!(sets.len(), solved);
    assert!(sets.windows(2).all(|w| w[0] < w[1]), "{sets:?}");
    assert_eq!(report.triangulations[0].len(), 6 * 4 * 4 * 4);
    let geometry = report.geometry.as_ref().unwrap();
    assert_eq!(sets.last(), Some(&geometry.simplex_count()));
    assert!(!geometry.has_all_simplices());
    // The restricted geometry cannot serve another search.
    let error = Search::on(geometry, &settings).run().unwrap_err();
    assert_eq!(error.settings(), Some(&SettingsError::PartialGeometry));
    // A complete one is searched as it is.
    let geometry = Geometry::new(&unit, Simplices::Unimodular).unwrap();
    assert!(geometry.has_all_simplices());
    let report = Search::on(&geometry, &settings).run().unwrap();
    assert_eq!(report.outcome, Outcome::Found);
}

#[test]
fn a_search_stops_between_and_in_candidate_sets() {
    let _ladder = instrument::ladder(false, 1);
    let vertices = families::scaled_simplex(3, 3).unwrap();
    let settings = small_sets(Settings::default());
    let timed = settings.with_timeout(Some(Duration::ZERO));
    let report = Search::new(&vertices, &timed)
        .keep_last_geometry()
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::TimedOut);
    let geometry = report.geometry.unwrap();
    assert_eq!(
        (geometry.points().rows(), geometry.simplex_count()),
        (20, 0)
    );
    assert!(!geometry.has_all_simplices());
    // Stopped once the points, or the first candidates, are known.
    for at_points in [true, false] {
        let token = StopToken::new();
        let report = Search::new(&vertices, &settings)
            .stop_token(&token)
            .progress(|event| match event {
                Progress::Points { .. } if at_points => token.stop(),
                Progress::Simplices { .. } => {
                    assert!(!at_points, "the generator was stopped");
                    token.stop();
                }
                Progress::Solving => panic!("stopped before solving"),
                _ => {}
            })
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::Stopped);
        assert_eq!(report.counts.triangulations, 0);
    }
}

#[test]
fn large_formulas_of_default_searches_choose_their_solver() {
    use unitrisat_core::solve::Backend;
    let plain = Settings::default();
    let regular = plain.with_regular(true);
    let kissat = plain.with_solver(Solver::Kissat).validate().is_ok();
    assert_eq!(kissat, !cfg!(any(windows, target_os = "emscripten")));
    let large = LARGE_FORMULA;
    assert!(matches!(backend(&plain, large), Backend::Kissat) == kissat);
    assert!(matches!(backend(&plain, large), Backend::PicoSat) != kissat);
    assert!(matches!(backend(&regular, large), Backend::Cadical));
    assert!(matches!(backend(&regular, CADICAL_MOST), Backend::Cadical));
    // CaDiCaL needs more memory, Kissat does not.
    let huge = CADICAL_MOST + 1;
    assert!(matches!(backend(&regular, huge), Backend::PicoSat));
    assert!(matches!(backend(&plain, huge), Backend::Kissat) == kissat);
    // The triangulations that CaDiCaL finds matter at every size.
    assert!(matches!(backend(&regular, 0), Backend::Cadical));
    assert!(matches!(backend(&plain, large - 1), Backend::PicoSat));
    // Named solvers and all other searches keep the setting.
    for settings in [plain, regular] {
        for others in [
            settings.with_mode(Mode::Compact),
            settings.with_goal(Goal::All),
            settings.with_simplices(Simplices::Nondegenerate),
            settings.with_flag(true),
            settings.with_flag_sat(true),
        ] {
            assert!(matches!(backend(&others, large), Backend::PicoSat));
        }
        let cadical = settings.with_solver(Solver::Cadical);
        assert!(matches!(backend(&cadical, large), Backend::Cadical));
    }
    let named = [
        (Solver::PicoSat, Backend::PicoSat),
        (Solver::Cadical, Backend::Cadical),
        (Solver::Kissat, Backend::Kissat),
    ];
    for (solver, expected) in named {
        for clauses in [0, large, huge] {
            assert_eq!(backend(&plain.with_solver(solver), clauses), expected);
        }
    }
    let picosat = regular.with_solver(Solver::PicoSat);
    assert_eq!(backend(&picosat, large), Backend::PicoSat);
}

/// Inputs for searches with the default settings: with and without
/// unimodular triangulation, with and without unimodular corner, and a
/// lower-dimensional one.
fn ladder_inputs() -> Vec<Matrix> {
    let reeve = vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2];
    let mixed = [&reeve[..], &[0, 0, -1]].concat();
    vec![
        families::hypercube(3).unwrap(),
        families::scaled_simplex(2, 2).unwrap(),
        families::scaled_simplex(3, 2).unwrap(),
        families::cross_polytope(3).unwrap(),
        Matrix::new(3, vec![3, 0, 0, 0, 3, 0, 0, 0, 3]).unwrap(),
        Matrix::new(3, reeve).unwrap(),
        Matrix::new(3, mixed).unwrap(),
    ]
}

#[test]
fn default_searches_with_fronts_agree_with_complete_ones() {
    let mut direct = 0;
    for vertices in ladder_inputs() {
        let plain = Settings::default();
        for settings in [
            plain,
            plain.with_regular(true),
            plain.with_flag(true),
            plain.with_regular(true).with_flag(true),
            plain.with_flag_sat(true),
            plain.with_regular(true).with_flag_sat(true),
        ] {
            let expected = Search::new(&vertices, &settings.with_mode(Mode::Compact))
                .run()
                .unwrap();
            let visited = AtomicUsize::new(0);
            let report = {
                let _ladder = instrument::ladder(false, 4);
                Search::new(&vertices, &settings)
                    .retain(Retain::First)
                    .for_each_target(|c| {
                        visited.fetch_add(1, Ordering::SeqCst);
                        assert!(c.regular() != Some(false) && c.flag() != Some(false));
                        ControlFlow::Continue(())
                    })
                    .run()
                    .unwrap()
            };
            assert_eq!(report.outcome, expected.outcome, "{settings:?}");
            let geometry = report.geometry.as_ref().unwrap();
            if report.outcome == Outcome::Complete {
                // The search for flag targets needs no simplices to refute them.
                let flag = settings.flag || settings.flag_sat;
                assert!(geometry.has_all_simplices() || flag && geometry.simplex_count() == 0);
                assert!(report.heights.is_none());
                assert_eq!(visited.into_inner(), 0);
                continue;
            }
            assert_eq!(visited.into_inner(), 1);
            assert_known(&report, &vertices);
            let t = report.retained().next().unwrap();
            if settings.regular {
                assert!(t.is_regular().unwrap());
            }
            if settings.flag || settings.flag_sat {
                assert!(t.is_flag().unwrap());
            }
            if let Some(heights) = &report.heights {
                direct += 1;
                // The geometry is the triangulation.
                assert_eq!(t.simplices().len(), geometry.simplex_count());
                assert_eq!(heights.len(), geometry.points().rows());
                assert!(induces_lower_hull(&t, heights));
                assert!(t.is_regular().unwrap());
            }
        }
    }
    // Five of the seven inputs have triangulations.
    assert!(direct >= 25, "{direct}");
}

#[test]
fn only_automatic_searches_use_small_sets() {
    let vertices = families::scaled_simplex(2, 8).unwrap();
    let all = Geometry::new(&vertices, Simplices::Unimodular)
        .unwrap()
        .simplex_count();
    let auto = Settings::default();
    let complete = |settings: &Settings| {
        let report = Search::new(&vertices, settings)
            .retain(Retain::First)
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::Found);
        let geometry = report.geometry.unwrap();
        assert_eq!(
            geometry.has_all_simplices(),
            geometry.simplex_count() == all
        );
        assert!(!geometry.has_all_simplices() || report.heights.is_none());
        geometry.has_all_simplices()
    };
    assert!(!complete(&auto));
    for mode in MODES {
        assert!(complete(&auto.with_mode(mode)));
    }
    // A kept geometry is complete, and every candidate is met once.
    let kept = Search::new(&vertices, &auto).keep_geometry().run().unwrap();
    assert!(kept.geometry.unwrap().has_all_simplices());
    let visited = Search::new(&vertices, &auto)
        .retain(Retain::First)
        .for_each_candidate(|_| ControlFlow::Continue(()))
        .run()
        .unwrap();
    assert!(visited.geometry.unwrap().has_all_simplices());
    let kept = Search::new(&vertices, &auto)
        .keep_last_geometry()
        .run()
        .unwrap();
    assert!(!kept.geometry.unwrap().has_all_simplices());
}

#[test]
fn a_front_reports_and_counts_like_any_candidate_set() {
    let vertices = families::scaled_simplex(3, 4).unwrap();
    let settings = Settings::default()
        .with_regular(true)
        .with_max_solutions(std::num::NonZeroU64::new(1));
    let mut events = Vec::new();
    let report = Search::new(&vertices, &settings)
        .progress(|event| {
            if !matches!(event, Progress::Classification { .. }) {
                events.push(event);
            }
        })
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Found);
    let expected = Counts {
        triangulations: 1,
        regular: Some(1),
        regularity_tests: Some(1),
        ..Counts::default()
    };
    assert_eq!(report.counts, expected);
    assert!(report.heights.is_some() && report.geometry.is_none());
    assert!(
        matches!(
            events.as_slice(),
            [
                Progress::Points { count: 35 },
                Progress::Simplices { count: 64 },
                Progress::Finished { .. },
            ]
        ),
        "{events:?}"
    );
    // Equal searches give equal triangulations.
    let run = || {
        Search::new(&vertices, &Settings::default())
            .retain(Retain::First)
            .run()
            .unwrap()
    };
    let (a, b) = (run(), run());
    let labels = |r: &Report| r.geometry.as_ref().unwrap().labels().to_vec();
    assert_eq!(labels(&a), labels(&b));
    assert_eq!(a.heights, b.heights);
}

/// No solver runs after a front, but who sees the triangulation must see the
/// same as after a solver, faces included.
#[test]
fn a_front_shows_a_complete_geometry() {
    let vertices = families::scaled_simplex(3, 4).unwrap();
    for (regular, go_on) in [(false, true), (true, true), (true, false)] {
        let settings = Settings::default().with_regular(regular);
        let visits = std::sync::atomic::AtomicUsize::new(0);
        let report = Search::new(&vertices, &settings)
            .retain(Retain::First)
            .for_each_target(|candidate| {
                visits.fetch_add(1, Ordering::SeqCst);
                assert!(candidate.is_target());
                assert_eq!(candidate.regular(), regular.then_some(true));
                assert!(candidate.triangulation().is_regular().unwrap());
                assert_eq!(candidate.triangulation().simplices().len(), 64);
                if go_on {
                    ControlFlow::Continue(())
                } else {
                    ControlFlow::Break(())
                }
            })
            .run()
            .unwrap();
        assert!(report.heights.is_some(), "found by a front");
        assert_eq!(report.outcome, Outcome::Found);
        assert_eq!(visits.into_inner(), 1);
        let t = report.retained().next().unwrap();
        assert!(t.regularity_witness().unwrap().is_some());
        let geometry = report.geometry.as_ref().unwrap();
        let direct = unitrisat_core::lattice::faces(
            geometry.projected_points(),
            geometry.hull_facets(),
            geometry.labels(),
        )
        .unwrap();
        assert!(*geometry.faces() == direct);
        // It lacks the other simplices, so it is still no input for a search.
        assert!(!geometry.has_all_simplices());
        assert!(Search::on(geometry, &settings).run().is_err());
    }
}

#[test]
fn listing_all_simplices_can_be_interrupted() {
    let vertices = families::scaled_simplex(3, 3).unwrap();
    for mode in MODES {
        let token = StopToken::new();
        let report = Search::new(&vertices, &Settings::default().with_mode(mode))
            .stop_token(&token)
            .keep_geometry()
            .progress(|event| match event {
                Progress::Points { .. } => token.stop(),
                Progress::Finished { .. } => {}
                event => panic!("{event:?} after the stop"),
            })
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::Stopped);
        let geometry = report.geometry.unwrap();
        assert_eq!(
            (geometry.points().rows(), geometry.simplex_count()),
            (20, 0)
        );
        assert!(!geometry.has_all_simplices());
    }
}

#[test]
fn compact_mode_takes_segments() {
    // The segment from 2 to 7 in a line of the plane.
    let segment = Matrix::new(2, vec![2, 1, 7, 1]).unwrap();
    let compact = Settings::default().with_mode(Mode::Compact);
    for settings in [
        compact,
        compact.with_regular(true),
        compact.with_goal(Goal::All),
        Settings::default(),
        Settings::default().with_regular(true).with_flag(true),
    ] {
        let report = Search::new(&segment, &settings)
            .retain(Retain::First)
            .run()
            .unwrap();
        let first = settings.goal == Goal::First;
        let outcome = if first {
            Outcome::Found
        } else {
            Outcome::Complete
        };
        assert_eq!(report.outcome, outcome);
        assert_eq!(report.counts.triangulations, 1);
        assert_eq!(report.triangulations[0].len(), 5);
    }
}

#[test]
fn a_timeout_ends_the_listing_of_lattice_points() {
    // A thin tetrahedron: 3 * 10^10 lines of its bounding box hold 10 lattice
    // points, so listing them would take minutes.
    let thin = Matrix::new(3, vec![0, 0, 0, 2, 30_037_000_500, 0, 0, 2, 0, 0, 0, 2]).unwrap();
    for settings in [Settings::default(), all()] {
        let settings = settings.with_timeout(Some(Duration::from_millis(50)));
        let report = Search::new(&thin, &settings).run().unwrap();
        assert_eq!(report.outcome, Outcome::TimedOut);
        assert_eq!(report.counts.triangulations, 0);
        assert!(report.geometry.is_none());
        assert!(
            report.elapsed < Duration::from_secs(20),
            "{:?}",
            report.elapsed
        );
    }
}
