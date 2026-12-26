use super::*;
use crate::{
    Matrix, Outcome, Retain, Search, Solver, StopToken, families, search::tests::instrument,
};
use std::num::NonZeroU64;

fn geometry(vertices: &Matrix) -> Geometry {
    Geometry::new(vertices, Simplices::Unimodular).unwrap()
}

fn free(interrupted: &dyn Fn() -> bool) -> Bounds<'_> {
    Bounds {
        deadline: None,
        interrupted,
        cancel: None,
    }
}

fn quadratic() -> Settings {
    Settings::default().with_regular(true).with_flag(true)
}

/// The bases of the Fano matroid, without the last coordinate.
fn fano() -> Matrix {
    let lines = [
        [0, 1, 2],
        [0, 3, 4],
        [0, 5, 6],
        [1, 3, 5],
        [1, 4, 6],
        [2, 3, 6],
        [2, 4, 5],
    ];
    let mut values = Vec::new();
    for c in 0..7 {
        for b in 0..c {
            for a in 0..b {
                if !lines.contains(&[a, b, c]) {
                    values.extend((0..6).map(|i| i64::from([a, b, c].contains(&i))));
                }
            }
        }
    }
    Matrix::new(6, values).unwrap()
}

#[test]
fn applies_only_where_the_targets_are_the_same() {
    let flag = Settings::default().with_flag(true);
    for settings in [
        flag,
        quadratic(),
        flag.with_flag_sat(true),
        Settings::default().with_flag_sat(true),
        Settings::default().with_flag_carrier(true),
        quadratic().with_regular_learn(true),
        quadratic().with_break_symmetries(true),
        flag.with_solver(Solver::Cadical),
        flag.with_timeout(Some(Duration::from_secs(1))),
    ] {
        assert!(applies(&settings), "{settings:?}");
    }
    let one = NonZeroU64::new(1);
    for settings in [
        Settings::default(),
        Settings::default().with_regular(true),
        quadratic().with_goal(Goal::All),
        quadratic().with_simplices(Simplices::Nondegenerate),
        quadratic().with_mode(Mode::Compact),
        quadratic().with_mode(Mode::Serial),
        quadratic().with_max_solutions(one),
        quadratic().with_max_regularity_tests(one),
    ] {
        assert!(!applies(&settings), "{settings:?}");
    }
}

#[test]
fn both_searches_agree_on_small_polytopes() {
    let triangle = Matrix::new(2, vec![0, 0, 2, 1, 1, 2]).unwrap();
    let reeve = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]).unwrap();
    let lopsided = Matrix::new(2, vec![0, 0, 3, 0, 1, 2, 0, 1]).unwrap();
    for (vertices, exists) in [
        (families::hypercube(3).unwrap(), true),
        (families::scaled_simplex(3, 2).unwrap(), true),
        (families::cross_polytope(3).unwrap(), true),
        (triangle, false),
        (reeve, false),
        // Without symmetries.
        (lopsided, true),
    ] {
        let geometry = geometry(&vertices);
        let stop = Arc::new(AtomicBool::new(false));
        for regular in [false, true] {
            // Neither one solver alone nor all together err.
            for alone in [None, Some(0), Some(1), Some(2)] {
                let mut arms = Arms::new(regular);
                assert_eq!(arms.arms.len(), if regular { 3 } else { 2 });
                if let Some(alone) = alone {
                    arms.arms = arms.arms.into_iter().skip(alone).take(1).collect();
                }
                let answer = loop {
                    match arms.turn(&geometry, &stop, None) {
                        Some(fibre::Answer::Unknown) => {}
                        answer => break answer,
                    }
                };
                match answer {
                    Some(answer) => {
                        assert_eq!(matches!(answer, fibre::Answer::Found(_)), exists);
                    }
                    // It was dropped as useless, or there was none.
                    None => assert!(alone.is_some_and(|alone| alone != 1)),
                }
            }
            match Direct::new(&geometry, regular).begin(free(&|| false)) {
                Answer::Found(found) => {
                    assert!(exists && !found.complete && found.heights.is_some());
                }
                Answer::None => assert!(!exists),
                Answer::Unknown => panic!("no answer"),
            }
        }
    }
}

#[test]
fn reports_describe_the_answer() {
    let _ladder = instrument::ladder(false, 0);
    let cube = families::hypercube(3).unwrap();
    let report = Search::new(&cube, &quadratic())
        .retain(Retain::First)
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Found);
    assert_eq!(report.counts.quadratic, Some(1));
    assert_eq!(report.heights.as_ref().map(crate::Heights::len), Some(8));
    let found = report.retained().next().unwrap();
    assert!(found.is_flag().unwrap() && found.is_regular().unwrap());

    let triangle = Matrix::new(2, vec![0, 0, 2, 1, 1, 2]).unwrap();
    let report = Search::new(&triangle, &quadratic())
        .retain(Retain::First)
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Complete);
    assert_eq!(report.counts.quadratic, Some(0));
    assert!(report.triangulations.is_empty() && report.heights.is_none());
    let geometry = report.geometry.unwrap();
    assert_eq!(geometry.points().rows(), 4);
    assert!(!geometry.has_all_simplices());

    // A visitor of all candidates still sees the one that is not flag.
    let short = quadratic().with_short_first(Some(true));
    let seen = std::sync::atomic::AtomicUsize::new(0);
    let report = Search::new(&triangle, &short)
        .for_each_candidate(|_| {
            seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            std::ops::ControlFlow::Continue(())
        })
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Complete);
    assert!(seen.into_inner() >= 1);
}

#[test]
fn a_stop_or_timeout_is_no_answer() {
    let _ladder = instrument::ladder(false, 0);
    let fano = fano();
    let token = StopToken::new();
    token.stop();
    let report = Search::new(&fano, &quadratic())
        .stop_token(&token)
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Stopped);
    let short = quadratic().with_timeout(Some(Duration::from_millis(1)));
    let report = Search::new(&fano, &short).run().unwrap();
    assert_eq!(report.outcome, Outcome::TimedOut);
}

#[test]
fn a_stop_interrupts_the_solvers() {
    let geometry = Geometry::without_candidates::<false>(
        &fano(),
        Simplices::Unimodular,
        &|| false,
        &mut |_| {},
    )
    .unwrap()
    .unwrap();
    let cancel = Cancel::new();
    let start = Instant::now();
    std::thread::scope(|scope| {
        scope.spawn(|| {
            std::thread::sleep(Duration::from_millis(1500));
            cancel.cancel();
        });
        let interrupted = || cancel.is_cancelled();
        let bounds = Bounds {
            cancel: Some(&cancel),
            ..free(&interrupted)
        };
        let answer = Direct::new(&geometry, true).begin(bounds);
        // A fast machine may be done before.
        assert!(!matches!(answer, Answer::Found(_)));
    });
    assert!(start.elapsed() < QUADRATIC_TIMES[1]);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "too slow without optimization")]
fn the_fano_polytope_has_flag_but_no_quadratic_triangulations() {
    // By J. A. De Loera, L. Ferroni, A. H. Morales and J. Rambau
    // (arXiv 2606.11014).
    let fano = fano();
    let report = Search::new(&fano, &quadratic()).run().unwrap();
    assert_eq!(report.outcome, Outcome::Complete);
    assert_eq!(report.counts.quadratic, Some(0));
    let flag = Settings::default().with_flag(true);
    let report = Search::new(&fano, &flag).run().unwrap();
    assert_eq!(report.outcome, Outcome::Found);
    assert_eq!(report.counts.flag, Some(1));
}

#[test]
fn turns_go_on_where_the_last_one_ended() {
    let geometry = Geometry::without_candidates::<false>(
        &fano(),
        Simplices::Unimodular,
        &|| false,
        &mut |_| {},
    )
    .unwrap()
    .unwrap();
    let mut direct = Direct::new(&geometry, true);
    assert_eq!(direct.ladder_time(), Some(LADDER_TIMES[0]));
    direct.ladder = Duration::from_millis(40);
    for _ in 0..2 {
        let start = Instant::now();
        let last = direct.ladder;
        assert!(matches!(direct.turn(free(&|| false)), Answer::Unknown));
        assert!(start.elapsed() >= last / 2);
        assert_eq!(direct.ladder_time(), Some(last * GROWTH));
        assert!(direct.arms.as_ref().is_some_and(|arms| !arms.is_empty()));
    }
    // Nothing is left to do for a polytope without unimodular triangulation
    // once every solver is gone.
    let reeve = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]).unwrap();
    let geometry = self::geometry(&reeve);
    let mut direct = Direct::new(&geometry, true);
    assert!(
        direct
            .heights(HEIGHTS_TIME, u64::MAX, free(&|| false))
            .is_none()
    );
    assert!(direct.heights.iter().all(heights::Session::is_over));
    assert!(direct.ladder_time().is_some());
    direct.arms = Some(Arms { arms: Vec::new() });
    assert_eq!(direct.ladder_time(), None);
}

#[test]
fn the_ladder_answers_in_interrupted_turns() {
    // No flag triangulation can come from the turns, only from the ladder.
    let _ladder = instrument::ladder(false, 0);
    let _turns = instrument::turns(Duration::from_millis(1));
    for (vertices, exists) in [
        (families::scaled_simplex(3, 3).unwrap(), true),
        (families::hypercube(4).unwrap(), true),
        (Matrix::new(2, vec![0, 0, 2, 1, 1, 2]).unwrap(), false),
    ] {
        for settings in [quadratic(), Settings::default().with_flag(true)] {
            let report = Search::new(&vertices, &settings)
                .retain(Retain::First)
                .run()
                .unwrap();
            assert_eq!(report.outcome == Outcome::Found, exists);
            assert_eq!(report.outcome == Outcome::Complete, !exists);
            assert_eq!(report.counts.flag, Some(u64::from(exists)));
            if exists {
                assert!(report.retained().next().unwrap().is_flag().unwrap());
            }
        }
    }
}

/// Every regularity test and pivot sees the deadline.
#[test]
fn a_timeout_ends_every_stage() {
    let cube = families::hypercube(5).unwrap();
    for settings in [
        Settings::default().with_regular(true).with_goal(Goal::All),
        quadratic().with_goal(Goal::All),
        quadratic().with_regular_learn(true).with_goal(Goal::All),
    ] {
        let limit = Duration::from_millis(300);
        let start = Instant::now();
        let report = Search::new(&cube, &settings.with_timeout(Some(limit)))
            .run()
            .unwrap();
        assert_eq!(report.outcome, Outcome::TimedOut);
        // Generous: tests share the machine and are not optimized.
        assert!(start.elapsed() < Duration::from_secs(60));
    }
}
