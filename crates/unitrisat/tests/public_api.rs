//! Public API integration coverage: only items a downstream crate can name.
#![allow(clippy::disallowed_macros, reason = "integration tests assert results")]

use std::{num::NonZeroU64, ops::ControlFlow, sync::Mutex};
use unitrisat::{
    ErrorKind, Geometry, Goal, Matrix, Outcome, Retain, Search, Settings, Simplices, StopToken,
    triangulate,
};

fn square() -> Matrix {
    Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1]).unwrap()
}

#[test]
fn arbitrary_square_returns_geometry_and_obeys_caps() {
    let settings = Settings::default().with_goal(Goal::All);
    let result = triangulate(&square(), &settings).unwrap();
    assert_eq!(result.counts.triangulations, 2);
    assert_eq!(result.outcome, Outcome::Complete);
    assert!(result.outcome.is_exhaustive());
    assert_eq!(result.triangulations.len(), 2);
    let geometry = result.geometry.as_ref().unwrap();
    assert_eq!(geometry.points().columns(), 2);
    assert!(result.retained().all(|t| t.simplices().len() == 2));
    let capped = triangulate(&square(), &settings.with_max_solutions(NonZeroU64::new(1))).unwrap();
    assert_eq!(capped.outcome, Outcome::Capped);
    assert!(capped.outcome.is_lower_bound());
    assert_eq!(capped.counts.triangulations, 1);
    assert_eq!(capped.triangulations.len(), 1);
}

#[test]
fn visitors_streams_and_geometry_reuse() {
    let geometry = Geometry::new(&square(), Simplices::Unimodular).unwrap();
    let settings = Settings::default()
        .with_goal(Goal::All)
        .with_regular(true)
        .with_flag(true);
    let lines = Mutex::new(Vec::new());
    let report = Search::on(&geometry, &settings)
        .for_each_target(|candidate| {
            assert_eq!(candidate.quadratic(), Some(true));
            let t = candidate.triangulation();
            let line: Vec<Vec<&[i64]>> = t.simplices().map(|s| s.coordinates().collect()).collect();
            lines.lock().unwrap().push(format!("{line:?}"));
            ControlFlow::Continue(())
        })
        .run()
        .unwrap();
    assert_eq!(report.counts.quadratic, Some(2));
    assert_eq!(lines.into_inner().unwrap().len(), 2);
    assert!(report.geometry.is_none());
}

#[test]
fn stopping_and_errors_are_public() {
    let token = StopToken::new();
    token.stop();
    let report = Search::new(&square(), &Settings::default())
        .stop_token(&token)
        .run()
        .unwrap();
    assert_eq!(report.outcome, Outcome::Stopped);
    let error = Search::new(&square(), &Settings::default().with_regular_learn(true))
        .run()
        .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Settings);
    assert!(error.settings().is_some());
    let retained = Search::new(&square(), &Settings::default())
        .retain(Retain::First)
        .run()
        .unwrap();
    let t = retained.retained().next().unwrap();
    assert!(t.is_regular().unwrap());
    assert!(t.regularity_witness().unwrap().is_some());
}
