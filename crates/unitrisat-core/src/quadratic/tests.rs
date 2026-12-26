use super::*;
use crate::cnf::compact;
use crate::enumerate::{self, Goal, Keep, Options, Outcome};
use crate::families::scaled_simplex;
use crate::hull::facets;
use crate::lattice::{Restriction, faces, lattice_points, simplices};
use crate::solve::Backend;
use std::{collections::BTreeSet, sync::Mutex};

#[derive(Debug, thiserror::Error)]
#[error("stub failure")]
struct StubError;

/// A stand-in for the regularity test: the listed triangulations are
/// regular (all of them if `None`). Records every call.
struct Stub {
    regular: Option<BTreeSet<Vec<u32>>>,
    calls: Mutex<Vec<Vec<u32>>>,
    fail: bool,
}

impl Stub {
    fn new(regular: Option<&[&[u32]]>) -> Self {
        Self {
            regular: regular.map(|r| r.iter().map(|t| t.to_vec()).collect()),
            calls: Mutex::default(),
            fail: false,
        }
    }

    fn calls(&self) -> usize {
        self.calls.lock().unwrap().len()
    }
}

impl Classify for Stub {
    type Error = StubError;

    fn is_target(&self, simplices: &[u32]) -> Result<bool, StubError> {
        self.calls.lock().unwrap().push(simplices.to_vec());
        if self.fail {
            return Err(StubError);
        }
        Ok(self.regular.as_ref().is_none_or(|r| r.contains(simplices)))
    }
}

/// Edges `0: {0, 1}`, `1: {0, 2}`, `2: {1, 2}`, `3: {2, 3}`: the
/// "triangulations" `[0, 1, 2]` and `[0, 1, 2, 3]` contain a triangle's
/// boundary and are not flag; the others are.
const EDGES: [u32; 8] = [0, 1, 0, 2, 1, 2, 2, 3];
const NOT_FLAG_A: &[u32] = &[0, 1, 2];
const NOT_FLAG_B: &[u32] = &[0, 1, 2, 3];
const NOT_FLAG_C: &[u32] = &[0, 1, 2]; // the same set, seen again
const FLAG_A: &[u32] = &[0, 1];
const FLAG_B: &[u32] = &[1, 2, 3];
const FLAG_C: &[u32] = &[3];

/// The classification of a candidate with known flagness and regularity.
fn facts(target: bool, regular: Option<bool>, flag: bool) -> Classification {
    Classification {
        target,
        regular,
        flag: Some(flag),
    }
}

fn flag() -> Flag<'static> {
    Flag::new(&EDGES, 2, 4).unwrap()
}

#[test]
fn edge_fixture_flagness() {
    let f = flag();
    for t in [NOT_FLAG_A, NOT_FLAG_B, NOT_FLAG_C] {
        assert!(!f.is_flag(t).unwrap());
    }
    for t in [FLAG_A, FLAG_B, FLAG_C] {
        assert!(f.is_flag(t).unwrap());
    }
}

#[test]
fn regularity_is_tested_only_where_it_matters() {
    let stub = Stub::new(Some(&[NOT_FLAG_B, FLAG_B]));
    let q = Quadratic::new(flag(), &stub);
    // Non-flag, not regular: tested, RUT still open.
    assert!(!q.is_target(NOT_FLAG_A).unwrap());
    // Non-flag, regular: tested; RUT decided.
    assert!(!q.is_target(NOT_FLAG_B).unwrap());
    assert_eq!(stub.calls(), 2);
    // Non-flag after RUT is decided: no test.
    assert!(!q.is_target(NOT_FLAG_C).unwrap());
    assert_eq!(stub.calls(), 2);
    // Flag triangulations are always tested; only regular ones are targets.
    assert!(!q.is_target(FLAG_A).unwrap());
    assert!(q.is_target(FLAG_B).unwrap());
    assert_eq!(stub.calls(), 4);
    assert_eq!(
        q.counts(),
        Counts {
            flag: 2,
            regular: 2,
            quadratic: 1,
            tests: 4,
        }
    );
}

#[test]
fn failures_are_reported() {
    let mut stub = Stub::new(None);
    stub.fail = true;
    let q = Quadratic::new(flag(), &stub);
    assert!(matches!(
        q.is_target(FLAG_A),
        Err(QuadraticError::Regular(StubError))
    ));
    assert!(matches!(
        q.is_target(&[4]),
        Err(QuadraticError::Flag(FlagError::UnknownSimplex(4)))
    ));
}

#[test]
fn as_an_enumeration_hook() {
    let vertices = scaled_simplex(3, 2).unwrap();
    let hull = facets(&vertices).unwrap();
    let points = lattice_points(&vertices, &hull).unwrap();
    let labels = simplices(&points, Restriction::Unimodular).unwrap();
    let faces = faces(&points, &hull, &labels).unwrap();
    let central = crate::lattice::central(&points, &labels, &faces).unwrap();
    let cnf = compact(labels.len() / 4, &faces, &central).unwrap();
    let flag = Flag::new(&labels, 4, points.rows()).unwrap();
    let options = Options {
        backend: Backend::PicoSat,
        goal: Goal::All,
        keep: Keep::All,
        max_solutions: None,
        deadline: None,
        cancel: None,
    };
    let flags = enumerate::serial(&cnf, &options, &flag).unwrap();
    assert_eq!(flags.found, 192);
    // Every triangulation regular: the quadratic ones are the flag ones.
    let all = Stub::new(None);
    let q = Quadratic::new(flag, &all);
    let result = enumerate::serial(&cnf, &options, &q).unwrap();
    assert_eq!(result.outcome, Outcome::Complete);
    assert_eq!(result.triangulations, flags.triangulations);
    let counts = q.counts();
    assert_eq!(
        (counts.flag, counts.quadratic),
        (flags.targets, flags.targets)
    );
    assert!(counts.regular >= counts.quadratic && counts.regular <= counts.quadratic + 1);
    // Besides the flag ones, only a non-flag triangulation seen before the
    // first regular one was tested.
    assert_eq!(
        counts.tests,
        counts.flag + (counts.regular - counts.quadratic)
    );
    // Only the first flag triangulation regular, split over threads.
    let first = flags.triangulations[0].clone();
    let one = Stub::new(Some(&[&first]));
    let q = Quadratic::new(flag, &one);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let split = pool
        .install(|| {
            enumerate::split(
                rayon::current_num_threads(),
                &cnf,
                central.simplices(),
                &Options {
                    keep: Keep::None,
                    ..options
                },
                &q,
            )
        })
        .unwrap();
    assert_eq!((split.found, split.targets), (192, 1));
    let counts = q.counts();
    assert_eq!(
        (counts.flag, counts.regular, counts.quadratic),
        (flags.targets, 1, 1)
    );
    // Every flag triangulation was tested, and the others at most until the
    // regular one was seen.
    assert!(counts.tests >= flags.targets && counts.tests <= split.found);
}

#[test]
fn flag_only_rejects_nonflags_without_a_test() {
    let regular = Stub::new(Some(&[FLAG_C]));
    let q = Quadratic::new(flag(), &regular).with_flag_only(true);
    for nonflag in [NOT_FLAG_A, NOT_FLAG_B, NOT_FLAG_C] {
        assert_eq!(q.classify(nonflag).unwrap(), facts(false, None, false));
    }
    assert_eq!(regular.calls(), 0);
    assert_eq!(q.counts(), Counts::default());
    let nonregular = q.classify(FLAG_A).unwrap();
    assert!(!nonregular.target);
    assert_eq!(q.classify(NOT_FLAG_B).unwrap(), facts(false, None, false));
    assert_eq!(regular.calls(), 1);
    assert!(q.classify(FLAG_C).unwrap().target);
    assert_eq!(
        q.counts(),
        Counts {
            flag: 2,
            regular: 1,
            quadratic: 1,
            tests: 2,
        }
    );
    assert_eq!(regular.calls(), 2);
}
