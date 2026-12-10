use super::*;
use crate::enumerate::tests::{BACKENDS, all, polytopes};
use crate::enumerate::{AnyTriangulation, Goal, Outcome, serial};
use crate::solve::Backend;
use std::num::NonZeroU64;
use std::sync::atomic::AtomicBool;

/// Starts pausing whenever a clause waits and blocks workers at four pairs.
fn eager() -> Tuning {
    Tuning {
        pause_threshold: 1,
        buffer_cap: 4,
        slice_initial: Duration::ZERO,
        slice_max: Duration::ZERO,
    }
}

/// Every triangulation is a target; the first check waits until the pair
/// search has long had time to offer its rows.
struct WaitFirst {
    waited: AtomicBool,
}

impl Classify for WaitFirst {
    type Error = std::convert::Infallible;

    fn is_target(&self, _: &[u32]) -> Result<bool, Self::Error> {
        if !self.waited.swap(true, Ordering::SeqCst) {
            std::thread::sleep(Duration::from_millis(40));
        }
        Ok(true)
    }
}

#[test]
fn staggered_pausing_keeps_the_enumeration_exact() {
    for (name, p, _) in polytopes() {
        let reference = serial(&p.full, &all(Backend::PicoSat), &AnyTriangulation).unwrap();
        for backend in BACKENDS {
            for threads in [1, 4] {
                let exchange = Exchange::new(eager());
                let hook = WaitFirst {
                    waited: AtomicBool::new(false),
                };
                let result = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap()
                    .install(|| {
                        run(
                            &p.reduced,
                            &p.points,
                            &p.labels,
                            &all(backend),
                            &hook,
                            &exchange,
                        )
                    })
                    .unwrap();
                let context = format!("{name} {backend:?} {threads}");
                assert_eq!(result, reference, "{context}");
                let state = exchange.lock();
                assert!(state.closed);
                assert!(state.injected <= p.full.len(), "{context}");
                if reference.found > 1 {
                    assert!(state.injected > 0, "{context}");
                }
            }
        }
    }
}

#[test]
fn the_exchange_pauses_blocks_and_closes_without_a_clause_budget() {
    let exchange = Exchange::new(eager());
    assert!(exchange.offer(&[(0, 1)]));
    assert!(!exchange.pause.load(Ordering::SeqCst));
    exchange.resume().unwrap();
    assert!(exchange.offer(&[(0, 2)]));
    assert!(exchange.pause.load(Ordering::SeqCst));
    exchange.suspend(true);
    assert_eq!(exchange.lock().pauses, 1);
    assert_eq!(exchange.take(), [(0, 1), (0, 2)]);
    exchange.resume().unwrap();
    assert!(!exchange.pause.load(Ordering::SeqCst));
    exchange.suspend(false);
    // Repeated batches never close the producer or discard pairs.
    for _ in 0..8 {
        std::thread::scope(|scope| {
            let worker = scope.spawn(|| exchange.offer(&[(1, 2), (1, 3), (1, 4), (1, 5)]));
            let deadline = Instant::now() + Duration::from_secs(5);
            while exchange.lock().pairs.len() < 4 && Instant::now() < deadline {
                std::thread::yield_now();
            }
            let full = exchange.lock().pairs.len() == 4;
            if !full {
                exchange.close();
            }
            assert!(full);
            assert!(!worker.is_finished());
            assert_eq!(exchange.take().len(), 4);
            assert!(worker.join().unwrap());
        });
    }
    assert!(!exchange.lock().closed);
    assert_eq!(exchange.lock().injected, 34);
    exchange.close();
    assert!(!exchange.offer(&[(2, 3)]));
    assert!(exchange.take().is_empty());
}

#[test]
fn only_actual_interruptions_raise_the_pause_bars_and_they_saturate() {
    let mut tuning = TUNING;
    tuning.pause_threshold = 1;
    let exchange = Exchange::new(tuning);
    for expected_ms in [500, 1_000, 2_000, 4_000, 8_000, 10_000, 10_000] {
        let threshold = exchange.lock().pause_threshold;
        assert_eq!(exchange.lock().slice, Duration::from_millis(expected_ms));
        exchange.resume().unwrap();
        assert!(exchange.offer(&[(0, 1)]));
        // Even a requested stop followed by SAT, and its batch drain, do not
        // count as an interruption or change the bars.
        exchange.pause.store(true, Ordering::SeqCst);
        exchange.suspend(false);
        assert_eq!(exchange.take(), [(0, 1)]);
        assert_eq!(exchange.lock().pause_threshold, threshold);
        assert_eq!(exchange.lock().slice, Duration::from_millis(expected_ms));
        exchange.suspend(true);
        assert_eq!(exchange.lock().pause_threshold, threshold * 2);
    }
    exchange.lock().pause_threshold = usize::MAX / 2 + 1;
    exchange.suspend(true);
    exchange.suspend(true);
    assert_eq!(exchange.lock().pause_threshold, usize::MAX);
    assert_eq!(exchange.lock().slice, tuning.slice_max);
}

#[test]
fn threshold_grows_but_full_and_final_batches_still_pause_after_the_slice() {
    let exchange = Exchange::new(Tuning {
        pause_threshold: 2,
        buffer_cap: 4,
        slice_initial: Duration::from_secs(1),
        slice_max: Duration::from_secs(10),
    });
    exchange.resume().unwrap();
    {
        let mut pending = exchange.lock();
        pending.pairs = vec![(0, 1)];
        pending.resumed = Instant::now() - pending.slice;
        assert!(exchange.request_pause(&pending).is_none());
        assert!(!exchange.pause.load(Ordering::SeqCst));
        pending.pairs.push((0, 2));
        assert!(exchange.request_pause(&pending).is_none());
        assert!(exchange.pause.load(Ordering::SeqCst));
    }
    exchange.suspend(true);
    exchange.take();
    exchange.resume().unwrap();
    {
        let mut pending = exchange.lock();
        pending.pairs = vec![(0, 1), (0, 2)];
        pending.resumed = Instant::now() - pending.slice;
        exchange.request_pause(&pending);
        assert!(!exchange.pause.load(Ordering::SeqCst));
        pending.pause_threshold = usize::MAX;
    }
    for final_batch in [false, true] {
        exchange.resume().unwrap();
        let mut pending = exchange.lock();
        pending.generation = if final_batch {
            Generation::Done
        } else {
            Generation::Running
        };
        pending.pairs = vec![(0, 1); if final_batch { 1 } else { 4 }];
        // Capacity and completion bypass the clause bar, but not the slice.
        assert!(exchange.request_pause(&pending).is_some());
        assert!(!exchange.pause.load(Ordering::SeqCst));
        pending.resumed = Instant::now() - pending.slice;
        assert!(exchange.request_pause(&pending).is_none());
        assert!(exchange.pause.load(Ordering::SeqCst));
    }
}

/// Concurrent producers offer rows larger than the entire queue. Draining
/// must preserve every pair exactly once while never exceeding the cap.
#[test]
fn concurrent_oversized_rows_are_bounded_and_fully_drained() {
    let exchange = Exchange::new(eager());
    exchange.lock().pause_threshold = usize::MAX;
    exchange.resume().unwrap();
    let rows: Vec<Vec<_>> = (0..4).map(|i| (0..19).map(|j| (i, j)).collect()).collect();
    let mut drained = Vec::new();
    let complete = std::thread::scope(|scope| {
        let workers: Vec<_> = rows
            .iter()
            .map(|row| {
                let exchange = &exchange;
                scope.spawn(move || exchange.offer(row))
            })
            .collect();
        let deadline = Instant::now() + Duration::from_secs(5);
        while workers.iter().any(|worker| !worker.is_finished()) && Instant::now() < deadline {
            let bounded = exchange.lock().pairs.len() <= 4;
            if !bounded {
                exchange.close();
            }
            assert!(bounded);
            drained.extend(exchange.take());
            std::thread::yield_now();
        }
        let complete = workers.iter().all(|worker| worker.is_finished());
        if !complete {
            exchange.close();
        }
        for worker in workers {
            assert_eq!(worker.join().unwrap(), complete);
        }
        complete
    });
    assert!(complete, "producers stalled despite draining");
    drained.extend(exchange.take());
    drained.sort_unstable();
    assert_eq!(drained, rows.into_iter().flatten().collect::<Vec<_>>());
    assert!(!exchange.lock().closed);
}

#[test]
fn closing_releases_concurrent_producers_with_partly_buffered_rows() {
    let exchange = Exchange::new(eager());
    let ready = std::sync::Barrier::new(5);
    let row = [(0, 1); 20];
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..4)
            .map(|_| {
                scope.spawn(|| {
                    ready.wait();
                    exchange.offer(&row)
                })
            })
            .collect();
        ready.wait();
        let deadline = Instant::now() + Duration::from_secs(5);
        while exchange.lock().pairs.len() < 4 && Instant::now() < deadline {
            std::thread::yield_now();
        }
        let full = exchange.lock().pairs.len() == 4;
        exchange.close();
        for worker in workers {
            assert!(!worker.join().unwrap());
        }
        assert!(full);
    });
    assert!(exchange.take().is_empty());
}

/// The 3-cube of [`polytopes`] and its points scaled beyond the exact bound
/// of the pair search; the reduced formula itself does not need them.
fn cube_with_huge_points() -> (crate::enumerate::tests::Polytope, Matrix) {
    let (_, p, _) = polytopes().swap_remove(1);
    let huge = Matrix::new(3, p.points.values().iter().map(|&x| x << 40).collect()).unwrap();
    (p, huge)
}

fn is_coordinate_error<T: std::fmt::Debug>(result: &EnumResult<T, AnyTriangulation>) -> bool {
    matches!(
        result,
        Err(EnumerateError::Intersect(
            IntersectError::CoordinateTooLarge { .. }
        ))
    )
}

#[test]
fn a_failed_pair_search_is_reported() {
    let (p, huge) = cube_with_huge_points();
    for backend in BACKENDS {
        let result = incremental(
            &p.reduced,
            &huge,
            &p.labels,
            &all(backend),
            &AnyTriangulation,
        );
        assert!(is_coordinate_error(&result), "{backend:?}: {result:?}");
    }
}

/// P4.5: the pair search fails only after the solver has finished (the
/// interleaving that made the test above flaky under load). Every way the
/// search can end must still report the failure.
#[test]
fn a_pair_search_failing_after_the_solver_finished_is_reported() {
    let (p, huge) = cube_with_huge_points();
    let first = Options {
        goal: Goal::First,
        ..all(Backend::PicoSat)
    };
    let capped = Options {
        max_solutions: NonZeroU64::new(3),
        ..all(Backend::PicoSat)
    };
    let late = Options {
        deadline: Some(std::time::Instant::now()),
        ..all(Backend::PicoSat)
    };
    let endings = [
        (all(Backend::PicoSat), Outcome::Complete),
        (first, Outcome::Found),
        (capped, Outcome::Capped),
        (late, Outcome::TimedOut),
    ];
    for backend in BACKENDS {
        for (options, outcome) in endings.clone() {
            let options = Options { backend, ..options };
            let context = format!("{backend:?} {outcome:?}");
            // With valid points, each ending is reached as expected.
            let exchange = Exchange::new(TUNING);
            exchange.lock().hold = true;
            let ok = run(
                &p.reduced,
                &p.points,
                &p.labels,
                &options,
                &AnyTriangulation,
                &exchange,
            );
            assert_eq!(ok.unwrap().outcome, outcome, "{context}");
            // The held pair search starts once the exchange is closed, so
            // it fails after the solver loop has returned.
            let exchange = Exchange::new(TUNING);
            exchange.lock().hold = true;
            let result = run(
                &p.reduced,
                &huge,
                &p.labels,
                &options,
                &AnyTriangulation,
                &exchange,
            );
            assert!(is_coordinate_error(&result), "{context}: {result:?}");
            assert!(exchange.lock().closed, "{context}");
        }
    }
}

/// A failure recorded while the solver loop is between solver calls keeps
/// the solver paused and is returned when it would resume.
#[test]
fn resuming_after_a_failed_pair_search_is_refused() {
    let (p, huge) = cube_with_huge_points();
    let exchange = Exchange::new(eager());
    assert!(matches!(
        exchange.generate(&huge, &p.labels, 1),
        Err(IntersectError::CoordinateTooLarge { .. })
    ));
    assert!(exchange.pause.load(Ordering::SeqCst));
    assert!(matches!(
        exchange.resume(),
        Err(IntersectError::CoordinateTooLarge { .. })
    ));
    assert!(exchange.pause.load(Ordering::SeqCst));
    assert!(!exchange.lock().solving);
}

/// Force a producer into its indefinite wait between take() and resume().
/// Acquiring the state after observing its row/done state proves the producer
/// released the lock in wait(), so no timing sleep establishes the ordering.
#[test]
fn resuming_wakes_producers_waiting_between_solver_calls() {
    let (p, _) = cube_with_huge_points();
    for final_batch in [false, true] {
        let mut tuning = eager();
        tuning.slice_initial = Duration::from_millis(10);
        tuning.pause_threshold = usize::MAX;
        if final_batch {
            tuning.buffer_cap = usize::MAX;
        }
        let exchange = Exchange::new(tuning);
        assert!(exchange.take().is_empty());
        let paused = std::thread::scope(|scope| {
            let worker = scope.spawn(|| {
                if final_batch {
                    exchange.generate(&p.points, &p.labels, 1)
                } else {
                    exchange.offer(&[(0, 1), (0, 2), (0, 3), (0, 4)]);
                    Ok(())
                }
            });
            let deadline = Instant::now() + Duration::from_secs(5);
            let waiting = loop {
                let pending = exchange.lock();
                if !pending.pairs.is_empty()
                    && (!final_batch || matches!(pending.generation, Generation::Done))
                {
                    assert!(!pending.solving);
                    break true;
                }
                drop(pending);
                if Instant::now() >= deadline {
                    break false;
                }
                std::thread::yield_now();
            };
            exchange.resume().unwrap();
            while !exchange.pause.load(Ordering::SeqCst) && Instant::now() < deadline {
                std::thread::yield_now();
            }
            let paused = waiting && exchange.pause.load(Ordering::SeqCst);
            // Clean up even on failure, so a missing notification fails the
            // assertion instead of hanging the test runner.
            exchange.close();
            worker.join().unwrap().unwrap();
            paused
        });
        assert!(paused, "final batch: {final_batch}");
    }
}

#[test]
fn an_injected_pair_source_is_used_and_its_failure_is_joined() {
    let (p, _) = cube_with_huge_points();
    for backend in BACKENDS {
        let calls = std::sync::atomic::AtomicUsize::new(0);
        let source =
            |points: &[i64], dimension, labels: &[u32], workers, sink: intersect::RowSink<'_>| {
                calls.fetch_add(1, Ordering::SeqCst);
                intersect::stream_pairs(points, dimension, labels, workers, sink)
            };
        let result = incremental_with_pairs(
            &p.reduced,
            &p.points,
            &p.labels,
            &all(backend),
            &AnyTriangulation,
            &source,
        )
        .unwrap();
        assert_eq!(calls.load(Ordering::SeqCst), 1);
        assert_eq!(
            result,
            serial(&p.full, &all(backend), &AnyTriangulation).unwrap()
        );
        let failure = |_: &[i64], _, _: &[u32], _, _: intersect::RowSink<'_>| {
            Err(IntersectError::ThreadSpawn(std::io::ErrorKind::WouldBlock))
        };
        assert!(matches!(
            incremental_with_pairs(
                &p.reduced,
                &p.points,
                &p.labels,
                &all(backend),
                &AnyTriangulation,
                &failure
            ),
            Err(EnumerateError::Intersect(IntersectError::ThreadSpawn(
                std::io::ErrorKind::WouldBlock
            )))
        ));
    }
}

#[test]
fn progress_counts_actual_interruptions_and_inserted_clauses() {
    // An unsatisfiable pigeonhole formula requires enough work that both native
    // solvers poll their stop control. Tiny triangulation formulas may return SAT
    // before polling an already requested stop, which must not count as a pause.
    let holes: i32 = 13;
    let variable = |p: i32, h: i32| p * holes + h + 1;
    let mut clauses: Vec<Vec<i32>> = (0..=holes)
        .map(|p| (0..holes).map(|h| variable(p, h)).collect())
        .collect();
    for h in 0..holes {
        for p in 0..=holes {
            for q in p + 1..=holes {
                clauses.push(vec![-variable(p, h), -variable(q, h)]);
            }
        }
    }
    let forced = ((holes + 1) * holes + 1) as u32;
    clauses.push(vec![forced as i32]);
    let reduced = Cnf::test_clauses(forced, &clauses);
    let points = Matrix::new(2, vec![0, 0]).unwrap();
    let labels = vec![0; forced as usize * 3];
    // Because the formula is already unsatisfiable, these are redundant. After
    // insertion, they eliminate every hole for pigeon zero, ending immediately.
    let pairs: Vec<_> = (0..holes as u32).map(|h| (h, forced - 1)).collect();
    for backend in BACKENDS {
        let barrier = std::sync::Barrier::new(2);
        let source = |_: &[i64], _, _: &[u32], _, sink: intersect::RowSink<'_>| {
            barrier.wait();
            assert!(sink(&pairs));
            barrier.wait();
            Ok(())
        };
        let mut tuning = eager();
        tuning.buffer_cap = usize::MAX;
        let mut exchange = Exchange::new(tuning);
        exchange.source = &source;
        exchange.synchronize_first_solve = Some(&barrier);
        let caller = std::thread::current().id();
        let mut events = Vec::new();
        let options = Options {
            deadline: Some(Instant::now() + Duration::from_secs(5)),
            ..all(backend)
        };
        let result = run_observed::<true, _>(
            &reduced,
            &points,
            &labels,
            &options,
            &AnyTriangulation,
            &exchange,
            &mut |progress| {
                assert_eq!(std::thread::current().id(), caller);
                events.push(progress);
            },
        )
        .unwrap();
        assert_eq!(result.outcome, Outcome::Complete);
        assert_eq!(result.found, 0);
        assert_eq!(
            events,
            [
                IncrementalProgress::default(),
                IncrementalProgress {
                    clauses_added: 0,
                    interruptions: 1
                },
                IncrementalProgress {
                    clauses_added: holes as usize,
                    interruptions: 1
                },
            ],
            "{backend:?}"
        );
        assert_eq!(exchange.lock().pauses, 1);
        assert_eq!(exchange.lock().injected, holes as usize);
    }
}

#[test]
fn progress_includes_all_pairs_and_excludes_blocking_clauses() {
    let (p, _) = cube_with_huge_points();
    let pairs = intersect::intersecting_pairs(p.points.values(), 3, &p.labels).unwrap();
    for backend in BACKENDS {
        let mut tuning = eager();
        tuning.buffer_cap = usize::MAX;
        let exchange = Exchange::new(tuning);
        exchange.lock().hold = true;
        assert!(exchange.offer(&pairs[..7]));
        let mut events = Vec::new();
        let result = run_observed::<true, _>(
            &p.reduced,
            &p.points,
            &p.labels,
            &all(backend),
            &AnyTriangulation,
            &exchange,
            &mut |progress| events.push(progress),
        )
        .unwrap();
        assert_eq!(
            result,
            serial(&p.full, &all(backend), &AnyTriangulation).unwrap()
        );
        assert_eq!(
            events,
            [
                IncrementalProgress::default(),
                IncrementalProgress {
                    clauses_added: 7,
                    interruptions: 0,
                }
            ]
        );
        assert_eq!(exchange.lock().injected, 7);
    }
}

#[test]
fn progress_preserves_late_source_failure_and_reports_no_phantom_work() {
    let (p, huge) = cube_with_huge_points();
    for backend in BACKENDS {
        let exchange = Exchange::new(TUNING);
        exchange.lock().hold = true;
        let mut events = Vec::new();
        let result = run_observed::<true, _>(
            &p.reduced,
            &huge,
            &p.labels,
            &all(backend),
            &AnyTriangulation,
            &exchange,
            &mut |progress| events.push(progress),
        );
        assert!(is_coordinate_error(&result));
        assert_eq!(events, [IncrementalProgress::default()]);
        assert_eq!(exchange.lock().injected, 0);
        assert_eq!(exchange.lock().pauses, 0);
    }
}

#[test]
fn progress_reports_only_successful_insertions_before_invalid_source_pair() {
    let (p, _) = cube_with_huge_points();
    let pairs = intersect::intersecting_pairs(p.points.values(), 3, &p.labels).unwrap();
    for backend in BACKENDS {
        let exchange = Exchange::new(eager());
        exchange.lock().hold = true;
        assert!(exchange.offer(&[pairs[0], (u32::MAX, 0)]));
        let mut events = Vec::new();
        let result = run_observed::<true, _>(
            &p.reduced,
            &p.points,
            &p.labels,
            &all(backend),
            &AnyTriangulation,
            &exchange,
            &mut |progress| events.push(progress),
        );
        assert!(matches!(result, Err(EnumerateError::Internal)));
        assert_eq!(
            events,
            [
                IncrementalProgress::default(),
                IncrementalProgress {
                    clauses_added: 1,
                    interruptions: 0,
                }
            ]
        );
        assert_eq!(exchange.lock().injected, 2); // Taken is deliberately not reported as inserted.
    }
}

#[test]
fn progress_observer_panic_closes_and_joins_source() {
    let (p, _) = cube_with_huge_points();
    let joined = AtomicBool::new(false);
    let source = |_: &[i64], _, _: &[u32], _, _: intersect::RowSink<'_>| {
        joined.store(true, Ordering::SeqCst);
        Ok(())
    };
    let mut exchange = Exchange::new(TUNING);
    exchange.source = &source;
    exchange.lock().hold = true;
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_observed::<true, _>(
            &p.reduced,
            &p.points,
            &p.labels,
            &all(Backend::PicoSat),
            &AnyTriangulation,
            &exchange,
            &mut |_| panic!("observer failed"),
        )
    }));
    assert!(result.is_err());
    assert!(exchange.lock().closed);
    assert!(joined.load(Ordering::SeqCst));
}
