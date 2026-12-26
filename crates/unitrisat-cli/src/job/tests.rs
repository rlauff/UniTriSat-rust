use super::*;

fn row_text(row: &Row) -> String {
    let mut out = Vec::new();
    row.write(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn rows_are_written_as_chunk_run_writes_them() {
    // `TSV_HEADER` and `write_row` (`@sprintf("%.4f", seconds)`) of
    // scripts/chunk_run.jl.
    assert_eq!(
        TSV_HEADER,
        "# idx\tstatus\tn_triangulations\tn_regular\tn_flag\tn_quadratic\tseconds"
    );
    let row = |status, seconds| Row {
        index: 17,
        status,
        triangulations: 74,
        regular: 72,
        flag: 64,
        quadratic: 0,
        seconds,
    };
    assert_eq!(
        row_text(&row(Status::Ok, 13.443)),
        "17\tok\t74\t72\t64\t0\t13.4430\n"
    );
    assert_eq!(
        row_text(&row(Status::Capped, 0.000_12)),
        "17\tcapped\t74\t72\t64\t0\t0.0001\n"
    );
    assert_eq!(
        row_text(&row(Status::RegLimit, 0.0)),
        "17\treglimit\t74\t72\t64\t0\t0.0000\n"
    );
}

#[test]
fn status_follows_the_outcome() {
    for limited in [false, true] {
        let exact = if limited {
            Status::RegLimit
        } else {
            Status::Ok
        };
        assert_eq!(status(Outcome::Complete, limited), exact);
        assert_eq!(status(Outcome::Found, limited), exact);
        // Lower bounds are never `ok`.
        assert_eq!(status(Outcome::Capped, limited), Status::Capped);
        assert_eq!(status(Outcome::TimedOut, limited), Status::Capped);
        assert_eq!(status(Outcome::Stopped, limited), Status::Capped);
    }
}

#[test]
fn rows_parse_exactly_what_they_write() {
    for status in Status::ALL {
        let row = Row {
            index: 3,
            status,
            triangulations: 9,
            regular: 4,
            flag: 5,
            quadratic: 2,
            seconds: 1.25,
        };
        let text = row.to_string();
        let parsed = Row::parse(&text).unwrap();
        assert_eq!(parsed.to_string(), text);
        assert_eq!(Status::parse(status.as_str()), Some(status));
    }
    assert_eq!(Row::parse("0\tok\t1\t0\t0\t0\t0.0000"), None);
    assert_eq!(Row::parse("1\tok\t1\t2\t0\t0\t0.0000"), None);
}

#[test]
fn jobs_report_rows_streams_and_retained_geometry() {
    let square = Matrix::new(3, vec![0, 0, 5, 1, 0, 5, 0, 1, 5, 1, 1, 5]).unwrap();
    let settings = Settings::default().with_goal(unitrisat::Goal::All);
    let row = run(4, &square, &settings).unwrap();
    assert_eq!(
        (row.index, row.status, row.triangulations, row.regular),
        (4, Status::Ok, 2, 0)
    );
    let mut events = Vec::new();
    let observed = run_with_progress(4, &square, &settings, &mut |e| events.push(e)).unwrap();
    assert_eq!(observed.triangulations, 2);
    assert!(matches!(
        events.first(),
        Some(Progress::Points { count: 4 })
    ));
    assert!(matches!(events.last(), Some(Progress::Finished { .. })));
    let seen = std::sync::Mutex::new(Vec::new());
    let sink = |target: Target<'_>| {
        seen.lock().unwrap().push(
            target
                .point_indices()
                .map(<[u32]>::to_vec)
                .collect::<Vec<_>>(),
        );
        true
    };
    let stream = run_streaming(4, &square, &settings, &sink).unwrap();
    assert_eq!(stream.points.columns(), 3, "input coordinates");
    assert_eq!(seen.lock().unwrap().len(), 2);
    let stopped = run_streaming(4, &square, &settings, &|_| false);
    assert!(matches!(stopped, Err(JobError::Stopped)));
    let detailed = run_detailed(4, &square, &settings, Retain::All).unwrap();
    assert_eq!(detailed.points.columns(), 2, "projected coordinates");
    assert_eq!(detailed.simplices.len(), 4 * 3);
    assert_eq!(detailed.triangulations.len(), 2);
    let conflict = settings.with_solver(unitrisat::Solver::Kissat);
    let conflict = run(1, &square, &conflict).unwrap_err();
    assert!(
        conflict
            .to_string()
            .starts_with("--solver=kissat cannot be combined with ")
    );
}
