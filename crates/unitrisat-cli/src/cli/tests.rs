use super::*;
use clap::CommandFactory;
use std::{fs, path::Path};

fn parse(args: &[&str]) -> Result<Cli, clap::Error> {
    Cli::try_parse_input_from(std::iter::once("unitrisat").chain(args.iter().copied()))
}

fn run(path: &Path, args: &[&str]) -> (Result<Tally, CliError>, String, String) {
    let cli = parse(
        &std::iter::once(path.to_str().unwrap())
            .chain(args.iter().copied())
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let result = execute(&cli, &mut out, &mut err);
    (
        result,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

const TRIANGLE: &str = "[[0,0],[1,0],[0,1]]\n";

#[test]
fn direct_help_lists_flags_and_no_commands_or_dataset_paths() {
    let help = Cli::command().render_long_help().to_string();
    for flag in [
        "--solver",
        "--mode",
        "--regular",
        "--regular-learn",
        "--flag",
        "--flag-sat",
        "--flag-carrier",
        "--break-symmetries",
        "--all",
        "--checkpoint",
        "--terminal-output",
        "--output-format",
        "--parallel",
        "--find-all",
        "--flag-triangulation",
    ] {
        assert!(help.contains(flag), "missing {flag}: {help}");
    }
    assert!(!help.contains("Commands:"));
    assert!(!help.contains("Polytopes/"));
    assert!(!help.contains("triangulate FILE"));
    assert_eq!(parse(&["--help"]).unwrap_err().exit_code(), 0);
    assert!(parse(&[]).is_err());
    for former in ["chunk", "tables", "volume", "help", "triangulate"] {
        assert_eq!(
            parse(&[former]).unwrap().input,
            Some(PathBuf::from(former)),
            "a filename must not be a hidden command"
        );
        assert!(parse(&[former, "another-file"]).is_err());
    }
}

#[test]
fn parallel_is_optional_positive_and_independent_of_resumed_search_options() {
    assert_eq!(parse(&["input"]).unwrap().parallel, None);
    for args in [&["--parallel", "input"][..], &["input", "--parallel"]] {
        assert_eq!(parse(args).unwrap().parallel.unwrap(), 4);
    }
    assert_eq!(
        parse(&["input", "--parallel=7"]).unwrap().parallel.unwrap(),
        7
    );
    assert_eq!(
        parse(&["saved", "--parallel=2"]).unwrap().parallel.unwrap(),
        2
    );
    for flag in ["--parallel=-1", "--parallel=", "--parallel=x"] {
        assert!(parse(&["input", flag]).is_err());
    }
}

#[test]
fn parallel_preserves_counts_statuses_and_original_indices() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("polytopes.txt");
    fs::write(
        &path,
        format!("{}{}{}", TRIANGLE, "[[0,0],[2,0],[0,2]]\n", TRIANGLE),
    )
    .unwrap();
    for mode in ["split", "compact"] {
        for extra in [&[][..], &["--max-solutions", "1"][..]] {
            let mut args = vec![
                "--all",
                "--regular",
                "--flag",
                "--mode",
                mode,
                "--output-format",
                "tsv",
                "--terminal-output",
                "none",
            ];
            args.extend_from_slice(extra);
            let (serial, serial_rows, serial_err) = run(&path, &args);
            args.push("--parallel=2");
            let (parallel, parallel_rows, parallel_err) = run(&path, &args);
            assert!(serial_err.is_empty() && parallel_err.is_empty());
            assert_eq!(serial.unwrap(), parallel.unwrap());
            let rows = |text: &str| {
                let mut rows = text
                    .lines()
                    .filter_map(Row::parse)
                    .map(|row| {
                        (
                            row.index,
                            row.status.as_str(),
                            row.triangulations,
                            row.regular,
                            row.flag,
                            row.quadratic,
                        )
                    })
                    .collect::<Vec<_>>();
                rows.sort_unstable();
                rows
            };
            assert_eq!(rows(&serial_rows), rows(&parallel_rows), "mode {mode}");
        }
    }
}

#[test]
fn extreme_parallel_count_is_bounded_by_actual_input_records() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("one.txt");
    fs::write(&path, TRIANGLE).unwrap();
    let flag = format!("--parallel={}", usize::MAX);
    let (result, _, err) = run(&path, &[&flag, "--terminal-output", "none"]);
    assert!(err.is_empty());
    assert_eq!(result.unwrap().polytopes, 1);
}

#[test]
fn parallel_failed_jobs_preserve_successes_and_unknown_tally() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("failed.txt");
    fs::write(&path, format!("{TRIANGLE}[[1,1],[1,1]]\n{TRIANGLE}")).unwrap();
    let (result, out, err) = run(&path, &["--parallel", "--terminal-output", "final"]);
    let tally = result.unwrap();
    assert_eq!(
        (tally.polytopes, tally.triangulatable, tally.failed),
        (3, 2, 1)
    );
    assert!(err.contains("polytope 2"));
    assert!(out.lines().any(|line| {
        line.strip_prefix("Unknown / incomplete:")
            .is_some_and(|value| value.trim() == "1")
    }));
}

#[test]
fn direct_flags_work_before_or_after_filename_and_aliases_are_typed() {
    let first = parse(&[
        "--regular",
        "--find-all",
        "--flag-triangulation",
        "--solver",
        "cadical",
        "--mode",
        "split",
        "input.txt",
    ])
    .unwrap();
    let s = first.search.settings(ModeArg::Compact, Solver::Picosat);
    assert_eq!(s.mode, Mode::Split);
    assert_eq!(s.solver, unitrisat::Solver::Cadical);
    assert_eq!(s.goal, Goal::All);
    assert!(s.regular && s.flag);
    let second = parse(&[
        "input.txt",
        "--regular",
        "--all",
        "--flag",
        "--solver",
        "cadical",
        "--mode",
        "split",
    ])
    .unwrap();
    assert_eq!(first.search, second.search);
    for args in [
        &["input", "--mode", "x"][..],
        &["input", "--terminal-output", "all,running"],
        &["input", "--output-format", "json"],
        &["input", "--progress", "5"],
    ] {
        assert!(parse(args).is_err(), "{args:?}");
    }
}

#[test]
fn positional_input_accepts_overrides_and_old_resume_flag_is_removed() {
    assert!(
        parse(&[
            "run.resume",
            "--regular=false",
            "--all=false",
            "--flag=false",
            "--parallel=0",
            "--timeout=0"
        ])
        .is_ok()
    );
    assert!(parse(&["--resume", "run.resume"]).is_err());
    assert!(
        !Cli::command()
            .render_long_help()
            .to_string()
            .contains("--resume")
    );
}

#[test]
fn human_default_prints_initial_running_timings_and_final_without_ansi_in_pipes() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("polytopes.txt");
    fs::write(&path, TRIANGLE.repeat(2)).unwrap();
    let (result, out, err) = run(&path, &["--all", "--regular", "--flag"]);
    assert_eq!(result.unwrap().polytopes, 2);
    assert!(err.is_empty());
    for text in [
        "Run started at:",
        "Number of polytopes found:",
        "Polytope: 2/2",
        "|P|=3",
        "|S|=1",
        "Elapsed Time:",
        "Estimated Time Left:",
        "Run Summary",
        "Timing Summary",
        "Search and classification",
        "Quadratic Triangulatable:",
    ] {
        assert!(out.contains(text), "{text}: {out}");
    }
    assert!(!out.contains('\x1b'));
    assert!(!out.contains(TSV_HEADER));
}

#[test]
fn sections_are_independent_and_machine_output_is_explicit() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("points.txt");
    fs::write(&path, "0 0\n1 0\n0 1\n").unwrap();
    let (result, out, err) = run(&path, &["--terminal-output", "none"]);
    assert_eq!(result.unwrap().triangulatable, 1);
    assert!(out.is_empty() && err.is_empty());
    for (section, present, absent) in [
        ("initial", "Run started at:", "Run Summary"),
        ("running", "Elapsed Time:", "Timing Summary"),
        ("table", "Timing Summary", "Run Summary"),
        ("final", "Run Summary", "Timing Summary"),
    ] {
        let (_, out, _) = run(&path, &["--terminal-output", section]);
        assert!(out.contains(present));
        assert!(!out.contains(absent));
    }
    let (_, out, err) = run(
        &path,
        &["--output-format", "tsv", "--terminal-output", "none"],
    );
    assert!(err.is_empty());
    let mut lines = out.lines();
    assert_eq!(lines.next(), Some(TSV_HEADER));
    let row = Row::parse(lines.next().unwrap()).unwrap();
    assert_eq!(row.triangulations, 1);
    assert!(lines.next().is_none());
    let (_, out, err) = run(
        &path,
        &["--output-format", "tsv", "--terminal-output", "final"],
    );
    assert!(out.starts_with(TSV_HEADER));
    assert!(!out.contains("Run Summary"));
    assert!(err.contains("Run Summary"));
}

#[test]
fn failed_jobs_continue_and_are_unknown_not_nontriangulatable() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("batch.txt");
    fs::write(&path, format!("{TRIANGLE}[[1,1],[1,1]]\n{TRIANGLE}")).unwrap();
    let (result, out, err) = run(&path, &["--terminal-output", "final"]);
    let tally = result.unwrap();
    assert_eq!(
        (tally.polytopes, tally.triangulatable, tally.failed),
        (3, 2, 1)
    );
    assert!(err.contains("polytope 2"));
    assert!(
        out.lines().any(|line| line
            .strip_prefix("No unimodular triangulation:")
            .is_some_and(|value| value.trim() == "0")),
        "{out}"
    );
    assert!(
        out.lines().any(|line| line
            .strip_prefix("Unknown / incomplete:")
            .is_some_and(|value| value.trim() == "1")),
        "{out}"
    );
}

#[test]
fn invalid_or_missing_inputs_fail_without_output() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("bad.txt");
    let (result, out, _) = run(&path, &[]);
    assert!(result.is_err());
    assert!(out.is_empty());
    fs::write(&path, "[[0,0],[1,\n").unwrap();
    let (result, out, _) = run(&path, &[]);
    assert!(result.is_err());
    assert!(out.is_empty());
}

#[test]
fn terminal_redraws_are_only_enabled_for_terminal_stream() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("points.txt");
    fs::write(&path, TRIANGLE).unwrap();
    let cli = parse(&[path.to_str().unwrap()]).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    execute_with_terminal(&cli, &mut out, &mut err, true, false).unwrap();
    assert!(out.contains(&0x1b));
    assert!(!err.contains(&0x1b));
}

#[test]
fn tsv_with_both_streams_on_terminal_never_redraws_over_result_rows() {
    let tree = tempfile::tempdir().unwrap();
    let path = tree.path().join("points.txt");
    fs::write(&path, TRIANGLE.repeat(2)).unwrap();
    let cli = parse(&[path.to_str().unwrap(), "--output-format", "tsv"]).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    execute_with_terminal(&cli, &mut out, &mut err, true, true).unwrap();
    assert!(!out.contains(&0x1b));
    assert!(!err.contains(&0x1b));
    assert_eq!(String::from_utf8(out).unwrap().lines().count(), 3);
}

#[test]
fn kissat_conflicts_fail_during_parsing_before_input_is_opened() {
    for incompatible in [
        vec!["--all"],
        vec!["--find-all"],
        vec!["--regular"],
        vec!["--flag"],
        vec!["--flag-triangulation"],
        vec!["--regular", "--flag"],
    ] {
        let mut args = vec!["nonexistent-input", "--solver", "kissat"];
        args.extend(incompatible);
        let error = parse(&args).unwrap_err();
        assert_eq!(error.kind(), clap::error::ErrorKind::ArgumentConflict);
        assert!(error.to_string().contains("Kissat"));
        assert_eq!(error.exit_code(), 2);
    }
}

#[test]
#[cfg(not(windows))]
fn kissat_valid_options_and_default_solver_are_preserved() {
    for mode in ["compact", "split"] {
        let cli = parse(&[
            "input",
            "--solver",
            "kissat",
            "--mode",
            mode,
            "--parallel=2",
            "--timeout",
            "1",
            "--max-solutions",
            "1",
        ])
        .unwrap();
        assert_eq!(
            cli.search
                .settings(ModeArg::Compact, Solver::Picosat)
                .solver,
            unitrisat::Solver::Kissat
        );
    }
    assert_eq!(
        parse(&["input"])
            .unwrap()
            .search
            .settings(ModeArg::Compact, Solver::Picosat)
            .solver,
        unitrisat::Solver::PicoSat
    );
}

#[test]
#[cfg(not(windows))]
fn kissat_invalid_programmatic_cli_is_a_run_error_even_for_empty_input() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("empty.txt");
    fs::write(&input, "").unwrap();
    let mut cli = parse(&[input.to_str().unwrap(), "--solver", "kissat"]).unwrap();
    cli.search.regular = true;
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let error = execute(&cli, &mut out, &mut err).unwrap_err();
    assert!(error.to_string().contains("Kissat"));
    assert!(out.is_empty());
    assert!(err.is_empty());
}

#[test]
#[cfg(not(windows))]
fn kissat_outer_parallel_jobs_finish_independently() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("two.txt");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let (result, out, err) = run(
        &input,
        &[
            "--solver",
            "kissat",
            "--parallel=2",
            "--output-format",
            "tsv",
            "--terminal-output",
            "none",
        ],
    );
    let tally = result.unwrap();
    assert_eq!(tally.polytopes, 2);
    assert_eq!(tally.triangulatable, 2);
    assert_eq!(tally.failed, 0);
    assert_eq!(out.lines().count(), 3);
    assert!(err.is_empty());
}

#[test]
fn snapshot_inherits_settings_and_explicit_defaults_clear_saved_values() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("arbitrary.data");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let initial = parse(&[
        input.to_str().unwrap(),
        "--all",
        "--regular",
        "--regular-learn",
        "--flag",
        "--flag-sat",
        "--break-symmetries",
        "--solver=cadical",
        "--mode=split",
        "--simplices=nondegenerate",
        "--max-solutions=9",
        "--max-regularity-tests=4",
        "--timeout=7",
        "--parallel=2",
        "--terminal-output=none",
        "--output-format=tsv",
    ])
    .unwrap();
    let session =
        Session::open_positional(&input, Some(&checkpoint), |s, r| initial.resolve(s, r)).unwrap();
    session.save().unwrap();
    let inherited = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| inherited.resolve(s, r)).unwrap();
    assert_eq!(restored.settings(), session.settings());
    assert_eq!(restored.runtime().unwrap(), session.runtime().unwrap());
    let cap = parse(&[checkpoint.to_str().unwrap(), "--max-regularity-tests=2"]).unwrap();
    assert_eq!(
        Session::open_positional(&checkpoint, None, |s, r| cap.resolve(s, r))
            .unwrap()
            .settings()
            .max_regularity_tests
            .unwrap()
            .get(),
        2
    );
    let cleared = parse(&[
        checkpoint.to_str().unwrap(),
        "--find-all=false",
        "--regular=false",
        "--regular-learn=false",
        "--flag-triangulation=false",
        "--flag-sat=false",
        "--break-symmetries=false",
        "--solver=picosat",
        "--mode=auto",
        "--simplices=unimodular",
        "--max-solutions=0",
        "--max-regularity-tests=0",
        "--timeout=0",
        "--parallel=0",
        "--terminal-output=all",
        "--output-format=human",
    ])
    .unwrap();
    let cleared =
        Session::open_positional(&checkpoint, None, |s, r| cleared.resolve(s, r)).unwrap();
    assert_eq!(cleared.settings(), Settings::default());
    assert_eq!(cleared.runtime().unwrap(), RuntimeOptions::default());
}

#[test]
#[cfg(not(windows))]
fn merged_solver_validation_and_mixed_warning_survive_quiet_resume() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("saved.data");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let initial = parse(&[
        input.to_str().unwrap(),
        "--solver=kissat",
        "--terminal-output=none",
        "--output-format=tsv",
    ])
    .unwrap();
    let session =
        Session::open_positional(&input, Some(&checkpoint), |s, r| initial.resolve(s, r)).unwrap();
    session.begin(1).unwrap();
    let old = Row {
        index: 1,
        status: crate::job::Status::Ok,
        triangulations: 1,
        regular: 0,
        flag: 0,
        quadratic: 0,
        seconds: 12.5,
    };
    session.finish(old).unwrap();
    session.save().unwrap();
    let invalid = parse(&[checkpoint.to_str().unwrap(), "--regular"]).unwrap();
    assert!(Session::open_positional(&checkpoint, None, |s, r| invalid.resolve(s, r)).is_err());
    let changed = parse(&[
        checkpoint.to_str().unwrap(),
        "--regular",
        "--solver=cadical",
    ])
    .unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).unwrap();
    assert_eq!(restored.completed(1).unwrap(), Some(old));
    assert!(
        restored
            .warnings()
            .iter()
            .any(|w| w.contains("almost never"))
    );
    restored.save().unwrap();
    let (result, out, err) = run(&checkpoint, &[]);
    assert_eq!(result.unwrap().polytopes, 2);
    assert!(err.contains("mix"), "{err}");
    assert!(
        out.lines()
            .any(|r| r == "1\thistorical\t?\t?\t?\t?\t12.5000")
    );
}

#[test]
fn quiet_filtered_runs_and_table_only_keep_counts_and_stage_samples() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    for parallel in ["--parallel=0", "--parallel=2"] {
        let (quiet, out, err) = run(
            &input,
            &[
                "--all",
                "--regular",
                "--flag",
                parallel,
                "--terminal-output=none",
            ],
        );
        assert!(out.is_empty() && err.is_empty());
        let (timed, out, err) = run(
            &input,
            &[
                "--all",
                "--regular",
                "--flag",
                parallel,
                "--terminal-output=table",
            ],
        );
        assert_eq!(quiet.unwrap(), timed.unwrap());
        assert!(err.is_empty());
        for stage in ["Lattice geometry", "Formula ", "Search and classification"] {
            let row = out.lines().find(|line| line.starts_with(stage)).unwrap();
            assert_eq!(row.split_whitespace().last(), Some("2"));
        }
    }
}

#[test]
fn flag_sat_is_independent_and_redundant_check_warns_even_when_quiet() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE).unwrap();
    let parsed = parse(&[input.to_str().unwrap(), "--flag-sat"]).unwrap();
    assert!(parsed.search.flag_sat);
    assert!(!parsed.search.flag);
    for mode in ["--mode=split", "--mode=compact"] {
        for solver in ["--solver=picosat", "--solver=cadical"] {
            let (result, out, err) = run(
                &input,
                &[
                    "--flag-sat",
                    mode,
                    solver,
                    "--terminal-output=none",
                    "--output-format=tsv",
                ],
            );
            assert!(err.is_empty(), "{err}");
            assert_eq!(result.unwrap().flag, 1);
            let mut lines = out.lines();
            assert_eq!(lines.next(), Some("# idx\tstatus\tn_flag\tseconds"));
            let row: Vec<_> = lines.next().unwrap().split('\t').collect();
            assert_eq!(row.len(), 4);
            assert_eq!(&row[..3], &["1", "ok", "1"]);
        }
    }
    let (result, out, err) = run(&input, &["--flag-sat", "--flag", "--terminal-output=none"]);
    assert_eq!(result.unwrap().flag, 1);
    assert!(out.is_empty());
    assert!(
        err.contains("redundant") && err.contains("independently check"),
        "{err}"
    );
}

#[test]
fn resumed_flag_sat_override_preserves_completed_rows_and_warns() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("saved.data");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let session = Session::open(
        Some(&input),
        None,
        Some(&checkpoint),
        Some(Settings::default()),
    )
    .unwrap();
    let old = Row {
        index: 1,
        status: crate::job::Status::Ok,
        triangulations: 1,
        regular: 0,
        flag: 0,
        quadratic: 0,
        seconds: 0.125,
    };
    session.begin(1).unwrap();
    session.finish(old).unwrap();
    session.save().unwrap();
    let changed = parse(&[checkpoint.to_str().unwrap(), "--flag-sat"]).unwrap();
    let resumed =
        Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).unwrap();
    assert!(resumed.settings().flag_sat);
    assert!(!resumed.settings().flag);
    assert_eq!(resumed.completed(1).unwrap(), Some(old));
    assert!(
        resumed
            .warnings()
            .iter()
            .any(|w| w.contains("--flag-sat") && w.contains("almost never"))
    );
    assert!(
        resumed
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
    resumed.save().unwrap();
    let inherited = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| inherited.resolve(s, r)).unwrap();
    assert!(restored.settings().flag_sat);
    let disabled = parse(&[checkpoint.to_str().unwrap(), "--flag-sat=false"]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| disabled.resolve(s, r)).unwrap();
    assert!(!restored.settings().flag_sat);
}

#[test]
fn regular_learning_requires_regular_and_reports_observed_counts() {
    assert!(parse(&["input", "--regular-learn"]).is_err());
    assert!(parse(&["input", "--regular-learn", "--regular=false"]).is_err());
    assert!(parse(&["input", "--regular-learn", "--regular", "--solver=kissat"]).is_err());
    assert!(parse(&["input", "--regular-learn=false"]).is_ok());
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE).unwrap();
    for mode in ["--mode=split", "--mode=compact"] {
        let (result, out, err) = run(
            &input,
            &[
                "--regular",
                "--regular-learn",
                "--all",
                mode,
                "--terminal-output=none",
                "--output-format=tsv",
            ],
        );
        assert_eq!(result.unwrap().regular, 1);
        let row = out.lines().find_map(Row::parse).unwrap();
        assert_eq!((row.triangulations, row.regular), (1, 1));
        assert!(err.contains("observed lower bounds"), "{err}");
    }
}

#[test]
fn resumed_learning_overrides_inherit_regular_and_preserve_completed_rows() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("snapshot");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let settings = Settings::default().with_regular(true);
    let session = Session::open(Some(&input), None, Some(&checkpoint), Some(settings)).unwrap();
    let old = Row {
        index: 1,
        status: crate::job::Status::Ok,
        triangulations: 1,
        regular: 1,
        flag: 0,
        quadratic: 0,
        seconds: 0.125,
    };
    session.begin(1).unwrap();
    session.finish(old).unwrap();
    session.save().unwrap();
    let changed = parse(&[checkpoint.to_str().unwrap(), "--regular-learn"]).unwrap();
    let resumed =
        Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).unwrap();
    assert!(resumed.settings().regular && resumed.settings().regular_learn);
    assert_eq!(resumed.completed(1).unwrap(), Some(old));
    assert!(
        resumed
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
    resumed.save().unwrap();
    let inherited = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| inherited.resolve(s, r)).unwrap();
    assert!(restored.settings().regular_learn);
    let invalid = parse(&[checkpoint.to_str().unwrap(), "--regular=false"]).unwrap();
    assert!(Session::open_positional(&checkpoint, None, |s, r| invalid.resolve(s, r)).is_err());
    let disabled = parse(&[
        checkpoint.to_str().unwrap(),
        "--regular-learn=false",
        "--regular=false",
    ])
    .unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| disabled.resolve(s, r)).unwrap();
    assert!(!restored.settings().regular_learn && !restored.settings().regular);
}

#[test]
fn flag_sat_regularity_omits_regular_count_without_a_warning() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    for parallel in ["--parallel=0", "--parallel=2"] {
        let (result, out, err) = run(
            &input,
            &[
                "--flag-sat",
                "--regular",
                parallel,
                "--terminal-output=running,final",
            ],
        );
        assert_eq!(result.unwrap().quadratic, 2);
        assert!(err.is_empty(), "{err}");
        assert!(!out.contains("Regularly Triangulatable:"));
        assert!(out.contains("Flag Triangulatable:") && out.contains("Quadratic Triangulatable:"));
        let (result, out, err) = run(
            &input,
            &[
                "--flag-sat",
                "--regular",
                parallel,
                "--output-format=tsv",
                "--terminal-output=none",
            ],
        );
        assert_eq!(result.unwrap().quadratic, 2);
        assert!(err.is_empty(), "{err}");
        let mut lines = out.lines();
        assert_eq!(
            lines.next(),
            Some("# idx\tstatus\tn_flag\tn_quadratic\tseconds")
        );
        let rows: Vec<_> = lines
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .collect();
        assert_eq!(rows.len(), 2);
        for row in rows {
            assert_eq!(row.len(), 5);
            assert_eq!(&row[1..4], &["ok", "1", "1"]);
        }
    }
    let (_, out, err) = run(
        &input,
        &["--all", "--regular", "--flag", "--terminal-output=final"],
    );
    assert!(err.is_empty());
    assert!(out.contains("Regularly Triangulatable:"));
}

#[test]
fn resumed_quadratic_output_projects_canonical_completed_and_fresh_rows() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("saved");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let settings = Settings::default().with_regular(true).with_flag_sat(true);
    let session = Session::open(Some(&input), None, Some(&checkpoint), Some(settings)).unwrap();
    let row = Row {
        index: 1,
        status: Status::Ok,
        triangulations: 1,
        regular: 1,
        flag: 1,
        quadratic: 1,
        seconds: 0.125,
    };
    session.begin(1).unwrap();
    session.finish(row).unwrap();
    session.save().unwrap();
    assert_eq!(Row::parse(&row.to_string()), Some(row));
    for parallel in ["--parallel=0", "--parallel=2"] {
        let (result, out, err) = run(
            &checkpoint,
            &[parallel, "--output-format=tsv", "--terminal-output=none"],
        );
        assert_eq!(result.unwrap().quadratic, 2);
        assert!(err.is_empty(), "{err}");
        assert!(!out.contains("n_regular"));
        let rows: Vec<_> = out.lines().skip(1).collect();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0], "1\tok\t1\t1\t0.1250");
        assert!(rows.iter().all(|r| r.split('\t').count() == 5));
    }
}

#[test]
fn projected_skipped_rows_keep_status_counts_and_seconds() {
    let row = Row::skipped(1, 0.25);
    let mut out = Vec::new();
    write_result(
        &row,
        Settings::default().with_regular(true).with_flag_sat(true),
        &mut out,
    )
    .unwrap();
    assert_eq!(out, b"1\tskipped\t-1\t-1\t0.2500\n");
    out.clear();
    write_result(&row, Settings::default(), &mut out).unwrap();
    assert_eq!(out, format!("{row}\n").as_bytes());
}

fn summary_value<'a>(text: &'a str, label: &str) -> Option<&'a str> {
    text.lines()
        .rev()
        .find_map(|line| line.strip_prefix(label).map(str::trim))
}

#[test]
fn flag_sat_counts_do_not_claim_general_triangulability() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    for parallel in ["--parallel=0", "--parallel=2"] {
        for regular in ["--regular=false", "--regular"] {
            let (result, out, err) = run(
                &input,
                &[
                    "--flag-sat",
                    regular,
                    parallel,
                    "--terminal-output=running,final",
                ],
            );
            assert_eq!(result.unwrap().flag, 2);
            assert!(err.is_empty(), "{err}");
            assert_eq!(summary_value(&out, "Triangulatable:"), None);
            assert_eq!(summary_value(&out, "Regularly Triangulatable:"), None);
            assert_eq!(summary_value(&out, "Flag Triangulatable:"), Some("2"));
            assert_eq!(
                summary_value(&out, "Quadratic Triangulatable:"),
                (regular == "--regular").then_some("2")
            );
        }
    }
}

#[test]
fn exhausted_unimodular_search_does_not_claim_absence_of_other_triangulations() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("reeve");
    // An empty volume-two lattice tetrahedron: its single simplex is not unimodular.
    fs::write(&input, "[[0,0,0],[1,0,0],[0,1,0],[1,1,2]]\n").unwrap();
    for (flag, label) in [
        ("--flag-sat=false", "No unimodular triangulation:"),
        ("--flag-sat", "No unimodular flag triangulation:"),
    ] {
        let (_, out, err) = run(&input, &[flag, "--terminal-output=final"]);
        assert!(err.is_empty(), "{err}");
        assert_eq!(summary_value(&out, label), Some("1"));
        assert_eq!(summary_value(&out, "Non-Triangulatable:"), None);
        let (result, out, err) = run(
            &input,
            &[flag, "--simplices=nondegenerate", "--terminal-output=final"],
        );
        assert!(err.is_empty(), "{err}");
        assert_eq!(result.unwrap().triangulatable, 1);
        let negative = if flag == "--flag-sat" {
            "No flag triangulation:"
        } else {
            "Non-Triangulatable:"
        };
        assert_eq!(summary_value(&out, negative), Some("0"));
    }
}

#[test]
fn a_direct_refutation_claims_no_more_than_it_shows() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("triangle");
    // Its only unimodular triangulation is regular but not flag.
    fs::write(&input, "[[0,0],[2,1],[1,2]]\n").unwrap();
    for (options, label) in [
        (&["--flag"][..], "No unimodular flag triangulation:"),
        (&["--regular", "--flag"], "No quadratic triangulation:"),
        (&["--flag-sat"], "No unimodular flag triangulation:"),
        (
            &["--regular", "--flag-sat"],
            "No unimodular flag triangulation:",
        ),
    ] {
        let (result, out, err) = run(&input, &[options, &["--terminal-output=final"]].concat());
        assert!(result.is_ok() && err.is_empty(), "{err}");
        assert_eq!(summary_value(&out, label), Some("1"), "{out}");
        for claim in ["No unimodular triangulation:", "Triangulatable:"] {
            assert_eq!(summary_value(&out, claim), None, "{out}");
        }
        assert_eq!(summary_value(&out, "Unknown / incomplete:"), None);
    }
    let (_, out, _) = run(&input, &["--flag", "--all", "--terminal-output=final"]);
    assert_eq!(summary_value(&out, "Triangulatable:"), Some("1"));
    assert_eq!(
        summary_value(&out, "No unimodular triangulation:"),
        Some("0")
    );
}

#[test]
fn different_request_results_are_retained_without_current_query_claims() {
    for parallel in ["--parallel=0", "--parallel=2"] {
        for old_flag_sat in [true, false] {
            let tree = tempfile::tempdir().unwrap();
            let input = tree.path().join("points");
            let checkpoint = tree.path().join("checkpoint");
            fs::write(&input, TRIANGLE).unwrap();
            let settings = Settings::default()
                .with_flag_sat(old_flag_sat)
                .with_goal(Goal::All);
            let session =
                Session::open(Some(&input), None, Some(&checkpoint), Some(settings)).unwrap();
            let old = Row {
                index: 1,
                status: Status::Ok,
                triangulations: u64::from(!old_flag_sat),
                regular: 0,
                flag: 0,
                quadratic: 0,
                seconds: 0.125,
            };
            session.begin(1).unwrap();
            session.finish(old).unwrap();
            session.save().unwrap();
            let changed = if old_flag_sat {
                "--flag-sat=false"
            } else {
                "--flag-sat"
            };
            let (result, out, err) =
                run(&checkpoint, &[changed, parallel, "--terminal-output=final"]);
            let tally = result.unwrap();
            assert_eq!(
                (
                    tally.polytopes,
                    tally.historical,
                    tally.triangulatable,
                    tally.flag
                ),
                (1, 1, 0, 0)
            );
            assert!(err.contains("mixes different requests"));
            assert_eq!(summary_value(&out, "Other-request results:"), Some("1"));
            assert_eq!(summary_value(&out, "Unknown / incomplete:"), None);
            let negative = if old_flag_sat {
                "No unimodular triangulation:"
            } else {
                "No unimodular flag triangulation:"
            };
            assert_eq!(summary_value(&out, negative), Some("0"));
            assert_eq!(
                summary_value(&out, "Average targets found/input:"),
                Some("0.00 (observed)")
            );
            let (_, out, _) = run(
                &checkpoint,
                &[
                    changed,
                    parallel,
                    "--output-format=tsv",
                    "--terminal-output=none",
                ],
            );
            let row: Vec<_> = out.lines().nth(1).unwrap().split('\t').collect();
            assert_eq!(row[1], "historical");
            assert_eq!(row.last(), Some(&"0.1250"));
            assert_eq!(row.len(), if old_flag_sat { 7 } else { 4 });
            assert!(row[2..row.len() - 1].iter().all(|v| *v == "?"));
            // A changed solver/mode is still the original query, and reveals the saved result.
            let original = if old_flag_sat {
                "--flag-sat"
            } else {
                "--flag-sat=false"
            };
            let cli = parse(&[
                checkpoint.to_str().unwrap(),
                original,
                "--solver=cadical",
                "--mode=split",
            ])
            .unwrap();
            let restored =
                Session::open_positional(&checkpoint, None, |s, r| cli.resolve(s, r)).unwrap();
            assert!(restored.result_matches_request(1).unwrap());
            assert_eq!(restored.completed(1).unwrap(), Some(old));
        }
    }
}

#[test]
fn capped_target_average_is_explicitly_observed() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("square");
    fs::write(&input, "[[0,0],[1,0],[1,1],[0,1]]\n").unwrap();
    let (result, out, _) = run(
        &input,
        &["--all", "--max-solutions=1", "--terminal-output=final"],
    );
    assert_eq!(result.unwrap().capped, 1);
    assert_eq!(
        summary_value(&out, "Average targets found/input:"),
        Some("1.00 (observed)")
    );
    assert!(!out.contains("Average Target Solutions/Poly:"));
}

/// The JSON lines of `text`, sorted by index.
fn json_lines(text: &str) -> Vec<serde_json::Value> {
    let mut lines: Vec<serde_json::Value> = text
        .lines()
        .filter(|line| line.starts_with('{'))
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    lines.sort_by_key(|line| line["index"].as_u64().unwrap());
    lines
}

#[test]
fn out_implies_print_triangulations_and_both_are_listed() {
    let help = Cli::command().render_long_help().to_string();
    assert!(help.contains("--print-triangulations") && help.contains("--out"));
    assert!(!parse(&["input"]).unwrap().print_triangulations);
    assert!(
        parse(&["input", "--print-triangulations"])
            .unwrap()
            .print_triangulations
    );
    let implied = parse(&["input", "--out", "file"]).unwrap();
    assert!(implied.print_triangulations);
    assert_eq!(implied.out, Some(PathBuf::from("file")));
    assert!(parse(&["input", "--out=file", "--print-triangulations=false"]).is_err());
}

#[test]
fn printed_triangulations_match_the_counts_in_every_driver() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    // A square, the same square sheared into Z^3, and a polygon without
    // regular-flag restrictions.
    fs::write(
        &input,
        "[[0,0],[1,0],[0,1],[1,1]]\n[[2,0,5],[3,0,5],[2,1,6],[3,1,6]]\n[[0,0],[2,0],[0,2]]\n",
    )
    .unwrap();
    let out = tree.path().join("triangulations.jsonl");
    for filters in [
        &["--all"][..],
        &["--all", "--regular", "--flag"],
        &[],
        &["--flag-sat", "--all"],
    ] {
        let mut previous = None;
        for driver in [
            &["--parallel=0"][..],
            &["--parallel=2"],
            &["--parallel=2", "--terminal-output=none"],
        ] {
            let mut args = vec!["--output-format=tsv", "--out", out.to_str().unwrap()];
            args.extend_from_slice(filters);
            args.extend_from_slice(driver);
            let (result, rows, _) = run(&input, &args);
            assert_eq!(result.unwrap().polytopes, 3);
            // Standard output keeps only the TSV rows.
            assert!(!rows.contains('{'), "{rows}");
            let lines = json_lines(&fs::read_to_string(&out).unwrap());
            assert_eq!(lines.len(), 3);
            let mut rows: Vec<Row> = rows.lines().filter_map(Row::parse).collect();
            rows.sort_by_key(|row| row.index);
            for (line, row) in lines.iter().zip(rows) {
                assert_eq!(line["index"].as_u64(), Some(row.index));
                assert_eq!(line["status"].as_str(), Some(row.status.as_str()));
                let counted = if filters.contains(&"--flag") {
                    row.quadratic
                } else {
                    row.triangulations
                };
                let triangulations = line["triangulations"].as_array().unwrap();
                assert_eq!(
                    triangulations.len() as u64,
                    counted,
                    "{filters:?} {driver:?}"
                );
                let points = line["points"].as_array().unwrap();
                for simplex in triangulations.iter().flat_map(|t| t.as_array().unwrap()) {
                    assert!(
                        simplex
                            .as_array()
                            .unwrap()
                            .iter()
                            .all(|p| p.as_u64().unwrap() < points.len() as u64)
                    );
                }
            }
            // The embedded square is reported in its input coordinates.
            assert_eq!(
                lines[1]["points"],
                serde_json::json!([[2, 0, 5], [3, 0, 5], [2, 1, 6], [3, 1, 6]])
            );
            if filters.contains(&"--all") {
                let mut sets: Vec<String> = lines
                    .iter()
                    .map(|l| {
                        // The order within a line depends on the threads.
                        let mut all: Vec<String> = l["triangulations"]
                            .as_array()
                            .unwrap()
                            .iter()
                            .map(ToString::to_string)
                            .collect();
                        all.sort();
                        all.join(" ")
                    })
                    .collect();
                sets.sort();
                if let Some(previous) = &previous {
                    assert_eq!(previous, &sets);
                }
                previous = Some(sets);
            }
        }
    }
    // Without --out the lines go to standard output after the rows.
    let (result, stdout, _) = run(&input, &["--print-triangulations", "--output-format=tsv"]);
    result.unwrap();
    assert_eq!(json_lines(&stdout).len(), 3);
    let (_, stdout, _) = run(&input, &["--output-format=tsv"]);
    assert!(!stdout.contains('{'));
}

#[test]
fn resumed_runs_append_printed_triangulations_and_old_snapshots_load() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("saved.data");
    let out = tree.path().join("triangulations.jsonl");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let initial = parse(&[
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
        "--terminal-output=none",
    ])
    .unwrap();
    let session =
        Session::open_positional(&input, Some(&checkpoint), |s, r| initial.resolve(s, r)).unwrap();
    assert!(!session.resumed());
    session.begin(1).unwrap();
    let first = crate::job::run(
        1,
        &unitrisat::Matrix::new(2, vec![0, 0, 1, 0, 0, 1]).unwrap(),
        &session.settings(),
    )
    .unwrap();
    session.finish(first).unwrap();
    session.save().unwrap();
    drop(session);
    // The first session's line, followed by a line torn by an interruption.
    fs::write(&out, "{\"index\":1}\n{\"index\":2,\"sta").unwrap();
    // The checkpoint alone restores the destination and appends to it.
    let (result, stdout, _) = run(&checkpoint, &[]);
    assert_eq!(result.unwrap().polytopes, 2);
    assert!(!stdout.contains('{'));
    let text = fs::read_to_string(&out).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 2, "{text}");
    assert_eq!(lines[0], "{\"index\":1}");
    assert_eq!(json_lines(lines[1])[0]["index"], 2);
    // A snapshot written before the options existed still loads, printing
    // nothing.
    let mut saved: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&checkpoint).unwrap()).unwrap();
    let runtime = saved["runtime"].as_object_mut().unwrap();
    assert!(
        runtime
            .remove("print_triangulations")
            .unwrap()
            .as_bool()
            .unwrap()
    );
    assert!(runtime.remove("out").unwrap().is_string());
    fs::write(&checkpoint, saved.to_string()).unwrap();
    let old = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored = Session::open_positional(&checkpoint, None, |s, r| old.resolve(s, r)).unwrap();
    assert!(restored.resumed());
    let runtime = restored.runtime().unwrap();
    assert!(!runtime.print_triangulations && runtime.out.is_none());
    // The output must not overwrite the input or the checkpoint.
    let (result, _, _) = run(&input, &["--out", input.to_str().unwrap()]);
    assert!(result.is_err());
    assert_eq!(fs::read_to_string(&input).unwrap(), TRIANGLE.repeat(2));
}

#[test]
fn out_cannot_name_a_checkpoint_that_does_not_exist_yet() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("F.txt");
    fs::write(&input, TRIANGLE).unwrap();
    // The default checkpoint, written only if the run is interrupted.
    let default = tree.path().join("F.txt.resume.json");
    let (result, out, _) = run(&input, &["--out", default.to_str().unwrap()]);
    let error = result.expect_err("--out on the future checkpoint is refused");
    assert!(error.to_string().contains("--out must not be"), "{error}");
    assert!(out.is_empty() && !default.exists());
    // An explicit checkpoint, under another spelling of the same name.
    let checkpoint = tree.path().join("ck.json");
    let same = tree.path().join(".").join("ck.json");
    let (result, _, _) = run(
        &input,
        &[
            "--checkpoint",
            checkpoint.to_str().unwrap(),
            "--out",
            same.to_str().unwrap(),
        ],
    );
    assert!(result.is_err());
    assert!(!checkpoint.exists());
}

#[test]
fn symmetry_breaking_parses_and_warns_even_with_quiet_output() {
    assert!(!parse(&["input"]).unwrap().search.break_symmetries);
    assert!(
        parse(&["input", "--break-symmetries"])
            .unwrap()
            .search
            .break_symmetries
    );
    assert!(
        !parse(&["input", "--break-symmetries=false"])
            .unwrap()
            .search
            .break_symmetries
    );
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, "[[0,0],[1,0],[1,1],[0,1]]\n").unwrap();
    let (first, _, warning) = run(&input, &["--break-symmetries", "--terminal-output=none"]);
    assert_eq!(first.unwrap().triangulatable, 1);
    assert!(warning.contains("is still decided exactly"), "{warning}");
    assert!(warning.contains("observed lower bounds"), "{warning}");
    let (all, out, warning) = run(
        &input,
        &[
            "--break-symmetries",
            "--all",
            "--terminal-output=none",
            "--output-format=tsv",
        ],
    );
    assert_eq!(all.unwrap().triangulatable, 1);
    assert_eq!(out.lines().find_map(Row::parse).unwrap().triangulations, 2);
    assert!(warning.contains("ignored with --all"), "{warning}");
    assert!(!warning.contains("observed lower bounds"), "{warning}");
}

#[test]
fn resumed_symmetry_override_preserves_the_query_and_completed_rows() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("snapshot");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let session = Session::open(
        Some(&input),
        None,
        Some(&checkpoint),
        Some(Settings::default()),
    )
    .unwrap();
    let old = Row {
        index: 1,
        status: Status::Ok,
        triangulations: 1,
        regular: 0,
        flag: 0,
        quadratic: 0,
        seconds: 0.125,
    };
    session.begin(1).unwrap();
    session.finish(old).unwrap();
    session.save().unwrap();
    let changed = parse(&[checkpoint.to_str().unwrap(), "--break-symmetries"]).unwrap();
    let resumed =
        Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).unwrap();
    assert!(resumed.settings().break_symmetries);
    assert_eq!(resumed.completed(1).unwrap(), Some(old));
    assert!(
        !resumed
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
    resumed.save().unwrap();
    let inherited = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| inherited.resolve(s, r)).unwrap();
    assert!(restored.settings().break_symmetries);
    let disabled = parse(&[checkpoint.to_str().unwrap(), "--break-symmetries=false"]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| disabled.resolve(s, r)).unwrap();
    assert!(!restored.settings().break_symmetries);
    assert_eq!(restored.completed(1).unwrap(), Some(old));
    assert!(
        !restored
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
}

#[test]
fn flag_carrier_parsing_requires_supported_solver_and_unimodular_simplices() {
    assert!(!parse(&["input"]).unwrap().search.flag_carrier);
    let parsed = parse(&["input", "--flag-carrier"]).unwrap();
    assert!(parsed.search.flag_carrier);
    assert!(!parsed.search.flag);
    assert!(
        parsed
            .search
            .settings(ModeArg::Compact, Solver::Picosat)
            .checks_flag()
    );
    assert!(
        !parse(&["input", "--flag-carrier=false"])
            .unwrap()
            .search
            .flag_carrier
    );
    assert!(
        parse(&[
            "input",
            "--flag-carrier",
            "--flag-sat",
            "--regular",
            "--all"
        ])
        .is_ok()
    );
    assert!(parse(&["input", "--flag-carrier", "--simplices=nondegenerate"]).is_err());
    assert!(parse(&["input", "--flag-carrier", "--solver=kissat"]).is_err());
    assert!(
        parse(&[
            "input",
            "--flag-carrier",
            "--regular",
            "--max-regularity-tests=1"
        ])
        .is_ok()
    );
    assert!(parse(&["input", "--flag-carrier", "--max-regularity-tests=1"]).is_err());
}

#[test]
fn flag_carrier_outputs_measured_flag_counts_in_every_mode() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("square");
    fs::write(&input, "[[0,0],[1,0],[1,1],[0,1]]\n").unwrap();
    for mode in ["--mode=split", "--mode=compact"] {
        for regular in ["--regular=false", "--regular"] {
            let (result, out, err) = run(
                &input,
                &[
                    "--flag-carrier",
                    "--all",
                    regular,
                    mode,
                    "--terminal-output=initial,final",
                ],
            );
            let result = result.unwrap();
            assert_eq!(result.flag, 1);
            assert_eq!(result.quadratic, u64::from(regular == "--regular"));
            assert!(err.is_empty(), "{err}");
            assert!(out.contains("carrier SAT + exact check"));
            assert_eq!(summary_value(&out, "Triangulatable:"), None);
            assert_eq!(summary_value(&out, "Regularly Triangulatable:"), None);
            assert_eq!(summary_value(&out, "Flag Triangulatable:"), Some("1"));
            assert_eq!(
                summary_value(&out, "Average targets found/input:"),
                Some("2.00 (observed)")
            );
            let (_, tsv, err) = run(
                &input,
                &[
                    "--flag-carrier",
                    "--all",
                    regular,
                    mode,
                    "--output-format=tsv",
                    "--terminal-output=none",
                ],
            );
            assert!(err.is_empty(), "{err}");
            assert!(!tsv.contains("n_triangulations"));
            assert!(!tsv.contains("n_regular"));
            let columns = tsv.lines().nth(1).unwrap().split('\t').collect::<Vec<_>>();
            assert_eq!(columns[2], "2");
            assert_eq!(columns.len(), if regular == "--regular" { 5 } else { 4 });
            if regular == "--regular" {
                assert_eq!(columns[3], "2");
            }
        }
    }
}

#[test]
fn flag_carrier_rejected_models_prove_only_no_flag_target() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("nonflag");
    // Its unimodular star has a missing four-vertex face, beyond levels 2/3.
    fs::write(&input, "[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]]\n").unwrap();
    for parallel in ["--parallel=0", "--parallel=2"] {
        let (_, out, err) = run(
            &input,
            &[
                "--flag-carrier",
                "--regular",
                "--all",
                "--max-regularity-tests=1",
                parallel,
                "--terminal-output=running,final",
            ],
        );
        // The run's only message.
        assert!(
            err.starts_with("warning: --max-regularity-tests has no effect with --flag-carrier\n")
                && err.matches("warning:").count() == 1,
            "{err}"
        );
        assert_eq!(
            summary_value(&out, "No unimodular flag triangulation:"),
            Some("1")
        );
        assert_eq!(summary_value(&out, "No unimodular triangulation:"), None);
        assert_eq!(summary_value(&out, "Unknown / incomplete:"), None);
        assert_eq!(summary_value(&out, "Flag Triangulatable:"), Some("0"));
        assert_eq!(summary_value(&out, "Quadratic Triangulatable:"), Some("0"));
        assert!(!out.contains("reglimit"));
        if parallel == "--parallel=0" {
            assert_eq!(summary_value(&out, "Non-flag triangulations:"), Some("1"));
        } else {
            assert!(out.contains("NF=1"), "{out}");
        }
    }
}

#[test]
fn resumed_flag_carrier_inherits_overrides_and_marks_changed_request() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("snapshot");
    fs::write(&input, TRIANGLE.repeat(2)).unwrap();
    let session = Session::open(
        Some(&input),
        None,
        Some(&checkpoint),
        Some(Settings::default()),
    )
    .unwrap();
    let old = Row {
        index: 1,
        status: Status::Ok,
        triangulations: 1,
        regular: 0,
        flag: 0,
        quadratic: 0,
        seconds: 0.125,
    };
    session.begin(1).unwrap();
    session.finish(old).unwrap();
    session.save().unwrap();
    let changed = parse(&[checkpoint.to_str().unwrap(), "--flag-carrier"]).unwrap();
    let resumed =
        Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).unwrap();
    assert!(resumed.settings().flag_carrier);
    assert_eq!(resumed.completed(1).unwrap(), Some(old));
    assert!(
        resumed
            .warnings()
            .iter()
            .any(|w| w.contains("--flag-carrier") && w.contains("almost never"))
    );
    assert!(
        resumed
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
    resumed.save().unwrap();
    let inherited = parse(&[checkpoint.to_str().unwrap()]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| inherited.resolve(s, r)).unwrap();
    assert!(restored.settings().flag_carrier);
    let (_, output, warning) = run(
        &checkpoint,
        &["--output-format=tsv", "--terminal-output=none"],
    );
    assert!(
        output
            .lines()
            .any(|line| line.starts_with("1\thistorical\t?\t")),
        "{output}"
    );
    assert!(warning.contains("mixes different requests"));
    let disabled = parse(&[checkpoint.to_str().unwrap(), "--flag-carrier=false"]).unwrap();
    let restored =
        Session::open_positional(&checkpoint, None, |s, r| disabled.resolve(s, r)).unwrap();
    assert!(!restored.settings().flag_carrier);
    assert!(
        !restored
            .warnings()
            .iter()
            .any(|w| w.contains("mixes different requests"))
    );
    for incompatible in ["--simplices=nondegenerate", "--solver=kissat"] {
        let changed = parse(&[checkpoint.to_str().unwrap(), incompatible]).unwrap();
        assert!(Session::open_positional(&checkpoint, None, |s, r| changed.resolve(s, r)).is_err());
    }
}

#[test]
fn short_first_is_saved_and_rejects_other_searches() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    let checkpoint = tree.path().join("saved");
    fs::write(&input, TRIANGLE).unwrap();
    let path = input.to_str().unwrap();
    for (flag, part) in [
        ("--all", "--all"),
        ("--simplices=nondegenerate", "--simplices=unimodular"),
    ] {
        let error = parse(&[path, "--short-first", flag]).unwrap_err();
        assert!(error.to_string().contains("--short-first"), "{error}");
        assert!(error.to_string().contains(part), "{error}");
    }
    let cli = parse(&[path, "--short-first", "--mode=compact"]).unwrap();
    let session =
        Session::open_positional(&input, Some(&checkpoint), |s, r| cli.resolve(s, r)).unwrap();
    assert_eq!(session.settings().short_first, Some(true));
    session.save().unwrap();
    let saved = checkpoint.to_str().unwrap();
    for (flags, expected) in [
        (vec![saved], Some(true)),
        (vec![saved, "--short-first=false"], Some(false)),
    ] {
        let cli = parse(&flags).unwrap();
        let restored =
            Session::open_positional(&checkpoint, None, |s, r| cli.resolve(s, r)).unwrap();
        assert_eq!(restored.settings().short_first, expected);
    }
}

#[test]
fn the_default_mode_depends_on_the_goal_and_an_explicit_one_wins() {
    let tree = tempfile::tempdir().unwrap();
    let input = tree.path().join("points");
    fs::write(&input, TRIANGLE).unwrap();
    let path = input.to_str().unwrap();
    for (flags, expected) in [
        (vec![], Mode::Compact),
        (vec!["--all"], Mode::Compact),
        (vec!["--mode=split"], Mode::Split),
        (vec!["--all", "--mode=compact"], Mode::Compact),
    ] {
        let checkpoint = tree.path().join("saved");
        let cli = parse(&[&[path], flags.as_slice()].concat()).unwrap();
        let session =
            Session::open_positional(&input, Some(&checkpoint), |s, r| cli.resolve(s, r)).unwrap();
        assert_eq!(session.settings().effective_mode(), expected, "{flags:?}");
        session.save().unwrap();
        // A resumed run keeps it, unless told otherwise.
        let saved = checkpoint.to_str().unwrap();
        for (mode, expected) in [(None, expected), (Some("--mode=split"), Mode::Split)] {
            let cli = parse(&[saved].into_iter().chain(mode).collect::<Vec<_>>()).unwrap();
            let resumed =
                Session::open_positional(&checkpoint, None, |s, r| cli.resolve(s, r)).unwrap();
            assert_eq!(resumed.settings().effective_mode(), expected, "{flags:?}");
            // Small candidate sets are tried unless a mode was given.
            assert_eq!(
                resumed.settings().effective_short_first(),
                flags.is_empty() && mode.is_none(),
                "{flags:?} {mode:?}"
            );
        }
        fs::remove_file(&checkpoint).unwrap();
    }
}

#[test]
fn removed_options_say_what_replaces_them() {
    for (args, parts) in [
        (
            &["--mode=incremental"][..],
            [
                "--mode=incremental was removed\n  ",
                "\n  hint: leave out --mode",
            ],
        ),
        (
            &["--mode=serial"],
            [
                "--mode=serial was removed\n  ",
                "\n  hint: leave out --mode, or use --mode=compact",
            ],
        ),
        (
            &["--backend=gpu"],
            [
                "--backend was removed, and with it the GPU support\n  ",
                "\n  hint: leave out --backend\n",
            ],
        ),
        (
            &["--intersection-backend", "cpu"],
            ["--backend was removed", "\n  hint: leave out --backend\n"],
        ),
        (
            &["--mode", "incremental"],
            ["--mode=incremental was removed\n  ", "--mode=split\n"],
        ),
    ] {
        let error = parse(&[&["polytopes.txt"], args].concat()).unwrap_err();
        assert_eq!(error.exit_code(), 2);
        for part in parts {
            assert!(error.to_string().contains(part), "{error}");
        }
    }
}

#[test]
fn small_candidate_sets_are_the_default_for_first_searches_only() {
    for (flags, setting, effective) in [
        (&[][..], None, true),
        (&["--regular", "--flag-sat"], None, true),
        (&["--short-first=false"], Some(false), false),
        (&["--all"], None, false),
        (&["--all", "--short-first=false"], Some(false), false),
        (&["--simplices=nondegenerate"], None, false),
        (&["--mode=compact"], None, false),
        (&["--mode=split", "--short-first"], Some(true), true),
    ] {
        let cli = parse(&[&["polytopes.txt"], flags].concat()).unwrap();
        let settings = cli.search.settings(ModeArg::Auto, Solver::Picosat);
        assert_eq!(settings.short_first, setting, "{flags:?}");
        assert_eq!(settings.effective_short_first(), effective, "{flags:?}");
        assert!(settings.validate().is_ok(), "{flags:?}");
    }
}
