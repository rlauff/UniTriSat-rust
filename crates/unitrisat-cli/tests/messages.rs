//! What a user of the executables sees: text, stream and exit status.

#![allow(
    clippy::disallowed_macros,
    reason = "tests may assert; production code may not"
)]

use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

const TRIANGLE: &str = "0 0\n1 0\n0 1\n";

struct Tree(tempfile::TempDir);

impl Tree {
    fn new() -> Self {
        Self(tempfile::tempdir().unwrap())
    }
    fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }
    fn file(&self, name: &str, text: impl AsRef<[u8]>) -> PathBuf {
        let path = self.path(name);
        fs::write(&path, text).unwrap();
        path
    }
    fn command(&self, args: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_unitrisat"));
        command.current_dir(self.0.path()).args(args);
        command
    }
    /// Exit status, standard output and standard error.
    fn run(&self, args: &[&str]) -> (i32, String, String) {
        texts(self.command(args).output().unwrap())
    }
    /// A quiet run that must fail with nothing on standard output.
    fn fails(&self, status: i32, args: &[&str]) -> String {
        let mut all = args.to_vec();
        all.push("--terminal-output=none");
        let (code, out, err) = self.run(&all);
        assert_eq!(code, status, "{args:?}: {err}");
        assert!(out.is_empty(), "{args:?}: {out}");
        assert!(err.starts_with("error: "), "{args:?}: {err}");
        for word in ["\x1b", "os error", "untagged", "panicked", "Checkpoint"] {
            assert!(!err.contains(word), "{args:?}: {word:?} in {err}");
        }
        err
    }
}

fn texts(output: Output) -> (i32, String, String) {
    (
        output.status.code().unwrap(),
        String::from_utf8(output.stdout).unwrap(),
        String::from_utf8(output.stderr).unwrap(),
    )
}

fn contains(text: &str, parts: &[&str]) {
    for part in parts {
        assert!(text.contains(part), "{part:?} is not in: {text}");
    }
}

#[test]
fn malformed_polytope_files_are_called_invalid() {
    let tree = Tree::new();
    tree.file("points", "0 0\n1 0\nabc 1\n");
    let err = tree.fails(1, &["points"]);
    let mut lines = err.lines();
    let first = lines.next().unwrap();
    assert!(
        first.ends_with("points is not a valid polytope file"),
        "{err}"
    );
    assert_eq!(
        lines.next(),
        Some("  line 3, byte 1: \"abc\" is not an integer")
    );
    assert!(
        lines
            .next()
            .unwrap()
            .starts_with("  expected: one point per line")
    );
    tree.file("binary", b"\x89PNG\r\n\xff\n");
    contains(
        &tree.fails(1, &["binary"]),
        &[
            "not a valid polytope file",
            "line 1, byte 1: not UTF-8 text",
        ],
    );
    tree.file("large", "0 99999999999999999999\n");
    contains(
        &tree.fails(1, &["large"]),
        &["does not fit a 64-bit integer"],
    );
}

#[test]
fn unusable_input_paths_are_named() {
    let tree = Tree::new();
    contains(&tree.fails(1, &["missing"]), &["cannot read missing: "]);
    fs::create_dir(tree.path("dir")).unwrap();
    contains(
        &tree.fails(1, &["dir"]),
        &["dir is a directory, not a polytope file", "  hint: "],
    );
}

#[test]
fn a_file_without_polytopes_is_a_warning() {
    let tree = Tree::new();
    tree.file("empty", "# nothing\n\n");
    let (code, out, err) = tree.run(&["empty", "--output-format=tsv", "--terminal-output=none"]);
    assert_eq!((code, out.lines().count()), (0, 1));
    assert!(
        err.starts_with("warning: ") && err.contains("empty contains no polytopes"),
        "{err}"
    );
}

#[test]
fn usage_errors_say_what_to_write_instead() {
    let tree = Tree::new();
    tree.file("points", TRIANGLE);
    for (args, parts) in [
        (
            &["points", "--regualr"][..],
            &[
                "'--regualr'",
                "\n  hint: a similar argument exists: '--regular'",
            ][..],
        ),
        (
            &["points", "--parallel", "2"],
            &["hint: write --parallel=2"],
        ),
        (
            &["--find-all", "true", "points"],
            &["hint: write --find-all=true"],
        ),
        (&["points", "other"], &["'other'", "only one input file"]),
        (
            &["points", "--parallel=x"],
            &["'x' for '--parallel", "expected a whole number"],
        ),
        (
            &["points", "--max-solutions=99999999999999999999"],
            &["too large"],
        ),
        (
            &["points", "--timeout=nan"],
            &["expected a number of seconds"],
        ),
        (
            &["points", "--regular-learn"],
            &["--regular-learn requires --regular"],
        ),
        (
            &["points", "--short-first", "--all"],
            &["--short-first cannot be combined with --all\n  "],
        ),
        (
            &["points", "--max-regularity-tests=3"],
            &["--max-regularity-tests requires"],
        ),
        (
            &["points", "--out=x", "--print-triangulations=false"],
            &["--out cannot be combined"],
        ),
    ] {
        contains(&tree.fails(2, args), parts);
    }
    #[cfg(not(windows))]
    contains(
        &tree.fails(2, &["points", "--solver=kissat", "--all"]),
        &[
            "--solver=kissat cannot be combined with --all\n  Kissat",
            "\n  hint: use --solver=",
        ],
    );
    let (code, out, err) = tree.run(&["--help"]);
    assert_eq!((code, err.as_str()), (0, ""));
    contains(
        &out,
        &["one point per line", "[[0,0],[1,0],[0,1]]", "Exit status:"],
    );
}

#[test]
fn failed_polytopes_are_reported_and_summed_up() {
    let tree = Tree::new();
    tree.file("points", format!("{TRIANGLE}\n3 4\n\n{TRIANGLE}\n5 5\n"));
    for parallel in ["--parallel=0", "--parallel=2"] {
        let (code, out, err) = tree.run(&[
            "points",
            "--output-format=tsv",
            "--terminal-output=none",
            parallel,
        ]);
        assert_eq!((code, out.lines().count()), (1, 3), "{out}");
        contains(
            &err,
            &[
                "error: polytope 2 (line 5) failed: the polytope is a single point\n",
                "error: polytope 4 (line 11) failed: ",
                "error: 2 of 4 polytopes failed: 2, 4\n  ",
                "\n  hint: ",
            ],
        );
    }
    // One polytope needs no summary.
    tree.file("point", "3 4\n");
    assert_eq!(tree.fails(1, &["point"]).lines().count(), 1);
}

#[test]
fn timeouts_are_summed_up_as_lower_bounds() {
    let tree = Tree::new();
    let mut simplex = String::from("0 0 0 0\n");
    for i in 0..4 {
        let row: Vec<_> = (0..4).map(|j| if i == j { "4" } else { "0" }).collect();
        simplex.push_str(&row.join(" "));
        simplex.push('\n');
    }
    tree.file("points", format!("{TRIANGLE}\n{simplex}"));
    let (code, _, err) = tree.run(&[
        "points",
        "--all",
        "--timeout=0.05",
        "--terminal-output=none",
    ]);
    assert_eq!(code, 0, "{err}");
    contains(
        &err,
        &[
            "warning: 1 of 2 polytopes stopped at --timeout=0.05: 2\n",
            "\n  their counts are lower bounds\n  hint: ",
        ],
    );
}

#[test]
fn a_timeout_in_the_lattice_point_listing_is_a_timeout() {
    // A thin tetrahedron with 3 * 10^10 lines in its bounding box.
    let tree = Tree::new();
    tree.file("thin", "[[0,0,0],[2,30037000500,0],[0,2,0],[0,0,2]]\n");
    for more in [&[][..], &["--out=found"][..], &["--all"][..]] {
        let mut args = vec!["thin", "--timeout=0.05", "--terminal-output=none"];
        args.extend_from_slice(more);
        let (code, _, err) = tree.run(&args);
        assert_eq!(code, 0, "{err}");
        contains(&err, &["warning: the search stopped at --timeout=0.05"]);
    }
}

#[test]
fn output_and_checkpoint_paths_are_named() {
    let tree = Tree::new();
    tree.file("points", TRIANGLE);
    fs::create_dir(tree.path("dir")).unwrap();
    for (args, parts) in [
        (
            &["points", "--out=dir"][..],
            &["--out must name a file", "dir is a directory"][..],
        ),
        (
            &["points", "--out=points"],
            &["--out must not be the input file"],
        ),
        (
            &["points", "--out=points.resume.json"],
            &["--out must not be", "points.resume.json"],
        ),
        (
            &["points", "--out=none/x"],
            &["cannot write the --out file "],
        ),
        (
            &["points", "--checkpoint=points"],
            &["the checkpoint must not be the input file "],
        ),
        (
            &["points", "--checkpoint=dir"],
            &["the checkpoint must be a file", "is a directory"],
        ),
        (
            &["points", "--checkpoint=none/x"],
            &["cannot open the checkpoint directory "],
        ),
    ] {
        contains(&tree.fails(1, args), parts);
    }
    // An earlier file at the place of the checkpoint is not lost silently.
    tree.file("notes", "text");
    let (code, _, err) = tree.run(&["points", "--checkpoint=notes", "--terminal-output=none"]);
    assert_eq!(code, 0);
    contains(
        &err,
        &[
            "warning: ",
            "notes exists and will be replaced",
            "--checkpoint",
        ],
    );
    assert_eq!(fs::read_to_string(tree.path("notes")).unwrap(), "text");
}

#[test]
fn unusable_checkpoints_say_why() {
    let tree = Tree::new();
    let input = tree.file("points", TRIANGLE);
    let checkpoint = tree.path("saved.json");
    let session = unitrisat_cli::resume::Session::open(
        Some(&input),
        None,
        Some(&checkpoint),
        Some(unitrisat::Settings::default()),
    )
    .unwrap();
    session.save().unwrap();
    let good = fs::read_to_string(&checkpoint).unwrap();
    let (code, _, err) = tree.run(&["saved.json", "--terminal-output=none"]);
    assert_eq!((code, err.as_str()), (0, ""));
    let version = "\"version\": 3";
    assert!(good.contains(version));
    for (text, part) in [
        (
            good.replace(version, "\"version\": 9"),
            "a newer version of unitrisat (checkpoint format 9",
        ),
        (
            good.replace(version, "\"version\": 3, \"extra\": 1"),
            "unknown field `extra`",
        ),
        (good.replace("picosat", "foosat"), "unknown search options"),
        (
            good.replace("\"total\": 1", "\"total\": 2"),
            "it counts 2 polytopes",
        ),
        (good.split_at(good.len() / 2).0.to_owned(), "ends too early"),
    ] {
        fs::write(&checkpoint, text).unwrap();
        contains(
            &tree.fails(1, &["saved.json"]),
            &[
                "error: cannot resume from the checkpoint ",
                "saved.json\n  ",
                part,
                "\n  hint: ",
            ],
        );
    }
    for text in ["{\"a\": 1}", "{ nope"] {
        fs::write(&checkpoint, text).unwrap();
        contains(
            &tree.fails(1, &["saved.json"]),
            &["neither a polytope file nor a unitrisat checkpoint"],
        );
    }
    fs::write(&checkpoint, &good).unwrap();
    fs::write(&input, format!("{TRIANGLE}\n{TRIANGLE}")).unwrap();
    contains(
        &tree.fails(1, &["saved.json"]),
        &["has changed since the checkpoint was written"],
    );
    fs::remove_file(&input).unwrap();
    contains(
        &tree.fails(1, &["saved.json"]),
        &[
            "it is the input file of the checkpoint saved.json",
            "\n  hint: ",
        ],
    );
}

#[test]
fn warnings_are_printed_once_per_run() {
    let tree = Tree::new();
    tree.file("points", format!("{TRIANGLE}\n").repeat(3));
    let run = |args: &[&str]| {
        let mut all = vec!["points", "--terminal-output=none"];
        all.extend(args);
        let (code, _, err) = tree.run(&all);
        assert_eq!(code, 0, "{err}");
        assert_eq!(err.matches("warning: ").count(), 1, "{err}");
        err
    };
    contains(&run(&["--break-symmetries"]), &["lower bounds\n  "]);
    contains(
        &run(&["--flag", "--flag-sat"]),
        &["--flag is redundant with --flag-sat\n  "],
    );
    if !cfg!(feature = "cuda") {
        contains(
            &run(&["--backend=gpu"]),
            &["built without GPU support\n  ", "\n  hint: "],
        );
    }
}

#[test]
#[cfg(unix)]
fn interrupts_say_how_to_resume() {
    use std::process::Stdio;
    let tree = Tree::new();
    let simplex = "0 0 0 0\n4 0 0 0\n0 4 0 0\n0 0 4 0\n0 0 0 4\n";
    tree.file("my points", format!("{TRIANGLE}\n{simplex}"));
    // The TSV row of the first polytope shows that the handler is installed.
    let mut child = tree
        .command(&[
            "my points",
            "--all",
            "--output-format=tsv",
            "--terminal-output=none",
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut out = std::io::BufReader::new(child.stdout.take().unwrap());
    let mut line = String::new();
    while !line.contains("ok") {
        assert_ne!(std::io::BufRead::read_line(&mut out, &mut line).unwrap(), 0);
    }
    let status = Command::new("kill")
        .args(["-INT", &child.id().to_string()])
        .status()
        .unwrap();
    assert!(status.success());
    let (code, _, err) = texts(child.wait_with_output().unwrap());
    assert_eq!(code, 130, "{err}");
    contains(
        &err,
        &[
            "\nwarning: interrupted after 1 of 2 polytopes\n  ",
            "\n  hint: resume with: unitrisat '",
            "my points.resume.json'\n",
        ],
    );
}

#[test]
#[cfg(target_os = "linux")]
fn a_full_device_is_an_output_error() {
    let tree = Tree::new();
    tree.file("points", TRIANGLE);
    contains(
        &tree.fails(1, &["points", "--out=/dev/full"]),
        &["cannot write the --out file /dev/full: "],
    );
}

fn bridge(request: &Path, response: &Path) -> (i32, String, String) {
    texts(
        Command::new(env!("CARGO_BIN_EXE_unitrisat-julia"))
            .arg("--request")
            .arg(request)
            .arg("--response")
            .arg(response)
            .output()
            .unwrap(),
    )
}

#[test]
fn the_julia_bridge_names_files_and_polytopes() {
    let tree = Tree::new();
    let input = tree.file("points", "0 0\n1 0\nabc 1\n");
    let request = |path: &Path| {
        let text = serde_json::json!({"protocol": 1, "threads": 1,
            "input": {"kind": "file", "path": path},
            "settings": {"backend": "cpu", "unimodular": true, "regular": false, "flag": false,
                "find_all": false, "keep": "none", "solver": "picosat", "mode": "serial",
                "max_solutions": null, "max_regularity_tests": null}});
        tree.file("request.json", text.to_string())
    };
    let response = tree.path("response.json");
    let (code, out, err) = bridge(&request(&input), &response);
    assert_eq!((code, out.as_str()), (1, ""));
    contains(
        &err,
        &[
            "error: ",
            "points is not a valid polytope file\n  line 3, byte 1: ",
        ],
    );
    assert!(!err.contains("--help"), "{err}");
    fs::write(&input, format!("{TRIANGLE}\n3 4\n")).unwrap();
    let (code, _, err) = bridge(&request(&input), &response);
    assert_eq!(code, 1);
    contains(&err, &["error: polytope 2 failed: ", "a single point"]);
    let (code, _, err) = bridge(&tree.path("missing.json"), &response);
    assert_eq!(code, 1);
    contains(
        &err,
        &["error: cannot read the request file ", "missing.json: "],
    );
}
