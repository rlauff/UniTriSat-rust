use super::*;
use unitrisat::input::PointRecords;

fn parse_error(text: &str) -> String {
    let error = PointRecords::new(text.as_bytes())
        .find_map(Result::err)
        .expect("the text is malformed");
    input_text(Path::new("a"), &error)
}

#[test]
fn details_are_indented_and_only_prefixes_are_coloured() {
    let text = "a is wrong\nline 1\nhint: fix it";
    assert_eq!(
        render(Level::Error, text, false),
        "error: a is wrong\n  line 1\n  hint: fix it\n"
    );
    assert_eq!(
        render(Level::Warning, text, true),
        "\x1b[1m\x1b[33mwarning:\x1b[0m a is wrong\n  line 1\n  \x1b[32mhint:\x1b[0m fix it\n"
    );
    assert!(!colour(false));
}

#[test]
fn malformed_input_names_file_place_and_format() {
    let text = parse_error("0 0\n1 0\nabc 1\n");
    assert!(
        text.starts_with(
            "a is not a valid polytope file\nline 3, byte 1: \"abc\" is not an integer\nexpected: one point per line"
        ),
        "{text}"
    );
    assert!(parse_error("1,2\n").contains("hint: separate the coordinates by blanks"));
    assert!(parse_error("\u{feff}0 0\n").contains("hint: save the file without a byte order mark"));
    let ragged = parse_error("0 0\n1 0 3\n");
    assert!(
        ragged.contains("line 2: this point has 3 coordinates"),
        "{ragged}"
    );
    assert!(
        ragged.contains("hint: separate polytopes by a blank line"),
        "{ragged}"
    );
    let long = parse_error(&"x".repeat(100_000));
    assert!(long.len() < 500, "{long}");
    for text in ["[[0,0],[1,0]\n", "[0,1]\n", "[[]]\n", "[[0,0]] x\n"] {
        let text = parse_error(text);
        assert!(
            text.contains("line 1, byte ") && text.contains("expected: "),
            "{text}"
        );
        assert!(
            text.contains(" is missing") || text.contains("unexpected text"),
            "{text}"
        );
    }
}

#[test]
fn the_described_formats_are_accepted() {
    let text = "0 0\n1 0\n0 1\n\n0 0\n1 0\n0 1\n# comment\n[[0,0],[1,0],[0,1]]\n";
    assert_eq!(
        PointRecords::new(text.as_bytes())
            .filter_map(Result::ok)
            .count(),
        3
    );
}

#[test]
fn system_errors_lose_their_number() {
    let error = io::Error::other("No such file or directory (os error 2) at path \"/x/.tmp1\"");
    assert_eq!(io_text(&error), "No such file or directory");
    assert_eq!(io_text(&io::Error::other("plain")), "plain");
}

#[test]
fn lists_are_short_and_names_are_harmless() {
    assert_eq!(index_list(&[2, 5]), "2, 5");
    let many: Vec<u64> = (1..=12).collect();
    assert_eq!(
        index_list(&many),
        "1, 2, 3, 4, 5, 6, 7, 8, 9, 10 and 2 more"
    );
    assert_eq!(shown(Path::new("a\nb\x1b[2J")), "a\\nb\\u{1b}[2J");
}

#[test]
#[cfg(unix)]
fn suggested_commands_quote_unusual_names() {
    assert_eq!(shell_word(Path::new("/w/a-1.txt")), "/w/a-1.txt");
    assert_eq!(shell_word(Path::new("/w/a b's")), r"'/w/a b'\''s'");
}

#[test]
fn failed_polytopes_are_named_with_their_line() {
    let error = JobError::Panic("boom".into());
    let text = failure(3, 17, &error);
    assert!(
        text.starts_with("polytope 3 (line 17) failed: internal error (boom)\nhint: this is a bug"),
        "{text}"
    );
}

#[test]
fn usage_errors_share_the_style() {
    let parse = |args: &[&str]| crate::cli::Cli::try_parse_input_from(args).unwrap_err();
    for args in [
        &["unitrisat", "a", "--regualr"][..],
        &["unitrisat", "a", "--parallel", "2"],
    ] {
        let text = render_usage(&parse(args), false);
        assert!(
            text.starts_with("error: ") && text.contains("\n  hint: "),
            "{text}"
        );
        assert!(!text.contains('\x1b') && !text.contains("tip:"), "{text}");
        let text = render_usage(&parse(args), true);
        assert!(
            text.starts_with(ERROR) && text.contains(&format!("\n  {HINT} ")),
            "{text}"
        );
        assert!(!text.contains("tip:"), "{text}");
    }
}
