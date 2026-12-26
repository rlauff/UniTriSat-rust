//! The errors, warnings and hints that the executables print to standard
//! error, in one style:
//!
//! ```text
//! error: points.txt is not a valid polytope file
//!   line 3, byte 1: "abc" is not an integer
//!   hint: ...
//! ```
//!
//! A message is a plain string: its first line says what went wrong and names
//! the file or option, the other lines are details, and lines that start with
//! `hint: ` suggest a next step. [`render`] adds prefix, indentation and
//! colour. The `Display` texts of [`CliError`](crate::cli::CliError) and
//! [`ResumeError`](crate::resume::ResumeError) are such messages.

use crate::job::JobError;
use std::{
    fmt::Write as _,
    io::{self, Write},
    path::Path,
};
use unitrisat::{ErrorKind, input::InputError};

/// What a polytope file looks like.
const FORMAT: &str =
    "expected: one point per line with integer coordinates and a blank line between polytopes,
          or one polytope per line as [[0,0],[1,0],[0,1]] (see --help)";

/// Where bugs are reported.
const ISSUES: &str = concat!(env!("CARGO_PKG_REPOSITORY"), "/issues");

/// The severity of a message.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    /// The run or a polytope failed.
    Error,
    /// The run goes on, but the user should know.
    Warning,
}

/// Whether the environment asks for no colour (<https://no-color.org>).
pub(crate) fn no_color() -> bool {
    std::env::var_os("NO_COLOR").is_some_and(|value| !value.is_empty())
}

/// Whether messages to a stream are coloured: only on a terminal, unless
/// `NO_COLOR` is set or the terminal is `dumb`.
pub fn colour(terminal: bool) -> bool {
    terminal && !no_color() && std::env::var_os("TERM").is_none_or(|term| term != "dumb")
}

const ERROR: &str = "\x1b[1m\x1b[31merror:\x1b[0m";
const HINT: &str = "\x1b[32mhint:\x1b[0m";

/// `text` with its second and later lines indented, and no final newline.
pub(crate) fn indented(text: &str) -> String {
    text.trim_end().replace('\n', "\n  ")
}

/// The message as printed, final newline included.
pub fn render(level: Level, text: &str, colour: bool) -> String {
    let prefix = match (level, colour) {
        (Level::Error, false) => "error:",
        (Level::Error, true) => ERROR,
        (Level::Warning, false) => "warning:",
        (Level::Warning, true) => "\x1b[1m\x1b[33mwarning:\x1b[0m",
    };
    let body = indented(text);
    let body = if colour {
        body.replace("\n  hint:", &format!("\n  {HINT}"))
    } else {
        body
    };
    format!("{prefix} {body}\n")
}

/// The text of a usage error of the argument parser, with its tips called
/// hints as everywhere else.
pub fn render_usage(error: &clap::Error, colour: bool) -> String {
    let text = error.render();
    if colour {
        let text = text
            .ansi()
            .to_string()
            .replace("\n  \x1b[32mtip:\x1b[0m", &format!("\n  {HINT}"))
            .replace("\n  hint:", &format!("\n  {HINT}"));
        // clap leaves the messages written here without colour.
        match text.strip_prefix("error:") {
            Some(rest) => format!("{ERROR}{rest}"),
            None => text,
        }
    } else {
        text.to_string().replace("\n  tip:", "\n  hint:")
    }
}

/// The diagnostic stream of a run: plain writes pass through.
pub(crate) struct Diagnostics<'a, E> {
    inner: &'a mut E,
    colour: bool,
}

impl<'a, E: Write> Diagnostics<'a, E> {
    pub(crate) fn new(inner: &'a mut E, terminal: bool) -> Self {
        Self {
            inner,
            colour: colour(terminal),
        }
    }

    pub(crate) fn message(&mut self, level: Level, text: &str) -> io::Result<()> {
        self.inner
            .write_all(render(level, text, self.colour).as_bytes())
    }
}

impl<E: Write> Write for Diagnostics<'_, E> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.inner.write(bytes)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// `path` for a message: control characters are escaped, so that a file name
/// cannot break the layout or control the terminal.
pub(crate) fn shown(path: &Path) -> String {
    let mut text = String::new();
    for c in path.display().to_string().chars() {
        if c.is_control() {
            let _ = write!(text, "{}", c.escape_default());
        } else {
            text.push(c);
        }
    }
    text
}

/// `path` as one shell word.
pub(crate) fn shell_word(path: &Path) -> String {
    let text = path.display().to_string();
    let plain = |c: char| c.is_alphanumeric() || "/._-+=:@%,\\".contains(c);
    if cfg!(windows) {
        if text.chars().all(plain) {
            text
        } else {
            format!("\"{text}\"")
        }
    } else if !text.is_empty() && text.chars().all(|c| plain(c) && c != '\\') {
        text
    } else {
        format!("'{}'", text.replace('\'', r"'\''"))
    }
}

/// The text of an I/O error without the error number (and without the name
/// of a temporary file that `tempfile` adds after it).
pub(crate) fn io_text(error: &io::Error) -> String {
    let text = error.to_string();
    match text.split_once(" (os error ") {
        Some((reason, _)) => reason.to_owned(),
        None => text,
    }
}

/// At most 40 characters of `token`.
fn shortened(token: &str) -> String {
    match token.char_indices().nth(40) {
        Some((end, _)) => format!("{}...", token.get(..end).unwrap_or_default()),
        None => token.to_owned(),
    }
}

/// The message for a polytope file that cannot be used.
pub(crate) fn input_text(path: &Path, error: &InputError) -> String {
    let path = shown(path);
    let read_error = |error: &InputError| {
        std::error::Error::source(error)
            .and_then(|source| source.downcast_ref::<io::Error>())
            .map(io_text)
    };
    if let Some(source) = read_error(error) {
        return format!("cannot read {path}: {source}");
    }
    let mut text = format!("{path} is not a valid polytope file\n");
    let _ = match error {
        InputError::InvalidInteger {
            line,
            column,
            token,
            ..
        } => {
            let hint = if token.starts_with('\u{feff}') {
                "\nhint: save the file without a byte order mark"
            } else if token.contains(',') {
                "\nhint: separate the coordinates by blanks instead of commas"
            } else {
                ""
            };
            write!(
                text,
                "line {line}, byte {column}: {:?} is not an integer\n{FORMAT}{hint}",
                shortened(token)
            )
        }
        InputError::IntegerOverflow {
            line,
            column,
            token,
            ..
        } => write!(
            text,
            "line {line}, byte {column}: {} does not fit a 64-bit integer",
            shortened(token)
        ),
        InputError::Ragged {
            line,
            expected,
            actual,
            ..
        } => write!(
            text,
            "line {line}: this point has {actual} coordinates, but the polytope starts with a point of {expected}\nhint: separate polytopes by a blank line"
        ),
        InputError::Syntax {
            line,
            column,
            expected,
            ..
        } => {
            let problem = if *expected == "the end of the line" {
                "unexpected text after the last ']'".to_owned()
            } else {
                format!("{expected} is missing")
            };
            write!(
                text,
                "line {line}, byte {column}: {problem}\n{FORMAT}\nhint: a polytope written as a list must be complete on one line"
            )
        }
        InputError::TooLarge { .. } => write!(text, "{error}"),
        _ => write!(text, "{error}\n{FORMAT}"),
    };
    text
}

/// The message for a file that starts like a checkpoint but is none.
pub(crate) fn not_a_checkpoint(path: &Path, detail: &str) -> String {
    format!(
        "{} is neither a polytope file nor a unitrisat checkpoint\n{detail}a file that starts with '{{' is read as the checkpoint of an interrupted run\n{FORMAT}",
        shown(path)
    )
}

/// The message for a polytope whose search failed.
pub(crate) fn failure(index: u64, line: u64, error: &JobError) -> String {
    let report = format!("hint: this is a bug; please report it with this polytope at {ISSUES}");
    let reason = match error {
        JobError::Search(error) => {
            let mut cause: &dyn std::error::Error = error;
            while let Some(inner) = cause.source() {
                cause = inner;
            }
            match error.kind() {
                ErrorKind::Settings | ErrorKind::Input | ErrorKind::Unsupported => {
                    cause.to_string()
                }
                ErrorKind::Internal => {
                    format!("internal error ({})\n{report}", error_chain(error))
                }
                _ => error_chain(error),
            }
        }
        JobError::Panic(text) => format!("internal error ({text})\n{report}"),
        JobError::Stopped => error.to_string(),
    };
    format!("polytope {index} (line {line}) failed: {reason}")
}

/// `error` and its causes, separated by colons.
pub(crate) fn error_chain(error: &dyn std::error::Error) -> String {
    let mut text = error.to_string();
    let mut cause = error.source();
    while let Some(inner) = cause {
        let _ = write!(text, ": {inner}");
        cause = inner.source();
    }
    text
}

/// The first ten of `indices`, and how many more there are.
pub(crate) fn index_list(indices: &[u64]) -> String {
    const SHOWN: usize = 10;
    let mut text = indices
        .iter()
        .take(SHOWN)
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ");
    let more = indices.len().saturating_sub(SHOWN);
    if more > 0 {
        let _ = write!(text, " and {more} more");
    }
    text
}

/// Replaces the panic output of the standard library by a message in the
/// style of this module.
pub fn install_panic_hook() {
    std::panic::set_hook(Box::new(|info| {
        let payload = info.payload_as_str().unwrap_or("no message");
        let place = info
            .location()
            .map(|place| format!(" ({place})"))
            .unwrap_or_default();
        let mut err = io::stderr();
        let terminal = io::IsTerminal::is_terminal(&err);
        let text = format!(
            "unitrisat has an internal error\n{payload}{place}\nhint: this is a bug; please report it with the input file at {ISSUES}"
        );
        let _ = err.write_all(render(Level::Error, &text, colour(terminal)).as_bytes());
    }));
}

#[cfg(test)]
mod tests;
