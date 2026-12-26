//! Direct file-based triangulation searches with human or TSV output.

use crate::display::{Reporter, TerminalOutput};
use crate::job::{self, IntersectionBackend, Mode, Row, Settings, Status, TSV_HEADER, Target};
use crate::message::{self, Diagnostics, Level};
use crate::resume::{ResumeError, RuntimeOptions, Session};
use crate::triangulations::{Collector, Printer};
use clap::{Args, CommandFactory, FromArgMatches, Parser, ValueEnum, parser::ValueSource};
use std::{
    collections::BTreeSet,
    ffi::OsString,
    io::{self, Write},
    num::{NonZeroU64, NonZeroUsize},
    path::PathBuf,
    time::Duration,
};
use unitrisat::{
    Goal, KissatConflict, SettingsError, Simplices as SimplicesKind, Solver as SatSolver,
    input::{self, InputError},
};

const EXIT_STATUS: &str = "\
Exit status: 0 on success (also if a search hit a limit), 1 if a polytope failed or the run
could not go on, 2 for a usage error, 130 if Ctrl+C stopped the run.";

/// Exact triangulation searches for every polytope in an input file.
#[derive(Clone, Debug, Parser)]
#[command(name = "unitrisat", version, about, after_long_help = EXIT_STATUS)]
pub struct Cli {
    /// Polytope file, or the checkpoint of an interrupted run (detected automatically).
    ///
    /// A polytope file has one point per line, given by integer coordinates
    /// separated by blanks, and a blank line between polytopes. Instead, a line can
    /// hold one whole polytope as `[[0,0],[1,0],[0,1]]`; such a list cannot continue on
    /// the next line. Lines that start with # are comments. A file that starts with { is read as a checkpoint.
    #[arg(value_name = "FILE", required = true)]
    pub input: Option<PathBuf>,
    /// Write interrupted-run state to this file (default: FILE.resume.json).
    #[arg(long, value_name = "FILE")]
    pub checkpoint: Option<PathBuf>,
    /// Output sections: initial,running,table,final, or all/none.
    #[arg(long, value_name = "SECTIONS", default_value = "all", value_parser = TerminalOutput::parse)]
    pub terminal_output: TerminalOutput,
    /// Human-readable progress and summaries, or machine-readable TSV rows.
    #[arg(long, value_enum, default_value_t = OutputFormat::Human)]
    pub output_format: OutputFormat,
    /// Process N polytopes concurrently (bare flag: 4; 0 disables). Results are emitted in
    /// completion order with their original input indices.
    #[arg(long, value_name = "N", num_args = 0..=1, default_missing_value = "4", require_equals = true, value_parser = whole_number::<usize>)]
    pub parallel: Option<usize>,
    /// Print every target triangulation found (exactly those counted as the
    /// requested type) as one JSON line per completed polytope: its index,
    /// status, lattice points in input coordinates and triangulations as
    /// simplices of point indices. Polytopes completed in an earlier session
    /// of a resumed run are not printed again.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub print_triangulations: bool,
    /// Write the --print-triangulations lines to FILE instead of standard
    /// output (implies --print-triangulations). A new run truncates FILE; a
    /// resumed run appends to it.
    #[arg(long, value_name = "FILE")]
    pub out: Option<PathBuf>,
    /// Search options.
    #[command(flatten)]
    pub search: SearchArgs,
    #[arg(skip)]
    explicit: BTreeSet<String>,
    #[arg(skip)]
    parsed_search: Option<SearchArgs>,
    #[arg(skip)]
    parsed_runtime: Option<RuntimeOptions>,
}

impl Cli {
    /// Parse direct file arguments without rewriting their meaning.
    pub fn try_parse_input_from<I, T>(args: I) -> Result<Self, clap::Error>
    where
        I: IntoIterator<Item = T>,
        T: Into<OsString> + Clone,
    {
        let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
        let matches = Self::command()
            .try_get_matches_from(&args)
            .map_err(|error| explain_extra_argument(error, &args))?;
        let mut cli = Self::from_arg_matches(&matches)?;
        cli.explicit = matches
            .ids()
            .filter(|id| matches.value_source(id.as_str()) == Some(ValueSource::CommandLine))
            .map(ToString::to_string)
            .collect();
        if cli.explicit.contains("out") {
            if cli.explicit.contains("print_triangulations") && !cli.print_triangulations {
                return Err(clap::Error::raw(
                    clap::error::ErrorKind::ArgumentConflict,
                    "--out cannot be combined with --print-triangulations=false\n",
                ));
            }
            cli.print_triangulations = true;
            cli.explicit.insert("print_triangulations".into());
        }
        cli.parsed_search = Some(cli.search.clone());
        cli.parsed_runtime = Some(cli.runtime_values());
        let snapshot = cli
            .input
            .as_deref()
            .is_some_and(|p| crate::resume::is_checkpoint(p).unwrap_or(false));
        if !snapshot {
            let settings = cli.search.settings(ModeArg::Auto, Solver::Picosat);
            settings.validate().map_err(|error| {
                clap::Error::raw(
                    clap::error::ErrorKind::ArgumentConflict,
                    format!("{}\n", message::indented(&settings_message(&error))),
                )
            })?;
            if settings.max_regularity_tests.is_some()
                && !(settings.regular && settings.checks_flag())
            {
                return Err(clap::Error::raw(
                    clap::error::ErrorKind::ArgumentConflict,
                    format!("{REGULARITY_TESTS_MESSAGE}\n"),
                ));
            }
        }
        Ok(cli)
    }
    fn runtime_values(&self) -> RuntimeOptions {
        RuntimeOptions {
            parallel: self.parallel.and_then(NonZeroUsize::new),
            terminal_output: self.terminal_output,
            output_format: self.output_format,
            print_triangulations: self.print_triangulations,
            out: self.out.clone(),
        }
    }

    fn resolve(
        &self,
        saved: Option<Settings>,
        mut runtime: RuntimeOptions,
    ) -> Result<(Settings, RuntimeOptions), ResumeError> {
        let values = self.search.settings(ModeArg::Auto, Solver::Picosat);
        let baseline = self
            .parsed_search
            .as_ref()
            .map(|s| s.settings(ModeArg::Auto, Solver::Picosat))
            .unwrap_or_default();
        let mut settings = saved.unwrap_or(values);
        macro_rules! override_field {
            ($key:literal, $field:ident) => {
                if self.explicit.contains($key) || values.$field != baseline.$field {
                    settings.$field = values.$field;
                }
            };
        }
        override_field!("intersection_backend", intersection_backend);
        override_field!("simplices", simplices);
        override_field!("mode", mode);
        override_field!("solver", solver);
        override_field!("all", goal);
        override_field!("regular", regular);
        override_field!("regular_learn", regular_learn);
        override_field!("flag", flag);
        override_field!("flag_sat", flag_sat);
        override_field!("flag_carrier", flag_carrier);
        override_field!("break_symmetries", break_symmetries);
        override_field!("short_first", short_first);
        override_field!("max_solutions", max_solutions);
        override_field!("max_regularity_tests", max_regularity_tests);
        override_field!("timeout", timeout);
        let values = self.runtime_values();
        let baseline = self.parsed_runtime.clone().unwrap_or_default();
        if saved.is_none() {
            runtime = values.clone();
        }
        macro_rules! runtime_field {
            ($key:literal, $field:ident) => {
                if self.explicit.contains($key) || values.$field != baseline.$field {
                    runtime.$field = values.$field.clone();
                }
            };
        }
        runtime_field!("parallel", parallel);
        runtime_field!("terminal_output", terminal_output);
        runtime_field!("output_format", output_format);
        runtime_field!("print_triangulations", print_triangulations);
        runtime_field!("out", out);
        // Saved absolute, so a resumed run finds it from any directory.
        runtime.out = runtime.out.map(std::path::absolute).transpose()?;
        Ok((settings, runtime))
    }
}

/// Standard output format.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OutputFormat {
    /// Live progress, timing table and final counts.
    Human,
    /// Tab-separated result rows; reports go to standard error.
    Tsv,
}

/// How the triangulations are enumerated. The variant docs are the `--mode`
/// help texts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, ValueEnum)]
pub enum ModeArg {
    /// Compact; with --all, split if there are several threads and enough memory.
    Auto,
    /// One solver on the full formula.
    Serial,
    /// The compact formula split by the central simplices over the threads.
    Split,
    /// One solver on a formula linear in the number of simplices.
    Compact,
}

impl From<ModeArg> for Mode {
    fn from(mode: ModeArg) -> Self {
        match mode {
            ModeArg::Auto => Self::Auto,
            ModeArg::Serial => Self::Serial,
            ModeArg::Split => Self::Split,
            ModeArg::Compact => Self::Compact,
        }
    }
}

/// Where simplex intersections are computed. The variant docs are the
/// `--backend` help texts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, ValueEnum)]
pub enum IntersectionArg {
    /// Exact CPU intersection.
    Cpu,
    /// Exact CUDA intersection, with automatic CPU fallback when unavailable.
    Gpu,
}

impl From<IntersectionArg> for IntersectionBackend {
    fn from(backend: IntersectionArg) -> Self {
        match backend {
            IntersectionArg::Cpu => Self::Cpu,
            IntersectionArg::Gpu => Self::Gpu,
        }
    }
}

/// The SAT solver.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Solver {
    /// PicoSAT.
    Picosat,
    /// CaDiCaL.
    Cadical,
    /// Kissat (first, unfiltered searches).
    Kissat,
}

/// Which simplices a triangulation may use.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Simplices {
    /// Unimodular simplices (normalized volume 1).
    Unimodular,
    /// Any full-dimensional simplex.
    Nondegenerate,
}

/// Typed search options.
#[derive(Clone, Debug, PartialEq, Eq, Args)]
#[group(id = "search_options", multiple = true)]
pub struct SearchArgs {
    /// Intersection backend; gpu falls back to CPU when CUDA is unavailable.
    #[arg(long = "backend", visible_alias = "intersection-backend", value_enum, default_value_t = IntersectionArg::Cpu)]
    pub intersection_backend: IntersectionArg,
    /// Enumerate every triangulation instead of stopping at the first one of
    /// the requested type.
    #[arg(long, visible_alias = "find-all", action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub all: bool,
    /// Test the triangulations for regularity (exact LP).
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub regular: bool,
    /// Learn exact LP conflicts to skip nonregular candidates (requires --regular);
    /// triangulation and flag counts then describe only encountered candidates.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub regular_learn: bool,
    /// Test the triangulations for flagness; with --regular the requested
    /// type is quadratic (regular and flag).
    #[arg(long, visible_alias = "flag-triangulation", action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub flag: bool,
    /// Encode flagness in SAT; --flag additionally checks every returned triangulation.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub flag_sat: bool,
    /// Add level-2/3 carrier SAT constraints and automatically check exact flagness;
    /// requires unimodular simplices and PicoSAT or CaDiCaL.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub flag_carrier: bool,
    /// Break verified geometric symmetries for first-target searches; ignored
    /// with --all. Candidate classification counts become observed lower bounds.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", default_value_t = false, require_equals = true)]
    pub break_symmetries: bool,
    /// Before listing all simplices, try to build a regular triangulation
    /// directly, then search growing sets of simplices with short edges;
    /// answers stay exact. Default: on for the first unimodular triangulation
    /// without --mode, off otherwise; --short-first=false turns it off. Not
    /// with --all or --simplices=nondegenerate.
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, default_missing_value = "true", require_equals = true)]
    pub short_first: Option<bool>,
    /// Solving mode [default: auto].
    #[arg(long, value_enum)]
    pub mode: Option<ModeArg>,
    /// SAT solver [default: picosat].
    #[arg(long, value_enum)]
    pub solver: Option<Solver>,
    /// Which simplices a triangulation may use.
    #[arg(long, value_enum, default_value_t = Simplices::Unimodular)]
    pub simplices: Simplices,
    /// Stop a polytope's search after N triangulations, 0 for no limit; the
    /// row is then "capped" and its counts are lower bounds.
    #[arg(long, value_name = "N", default_value_t = 0, value_parser = whole_number::<u64>)]
    pub max_solutions: u64,
    /// With --regular --flag: stop testing regularity on non-flag
    /// triangulations after N tests in total, 0 for no limit; the row is then
    /// "reglimit" if no regular triangulation was seen. No effect with
    /// --flag-carrier, which never tests non-flag triangulations.
    #[arg(long, value_name = "N", default_value_t = 0, value_parser = whole_number::<u64>)]
    pub max_regularity_tests: u64,
    /// Interrupt a polytope's search after this many seconds; the row is
    /// then "capped" and its counts are lower bounds.
    #[arg(long, value_name = "SECONDS", value_parser = timeout)]
    pub timeout: Option<Duration>,
}

impl SearchArgs {
    /// The job settings, with the subcommand's `mode` and `solver` where
    /// none was given.
    pub fn settings(&self, mode: ModeArg, solver: Solver) -> Settings {
        Settings::default()
            .with_intersection_backend(self.intersection_backend.into())
            .with_simplices(match self.simplices {
                Simplices::Unimodular => SimplicesKind::Unimodular,
                Simplices::Nondegenerate => SimplicesKind::Nondegenerate,
            })
            .with_mode(self.mode.unwrap_or(mode).into())
            .with_solver(match self.solver.unwrap_or(solver) {
                Solver::Picosat => SatSolver::PicoSat,
                Solver::Cadical => SatSolver::Cadical,
                Solver::Kissat => SatSolver::Kissat,
            })
            .with_goal(if self.all { Goal::All } else { Goal::First })
            .with_regular(self.regular)
            .with_regular_learn(self.regular_learn)
            .with_flag(self.flag)
            .with_flag_sat(self.flag_sat)
            .with_flag_carrier(self.flag_carrier)
            .with_break_symmetries(self.break_symmetries)
            .with_short_first(self.short_first)
            .with_max_solutions(NonZeroU64::new(self.max_solutions))
            .with_max_regularity_tests(NonZeroU64::new(self.max_regularity_tests))
            .with_timeout(self.timeout.filter(|t| !t.is_zero()))
    }
}

/// `--max-regularity-tests` without anything to test.
pub(crate) const REGULARITY_TESTS_MESSAGE: &str =
    "--max-regularity-tests requires --regular and either --flag or --flag-carrier";

/// The message of a settings conflict, in terms of the command-line flags.
pub(crate) fn settings_message(error: &SettingsError) -> String {
    match error {
        SettingsError::CarrierRequiresUnimodular => "--flag-carrier requires --simplices=unimodular\nhint: use --flag or --flag-sat with other simplices".into(),
        SettingsError::RegularLearnRequiresRegular => "--regular-learn requires --regular".into(),
        SettingsError::ShortFirstRequiresFirst => {
            "--short-first cannot be combined with --all\nit searches for one triangulation only".into()
        }
        SettingsError::ShortFirstRequiresUnimodular => {
            "--short-first requires --simplices=unimodular".into()
        }
        SettingsError::KissatUnavailable => {
            "Kissat is not available on this platform\nhint: use --solver=picosat or --solver=cadical".into()
        }
        SettingsError::KissatUnsupported(option) => {
            let flag = match option {
                KissatConflict::Regular => "--regular".into(),
                KissatConflict::FlagCarrier => "--flag-carrier".into(),
                KissatConflict::Flag => "--flag".into(),
                KissatConflict::AllTargets => "--all".into(),
                _ => option.to_string(),
            };
            format!(
                "--solver=kissat cannot be combined with {flag}\nKissat cannot add clauses after solving\nhint: use --solver=picosat or --solver=cadical"
            )
        }
        _ => error.to_string(),
    }
}

/// Nonnegative finite seconds; zero clears a saved timeout.
fn timeout(text: &str) -> Result<Duration, String> {
    text.parse::<f64>()
        .ok()
        .filter(|&seconds| seconds >= 0.0)
        .and_then(|seconds| Duration::try_from_secs_f64(seconds).ok())
        .ok_or_else(|| "expected a number of seconds, 0 or larger (0: no limit)".to_owned())
}

/// A nonnegative integer option value.
fn whole_number<T: std::str::FromStr<Err = std::num::ParseIntError>>(
    text: &str,
) -> Result<T, String> {
    text.parse().map_err(|error: std::num::ParseIntError| {
        if *error.kind() == std::num::IntErrorKind::PosOverflow {
            "the number is too large"
        } else {
            "expected a whole number, 0 or larger"
        }
        .to_owned()
    })
}

/// The message for an option or value of earlier versions, given the
/// parser's name of the option (with its value name, if any) and the value.
fn removed(option: &str, value: &str) -> Option<&'static str> {
    let option = option.split([' ', '=']).next().unwrap_or(option);
    Some(match (option, value) {
        ("--mode", "incremental") => {
            "--mode=incremental was removed\nit added the intersecting pairs of simplices while solving; the compact formula needs none\nhint: leave out --mode, or use --mode=compact or --mode=split"
        }
        _ => return None,
    })
}

/// Says what to do about an argument that is neither an option nor the input
/// file: a value given to an option that takes it only after `=`, or a second
/// file.
fn explain_extra_argument(error: clap::Error, args: &[OsString]) -> clap::Error {
    use clap::error::{ContextKind, ContextValue, ErrorKind};
    let Some(ContextValue::String(extra)) = error.get(ContextKind::InvalidArg) else {
        return error;
    };
    let value = match error.get(ContextKind::InvalidValue) {
        Some(ContextValue::String(value)) => value.as_str(),
        _ => "",
    };
    if let Some(text) = removed(extra, value) {
        return clap::Error::raw(error.kind(), format!("{}\n", message::indented(text)));
    }
    if error.kind() != ErrorKind::UnknownArgument || extra.starts_with('-') {
        return error;
    }
    let command = Cli::command();
    let after_equals = |option: &str| {
        option.strip_prefix("--").is_some_and(|name| {
            command.get_arguments().any(|argument| {
                argument.is_require_equals_set()
                    && (argument.get_long() == Some(name)
                        || argument
                            .get_visible_aliases()
                            .is_some_and(|aliases| aliases.contains(&name)))
            })
        })
    };
    let separate = args
        .iter()
        .zip(args.iter().skip(1))
        .find_map(|(option, value)| {
            let (option, value) = (option.to_str()?, value.to_str()?);
            let is_value = value.parse::<u64>().is_ok() || matches!(value, "true" | "false");
            (is_value && after_equals(option)).then(|| format!("{option}={value}"))
        });
    let text = match separate {
        Some(option) => {
            format!("unexpected argument '{extra}'\n  hint: write {option}, without a blank\n")
        }
        None => format!(
            "unexpected argument '{extra}'\n  only one input file can be given\n  hint: run unitrisat once per file, or join the files with a blank line between them\n"
        ),
    };
    clap::Error::raw(ErrorKind::UnknownArgument, text)
}

/// Failure that ends a run.
#[derive(Debug, thiserror::Error)]
pub enum CliError {
    /// Starting or communicating with a parallel worker failed.
    #[error("a parallel worker failed: {0}")]
    Worker(String),
    /// The threads of the parallel workers could not be started.
    #[error("cannot start the parallel workers: {0}\nhint: use a smaller number in --parallel=N")]
    Threads(String),
    /// Creating or restoring resumable run state failed.
    #[error(transparent)]
    Resume(#[from] ResumeError),
    /// The input file could not be read.
    #[error("{}", message::input_text(path, source))]
    Input {
        /// Original input path.
        path: PathBuf,
        /// Input decoding failure.
        source: InputError,
    },
    /// Writing output failed.
    #[error("cannot write the output: {}", message::io_text(.0))]
    Output(#[from] io::Error),
    /// Writing the `--out` file failed.
    #[error(
        "cannot write the --out file {}: {}",
        message::shown(path),
        message::io_text(source)
    )]
    OutFile {
        /// The file.
        path: PathBuf,
        /// The I/O error.
        source: io::Error,
    },
}

/// The counts of a run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    /// Polytopes run, failed ones included.
    pub polytopes: u64,
    /// With at least one triangulation.
    pub triangulatable: u64,
    /// With at least one regular triangulation.
    pub regular: u64,
    /// With at least one flag triangulation.
    pub flag: u64,
    /// With at least one quadratic triangulation.
    pub quadratic: u64,
    /// Retained results from a different request, excluded from current counts.
    pub historical: u64,
    /// Rows with status `capped`.
    pub capped: u64,
    /// Rows with status `reglimit`.
    pub reglimited: u64,
    /// Polytopes whose job failed (no row).
    pub failed: u64,
}

impl Tally {
    /// Counts `row` (not in [`Tally::polytopes`]).
    pub(crate) fn add(&mut self, row: &Row) {
        let bump = |n: &mut u64, yes: bool| *n = n.saturating_add(u64::from(yes));
        bump(&mut self.triangulatable, row.triangulations > 0);
        bump(&mut self.regular, row.regular > 0);
        bump(&mut self.flag, row.flag > 0);
        bump(&mut self.quadratic, row.quadratic > 0);
        bump(&mut self.capped, row.status == Status::Capped);
        bump(&mut self.reglimited, row.status == Status::RegLimit);
    }
}

/// `hh:mm:ss` of whole seconds.
pub(crate) fn hms(duration: Duration) -> String {
    let s = duration.as_secs();
    format!(
        "{:02}:{:02}:{:02}",
        s.checked_div(3600).unwrap_or(0),
        s.checked_rem(3600)
            .and_then(|r| r.checked_div(60))
            .unwrap_or(0),
        s.checked_rem(60).unwrap_or(0)
    )
}

/// Execute with plain text streams (also suitable for redirected output).
pub fn execute<O: Write, E: Write>(cli: &Cli, out: &mut O, err: &mut E) -> Result<Tally, CliError> {
    execute_with_terminal(cli, out, err, false, false)
}

/// Execute while enabling terminal redraws only on actual terminal streams.
pub fn execute_with_terminal<O: Write, E: Write>(
    cli: &Cli,
    out: &mut O,
    err: &mut E,
    out_terminal: bool,
    err_terminal: bool,
) -> Result<Tally, CliError> {
    execute_run(cli, out, err, out_terminal, err_terminal, false)
}

/// Execute a console run, saving a checkpoint on Ctrl+C.
pub fn execute_interactive<O: Write, E: Write>(
    cli: &Cli,
    out: &mut O,
    err: &mut E,
    out_terminal: bool,
    err_terminal: bool,
) -> Result<Tally, CliError> {
    execute_run(cli, out, err, out_terminal, err_terminal, true)
}

/// Whether the platform can start threads (Emscripten without pthreads cannot).
const THREADS: bool = !cfg!(target_os = "emscripten");

fn execute_run<O: Write, E: Write>(
    cli: &Cli,
    out: &mut O,
    err: &mut E,
    out_terminal: bool,
    err_terminal: bool,
    signals: bool,
) -> Result<Tally, CliError> {
    let input = cli
        .input
        .as_deref()
        .ok_or_else(|| ResumeError::Invalid("no input file was given".into()))?;
    let err = &mut Diagnostics::new(err, err_terminal);
    let session = Session::open_positional(input, cli.checkpoint.as_deref(), |saved, runtime| {
        cli.resolve(saved, runtime)
    })?;
    for warning in session.warnings() {
        err.message(Level::Warning, warning)?;
    }
    if session.total() == 0 {
        let text = format!(
            "{} contains no polytopes\nit is empty or has only blank lines and comments",
            message::shown(session.input_path())
        );
        err.message(Level::Warning, &text)?;
    }
    if signals {
        // Now rather than after hours of computation.
        for warning in session.checkpoint_warnings() {
            err.message(Level::Warning, &warning)?;
        }
    }
    let mut resolved = cli.clone();
    let runtime = session.runtime()?;
    if !THREADS && runtime.parallel.is_some() {
        err.message(
            Level::Warning,
            "--parallel is ignored: this build has no threads",
        )?;
    }
    resolved.parallel = runtime.parallel.map(NonZeroUsize::get);
    resolved.terminal_output = runtime.terminal_output;
    resolved.output_format = runtime.output_format;
    resolved.print_triangulations = runtime.print_triangulations;
    resolved.out = runtime.out;
    let cli = &resolved;
    let mut printer = match (cli.print_triangulations, &cli.out) {
        (false, _) => None,
        (true, None) => Some(Printer::stdout()),
        (true, Some(path)) => Some(Printer::open(
            path,
            session.resumed(),
            &[input, session.input_path(), session.checkpoint_path()],
        )?),
    };
    if signals {
        session.install_ctrlc()?;
    }
    let settings = session.settings();
    let total = session.total();
    let input_error = |source| CliError::Input {
        path: session.input_path().to_owned(),
        source,
    };
    if cli.output_format == OutputFormat::Tsv {
        let header = match (settings.restricts_to_flag(), settings.regular) {
            (true, true) => "# idx\tstatus\tn_flag\tn_quadratic\tseconds",
            (true, false) => "# idx\tstatus\tn_flag\tseconds",
            (false, _) => TSV_HEADER,
        };
        writeln!(out, "{header}")?;
    }
    let terminal = if cli.output_format == OutputFormat::Human {
        out_terminal
    } else {
        // Two terminal streams can share one screen. Redrawing the diagnostic
        // stream must never erase TSV rows printed to standard output.
        err_terminal && !out_terminal
    };
    if let Some(workers) = cli.parallel
        && THREADS
    {
        let tally = crate::parallel::execute(cli, &session, workers, terminal, printer, out, err)?;
        report_unfinished(&session, err)?;
        return Ok(tally);
    }
    let mut report = Reporter::new(cli.terminal_output, terminal, total, settings);
    report.restore_clock(session.elapsed()?, session.started_unix()?);
    report.set_estimator(session.estimator()?);
    let mut tally = Tally::default();
    for (row, timings) in session.completed_rows()? {
        tally.polytopes = tally.polytopes.saturating_add(1);
        let compatible = session.result_matches_request(row.index)?;
        if compatible {
            tally.add(&row);
        } else {
            tally.historical = tally.historical.saturating_add(1);
        }
        report.restore_row(&row, timings, &tally, compatible);
        if cli.output_format == OutputFormat::Tsv {
            write_restored_result(&row, settings, compatible, out)?;
        }
    }
    {
        let stream: &mut dyn Write = if cli.output_format == OutputFormat::Human {
            out
        } else {
            err
        };
        report.initial(stream)?;
    }
    for (index, record) in
        (1_u64..).zip(input::open_points(session.snapshot_path()).map_err(input_error)?)
    {
        let record = record.map_err(input_error)?;
        if session.completed(index)?.is_some() {
            continue;
        }
        let mut stage_timings = None;
        let mut points = None;
        let collector = printer.as_ref().map(|_| Collector::new());
        let result;
        {
            let stream: &mut dyn Write = if cli.output_format == OutputFormat::Human {
                out
            } else {
                err
            };
            report.begin(index, stream)?;
            {
                session.begin(index)?;
                let mut write_error = None;
                result = if let Some(collector) = &collector {
                    let sink = |target: Target<'_>| collector.push(target);
                    let mut observe = |event| {
                        if let job::Progress::Finished { timings } = event {
                            stage_timings = Some(timings);
                        }
                        if write_error.is_none() {
                            write_error = report.event(event, stream).err();
                        }
                    };
                    let streamed = if cli.terminal_output.running {
                        job::run_streaming_with_progress(
                            index,
                            &record.vertices,
                            &settings,
                            &sink,
                            &mut observe,
                        )
                    } else {
                        job::run_streaming(index, &record.vertices, &settings, &sink).inspect(
                            |streamed| {
                                observe(job::Progress::Finished {
                                    timings: streamed.timings,
                                });
                            },
                        )
                    };
                    streamed.map(|streamed| {
                        points = Some(streamed.points);
                        streamed.row
                    })
                } else if !cli.terminal_output.running {
                    job::run_detailed(index, &record.vertices, &settings, unitrisat::Retain::None)
                        .map(|detailed| {
                            stage_timings = Some(detailed.timings);
                            write_error = report
                                .event(
                                    job::Progress::Finished {
                                        timings: detailed.timings,
                                    },
                                    stream,
                                )
                                .err();
                            detailed.row
                        })
                } else {
                    job::run_with_progress(index, &record.vertices, &settings, &mut |event| {
                        if let job::Progress::Finished { timings } = event {
                            stage_timings = Some(timings);
                        }
                        if write_error.is_none() {
                            write_error = report.event(event, stream).err();
                        }
                    })
                };
                if let Some(error) = write_error {
                    return Err(error.into());
                }
            }
        }
        tally.polytopes = tally.polytopes.saturating_add(1);
        match result {
            Ok(row) => {
                report.eta_finished(index, crate::eta::sample(row.status, stage_timings));
                let row = match (&mut printer, collector, points) {
                    (Some(printer), Some(collector), Some(points)) => {
                        let collected = collector.finish()?;
                        session.finish_timed_then(row, stage_timings, |row| {
                            if printer.is_stdout() {
                                report.diagnostic();
                            }
                            printer.write(out, row.index, row.status, &points, collected)?;
                            Ok::<_, CliError>(())
                        })?
                    }
                    _ => session.finish_timed(row, stage_timings)?,
                };
                tally.add(&row);
                report.row(&row);
                if cli.output_format == OutputFormat::Tsv {
                    write_result(&row, settings, out)?;
                    out.flush()?;
                }
            }
            Err(error) => {
                report.eta_finished(index, None);
                if let Some(error) = collector.as_ref().and_then(Collector::take_error) {
                    // A failing triangulation output ends the run.
                    return Err(error.into());
                }
                session.fail(index, error.to_string())?;
                tally.failed = tally.failed.saturating_add(1);
                report.diagnostic();
                err.message(Level::Error, &message::failure(index, record.line, &error))?;
            }
        }
        let stream: &mut dyn Write = if cli.output_format == OutputFormat::Human {
            out
        } else {
            err
        };
        report.completed(&tally, stream)?;
    }
    let stream: &mut dyn Write = if cli.output_format == OutputFormat::Human {
        out
    } else {
        err
    };
    report.finish(&tally, stream)?;
    report_unfinished(&session, err)?;
    Ok(tally)
}

/// After a run: which polytopes failed or ran into the time limit, and what
/// to do about them.
fn report_unfinished<E: Write>(
    session: &Session,
    err: &mut Diagnostics<'_, E>,
) -> Result<(), CliError> {
    let (failed, capped) = session.unfinished()?;
    let total = session.total();
    if !failed.is_empty() && total > 1 {
        let text = format!(
            "{} of {total} polytopes failed: {}\nthe results of the others are not affected\nhint: to rerun them with other options, copy them to a new file",
            failed.len(),
            message::index_list(&failed)
        );
        err.message(Level::Error, &text)?;
    }
    let settings = session.settings();
    // A solution cap alone is what the user asked for.
    if let Some(timeout) = settings.timeout.filter(|_| !capped.is_empty()) {
        let mut limit = format!("--timeout={}", timeout.as_secs_f64());
        if let Some(cap) = settings.max_solutions {
            limit.push_str(&format!(" or --max-solutions={cap}"));
        }
        let text = if total == 1 {
            format!(
                "the search stopped at {limit}; its counts are lower bounds\nhint: use a larger limit"
            )
        } else {
            format!(
                "{} of {total} polytopes stopped at {limit}: {}\ntheir counts are lower bounds\nhint: copy them to a new file and run it with a larger limit",
                capped.len(),
                message::index_list(&capped)
            )
        };
        err.message(Level::Warning, &text)?;
    }
    Ok(())
}

/// CLI result projection; canonical library/checkpoint rows retain their schema.
pub(crate) fn write_result<W: Write>(row: &Row, settings: Settings, out: &mut W) -> io::Result<()> {
    if !settings.restricts_to_flag() {
        return row.write(out);
    }
    write!(out, "{}\t{}\t", row.index, row.status.as_str())?;
    if row.status == Status::Skipped {
        write!(out, "-1\t")?;
        if settings.regular {
            write!(out, "-1\t")?;
        }
    } else {
        write!(out, "{}\t", row.flag)?;
        if settings.regular {
            write!(out, "{}\t", row.quadratic)?;
        }
    }
    writeln!(out, "{:.4}", row.seconds)
}

/// A differently requested result is retained, but cannot answer the current query.
pub(crate) fn write_restored_result<W: Write>(
    row: &Row,
    settings: Settings,
    compatible: bool,
    out: &mut W,
) -> io::Result<()> {
    if compatible {
        return write_result(row, settings, out);
    }
    write!(out, "{}\thistorical\t", row.index)?;
    let columns = if settings.restricts_to_flag() {
        if settings.regular { 2 } else { 1 }
    } else {
        4
    };
    for _ in 0..columns {
        write!(out, "?\t")?;
    }
    writeln!(out, "{:.4}", row.seconds)
}

#[cfg(test)]
mod tests;
