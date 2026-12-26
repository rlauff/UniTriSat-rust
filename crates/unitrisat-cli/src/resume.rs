//! Versioned, atomic interruption checkpoints for a file-based run.
//!
//! A checkpoint contains completed result rows, failed attempts, and the indices
//! active when Ctrl+C arrived. Active jobs are restarted from their beginning;
//! no incomplete SAT counts are mistaken for a completed result. Input is copied
//! once to an immutable temporary snapshot, hashed while copying, then parsed
//! for the record count. Computation reads that same snapshot.

use crate::job::{Row, Settings, Status};
use crate::message::{self, Level, io_text, shell_word, shown};
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File},
    io::{self, BufReader, Read as _, Write as _},
    num::{NonZeroU64, NonZeroUsize},
    path::{Path, PathBuf},
    sync::{Arc, Mutex, MutexGuard},
    time::{Duration, Instant, SystemTime},
};
use unitrisat::{Goal, Mode, input};

/// A checkpoint could not be created, validated, or written.
#[derive(Debug, thiserror::Error)]
pub enum ResumeError {
    /// Computation options are incompatible with the selected solver.
    #[error("{}", crate::cli::settings_message(.0))]
    Settings(#[from] crate::job::SettingsError),
    /// A filesystem operation failed.
    #[error("cannot access the checkpoint: {}", io_text(.0))]
    Io(#[from] io::Error),
    /// The serialized checkpoint is malformed.
    #[error("the checkpoint is not valid\n{0}")]
    Json(#[from] serde_json::Error),
    /// Input parsing failed before the run started.
    #[error("{0}")]
    Input(#[from] input::InputError),
    /// The input or snapshot file could not be read.
    #[error("cannot read {}: {}", shown(path), io_text(source))]
    Read {
        /// The file.
        path: PathBuf,
        /// The I/O error.
        source: io::Error,
    },
    /// The input file is malformed.
    #[error("{}", message::input_text(path, source))]
    Parse {
        /// The input file.
        path: PathBuf,
        /// What is wrong, and where.
        source: input::InputError,
    },
    /// A file or directory could not be used.
    #[error("cannot {action} {}: {}", shown(path), io_text(source))]
    Access {
        /// What was tried, for example `write the checkpoint`.
        action: &'static str,
        /// The file or directory.
        path: PathBuf,
        /// The I/O error.
        source: io::Error,
    },
    /// The checkpoint is inconsistent with its input, settings, or schema.
    #[error("{0}")]
    Invalid(String),
    /// The operating system signal handler could not be installed.
    #[error("cannot install Ctrl+C handler: {0}")]
    #[cfg(not(target_os = "emscripten"))]
    Signal(#[from] ctrlc::Error),
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedSettings {
    /// Where versions with a GPU backend computed intersections.
    #[serde(default, skip_serializing, deserialize_with = "ignored")]
    backend: (),
    simplices: String,
    mode: String,
    solver: String,
    all: bool,
    regular: bool,
    /// Of versions with this option.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    regular_learn: bool,
    flag: bool,
    #[serde(default)]
    flag_sat: bool,
    #[serde(default)]
    flag_carrier: bool,
    #[serde(default)]
    break_symmetries: bool,
    #[serde(default)]
    short_first: Option<bool>,
    max_solutions: Option<NonZeroU64>,
    max_regularity_tests: Option<NonZeroU64>,
    timeout: Option<Duration>,
}

fn ignored<'de, D: serde::Deserializer<'de>>(deserializer: D) -> Result<(), D::Error> {
    serde::de::IgnoredAny::deserialize(deserializer).map(|_| ())
}

impl From<Settings> for SavedSettings {
    fn from(s: Settings) -> Self {
        Self {
            backend: (),
            simplices: s.simplices.as_str().into(),
            mode: s.mode.as_str().into(),
            solver: s.solver.as_str().into(),
            all: s.goal == Goal::All,
            regular: s.regular,
            regular_learn: false,
            flag: s.flag,
            flag_sat: s.flag_sat,
            flag_carrier: s.flag_carrier,
            break_symmetries: s.break_symmetries,
            short_first: s.short_first,
            max_solutions: s.max_solutions,
            max_regularity_tests: s.max_regularity_tests,
            timeout: s.timeout,
        }
    }
}

impl SavedSettings {
    /// An option that is on and exists in earlier versions only.
    fn removed(&self) -> Option<&'static str> {
        self.regular_learn.then_some("--regular-learn")
    }

    /// The settings to continue with; an error if they need a removed option.
    fn resumable(&self) -> Result<Settings, ResumeError> {
        match self.removed() {
            Some(option) => Err(ResumeError::Invalid(format!(
                "it was made with {option}, which was removed\nthe last version with it has the git tag pairwise-formula\nhint: start a new run from the input file"
            ))),
            None => self.decode(),
        }
    }

    /// Whether results with these settings answer the request `now`.
    fn same_query(&self, now: Settings) -> Result<bool, ResumeError> {
        Ok(self.removed().is_none() && same_query(self.decode()?, now))
    }

    /// The settings without the removed options.
    fn decode(&self) -> Result<Settings, ResumeError> {
        let invalid = || ResumeError::Invalid("it has unknown search options".into());
        let settings = Settings::default()
            .with_simplices(self.simplices.parse().map_err(|_| invalid())?)
            .with_mode(match self.mode.as_str() {
                // Of versions that had them; one solver, as in compact mode.
                "serial" | "incremental" => Mode::Compact,
                mode => mode.parse().map_err(|_| invalid())?,
            })
            .with_solver(self.solver.parse().map_err(|_| invalid())?)
            .with_goal(if self.all { Goal::All } else { Goal::First })
            .with_regular(self.regular)
            .with_flag(self.flag)
            .with_flag_sat(self.flag_sat)
            .with_flag_carrier(self.flag_carrier)
            .with_break_symmetries(self.break_symmetries)
            .with_short_first(self.short_first)
            .with_max_solutions(self.max_solutions)
            .with_max_regularity_tests(self.max_regularity_tests)
            .with_timeout(self.timeout);
        Ok(settings)
    }
}

/// Runtime preferences restored separately from computation settings.
/// Fields added later default when absent, so older snapshots still load.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RuntimeOptions {
    /// Independent polytope workers; none uses the normal single-job driver.
    pub parallel: Option<NonZeroUsize>,
    /// Enabled terminal output sections.
    pub terminal_output: crate::display::TerminalOutput,
    /// Human or machine-readable output.
    pub output_format: crate::cli::OutputFormat,
    /// Print the target triangulations of every completed polytope.
    #[serde(default)]
    pub print_triangulations: bool,
    /// Absolute destination of the printed triangulations; standard output
    /// if none.
    #[serde(default)]
    pub out: Option<PathBuf>,
}
impl Default for RuntimeOptions {
    fn default() -> Self {
        Self {
            parallel: None,
            terminal_output: crate::display::TerminalOutput {
                initial: true,
                running: true,
                table: true,
                final_summary: true,
            },
            output_format: crate::cli::OutputFormat::Human,
            print_triangulations: false,
            out: None,
        }
    }
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SavedTimings {
    lattice: f64,
    formula: f64,
    search: f64,
}
impl From<crate::job::StageTimes> for SavedTimings {
    fn from(t: crate::job::StageTimes) -> Self {
        Self {
            lattice: t.lattice,
            formula: t.formula,
            search: t.search,
        }
    }
}
impl From<SavedTimings> for crate::job::StageTimes {
    fn from(t: SavedTimings) -> Self {
        Self {
            lattice: t.lattice,
            formula: t.formula,
            search: t.search,
        }
    }
}
fn same_query(a: Settings, b: Settings) -> bool {
    // Symmetry breaking and searching short simplices first change execution
    // and observed candidate counts, but preserve the requested existence
    // result. They are not a different query.
    a.simplices == b.simplices
        && a.goal == b.goal
        && a.regular == b.regular
        && a.flag == b.flag
        && a.flag_sat == b.flag_sat
        && a.flag_carrier == b.flag_carrier
        && a.max_solutions == b.max_solutions
        && a.max_regularity_tests == b.max_regularity_tests
        && a.timeout == b.timeout
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "state", rename_all = "snake_case", deny_unknown_fields)]
enum Attempt {
    Completed { row: String },
    Failed { index: u64, error: String },
}

impl Attempt {
    fn index(&self) -> Option<u64> {
        match self {
            Self::Completed { row } => Row::parse(row)
                .filter(|r| r.status != Status::Skipped)
                .map(|r| r.index),
            Self::Failed { index, error } => (!error.is_empty()).then_some(*index),
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyCheckpoint {
    version: u32,
    input: PathBuf,
    input_sha256: String,
    total: u64,
    settings: SavedSettings,
    attempts: Vec<Attempt>,
    interrupted: Option<u64>,
}

impl LegacyCheckpoint {
    fn validate(&self) -> Result<Settings, ResumeError> {
        let invalid =
            || ResumeError::Invalid("its contents are inconsistent (damaged or edited)".into());
        if self.version != 1
            || !self.input.is_absolute()
            || self.input_sha256.len() != 64
            || !self
                .input_sha256
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
            || u64::try_from(self.attempts.len()).unwrap_or(u64::MAX) > self.total
        {
            return Err(invalid());
        }
        for (index, attempt) in (1_u64..).zip(&self.attempts) {
            if attempt.index() != Some(index) {
                return Err(invalid());
            }
        }
        if let Some(index) = self.interrupted {
            let offset = offset(index)?;
            if index > self.total
                || offset > self.attempts.len()
                || matches!(self.attempts.get(offset), Some(Attempt::Completed { .. }))
            {
                return Err(invalid());
            }
        }
        self.settings.resumable()
    }
}

/// Version two permits sparse attempts and tracks every in-flight job. Keep
/// separate wire types so legacy files cannot silently acquire v2 fields.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SparseCheckpoint {
    version: u32,
    input: PathBuf,
    input_sha256: String,
    total: u64,
    settings: SavedSettings,
    attempts: Vec<Attempt>,
    active: Vec<u64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct CurrentCheckpoint {
    version: u32,
    input: PathBuf,
    input_sha256: String,
    total: u64,
    settings: SavedSettings,
    attempts: Vec<Attempt>,
    active: Vec<u64>,
    runtime: RuntimeOptions,
    elapsed: Duration,
    started_unix: Option<Duration>,
    legacy_timing: bool,
    #[serde(deserialize_with = "unique_map")]
    attempt_elapsed: BTreeMap<u64, Duration>,
    #[serde(deserialize_with = "unique_map")]
    timings: BTreeMap<u64, SavedTimings>,
    settings_history: Vec<SavedSettings>,
    #[serde(deserialize_with = "unique_map")]
    result_settings: BTreeMap<u64, usize>,
}

fn unique_map<'de, D, V>(deserializer: D) -> Result<BTreeMap<u64, V>, D::Error>
where
    D: serde::Deserializer<'de>,
    V: Deserialize<'de>,
{
    struct Unique<V>(std::marker::PhantomData<V>);
    impl<'de, V: Deserialize<'de>> serde::de::Visitor<'de> for Unique<V> {
        type Value = BTreeMap<u64, V>;
        fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
            formatter.write_str("a map with unique polytope indices")
        }
        fn visit_map<A: serde::de::MapAccess<'de>>(
            self,
            mut access: A,
        ) -> Result<Self::Value, A::Error> {
            let mut values = BTreeMap::new();
            while let Some((key, value)) = access.next_entry::<String, V>()? {
                let key: u64 = key.parse().map_err(serde::de::Error::custom)?;
                if values.insert(key, value).is_some() {
                    return Err(serde::de::Error::custom("duplicate polytope index"));
                }
            }
            Ok(values)
        }
    }
    deserializer.deserialize_map(Unique(std::marker::PhantomData))
}

#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum Checkpoint {
    Current(CurrentCheckpoint),
    Legacy(LegacyCheckpoint),
    Sparse(SparseCheckpoint),
}

/// Ordered maps provide indexed lookup without allocating for unstarted jobs.
/// Serialize map values as the schema's attempt array, borrowing all row text.
#[derive(Clone, Debug, Serialize)]
struct State {
    version: u32,
    input: PathBuf,
    input_sha256: String,
    total: u64,
    settings: SavedSettings,
    #[serde(serialize_with = "serialize_attempts")]
    attempts: BTreeMap<u64, Attempt>,
    active: BTreeSet<u64>,
    runtime: RuntimeOptions,
    #[serde(skip_serializing)]
    elapsed: Duration,
    started_unix: Option<Duration>,
    legacy_timing: bool,
    #[serde(skip_serializing)]
    attempt_elapsed: BTreeMap<u64, Duration>,
    timings: BTreeMap<u64, SavedTimings>,
    settings_history: Vec<SavedSettings>,
    result_settings: BTreeMap<u64, usize>,
    #[serde(skip)]
    running_since: Instant,
    #[serde(skip)]
    active_started: BTreeMap<u64, Instant>,
}

fn serialize_attempts<S: serde::Serializer>(
    attempts: &BTreeMap<u64, Attempt>,
    serializer: S,
) -> Result<S::Ok, S::Error> {
    serializer.collect_seq(attempts.values())
}

impl Checkpoint {
    fn into_state(self) -> Result<State, ResumeError> {
        let mut current = None;
        let sparse = match self {
            Self::Current(saved) => {
                if saved.version != 3 {
                    return Err(ResumeError::Invalid(unsupported_version(u64::from(
                        saved.version,
                    ))));
                }
                let sparse = SparseCheckpoint {
                    version: 2,
                    input: saved.input.clone(),
                    input_sha256: saved.input_sha256.clone(),
                    total: saved.total,
                    settings: saved.settings.clone(),
                    attempts: saved.attempts.clone(),
                    active: saved.active.clone(),
                };
                current = Some(saved);
                sparse
            }
            Self::Legacy(legacy) => {
                legacy.validate()?;
                SparseCheckpoint {
                    version: 2,
                    input: legacy.input,
                    input_sha256: legacy.input_sha256,
                    total: legacy.total,
                    settings: legacy.settings,
                    attempts: legacy.attempts,
                    // A legacy retry can have both a failed attempt and an
                    // interrupted marker. Validation above checks that case;
                    // all interrupted work restarts, so discard the marker.
                    active: Vec::new(),
                }
            }
            Self::Sparse(sparse) => sparse,
        };
        let invalid =
            || ResumeError::Invalid("its contents are inconsistent (damaged or edited)".into());
        if sparse.version != 2
            || !sparse.input.is_absolute()
            || sparse.input_sha256.len() != 64
            || !sparse
                .input_sha256
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err(invalid());
        }
        sparse.settings.resumable()?;
        let mut attempts = BTreeMap::new();
        for attempt in sparse.attempts {
            let index = attempt.index().ok_or_else(invalid)?;
            if index == 0 || index > sparse.total || attempts.insert(index, attempt).is_some() {
                return Err(invalid());
            }
        }
        let mut active = BTreeSet::new();
        for index in sparse.active {
            if index == 0
                || index > sparse.total
                || attempts.contains_key(&index)
                || !active.insert(index)
            {
                return Err(invalid());
            }
        }
        let (
            runtime,
            elapsed,
            started_unix,
            legacy_timing,
            attempt_elapsed,
            timings,
            settings_history,
            result_settings,
        ) = if let Some(saved) = current {
            if saved.settings_history.is_empty() {
                return Err(invalid());
            }
            for settings in &saved.settings_history {
                settings.decode()?;
            }
            for (&index, &origin) in &saved.result_settings {
                if !matches!(attempts.get(&index), Some(Attempt::Completed { .. }))
                    || origin >= saved.settings_history.len()
                {
                    return Err(invalid());
                }
            }
            if attempts.iter().any(|(index, attempt)| {
                matches!(attempt, Attempt::Completed { .. })
                    && !saved.result_settings.contains_key(index)
            }) {
                return Err(invalid());
            }
            if saved.attempt_elapsed.keys().any(|index| {
                *index == 0
                    || *index > sparse.total
                    || matches!(attempts.get(index), Some(Attempt::Completed { .. }))
            }) {
                return Err(invalid());
            }
            for (&index, timing) in &saved.timings {
                if !matches!(attempts.get(&index), Some(Attempt::Completed { .. }))
                    || [timing.lattice, timing.formula, timing.search]
                        .into_iter()
                        .any(|v| Duration::try_from_secs_f64(v).is_err())
                {
                    return Err(invalid());
                }
            }
            (
                saved.runtime,
                saved.elapsed,
                saved.started_unix,
                saved.legacy_timing,
                saved.attempt_elapsed,
                saved.timings,
                saved.settings_history,
                saved.result_settings,
            )
        } else {
            let mut elapsed = Duration::ZERO;
            let mut origins = BTreeMap::new();
            for (&index, attempt) in &attempts {
                if let Attempt::Completed { row } = attempt {
                    let row = Row::parse(row).ok_or_else(invalid)?;
                    elapsed = elapsed.saturating_add(
                        Duration::try_from_secs_f64(row.seconds).map_err(|_| invalid())?,
                    );
                    origins.insert(index, 0);
                }
            }
            (
                RuntimeOptions::default(),
                elapsed,
                None,
                true,
                BTreeMap::new(),
                BTreeMap::new(),
                vec![sparse.settings.clone()],
                origins,
            )
        };
        Ok(State {
            version: 3,
            input: sparse.input,
            input_sha256: sparse.input_sha256,
            total: sparse.total,
            settings: sparse.settings,
            attempts,
            // Every active job is retried; completed rows alone are reused.
            active: BTreeSet::new(),
            runtime,
            elapsed,
            started_unix,
            legacy_timing,
            attempt_elapsed,
            timings,
            settings_history,
            result_settings,
            running_since: Instant::now(),
            active_started: BTreeMap::new(),
        })
    }
}

/// Object JSON is reserved for snapshots; malformed snapshots must fail strict
/// checkpoint decoding instead of falling back to the point-input parser.
pub(crate) fn is_checkpoint(path: &Path) -> Result<bool, ResumeError> {
    let read = read_error(path);
    if !fs::metadata(path).map_err(read)?.is_file() {
        return Err(not_a_file(path));
    }
    let mut reader = BufReader::new(File::open(path).map_err(read)?);
    let mut byte = [0u8; 1];
    loop {
        if reader.read(&mut byte).map_err(read)? == 0 {
            return Ok(false);
        }
        if let Some(&value) = byte.first()
            && !value.is_ascii_whitespace()
        {
            return Ok(value == b'{');
        }
    }
}

fn read_error(path: &Path) -> impl Fn(io::Error) -> ResumeError + Copy + '_ {
    |source| ResumeError::Read {
        path: path.to_owned(),
        source,
    }
}

fn access_error<'a>(
    action: &'static str,
    path: &'a Path,
) -> impl Fn(io::Error) -> ResumeError + Copy + 'a {
    move |source| ResumeError::Access {
        action,
        path: path.to_owned(),
        source,
    }
}

fn not_a_file(path: &Path) -> ResumeError {
    let name = shown(path);
    ResumeError::Invalid(if path.is_dir() {
        format!("{name} is a directory, not a polytope file\nhint: give one file in it")
    } else {
        format!(
            "{name} is not a regular file\nhint: save the polytopes to a file first; pipes cannot be read"
        )
    })
}

fn unsupported_version(version: u64) -> String {
    if version > 3 {
        format!(
            "it was written by a newer version of unitrisat (checkpoint format {version}, supported: 1 to 3)"
        )
    } else {
        format!("it has the unknown checkpoint format {version}")
    }
}

/// Reads and validates the checkpoint at `path`.
fn load(path: &Path) -> Result<State, ResumeError> {
    let file = File::open(path).map_err(read_error(path))?;
    serde_json::from_reader::<_, Checkpoint>(BufReader::new(file))
        .map_err(|error| undecodable(path, error))?
        .into_state()
        .map_err(|error| match error {
            ResumeError::Invalid(reason) => cannot_resume(path, &reason),
            other => other,
        })
}

fn cannot_resume(path: &Path, reason: &str) -> ResumeError {
    ResumeError::Invalid(format!(
        "cannot resume from the checkpoint {}\n{reason}\nhint: start a new run from the input file",
        shown(path)
    ))
}

/// Why the JSON text at `path` is no checkpoint. It is read again: the first
/// decoding only knows that no format matched.
fn undecodable(path: &Path, error: serde_json::Error) -> ResumeError {
    if error.is_io() {
        return read_error(path)(error.into());
    }
    if error.is_eof() {
        return cannot_resume(path, "the file is incomplete: it ends too early");
    }
    let value = fs::read(path)
        .ok()
        .and_then(|bytes| serde_json::from_slice::<serde_json::Value>(&bytes).ok());
    let Some(value) = value else {
        return ResumeError::Invalid(message::not_a_checkpoint(
            path,
            &format!("invalid JSON: {error}\n"),
        ));
    };
    let Some(version) = value.get("version").and_then(serde_json::Value::as_u64) else {
        return ResumeError::Invalid(message::not_a_checkpoint(path, ""));
    };
    let decoded = match version {
        1 => serde_json::from_value::<LegacyCheckpoint>(value).map(drop),
        2 => serde_json::from_value::<SparseCheckpoint>(value).map(drop),
        3 => serde_json::from_value::<CurrentCheckpoint>(value).map(drop),
        _ => return cannot_resume(path, &unsupported_version(version)),
    };
    let reason = match decoded {
        Err(error) => {
            // Without the list of every field.
            let text = error.to_string();
            text.split(", expected one of")
                .next()
                .unwrap_or_default()
                .to_owned()
        }
        Ok(()) => "its contents are inconsistent".into(),
    };
    cannot_resume(
        path,
        &format!("the file is damaged or was edited: {reason}"),
    )
}

fn offset(index: u64) -> Result<usize, ResumeError> {
    index
        .checked_sub(1)
        .and_then(|i| usize::try_from(i).ok())
        .ok_or_else(|| ResumeError::Invalid("invalid polytope index".into()))
}

/// A single run, with input provenance and retained preliminary results.
///
/// The session does not install a global signal handler until
/// [`Session::install_ctrlc`] is called by the executable.
pub struct Session {
    snapshot: tempfile::NamedTempFile,
    checkpoint: PathBuf,
    original_input: PathBuf,
    settings: Settings,
    total: u64,
    warnings: Vec<String>,
    eta_ids: Option<Arc<[u16]>>,
    resumed: bool,
    state: Arc<Mutex<State>>,
    running: Arc<Mutex<bool>>,
}

impl Session {
    /// Open a new run or restore a validated checkpoint. `None` settings on
    /// resume restore the saved computation options; explicit mismatches fail.
    /// The default checkpoint path is `INPUT.resume.json`, or the resume path
    /// when resuming. All computation must read [`Self::snapshot_path`].
    pub fn open(
        input_path: Option<&Path>,
        resume_path: Option<&Path>,
        checkpoint_path: Option<&Path>,
        requested_settings: Option<Settings>,
    ) -> Result<Self, ResumeError> {
        Self::open_resolved(
            input_path,
            resume_path,
            checkpoint_path,
            |saved, runtime| {
                let settings = match (saved, requested_settings) {
                    (Some(saved), Some(requested)) if saved != requested => {
                        return Err(ResumeError::Invalid(
                            "computation settings differ from the resume file".into(),
                        ));
                    }
                    (Some(saved), _) => saved,
                    (None, Some(requested)) => requested,
                    (None, None) => {
                        return Err(ResumeError::Invalid(
                            "new runs require computation settings".into(),
                        ));
                    }
                };
                Ok((settings, runtime))
            },
        )
    }

    /// Open a positional point-input file or a checkpoint, merging explicitly
    /// selected options through `resolve` before validating the final settings.
    pub fn open_positional(
        path: &Path,
        checkpoint_path: Option<&Path>,
        resolve: impl FnOnce(
            Option<Settings>,
            RuntimeOptions,
        ) -> Result<(Settings, RuntimeOptions), ResumeError>,
    ) -> Result<Self, ResumeError> {
        if is_checkpoint(path)? {
            Self::open_resolved(None, Some(path), checkpoint_path, resolve)
        } else {
            Self::open_resolved(Some(path), None, checkpoint_path, resolve)
        }
    }

    fn open_resolved(
        input_path: Option<&Path>,
        resume_path: Option<&Path>,
        checkpoint_path: Option<&Path>,
        resolve: impl FnOnce(
            Option<Settings>,
            RuntimeOptions,
        ) -> Result<(Settings, RuntimeOptions), ResumeError>,
    ) -> Result<Self, ResumeError> {
        let saved = resume_path.map(load).transpose()?;
        let saved_settings = saved.as_ref().map(|s| s.settings.resumable()).transpose()?;
        let (settings, runtime) = resolve(
            saved_settings,
            saved
                .as_ref()
                .map_or_else(RuntimeOptions::default, |s| s.runtime.clone()),
        )?;
        if let Err(error) = settings.validate() {
            if saved.is_none() {
                return Err(error.into());
            }
            return Err(ResumeError::Invalid(format!(
                "{}\nhint: options saved in the checkpoint stay on unless switched off, for example with --all=false",
                crate::cli::settings_message(&error)
            )));
        }
        if settings.max_regularity_tests.is_some() && !(settings.regular && settings.checks_flag())
        {
            return Err(ResumeError::Invalid(
                crate::cli::REGULARITY_TESTS_MESSAGE.into(),
            ));
        }
        let mut warnings = Vec::new();
        if settings.break_symmetries {
            if settings.goal == Goal::All {
                warnings.push(
                    "--break-symmetries is ignored with --all\na complete list needs every triangulation"
                        .into(),
                );
            } else {
                warnings.push("with --break-symmetries, the counts are observed lower bounds\nwhether a triangulation of the requested type exists is still decided exactly".into());
            }
        }
        if settings.flag_sat && settings.flag {
            warnings.push("--flag is redundant with --flag-sat\n--flag-sat already finds only flag triangulations; --flag independently checks each of them again".into());
        }
        if let Some(previous) = saved_settings {
            let mut enabled = Vec::new();
            for (name, old, new) in [
                ("--regular", previous.regular, settings.regular),
                ("--flag", previous.flag, settings.flag),
                ("--flag-sat", previous.flag_sat, settings.flag_sat),
                (
                    "--flag-carrier",
                    previous.flag_carrier,
                    settings.flag_carrier,
                ),
            ] {
                if !old && new {
                    enabled.push(name);
                }
            }
            if !enabled.is_empty() {
                warnings.push(format!(
                    "enabling {} on a resumed run is almost never what you want\nthe completed results are kept and were not checked for it\nhint: start a new run from the input file instead",
                    enabled.join(", ")
                ));
            }
        }
        if let Some(saved) = &saved {
            if saved.result_settings.values().any(|&i| {
                saved
                    .settings_history
                    .get(i)
                    .is_some_and(|s| !s.same_query(settings).unwrap_or(false))
            }) {
                warnings.push("this run mixes different requests\nresults completed with other options are kept, but left out of the counts".into());
            }
            if saved.legacy_timing {
                warnings.push("the elapsed time is only an estimate\nthe checkpoint was written by an older version, which did not save it".into());
            }
            if !saved.attempt_elapsed.is_empty() {
                warnings.push("unfinished polytopes start again from the beginning\nthe time already spent on them is added to their seconds".into());
            }
        }
        if settings.flag_carrier && settings.max_regularity_tests.is_some() {
            warnings.push("--max-regularity-tests has no effect with --flag-carrier\nit limits the tests of non-flag triangulations, and --flag-carrier makes none".into());
        }
        let input_path = input_path
            .or_else(|| saved.as_ref().map(|s| s.input.as_path()))
            .ok_or_else(|| ResumeError::Invalid("no input file was given".into()))?;
        let original_input = fs::canonicalize(input_path).map_err(|source| match resume_path {
            Some(checkpoint) => ResumeError::Invalid(format!(
                "cannot read {}: {}\nit is the input file of the checkpoint {}\nhint: put the input file back at this path",
                shown(input_path),
                io_text(&source),
                shown(checkpoint)
            )),
            None => read_error(input_path)(source),
        })?;
        if !original_input.is_file() {
            return Err(not_a_file(&original_input));
        }
        if let Some(resume_path) = resume_path {
            reject_alias(&original_input, resume_path)?;
        }
        let default_checkpoint = {
            let mut name = original_input.as_os_str().to_owned();
            name.push(".resume.json");
            PathBuf::from(name)
        };
        let checkpoint = absolute_destination(
            checkpoint_path
                .or(resume_path)
                .unwrap_or(&default_checkpoint),
        )?;
        reject_alias(&original_input, &checkpoint)?;
        let mut source = File::open(&original_input).map_err(read_error(&original_input))?;
        // The computation reads a private copy, unaffected by later edits.
        let temporary = std::env::temp_dir();
        let copy_error = access_error("copy the input to the temporary directory", &temporary);
        let mut snapshot = tempfile::NamedTempFile::new().map_err(copy_error)?;
        let mut hasher = Sha256::new();
        let mut bytes = [0_u8; 64 * 1024];
        loop {
            let n = source
                .read(&mut bytes)
                .map_err(read_error(&original_input))?;
            if n == 0 {
                break;
            }
            let block = bytes
                .get(..n)
                .ok_or_else(|| ResumeError::Invalid("input read size is invalid".into()))?;
            snapshot.write_all(block).map_err(copy_error)?;
            hasher.update(block);
        }
        snapshot.flush().map_err(copy_error)?;
        let hash = format!("{:x}", hasher.finalize());
        if saved.as_ref().is_some_and(|s| s.input_sha256 != hash) {
            return Err(ResumeError::Invalid(format!(
                "cannot resume: the input file {} has changed since the checkpoint was written\nthe completed results may belong to other polytopes\nhint: restore the old file, or start a new run with: unitrisat {}",
                shown(&original_input),
                shell_word(&original_input)
            )));
        }
        let mut eta_ids = runtime.terminal_output.running.then(Vec::new);
        let mut total = 0_u64;
        for record in input::open_points(snapshot.path())? {
            let record = record.map_err(|source| ResumeError::Parse {
                path: original_input.clone(),
                source,
            })?;
            if let Some(ids) = &mut eta_ids {
                ids.push(crate::eta::descriptor(&record.vertices));
            }
            total = total
                .checked_add(1)
                .ok_or_else(|| ResumeError::Invalid("too many input records".into()))?;
        }
        let resumed = saved.is_some();
        let state = if let Some(mut saved) = saved {
            if saved.total != total {
                let reason = format!(
                    "it counts {} polytopes, but the input file has {total}",
                    saved.total
                );
                return Err(cannot_resume(resume_path.unwrap_or(&checkpoint), &reason));
            }
            saved.input = original_input.clone();
            saved.settings = settings.into();
            saved.runtime = runtime;
            if !saved.settings_history.contains(&saved.settings) {
                saved.settings_history.push(saved.settings.clone());
            }
            saved.running_since = Instant::now();
            saved
        } else {
            State {
                version: 3,
                input: original_input.clone(),
                input_sha256: hash,
                total,
                settings: settings.into(),
                attempts: BTreeMap::new(),
                active: BTreeSet::new(),
                runtime,
                elapsed: Duration::ZERO,
                started_unix: SystemTime::now()
                    .duration_since(SystemTime::UNIX_EPOCH)
                    .ok(),
                legacy_timing: false,
                attempt_elapsed: BTreeMap::new(),
                timings: BTreeMap::new(),
                settings_history: vec![settings.into()],
                result_settings: BTreeMap::new(),
                running_since: Instant::now(),
                active_started: BTreeMap::new(),
            }
        };
        Ok(Self {
            snapshot,
            checkpoint,
            original_input,
            settings,
            total,
            warnings,
            eta_ids: eta_ids.map(Arc::from),
            resumed,
            state: Arc::new(Mutex::new(state)),
            running: Arc::new(Mutex::new(true)),
        })
    }

    pub(crate) fn estimator(&self) -> Result<Option<crate::eta::Estimator>, ResumeError> {
        let Some(ids) = &self.eta_ids else {
            return Ok(None);
        };
        let state = self.state()?;
        let mut estimator = crate::eta::Estimator::new(Arc::clone(ids));
        for (&index, attempt) in &state.attempts {
            if matches!(attempt, Attempt::Completed { .. }) {
                // v1-v3 lack per-result execution topology (outer workers and
                // internal Rayon threads). Retire old work but calibrate anew.
                estimator.restore_completed(index);
            }
        }
        Ok(Some(estimator))
    }

    /// Restored or newly selected computation settings.
    pub fn settings(&self) -> Settings {
        self.settings
    }
    /// Canonical path of the original user input.
    pub fn input_path(&self) -> &Path {
        &self.original_input
    }
    /// The immutable input snapshot to use for all computation.
    pub fn snapshot_path(&self) -> &Path {
        self.snapshot.path()
    }
    /// Destination written when interrupted.
    pub fn checkpoint_path(&self) -> &Path {
        &self.checkpoint
    }
    /// Number of validated input records.
    pub fn total(&self) -> u64 {
        self.total
    }
    /// Whether this run continues a saved snapshot.
    pub fn resumed(&self) -> bool {
        self.resumed
    }

    /// Runtime options after saved preferences and explicit overrides are merged.
    pub fn runtime(&self) -> Result<RuntimeOptions, ResumeError> {
        Ok(self.state()?.runtime.clone())
    }
    /// Diagnostics which must be displayed even with terminal output disabled.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }
    /// What would keep Ctrl+C from saving the run, or what it would replace.
    pub(crate) fn checkpoint_warnings(&self) -> Vec<String> {
        let mut warnings = Vec::new();
        let name = shown(&self.checkpoint);
        if !self.resumed && self.checkpoint.exists() {
            let hint = if is_checkpoint(&self.checkpoint).unwrap_or(false) {
                format!(
                    "to continue the earlier run instead: unitrisat {}",
                    shell_word(&self.checkpoint)
                )
            } else {
                "choose another file with --checkpoint".into()
            };
            warnings.push(format!(
                "{name} exists and will be replaced if this run is interrupted\nhint: {hint}"
            ));
        }
        if let Some(parent) = self.checkpoint.parent()
            && let Err(error) = tempfile::NamedTempFile::new_in(parent)
        {
            warnings.push(format!(
                "the results cannot be saved if this run is interrupted\ncannot write in {}: {}\nhint: choose another place with --checkpoint FILE",
                shown(parent),
                io_text(&error)
            ));
        }
        warnings
    }

    /// The failed polytopes, and those whose search for the current request
    /// was cut short.
    pub(crate) fn unfinished(&self) -> Result<(Vec<u64>, Vec<u64>), ResumeError> {
        let mut failed = Vec::new();
        let mut capped = Vec::new();
        for (&index, attempt) in &self.state()?.attempts {
            match attempt {
                Attempt::Failed { .. } => failed.push(index),
                Attempt::Completed { row } => {
                    if Row::parse(row).is_some_and(|row| row.status == Status::Capped) {
                        capped.push(index);
                    }
                }
            }
        }
        // Not under the lock, which this takes again.
        let mut current = Vec::new();
        for index in capped {
            if self.result_matches_request(index)? {
                current.push(index);
            }
        }
        Ok((failed, current))
    }

    /// Active-session wall time, including previous sessions but excluding offline gaps.
    pub fn elapsed(&self) -> Result<Duration, ResumeError> {
        let state = self.state()?;
        Ok(state.elapsed.saturating_add(state.running_since.elapsed()))
    }
    /// Original run start as a duration since the Unix epoch; unknown for legacy files.
    pub fn started_unix(&self) -> Result<Option<Duration>, ResumeError> {
        Ok(self.state()?.started_unix)
    }
    /// Whether a retained result was computed for the current request. Execution
    /// solver and mode changes do not change the requested result.
    pub(crate) fn result_matches_request(&self, index: u64) -> Result<bool, ResumeError> {
        let state = self.state()?;
        let saved = state
            .result_settings
            .get(&index)
            .and_then(|&origin| state.settings_history.get(origin))
            .ok_or_else(|| {
                ResumeError::Invalid("completed result has no request provenance".into())
            })?;
        saved.same_query(self.settings)
    }

    /// All retained completed rows, with their saved completed-stage timings.
    pub fn completed_rows(
        &self,
    ) -> Result<Vec<(Row, Option<crate::job::StageTimes>)>, ResumeError> {
        let state = self.state()?;
        Ok(state
            .attempts
            .iter()
            .filter_map(|(index, a)| match a {
                Attempt::Completed { row } => {
                    Row::parse(row).map(|r| (r, state.timings.get(index).copied().map(Into::into)))
                }
                _ => None,
            })
            .collect())
    }

    fn state(&self) -> Result<MutexGuard<'_, State>, ResumeError> {
        self.state
            .lock()
            .map_err(|_| ResumeError::Invalid("checkpoint state lock was poisoned".into()))
    }

    /// Return a previously completed row; failures and interrupted work are
    /// intentionally absent and must be recomputed.
    pub fn completed(&self, index: u64) -> Result<Option<Row>, ResumeError> {
        let state = self.state()?;
        offset(index)?;
        match state.attempts.get(&index) {
            Some(Attempt::Completed { row }) => Ok(Row::parse(row)),
            _ => Ok(None),
        }
    }

    /// Mark a job running. Independent indices may start and finish in any
    /// order; completed rows must be replayed rather than started again.
    pub fn begin(&self, index: u64) -> Result<(), ResumeError> {
        let mut state = self.state()?;
        if index == 0
            || index > state.total
            || state.active.contains(&index)
            || matches!(state.attempts.get(&index), Some(Attempt::Completed { .. }))
        {
            return Err(ResumeError::Invalid(
                "job index must be valid, inactive, and not already completed".into(),
            ));
        }
        // A retried failure becomes active, never both failed and active.
        state.attempts.remove(&index);
        state.active.insert(index);
        state.active_started.insert(index, Instant::now());
        Ok(())
    }

    /// Retain a completed result. Capped and regularity-limited rows retain their
    /// explicit status and remain completed according to the original settings.
    pub fn finish(&self, row: Row) -> Result<Row, ResumeError> {
        self.finish_timed(row, None)
    }

    /// Complete a job and retain its stage timings. Prior interrupted/failed
    /// attempt time is added to the newly computed row's elapsed cost.
    pub fn finish_timed(
        &self,
        row: Row,
        timings: Option<crate::job::StageTimes>,
    ) -> Result<Row, ResumeError> {
        self.finish_timed_then(row, timings, |_| Ok(()))
    }

    /// [`Self::finish_timed`], running `emit` on the final row after
    /// validation and before the result is retained. The checkpoint lock is
    /// held throughout, so an interruption snapshot either contains the
    /// result and everything `emit` wrote, or neither; if `emit` fails the
    /// job stays unfinished.
    pub(crate) fn finish_timed_then<E: From<ResumeError>>(
        &self,
        mut row: Row,
        timings: Option<crate::job::StageTimes>,
        emit: impl FnOnce(&Row) -> Result<(), E>,
    ) -> Result<Row, E> {
        let mut state = self.state()?;
        let prior = state
            .attempt_elapsed
            .get(&row.index)
            .copied()
            .unwrap_or_default();
        row.seconds += prior.as_secs_f64();
        let text = row.to_string();
        if row.status == Status::Skipped || Row::parse(&text).is_none() {
            return Err(ResumeError::Invalid(
                "a completed job must have a valid result row".into(),
            )
            .into());
        }
        if let Some(t) = timings
            && [t.lattice, t.formula, t.search]
                .into_iter()
                .any(|v| Duration::try_from_secs_f64(v).is_err())
        {
            return Err(ResumeError::Invalid("invalid stage timings".into()).into());
        }
        if !state.active.contains(&row.index) {
            return Err(ResumeError::Invalid(
                "result does not belong to an active polytope".into(),
            )
            .into());
        }
        let origin = state
            .settings_history
            .iter()
            .position(|s| s == &state.settings)
            .ok_or_else(|| ResumeError::Invalid("missing current settings provenance".into()))?;
        emit(&row)?;
        state.active.remove(&row.index);
        state.active_started.remove(&row.index);
        state.attempt_elapsed.remove(&row.index);
        state.result_settings.insert(row.index, origin);
        if let Some(t) = timings {
            state.timings.insert(row.index, t.into());
        }
        state
            .attempts
            .insert(row.index, Attempt::Completed { row: text });
        Ok(row)
    }

    /// Retain an unsuccessful attempt for diagnosis; resume retries it.
    pub fn fail(&self, index: u64, error: String) -> Result<(), ResumeError> {
        if error.is_empty() {
            return Err(ResumeError::Invalid(
                "failed jobs require an error description".into(),
            ));
        }
        self.record(index, Attempt::Failed { index, error })
    }

    fn record(&self, index: u64, attempt: Attempt) -> Result<(), ResumeError> {
        let mut state = self.state()?;
        if !state.active.remove(&index) {
            return Err(ResumeError::Invalid(
                "result does not belong to an active polytope".into(),
            ));
        }
        if let Some(started) = state.active_started.remove(&index) {
            let carried = state.attempt_elapsed.entry(index).or_default();
            *carried = carried.saturating_add(started.elapsed());
        }
        state.attempts.insert(index, attempt);
        Ok(())
    }

    /// Atomically save a consistent preliminary-results snapshot. The old file
    /// remains intact if serialization or writing fails before replacement.
    pub fn save(&self) -> Result<(), ResumeError> {
        // Hold the state lock through replacement so simultaneous saves cannot
        // overwrite a newer snapshot with an older one. Row strings are borrowed.
        let state = self.state()?;
        save(&state, &self.checkpoint)
    }

    /// Install the executable's single process-wide Ctrl+C handler. It saves a
    /// coherent snapshot and exits 130 on success, or 1 with an error on failure.
    /// This does not introduce callbacks in any numerical inner loop.
    pub fn install_ctrlc(&self) -> Result<(), ResumeError> {
        let state = Arc::clone(&self.state);
        let running = Arc::clone(&self.running);
        let destination = self.checkpoint.clone();
        let snapshot = self.snapshot.path().to_owned();
        let handler = move || {
            // Serialize saving against Session::drop, including early error
            // returns. Once saving starts the main thread cannot exit before
            // the checkpoint is durable; once the session ends, a late signal
            // cannot start a stale save. Hold this guard through process exit.
            let running = running.lock().unwrap_or_else(|error| error.into_inner());
            if !*running {
                return;
            }
            save_last(&state, &destination, |result, state| {
                let (code, level, text) = match (result, state) {
                    (Ok(()), Some(state)) => {
                        let completed = state
                            .attempts
                            .values()
                            .filter(|attempt| matches!(attempt, Attempt::Completed { .. }))
                            .count();
                        let text = format!(
                            "interrupted after {completed} of {} polytopes\nthe results so far are saved in {}\nhint: resume with: unitrisat {}",
                            state.total,
                            shown(&destination),
                            shell_word(&destination)
                        );
                        (130, Level::Warning, text)
                    }
                    (Err(error), _) => {
                        let text =
                            format!("interrupted, and the results could not be saved\n{error}");
                        (1, Level::Error, text)
                    }
                    (Ok(()), None) => (1, Level::Error, "interrupted".into()),
                };
                let mut err = io::stderr();
                let colour = message::colour(io::IsTerminal::is_terminal(&err));
                // The terminal has echoed ^C on the current line.
                let text = format!("\n{}", message::render(level, &text, colour));
                let _ = err.write_all(text.as_bytes());
                let _ = fs::remove_file(&snapshot);
                std::process::exit(code);
            });
        };
        #[cfg(not(target_os = "emscripten"))]
        ctrlc::set_handler(handler)?;
        // WebAssembly has no signals.
        #[cfg(target_os = "emscripten")]
        drop(handler);
        Ok(())
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        // If the signal handler won the gate, this blocks until its save and
        // process exit. Otherwise this is the run's completion boundary.
        let mut running = self
            .running
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        *running = false;
    }
}

/// Saves the last snapshot and calls `exit`, which ends the process, with the
/// state still locked: a job that finished after the snapshot would still
/// write its result, and a resumed run would write it again. `exit` also gets
/// the saved state, unless its lock was poisoned.
fn save_last(
    state: &Mutex<State>,
    destination: &Path,
    exit: impl FnOnce(Result<(), ResumeError>, Option<&State>),
) {
    let state = state.lock();
    let result = match &state {
        Ok(state) => save(state, destination),
        Err(_) => Err(ResumeError::Invalid(
            "checkpoint state lock was poisoned".into(),
        )),
    };
    exit(result, state.as_deref().ok());
}

fn absolute_destination(path: &Path) -> Result<PathBuf, ResumeError> {
    let absolute = if path.is_absolute() {
        path.to_owned()
    } else {
        std::env::current_dir()?.join(path)
    };
    let no_name = || {
        ResumeError::Invalid(format!(
            "the checkpoint must be a file, but {} is a directory",
            shown(path)
        ))
    };
    let parent = absolute.parent().ok_or_else(no_name)?;
    let name = absolute.file_name().ok_or_else(no_name)?;
    let directory =
        fs::canonicalize(parent).map_err(access_error("open the checkpoint directory", parent))?;
    Ok(directory.join(name))
}

fn reject_alias(input: &Path, destination: &Path) -> Result<(), ResumeError> {
    match fs::symlink_metadata(destination) {
        Ok(metadata) => {
            if metadata.file_type().is_symlink() {
                return Err(ResumeError::Invalid(format!(
                    "the checkpoint {} is a symbolic link\nhint: give the file itself",
                    shown(destination)
                )));
            }
            if !metadata.is_file() {
                return Err(ResumeError::Invalid(format!(
                    "the checkpoint must be a file, but {} is {}\nhint: choose another file with --checkpoint",
                    shown(destination),
                    if metadata.is_dir() {
                        "a directory"
                    } else {
                        "a device or pipe"
                    }
                )));
            }
            if same_file::is_same_file(input, destination).map_err(read_error(destination))? {
                return Err(ResumeError::Invalid(format!(
                    "the checkpoint must not be the input file {}\nhint: choose another file with --checkpoint",
                    shown(input)
                )));
            }
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => {}
        Err(error) => return Err(read_error(destination)(error)),
    }
    Ok(())
}

fn save(state: &State, destination: &Path) -> Result<(), ResumeError> {
    reject_alias(&state.input, destination)?;
    write_checkpoint(state, destination).map_err(|error| match error {
        ResumeError::Io(source) => access_error("write the checkpoint", destination)(source),
        other => other,
    })
}

fn write_checkpoint(state: &State, destination: &Path) -> Result<(), ResumeError> {
    let parent = destination
        .parent()
        .ok_or_else(|| ResumeError::Invalid("checkpoint needs a parent directory".into()))?;
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    #[derive(Serialize)]
    struct Snapshot<'a> {
        #[serde(flatten)]
        state: &'a State,
        elapsed: Duration,
        attempt_elapsed: BTreeMap<u64, Duration>,
    }
    let mut attempt_elapsed = state.attempt_elapsed.clone();
    for (&index, started) in &state.active_started {
        let carried = attempt_elapsed.entry(index).or_default();
        *carried = carried.saturating_add(started.elapsed());
    }
    let snapshot = Snapshot {
        state,
        elapsed: state.elapsed.saturating_add(state.running_since.elapsed()),
        attempt_elapsed,
    };
    serde_json::to_writer_pretty(&mut temporary, &snapshot)?;
    temporary.write_all(b"\n")?;
    temporary.as_file().sync_all()?;
    temporary
        .persist(destination)
        .map_err(|error| ResumeError::Io(error.error))?;
    // Directory fsync makes the rename durable on Unix. Windows does not permit
    // opening ordinary directory handles through std::fs::File.
    #[cfg(unix)]
    File::open(parent)?.sync_all()?;
    Ok(())
}

#[cfg(test)]
mod tests;
