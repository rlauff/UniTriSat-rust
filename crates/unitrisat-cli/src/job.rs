//! The per-polytope job of the CLI on top of the library's [`Search`]: the
//! TSV result [`Row`], stage timings in seconds, and the run variants the
//! drivers use (counts only, with progress, streaming targets to a sink,
//! retaining targets for the Julia bridge).

use std::{
    fmt,
    io::{self, Write},
    ops::ControlFlow,
    time::Instant,
};
pub use unitrisat::{IntersectionBackend, Mode, Settings, SettingsError};
use unitrisat::{Matrix, Outcome, Report, Retain, Search, Triangulation};

/// The header line of a TSV result file.
pub const TSV_HEADER: &str =
    "# idx\tstatus\tn_triangulations\tn_regular\tn_flag\tn_quadratic\tseconds";

/// The status column of a [`Row`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Status {
    /// The requested search completed. With regularity conflict learning,
    /// regular targets are exact but visited-candidate counts can omit
    /// nonregular triangulations pruned by learned clauses. First-target
    /// searches report encountered counts, which may omit symmetry-equivalent
    /// candidates even when the requested target is proved absent.
    Ok,
    /// The search was cut short by the solution cap or the timeout: the
    /// counts are lower bounds.
    Capped,
    /// The regularity-test cap skipped a test before any regular
    /// triangulation was seen: the regular count is a lower bound. Encountered
    /// triangulation/flag counts can also be lower bounds when learning prunes
    /// candidates; the completed quadratic target count remains exact.
    RegLimit,
    /// No result: the polytope was skipped or its job failed. The row has
    /// no counts (written as -1).
    Skipped,
}

impl Status {
    /// Every status, the closed vocabulary of the result rows.
    pub const ALL: [Self; 4] = [Self::Ok, Self::Capped, Self::RegLimit, Self::Skipped];

    /// The status as written in a result row.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ok => "ok",
            Self::Capped => "capped",
            Self::RegLimit => "reglimit",
            Self::Skipped => "skipped",
        }
    }

    /// The status written as `text`, if it is one.
    pub fn parse(text: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|s| s.as_str() == text)
    }
}

/// One per-polytope result row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Row {
    /// One-based index of the polytope in its file.
    pub index: u64,
    /// What the counts mean.
    pub status: Status,
    /// Triangulations encountered; learning can prune additional nonregular
    /// candidates that do not contribute to this count.
    pub triangulations: u64,
    /// Regular triangulations seen (0 without the regular filter).
    pub regular: u64,
    /// Flag triangulations seen (0 unless a flag option is enabled).
    pub flag: u64,
    /// Regular flag triangulations seen (requires regularity and either flag option).
    pub quadratic: u64,
    /// Wall-clock seconds of the job.
    pub seconds: f64,
}

impl Row {
    /// The `skipped` row of polytope `index` (all counts 0, written as -1).
    pub fn skipped(index: u64, seconds: f64) -> Self {
        Self {
            index,
            status: Status::Skipped,
            triangulations: 0,
            regular: 0,
            flag: 0,
            quadratic: 0,
            seconds,
        }
    }

    /// Writes the row with a trailing LF.
    pub fn write<W: Write>(&self, out: &mut W) -> io::Result<()> {
        writeln!(out, "{self}")
    }

    /// Parses one row without its line terminator. Only the exact text
    /// [`Row::write`] produces is accepted (positive index, a status of
    /// [`Status::ALL`], counts in canonical form, all -1 for `skipped`,
    /// finite non-negative seconds with four decimals); anything else, a
    /// torn or foreign row included, is `None`.
    pub fn parse(text: &str) -> Option<Self> {
        let fields: Vec<&str> = text.split('\t').collect();
        let [index, status, counts @ .., seconds] = fields.as_slice() else {
            return None;
        };
        let [triangulations, regular, flag, quadratic] = counts else {
            return None;
        };
        let status = Status::parse(status)?;
        let count = |text: &str| -> Option<u64> {
            if status == Status::Skipped {
                (text == "-1").then_some(0)
            } else {
                text.parse().ok()
            }
        };
        let row = Self {
            index: index.parse().ok().filter(|&i| i >= 1)?,
            status,
            triangulations: count(triangulations)?,
            regular: count(regular)?,
            flag: count(flag)?,
            quadratic: count(quadratic)?,
            seconds: seconds
                .parse::<f64>()
                .ok()
                .filter(|s| s.is_finite() && *s >= 0.0)?,
        };
        (row.regular <= row.triangulations
            && row.flag <= row.triangulations
            && row.quadratic <= row.regular.min(row.flag)
            && row.to_string() == text)
            .then_some(row)
    }
}

/// The row without its LF: tab-separated, seconds with four decimals.
impl fmt::Display for Row {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}\t{}\t", self.index, self.status.as_str())?;
        if self.status == Status::Skipped {
            f.write_str("-1\t-1\t-1\t-1\t")?;
        } else {
            write!(
                f,
                "{}\t{}\t{}\t{}\t",
                self.triangulations, self.regular, self.flag, self.quadratic
            )?;
        }
        write!(f, "{:.4}", self.seconds)
    }
}

impl Row {
    /// The row of polytope `index` for a search that ended with `report`,
    /// with the job's wall time `seconds`. Unclassified counts are 0.
    pub fn from_report(index: u64, report: &Report, seconds: f64) -> Self {
        let counts = &report.counts;
        Self {
            index,
            status: status(report.outcome, counts.regularity_limited),
            triangulations: counts.triangulations,
            // Under a flag restriction the library reports the regular flag
            // triangulations as quadratic only; rows keep them in both columns.
            regular: counts.regular.or(counts.quadratic).unwrap_or(0),
            flag: counts.flag.unwrap_or(0),
            quadratic: counts.quadratic.unwrap_or(0),
            seconds,
        }
    }
}

/// The row status of a search that ended with `outcome`; `limited` says
/// that the regularity-test cap skipped a test before any regular
/// triangulation was seen.
pub(crate) fn status(outcome: Outcome, limited: bool) -> Status {
    match outcome {
        Outcome::Complete | Outcome::Found if limited => Status::RegLimit,
        Outcome::Complete | Outcome::Found => Status::Ok,
        // A lower bound, never `ok`.
        _ => Status::Capped,
    }
}

/// Failure of a job.
#[derive(Debug, thiserror::Error)]
pub enum JobError {
    /// The search failed.
    #[error("{}", message(.0))]
    Search(#[from] unitrisat::Error),
    /// The job panicked: a bug, reported instead of ending the batch.
    #[error("panic: {0}")]
    Panic(String),
    /// The target callback asked to stop the search.
    #[error("the target triangulation receiver stopped the search")]
    Stopped,
}

/// The message of a library error: the failing stage and its causes, for
/// example `hull: ...`; settings conflicts in terms of the flags.
fn message(error: &unitrisat::Error) -> String {
    if let Some(settings) = error.settings() {
        return crate::cli::settings_message(settings).replace('\n', "; ");
    }
    let mut message = error.to_string();
    let mut cause = std::error::Error::source(error);
    while let Some(inner) = cause {
        message.push_str(": ");
        message.push_str(&inner.to_string());
        cause = inner.source();
    }
    message
}

/// Wall times of the consecutive pipeline stages, in seconds.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StageTimes {
    /// Projection, hull, lattice points, simplices and faces.
    pub lattice: f64,
    /// Formula and (except incremental mode) intersections.
    pub formula: f64,
    /// Classifier setup, search and classification.
    pub search: f64,
}

impl From<unitrisat::StageTimes> for StageTimes {
    fn from(t: unitrisat::StageTimes) -> Self {
        Self {
            lattice: t.lattice.as_secs_f64(),
            formula: t.formula.as_secs_f64(),
            search: t.search.as_secs_f64(),
        }
    }
}

/// A completed stage or transition in one polytope's computation; see
/// [`unitrisat::Progress`].
#[derive(Clone, Copy, Debug)]
pub enum Progress {
    /// Lattice points have been computed.
    Points {
        /// Number of lattice points.
        count: usize,
    },
    /// Candidate simplices have been computed.
    Simplices {
        /// Number of candidate simplices.
        count: usize,
    },
    /// Formula construction is complete; classifier setup and search begin.
    Solving,
    /// Live counters from incremental solving.
    Incremental {
        /// Intersection clauses successfully inserted into the solver.
        clauses_added: usize,
        /// Solver calls that actually returned a stopped status.
        interruptions: u64,
    },
    /// Live classification counts.
    Classification {
        /// Triangulations reached by classification, including in-flight tests.
        triangulations: u64,
        /// Completed positive regularity tests.
        regular: u64,
        /// Completed negative regularity tests.
        non_regular: u64,
        /// Completed positive flag tests.
        flag: u64,
        /// Completed negative flag tests.
        non_flag: u64,
        /// Completed positive tests for both properties.
        quadratic: u64,
    },
    /// The job completed successfully, including a capped search.
    Finished {
        /// Wall times of the consecutive pipeline stages.
        timings: StageTimes,
    },
}

impl Progress {
    /// The CLI event of a library event, if the CLI shows it.
    fn from_library(event: unitrisat::Progress) -> Option<Self> {
        use unitrisat::Progress as P;
        Some(match event {
            P::Points { count, .. } => Self::Points { count },
            P::Simplices { count, .. } => Self::Simplices { count },
            P::Solving => Self::Solving,
            P::Incremental {
                clauses_added,
                interruptions,
                ..
            } => Self::Incremental {
                clauses_added,
                interruptions,
            },
            P::Classification {
                triangulations,
                regular,
                non_regular,
                flag,
                non_flag,
                quadratic,
                ..
            } => Self::Classification {
                triangulations,
                regular,
                non_regular,
                flag,
                non_flag,
                quadratic,
            },
            P::Finished { timings, .. } => Self::Finished {
                timings: timings.into(),
            },
            _ => return None,
        })
    }
}

/// The receiver of [`run_streaming`]: called once for every target
/// triangulation, possibly from several threads at once. Returning `false`
/// stops the search; the job then fails with [`JobError::Stopped`].
pub type Sink<'a> = dyn Fn(Target<'_>) -> bool + Sync + 'a;

/// A target triangulation as handed to a [`Sink`].
#[derive(Clone, Copy, Debug)]
pub struct Target<'a>(Triangulation<'a>);

impl<'a> Target<'a> {
    /// The increasing zero-based simplex indices.
    pub fn simplices(&self) -> &'a [u32] {
        self.0.simplex_indices()
    }

    /// The simplices as lists of zero-based lattice point indices (dimension
    /// plus one each), in the order of [`Self::simplices`].
    pub fn point_indices(&self) -> impl Iterator<Item = &'a [u32]> + 'a {
        self.0.simplices().map(|simplex| simplex.points())
    }
}

/// The result of [`run_streaming`]; the targets went to the [`Sink`].
#[derive(Debug)]
pub struct Stream {
    /// Counts, status and total job wall time.
    pub row: Row,
    /// Exact search termination reason.
    pub outcome: Outcome,
    /// Lattice points in the input coordinates, indexed by
    /// [`Target::point_indices`]; only the given vertices if a limit ended the
    /// search while the lattice points were listed.
    pub points: Matrix,
    /// Wall times of consecutive pipeline stages.
    pub timings: StageTimes,
}

/// Detailed output for adapters that retain target triangulations.
#[derive(Debug)]
pub struct Detailed {
    /// Counts, status and total job wall time.
    pub row: Row,
    /// Exact search termination reason.
    pub outcome: Outcome,
    /// Lattice points in the effective full-dimensional coordinates; the
    /// given vertices, with no simplex, if a limit ended the search while the
    /// lattice points were listed.
    pub points: Matrix,
    /// Flat simplex vertex indices into `points`.
    pub simplices: Vec<u32>,
    /// Retained target triangulations, as zero-based simplex indices.
    pub triangulations: Vec<Vec<u32>>,
    /// Wall times of consecutive pipeline stages.
    pub timings: StageTimes,
}

/// Runs the search of polytope `index` and returns its result row.
pub fn run(index: u64, vertices: &Matrix, settings: &Settings) -> Result<Row, JobError> {
    let start = Instant::now();
    let report = Search::new(vertices, settings).run()?;
    Ok(Row::from_report(index, &report, seconds(start)))
}

/// [`run`] with live stage notifications on the calling thread.
pub fn run_with_progress(
    index: u64,
    vertices: &Matrix,
    settings: &Settings,
    observer: &mut impl FnMut(Progress),
) -> Result<Row, JobError> {
    let start = Instant::now();
    let report = Search::new(vertices, settings)
        .progress(|event| {
            if let Some(event) = Progress::from_library(event) {
                observer(event);
            }
        })
        .run()?;
    Ok(Row::from_report(index, &report, seconds(start)))
}

/// Runs the search, handing every target triangulation to `sink` as it is
/// found instead of retaining it.
pub fn run_streaming(
    index: u64,
    vertices: &Matrix,
    settings: &Settings,
    sink: &Sink<'_>,
) -> Result<Stream, JobError> {
    streaming(index, vertices, settings, sink, None)
}

/// [`run_streaming`] with the notifications of [`run_with_progress`].
pub fn run_streaming_with_progress(
    index: u64,
    vertices: &Matrix,
    settings: &Settings,
    sink: &Sink<'_>,
    observer: &mut impl FnMut(Progress),
) -> Result<Stream, JobError> {
    streaming(index, vertices, settings, sink, Some(observer))
}

/// The settings for a job that keeps the geometry for its points and the
/// targets only: they may leave out other simplices, which a kept geometry
/// would otherwise include ([`Settings::short_first`]).
fn any_geometry(settings: &Settings) -> Settings {
    settings.with_short_first(Some(settings.effective_short_first()))
}

fn streaming(
    index: u64,
    vertices: &Matrix,
    settings: &Settings,
    sink: &Sink<'_>,
    observer: Option<&mut dyn FnMut(Progress)>,
) -> Result<Stream, JobError> {
    let start = Instant::now();
    let search = Search::new(vertices, &any_geometry(settings))
        .keep_geometry()
        .for_each_target(|candidate| {
            if sink(Target(candidate.triangulation())) {
                ControlFlow::Continue(())
            } else {
                ControlFlow::Break(())
            }
        });
    let search = match observer {
        Some(observer) => search.progress(move |event| {
            if let Some(event) = Progress::from_library(event) {
                observer(event);
            }
        }),
        None => search,
    };
    let report = search.run()?;
    if report.outcome == Outcome::Stopped {
        return Err(JobError::Stopped);
    }
    let row = Row::from_report(index, &report, seconds(start));
    let timings = report.timings.into();
    // Without a geometry a limit ended the search while the lattice points
    // were listed; nothing went to the sink then.
    let points = report
        .geometry
        .map_or_else(|| vertices.clone(), |geometry| geometry.points().clone());
    Ok(Stream {
        row,
        outcome: report.outcome,
        points,
        timings,
    })
}

/// Runs the search, retaining the targets selected by `retain`, with the
/// geometry in projected coordinates. In automatic mode it may have only some
/// of the simplices.
pub fn run_detailed(
    index: u64,
    vertices: &Matrix,
    settings: &Settings,
    retain: Retain,
) -> Result<Detailed, JobError> {
    let start = Instant::now();
    let report = Search::new(vertices, &any_geometry(settings))
        .retain(retain)
        .keep_geometry()
        .run()?;
    let row = Row::from_report(index, &report, seconds(start));
    // Without a geometry a limit ended the search while the lattice points
    // were listed: there is no simplex and no triangulation then.
    let (simplices, points) = match &report.geometry {
        Some(geometry) => (
            geometry
                .simplices()
                .flat_map(|simplex| simplex.points().iter().copied())
                .collect(),
            geometry.projected_points().clone(),
        ),
        None => (Vec::new(), vertices.clone()),
    };
    Ok(Detailed {
        row,
        outcome: report.outcome,
        simplices,
        points,
        triangulations: report.triangulations,
        timings: report.timings.into(),
    })
}

/// Seconds since `start`.
fn seconds(start: Instant) -> f64 {
    start.elapsed().as_secs_f64()
}

#[cfg(test)]
mod tests;
