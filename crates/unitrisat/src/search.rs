//! Running a search: [`Search`] and what it reports.

use crate::{
    error::{Error, Inner},
    geometry::{Geometry, Triangulation},
    settings::{Goal, IntersectionBackend, Mode, Settings, SettingsError},
};
use std::{
    fmt,
    ops::ControlFlow,
    panic::{self, AssertUnwindSafe},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, Instant},
};
use unitrisat_core::{
    cnf::{self, Cnf},
    enumerate::{
        self, AnyTriangulation, Cancel, Classification, Classify, EnumerateError, Enumeration,
        Keep, Options,
    },
    intersect::{self, IntersectError},
    lattice::{self, Central},
    matrix::Matrix,
    quadratic::Quadratic,
    symmetry,
};

mod classification_progress;
#[cfg(test)]
mod tests;

/// A configured search for triangulations of one polytope.
///
/// Build it with [`Search::new`] (from vertices) or [`Search::on`] (on a
/// precomputed [`Geometry`]), ask for what you need, then call
/// [`Search::run`]. Only what is asked for is computed and kept:
///
/// - **Retention.** By default no triangulation is stored; the
///   [`Report`] has counts and timings only. [`Search::retain`] keeps the
///   first or all targets.
/// - **Visitors.** [`Search::for_each_target`] and
///   [`Search::for_each_candidate`] hand each triangulation to a callback as
///   it is found, borrowed, without storing it. Returning
///   [`ControlFlow::Break`] stops the search.
/// - **Lazy checks.** A visited [`Candidate`] knows what the search already
///   established; anything else ([`Triangulation::is_regular`],
///   [`Triangulation::regularity_witness`], [`Triangulation::is_flag`]) is
///   computed only when called. No regularity LP runs unless
///   [`Settings::regular`] is set or a lazy check asks for one.
/// - **Progress and cancellation.** [`Search::progress`] receives stage
///   events and live counts; a [`StopToken`] ends the search from another
///   thread.
///
/// Searches use the threads of the current rayon pool
/// (`pool.install(|| search.run())` to choose them). A panic anywhere in the
/// search, including in a callback, becomes an [`ErrorKind::Internal`]
/// error.
///
/// [`ErrorKind::Internal`]: crate::ErrorKind::Internal
///
/// # Examples
///
/// ```
/// use unitrisat::{Goal, Matrix, Outcome, Search, Settings};
/// let cube = unitrisat::families::hypercube(3)?;
/// let settings = Settings::default().with_goal(Goal::All).with_regular(true);
/// let report = Search::new(&cube, &settings).run()?;
/// assert_eq!(report.outcome, Outcome::Complete);
/// assert_eq!(report.counts.triangulations, 74 - 2); // 72 unimodular ones
/// assert_eq!(report.counts.regular, Some(72));
/// assert!(report.triangulations.is_empty()); // nothing retained
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[must_use = "a search does nothing until `run` is called"]
pub struct Search<'a> {
    input: Input<'a>,
    settings: Settings,
    retain: Retain,
    keep_geometry: bool,
    visitor: Option<Visitor<'a>>,
    progress: Option<Box<dyn FnMut(Progress) + 'a>>,
    stop: Option<StopToken>,
}

impl fmt::Debug for Search<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Search")
            .field("settings", &self.settings)
            .field("retain", &self.retain)
            .field("keep_geometry", &self.keep_geometry)
            .field("visits_all", &self.visitor.as_ref().map(|v| v.all))
            .field("progress", &self.progress.is_some())
            .field("stop", &self.stop)
            .finish_non_exhaustive()
    }
}

/// What a search starts from.
#[derive(Clone, Copy)]
enum Input<'a> {
    Vertices(&'a Matrix),
    Geometry(&'a Geometry),
}

/// The callback of a visiting search.
type VisitorFn<'a> = dyn Fn(&Candidate<'_>) -> ControlFlow<()> + Sync + 'a;

struct Visitor<'a> {
    /// Every candidate, not only the targets.
    all: bool,
    visit: Box<VisitorFn<'a>>,
}

impl<'a> Search<'a> {
    /// A search of the polytope with these vertices (one per row). The
    /// geometry is computed by [`Search::run`].
    pub fn new(vertices: &'a Matrix, settings: &Settings) -> Self {
        Self::with_input(Input::Vertices(vertices), settings)
    }

    /// A search on a precomputed geometry, which is not recomputed. Several
    /// searches may share one geometry. The settings must ask for the
    /// simplices the geometry was built for
    /// ([`SettingsError::SimplicesMismatch`] otherwise).
    pub fn on(geometry: &'a Geometry, settings: &Settings) -> Self {
        Self::with_input(Input::Geometry(geometry), settings)
    }

    fn with_input(input: Input<'a>, settings: &Settings) -> Self {
        Self {
            input,
            settings: *settings,
            retain: Retain::None,
            keep_geometry: false,
            visitor: None,
            progress: None,
            stop: None,
        }
    }

    /// Which target triangulations to keep in [`Report::triangulations`]
    /// (default [`Retain::None`]). On a search from vertices, retaining
    /// also keeps the geometry in [`Report::geometry`].
    pub fn retain(mut self, retain: Retain) -> Self {
        self.retain = retain;
        self
    }

    /// Move the computed geometry into [`Report::geometry`], for example to
    /// read the lattice points after streaming triangulations to a visitor.
    /// The geometry is moved, never cloned. Has no effect with
    /// [`Search::on`], whose geometry the caller already has.
    pub fn keep_geometry(mut self) -> Self {
        self.keep_geometry = true;
        self
    }

    /// Calls `visit` with every target triangulation, exactly those counted
    /// as targets, as it is found. Replaces an earlier visitor.
    ///
    /// The visitor may run concurrently on several solver threads. Returning
    /// [`ControlFlow::Break`] stops the search, which then ends with
    /// [`Outcome::Stopped`] (unless it had already ended otherwise); no
    /// further candidate is visited.
    pub fn for_each_target<F>(mut self, visit: F) -> Self
    where
        F: Fn(&Candidate<'_>) -> ControlFlow<()> + Sync + 'a,
    {
        self.visitor = Some(Visitor {
            all: false,
            visit: Box::new(visit),
        });
        self
    }

    /// Calls `visit` with every triangulation the search encounters, targets
    /// or not, as [`Search::for_each_target`] does for targets. Candidates
    /// excluded by learned regularity conflicts ([`Settings::regular_learn`])
    /// or by SAT-level restrictions are never encountered.
    pub fn for_each_candidate<F>(mut self, visit: F) -> Self
    where
        F: Fn(&Candidate<'_>) -> ControlFlow<()> + Sync + 'a,
    {
        self.visitor = Some(Visitor {
            all: true,
            visit: Box::new(visit),
        });
        self
    }

    /// Calls `observe` with stage events and, about every 100 ms while
    /// classifying, live counts. It always runs on the thread that calls
    /// [`Search::run`]; keep it short, since its time counts towards the
    /// timeout.
    pub fn progress<F: FnMut(Progress) + 'a>(mut self, observe: F) -> Self {
        self.progress = Some(Box::new(observe));
        self
    }

    /// Ends the search early when `token` is stopped, from any thread. The
    /// search then returns `Ok` with [`Outcome::Stopped`] and lower-bound
    /// counts.
    pub fn stop_token(mut self, token: &StopToken) -> Self {
        self.stop = Some(token.clone());
        self
    }

    /// Runs the search.
    ///
    /// # Errors
    ///
    /// [`ErrorKind::Settings`](crate::ErrorKind::Settings) for incompatible
    /// settings (checked before any computation), otherwise the failure of
    /// a stage; see [`ErrorKind`](crate::ErrorKind). Stopping early is not an
    /// error.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{ErrorKind, Goal, Matrix, Outcome, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let all = Settings::default().with_goal(Goal::All);
    /// let report = Search::new(&square, &all).run()?;
    /// assert_eq!((report.outcome, report.counts.triangulations), (Outcome::Complete, 2));
    /// // Incompatible settings fail before any computation.
    /// let error = Search::new(&square, &all.with_regular_learn(true)).run().unwrap_err();
    /// assert_eq!(error.kind(), ErrorKind::Settings);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn run(self) -> Result<Report, Error> {
        self.settings.validate()?;
        if let Input::Geometry(geometry) = self.input
            && geometry.simplices_kind() != self.settings.simplices
        {
            return Err(SettingsError::SimplicesMismatch.into());
        }
        let start = Instant::now();
        let Self {
            input,
            settings,
            retain,
            keep_geometry,
            visitor,
            progress,
            stop,
        } = self;
        let job = Job {
            settings,
            retain,
            keep_geometry,
            visitor: visitor.as_ref(),
            stop: stop.as_ref(),
            start,
        };
        let result = panic::catch_unwind(AssertUnwindSafe(|| match progress {
            Some(mut observe) => job.run::<true>(input, &mut |event| observe(event)),
            None => job.run::<false>(input, &mut |_| {}),
        }));
        result
            .map_err(|payload| Error::panic(payload.as_ref()))?
            .map_err(Error::from)
    }
}

/// Which target triangulations a search keeps.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Retain {
    /// None: only counts.
    #[default]
    None,
    /// The first one found.
    First,
    /// All of them, sorted.
    All,
}

/// One triangulation reached by the search, with what the search already
/// knows about it. Borrowed for the duration of a visitor call.
#[derive(Clone, Copy, Debug)]
pub struct Candidate<'a> {
    triangulation: Triangulation<'a>,
    target: bool,
    regular: Option<bool>,
    flag: Option<bool>,
}

impl<'a> Candidate<'a> {
    /// The triangulation, for its simplices and lazy checks.
    pub fn triangulation(&self) -> Triangulation<'a> {
        self.triangulation
    }

    /// Whether it is a target of the search: of the requested type.
    pub fn is_target(&self) -> bool {
        self.target
    }

    /// Whether it is regular, if the search tested it. No LP runs here; use
    /// [`Triangulation::is_regular`] to test it now.
    ///
    /// With both `regular` and `flag`, the search skips the test on non-flag
    /// triangulations once a regular one is seen (or beyond
    /// [`Settings::max_regularity_tests`]); this is then `None`.
    pub fn regular(&self) -> Option<bool> {
        self.regular
    }

    /// Whether it is flag, if known: tested by the search, or `Some(true)`
    /// for every candidate of a search restricted to flag triangulations
    /// ([`Settings::flag_sat`]).
    pub fn flag(&self) -> Option<bool> {
        self.flag
    }

    /// Whether it is quadratic (regular and flag), if that is known.
    pub fn quadratic(&self) -> Option<bool> {
        match (self.regular, self.flag) {
            (Some(false), _) | (_, Some(false)) => Some(false),
            (Some(true), Some(true)) => Some(true),
            _ => None,
        }
    }
}

/// Stops searches from another thread.
///
/// Clones share their state: stopping one stops every search given any of
/// them with [`Search::stop_token`], running or started later.
///
/// # Examples
///
/// ```
/// use unitrisat::{Matrix, Outcome, Search, Settings, StopToken};
/// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
/// let stop = StopToken::new();
/// stop.stop(); // for example from a signal handler or a UI thread
/// let report = Search::new(&square, &Settings::default()).stop_token(&stop).run()?;
/// assert_eq!(report.outcome, Outcome::Stopped);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct StopToken(Arc<Cancel>);

impl StopToken {
    /// A token that has not been stopped.
    pub fn new() -> Self {
        Self::default()
    }

    /// Stops every search using this token.
    pub fn stop(&self) {
        self.0.cancel();
    }

    /// Whether [`Self::stop`] has been called.
    pub fn is_stopped(&self) -> bool {
        self.0.is_cancelled()
    }
}

/// The result of a search.
#[non_exhaustive]
#[derive(Debug)]
pub struct Report {
    /// How the search ended, and so what the counts mean.
    pub outcome: Outcome,
    /// What the search encountered.
    pub counts: Counts,
    /// Wall times of the stages.
    pub timings: StageTimes,
    /// Wall time of the whole run, callbacks included.
    pub elapsed: Duration,
    /// The retained targets ([`Search::retain`]), each as increasing simplex
    /// indices; sorted with [`Retain::All`].
    pub triangulations: Vec<Vec<u32>>,
    /// The geometry, with [`Search::keep_geometry`] or when retaining
    /// triangulations of a search from vertices.
    pub geometry: Option<Geometry>,
}

impl Report {
    /// The retained triangulations with their geometry. Empty without
    /// [`Report::geometry`]; after [`Search::on`], pair
    /// [`Report::triangulations`] with your geometry through
    /// [`Geometry::triangulation`] instead.
    pub fn retained(&self) -> impl Iterator<Item = Triangulation<'_>> {
        self.geometry.iter().flat_map(|geometry| {
            self.triangulations
                .iter()
                .map(move |t| Triangulation::trusted(geometry, t))
        })
    }
}

/// The counts of a search. Counts of properties the search did not
/// classify are `None`.
///
/// Unless the [`Outcome`] is [`Outcome::Complete`], all counts are lower
/// bounds of what a complete search would see.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Counts {
    /// Triangulations encountered. With [`Settings::regular_learn`] or a
    /// SAT-level flag restriction, triangulations excluded before being
    /// reached are not counted.
    pub triangulations: u64,
    /// Regular triangulations seen, with [`Settings::regular`]. With `flag`
    /// as well, only a lower bound even for a complete search: non-flag
    /// triangulations are no longer tested once a regular one is seen.
    pub regular: Option<u64>,
    /// Flag triangulations seen, with a flag check or a flag restriction.
    pub flag: Option<u64>,
    /// Regular flag (quadratic) triangulations seen, with both properties.
    pub quadratic: Option<u64>,
    /// Regularity LPs run, with [`Settings::regular`].
    pub regularity_tests: Option<u64>,
    /// The regularity-test cap ([`Settings::max_regularity_tests`]) skipped
    /// a test before any regular triangulation was seen: whether one exists
    /// is unknown.
    pub regularity_limited: bool,
}

/// How a search ended.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Outcome {
    /// The search was exhausted: the target count is exact, and no target
    /// means none exists.
    Complete,
    /// [`Goal::First`] found a target and stopped.
    Found,
    /// [`Settings::max_solutions`] was reached: counts are lower bounds.
    Capped,
    /// [`Settings::timeout`] passed: counts are lower bounds.
    TimedOut,
    /// A [`StopToken`] or a visitor stopped the search: counts are lower
    /// bounds.
    Stopped,
}

impl Outcome {
    /// Whether the search was exhausted ([`Outcome::Complete`]).
    pub fn is_exhaustive(self) -> bool {
        self == Self::Complete
    }

    /// Whether the search was cut short before reaching its goal (capped,
    /// timed out or stopped): counts are lower bounds and a missing target
    /// proves nothing.
    pub fn is_lower_bound(self) -> bool {
        matches!(self, Self::Capped | Self::TimedOut | Self::Stopped)
    }

    fn from_core(outcome: enumerate::Outcome) -> Self {
        match outcome {
            enumerate::Outcome::Complete => Self::Complete,
            enumerate::Outcome::Found => Self::Found,
            enumerate::Outcome::Capped => Self::Capped,
            enumerate::Outcome::TimedOut => Self::TimedOut,
            enumerate::Outcome::Cancelled => Self::Stopped,
        }
    }
}

/// Wall times of the consecutive stages of a search.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StageTimes {
    /// Projection, hull, lattice points, simplices and faces (zero with
    /// [`Search::on`]).
    pub lattice: Duration,
    /// Formula, and the intersections except in incremental mode.
    pub formula: Duration,
    /// Classifier setup, solving and classification (and incremental
    /// intersections).
    pub search: Duration,
}

/// A stage transition or live count of a running search, for
/// [`Search::progress`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug)]
pub enum Progress {
    /// The lattice points are known.
    #[non_exhaustive]
    Points {
        /// Number of lattice points.
        count: usize,
    },
    /// The candidate simplices are known.
    #[non_exhaustive]
    Simplices {
        /// Number of candidate simplices.
        count: usize,
    },
    /// The SAT formula is built.
    #[non_exhaustive]
    Formula {
        /// Its variables.
        variables: u32,
        /// Its clauses (in incremental mode without the intersection
        /// clauses, which arrive while solving).
        clauses: usize,
    },
    /// Solving begins.
    Solving,
    /// Live counters of an incremental search.
    #[non_exhaustive]
    Incremental {
        /// Intersection clauses added to the solver so far.
        clauses_added: usize,
        /// Times the solver was paused to add clauses.
        interruptions: u64,
    },
    /// Live classification counts. Rejections count only completed negative
    /// tests; skipped regularity tests are not rejections.
    #[non_exhaustive]
    Classification {
        /// Triangulations reached by classification, in-flight ones included.
        triangulations: u64,
        /// Completed positive regularity tests.
        regular: u64,
        /// Completed negative regularity tests.
        non_regular: u64,
        /// Completed positive flag tests.
        flag: u64,
        /// Completed negative flag tests.
        non_flag: u64,
        /// Completed positive tests of both properties.
        quadratic: u64,
    },
    /// The search ended successfully (stopped and capped searches
    /// included). A search with no candidate simplex goes straight here.
    #[non_exhaustive]
    Finished {
        /// The stage times, as in [`Report::timings`].
        timings: StageTimes,
    },
}

/// The per-run state of [`Search::run`].
struct Job<'s, 'a> {
    settings: Settings,
    retain: Retain,
    keep_geometry: bool,
    visitor: Option<&'s Visitor<'a>>,
    stop: Option<&'s StopToken>,
    start: Instant,
}

/// What [`Job::search`] found.
struct Found {
    outcome: Outcome,
    counts: Counts,
    triangulations: Vec<Vec<u32>>,
}

impl Job<'_, '_> {
    fn run<const PROGRESS: bool>(
        &self,
        input: Input<'_>,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Report, Inner> {
        let mut timings = StageTimes::default();
        let clock = Instant::now();
        let mut owned = None;
        let geometry: &Geometry = match input {
            Input::Vertices(vertices) => owned.insert(Geometry::build::<PROGRESS>(
                vertices,
                self.settings.simplices,
                observer,
            )?),
            Input::Geometry(geometry) => {
                if PROGRESS {
                    observer(Progress::Points {
                        count: geometry.points().rows(),
                    });
                    observer(Progress::Simplices {
                        count: geometry.simplex_count(),
                    });
                }
                geometry
            }
        };
        if matches!(input, Input::Vertices(_)) {
            timings.lattice = clock.elapsed();
        }
        let found = self.search::<PROGRESS>(geometry, &mut timings, observer)?;
        if PROGRESS {
            observer(Progress::Finished { timings });
        }
        let keep = self.keep_geometry || self.retain != Retain::None;
        Ok(Report {
            outcome: found.outcome,
            counts: found.counts,
            timings,
            elapsed: self.start.elapsed(),
            triangulations: found.triangulations,
            geometry: owned.filter(|_| keep),
        })
    }

    /// The counts of a search that never solved.
    fn unsolved(&self, outcome: Outcome) -> Found {
        let settings = &self.settings;
        let flag = settings.checks_flag() || settings.flag_sat;
        Found {
            outcome,
            counts: Counts {
                regular: settings.regular.then_some(0),
                flag: flag.then_some(0),
                quadratic: (settings.regular && flag).then_some(0),
                regularity_tests: settings.regular.then_some(0),
                ..Counts::default()
            },
            triangulations: Vec::new(),
        }
    }

    fn search<const PROGRESS: bool>(
        &self,
        geometry: &Geometry,
        timings: &mut StageTimes,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Found, Inner> {
        let settings = &self.settings;
        if self.stop.is_some_and(StopToken::is_stopped) {
            return Ok(self.unsolved(Outcome::Stopped));
        }
        if geometry.simplex_count() == 0 {
            // No simplex means no triangulation.
            return Ok(self.unsolved(Outcome::Complete));
        }
        let clock = Instant::now();
        let formula = Formula::new(geometry, settings)?;
        timings.formula = clock.elapsed();
        let clock = Instant::now();
        if PROGRESS {
            let cnf = formula.cnf();
            observer(Progress::Formula {
                variables: cnf.variables(),
                clauses: cnf.len(),
            });
            observer(Progress::Solving);
        }
        // A visitor's stop must not stop the caller's token, so it gets its
        // own handle, linked to the token.
        let cancel = match (self.stop, self.visitor) {
            (Some(token), Some(_)) => Some(Arc::new(Cancel::linked(Arc::clone(&token.0)))),
            (Some(token), None) => Some(Arc::clone(&token.0)),
            (None, Some(_)) => Some(Arc::new(Cancel::new())),
            (None, None) => None,
        };
        let options = Options {
            backend: settings.core_solver(),
            goal: settings.core_goal(),
            keep: match self.retain {
                Retain::None => Keep::None,
                Retain::First => Keep::First,
                Retain::All => Keep::All,
            },
            max_solutions: settings.max_solutions,
            // An unrepresentable deadline is no deadline.
            deadline: settings.timeout.and_then(|t| self.start.checked_add(t)),
            cancel,
        };
        #[cfg(test)]
        tests::instrument::keep(options.keep);
        let search = Searcher {
            formula: &formula,
            geometry,
            options: &options,
            visitor: self.visitor,
            flag_restricted: settings.restricts_to_flag(),
        };
        let regularity = || {
            #[cfg(test)]
            tests::instrument::regularity_built();
            geometry.regularity().with_learning(settings.regular_learn)
        };
        let (found, mut counts) = match (settings.regular, settings.checks_flag()) {
            (false, false) => {
                let found = search.run::<PROGRESS, _>(
                    &AnyTriangulation,
                    classification_progress::Tests::default(),
                    observer,
                )?;
                let counts = Counts {
                    triangulations: found.found,
                    ..Counts::default()
                };
                (found, counts)
            }
            (true, false) => {
                let regular = classification_progress::Counted::<_, PROGRESS>::new(regularity());
                let found = search.run::<PROGRESS, _>(
                    &regular,
                    classification_progress::Tests {
                        regular: Some(&regular.tally),
                        flag: None,
                    },
                    observer,
                )?;
                let counts = Counts {
                    triangulations: found.found,
                    regular: Some(found.targets),
                    regularity_tests: Some(found.found),
                    ..Counts::default()
                };
                (found, counts)
            }
            (false, true) => {
                let flag = classification_progress::Counted::<_, PROGRESS>::new(geometry.flag()?);
                let found = search.run::<PROGRESS, _>(
                    &flag,
                    classification_progress::Tests {
                        regular: None,
                        flag: Some(&flag.tally),
                    },
                    observer,
                )?;
                let counts = Counts {
                    triangulations: found.found,
                    flag: Some(found.targets),
                    ..Counts::default()
                };
                (found, counts)
            }
            (true, true) => {
                let regular = classification_progress::Counted::<_, PROGRESS>::new(regularity());
                let flag = classification_progress::Counted::<_, PROGRESS>::new(geometry.flag()?);
                let quadratic = Quadratic::new(flag, &regular, settings.max_regularity_tests)
                    .with_flag_only(settings.flag_carrier);
                let found = search.run::<PROGRESS, _>(
                    &quadratic,
                    classification_progress::Tests {
                        regular: Some(&regular.tally),
                        flag: Some(&quadratic.flag_classifier().tally),
                    },
                    observer,
                )?;
                let counts = quadratic.counts();
                let counts = Counts {
                    triangulations: found.found,
                    regular: Some(counts.regular),
                    flag: Some(counts.flag),
                    quadratic: Some(counts.quadratic),
                    regularity_tests: Some(counts.tests),
                    regularity_limited: counts.limited,
                };
                (found, counts)
            }
        };
        if settings.flag_sat && !settings.checks_flag() {
            // Every candidate of the restricted search is flag.
            counts.flag = Some(counts.triangulations);
            if settings.regular {
                counts.quadratic = counts.regular;
            }
        }
        timings.search = clock.elapsed();
        Ok(Found {
            outcome: Outcome::from_core(found.outcome),
            counts,
            triangulations: found.triangulations,
        })
    }
}

/// The formula of a [`Mode`].
pub(crate) enum Formula {
    Serial(Cnf),
    Split(Cnf, Central),
    Incremental(Cnf, IntersectionBackend),
}

impl Formula {
    pub(crate) fn new(geometry: &Geometry, settings: &Settings) -> Result<Self, Inner> {
        let points = geometry.projected_points();
        let labels = geometry.labels();
        let width = points.columns().saturating_add(1);
        let count = geometry.simplex_count();
        let central = || lattice::central(points, labels, geometry.faces());
        let symmetries = (settings.break_symmetries && settings.goal == Goal::First)
            .then(|| symmetry::detect(points, labels, width))
            .transpose()?;
        let constrain = |cnf| -> Result<Cnf, Inner> {
            let cnf = if settings.flag_sat {
                cnf::with_flag(cnf, labels, width, points.rows())?
            } else {
                cnf
            };
            let cnf = if settings.flag_carrier {
                cnf::with_flag_carriers(cnf, labels, width, points)?
            } else {
                cnf
            };
            Ok(match &symmetries {
                Some(symmetries) => cnf::with_symmetries(cnf, symmetries)?,
                None => cnf,
            })
        };
        let pairs = || -> Result<Vec<(u32, u32)>, IntersectError> {
            let search = match settings.intersection_backend {
                IntersectionBackend::Cpu => intersect::intersecting_pairs,
                IntersectionBackend::Gpu => unitrisat_gpu::intersecting_pairs,
            };
            search(points.values(), points.columns(), labels)
        };
        Ok(match settings.mode {
            Mode::Serial => Self::Serial(constrain(cnf::formula(
                count,
                &pairs()?,
                geometry.faces(),
            )?)?),
            Mode::Split => Self::Split(
                constrain(cnf::formula(count, &pairs()?, geometry.faces())?)?,
                central()?,
            ),
            Mode::Incremental => Self::Incremental(
                constrain(cnf::reduced(count, geometry.faces(), &central()?)?)?,
                settings.intersection_backend,
            ),
        })
    }

    fn cnf(&self) -> &Cnf {
        match self {
            Self::Serial(cnf) | Self::Split(cnf, _) | Self::Incremental(cnf, _) => cnf,
        }
    }

    /// Runs the enumeration of this formula with `classify`.
    pub(crate) fn search_direct<const PROGRESS: bool, C: Classify>(
        &self,
        geometry: &Geometry,
        options: &Options,
        classify: &C,
        observer: &mut (impl FnMut(Progress) + ?Sized),
    ) -> Result<Enumeration, EnumerateError<C::Error>> {
        let points = geometry.projected_points();
        let labels = geometry.labels();
        let mut incremental_observer = |progress: enumerate::IncrementalProgress| {
            observer(Progress::Incremental {
                clauses_added: progress.clauses_added,
                interruptions: progress.interruptions,
            });
        };
        match self {
            Self::Serial(full) => enumerate::serial(full, options, classify),
            Self::Split(full, central) => {
                enumerate::parallel_split(full, central.simplices(), options, classify)
            }
            Self::Incremental(reduced, IntersectionBackend::Gpu) if PROGRESS => {
                enumerate::incremental_with_pairs_and_progress(
                    reduced,
                    points,
                    labels,
                    options,
                    classify,
                    &unitrisat_gpu::stream_pairs,
                    &mut incremental_observer,
                )
            }
            Self::Incremental(reduced, IntersectionBackend::Gpu) => {
                enumerate::incremental_with_pairs(
                    reduced,
                    points,
                    labels,
                    options,
                    classify,
                    &unitrisat_gpu::stream_pairs,
                )
            }
            Self::Incremental(reduced, IntersectionBackend::Cpu) if PROGRESS => {
                enumerate::incremental_with_progress(
                    reduced,
                    points,
                    labels,
                    options,
                    classify,
                    &mut incremental_observer,
                )
            }
            Self::Incremental(reduced, IntersectionBackend::Cpu) => {
                enumerate::incremental(reduced, points, labels, options, classify)
            }
        }
    }

    /// [`Self::search_direct`], with live classification counts when
    /// `PROGRESS` is set and a test is counted.
    pub(crate) fn search<const PROGRESS: bool, C: Classify>(
        &self,
        geometry: &Geometry,
        options: &Options,
        classify: &C,
        tests: classification_progress::Tests<'_>,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Enumeration, EnumerateError<C::Error>> {
        if PROGRESS && (tests.regular.is_some() || tests.flag.is_some()) {
            if matches!(self, Self::Incremental(..)) {
                observer(Progress::Incremental {
                    clauses_added: 0,
                    interruptions: 0,
                });
            }
            classification_progress::observe(classify, tests, observer, |tracked, observer| {
                self.search_direct::<true, _>(geometry, options, tracked, observer)
            })
        } else {
            self.search_direct::<PROGRESS, _>(geometry, options, classify, observer)
        }
    }
}

/// One enumeration with its optional visitor.
struct Searcher<'s, 'a> {
    formula: &'s Formula,
    geometry: &'s Geometry,
    options: &'s Options,
    visitor: Option<&'s Visitor<'a>>,
    flag_restricted: bool,
}

impl Searcher<'_, '_> {
    fn run<const PROGRESS: bool, C: Classify>(
        &self,
        classify: &C,
        tests: classification_progress::Tests<'_>,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Enumeration, Inner>
    where
        Inner: From<EnumerateError<C::Error>>,
    {
        let (Some(visitor), Some(cancel)) = (self.visitor, self.options.cancel.as_deref()) else {
            return Ok(self.formula.search::<PROGRESS, _>(
                self.geometry,
                self.options,
                classify,
                tests,
                observer,
            )?);
        };
        let visited = Visited {
            inner: classify,
            visitor,
            geometry: self.geometry,
            flag_restricted: self.flag_restricted,
            cancel,
            stopped: AtomicBool::new(false),
        };
        Ok(self.formula.search::<PROGRESS, _>(
            self.geometry,
            self.options,
            &visited,
            tests,
            observer,
        )?)
    }
}

/// A classifier that hands candidates to the visitor.
struct Visited<'s, 'a, C> {
    inner: &'s C,
    visitor: &'s Visitor<'a>,
    geometry: &'s Geometry,
    flag_restricted: bool,
    cancel: &'s Cancel,
    /// The visitor asked to stop; no further calls.
    stopped: AtomicBool,
}

impl<C: Classify> Classify for Visited<'_, '_, C> {
    type Error = C::Error;

    fn accepts_all(&self) -> bool {
        self.inner.accepts_all()
    }

    fn is_target(&self, simplices: &[u32]) -> Result<bool, Self::Error> {
        Ok(self.classify(simplices)?.target)
    }

    fn classify(&self, simplices: &[u32]) -> Result<Classification, Self::Error> {
        let answer = self.inner.classify(simplices)?;
        if (answer.target || self.visitor.all) && !self.stopped.load(Ordering::SeqCst) {
            let candidate = Candidate {
                triangulation: Triangulation::trusted(self.geometry, simplices),
                target: answer.target,
                regular: answer.regular,
                flag: answer.flag.or(self.flag_restricted.then_some(true)),
            };
            if (self.visitor.visit)(&candidate).is_break() {
                self.stopped.store(true, Ordering::SeqCst);
                self.cancel.cancel();
            }
        }
        Ok(answer)
    }

    fn register_stop(&self, stop: &Arc<AtomicBool>) {
        self.inner.register_stop(stop);
    }
}
