//! Running a search: [`Search`] and what it reports.

use crate::{
    error::{Error, Inner},
    geometry::{Geometry, Heights, Triangulation},
    settings::{Goal, IntersectionBackend, Mode, Settings, SettingsError},
};
use std::{
    borrow::Cow,
    fmt,
    num::NonZeroUsize,
    ops::ControlFlow,
    panic::{self, AssertUnwindSafe},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, Instant},
};
use unitrisat_core::{
    cnf::{self, Clauses, Cnf, Compact},
    enumerate::{
        self, AnyTriangulation, Cancel, Classification, Classify, EnumerateError, Enumeration,
        Keep, Options, unlimited,
    },
    intersect::{self, IntersectError},
    lattice,
    matrix::Matrix,
    quadratic::Quadratic,
    symmetry,
};

mod classification_progress;
mod direct;
mod ladder;
#[cfg(test)]
mod tests;

use direct::Direct;
use ladder::{Candidates, Ladder};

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
/// Searches use the threads of the current rayon pool, or in incremental
/// mode as many threads as it has. To choose the pool, build and run the
/// search inside it: `pool.install(|| Search::new(..).run())`. A panic
/// anywhere in the search, including in a callback, becomes an
/// [`ErrorKind::Internal`] error.
///
/// A `Search` is built and run on one thread: it is not `Send`, so that a
/// [progress callback](Search::progress) may hold an `Rc` or a `RefCell`
/// borrow. Its result, a [`Report`] or an [`Error`], is `Send` and `Sync`.
///
/// ```compile_fail,E0277
/// # use unitrisat::{Search, Settings, families};
/// fn send<T: Send>(_: T) {}
/// let cube = families::hypercube(3).unwrap();
/// send(Search::new(&cube, &Settings::default())); // a Search is not Send
/// ```
///
/// [`ErrorKind::Internal`]: crate::ErrorKind::Internal
///
/// # Examples
///
/// ```
/// use unitrisat::{Goal, Outcome, Search, Settings, families};
/// let cube = families::hypercube(3)?;
/// let settings = Settings::default().with_goal(Goal::All).with_regular(true);
/// let report = Search::new(&cube, &settings).run()?;
/// assert_eq!(report.outcome, Outcome::Complete);
/// assert_eq!(report.counts.triangulations, 72); // the cube's 74 minus the 2 non-unimodular ones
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
    /// Creates a search of the polytope with these vertices, one per row.
    ///
    /// The vertices may have any number of columns and may span a
    /// lower-dimensional affine subspace; they need not be in convex
    /// position (only their convex hull matters). Nothing is computed until
    /// [`Search::run`], which builds the [`Geometry`] first.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Matrix, Outcome, Search, Settings};
    /// // A triangle with an interior point, given as its vertices.
    /// let triangle = Matrix::new(2, vec![0, 0, 2, 1, 1, 2])?;
    /// let report = Search::new(&triangle, &Settings::default()).run()?;
    /// assert_eq!(report.outcome, Outcome::Found);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(vertices: &'a Matrix, settings: &Settings) -> Self {
        Self::with_input(Input::Vertices(vertices), settings)
    }

    /// Creates a search on a precomputed geometry, which is not recomputed.
    ///
    /// Several searches may share one geometry, also concurrently. The
    /// settings must ask for the simplices the geometry was built for;
    /// [`Search::run`] fails with [`SettingsError::SimplicesMismatch`]
    /// otherwise. [`StageTimes::lattice`] is then zero, and
    /// [`Report::geometry`] stays `None`.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Geometry, Goal, Search, Settings, Simplices, families};
    /// let geometry = Geometry::new(&families::hypercube(3)?, Simplices::Unimodular)?;
    /// let all = Settings::default().with_goal(Goal::All);
    /// // Two searches on one geometry, at the same time.
    /// let (plain, flag) = std::thread::scope(|scope| {
    ///     let flag = scope.spawn(|| Search::on(&geometry, &all.with_flag(true)).run());
    ///     (Search::on(&geometry, &all).run(), flag.join())
    /// });
    /// let (plain, flag) = (plain?, flag.map_err(|_| "panicked")??);
    /// assert!(flag.counts.flag <= Some(plain.counts.triangulations));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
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

    /// Sets which target triangulations to keep in
    /// [`Report::triangulations`] (default [`Retain::None`]).
    ///
    /// On a search from vertices, retaining also keeps the geometry in
    /// [`Report::geometry`], so that [`Report::retained`] can resolve the
    /// simplex indices. After a search for the first target it may lack
    /// other simplices ([`Settings::short_first`]). Retaining is independent of visitors: a search may
    /// do both.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Goal, Matrix, Retain, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let all = Settings::default().with_goal(Goal::All);
    /// let report = Search::new(&square, &all).retain(Retain::All).run()?;
    /// assert_eq!(report.triangulations.len(), 2);
    /// for t in report.retained() {
    ///     let corners: Vec<Vec<&[i64]>> =
    ///         t.simplices().map(|s| s.coordinates().collect()).collect();
    ///     assert_eq!(corners.len(), 2);
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn retain(mut self, retain: Retain) -> Self {
        self.retain = retain;
        self
    }

    /// Moves the computed geometry into [`Report::geometry`], for example to
    /// read the lattice points after streaming triangulations to a visitor.
    /// The geometry is moved, never cloned. So that it is complete, the
    /// search then lists all simplices, unless [`Settings::short_first`] is
    /// `Some(true)`; when only the points and the retained triangulations
    /// matter, that setting or [`Search::retain`] alone is much faster for a
    /// large polytope. Has no effect with
    /// [`Search::on`], whose geometry the caller already has.
    pub fn keep_geometry(mut self) -> Self {
        self.keep_geometry = true;
        self
    }

    /// Calls `visit` with every target triangulation as it is found: exactly
    /// the targets counted, until the search is stopped. Replaces an earlier
    /// visitor.
    ///
    /// The [`Candidate`] is borrowed for the call only; nothing is stored
    /// unless the visitor stores it ([`Triangulation::to_vec`]). The visitor
    /// may run concurrently on several solver threads, so it must be `Sync`;
    /// use atomics or a `Mutex` for shared state.
    ///
    /// Returning [`ControlFlow::Break`] stops this search, which then ends
    /// with [`Outcome::Stopped`] (unless it had already ended otherwise).
    /// After that, only calls already in progress on other threads may
    /// still happen, while candidates that other solver threads were
    /// classifying are still counted, so the counts may exceed the visited
    /// targets. Unlike [`StopToken::stop`], it does not stop other searches. A panic in the visitor ends the search with
    /// an [`ErrorKind::Internal`](crate::ErrorKind::Internal) error.
    ///
    /// # Examples
    ///
    /// Stop at the second target of an enumeration:
    ///
    /// ```
    /// use std::{ops::ControlFlow, sync::atomic::{AtomicU64, Ordering}};
    /// use unitrisat::{Goal, Outcome, Search, Settings, families};
    ///
    /// let cube = families::hypercube(3)?;
    /// let seen = AtomicU64::new(0);
    /// let report = Search::new(&cube, &Settings::default().with_goal(Goal::All))
    ///     .for_each_target(|candidate| {
    ///         assert_eq!(candidate.triangulation().simplices().len(), 6);
    ///         if seen.fetch_add(1, Ordering::SeqCst) + 1 == 2 {
    ///             ControlFlow::Break(())
    ///         } else {
    ///             ControlFlow::Continue(())
    ///         }
    ///     })
    ///     .run()?;
    /// assert_eq!(report.outcome, Outcome::Stopped);
    /// assert!(report.counts.triangulations >= 2); // a lower bound
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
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
    /// or not, as [`Search::for_each_target`] does for targets. Replaces an
    /// earlier visitor.
    ///
    /// [`Candidate::is_target`] tells them apart. Candidates excluded by
    /// learned regularity conflicts ([`Settings::regular_learn`]) or by
    /// SAT-level restrictions ([`Settings::flag_sat`],
    /// [`Settings::flag_carrier`], [`Settings::break_symmetries`]) are never
    /// encountered. So that it meets each candidate once, the search uses all
    /// simplices from the start, unless [`Settings::short_first`] is
    /// `Some(true)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::{ops::ControlFlow, sync::atomic::{AtomicU64, Ordering}};
    /// use unitrisat::{Goal, Search, Settings, families};
    ///
    /// let cube = families::hypercube(3)?;
    /// let (all, non_flag) = (AtomicU64::new(0), AtomicU64::new(0));
    /// let settings = Settings::default().with_goal(Goal::All).with_flag(true);
    /// let report = Search::new(&cube, &settings)
    ///     .for_each_candidate(|candidate| {
    ///         all.fetch_add(1, Ordering::Relaxed);
    ///         if candidate.flag() == Some(false) {
    ///             assert!(!candidate.is_target());
    ///             non_flag.fetch_add(1, Ordering::Relaxed);
    ///         }
    ///         ControlFlow::Continue(())
    ///     })
    ///     .run()?;
    /// let (all, non_flag) = (all.into_inner(), non_flag.into_inner());
    /// assert_eq!(all, report.counts.triangulations);
    /// assert_eq!(Some(all - non_flag), report.counts.flag);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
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
    /// classifying, live counts; see [`Progress`] for the order.
    ///
    /// It always runs on the thread that calls [`Search::run`], so it need
    /// not be `Send` or `Sync`. Keep it short, since its time counts towards
    /// the timeout. A search without a progress callback does no progress
    /// bookkeeping.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Matrix, Progress, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let mut points = None;
    /// Search::new(&square, &Settings::default())
    ///     .progress(|event| {
    ///         if let Progress::Points { count, .. } = event {
    ///             points = Some(count);
    ///         }
    ///     })
    ///     .run()?;
    /// assert_eq!(points, Some(4));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn progress<F: FnMut(Progress) + 'a>(mut self, observe: F) -> Self {
        self.progress = Some(Box::new(observe));
        self
    }

    /// Ends the search early when `token` is stopped, from any thread.
    ///
    /// The search then returns `Ok` with [`Outcome::Stopped`] and
    /// lower-bound counts. A token stopped before [`Search::run`] skips
    /// everything after the lattice points. See [`StopToken`] for an
    /// example and for when a stop takes effect.
    pub fn stop_token(mut self, token: &StopToken) -> Self {
        self.stop = Some(token.clone());
        self
    }

    /// Runs the search and reports how it ended.
    ///
    /// Settings are validated first ([`Settings::validate`]). Then the
    /// geometry is built (unless given to [`Search::on`]), the formula is
    /// built and solved, and each triangulation found is classified, handed
    /// to the visitor and possibly retained, until the [`Goal`] is reached,
    /// a limit or stop request ends the search, or no triangulation is
    /// left. Reaching a limit or stopping is not an error: see
    /// [`Report::outcome`].
    ///
    /// # Errors
    ///
    /// - [`ErrorKind::Settings`](crate::ErrorKind::Settings): incompatible
    ///   settings, before any computation.
    /// - [`ErrorKind::Input`](crate::ErrorKind::Input): the polytope is a
    ///   single point.
    /// - [`ErrorKind::Unsupported`](crate::ErrorKind::Unsupported): the input
    ///   exceeds a supported size or exact-arithmetic bound.
    /// - [`ErrorKind::Backend`](crate::ErrorKind::Backend): a SAT solver,
    ///   cddlib or the operating system failed.
    /// - [`ErrorKind::Internal`](crate::ErrorKind::Internal): a panic, for
    ///   example in a callback, or a bug.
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
        let start = Instant::now();
        self.settings.validate()?;
        if let Input::Geometry(geometry) = self.input
            && geometry.simplices_kind() != self.settings.simplices
        {
            return Err(SettingsError::SimplicesMismatch.into());
        }
        if let Input::Geometry(geometry) = self.input
            && !geometry.has_all_simplices()
        {
            return Err(SettingsError::PartialGeometry.into());
        }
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

/// Which target triangulations a search keeps in
/// [`Report::triangulations`]; see [`Search::retain`].
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Retain {
    /// None; the report has counts only.
    #[default]
    None,
    /// The first one found.
    First,
    /// All of them, sorted. Memory grows with the number of targets.
    All,
}

/// One triangulation reached by the search, with what the search already
/// knows about it.
///
/// Visitors ([`Search::for_each_target`], [`Search::for_each_candidate`])
/// receive it borrowed for the duration of the call. The facts it carries
/// cost nothing to read: they are what the search computed anyway. `None`
/// means the search did not establish that property; the lazy checks on
/// [`Candidate::triangulation`] compute it on demand.
///
/// | Settings | [`regular`](Candidate::regular) | [`flag`](Candidate::flag) |
/// |---|---|---|
/// | neither `regular` nor a flag option | `None` | `None` |
/// | `regular` | `Some(_)` | `None` |
/// | `flag` | `None` | `Some(_)` |
/// | `regular` and `flag` | `Some(_)` on flag triangulations; on others `Some(_)` until a regular triangulation is seen or the test cap is reached, then `None` | `Some(_)` |
/// | `flag_carrier`, with `regular` | `Some(_)` on flag triangulations, `None` on others | `Some(_)` |
/// | `flag_sat` (alone or added to the above) | unchanged | `Some(true)` unless an exact check says otherwise |
#[derive(Clone, Copy, Debug)]
pub struct Candidate<'a> {
    triangulation: Triangulation<'a>,
    target: bool,
    regular: Option<bool>,
    flag: Option<bool>,
}

impl<'a> Candidate<'a> {
    /// The triangulation, for its simplices and lazy checks.
    #[must_use]
    pub fn triangulation(&self) -> Triangulation<'a> {
        self.triangulation
    }

    /// Whether it is a target of the search: of the requested type, and so
    /// counted as one. Always `true` in [`Search::for_each_target`].
    #[must_use]
    pub fn is_target(&self) -> bool {
        self.target
    }

    /// Whether it is regular, if the search tested it. No LP runs here; use
    /// [`Triangulation::is_regular`] to test it now.
    ///
    /// `None` without [`Settings::regular`]. With both `regular` and a flag
    /// check (quadratic searches), the search tests every flag
    /// triangulation but skips the test on non-flag ones once a regular
    /// triangulation is seen, beyond [`Settings::max_regularity_tests`], or
    /// always with [`Settings::flag_carrier`]; it is then `None` too.
    #[must_use]
    pub fn regular(&self) -> Option<bool> {
        self.regular
    }

    /// Whether it is flag, if known.
    ///
    /// `Some(_)` from the exact check with [`Settings::flag`] or
    /// [`Settings::flag_carrier`]. `Some(true)` for every candidate of a
    /// search with [`Settings::flag_sat`], which encounters only flag
    /// triangulations. `None` otherwise; use [`Triangulation::is_flag`] to
    /// check it now.
    #[must_use]
    pub fn flag(&self) -> Option<bool> {
        self.flag
    }

    /// Whether it is quadratic (regular and flag), if that is known:
    /// `Some(false)` as soon as either property is known to fail,
    /// `Some(true)` when both are known to hold.
    #[must_use]
    pub fn quadratic(&self) -> Option<bool> {
        match (self.regular, self.flag) {
            (Some(false), _) | (_, Some(false)) => Some(false),
            (Some(true), Some(true)) => Some(true),
            _ => None,
        }
    }
}

/// A handle that stops searches, from any thread.
///
/// Clones share their state: stopping one stops every search given any of
/// them with [`Search::stop_token`], running or started later. A stopped
/// token stays stopped; use a new token for new searches.
///
/// A stopped search returns `Ok` with [`Outcome::Stopped`] and lower-bound
/// counts, as with [`Settings::timeout`] but on demand: for example from a
/// Ctrl+C handler, a UI thread or a supervisor that runs several searches.
/// To stop one search from inside its own visitor, return
/// [`ControlFlow::Break`] instead; that does not stop the token.
///
/// # When a stop takes effect
///
/// A search checks its token, and the deadline of [`Settings::timeout`], at
/// these points:
///
/// - once the lattice points are known or, with [`Search::on`], when the run
///   starts;
/// - throughout listing the simplices and collecting their faces (a sort of
///   the faces of each candidate set runs to its end), and while a
///   triangulation is built directly ([`Settings::short_first`]);
/// - between the steps that build the SAT formula, and in serial and split
///   mode while the CPU computes the intersecting simplex pairs, before each
///   simplex's row of pairs;
/// - while loading the formula into the solver (except in incremental mode),
///   right before solving, and throughout solving.
///
/// The work between two checks runs to its end, so a search can return
/// later than the stop or the deadline by the time of one such step:
/// projection, hull and lattice points, sorting the faces of the simplices,
/// verifying a triangulation that was built directly, detecting symmetries
/// ([`Settings::break_symmetries`]), adding the flag or carrier constraints
/// ([`Settings::flag_sat`], [`Settings::flag_carrier`]), computing the
/// central simplices (split, incremental and compact mode), or computing all pairs on
/// the GPU ([`IntersectionBackend::Gpu`]). A search that ends before solving
/// has zero counts, and still returns its geometry when asked to keep it, but
/// without any simplices if it ended while listing them
/// ([`Geometry::has_all_simplices`] is then `false`).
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
    /// Creates a token that has not been stopped.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Stops every search using this token, now and in the future. Running
    /// searches notice it at their next check and return; see
    /// [when a stop takes effect](StopToken#when-a-stop-takes-effect).
    pub fn stop(&self) {
        self.0.cancel();
    }

    /// Whether [`Self::stop`] has been called on this token or a clone.
    #[must_use]
    pub fn is_stopped(&self) -> bool {
        self.0.is_cancelled()
    }
}

/// The result of a search: how it ended, what it counted, and what it was
/// asked to keep.
///
/// Read [`Report::outcome`] before the counts: it says whether they are
/// exact or lower bounds.
#[non_exhaustive]
#[derive(Debug)]
pub struct Report {
    /// How the search ended, and so what the counts mean.
    pub outcome: Outcome,
    /// What the search encountered.
    pub counts: Counts,
    /// Wall times of the stages.
    pub timings: StageTimes,
    /// Wall time of the whole run, from the call of [`Search::run`]:
    /// validation, every stage and the callbacks included.
    pub elapsed: Duration,
    /// The retained targets ([`Search::retain`]), each as increasing simplex
    /// indices into the geometry's simplices; sorted with [`Retain::All`].
    /// Empty with [`Retain::None`].
    pub triangulations: Vec<Vec<u32>>,
    /// The geometry, with [`Search::keep_geometry`] or when retaining
    /// triangulations of a search from vertices. With
    /// [`Settings::short_first`] it has the simplices of the last candidate
    /// set only ([`Geometry::has_all_simplices`]). `None` also if a limit
    /// ended the search while the lattice points were listed.
    pub geometry: Option<Geometry>,
    /// Heights that induce the target found, one for each lattice point, if
    /// the search has them without a regularity test
    /// ([`Settings::short_first`]).
    /// They prove that it is regular, whether or not that was asked for.
    /// `None` for every other target, also a regular one:
    /// [`Triangulation::regularity_witness`] computes its heights.
    pub heights: Option<Heights>,
}

impl Report {
    /// The retained triangulations, resolved against [`Report::geometry`].
    ///
    /// Empty without [`Report::geometry`]; after [`Search::on`], pair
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

/// What a search encountered and classified.
///
/// A count is `None` when the search did not classify that property, so
/// `None` means "not asked", never zero:
///
/// | Field | `Some` when |
/// |---|---|
/// | [`regular`](Counts::regular) | [`Settings::regular`], without [`Settings::flag_sat`] or [`Settings::flag_carrier`] |
/// | [`regularity_tests`](Counts::regularity_tests) | [`Settings::regular`] |
/// | [`flag`](Counts::flag) | [`Settings::flag`], [`Settings::flag_sat`] or [`Settings::flag_carrier`] |
/// | [`quadratic`](Counts::quadratic) | `regular` and one of the flag options |
///
/// With [`Settings::short_first`], the counts are those of the last candidate
/// set, and all zero if none was needed to show that there is no target.
///
/// The target count is the field of the strictest requested property:
/// [`quadratic`](Counts::quadratic) with `regular` and a flag option, else
/// [`regular`](Counts::regular), else [`flag`](Counts::flag), else
/// [`triangulations`](Counts::triangulations).
///
/// Unless the [`Outcome`] is [`Outcome::Complete`], all counts are lower
/// bounds of what a complete search would see (after [`Outcome::Found`],
/// they are what was seen up to the first target). Some options make counts
/// lower bounds or restrict them even after a complete search; see the
/// field docs and the [crate-level notes](crate#exactness-and-incomplete-results).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Counts {
    /// Triangulations encountered, targets or not. With
    /// [`Settings::regular_learn`], [`Settings::break_symmetries`] or a
    /// SAT-level flag restriction ([`Settings::flag_sat`],
    /// [`Settings::flag_carrier`]), triangulations excluded before being
    /// reached are not counted. Neither are they in a search for the first
    /// flag or quadratic triangulation in [`Mode::Auto`], which may show that
    /// there is none without listing any triangulation: 0 then does not mean
    /// that the polytope has no triangulation.
    pub triangulations: u64,
    /// Regular triangulations seen, with [`Settings::regular`]. With
    /// [`Settings::flag`] as well, only a lower bound even for a complete
    /// search: non-flag triangulations are no longer tested once a regular
    /// one is seen, and usually not at all if only the first quadratic one is
    /// sought in [`Mode::Auto`]. A complete search then reports the number of
    /// quadratic ones, or 1 if there are regular ones but no quadratic one.
    /// `None` with [`Settings::flag_sat`] or
    /// [`Settings::flag_carrier`], which test only flag triangulations: their
    /// regular ones are counted in [`quadratic`](Counts::quadratic).
    pub regular: Option<u64>,
    /// Flag triangulations seen, with a flag check or a flag restriction.
    /// Under a flag restriction without a check, every encountered
    /// triangulation counts.
    pub flag: Option<u64>,
    /// Quadratic (regular and flag) triangulations seen, with `regular` and
    /// a flag option. Exact for a complete search.
    pub quadratic: Option<u64>,
    /// Regularity tests of the search, with [`Settings::regular`]: one LP
    /// each, except that a triangulation built directly from heights
    /// ([`Report::heights`]) needs none. With [`Settings::flag`] it depends
    /// on the order in which the threads find the triangulations. Lazy checks
    /// called from visitors are not counted.
    pub regularity_tests: Option<u64>,
    /// The regularity-test cap ([`Settings::max_regularity_tests`]) skipped
    /// a test before any regular triangulation was seen: whether a regular
    /// triangulation exists is unknown, even if the search completed.
    pub regularity_limited: bool,
}

/// How a search ended, and so what its [`Counts`] mean.
///
/// | Outcome | Counts | No target found means |
/// |---|---|---|
/// | [`Complete`](Outcome::Complete) | exact (see [`Counts`] for option caveats) | none exists |
/// | [`Found`](Outcome::Found) | what was seen up to the first target | (a target was found) |
/// | [`Capped`](Outcome::Capped), [`TimedOut`](Outcome::TimedOut), [`Stopped`](Outcome::Stopped) | lower bounds | nothing |
///
/// Like the settings enums, it has a stable lowercase spelling
/// ([`Outcome::as_str`], [`Display`](fmt::Display)) that round-trips through
/// [`FromStr`](std::str::FromStr): `complete`, `found`, `capped`, `timedout`
/// and `stopped`.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Outcome {
    /// The search was exhausted: the target count (see [`Counts`]) is
    /// exact, and no target means none exists.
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

vocabulary!(Outcome, "outcome", [
    Complete => "complete",
    Found => "found",
    Capped => "capped",
    TimedOut => "timedout",
    Stopped => "stopped",
]);

impl Outcome {
    /// Whether the search was exhausted ([`Outcome::Complete`]): counts are
    /// exact and a missing target proves that none exists.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Goal, Matrix, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let first = Search::new(&square, &Settings::default()).run()?;
    /// assert!(!first.outcome.is_exhaustive()); // Found: stopped at the first
    /// assert!(!first.outcome.is_lower_bound()); // but reached its goal
    /// let all = Search::new(&square, &Settings::default().with_goal(Goal::All)).run()?;
    /// assert!(all.outcome.is_exhaustive());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn is_exhaustive(self) -> bool {
        self == Self::Complete
    }

    /// Whether the search was cut short before reaching its goal
    /// ([`Outcome::Capped`], [`Outcome::TimedOut`] or [`Outcome::Stopped`]):
    /// counts are lower bounds and a missing target proves nothing.
    ///
    /// Neither this nor [`Self::is_exhaustive`] holds for
    /// [`Outcome::Found`].
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZeroU64;
    /// use unitrisat::{Goal, Matrix, Outcome, Search, Settings};
    /// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    /// let capped = Settings::default()
    ///     .with_goal(Goal::All)
    ///     .with_max_solutions(NonZeroU64::new(1));
    /// let report = Search::new(&square, &capped).run()?;
    /// assert_eq!(report.outcome, Outcome::Capped);
    /// assert!(report.outcome.is_lower_bound()); // at least 1 triangulation
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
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

/// Wall times of the consecutive stages of a search; with
/// [`Settings::short_first`], each is the sum over the candidate sets.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StageTimes {
    /// Projection, hull, lattice points, simplices and faces (zero with
    /// [`Search::on`]).
    pub lattice: Duration,
    /// Formula, and the intersections except in incremental mode. In compact
    /// mode most of it is generated while the solver loads it, which counts
    /// as `search`.
    pub formula: Duration,
    /// Classifier setup, solving and classification (and incremental
    /// intersections).
    pub search: Duration,
}

/// A stage transition or live count of a running search, for
/// [`Search::progress`].
///
/// A successful search reports, in this order:
///
/// 1. [`Points`](Progress::Points), then [`Simplices`](Progress::Simplices)
///    (immediately with [`Search::on`]);
/// 2. [`Formula`](Progress::Formula), then [`Solving`](Progress::Solving),
///    unless there is no candidate simplex or the search was stopped or
///    timed out before solving;
/// 3. while solving, repeated [`Incremental`](Progress::Incremental) counts
///    (incremental mode only) and [`Classification`](Progress::Classification)
///    counts (only with a regularity or flag check), about every 100 ms;
/// 4. [`Finished`](Progress::Finished).
///
/// With [`Settings::short_first`], everything from
/// [`Simplices`](Progress::Simplices) to step 3 repeats for each candidate
/// set, and is missing if the search ends before the first one.
///
/// A search that fails stops reporting at the failing stage; there is no
/// `Finished` event. Variants and fields may be added in minor releases, so
/// match with `..` and a wildcard arm.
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
        if let Input::Vertices(vertices) = input
            && self.climbs()
        {
            return self.climb::<PROGRESS>(vertices, observer);
        }
        let geometry: &Geometry = match input {
            Input::Vertices(vertices) => {
                let built = Geometry::build::<PROGRESS>(
                    vertices,
                    self.settings.simplices,
                    &|| self.interruption().is_some(),
                    observer,
                )?;
                let Some(built) = built else {
                    return Ok(self.interrupted_in_points::<PROGRESS>(clock, observer));
                };
                owned.insert(built)
            }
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
        let found = self.search::<PROGRESS>(geometry, false, None, &mut timings, observer)?;
        Ok(self.report::<PROGRESS>(found, None, timings, owned, observer))
    }

    /// The report of a search that a limit ended while the lattice points
    /// were listed, since `clock`: it has no geometry.
    fn interrupted_in_points<const PROGRESS: bool>(
        &self,
        clock: Instant,
        observer: &mut impl FnMut(Progress),
    ) -> Report {
        let timings = StageTimes {
            lattice: clock.elapsed(),
            ..StageTimes::default()
        };
        let found = self.unsolved(self.interruption().unwrap_or(Outcome::Stopped));
        self.report::<PROGRESS>(found, None, timings, None, observer)
    }

    /// Whether a search from vertices starts with small candidate sets
    /// ([`Settings::short_first`]).
    fn climbs(&self) -> bool {
        // Both want to see every simplex or candidate, and only once.
        let complete = self.keep_geometry || self.visitor.is_some_and(|v| v.all);
        self.settings.effective_short_first()
            && (!complete || self.settings.short_first == Some(true))
    }

    /// The search of [`Settings::short_first`]: in growing candidate sets,
    /// until one has a target, a limit ends the search, or the set of all
    /// simplices is exhausted.
    fn climb<const PROGRESS: bool>(
        &self,
        vertices: &Matrix,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Report, Inner> {
        let mut timings = StageTimes::default();
        let mut clock = Instant::now();
        let interrupted = || self.interruption().is_some();
        let Some(mut geometry) = Geometry::without_candidates::<PROGRESS>(
            vertices,
            self.settings.simplices,
            &interrupted,
            observer,
        )?
        else {
            return Ok(self.interrupted_in_points::<PROGRESS>(clock, observer));
        };
        let mut ladder = Ladder::new(&geometry);
        let mut heights = None;
        // The direct searches need the geometry while its candidates change.
        // A visitor of all candidates would miss those of a refutation.
        let direct = direct::applies(&self.settings) && !self.visitor.is_some_and(|v| v.all);
        if direct::rescues(&self.settings) {
            ladder.rescue();
        }
        let base = direct.then(|| geometry.clone());
        let mut direct = base
            .as_ref()
            .map(|geometry| Direct::new(geometry, self.settings.regular));
        let bounds = direct::Bounds {
            deadline: self.deadline(),
            interrupted: &interrupted,
            cancel: self.stop.map(|token| &*token.0),
        };
        let mut first = None;
        if let Some(direct) = &mut direct {
            timings.lattice = clock.elapsed();
            clock = Instant::now();
            let answer = direct.begin(bounds);
            timings.search = clock.elapsed();
            clock = Instant::now();
            match answer {
                direct::Answer::Found(candidates) => first = Some(candidates),
                direct::Answer::None => {
                    let found = self.unsolved(Outcome::Complete);
                    return Ok(self.report::<PROGRESS>(
                        found,
                        None,
                        timings,
                        Some(geometry),
                        observer,
                    ));
                }
                direct::Answer::Unknown => {}
            }
        }
        // When the current turn of the ladder began.
        let mut turn = Instant::now();
        let found = 'sets: loop {
            let candidates = match first.take() {
                Some(candidates) => Some(candidates),
                None => ladder.climb(&geometry, &interrupted)?,
            };
            let Some(Candidates {
                labels,
                complete,
                heights: certificate,
            }) = candidates
            else {
                timings.lattice = timings.lattice.saturating_add(clock.elapsed());
                break self.unsolved(self.interruption().unwrap_or(Outcome::Stopped));
            };
            let regular = certificate.is_some();
            let certified = regular && self.takes_any_regular();
            if certified && !self.shows_geometry() {
                // Nobody sees the simplices, so their faces are not needed.
                if PROGRESS {
                    let width = geometry.dimension().saturating_add(1);
                    let count = labels.len().checked_div(width).unwrap_or(0);
                    observer(Progress::Simplices { count });
                }
            } else {
                geometry.set_candidates::<PROGRESS>(labels, complete, &interrupted, observer)?;
            }
            timings.lattice = timings.lattice.saturating_add(clock.elapsed());
            if certified {
                if let Some(outcome) = self.interruption() {
                    break self.unsolved(outcome);
                }
                clock = Instant::now();
                let found = self.certified(&geometry);
                timings.search = timings.search.saturating_add(clock.elapsed());
                heights = certificate.map(Heights::of_all);
                break found;
            }
            // Again after every turn that ends before the search does.
            let mut found = loop {
                let limit = direct
                    .as_ref()
                    .and_then(Direct::ladder_time)
                    .filter(|_| !regular)
                    // From now, as listing the candidates is not repeated.
                    .and_then(|time| Instant::now().checked_add(time));
                let found =
                    self.search::<PROGRESS>(&geometry, regular, limit, &mut timings, observer)?;
                let unfinished = limit.is_some() && found.outcome == Outcome::TimedOut;
                let long = direct
                    .as_ref()
                    .and_then(Direct::ladder_time)
                    .is_some_and(|time| turn.elapsed() >= time);
                let searching = unfinished || (found.outcome == Outcome::Complete && !complete);
                if !searching || !(unfinished || long) || self.interruption().is_some() {
                    break found;
                }
                let Some(direct) = &mut direct else {
                    break found;
                };
                clock = Instant::now();
                let answer = direct.turn(bounds);
                timings.search = timings.search.saturating_add(clock.elapsed());
                turn = Instant::now();
                match answer {
                    direct::Answer::Found(candidates) => {
                        first = Some(candidates);
                        clock = Instant::now();
                        geometry.clear_candidates()?;
                        continue 'sets;
                    }
                    direct::Answer::None => break 'sets self.unsolved(Outcome::Complete),
                    direct::Answer::Unknown => {}
                }
                if !unfinished {
                    break found;
                }
            };
            if found.outcome == Outcome::Found {
                heights = certificate.map(Heights::of_all);
            }
            // The direct searches may have taken the rest of the time.
            if let (Outcome::TimedOut, Some(outcome)) = (found.outcome, self.interruption()) {
                found.outcome = outcome;
            }
            // Only an exhausted set is worth growing.
            if complete || found.outcome != Outcome::Complete {
                break found;
            }
            clock = Instant::now();
            geometry.clear_candidates()?;
        };
        Ok(self.report::<PROGRESS>(found, heights, timings, Some(geometry), observer))
    }

    /// Whether the simplices are seen by anyone after or during the search.
    fn shows_geometry(&self) -> bool {
        self.keep_geometry || self.retain != Retain::None || self.visitor.is_some()
    }

    /// Whether any regular triangulation ends the search: the first target is
    /// wanted, and no property is asked for that it might not have.
    fn takes_any_regular(&self) -> bool {
        let settings = &self.settings;
        settings.goal == Goal::First && !settings.checks_flag() && !settings.restricts_to_flag()
    }

    /// Ends a search with [`Self::takes_any_regular`] whose candidates are one
    /// certified regular triangulation. A solver could only select all of
    /// them, which costs more than finding them did when there are many.
    fn certified(&self, geometry: &Geometry) -> Found {
        let regular = self.settings.regular;
        let all: Vec<u32> = (0u32..).take(geometry.simplex_count()).collect();
        if let Some(visitor) = self.visitor {
            let candidate = Candidate {
                triangulation: Triangulation::trusted(geometry, &all),
                target: true,
                regular: regular.then_some(true),
                flag: None,
            };
            // The first target ends the search whatever the visitor answers.
            let _ = unlimited(|| (visitor.visit)(&candidate));
        }
        Found {
            outcome: Outcome::Found,
            counts: Counts {
                triangulations: 1,
                regular: regular.then_some(1),
                regularity_tests: regular.then_some(1),
                ..Counts::default()
            },
            triangulations: if self.retain == Retain::None {
                Vec::new()
            } else {
                vec![all]
            },
        }
    }

    /// Ends a successful run; `geometry` is the one computed by the run.
    fn report<const PROGRESS: bool>(
        &self,
        found: Found,
        heights: Option<Heights>,
        timings: StageTimes,
        geometry: Option<Geometry>,
        observer: &mut impl FnMut(Progress),
    ) -> Report {
        if PROGRESS {
            observer(Progress::Finished { timings });
        }
        let keep = self.keep_geometry || self.retain != Retain::None;
        Report {
            outcome: found.outcome,
            counts: found.counts,
            timings,
            elapsed: self.start.elapsed(),
            triangulations: found.triangulations,
            geometry: geometry.filter(|_| keep),
            heights,
        }
    }

    /// The counts of a search that never solved.
    fn unsolved(&self, outcome: Outcome) -> Found {
        let settings = &self.settings;
        let flag = settings.checks_flag() || settings.flag_sat;
        Found {
            outcome,
            counts: Counts {
                regular: (settings.regular && !settings.restricts_to_flag()).then_some(0),
                flag: flag.then_some(0),
                quadratic: (settings.regular && flag).then_some(0),
                regularity_tests: settings.regular.then_some(0),
                ..Counts::default()
            },
            triangulations: Vec::new(),
        }
    }

    /// The deadline of [`Settings::timeout`]; an unrepresentable deadline is
    /// no deadline.
    fn deadline(&self) -> Option<Instant> {
        self.settings
            .timeout
            .and_then(|t| self.start.checked_add(t))
    }

    /// How the search ends if it must end now, before solving: the deadline
    /// has passed or the token was stopped (in the core's precedence).
    fn interruption(&self) -> Option<Outcome> {
        self.interruption_at(self.deadline())
    }

    /// [`Self::interruption`] with this deadline instead.
    fn interruption_at(&self, deadline: Option<Instant>) -> Option<Outcome> {
        if deadline.is_some_and(|deadline| Instant::now() >= deadline) {
            Some(Outcome::TimedOut)
        } else if self.stop.is_some_and(StopToken::is_stopped) {
            Some(Outcome::Stopped)
        } else {
            None
        }
    }

    /// Searches the candidate simplices of `geometry`. `certified` if they
    /// are exactly the simplices of one triangulation known to be regular.
    /// Reports [`Outcome::TimedOut`] also at `limit`.
    fn search<const PROGRESS: bool>(
        &self,
        geometry: &Geometry,
        certified: bool,
        limit: Option<Instant>,
        timings: &mut StageTimes,
        observer: &mut impl FnMut(Progress),
    ) -> Result<Found, Inner> {
        let settings = &self.settings;
        let deadline = match (self.deadline(), limit) {
            (Some(deadline), Some(limit)) => Some(deadline.min(limit)),
            (deadline, limit) => deadline.or(limit),
        };
        let interruption = || self.interruption_at(deadline);
        if let Some(outcome) = interruption() {
            return Ok(self.unsolved(outcome));
        }
        if geometry.simplex_count() == 0 {
            // No simplex means no triangulation, if none is missing.
            let outcome = if geometry.has_all_simplices() {
                Outcome::Complete
            } else {
                Outcome::Stopped
            };
            return Ok(self.unsolved(outcome));
        }
        let clock = Instant::now();
        let interrupted = || interruption().is_some();
        let formula = Formula::build(geometry, settings, &interrupted)?;
        timings.formula = timings.formula.saturating_add(clock.elapsed());
        let Some(formula) = formula else {
            let outcome = interruption().unwrap_or(Outcome::Stopped);
            return Ok(self.unsolved(outcome));
        };
        let clock = Instant::now();
        if PROGRESS {
            let (variables, clauses) = formula.size();
            observer(Progress::Formula { variables, clauses });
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
            deadline,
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
        // The direct searches count nothing but targets, so a test of a
        // triangulation that is not flag, which may take minutes, would only
        // sometimes improve the lower bound for the regular ones.
        let flag_only = !certified && direct::applies(settings);
        let regularity = || {
            #[cfg(test)]
            tests::instrument::regularity_built();
            MaybeCertified {
                test: geometry.regularity().with_learning(settings.regular_learn),
                simplices: certified.then_some(geometry.simplex_count()),
            }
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
                    .with_flag_only(settings.flag_carrier || flag_only);
                let found = search.run::<PROGRESS, _>(
                    &quadratic,
                    classification_progress::Tests {
                        regular: Some(&regular.tally),
                        flag: Some(&quadratic.flag_classifier().tally),
                    },
                    observer,
                )?;
                let counts = quadratic.counts();
                // How many non-flag triangulations are tested before a regular
                // one is seen depends on the order of the candidates.
                let regular = match (found.outcome, counts.quadratic) {
                    (enumerate::Outcome::Complete, 0) => counts.regular.min(1),
                    (enumerate::Outcome::Complete, quadratic) => quadratic,
                    _ => counts.regular,
                };
                let counts = Counts {
                    triangulations: found.found,
                    regular: Some(regular),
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
        if settings.restricts_to_flag() {
            // Only flag candidates were tested: what was counted as regular
            // is the quadratic count, not the regular triangulations.
            counts.regular = None;
        }
        timings.search = timings.search.saturating_add(clock.elapsed());
        Ok(Found {
            outcome: Outcome::from_core(found.outcome),
            counts,
            triangulations: found.triangulations,
        })
    }
}

/// A regularity test that knows the answer for one triangulation.
struct MaybeCertified<C> {
    test: C,
    /// The candidates are this many simplices and form one triangulation that
    /// is certified to be regular.
    simplices: Option<usize>,
}

impl<C: Classify> Classify for MaybeCertified<C> {
    type Error = C::Error;

    fn accepts_all(&self) -> bool {
        self.test.accepts_all()
    }

    fn is_target(&self, simplices: &[u32]) -> Result<bool, Self::Error> {
        Ok(self.classify(simplices)?.target)
    }

    fn classify(&self, simplices: &[u32]) -> Result<Classification, Self::Error> {
        if self.simplices == Some(simplices.len()) {
            // All candidates, each once.
            return Ok(Classification {
                regular: Some(true),
                ..Classification::from(true)
            });
        }
        self.test.classify(simplices)
    }

    fn register_stop(&self, stop: &Arc<AtomicBool>) {
        self.test.register_stop(stop);
    }
}

/// Most literals that the solvers of a search which was not asked to split
/// may hold together. A formula with 15 million clauses (a million candidate
/// simplices) takes 0.7 GB in each PicoSAT solver and 1 GB in each CaDiCaL
/// solver, and at that size more solvers were not faster.
const SPLIT_LITERALS: usize = 1 << 27;

/// How a stored formula is split: the central simplices and the number of
/// groups they are dealt into.
pub(crate) struct Split {
    central: Vec<u32>,
    groups: NonZeroUsize,
}

/// The number of groups of a search that is split over the threads of the
/// current rayon pool, or `None` for one solver.
fn split_groups(settings: &Settings, literals: usize) -> Option<NonZeroUsize> {
    let threads = rayon::current_num_threads();
    let groups = if settings.mode == Mode::Split {
        threads
    } else if settings.splits_by_itself() {
        let memory = SPLIT_LITERALS.checked_div(literals).unwrap_or(threads);
        threads.min(memory)
    } else {
        1
    };
    NonZeroUsize::new(groups).filter(|groups| groups.get() > 1)
}

/// The formula of a [`Mode`].
pub(crate) enum Formula<'g> {
    Serial(Cnf),
    /// [`Mode::Compact`] without further constraints: generated while the
    /// solver loads it, never stored.
    Compact(Compact<'g>, Option<NonZeroUsize>),
    /// The compact formula with further constraints.
    Stored(Cnf, Option<Split>),
    Incremental(Cnf, IntersectionBackend),
}

impl<'g> Formula<'g> {
    /// [`Self::build`] without interruption.
    #[cfg(test)]
    pub(crate) fn new(geometry: &'g Geometry, settings: &Settings) -> Result<Self, Inner> {
        Self::build(geometry, settings, &|| false)
            .map(|formula| formula.expect("never interrupted"))
    }

    /// The formula, or `None` if `interrupted` returned `true` between two
    /// of its steps or in one of the longer ones.
    pub(crate) fn build(
        geometry: &'g Geometry,
        settings: &Settings,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<Self>, Inner> {
        let points = geometry.projected_points();
        let labels = geometry.labels();
        let width = points.columns().saturating_add(1);
        let count = geometry.simplex_count();
        let central = || lattice::central_until(points, labels, geometry.faces(), interrupted);
        let symmetries = (settings.break_symmetries && settings.goal == Goal::First)
            .then(|| symmetry::detect(points, labels, width))
            .transpose()?;
        if interrupted() {
            return Ok(None);
        }
        let constrain = |cnf| -> Result<Option<Cnf>, Inner> {
            let cnf = if settings.flag_sat {
                match cnf::with_flag_until(cnf, labels, width, points.rows(), interrupted)? {
                    Some(cnf) => cnf,
                    None => return Ok(None),
                }
            } else {
                cnf
            };
            let cnf = if settings.flag_carrier {
                cnf::with_flag_carriers(cnf, labels, width, points)?
            } else {
                cnf
            };
            Ok(Some(match &symmetries {
                Some(symmetries) => cnf::with_symmetries(cnf, symmetries)?,
                None => cnf,
            }))
        };
        let pairs = || -> Result<Option<Vec<(u32, u32)>>, IntersectError> {
            let (points, columns) = (points.values(), points.columns());
            match settings.intersection_backend {
                IntersectionBackend::Cpu => {
                    intersect::intersecting_pairs_until(points, columns, labels, interrupted)
                }
                IntersectionBackend::Gpu => {
                    unitrisat_gpu::intersecting_pairs(points, columns, labels).map(Some)
                }
            }
        };
        // The full formula of serial and split mode, or `None`.
        let full = || -> Result<Option<Cnf>, Inner> {
            let Some(pairs) = pairs()? else {
                return Ok(None);
            };
            let cnf = cnf::formula(count, &pairs, geometry.faces())?;
            drop(pairs);
            if interrupted() {
                return Ok(None);
            }
            constrain(cnf)
        };
        let formula = match settings.effective_mode() {
            Mode::Auto | Mode::Serial => full()?.map(Self::Serial),
            // Enumerated like the serial formula: blocking clauses name the
            // simplex prefix only.
            Mode::Compact | Mode::Split => {
                let Some(central) = central()? else {
                    return Ok(None);
                };
                if settings.restricts_to_flag() || symmetries.is_some() {
                    let cnf = cnf::compact(count, geometry.faces(), &central)?;
                    let central = central.simplices().to_vec();
                    if interrupted() {
                        return Ok(None);
                    }
                    constrain(cnf)?.map(|cnf| {
                        let split = split_groups(settings, cnf.literals())
                            .map(|groups| Split { central, groups });
                        Self::Stored(cnf, split)
                    })
                } else {
                    let central = Cow::Owned(central);
                    let formula = Compact::new(count, geometry.faces(), central)?;
                    let groups = split_groups(settings, formula.literals());
                    Some(Self::Compact(formula, groups))
                }
            }
            Mode::Incremental => {
                let Some(central) = central()? else {
                    return Ok(None);
                };
                let cnf = cnf::reduced(count, geometry.faces(), &central)?;
                if interrupted() {
                    return Ok(None);
                }
                constrain(cnf)?.map(|cnf| Self::Incremental(cnf, settings.intersection_backend))
            }
        };
        // Solving starts right after; a stop now saves the solver setup.
        Ok(formula.filter(|_| !interrupted()))
    }

    /// Numbers of variables and clauses.
    fn size(&self) -> (u32, usize) {
        match self {
            Self::Serial(cnf) | Self::Stored(cnf, _) | Self::Incremental(cnf, _) => {
                (cnf.variables(), cnf.len())
            }
            Self::Compact(formula, _) => (formula.variables(), formula.clauses()),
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
            Self::Compact(formula, None) => enumerate::serial(formula, options, classify),
            Self::Compact(formula, Some(groups)) => {
                let central = formula.central();
                enumerate::split_into(groups.get(), formula, central, options, classify)
            }
            Self::Stored(cnf, None) => enumerate::serial(cnf, options, classify),
            Self::Stored(cnf, Some(Split { central, groups })) => {
                enumerate::split_into(groups.get(), cnf, central, options, classify)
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
    formula: &'s Formula<'s>,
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
            // The visitor's own regularity checks have no deadline.
            if unlimited(|| (self.visitor.visit)(&candidate)).is_break() {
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
