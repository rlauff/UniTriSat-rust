//! What a search computes: [`Settings`] and its vocabulary enums.
//!
//! The enums are defined here rather than re-exported from the implementation
//! crates, so their names and variants are part of this crate's semver
//! promise only. Every enum has a stable lowercase spelling
//! ([`Goal::as_str`] and friends) that round-trips through
//! [`FromStr`](std::str::FromStr) and
//! [`Display`](fmt::Display).

use std::{fmt, num::NonZeroU64, time::Duration};
use unitrisat_core::{enumerate, lattice::Restriction, solve::Backend};

/// Whether a search stops at the first target or enumerates all of them.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Goal {
    /// Stop at the first target triangulation.
    #[default]
    First,
    /// Enumerate every target triangulation.
    All,
}
vocabulary!(Goal, "goal", [First => "first", All => "all"]);

/// Which simplices a triangulation may use.
///
/// A [`Geometry`](crate::Geometry) is built for one kind; its candidate
/// simplices are all lattice simplices of that kind in the polytope.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Simplices {
    /// Unimodular simplices: normalized volume 1, so their edge vectors
    /// from one vertex form a lattice basis.
    #[default]
    Unimodular,
    /// Any full-dimensional lattice simplex (positive volume). There are far
    /// more of these, so formulas grow quickly.
    Nondegenerate,
}
vocabulary!(Simplices, "simplices", [Unimodular => "unimodular", Nondegenerate => "nondegenerate"]);

/// The SAT solver. All three are compiled from vendored sources.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Solver {
    /// PicoSAT 965. Supports every option.
    #[default]
    PicoSat,
    /// CaDiCaL 2.2.1. Supports every option.
    Cadical,
    /// Kissat 4.0.4: first-target searches without `regular`, `flag` or
    /// `flag_carrier`, in serial or split mode only, since it cannot add
    /// clauses after its first solve ([`SettingsError::KissatUnsupported`]
    /// otherwise). [`Settings::flag_sat`] is supported. Unavailable on
    /// Windows ([`SettingsError::KissatUnavailable`]).
    Kissat,
}
vocabulary!(Solver, "solver", [PicoSat => "picosat", Cadical => "cadical", Kissat => "kissat"]);

/// How the SAT formula is solved and the triangulations enumerated.
///
/// All modes find the same set of triangulations; they differ in speed and
/// in the order targets are found, which matters for [`Goal::First`] and
/// capped searches.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Mode {
    /// [`Mode::Compact`], and more: for the first unimodular target it turns
    /// on [`Settings::short_first`], unless that is set. With [`Goal::All`]
    /// it splits the search as [`Mode::Split`] does if the current rayon pool
    /// has several threads, into so many groups that the formulas in the
    /// solvers stay below some gigabytes. It does not split with
    /// [`Settings::regular_learn`] or [`Settings::max_regularity_tests`],
    /// where counts would depend on the number of threads.
    #[default]
    Auto,
    /// One solver on the full formula.
    Serial,
    /// The formula of [`Mode::Compact`], split by which simplex contains a
    /// fixed generic interior point (the central simplices): one solver per
    /// group of central simplices, on the threads of the current rayon pool.
    /// Each solver holds the whole formula.
    Split,
    /// One solver on a reduced formula; intersection clauses are computed
    /// on the other threads and added while it solves.
    Incremental,
    /// One solver on a formula linear in the number of simplices, with
    /// auxiliary variables; no intersections are computed.
    /// [`Solver::Kissat`] is usually the fastest solver for the first
    /// triangulation of a large polytope.
    Compact,
}
vocabulary!(Mode, "mode", [Auto => "auto", Serial => "serial", Split => "split", Incremental => "incremental", Compact => "compact"]);

/// Where simplex intersections are computed. Both are exact.
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum IntersectionBackend {
    /// Exact CPU intersection.
    #[default]
    Cpu,
    /// Exact CUDA intersection with the `cuda` feature. Falls back to the
    /// exact CPU implementation when the feature is off, no usable device or
    /// NVRTC is found, or the input is unsupported on the GPU; the result is
    /// the same either way.
    Gpu,
}
vocabulary!(IntersectionBackend, "intersection backend", [Cpu => "cpu", Gpu => "gpu"]);

/// A string that names no value of a settings enum or of
/// [`Outcome`](crate::Outcome).
///
/// Returned by the [`FromStr`](std::str::FromStr) implementations; the
/// message lists the accepted spellings.
///
/// # Examples
///
/// ```
/// use unitrisat::Solver;
/// assert_eq!("cadical".parse::<Solver>(), Ok(Solver::Cadical));
/// let error = "minisat".parse::<Solver>().unwrap_err();
/// assert!(error.to_string().contains("picosat, cadical, kissat"));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("unknown {what} {value:?}; expected one of {}", expected.join(", "))]
pub struct ParseValueError {
    pub(crate) what: &'static str,
    pub(crate) value: String,
    pub(crate) expected: &'static [&'static str],
}

/// What a search looks for, and how.
///
/// `Settings` is plain data: `Copy`, comparable and hashable. Start from
/// [`Settings::default`] (the first unimodular triangulation, with PicoSAT
/// on the CPU) and adjust it with the `with_*` setters or by
/// assigning fields. Per-run things such as visitors, progress callbacks and
/// stop tokens live on [`Search`](crate::Search) instead.
///
/// New fields may be added in minor releases, so the struct cannot be built
/// with a literal or `..Default::default()` outside this crate.
///
/// Options that do not fit together are rejected by [`Settings::validate`],
/// which [`Search::run`](crate::Search::run) calls before any computation.
///
/// # Examples
///
/// All quadratic (regular and flag) triangulations, with CaDiCaL, at most 60
/// seconds:
///
/// ```
/// use std::time::Duration;
/// use unitrisat::{Goal, Settings, Solver};
///
/// let settings = Settings::default()
///     .with_goal(Goal::All)
///     .with_regular(true)
///     .with_flag(true)
///     .with_solver(Solver::Cadical)
///     .with_timeout(Some(Duration::from_secs(60)));
/// assert!(settings.validate().is_ok());
///
/// // Fields can also be assigned directly.
/// let mut first = settings;
/// first.goal = Goal::First;
/// assert_ne!(first, settings);
/// ```
#[non_exhaustive]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Settings {
    /// Stop at the first target triangulation, or enumerate all of them.
    /// Default: [`Goal::First`].
    pub goal: Goal,
    /// Which simplices a triangulation may use. Default:
    /// [`Simplices::Unimodular`].
    pub simplices: Simplices,
    /// Targets must be regular. Each encountered triangulation is tested
    /// with one exact LP (fewer with `flag` as well; see
    /// [`Counts::regular`](crate::Counts::regular)). Default: `false`.
    pub regular: bool,
    /// Targets must be flag; each encountered triangulation gets an exact
    /// flag check. Together with `regular`, the targets are the quadratic
    /// (regular and flag) triangulations. Default: `false`.
    pub flag: bool,
    /// Learn exact nonregularity conflicts after failed regularity LPs and
    /// skip every candidate containing them. Requires `regular`; the
    /// triangulation and flag counts then cover only encountered candidates.
    /// Not always faster. Default: `false`.
    pub regular_learn: bool,
    /// Encode flagness in the SAT formula, so that only flag triangulations
    /// are encountered. Independent of `flag`, which still runs the exact
    /// check when requested (redundantly). Counts and caps then refer to the
    /// flag triangulations only. Default: `false`.
    pub flag_sat: bool,
    /// Add level-two and level-three carrier SAT constraints and check
    /// flagness exactly on every candidate, which makes flag part of the
    /// target. The constraints are necessary conditions for flagness: they
    /// exclude many non-flag triangulations before they are reached, so, as
    /// with `flag_sat`, counts do not describe all triangulations. With
    /// `regular`, only flag candidates are tested for regularity. Requires
    /// unimodular simplices. Default: `false`.
    pub flag_carrier: bool,
    /// Reduce symmetry-equivalent candidates in first-target searches.
    /// Verified affine lattice symmetries preserve the existence of the
    /// requested type; encountered counts are then lower bounds, not orbit
    /// counts. Ignored with [`Goal::All`]. Default: `false`.
    pub break_symmetries: bool,
    /// Look for the target in small candidate sets before listing all
    /// simplices, which finds triangulations of polytopes far too large for
    /// the complete list. In this order, until a set has a target:
    ///
    /// 1. With [`Mode::Auto`], any of the flag options and neither
    ///    `max_solutions` nor `max_regularity_tests`: two searches that list
    ///    no simplices. One changes heights until they induce a quadratic
    ///    triangulation, which is verified exactly (up to 5000 lattice points; beyond 500 with one kind of start heights only,
    ///    two attempts of at most a second each). The other is a SAT search over the edges with
    ///    [`Solver::Cadical`], whatever `solver` says (up to 100 lattice
    ///    points). It can also show that there is no
    ///    target; the search is then
    ///    [`Complete`](crate::Outcome::Complete) without any candidate set.
    ///    They get up to about 30 seconds (1 second for larger point sets),
    ///    but at most half of `timeout`; the setup of the second one
    ///    (milliseconds at this size) is not interrupted. After that they take
    ///    turns with the following steps, each turn four times as long as the
    ///    last. A step that is interrupted for a turn starts again with the
    ///    same simplices.
    /// 2. If the polytope is a segment, or has so few lattice points that at
    ///    most 10,000 sets of `dimension + 1` points exist, all simplices at
    ///    once.
    /// 3. Up to four regular unimodular triangulations, each built directly
    ///    from random heights and verified exactly. One of them is a target
    ///    unless a flag option is set and it is not flag. Many polytopes,
    ///    also triangulable ones, give none.
    /// 4. Growing sets of the simplices with short edges, measured by the sum
    ///    of squares of the facet normals on them, which does not depend on
    ///    coordinates.
    /// 5. All simplices. Except in step 1, only a search that exhausted this
    ///    set is [`Complete`](crate::Outcome::Complete), so that still proves that
    ///    no target exists. It can take about twice as long as without the
    ///    smaller sets; so can a search whose targets need nearly all
    ///    simplices.
    ///
    /// The random choices are fixed, so equal searches give equal results,
    /// except where a time limit of step 1 decides which step finds a target.
    ///
    /// The simplices outside the last set are never listed.
    /// [`Report::geometry`](crate::Report::geometry) and the counts describe
    /// that last set only, [`Geometry::has_all_simplices`] tells whether it
    /// has all simplices, and `max_solutions` and `max_regularity_tests` apply
    /// to each set. No effect with [`Search::on`](crate::Search::on), whose
    /// geometry has all simplices already.
    ///
    /// - `None`, the default: automatic. Used with [`Mode::Auto`],
    ///   [`Goal::First`] and [`Simplices::Unimodular`]
    ///   ([`Self::effective_short_first`]), except by searches that ask for
    ///   the complete geometry
    ///   ([`Search::keep_geometry`](crate::Search::keep_geometry)) or for
    ///   every candidate
    ///   ([`Search::for_each_candidate`](crate::Search::for_each_candidate)).
    /// - `Some(true)`: always, in any mode; a kept geometry can then lack
    ///   simplices, and a visitor of all candidates can meet a non-target
    ///   again in a later set. Requires [`Goal::First`] and
    ///   [`Simplices::Unimodular`].
    /// - `Some(false)`: never.
    ///
    /// [`Geometry::has_all_simplices`]: crate::Geometry::has_all_simplices
    pub short_first: Option<bool>,
    /// Stop after this many encountered triangulations (targets or not);
    /// the search then ends [`Outcome::Capped`](crate::Outcome::Capped).
    /// Default: `None` (no limit).
    pub max_solutions: Option<NonZeroU64>,
    /// With both `regular` and `flag`: once this many regularity tests have
    /// run (flag triangulations included), stop testing non-flag
    /// triangulations. Flag triangulations are always tested. Has no effect
    /// otherwise, including with `flag_carrier`, which never tests non-flag
    /// ones. See [`Counts::regularity_limited`](crate::Counts::regularity_limited).
    /// Default: `None` (no limit).
    pub max_regularity_tests: Option<NonZeroU64>,
    /// Interrupt the search this long after [`Search::run`](crate::Search::run)
    /// was called; it then ends
    /// [`Outcome::TimedOut`](crate::Outcome::TimedOut). The deadline is
    /// checked between stages and throughout solving, not inside every
    /// stage, so a run can end later; see
    /// [when a stop takes effect](crate::StopToken#when-a-stop-takes-effect).
    /// Default: `None` (no limit).
    pub timeout: Option<Duration>,
    /// How the formula is solved. Default: [`Mode::Auto`], which depends on
    /// the goal.
    pub mode: Mode,
    /// The SAT solver. Default: [`Solver::PicoSat`].
    pub solver: Solver,
    /// Where simplex intersections are computed. Default:
    /// [`IntersectionBackend::Cpu`].
    pub intersection_backend: IntersectionBackend,
}

/// Incompatible settings, rejected by [`Settings::validate`] before any
/// computation starts.
///
/// [`Search::run`](crate::Search::run) reports it as an
/// [`ErrorKind::Settings`](crate::ErrorKind::Settings) error; get it back
/// with [`Error::settings`](crate::Error::settings).
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum SettingsError {
    /// `flag_carrier` requires [`Simplices::Unimodular`]: the carrier lemma
    /// applies to unimodular triangulations.
    #[error(
        "carrier filtering requires unimodular simplices; use flag or flag_sat for other simplices"
    )]
    CarrierRequiresUnimodular,
    /// `regular_learn` requires `regular`.
    #[error("regularity conflict learning requires the regularity filter")]
    RegularLearnRequiresRegular,
    /// `short_first` requires [`Goal::First`]: enumerating every
    /// triangulation needs every simplex.
    #[error("searching short simplices first requires the first-target goal")]
    ShortFirstRequiresFirst,
    /// `short_first` requires [`Simplices::Unimodular`].
    #[error("searching short simplices first requires unimodular simplices")]
    ShortFirstRequiresUnimodular,
    /// Kissat is not available on this platform (Windows, WebAssembly).
    #[error("Kissat is unavailable on this platform; use PicoSAT or CaDiCaL")]
    KissatUnavailable,
    /// Kissat cannot add clauses after its first solve, so it supports only
    /// first-target, unfiltered searches in serial or split mode. The
    /// payload names the first incompatible setting.
    #[error(
        "Kissat is incompatible with {0}: it cannot add clauses after solving; use PicoSAT or CaDiCaL"
    )]
    KissatUnsupported(KissatConflict),
    /// [`Search::on`](crate::Search::on) was given settings whose
    /// `simplices` differ from those the geometry was built for.
    #[error("the settings ask for other simplices than the geometry was built for")]
    SimplicesMismatch,
    /// [`Search::on`](crate::Search::on) was given a geometry without some
    /// of the simplices, from a `short_first` search
    /// ([`Geometry::has_all_simplices`](crate::Geometry::has_all_simplices)):
    /// its results could not be exact.
    #[error("the geometry lacks some of the simplices; build it with Geometry::new")]
    PartialGeometry,
}

/// The setting that keeps [`Solver::Kissat`] from serving a search, in
/// [`SettingsError::KissatUnsupported`].
///
/// [`Settings::validate`] reports the first of these in declaration order.
/// New variants may be added in minor releases; match with a wildcard arm.
///
/// # Examples
///
/// ```
/// use unitrisat::{KissatConflict, Settings, SettingsError, Solver};
/// let settings = Settings::default().with_solver(Solver::Kissat).with_regular(true);
/// assert_eq!(
///     settings.validate(),
///     Err(SettingsError::KissatUnsupported(KissatConflict::Regular)),
/// );
/// ```
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum KissatConflict {
    /// [`Mode::Incremental`].
    Incremental,
    /// [`Settings::regular`].
    Regular,
    /// [`Settings::flag_carrier`].
    FlagCarrier,
    /// [`Settings::flag`].
    Flag,
    /// [`Goal::All`].
    AllTargets,
}

impl fmt::Display for KissatConflict {
    /// A short English description, for example `regularity filtering`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Incremental => "incremental mode",
            Self::Regular => "regularity filtering",
            Self::FlagCarrier => "carrier filtering",
            Self::Flag => "flag filtering",
            Self::AllTargets => "enumerating all triangulations",
        })
    }
}

/// The settings each `with_*` setter replaces.
macro_rules! setters {
    ($($(#[$doc:meta])* $setter:ident($field:ident: $ty:ty);)+) => {
        $(
            $(#[$doc])*
            #[must_use]
            pub const fn $setter(mut self, $field: $ty) -> Self {
                self.$field = $field;
                self
            }
        )+
    };
}

impl Settings {
    setters! {
        /// Sets [`Settings::goal`].
        with_goal(goal: Goal);
        /// Sets [`Settings::simplices`].
        with_simplices(simplices: Simplices);
        /// Sets [`Settings::regular`].
        with_regular(regular: bool);
        /// Sets [`Settings::flag`].
        with_flag(flag: bool);
        /// Sets [`Settings::regular_learn`].
        with_regular_learn(regular_learn: bool);
        /// Sets [`Settings::flag_sat`].
        with_flag_sat(flag_sat: bool);
        /// Sets [`Settings::flag_carrier`].
        with_flag_carrier(flag_carrier: bool);
        /// Sets [`Settings::break_symmetries`].
        with_break_symmetries(break_symmetries: bool);
        /// Sets [`Settings::short_first`].
        with_short_first(short_first: Option<bool>);
        /// Sets [`Settings::max_solutions`].
        with_max_solutions(max_solutions: Option<NonZeroU64>);
        /// Sets [`Settings::max_regularity_tests`].
        with_max_regularity_tests(max_regularity_tests: Option<NonZeroU64>);
        /// Sets [`Settings::timeout`].
        with_timeout(timeout: Option<Duration>);
        /// Sets [`Settings::mode`].
        with_mode(mode: Mode);
        /// Sets [`Settings::solver`].
        with_solver(solver: Solver);
        /// Sets [`Settings::intersection_backend`].
        with_intersection_backend(intersection_backend: IntersectionBackend);
    }

    /// The mode the search runs in: [`Self::mode`], or [`Mode::Compact`] for
    /// [`Mode::Auto`], which may also split the search.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Goal, Mode, Settings};
    /// let first = Settings::default();
    /// assert_eq!(first.effective_mode(), Mode::Compact);
    /// assert_eq!(first.with_goal(Goal::All).effective_mode(), Mode::Compact);
    /// assert_eq!(first.with_mode(Mode::Split).effective_mode(), Mode::Split);
    /// ```
    #[must_use]
    pub const fn effective_mode(&self) -> Mode {
        match self.mode {
            Mode::Auto => Mode::Compact,
            mode => mode,
        }
    }

    /// Whether [`Mode::Auto`] splits the search over several threads: only
    /// where the report does not depend on their number (except under a
    /// cap, where any triangulations may be the counted ones).
    pub(crate) const fn splits_by_itself(&self) -> bool {
        matches!((self.mode, self.goal), (Mode::Auto, Goal::All))
            && !self.regular_learn
            && self.max_regularity_tests.is_none()
    }

    /// Whether a search from vertices looks in small candidate sets first:
    /// [`Self::short_first`], with `None` resolved by the mode, the goal and
    /// the simplices. A search that keeps its geometry or visits every
    /// candidate does so only for `Some(true)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Goal, Mode, Settings};
    /// let first = Settings::default();
    /// assert!(first.effective_short_first());
    /// assert!(!first.with_goal(Goal::All).effective_short_first());
    /// assert!(!first.with_mode(Mode::Compact).effective_short_first());
    /// assert!(!first.with_short_first(Some(false)).effective_short_first());
    /// ```
    #[must_use]
    pub const fn effective_short_first(&self) -> bool {
        match self.short_first {
            Some(short_first) => short_first,
            None => matches!(
                (self.mode, self.goal, self.simplices),
                (Mode::Auto, Goal::First, Simplices::Unimodular)
            ),
        }
    }

    /// Whether every encountered candidate receives an exact flag check
    /// (`flag` or `flag_carrier`).
    #[must_use]
    pub const fn checks_flag(&self) -> bool {
        self.flag || self.flag_carrier
    }

    /// Whether a SAT-level flag option (`flag_sat` or `flag_carrier`)
    /// restricts the candidates to flag triangulations. Counts then do not
    /// describe the unrestricted set of triangulations.
    #[must_use]
    pub const fn restricts_to_flag(&self) -> bool {
        self.flag_sat || self.flag_carrier
    }

    /// Checks that the options are compatible with each other, with the
    /// solver and with this platform.
    ///
    /// [`Search::run`](crate::Search::run) calls this first, so calling it
    /// yourself is needed only to reject settings early, for example while
    /// parsing a configuration.
    ///
    /// # Errors
    ///
    /// The first incompatibility found, as a [`SettingsError`]:
    /// `flag_carrier` without unimodular simplices, `regular_learn` without
    /// `regular`, `short_first` with another goal or other simplices than it
    /// supports, or Kissat with an option it cannot serve or on Windows.
    ///
    /// # Examples
    ///
    /// ```
    /// use unitrisat::{Settings, SettingsError};
    /// let settings = Settings::default().with_regular_learn(true);
    /// assert_eq!(settings.validate(), Err(SettingsError::RegularLearnRequiresRegular));
    /// ```
    pub fn validate(&self) -> Result<(), SettingsError> {
        if self.flag_carrier && self.simplices != Simplices::Unimodular {
            return Err(SettingsError::CarrierRequiresUnimodular);
        }
        if self.regular_learn && !self.regular {
            return Err(SettingsError::RegularLearnRequiresRegular);
        }
        if self.short_first == Some(true) && self.goal != Goal::First {
            return Err(SettingsError::ShortFirstRequiresFirst);
        }
        if self.short_first == Some(true) && self.simplices != Simplices::Unimodular {
            return Err(SettingsError::ShortFirstRequiresUnimodular);
        }
        if self.solver == Solver::Kissat {
            let unsupported = if self.mode == Mode::Incremental {
                Some(KissatConflict::Incremental)
            } else if self.regular {
                Some(KissatConflict::Regular)
            } else if self.flag_carrier {
                Some(KissatConflict::FlagCarrier)
            } else if self.flag {
                Some(KissatConflict::Flag)
            } else if self.goal == Goal::All {
                Some(KissatConflict::AllTargets)
            } else {
                None
            };
            if let Some(option) = unsupported {
                return Err(SettingsError::KissatUnsupported(option));
            }
            if cfg!(any(windows, target_os = "emscripten")) {
                return Err(SettingsError::KissatUnavailable);
            }
        }
        Ok(())
    }

    /// The core enumeration goal.
    pub(crate) const fn core_goal(&self) -> enumerate::Goal {
        match self.goal {
            Goal::First => enumerate::Goal::First,
            Goal::All => enumerate::Goal::All,
        }
    }

    /// The core SAT backend.
    pub(crate) const fn core_solver(&self) -> Backend {
        match self.solver {
            Solver::PicoSat => Backend::PicoSat,
            Solver::Cadical => Backend::Cadical,
            Solver::Kissat => Backend::Kissat,
        }
    }
}

impl Simplices {
    /// The core simplex restriction.
    pub(crate) const fn to_core(self) -> Restriction {
        match self {
            Self::Unimodular => Restriction::Unimodular,
            Self::Nondegenerate => Restriction::Nondegenerate,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::str::FromStr;

    fn round_trips<T: Copy + Eq + fmt::Debug + FromStr<Err = ParseValueError> + fmt::Display>(
        all: &[T],
        spellings: &[&str],
    ) {
        assert_eq!(all.len(), spellings.len());
        for (&value, &text) in all.iter().zip(spellings) {
            assert_eq!(value.to_string(), text);
            assert_eq!(text.parse::<T>().unwrap(), value);
        }
        let error = "nonsense".parse::<T>().unwrap_err();
        assert!(error.to_string().contains("\"nonsense\""), "{error}");
    }

    #[test]
    fn spellings_are_the_checkpoint_vocabulary() {
        round_trips(Goal::ALL, &["first", "all"]);
        round_trips(Simplices::ALL, &["unimodular", "nondegenerate"]);
        round_trips(Solver::ALL, &["picosat", "cadical", "kissat"]);
        round_trips(
            Mode::ALL,
            &["auto", "serial", "split", "incremental", "compact"],
        );
        round_trips(IntersectionBackend::ALL, &["cpu", "gpu"]);
        round_trips(
            crate::Outcome::ALL,
            &["complete", "found", "capped", "timedout", "stopped"],
        );
    }

    #[test]
    fn setters_assign_exactly_their_field() {
        let timeout = Some(Duration::from_secs(3));
        let cap = NonZeroU64::new(7);
        let settings = Settings::default()
            .with_goal(Goal::All)
            .with_simplices(Simplices::Nondegenerate)
            .with_regular(true)
            .with_flag(true)
            .with_regular_learn(true)
            .with_flag_sat(true)
            .with_flag_carrier(true)
            .with_break_symmetries(true)
            .with_short_first(Some(true))
            .with_max_solutions(cap)
            .with_max_regularity_tests(cap)
            .with_timeout(timeout)
            .with_mode(Mode::Incremental)
            .with_solver(Solver::Cadical)
            .with_intersection_backend(IntersectionBackend::Gpu);
        let expected = Settings {
            goal: Goal::All,
            simplices: Simplices::Nondegenerate,
            regular: true,
            flag: true,
            regular_learn: true,
            flag_sat: true,
            flag_carrier: true,
            break_symmetries: true,
            short_first: Some(true),
            max_solutions: cap,
            max_regularity_tests: cap,
            timeout,
            mode: Mode::Incremental,
            solver: Solver::Cadical,
            intersection_backend: IntersectionBackend::Gpu,
        };
        assert_eq!(settings, expected);
        assert_eq!(
            Settings::default(),
            Settings {
                goal: Goal::First,
                simplices: Simplices::Unimodular,
                regular: false,
                flag: false,
                regular_learn: false,
                flag_sat: false,
                flag_carrier: false,
                break_symmetries: false,
                short_first: None,
                max_solutions: None,
                max_regularity_tests: None,
                timeout: None,
                mode: Mode::Auto,
                solver: Solver::PicoSat,
                intersection_backend: IntersectionBackend::Cpu,
            }
        );
    }

    #[test]
    fn validation_reports_the_first_incompatibility() {
        let kissat = Settings::default().with_solver(Solver::Kissat);
        let cases = [
            (
                Settings::default()
                    .with_flag_carrier(true)
                    .with_simplices(Simplices::Nondegenerate),
                Err(SettingsError::CarrierRequiresUnimodular),
            ),
            (
                Settings::default().with_regular_learn(true),
                Err(SettingsError::RegularLearnRequiresRegular),
            ),
            (
                Settings::default()
                    .with_short_first(Some(true))
                    .with_goal(Goal::All),
                Err(SettingsError::ShortFirstRequiresFirst),
            ),
            (
                Settings::default()
                    .with_short_first(Some(true))
                    .with_simplices(Simplices::Nondegenerate),
                Err(SettingsError::ShortFirstRequiresUnimodular),
            ),
            (Settings::default().with_short_first(Some(true)), Ok(())),
            (
                Settings::default()
                    .with_short_first(Some(false))
                    .with_goal(Goal::All),
                Ok(()),
            ),
            (
                kissat.with_mode(Mode::Incremental).with_regular(true),
                Err(SettingsError::KissatUnsupported(
                    KissatConflict::Incremental,
                )),
            ),
            (
                kissat.with_regular(true),
                Err(SettingsError::KissatUnsupported(KissatConflict::Regular)),
            ),
            (
                kissat.with_flag_carrier(true).with_flag(true),
                Err(SettingsError::KissatUnsupported(
                    KissatConflict::FlagCarrier,
                )),
            ),
            (
                kissat.with_flag(true),
                Err(SettingsError::KissatUnsupported(KissatConflict::Flag)),
            ),
            (
                kissat.with_goal(Goal::All),
                Err(SettingsError::KissatUnsupported(KissatConflict::AllTargets)),
            ),
            (Settings::default(), Ok(())),
        ];
        for (settings, expected) in cases {
            assert_eq!(settings.validate(), expected, "{settings:?}");
        }
        let plain = kissat.with_flag_sat(true).with_mode(Mode::Split).validate();
        if cfg!(windows) {
            assert_eq!(plain, Err(SettingsError::KissatUnavailable));
        } else {
            assert_eq!(plain, Ok(()));
        }
    }
}
