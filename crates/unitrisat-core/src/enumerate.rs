//! Enumeration of the triangulations: the solving modes of Julia's
//! `solve.jl`.
//!
//! The models of [`crate::cnf::formula`] are the triangulations. Each mode
//! solves, records the model, blocks it ([`Solver::block`]) and solves again
//! until the formula is unsatisfiable or the search ends early:
//! - [`serial`]: one solver on the formula (Julia's `solve_picosat` and
//!   `solve_cadical_standard`);
//! - [`parallel_split`]: the central simplices
//!   ([`crate::lattice::central`]) are dealt round-robin into one group per
//!   thread, at most one group per central simplex, and each group's solver
//!   gets the formula plus the clause "some simplex of this group is used".
//!   Every triangulation uses exactly one central simplex, so the groups
//!   split the triangulations into disjoint classes (Julia's
//!   `solve_parallel`);
//! - [`incremental`]: one solver on the smaller formula
//!   [`crate::cnf::reduced`], while worker threads compute the
//!   intersection clauses and the solver is paused now and then to add them
//!   (Julia's `solve_cadical_incremental`).
//!
//! All modes take the same [`Options`]:
//! - [`Goal`]: stop at the first target triangulation, or enumerate all;
//! - [`Keep`]: which target triangulations to return;
//! - an optional solution cap and an optional deadline.
//!
//! A [`Classify`] hook decides which triangulations are targets; this is
//! where per-triangulation checks such as regularity plug in. With
//! [`AnyTriangulation`] every triangulation is a target.
//!
//! **Honest results.** The [`Outcome`] says whether the counts are exact:
//! only [`Outcome::Complete`] means the search was exhausted and the target
//! count is exact. Classifier conflicts may prune non-target triangulations:
//! `found` always counts only encountered candidates, even on completion.
//! A search that
//! stops at the cap reports [`Outcome::Capped`] even if no further
//! triangulation exists, and its counts are lower bounds; one that hits the
//! deadline reports [`Outcome::TimedOut`]. The cap is global in every mode.
//!
//! **Deterministic output.** Triangulations are lists of increasing simplex
//! indices, and [`Keep::All`] returns them sorted, so every mode, backend
//! and thread count returns the same list for a complete search. Which
//! triangulation is found first may differ between modes and runs, as in
//! Julia.

use crate::cnf::{Clauses, CnfError};
use crate::intersect::IntersectError;
use crate::solve::{Backend, Control, SolveError, Solver, Status};
use rayon::prelude::*;
use std::{
    convert::Infallible,
    num::NonZeroU64,
    sync::{
        Arc, Mutex, PoisonError,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
    time::Instant,
};
use unitrisat_cdd::{Limits, limited};

mod incremental;

pub use unitrisat_cdd::unlimited;

pub use incremental::{
    IncrementalProgress, incremental, incremental_with_pairs, incremental_with_pairs_and_progress,
    incremental_with_progress,
};

/// When a search may stop.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Goal {
    /// At the first target triangulation (Julia's `find_all = false`).
    First,
    /// Only when every triangulation has been seen (`find_all = true`).
    All,
}

/// Which target triangulations to return (Julia's `return_triangulations`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Keep {
    /// None, only counts.
    None,
    /// The first one found.
    First,
    /// All of them, sorted.
    All,
}

/// Settings shared by all modes.
#[derive(Clone, Debug)]
pub struct Options {
    /// The SAT solver.
    pub backend: Backend,
    /// When to stop.
    pub goal: Goal,
    /// Which target triangulations to return.
    pub keep: Keep,
    /// Stop after this many triangulations (the solution cap); the search
    /// is then [`Outcome::Capped`].
    pub max_solutions: Option<NonZeroU64>,
    /// Stop when this instant has passed (the timeout); the search
    /// is then [`Outcome::TimedOut`].
    pub deadline: Option<Instant>,
    /// External cancellation; a cancelled search is
    /// [`Outcome::Cancelled`].
    pub cancel: Option<Arc<Cancel>>,
}

/// External cancellation of searches, shareable between threads.
///
/// [`Cancel::cancel`] interrupts every solver of every search that has this
/// handle in its [`Options::cancel`], now or later. Searches register their
/// solver interruption flags while they run and remove them when they end,
/// so one handle may serve many consecutive or concurrent searches.
#[derive(Debug, Default)]
pub struct Cancel {
    requested: AtomicBool,
    stops: Mutex<Vec<Arc<AtomicBool>>>,
    /// Cancelling the parent cancels this handle too.
    parent: Option<Arc<Cancel>>,
}

impl Cancel {
    /// A handle that has not been cancelled.
    pub fn new() -> Self {
        Self::default()
    }

    /// A handle that is also cancelled whenever `parent` is, while cancelling
    /// it leaves `parent` alone.
    pub fn linked(parent: Arc<Cancel>) -> Self {
        Self {
            parent: Some(parent),
            ..Self::default()
        }
    }

    /// Requests cancellation and interrupts every registered solver.
    pub fn cancel(&self) {
        self.requested.store(true, Ordering::SeqCst);
        for stop in self.lock().iter() {
            stop.store(true, Ordering::SeqCst);
        }
    }

    /// Whether [`Cancel::cancel`] has been called on this handle or a
    /// parent.
    pub fn is_cancelled(&self) -> bool {
        self.requested.load(Ordering::SeqCst)
            || self.parent.as_deref().is_some_and(Cancel::is_cancelled)
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, Vec<Arc<AtomicBool>>> {
        self.stops.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Registers a solver interruption flag until the returned guard drops.
    /// The flag is set at once if cancellation was already requested.
    pub fn register<'a>(&'a self, stop: &Arc<AtomicBool>) -> Registration<'a> {
        let mut stops = self.lock();
        stops.push(Arc::clone(stop));
        if self.is_cancelled() {
            stop.store(true, Ordering::SeqCst);
        }
        drop(stops);
        Registration {
            cancel: self,
            stop: Arc::clone(stop),
            parent: self
                .parent
                .as_deref()
                .map(|parent| Box::new(parent.register(stop))),
        }
    }
}

/// Removes a registered flag from its [`Cancel`] (and its parents) when
/// dropped.
#[must_use = "dropping it unregisters the flag"]
pub struct Registration<'a> {
    cancel: &'a Cancel,
    stop: Arc<AtomicBool>,
    #[allow(dead_code, reason = "unregisters from the parent when dropped")]
    parent: Option<Box<Registration<'a>>>,
}

impl Drop for Registration<'_> {
    fn drop(&mut self) {
        let mut stops = self.cancel.lock();
        if let Some(position) = stops.iter().position(|s| Arc::ptr_eq(s, &self.stop)) {
            stops.swap_remove(position);
        }
    }
}

/// How a search ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Outcome {
    /// The search was exhausted: the target count is exact. Certified
    /// conflicts may have excluded non-targets, so `found` counts only the
    /// candidates actually encountered, not all unfiltered triangulations.
    Complete,
    /// [`Goal::First`] found a target triangulation and stopped: a target
    /// exists, and the counts are those seen until then.
    Found,
    /// The solution cap was reached before the search ended: the counts are
    /// lower bounds (table status `capped`).
    Capped,
    /// The deadline passed: the counts are lower bounds.
    TimedOut,
    /// [`Options::cancel`] was cancelled: the counts are lower bounds.
    Cancelled,
}

/// The result of a search.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Enumeration {
    /// How the search ended, and so what the counts mean.
    pub outcome: Outcome,
    /// Triangulations encountered (Julia's `number_of_triangulations_found`).
    /// With classifier conflicts, omitted non-targets are not counted.
    pub found: u64,
    /// Of those, the targets.
    pub targets: u64,
    /// The target triangulations kept by [`Keep`], each a list of increasing
    /// zero-based simplex indices.
    pub triangulations: Vec<Vec<u32>>,
}

/// One classification result, optionally with a certified rejection conflict
/// and the individual facts the classifier established.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Classification {
    /// Whether this triangulation is a target.
    pub target: bool,
    /// A nonempty subset of this rejected triangulation's zero-based simplex
    /// indices whose joint selection is impossible in any target. Enumerators
    /// may exclude every triangulation containing this subset. The classifier
    /// must prove this stronger condition, not merely reject the current model.
    pub conflict: Option<Vec<u32>>,
    /// Whether the triangulation is regular, if the classifier tested it.
    pub regular: Option<bool>,
    /// Whether the triangulation is flag, if the classifier tested it.
    pub flag: Option<bool>,
}

/// A target decision without conflict or individual facts.
impl From<bool> for Classification {
    fn from(target: bool) -> Self {
        Self {
            target,
            conflict: None,
            regular: None,
            flag: None,
        }
    }
}

/// Decides which triangulations are targets. It runs once per triangulation
/// found, possibly from several threads at once ([`parallel_split`]), and
/// may keep its own counts.
pub trait Classify: Sync {
    /// Failure of the check; it ends the search.
    type Error: std::error::Error + Send + Sync + 'static;

    /// Whether the triangulation made of `simplices` (increasing zero-based
    /// simplex indices) is a target.
    fn is_target(&self, simplices: &[u32]) -> Result<bool, Self::Error>;

    /// Classifies one model within the deadline and the cancellation of the
    /// search: these also end exact linear programs on the calling thread
    /// ([`unlimited`] lifts that). May return a certified conflict that
    /// excludes other non-target models. The default preserves ordinary exact
    /// enumeration. With conflicts, `found` counts only encountered candidates.
    fn classify(&self, simplices: &[u32]) -> Result<Classification, Self::Error> {
        self.is_target(simplices).map(Classification::from)
    }

    /// Whether every triangulation is accepted, without filtering. One-shot
    /// backends require this guarantee before solving. Wrappers that preserve
    /// classification may forward it; the conservative default is false.
    fn accepts_all(&self) -> bool {
        false
    }

    /// Registers a solver interruption flag for optional external cancellation.
    /// Setting it aborts a search without a normal termination reason. An
    /// incremental solver can reset its pause flag between solver calls;
    /// cancellation owners must keep signalling until the search exits.
    /// The default hook does nothing.
    fn register_stop(&self, _stop: &Arc<AtomicBool>) {}
}

/// Every triangulation is a target.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AnyTriangulation;

impl Classify for AnyTriangulation {
    type Error = Infallible;

    fn is_target(&self, _: &[u32]) -> Result<bool, Infallible> {
        Ok(true)
    }

    fn accepts_all(&self) -> bool {
        true
    }
}

/// Failure of a search.
#[derive(Debug, thiserror::Error)]
pub enum EnumerateError<E: std::error::Error + 'static> {
    /// A solver call failed.
    #[error(transparent)]
    Solve(#[from] SolveError),
    /// The formula could not be generated.
    #[error(transparent)]
    Formula(#[from] CnfError),
    /// The intersection clauses of incremental solving could not be
    /// computed.
    #[error(transparent)]
    Intersect(#[from] IntersectError),
    /// The [`Classify`] hook failed.
    #[error("triangulation check failed: {0}")]
    Check(#[source] E),
    /// The simplices or central simplices do not belong to the formula.
    #[error("the simplices do not belong to the formula's {0} variables")]
    Mismatch(u32),
    /// A classifier supplied an empty, accepted, or non-subset conflict.
    #[error("classifier conflict must be a nonempty subset of a rejected triangulation")]
    InvalidConflict,
    /// An internal invariant failed. This indicates a bug.
    #[error("internal invariant of the enumeration violated")]
    Internal,
}

/// Clauses loaded into a solver between two checks of the deadline and of
/// cancellation: some milliseconds.
const LOAD_INTERVAL: usize = 1 << 16;

/// Why loading a formula into a solver ended early.
enum LoadError<E: std::error::Error + 'static> {
    /// The deadline passed or the search was stopped.
    Halted,
    Failed(EnumerateError<E>),
}

impl<E: std::error::Error + 'static> From<CnfError> for LoadError<E> {
    fn from(error: CnfError) -> Self {
        Self::Failed(error.into())
    }
}

/// The result type of the searches.
type EnumResult<T, C> = Result<T, EnumerateError<<C as Classify>::Error>>;

/// All triangulations of `cnf` (the formula of [`crate::cnf::formula`] or
/// [`crate::cnf::Compact`]) with one solver.
pub fn serial<C: Classify>(
    cnf: &impl Clauses,
    options: &Options,
    classify: &C,
) -> EnumResult<Enumeration, C> {
    validate_backend(options, classify)?;
    let search = Search::new(options, classify);
    let kept = search.run(cnf, None);
    search.finish(vec![kept])
}

/// All triangulations of `cnf` (a formula as for [`serial`]), split by the `central` simplices ([`crate::lattice::Central::simplices`]
/// of the same simplices) into one group per thread of the current rayon pool;
/// see [`split_into`].
pub fn parallel_split<C: Classify>(
    cnf: &impl Clauses,
    central: &[u32],
    options: &Options,
    classify: &C,
) -> EnumResult<Enumeration, C> {
    split_into(
        rayon::current_num_threads(),
        cnf,
        central,
        options,
        classify,
    )
}

/// [`parallel_split`] into at most `groups` groups.
///
/// With `G` groups, group `g` gets the central simplices `g, g + G, ...` and
/// one solver, which holds the whole formula. `G` is the smaller of `groups`
/// and the number of central simplices. With no central simplex this is
/// [`serial`].
pub fn split_into<C: Classify>(
    groups: usize,
    cnf: &impl Clauses,
    central: &[u32],
    options: &Options,
    classify: &C,
) -> EnumResult<Enumeration, C> {
    validate_backend(options, classify)?;
    let count = central.len().min(groups).max(1);
    let mut groups = vec![Vec::new(); count];
    for (group, &simplex) in (0..count).cycle().zip(central) {
        let literal = i32::try_from(simplex)
            .ok()
            .and_then(|s| s.checked_add(1))
            .filter(|&l| l.unsigned_abs() <= cnf.simplex_variables())
            .ok_or(EnumerateError::Mismatch(cnf.simplex_variables()))?;
        groups
            .get_mut(group)
            .ok_or(EnumerateError::Internal)?
            .push(literal);
    }
    let search = Search::new(options, classify);
    let kept: Vec<_> = if central.is_empty() {
        vec![search.run(cnf, None)]
    } else {
        groups
            .par_iter()
            .map(|group| search.run(cnf, Some(group)))
            .collect()
    };
    search.finish(kept)
}

fn validate_backend<C: Classify>(options: &Options, classify: &C) -> Result<(), SolveError> {
    if options.backend == Backend::Kissat {
        if options.goal != Goal::First {
            return Err(SolveError::KissatUnsupported("enumerating all models"));
        }
        if !classify.accepts_all() {
            return Err(SolveError::KissatUnsupported(
                "filtered triangulation search",
            ));
        }
    }
    Ok(())
}

/// The state of one search, shared by its solvers.
struct Search<'a, C: Classify> {
    options: &'a Options,
    classify: &'a C,
    /// Interrupts every solver of this search. It is set only together with
    /// one of `target_found`, `capped` or `failed`, or by `Options::cancel`.
    stop: Arc<AtomicBool>,
    /// Triangulations counted, at most the cap.
    found: AtomicU64,
    targets: AtomicU64,
    target_found: AtomicBool,
    capped: AtomicBool,
    failed: AtomicBool,
    timed_out: AtomicBool,
    /// Some solver was interrupted by `stop`.
    interrupted: AtomicBool,
    /// Ends the linear programs of the classifier. Unlike `stop` it stays
    /// false when another solver reaches the cap: the triangulations that are
    /// already counted still have to be classified.
    abandon: Arc<AtomicBool>,
    /// Keeps `stop` and `abandon` registered with [`Options::cancel`].
    _cancel: Option<[Registration<'a>; 2]>,
}

impl<'a, C: Classify> Search<'a, C> {
    fn new(options: &'a Options, classify: &'a C) -> Self {
        let stop = Arc::default();
        classify.register_stop(&stop);
        let abandon = Arc::default();
        let cancel = options
            .cancel
            .as_deref()
            .map(|cancel| [cancel.register(&stop), cancel.register(&abandon)]);
        Self {
            options,
            classify,
            _cancel: cancel,
            stop,
            abandon,
            found: AtomicU64::new(0),
            targets: AtomicU64::new(0),
            target_found: AtomicBool::new(false),
            capped: AtomicBool::new(false),
            failed: AtomicBool::new(false),
            timed_out: AtomicBool::new(false),
            interrupted: AtomicBool::new(false),
        }
    }

    /// Sets `reason` and stops every solver of the search.
    fn end(&self, reason: &AtomicBool) {
        reason.store(true, Ordering::SeqCst);
        self.stop.store(true, Ordering::SeqCst);
        if !std::ptr::eq(reason, &self.capped) {
            self.abandon.store(true, Ordering::SeqCst);
        }
    }

    /// Whether external cancellation was requested.
    fn cancelled(&self) -> bool {
        self.options
            .cancel
            .as_deref()
            .is_some_and(Cancel::is_cancelled)
    }

    /// Whether the deadline has passed; if so, records it.
    fn deadline_passed(&self) -> bool {
        let passed = self
            .options
            .deadline
            .is_some_and(|deadline| Instant::now() >= deadline);
        if passed {
            self.timed_out.store(true, Ordering::SeqCst);
        }
        passed
    }

    /// Counts and classifies the triangulation with the true variables
    /// `model` and keeps it as [`Keep`] asks. Returns whether the search
    /// goes on.
    fn record(
        &self,
        model: &[u32],
        simplices: &mut Vec<u32>,
        kept: &mut Vec<Vec<u32>>,
        conflict: &mut Vec<u32>,
    ) -> EnumResult<bool, C> {
        conflict.clear();
        simplices.clear();
        for &variable in model {
            simplices.push(variable.checked_sub(1).ok_or(EnumerateError::Internal)?);
        }
        let cap = self.options.max_solutions.map(NonZeroU64::get);
        // Claim one of the cap's slots; none left means another solver
        // reached the cap first, and this triangulation is not counted.
        let claimed = self
            .found
            .fetch_update(Ordering::SeqCst, Ordering::SeqCst, |found| {
                if cap.is_some_and(|cap| found >= cap) {
                    None
                } else {
                    found.checked_add(1)
                }
            });
        let Ok(previous) = claimed else {
            self.end(&self.capped);
            return Ok(false);
        };
        let limits = Limits {
            deadline: self.options.deadline,
            stop: Some(Arc::clone(&self.abandon)),
        };
        let answer = match limited(limits, || self.classify.classify(simplices)) {
            (Ok(answer), _) => answer,
            // The limits ended a linear program, so nothing is known about
            // this triangulation, and the search has to end.
            (Err(_), true) => {
                if !self.halted() {
                    self.interrupted.store(true, Ordering::SeqCst);
                }
                return Ok(false);
            }
            (Err(error), false) => {
                self.end(&self.failed);
                return Err(EnumerateError::Check(error));
            }
        };
        if let Some(mut selected) = answer.conflict {
            if answer.target
                || selected.is_empty()
                || selected.iter().any(|s| simplices.binary_search(s).is_err())
            {
                self.end(&self.failed);
                return Err(EnumerateError::InvalidConflict);
            }
            selected.sort_unstable();
            selected.dedup();
            for simplex in selected {
                conflict.push(simplex.checked_add(1).ok_or(EnumerateError::Internal)?);
            }
        }
        if answer.target {
            self.targets.fetch_add(1, Ordering::SeqCst);
            let keep = match self.options.keep {
                Keep::None => false,
                Keep::First => kept.is_empty(),
                Keep::All => true,
            };
            if keep {
                kept.push(simplices.clone());
            }
            if self.options.goal == Goal::First {
                self.end(&self.target_found);
                return Ok(false);
            }
        }
        // After the target test, so that a target found with the last
        // permitted triangulation still counts as found (as in Julia).
        if cap.is_some_and(|cap| previous.saturating_add(1) >= cap) {
            self.end(&self.capped);
            return Ok(false);
        }
        Ok(true)
    }

    /// Enumerates the models of `cnf`, plus the clause `group` if given,
    /// with a new solver. Returns the kept triangulations.
    fn run(&self, cnf: &impl Clauses, group: Option<&[i32]>) -> EnumResult<Vec<Vec<u32>>, C> {
        let result = self.solve(cnf, group);
        if result.is_err() {
            self.end(&self.failed);
        }
        result
    }

    /// Whether the search must end now; records the reason.
    fn halted(&self) -> bool {
        if self.deadline_passed() {
            return true;
        }
        let stopped = self.cancelled() || self.stop.load(Ordering::SeqCst);
        if stopped {
            self.interrupted.store(true, Ordering::SeqCst);
        }
        stopped
    }

    /// Adds the clauses of `cnf` to `solver`, or returns `false` if the
    /// search must end meanwhile.
    fn load(&self, cnf: &impl Clauses, solver: &mut Solver) -> EnumResult<bool, C> {
        let mut added = 0_usize;
        let result = cnf.try_for_each(|clause| {
            added = added.wrapping_add(1);
            if added.is_multiple_of(LOAD_INTERVAL) && self.halted() {
                return Err(LoadError::Halted);
            }
            solver
                .add_clause(clause)
                .map_err(|error| LoadError::Failed(error.into()))
        });
        match result {
            Ok(()) => Ok(true),
            Err(LoadError::Halted) => Ok(false),
            Err(LoadError::Failed(error)) => Err(error),
        }
    }

    fn solve(&self, cnf: &impl Clauses, group: Option<&[i32]>) -> EnumResult<Vec<Vec<u32>>, C> {
        let mut kept = Vec::new();
        if self.stop.load(Ordering::SeqCst) {
            // Another solver already ended the search.
            self.interrupted.store(true, Ordering::SeqCst);
            return Ok(kept);
        }
        let variables = usize::try_from(cnf.variables()).map_err(|_| EnumerateError::Internal)?;
        let mut solver = Solver::new(self.options.backend, variables)?;
        if !self.load(cnf, &mut solver)? {
            return Ok(kept);
        }
        if let Some(group) = group {
            solver.add_clause(group)?;
        }
        let control = Control {
            stop: Arc::clone(&self.stop),
            deadline: self.options.deadline,
        };
        let mut model = Vec::new();
        let mut simplices = Vec::new();
        let mut conflict = Vec::new();
        loop {
            if self.deadline_passed() {
                break;
            }
            if self.cancelled() {
                self.interrupted.store(true, Ordering::SeqCst);
                break;
            }
            match solver.solve(&[], &control)? {
                Status::Sat => {
                    solver.model_prefix(cnf.simplex_variables(), &mut model)?;
                    if !self.record(&model, &mut simplices, &mut kept, &mut conflict)? {
                        break;
                    }
                    solver.block(if conflict.is_empty() {
                        &model
                    } else {
                        &conflict
                    })?;
                }
                Status::Unsat => break,
                Status::TimedOut => {
                    self.timed_out.store(true, Ordering::SeqCst);
                    break;
                }
                Status::Stopped => {
                    self.interrupted.store(true, Ordering::SeqCst);
                    break;
                }
            }
        }
        Ok(kept)
    }

    /// The result, from the kept triangulations of each solver (in a fixed
    /// order of the solvers) or the first error.
    fn finish(self, kept: Vec<EnumResult<Vec<Vec<u32>>, C>>) -> EnumResult<Enumeration, C> {
        let kept: Vec<Vec<Vec<u32>>> = kept.into_iter().collect::<EnumResult<_, C>>()?;
        let flag = |flag: &AtomicBool| flag.load(Ordering::SeqCst);
        let outcome = if flag(&self.target_found) {
            Outcome::Found
        } else if flag(&self.capped) {
            Outcome::Capped
        } else if flag(&self.timed_out) {
            Outcome::TimedOut
        } else if self.cancelled() && flag(&self.interrupted) {
            Outcome::Cancelled
        } else if flag(&self.interrupted) || flag(&self.failed) {
            // A solver stopped without a reason: the search is incomplete.
            return Err(EnumerateError::Internal);
        } else {
            Outcome::Complete
        };
        let triangulations = match self.options.keep {
            Keep::None => Vec::new(),
            Keep::First => kept.into_iter().flatten().take(1).collect(),
            Keep::All => {
                let mut all: Vec<Vec<u32>> = kept.into_iter().flatten().collect();
                all.sort_unstable();
                all
            }
        };
        Ok(Enumeration {
            outcome,
            found: self.found.load(Ordering::SeqCst),
            targets: self.targets.load(Ordering::SeqCst),
            triangulations,
        })
    }
}

#[cfg(test)]
mod tests;
