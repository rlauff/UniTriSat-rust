//! Quadratic triangulations: regular and flag.
//!
//! A unimodular triangulation that is regular and flag gives a quadratic
//! Gröbner basis of the toric ideal; Julia counts such triangulations as
//! *quadratic* when both filters are on (`record_solution!` in `solve.jl`,
//! `--regular --flag` in `chunk_run.jl`). [`Quadratic`] is that
//! combination as an [`enumerate`](crate::enumerate) hook: its targets are
//! the triangulations that are flag ([`Flag`]) and regular (any
//! [`Classify`] hook whose targets are the regular triangulations), and it
//! keeps Julia's four counts, so that one search answers whether the
//! polytope has a unimodular, a regular, a flag and a quadratic
//! triangulation.
//!
//! As in Julia, flagness is tested first, and the regularity test, an
//! exact LP, runs only where its answer can still matter:
//! - on every flag triangulation (it decides quadraticity);
//! - on the others only while no regular triangulation has been seen.
//!
//! [`Counts::flag`] and [`Counts::quadratic`] are exact for a complete search.
//! [`Counts::regular`] is a lower bound, and `regular > 0` still decides "has a
//! regular triangulation".
//!
//! With one filter only, the hooks are used directly: [`Flag`] alone counts
//! the flag triangulations as targets, and Julia tests regularity on every
//! triangulation when flagness is off.

use crate::enumerate::{Classification, Classify};
use crate::flag::{Flag, FlagError};
use std::sync::atomic::{AtomicU64, Ordering};

/// Failure of [`Quadratic`]: one of its two checks failed.
#[derive(Debug, thiserror::Error)]
pub enum QuadraticError<E: std::error::Error + 'static> {
    /// The flag check failed.
    #[error(transparent)]
    Flag(#[from] FlagError),
    /// The regularity check failed.
    #[error("regularity check failed: {0}")]
    Regular(#[source] E),
}

/// The counts of a [`Quadratic`] search so far.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Counts {
    /// Flag triangulations (Julia's `number_of_flag_triangulations_found`).
    pub flag: u64,
    /// Regular triangulations among those tested, a lower bound (Julia's
    /// `number_of_regular_triangulations_found`).
    pub regular: u64,
    /// Regular flag triangulations (Julia's
    /// `number_of_quadratic_triangulations_found`); equal to the search's
    /// targets.
    pub quadratic: u64,
    /// Regularity tests run.
    pub tests: u64,
}

/// Targets the triangulations that are flag and regular, and counts flag,
/// regular and quadratic triangulations as Julia does. It may be used for
/// one search only, possibly from several threads.
#[derive(Debug)]
pub struct Quadratic<'a, R, F = Flag<'a>> {
    flag: F,
    regular: &'a R,
    flag_only: bool,
    flags: AtomicU64,
    regulars: AtomicU64,
    quadratics: AtomicU64,
    tests: AtomicU64,
}

impl<'a, R: Classify, F: Classify<Error = FlagError>> Quadratic<'a, R, F> {
    /// The combination of `flag` and the regularity check `regular`.
    pub fn new(flag: F, regular: &'a R) -> Self {
        Self {
            flag,
            regular,
            flag_only: false,
            flags: AtomicU64::new(0),
            regulars: AtomicU64::new(0),
            quadratics: AtomicU64::new(0),
            tests: AtomicU64::new(0),
        }
    }

    /// Restrict regularity tests and counts to flag triangulations. In this
    /// mode regular and quadratic counts coincide. The default retains Julia's broader regularity search.
    pub fn with_flag_only(mut self, flag_only: bool) -> Self {
        self.flag_only = flag_only;
        self
    }

    /// The flag classifier, which may carry optional observation state.
    pub fn flag_classifier(&self) -> &F {
        &self.flag
    }

    /// The counts so far; final once the search has returned.
    pub fn counts(&self) -> Counts {
        Counts {
            flag: self.flags.load(Ordering::SeqCst),
            regular: self.regulars.load(Ordering::SeqCst),
            quadratic: self.quadratics.load(Ordering::SeqCst),
            tests: self.tests.load(Ordering::SeqCst),
        }
    }
}

/// Adds one to a counter.
fn bump(counter: &AtomicU64) {
    // Saturating: at most one per triangulation, far below u64::MAX.
    let _ = counter.fetch_update(Ordering::SeqCst, Ordering::SeqCst, |n| n.checked_add(1));
}

impl<R: Classify, F: Classify<Error = FlagError>> Classify for Quadratic<'_, R, F> {
    type Error = QuadraticError<R::Error>;

    fn is_target(&self, simplices: &[u32]) -> Result<bool, Self::Error> {
        Ok(self.classify(simplices)?.target)
    }

    fn classify(&self, simplices: &[u32]) -> Result<Classification, Self::Error> {
        let flag = self.flag.is_target(simplices)?;
        if flag {
            bump(&self.flags);
        } else if self.flag_only || self.regulars.load(Ordering::SeqCst) > 0 {
            // The regularity test is skipped: regularity stays unknown.
            return Ok(Classification {
                flag: Some(false),
                ..Classification::from(false)
            });
        }
        bump(&self.tests);
        let regular = self
            .regular
            .classify(simplices)
            .map_err(QuadraticError::Regular)?;
        if regular.target {
            bump(&self.regulars);
            if flag {
                bump(&self.quadratics);
            }
        }
        Ok(Classification {
            target: regular.target && flag,
            regular: Some(regular.target),
            flag: Some(flag),
        })
    }
}

#[cfg(test)]
mod tests;
