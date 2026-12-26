//! The SAT formula whose models are the triangulations.
//!
//! Variable `s + 1` stands for simplex `s` (zero-based, in the order of
//! [`crate::lattice::simplices`]), so the simplex variables are the dense
//! prefix `1..=n`; auxiliary variables follow. [`Compact`] describes the
//! clauses, which are linear in the number of simplices.
//!
//! [`with_flag`] optionally restricts these models to flag complexes using
//! shared face-presence variables and ordered clique-extension clauses.
//! Simplex variables remain the prefix `1..=simplex_variables()`; auxiliary
//! variables are excluded from enumeration output.
//!
//! The split mode adds one clause over the central simplices per solver (see
//! [`crate::enumerate`]).

use crate::solve::MAX_VARIABLES;

mod compact;
mod flag_carrier;
mod flag_sat;
mod symmetry_sat;
pub use compact::{Compact, compact};
pub use flag_carrier::with_flag_carriers;
pub use flag_sat::{with_flag, with_flag_until};
pub use symmetry_sat::with_symmetries;

/// Failure to build a formula.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum CnfError {
    /// More simplices than the solvers accept variables.
    #[error("{0} simplices exceed the solver limit of {MAX_VARIABLES} variables")]
    TooManySimplices(usize),
    /// Simplex and auxiliary variables exceed the solver index limit.
    #[error("{0} total variables exceed the solver limit of {MAX_VARIABLES}")]
    TooManyVariables(usize),
    /// The construction was interrupted, although nothing asked for it.
    #[error("the construction of the formula was interrupted")]
    Interrupted,
    /// The flag encoding needs one whole simplex per primary variable.
    #[error("{labels} labels of width {width} do not describe {simplices} simplices")]
    FlagShape {
        /// Supplied labels.
        labels: usize,
        /// Vertices per simplex.
        width: usize,
        /// Required simplex count.
        simplices: u32,
    },
    /// A vertex label exceeds the supplied point count.
    #[error("label {label} is not one of {points} points")]
    FlagPoint {
        /// Invalid vertex label.
        label: u32,
        /// Number of points.
        points: usize,
    },
    /// Each simplex must contain distinct vertices.
    #[error("simplex contains repeated vertex {0}")]
    RepeatedPoint(u32),
    /// Carrier supports require distinct lattice points.
    #[error("carrier point {second} duplicates point {first}")]
    DuplicateCarrierPoint {
        /// First occurrence of the coordinates.
        first: usize,
        /// Repeated occurrence of the coordinates.
        second: usize,
    },
    /// The cubic carrier encoding exceeds its explicit memory/work budget.
    #[error("carrier encoding exceeds the {limit} {resource} limit; use --flag or --flag-sat")]
    CarrierResourceLimit {
        /// Resource whose checked upper bound exceeded the limit.
        resource: &'static str,
        /// Maximum supported resource count.
        limit: usize,
    },
    /// Symmetry constraints were computed for another simplex count.
    #[error("symmetries describe {expected} simplices, formula has {actual}")]
    SymmetryShape {
        /// Simplex count used for symmetry detection.
        expected: u32,
        /// Primary variable count of the supplied formula.
        actual: u32,
    },
    /// The faces were not computed from `n` simplices.
    #[error("the faces do not belong to {0} simplices")]
    Faces(usize),
}

/// A formula in conjunctive normal form over the variables
/// `1..=variables()`, with DIMACS literals.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cnf {
    /// Number of variables.
    variables: u32,
    /// Primary simplex variables; auxiliary variables follow this prefix.
    simplex_variables: u32,
    /// The literals of all clauses, one clause after the other, each clause
    /// followed by 0.
    literals: Vec<i32>,
    /// Number of clauses.
    clauses: usize,
}

impl Cnf {
    /// Number of variables: every literal names a variable in
    /// `1..=variables()`.
    pub fn variables(&self) -> u32 {
        self.variables
    }

    /// Number of primary simplex variables. Only this prefix belongs in
    /// triangulations and model-blocking clauses.
    pub fn simplex_variables(&self) -> u32 {
        self.simplex_variables
    }

    /// Number of clauses.
    pub fn len(&self) -> usize {
        self.clauses
    }

    /// Whether there are no clauses.
    pub fn is_empty(&self) -> bool {
        self.clauses == 0
    }

    /// The clauses in order.
    pub fn iter(&self) -> impl Iterator<Item = &[i32]> {
        // The part after the last 0 is not a clause.
        self.literals
            .split(|&literal| literal == 0)
            .take(self.clauses)
    }

    /// Builds a synthetic solver-control fixture without geometric preprocessing.
    #[cfg(test)]
    pub(crate) fn test_clauses(variables: u32, clauses: &[Vec<i32>]) -> Self {
        let mut result = Self {
            variables,
            simplex_variables: variables,
            literals: Vec::new(),
            clauses: 0,
        };
        for clause in clauses {
            result.literals.extend_from_slice(clause);
            result.end_clause();
        }
        result
    }

    /// Ends the clause made of the literals pushed since the previous one.
    fn end_clause(&mut self) {
        self.literals.push(0);
        self.clauses = self.clauses.saturating_add(1);
    }
}

/// Clauses that can be handed to a solver one by one: a stored [`Cnf`], or a
/// [`Compact`] formula that is generated on the way and never stored.
pub trait Clauses: Sync {
    /// Number of variables.
    fn variables(&self) -> u32;

    /// Number of simplex variables, the prefix of the variables; see
    /// [`Cnf::simplex_variables`].
    fn simplex_variables(&self) -> u32;

    /// Number of literals of all clauses together, or slightly more: the
    /// size of the formula in a solver.
    fn literals(&self) -> usize;

    /// Calls `clause` with each clause in order, until it fails.
    fn try_for_each<E: From<CnfError>>(
        &self,
        clause: impl FnMut(&[i32]) -> Result<(), E>,
    ) -> Result<(), E>;
}

impl Clauses for Cnf {
    fn variables(&self) -> u32 {
        self.variables
    }

    fn simplex_variables(&self) -> u32 {
        self.simplex_variables
    }

    fn literals(&self) -> usize {
        self.literals.len()
    }

    fn try_for_each<E: From<CnfError>>(
        &self,
        clause: impl FnMut(&[i32]) -> Result<(), E>,
    ) -> Result<(), E> {
        self.iter().try_for_each(clause)
    }
}

#[cfg(test)]
mod tests;
