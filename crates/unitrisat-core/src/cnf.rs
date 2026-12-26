//! The SAT formula whose models are the triangulations.
//!
//! Port of the formula that Julia's `process_polytope` hands to the solver
//! for one solver. Variable `s + 1` stands for simplex `s`
//! (zero-based, in the order of [`crate::lattice::simplices`]), so the
//! variables are the dense range `1..=n` that [`crate::solve::Solver`]
//! requires. The clauses are, in Julia's order:
//! 1. **non-emptiness:** `1 ∨ 2 ∨ ... ∨ n`, some simplex is used;
//! 2. **intersection:** `-(i + 1) ∨ -(j + 1)` for every pair `(i, j)` from
//!    [`crate::intersect::intersecting_pairs`], in its lexicographic order
//!    (`compute_intersections_standard`);
//! 3. **face covering:** for each simplex `s` and each internal face of `s`,
//!    `-(s + 1) ∨ (t_1 + 1) ∨ ...` over the other simplices `t_i` containing
//!    that face, increasing (`compute_face_clauses`): a used simplex needs a
//!    neighbour across each of its internal faces. Per simplex, the faces
//!    come in Julia's `combinations` order, which drops the last vertex
//!    first.
//!
//! This is Julia's formula clause for clause, in the order Julia produces
//! with one thread. With more threads Julia's order depends on task
//! scheduling; here it does not. The face clauses come from the
//! face-to-simplices lookup of [`crate::lattice::faces`] instead of Julia's
//! scan of all simplices per face, which is quadratic in the number of
//! simplices.
//!
//! [`with_flag`] optionally restricts these models to flag complexes using
//! shared face-presence variables and ordered clique-extension clauses.
//! Simplex variables remain the prefix `1..=simplex_variables()`; auxiliary
//! variables follow them and are excluded from enumeration output.
//!
//! [`compact`] is a formula linear in the number of simplices, with auxiliary
//! variables, that needs no intersecting pairs at all.
//! The central-simplex split of the parallel mode adds one clause to
//! [`formula`] per subproblem (see [`crate::enumerate`]).

use crate::lattice::Faces;
use crate::solve::MAX_VARIABLES;

mod compact;
mod flag_carrier;
mod flag_sat;
mod symmetry_sat;
pub use compact::{Compact, compact};
pub use flag_carrier::with_flag_carriers;
pub use flag_sat::{with_flag, with_flag_until};
pub use symmetry_sat::with_symmetries;

/// Failure of [`formula`].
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
    /// An intersecting pair is not `(i, j)` with `i < j < n`.
    #[error("({first}, {second}) is not a pair i < j of the {simplices} simplices")]
    Pair {
        /// First simplex of the pair.
        first: u32,
        /// Second simplex of the pair.
        second: u32,
        /// Number of simplices.
        simplices: usize,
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

/// Julia's formula for `simplices` simplices with the intersecting `pairs`
/// (as returned by [`crate::intersect::intersecting_pairs`]) and the `faces`
/// of the same simplices (as returned by [`crate::lattice::faces`]).
///
/// With no simplices the formula is the empty clause, which is
/// unsatisfiable: no triangulation. Julia returns that answer before
/// solving.
pub fn formula(simplices: usize, pairs: &[(u32, u32)], faces: &Faces) -> Result<Cnf, CnfError> {
    let (face_clauses, face_literals) = face_clause_size(faces);
    let clauses = pairs.len().saturating_add(face_clauses).saturating_add(1);
    let literals = simplices
        .saturating_add(pairs.len().saturating_mul(2))
        .saturating_add(face_literals);
    let mut builder = Builder::new(simplices, faces, clauses, literals)?;
    builder.non_emptiness()?;
    builder.pairs(pairs.iter().copied())?;
    builder.face_clauses(faces)?;
    Ok(builder.cnf)
}

/// Number of face clauses and an upper bound of their literals.
fn face_clause_size(faces: &Faces) -> (usize, usize) {
    faces
        .iter()
        .filter(|f| f.internal)
        .map(|f| f.simplices.len())
        .fold((0usize, 0usize), |(c, l), k| {
            (c.saturating_add(k), l.saturating_add(k.saturating_mul(k)))
        })
}

/// A formula under construction, with its validated variable count.
struct Builder {
    cnf: Cnf,
    /// The number of simplices as given, for errors.
    simplices: usize,
}

impl Builder {
    /// Checks that `faces` has exactly `simplices` simplices and reserves
    /// room for `clauses` clauses of `literals` literals in all.
    fn new(
        simplices: usize,
        faces: &Faces,
        clauses: usize,
        literals: usize,
    ) -> Result<Self, CnfError> {
        let variables = u32::try_from(simplices)
            .ok()
            .filter(|&n| n <= MAX_VARIABLES)
            .ok_or(CnfError::TooManySimplices(simplices))?;
        if faces.simplex_count() != simplices {
            return Err(CnfError::Faces(simplices));
        }
        Ok(Self {
            cnf: Cnf {
                variables,
                simplex_variables: variables,
                literals: Vec::with_capacity(literals.saturating_add(clauses)),
                clauses: 0,
            },
            simplices,
        })
    }

    /// The positive literal of simplex `s`; it fits `i32` because
    /// MAX_VARIABLES does.
    fn literal(&self, s: u32) -> Result<i32, CnfError> {
        if s >= self.cnf.variables {
            return Err(CnfError::Faces(self.simplices));
        }
        i32::try_from(s)
            .ok()
            .and_then(|s| s.checked_add(1))
            .ok_or(CnfError::TooManySimplices(self.simplices))
    }

    /// `1 ∨ 2 ∨ ... ∨ n`.
    fn non_emptiness(&mut self) -> Result<(), CnfError> {
        for s in 0..self.cnf.variables {
            let literal = self.literal(s)?;
            self.cnf.literals.push(literal);
        }
        self.cnf.end_clause();
        Ok(())
    }

    /// `-(i + 1) ∨ -(j + 1)` for each pair `i < j` of simplices.
    fn pairs(&mut self, pairs: impl Iterator<Item = (u32, u32)>) -> Result<(), CnfError> {
        for (i, j) in pairs {
            if i >= j || j >= self.cnf.variables {
                return Err(CnfError::Pair {
                    first: i,
                    second: j,
                    simplices: self.simplices,
                });
            }
            let clause = [
                self.literal(i)?.wrapping_neg(),
                self.literal(j)?.wrapping_neg(),
            ];
            self.cnf.literals.extend(clause);
            self.cnf.end_clause();
        }
        Ok(())
    }

    /// Julia's face covering clauses (`compute_face_clauses`).
    fn face_clauses(&mut self, faces: &Faces) -> Result<(), CnfError> {
        let mismatch = CnfError::Faces(self.simplices);
        for s in 0..self.cnf.variables {
            let slots = faces.of_simplex(s).ok_or(mismatch)?;
            // Julia's `combinations(simplex, d)` drops the last vertex first.
            for &f in slots.iter().rev() {
                let face = faces.get(f).ok_or(mismatch)?;
                if !face.internal {
                    continue;
                }
                let literal = self.literal(s)?;
                self.cnf.literals.push(literal.wrapping_neg());
                for &t in face.simplices.iter().filter(|&&t| t != s) {
                    let literal = self.literal(t)?;
                    self.cnf.literals.push(literal);
                }
                self.cnf.end_clause();
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
