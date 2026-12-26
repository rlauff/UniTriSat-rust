//! A formula linear in the number of simplices, for finding a triangulation
//! among very many candidates.
//!
//! Variables `1..=n` are the simplices, as in [`super::formula`]; variable
//! `n + 1 + r` is `y_r`, "ridge `r` is used", for the ridges (codimension one
//! faces) of [`Faces`]; chain variables of the at-most-one constraints follow.
//! The *sides* of a ridge are the simplices containing it, split by the side
//! of the ridge their opposite vertex lies on
//! ([`Central::sides`]). The clauses are:
//! 1. some central simplex is used, and at most one of them;
//! 2. `x_s ⇒ y_r` for every ridge `r` of every simplex `s`;
//! 3. for each ridge and each side: at most one of its simplices is used, and
//!    `y_r` implies that one of them is. A boundary ridge has one nonempty
//!    side, which alone gets the implication;
//! 4. if every simplex is unimodular ([`Central`] knows their determinants):
//!    for each lattice point, some ridge containing it is used.
//!
//! The models, restricted to `x`, are exactly the triangulations.
//!
//! *Every triangulation is a model.* Exactly one of its simplices contains the
//! generic point, simplices sharing a ridge lie on opposite sides of it and
//! every internal ridge of a used simplex has a used simplex on both sides, so
//! setting `y_r` to "some used simplex contains `r`" satisfies (1) to (3). A
//! unimodular simplex has no lattice points besides its vertices, so with
//! unimodular simplices every lattice point is a vertex of a used simplex,
//! hence of `d >= 1` of its ridges, which gives (4). With other simplices a
//! lattice point may be missing from a triangulation and (4) is left out. Where
//! it is present, (4) is implied by the rest and only helps the solver.
//!
//! *Every model is a triangulation.* A ridge of a used simplex is used (2), so
//! each internal one lies in exactly two used simplices, on opposite sides,
//! and each boundary one in exactly one (3). Move a point through the interior
//! of the polytope, avoiding all faces of codimension two. Where it crosses a
//! hyperplane it may cross several used ridges at once, with different labels
//! but overlapping. Each of them is balanced: it has one used simplex on
//! either side. So the number of used simplices covering the point is the same
//! before and after, and it is one everywhere because it is one at the generic
//! point (1). The used simplices therefore cover the polytope without
//! overlapping.
//!
//! They also meet face to face. Let `p` be a point of the polytope and take a
//! ball around it that meets only those faces of used simplices that contain
//! `p`. Any two used simplices containing `p` are joined by a path inside the
//! ball and the interior of the polytope that avoids codimension two. By the
//! covering, the path passes from one used simplex to the next through a ridge
//! containing `p`, and the next one is the used simplex on the other side with
//! the same ridge labels. Both simplices have that ridge as a face, so the
//! smallest face containing `p` is the same in both, and hence in all used
//! simplices containing `p`. Two used simplices thus intersect in a common
//! face.
//!
//! "At most one" in (1) is essential: without it two triangulations with no
//! ridge in common, laid over each other, would be a model (this occurs for
//! nondegenerate simplices of `[0, 2]^2`). At most one simplex at a boundary
//! ridge is implied by the rest and only helps the solver.
//!
//! At most one of `v_1, ..., v_k` is pairwise exclusion if `k <= BLOCK + 1`.
//! Longer lists repeatedly replace their last `BLOCK` literals by a new
//! variable `t` with `v ⇒ t` and pairwise exclusion inside the block, and put
//! `t` first. `t` need only be implied: if at most one original literal is
//! true, setting every `t` to the disjunction of its block satisfies the
//! chain, and two true literals are excluded in some block or in the last
//! group. As every literal implies one of the last group, `x_s ⇒ y_r` is stated
//! as `v ⇒ y_r` for the literals `v` of the last group of its side only; for the
//! values above, `v` is true only if some simplex of its side is used, so these
//! clauses hold in every triangulation. Chain variables are not determined by a
//! triangulation, which is harmless because enumeration blocks and reports the
//! prefix `x` only.
//!
//! Clauses (1) to (3) do not use unimodularity and (4) is left out unless every
//! simplex is unimodular, so the formula holds for every
//! [`crate::lattice::Restriction`]. (4) needs the points given to
//! [`crate::lattice::central`] to be the lattice points of the polytope, each
//! once, as [`crate::lattice::lattice_points`] returns them.

use std::{borrow::Cow, collections::VecDeque};

use super::{Clauses, Cnf, CnfError};
use crate::lattice::{Central, Faces};
use crate::solve::MAX_VARIABLES;

/// Block length of the chained at-most-one constraints.
const BLOCK: usize = 4;

/// Chain variables and (binary) clauses of at most one of `len` literals, and
/// the length of the last group.
fn at_most_one_size(len: usize) -> (usize, usize, usize) {
    let chained = len.saturating_sub(BLOCK.saturating_add(1));
    let steps = chained.div_ceil(BLOCK.saturating_sub(1));
    let last = len.saturating_sub(steps.saturating_mul(BLOCK.saturating_sub(1)));
    let pairs = |k: usize| k.saturating_mul(k.saturating_sub(1)) / 2;
    let clauses = steps
        .saturating_mul(pairs(BLOCK).saturating_add(BLOCK))
        .saturating_add(pairs(last));
    (steps, clauses, last)
}

/// The formula of the module documentation, generated clause by clause.
#[derive(Clone, Debug)]
pub struct Compact<'a> {
    faces: &'a Faces,
    central: Cow<'a, Central>,
    /// Number of simplices.
    simplices: u32,
    variables: u32,
    clauses: usize,
    literals: usize,
}

impl<'a> Compact<'a> {
    /// The formula for `simplices` simplices with the `faces` and `central`
    /// set of the same simplices (see [`super::reduced`]), borrowed or owned.
    pub fn new(
        simplices: usize,
        faces: &'a Faces,
        central: Cow<'a, Central>,
    ) -> Result<Self, CnfError> {
        let mismatch = CnfError::Faces(simplices);
        let n = u32::try_from(simplices)
            .ok()
            .filter(|&n| n <= MAX_VARIABLES)
            .ok_or(CnfError::TooManySimplices(simplices))?;
        if faces.simplex_count() != simplices {
            return Err(mismatch);
        }
        let center = central.simplices().len();
        let (chain, binary, _) = at_most_one_size(center);
        let mut variables = simplices.saturating_add(chain);
        let mut clauses = binary.saturating_add(1);
        let mut literals = center.saturating_add(binary.saturating_mul(2));
        for (ridge, face) in (0u32..).zip(faces.iter()) {
            let sides = central.sides(faces, ridge).ok_or(mismatch)?;
            let positive = sides.iter().filter(|&&positive| positive).count();
            variables = variables.saturating_add(1);
            for side in [sides.len().saturating_sub(positive), positive] {
                let (chain, pairs, last) = at_most_one_size(side);
                // The chain and one `v ⇒ y` clause per literal of its end.
                let binary = pairs.saturating_add(last);
                variables = variables.saturating_add(chain);
                clauses = clauses.saturating_add(binary);
                literals = literals.saturating_add(binary.saturating_mul(2));
                if face.internal || side > 0 {
                    clauses = clauses.saturating_add(1);
                    literals = literals.saturating_add(side).saturating_add(1);
                }
            }
        }
        if let Some(points) = central.unimodular_points() {
            clauses = clauses.saturating_add(points);
            literals = literals.saturating_add(faces.iter().map(|f| f.labels.len()).sum());
        }
        let variables = u32::try_from(variables)
            .ok()
            .filter(|&v| v <= MAX_VARIABLES)
            .ok_or(CnfError::TooManyVariables(variables))?;
        Ok(Self {
            faces,
            central,
            simplices: n,
            variables,
            clauses,
            literals,
        })
    }

    /// Number of clauses.
    pub fn clauses(&self) -> usize {
        self.clauses
    }

    /// The central simplices: every triangulation uses exactly one of them.
    pub fn central(&self) -> &[u32] {
        self.central.simplices()
    }
}

impl Clauses for Compact<'_> {
    fn variables(&self) -> u32 {
        self.variables
    }

    fn simplex_variables(&self) -> u32 {
        self.simplices
    }

    fn literals(&self) -> usize {
        self.literals
    }

    fn try_for_each<E: From<CnfError>>(
        &self,
        clause: impl FnMut(&[i32]) -> Result<(), E>,
    ) -> Result<(), E> {
        let simplices = usize::try_from(self.simplices).unwrap_or(usize::MAX);
        let mismatch = CnfError::Faces(simplices);
        let ridges = u32::try_from(self.faces.len()).map_err(|_| mismatch)?;
        let mut chain = Chain {
            clause,
            variables: self.variables,
            // The last variable used; chain variables follow the ridges.
            last: self.simplices.checked_add(ridges).ok_or(mismatch)?,
            queue: VecDeque::new(),
        };
        let mut members = Vec::with_capacity(self.central.simplices().len());
        for &s in self.central.simplices() {
            members.push(literal(s, self.simplices, simplices)?);
        }
        (chain.clause)(&members)?;
        chain.at_most_one(&members, None)?;
        // `¬y_r` followed by the literals of one side.
        let mut sides = [Vec::new(), Vec::new()];
        for (ridge, face) in (0u32..).zip(self.faces.iter()) {
            let y = self
                .simplices
                .checked_add(ridge)
                .ok_or(mismatch)
                .and_then(|v| literal(v, self.variables, simplices))?;
            for side in &mut sides {
                side.clear();
                side.push(y.wrapping_neg());
            }
            let positive = self.central.sides(self.faces, ridge).ok_or(mismatch)?;
            for (&s, &positive) in face.simplices.iter().zip(positive) {
                let [negative_side, positive_side] = &mut sides;
                let side = if positive {
                    positive_side
                } else {
                    negative_side
                };
                side.push(literal(s, self.simplices, simplices)?);
            }
            for side in &sides {
                let members = side.get(1..).unwrap_or_default();
                if face.internal || !members.is_empty() {
                    (chain.clause)(side)?;
                }
                chain.at_most_one(members, Some(y))?;
            }
        }
        if let Some(points) = self.central.unimodular_points() {
            self.cover(points, &mut chain.clause)?;
        }
        Ok(())
    }
}

impl Compact<'_> {
    /// For each lattice point, `y_r ∨ ...` over the ridges containing it.
    fn cover<E: From<CnfError>>(
        &self,
        points: usize,
        clause: &mut impl FnMut(&[i32]) -> Result<(), E>,
    ) -> Result<(), E> {
        let simplices = usize::try_from(self.simplices).unwrap_or(usize::MAX);
        let mismatch = CnfError::Faces(simplices);
        let mut covers = vec![Vec::new(); points];
        for (ridge, face) in (0u32..).zip(self.faces.iter()) {
            let v = self.simplices.checked_add(ridge).ok_or(mismatch)?;
            let y = literal(v, self.variables, simplices)?;
            for &p in face.labels {
                usize::try_from(p)
                    .ok()
                    .and_then(|p| covers.get_mut(p))
                    .ok_or(mismatch)?
                    .push(y);
            }
        }
        covers.iter().try_for_each(|cover| clause(cover))
    }
}

/// The formula of [`Compact`] as a [`Cnf`].
///
/// With no central simplex it contains the empty clause.
pub fn compact(simplices: usize, faces: &Faces, central: &Central) -> Result<Cnf, CnfError> {
    let formula = Compact::new(simplices, faces, Cow::Borrowed(central))?;
    let mut cnf = Cnf {
        variables: formula.variables,
        simplex_variables: formula.simplices,
        literals: Vec::with_capacity(formula.literals.saturating_add(formula.clauses)),
        clauses: 0,
    };
    formula.try_for_each(|clause| {
        cnf.literals.extend_from_slice(clause);
        cnf.end_clause();
        Ok::<_, CnfError>(())
    })?;
    Ok(cnf)
}

/// The positive literal of zero-based variable `v < variables`.
fn literal(v: u32, variables: u32, simplices: usize) -> Result<i32, CnfError> {
    Some(v)
        .filter(|&v| v < variables)
        .and_then(|v| i32::try_from(v).ok())
        .and_then(|v| v.checked_add(1))
        .ok_or(CnfError::Faces(simplices))
}

/// Generates clauses with chain variables.
struct Chain<F> {
    /// Receives each clause.
    clause: F,
    /// The variable limit.
    variables: u32,
    /// The highest variable in use.
    last: u32,
    /// Scratch space of [`Self::at_most_one`].
    queue: VecDeque<i32>,
}

impl<F> Chain<F> {
    /// At most one of the positive literals `v`, each of which implies the
    /// positive literal `implied`, if given.
    fn at_most_one<E: From<CnfError>>(&mut self, v: &[i32], implied: Option<i32>) -> Result<(), E>
    where
        F: FnMut(&[i32]) -> Result<(), E>,
    {
        if v.len() <= BLOCK.saturating_add(1) {
            return last_group(v, implied, &mut self.clause);
        }
        let queue = &mut self.queue;
        queue.clear();
        queue.extend(v);
        while queue.len() > BLOCK.saturating_add(1) {
            self.last = self
                .last
                .checked_add(1)
                .filter(|&t| t <= self.variables)
                .ok_or(CnfError::TooManyVariables(self.variables as usize))?;
            let t = i32::try_from(self.last)
                .map_err(|_| CnfError::TooManyVariables(self.last as usize))?;
            let mut block = [0; BLOCK];
            for slot in block.iter_mut().rev() {
                *slot = queue.pop_back().unwrap_or_default();
            }
            let mut rest = block.as_slice();
            while let Some((&x, others)) = rest.split_first() {
                (self.clause)(&[x.wrapping_neg(), t])?;
                for &y in others {
                    (self.clause)(&[x.wrapping_neg(), y.wrapping_neg()])?;
                }
                rest = others;
            }
            queue.push_front(t);
        }
        last_group(queue.make_contiguous(), implied, &mut self.clause)
    }
}

/// Pairwise exclusion of the positive literals `v`, and `x ⇒ implied` for each.
fn last_group<E>(
    v: &[i32],
    implied: Option<i32>,
    clause: &mut impl FnMut(&[i32]) -> Result<(), E>,
) -> Result<(), E> {
    let mut rest = v;
    while let Some((&x, others)) = rest.split_first() {
        for &y in others {
            clause(&[x.wrapping_neg(), y.wrapping_neg()])?;
        }
        rest = others;
    }
    if let Some(y) = implied {
        for &x in v {
            clause(&[x.wrapping_neg(), y])?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::{Backend, Control, Solver, Status};

    #[test]
    fn chain_allows_exactly_at_most_one_and_has_the_predicted_size() {
        for len in 0..20usize {
            let (chain, clauses, last) = at_most_one_size(len);
            let n = u32::try_from(len).unwrap();
            let implied = n + u32::try_from(chain).unwrap() + 1;
            let variables = implied;
            let y = i32::try_from(implied).unwrap();
            let mut found = Vec::new();
            let mut builder = Chain {
                clause: |clause: &[i32]| {
                    found.push(clause.to_vec());
                    Ok::<_, CnfError>(())
                },
                variables,
                last: n,
                queue: VecDeque::new(),
            };
            let v: Vec<i32> = (1..=i32::try_from(len).unwrap()).collect();
            builder.at_most_one(&v, Some(y)).unwrap();
            assert_eq!(builder.last + 1, implied, "{len}");
            assert_eq!(found.len(), clauses + last, "{len}");
            let mut solver = Solver::new(Backend::PicoSat, variables as usize).unwrap();
            for clause in &found {
                solver.add_clause(clause).unwrap();
            }
            let control = Control::default();
            assert_eq!(solver.solve(&[], &control).unwrap(), Status::Sat);
            for (i, &a) in v.iter().enumerate() {
                assert_eq!(solver.solve(&[a], &control).unwrap(), Status::Sat);
                assert_eq!(solver.solve(&[a, -y], &control).unwrap(), Status::Unsat);
                for &b in &v[i + 1..] {
                    assert_eq!(solver.solve(&[a, b], &control).unwrap(), Status::Unsat);
                }
            }
        }
    }
}
