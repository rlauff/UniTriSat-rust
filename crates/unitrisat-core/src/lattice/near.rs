//! Unimodular simplices with short edges, without listing the others.
//!
//! Large polytopes have far more unimodular simplices than any triangulation
//! needs, and most of them are long and thin. [`Near`] measures an edge from
//! `p` to `q` by the sum of `(a_F · (q - p))^2` over the facets
//! `a_F · x <= b_F` of the polytope. The facet normals are primitive, so
//! this quadratic form does not depend on the choice of lattice coordinates,
//! and every lattice symmetry of the polytope preserves it. The normals span
//! the dual space, so it is positive definite.
//!
//! [`Near::simplices`] lists exactly the unimodular simplices all of whose
//! edges are among the shortest ones:
//!
//! 1. Every edge of a unimodular simplex is primitive (its coordinates are
//!    coprime), so only primitive edges count. An order statistic of their
//!    lengths gives the radius; all edges of that length are included, so
//!    the result is determined by the polytope and the requested number.
//! 2. From each point the walk extends cliques of the graph of short edges by
//!    increasing label. It keeps a lattice basis of the integer functionals
//!    that vanish on the chosen edge vectors. The chosen vectors with one
//!    more vector `v` are part of a lattice basis if and only if the values of
//!    these functionals on `v` are coprime; every other extension is cut off.
//!    With `d - 1` vectors chosen one functional is left, and its value is the
//!    determinant up to sign.
//!
//! With a radius that includes every primitive edge the result is the list of
//! [`simplices`](super::simplices()) for unimodular simplices, in the same
//! order.
//!
//! All arithmetic is exact. [`Near::new`] bounds every length before
//! computing one, and the walk checks each operation; an input beyond the
//! `i64` range is an error ([`NearError::Overflow`]), never a wrong result.

use crate::{hull::Facet, matrix::Matrix};
use rayon::prelude::*;

/// Failure of [`Near`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum NearError {
    /// An edge length or a value of the walk does not fit `i64`.
    /// [`simplices`](super::simplices()) has no such limit.
    #[error("the coordinates are too large to measure edges in 64-bit integers")]
    Overflow,
    /// A facet normal does not have one entry per point coordinate.
    #[error("a facet normal has {found} entries for {expected} coordinates")]
    Dimension {
        /// Number of point coordinates.
        expected: usize,
        /// Entries of the offending normal.
        found: usize,
    },
    /// A point label does not fit `u32`.
    #[error("{0} points exceed the supported maximum of 2^32 - 1")]
    TooManyPoints(usize),
    /// An internal invariant failed. This indicates a bug.
    #[error("internal invariant of the short simplex enumeration violated")]
    Internal,
}

/// The unimodular simplices found by [`Near::simplices`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NearSimplices {
    /// `d + 1` increasing point labels per simplex, in lexicographic order.
    pub labels: Vec<u32>,
    /// Number of edges that were allowed: at least the number asked for,
    /// unless there are no more.
    pub edges: usize,
    /// Whether every primitive edge was allowed, so that these are all
    /// unimodular simplices.
    pub complete: bool,
}

/// Lists unimodular simplices with short edges; each call of [`Near::simplices`]
/// allows a number of the shortest edges.
#[derive(Clone, Debug)]
pub struct Near<'a> {
    points: &'a Matrix,
    /// The symmetric matrix of the quadratic form, row-major.
    form: Vec<i64>,
}

/// Why a parallel stage ended early.
#[derive(Clone, Copy)]
enum Halt {
    Interrupted,
    Failed(NearError),
}

const OVERFLOW: Halt = Halt::Failed(NearError::Overflow);
const INTERNAL: Halt = Halt::Failed(NearError::Internal);

impl<'a> Near<'a> {
    /// Prepares the edge lengths for the lattice `points` of the polytope
    /// with these `facets`.
    pub fn new(points: &'a Matrix, facets: &[Facet]) -> Result<Self, NearError> {
        let d = points.columns();
        if u32::try_from(points.rows()).is_err() {
            return Err(NearError::TooManyPoints(points.rows()));
        }
        let mut wide = vec![0_i128; d.checked_mul(d).ok_or(NearError::Overflow)?];
        for facet in facets {
            if facet.normal.len() != d {
                return Err(NearError::Dimension {
                    expected: d,
                    found: facet.normal.len(),
                });
            }
            for (row, &a) in wide.chunks_exact_mut(d).zip(&facet.normal) {
                for (entry, &b) in row.iter_mut().zip(&facet.normal) {
                    *entry = i128::from(a)
                        .checked_mul(i128::from(b))
                        .and_then(|x| entry.checked_add(x))
                        .ok_or(NearError::Overflow)?;
                }
            }
        }
        Self::bound(points, &wide).ok_or(NearError::Overflow)?;
        let form = wide
            .into_iter()
            .map(i64::try_from)
            .collect::<Result<_, _>>()
            .map_err(|_| NearError::Overflow)?;
        Ok(Self { points, form })
    }

    /// `Some` if [`Self::length`] fits `i64` with all its intermediate
    /// values, for every pair of points: the sum of `|q_ij| r_i r_j` does,
    /// where `r_i >= 1` bounds the differences of coordinate `i`.
    fn bound(points: &Matrix, form: &[i128]) -> Option<()> {
        let d = points.columns();
        let ranges = (0..d)
            .map(|i| {
                let column = || points.iter_rows().filter_map(move |row| row.get(i));
                let (low, high) = (*column().min()?, *column().max()?);
                Some(i128::from(high).checked_sub(i128::from(low))?.max(1))
            })
            .collect::<Option<Vec<i128>>>()?;
        let mut total = 0_i128;
        for (row, r) in form.chunks_exact(d).zip(&ranges) {
            for (q, s) in row.iter().zip(&ranges) {
                let term = q.checked_abs()?.checked_mul(*r)?.checked_mul(*s)?;
                total = total.checked_add(term)?;
            }
        }
        i64::try_from(total).ok().map(|_| ())
    }

    /// The length of the edge from `p` to `q` (a squared norm).
    #[allow(
        clippy::arithmetic_side_effects,
        reason = "`bound` proved that every partial sum fits"
    )]
    fn length(&self, p: &[i64], q: &[i64]) -> i64 {
        let mut length = 0;
        for ((row, x), y) in self.form.chunks_exact(p.len()).zip(p).zip(q) {
            let mut dual = 0;
            for ((entry, x), y) in row.iter().zip(p).zip(q) {
                dual += entry * (y - x);
            }
            length += (y - x) * dual;
        }
        length
    }

    /// The unimodular simplices whose edges are all among the `edges`
    /// shortest primitive ones (at least one), ties included; `None` if
    /// `interrupted` returned `true`. It is asked before each point and
    /// throughout the walk, from every thread of the current rayon pool.
    pub fn simplices(
        &self,
        edges: usize,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<Option<NearSimplices>, NearError> {
        match self.list(edges.max(1), interrupted) {
            Ok(found) => Ok(Some(found)),
            Err(Halt::Interrupted) => Ok(None),
            Err(Halt::Failed(error)) => Err(error),
        }
    }

    fn list(
        &self,
        edges: usize,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Result<NearSimplices, Halt> {
        let radius = self.radius(edges, interrupted)?;
        let (later, longer): (Vec<Vec<u32>>, Vec<bool>) = self
            .rows()
            .map(|(p, rest)| {
                go_on(interrupted)?;
                let mut near = Vec::new();
                let mut longer = false;
                for (q, label) in rest {
                    if self.length(p, q) <= radius {
                        if primitive(p, q) {
                            near.push(label);
                        }
                    } else if !longer {
                        longer = primitive(p, q);
                    }
                }
                Ok((near, longer))
            })
            .collect::<Result<Vec<_>, Halt>>()?
            .into_iter()
            .unzip();
        let d = self.points.columns();
        let walk = Walk {
            points: self.points.values(),
            d,
            later: &later,
            interrupted,
        };
        let lists: Vec<Vec<u32>> = (0..later.len())
            .into_par_iter()
            .map_init(
                || vec![Level::default(); d],
                |levels, base| walk.base(base, levels),
            )
            .collect::<Result<_, Halt>>()?;
        let mut labels = Vec::with_capacity(lists.iter().map(Vec::len).sum());
        for list in lists {
            labels.extend(list);
        }
        Ok(NearSimplices {
            labels,
            edges: later.iter().map(Vec::len).sum(),
            complete: !longer.contains(&true),
        })
    }

    /// The length of the `edges`-th shortest primitive edge, or `i64::MAX`
    /// if there are fewer. Each thread keeps at most `2 edges` lengths.
    fn radius(&self, edges: usize, interrupted: &(dyn Fn() -> bool + Sync)) -> Result<i64, Halt> {
        let n = self.points.rows();
        if edges.checked_div(n).is_none_or(|degree| degree >= n) {
            return Ok(i64::MAX);
        }
        let shortest = self
            .rows()
            .try_fold(
                || Shortest::new(edges),
                |mut shortest, (p, rest)| {
                    go_on(interrupted)?;
                    for (q, _) in rest {
                        let length = self.length(p, q);
                        if length < shortest.bound && primitive(p, q) {
                            shortest.push(length);
                        }
                    }
                    Ok(shortest)
                },
            )
            .try_reduce(|| Shortest::new(edges), |a, b| Ok(a.merge(b)))?;
        Ok(shortest.radius())
    }

    /// Every point with the later points and their labels, in parallel.
    fn rows(
        &self,
    ) -> impl IndexedParallelIterator<Item = (&'a [i64], impl Iterator<Item = (&'a [i64], u32)>)>
    {
        let (points, d) = (self.points.values(), self.points.columns());
        (0..self.points.rows()).into_par_iter().map(move |label| {
            let mut rows = points.chunks_exact(d).zip(0_u32..).skip(label);
            (rows.next().map_or(&[][..], |(point, _)| point), rows)
        })
    }
}

/// `Err` once `interrupted` returns `true`.
fn go_on(interrupted: &(dyn Fn() -> bool + Sync)) -> Result<(), Halt> {
    if interrupted() {
        Err(Halt::Interrupted)
    } else {
        Ok(())
    }
}

/// Whether the coordinates of `q - p` are coprime. The differences fit
/// `i64`, since [`Near::bound`] passed.
fn primitive(p: &[i64], q: &[i64]) -> bool {
    let mut gcd = 0_u64;
    for (x, y) in p.iter().zip(q) {
        let mut rest = x.abs_diff(*y);
        while let Some(next) = gcd.checked_rem(rest) {
            gcd = rest;
            rest = next;
        }
        if gcd == 1 {
            return true;
        }
    }
    false
}

/// The `keep` smallest of the lengths pushed.
struct Shortest {
    keep: usize,
    lengths: Vec<i64>,
    /// Lengths from here on are not needed.
    bound: i64,
}

impl Shortest {
    fn new(keep: usize) -> Self {
        Self {
            keep,
            lengths: Vec::new(),
            bound: i64::MAX,
        }
    }

    fn push(&mut self, length: i64) {
        self.lengths.push(length);
        if self.lengths.len() >= self.keep.saturating_mul(2) {
            self.shrink();
        }
    }

    /// Drops all but the `keep` smallest lengths.
    fn shrink(&mut self) {
        if self.lengths.len() > self.keep {
            let last = self.keep.saturating_sub(1);
            let (_, &mut bound, _) = self.lengths.select_nth_unstable(last);
            self.bound = bound;
            self.lengths.truncate(self.keep);
        }
    }

    fn merge(mut self, other: Self) -> Self {
        self.bound = self.bound.min(other.bound);
        self.lengths.extend(other.lengths);
        self.shrink();
        self
    }

    /// The `keep`-th smallest length, or `i64::MAX` if there are fewer.
    fn radius(mut self) -> i64 {
        self.shrink();
        if self.lengths.len() < self.keep {
            return i64::MAX;
        }
        self.lengths.into_iter().max().unwrap_or(i64::MAX)
    }
}

/// The state of the walk with some edge vectors chosen, reused.
#[derive(Clone, Default)]
struct Level {
    /// A basis of the integer functionals vanishing on the chosen vectors,
    /// one row each.
    basis: Vec<i64>,
    /// The later points adjacent to every chosen one, increasing.
    candidates: Vec<u32>,
}

/// The clique walk of [`Near::simplices`].
struct Walk<'a> {
    /// Row-major points.
    points: &'a [i64],
    /// Dimension.
    d: usize,
    /// For each point, the later points at the end of a short edge,
    /// increasing.
    later: &'a [Vec<u32>],
    interrupted: &'a (dyn Fn() -> bool + Sync),
}

impl Walk<'_> {
    /// The simplices with smallest label `base`. `levels` has `d` entries.
    fn base(&self, base: usize, levels: &mut [Level]) -> Result<Vec<u32>, Halt> {
        go_on(self.interrupted)?;
        let mut out = Vec::new();
        let near = self.later.get(base).ok_or(INTERNAL)?;
        let label = u32::try_from(base).map_err(|_| INTERNAL)?;
        let first = levels.first_mut().ok_or(INTERNAL)?;
        first.candidates.clone_from(near);
        first.basis.clear();
        for i in 0..self.d {
            first.basis.extend((0..self.d).map(|j| i64::from(i == j)));
        }
        self.extend(levels, self.point(label)?, &mut vec![label], &mut out)?;
        Ok(out)
    }

    /// Point `label` as a row.
    fn point(&self, label: u32) -> Result<&[i64], Halt> {
        usize::try_from(label)
            .ok()
            .and_then(|l| l.checked_mul(self.d))
            .and_then(|start| self.points.get(start..start.checked_add(self.d)?))
            .ok_or(INTERNAL)
    }

    /// Appends the simplices that extend `path`, whose smallest point is
    /// `origin`, by one candidate of each of the `levels`.
    fn extend(
        &self,
        levels: &mut [Level],
        origin: &[i64],
        path: &mut Vec<u32>,
        out: &mut Vec<u32>,
    ) -> Result<(), Halt> {
        let (level, deeper) = levels.split_first_mut().ok_or(INTERNAL)?;
        if deeper.is_empty() {
            for &label in &level.candidates {
                let determinant = value(&level.basis, self.point(label)?, origin)?;
                if determinant.unsigned_abs() == 1 {
                    out.extend_from_slice(path);
                    out.push(label);
                }
            }
            return Ok(());
        }
        go_on(self.interrupted)?;
        let mut rest = level.candidates.as_slice();
        while let Some((&label, after)) = rest.split_first() {
            rest = after;
            let missing = deeper.len();
            let next = deeper.first_mut().ok_or(INTERNAL)?;
            let index = usize::try_from(label).map_err(|_| INTERNAL)?;
            let near = self.later.get(index).ok_or(INTERNAL)?;
            common(after, near, &mut next.candidates);
            if next.candidates.len() < missing {
                continue;
            }
            next.basis.clone_from(&level.basis);
            if vanish(&mut next.basis, self.point(label)?, origin)? {
                path.push(label);
                self.extend(deeper, origin, path, out)?;
                path.pop();
            }
        }
        Ok(())
    }
}

/// The value of the functional `row` on `point - origin`.
fn value(row: &[i64], point: &[i64], origin: &[i64]) -> Result<i64, Halt> {
    let mut sum = 0_i64;
    for ((a, p), o) in row.iter().zip(point).zip(origin) {
        sum = p
            .checked_sub(*o)
            .and_then(|x| a.checked_mul(x))
            .and_then(|x| sum.checked_add(x))
            .ok_or(OVERFLOW)?;
    }
    Ok(sum)
}

/// Replaces `basis` by a basis of its functionals that vanish on
/// `v = point - origin` and returns whether its values on `v` were coprime.
///
/// Euclid's algorithm on the values, as unimodular row operations, leaves
/// the greatest common divisor on the last row, which is removed, and 0 on
/// the others.
fn vanish(basis: &mut Vec<i64>, point: &[i64], origin: &[i64]) -> Result<bool, Halt> {
    let d = origin.len();
    let kept = basis.len().checked_sub(d).ok_or(INTERNAL)?;
    let (rows, last) = basis.split_at_mut_checked(kept).ok_or(INTERNAL)?;
    let mut gcd = value(last, point, origin)?;
    for row in rows.chunks_exact_mut(d) {
        let mut rest = value(row, point, origin)?;
        while rest != 0 {
            // (last, row) becomes (row, last - quotient row).
            let quotient = gcd.checked_div(rest).ok_or(OVERFLOW)?;
            let reduce = |a: i64, b: i64| {
                quotient
                    .checked_mul(b)
                    .and_then(|x| a.checked_sub(x))
                    .ok_or(OVERFLOW)
            };
            (gcd, rest) = (rest, reduce(gcd, rest)?);
            for (a, b) in last.iter_mut().zip(row.iter_mut()) {
                (*a, *b) = (*b, reduce(*a, *b)?);
            }
        }
    }
    basis.truncate(kept);
    Ok(gcd.unsigned_abs() == 1)
}

/// The common entries of two increasing lists.
fn common(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.clear();
    let mut b = b.iter().copied().peekable();
    for &x in a {
        while b.next_if(|&y| y < x).is_some() {}
        if b.next_if_eq(&x).is_some() {
            out.push(x);
        }
    }
}

#[cfg(test)]
mod tests;
