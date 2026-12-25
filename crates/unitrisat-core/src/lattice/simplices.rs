//! Full-dimensional lattice simplices of a point set.
//!
//! [`simplices`] is the Rust counterpart of Julia's `all_simplices`: every
//! set of `d + 1` points (`d` the dimension) whose difference matrix has a
//! nonzero determinant, or determinant `±1` for unimodular simplices, in
//! Julia's single-thread order (lexicographic in the point labels).
//!
//! Julia computes a fresh Bareiss determinant of the `d x d` difference
//! matrix for every combination. Here the combinations of a base point are
//! walked depth first, one point per level, and each level keeps its row of
//! the fraction-free (Bareiss) elimination: row `m` holds point `m` minus the
//! base, eliminated by the pivot rows of the levels below it. Moving to the
//! next combination recomputes only the levels that changed, and a level
//! whose row is zero in every remaining column proves that its points are
//! affinely dependent, so every combination with that prefix is skipped.
//! The last level's remaining entry is the determinant up to sign.
//!
//! In up to 8 dimensions a faster lane keeps, per level,
//! all minors of the difference rows so far instead ([`Minors`]). The levels
//! below the last then give the cofactors `c` of the last row, and the
//! determinants for all later points `x` are `c · (x - base)`, evaluated for
//! many points at once ([`Columns::scan`]). A prefix whose minors are all zero
//! is affinely dependent, and one whose minors have a common divisor `g > 1`
//! has no unimodular extension, because `g` divides every determinant above
//! it; both are skipped. A base point whose minors do not fit `i64` is redone
//! by the elimination.
//!
//! The arithmetic is exact. By Sylvester's identity every entry of the
//! elimination is a minor of the difference matrix and every division is
//! exact. The machine lane keeps entries in `i64`, computes each update
//! `(x p - l e) / q` in `i64` and, if that overflows, in `i128`, and gives up
//! as soon as an entry does not fit `i64`; the base point is then redone with
//! `rug` integers, which cannot overflow. No overflow can change a result.

use super::minors::Minors;
use crate::matrix::Matrix;
use rayon::prelude::*;
use rug::Integer;
use std::sync::atomic::{AtomicBool, Ordering};

/// Which nondegenerate simplices to keep.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Restriction {
    /// Normalized volume 1: determinant `±1` (Julia's `unimodular = true`).
    Unimodular,
    /// Any nonzero volume (Julia's `unimodular = false`).
    Nondegenerate,
}

/// Failure of [`simplices`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum SimplicesError {
    /// A point label does not fit `u32`. A [`Matrix`] holds at most 2^24
    /// values, so this needs a larger point set than the pipeline produces.
    #[error("{0} points exceed the supported maximum of 2^32 - 1")]
    TooManyPoints(usize),
    /// An internal invariant of the enumeration failed. This indicates a bug.
    #[error("internal invariant of the simplex enumeration violated")]
    Internal,
}

/// From this many points on, base points are distributed over threads.
const PARALLEL_THRESHOLD: usize = 32;

/// The full-dimensional simplices spanned by the rows of `points`, as a flat
/// list of `d + 1` zero-based, increasing point labels per simplex (the input
/// of [`crate::intersect::intersecting_pairs`]). Simplices are listed in
/// lexicographic order of their labels, independently of the thread count.
/// Fewer than `d + 1` points give an empty list.
pub fn simplices(points: &Matrix, restriction: Restriction) -> Result<Vec<u32>, SimplicesError> {
    simplices_until(points, restriction, &|| false)?.ok_or(SimplicesError::Internal)
}

/// [`simplices`], or `None` if `interrupted` returned `true`. It is asked
/// before each base point and every 1024 combinations of the walk, from every
/// thread of the current rayon pool.
pub fn simplices_until(
    points: &Matrix,
    restriction: Restriction,
    interrupted: &(dyn Fn() -> bool + Sync),
) -> Result<Option<Vec<u32>>, SimplicesError> {
    let n = points.rows();
    let d = points.columns();
    if d == 0 {
        // A Matrix has at least one column; the elimination needs it.
        return Err(SimplicesError::Internal);
    }
    if u32::try_from(n).is_err() {
        return Err(SimplicesError::TooManyPoints(n));
    }
    // Base points with at least `d` later points.
    let bases = n.saturating_sub(d);
    if bases == 0 {
        // No simplex; return before allocating the d × d elimination.
        return Ok(Some(Vec::new()));
    }
    let walk = Walk {
        points: points.values(),
        d,
        last: bases,
        restriction,
        minors: Minors::new(d),
        columns: Columns::new(points),
        interrupted,
        halted: AtomicBool::new(false),
    };
    let mut per_base: Vec<Vec<u32>> = if n < PARALLEL_THRESHOLD || rayon::current_num_threads() <= 1
    {
        let mut machine = Elimination::new(d);
        (0..bases)
            .map(|base| walk.base(base, &mut machine))
            .collect::<Result<_, _>>()?
    } else {
        (0..bases)
            .into_par_iter()
            .map_init(
                || Elimination::new(d),
                |machine, base| walk.base(base, machine),
            )
            .collect::<Result<_, _>>()?
    };
    if walk.halted.into_inner() {
        return Ok(None);
    }
    // Free every part once it is copied.
    let total = per_base.iter().map(Vec::len).sum();
    let mut all = Vec::with_capacity(total);
    for part in &mut per_base {
        all.extend(std::mem::take(part));
    }
    Ok(Some(all))
}

/// Exact integers for the elimination.
trait Exact: Clone {
    /// The number 1.
    fn one() -> Self;
    /// `a - b`, or `None` if it does not fit.
    fn difference(a: i64, b: i64) -> Option<Self>;
    /// Whether this is 0.
    fn is_zero(&self) -> bool;
    /// Whether this is 1 or -1.
    fn is_unit(&self) -> bool;
    /// One Bareiss update, `self = (self * pivot - lead * entry) / previous`,
    /// where the division is exact and `previous` nonzero. `None` if the
    /// result does not fit (or `previous` is 0).
    fn eliminate(&mut self, pivot: &Self, lead: &Self, entry: &Self, previous: &Self)
    -> Option<()>;
}

impl Exact for i64 {
    fn one() -> Self {
        1
    }

    fn difference(a: i64, b: i64) -> Option<Self> {
        a.checked_sub(b)
    }

    fn is_zero(&self) -> bool {
        *self == 0
    }

    fn is_unit(&self) -> bool {
        self.unsigned_abs() == 1
    }

    #[inline]
    fn eliminate(
        &mut self,
        pivot: &Self,
        lead: &Self,
        entry: &Self,
        previous: &Self,
    ) -> Option<()> {
        let narrow = self
            .checked_mul(*pivot)
            .zip(lead.checked_mul(*entry))
            .and_then(|(a, b)| a.checked_sub(b))
            .and_then(|v| v.checked_div(*previous));
        *self = match narrow {
            Some(v) => v,
            None => {
                let wide = i128::from(*self)
                    .checked_mul(i128::from(*pivot))?
                    .checked_sub(i128::from(*lead).checked_mul(i128::from(*entry))?)?
                    .checked_div(i128::from(*previous))?;
                i64::try_from(wide).ok()?
            }
        };
        Some(())
    }
}

impl Exact for Integer {
    fn one() -> Self {
        Integer::from(1)
    }

    fn difference(a: i64, b: i64) -> Option<Self> {
        Some(Integer::from(i128::from(a).checked_sub(i128::from(b))?))
    }

    fn is_zero(&self) -> bool {
        self.is_zero()
    }

    fn is_unit(&self) -> bool {
        *self == 1 || *self == -1
    }

    #[allow(
        clippy::arithmetic_side_effects,
        reason = "rug integers cannot overflow; the divisor is checked to be nonzero"
    )]
    fn eliminate(
        &mut self,
        pivot: &Self,
        lead: &Self,
        entry: &Self,
        previous: &Self,
    ) -> Option<()> {
        if previous.is_zero() {
            return None;
        }
        *self *= pivot;
        *self -= lead * entry;
        self.div_exact_mut(previous);
        Some(())
    }
}

/// Outcome of loading one level.
enum Level {
    /// The level's points are affinely dependent: skip every extension.
    Dependent,
    /// The level has a pivot: descend.
    Pivot,
    /// The last level: [`Elimination::last`] is the determinant up to sign.
    Last,
}

/// Fraction-free elimination state of one base point, reused across bases.
struct Elimination<T> {
    /// Dimension.
    d: usize,
    /// Row `m` (`d` entries, physical columns): point `m` minus the base,
    /// eliminated by the pivot rows of levels `0..m`.
    rows: Vec<T>,
    /// `previous[m]` divides the updates by pivot row `m`: 1 for `m = 0`,
    /// otherwise the pivot of level `m - 1`.
    previous: Vec<T>,
    /// Column permutation: `order[m]` is the pivot column of level `m`, and
    /// `order[m + 1..]` the columns not yet eliminated after level `m`.
    order: Vec<usize>,
    /// Point labels of the current combination, one per level.
    labels: Vec<usize>,
}

impl<T: Exact> Elimination<T> {
    fn new(d: usize) -> Self {
        Self {
            d,
            rows: vec![T::one(); d.saturating_mul(d)],
            previous: vec![T::one(); d],
            order: (0..d).collect(),
            labels: vec![0; d],
        }
    }

    /// Loads `point - base` into row `level` and eliminates it by the pivot
    /// rows below; at a level below the last one, also picks its pivot.
    /// `None` if an entry does not fit `T`.
    fn load(&mut self, level: usize, point: &[i64], base: &[i64]) -> Option<Level> {
        let d = self.d;
        let (below, rest) = self.rows.split_at_mut(level.checked_mul(d)?);
        let row = rest.get_mut(..d)?;
        for ((x, &p), &b) in row.iter_mut().zip(point).zip(base) {
            *x = T::difference(p, b)?;
        }
        for (k, (pivot_row, previous)) in below.chunks_exact(d).zip(&self.previous).enumerate() {
            let column = *self.order.get(k)?;
            let pivot = pivot_row.get(column)?;
            let lead = row.get(column)?.clone();
            for &c in self.order.get(k.checked_add(1)?..)? {
                row.get_mut(c)?
                    .eliminate(pivot, &lead, pivot_row.get(c)?, previous)?;
            }
        }
        let remaining = self.order.get_mut(level..)?;
        let next = level.checked_add(1)?;
        if next == d {
            return Some(Level::Last);
        }
        let Some(position) = remaining
            .iter()
            .position(|&c| row.get(c).is_some_and(|x| !x.is_zero()))
        else {
            return Some(Level::Dependent);
        };
        remaining.swap(0, position);
        *self.previous.get_mut(next)? = row.get(*remaining.first()?)?.clone();
        Some(Level::Pivot)
    }

    /// The last level's remaining entry: the determinant up to sign, once
    /// every level is loaded.
    fn last(&self) -> Option<&T> {
        let column = *self.order.last()?;
        let start = self.d.checked_sub(1)?.checked_mul(self.d)?;
        self.rows.get(start.checked_add(column)?)
    }
}

/// The point set and the filter, shared by all base points.
struct Walk<'a> {
    /// Row-major points.
    points: &'a [i64],
    /// Dimension.
    d: usize,
    /// Number of base points: `n - d`, so that level `m` runs up to label
    /// `last + m`.
    last: usize,
    /// Which simplices to keep.
    restriction: Restriction,
    /// The expansions of the fast lane, for few enough dimensions.
    minors: Option<Minors>,
    /// The points by coordinate, for the fast lane.
    columns: Columns,
    /// Asked now and then whether to give up.
    interrupted: &'a (dyn Fn() -> bool + Sync),
    /// The answer was yes: every walk ends early, and the lists are partial.
    halted: AtomicBool,
}

impl Walk<'_> {
    /// Whether to end the walk; asks at the first and every 1024th call with
    /// the same counter.
    #[inline]
    fn halt(&self, calls: &mut u32) -> bool {
        let ask = *calls & 1023 == 0;
        *calls = calls.wrapping_add(1);
        if ask && (self.halted.load(Ordering::Relaxed) || (self.interrupted)()) {
            self.halted.store(true, Ordering::Relaxed);
            return true;
        }
        false
    }

    /// Point `label` as a row.
    fn point(&self, label: usize) -> Option<&[i64]> {
        let start = label.checked_mul(self.d)?;
        self.points.get(start..start.checked_add(self.d)?)
    }

    /// The simplices with smallest label `base`, on the machine lane and,
    /// if an entry overflows it, on `rug` integers.
    fn base(
        &self,
        base: usize,
        machine: &mut Elimination<i64>,
    ) -> Result<Vec<u32>, SimplicesError> {
        let mut out = Vec::new();
        if let Some(minors) = &self.minors {
            if self.expand(minors, base, &mut out).is_some() {
                return Ok(out);
            }
            out.clear();
        }
        if self.walk(base, machine, &mut out).is_some() {
            return Ok(out);
        }
        out.clear();
        self.walk(base, &mut Elimination::<Integer>::new(self.d), &mut out)
            .ok_or(SimplicesError::Internal)?;
        Ok(out)
    }

    /// [`Self::walk`] on the minors of the difference rows. `None` if one
    /// does not fit `i64`.
    fn expand(&self, minors: &Minors, base: usize, out: &mut Vec<u32>) -> Option<()> {
        let origin = self.point(base)?;
        let unimodular = self.restriction == Restriction::Unimodular;
        // `tables[m]` holds the minors of the rows of levels `0..m`.
        let mut tables = vec![Vec::new(); self.d];
        tables.first_mut()?.push(1i64);
        let mut row = Vec::with_capacity(self.d);
        let mut cofactors = Vec::with_capacity(self.d);
        let mut labels = vec![base.checked_add(1)?; self.d];
        let deepest = self.d.checked_sub(1)?;
        let mut prefix = vec![u32::try_from(base).ok()?; self.d];
        let mut level = 0;
        let mut calls = 0;
        loop {
            if self.halt(&mut calls) {
                return Some(());
            }
            let label = *labels.get(level)?;
            if level == deepest {
                // Every later point at once.
                minors.cofactors(tables.get(level)?, &mut cofactors).ok()?;
                self.columns
                    .scan(&cofactors, base, label, unimodular, &prefix, out)?;
            } else {
                row.clear();
                for (&x, &b) in self.point(label)?.iter().zip(origin) {
                    row.push(x.checked_sub(b)?);
                }
                let next = level.checked_add(1)?;
                let (below, above) = tables.split_at_mut(next);
                let table = above.first_mut()?;
                minors.extend(level, below.last()?, &row, table).ok()?;
                let extends = if unimodular {
                    coprime(table)
                } else {
                    table.iter().any(|&x| x != 0)
                };
                if extends {
                    *prefix.get_mut(next)? = u32::try_from(label).ok()?;
                    level = next;
                    *labels.get_mut(level)? = label.checked_add(1)?;
                    continue;
                }
            }
            // Next combination; the last level has just run to its end.
            loop {
                if level < deepest {
                    let label = labels.get_mut(level)?;
                    *label = label.checked_add(1)?;
                    if *label <= self.last.checked_add(level)? {
                        break;
                    }
                }
                if level == 0 {
                    return Some(());
                }
                level = level.checked_sub(1)?;
            }
        }
    }

    /// Appends the simplices `base < labels[0] < ... < labels[d - 1]` in
    /// lexicographic order. `None` if an entry does not fit `T`.
    fn walk<T: Exact>(
        &self,
        base: usize,
        state: &mut Elimination<T>,
        out: &mut Vec<u32>,
    ) -> Option<()> {
        let origin = self.point(base)?;
        let mut level = 0;
        let mut calls = 0;
        *state.labels.first_mut()? = base.checked_add(1)?;
        loop {
            if self.halt(&mut calls) {
                return Some(());
            }
            let label = *state.labels.get(level)?;
            match state.load(level, self.point(label)?, origin)? {
                Level::Pivot => {
                    level = level.checked_add(1)?;
                    *state.labels.get_mut(level)? = label.checked_add(1)?;
                    continue;
                }
                Level::Last => {
                    let determinant = state.last()?;
                    let keep = match self.restriction {
                        Restriction::Nondegenerate => !determinant.is_zero(),
                        Restriction::Unimodular => determinant.is_unit(),
                    };
                    if keep {
                        out.push(u32::try_from(base).ok()?);
                        for &l in &state.labels {
                            out.push(u32::try_from(l).ok()?);
                        }
                    }
                }
                Level::Dependent => {}
            }
            // Next combination: advance the deepest level that can move.
            loop {
                let label = state.labels.get_mut(level)?;
                *label = label.checked_add(1)?;
                if *label <= self.last.checked_add(level)? {
                    break;
                }
                if level == 0 {
                    return Some(());
                }
                level = level.checked_sub(1)?;
            }
        }
    }
}

/// Whether the greatest common divisor of `values` is 1.
fn coprime(values: &[i64]) -> bool {
    if values.iter().any(|x| x.unsigned_abs() == 1) {
        return true;
    }
    let mut gcd = 0u64;
    for x in values {
        let mut x = x.unsigned_abs();
        while let Some(rest) = gcd.checked_rem(x) {
            (gcd, x) = (x, rest);
        }
        if gcd == 1 {
            return true;
        }
    }
    false
}

/// Points evaluated at once.
const BLOCK: usize = 64;

/// A machine integer with wrapping arithmetic.
trait Word: Copy + Default + PartialEq {
    /// The largest absolute value this lane may be used for: values up to it
    /// are determined by their residue, also next to `±1`.
    const LIMIT: i64;
    /// The residue of `value`.
    fn residue(value: i64) -> Self;
    /// `self + a * b`, wrapping.
    fn add_product(self, a: Self, b: Self) -> Self;
}

macro_rules! word {
    ($integer:ty, $limit:expr) => {
        impl Word for $integer {
            const LIMIT: i64 = $limit;
            #[inline]
            #[allow(
                clippy::cast_possible_truncation,
                reason = "the residue modulo a power of two is wanted"
            )]
            fn residue(value: i64) -> Self {
                value as Self
            }
            #[inline]
            fn add_product(self, a: Self, b: Self) -> Self {
                self.wrapping_add(a.wrapping_mul(b))
            }
        }
    };
}

word!(i16, 32_766);
word!(i32, 2_147_483_646);
word!(i64, i64::MAX);

/// The points by coordinate, as residues of three widths.
struct Columns {
    /// Number of points.
    count: usize,
    /// Largest minus smallest value of each coordinate, if it fits `i64`.
    ranges: Vec<Option<i64>>,
    narrow: Vec<Vec<i16>>,
    middle: Vec<Vec<i32>>,
    wide: Vec<Vec<i64>>,
}

impl Columns {
    fn new(points: &Matrix) -> Self {
        let wide: Vec<Vec<i64>> = (0..points.columns())
            .map(|j| {
                points
                    .iter_rows()
                    .filter_map(|row| row.get(j).copied())
                    .collect()
            })
            .collect();
        Self {
            count: points.rows(),
            ranges: wide
                .iter()
                .map(|x| x.iter().max()?.checked_sub(*x.iter().min()?))
                .collect(),
            narrow: residues(&wide),
            middle: residues(&wide),
            wide,
        }
    }

    /// Appends `prefix` with each point `x >= from` for which
    /// `cofactors · (x - base)` is `±1` (`unimodular`) or nonzero, in order.
    /// `None` if a value may not fit `i64`.
    ///
    /// Every value is at most `bound = Σ |cofactor| * range` in absolute
    /// value, so a word lane with `bound <= LIMIT` decides on residues.
    fn scan(
        &self,
        cofactors: &[i64],
        base: usize,
        from: usize,
        unimodular: bool,
        prefix: &[u32],
        out: &mut Vec<u32>,
    ) -> Option<()> {
        let mut bound = 0i64;
        for (c, range) in cofactors.iter().zip(&self.ranges) {
            bound = bound.checked_add(c.checked_abs()?.checked_mul((*range)?)?)?;
        }
        let range = from..self.count;
        if bound <= i16::LIMIT {
            scan(
                &self.narrow,
                cofactors,
                base,
                range,
                unimodular,
                prefix,
                out,
            )
        } else if bound <= i32::LIMIT {
            scan(
                &self.middle,
                cofactors,
                base,
                range,
                unimodular,
                prefix,
                out,
            )
        } else {
            scan(&self.wide, cofactors, base, range, unimodular, prefix, out)
        }
    }
}

/// `columns` as residues of another width.
fn residues<W: Word>(columns: &[Vec<i64>]) -> Vec<Vec<W>> {
    columns
        .iter()
        .map(|x| x.iter().map(|&x| W::residue(x)).collect())
        .collect()
}

/// [`Columns::scan`] in one word lane.
fn scan<W: Word>(
    columns: &[Vec<W>],
    cofactors: &[i64],
    base: usize,
    range: std::ops::Range<usize>,
    unimodular: bool,
    prefix: &[u32],
    out: &mut Vec<u32>,
) -> Option<()> {
    let minus = W::residue(-1);
    let mut offset = W::default();
    for (column, &c) in columns.iter().zip(cofactors) {
        offset = offset.add_product(W::residue(c.wrapping_neg()), *column.get(base)?);
    }
    let (one, zero) = (W::residue(1), W::default());
    let mut start = range.start;
    while start < range.end {
        let end = range.end.min(start.checked_add(BLOCK)?);
        let length = end.checked_sub(start)?;
        let mut values = [offset; BLOCK];
        for (column, &c) in columns.iter().zip(cofactors) {
            let c = W::residue(c);
            for (value, &x) in values.iter_mut().zip(column.get(start..end)?) {
                *value = value.add_product(c, x);
            }
        }
        let mut kept = [0u8; BLOCK];
        if unimodular {
            for (kept, &value) in kept.iter_mut().zip(&values) {
                *kept = u8::from(value == one) | u8::from(value == minus);
            }
        } else {
            for (kept, &value) in kept.iter_mut().zip(&values) {
                *kept = u8::from(value != zero);
            }
        }
        for (group, first) in kept.get(..length)?.chunks(8).zip((start..end).step_by(8)) {
            let mut bytes = [0u8; 8];
            bytes.get_mut(..group.len())?.copy_from_slice(group);
            let mut bits = u64::from_le_bytes(bytes);
            while bits != 0 {
                let at = usize::try_from(bits.trailing_zeros() / 8).ok()?;
                out.extend_from_slice(prefix);
                out.push(u32::try_from(first.checked_add(at)?).ok()?);
                bits &= bits.wrapping_sub(1);
            }
        }
        start = end;
    }
    Some(())
}

#[cfg(test)]
mod tests;
