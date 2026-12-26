//! Minors of a matrix that grows by one row at a time.
//!
//! The `r x r` minors of the first `r` rows, one per set of `r` columns,
//! follow from those of the first `r - 1` rows by Laplace expansion along row
//! `r`. No division is needed, and the minors of all but the last row are the
//! cofactors of the last row, so a determinant with a varying last row is one
//! dot product.

use super::exact::{Overflow, Ring};

/// Largest number of columns for which the `2^d` minors are cheaper than
/// elimination.
pub(super) const MAX_COLUMNS: usize = 8;

/// One term of an expansion: `±row[column] * previous[minor]`.
struct Term {
    column: usize,
    minor: usize,
    negative: bool,
}

/// The expansions for a fixed number of columns.
pub(super) struct Minors {
    /// `levels[r]` lists the `r + 1` terms of each minor of `r + 1` rows,
    /// minor by minor. The columns of a term decrease with the minor's order.
    levels: Vec<Vec<Term>>,
}

impl Minors {
    /// The expansions for `columns` columns, or `None` if there are more than
    /// [`MAX_COLUMNS`] (or none).
    pub(super) fn new(columns: usize) -> Option<Self> {
        if columns == 0 || columns > MAX_COLUMNS {
            return None;
        }
        let sets = |size: usize| {
            (0u32..1 << MAX_COLUMNS).filter(move |s| {
                s.checked_shr(u32::try_from(columns).unwrap_or(0)) == Some(0)
                    && usize::try_from(s.count_ones()) == Ok(size)
            })
        };
        let mut levels = Vec::with_capacity(columns);
        for rows in 0..columns {
            let previous: Vec<u32> = sets(rows).collect();
            let mut terms = Vec::new();
            for set in sets(rows.checked_add(1)?) {
                // Expanding along the last row, the sign of a column is
                // (-1)^(number of columns of the set after it).
                let mut negative = false;
                for column in (0..columns).rev() {
                    let bit = 1u32.checked_shl(u32::try_from(column).ok()?)?;
                    if set & bit == 0 {
                        continue;
                    }
                    terms.push(Term {
                        column,
                        minor: previous.binary_search(&(set & !bit)).ok()?,
                        negative,
                    });
                    negative = !negative;
                }
            }
            levels.push(terms);
        }
        Some(Self { levels })
    }

    /// Replaces `out` by the minors of `rows + 1` rows: `previous` holds the
    /// minors of the first `rows` rows (`[1]` for none) and `row` the next.
    #[inline]
    pub(super) fn extend<R: Ring>(
        &self,
        rows: usize,
        previous: &[R],
        row: &[R],
        out: &mut Vec<R>,
    ) -> Result<(), Overflow> {
        out.clear();
        let terms = self.levels.get(rows).ok_or(Overflow)?;
        for minor in terms.chunks_exact(rows.saturating_add(1)) {
            let mut sum = R::from_i64(0);
            for term in minor {
                let (x, y) = row
                    .get(term.column)
                    .zip(previous.get(term.minor))
                    .ok_or(Overflow)?;
                let product = x.mul(y)?;
                sum = if term.negative {
                    sum.sub(&product)?
                } else {
                    sum.add(&product)?
                };
            }
            out.push(sum);
        }
        Ok(())
    }

    /// Replaces `out` by the cofactors of the last row of a square matrix
    /// whose other rows have the minors `previous`.
    #[inline]
    pub(super) fn cofactors<R: Ring>(
        &self,
        previous: &[R],
        out: &mut Vec<R>,
    ) -> Result<(), Overflow> {
        out.clear();
        for term in self.levels.last().ok_or(Overflow)?.iter().rev() {
            let minor = previous.get(term.minor).ok_or(Overflow)?;
            out.push(if term.negative {
                minor.neg()?
            } else {
                minor.clone()
            });
        }
        Ok(())
    }
}
