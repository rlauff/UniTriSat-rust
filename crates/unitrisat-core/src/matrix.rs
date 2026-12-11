//! Row-major integer matrices: vertex lists and point sets.
//!
//! `unitrisat` re-exports [`Matrix`], [`ShapeError`] and [`MAX_VALUES`] as
//! part of its stable API: any breaking change here breaks `unitrisat` too.

use std::io::{self, Write};

/// Largest number of values (rows times columns) in one matrix: 2^24.
pub const MAX_VALUES: usize = 1 << 24;

/// A nonempty row-major `i64` matrix with at least one column.
///
/// Vertex lists and point sets are matrices with one point per row.
///
/// # Examples
///
/// ```
/// # use unitrisat_core::matrix::Matrix;
/// // The unit square: (0,0), (1,0), (0,1), (1,1).
/// let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
/// assert_eq!((square.rows(), square.columns()), (4, 2));
/// assert_eq!(square.iter_rows().nth(3), Some(&[1, 1][..]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Matrix {
    columns: usize,
    values: Vec<i64>,
}

/// The values do not form a nonempty matrix with `columns` columns.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
#[error(
    "{len} values do not form a nonempty matrix with {columns} columns (at most {MAX_VALUES} values)"
)]
pub struct ShapeError {
    /// Number of values given.
    pub len: usize,
    /// Columns requested.
    pub columns: usize,
}

impl Matrix {
    /// Creates a matrix with `columns` columns from row-major `values`.
    ///
    /// # Errors
    ///
    /// [`ShapeError`] unless `columns > 0`, `values` is nonempty, and its
    /// length is a multiple of `columns` and at most [`MAX_VALUES`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use unitrisat_core::matrix::Matrix;
    /// assert!(Matrix::new(2, vec![0, 0, 1, 0, 0, 1]).is_ok());
    /// assert!(Matrix::new(2, vec![0, 0, 1]).is_err()); // not rectangular
    /// assert!(Matrix::new(2, vec![]).is_err()); // empty
    /// ```
    pub fn new(columns: usize, values: Vec<i64>) -> Result<Self, ShapeError> {
        let shaped = columns > 0
            && !values.is_empty()
            && values.len() <= MAX_VALUES
            && values.len().checked_rem(columns) == Some(0);
        if shaped {
            Ok(Self { columns, values })
        } else {
            Err(ShapeError {
                len: values.len(),
                columns,
            })
        }
    }

    /// Number of columns (the dimension of the points).
    #[must_use]
    pub fn columns(&self) -> usize {
        self.columns
    }

    /// Number of rows (points).
    #[must_use]
    pub fn rows(&self) -> usize {
        self.values.len().checked_div(self.columns).unwrap_or(0)
    }

    /// Row-major values.
    #[must_use]
    pub fn values(&self) -> &[i64] {
        &self.values
    }

    /// Iterator over the rows, each a slice of [`Self::columns`] values.
    pub fn iter_rows(&self) -> std::slice::ChunksExact<'_, i64> {
        self.values.chunks_exact(self.columns)
    }

    /// Writes the matrix as one nested-array line, `[[0,1],[2,-3]]\n`: the
    /// format of the dataset files, readable by [`crate::input`].
    ///
    /// # Errors
    ///
    /// Any error of `writer`.
    pub fn write_nested<W: Write>(&self, writer: &mut W) -> io::Result<()> {
        writer.write_all(b"[")?;
        for (index, row) in self.iter_rows().enumerate() {
            if index > 0 {
                writer.write_all(b",")?;
            }
            writer.write_all(b"[")?;
            for (column, value) in row.iter().enumerate() {
                if column > 0 {
                    writer.write_all(b",")?;
                }
                write!(writer, "{value}")?;
            }
            writer.write_all(b"]")?;
        }
        writer.write_all(b"]\n")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shapes() {
        let m = Matrix::new(2, vec![1, 2, 3, 4, 5, 6]).unwrap();
        assert_eq!((m.rows(), m.columns()), (3, 2));
        assert_eq!(m.iter_rows().nth(2), Some(&[5, 6][..]));
        assert!(Matrix::new(0, vec![]).is_err());
        assert!(Matrix::new(2, vec![]).is_err());
        assert!(Matrix::new(2, vec![1, 2, 3]).is_err());
        assert!(Matrix::new(0, vec![1]).is_err());
        assert_eq!(
            Matrix::new(3, vec![1]).unwrap_err().to_string(),
            "1 values do not form a nonempty matrix with 3 columns (at most 16777216 values)"
        );
    }

    #[test]
    fn nested_text_round_trips() {
        let m = Matrix::new(2, vec![0, 1, 2, -3, i64::MIN, i64::MAX]).unwrap();
        let mut text = Vec::new();
        m.write_nested(&mut text).unwrap();
        assert_eq!(
            text,
            b"[[0,1],[2,-3],[-9223372036854775808,9223372036854775807]]\n"
        );
        let back = crate::input::PointRecords::new(&text[..])
            .next()
            .unwrap()
            .unwrap();
        assert_eq!(back.vertices, m);
    }
}
