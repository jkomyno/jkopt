//! Compressed sparse row storage.
//!
//! [`Csr`] is the one sparse format of the crate. First-order methods need
//! both `A x` and `Aᵀ y`; the solver keeps `A` and its [transpose](Csr::transpose)
//! as two `Csr` values so both products are row-parallel. Indices are `u32`
//! because GPU kernels index with 32-bit integers and the narrower index
//! halves the index traffic on every backend.

use core::fmt;

use crate::scalar::{Dot, Real};

/// A sparse matrix in compressed sparse row form.
///
/// Invariants, checked at construction: row offsets start at zero and never
/// decrease, column indices are in range and strictly increasing within a
/// row, and every stored value is finite.
///
/// # Examples
///
/// ```
/// use jkopt::Csr;
///
/// // [1 0 2]
/// // [0 3 0]
/// let a = Csr::from_triplets(2, 3, [(0, 0, 1.0), (0, 2, 2.0), (1, 1, 3.0)])?;
/// let mut y = [0.0; 2];
/// a.mul_vec(&[1.0, 1.0, 1.0], &mut y);
/// assert_eq!(y, [3.0, 3.0]);
/// # Ok::<(), jkopt::SparseError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Csr<T> {
    nrows: usize,
    ncols: usize,
    row_ptr: Vec<u32>,
    col_idx: Vec<u32>,
    values: Vec<T>,
}

/// Why a sparse matrix could not be built.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SparseError {
    /// An entry lies outside the declared shape.
    EntryOutOfRange {
        /// Row of the offending entry.
        row: usize,
        /// Column of the offending entry.
        col: usize,
    },
    /// A stored value is NaN or infinite.
    NonFiniteValue {
        /// Row of the offending entry.
        row: usize,
        /// Column of the offending entry.
        col: usize,
    },
    /// The shape or entry count does not fit 32-bit indices.
    TooLarge,
    /// Raw CSR arrays are inconsistent with each other or with the shape.
    MalformedStructure {
        /// The first row at which the structure is invalid.
        row: usize,
    },
}

impl fmt::Display for SparseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EntryOutOfRange { row, col } => {
                write!(f, "entry ({row}, {col}) lies outside the matrix shape")
            }
            Self::NonFiniteValue { row, col } => {
                write!(f, "entry ({row}, {col}) is not a finite number")
            }
            Self::TooLarge => f.write_str("matrix does not fit 32-bit indices"),
            Self::MalformedStructure { row } => {
                write!(f, "CSR arrays are inconsistent at row {row}")
            }
        }
    }
}

impl std::error::Error for SparseError {}

impl<T: Real> Csr<T> {
    /// Builds a matrix from `(row, column, value)` entries in any order.
    ///
    /// Entries that share a position are summed. Entries that are (or sum to)
    /// exactly zero are not stored.
    ///
    /// # Errors
    ///
    /// Returns [`SparseError::EntryOutOfRange`] for an entry outside
    /// `nrows × ncols`, [`SparseError::NonFiniteValue`] for a NaN or infinite
    /// value, and [`SparseError::TooLarge`] when the shape or entry count
    /// exceeds `u32::MAX`.
    pub fn from_triplets(
        nrows: usize,
        ncols: usize,
        entries: impl IntoIterator<Item = (usize, usize, T)>,
    ) -> Result<Self, SparseError> {
        if u32::try_from(nrows).is_err() || u32::try_from(ncols).is_err() {
            return Err(SparseError::TooLarge);
        }

        let mut sorted = entries
            .into_iter()
            .map(|(row, col, value)| {
                if row >= nrows || col >= ncols {
                    return Err(SparseError::EntryOutOfRange { row, col });
                }

                if !value.is_finite() {
                    return Err(SparseError::NonFiniteValue { row, col });
                }

                Ok((index(row), index(col), value))
            })
            .collect::<Result<Vec<_>, _>>()?;

        sorted.sort_unstable_by_key(|&(row, col, _)| (row, col));

        let mut row_ptr = vec![0_u32; nrows + 1];
        let mut col_idx = Vec::with_capacity(sorted.len());
        let mut values = Vec::with_capacity(sorted.len());
        let mut entries = sorted.into_iter().peekable();

        while let Some((row, col, mut value)) = entries.next() {
            if entries.peek().is_some_and(|e| (e.0, e.1) == (row, col)) {
                let mut sum = Dot::default();
                sum.accumulate(1., value.to_f64());

                while let Some((_, _, duplicate)) = entries.next_if(|e| (e.0, e.1) == (row, col)) {
                    sum.accumulate(1., duplicate.to_f64());
                }

                value = T::from_f64(sum.value());

                if !value.is_finite() {
                    return Err(SparseError::NonFiniteValue {
                        row: row as usize,
                        col: col as usize,
                    });
                }
            }

            if value != T::ZERO {
                col_idx.push(col);
                values.push(value);
                row_ptr[row as usize + 1] += 1;
            }
        }

        if u32::try_from(values.len()).is_err() {
            return Err(SparseError::TooLarge);
        }

        for row in 0..nrows {
            row_ptr[row + 1] += row_ptr[row];
        }
        Ok(Self {
            nrows,
            ncols,
            row_ptr,
            col_idx,
            values,
        })
    }

    /// Builds a matrix from raw CSR arrays, validating every invariant.
    ///
    /// # Errors
    ///
    /// Returns [`SparseError::MalformedStructure`] when the arrays disagree in
    /// length, offsets decrease, or columns are not strictly increasing within
    /// a row; [`SparseError::EntryOutOfRange`] for a column outside `ncols`;
    /// [`SparseError::NonFiniteValue`] for a NaN or infinite value; and
    /// [`SparseError::TooLarge`] when the shape exceeds `u32::MAX`.
    pub fn from_raw_parts(
        nrows: usize,
        ncols: usize,
        row_ptr: Vec<u32>,
        col_idx: Vec<u32>,
        values: Vec<T>,
    ) -> Result<Self, SparseError> {
        if u32::try_from(nrows).is_err() || u32::try_from(ncols).is_err() {
            return Err(SparseError::TooLarge);
        }
        if row_ptr.len() != nrows + 1 || row_ptr[0] != 0 {
            return Err(SparseError::MalformedStructure { row: 0 });
        }
        if col_idx.len() != values.len() || row_ptr[nrows] as usize != values.len() {
            return Err(SparseError::MalformedStructure { row: nrows });
        }
        for row in 0..nrows {
            let (start, end) = (row_ptr[row] as usize, row_ptr[row + 1] as usize);

            if start > end || end > values.len() {
                return Err(SparseError::MalformedStructure { row });
            }
            for k in start..end {
                let col = col_idx[k] as usize;

                if col >= ncols {
                    return Err(SparseError::EntryOutOfRange { row, col });
                }

                if k > start && col_idx[k - 1] >= col_idx[k] {
                    return Err(SparseError::MalformedStructure { row });
                }
                if !values[k].is_finite() {
                    return Err(SparseError::NonFiniteValue { row, col });
                }
            }
        }

        Ok(Self {
            nrows,
            ncols,
            row_ptr,
            col_idx,
            values,
        })
    }

    /// Returns the transpose, itself in CSR form.
    ///
    /// The transpose of a CSR matrix is its CSC form, so this is also the
    /// conversion a column-oriented consumer needs.
    #[must_use]
    pub fn transpose(&self) -> Self {
        self.transpose_prefix(self.nrows)
    }

    /// Transposes the first `rows` rows without copying the trailing entries.
    pub(crate) fn transpose_prefix(&self, rows: usize) -> Self {
        let nnz = self.row_ptr[rows] as usize;

        let mut row_ptr = vec![0_u32; self.ncols + 1];

        for &col in &self.col_idx[..nnz] {
            row_ptr[col as usize + 1] += 1;
        }

        // Store each starting position one slot to the right. After
        // scattering a column its cursor is already the final end offset.
        let next = &mut row_ptr[1..];
        let mut start = 0;

        for cursor in next.iter_mut() {
            let count = *cursor;
            *cursor = start;
            start += count;
        }

        let mut col_idx = vec![0_u32; nnz];

        let mut values = vec![T::ZERO; nnz];

        for row in 0..rows {
            let (columns, entries) = self.row(row);

            for (&col, &entry) in columns.iter().zip(entries) {
                let slot = &mut next[col as usize];
                col_idx[*slot as usize] = index(row);
                values[*slot as usize] = entry;
                *slot += 1;
            }
        }

        Self {
            nrows: self.ncols,
            ncols: rows,
            row_ptr,
            col_idx,
            values,
        }
    }

    /// Computes `y = A x`.
    ///
    /// # Panics
    ///
    /// Panics if `x.len() != self.ncols()` or `y.len() != self.nrows()`.
    pub fn mul_vec(&self, x: &[T], y: &mut [T]) {
        assert_eq!(x.len(), self.ncols, "x must have one entry per column");
        assert_eq!(y.len(), self.nrows, "y must have one entry per row");
        for (row, out) in y.iter_mut().enumerate() {
            *out = self.row_dot(row, x);
        }
    }

    /// Computes the dot product of one row with a dense vector.
    ///
    /// # Panics
    ///
    /// Panics if `row >= self.nrows()` or `x` is shorter than `self.ncols()`.
    // Plain `inline` left a call in the layer's inner loop in some builds,
    // which cost 19% of the solve.
    #[allow(clippy::inline_always)]
    #[inline(always)]
    #[must_use]
    pub fn row_dot(&self, row: usize, x: &[T]) -> T {
        let range = self.row_range(row);
        let mut sum = T::ZERO;

        for (&col, &value) in self.col_idx[range.clone()].iter().zip(&self.values[range]) {
            sum += value * x[col as usize];
        }
        sum
    }

    /// Converts every stored value to another precision.
    #[must_use]
    pub fn cast<U: Real>(&self) -> Csr<U> {
        Csr {
            nrows: self.nrows,
            ncols: self.ncols,
            row_ptr: self.row_ptr.clone(),
            col_idx: self.col_idx.clone(),
            values: self
                .values
                .iter()
                .map(|v| U::from_f64(v.to_f64()))
                .collect(),
        }
    }

    /// Multiplies entry `(i, j)` by `row_scale[i] * col_scale[j]` in place.
    ///
    /// # Panics
    ///
    /// Panics if the scale vectors do not match the matrix shape.
    pub fn scale(&mut self, row_scale: &[T], col_scale: &[T]) {
        assert_eq!(row_scale.len(), self.nrows, "one scale per row");
        assert_eq!(col_scale.len(), self.ncols, "one scale per column");
        for (row, &scale) in row_scale.iter().enumerate() {
            for k in self.row_range(row) {
                self.values[k] *= scale * col_scale[self.col_idx[k] as usize];
            }
        }
    }
}

impl<T> Csr<T> {
    /// Number of rows.
    #[must_use]
    pub fn nrows(&self) -> usize {
        self.nrows
    }

    /// Number of columns.
    #[must_use]
    pub fn ncols(&self) -> usize {
        self.ncols
    }

    /// Number of stored entries.
    #[must_use]
    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Row offsets into [`col_idx`](Self::col_idx) and [`values`](Self::values); length `nrows + 1`.
    #[must_use]
    pub fn row_ptr(&self) -> &[u32] {
        &self.row_ptr
    }

    /// Column index of every stored entry, row by row.
    #[must_use]
    pub fn col_idx(&self) -> &[u32] {
        &self.col_idx
    }

    /// Value of every stored entry, row by row.
    #[must_use]
    pub fn values(&self) -> &[T] {
        &self.values
    }

    /// The column indices and values stored in one row.
    ///
    /// # Panics
    ///
    /// Panics if `row >= self.nrows()`.
    // Keep the paired slices visible to the Newton row loops.
    #[allow(clippy::inline_always)]
    #[inline(always)]
    #[must_use]
    pub fn row(&self, row: usize) -> (&[u32], &[T]) {
        let range = self.row_range(row);
        (&self.col_idx[range.clone()], &self.values[range])
    }

    /// Borrow a row for numeric updates without changing the sparsity pattern.
    pub(crate) fn row_mut(&mut self, row: usize) -> (&[u32], &mut [T]) {
        let range = self.row_range(row);
        (&self.col_idx[range.clone()], &mut self.values[range])
    }

    #[inline]
    fn row_range(&self, row: usize) -> core::ops::Range<usize> {
        self.row_ptr[row] as usize..self.row_ptr[row + 1] as usize
    }
}

impl Csr<f64> {
    pub(crate) fn compensated_row_dot(&self, row: usize, x: &[f64]) -> f64 {
        self.row_product(row, x).value()
    }

    pub(crate) fn row_product(&self, row: usize, x: &[f64]) -> Dot {
        let (cols, values) = self.row(row);
        let mut dot = Dot::default();

        for (&j, &a) in cols.iter().zip(values) {
            dot.accumulate(a, x[j as usize]);
        }
        dot
    }
}

/// Narrows an index already checked against `u32::MAX`.
#[inline]
#[allow(clippy::cast_possible_truncation)]
fn index(value: usize) -> u32 {
    debug_assert!(u32::try_from(value).is_ok());
    value as u32
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> Csr<f64> {
        Csr::from_triplets(
            3,
            4,
            [
                (2, 3, 6.0),
                (0, 0, 1.0),
                (1, 1, 3.0),
                (0, 2, 2.0),
                (2, 0, 4.0),
                (2, 1, 5.0),
            ],
        )
        .unwrap()
    }

    #[test]
    fn triplets_are_sorted_and_duplicates_summed() {
        let a =
            Csr::from_triplets(2, 2, [(1, 1, 2.0), (0, 0, 1.0), (1, 1, 3.0), (0, 1, 0.0)]).unwrap();
        assert_eq!(a.row_ptr(), [0, 1, 2]);
        assert_eq!(a.col_idx(), [0, 1]);
        assert_eq!(a.values(), [1.0, 5.0]);
    }

    #[test]
    fn triplet_validation_stops_at_the_first_invalid_entry() {
        let entries = vec![(0, 0, 1.), (1, 0, f64::NAN), (2, 0, 3.)];
        let mut iter = entries.into_iter();
        assert_eq!(
            Csr::from_triplets(2, 1, &mut iter).unwrap_err(),
            SparseError::NonFiniteValue { row: 1, col: 0 }
        );
        assert_eq!(
            Csr::from_triplets(2, 1, iter).unwrap_err(),
            SparseError::EntryOutOfRange { row: 2, col: 0 }
        );
    }

    #[test]
    fn duplicate_coefficients_must_remain_finite_after_merging() {
        for v in [f32::MAX, -f32::MAX] {
            let entries = [(0, 0, v), (0, 0, v)];
            assert_eq!(
                Csr::from_triplets(1, 1, entries).unwrap_err(),
                SparseError::NonFiniteValue { row: 0, col: 0 }
            );
        }
    }

    #[test]
    fn transpose_matches_dense_transpose() {
        let a = example();
        let at = a.transpose();
        assert_eq!((at.nrows(), at.ncols(), at.nnz()), (4, 3, 6));
        let y = [1.0, -2.0, 0.5];
        let mut aty = [0.0; 4];
        at.mul_vec(&y, &mut aty);
        assert_eq!(aty, [3.0, -3.5, 2.0, 3.0]);
        assert_eq!(at.transpose(), a);
    }

    #[test]
    fn transpose_preserves_empty_columns_and_explicit_zeros() {
        let a = Csr::from_raw_parts(3, 5, vec![0, 2, 2, 3], vec![1, 3, 1], vec![0_f32, 3., 2.])
            .unwrap();
        let at = a.transpose();
        assert_eq!(at.row_ptr(), [0, 0, 2, 2, 3, 3]);
        assert_eq!(at.col_idx(), [0, 2, 0]);
        assert_eq!(at.values(), [0., 2., 3.]);
        assert_eq!(at.transpose(), a);

        let empty = Csr::<f64>::from_triplets(3, 0, []).unwrap();
        assert_eq!(empty.transpose().row_ptr(), [0]);
        assert_eq!(empty.transpose().transpose(), empty);
    }

    #[test]
    fn transpose_prefix_keeps_empty_columns_and_ignores_appended_rows() {
        let a = Csr::from_raw_parts(3, 5, vec![0, 2, 2, 3], vec![1, 3, 1], vec![0_f32, 3., 2.])
            .unwrap();
        let at = a.transpose_prefix(2);
        assert_eq!((at.nrows(), at.ncols()), (5, 2));
        assert_eq!(at.row_ptr(), [0, 0, 1, 1, 2, 2]);
        assert_eq!(at.col_idx(), [0, 0]);
        assert_eq!(at.values(), [0., 3.]);
        let none = a.transpose_prefix(0);
        assert_eq!((none.nrows(), none.ncols(), none.nnz()), (5, 0, 0));
        assert_eq!(none.row_ptr(), [0; 6]);
    }

    #[test]
    fn raw_parts_reject_broken_invariants() {
        let ok = Csr::from_raw_parts(2, 2, vec![0, 1, 2], vec![0, 1], vec![1.0, 2.0]);
        assert!(ok.is_ok());
        let unsorted = Csr::from_raw_parts(1, 2, vec![0, 2], vec![1, 0], vec![1.0, 2.0]);
        assert_eq!(unsorted, Err(SparseError::MalformedStructure { row: 0 }));
        let out_of_range = Csr::from_raw_parts(1, 2, vec![0, 1], vec![2], vec![1.0]);
        assert_eq!(
            out_of_range,
            Err(SparseError::EntryOutOfRange { row: 0, col: 2 })
        );
        let nan = Csr::from_triplets(1, 1, [(0, 0, f64::NAN)]);
        assert_eq!(nan, Err(SparseError::NonFiniteValue { row: 0, col: 0 }));
    }

    #[test]
    fn scale_and_cast_keep_structure() {
        let mut a = example();
        a.scale(&[1.0, 2.0, 0.5], &[1.0, 1.0, 10.0, 2.0]);
        assert_eq!(a.values(), [1.0, 20.0, 6.0, 2.0, 2.5, 6.0]);
        let single: Csr<f32> = a.cast();
        assert_eq!(single.col_idx(), a.col_idx());
        assert_eq!(single.values()[1], 20.0_f32);
    }
}
