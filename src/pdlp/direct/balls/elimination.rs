//! Eliminate short columns whose neighbors already form a clique.
//! The free columns are independent. The last balance rows can also be
//! independent, so eliminating both groups leaves the leading sparsity intact.

use super::{Factorization, MAX_REFINEMENT_VALUES, SparseColMat, Upper};
use crate::pdlp::direct::PIVOT_EPSILON;

pub(super) struct Elimination {
    reduced: SparseColMat<u32, f64>,
    slots: Vec<u32>,
}

impl Elimination {
    pub(super) fn analyze(
        matrix: &SparseColMat<u32, f64>,
        balances: usize,
    ) -> Option<(Self, Factorization<u32>)> {
        let n = matrix.ncols();
        let starts = matrix.col_ptr();
        let rows = matrix.row_idx();
        let mut keep = balances;
        let mut first = 0;

        // A terminal balance row can join the second group only if its
        // column has no edge to any row already in that group.
        while keep > first {
            keep -= 1;
            let end = starts[keep + 1] as usize - 1;

            if end > starts[keep] as usize {
                first = first.max(rows[end - 1] as usize + 1);
            }
        }

        // Storing another triangle is worthwhile only for a large reduction.
        if keep == 0 || keep * 2 > n {
            return None;
        }

        let mut count = 0;

        for j in keep..n {
            let width = (starts[j + 1] - starts[j]) as usize - 1;

            if width > 64 {
                return None;
            }

            count += width * (width + 1) / 2;
        }

        let nnz = starts[keep] as usize;
        let extra = (count + nnz + keep + 1).div_ceil(2) + nnz;
        let limit = (2 * MAX_REFINEMENT_VALUES).checked_sub(extra)?;
        let mut slots = Vec::with_capacity(count);

        for j in (keep..n).rev() {
            let neighbors = &rows[starts[j] as usize..starts[j + 1] as usize - 1];

            for (p, &i) in neighbors.iter().enumerate() {
                let start = starts[i as usize] as usize;
                let column = &rows[start..starts[i as usize + 1] as usize];

                for row in &neighbors[..=p] {
                    slots.push((start + column.binary_search(row).ok()?) as u32);
                }
            }
        }

        let mut upper = Upper::<u32>::new(keep, nnz - keep);

        for j in 0..keep {
            for &i in &rows[starts[j] as usize..starts[j + 1] as usize - 1] {
                upper.push(i as usize, 0.);
            }
            upper.diagonal(0.);
        }

        let reduced = upper.finish();
        let factor = Factorization::analyze(&reduced, limit).ok()?;
        Some((Self { reduced, slots }, factor))
    }

    pub(super) fn condense(
        &mut self,
        matrix: &mut SparseColMat<u32, f64>,
        signs: &[i8],
    ) -> Option<&SparseColMat<u32, f64>> {
        let keep = self.reduced.ncols();
        let (pattern, values) = matrix.parts_mut();
        let starts = pattern.col_ptr();
        let mut slot = 0;

        for j in (keep..signs.len()).rev() {
            let start = starts[j] as usize;
            let end = starts[j + 1] as usize - 1;
            let d = values[end];

            if !d.is_finite() || f64::from(signs[j]) * d <= PIVOT_EPSILON {
                return None;
            }

            let inv = d.recip();

            for a in start..end {
                let weight = values[a] * inv;

                for i in start..=a {
                    values[self.slots[slot] as usize] -= weight * values[i];
                    slot += 1;
                }
            }
        }

        let target = self.reduced.val_mut();
        target.copy_from_slice(&values[..target.len()]);

        Some(&self.reduced)
    }

    pub(super) fn solve(
        &self,
        matrix: &SparseColMat<u32, f64>,
        factor: &mut Factorization<u32>,
        rhs: &mut [f64],
    ) {
        let keep = self.reduced.ncols();
        let starts = matrix.col_ptr();
        let rows = matrix.row_idx();
        let values = matrix.val();

        for j in (keep..rhs.len()).rev() {
            let end = starts[j + 1] as usize - 1;
            let weight = rhs[j] / values[end];

            for i in starts[j] as usize..end {
                rhs[rows[i] as usize] -= values[i] * weight;
            }
        }

        factor.solve_in_place(&mut rhs[..keep]);

        for j in keep..rhs.len() {
            let end = starts[j + 1] as usize - 1;
            let mut value = rhs[j];

            for i in starts[j] as usize..end {
                value -= values[i] * rhs[rows[i] as usize];
            }
            rhs[j] = value / values[end];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn system(diagonal: f64) -> SparseColMat<u32, f64> {
        let mut upper = Upper::<u32>::new(6, 9);
        upper.diagonal(5.);
        upper.push(0, -0.5);
        upper.diagonal(4.);
        upper.push(0, 0.25);
        upper.push(1, -0.5);
        upper.diagonal(diagonal);
        upper.push(0, -0.125);
        upper.push(1, 0.25);
        upper.diagonal(2.);
        upper.push(0, 0.75);
        upper.push(2, 1.);
        upper.diagonal(-0.25);
        upper.push(1, -0.5);
        upper.push(3, -1.);
        upper.diagonal(-0.25);
        upper.finish()
    }

    #[test]
    fn reconstructs_all_variables_after_numeric_updates() {
        let signs = [1, 1, 1, 1, -1, -1];
        let (mut plan, mut factor) = Elimination::analyze(&system(2.), 4).unwrap();

        for diagonal in [2., 1., 5.] {
            let mut matrix = system(diagonal);
            let original = matrix.clone();
            let reduced = plan.condense(&mut matrix, &signs).unwrap();
            factor
                .refactor(reduced, Some(&signs[..reduced.ncols()]))
                .unwrap();

            for mut rhs in [[1., -2., 3., 1., 0., 0.], [0., 1., 0., -1., 2., -3.]] {
                let mut residual = rhs;
                plan.solve(&matrix, &mut factor, &mut rhs);

                for j in 0..rhs.len() {
                    for (i, &v) in original.row_idx_of_col(j).zip(original.val_of_col(j)) {
                        residual[i] -= v * rhs[j];

                        if i != j {
                            residual[j] -= v * rhs[i];
                        }
                    }
                }
                assert!(residual.iter().all(|x| x.abs() < 1e-12), "{residual:?}");
            }
        }
    }

    #[test]
    fn rejects_a_free_column_that_would_introduce_fill() {
        let mut upper = Upper::<u32>::new(4, 3);
        upper.diagonal(2.);
        upper.push(0, 1.);
        upper.diagonal(2.);
        upper.diagonal(2.);
        upper.push(1, 1.);
        upper.push(2, 1.);
        upper.diagonal(-0.25);
        assert!(Elimination::analyze(&upper.finish(), 3).is_none());
    }
}
