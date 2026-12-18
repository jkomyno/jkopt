//! Reuse the rows of a simplicial LDLᵀ factor during Newton steps.
//! The ordering, elimination pattern and off-diagonal inputs never change.

use super::super::{PIVOT_DELTA, PIVOT_EPSILON};
use super::{Factorization, SparseColMat};
use faer::sparse::linalg::cholesky::SymbolicCholeskyRaw;

#[derive(Clone, Default)]
struct Entry {
    column: u32,
    slot: u32,
    input: f64,
}

pub(super) struct Pattern {
    starts: Vec<usize>,
    entries: Vec<Entry>,
    scratch: Vec<f64>,
}

impl Pattern {
    pub(super) fn new(
        factor: &Factorization,
        matrix: &SparseColMat<usize, f64>,
        spare: usize,
    ) -> Option<Self> {
        let SymbolicCholeskyRaw::Simplicial(l) = factor.symbolic.raw() else {
            return None;
        };

        let n = matrix.ncols();
        let fill = factor.values.len();

        // Bound extra storage for the transpose. Dense fronts use faer.
        // Each off-diagonal entry costs two f64 slots. Row offsets and
        // scratch together cost at most 2n + 1 slots on 64-bit targets.
        if fill > 262_144 || fill > 16 * n || spare < 2 * fill + 1 {
            return None;
        }

        let (_, inverse) = factor.symbolic.perm()?.arrays();
        let rows = l.row_idx();
        let ptr = l.col_ptr();

        let mut starts = vec![0; n + 1];

        for j in 0..n {
            for &i in &rows[ptr[j] + 1..ptr[j + 1]] {
                starts[i + 1] += 1;
            }
        }
        for j in 0..n {
            starts[j + 1] += starts[j];
        }

        // A row needs its predecessors in increasing elimination order.
        let mut next = starts[..n].to_vec();

        let mut entries = vec![Entry::default(); fill - n];

        for j in 0..n {
            for (slot, &i) in rows.iter().enumerate().take(ptr[j + 1]).skip(ptr[j] + 1) {
                entries[next[i]] = Entry {
                    column: j as u32,
                    slot: slot as u32,
                    input: 0.,
                };

                next[i] += 1;
            }
        }

        drop(next);

        // Assemble constant inputs in factor order. Fill entries start at zero.
        for (j, &b) in inverse.iter().enumerate() {
            for k in matrix.col_range(j) {
                let a = inverse[matrix.row_idx()[k]];

                if a != b {
                    let i = a.max(b);
                    let row = &mut entries[starts[i]..starts[i + 1]];
                    let pos = row
                        .binary_search_by_key(&(a.min(b) as u32), |e| e.column)
                        .ok()?;
                    row[pos].input += matrix.val()[k];
                }
            }
        }

        Some(Self {
            starts,
            entries,
            scratch: vec![0.; n],
        })
    }

    pub(super) fn factor(
        &mut self,
        factor: &mut Factorization,
        matrix: &SparseColMat<usize, f64>,
        primal: usize,
    ) -> Option<()> {
        let SymbolicCholeskyRaw::Simplicial(l) = factor.symbolic.raw() else {
            return None;
        };

        let (order, _) = factor.symbolic.perm()?.arrays();
        let ptr = l.col_ptr();
        let rows = l.row_idx();
        let values = &mut factor.values;
        let x = &mut self.scratch;

        for (i, &original) in order.iter().enumerate() {
            let mut d = matrix.val()[matrix.col_range(original).end - 1];
            let row = &self.entries[self.starts[i]..self.starts[i + 1]];

            for e in row {
                x[e.column as usize] = e.input;
            }
            for e in row {
                let j = e.column as usize;
                let slot = e.slot as usize;
                let weighted = x[j];
                let coefficient = weighted * values[ptr[j]].recip();

                let start = ptr[j] + 1;

                for (&row, &v) in rows[start..slot].iter().zip(&values[start..slot]) {
                    x[row] -= v * weighted;
                }

                d -= coefficient * weighted;
                values[slot] = coefficient;
            }
            if !d.is_finite() {
                return None;
            }

            // Same signed pivot policy as Factorization::refactor.
            let sign = if original < primal { 1. } else { -1. };
            values[ptr[i]] = if sign * d <= PIVOT_EPSILON {
                sign * PIVOT_DELTA
            } else {
                d
            };
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::direct::Upper;

    #[test]
    fn small_pivots_preserve_primal_and_dual_signs() {
        let mut upper = Upper::new(32, 0);

        for _ in 0..32 {
            upper.diagonal(0.);
        }
        let a = upper.finish();
        let mut factor = Factorization::analyze(&a, usize::MAX).unwrap();
        let mut plan = Pattern::new(&factor, &a, 65).unwrap();
        plan.factor(&mut factor, &a, 16).unwrap();

        let mut x = [PIVOT_DELTA; 32];
        factor.solve_in_place(&mut x);

        for (i, v) in x.into_iter().enumerate() {
            let expected = if i < 16 { 1. } else { -1. };
            assert!((v - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn changing_diagonals_match_full_refactor() {
        let n = 120;
        let mut upper = Upper::new(2 * n, 4 * n);

        for j in 0..n {
            if j > 0 {
                upper.push(j - 1, -0.5);
            }
            upper.diagonal(2.);
        }
        for j in 0..n {
            upper.push(j, 1.);

            if j + 3 < n {
                upper.push(j + 3, -0.25);
            }
            upper.diagonal(-1.);
        }
        let mut a = upper.finish();
        let mut factor = Factorization::analyze(&a, usize::MAX).unwrap();
        let storage = 2 * factor.values.len() + 1;
        assert!(Pattern::new(&factor, &a, storage - 1).is_none());
        let mut plan = Pattern::new(&factor, &a, storage).unwrap();

        let mut signs = vec![1; 2 * n];
        signs[n..].fill(-1);

        for shift in [1e-8_f64, 0.1, 1., 1e5] {
            for j in 0..n {
                let k = a.col_range(j).end - 1;
                a.val_mut()[k] = 2. + shift.min(1.) * (j % 3) as f64;
            }

            for j in n..2 * n {
                let k = a.col_range(j).end - 1;
                a.val_mut()[k] = -shift * (1 + j % 5) as f64;
            }

            let mut reference: Vec<_> = (0..2 * n).map(|i| (i % 7) as f64 - 2.).collect();
            let mut result = reference.clone();

            factor.refactor(&a, Some(&signs)).unwrap();
            factor.solve_in_place(&mut reference);
            factor.values.fill(f64::NAN);
            plan.scratch.fill(f64::NAN);
            plan.factor(&mut factor, &a, n).unwrap();
            assert!(factor.values.iter().all(|v| v.is_finite()));
            factor.solve_in_place(&mut result);

            for (x, y) in reference.into_iter().zip(result) {
                assert!((x - y).abs() <= 1e-9 * (1. + x.abs()), "{x} {y}");
            }
        }
    }
}
