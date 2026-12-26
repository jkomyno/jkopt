//! Reuse the rows of a simplicial LDLᵀ factor during Newton steps.
//! Only the diagonal and the cone scaling blocks change between steps.

use super::super::{PIVOT_DELTA, PIVOT_EPSILON};
use super::{Factorization, SparseColMat};
use faer::sparse::linalg::cholesky::SymbolicCholeskyRaw;

#[derive(Clone, Default)]
struct Entry {
    column: u32,
    slot: u32,
    input: f64,
}

#[derive(Clone, Default)]
struct Row {
    end: u32,
    diagonal: u32,
}

pub(in crate::pdlp::direct) struct Pattern {
    plan: Vec<Row>,
    entries: Vec<Entry>,
    updates: Vec<(u32, u32)>,
}

impl Pattern {
    pub(super) fn new(
        factor: &Factorization,
        matrix: &SparseColMat<usize, f64>,
        spare: usize,
    ) -> Option<Self> {
        if factor.values.len() > 262_144 {
            return None;
        }
        Self::build(factor, matrix, spare, matrix.ncols())
    }

    pub(in crate::pdlp::direct) fn for_cones(
        factor: &Factorization<u32>,
        matrix: &SparseColMat<u32, f64>,
        primal: usize,
    ) -> Option<Self> {
        let spare = super::super::MAX_REFINEMENT_VALUES.checked_sub(factor.values.len())?;
        Self::build(factor, matrix, spare, primal)
    }

    fn build<I: faer::Index>(
        factor: &Factorization<I>,
        matrix: &SparseColMat<I, f64>,
        spare: usize,
        primal: usize,
    ) -> Option<Self> {
        let SymbolicCholeskyRaw::Simplicial(l) = factor.symbolic.raw() else {
            return None;
        };

        let n = matrix.ncols();
        let fill = factor.values.len();

        // Bound extra storage for the transpose. Dense fronts use faer.
        // Each off-diagonal entry costs two f64 slots and each row one.
        // The fill cap also bounds all factor offsets well below u32::MAX.
        if fill > 16 * n || spare < 2 * fill - n {
            return None;
        }

        // Every upper-triangular dual entry above the diagonal belongs
        // to a cone scaling block. Each changing value needs two u32 slots.
        let changes = if primal == n {
            0
        } else {
            matrix
                .row_idx()
                .iter()
                .filter(|&&i| i.zx() >= primal)
                .count()
                - (n - primal)
        };

        if changes > spare - (2 * fill - n) {
            return None;
        }

        let (_, inverse) = factor.symbolic.perm()?.arrays();
        let rows = l.row_idx();
        let ptr = l.col_ptr();

        let mut plan = vec![Row::default(); n];

        for j in 0..n {
            for &r in &rows[ptr[j].zx() + 1..ptr[j + 1].zx()] {
                plan[r.zx()].end += 1;
            }
        }

        // Turn counts into write cursors. Inserting in elimination order
        // leaves sorted predecessors and the exclusive end of every row.
        let mut total = 0;

        for row in &mut plan {
            let count = row.end;
            row.end = total;
            total += count;
        }

        let mut entries = vec![Entry::default(); fill - n];

        for j in 0..n {
            for (slot, &i) in rows
                .iter()
                .enumerate()
                .take(ptr[j + 1].zx())
                .skip(ptr[j].zx() + 1)
            {
                let row = &mut plan[i.zx()];
                entries[row.end as usize] = Entry {
                    column: j as u32,
                    slot: slot as u32,
                    input: 0.,
                };

                row.end += 1;
            }
        }

        // Assemble constant inputs in factor order. Fill entries start at zero.
        let mut updates = Vec::with_capacity(changes);

        for (j, &b) in inverse.iter().enumerate() {
            let b = b.zx();
            let column = matrix.col_range(j);
            plan[b].diagonal = u32::try_from(column.end - 1).ok()?;

            for k in column {
                let original = matrix.row_idx()[k].zx();
                let a = inverse[original].zx();

                if a != b {
                    // The larger of two distinct indices is at least one.
                    let i = a.max(b);
                    let row = &mut entries[plan[i - 1].end as usize..plan[i].end as usize];
                    let pos = row
                        .binary_search_by_key(&(a.min(b) as u32), |e| e.column)
                        .ok()?;
                    row[pos].input += matrix.val()[k];

                    if original >= primal {
                        updates.push((plan[i - 1].end + pos as u32, k as u32));
                    }
                }
            }
        }

        Some(Self {
            plan,
            entries,
            updates,
        })
    }

    pub(super) fn factor(
        &self,
        factor: &mut Factorization,
        matrix: &SparseColMat<usize, f64>,
        primal: usize,
        x: &mut [f64],
    ) -> Option<()> {
        self.refactor(factor, matrix, |j| if j < primal { 1. } else { -1. }, x)
    }

    pub(in crate::pdlp::direct) fn factor_cones(
        &mut self,
        factor: &mut Factorization<u32>,
        matrix: &SparseColMat<u32, f64>,
        signs: &[i8],
        x: &mut [f64],
    ) -> Option<()> {
        for &(dst, src) in &self.updates {
            self.entries[dst as usize].input = matrix.val()[src as usize];
        }

        self.refactor(factor, matrix, |j| f64::from(signs[j]), x)
    }

    fn refactor<I: faer::Index>(
        &self,
        factor: &mut Factorization<I>,
        matrix: &SparseColMat<I, f64>,
        sign: impl Fn(usize) -> f64,
        x: &mut [f64],
    ) -> Option<()> {
        let SymbolicCholeskyRaw::Simplicial(l) = factor.symbolic.raw() else {
            return None;
        };

        let (order, _) = factor.symbolic.perm()?.arrays();
        let ptr = l.col_ptr();
        let rows = l.row_idx();
        let values = &mut factor.values;

        debug_assert_eq!(x.len(), order.len());

        let mut begin = 0;

        for (i, (&original, info)) in order.iter().zip(&self.plan).enumerate() {
            let mut d = matrix.val()[info.diagonal as usize];
            let row = &self.entries[begin..info.end as usize];
            begin = info.end as usize;

            for e in row {
                x[e.column as usize] = e.input;
            }
            for e in row {
                let j = e.column as usize;
                let slot = e.slot as usize;
                let weighted = x[j];
                let coefficient = weighted * values[ptr[j].zx()].recip();

                let start = ptr[j].zx() + 1;

                for (&row, &v) in rows[start..slot].iter().zip(&values[start..slot]) {
                    x[row.zx()] -= v * weighted;
                }

                d -= coefficient * weighted;
                values[slot] = coefficient;
            }
            if !d.is_finite() {
                return None;
            }

            // Same signed pivot policy as Factorization::refactor.
            let sign = sign(original.zx());
            values[ptr[i].zx()] = if sign * d <= PIVOT_EPSILON {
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
        assert!(Pattern::new(&factor, &a, 31).is_none());
        let plan = Pattern::new(&factor, &a, 32).unwrap();
        plan.factor(&mut factor, &a, 16, &mut [f64::NAN; 32])
            .unwrap();

        let mut x = [PIVOT_DELTA; 32];
        factor.solve_in_place(&mut x);

        for (i, v) in x.into_iter().enumerate() {
            let expected = if i < 16 { 1. } else { -1. };
            assert!((v - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn changing_cone_blocks_solve_the_original_signed_system() {
        let mut upper = Upper::<u32>::new(6, 8);

        for _ in 0..3 {
            upper.diagonal(-0.25);
        }
        upper.push(0, 1.);
        upper.diagonal(2.);
        upper.push(1, -2.);
        upper.push(3, 0.);
        upper.diagonal(3.);
        upper.push(0, 0.5);
        upper.push(2, 1.);
        upper.push(3, 0.);
        upper.push(4, 0.);
        upper.diagonal(1.);

        let mut a = upper.finish();
        let mut factor = Factorization::analyze(&a, usize::MAX).unwrap();
        let mut plan = Pattern::for_cones(&factor, &a, 3).unwrap();
        let signs = [-1, -1, -1, 1, 1, 1];
        let expected = [1., -2., 3., 1., 0.25, -0.5];

        for shift in [0., 0.5, -0.75, 0.] {
            let b = a.col_range(4).end;
            let c = a.col_range(5).end;
            a.val_mut()[b - 2] = shift;
            a.val_mut()[c - 3] = shift * 0.5;
            a.val_mut()[c - 2] = -shift;
            a.val_mut()[c - 1] = 1. + shift * shift;

            let mut rhs = [0.; 6];

            for j in 0..6 {
                for k in a.col_range(j) {
                    let i = a.row_idx()[k] as usize;
                    rhs[i] += a.val()[k] * expected[j];

                    if i != j {
                        rhs[j] += a.val()[k] * expected[i];
                    }
                }
            }

            plan.factor_cones(&mut factor, &a, &signs, &mut [f64::NAN; 6])
                .unwrap();
            factor.solve_in_place(&mut rhs);

            for (x, y) in rhs.into_iter().zip(expected) {
                assert!(
                    (x - y).abs() < 1e-12,
                    "shift {shift}, got {x}, expected {y}"
                );
            }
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
        let storage = 2 * factor.values.len() - a.ncols();
        assert!(Pattern::new(&factor, &a, storage - 1).is_none());
        let plan = Pattern::new(&factor, &a, storage).unwrap();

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
            let mut work = vec![f64::NAN; 2 * n];
            plan.factor(&mut factor, &a, n, &mut work).unwrap();
            assert!(factor.values.iter().all(|v| v.is_finite()));
            factor.solve_in_place(&mut result);

            for (x, y) in reference.into_iter().zip(result) {
                assert!((x - y).abs() <= 1e-9 * (1. + x.abs()), "{x} {y}");
            }
        }
    }
}
