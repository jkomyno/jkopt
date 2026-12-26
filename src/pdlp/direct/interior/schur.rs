//! Sparse Schur solve for diagonal primal blocks and short columns.

mod blocks;

use super::{Csr, Factorization, SparseColMat};
use faer::sparse::SymbolicSparseColMat;

pub(super) struct Schur {
    transpose: Csr<f64>,
    reduced: SparseColMat<usize, f64>,
    factor: Factorization,
    // A scheduled factor reserves only diagonal and solve scratch. Route
    // every numeric refresh through the same schedule that sized it.
    blocks: Option<blocks::Blocks>,
    weights: Vec<f64>,
    rows: Vec<(f64, f64)>,
    bounds: Vec<f64>,
    scratch: Vec<f64>,
}

impl Schur {
    pub(super) fn new(a: &Csr<f64>, limit: usize, separate: bool) -> Option<Self> {
        let n = a.ncols();
        let m = (0..a.nrows()).rfind(|&i| !matches!(a.row(i).1, [1.] | [-1.]))? + 1;

        if m >= a.nrows() || m > n {
            return None;
        }
        let end = a.row_ptr()[m] as usize;
        let transpose = Csr::from_raw_parts(
            m,
            n,
            a.row_ptr()[..=m].to_vec(),
            a.col_idx()[..end].to_vec(),
            a.values()[..end].to_vec(),
        )
        .ok()?
        .transpose();

        // Count outer products before building the pattern. Dense columns
        // make the Schur complement costlier than the augmented system.
        let mut work = 0usize;

        for j in 0..n {
            let len = transpose.row(j).0.len();
            work = work.checked_add(len.checked_mul(len + 1)? / 2)?;

            if work > 2 * limit {
                return None;
            }
        }

        // Construct just the upper triangle of A W Aᵀ + R. Mark each row
        // once per column even if it occurs in many outer products.
        let mut ptr = vec![0];

        let mut seen = vec![m; m];
        let mut indices = Vec::new();

        for i in 0..m {
            let begin = indices.len();
            indices.push(i);
            seen[i] = i;

            for &j in a.row(i).0 {
                for &row in transpose.row(j as usize).0 {
                    let k = row as usize;

                    if k >= i {
                        break;
                    }
                    if seen[k] != i {
                        seen[k] = i;
                        indices.push(k);
                    }
                }
            }
            if indices.len() > limit {
                return None;
            }
            indices[begin..].sort_unstable();
            ptr.push(indices.len());
        }
        let values = vec![0.; indices.len()];
        let pattern = SymbolicSparseColMat::new_checked(m, m, ptr, None, indices);
        let reduced = SparseColMat::new(pattern, values);
        let (factor, blocks) = if separate && let Some(order) = super::separator::order(&reduced) {
            let mut inv = vec![0; m];

            for (i, &j) in order.iter().enumerate() {
                inv[j] = i;
            }
            let perm = faer::perm::PermRef::new_checked(&order, &inv, m);
            let symbolic = Factorization::symbolic(
                &reduced,
                limit,
                faer::sparse::linalg::cholesky::SymmetricOrdering::Custom(perm),
            )
            .ok()?;
            blocks::Blocks::allocate(symbolic, &reduced)
        } else {
            (Factorization::analyze(&reduced, limit).ok()?, None)
        };

        Some(Self {
            transpose,
            reduced,
            factor,
            blocks,
            weights: vec![0.; n],
            rows: vec![(0., 0.); m],
            bounds: vec![0.; a.nrows() - m],
            scratch: vec![0.; n],
        })
    }

    pub(super) fn prepare(&mut self, a: &Csr<f64>, upper: &SparseColMat<usize, f64>) -> Option<()> {
        let n = a.ncols();
        let m = self.reduced.nrows();
        let diag = |j| upper.val()[upper.col_range(j).end - 1];

        for (j, weight) in self.weights.iter_mut().enumerate() {
            *weight = diag(j);
        }

        for (i, b) in self.bounds.iter_mut().enumerate() {
            *b = -diag(n + m + i);

            if *b <= 0. || !b.is_finite() {
                return None;
            }
            self.weights[a.row(m + i).0[0] as usize] += 1. / *b;
        }

        for v in &mut self.weights {
            *v = v.recip();

            if *v <= 0. || !v.is_finite() {
                return None;
            }
        }
        self.scratch[..m].fill(0.);

        for i in 0..m {
            self.rows[i].0 = -diag(n + i);
            self.scratch[i] = self.rows[i].0;
            let (cols, values) = a.row(i);

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;
                let scaled = v * self.weights[j];
                let (rows, coeffs) = self.transpose.row(j);

                for (&k, &other) in rows.iter().zip(coeffs) {
                    let k = k as usize;

                    if k > i {
                        break;
                    }
                    self.scratch[k] += scaled * other;
                }
            }

            for k in self.reduced.col_range(i) {
                let row = self.reduced.row_idx()[k];
                self.reduced.val_mut()[k] = self.scratch[row];
                self.scratch[row] = 0.;
            }
        }

        match &mut self.blocks {
            Some(blocks) => blocks.refactor(&mut self.factor, &self.reduced),
            None => self.factor.refactor(&self.reduced, None).ok(),
        }
    }

    // With diagonal primal, row and bound blocks P, -R and -B and
    // signed unit rows U, eliminate bound prices and primal variables.
    // W = (P + Uᵀ B⁻¹ U)⁻¹, t = r - Uᵀ B⁻¹ c for RHS (r,b,c).
    // (A W Aᵀ + R) dy = -b - A W t, dx = W (t + Aᵀ dy).
    pub(super) fn solve(&mut self, a: &Csr<f64>, rhs: &mut [f64]) -> Option<()> {
        let m = self.reduced.nrows();
        let (dx, rest) = rhs.split_at_mut(a.ncols());
        let (dy, db) = rest.split_at_mut(m);

        for (i, &v) in db.iter().enumerate() {
            let (cols, values) = a.row(m + i);
            dx[cols[0] as usize] -= values[0] * v / self.bounds[i];
        }
        for j in 0..dx.len() {
            self.scratch[j] = self.weights[j] * dx[j];
        }
        for i in 0..m {
            self.rows[i].1 = dy[i];
            dy[i] = -dy[i] - a.row_dot(i, &self.scratch);
        }
        self.factor.solve_in_place(dy);

        for j in 0..dx.len() {
            dx[j] = self.weights[j] * (dx[j] + self.transpose.row_dot(j, dy));
        }

        // Normal equations can lose accuracy before producing NaNs.
        // Test the recovered row equations against their original RHS.
        // A rejected direction is retried on the full augmented system.
        for (i, (&(r, b), &price)) in self.rows.iter().zip(dy.iter()).enumerate() {
            let activity = a.row_dot(i, dx);
            let residual = activity + r * price + b;
            let scale = 1. + activity.abs() + (r * price).abs() + b.abs();

            if !residual.is_finite() || residual.abs() > 1e-6 * scale {
                return None;
            }
        }

        for (i, v) in db.iter_mut().enumerate() {
            *v = -(*v + a.row_dot(m + i, dx)) / self.bounds[i];
        }

        rhs.iter().all(|v| v.is_finite()).then_some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::sparse::Triplet;

    #[test]
    fn only_diagonal_curvature_allows_primal_elimination() {
        use super::super::{Inequalities, NewtonSystem};

        let n = 2048;
        let entries = (0..n).flat_map(|j| [(0, j, 1.), (j + 1, j, 1.)]);
        let mut system = Inequalities {
            matrix: Csr::from_triplets(n + 1, n, entries).unwrap(),
            bounds: vec![0.; n + 1],
            hessian: None,
            prices: (0..=n).map(|i| (i, 1.)).collect(),
            fixed: vec![false; n + 1],
            phase_one: false,
        };

        for coupled in [false, true] {
            let mut q: Vec<_> = (0..n).map(|j| (j, j, 2.)).collect();

            if coupled {
                q.extend([(0, 1, 0.5), (1, 0, 0.5)]);
            }
            system.hessian = Some(Csr::from_triplets(n, n, q).unwrap());
            let mut trial =
                NewtonSystem::for_trial(&system, super::super::super::TRIAL_VALUES).unwrap();
            assert_eq!(trial.reduced.is_some(), !coupled);
            assert_eq!(trial.factor.is_some(), coupled);

            if let Some((step, _)) = &mut trial.reduced {
                // Invalidate only the reduced equations. The original matrix
                // must still give a usable direction on the same step.
                step.transpose.scale(&vec![f64::NAN; n], &[1.]);
                let mut state = system.warm_start(vec![0.1; n], &vec![0.5; n + 1], 0.1);
                trial.step(&mut state, &vec![1.; n]).unwrap();
                assert!(trial.reduced.is_none());
                assert!(trial.factor.is_some());
            }
        }
    }

    #[test]
    fn dissection_solves_a_grid_in_original_coordinates() {
        let n = 32 * 32;
        let mut rows = Vec::new();

        for i in 0..n {
            rows.push((i, i, 2.));

            if i % 32 != 0 {
                rows.push((i, i - 1, -0.5));
            }
            if i >= 32 {
                rows.push((i, i - 32, -0.5));
            }
            rows.push((n + i, i, 1.));
        }
        let a = Csr::from_triplets(2 * n, n, rows).unwrap();
        let mut step = Schur::new(&a, n * n, true).unwrap();
        assert!(super::super::separator::order(&step.reduced).is_some());
        let diag = (0..3 * n)
            .map(|i| Triplet::new(i, i, if i < n { 1. } else { -1. }))
            .collect::<Vec<_>>();
        let upper = SparseColMat::try_new_from_triplets(3 * n, 3 * n, &diag).unwrap();
        step.prepare(&a, &upper).unwrap();
        // Multiply a known vector by [I -Aᵀ; -A -I].
        let expected: Vec<_> = (0..3 * n).map(|i| (i % 11) as f64 - 5.).collect();
        let mut rhs = expected.clone();

        for i in 0..2 * n {
            let (cols, values) = a.row(i);
            rhs[n + i] = -expected[n + i];

            for (&j, &v) in cols.iter().zip(values) {
                rhs[n + i] -= v * expected[j as usize];
                rhs[j as usize] -= v * expected[n + i];
            }
        }
        step.solve(&a, &mut rhs).unwrap();

        for (actual, expected) in rhs.into_iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-10);
        }
    }

    #[test]
    fn upper_and_lower_bounds_recover_the_augmented_direction() {
        // One column has two signed bound rows, the other is free.
        let a = Csr::from_triplets(
            4,
            2,
            [(0, 0, 2.), (0, 1, -3.), (1, 0, 4.), (2, 0, 1.), (3, 0, -1.)],
        )
        .unwrap();
        let mut step = Schur::new(&a, 100, false).unwrap();

        for diagonal in [
            [1., 2., -1., -2., -3., -4.],
            [3., 0.1, -0.2, -1., -0.1, -3.],
        ] {
            let mut entries: Vec<_> = diagonal
                .iter()
                .enumerate()
                .map(|(i, &d)| Triplet::new(i, i, d))
                .collect();

            for i in 0..4 {
                let (cols, values) = a.row(i);

                for (&j, &v) in cols.iter().zip(values) {
                    entries.push(Triplet::new(j as usize, i + 2, -v));
                }
            }

            let upper = SparseColMat::try_new_from_triplets(6, 6, &entries).unwrap();
            step.prepare(&a, &upper).unwrap();

            let mut reference = Factorization::factor(6, &entries).unwrap();

            for mut rhs in [[1., 2., 3., 4., 5., 6.], [-2., 1., 1., 0., -3., 1.]] {
                let mut expected = rhs;
                reference.solve_in_place(&mut expected);
                step.solve(&a, &mut rhs).unwrap();

                for (actual, expected) in rhs.into_iter().zip(expected) {
                    assert!((actual - expected).abs() < 1e-10);
                }
            }
        }
    }
}
