//! Matrix-free Schur complement for wide systems with simple lower bounds.

use super::{Csr, Inequalities};
use crate::pdlp::pcg::{Operator, Workspace};

pub(super) struct Normal {
    transpose: Csr<f64>,
    weights: Vec<f64>,
    inverse: Vec<f64>,
    diagonal: Vec<f64>,
    work: Workspace,
}

impl Normal {
    pub(super) fn new(system: &Inequalities) -> Option<Self> {
        let a = &system.matrix;
        let n = a.ncols();
        let m = a.nrows().checked_sub(n)?;

        if system.phase_one || m == 0 || n < 2 * m || system.fixed.iter().any(|&f| f) {
            return None;
        }
        // Verify [A; I] in the actual scaled inequality representation.
        for j in 0..n {
            let (cols, values) = a.row(m + j);

            if cols != [j as u32] || values != [1.] {
                return None;
            }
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

        Some(Self {
            transpose,
            weights: vec![0.; n],
            inverse: vec![0.; m],
            diagonal: vec![0.; m + n],
            work: Workspace::new(m, n),
        })
    }

    pub(super) fn prepare(&mut self, a: &Csr<f64>, upper: &super::SparseColMat<usize, f64>) {
        let n = a.ncols();
        let m = self.inverse.len();
        let diag = |j| upper.val()[upper.col_range(j).end - 1];

        for (i, d) in self.diagonal.iter_mut().enumerate() {
            *d = -diag(n + i);
        }

        for (j, w) in self.weights.iter_mut().enumerate() {
            *w = 1. / (diag(j) + 1. / self.diagonal[m + j]);
        }

        for (i, inv) in self.inverse.iter_mut().enumerate() {
            let (cols, values) = a.row(i);
            let mut d = self.diagonal[i];

            for (&j, &v) in cols.iter().zip(values) {
                d += v * v * self.weights[j as usize];
            }

            *inv = 1. / d;
        }
    }

    // Eliminate bound prices then primal variables. Solve
    // (A W Aᵀ + R) dy = -b - A W (r - B⁻¹ c), W = (P + B⁻¹)⁻¹
    // for RHS (r,b,c) and diagonal shifts (P,-R,-B).
    pub(super) fn solve(&mut self, a: &Csr<f64>, rhs: &mut [f64], tol: f64) -> Option<()> {
        let m = self.inverse.len();
        let (dx, rest) = rhs.split_at_mut(a.ncols());
        let (dy, db) = rest.split_at_mut(m);
        let (r, b) = self.diagonal.split_at(m);

        for j in 0..dx.len() {
            dx[j] -= db[j] / b[j];
            self.work.scratch[j] = self.weights[j] * dx[j];
        }
        for i in 0..m {
            self.work.residual[i] = -dy[i] - a.row_dot(i, &self.work.scratch);
        }
        let op = Operator {
            a,
            transpose: &self.transpose,
            weights: &self.weights,
            inverse: &self.inverse,
            diagonal: r,
        };

        if !self.work.solve(&op, dy, tol, 64)?.1 {
            return None;
        }
        for j in 0..dx.len() {
            dx[j] = self.weights[j] * (dx[j] + self.transpose.row_dot(j, dy));
            db[j] = -(db[j] + dx[j]) / b[j];
        }

        rhs.iter().all(|v| v.is_finite()).then_some(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::NewtonSystem;
    use super::*;
    use crate::pdlp::{Scaling, direct::interior::Mode};
    use crate::{Bounds, Problem};

    #[test]
    fn recovered_direction_satisfies_all_augmented_blocks() {
        let lp = Problem::minimize(
            vec![-3., -1., -2., -7.],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 2.),
                    (0, 1, 3.),
                    (0, 2, 1.),
                    (1, 0, -3.),
                    (1, 2, 2.),
                    (1, 3, 2.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![3., 4.]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap();
        let (scaling, _) = Scaling::new(lp.constraints(), lp.row_bounds(), lp.objective(), &[]);
        let system = Inequalities::new(&lp, Mode::Polish(&scaling)).unwrap();
        let mut step = NewtonSystem::for_trial(&system, crate::pdlp::direct::TRIAL_VALUES).unwrap();
        let mut normal = step.normal.take().unwrap();
        let upper = &mut step.upper;

        for j in 0..10 {
            let d = upper.col_range(j).end - 1;
            upper.val_mut()[d] = if j < 4 { 0.1 } else { -(j as f64) };
        }

        normal.prepare(&system.matrix, upper);

        for mut rhs in [[1., 3., -2., -5., 3., 2., 1., 0., -4., 5.], [0.; 10]] {
            let expected = rhs;
            normal.solve(&system.matrix, &mut rhs, 1e-12).unwrap();

            let mut actual = [0.; 10];

            for j in 0..10 {
                for k in upper.col_range(j) {
                    let i = upper.row_idx()[k];
                    let a = upper.val()[k];
                    actual[i] += a * rhs[j];

                    if i != j {
                        actual[j] += a * rhs[i];
                    }
                }
            }

            for (a, b) in actual.into_iter().zip(expected) {
                assert!((a - b).abs() < 1e-11, "{a} vs {b}");
            }
        }

        let mut invalid = [f64::NAN; 10];
        assert!(normal.solve(&system.matrix, &mut invalid, 1e-12).is_none());
    }
}
