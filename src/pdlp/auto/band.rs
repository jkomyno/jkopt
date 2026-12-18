//! Active-set trial for two-sided observations with local coupling.
//! Both the Hessian and each row outer product must fit four diagonals.

use super::{Instant, Point, Problem, Settings, kkt};
use crate::Csr;

struct Band {
    // Row j stores the lower triangle at columns j, j-1, j-2, j-3.
    rows: Vec<[f64; 4]>,
    inverse: Vec<f64>,
}

impl Band {
    fn allocate(q: &Csr<f64>, a: &Csr<f64>) -> Option<Self> {
        let n = a.ncols();

        if n < 4 || q.nnz() <= n {
            return None;
        }

        for j in 0..n {
            if q.row(j).0.iter().any(|&i| j.abs_diff(i as usize) > 3) {
                return None;
            }
        }

        for i in 0..a.nrows() {
            let cols = a.row(i).0;

            if cols.last()? - cols.first()? > 3 {
                return None;
            }
        }

        Some(Self {
            rows: vec![[0.; 4]; n],
            inverse: vec![0.; a.nrows()],
        })
    }

    fn factor(&mut self, a: &Csr<f64>) -> Option<()> {
        let n = a.ncols();

        for (i, d) in self.inverse.iter().enumerate() {
            if *d == 0. {
                continue;
            }

            let (cols, values) = a.row(i);

            for (k, &j) in cols.iter().enumerate() {
                let v = values[k] * *d;
                let row = &mut self.rows[j as usize];

                for h in 0..=k {
                    row[(j - cols[h]) as usize] += v * values[h];
                }
            }
        }

        // LDLᵀ without pivoting. Store reciprocal pivots on the diagonal.
        for j in 0..n {
            let pivot = self.rows[j][0];

            if !pivot.is_normal() || pivot <= 0. {
                return None;
            }
            let inv = pivot.recip();
            self.rows[j][0] = inv;

            for k in j + 1..(j + 4).min(n) {
                let col = self.rows[k][k - j];
                self.rows[k][k - j] = col * inv;

                for h in j + 1..=k {
                    self.rows[k][k - h] -= col * self.rows[h][h - j];
                }
            }
        }
        Some(())
    }

    fn solve(&self, a: &Csr<f64>, rhs: &mut [f64]) -> Option<()> {
        let (x, y) = rhs.split_at_mut(self.rows.len());

        for (i, &v) in y.iter().enumerate() {
            let (cols, values) = a.row(i);
            let scaled = v * self.inverse[i];

            for (&j, &value) in cols.iter().zip(values) {
                x[j as usize] -= scaled * value;
            }
        }
        for (i, row) in self.rows.iter().enumerate() {
            for k in 1..=i.min(3) {
                x[i] -= row[k] * x[i - k];
            }
        }

        for (value, row) in x.iter_mut().zip(&self.rows) {
            *value *= row[0];
        }
        for (i, row) in self.rows.iter().enumerate().rev() {
            for k in 1..=i.min(3) {
                x[i - k] -= row[k] * x[i];
            }
        }

        for (i, v) in y.iter_mut().enumerate() {
            *v = -(*v + a.row_dot(i, x)) * self.inverse[i];
        }

        rhs.iter().all(|v| v.is_finite()).then_some(())
    }
}

// Fit the midpoints of a narrow band of two-sided observations,
// then choose the binding sides from the implied signed prices.
pub(super) fn fit(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let bounds = p.row_bounds();

    if m < n / 2
        || m > 2 * n
        || !bounds
            .lower()
            .iter()
            .zip(bounds.upper())
            .all(|(&l, &u)| l.is_finite() && u.is_finite() && l < u)
        || p.var_bounds()
            .lower()
            .iter()
            .chain(p.var_bounds().upper())
            .any(|v| v.is_finite())
    {
        return None;
    }
    let q = p.quadratic()?;
    let a = p.constraints();
    let sign = p.sense().sign();
    let mut band = Band::allocate(q, a)?;

    let mut base = vec![[0.; 4]; n];
    let mut peak = 0.0_f64;

    for (j, row) in base.iter_mut().enumerate() {
        let (cols, vals) = q.row(j);

        for (&i, &v) in cols.iter().zip(vals) {
            if i as usize <= j {
                row[j - i as usize] = v * sign;
            }
        }
        peak = peak.max(row[0]);
    }

    let mut rhs = vec![0.; n + m];
    let mut scratch = kkt::Products::default();
    // Scale penalties to the row norm. A smaller price weight in the
    // side test lets a previously active row leave the working set.
    let scales: Vec<_> = (0..m)
        .map(|i| peak / a.row(i).1.iter().map(|v| v * v).sum::<f64>())
        .collect();

    if !scales
        .iter()
        .all(|v| v.is_normal() && (1e4 * v).is_finite())
    {
        return None;
    }

    for step in 0..12 {
        if *used >= settings.iteration_limit / 4
            || settings.expired(start)
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t / 4)
        {
            return None;
        }

        *used += 1;
        settings.report(*used);

        let (x, y) = rhs.split_at_mut(n);

        for i in 0..m {
            let lo = bounds.lower()[i];
            let hi = bounds.upper()[i];
            let scale = scales[i];
            let activity = a.row_dot(i, x);
            let projected = activity - y[i] / (10. * scale);
            let target = if step == 0 {
                lo.midpoint(hi)
            } else if projected < lo {
                lo
            } else if projected > hi {
                hi
            } else {
                band.inverse[i] = 0.;
                y[i] = 0.;
                continue;
            };

            // Solve (H + Aᵀ D A)x = -c + Aᵀ(y + D target)
            // on the selected rows, then y += D(target - Ax).
            let penalty = 1e4 * scale;
            band.inverse[i] = penalty;
            y[i] = -target - y[i] / penalty;
        }

        for (r, c) in x.iter_mut().zip(p.objective()) {
            *r = -sign * c;
        }

        band.rows.copy_from_slice(&base);
        band.factor(a)?;
        band.solve(a, &mut rhs)?;
        let (x, y) = rhs.split_at(n);

        let error = kkt::evaluate(p, x, y, &mut scratch).worst();

        if error <= settings.tolerance {
            return Some(Point {
                x: x.to_vec(),
                y: y.to_vec(),
            });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::direct::Factorization;
    use faer::sparse::Triplet;

    #[test]
    fn fit_recovers_both_sides_and_rejects_wide_coupling() {
        use crate::Bounds;
        let n = 32;
        let mut p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
            Bounds::new(
                (0..n).map(|i| if i % 2 == 0 { 1. } else { -2. }).collect(),
                (0..n).map(|i| if i % 2 == 0 { 2. } else { -1. }).collect(),
            )
            .unwrap(),
            Bounds::free(n),
        )
        .unwrap();

        let diagonal = || (0..n).map(|i| (i, i, 2.));
        let links = (0..n - 1).flat_map(|i| [(i, i + 1, -0.5), (i + 1, i, -0.5)]);
        p.set_quadratic(Csr::from_triplets(n, n, diagonal().chain(links)).unwrap())
            .unwrap();

        let mut steps = 0;
        let point = fit(&p, &Settings::default(), Instant::now(), &mut steps).unwrap();

        for (i, &x) in point.x.iter().enumerate() {
            let expected = if i % 2 == 0 { 1. } else { -1. };
            assert!((x - expected).abs() < 1e-5);
            assert!(point.y[i] * expected > 2.);
        }

        let distant = diagonal().chain([(0, 4, 0.5), (4, 0, 0.5)]);
        p.set_quadratic(Csr::from_triplets(n, n, distant).unwrap())
            .unwrap();

        let before = steps;
        assert!(fit(&p, &Settings::default(), Instant::now(), &mut steps).is_none());
        assert_eq!(steps, before);

        let limited = Settings {
            iteration_limit: 4,
            ..Settings::default()
        };

        p.set_quadratic(
            Csr::from_triplets(n, n, diagonal().chain([(0, 1, 0.5), (1, 0, 0.5)])).unwrap(),
        )
        .unwrap();

        let mut spent = 0;
        assert!(fit(&p, &limited, Instant::now(), &mut spent).is_none());
        assert_eq!(spent, 1);
    }

    #[test]
    fn band_recovery_matches_augmented_system() {
        let a = Csr::from_triplets(
            2,
            5,
            [
                (0, 0, 1.),
                (0, 1, -2.),
                (0, 3, 1.),
                (1, 2, -1.),
                (1, 4, 0.5),
            ],
        )
        .unwrap();

        let mut entries: Vec<_> = (0..5).map(|i| Triplet::new(i, i, 4.)).collect();
        entries.extend([
            Triplet::new(0, 3, 0.5),
            Triplet::new(1, 2, -1.),
            Triplet::new(2, 4, 0.75),
        ]);

        for i in 0..2 {
            let (cols, vals) = a.row(i);

            for (&j, &v) in cols.iter().zip(vals) {
                entries.push(Triplet::new(j as usize, 5 + i, -v));
            }
            entries.push(Triplet::new(5 + i, 5 + i, -0.05 * (i + 1) as f64));
        }

        let mut band = Band {
            rows: vec![[0.; 4]; 5],
            inverse: vec![0.; 2],
        };

        for row in &mut band.rows {
            row[0] = 4.;
        }
        band.rows[3][3] = 0.5;
        band.rows[2][1] = -1.;
        band.rows[4][2] = 0.75;
        band.inverse.copy_from_slice(&[20., 10.]);
        band.factor(&a).unwrap();

        let mut reference = Factorization::factor(7, &entries).unwrap();
        let mut v = [2., -3., 5., 1., -2., 1., 4.];
        let mut expected = v;
        reference.solve_in_place(&mut expected);
        band.solve(&a, &mut v).unwrap();

        for (x, y) in v.into_iter().zip(expected) {
            assert!((x - y).abs() < 1e-10, "{x} {y}");
        }
    }
}
