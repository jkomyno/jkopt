//! Dual active-set trial for tall or compact dense convex QPs.
//!
//! With signed Hessian H = LLᵀ, z = Lᵀx turns the objective into
//! squared distance from -L⁻¹c. Only transform normals entering the
//! working set. All feasibility scans stay in the original coordinates.

use super::{Instant, Problem, Settings, box_bounds};
use crate::pdlp::Point;

pub(in crate::pdlp) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    // A single equality adds at most one row normal to the active
    // bounds. Keep the smaller workspace limit for general row sets.
    let budget_row = p.num_rows() == 1 && p.row_bounds().lower() == p.row_bounds().upper();
    let limit = if budget_row { 128 } else { 64 };
    (1..=limit).contains(&n)
        && p.constraints().nnz() <= 1 << 20
        && ((p.num_rows() >= 8 * n && p.constraints().nnz() / p.num_rows() >= n.div_ceil(2))
            || (n > 8
                && p.num_rows() <= 8 * n
                && p.quadratic().is_some_and(|q| q.nnz() * 2 >= n * n)))
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    // Preserve the scalar order on small projections. Long normals
    // and Cholesky rows benefit from independent partial sums.
    if x.len() <= 64 {
        return x.iter().zip(y).map(|(a, b)| a * b).sum();
    }
    let (a, tail) = x.as_chunks::<8>();
    let (b, rest) = y.as_chunks::<8>();
    let mut lanes = [0.; 8];

    for (xs, ys) in a.iter().zip(b) {
        for k in 0..8 {
            lanes[k] += xs[k] * ys[k];
        }
    }

    lanes.into_iter().sum::<f64>() + tail.iter().zip(rest).map(|(x, y)| x * y).sum::<f64>()
}

fn subtract(x: &mut [f64], factor: f64, y: &[f64]) {
    for (a, b) in x.iter_mut().zip(y) {
        *a -= factor * b;
    }
}

struct Metric(Vec<Vec<f64>>);

impl Metric {
    fn new(p: &Problem) -> Option<Self> {
        // A semidefinite Hessian can still give a useful working set.
        // Shift only the trial metric. Auto checks the unshifted KKT
        // conditions before it can return any candidate as optimal.
        Self::factor(p, 0.).or_else(|| {
            let q = p.quadratic()?;
            let scale = (0..q.nrows())
                .flat_map(|i| q.row(i).1)
                .fold(0.0_f64, |a, v| a.max(v.abs()));
            Self::factor(p, scale * 1e-10)
        })
    }

    fn factor(p: &Problem, shift: f64) -> Option<Self> {
        let q = p.quadratic()?;
        let mut rows = Vec::<Vec<f64>>::new();

        for i in 0..q.nrows() {
            let mut row = vec![0.; i + 1];
            let (cols, values) = q.row(i);

            for (&j, &value) in cols.iter().zip(values) {
                if j as usize <= i {
                    row[j as usize] = p.sense().sign() * value;
                }
            }
            for (j, prev) in rows.iter().enumerate() {
                row[j] = (row[j] - dot(&row[..j], &prev[..j])) / prev[j];
            }
            let pivot = row[i] + shift - dot(&row[..i], &row[..i]);

            if !pivot.is_normal() || pivot <= q.nrows() as f64 * f64::EPSILON * row[i] {
                return None;
            }
            row[i] = pivot.sqrt();
            rows.push(row);
        }

        Some(Self(rows))
    }

    fn forward(&self, v: &mut [f64]) {
        for (i, row) in self.0.iter().enumerate() {
            v[i] = (v[i] - dot(&row[..i], &v[..i])) / row[i];
        }
    }

    fn backward(&self, v: &mut [f64]) {
        for (i, row) in self.0.iter().enumerate().rev() {
            v[i] /= row[i];
            let factor = v[i];
            subtract(&mut v[..i], factor, &row[..i]);
        }
    }
}

struct Face {
    index: usize,
    sign: f64,
    normal: Vec<f64>,
    price: f64,
}

impl Face {
    fn new(p: &Problem, metric: &Metric, index: usize, sign: f64) -> Self {
        let mut normal = vec![0.; p.num_vars()];

        if index < p.num_rows() {
            let (cols, values) = p.constraints().row(index);

            for (&j, &a) in cols.iter().zip(values) {
                normal[j as usize] = a * sign;
            }
        } else {
            normal[index - p.num_rows()] = sign;
        }
        metric.forward(&mut normal);
        Self {
            index,
            sign,
            normal,
            price: 0.,
        }
    }
}

// Reorthogonalize the entering normal against the thin QR of the
// active normals. The remainder moves z tangent to every active face.
fn project(v: &mut [f64], basis: &[Vec<f64>]) -> Vec<f64> {
    let mut coefficients = vec![0.; basis.len()];

    for _ in 0..2 {
        for (c, q) in coefficients.iter_mut().zip(basis) {
            let t = dot(v, q);
            *c += t;
            subtract(v, t, q);
        }
    }

    coefficients
}

#[derive(Default)]
struct Basis {
    faces: Vec<Face>,
    orthogonal: Vec<Vec<f64>>,
    triangular: Vec<Vec<f64>>,
}

impl Basis {
    fn extend(&mut self, mut direction: Vec<f64>, mut column: Vec<f64>) -> Option<()> {
        let norm = dot(&direction, &direction).sqrt();

        if !norm.is_normal() {
            return None;
        }

        for x in &mut direction {
            *x /= norm;
        }

        column.push(norm);
        self.orthogonal.push(direction);
        self.triangular.push(column);
        Some(())
    }

    fn drop_face(&mut self, slot: usize) -> Option<()> {
        self.faces.remove(slot);
        self.orthogonal.truncate(slot);
        self.triangular.truncate(slot);

        for i in slot..self.faces.len() {
            let mut direction = self.faces[i].normal.clone();
            let column = project(&mut direction, &self.orthogonal);
            self.extend(direction, column)?;
        }
        Some(())
    }

    fn enter(
        &mut self,
        mut face: Face,
        mut gap: f64,
        z: &mut [f64],
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        loop {
            let mut direction = face.normal.clone();
            let column = project(&mut direction, &self.orthogonal);
            let mut rates = column.clone();

            for (j, r) in self.triangular.iter().enumerate().rev() {
                rates[j] /= r[j];
                let factor = rates[j];
                subtract(&mut rates[..j], factor, &r[..j]);
            }

            // Increasing the new price by t requires subtracting
            // t*rates from the old prices to preserve stationarity.
            let norm2 = dot(&direction, &direction);

            if !norm2.is_finite() || !rates.iter().all(|v| v.is_finite()) {
                return None;
            }

            let independent = self.faces.len() < z.len()
                && norm2 > f64::EPSILON * dot(&face.normal, &face.normal);

            let mut step = if independent {
                gap / norm2
            } else {
                f64::INFINITY
            };

            let mut leaving = None;

            for (i, (&rate, old)) in rates.iter().zip(&self.faces).enumerate() {
                if rate > 0. && old.price / rate < step {
                    step = old.price / rate;
                    leaving = Some(i);
                }
            }
            if !step.is_finite() || step < 0. {
                return None;
            }
            for (old, rate) in self.faces.iter_mut().zip(rates) {
                old.price = (old.price - step * rate).max(0.);
            }

            face.price += step;

            if !face.price.is_finite() || !self.faces.iter().all(|f| f.price.is_finite()) {
                return None;
            }

            if independent {
                subtract(z, -step, &direction);
                gap = (gap - step * norm2).max(0.);
            }

            if let Some(i) = leaving {
                tick()?;

                self.drop_face(i)?;
            } else {
                self.extend(direction, column)?;
                self.faces.push(face);
                return Some(());
            }
        }
    }
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    // Bound repeated matrix scans even without a wall-clock limit.
    let scan_limit = (1_u64 << 24) / p.constraints().nnz().max(1) as u64;
    let limit = (settings.iteration_limit / 2)
        .min(8 * p.num_vars() as u64 + 16)
        .min(scan_limit);

    let mut tick = || {
        if *used >= limit
            || settings.expired(start)
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t / 2)
        {
            return None;
        }

        *used += 1;
        settings.report(*used);
        Some(())
    };
    tick()?;

    let metric = Metric::new(p)?;
    let mut z: Vec<_> = p
        .objective()
        .iter()
        .map(|c| -p.sense().sign() * c)
        .collect();
    metric.forward(&mut z);
    let mut x = z.clone();
    let mut basis = Basis::default();
    let a = p.constraints();
    let scales: Vec<_> = (0..p.num_rows())
        .map(|i| {
            let v = a.row(i).1;
            dot(v, v).sqrt().max(f64::MIN_POSITIVE)
        })
        .collect();

    loop {
        x.copy_from_slice(&z);
        metric.backward(&mut x);

        if !x.iter().all(|v| v.is_finite()) {
            return None;
        }

        let mut worst = 1e-11;
        let mut next = None;

        for (i, (&lo, &hi)) in box_bounds(p).enumerate() {
            let (v, scale) = if i < p.num_rows() {
                // No move can change a constant row. The original KKT
                // check still judges it at the requested tolerance.
                if a.row(i).0.is_empty() {
                    continue;
                }
                (a.row_dot(i, &x), scales[i])
            } else {
                (x[i - p.num_rows()], 1.)
            };
            let (gap, sign) = if v < lo { (lo - v, 1.) } else { (v - hi, -1.) };

            // A rounded residual on a binding face cannot add a new
            // direction. The final feasibility check still includes it.
            if gap > scale * worst && !basis.faces.iter().any(|f| f.index == i) {
                worst = gap / scale;
                next = Some((i, sign, gap));
            }
        }

        let Some((i, sign, gap)) = next else {
            let mut y = vec![0.; p.num_rows()];

            for f in basis.faces {
                if f.index < y.len() {
                    y[f.index] += f.sign * f.price;
                }
            }

            return y.iter().all(|v| v.is_finite()).then_some(Point { x, y });
        };
        tick()?;
        basis.enter(Face::new(p, &metric, i, sign), gap, &mut z, &mut tick)?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Solver, Status};

    fn model() -> Problem {
        // Parallel upper bounds initially outrank either variable bound.
        // Once both variables bind, the first face must leave the basis.
        Problem::maximize(
            vec![0.; 2],
            Csr::from_triplets(16, 2, (0..16).flat_map(|i| [(i, 0, 1.), (i, 1, 1.)])).unwrap(),
            Bounds::at_most(vec![-1.8; 16]).unwrap(),
            Bounds::at_most(vec![-1.; 2]).unwrap(),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(2, 2, [(0, 0, -2.), (0, 1, -1.), (1, 0, -1.), (1, 1, -2.)]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn drops_dependent_face_and_rechecks_after_edits() {
        let p = model();
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert_eq!(used, 5);
        assert!(point.x.iter().all(|v| (v + 1.).abs() < 1e-12));
        assert_eq!(point.y, vec![0.; 16]);

        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let first = solver.solve();
        assert_eq!(first.status, Status::Optimal);
        assert!((first.objective + 3.).abs() < 1e-12);
        solver
            .set_row_bounds(Bounds::at_most(vec![-4.; 16]).unwrap())
            .unwrap();
        let edited = solver.solve();
        assert_eq!(edited.status, Status::Optimal);
        assert!((edited.objective + 12.).abs() < 1e-10);
        assert!((edited.y.iter().sum::<f64>() - 6.).abs() < 1e-10);
    }

    #[test]
    fn dense_budget_recovers_bound_prices_and_reuses_the_solution() {
        // Q = I + 11ᵀ. The last 64 positions split the budget equally.
        // On the first positions the extra linear cost forces x = 0.
        for n in [65, 111, 128] {
            let entries =
                (0..n).flat_map(|i| (0..n).map(move |j| (i, j, if i == j { 2. } else { 1. })));

            let mut cost = vec![0.; n];
            cost[..n - 64].fill(1.);
            let p = Problem::minimize(
                cost,
                Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
                Bounds::equal_to(vec![1.]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(n, n, entries).unwrap())
            .unwrap();

            let settings = Settings {
                tolerance: 1e-11,
                iteration_limit: 160,
                ..Settings::default()
            };
            let mut solver = Solver::new_auto(&p, settings).unwrap();

            for budget in [1., 2.] {
                solver
                    .set_row_bounds(Bounds::equal_to(vec![budget]).unwrap())
                    .unwrap();
                let result = solver.solve();
                assert_eq!(result.status, Status::Optimal);
                assert!(result.x[..n - 64].iter().all(|v| v.abs() < 1e-11));
                assert!(
                    result.x[n - 64..]
                        .iter()
                        .all(|v| (v - budget / 64.).abs() < 1e-11)
                );
                assert!((result.y[0] - budget * (1. + 1. / 64.)).abs() < 1e-11);
                assert_eq!(solver.solve().iterations, 0);
            }
        }
    }

    #[test]
    fn mixed_faces_recover_planted_prices_under_row_scaling() {
        // At x = (1,-2,3) the signed row duals are 2/scale and -3.
        // Hx+c = (-1,5,-1) = Aᵀy. All other rows are strictly slack.
        for scale in [1e-4, 1., 1e4] {
            let entries = (0..24).flat_map(|i| {
                let s = if i == 0 { scale } else { 1. };
                [(i, 0, s), (i, 1, if i == 1 { -1. } else { s }), (i, 2, s)]
            });

            let mut lower = vec![-10.; 24];
            let mut upper = vec![10.; 24];
            lower[0] = 2. * scale;
            upper[0] = if scale == 1. { lower[0] } else { f64::INFINITY };
            upper[1] = 6.;

            let p = Problem::minimize(
                vec![-2., 9., -10.],
                Csr::from_triplets(24, 3, entries).unwrap(),
                Bounds::new(lower, upper).unwrap(),
                Bounds::free(3),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(3, 3, [(0, 0, 1.), (1, 1, 2.), (2, 2, 3.)]).unwrap())
            .unwrap();
            let result = Solver::new_auto(&p, Settings::default()).unwrap().solve();
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.iterations, 3);

            for (x, expected) in result.x.iter().zip([1., -2., 3.]) {
                assert!((x - expected).abs() < 1e-12);
            }

            assert!((result.y[0] * scale - 2.).abs() < 1e-12);
            assert!((result.y[1] + 3.).abs() < 1e-12);
        }
    }

    #[test]
    fn singular_metric_requires_original_stationarity_and_charges_fallback() {
        let mut p = model();
        p.set_quadratic(Csr::from_triplets(2, 2, [(0, 0, -2.)]).unwrap())
            .unwrap();
        p.set_objective(vec![-4., 0.]).unwrap();

        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.objective - 4.).abs() < 1e-10);
        assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));

        let settings = Settings {
            tolerance: 1e-12,
            ..Settings::default()
        };
        let mut strict = Solver::new_auto(&p, settings.clone()).unwrap();
        let result = strict.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.x[0] + 2.).abs() < 1e-11);
        assert!(matches!(strict.backend, crate::pdlp::Backend::Direct(_)));
        assert_eq!(strict.solve().iterations, 0);

        let settings = Settings {
            iteration_limit: 2,
            ..settings
        };
        let result = Solver::new_auto(&p, settings).unwrap().solve();
        assert_eq!(result.status, Status::IterationLimit);
        assert_eq!(result.iterations, 2);
    }

    #[test]
    fn shift_cannot_certify_a_free_linear_direction() {
        // The shifted minimizer is finite, but x[1] can grow without
        // bound in the original problem and has reduced cost -1.
        let p = Problem::minimize(
            vec![0., -1.],
            Csr::from_triplets(16, 2, (0..16).map(|i| (i, 0, 1.))).unwrap(),
            Bounds::at_most(vec![1.; 16]).unwrap(),
            Bounds::free(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 2.)]).unwrap())
        .unwrap();

        let settings = Settings {
            iteration_limit: 10,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
        assert!(point.x[1] > 1e9);

        let mut solver = Solver::new_auto(&p, settings).unwrap();
        let result = solver.solve();
        assert_ne!(result.status, Status::Optimal);
        assert!(matches!(solver.backend, crate::pdlp::Backend::Direct(_)));
        assert!(result.iterations <= 10);
    }

    #[test]
    fn limits_and_inconsistent_constraints_do_not_yield_a_point() {
        let mut p = model();
        let settings = Settings {
            iteration_limit: 6,
            ..Settings::default()
        };

        let mut used = 0;
        assert!(solve(&p, &settings, Instant::now(), &mut used).is_none());
        assert_eq!(used, 3);
        p.set_row_bounds(Bounds::at_least(vec![0.; 16]).unwrap())
            .unwrap();
        used = 0;
        assert!(solve(&p, &Settings::default(), Instant::now(), &mut used).is_none());
        assert!(used < 8 * p.num_vars() as u64 + 16);

        let settings = Settings {
            time_limit: Some(std::time::Duration::ZERO),
            ..Settings::default()
        };
        let result = Solver::new_auto(&p, settings).unwrap().solve();
        assert_eq!(result.status, Status::TimeLimit);
        assert_eq!(result.iterations, 0);
    }
}
