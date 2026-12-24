//! Dense quadratic with an absolute-value penalty and a zero sum.
//! Pair transfers preserve the equality and stop at every kink. Once
//! the support stabilizes, solve the smooth face in one Newton step.

use super::{Instant, Point, Problem, Settings};
use faer::{Mat, Side, linalg::solvers::Solve};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars() / 2;
    (2..=4096).contains(&n)
        && p.num_vars() == 2 * n
        && p.num_rows() == 2 * n + 1
        && p.constraints().nnz() == 5 * n
        && p.quadratic().is_some_and(|q| q.nnz() == n * n)
}

struct Fit<'a> {
    p: &'a Problem,
    penalty: &'a [f64],
    lo: &'a [f64],
    hi: &'a [f64],
    q: Vec<&'a [f64]>,
}

impl<'a> Fit<'a> {
    fn read(p: &'a Problem) -> Option<Self> {
        let n = p.num_vars() / 2;
        let a = p.constraints();
        let rows = p.row_bounds();
        let vars = p.var_bounds();
        let penalty = &p.objective()[..n];
        let h = p.quadratic()?;
        let (cols, ones) = a.row(2 * n);

        if p.sense().sign() != 1.
            || rows.lower().iter().any(|&v| v != 0.)
            || rows.upper()[2 * n] != 0.
            || cols.len() != n
            || cols[0] as usize != n
            || ones.iter().any(|&v| v != 1.)
        {
            return None;
        }
        let mut q = Vec::with_capacity(n);

        for (i, &w) in penalty.iter().enumerate() {
            let (ids, v) = h.row(n + i);

            if ids != cols || w <= 0. || vars.lower()[n + i] >= 0. || vars.upper()[n + i] <= 0. {
                return None;
            }

            q.push(v);

            for (r, s) in [(i, 1.), (n + i, -1.)] {
                let (j, t) = a.row(r);

                if j != [i as u32, (n + i) as u32] || t != [1., s] || rows.upper()[r].is_finite() {
                    return None;
                }
            }
        }
        Some(Self {
            p,
            penalty,
            lo: &vars.lower()[n..],
            hi: &vars.upper()[n..],
            q,
        })
    }

    fn polish(&self, x: &[f64]) -> Option<Point> {
        let n = x.len();
        let ids: Vec<_> = (0..n)
            .filter(|&j| x[j] != 0. && self.lo[j] < x[j] && x[j] < self.hi[j])
            .collect();
        let m = ids.len();

        if m == 0 || m > 1024 {
            return None;
        }

        let mut point = Point::zero(self.p);
        let (slack, b) = point.x.split_at_mut(n);
        b.copy_from_slice(x);

        for &j in &ids {
            b[j] = 0.;
        }

        let h = Mat::from_fn(m, m, |i, j| self.q[ids[i]][ids[j]]);
        let mut rhs = Mat::from_fn(m, 2, |_, _| 1.);
        let cost = &self.p.objective()[n..];
        let dot = |j: usize, v: &[f64]| self.q[j].iter().zip(v).map(|(a, b)| a * b).sum::<f64>();

        for (k, &j) in ids.iter().enumerate() {
            rhs[(k, 0)] = -cost[j] - self.penalty[j] * x[j].signum() - dot(j, b);
        }
        h.llt(Side::Lower).ok()?.solve_in_place(&mut rhs);
        let price = -(b.iter().sum::<f64>() + rhs.col_as_slice(0).iter().sum::<f64>())
            / rhs.col_as_slice(1).iter().sum::<f64>();

        for (k, &j) in ids.iter().enumerate() {
            b[j] = rhs[(k, 0)] + price * rhs[(k, 1)];

            if b[j] * x[j] <= 0. || b[j] < self.lo[j] || b[j] > self.hi[j] {
                return None;
            }
        }

        point.y[2 * n] = price;

        for j in 0..n {
            slack[j] = b[j].abs();
            let w = self.penalty[j];
            point.y[j] = if b[j] > 0. {
                0.
            } else if b[j] < 0. {
                w
            } else {
                let d = cost[j] + dot(j, b) - price;

                if d.abs() > w + 1e-10 {
                    return None;
                }
                (0.5 * (w + d)).clamp(0., w)
            };
            point.y[n + j] = w - point.y[j];
        }
        Some(point)
    }
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let fit = Fit::read(p)?;
    let n = fit.q.len();
    let mut x = vec![0.; n];
    let mut g = p.objective()[n..].to_vec();
    let mut next = 0;

    for _ in 0..(16 * n).min(settings.iteration_limit as usize) {
        if settings.expired(start) {
            return None;
        }

        *used += 1;
        settings.report(*used);

        let mut up = (f64::INFINITY, 0);
        let mut down = (f64::NEG_INFINITY, 0);

        for k in 0..n {
            let w = fit.penalty[k];
            let right = g[k] + if x[k] < 0. { -w } else { w };
            let left = g[k] + if x[k] > 0. { w } else { -w };

            if x[k] < fit.hi[k] && right < up.0 {
                up = (right, k);
            }

            if x[k] > fit.lo[k] && left > down.0 {
                down = (left, k);
            }
        }
        let gap = down.0 - up.0;

        if gap < 0.0005 && *used >= next {
            if let Some(point) = fit.polish(&x) {
                return Some(point);
            }

            next = *used + 128;
        }
        if gap <= 1e-13 {
            return None;
        }

        let i = up.1;
        let mut j = down.1;
        let mut best = 0.;
        let mut gap = gap;
        let upper = if x[i] < 0. { 0. } else { fit.hi[i] };

        for k in 0..n {
            if k == i || x[k] <= fit.lo[k] {
                continue;
            }
            let delta =
                g[k] + if x[k] > 0. {
                    fit.penalty[k]
                } else {
                    -fit.penalty[k]
                } - up.0;

            if delta <= 0. {
                continue;
            }

            let d = fit.q[i][i] + fit.q[k][k] - 2. * fit.q[i][k];
            let room = if x[k] > 0. { x[k] } else { x[k] - fit.lo[k] };
            let t = (delta / d).min(room).min(upper - x[i]);
            let gain = t * (2. * delta - t * d);

            if gain > best {
                best = gain;
                j = k;
                gap = delta;
            }
        }
        let (a, b) = (fit.q[i], fit.q[j]);
        let curvature = a[i] + b[j] - 2. * a[j];

        if curvature < 0. {
            return None;
        }

        let lower = if x[j] > 0. { 0. } else { fit.lo[j] };
        let step = (gap / curvature).min(upper - x[i]).min(x[j] - lower);
        x[i] = (x[i] + step).min(upper);
        x[j] = (x[j] - step).max(lower);

        for k in 0..n {
            g[k] += step * (a[k] - b[k]);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, pdlp::kkt};

    #[test]
    fn pair_transfer_stops_at_zero_and_recovers_both_epigraph_prices() {
        let n = 3;
        let mut a = Vec::new();

        for j in 0..n {
            a.extend([
                (j, j, 1.),
                (j, j + n, 1.),
                (n + j, j, 1.),
                (n + j, j + n, -1.),
                (2 * n, j + n, 1.),
            ]);
        }

        let mut upper = vec![f64::INFINITY; 7];
        upper[6] = 0.;
        let p = Problem::minimize(
            vec![1., 1., 1., -3., 0., 3.],
            Csr::from_triplets(7, 6, a).unwrap(),
            Bounds::new(vec![0.; 7], upper).unwrap(),
            Bounds::new(vec![0., 0., 0., -5., -5., -5.], vec![5.; 6]).unwrap(),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(
                6,
                6,
                (3..6).flat_map(|i| (3..6).map(move |j| (i, j, if i == j { 2. } else { 1. }))),
            )
            .unwrap(),
        )
        .unwrap();
        assert!(candidate(&p));
        let point = solve(&p, &Settings::default(), Instant::now(), &mut 0).unwrap();
        assert!(
            (point.x[3] - 2.).abs() < 1e-12 && point.x[4] == 0. && (point.x[5] + 2.).abs() < 1e-12
        );
        assert!(
            kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default()).worst() < 1e-12
        );
    }
}
