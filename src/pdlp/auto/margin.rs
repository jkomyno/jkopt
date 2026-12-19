//! Dualize a common margin with free quadratic coordinates.

use super::{Instant, Point, Problem, Settings};
use crate::pdlp::direct::projection;
use crate::{Bounds, Csr};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    let m = p.num_rows();
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    (1..=128).contains(&m)
        && n >= 2 * m
        && n <= 16384
        && p.constraints().nnz() <= 100_000
        && p.quadratic().is_some_and(|q| q.nnz() + 1 == n)
        && rows.lower().iter().all(|v| *v == f64::NEG_INFINITY)
        && rows.upper().iter().all(|v| v.is_finite())
        && vars.upper().iter().all(|v| *v == f64::INFINITY)
        && vars.lower().iter().filter(|v| v.is_finite()).count() == 1
}

// Minimize ½ xᵀQx + cᵀx - r t with Ax + h t ≤ b and t ≥ 0.
// The nonnegative upper-side prices z satisfy hᵀz ≥ r. Eliminating
// x gives Hessian A Q⁻¹ Aᵀ and linear term b + A Q⁻¹ c in the dual.
pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let lower = p.var_bounds().lower();
    let t = lower.iter().position(|v| v.is_finite())?;
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let reward = -sign * p.objective()[t];

    if lower[t] != 0. || !q.row(t).0.is_empty() || reward <= 0. || settings.expired(start) {
        return None;
    }

    let mut weights = vec![0.; n];

    for (j, w) in weights.iter_mut().enumerate() {
        if j == t {
            continue;
        }
        let ([i], [d]) = q.row(j) else { return None };
        *w = sign / d;

        if *i as usize != j || !w.is_normal() || *w <= 0. {
            return None;
        }
    }

    let at = p.constraints().transpose();
    let (rows, h) = at.row(t);

    if rows.len() != m || h.iter().any(|&v| v <= 0.) {
        return None;
    }

    *used += 1;
    settings.report(*used);

    let mut cost = p.row_bounds().upper().to_vec();

    let mut gram = vec![0.; m * m];

    for (j, &w) in weights.iter().enumerate() {
        if j == t {
            continue;
        }
        let (indices, values) = at.row(j);

        for (k, &i) in indices.iter().enumerate() {
            let i = i as usize;
            let scale = values[k] * w;
            cost[i] += scale * sign * p.objective()[j];

            for r in 0..=k {
                debug_assert!(indices[r] as usize <= i);
                gram[i * m + indices[r] as usize] += scale * values[r];
            }
        }
    }

    let dual = Problem::minimize(
        cost,
        Csr::from_triplets(1, m, h.iter().enumerate().map(|(i, &v)| (0, i, v))).ok()?,
        Bounds::at_least(vec![reward]).ok()?,
        Bounds::nonnegative(m),
    )
    .ok()?;
    let point = projection::solve_gram(&dual, &gram, settings, start, used)?;
    let y: Vec<_> = point.x.into_iter().map(|v| -v).collect();
    let mut x = weights;

    for (j, value) in x.iter_mut().enumerate() {
        *value *= at.row_dot(j, &y) - sign * p.objective()[j];
    }

    // Round the recovered margin inward if summing in the original
    // coordinates puts a binding inequality just outside its upper side.
    if !point.y[0].is_finite() {
        return None;
    }
    x[t] = point.y[0].max(0.);

    for (i, &coefficient) in h.iter().enumerate() {
        let upper = p.row_bounds().upper()[i];
        let mut activity = p.constraints().row_dot(i, &x);

        if activity - upper > settings.tolerance * (1. + activity.abs()) {
            return None;
        }

        // A one-ulp inward step can be absorbed by the row sum. Recheck
        // in the original order before spending another rounding margin.
        for _ in 0..3 {
            if activity <= upper || x[t] == 0. {
                break;
            }
            x[t] = (x[t] - (activity - upper) / coefficient)
                .next_down()
                .max(0.);
            activity = p.constraints().row_dot(i, &x);
        }
    }

    x.iter()
        .chain(&y)
        .all(|v| v.is_finite())
        .then_some(Point { x, y })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Solver, Status};

    #[test]
    fn long_binding_row_preserves_the_margin_at_tight_tolerance() {
        // Each quadratic variable takes value -1/3 at unit row price.
        // Repeated addition rounds differently with the margin first.
        let n = 129;
        let mut cost = vec![0.; n];
        cost[0] = -1.;

        let mut lower = vec![f64::NEG_INFINITY; n];
        lower[0] = 0.;
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
            Bounds::at_most(vec![0.]).unwrap(),
            Bounds::new(lower, vec![f64::INFINITY; n]).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (1..n).map(|j| (j, j, 3.))).unwrap())
        .unwrap();

        let settings = Settings {
            tolerance: 1e-13,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
        assert!(p.constraints().row_dot(0, &point.x) <= 0.);
        assert!((point.x[0] - 128. / 3.).abs() < 5e-13);
        assert!((point.y[0] + 1.).abs() < 1e-14);
    }

    #[test]
    fn margin_is_the_lower_row_price_in_the_dual() {
        for (rhs, expected_x, expected_t, price) in [(2., -0.5, 1.25, 0.5), (-2., -2., 0., 2.)] {
            let p = Problem::maximize(
                vec![0., 1.],
                Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 2.)]).unwrap(),
                Bounds::at_most(vec![rhs]).unwrap(),
                Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY; 2]).unwrap(),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, -1.)]).unwrap())
            .unwrap();
            assert!(candidate(&p));
            let mut used = 0;
            let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
            let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.x, point.x);
            assert!((result.x[0] - expected_x).abs() < 1e-10);
            assert!((result.x[1] - expected_t).abs() < 1e-10);
            assert!((result.y[0] - price).abs() < 1e-10);
        }
    }
}
