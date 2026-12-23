//! Equality rows with positive diagonal curvature on movable coordinates.

use super::{Instant, Point, Problem, Settings};
use crate::pdlp::direct::Factorization;
use faer::sparse::Triplet;

// A 32 by 32 matrix costs 8 KiB. Accumulate the Gram matrix
// directly instead of emitting a triplet per column coefficient pair.
const DENSE_ROWS: usize = 32;

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let vars = p.var_bounds();

    // Bound the transpose to about a million entries on the dense route.
    let max_columns = if m <= DENSE_ROWS { 131_072 } else { 50_000 };

    ((128..=max_columns).contains(&n) || ((9..128).contains(&n) && budget_row(p)))
        && m > 0
        && m < n
        && p.constraints().nnz() <= 8 * n
        && rows.lower() == rows.upper()
        && rows.lower().iter().all(|v| v.is_finite())
        && p.quadratic().is_some_and(|q| {
            if q.nnz() == n {
                return m <= DENSE_ROWS
                    || vars
                        .lower()
                        .iter()
                        .chain(vars.upper())
                        .all(|v| v.is_finite());
            }
            // Fixed endpoints can have zero curvature. Their contribution
            // moves to the RHS before the free columns form the Gram matrix.
            if q.nnz() < m || q.nnz() > n {
                return false;
            }

            (0..n).all(|j| {
                let lo = vars.lower()[j];
                let hi = vars.upper()[j];

                if lo == hi {
                    q.row(j).0.is_empty()
                } else {
                    !lo.is_finite() && !hi.is_finite() && q.row(j).0 == [j as u32]
                }
            })
        })
}

fn budget_row(p: &Problem) -> bool {
    p.num_rows() == 1
        && p.constraints().nnz() == p.num_vars()
        && p.quadratic().is_some_and(|q| q.nnz() == p.num_vars())
        && p.var_bounds()
            .lower()
            .iter()
            .chain(p.var_bounds().upper())
            .all(|v| v.is_finite())
}

// For a price y each variable independently minimizes its bounded
// quadratic. Row activity is continuous, nondecreasing and piecewise
// linear. Its slope on a face is the sum of a²/d over free variables.
fn budget(
    p: &Problem,
    inverse: &[f64],
    mut x: Vec<f64>,
    mut tick: impl FnMut() -> Option<()>,
) -> Option<Point> {
    let a = p.constraints().row(0).1;
    let c = p.objective();
    let sign = p.sense().sign();
    let b = p.row_bounds().lower()[0];
    let lo = p.var_bounds().lower();
    let hi = p.var_bounds().upper();

    // The two endpoint prices bracket every feasible budget, including
    // mixed-sign coefficients and plateaus where the slope vanishes.
    let mut rhs = b;
    let mut curvature = 0.;
    let mut left = f64::INFINITY;
    let mut right = f64::NEG_INFINITY;

    for (j, &v) in a.iter().enumerate() {
        rhs += v * sign * c[j] * inverse[j];
        curvature += v * v * inverse[j];
        let l = (lo[j] / inverse[j] + sign * c[j]) / v;
        let h = (hi[j] / inverse[j] + sign * c[j]) / v;
        left = left.min(l.min(h));
        right = right.max(l.max(h));
    }
    if !left.is_finite() || !right.is_finite() {
        return None;
    }
    // Start at the unconstrained price, exact if no box binds.
    let mut price = (rhs / curvature).clamp(left, right);

    if !price.is_finite() {
        return None;
    }

    for _ in 0..8 {
        tick()?;

        let mut gap = crate::scalar::Dot { sum: b, error: 0. };
        let mut slope = 0.;

        for (j, &v) in a.iter().enumerate() {
            let raw = price.mul_add(v, -sign * c[j]) * inverse[j];
            let value = raw.clamp(lo[j], hi[j]);
            x[j] = value;
            gap.accumulate(-v, value);

            if raw > lo[j] && raw < hi[j] {
                slope += v * v * inverse[j];
            }
        }
        let gap = gap.value();

        if !gap.is_finite() {
            return None;
        }
        let next = if slope > 0. {
            price + gap / slope
        } else {
            f64::INFINITY
        };

        if gap.abs() <= f64::EPSILON * (1. + b.abs()) || next == price {
            return Some(Point { x, y: vec![price] });
        }
        if gap > 0. {
            left = price;
        } else {
            right = price;
        }
        price = if next >= left && next <= right {
            next
        } else {
            left.midpoint(right)
        };
    }
    None
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let mut inverse = Vec::with_capacity(n);
    let bounds = p.var_bounds();

    let mut fixed = vec![false; n];

    let mut x = vec![0.; n];

    for j in 0..n {
        if bounds.lower()[j] == bounds.upper()[j] && q.row(j).0.is_empty() {
            x[j] = bounds.lower()[j];
            fixed[j] = true;
            inverse.push(0.);
            continue;
        }
        let ([i], [d]) = q.row(j) else { return None };
        let w = sign / d;

        if *i as usize != j || !w.is_normal() || w <= 0. {
            return None;
        }
        inverse.push(w);
    }

    let mut tick = || {
        if *used >= settings.iteration_limit / 4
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

    if budget_row(p) {
        return budget(p, &inverse, x, tick);
    }

    let a = p.constraints().transpose();

    if m > DENSE_ROWS && (0..n).any(|j| !fixed[j] && a.row(j).0.len() > 8) {
        return None;
    }

    let mut y = vec![0.; m];
    let dense = m <= DENSE_ROWS;
    let capacity = if dense {
        m * (m + 1) / 2
    } else {
        (0..n)
            .map(|j| {
                let count = if fixed[j] { 0 } else { a.row(j).0.len() };
                count * (count + 1) / 2
            })
            .sum()
    };

    let mut entries = Vec::with_capacity(capacity);

    let mut gram = vec![0.; if dense { m * m } else { 0 }];

    for _ in 0..8 {
        tick()?;

        entries.clear();
        gram.fill(0.);
        y.copy_from_slice(p.row_bounds().lower());

        // On a fixed face, solve A D Aᵀ y = b + A D c minus the
        // contribution of clamped variables. D is inverse free curvature.
        for j in 0..n {
            let (rows, values) = a.row(j);
            let d = inverse[j];
            let base = if fixed[j] {
                x[j]
            } else {
                -sign * p.objective()[j] * d
            };

            for (k, &i) in rows.iter().enumerate() {
                let i = i as usize;
                y[i] -= values[k] * base;

                if !fixed[j] {
                    let scale = values[k] * d;

                    for h in 0..=k {
                        let r = rows[h] as usize;
                        debug_assert!(r <= i);
                        let v = values[h] * scale;

                        if dense {
                            gram[i * m + r] += v;
                        } else {
                            entries.push(Triplet::new(r, i, v));
                        }
                    }
                }
            }
        }

        if dense {
            for i in 0..m {
                for j in 0..=i {
                    entries.push(Triplet::new(j, i, gram[i * m + j]));
                }
            }
        }
        let mut factor = Factorization::with_fill_limit(
            m,
            &entries,
            None,
            crate::pdlp::direct::MAX_REFINEMENT_VALUES,
        )
        .ok()?;
        factor.solve_in_place(&mut y);

        let mut changed = false;
        let mut worst = 0.;
        let mut index = 0;

        for j in 0..n {
            if inverse[j] == 0. {
                continue;
            }
            let v = inverse[j] * (a.row_dot(j, &y) - sign * p.objective()[j]);

            if !v.is_finite() {
                return None;
            }
            let projected = v.clamp(bounds.lower()[j], bounds.upper()[j]);

            if dense {
                changed |= fixed[j] != (v != projected) || (fixed[j] && x[j] != projected);
                fixed[j] = v != projected;
                x[j] = projected;
            } else {
                x[j] = v;

                if (v - projected).abs() > worst {
                    worst = (v - projected).abs();
                    index = j;
                }
            }
        }
        if changed {
            continue;
        }

        let mut correction = vec![0.; m];
        let update = if worst > 0. {
            tick()?;
            // Enforce the most violated side with one additional solve
            // against its column, reusing the original factorization.
            let mut direction = vec![0.; m];
            let (rows, values) = a.row(index);

            for (&i, &v) in rows.iter().zip(values) {
                direction[i as usize] = v;
            }
            factor.solve_in_place(&mut direction);

            let target = x[index].clamp(bounds.lower()[index], bounds.upper()[index]);
            let denom = 1. - inverse[index] * a.row_dot(index, &direction);

            if denom <= f64::EPSILON.sqrt() || !denom.is_finite() {
                return None;
            }
            let step = (x[index] - target) / denom;

            for (v, d) in y.iter_mut().zip(&direction) {
                *v += step * d;
            }
            for j in 0..n {
                if !fixed[j] {
                    x[j] = inverse[j] * (a.row_dot(j, &y) - sign * p.objective()[j]);
                }
            }
            x[index] = target;
            fixed[index] = true;

            Some((direction, denom))
        } else {
            None
        };

        // Correct feasibility in the original coordinates. Removing a
        // single column from the Gram matrix changes its inverse by one
        // outer product (Sherman–Morrison). Keep clamped values exact.
        p.constraints().mul_vec(&x, &mut correction);

        for (r, &b) in correction.iter_mut().zip(p.row_bounds().lower()) {
            *r = b - *r;
        }
        factor.solve_in_place(&mut correction);

        if let Some((direction, denom)) = update {
            let alpha = inverse[index] * a.row_dot(index, &correction) / denom;

            for (r, d) in correction.iter_mut().zip(direction) {
                *r += alpha * d;
            }
        }

        for j in 0..n {
            if !fixed[j] {
                x[j] += inverse[j] * a.row_dot(j, &correction);
            }
        }

        for (v, d) in y.iter_mut().zip(correction) {
            *v += d;
        }

        return x
            .iter()
            .chain(&y)
            .all(|v| v.is_finite())
            .then_some(Point { x, y });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Solver, Status};

    #[test]
    fn bounded_budget_crosses_a_flat_price_interval_and_reprices_after_edits() {
        // The unconstrained price puts all coordinates at their caps.
        // Bisection must reach the interval (2, 3) where the even
        // coordinates are free before Newton can finish.
        let n = 12;
        let mut p = Problem::maximize(
            [-2., 10.].repeat(n / 2),
            Csr::from_triplets(
                1,
                n,
                (0..n).map(|i| (0, i, if i % 2 == 0 { 1. } else { -1. })),
            )
            .unwrap(),
            Bounds::equal_to(vec![-3.]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|j| (j, j, -1.))).unwrap())
        .unwrap();
        assert!(candidate(&p));
        let short = Settings {
            iteration_limit: 4,
            ..Settings::default()
        };

        let mut used = 0;
        assert!(solve(&p, &short, Instant::now(), &mut used).is_none());
        assert_eq!(used, 1);

        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();

        for (rhs, free) in [(-3., 0.5), (-1.5, 0.75)] {
            solver
                .set_row_bounds(Bounds::equal_to(vec![rhs]).unwrap())
                .unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.x, [free, 1.].repeat(n / 2));
            assert_eq!(result.y, [-2. - free]);
            assert!((1..=8).contains(&result.iterations));
            assert_eq!(solver.solve().iterations, 0);
        }

        p.set_row_bounds(Bounds::at_most(vec![-3.]).unwrap())
            .unwrap();
        assert!(!candidate(&p));
    }

    #[test]
    fn fixed_endpoints_shift_the_equality_rhs_without_inverting_zero_curvature() {
        let n = 129;
        let m = 64;
        let entries = (0..m).flat_map(|i| [(i, i, 1.), (i, i + m, 1.), (i, n - 1, -1.)]);

        let mut lo = vec![f64::NEG_INFINITY; n];

        let mut hi = vec![f64::INFINITY; n];
        lo[n - 1] = 3.;
        hi[n - 1] = 3.;
        let p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::equal_to(vec![1.; m]).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap();
        // Same count, but the missing cost belongs to a free variable.
        let misplaced = p
            .clone()
            .with_quadratic(Csr::from_triplets(n, n, (1..n).map(|j| (j, j, 1.))).unwrap())
            .unwrap();
        assert!(!candidate(&misplaced));
        let p = p
            .with_quadratic(Csr::from_triplets(n, n, (0..n - 1).map(|j| (j, j, 1.))).unwrap())
            .unwrap();
        assert!(candidate(&p));
        let result = Solver::new_auto(&p, Settings::default()).unwrap().solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.iterations, 1);
        assert_eq!(result.x[n - 1], 3.);
        assert!(result.x[..n - 1].iter().all(|v| (*v - 2.).abs() < 1e-10));
        assert!(result.y.iter().all(|v| (*v - 2.).abs() < 1e-10));
    }

    #[test]
    fn contradictory_fixed_row_cannot_pass_the_original_check() {
        // After the fixed column is removed, the second row reads 0 = 1.
        let n = 128;
        let mut lo = vec![f64::NEG_INFINITY; n];

        let mut hi = vec![f64::INFINITY; n];
        lo[0] = 2.;
        hi[0] = 2.;
        let p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(2, n, [(0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1., 3.]).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (1..n).map(|j| (j, j, 1.))).unwrap())
        .unwrap();
        assert!(candidate(&p));
        let settings = Settings {
            iteration_limit: 128,
            ..Settings::default()
        };
        let mut solver = Solver::new_auto(&p, settings).unwrap();
        assert_ne!(solver.solve().status, Status::Optimal);
    }

    #[test]
    fn wide_lower_bounded_equalities_reprice_a_shared_column() {
        let m = 16;
        let width = 4096;
        let n = 1 + width * m;
        let entries = (0..m).flat_map(|i| {
            std::iter::once((i, 0, 1.)).chain((0..width).map(move |k| (i, 1 + i * width + k, 1.)))
        });

        let mut cost = vec![0.; n];
        cost[0] = 256.;
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::equal_to(vec![4096.; m]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|j| (j, j, 1.))).unwrap())
        .unwrap();

        // The shared coordinate costs more than the combined row prices.
        // Clamping it leaves one unit per independent variable.
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.iterations, 2);
        assert_eq!(result.x[0], 0.);
        assert_eq!(result.y, vec![1.; m]);
        assert!(result.x[1..].iter().all(|&x| x == 1.));
        assert_eq!(result.objective, 32768.);
    }

    #[test]
    fn one_active_bound_recovers_signed_prices_and_respects_budget() {
        let n = 128;

        for m in [2, 64] {
            let entries = (0..n).map(|j| (j % m, j, 1.));

            // Unconstrained optimum has x[0] > 1. Fixing x[0]=1
            // leaves one unit to split among the other columns in row 0.
            let mut cost = vec![0.; n];
            cost[0] = 4.;
            let p = Problem::maximize(
                cost,
                Csr::from_triplets(m, n, entries).unwrap(),
                Bounds::equal_to(vec![2.; m]).unwrap(),
                Bounds::new(vec![-2.; n], vec![1.; n]).unwrap(),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|j| (j, j, -1.))).unwrap())
            .unwrap();
            assert!(candidate(&p));
            let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.iterations, 2);
            assert_eq!(result.x[0], 1.);
            let share = 1. / (n / m - 1) as f64;
            assert!((result.y[0] + share).abs() < 1e-10);
            assert!((result.x[m] - share).abs() < 1e-10);

            let mut used = 0;
            let short = Settings {
                iteration_limit: 4,
                ..Settings::default()
            };
            assert!(solve(&p, &short, Instant::now(), &mut used).is_none());
            assert_eq!(used, 1);
        }
    }
}
