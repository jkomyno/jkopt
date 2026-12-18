//! A small error in every second difference can bend a long convex
//! regression fit by O(n²) times that error. Check the whole curve.

use super::super::Point;
use super::{Kkt, Problem, Products};

pub(super) fn matches(p: &Problem) -> bool {
    convex_rows(p)
        && p.var_bounds()
            .lower()
            .iter()
            .chain(p.var_bounds().upper())
            .all(|v| !v.is_finite())
}

fn convex_rows(p: &Problem) -> bool {
    let n = p.num_vars();
    let Some(q) = p.quadratic() else { return false };
    let sign = p.sense().sign();
    n >= 3
        && p.num_rows() == n - 2
        && q.nnz() == n
        && (0..n).all(|i| {
            let (js, a) = q.row(i);
            js == [i as u32] && sign * a[0] > 0.
        })
        && (0..n - 2).all(|i| {
            let (js, a) = p.constraints().row(i);
            let j = i as u32;
            js == [j, j + 1, j + 2]
                && a == [1., -2., 1.]
                && p.row_bounds().lower()[i] == 0.
                && p.row_bounds().upper()[i] == f64::INFINITY
        })
}

pub(in crate::pdlp) fn anchored(p: &Problem) -> bool {
    let n = p.num_vars();
    let bounds = p.var_bounds();
    n >= 3
        && p.num_rows() == n - 2
        && bounds.lower()[n - 2..] == bounds.upper()[n - 2..]
        && bounds.lower()[n - 2..].iter().all(|v| v.is_finite())
        && convex_rows(p)
}

// With the last two values fixed, try a single straight segment before
// the last interval. Its slope minimizes a one-dimensional quadratic.
// Twice summing the gradient recovers the prices of the second differences.
// Any negative price or violated box requires a more general fit.
pub(in crate::pdlp) fn fit_anchored(
    p: &Problem,
    settings: &super::Settings,
    start: super::Instant,
    used: &mut u64,
) -> Option<Point> {
    if settings.expired(start) || *used >= settings.iteration_limit {
        return None;
    }

    *used += 1;
    settings.report(*used);

    let m = p.num_rows();
    let bounds = p.var_bounds();
    let left = bounds.lower()[m];
    let right = bounds.lower()[m + 1];
    let sign = p.sense().sign();
    let q = p.quadratic()?;
    let gradient = |i: usize, x: f64| sign * (q.row(i).1[0] * x + p.objective()[i]);
    let mut linear = 0.;
    let mut quadratic = 0.;

    for i in 0..m {
        let d = (m - i) as f64;
        linear += d * gradient(i, left);
        quadratic += d * d * sign * q.row(i).1[0];
    }
    let slope = (-linear / quadratic).max(left - right);

    if !linear.is_finite() || !quadratic.is_normal() || !slope.is_finite() {
        return None;
    }

    let mut x = Vec::with_capacity(m + 2);
    let mut y = Vec::with_capacity(m);
    let mut delta = 0.;
    let mut price = 0.;

    for i in 0..m {
        let value = left + (m - i) as f64 * slope;

        if !value.is_finite() || value < bounds.lower()[i] || value > bounds.upper()[i] {
            return None;
        }
        x.push(value);
        delta += gradient(i, value);
        price += delta;

        if !price.is_finite() {
            return None;
        }

        if i + 1 == m && slope > left - right {
            // The final second difference is strictly positive.
            y.push(0.);
        } else if price < 0. {
            return None;
        } else {
            y.push(price);
        }
    }
    x.extend([left, right]);
    Some(Point { x, y })
}

// Evaluate a feasible upper estimate on the lower convex hull and a
// dual lower estimate by minimizing the Lagrangian coordinate by coordinate.
// Compare both against the reported value, including on warm starts.
pub(super) fn accurate(
    p: &Problem,
    x: &[f64],
    y: &[f64],
    products: &Products,
    kkt: &Kkt,
    tol: f64,
) -> bool {
    let Some(q) = p.quadratic() else { return false };

    if y.iter().any(|&v| v < 0.) {
        return false;
    }

    let mut hull: Vec<usize> = Vec::with_capacity(x.len());

    for i in 0..x.len() {
        while let [.., a, b] = hull.as_slice() {
            if (x[*b] - x[*a]) * ((i - *b) as f64) <= (x[i] - x[*b]) * ((*b - *a) as f64) {
                break;
            }

            hull.pop();
        }
        hull.push(i);
    }

    let sign = p.sense().sign();
    let mut upper = 0.;
    let mut lower = 0.;

    for ends in hull.windows(2) {
        let (a, b) = (ends[0], ends[1]);
        let slope = (x[b] - x[a]) / ((b - a) as f64);

        for i in a..b + usize::from(b + 1 == x.len()) {
            let fit = x[a] + slope * ((i - a) as f64);
            let weight = sign * q.row(i).1[0];
            let cost = sign * p.objective()[i];
            upper += (fit - x[i]) * (0.5 * weight * (fit + x[i]) + cost);
            let gradient = weight * x[i] + cost - products.aty[i];
            lower += products.aty[i] * x[i] + 0.5 * gradient * gradient / weight;
        }
    }

    let budget = tol * (1. + kkt.primal_objective.abs());
    upper.abs() <= budget && lower.abs() <= budget
}

// On a fixed set of knots a feasible curve interpolates adjacent ordinates.
// The two linear basis functions per sample make the normal matrix tridiagonal.
fn interpolate(knots: &[usize], weights: &[f64], costs: &[f64], x: &mut [f64]) -> Option<()> {
    let mut diag = vec![0.; knots.len()];

    let mut cross = vec![0.; knots.len() - 1];

    let mut rhs = vec![0.; knots.len()];

    for (k, ends) in knots.windows(2).enumerate() {
        let (a, b) = (ends[0], ends[1]);

        for i in a..b {
            let right = (i - a) as f64 / (b - a) as f64;
            let left = 1. - right;
            diag[k] += left * left * weights[i];
            diag[k + 1] += right * right * weights[i];
            cross[k] += left * right * weights[i];
            rhs[k] -= left * costs[i];
            rhs[k + 1] -= right * costs[i];
        }
    }
    let last = knots.len() - 1;
    diag[last] += weights[knots[last]];
    rhs[last] -= costs[knots[last]];

    for k in 0..last {
        if diag[k] <= 0. {
            return None;
        }
        let m = cross[k] / diag[k];
        diag[k + 1] -= m * cross[k];
        rhs[k + 1] -= m * rhs[k];
    }
    if diag[last] <= 0. {
        return None;
    }
    x[knots[last]] = rhs[last] / diag[last];

    for k in (0..last).rev() {
        let (a, b) = (knots[k], knots[k + 1]);
        x[a] = (rhs[k] - cross[k] * x[b]) / diag[k];
        let slope = (x[b] - x[a]) / (b - a) as f64;

        for i in a + 1..b {
            x[i] = x[a] + slope * (i - a) as f64;
        }
    }

    x.iter().all(|v| v.is_finite()).then_some(())
}

// Try simultaneous active-set changes, with a bounded fallback to the
// regular solver if they cycle. Every trial still needs the original KKT
// checks and the objective bounds above.
pub(super) fn fit(
    p: &Problem,
    settings: &super::Settings,
    start: super::Instant,
    iterations: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let weights: Vec<_> = (0..n).map(|i| sign * q.row(i).1[0]).collect();
    let costs: Vec<_> = p.objective().iter().map(|v| sign * v).collect();

    let mut knots = vec![0, n - 1];

    let mut x = vec![0.; n];

    let mut y = vec![0.; n - 2];

    for _ in 0..48 {
        if *iterations >= settings.iteration_limit || settings.expired(start) {
            return None;
        }

        *iterations += 1;
        settings.report(*iterations);

        interpolate(&knots, &weights, &costs, &mut x)?;
        y.fill(0.);
        let mut next = vec![0];

        for ends in knots.windows(2) {
            let (a, b) = (ends[0], ends[1]);
            // The second difference of the price equals the gradient.
            // Integrate twice, then subtract the straight line joining
            // the endpoint prices so that both knots have zero price.
            let mut delta = 0.;
            let mut value = 0.;

            for i in a + 1..b {
                y[i - 1] = value;
                delta += weights[i] * x[i] + costs[i];
                value += delta;
            }
            let slope = value / (b - a) as f64;
            let mut split = None;
            let mut lowest = 0.;

            for i in a + 1..b {
                let price = y[i - 1] - slope * (i - a) as f64;

                if price < lowest {
                    lowest = price;
                    split = Some(i);
                }
                y[i - 1] = price.max(0.);
            }
            if let Some(i) = split {
                next.push(i);
            }
            if b == n - 1 || x[b + 1] - x[b] >= x[b] - x[b - 1] {
                next.push(b);
            }
        }
        if knots == next {
            return Some(Point { x, y });
        }
        knots = next;
    }
    None
}

// For convex sequences the first and last slopes bound every slope.
// Recognize uniform scaled differences followed by convexity rows.
pub(in crate::pdlp) struct Slopes {
    lo: f64,
    hi: f64,
    scale: f64,
    offset: usize,
}

pub(in crate::pdlp) fn bounded(p: &Problem) -> Option<Slopes> {
    let n = p.num_vars();
    let q = p.quadratic()?;

    if n < 4 || p.num_rows() != 2 * n - 3 {
        return None;
    }
    let offset = usize::from(q.row(0).0.is_empty() && p.objective()[0] == 0.);

    if q.nnz() != n - offset {
        return None;
    }

    let a = p.constraints();
    let rows = p.row_bounds();
    let scale = *a.row(0).1.get(1)?;
    let lo = rows.lower()[0];
    let hi = rows.upper()[0];

    if scale <= 0. || !lo.is_finite() || !hi.is_finite() || lo >= hi {
        return None;
    }
    for i in 0..n {
        if p.var_bounds().lower()[i].is_finite() || p.var_bounds().upper()[i].is_finite() {
            return None;
        }
        let j = i as u32;

        if i >= offset && (q.row(i).0 != [j] || p.sense().sign() * q.row(i).1[0] <= 0.) {
            return None;
        }
        if i + 1 < n {
            let (cols, vals) = a.row(i);

            if cols != [j, j + 1]
                || vals != [-scale, scale]
                || rows.lower()[i] != lo
                || rows.upper()[i] != hi
            {
                return None;
            }
        }

        if i + 2 < n {
            let k = n - 1 + i;
            let (cols, vals) = a.row(k);

            if cols != [j, j + 1, j + 2]
                || vals != [-scale, 2. * scale, -scale]
                || rows.lower()[k].is_finite()
                || rows.upper()[k] != 0.
            {
                return None;
            }
        }
    }

    Some(Slopes {
        lo: lo / scale,
        hi: hi / scale,
        scale,
        offset,
    })
}

// The nonnegative slope increments include the distance of the first
// and last slopes from their limits. Their sum is fixed at hi - lo.
// Positive increments are knots. Before the first and after the last
// knot, the slope is fixed, so fold each tail into its endpoint's cost.
pub(in crate::pdlp) fn fit_bounded(
    p: &Problem,
    Slopes {
        lo,
        hi,
        scale,
        offset,
    }: Slopes,
    settings: &super::Settings,
    start: super::Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars() - offset;
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let w: Vec<_> = (offset..p.num_vars())
        .map(|i| sign * q.row(i).1[0])
        .collect();

    let c: Vec<_> = p.objective()[offset..].iter().map(|v| sign * v).collect();

    let mut x = vec![0.; n];
    let mut weights = w.clone();
    let mut costs = c.clone();

    let mut knots = vec![n / 2];

    let mut prices = vec![0.; n];

    for _ in 0..48 {
        if *used >= settings.iteration_limit / 2
            || settings.expired(start)
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t / 2)
        {
            return None;
        }

        *used += 1;
        settings.report(*used);

        let first = *knots.first()?;
        let last = *knots.last()?;

        weights.copy_from_slice(&w);
        costs.copy_from_slice(&c);

        for i in 0..first {
            weights[first] += w[i];
            costs[first] += c[i] - w[i] * lo * (first - i) as f64;
        }
        for i in last + 1..n {
            weights[last] += w[i];
            costs[last] += c[i] + w[i] * hi * (i - last) as f64;
        }
        interpolate(&knots, &weights, &costs, &mut x)?;

        for i in 0..first {
            x[i] = x[first] - lo * (first - i) as f64;
        }
        for i in last + 1..n {
            x[i] = x[last] + hi * (i - last) as f64;
        }

        // An increment at k moves sample i by max(i-k,0). Integrate
        // the gradient twice to price all increments in linear time.
        let mut sum = 0.;
        let mut value = 0.;

        for i in (0..n).rev() {
            prices[i] = value;
            sum += w[i] * x[i] + c[i];
            value += sum;
        }
        let common = prices[last];
        let mut next = Vec::new();
        let mut split = None;
        let mut lowest = 0.;
        let mut active = knots.iter().copied().peekable();

        for i in 0..n {
            prices[i] -= common;

            if active.next_if_eq(&i).is_some() {
                if let Some(k) = split.take() {
                    next.push(k);
                }

                lowest = 0.;
                let left = if i == 0 { lo } else { x[i] - x[i - 1] };
                let right = if i == n - 1 { hi } else { x[i + 1] - x[i] };

                if left <= right {
                    next.push(i);
                }

                prices[i] = 0.;
            } else if prices[i] < lowest {
                split = Some(i);
                lowest = prices[i];
            }
        }
        if let Some(k) = split {
            next.push(k);
        }

        if next == knots {
            if !prices.iter().all(|v| v.is_finite()) {
                return None;
            }

            let mut y = vec![0.; p.num_rows()];
            y[offset] = prices[0] / scale;
            y[p.num_vars() - 2] = -prices[n - 1] / scale;

            for i in 1..n - 1 {
                y[p.num_vars() - 2 + offset + i] = -prices[i] / scale;
            }

            // The unweighted first sample can extend the first segment.
            if offset == 1 {
                x.insert(0, 2. * x[0] - x[1]);
            }
            return Some(Point { x, y });
        }
        knots = next;
    }
    None
}

#[cfg(test)]
mod tests {
    use crate::{Bounds, Csr, Problem, Settings, Solver, Status};

    #[test]
    fn bounded_slopes_recover_endpoint_prices_and_recheck_edits() {
        for offset in 0..=1 {
            let n = 4 + offset;
            let slopes = (0..n - 1).flat_map(|i| [(i, i, -2.), (i, i + 1, 2.)]);
            let curvature = (0..n - 2).flat_map(|i| {
                [
                    (n - 1 + i, i, -2.),
                    (n - 1 + i, i + 1, 4.),
                    (n - 1 + i, i + 2, -2.),
                ]
            });

            let mut costs = vec![0.; offset];
            costs.extend([-1., 2., 2., -1.]);
            let mut lower = vec![-2.; n - 1];

            let mut upper = vec![2.; n - 1];
            lower.resize(2 * n - 3, f64::NEG_INFINITY);
            upper.resize(2 * n - 3, 0.);
            let problem = Problem::minimize(
                costs,
                Csr::from_triplets(2 * n - 3, n, slopes.chain(curvature)).unwrap(),
                Bounds::new(lower.clone(), upper.clone()).unwrap(),
                Bounds::free(n),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(n, n, (offset..n).map(|i| (i, i, 1.))).unwrap())
            .unwrap();
            let mut solver = Solver::new_auto(&problem, Settings::default()).unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));

            for (value, expected) in result.x[offset..].iter().zip([0., -1., -1., 0.]) {
                assert!((value - expected).abs() < 1e-10);
            }
            assert!((result.y[offset] - 0.5).abs() < 1e-10);
            assert!((result.y[n - 2] + 0.5).abs() < 1e-10);
            upper[n - 2] = 1.;
            solver
                .set_row_bounds(Bounds::new(lower, upper).unwrap())
                .unwrap();
            let edited = solver.solve();
            assert_eq!(edited.status, Status::Optimal);
            assert_eq!(edited.x.len(), n);

            // The unequal slope limits invalidate the structured fit.
            // With full curvature the small active set can solve the
            // edit. A free, zero-cost leading coordinate instead leaves
            // its initial system singular and exercises the fallback.
            if offset == 0 {
                assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));
            } else {
                assert!(matches!(solver.backend, crate::pdlp::Backend::Direct(_)));
            }

            for (value, expected) in edited.x[offset..].iter().zip([0., -1., -0.75, -0.25]) {
                assert!((value - expected).abs() < 1e-5);
            }

            assert!((edited.y[n - 2] + 0.625).abs() < 1e-5);
        }
    }

    #[test]
    fn weighted_maximum_recovers_long_linear_segments() {
        let n = 4097_usize;
        let mid = n / 2;
        let slopes = (0..n - 1).flat_map(|i| [(i, i, -1.), (i, i + 1, 1.)]);
        let curvature = (0..n - 2).flat_map(|i| {
            [
                (n - 1 + i, i, -1.),
                (n - 1 + i, i + 1, 2.),
                (n - 1 + i, i + 2, -1.),
            ]
        });

        let mut lower = vec![-2.; n - 1];

        let mut upper = vec![2.; n - 1];
        lower.resize(2 * n - 3, f64::NEG_INFINITY);
        upper.resize(2 * n - 3, 0.);

        let weight = |i: usize| 1. + (i % 3) as f64;

        // Plant a flat central segment between two off-center bends.
        // Each tight curvature row has public price +1 for maximization.
        let sample = |i: usize| i.abs_diff(mid).saturating_sub(mid / 2) as f64;
        let bend = |i: usize| i.abs_diff(mid) == mid / 2;
        let mut costs: Vec<_> = (0..n).map(|i| weight(i) * sample(i)).collect();

        for i in 1..n - 1 {
            if !bend(i) {
                costs[i - 1] -= 1.;
                costs[i] += 2.;
                costs[i + 1] -= 1.;
            }
        }

        let p = Problem::maximize(
            costs,
            Csr::from_triplets(2 * n - 3, n, slopes.chain(curvature)).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|i| (i, i, -weight(i)))).unwrap())
        .unwrap();

        let mut solver = Solver::new_auto(
            &p,
            Settings {
                iteration_limit: 128,
                ..Settings::default()
            },
        )
        .unwrap();
        let result = solver.solve();

        assert_eq!(result.status, Status::Optimal);
        assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));

        for (i, &value) in result.x.iter().enumerate() {
            assert!((value - sample(i)).abs() < 1e-8);
        }

        for (i, &price) in result.y[n - 1..].iter().enumerate() {
            let expected = if bend(i + 1) { 0. } else { 1. };
            assert!((price - expected).abs() < 1e-5);
        }

        assert!(result.y[..n - 1].iter().all(|v| v.abs() < 1e-10));

        let warm = solver.solve();
        assert_eq!(warm.status, Status::Optimal);
        assert_eq!(warm.iterations, 0);
        assert_eq!(warm.x, result.x);

        let limited = Settings {
            iteration_limit: 2,
            ..Settings::default()
        };

        let result = Solver::new_auto(&p, limited).unwrap().solve();

        assert_eq!(result.status, Status::IterationLimit);
        assert_eq!(result.iterations, 2);
    }
}
