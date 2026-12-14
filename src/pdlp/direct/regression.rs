//! A small error in every second difference can bend a long convex
//! regression fit by O(n²) times that error. Check the whole curve.

use super::super::Point;
use super::{Kkt, Problem, Products};

pub(super) fn matches(p: &Problem) -> bool {
    let n = p.num_vars();
    let Some(q) = p.quadratic() else { return false };
    let sign = p.sense().sign();
    n >= 3
        && p.num_rows() == n - 2
        && q.nnz() == n
        && (0..n).all(|i| {
            let (js, a) = q.row(i);
            js == [i as u32]
                && sign * a[0] > 0.
                && p.var_bounds().lower()[i] == f64::NEG_INFINITY
                && p.var_bounds().upper()[i] == f64::INFINITY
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
