//! A small error in every second difference can bend a long convex
//! regression fit by O(n²) times that error. Check the whole curve.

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
