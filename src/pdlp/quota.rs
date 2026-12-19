//! Independent signed cardinality constraints on the unit cube.
//! Integral quotas give an integral optimum for both the LP and its binary restriction.

use super::{Point, Problem};

pub(super) fn candidate(p: &Problem) -> bool {
    let a = p.constraints();
    a.nnz() > 0
        && a.nnz() <= p.num_vars()
        && a.values().iter().all(|v| v.abs() == 1.)
        && p.var_bounds().lower().iter().all(|&v| v == 0.)
        && p.var_bounds().upper().iter().all(|&v| v == 1.)
}

pub(super) fn solve(p: &Problem, expired: impl Fn() -> bool) -> Option<Point> {
    if expired() || !candidate(p) {
        return None;
    }
    let sign = p.sense().sign();
    let mut x: Vec<_> = p
        .objective()
        .iter()
        .map(|c| f64::from(sign * c < 0.))
        .collect();

    let mut y = vec![0.; p.num_rows()];

    let mut seen = vec![false; x.len()];
    let mut flips = Vec::new();
    let rows = p.row_bounds();

    for (i, price) in y.iter_mut().enumerate() {
        if expired() {
            return None;
        }

        let (cols, values) = p.constraints().row(i);
        let mut load = 0.;

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;

            if std::mem::replace(&mut seen[j], true) {
                return None;
            }
            load += a * x[j];
        }

        let delta = load.clamp(rows.lower()[i], rows.upper()[i]) - load;

        if delta == 0. {
            continue;
        }
        if delta.fract() != 0. || delta.abs() > cols.len() as f64 {
            return None;
        }

        // Every useful flip moves the load by one and costs |c_j|.
        // The last selected cost supports both sides of the partition.
        let direction = delta.signum();

        flips.clear();

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;

            if a * (1. - 2. * x[j]) == direction {
                flips.push(j);
            }
        }

        let count = delta.abs() as usize;

        if count > flips.len() {
            return None;
        }

        let cost = |j: usize| p.objective()[j].abs();
        flips.select_nth_unstable_by(count - 1, |&j, &k| cost(j).total_cmp(&cost(k)));
        *price = direction * cost(flips[count - 1]);

        for &j in &flips[..count] {
            x[j] = 1. - x[j];
        }
    }

    (!expired()).then_some(Point { x, y })
}
