//! Primal search for equalities with private integer period counts.
//! Sample the shared variables on an integer grid. The grid and the
//! projected costs guide a candidate only and never restrict the LP.

mod group;
pub(super) mod shift;

use super::{Incumbent, Problem, candidate};

struct Row {
    residual: i64,
    period: i64,
    steps: i64,
    width: i64,
    slack: Option<(usize, i64)>,
    count: Option<(usize, i64)>,
    weight: i64,
    cost: i64,
}

impl Row {
    // For shared activity change d, choose k so residual - d + k*period
    // is closest to [0,width]. Round toward the nearest interval center
    // and clamp to the available periods. A tie can use either interval.
    fn fit(&self, d: i64) -> (i64, i64, i64) {
        let r = self.residual - d;
        let k = if self.steps == 0 {
            0
        } else {
            ((self.period + self.width - 2 * r).max(0) / (2 * self.period)).min(self.steps)
        };

        let v = r + k * self.period;
        let s = v.clamp(0, self.width);
        ((v - s).abs(), k, s)
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
    first: impl FnOnce(),
) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let b = p.row_bounds();
    let vars = p.var_bounds();

    if ids.is_empty() || ids.len() > m || n > 20_000 || m > 20_000 || a.nnz() > 100_000 || stop() {
        return None;
    }

    // Side rows may contain additional references to the private
    // columns. Only the equations drive proposals. Check every row
    // against the original bounds before accepting a point.
    let equations = (0..m)
        .filter(|&i| b.lower()[i] == b.upper()[i])
        .collect::<Vec<_>>();

    if equations.len() < ids.len()
        || vars
            .lower()
            .iter()
            .chain(vars.upper())
            .any(|v| v.fract() != 0. || v.abs() > 10_000.)
    {
        return None;
    }

    // At most 100,000 products of magnitude 10^8 across all equations.
    // Even 513 increments of 256 keep the aggregate penalty in i64.
    let mut cols = vec![Vec::new(); n];

    for (r, &i) in equations.iter().enumerate() {
        let rhs = b.lower()[i];

        if rhs.abs() > 10_000. || (rhs - rhs.round()).abs() > tolerance {
            return None;
        }

        let (js, vs) = a.row(i);

        for (&j, &v) in js.iter().zip(vs) {
            if v.fract() != 0. || v.abs() > 10_000. {
                return None;
            }
            cols[j as usize].push((r, v as i64));
        }
    }

    let mut free = vec![true; n];
    let mut x = vars.lower().to_vec();

    for &j in ids {
        if cols[j].len() != 1 || cols[j][0].1.abs() <= 1 || p.objective()[j] != 0. {
            return None;
        }
        free[j] = false;
    }

    // Keep penalties invariant under a change of currency. One unit
    // at the largest price initially costs four units of violation.
    let scale = p
        .objective()
        .iter()
        .map(|v| v.abs())
        .fold(0., f64::max)
        .max(f64::MIN_POSITIVE);

    let price = |j: usize| (p.sense().sign() * p.objective()[j] / scale * 1024.).round() as i64;
    let mut rows = Vec::with_capacity(m);

    for i in equations {
        let (js, vs) = a.row(i);
        let mut row = Row {
            residual: b.lower()[i].round() as i64,
            period: 1,
            steps: 0,
            width: 0,
            slack: None,
            count: None,
            weight: 256,
            cost: 0,
        };

        for (&j, &v) in js.iter().zip(vs) {
            let j = j as usize;
            let width = (vars.upper()[j] - vars.lower()[j]) as i64;

            if !free[j] {
                let direction = -v.signum() as i64;

                if row.count.replace((j, direction)).is_some() {
                    return None;
                }

                row.period = v.abs() as i64;
                row.steps = width;

                if direction < 0 {
                    x[j] = vars.upper()[j];
                }
            } else if v.abs() == 1. && cols[j].len() == 1 && width > row.width {
                row.width = width;
                row.slack = Some((j, v as i64));
            }
        }
        if let Some((j, v)) = row.slack {
            free[j] = false;
            row.cost = v * price(j);

            if v < 0 {
                x[j] = vars.upper()[j];
            }
        }
        row.residual -= a.row_dot(i, &x) as i64;
        rows.push(row);
    }

    let mut order: Vec<_> = (0..n)
        .filter(|&j| free[j] && x[j] < vars.upper()[j])
        .collect();

    if order.iter().any(|&j| vars.upper()[j] - x[j] > 128.) {
        return None;
    }

    let mut state = 71u32;
    let mut budget = 64_000_000usize;

    for _ in 0..512 {
        if stop() {
            return None;
        }

        for k in (1..order.len()).rev() {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            order.swap(k, state as usize % (k + 1));
        }

        for &j in &order {
            let column = &cols[j];
            let range = vars.lower()[j] as i64..=vars.upper()[j] as i64;
            let mut score = i64::MAX;
            let mut step = 0;

            for val in range {
                budget = budget.checked_sub(column.len() + 1)?;

                if stop() {
                    return None;
                }

                let d = val - x[j] as i64;
                let cost = column
                    .iter()
                    .map(|&(i, v)| {
                        let row = &rows[i];
                        let (error, _, slack) = row.fit(d * v);
                        row.weight * error + row.cost * slack
                    })
                    .sum::<i64>()
                    + d * price(j);

                if cost < score {
                    score = cost;
                    step = d;
                }
            }

            x[j] += step as f64;

            for &(i, v) in column {
                rows[i].residual -= step * v;
            }
        }

        let mut feasible = true;

        for row in &mut rows {
            if row.fit(0).0 != 0 {
                row.weight += 256;
                feasible = false;
            }
        }

        if feasible {
            break;
        }
    }

    let seed = restore(p, ids, tolerance, &rows, &x);

    if seed.is_some() {
        first();
    }

    order.sort_unstable();
    let grid = group::Grid {
        order: &order,
        cols: &cols,
        price,
        bounds: vars,
    };

    if grid.improve(&mut rows, &mut x, budget, &stop)
        && let Some(point) = restore(p, ids, tolerance, &rows, &x)
        && seed
            .as_ref()
            .is_none_or(|old| p.sense().sign() * (point.objective - old.objective) < 0.)
    {
        return Some(point);
    }

    seed
}

fn restore(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    rows: &[Row],
    x: &[f64],
) -> Option<Incumbent> {
    let mut x = x.to_vec();

    for row in rows {
        let (error, k, s) = row.fit(0);

        if error != 0 {
            return None;
        }

        if let Some((j, v)) = row.count {
            x[j] += (v * k) as f64;
        }
        if let Some((j, v)) = row.slack {
            x[j] += (v * s) as f64;
        }
    }
    candidate(p, x, ids, tolerance)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn nearest_bounded_period_matches_enumeration() {
        for period in 2..=9 {
            for width in 0..=12 {
                for steps in 0..=5 {
                    let row = Row {
                        residual: -7,
                        period,
                        steps,
                        width,
                        slack: None,
                        count: None,
                        weight: 1,
                        cost: 0,
                    };

                    for d in -70..=20 {
                        let (err, k, s) = row.fit(d);
                        assert!((0..=steps).contains(&k) && (0..=width).contains(&s));
                        assert_eq!(err, (row.residual - d + k * period - s).abs());
                        let exact = (0..=steps)
                            .flat_map(|q| {
                                (0..=width).map(move |v| (row.residual - d + q * period - v).abs())
                            })
                            .min()
                            .unwrap();
                        assert_eq!(err, exact);
                    }
                }
            }
        }
    }

    #[test]
    fn shift_both_events_on_a_fixed_link_and_keep_the_seed_if_a_side_row_blocks_it() {
        // The large price is on a fixed column. Moving either endpoint
        // alone costs more in penalties than its individual reward.
        let model = |limit| {
            Problem::minimize(
                vec![-1., -1., 64., 0.],
                Csr::from_triplets(
                    4,
                    4,
                    [
                        (0, 0, 1.),
                        (0, 1, -1.),
                        (0, 3, -5.),
                        (1, 0, 1.),
                        (1, 1, -1.),
                        (1, 2, 1.),
                        (2, 2, 1.),
                        (3, 0, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![0., 0., 0., f64::NEG_INFINITY], vec![0., 0., 0., limit]).unwrap(),
                Bounds::new(vec![-2., -2., 0., -1.], vec![2., 2., 0., 1.]).unwrap(),
            )
            .unwrap()
        };

        let mut reported = false;
        let point = trial(&model(2.), &[3], 0., || false, || reported = true).unwrap();
        assert!(reported);
        assert_eq!(point.x, [2., 2., 0., 0.]);
        assert_eq!(point.objective, -4.);
        let seed = trial(&model(-2.), &[3], 0., || false, || {}).unwrap();
        assert_eq!(seed.x, [-2., -2., 0., 0.]);
    }

    #[test]
    fn verify_the_grid_proposal_against_side_rows_and_the_unrounded_data() {
        let p = |cap| {
            Problem::minimize(
                vec![1.5, 0., 0., 0., 0.],
                Csr::from_triplets(
                    3,
                    5,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (0, 3, -5.),
                        (1, 0, 1.),
                        (1, 2, -1.),
                        (1, 4, 5.),
                        (2, 1, 2.),
                        (2, 3, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![-1. + 1e-12, 8., f64::NEG_INFINITY],
                    vec![-1. + 1e-12, 8., cap],
                )
                .unwrap(),
                Bounds::new(vec![0.; 5], vec![4., 2., 2., 2., 2.]).unwrap(),
            )
            .unwrap()
        };

        let ids = [3, 4];
        let point = trial(&p(1.), &ids, 1e-8, || false, || {}).unwrap();
        assert_eq!(point.x, [3., 1., 0., 1., 1.]);
        assert_eq!(point.objective, 4.5);
        assert!(point.violation > 0. && point.violation < 1e-8);
        assert!(trial(&p(1.), &ids, 0., || false, || {}).is_none());
        assert!(trial(&p(0.), &ids, 1e-8, || false, || {}).is_none());
    }

    #[test]
    fn restore_signed_periods_and_slacks_in_original_units() {
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0.],
            Csr::from_triplets(
                2,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 3, -5.),
                    (1, 0, 1.),
                    (1, 2, -1.),
                    (1, 4, 5.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![-1., 8.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![4., 2., 2., 2., 2.]).unwrap(),
        )
        .unwrap();
        let point = trial(&p, &[3, 4], 0., || false, || {}).unwrap();
        assert_eq!(point.x, [3., 1., 0., 1., 1.]);
        assert_eq!(point.violation, 0.);
        assert!(trial(&p, &[3, 4], 0., || true, || {}).is_none());
        assert!(trial(&p, &[0, 3, 4], 0., || false, || {}).is_none());
    }
}
