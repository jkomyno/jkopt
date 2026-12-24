//! Primal search for equalities with private integer period counts.
//! Sample the shared variables on an integer grid. The grid and the
//! projected costs guide a candidate only and never restrict the LP.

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

pub(super) fn trial(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let b = p.row_bounds();
    let vars = p.var_bounds();

    if ids.is_empty()
        || ids.len() > m
        || n > 20_000
        || m > 20_000
        || a.nnz() > 100_000
        || b.lower() != b.upper()
        || stop()
    {
        return None;
    }

    // At most 100,000 products of magnitude 10^8 across all rows.
    // Row activities fit exactly in binary64 and even after 512 weight
    // increases their aggregate penalty fits in i64.
    if b.lower()
        .iter()
        .chain(a.values())
        .chain(vars.lower())
        .chain(vars.upper())
        .chain(p.objective())
        .any(|v| v.fract() != 0. || v.abs() > 10_000.)
    {
        return None;
    }

    let mut free = vec![true; n];
    let cols = a.transpose();
    let mut x = vars.lower().to_vec();

    for &j in ids {
        if cols.row(j).0.len() != 1 || cols.row(j).1[0].abs() <= 1. || p.objective()[j] != 0. {
            return None;
        }
        free[j] = false;
    }

    let price = |j: usize| 4 * (p.sense().sign() * p.objective()[j]) as i64;
    let mut rows = Vec::with_capacity(m);

    for i in 0..m {
        let (js, vs) = a.row(i);
        let mut row = Row {
            residual: b.lower()[i] as i64,
            period: 1,
            steps: 0,
            width: 0,
            slack: None,
            count: None,
            weight: 1,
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
            } else if v.abs() == 1. && cols.row(j).0.len() == 1 && width > row.width {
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
            let (js, vs) = cols.row(j);
            let range = vars.lower()[j] as i64..=vars.upper()[j] as i64;
            let mut score = i64::MAX;
            let mut step = 0;

            for val in range {
                budget = budget.checked_sub(js.len() + 1)?;

                if stop() {
                    return None;
                }

                let d = val - x[j] as i64;
                let cost = js
                    .iter()
                    .zip(vs)
                    .map(|(&i, &v)| {
                        let row = &rows[i as usize];
                        let (error, _, slack) = row.fit(d * v as i64);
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

            for (&i, &v) in js.iter().zip(vs) {
                rows[i as usize].residual -= step * v as i64;
            }
        }

        let mut feasible = true;

        for row in &mut rows {
            if row.fit(0).0 != 0 {
                row.weight += 1;
                feasible = false;
            }
        }

        if feasible {
            for row in &rows {
                let (_, k, s) = row.fit(0);

                if let Some((j, v)) = row.count {
                    x[j] += (v * k) as f64;
                }
                if let Some((j, v)) = row.slack {
                    x[j] += (v * s) as f64;
                }
            }
            return candidate(p, x, ids, 0.);
        }
    }
    None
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
        let point = trial(&p, &[3, 4], || false).unwrap();
        assert_eq!(point.x, [3., 1., 0., 1., 1.]);
        assert_eq!(point.violation, 0.);
        assert!(trial(&p, &[3, 4], || true).is_none());
        assert!(trial(&p, &[0, 3, 4], || false).is_none());
    }
}
