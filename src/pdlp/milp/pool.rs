//! Separable knapsacks with a common pool of continuous capacity.
//! Unit row multipliers bound the cost of using any shared integer
//! column. On the remaining face only the total pooled capacity matters.

use super::{Incumbent, Problem, candidate};

#[derive(Default)]
struct Row {
    rhs: i64,
    item: Option<(usize, i64)>,
    slack: Option<(usize, i64)>,
}

impl Row {
    fn choice(&self, costs: &[i64], total: i64) -> Option<(i64, i64, i64)> {
        let (j, weight) = self.item?;
        let (k, step) = self.slack?;
        (0..=1)
            .map(|take| {
                let need = (take * weight - self.rhs - total).max(0);
                let units = (need + step - 1) / step;
                (take * costs[j] + units * costs[k], take, units)
            })
            .min()
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let vars = p.var_bounds();

    if ids.is_empty()
        || ids.len() >= n
        || n > 1024
        || m > 512
        || p.offset() != 0.
        || p.sense() != crate::Sense::Minimize
        || vars.lower().iter().any(|&v| v != 0.)
        || p.row_bounds().lower().iter().any(|v| v.is_finite())
        || stop()
    {
        return None;
    }

    // At most 512 rows, coefficients and costs bounded by 65535.
    // Even 131070 slack units per row keep the objective below 2^53.
    let integer = |&v: &f64| (v.fract() == 0. && v.abs() <= 65535.).then_some(v as i64);
    let costs: Vec<_> = p.objective().iter().map(integer).collect::<Option<_>>()?;

    let mut discrete = vec![false; n];

    for &j in ids {
        discrete[j] = true;
    }

    let mut caps = vars.upper().to_vec();
    let mut rows = Vec::new();

    let mut columns = vec![Vec::new(); n];

    for i in 0..m {
        let (js, vs) = p.constraints().row(i);
        let rhs = integer(&p.row_bounds().upper()[i])?;

        if let ([j], [1.]) = (js, vs) {
            let cap = &mut caps[*j as usize];
            *cap = cap.min(rhs as f64);
            continue;
        }

        let r = rows.len();
        rows.push(Row {
            rhs,
            ..Row::default()
        });

        for (&j, v) in js.iter().zip(vs) {
            columns[j as usize].push((r, integer(v)?));
        }
    }

    if rows.len() < 2 {
        return None;
    }

    // Add each (activity - rhs) <= 0 to the objective. All reduced
    // costs except those of the private binaries must be nonnegative.
    let mut lower = -rows.iter().map(|r| r.rhs).sum::<i64>();
    let mut penalty = i64::MAX;
    let mut pool = Vec::new();

    for (j, col) in columns.iter().enumerate() {
        let reduced = costs[j] + col.iter().map(|&(_, a)| a).sum::<i64>();

        if !discrete[j] {
            let cap = integer(&caps[j])?;

            if reduced < 0
                || cap < 0
                || col.len() != rows.len()
                || col.iter().any(|&(_, a)| a != -1)
                || pool.len() + cap as usize > 4096
            {
                return None;
            }
            pool.extend(std::iter::repeat_n(j, cap as usize));
        } else if let &[(i, a)] = col.as_slice() {
            if a > 0 && caps[j] == 1. {
                rows[i].item.replace((j, a)).is_none().then_some(())?;
                lower += reduced.min(0);
            } else if a < 0 && reduced >= 0 {
                rows[i].slack.replace((j, -a)).is_none().then_some(())?;
            } else {
                return None;
            }
        } else {
            if reduced < 0 {
                return None;
            }
            penalty = penalty.min(reduced);
        }
    }

    // Rounding total capacity down preserves every integral row RHS.
    // With integral caps the cheapest fill is a prefix of unit costs.
    pool.sort_unstable_by_key(|&j| costs[j]);
    let mut best = (i64::MAX, 0);
    let mut cost = 0;

    for t in 0..=pool.len() {
        if stop() {
            return None;
        }

        let mut value = cost;

        for row in &rows {
            value += row.choice(&costs, t as i64)?.0;
        }
        best = best.min((value, t));

        if let Some(&j) = pool.get(t) {
            cost += costs[j];
        }
    }

    if penalty != i64::MAX && lower + penalty < best.0 {
        return None;
    }

    // The row minimization relaxed slack upper bounds. Only a checked
    // original point attaining that lower bound certifies the optimum.
    let mut x = vec![0.; n];

    for &j in &pool[..best.1] {
        x[j] += 1.;
    }
    for row in &rows {
        let (_, take, units) = row.choice(&costs, best.1 as i64)?;
        x[row.item?.0] = take as f64;
        x[row.slack?.0] = units as f64;
    }

    candidate(p, x, ids, 0.).filter(|v| v.violation == 0. && v.objective == best.0 as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(reward: f64, cap: f64) -> Problem {
        Problem::minimize(
            vec![-4., -4., 3., 3., 2., -reward],
            Csr::from_triplets(
                3,
                6,
                [
                    (0, 0, 2.),
                    (0, 2, -3.),
                    (0, 4, -1.),
                    (0, 5, 5.),
                    (1, 1, 2.),
                    (1, 3, -3.),
                    (1, 4, -1.),
                    (1, 5, 5.),
                    (2, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![1., 1., cap]).unwrap(),
            Bounds::new(vec![0.; 6], vec![1., 1., 3., 3., 2., 1.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn exact_pool_allocation_requires_a_valid_exclusion_bound() {
        let ids = [0, 1, 2, 3, 5];
        let p = model(1., 1.);
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.x, [1., 1., 0., 0., 1., 0.]);
        assert_eq!(point.objective, -6.);
        assert_eq!(
            solve(&model(1., 0.), &ids, || false).unwrap().objective,
            -2.
        );
        assert!(solve(&model(15., 1.), &ids, || false).is_none());
        assert!(solve(&model(1., 0.5), &ids, || false).is_none());
        assert!(solve(&p, &ids, || true).is_none());
    }
}
