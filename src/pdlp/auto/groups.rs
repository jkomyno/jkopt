//! Eliminate one variable per disjoint sum equality before revised simplex.
//! The original model remains available for verification and fallback.

use super::{Instant, Point, Problem, Settings, Status, simplex};
use crate::{Bounds, Csr};

pub(super) fn candidate(p: &Problem) -> bool {
    let (m, n) = (p.num_rows(), p.num_vars());
    let rows = p.row_bounds();
    m >= 128
        && n >= m
        && p.constraints().nnz() / n <= 6
        && rows.lower() != rows.upper()
        && rows
            .lower()
            .iter()
            .zip(rows.upper())
            .filter(|(l, u)| l == u)
            .count()
            > m / 2
        && p.var_bounds().lower().iter().all(|&v| v == 0.)
        && p.var_bounds()
            .upper()
            .iter()
            .all(|&v| v == 0. || v.is_infinite())
}

struct Group {
    row: usize,
    pivot: usize,
    scale: f64,
    total: f64,
}

struct Reduction {
    reduced: Problem,
    columns: Csr<f64>,
    rows: Vec<usize>,
    cols: Vec<usize>,
    groups: Vec<Group>,
    totals: Vec<(usize, usize)>,
}

impl Reduction {
    fn new(p: &Problem, expired: impl Fn() -> bool) -> Option<Self> {
        let (m, n) = (p.num_rows(), p.num_vars());
        let a = p.constraints();
        let columns = a.transpose();
        let bounds = p.row_bounds();
        let vars = p.var_bounds();
        let sign = p.sense().sign();
        let mut costs: Vec<_> = p.objective().iter().map(|c| sign * c).collect();
        let mut offset = sign * p.offset();
        let mut lo = bounds.lower().to_vec();
        let mut hi = bounds.upper().to_vec();
        let mut upper = vars.upper().to_vec();

        let mut remove = vec![false; m];

        // A nonnegative total t = sum a_j x_j with no other occurrences
        // can be charged directly to its constituents when all a_j >= 0.
        let mut totals = Vec::new();

        for i in 0..m {
            if lo[i] != 0. || hi[i] != 0. {
                continue;
            }
            let (idx, values) = a.row(i);
            let Some(t) = values.iter().position(|&v| v == -1.) else {
                continue;
            };
            let j = idx[t] as usize;

            if columns.row(j).0.len() != 1
                || !upper[j].is_infinite()
                || values.iter().filter(|&&v| v < 0.).count() != 1
            {
                continue;
            }
            for (&k, &v) in idx.iter().zip(values) {
                if k as usize != j {
                    costs[k as usize] += v * costs[j];
                }
            }

            upper[j] = 0.;
            remove[i] = true;
            totals.push((i, j));
        }

        // Choose the cheapest live column as the residual amount. Other
        // choices now cost the premium above this group's minimum.
        let mut groups = Vec::new();

        let mut owner = vec![None; n];

        for i in 0..m {
            if i % 256 == 0 && expired() {
                return None;
            }
            if lo[i] != hi[i] || lo[i] < 0. {
                continue;
            }
            let (idx, values) = a.row(i);
            let Some(&scale) = values.first() else {
                continue;
            };

            if scale <= 0. || values.iter().any(|&v| v != scale) {
                continue;
            }

            let live = || {
                idx.iter()
                    .map(|&j| j as usize)
                    .filter(|&j| vars.upper()[j] > 0.)
            };
            let Some(pivot) = live().min_by(|&j, &k| costs[j].total_cmp(&costs[k])) else {
                continue;
            };

            let total = hi[i] / scale;

            if !total.is_finite() {
                return None;
            }
            // With only one remaining variable the row becomes a bound.
            remove[i] = live().count() <= 2 || total == 0.;

            for j in live() {
                if owner[j].replace(groups.len()).is_some() {
                    return None;
                }
                if remove[i] {
                    upper[j] = total;
                }
            }
            groups.push(Group {
                row: i,
                pivot,
                scale,
                total,
            });
            upper[pivot] = 0.;
            lo[i] = f64::NEG_INFINITY;
        }
        if groups.len() < m / 2 || expired() {
            return None;
        }

        // Substitute x_p = total - sum x_j into the coupling rows.
        for group in &groups {
            offset += costs[group.pivot] * group.total;
            let (idx, values) = columns.row(group.pivot);

            for (&i, &v) in idx.iter().zip(values) {
                let i = i as usize;

                if i != group.row {
                    lo[i] -= v * group.total;
                    hi[i] -= v * group.total;
                }
            }
        }

        let rows: Vec<_> = (0..m).filter(|&i| !remove[i]).collect();
        let cols: Vec<_> = (0..n).filter(|&j| upper[j] > 0.).collect();

        let mut index = vec![0; m];

        for (r, &i) in rows.iter().enumerate() {
            index[i] = r;
        }

        let mut entries = Vec::with_capacity(a.nnz());

        for (k, &j) in cols.iter().enumerate() {
            if k % 256 == 0 && expired() {
                return None;
            }

            let mut add = |col, sign, skip| {
                let (idx, values) = columns.row(col);

                for (&i, &v) in idx.iter().zip(values) {
                    let i = i as usize;

                    if !remove[i] && i != skip {
                        entries.push((index[i], k, v * sign));
                    }
                }
            };
            add(j, 1., m);

            if let Some(g) = owner[j] {
                let group = &groups[g];
                costs[j] -= costs[group.pivot];
                // Keep the sum inequality expressing x_p >= 0.
                add(group.pivot, -1., group.row);
            }

            if entries.len() > a.nnz().saturating_mul(2) {
                return None;
            }
        }

        let reduced = Problem::minimize(
            cols.iter().map(|&j| costs[j]).collect(),
            Csr::from_triplets(rows.len(), cols.len(), entries).ok()?,
            Bounds::new(
                rows.iter().map(|&i| lo[i]).collect(),
                rows.iter().map(|&i| hi[i]).collect(),
            )
            .ok()?,
            Bounds::new(
                vec![0.; cols.len()],
                cols.iter().map(|&j| upper[j]).collect(),
            )
            .ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;

        Some(Self {
            reduced,
            columns,
            rows,
            cols,
            groups,
            totals,
        })
    }

    fn recover(&self, p: &Problem, primal: Vec<f64>, dual: Vec<f64>) -> Point {
        let mut x = vec![0.; p.num_vars()];

        let mut y = vec![0.; p.num_rows()];

        for (&j, v) in self.cols.iter().zip(primal) {
            x[j] = v;
        }
        for (&i, v) in self.rows.iter().zip(dual) {
            y[i] = v;
        }

        let cost = |j: usize| p.sense().sign() * p.objective()[j];
        let a = p.constraints();

        for &(i, j) in &self.totals {
            y[i] = -cost(j);
        }

        for group in &self.groups {
            let i = group.row;
            let idx = a.row(i).0;
            group.restore_sum(idx, &mut x);

            // The largest feasible group price is the minimum adjusted
            // unit cost. This also recovers prices for rows folded into
            // variable bounds. Fixed zeros impose no dual restriction.
            let live = || {
                idx.iter()
                    .map(|&j| j as usize)
                    .filter(|&j| p.var_bounds().upper()[j] > 0.)
            };

            y[i] = 0.;
            y[i] = live()
                .map(|j| cost(j) - self.columns.row_dot(j, &y))
                .fold(f64::INFINITY, f64::min)
                / group.scale;

            // Rounding in Aᵀy can put a tight price just above its cost.
            for j in live() {
                if self.columns.row_dot(j, &y) > cost(j) {
                    y[i] = y[i].next_down();
                }
            }
        }
        for &(i, j) in &self.totals {
            x[j] = a.row_dot(i, &x);
        }
        Point { x, y }
    }
}

impl Group {
    fn restore_sum(&self, idx: &[u32], x: &mut [f64]) {
        x[self.pivot] = self.total - idx.iter().map(|&j| x[j as usize]).sum::<f64>();
        // Clamping tiny negative amounts can add excess mass. Project
        // onto the sum hyperplane on the positive support, then clip.
        let mut sum = 0.;
        let mut support = 0_u32;

        for &j in idx {
            let v = &mut x[j as usize];
            *v = v.max(0.);

            if *v > 0. {
                support += 1;
                sum += *v;
            }
        }

        if sum > self.total {
            let change = (sum - self.total) / f64::from(support);

            for &j in idx {
                let v = &mut x[j as usize];
                *v = (*v - change).max(0.);
            }
        }
    }
}

pub(super) fn solve(
    p: &Problem,
    opts: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Point> {
    let expired = || opts.expired(start);
    let reduction = Reduction::new(p, expired)?;

    if expired() {
        return None;
    }

    let q = &reduction.reduced;

    if let Some(point) = super::corner::trial(q, opts, start, iterations) {
        return Some(reduction.recover(p, point.x, point.y));
    }
    if expired() || *iterations >= opts.iteration_limit {
        return None;
    }

    let mut s = simplex::Simplex::new(q).ok()?;
    let result = s.solve_after(q, opts, start, *iterations);
    *iterations = result.iterations;

    (result.status == Status::Optimal).then(|| reduction.recover(p, result.x, result.y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Solver;

    #[test]
    fn recovers_scaled_sums_prices_and_a_shared_total() {
        // Maximize 3t + y + 2v + w + 7 where t = x + u, x + y = 2,
        // u + v + w = 3, and t <= 4. Reducing the first group leaves
        // y <= 2. The second leaves v + w <= 3. The optimal unit of
        // capacity to release comes from u.
        let lp = Problem::maximize(
            vec![0., 1., 0., 2., 1., 3., 100.],
            Csr::from_triplets(
                4,
                7,
                [
                    (0, 0, 2.),
                    (0, 1, 2.),
                    (0, 6, 2.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (1, 4, 1.),
                    (2, 0, 1.),
                    (2, 2, 1.),
                    (2, 5, -1.),
                    (3, 0, 1.),
                    (3, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![4., 3., 0., f64::NEG_INFINITY], vec![4., 3., 0., 4.]).unwrap(),
            Bounds::new(vec![0.; 7], [vec![f64::INFINITY; 6], vec![0.]].concat()).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();
        let reduction = Reduction::new(&lp, || false).unwrap();
        assert_eq!(reduction.reduced.num_rows(), 2);
        assert_eq!(reduction.reduced.num_vars(), 3);
        let result = Solver::new_simplex(&reduction.reduced, Settings::default())
            .unwrap()
            .solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.objective, -21.);
        let point = reduction.recover(&lp, result.x, result.y);
        assert_eq!(point.x, [2., 0., 2., 1., 0., 4., 0.]);
        assert_eq!(point.y, [-1., -2., 3., -1.]);
        assert_eq!(lp.objective_value(&point.x), 21.);
    }

    #[test]
    fn overlapping_choices_cannot_be_eliminated_independently() {
        let lp = Problem::minimize(
            vec![1.; 3],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![1., 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        assert!(Reduction::new(&lp, || false).is_none());
    }

    #[test]
    fn remove_roundoff_excess_on_the_positive_support_only() {
        let group = Group {
            row: 0,
            pivot: 0,
            scale: 1.,
            total: 2.,
        };

        let excess = 8. * f64::EPSILON;
        let mut x = [0., 1. + excess, 1. + excess, 0.];
        group.restore_sum(&[0, 1, 2, 3], &mut x);
        assert_eq!(x, [0., 1., 1., 0.]);
    }
}
