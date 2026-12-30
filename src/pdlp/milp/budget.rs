//! Tabu repair for binary choices with an explicit total-cost column.
//! Search on the underlying choice costs. A temporary budget overrun
//! is allowed inside the search, never in the returned incumbent.

use super::{Incumbent, Problem, candidate, random_index};

struct Limit {
    lo: i32,
    hi: i32,
    activity: i32,
    weight: i32,
}

impl Limit {
    fn error(&self, x: i32) -> i32 {
        (self.lo - x).max(x - self.hi).max(0)
    }
}

// One signed marginal price per distinct row and coefficient magnitude.
// Each column points into the same flat table. Reversing a move swaps
// the two adjacent entries without touching any incident columns.
struct Change {
    row: u16,
    magnitude: i16,
}

struct Choice {
    column: u16,
    until: u16,
    cost: i32,
    start: u32,
    end: u32,
}

impl Choice {
    fn delta(&self, edges: &[u32], fees: &[i32]) -> i32 {
        // The stored price is negative when this choice is already
        // selected. Dropping it reverses every signed row change.
        let swap = u32::from(self.cost < 0);
        let mut delta = self.cost;

        for &e in self.terms(edges) {
            delta += fees[(e ^ swap) as usize];
        }
        delta
    }

    fn terms<'a>(&self, edges: &'a [u32]) -> &'a [u32] {
        &edges[self.start as usize..self.end as usize]
    }
}

struct Repair {
    total: usize,
    choices: Vec<Choice>,
    rows: Vec<Limit>,
    changes: Vec<Change>,
    edges: Vec<u32>,
}

fn integer(v: f64) -> Option<i32> {
    let v = v.clamp(-1e6, 1e6);
    (v.fract() == 0.).then_some(v as i32)
}

impl Repair {
    fn read(p: &Problem, ids: &[usize], root: &[f64]) -> Option<Self> {
        let n = ids.len();
        let m = p.num_rows();
        let a = p.constraints();
        let vars = p.var_bounds();
        let total = p.objective().iter().position(|&v| v != 0.)?;

        if p.sense().sign() * p.objective()[total] <= 0.
            || !vars.upper()[total].is_finite()
            || ids
                .iter()
                .any(|&j| p.objective()[j] != 0. || vars.lower()[j] != 0. || vars.upper()[j] != 1.)
        {
            return None;
        }
        let bounds = p.row_bounds();
        let budget = (0..m).find(|&i| a.row(i).0.len() == n + 1)?;
        let costs = a.row(budget).1;

        if bounds.lower()[budget] != 0. || bounds.upper()[budget] != 0. || costs[total] != -1. {
            return None;
        }

        let count = ids.iter().map(|&j| root[j]).sum::<f64>();

        if count < 1. || count > n as f64 / 2. {
            return None;
        }

        // Count incidences directly from the CSR and reuse the counts
        // as write cursors. The budget contributes one term per column.
        let average = root[total] / count;
        let active = |&j: &usize| root[j] > 1e-8 || costs[j] < 1.5 * average;

        let mut next = vec![0u32; n + 1];

        for &j in a.col_idx() {
            next[j as usize] += 1;
        }
        if next[total] != 1 {
            return None;
        }

        let mut choices = Vec::with_capacity(ids.iter().copied().filter(active).count());
        let mut start = 0;

        for &j in ids {
            let cost = costs[j];

            if !(1. ..=1e6).contains(&cost) || cost.fract() != 0. {
                return None;
            }

            if !active(&j) {
                next[j] = u32::MAX;
                continue;
            }
            let end = start + next[j] - 1;
            choices.push(Choice {
                column: j as u16,
                cost: if root[j] > 0.5 {
                    -(cost as i32)
                } else {
                    cost as i32
                },
                until: 0,
                start,
                end,
            });
            next[j] = start;
            start = end;
        }
        if choices.is_empty() {
            return None;
        }

        let mut edges = vec![0; start as usize];
        let mut rows = Vec::with_capacity(m - 1);
        let mut changes = Vec::with_capacity(m - 1);

        for i in 0..m {
            if i == budget {
                continue;
            }

            let mut slot = [u32::MAX; 65];
            let mut activity = 0;
            let (cols, values) = a.row(i);

            for (&j, &v) in cols.iter().zip(values) {
                if v.abs() > 64. || v.fract() != 0. {
                    return None;
                }

                let j = j as usize;

                if next[j] == u32::MAX {
                    continue;
                }

                let magnitude = v.abs() as usize;

                if slot[magnitude] == u32::MAX {
                    slot[magnitude] = 2 * changes.len() as u32;
                    changes.push(Change {
                        row: rows.len() as u16,
                        magnitude: magnitude as i16,
                    });
                }
                edges[next[j] as usize] = slot[magnitude] + u32::from(v < 0.);
                next[j] += 1;

                if root[j] > 0.5 {
                    activity += v as i32;
                }
            }
            rows.push(Limit {
                lo: integer(bounds.lower()[i])?,
                hi: integer(bounds.upper()[i])?,
                activity,
                weight: 5,
            });
        }
        Some(Self {
            total,
            choices,
            rows,
            changes,
            edges,
        })
    }

    fn refresh(&self, fees: &mut [i32]) {
        // An activity has magnitude at most 4096 * 64. A weight
        // rises by at most 200, then decays by 10% every 100
        // steps. The score fits in i32 even for 2048 active rows.
        for (change, pair) in self.changes.iter().zip(fees.as_chunks_mut::<2>().0) {
            let r = &self.rows[change.row as usize];
            let price = r.error(r.activity);
            let a = i32::from(change.magnitude);
            pair[0] = r.weight * (r.error(r.activity + a) - price);
            pair[1] = r.weight * (r.error(r.activity - a) - price);
        }
    }

    fn flip(&mut self, i: usize) -> i64 {
        let c = &mut self.choices[i];
        let mut residual = 0;

        for &e in c.terms(&self.edges) {
            let change = &self.changes[e as usize / 2];
            let r = &mut self.rows[change.row as usize];
            let before = r.error(r.activity);
            let a = i32::from(change.magnitude);
            r.activity += if (e & 1 != 0) ^ (c.cost < 0) { -a } else { a };
            residual += i64::from(r.error(r.activity) - before);
        }
        c.cost = -c.cost;

        residual
    }

    fn improve(mut self, p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
        let mut value = self
            .choices
            .iter()
            .map(|c| i64::from((-c.cost).max(0)))
            .sum::<i64>();

        let mut residual = self
            .rows
            .iter()
            .map(|r| i64::from(r.error(r.activity)))
            .sum::<i64>();

        let mut best = None;
        let mut cutoff = p.var_bounds().upper()[self.total].floor();
        let mut random = random_index(12345678);
        let work = self.edges.len() + self.choices.len() + p.num_rows();

        let mut fees = vec![0; self.changes.len() * 2];

        for step in 0..(96_000_000 / work).min(25_000) {
            if step % 32 == 0 && stop() {
                break;
            }

            self.refresh(&mut fees);

            let mut pick = None;
            let mut score = i32::MAX;

            for (i, c) in self.choices.iter().enumerate() {
                if c.until as usize > step {
                    continue;
                }
                let delta = c.delta(&self.edges, &fees);

                if delta < score || (delta == score && random(2) == 0) {
                    pick = Some(i);
                    score = delta;
                }
            }
            let Some(i) = pick else {
                break;
            };

            // Raise prices at a local minimum and periodically relax
            // them to revisit previously tight rows.
            if score >= 0 {
                for r in &mut self.rows {
                    r.weight += 2 * r.error(r.activity).min(1);
                }
            }
            if step % 100 == 99 {
                for r in &mut self.rows {
                    r.weight = r.weight * 9 / 10;
                }
            }
            value += i64::from(self.choices[i].cost);
            self.choices[i].until = (step + 2 + random(6)) as u16;
            residual += self.flip(i);

            if residual == 0 && value as f64 <= cutoff {
                let mut x = vec![0.; p.num_vars()];
                x[self.total] = value as f64;

                for col in self.choices.iter() {
                    x[usize::from(col.column)] = f64::from(col.cost < 0);
                }
                if let Some(point) = candidate(p, x, ids, 0.) {
                    best = Some(point);
                    cutoff = value as f64 - 1.;
                }
            }
        }

        best
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    root: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = ids.len();

    if p.num_vars() != n + 1
        || !(16..=4096).contains(&n)
        || p.num_rows() > 2048
        || p.constraints().nnz() > 64_000
        || stop()
    {
        return None;
    }
    Repair::read(p, ids, root)?.improve(p, ids, stop)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn cached_prices_match_signed_row_activities_after_every_move() {
        let total = 5;
        let ids = (0..21).filter(|&j| j != total).rev().collect::<Vec<_>>();
        let mut hi = vec![1.; 21];
        let mut c = vec![0.; 21];
        c[total] = 1.;
        hi[total] = 500.;

        let mut rows = vec![(3, total, -1.)];
        let mut root = vec![0.; 21];

        for &j in &ids {
            root[j] = [0., 0.125, 0.25, 0.75][j % 4];
            let price = if j % 4 == 0 { 150. } else { j as f64 + 1. };
            root[total] += price * root[j];
            rows.push((3, j, price));

            for i in [0, 1, 2, 4, 5] {
                let v = [64., -1., 0., -64., 2., -2., 1.][(j + i * 3) % 7];

                if v != 0. {
                    rows.push((i, j, v));
                }
            }
        }

        let p = Problem::minimize(
            c,
            Csr::from_triplets(6, 21, rows).unwrap(),
            Bounds::new(
                vec![-20., -120., -3., 0., -40., -7.],
                vec![50., 45., -3., 0., 10., 90.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 21], hi).unwrap(),
        )
        .unwrap();
        let mut repair = Repair::read(&p, &ids, &root).unwrap();
        assert_eq!(repair.choices.len(), 14);
        let mut x = root.iter().map(|&v| f64::from(v > 0.5)).collect::<Vec<_>>();
        x[total] = 0.;
        let error = |i: usize, x: &[f64]| {
            let v = p.constraints().row_dot(i, x);
            (p.row_bounds().lower()[i] - v)
                .max(v - p.row_bounds().upper()[i])
                .max(0.) as i64
        };

        let mut fees = vec![0; 2 * repair.changes.len()];

        for step in 0..103 {
            for (i, row) in repair.rows.iter_mut().enumerate() {
                row.weight = ((step + i * 300) % 2001) as i32;
            }
            repair.refresh(&mut fees);

            for choice in &repair.choices {
                let j = usize::from(choice.column);
                let mut y = x.clone();
                y[j] = 1. - y[j];
                let price = |v: &[f64]| p.constraints().row_dot(3, v) as i64;
                let mut expected = price(&y) - price(&x);

                for (row, i) in repair.rows.iter().zip([0, 1, 2, 4, 5]) {
                    expected += i64::from(row.weight) * (error(i, &y) - error(i, &x));
                }
                assert_eq!(i64::from(choice.delta(&repair.edges, &fees)), expected);
            }
            let i = (step * 13) % repair.choices.len();
            let j = usize::from(repair.choices[i].column);
            let residual = |v: &[f64]| [0, 1, 2, 4, 5].iter().map(|&i| error(i, v)).sum::<i64>();
            let before = residual(&x);
            x[j] = 1. - x[j];
            assert_eq!(repair.flip(i), residual(&x) - before);
        }
    }

    #[test]
    fn total_is_rebuilt_from_the_selected_items_and_checked_against_the_cap() {
        let ids: Vec<_> = (0..16).collect();
        let mut cost = vec![0.; 17];
        cost[16] = 1.;
        let mut hi = vec![1.; 17];
        hi[16] = 2.;
        let entries = (0..16)
            .flat_map(|j| [(0, j, 1.), (1, j, if j < 2 { 1. } else { 3. })])
            .chain([(1, 16, -1.)]);

        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(2, 17, entries).unwrap(),
            Bounds::equal_to(vec![2., 0.]).unwrap(),
            Bounds::new(vec![0.; 17], hi.clone()).unwrap(),
        )
        .unwrap();

        let mut root = vec![0.125; 17];
        root[16] = 5.5;
        let stop = std::cell::Cell::new(0);
        let point = trial(&p, &ids, &root, || {
            stop.set(stop.get() + 1);
            stop.get() > 6
        })
        .unwrap();
        assert_eq!(point.x[16], 2.);
        assert_eq!(point.violation, 0.);
        hi[16] = 1.;
        p.set_var_bounds(Bounds::new(vec![0.; 17], hi).unwrap())
            .unwrap();
        assert!(
            trial(&p, &ids, &root, || {
                stop.set(stop.get() + 1);
                stop.get() > 12
            })
            .is_none()
        );
    }
}
