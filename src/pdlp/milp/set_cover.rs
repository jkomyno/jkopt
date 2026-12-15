//! Exchange sets under a decreasing cost ceiling. Repeatedly missed
//! demands gain weight, so later repairs favor hard-to-cover rows.

mod price;

use super::{Incumbent, Problem, candidate};

struct Walk {
    sets: Vec<Vec<usize>>,
    rows: Vec<Vec<u32>>,
    cost: Vec<i64>,
    total: i64,
    selected: Vec<usize>,
    last: Vec<usize>,
    count: Vec<usize>,
    // XOR of selected indices in each row identifies its sole
    // remaining set when the count drops from two to one.
    owners: Vec<usize>,
    loss: Vec<i64>,
    weight: Vec<i64>,
    missing: Vec<usize>,
    position: Vec<usize>,
}

impl Walk {
    fn read(p: &Problem) -> Option<Self> {
        let n = p.num_vars();

        if n > 100_000
            || p.num_rows() > 100_000
            || p.constraints().nnz() > 1_000_000
            || p.var_bounds().lower().iter().any(|&l| l != 0.)
        {
            return None;
        }

        let mut sets = vec![Vec::new(); n];
        let mut rows = Vec::new();

        let mut cost = vec![0; n];

        for (i, &l) in p.row_bounds().lower().iter().enumerate() {
            let (cols, v) = p.constraints().row(i);

            if l <= 0. && v.iter().all(|&x| x >= 0.) {
                continue;
            }

            if l != 1.
                || p.row_bounds().upper()[i].is_finite()
                || cols.is_empty()
                || cols.len() > 10_000
                || v.iter().any(|&x| x != 1.)
            {
                return None;
            }
            for &j in cols {
                let j = j as usize;
                let c = p.objective()[j] * p.sense().sign();

                if !(1. ..=10000.).contains(&c)
                    || c.fract() != 0.
                    || p.var_bounds().upper()[j] < 1.
                    || sets[j].len() >= 128
                {
                    return None;
                }
                cost[j] = c as i64;
                sets[j].push(rows.len());
            }
            rows.push(cols.to_vec());
        }

        let m = rows.len();

        if m < 3 || !sets.iter().any(|v| v.len() > 1) {
            return None;
        }

        Some(Self {
            sets,
            rows,
            cost,
            total: 0,
            selected: Vec::new(),
            last: vec![0; n],
            count: vec![0; m],
            owners: vec![0; m],
            loss: vec![0; n],
            weight: vec![1; m],
            missing: (0..m).collect(),
            position: (0..m).collect(),
        })
    }

    fn unit(&self) -> f64 {
        self.cost
            .iter()
            .copied()
            .filter(|&c| c > 0)
            .min()
            .unwrap_or(1) as f64
    }

    // Restrict only the repair choices. The independent certificate
    // still charges every set, and the LP keeps every column.
    fn restrict(&mut self, prices: &[f64]) {
        let slack = self
            .sets
            .iter()
            .zip(&self.cost)
            .map(|(set, &c)| set.iter().fold(c as f64, |v, &i| v - prices[i]))
            .collect::<Vec<_>>();

        let cutoff = self.unit() * 0.001;

        for row in &mut self.rows {
            if row.iter().any(|&j| slack[j as usize] <= cutoff) {
                row.retain(|&j| slack[j as usize] <= cutoff);
            }
        }
    }

    fn remove(&mut self, t: usize) -> Option<usize> {
        let mut best: Option<(usize, usize)> = None;
        let mut least = 0;

        for (k, &j) in self.selected.iter().enumerate() {
            let loss = self.loss[j];

            if best.is_none_or(|(_, h)| {
                (loss * self.cost[h], self.last[j]) < (least * self.cost[j], self.last[h])
            }) {
                best = Some((k, j));
                least = loss;
            }
        }

        let (k, j) = best?;
        self.selected.swap_remove(k);
        self.total -= self.cost[j];
        self.last[j] = t;
        self.loss[j] = 0;

        for &i in &self.sets[j] {
            self.count[i] -= 1;
            self.owners[i] ^= j;

            if self.count[i] == 1 {
                self.loss[self.owners[i]] += self.weight[i];
            } else if self.count[i] == 0 {
                self.position[i] = self.missing.len();
                self.missing.push(i);
            }
        }

        Some(j)
    }

    fn repair(&mut self, i: usize, skip: Option<usize>, t: usize) {
        let row = &self.rows[i];
        let mut best = row[0] as usize;
        let mut most = -1;

        for &j in row {
            let j = j as usize;

            if Some(j) == skip && row.len() > 1 {
                continue;
            }

            let gain = self.sets[j]
                .iter()
                .filter(|&&h| self.count[h] == 0)
                .map(|&h| self.weight[h])
                .sum::<i64>();

            if (gain * self.cost[best], self.last[best]) > (most * self.cost[j], self.last[j]) {
                most = gain;
                best = j;
            }
        }

        self.total += self.cost[best];
        self.selected.push(best);
        self.last[best] = t;

        for &h in &self.sets[best] {
            if self.count[h] == 1 {
                self.loss[self.owners[h]] -= self.weight[h];
            }
            self.owners[h] ^= best;
            self.count[h] += 1;

            if self.count[h] == 1 {
                self.loss[best] += self.weight[h];
                let k = self.position[h];
                self.missing.swap_remove(k);

                if let Some(&moved) = self.missing.get(k) {
                    self.position[moved] = k;
                }
            }
        }
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    advance: &mut impl FnMut() -> bool,
    stop: impl Fn() -> bool,
) -> Option<(Option<f64>, Option<Incumbent>)> {
    if stop() {
        return None;
    }

    let mut walk = Walk::read(p)?;
    let lower = walk.price(p, ids, advance).map(|(b, prices)| {
        walk.restrict(&prices);
        b
    });
    let target = lower.map(|b| b - p.sense().sign() * p.offset());
    let point = exchange(walk, p, ids, target, stop);
    Some((lower, point))
}

fn exchange(
    mut walk: Walk,
    p: &Problem,
    ids: &[usize],
    target: Option<f64>,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut state = 17_u64;
    let mut best = i64::MAX;
    let mut point = Vec::new();
    let mut stale = 0;
    let mut work = 1_000_000_000_usize;

    for t in 0..=500_000 {
        if walk.missing.is_empty() && walk.total < best {
            best = walk.total;
            point.clone_from(&walk.selected);

            if target == Some(best as f64) {
                break;
            }

            stale = 0;
        }
        if work == 0 || (t % 32 == 0 && stop()) || stale > 100 * walk.rows.len() {
            break;
        }
        stale += 1;
        let mut skip = None;

        if walk.total >= best - 1 {
            work = work.saturating_sub(walk.selected.len() + walk.missing.len());
            skip = walk.remove(t);

            for &i in &walk.missing {
                walk.weight[i] += 1;
            }
        }
        if walk.total < best && !walk.missing.is_empty() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let i = walk.missing[(state >> 32) as usize % walk.missing.len()];
            work = work.saturating_sub(walk.rows[i].len());
            walk.repair(i, skip, t);
        }
    }
    if point.is_empty() {
        return None;
    }

    let mut x = vec![0.; p.num_vars()];

    for j in point {
        x[j] = 1.;
    }
    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn replace_a_cheap_partial_cover_and_check_original_capacities() {
        // The first two rows favor the pair at cost one. Covering
        // the third separately costs two, as much as the full set.
        let ids = [0, 1, 2];

        for cap in [1., 0.] {
            let p = Problem::minimize(
                vec![1., 2., 2.],
                Csr::from_triplets(
                    4,
                    3,
                    [
                        (0, 0, 1.),
                        (1, 0, 1.),
                        (2, 1, 1.),
                        (0, 2, 1.),
                        (1, 2, 1.),
                        (2, 2, 1.),
                        (3, 2, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![1., 1., 1., f64::NEG_INFINITY],
                    vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, cap],
                )
                .unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap();
            assert!(trial(&p, &ids, &mut || true, || true).is_none());
            let point = trial(&p, &ids, &mut || false, || false).unwrap().1;

            if cap == 1. {
                let point = point.unwrap();
                assert_eq!(point.x, [0., 0., 1.]);
                assert_eq!(point.objective, 2.);
            } else {
                assert!(point.is_none());
            }
        }
    }
}
