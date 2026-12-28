//! Exchange sets under a decreasing cost ceiling. Repeatedly missed
//! demands gain weight, so later repairs favor hard-to-cover rows.

mod price;

use super::{Incumbent, Problem, candidate};

const PRICED_ROWS_PER_SET: usize = 128;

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
    gains: Vec<i64>,
    weight: Vec<i64>,
    missing: Vec<usize>,
    position: Vec<usize>,
}

impl Walk {
    fn read(p: &Problem, max_rows: usize) -> Option<Self> {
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
                    || sets[j].len() >= max_rows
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
            gains: Vec::new(),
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

    fn repair(&mut self, i: usize, skip: Option<usize>, t: usize) -> usize {
        let row = &self.rows[i];
        let mut scanned = row.len();
        // A long set can contain thousands of already covered rows.
        // Price every choice from the remaining demands in one pass.
        if !self.gains.is_empty() {
            self.gains.fill(0);
            scanned += self.gains.len();
            for &h in &self.missing {
                scanned += self.rows[h].len();
                for &j in &self.rows[h] {
                    self.gains[j as usize] += self.weight[h];
                }
            }
        }

        let mut best = row[0] as usize;
        let mut most = -1;

        for &j in row {
            let j = j as usize;

            if Some(j) == skip && row.len() > 1 {
                continue;
            }

            let gain = if self.gains.is_empty() {
                self.sets[j]
                    .iter()
                    .filter(|&&h| self.count[h] == 0)
                    .map(|&h| self.weight[h])
                    .sum::<i64>()
            } else {
                self.gains[j]
            };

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
        scanned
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

    let mut walk = Walk::read(p, PRICED_ROWS_PER_SET)?;
    let lower = walk.price(p, ids, advance).map(|(b, prices)| {
        walk.restrict(&prices);
        b
    });
    let target = lower.map(|b| b - p.sense().sign() * p.offset());
    let point = exchange(walk, p, ids, target, 500_000, stop);
    Some((lower, point))
}

// Long sets make dual pricing and repeated repairs expensive. Wait until
// the root LP leaves a gap, then try a short exchange without pricing.
pub(super) fn long_sets(
    p: &Problem,
    ids: &[usize],
    bound: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() || !super::binary(p, ids) {
        return None;
    }
    let mut walk = Walk::read(p, usize::MAX)?;
    let longest = walk.sets.iter().map(Vec::len).max()?;
    if longest <= PRICED_ROWS_PER_SET {
        return None;
    }
    // A solution with k purchases has k(n-k) single exchanges, at
    // most floor(n^2/4). Limit the total visits to the longest set
    // and resets of the gain buffer to 2^24 entries each.
    let n = p.num_vars();
    walk.gains.resize(n, 0);
    let steps = (n / 2)
        .saturating_mul(n - n / 2)
        .min((1 << 24) / longest.max(n));
    let target = bound - p.sense().sign() * p.offset();
    exchange(walk, p, ids, Some(target), steps, stop)
}

fn exchange(
    mut walk: Walk,
    p: &Problem,
    ids: &[usize],
    target: Option<f64>,
    steps: usize,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut state = 17_u64;
    let mut best = i64::MAX;
    let mut point = Vec::new();
    let mut stale = 0;
    let long = !walk.gains.is_empty();
    let mut work = if long { 1 << 26 } else { 1_000_000_000_usize };

    for t in 0..=steps {
        if walk.missing.is_empty() && walk.total < best {
            best = walk.total;
            point.clone_from(&walk.selected);

            if target == Some(best as f64) {
                break;
            }

            stale = 0;
        }
        if work == 0 || ((long || t % 32 == 0) && stop()) || stale > 100 * walk.rows.len() {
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
            work = work.saturating_sub(walk.repair(i, skip, t));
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

    #[test]
    fn long_sets_skip_pricing_and_recheck_extra_constraints() {
        let ids = [0, 1, 2];
        let n = PRICED_ROWS_PER_SET + 1;
        let entries = (0..n)
            .flat_map(|i| [(i, i % 2, 1.), (i, 2, 1.)])
            .chain([(n, 2, 1.)]);
        let a = Csr::from_triplets(n + 1, 3, entries).unwrap();

        for cap in [1., 0.] {
            let mut lower = vec![1.; n + 1];
            let mut upper = vec![f64::INFINITY; n + 1];
            lower[n] = 0.;
            upper[n] = cap;
            let p = Problem::minimize(
                vec![1., 1., 1.],
                a.clone(),
                Bounds::new(lower, upper).unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap();

            assert!(trial(&p, &ids, &mut || panic!("unexpected pricing"), || false).is_none());
            assert!(long_sets(&p, &ids, 1., || true).is_none());
            assert!(long_sets(&p, &ids[..2], 1., || false).is_none());
            let point = long_sets(&p, &ids, 1., || false);
            if cap == 1. {
                let point = point.unwrap();
                assert_eq!(point.x, [0., 0., 1.]);
                assert_eq!(point.violation, 0.);
            } else {
                assert!(point.is_none());
            }
        }
    }
}
