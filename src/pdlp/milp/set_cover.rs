//! Exchange sets under a decreasing cost ceiling. Repeatedly missed
//! demands gain weight, so later repairs favor hard-to-cover rows.

pub(super) mod masks;
mod price;

use super::{Incumbent, Problem, assignment::bits, candidate};

const PRICED_ROWS_PER_SET: usize = 128;

fn demand(p: &Problem, i: usize) -> Option<&[u32]> {
    let (cols, values) = p.constraints().row(i);
    (p.row_bounds().lower()[i] == 1.
        && p.row_bounds().upper()[i] == f64::INFINITY
        && !cols.is_empty()
        && cols.len() <= 10_000
        && values.iter().all(|&a| a == 1.))
    .then_some(cols)
}

fn price(p: &Problem, j: usize) -> Option<u32> {
    let c = p.objective()[j] * p.sense().sign();
    ((1. ..=10_000.).contains(&c) && c.fract() == 0. && p.var_bounds().upper()[j] >= 1.)
        .then_some(c as u32)
}

// One exclusion bit per selection, up to 4 MiB and 32 bytes per input nonzero.
pub(super) fn small(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();

    if n > 25
        || p.num_rows() <= n
        || 1usize << n.saturating_sub(6) > p.constraints().nnz().saturating_mul(4)
        || !super::binary(p, ids)
        || stop()
    {
        return None;
    }

    demand(p, 0)?;

    // The first six purchases index bits within a word. Sort these
    // selections by price so the first available bit is cheapest.
    let prices = (0..n).map(|j| price(p, j)).collect::<Option<Vec<_>>>()?;
    let sum = |mask| bits(mask).map(|j| prices[j]).sum::<u32>();
    let mut low = (0..1 << n.min(6))
        .map(|mask| (sum(mask), mask))
        .collect::<Vec<_>>();
    low.sort_unstable();

    let mut subsets = [0u64; 64];

    for (mask, word) in subsets[..low.len()].iter_mut().enumerate() {
        for (k, &(_, choice)) in low.iter().enumerate() {
            if choice & !mask == 0 {
                *word |= 1 << k;
            }
        }
    }

    // The complement of a demand and all its subsets miss that row.
    // Mark the low subsets together, then propagate to the high ones.
    let full = (1usize << n) - 1;
    let mut excluded = vec![0u64; (full >> 6) + 1];

    for i in 0..p.num_rows() {
        if i % 1024 == 0 && stop() {
            return None;
        }

        let missed = demand(p, i)?.iter().fold(full, |s, &j| s & !(1 << j));
        excluded[missed >> 6] |= subsets[missed & 63];
    }

    for j in 6..n {
        if stop() {
            return None;
        }

        let bit = 1 << (j - 6);

        for block in excluded.chunks_exact_mut(2 * bit) {
            let (off, on) = block.split_at_mut(bit);

            for (a, b) in off.iter_mut().zip(on) {
                *a |= *b;
            }
        }
    }

    // Consecutive Gray codes differ at the lowest set bit of i.
    // Charge just that purchase. All 25 prices sum to at most 250,000.
    let mut total = 0;
    let mut best = (u32::MAX, 0);

    for i in 0..excluded.len() {
        if i % 4096 == 0 && stop() {
            return None;
        }
        let high = i ^ (i >> 1);

        if i > 0 {
            let j = i.trailing_zeros() as usize;

            if high & (1 << j) == 0 {
                total -= prices[6 + j];
            } else {
                total += prices[6 + j];
            }
        }

        let k = excluded[high].trailing_ones() as usize;

        if let Some(&(c, choice)) = low.get(k) {
            best = best.min((total + c, (high << 6) | choice));
        }
    }
    let (cost, mask) = best;

    if stop() || cost == u32::MAX {
        return None;
    }

    let x = (0..n).map(|j| f64::from(mask & (1 << j) != 0)).collect();
    let point = candidate(p, x, ids, 0.)?;
    (point.objective == p.offset() + p.sense().sign() * f64::from(cost)).then_some(point)
}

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
            if l <= 0. && p.constraints().row(i).1.iter().all(|&x| x >= 0.) {
                continue;
            }

            let cols = demand(p, i)?;

            for &j in cols {
                let j = j as usize;

                if sets[j].len() >= max_rows {
                    return None;
                }
                if sets[j].is_empty() {
                    cost[j] = i64::from(price(p, j)?);
                }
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

    #[test]
    fn packed_masks_match_direct_subset_pricing() {
        let mut pick = super::super::random_index(60827);

        for n in 1..=12 {
            let ids = (0..n).rev().collect::<Vec<_>>();
            let full = (1usize << n) - 1;

            for _ in 0..12 {
                let costs = (0..n).map(|_| pick(9) + 1).collect::<Vec<_>>();
                let rows = (0..2 * n + 1).map(|_| pick(full) + 1).collect::<Vec<_>>();
                let entries = rows
                    .iter()
                    .enumerate()
                    .flat_map(|(i, &r)| bits(r).map(move |j| (i, j, 1.)));

                let p = Problem::minimize(
                    costs.iter().map(|&c| c as f64).collect(),
                    Csr::from_triplets(rows.len(), n, entries).unwrap(),
                    Bounds::new(vec![1.; rows.len()], vec![f64::INFINITY; rows.len()]).unwrap(),
                    Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
                )
                .unwrap();

                let (price, mask) = (0..=full)
                    .filter(|m| rows.iter().all(|r| r & m != 0))
                    .map(|m| {
                        (
                            (0..n)
                                .filter(|j| m & (1 << j) != 0)
                                .map(|j| costs[j])
                                .sum::<usize>(),
                            m,
                        )
                    })
                    .min()
                    .unwrap();

                let point = small(&p, &ids, || false).unwrap();
                assert_eq!(point.objective, price as f64);

                for (j, &v) in point.x.iter().enumerate() {
                    assert_eq!(v, f64::from(mask & (1 << j) != 0));
                }
            }
        }
    }

    #[test]
    fn small_subsets_reject_partial_rows_prices_and_searches() {
        let ids = [2, 0, 1];
        // Three pairs, one duplicate. Buying columns 0 and 1 is cheapest.
        let a = Csr::from_triplets(
            4,
            3,
            (0..4).flat_map(|i| [(i, i % 3, 1.), (i, (i + 1) % 3, 1.)]),
        )
        .unwrap();

        let problem = |cap| {
            Problem::maximize(
                vec![-3., -4., -10.],
                a.clone(),
                Bounds::new(vec![1.; 4], vec![cap; 4]).unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap()
            .with_offset(20.5)
            .unwrap()
        };

        let mut p = problem(f64::INFINITY);
        let point = small(&p, &ids, || false).unwrap();
        assert_eq!(point.x, [1., 1., 0.]);
        assert_eq!(point.objective, 13.5);
        assert!(small(&p, &ids[..2], || false).is_none());
        assert!(small(&problem(1.), &ids, || false).is_none());

        let checks = std::cell::Cell::new(0);
        assert!(
            small(&p, &ids, || {
                checks.set(checks.get() + 1);
                checks.get() == 4
            })
            .is_none()
        );

        for v in [-0.5, -10001., 1.] {
            p.set_objective(vec![v, -4., -10.]).unwrap();
            assert!(small(&p, &ids, || false).is_none());
        }
    }
}
