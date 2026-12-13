//! Select one calendar per worker with exact day totals. Branch domains
//! are bitsets over immutable, sorted lists of (excess cost, work mask).

use super::{Prices, WIDTH};

// Extra fractional bits for re-pricing the finite lists. With <=128
// workers, 31 days, excess <=1023 and multipliers clamped to 2^24,
// all cost, demand and filtering arithmetic fits in i64.
const UNIT: i64 = 64;

pub(super) enum Outcome {
    Found(Vec<u32>),
    Impossible,
    Interrupted,
}

fn bits(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let index = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(index)
    })
}

fn reduced((cost, mask): (i64, u32), y: &Prices) -> i64 {
    bits(mask.into()).fold(cost * UNIT, |v, d| v - y[d])
}

// Choose an arbitrary reference mask in each domain. Modulo two, every
// attainable demand differs from their XOR by a sum of mask differences.
fn parity(lists: &[Vec<(i64, u32)>], domains: &[u64], demand: &Prices) -> bool {
    let mut rhs = demand
        .iter()
        .enumerate()
        .fold(0u32, |m, (d, n)| m | ((n & 1) as u32) << d);

    let mut basis = [0u32; WIDTH];

    for (list, &set) in lists.iter().zip(domains) {
        let first = list[set.trailing_zeros() as usize].1;
        rhs ^= first;

        for j in bits(set & (set - 1)) {
            let mut diff = list[j].1 ^ first;

            while diff != 0 {
                let pivot = &mut basis[diff.trailing_zeros() as usize];

                if *pivot == 0 {
                    *pivot = diff;
                    break;
                }
                diff ^= *pivot;
            }
        }
    }

    while rhs != 0 {
        let pivot = basis[rhs.trailing_zeros() as usize];

        if pivot == 0 {
            return false;
        }
        rhs ^= pivot;
    }
    true
}

fn propagate(lists: &[Vec<(i64, u32)>], domains: &mut [u64], demand: &Prices) -> bool {
    // Sum mandatory and possible coverage. Saturated day totals
    // determine every undecided worker's bit on that day.
    let mut bounds = Vec::with_capacity(domains.len());

    loop {
        bounds.clear();

        let mut lo = [0i64; WIDTH];
        let mut hi = [0i64; WIDTH];

        for (list, &set) in lists.iter().zip(domains.iter()) {
            let (mut all, mut any) = (u32::MAX, 0u32);

            for j in bits(set) {
                all &= list[j].1;
                any |= list[j].1;
            }
            bounds.push((all, any));

            for d in bits(all.into()) {
                lo[d] += 1;
            }

            for d in bits(any.into()) {
                hi[d] += 1;
            }
        }

        let (mut off, mut on) = (0, 0);

        for d in 0..WIDTH {
            if lo[d] > demand[d] || hi[d] < demand[d] {
                return false;
            }
            if lo[d] == demand[d] {
                off |= 1u32 << d;
            }
            if hi[d] == demand[d] {
                on |= 1u32 << d;
            }
        }

        let mut changed = false;

        for ((list, set), (all, any)) in lists
            .iter()
            .zip(domains.iter_mut())
            .zip(bounds.iter().copied())
        {
            let forbid = off & !all;
            let require = on & any;

            if (forbid & any) | (require & !all) == 0 {
                continue;
            }

            for j in bits(*set) {
                let m = list[j].1;

                if m & forbid != 0 || m & require != require {
                    *set &= !(1 << j);
                    changed = true;
                }
            }

            if *set == 0 {
                return false;
            }
        }

        if !changed {
            return true;
        }
    }
}

struct Search<'a> {
    lists: &'a [Vec<(i64, u32)>],
    demand: &'a Prices,
    limit: i64,
    nodes: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn branch(&mut self, mut domains: Vec<u64>, mut y: Prices, depth: usize) -> Outcome {
        if depth > 64 || self.nodes == 0 || (self.stop)() {
            return Outcome::Interrupted;
        }
        self.nodes -= 1;

        if !propagate(self.lists, &mut domains, self.demand) {
            return Outcome::Impossible;
        }

        let rounds = if depth == 0 { 500 } else { 64 };

        let mut freq = vec![[0u16; WIDTH]; domains.len()];
        let mut velocity = [0.; WIDTH];
        let mut best = i64::MIN;
        let mut prices = y;

        let mut plan = vec![0; domains.len()];

        let mut minima = vec![0; domains.len()];

        // Each update proposes another vector of day prices. Only the
        // exact integer lower bound at those prices can prune a branch.
        for round in 0..rounds {
            if round % 32 == 0 && (self.stop)() {
                return Outcome::Interrupted;
            }

            let mut value = y.iter().zip(self.demand).map(|(a, b)| a * b).sum::<i64>();
            let mut grad = *self.demand;

            for (w, &set) in domains.iter().enumerate() {
                let list = &self.lists[w];
                let (min, mask) = bits(set)
                    .map(|j| (reduced(list[j], &y), list[j].1))
                    .min()
                    .expect("nonempty domain");
                minima[w] = min;
                value += min;
                plan[w] = mask;

                for d in bits(mask.into()) {
                    grad[d] -= 1;
                    freq[w][d] += 1;
                }
            }

            if value > self.limit {
                return Outcome::Impossible;
            }

            if grad == [0; WIDTH] {
                return Outcome::Found(plan);
            }

            if value > best {
                best = value;
                prices = y;
            }

            // Any choice that alone spends more than the remaining
            // budget above this dual value cannot occur in a cover.
            if round % 4 == 0 {
                for ((list, set), &min) in self.lists.iter().zip(&mut domains).zip(&minima) {
                    for j in bits(*set) {
                        if reduced(list[j], &y) - min > self.limit - value {
                            *set &= !(1 << j);
                        }
                    }
                }
            }

            let mut norm = 0.;

            for (v, g) in velocity.iter_mut().zip(grad) {
                *v = 0.7 * *v + g as f64;
                norm += *v * *v;
            }

            if norm == 0. {
                break;
            }
            let step = if depth == 0 {
                UNIT as f64 * 500. * 0.001f64.powf(round as f64 / rounds as f64) / norm.sqrt()
            } else {
                0.7 * (self.limit - value) as f64 / norm
            };

            for (p, v) in y.iter_mut().zip(velocity) {
                *p = p
                    .saturating_add((step * v).round() as i64)
                    .clamp(-(1 << 24), 1 << 24);
            }
        }

        if !parity(self.lists, &domains, self.demand) {
            return Outcome::Impossible;
        }

        // Split a worker on a day that varied frequently across the
        // minimizers, favoring workers with few remaining calendars.
        let mut choice = None;
        let mut priority = 0.;

        for (w, (list, set)) in self.lists.iter().zip(&mut domains).enumerate() {
            let min = bits(*set)
                .map(|j| reduced(list[j], &prices))
                .min()
                .expect("filter retains a minimizer");

            let mut both = u32::MAX;
            let mut any = 0;

            for j in bits(*set) {
                if reduced(list[j], &prices) - min > self.limit - best {
                    *set &= !(1 << j);
                    continue;
                }
                both &= list[j].1;
                any |= list[j].1;
            }

            for d in bits((both ^ any).into()) {
                let f = freq[w][d];
                let score = f64::from(1 + f.min(rounds - f)) / f64::from(set.count_ones()).sqrt();

                if score > priority {
                    priority = score;
                    choice = Some((w, d, 2 * f >= rounds));
                }
            }
        }
        let Some((w, d, on)) = choice else {
            // Filtering can reduce the domains to a single assignment.
            // Re-evaluate it before ruling it out.
            let mut need = *self.demand;
            let mut cost = 0;

            for (w, &set) in domains.iter().enumerate() {
                let (v, m) = self.lists[w][set.trailing_zeros() as usize];
                cost += v * UNIT;
                plan[w] = m;

                for d in bits(m.into()) {
                    need[d] -= 1;
                }
            }
            return if need == [0; WIDTH] && cost <= self.limit {
                Outcome::Found(plan)
            } else {
                Outcome::Impossible
            };
        };

        let mut other = domains.clone();

        for j in bits(domains[w]) {
            if (self.lists[w][j].1 >> d & 1 != 0) == on {
                other[w] &= !(1 << j);
            } else {
                domains[w] &= !(1 << j);
            }
        }
        // Both nonempty sides must be exhausted to prove impossibility.
        match self.branch(domains, prices, depth + 1) {
            Outcome::Impossible => self.branch(other, prices, depth + 1),
            result => result,
        }
    }
}

pub(super) fn solve(
    lists: &[Vec<(i64, u32)>],
    demand: &Prices,
    limit: i64,
    stop: &impl Fn() -> bool,
) -> Outcome {
    if lists.iter().any(|v| v.is_empty() || v.len() > 64) {
        return Outcome::Interrupted;
    }

    let domains = lists
        .iter()
        .map(|list| u64::MAX >> (64 - list.len()))
        .collect();

    let mut search = Search {
        lists,
        demand,
        limit: limit * UNIT,
        nodes: 1024,
        stop,
    };
    search.branch(domains, [0; WIDTH], 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn saturated_days_force_other_days_until_stable() {
        let lists = [
            vec![(0, 0), (0, 3)],
            vec![(0, 2), (0, 4)],
            vec![(0, 0), (0, 4)],
        ];

        let mut demand = [0; WIDTH];
        demand[..3].fill(1);

        let mut sets = [3; 3];
        assert!(propagate(&lists, &mut sets, &demand));
        assert_eq!(sets, [2, 2, 1]);
        demand[2] = 0;
        assert!(!propagate(&lists, &mut [3; 3], &demand));
    }

    #[test]
    fn parity_rejects_a_fractional_cover_and_limits_do_not_prove_infeasibility() {
        // Half of each pair covers all three days. Whole pairs can
        // only cover an even total number of days.
        let lists = [3, 5, 6].map(|m| vec![(0, 0), (0, m)]);
        let mut demand = [0; WIDTH];
        demand[..3].fill(1);
        assert!(!parity(&lists, &[3; 3], &demand));
        assert!(matches!(
            solve(&lists, &demand, 0, &|| true),
            Outcome::Interrupted
        ));
        assert!(matches!(
            solve(&lists, &demand, 0, &|| false),
            Outcome::Impossible
        ));
    }

    #[test]
    fn day_branches_match_exhaustive_minimum_across_small_pools() {
        let mut seed = 293u32;
        let mut draw = || {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            seed
        };

        for _ in 0..128 {
            let mut lists = vec![];
            let mut demand = [0; WIDTH];

            for _ in 0..4 {
                let mut list: Vec<_> = (0..4)
                    .map(|_| (i64::from(draw() % 1024), (draw() % 16) << 27))
                    .collect();
                list.sort_unstable_by_key(|p| (p.1, p.0));
                list.dedup_by_key(|p| p.1);
                list.sort_unstable();

                for d in bits(list[draw() as usize % list.len()].1.into()) {
                    demand[d] += 1;
                }
                lists.push(list);
            }

            let mut minimum = i64::MAX;

            for a in &lists[0] {
                for b in &lists[1] {
                    for c in &lists[2] {
                        for d in &lists[3] {
                            let mut sum = [0; WIDTH];

                            for day in [a, b, c, d].into_iter().flat_map(|p| bits(p.1.into())) {
                                sum[day] += 1;
                            }
                            if sum == demand {
                                minimum = minimum.min(a.0 + b.0 + c.0 + d.0);
                            }
                        }
                    }
                }
            }

            let Outcome::Found(plan) = solve(&lists, &demand, minimum, &|| false) else {
                panic!("missed exact cover");
            };

            let mut cost = 0;
            let mut covered = [0; WIDTH];

            for (list, m) in lists.iter().zip(plan) {
                cost += list.iter().find(|p| p.1 == m).unwrap().0;

                for d in bits(m.into()) {
                    covered[d] += 1;
                }
            }
            assert_eq!(covered, demand);
            assert_eq!(cost, minimum);
            assert!(matches!(
                solve(&lists, &demand, minimum - 1, &|| false),
                Outcome::Impossible
            ));
        }
    }
}
