//! Try a bounded assignment search before allocating subset tables.
//! All charges use the same integer relaxation as the table fallback.

use super::{Bin, INF, JOBS, SCALE};

struct Packing<'a> {
    bins: &'a [Bin],
    previous: [usize; JOBS],
    spare: [[i64; 8]; JOBS],
    plan: [u64; JOBS],
    best: (i64, [u64; JOBS]),
    cutoff: i64,
    left: usize,
}

impl Packing<'_> {
    // The increase in positive excess is monotone as a bin fills.
    fn delta(&self, b: usize, j: usize) -> i64 {
        self.bins[b]
            .resources
            .iter()
            .zip(&self.spare[b])
            .map(|(r, &space)| ((r.weight[j] * SCALE) as i64 - space.max(0)).max(0))
            .sum()
    }

    // Equal empty bins are interchangeable until one receives a job.
    // Keep every copy in the lower bound but branch on just the first.
    fn redundant(&self, b: usize) -> bool {
        let prior = self.previous[b];
        b != prior && self.plan[prior] == 0
    }

    fn choose(&self, jobs: u64, empty: u32, cost: i64) -> Option<(usize, i64, [i64; JOBS])> {
        let only_empty = empty == jobs.count_ones();
        let m = self.bins.len();
        let mut floor = cost;
        let mut reserve = [INF; JOBS];
        let mut selected = 0;
        let mut regret = -1;
        let mut options = [INF; JOBS];
        let mut rest = jobs;

        while rest != 0 {
            let j = rest.trailing_zeros() as usize;
            rest &= rest - 1;
            let mut prices = [INF; JOBS];
            let mut min = INF;
            let mut next = INF;

            for (b, price) in prices[..m].iter_mut().enumerate() {
                if only_empty && self.plan[b] != 0 {
                    continue;
                }

                *price = self.delta(b, j);

                if self.redundant(b) {
                    continue;
                }

                if *price < min {
                    next = min;
                    min = *price;
                } else {
                    next = next.min(*price);
                }
            }

            floor += min;

            if floor >= self.cutoff {
                return None;
            }

            for (b, p) in prices[..m].iter_mut().enumerate() {
                *p -= min;
                reserve[b] = reserve[b].min(*p);
            }

            // Prefer a job whose second choice is expensive.
            if next - min > regret {
                regret = next - min;
                selected = j;
                options = prices;
            }
        }

        // Every still-empty bin needs a different job. Charging its
        // least premium independently is a lower bound even when two
        // bins would prefer the same job.
        for (b, x) in reserve[..m].iter_mut().enumerate() {
            if self.plan[b] != 0 {
                *x = 0;
            }

            floor += *x;

            if floor >= self.cutoff {
                return None;
            }
        }
        for b in 0..m {
            if self.redundant(b) {
                options[b] = INF;
            } else {
                options[b] -= reserve[b];
            }
        }
        Some((selected, floor, options))
    }

    // A scaled charge of zero certifies the relaxed optimum. If
    // rounding hid an excess, keep looking for a true zero within
    // the same work budget. One tick per term bounds the discrepancy.
    fn needs_slack(&self) -> bool {
        for (b, bin) in self.bins.iter().enumerate() {
            let jobs = self.plan[b];

            for (resource, &space) in bin.resources.iter().zip(&self.spare[b]) {
                if space > i64::from(jobs.count_ones()) {
                    continue;
                }

                let terms = resource
                    .weight
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| jobs & (1 << j) != 0)
                    .map(|(_, &v)| [v, 1.])
                    .chain([[-resource.capacity, 1.]]);

                if crate::pdlp::rounding::rounded_pairs(terms) > 0. {
                    return true;
                }
            }
        }
        false
    }

    fn search(&mut self, jobs: u64, empty: u32, cost: i64, stop: &impl Fn() -> bool) -> bool {
        if cost >= self.cutoff {
            return true;
        }
        if jobs == 0 {
            self.best = (cost, self.plan);
            self.cutoff = cost + i64::from(cost == 0 && self.needs_slack());
            return true;
        }
        if self.left == 0 || (self.left.is_multiple_of(64) && stop()) {
            return false;
        }
        self.left -= 1;
        let Some((selected, floor, mut options)) = self.choose(jobs, empty, cost) else {
            return true;
        };

        let m = self.bins.len();

        while let Some((b, &extra)) = options[..m].iter().enumerate().min_by_key(|(_, p)| **p) {
            if floor + extra >= self.cutoff {
                break;
            }

            options[b] = INF;
            let charge = self.delta(b, selected);
            let spare = self.spare[b];
            let was_empty = self.plan[b] == 0;

            for (r, sp) in self.bins[b].resources.iter().zip(&mut self.spare[b]) {
                *sp -= (r.weight[selected] * SCALE) as i64;
            }

            let bit = 1 << selected;
            self.plan[b] |= bit;
            let done = self.search(
                jobs ^ bit,
                empty - u32::from(was_empty),
                cost + charge,
                stop,
            );
            self.plan[b] ^= bit;
            self.spare[b] = spare;

            if !done {
                return false;
            }
        }
        true
    }
}

pub(super) fn solve(
    bins: &[Bin],
    limit: usize,
    stop: &impl Fn() -> bool,
) -> Option<(i64, [u64; JOBS])> {
    let mut packing = Packing {
        bins,
        previous: [0; JOBS],
        spare: [[0; 8]; JOBS],
        plan: [0; JOBS],
        best: (INF, [0; JOBS]),
        cutoff: INF,
        left: limit,
    };

    for (b, (bin, spare)) in bins.iter().zip(&mut packing.spare).enumerate() {
        let rows = &bin.resources;
        packing.previous[b] = (0..b)
            .rev()
            .find(|&k| {
                let other = &bins[k].resources;
                rows.len() == other.len()
                    && rows
                        .iter()
                        .zip(other)
                        .all(|(r, t)| r.weight == t.weight && r.capacity == t.capacity)
            })
            .unwrap_or(b);

        for (r, s) in bin.resources.iter().zip(spare) {
            *s = (r.capacity * SCALE).ceil() as i64;
        }
    }
    let all = (1_u64 << bins[0].column.len()) - 1;
    let done = packing.search(all, bins.len() as u32, 0, stop);
    (done || packing.best.0 == 0).then_some(packing.best)
}
