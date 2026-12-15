//! Select at most k disjoint sets. Each used resource can earn a
//! reward through a binary column equal to its total usage.

use super::{Incumbent, Instant, MilpSolution, Problem, Progress, Settings, binary, candidate};

mod proof;

const SCALE: i64 = 256;

struct Set {
    column: usize,
    resources: Vec<usize>,
    profit: i64,
}

pub(super) struct Packing {
    sets: Vec<Set>,
    limit: usize,
}

impl Packing {
    pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let a = p.constraints();
        let b = p.row_bounds();
        let costs = p.objective();

        if p.num_vars() > 32768
            || a.nnz() > 500_000
            || !binary(p, ids)
            || p.offset() != 0.
            || costs
                .iter()
                .any(|v| v.fract() != 0. || v.abs() > 1_000_000.)
        {
            return None;
        }

        let budget = b.upper().iter().position(|&u| u > 1. && u.is_finite())?;
        let (cols, weights) = a.row(budget);
        let limit = b.upper()[budget].floor() as usize;

        if b.lower()[budget] > 0. || limit >= cols.len() || weights.iter().any(|&a| a != 1.) {
            return None;
        }

        let profit = |j: usize| (-p.sense().sign() * costs[j]) as i64;

        let mut assigned = vec![false; p.num_vars()];

        let mut index = vec![usize::MAX; p.num_vars()];
        let mut sets = Vec::new();

        for &j in cols {
            let j = j as usize;
            assigned[j] = true;
            index[j] = sets.len();
            sets.push(Set {
                column: j,
                resources: Vec::new(),
                profit: profit(j),
            });
        }

        for i in 0..p.num_rows() {
            if i == budget {
                continue;
            }
            if b.lower()[i] != 0. || b.upper()[i] != 0. {
                return None;
            }
            let (cols, weights) = a.row(i);
            let k = weights.iter().position(|&v| v == -1.)?;
            let resource = cols[k] as usize;

            if std::mem::replace(&mut assigned[resource], true) {
                return None;
            }

            for (&j, &v) in cols.iter().zip(weights) {
                if j as usize == resource {
                    continue;
                }

                if v != 1. {
                    return None;
                }

                let set = sets.get_mut(index[j as usize])?;
                set.resources.push(resource);
                set.profit += profit(resource);
            }
        }

        assigned.iter().all(|&v| v).then_some(Self { sets, limit })
    }
}

struct Exchange<'a> {
    selected: Vec<&'a Set>,
    choices: Vec<(&'a Set, u64)>,
    occupied: Vec<bool>,
    gain: i64,
    remove: u64,
    insert: Vec<&'a Set>,
    work: usize,
}

impl<'a> Exchange<'a> {
    // Enumerate at most three mutually disjoint insertions. For each,
    // remove its conflicts and fill any remaining deficit by dropping
    // the cheapest selected sets. The mask is in increasing profit order.
    fn visit(
        &mut self,
        start: usize,
        depth: u32,
        conflicts: u64,
        profit: i64,
        added: &mut Vec<&'a Set>,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        for i in start..self.choices.len() {
            self.work = self.work.checked_sub(1)?;

            if self.work.is_multiple_of(4096) && stop() {
                return None;
            }
            let (set, mask) = self.choices[i];
            let lost = mask | conflicts;

            if lost.count_ones() > depth || set.resources.iter().any(|&r| self.occupied[r]) {
                continue;
            }
            added.push(set);
            let value = profit + set.profit;

            if lost.count_ones() as usize <= added.len() {
                let mut remove = lost;

                while (remove.count_ones() as usize) < added.len() {
                    remove |= remove + 1;
                }
                let mut bits = remove;
                let mut gain = value;

                while bits != 0 {
                    gain -= self.selected[bits.trailing_zeros() as usize].profit;
                    bits &= bits - 1;
                }
                if gain > self.gain {
                    self.gain = gain;
                    self.remove = remove;
                    self.insert.clone_from(added);
                }
            }
            if added.len() < depth as usize {
                for &r in &set.resources {
                    self.occupied[r] = true;
                }
                self.visit(i + 1, depth, lost, value, added, stop)?;

                for &r in &set.resources {
                    self.occupied[r] = false;
                }
            }
            added.pop();
        }
        Some(())
    }
}

fn improve(sets: &[Set], limit: usize, x: &mut [f64], stop: &impl Fn() -> bool) {
    if limit > 64 {
        return;
    }

    let mut work = 8_000_000;
    let mut depth = 1;

    while depth <= 3.min(limit as u32) && !stop() {
        let mut selected: Vec<_> = sets.iter().filter(|s| x[s.column] != 0.).collect();

        if selected.len() != limit {
            return;
        }

        selected.sort_by_key(|s| s.profit);
        let mut owner = vec![0u64; x.len()];

        for (k, set) in selected.iter().enumerate() {
            for &r in &set.resources {
                owner[r] = 1 << k;
            }
        }

        let mut choices: Vec<_> = sets
            .iter()
            .filter(|s| x[s.column] == 0. && s.profit > 0)
            .filter_map(|s| {
                let mask = s.resources.iter().fold(0, |m, &r| m | owner[r]);
                (mask.count_ones() <= depth).then_some((s, mask))
            })
            .collect();
        choices.sort_by_key(|(s, _)| -s.profit);
        let mut exchange = Exchange {
            selected,
            choices,
            occupied: vec![false; x.len()],
            gain: 0,
            remove: 0,
            insert: Vec::new(),
            work,
        };
        let complete = exchange.visit(0, depth, 0, 0, &mut Vec::with_capacity(3), stop);
        work = exchange.work;

        if exchange.gain == 0 {
            depth += 1;
        } else {
            for (i, s) in exchange.selected.iter().enumerate() {
                if exchange.remove & (1 << i) != 0 {
                    x[s.column] = 0.;

                    for &r in &s.resources {
                        x[r] = 0.;
                    }
                }
            }
            for s in exchange.insert {
                x[s.column] = 1.;

                for &r in &s.resources {
                    x[r] = 1.;
                }
            }
        }

        if complete.is_none() {
            break;
        }
    }
}

impl Packing {
    pub(super) fn strengthen(
        self,
        p: &Problem,
        ids: &[usize],
        start: Instant,
        settings: &Settings,
        result: &mut MilpSolution,
        report: &impl Fn(Progress),
    ) {
        let iterations = std::cell::Cell::new(0);
        let mut step = || {
            if iterations.get() == settings.iteration_limit || settings.expired(start) {
                return false;
            }
            iterations.set(iterations.get() + 1);
            true
        };

        if let Some((point, mut upper)) = self.trial(p, ids, &mut step, || settings.expired(start))
        {
            let sign = p.sense().sign();
            let best = (-sign * point.objective) as i64;
            result.incumbent = Some(point);
            result.first_incumbent_time = Some(start.elapsed());
            result.best_bound = Some(-sign * upper as f64);
            result.iterations = iterations.get();
            report(result.progress());

            proof::strengthen(self, p.num_vars(), best, &mut upper, &mut step);
            result.best_bound = Some(-sign * upper as f64);
        }

        result.iterations = iterations.get();
    }

    fn trial(
        &self,
        p: &Problem,
        ids: &[usize],
        step: &mut impl FnMut() -> bool,
        stop: impl Fn() -> bool,
    ) -> Option<(Incumbent, i64)> {
        let sets = &self.sets;
        let limit = self.limit;
        let n = p.num_vars();
        let mut prices = vec![0i64; n];

        let mut usage = vec![0i64; n];
        let mut order = Vec::with_capacity(sets.len());
        let mut upper = i64::MAX;
        let mut best = 0;

        let mut x = vec![0.; n];

        let mut trial = vec![0.; n];

        // Every disjoint selection pays at most the sum of all prices.
        // Its remaining profit is bounded by the k largest positive
        // surpluses, ignoring conflicts. Keep prices in units of 1/256.

        for round in 0..256 {
            if !step() {
                break;
            }

            order.clear();

            for (j, set) in sets.iter().enumerate() {
                let cost: i64 = set.resources.iter().map(|&r| prices[r]).sum();
                order.push((set.profit * SCALE - cost, j));
            }

            order.sort_unstable_by(|a, b| b.cmp(a));
            let mut bound: i64 = prices.iter().sum();

            usage.fill(0);

            for &(surplus, j) in order.iter().take(limit) {
                if surplus <= 0 {
                    break;
                }
                bound += surplus;

                for &r in &sets[j].resources {
                    usage[r] += 1;
                }
            }
            upper = upper.min(bound / SCALE);

            trial.fill(0.);

            let mut value = 0;
            let mut count = 0;

            for &(_, j) in &order {
                let set = &sets[j];

                if set.profit <= 0 || set.resources.iter().any(|&r| trial[r] != 0.) {
                    continue;
                }

                trial[set.column] = 1.;

                for &r in &set.resources {
                    trial[r] = 1.;
                }

                value += set.profit;
                count += 1;

                if count == limit {
                    break;
                }
            }

            if value > best {
                best = value;
                std::mem::swap(&mut trial, &mut x);
            }
            if best == upper {
                break;
            }

            let norm: i64 = usage
                .iter()
                .zip(&prices)
                .filter(|&(u, v)| *u > 0 || *v > 0)
                .map(|(&u, _)| (u - 1).pow(2))
                .sum();

            if norm == 0 {
                break;
            }
            let step = ((bound - best * SCALE) / norm / (1 + round / 32)).max(1);

            for (price, &u) in prices.iter_mut().zip(&usage) {
                *price = (*price + step * (u - 1)).clamp(0, 1_000_000 * SCALE);
            }
        }

        if upper == i64::MAX {
            return None;
        }

        if best < upper {
            improve(sets, limit, &mut x, &stop);
        }
        Some((candidate(p, x, ids, 0.)?, upper))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn only_a_three_way_swap_can_replace_rows_by_columns() {
        let sets: Vec<_> = (0..6)
            .map(|column| Set {
                column,
                profit: if column < 3 { 2 } else { 3 },
                resources: (0..3)
                    .map(|k| {
                        if column < 3 {
                            6 + 3 * column + k
                        } else {
                            6 + 3 * k + column - 3
                        }
                    })
                    .collect(),
            })
            .collect();

        let mut x = [1.; 15];
        x[3..6].fill(0.);
        improve(&sets, 3, &mut x, &|| true);
        assert_eq!(&x[..6], &[1., 1., 1., 0., 0., 0.]);
        improve(&sets, 3, &mut x, &|| false);
        assert_eq!(&x[..3], &[0.; 3]);
        assert_eq!(&x[3..], &[1.; 12]);
    }

    #[test]
    fn priced_bounds_bracket_every_four_set_three_resource_pattern() {
        for mask in 0..4096u32 {
            let mut entries: Vec<_> = (0..4).map(|j| (0, j, 1.)).collect();
            let costs = [4., -3., 2., 1., 7., -5., 8.];

            for r in 0..3 {
                entries.push((r + 1, 4 + r, -1.));

                for j in 0..4 {
                    if mask & (1 << (3 * j + r)) != 0 {
                        entries.push((r + 1, j, 1.));
                    }
                }
            }

            let p = Problem::maximize(
                costs.to_vec(),
                Csr::from_triplets(4, 7, entries).unwrap(),
                Bounds::new(vec![0.; 4], vec![2., 0., 0., 0.]).unwrap(),
                Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
            )
            .unwrap();

            let ids = [0, 1, 2, 3, 4, 5, 6];
            let (point, bound) = Packing::read(&p, &ids)
                .unwrap()
                .trial(&p, &ids, &mut || true, || false)
                .unwrap();

            let mut best = 0f64;

            'choice: for choice in 0..16u32 {
                if choice.count_ones() > 2 {
                    continue;
                }

                let mut used = 0;
                let mut value = 0.;

                for (j, c) in costs[..4].iter().enumerate() {
                    if choice & (1 << j) == 0 {
                        continue;
                    }
                    let resources = (mask >> (3 * j)) & 7;

                    if resources & used != 0 {
                        continue 'choice;
                    }
                    used |= resources;
                    value += c;
                }
                for (r, c) in costs[4..].iter().enumerate() {
                    if used & (1 << r) != 0 {
                        value += c;
                    }
                }
                best = best.max(value);
            }

            let model = Packing::read(&p, &ids).unwrap();

            for goal in [best as i64, best as i64 + 1] {
                let proved = proof::exclude(
                    &model.sets,
                    (0..4).collect(),
                    2,
                    goal,
                    vec![31; 7],
                    0,
                    &mut || true,
                );
                assert_eq!(
                    proved.is_some(),
                    goal > best as i64,
                    "mask {mask} goal {goal}"
                );
            }
            assert!(
                point.objective <= best && best <= bound as f64,
                "mask {mask}"
            );
        }
    }
}
