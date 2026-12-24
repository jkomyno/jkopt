//! Partition jobs into prescribed group sizes. Each resource pays for
//! the maximum group load above its allowance. All groups must have
//! identical weights on each resource, and all but one have equal size.

use super::{Incumbent, Problem, candidate};
use crate::Sense;

const WIDTH: usize = 32;

type Loads = [u8; WIDTH];

struct Model {
    first_size: usize,
    // columns[group][job], with the exceptional group first.
    columns: Vec<Vec<usize>>,
    peaks: Vec<usize>,
    allowance: Loads,
    floor: Loads,
    weights: Vec<Loads>,
}

fn byte(x: f64) -> Option<u8> {
    (x == (x as u8) as f64).then_some(x as u8)
}

impl Model {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let resources = n.checked_sub(ids.len())?;

        if !(1..=WIDTH).contains(&resources)
            || ids.len() > 5 * WIDTH
            || p.sense() != Sense::Minimize
            || p.offset() != 0.
        {
            return None;
        }
        let vars = p.var_bounds();

        let mut binary = vec![false; n];

        for &j in ids {
            if vars.lower()[j] != 0. || vars.upper()[j] != 1. || p.objective()[j] != 0. {
                return None;
            }
            binary[j] = true;
        }

        let peaks: Vec<_> = (0..n).filter(|&j| !binary[j]).collect();

        if peaks.len() != resources
            || peaks
                .iter()
                .any(|&j| vars.lower()[j] != 0. || p.objective()[j] != 1.)
        {
            return None;
        }

        let b = p.row_bounds();
        let a = p.constraints();
        let mut jobs = Vec::new();
        let mut groups = Vec::new();
        let mut loads = Vec::new();

        if p.num_rows() > WIDTH + 5 + 5 * resources {
            return None;
        }

        for i in 0..p.num_rows() {
            if b.lower()[i] == b.upper()[i] {
                let (js, v) = a.row(i);

                if js.iter().any(|&j| !binary[j as usize]) || v.iter().any(|&c| c != 1.) {
                    return None;
                }
                match byte(b.lower()[i])? {
                    1 => jobs.push(js),
                    size @ 2..=8 => groups.push((size as usize, js)),
                    _ => return None,
                }
            } else {
                loads.push(i);
            }
        }

        let m = groups.len();

        if !(2..=5).contains(&m)
            || jobs.len() > WIDTH
            || ids.len() != jobs.len() * m
            || loads.len() != resources * m
            || groups.iter().map(|g| g.0).sum::<usize>() != jobs.len()
        {
            return None;
        }

        // Once the first group is chosen, the others are interchangeable.
        let first = (0..m).find(|&k| {
            groups
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != k)
                .map(|(_, g)| g.0)
                .all(|s| s == groups[(k + 1) % m].0)
        })?;
        groups.swap(0, first);
        let mut item = vec![None; n];

        for (i, js) in jobs.iter().enumerate() {
            if js.len() != m {
                return None;
            }
            for &j in *js {
                if item[j as usize].replace(i).is_some() {
                    return None;
                }
            }
        }

        let mut group = vec![None; n];

        let mut columns = vec![vec![usize::MAX; jobs.len()]; m];

        for (g, (_, js)) in groups.iter().enumerate() {
            if js.len() != jobs.len() {
                return None;
            }
            for &j in *js {
                let j = j as usize;

                if group[j].replace(g).is_some() {
                    return None;
                }
                columns[g][item[j]?] = j;
            }
            if columns[g].contains(&usize::MAX) {
                return None;
            }
        }

        let mut weights = vec![[0; WIDTH]; jobs.len()];
        let mut seen = [0u32; WIDTH];
        let mut allowance = [0; WIDTH];

        for i in loads {
            if b.upper()[i] != f64::INFINITY {
                return None;
            }
            let free = byte(-b.lower()[i])?;
            let (js, v) = a.row(i);
            let mut r = None;
            let mut g = None;
            let mut row = [0; WIDTH];

            for (&j, &c) in js.iter().zip(v) {
                let j = j as usize;

                if let Some(t) = group[j] {
                    if g.replace(t).is_some_and(|old| old != t) {
                        return None;
                    }

                    row[item[j]?] = byte(-c)?;
                } else if c != 1. || r.replace(peaks.binary_search(&j).ok()?).is_some() {
                    return None;
                }
            }

            let r = r?;
            // A zero load has no incident job to identify the group.
            // Label identical empty rows in occurrence order.
            let g = g.unwrap_or_else(|| seen[r].trailing_ones() as usize);

            if g >= m {
                return None;
            }
            let bit = 1 << g;

            if seen[r] & bit != 0 || (seen[r] != 0 && allowance[r] != free) {
                return None;
            }
            allowance[r] = free;

            for (w, &x) in weights.iter_mut().zip(&row) {
                if seen[r] != 0 && w[r] != x {
                    return None;
                }
                w[r] = x;
            }

            seen[r] |= bit;
        }

        // A byte must hold every partial sum. Prove the peak caps
        // redundant, even for the heaviest possible group.
        let largest = groups.iter().map(|g| g.0).max()?;
        let smallest = groups.iter().map(|g| g.0).min()?;
        let mut floor = allowance;

        for (r, &j) in peaks.iter().enumerate() {
            let mut values: Vec<_> = weights.iter().map(|w| w[r]).collect();
            values.sort_unstable_by(|a, b| b.cmp(a));
            let sum = |v: &[u8]| v.iter().map(|&x| u16::from(x)).sum::<u16>();

            if sum(&values) > u16::from(u8::MAX)
                || f64::from(sum(&values[..largest]).saturating_sub(u16::from(allowance[r])))
                    > vars.upper()[j]
            {
                return None;
            }

            // Among the m*(k-1)+1 heaviest jobs, one group must take
            // at least k. Price the lightest such k and fill its mandatory
            // remaining slots with the globally lightest companions.
            floor[r] = floor[r].max(sum(&values).div_ceil(m as u16) as u8);

            for k in 1..=largest {
                let end = m * (k - 1) + 1;

                if end > values.len() {
                    break;
                }

                let companions = smallest.saturating_sub(k);
                let bound = sum(&values[end - k..end]) + sum(&values[values.len() - companions..]);
                floor[r] = floor[r].max(bound as u8);
            }
        }

        Some(Self {
            floor,
            columns,
            peaks,
            allowance,
            weights,
            first_size: groups[0].0,
        })
    }

    // Swapping two jobs is safe only if it permutes the *whole*
    // multiset of load rows, including their allowances. Original upper
    // bounds are redundant by the largest-group check above.
    fn twins(&self) -> Vec<u32> {
        let n = self.weights.len();
        let mut rows: Vec<_> = (0..self.peaks.len())
            .map(|r| {
                let mut row = [0; WIDTH];

                for (v, w) in row.iter_mut().zip(&self.weights) {
                    *v = w[r];
                }
                (self.allowance[r], row)
            })
            .collect();
        rows.sort_unstable();
        let mut twins = vec![0u32; n];
        let mut swapped = rows.clone();

        for i in 0..n {
            for j in 0..i {
                swapped.copy_from_slice(&rows);

                for (_, v) in &mut swapped {
                    v.swap(i, j);
                }
                swapped.sort_unstable();

                if swapped == rows {
                    twins[i] |= 1 << j;
                    twins[j] |= 1 << i;
                }
            }
        }
        twins
    }
}

#[derive(Clone, Copy)]
struct State {
    used: u32,
    peak: Loads,
    remaining: Loads,
}

struct Search<'a> {
    weights: Vec<Loads>,
    earlier: Vec<u32>,
    size: usize,
    groups: [u32; 5],
    winner: [u32; 5],
    best: u32,
    visited: u32,
    cutoff: usize,
    limit: u32,
    stop: &'a dyn Fn() -> bool,
    first: &'a mut dyn FnMut(),
}

fn total(v: &Loads) -> u32 {
    v.iter().map(|&x| u32::from(x)).sum()
}

impl Search<'_> {
    // Enumerate a group in increasing job order. Permuting unassigned
    // twins leaves the previously assigned jobs fixed, so always use
    // the first available representatives of each equivalence class.
    fn choose(
        &mut self,
        state: State,
        mask: u32,
        mut available: u32,
        load: Loads,
        left: u32,
        groups: usize,
    ) -> bool {
        while available.count_ones() >= left {
            let i = available.trailing_zeros() as usize;
            available &= available - 1;

            if self.earlier[i] & !(state.used | mask) != 0 {
                continue;
            }

            let mut next = load;

            for (v, &w) in next.iter_mut().zip(&self.weights[i]) {
                *v += w;
            }
            let chosen = mask | 1 << i;
            let complete = if left == 1 {
                self.bound(state, chosen, next, groups)
            } else {
                self.choose(state, chosen, available, next, left - 1, groups)
            };

            if !complete {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    fn bound(&mut self, state: State, mask: u32, load: Loads, groups: usize) -> bool {
        self.visited += 1;

        if self.visited.is_multiple_of(8192) && (self.visited >= self.limit || (self.stop)()) {
            return false;
        }

        // The largest remaining load is at least the ceiling of its
        // average. With just one group left this bound is attained.
        let mut next = state;
        let mut minimum = [0; WIDTH];

        for (r, &v) in load.iter().enumerate() {
            let peak = state.peak[r].max(v);
            let rest = state.remaining[r] - v;
            next.peak[r] = peak;
            next.remaining[r] = rest;
            let average = match groups {
                2 => rest,
                3 => rest.div_ceil(2),
                4 => rest.div_ceil(3),
                _ => rest.div_ceil(4),
            };
            minimum[r] = peak.max(average);
        }
        let cost = total(&minimum);

        if cost >= self.best {
            return true;
        }
        if groups == self.cutoff {
            self.best = cost;
            return true;
        }

        self.groups[groups - 1] = mask;
        next.used |= mask;
        let unused = u32::MAX >> (WIDTH - self.weights.len()) & !next.used;

        if groups == 2 {
            if self.best == u32::MAX {
                (self.first)();
            }
            self.best = cost;
            self.groups[0] = unused;
            self.winner = self.groups;
            return true;
        }

        // Remaining groups are interchangeable. Take the one
        // containing the first unused item next.
        let first = unused.trailing_zeros() as usize;
        self.choose(
            next,
            1 << first,
            unused & (unused - 1),
            self.weights[first],
            self.size as u32 - 1,
            groups - 1,
        )
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    mut first: impl FnMut(),
) -> Option<(Incumbent, Option<f64>)> {
    let model = Model::read(p, ids)?;

    if stop() {
        return None;
    }

    let twins = model.twins();
    let mut order: Vec<_> = (0..twins.len()).collect();
    order.sort_by_key(|&j| {
        (
            twins[j].count_ones(),
            std::cmp::Reverse(total(&model.weights[j])),
        )
    });

    if stop() {
        return None;
    }

    let mut remaining = [0; WIDTH];
    let earlier = order
        .iter()
        .enumerate()
        .map(|(i, &j)| {
            for (v, &w) in remaining.iter_mut().zip(&model.weights[j]) {
                *v += w;
            }

            (0..i)
                .filter(|&k| twins[j] & (1 << order[k]) != 0)
                .fold(0, |bits, k| bits | 1 << k)
        })
        .collect();

    let n = order.len();
    let m = model.columns.len();
    let mut search = Search {
        weights: order.iter().map(|&j| model.weights[j]).collect(),
        earlier,
        size: (n - model.first_size) / (m - 1),
        groups: [0; 5],
        winner: [0; 5],
        best: u32::MAX,
        visited: 0,
        cutoff: 0,
        limit: 1 << 27,
        stop: &stop,
        first: &mut first,
    };

    let start = State {
        used: 0,
        peak: model.floor,
        remaining,
    };

    let visit = |search: &mut Search<'_>| {
        search.choose(
            start,
            0,
            u32::MAX >> (WIDTH - n),
            [0; WIDTH],
            model.first_size as u32,
            m,
        )
    };

    // Minimize the residual-average bound over the first two groups.
    // Only an exhaustive pass certifies this stronger lower bound.
    let mut lower = None;

    if m >= 4 && model.first_size > search.size {
        search.cutoff = m - 1;
        search.limit = 1 << 16;

        if visit(&mut search) {
            lower = Some(search.best - total(&model.allowance));
        }

        search.best = u32::MAX;
        search.cutoff = 0;
        search.limit = 1 << 27;
    }
    let complete = visit(&mut search);

    if search.best == u32::MAX {
        return None;
    }

    let mut x = vec![0.; p.num_vars()];

    for (g, cols) in model.columns.iter().enumerate() {
        let mask = search.winner[m - 1 - g];
        let mut load = [0; WIDTH];

        for (i, &j) in order.iter().enumerate() {
            if mask & (1 << i) != 0 {
                x[cols[j]] = 1.;

                for (v, &w) in load.iter_mut().zip(&model.weights[j]) {
                    *v += w;
                }
            }
        }

        for (r, &j) in model.peaks.iter().enumerate() {
            x[j] = f64::max(x[j], f64::from(load[r].saturating_sub(model.allowance[r])));
        }
    }

    let point = candidate(p, x, ids, 0.)?;

    if point.objective != f64::from(search.best - total(&model.allowance)) {
        return None;
    }

    let lower = if complete {
        point.objective
    } else if let Some(value) = lower {
        f64::from(value)
    } else {
        f64::from(total(&model.floor) - total(&model.allowance))
    };

    Some((point, Some(lower)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(weights: &[Vec<u8>], sizes: &[usize], alter: f64) -> (Problem, Vec<usize>) {
        let n = weights.len();
        let m = sizes.len();
        let d = weights[0].len();
        let cols = n * m + d;
        let mut entries = Vec::new();

        let mut lo = vec![1.; n];
        lo.extend(sizes.iter().map(|&s| s as f64));
        let mut hi = lo.clone();

        for (g, _) in sizes.iter().enumerate() {
            for i in 0..n {
                entries.push((i, g * n + i, 1.));
                entries.push((n + g, g * n + i, 1.));
            }
            for r in 0..d {
                let k = lo.len();
                entries.push((k, n * m + r, 1.));

                for (i, w) in weights.iter().enumerate() {
                    let change = if (i, r, g) == (0, 0, 1) { alter } else { 0. };
                    entries.push((k, g * n + i, -f64::from(w[r]) - change));
                }

                lo.push(-2.);
                hi.push(f64::INFINITY);
            }
        }

        let mut cost = vec![0.; cols];
        cost[n * m..].fill(1.);
        let mut cap = vec![1.; cols];
        cap[n * m..].fill(256.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(lo.len(), cols, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; cols], cap).unwrap(),
        )
        .unwrap();

        (p, (0..n * m).collect())
    }

    fn enumerate(weights: &[Vec<u8>], sizes: &[usize]) -> u32 {
        let mut best = u32::MAX;

        for mut code in 0..sizes.len().pow(weights.len() as u32) {
            let mut count = vec![0; sizes.len()];

            let mut load = vec![vec![0u32; weights[0].len()]; sizes.len()];

            for w in weights {
                let g = code % sizes.len();
                code /= sizes.len();
                count[g] += 1;

                for (v, &x) in load[g].iter_mut().zip(w) {
                    *v += u32::from(x);
                }
            }

            if count == sizes {
                let cost = (0..weights[0].len())
                    .map(|r| load.iter().map(|a| a[r]).max().unwrap().saturating_sub(2))
                    .sum();
                best = best.min(cost);
            }
        }

        best
    }

    #[test]
    fn search_agrees_with_labelled_partitions_and_rejects_mismatched_weights() {
        for seed in 0..12 {
            let sizes = if seed % 2 == 0 { [2, 3, 2] } else { [2, 2, 2] };
            let n = sizes.iter().sum::<usize>();
            let weights: Vec<_> = (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| {
                            if seed == 0 {
                                1 + u8::from(i == j)
                            } else {
                                ((17 * i + seed * j + i * j + seed) % 7) as u8
                            }
                        })
                        .collect()
                })
                .collect();
            let (p, ids) = model(&weights, &sizes, 0.);
            let (point, bound) =
                trial(&p, &ids, || false, || {}).unwrap_or_else(|| panic!("seed {seed}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, f64::from(enumerate(&weights, &sizes)));
            assert_eq!(bound, Some(point.objective));
            let (p, ids) = model(&weights, &sizes, 1.);
            assert!(Model::read(&p, &ids).is_none());
        }
    }

    #[test]
    fn interrupted_search_prices_the_larger_group_before_averaging() {
        use std::cell::Cell;
        let weights: Vec<_> = (0..18).map(|i| vec![2, i]).collect();
        let (p, ids) = model(&weights, &[6, 4, 4, 4], 0.);
        let first = Cell::new(false);
        let (point, bound) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();
        // Six jobs incur at least 12 - 2 on the first resource. The second
        // has total weight 153, so its largest load is at least 39.
        assert!(bound.unwrap() >= 47.);
        assert!(bound.unwrap() <= point.objective);
    }

    #[test]
    fn interrupted_search_prices_compulsory_companions_of_heavy_jobs() {
        use std::cell::Cell;
        // The largest of four loads contains at least two of five heavy
        // jobs, plus four companions. The second resource breaks symmetry.
        let weights: Vec<_> = (0..24)
            .map(|i| vec![if i < 5 { 25 } else { 1 }, (i * 7 + 3) % 17])
            .collect();
        let (p, ids) = model(&weights, &[6, 6, 6, 6], 0.);
        let first = Cell::new(false);
        let (point, lower) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();
        let sum: u32 = weights.iter().map(|w| u32::from(w[1])).sum();
        assert!(lower.unwrap() >= f64::from(54 + sum.div_ceil(4) - 4));
        assert!(lower.unwrap() <= point.objective);
    }

    #[test]
    fn asymmetric_partition_bound_survives_the_full_job_mask() {
        use std::cell::Cell;
        // Six heavy jobs in five groups. Two fit in the short group,
        // with two light companions. Charging five companions is invalid.
        let weights: Vec<_> = (0..32)
            .map(|i| vec![if i < 6 { 25 } else { 1 }, (i * 3) % 13])
            .collect();
        let (p, ids) = model(&weights, &[7, 7, 4, 7, 7], 0.);
        let first = Cell::new(false);
        let (point, lower) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();
        let sum: u32 = weights.iter().map(|w| u32::from(w[1])).sum();
        assert_eq!(Model::read(&p, &ids).unwrap().floor[0], 52);
        assert!(lower.unwrap() >= f64::from(52 + sum.div_ceil(5) - 4));
        assert!(lower.unwrap() <= point.objective);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn truncation_preserves_a_witness_without_claiming_exhaustion() {
        use std::cell::Cell;
        let weights: Vec<_> = (0..18)
            .map(|i| {
                (0..5)
                    .map(|r| ((11 * i + 7 * r + i * r) % 23) as u8)
                    .collect()
            })
            .collect();
        let (p, ids) = model(&weights, &[6, 6, 6], 0.);
        assert!(trial(&p, &ids, || true, || {}).is_none());
        let first = Cell::new(false);
        let (point, bound) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();
        assert_eq!(point.violation, 0.);
        assert!(bound.unwrap() < point.objective);
        let (p, ids) = model(&vec![vec![50, 2]; 6], &[3, 3], 0.);
        assert!(Model::read(&p, &ids).is_none());
    }
}
