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

        let binary = super::binary_mask(vars, ids)?;

        if ids.iter().any(|&j| p.objective()[j] != 0.) {
            return None;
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
            let (sign, free) = if b.upper()[i] == f64::INFINITY {
                (1., byte(-b.lower()[i])?)
            } else if b.lower()[i] == f64::NEG_INFINITY {
                (-1., byte(b.upper()[i])?)
            } else {
                return None;
            };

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

                    row[item[j]?] = byte(-sign * c)?;
                } else if c != sign || r.replace(peaks.binary_search(&j).ok()?).is_some() {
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
            let mut buffer = [0; WIDTH];
            let values = &mut buffer[..weights.len()];

            for (v, w) in values.iter_mut().zip(&weights) {
                *v = w[r];
            }

            values.sort_unstable_by(|a, b| b.cmp(a));
            let sum = |v: &[u8]| v.iter().map(|&x| u16::from(x)).sum::<u16>();

            if sum(values) > u16::from(u8::MAX)
                || f64::from(sum(&values[..largest]).saturating_sub(u16::from(allowance[r])))
                    > vars.upper()[j]
            {
                return None;
            }

            // Among the m*(k-1)+1 heaviest jobs, one group must take
            // at least k. Price the lightest such k and fill its mandatory
            // remaining slots with the globally lightest companions.
            floor[r] = floor[r].max(sum(values).div_ceil(m as u16) as u8);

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
    fn twins(&self, totals: &[u32; WIDTH]) -> [u32; WIDTH] {
        let n = self.weights.len();
        let mut rows = [(0, [0; WIDTH]); WIDTH];
        let mut swapped = rows;
        let rows = &mut rows[..self.peaks.len()];
        let swapped = &mut swapped[..rows.len()];

        for (r, (free, row)) in rows.iter_mut().enumerate() {
            *free = self.allowance[r];

            for (v, w) in row.iter_mut().zip(&self.weights) {
                *v = w[r];
            }
        }
        rows.sort_unstable();

        let mut twins = [0; WIDTH];

        for i in 0..n {
            for j in 0..i {
                // A permutation cannot change either job's total load.
                if totals[i] != totals[j] {
                    continue;
                }

                swapped.copy_from_slice(rows);

                for (_, v) in swapped.iter_mut() {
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
    // Componentwise lower bound for every completion of this prefix.
    peak: Loads,
    remaining: Loads,
}

// For each suffix and each resource, bound the weight of the last one
// or two jobs of a group. Ignoring jobs already used by earlier groups
// enlarges the range, so no feasible completion can be excluded.
#[derive(Clone, Copy, Default)]
struct Completion {
    lightest: Loads,
    heaviest: Loads,
}

fn suffixes(weights: &[Loads]) -> Vec<[Completion; 2]> {
    let n = weights.len();
    let mut result = vec![[Completion::default(); 2]; n + 1];

    for i in (0..n).rev() {
        for k in 0..2.min(n - i) {
            let mut range = if k == 0 {
                Completion::default()
            } else {
                result[i + 1][0]
            };

            let skip = result[i + 1][k];

            for (r, &v) in weights[i].iter().enumerate() {
                range.lightest[r] += v;
                range.heaviest[r] += v;

                if n - i > k + 1 {
                    range.lightest[r] = range.lightest[r].min(skip.lightest[r]);
                    range.heaviest[r] = range.heaviest[r].max(skip.heaviest[r]);
                }
            }

            result[i][k] = range;
        }
    }

    result
}

struct Search<'a> {
    weights: Vec<Loads>,
    later: [u32; WIDTH],
    suffix: Vec<[Completion; 2]>,
    size: usize,
    groups: [u32; 5],
    winner: [u32; 5],
    best: u32,
    level: u32,
    next: u32,
    floor: Loads,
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
    // Until the first feasible partition, allow a branch even if it
    // exceeds the trial level. An interrupted solve needs that witness.
    fn skip(&mut self, cost: u32) -> bool {
        if cost >= self.best {
            return true;
        }

        if cost > self.level && self.best != u32::MAX {
            self.next = self.next.min(cost);
            return true;
        }

        false
    }

    fn interrupted(&mut self) -> bool {
        self.visited += 1;
        self.visited.is_multiple_of(8192) && (self.visited >= self.limit || (self.stop)())
    }

    // One bound charges the lightest completion to this group. The
    // other spreads the least possible remainder over the other groups.
    fn partial<const GROUPS: usize>(state: State, load: Loads, range: Completion) -> u32 {
        let mut minimum = [0; WIDTH];

        for (r, &v) in load.iter().enumerate() {
            let peak = state.peak[r].max(v + range.lightest[r]);
            let rest = state.remaining[r].saturating_sub(v + range.heaviest[r]);
            minimum[r] = peak.max(rest.div_ceil((GROUPS - 1) as u8));
        }

        total(&minimum)
    }

    // Exchange one job between two groups, preserving their cardinalities.
    // Once the first complete assignment exists, a cheap improvement lets
    // the residual-average test discard more of the tree.
    fn improve(&mut self, mut groups: [u32; 5]) {
        let mut loads = [[0; WIDTH]; 5];
        let jobs = |mask: u32| (0..self.weights.len()).filter(move |&i| mask & (1 << i) != 0);

        for (load, &mask) in loads.iter_mut().zip(&groups) {
            for i in jobs(mask) {
                for (v, &w) in load.iter_mut().zip(&self.weights[i]) {
                    *v += w;
                }
            }
        }

        let mut peak = self.floor;

        for load in &loads {
            for (v, &w) in peak.iter_mut().zip(load) {
                *v = (*v).max(w);
            }
        }

        let mut current = total(&peak);

        for _ in 0..self.weights.len() {
            if (self.stop)() {
                break;
            }

            let mut swap = None;
            let mut cost = current;

            for (g, &mask) in groups.iter().enumerate() {
                if mask == 0 {
                    break;
                }

                for (h, &other) in groups[..g].iter().enumerate() {
                    let mut fixed = self.floor;

                    for (k, load) in loads.iter().enumerate() {
                        if k != g && k != h {
                            for (v, &w) in fixed.iter_mut().zip(load) {
                                *v = (*v).max(w);
                            }
                        }
                    }

                    for i in jobs(mask) {
                        for j in jobs(other) {
                            let mut peak = fixed;

                            for (r, v) in peak.iter_mut().enumerate() {
                                let x = loads[g][r] - self.weights[i][r] + self.weights[j][r];
                                let y = loads[h][r] - self.weights[j][r] + self.weights[i][r];
                                *v = (*v).max(x).max(y);
                            }

                            let next = total(&peak);

                            if next < cost {
                                swap = Some((g, h, i, j));
                                cost = next;
                            }
                        }
                    }
                }
            }

            let Some((g, h, i, j)) = swap else { break };
            let mask = (1 << i) | (1 << j);
            groups[g] ^= mask;
            groups[h] ^= mask;

            for r in 0..WIDTH {
                loads[g][r] = loads[g][r] - self.weights[i][r] + self.weights[j][r];
                loads[h][r] = loads[h][r] - self.weights[j][r] + self.weights[i][r];
            }

            current = cost;
        }

        if current < self.best {
            self.best = current;
            self.winner = groups;
        }
    }

    // A strict exchange can stall when several groups tie at the peak.
    // Perturb the best schedule with a few transpositions, preserving
    // every group size. The fixed sequence makes the search repeatable.
    fn seed(&mut self) {
        self.improve(self.winner);
        let n = self.weights.len();

        if n < 16 {
            return;
        }

        let mut state = 17_u64;

        for _ in 1..128 {
            if self.best == total(&self.floor) || (self.stop)() {
                break;
            }

            let mut groups = self.winner;

            for _ in 0..8 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let i = (state as u32 as usize) % n;
                let j = (state >> 32) as usize % n;

                for mask in &mut groups {
                    if (*mask >> i ^ *mask >> j) & 1 != 0 {
                        *mask ^= (1 << i) | (1 << j);
                    }
                }
            }

            self.improve(groups);
        }
    }

    // Dispatch once per group. The residual-average divisor then stays
    // constant over every job choice and every resource in both bounds.
    fn choose(&mut self, state: State, mut available: u32, count: usize, groups: usize) -> bool {
        // Equal-size groups can be permuted. Label the one containing
        // the first free job next, including at the root when all sizes
        // agree. Only a group of exceptional size needs a free choice.
        let (mask, load, left) = if count == self.size {
            let i = available.trailing_zeros() as usize;
            available &= available - 1;
            (1 << i, self.weights[i], (count - 1) as u32)
        } else {
            (0, [0; WIDTH], count as u32)
        };

        match groups {
            2 => self.group::<2>(state, mask, available, load, left),
            3 => self.group::<3>(state, mask, available, load, left),
            4 => self.group::<4>(state, mask, available, load, left),
            5 => self.group::<5>(state, mask, available, load, left),
            _ => unreachable!(),
        }
    }

    // Enumerate a group in increasing job order. Permuting unassigned
    // twins leaves the previously assigned jobs fixed, so always use
    // the first available representatives of each equivalence class.
    fn group<const GROUPS: usize>(
        &mut self,
        state: State,
        mask: u32,
        mut available: u32,
        load: Loads,
        left: u32,
    ) -> bool {
        if left <= 2 && self.best != u32::MAX && available.count_ones() >= left {
            if self.interrupted() {
                return false;
            }

            let start = available.trailing_zeros() as usize;
            let range = self.suffix[start][left as usize - 1];

            if self.skip(Self::partial::<GROUPS>(state, load, range)) {
                return true;
            }
        }

        while available.count_ones() >= left {
            let i = available.trailing_zeros() as usize;
            available &= available - 1;

            // Taking i allows its twins to follow. Skipping i rules
            // out all of them for this group, in one mask operation.
            let tail = available;
            available &= !self.later[i];

            let mut next = load;

            for (v, &w) in next.iter_mut().zip(&self.weights[i]) {
                *v += w;
            }
            let chosen = mask | 1 << i;
            let complete = if left == 1 {
                self.bound::<GROUPS>(state, chosen, next)
            } else {
                self.group::<GROUPS>(state, chosen, tail, next, left - 1)
            };

            if !complete {
                return false;
            }
        }
        true
    }

    #[inline(always)]
    fn bound<const GROUPS: usize>(&mut self, state: State, mask: u32, load: Loads) -> bool {
        if self.interrupted() {
            return false;
        }

        // The largest remaining load is at least the ceiling of its
        // average. With just one group left this bound is attained.
        let mut next = state;

        for (r, &v) in load.iter().enumerate() {
            let peak = state.peak[r].max(v);
            let rest = state.remaining[r] - v;
            next.remaining[r] = rest;
            // Keep the bound for each resource. A partial subgroup can
            // understate the final peak by using different completions
            // for its lightest load and the heaviest load it removes.
            next.peak[r] = peak.max(rest.div_ceil((GROUPS - 1) as u8));
        }
        let cost = total(&next.peak);

        if self.skip(cost) {
            return true;
        }
        if GROUPS == self.cutoff {
            self.best = cost;
            return true;
        }

        self.groups[GROUPS - 1] = mask;
        next.used |= mask;
        let unused = u32::MAX >> (WIDTH - self.weights.len()) & !next.used;

        if GROUPS == 2 {
            let initial = self.best == u32::MAX;

            if initial {
                (self.first)();
            }

            self.best = cost;
            self.groups[0] = unused;
            self.winner = self.groups;

            if initial {
                self.seed();
            }

            return self.best != total(&self.floor);
        }

        self.choose(next, unused, self.size, GROUPS - 1)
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

    let n = model.weights.len();
    let mut totals = [0; WIDTH];

    for (v, w) in totals.iter_mut().zip(&model.weights) {
        *v = total(w);
    }
    let twins = model.twins(&totals);
    let mut order = std::array::from_fn::<_, WIDTH, _>(|j| j);
    let order = &mut order[..n];
    order.sort_by_key(|&j| (twins[j].count_ones(), std::cmp::Reverse(totals[j])));

    if stop() {
        return None;
    }

    let mut remaining = [0; WIDTH];
    let mut later = [0; WIDTH];

    for (i, &j) in order.iter().enumerate() {
        for (v, &w) in remaining.iter_mut().zip(&model.weights[j]) {
            *v += w;
        }
        for (k, &h) in order[..i].iter().enumerate() {
            if twins[j] & (1 << h) != 0 {
                later[k] |= 1 << i;
            }
        }
    }

    let m = model.columns.len();
    let weights: Vec<_> = order.iter().map(|&j| model.weights[j]).collect();
    let mut search = Search {
        suffix: suffixes(&weights),
        weights,
        later,
        size: (n - model.first_size) / (m - 1),
        groups: [0; 5],
        winner: [0; 5],
        best: u32::MAX,
        level: u32::MAX,
        next: u32::MAX,
        floor: model.floor,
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

    let all = u32::MAX >> (WIDTH - n);
    let visit = |search: &mut Search<'_>| search.choose(start, all, model.first_size, m);

    // Minimize the residual-average bound over the first two groups.
    // Only an exhaustive pass certifies this stronger lower bound.
    let mut lower = total(&model.floor);

    if m >= 4 && model.first_size > search.size {
        search.cutoff = m - 1;
        search.limit = 1 << 16;

        if visit(&mut search) {
            lower = search.best;
        }

        search.best = u32::MAX;
        search.cutoff = 0;
    }

    // Test whether the resource lower bounds can hold simultaneously.
    // After a complete pass, any cheaper partition must have been in
    // a pruned branch. Its cost is at least the smallest bound that
    // exceeded the trial level. Never advance on an interrupted pass.
    search.limit = 1 << 18;

    while search.visited < search.limit && lower < search.best && !stop() {
        search.level = lower;
        search.next = u32::MAX;

        if !visit(&mut search) {
            break;
        }

        lower = search.next.min(search.best);
    }

    search.level = u32::MAX;
    search.limit = 1 << 27;

    if lower < search.best && !stop() && visit(&mut search) {
        lower = search.best;
    }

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

    let lower = f64::from(lower - total(&model.allowance));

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
    fn exchanges_keep_unequal_group_sizes_and_improve_the_first_schedule() {
        let weights = [9, 8, 7, 6, 5, 4, 3];
        let rows = weights.map(|w| {
            let mut row = [0; WIDTH];
            row[0] = w;
            row
        });

        let mut search = Search {
            suffix: suffixes(&rows),
            weights: rows.to_vec(),
            later: [0; WIDTH],
            size: 2,
            groups: [0; 5],
            winner: [0b11, 0b1100, 0b1110000, 0, 0],
            best: 17,
            level: u32::MAX,
            next: u32::MAX,
            floor: [0; WIDTH],
            visited: 0,
            cutoff: 0,
            limit: 0,
            stop: &|| false,
            first: &mut || {},
        };

        search.improve(search.winner);
        assert_eq!(search.winner.map(u32::count_ones), [2, 2, 3, 0, 0]);
        assert_eq!(search.winner.iter().fold(0, |all, mask| all | mask), 0x7f);
        let loads = search.winner.map(|mask| {
            (0..weights.len())
                .filter(|&j| mask & (1 << j) != 0)
                .map(|j| u32::from(weights[j]))
                .sum::<u32>()
        });

        assert_eq!(search.best, *loads.iter().max().unwrap());
        assert!(search.best < 17);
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

            let first = std::cell::Cell::new(false);
            let (early, lower) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();

            assert_eq!(early.violation, 0.);
            assert!(lower.unwrap() <= point.objective);
            assert!(point.objective <= early.objective);

            let (p, ids) = model(&weights, &sizes, 1.);
            assert!(Model::read(&p, &ids).is_none());
        }
    }

    #[test]
    fn only_interchangeable_groups_may_start_with_the_heaviest_job() {
        // A three-job group containing 9 must reach at least 11.
        // Putting 9 and 1 together gives an optimal peak of 10.
        let weights = [9, 5, 4, 3, 2, 1, 1].map(|x| vec![x]);

        for sizes in [[3, 2, 2], [2, 3, 2], [2, 2, 3], [2, 2, 2]] {
            let n = sizes.iter().sum::<usize>();
            let (p, ids) = model(&weights[..n], &sizes, 0.);
            let (point, lower) = trial(&p, &ids, || false, || {}).unwrap();

            assert_eq!(point.objective, 8.);
            assert_eq!(lower, Some(8.));

            if n == 7 {
                let exceptional = sizes.iter().position(|&s| s == 3).unwrap();
                assert_eq!(point.x[exceptional * n], 0.);
            }
        }
    }

    #[test]
    fn skipping_a_job_skips_only_its_interchangeable_successors() {
        // Jobs 1, 3 and 5 are identical up to a matching permutation of
        // resources. Other jobs have equal totals but distinct loads.
        let mut weights = [
            vec![1, 3, 0, 3, 0, 3],
            vec![0, 6, 0, 2, 0, 2],
            vec![4, 2, 0, 2, 0, 2],
            vec![0, 2, 0, 6, 0, 2],
            vec![7, 1, 0, 1, 0, 1],
            vec![0, 2, 0, 2, 0, 6],
            vec![2, 0, 8, 0, 0, 0],
            vec![0, 0, 0, 0, 10, 0],
        ];

        for sizes in [[2, 2, 2], [2, 3, 3], [3, 2, 3]] {
            let n = sizes.iter().sum::<usize>();
            let expected = f64::from(enumerate(&weights[..n], &sizes));

            for _ in 0..n {
                let (p, ids) = model(&weights[..n], &sizes, 0.);
                let (point, lower) = trial(&p, &ids, || false, || {}).unwrap();

                assert_eq!(point.objective, expected);
                assert_eq!(lower, Some(expected));
                weights[..n].rotate_left(1);
            }
        }
    }

    #[test]
    fn each_load_may_have_its_own_direction() {
        let weights = [
            vec![5, 0],
            vec![2, 6],
            vec![3, 4],
            vec![1, 6],
            vec![2, 7],
            vec![0, 9],
        ];
        let (p, ids) = model(&weights, &[2, 2, 2], 0.);
        let expected = enumerate(&weights, &[2, 2, 2]);

        for bits in 0..64 {
            let mut rows = Vec::new();
            let mut lo = p.row_bounds().lower().to_vec();
            let mut hi = p.row_bounds().upper().to_vec();

            for i in 0..p.num_rows() {
                let (js, vs) = p.constraints().row(i);
                let sign = if i >= 9 && bits & (1 << (i - 9)) != 0 {
                    (lo[i], hi[i]) = (-hi[i], -lo[i]);
                    -1.
                } else {
                    1.
                };
                rows.extend(js.iter().zip(vs).map(|(&j, &v)| (i, j as usize, sign * v)));
            }
            let other = p
                .with_linear_rows(
                    Csr::from_triplets(p.num_rows(), p.num_vars(), rows).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                )
                .unwrap();
            let (point, bound) = trial(&other, &ids, || false, || {}).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected as f64);
            assert_eq!(bound, Some(point.objective));
        }
    }

    #[test]
    fn residual_bound_rounds_every_byte_up_before_summing() {
        fn check<const GROUPS: usize>() {
            for start in (0..=u8::MAX).step_by(WIDTH) {
                let remaining = std::array::from_fn(|r| start + r as u8);
                let peak = std::array::from_fn(|r| if r % 3 == 0 { u8::MAX } else { 0 });
                let state = State {
                    used: 0,
                    peak,
                    remaining,
                };

                let expected: u32 = (0..WIDTH)
                    .map(|r| {
                        let average = u32::from(remaining[r]).div_ceil(GROUPS as u32 - 1);
                        average.max(u32::from(peak[r]))
                    })
                    .sum();
                assert_eq!(
                    Search::partial::<GROUPS>(state, [0; WIDTH], Completion::default()),
                    expected
                );
            }
        }

        check::<2>();
        check::<3>();
        check::<4>();
        check::<5>();
    }

    #[test]
    fn suffix_bounds_allow_used_jobs_between_the_remaining_choices() {
        let sizes = [3, 3, 3];

        // Heavy jobs for one resource are light for the next. With
        // earlier groups removed the suffix can contain unavailable jobs.
        let mut weights = vec![
            vec![70, 0, 1],
            vec![2, 45, 50],
            vec![1, 0, 60],
            vec![80, 5, 0],
            vec![2, 12, 0],
            vec![45, 42, 3],
            vec![1, 20, 51],
            vec![34, 11, 3],
            vec![20, 23, 8],
        ];
        let optimum = f64::from(enumerate(&weights, &sizes));

        for _ in 0..3 {
            let (p, ids) = model(&weights, &sizes, 0.);
            let (point, bound) = trial(&p, &ids, || false, || {}).unwrap();

            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, optimum);
            assert_eq!(bound, Some(optimum));
            weights.rotate_left(1);
        }
    }

    #[test]
    fn four_equal_groups_can_attain_all_eight_resource_floors() {
        let weights: Vec<_> = (0..32)
            .map(|i| (0..8).map(|r| 1 + 2 * u8::from(i / 4 == r)).collect())
            .collect();
        let (p, ids) = model(&weights, &[8; 4], 0.);
        let first = std::cell::Cell::new(0);
        let (point, lower) = trial(&p, &ids, || false, || first.set(first.get() + 1)).unwrap();
        assert_eq!(first.get(), 1);
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 64.);
        assert_eq!(lower, Some(64.));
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
    fn an_interrupted_search_keeps_only_completed_levels() {
        use std::cell::Cell;

        // The average load is 13, but every job has even weight.
        // (8, 4, 2) and (6, 4, 2) attain 14 before the allowance of 2.
        let weights = [8, 6, 4, 4, 2, 2].map(|x| vec![x]);
        let (p, ids) = model(&weights, &[3, 3], 0.);
        let first = Cell::new(false);

        assert_eq!(Model::read(&p, &ids).unwrap().floor[0], 13);

        let (point, lower) = trial(&p, &ids, || first.get(), || first.set(true)).unwrap();

        assert_eq!(point.violation, 0.);
        assert!(point.objective > 12.);
        assert_eq!(lower, Some(12.));

        let (point, lower) = trial(&p, &ids, || false, || {}).unwrap();

        assert_eq!(point.objective, 12.);
        assert_eq!(lower, Some(12.));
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
