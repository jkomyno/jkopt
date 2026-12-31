//! Assign each job once, minimizing the sum of absolute deviations
//! between the load in each bin and its share of total assigned load.
//! Fixing the total makes each bin's penalty depend only on its jobs.

use super::{Incumbent, Problem, candidate};
use crate::scalar::products::rounded_dot;

mod model;

struct Bin {
    row: usize,
    slack: [usize; 2],
    unit: f64,
    part: usize,
    capacity: usize,
    columns: Vec<usize>,
    weight: Vec<usize>,
}

struct Model {
    jobs: usize,
    bins: Vec<Bin>,
    denominator: usize,
    scale: f64,
    error: f64,
    fee: f64,
    base: f64,
}

impl Model {
    fn point(&self, p: &Problem, ids: &[usize], masks: &[u32], tol: f64) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];

        for (bin, &mask) in self.bins.iter().zip(masks) {
            for (j, &col) in bin.columns.iter().enumerate() {
                if mask & (1 << j) != 0 {
                    x[col] = 1.;
                }
            }
        }

        for bin in &self.bins {
            let (cols, vs) = p.constraints().row(bin.row);
            let residual = rounded_dot(cols.iter().zip(vs).map(|(&j, &a)| [a, x[j as usize]]));
            x[bin.slack[usize::from(residual > 0.)]] = residual.abs() / bin.unit;
        }

        candidate(p, x, ids, tol)
    }

    fn range(&self) -> (usize, usize, usize) {
        let mut lo = 0;
        let mut hi = 0;
        let mut step = 0;

        for j in 0..self.jobs {
            let weights = self.bins.iter().map(|b| b.weight[j]);
            let low = weights.clone().min().unwrap();
            lo += low;
            hi += weights.clone().max().unwrap();

            // Each assignment differs from the cheapest load for
            // this job by a multiple of the common step. Ignoring
            // capacities here can only add candidate totals.
            if step != 1 {
                for w in weights {
                    step = super::integral::gcd(step, (w - low) as i64);
                }
            }
        }

        (lo, hi, step.max(1) as usize)
    }
}

const MAX_PATTERNS: usize = 2_000_000;
const MAX_CHECKS: usize = 8_000_000;
const JOBS: usize = 20;

struct Patterns {
    offsets: Vec<u32>,
    masks: Vec<u32>,
    counts: Vec<u32>,
}

impl Patterns {
    fn at(&self, weight: usize) -> &[u32] {
        &self.masks[self.offsets[weight] as usize..self.offsets[weight + 1] as usize]
    }

    fn new(bin: &Bin, top: usize, left: &mut usize, stop: &impl Fn() -> bool) -> Option<Self> {
        // Count masks by exact weight and cardinality before storing
        // them. There are at most 2^20 subsets per bin, so each count
        // and cumulative offset fits in u32.
        let width = top.min(bin.weight.iter().sum()) + 1;
        let capacity = bin.capacity.min(bin.weight.len());
        let mut ways = vec![0u32; (capacity + 1) * width];
        ways[0] = 1;
        let mut total = 0usize;

        for (i, &w) in bin.weight.iter().enumerate() {
            if stop() {
                return None;
            }

            if w < width {
                for j in (0..capacity.min(i + 1)).rev() {
                    let (old, new) = ways.split_at_mut((j + 1) * width);
                    let n = (width - w).min(total + 1);

                    for (dst, src) in new[w..w + n].iter_mut().zip(&old[j * width..][..n]) {
                        *dst += *src;
                    }
                }
            }
            total += w;
        }

        let mut offsets = vec![0u32; width + 1];

        let mut counts = vec![0u32; width];

        for (n, row) in ways.chunks_exact(width).enumerate() {
            for (q, &amount) in row.iter().enumerate() {
                if amount != 0 {
                    offsets[q + 1] += amount;
                    counts[q] |= 1 << n;
                }
            }
        }
        drop(ways);

        let mut size = 0u32;

        // The cursor for q starts at the end of q - 1 and advances
        // to the end of q as the masks are written.
        for end in &mut offsets[1..] {
            let count = *end;
            *end = size;
            size += count;
        }

        if size as usize > *left {
            return None;
        }

        let mut masks = vec![0u32; size as usize];
        // Children append strictly larger job indices, largest
        // last. The unvisited siblings on the stack are all smaller.
        let mut stack = [(0u32, 0usize, 0usize); JOBS];
        let mut depth = 1;

        while depth > 0 {
            depth -= 1;
            let (mask, weight, start) = stack[depth];

            if (*left).is_multiple_of(1024) && stop() {
                return None;
            }

            *left -= 1;
            masks[offsets[weight + 1] as usize] = mask;
            offsets[weight + 1] += 1;

            if mask.count_ones() as usize == capacity {
                continue;
            }

            for (k, &w) in bin.weight.iter().enumerate().skip(start) {
                let next = weight + w;

                if next < width {
                    stack[depth] = (mask | 1 << k, next, k + 1);
                    depth += 1;
                }
            }
        }

        Some(Self {
            offsets,
            masks,
            counts,
        })
    }
}

struct Row<'a> {
    index: usize,
    groups: Vec<(isize, &'a [u32])>,
    total: usize,
    suffix: [usize; JOBS + 1],
}

fn bits(mut mask: u32) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let j = mask.trailing_zeros();
        mask &= mask - 1;
        Some(j as usize)
    })
}

const INF: usize = usize::MAX / 4;

// Ignoring overlap, minimize the remaining loss for each exact number
// of jobs. A finite answer is a lower bound, even with repeated jobs.
// Rank totals with the min-cost convolution alone. The bound is
// independent of bin order. Build the sorted mask groups and suffix
// bounds in the same workspace only for a total we actually visit.
fn rows<'a, const PLAN: bool>(
    model: &Model,
    patterns: &'a [Patterns],
    target: usize,
    limit: usize,
    rows: &mut [Row<'a>],
) -> Option<usize> {
    let mut lower = 0;

    for (index, (bin, p)) in model.bins.iter().zip(patterns).enumerate() {
        let center = bin.part * target;
        let radius = (limit - 1) / 2;
        let lo = center.saturating_sub(radius).div_ceil(model.denominator);
        let hi = ((center + radius) / model.denominator).min(p.counts.len() - 1);
        let row = &mut rows[index];
        row.index = index;
        row.groups.clear();
        row.total = 0;
        row.suffix.fill(INF);

        let mut cheap = INF;

        for q in lo..=hi {
            if p.counts[q] == 0 {
                continue;
            }
            let delta = (q * model.denominator) as isize - center as isize;
            let price = delta.unsigned_abs();
            cheap = cheap.min(price);

            for count in bits(p.counts[q]) {
                row.suffix[count] = row.suffix[count].min(price);
            }

            if PLAN {
                row.groups.push((delta, p.at(q)));
                row.total += p.at(q).len();
            }
        }
        lower += cheap;

        if lower >= limit {
            return None;
        }

        if PLAN {
            row.groups.sort_unstable_by_key(|g| g.0.unsigned_abs());
        }
    }

    if PLAN {
        rows.sort_unstable_by_key(|g| g.total);
    }

    let mut next = [INF; JOBS + 1];
    next[0] = 0;

    for row in rows.iter_mut().rev() {
        let prices = row.suffix;
        row.suffix = [INF; JOBS + 1];

        for (j, &cost) in prices[..=model.jobs].iter().enumerate() {
            if cost == INF {
                continue;
            }
            for (k, &other) in next[..=model.jobs - j].iter().enumerate() {
                row.suffix[j + k] = row.suffix[j + k].min(cost + other);
            }
        }
        next = row.suffix;
    }
    (next[model.jobs] < limit).then_some(next[model.jobs])
}

struct Search<'a, F> {
    model: &'a Model,
    gap: usize,
    target: usize,
    checked: usize,
    pick: Vec<u32>,
    accept: F,
}

impl<F: FnMut(&[u32])> Search<'_, F> {
    // Checking a candidate touches the original matrix, including
    // side constraints that the placement search has relaxed.
    fn record(&mut self, cost: usize, stop: &impl Fn() -> bool) -> bool {
        if cost < self.gap {
            if stop() {
                return false;
            }

            self.gap = cost;
            (self.accept)(&self.pick);
        }
        true
    }

    fn visit(
        &mut self,
        rows: &[Row<'_>],
        free: u32,
        above: usize,
        below: usize,
        stop: &impl Fn() -> bool,
    ) -> bool {
        let row = &rows[0];
        let count = free.count_ones() as usize;

        if above + below + row.suffix[count] >= self.gap {
            return true;
        }

        if rows.len() == 1 {
            let bin = &self.model.bins[row.index];

            if count > bin.capacity {
                return true;
            }

            let weight: usize = bits(free).map(|j| bin.weight[j]).sum();
            let diff =
                (self.model.denominator * weight) as isize - (bin.part * self.target) as isize;

            if above as isize - below as isize + diff != 0 {
                return true;
            }
            let cost = above + below + diff.unsigned_abs();

            self.pick[row.index] = free;
            return self.record(cost, stop);
        }
        for &(delta, masks) in &row.groups {
            let plus = above + delta.max(0) as usize;
            let minus = below + (-delta).max(0) as usize;

            // All deviations sum to zero. A completion pays at least
            // as much on the opposite side of the current imbalance.
            if 2 * plus.max(minus) >= self.gap {
                continue;
            }
            for &mask in masks {
                self.checked += 1;

                if self.checked.is_multiple_of(1024) && (self.checked >= MAX_CHECKS || stop()) {
                    return false;
                }

                if mask & !free != 0 {
                    continue;
                }
                self.pick[row.index] = mask;

                if !self.visit(&rows[1..], free ^ mask, plus, minus, stop) {
                    return false;
                }
                if above + below + row.suffix[count] >= self.gap {
                    return true;
                }
            }
        }
        true
    }

    fn assign(
        &mut self,
        j: usize,
        total: usize,
        loads: &mut [usize],
        stop: &impl Fn() -> bool,
    ) -> bool {
        self.checked += 1;

        if self.checked.is_multiple_of(1024) && stop() {
            return false;
        }
        let bins = &self.model.bins;

        if j == self.model.jobs {
            let cost = bins
                .iter()
                .zip(loads.iter())
                .map(|(b, &q)| (q * self.model.denominator).abs_diff(total * b.part))
                .sum();

            return self.record(cost, stop);
        }

        for (i, bin) in bins.iter().enumerate() {
            if self.pick[i].count_ones() as usize == bin.capacity {
                continue;
            }

            let w = bin.weight[j];
            self.pick[i] |= 1 << j;
            loads[i] += w;

            if !self.assign(j + 1, total + w, loads, stop) {
                return false;
            }
            if self.gap == 0 {
                return true;
            }

            loads[i] -= w;
            self.pick[i] ^= 1 << j;
        }
        true
    }

    fn solve(&mut self, stop: &impl Fn() -> bool) -> usize {
        // With few choices the entire assignment tree fits in the work
        // budget even when every feasible load is far from its share.
        let bins = self.model.bins.len();

        if bins
            .checked_pow(self.model.jobs as u32)
            .is_some_and(|n| n <= 65_536)
        {
            if self.assign(0, 0, &mut vec![0; bins], stop) {
                return self.gap;
            }
            return 0;
        }
        self.by_total(stop)
    }

    fn by_total(&mut self, stop: &impl Fn() -> bool) -> usize {
        let (lo, hi, step) = self.model.range();
        let d = self.model.denominator;
        let mut left = MAX_PATTERNS;
        let mut patterns = Vec::with_capacity(self.model.bins.len());

        for bin in &self.model.bins {
            let Some(p) = Patterns::new(bin, (bin.part * hi) / d + 8, &mut left, stop) else {
                return 0;
            };
            patterns.push(p);
        }

        let mut lower = 0;
        let mut limit = (self.model.bins.len() * d / 3).max(d) + 1;

        let mut queue = Vec::new();
        let mut plan: Vec<_> = (0..patterns.len())
            .map(|index| Row {
                index,
                groups: Vec::new(),
                total: 0,
                suffix: [INF; JOBS + 1],
            })
            .collect();

        while limit <= 16 * d + 1 {
            self.gap = limit;

            for (i, target) in (lo..=hi).step_by(step).enumerate() {
                if i.is_multiple_of(64) && stop() {
                    return lower;
                }

                if let Some(bound) = rows::<false>(self.model, &patterns, target, limit, &mut plan)
                {
                    queue.push((bound, target));
                }
            }

            queue.sort_unstable();

            for (bound, target) in queue.drain(..) {
                if bound >= self.gap {
                    break;
                }
                self.target = target;
                lower = lower.max(bound);

                if stop() {
                    return lower;
                }

                // A tighter incumbent can remove an entire total.
                let Some(tighter) =
                    rows::<true>(self.model, &patterns, target, self.gap, &mut plan)
                else {
                    continue;
                };
                debug_assert!(tighter >= bound);

                if !self.visit(&plan, (1 << self.model.jobs) - 1, 0, 0, stop) {
                    return lower;
                }
            }

            if self.gap < limit {
                return self.gap;
            }
            lower = limit;
            limit *= 2;
        }

        lower
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
) -> Option<(Incumbent, Option<f64>)> {
    if stop() {
        return None;
    }

    let model = Model::read(p, ids)?;
    let mut best = None::<Incumbent>;
    let mut search = Search {
        model: &model,
        gap: usize::MAX,
        target: 0,
        checked: 0,
        pick: vec![0; model.bins.len()],
        accept: |masks: &[u32]| {
            if let Some(pt) = model.point(p, ids, masks, tol)
                && best.as_ref().is_none_or(|old| pt.objective < old.objective)
            {
                if best.is_none() {
                    found();
                }
                best = Some(pt);
            }
        },
    };
    let units = search.solve(&stop);
    let lower = (((units as f64 - model.error).next_down() / model.scale).next_down()).max(0.);
    let variable = super::rounding::product(lower, model.fee).0;
    let bound = super::rounding::sum(variable, model.base).0;
    bound.is_finite().then_some((best?, Some(bound)))
}

#[cfg(test)]
mod tests;
