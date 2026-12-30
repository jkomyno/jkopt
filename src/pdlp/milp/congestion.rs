//! Minimize peak traffic when some vertices must select whole links.
//! Charge one unit for crossing a directed cut of selected links. Each
//! commodity pays at least its shortest-path distance per unit shipped.
//! Dividing this total by the number of charged links bounds the peak.
//! The thresholds used to discard designs come from other designs.

mod cycle;
mod read;

use super::{Bounds, Incumbent, Problem, candidate, certificate, presolve, reduce, rounding};
use std::collections::BinaryHeap;

// One byte per destination lists the possible origins. The denominator
// is divisible by all link counts through twelve.
const N: usize = 8;
const LINKS: u32 = 12;
const SCALE: u64 = 27_720;
const LOW: u64 = 0x0101010101010101;
const HIGH: u64 = LOW << 7;
const DIAGONAL: u64 = 0x8040201008040201;
const KEEP: usize = 256;

struct Model {
    n: usize,
    fixed: usize,
    out: [u8; N],
    incoming: [u8; N],
    edge: [[usize; N]; N],
    demand: [[u32; N]; N],
    columns: cycle::Columns,
}

struct Distances {
    // Demand for t from origins outside each mask.
    outside: [[u32; 256]; N],
    cuts: Vec<u64>,
    n: usize,
}

fn origins(word: u64, t: usize) -> u8 {
    (word >> (8 * t)) as u8
}

impl Distances {
    fn new(model: &Model) -> Self {
        let n = model.n;
        let mut outside = [[0; 256]; N];
        let mut targets = [0u64; 256];

        for (t, row) in outside.iter_mut().enumerate().take(n) {
            row[0] = model.demand[..n].iter().map(|d| d[t]).sum();
        }

        for set in 1usize..(1 << n) {
            let prev = set & (set - 1);
            let s = set.trailing_zeros() as usize;
            targets[set] = targets[prev] | (255u64 << (8 * s));

            for (t, row) in outside[..n].iter_mut().enumerate() {
                row[set] = row[prev] - model.demand[s][t];
            }
        }

        let cuts = (1..(1 << model.fixed))
            .rev()
            .map(|set| (set as u64 * LOW) & !targets[set])
            .collect();

        Self { outside, cuts, n }
    }

    fn price(&self, graph: u64, paid: u64, cutoff: u64) -> u64 {
        // Compute all zero-price predecessor sets at once. Each byte
        // containing k gains all the predecessors of k. The scalar is
        // one byte wide, so the product has no carry between vertices.
        let mut free = graph & !paid;

        for k in 0..self.n {
            free |= ((free >> k) & LOW) * u64::from(origins(free, k));
        }

        // At most n(n-1) demands of 10^6 and n-1 steps per path.
        // The unscaled volume fits in u32, the scaled one in 44 bits.
        let mut volume = 0u32;

        for (t, outside) in self.outside[..self.n].iter().enumerate() {
            volume += outside[origins(free, t) as usize];
        }
        if volume == 0 {
            return 0;
        }

        let count = paid.count_ones();

        if count == 0 {
            return u64::MAX;
        }
        let scale = SCALE / u64::from(count);

        if u64::from(volume) * scale >= cutoff {
            return cutoff;
        }

        // At each positive distance, count exactly the demands still
        // unreached. A shortest simple path uses at most n-1 arcs.
        for (t, outside) in self.outside[..self.n].iter().enumerate() {
            let mut seen = origins(free, t);

            while outside[seen as usize] != 0 {
                let mut next = seen;
                let mut open = seen;

                while open != 0 {
                    next |= origins(graph, open.trailing_zeros() as usize);
                    open &= open - 1;
                }
                if next == seen {
                    return u64::MAX;
                }
                open = next & !seen;

                while open != 0 {
                    next |= origins(free, open.trailing_zeros() as usize);
                    open &= open - 1;
                }
                seen = next;
                volume += outside[seen as usize];
            }
        }
        u64::from(volume) * scale
    }
}

struct Search<'a> {
    model: &'a Model,
    distances: Distances,
    choices: [Vec<u64>; N],
    pool: BinaryHeap<(u64, u64)>,
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn threshold(&self) -> u64 {
        if self.pool.len() == KEEP {
            self.pool.peek().unwrap().0
        } else {
            u64::MAX
        }
    }

    fn graph(&self, selected: u64) -> u64 {
        let mut g = selected | DIAGONAL;
        let other =
            u64::from((u8::MAX >> (N - self.model.n)) & !((1u16 << self.model.fixed) - 1) as u8);

        for (t, &incoming) in self.model.incoming[..self.model.n].iter().enumerate() {
            // A saturated destination can take no fractional incoming
            // links. Otherwise relax all the remaining choices to open.
            if origins(selected, t).count_ones() < u32::from(incoming) {
                g |= other << (8 * t);
            }
        }
        g
    }

    fn visit(&mut self, i: usize, selected: u64, remaining: u64) -> Option<()> {
        self.left = self.left.checked_sub(1)?;

        if self.left.is_multiple_of(1024) && (self.stop)() {
            return None;
        }

        if i == self.model.fixed {
            let graph = self.graph(selected);
            let cutoff = self.threshold();
            let mut score = 0;

            for &cut in &self.distances.cuts {
                score = score.max(self.distances.price(graph, selected & cut, cutoff));

                if score >= cutoff {
                    return Some(());
                }
            }

            if self.pool.len() == KEEP {
                *self.pool.peek_mut().unwrap() = (score, selected);
            } else {
                self.pool.push((score, selected));
            }
            return Some(());
        }
        // Each unassigned origin can contribute at most one incoming
        // link, except at its own destination. Test every degree at
        // once. The first byte to borrow always has its high bit set.
        let count = self.model.n - i - 1;
        let later = (LOW >> (8 * (N - self.model.n))) & !(LOW >> (8 * (N - 1 - i)));
        let available = (count as u64) * LOW - later;

        for k in 0..self.choices[i].len() {
            let targets = self.choices[i][k];
            let left = remaining.wrapping_sub(targets);

            if (left | available.wrapping_sub(left)) & HIGH == 0 {
                self.visit(i + 1, selected | (targets << i), left)?;
            }
        }
        Some(())
    }
}

impl Model {
    fn designs(&self, stop: &dyn Fn() -> bool) -> Option<(u64, Vec<(u64, u64)>)> {
        let mut search = Search {
            model: self,
            distances: Distances::new(self),
            choices: std::array::from_fn(|i| {
                if i >= self.fixed {
                    return Vec::new();
                }

                (1u16..1 << self.n)
                    .filter(|&s| s & (1 << i) == 0 && s.count_ones() == u32::from(self.out[i]))
                    .map(|s| {
                        (0..self.n).fold(0, |mask, t| mask | (u64::from((s >> t) & 1) << (8 * t)))
                    })
                    .collect()
            }),
            pool: BinaryHeap::with_capacity(KEEP),
            left: 3_000_000,
            stop,
        };
        search.visit(0, 0, u64::from_le_bytes(self.incoming))?;
        // Every design outside the pool has a valid bound at least
        // this high. Reprice the survivors with arbitrary link subsets.
        let cutoff = search.threshold();
        let mut survivors = Vec::with_capacity(search.pool.len());

        while let Some((mut score, selected)) = search.pool.pop() {
            if stop() {
                return None;
            }

            let graph = search.graph(selected);
            let mut mask = selected;

            while mask != 0 && score < cutoff {
                score = score.max(search.distances.price(graph, mask, cutoff));
                mask = (mask - 1) & selected;
            }
            if score < cutoff || (survivors.is_empty() && cutoff != u64::MAX) {
                survivors.push((score, selected));
            }
        }
        survivors.sort_unstable();
        Some((cutoff, survivors))
    }

    fn fix(&self, p: &Problem, selected: u64) -> Option<Problem> {
        let mut low = p.var_bounds().lower().to_vec();
        let mut high = p.var_bounds().upper().to_vec();

        for (s, edges) in self.edge[..self.fixed].iter().enumerate() {
            for (t, &j) in edges[..self.n].iter().enumerate() {
                if s == t {
                    continue;
                }
                let v = f64::from((origins(selected, t) >> s) & 1);
                low[j] = low[j].max(v);
                high[j] = high[j].min(v);
            }
        }

        let mut node = p.clone();
        node.set_var_bounds(Bounds::new(low, high).ok()?).ok()?;
        Some(node)
    }
}

fn lower(v: u64) -> f64 {
    if v == u64::MAX {
        f64::INFINITY
    } else {
        rounding::quotient(v as f64, SCALE as f64).0
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
    mut solve: impl FnMut(&Problem) -> Option<super::super::Solution>,
) -> Option<(Incumbent, f64)> {
    let model = Model::read(p, ids)?;

    if stop() {
        return None;
    }

    if let Some(point) = model.routed(p, ids) {
        let price = point.objective;

        found();
        return Some((point, price));
    }
    let (cutoff, choices) = model.designs(&stop)?;
    let mut bound = lower(cutoff);
    let mut best: Option<Incumbent> = None;

    for (i, (score, selected)) in choices.into_iter().enumerate() {
        let mut estimate = lower(score);

        if i >= 12
            || stop()
            || best.as_ref().is_some_and(|point| {
                point.objective - estimate <= tol * point.objective.abs().max(1.)
            })
        {
            bound = bound.min(estimate);
            break;
        }

        let mut lp = model.fix(p, selected)?;

        if let presolve::Reduction::Tightened(vars) = presolve::propagate(&lp, None, &stop) {
            lp.set_var_bounds(vars).ok()?;
        }
        let small = reduce::compress(&lp, ids, &stop)?;
        let q = &small.problem;
        let Some(solution) = solve(q) else {
            bound = bound.min(estimate);
            break;
        };

        if solution.y.len() == q.num_rows()
            && let Some(b) = certificate::lower_bound(q, q.var_bounds(), &solution.y)
                .or_else(|| certificate::repair_prices(q, q.var_bounds(), &solution.y))
        {
            estimate = estimate.max(b);
        }

        if solution.x.len() == q.num_vars()
            && let Some(point) = candidate(p, small.expand(p, solution.x), ids, tol)
            && best
                .as_ref()
                .is_none_or(|old| point.objective < old.objective)
        {
            if best.is_none() {
                found();
            }
            best = Some(point);
        }

        bound = bound.min(estimate);
    }

    let best = best?;
    Some((best, bound))
}

#[cfg(test)]
mod tests;
