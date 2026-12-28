//! Maintain a minimum cost tension as additional difference bounds
//! arrive. For x[v] - x[u] <= b the dual sends nonnegative flow u -> v.
//! Its reduced cost is b + x[u] - x[v]. The dual divergence equals
//! the objective gradient, so complementary slackness gives an exact
//! lower bound whenever every residual length is nonnegative.
//!
//! A finite forward capacity c replaces a hard bound by the penalty
//! c * max(0, x[v] - x[u] - b). Capacity may be exhausted exactly when
//! the primal difference exceeds b. Parallel arcs sum their penalties.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

const NONE: u16 = u16::MAX;
const INF: i32 = 1 << 27;

#[derive(Clone, Copy)]
struct Arc {
    to: u16,
    next: u16,
    length: i32,
    capacity: i64,
}

pub(super) struct Network<'a, const K: usize> {
    n: usize,
    bounds: Vec<Arc>,
    first: [u16; K],
    pub(super) x: [i32; K],
    trail: Vec<(usize, i64)>,
    pub(super) bound: i64,
    dist: [i32; K],
    parent: [usize; K],
    queue: BinaryHeap<Reverse<(i32, usize)>>,
    paths: usize,
    stop: &'a dyn Fn() -> bool,
}

#[derive(Clone, Copy)]
pub(super) struct Mark<const K: usize> {
    x: [i32; K],
    bound: i64,
    arcs: usize,
    trail: usize,
}

impl<'a, const K: usize> Network<'a, K> {
    pub(super) fn new(n: usize, x: [i32; K], capacity: usize, stop: &'a dyn Fn() -> bool) -> Self {
        Self {
            n,
            bounds: Vec::with_capacity(capacity * 2),
            first: [NONE; K],
            x,
            trail: Vec::new(),
            bound: 0,
            dist: [0; K],
            parent: [0; K],
            queue: BinaryHeap::with_capacity(n),
            paths: 0,
            stop,
        }
    }

    // Initial arcs start with zero flow. Their inequalities must be
    // satisfied by the starting positions. Violated new hard bounds
    // go through `enforce`, which also repairs the dual optimum.
    pub(super) fn push(&mut self, a: usize, b: usize, w: i32, capacity: i64) -> Option<usize> {
        let k = self.bounds.len();

        if k + 1 >= usize::from(NONE) || a == b || capacity < 0 {
            return None;
        }
        self.bounds.push(Arc {
            to: b as u16,
            length: w,
            next: self.first[a],
            capacity,
        });
        self.bounds.push(Arc {
            to: a as u16,
            length: -w,
            next: self.first[b],
            capacity: 0,
        });
        self.first[a] = k as u16;
        self.first[b] = (k + 1) as u16;
        Some(k)
    }

    pub(super) fn save(&self) -> Mark<K> {
        Mark {
            x: self.x,
            bound: self.bound,
            arcs: self.bounds.len(),
            trail: self.trail.len(),
        }
    }

    // An unlimited arc retains the sentinel in both directions of
    // an update. Finite reverse capacities record cancellable flow.
    fn transfer(&mut self, k: usize, amount: i64) -> Option<()> {
        let c = &mut self.bounds[k].capacity;

        if *c != i64::MAX {
            *c -= amount;
        }

        let rev = &mut self.bounds[k ^ 1].capacity;

        if *rev != i64::MAX {
            *rev = rev.checked_add(amount).filter(|&v| v < i64::MAX)?;
        }
        Some(())
    }

    pub(super) fn restore(&mut self, mark: Mark<K>) {
        while self.trail.len() > mark.trail {
            let (k, amount) = self.trail.pop().unwrap();
            self.transfer(k ^ 1, amount)
                .expect("undo an existing transfer");
        }
        while self.bounds.len() > mark.arcs {
            let reverse = self.bounds.pop().unwrap();
            let forward = self.bounds.pop().unwrap();
            self.first[usize::from(forward.to)] = reverse.next;
            self.first[usize::from(reverse.to)] = forward.next;
        }
        self.x = mark.x;
        self.bound = mark.bound;
    }

    // During initialization seek any outstanding sink. Later find
    // a path back to the tail of the newly violated arc. That is the
    // only negative residual arc and we stop before scanning its tail.
    fn path(
        &mut self,
        start: usize,
        limit: i32,
        goal: impl Fn(usize) -> bool,
    ) -> Option<Option<usize>> {
        self.paths += 1;

        if self.paths > 1_000_000 || (self.paths % 128 == 1 && (self.stop)()) {
            return None;
        }
        self.queue.clear();
        self.dist[..self.n].fill(limit);
        self.dist[start] = 0;
        // Tight arcs often span most of the graph. Drain the current
        // distance layer directly. Each vertex enters it at most once.
        let mut tight = [0; K];
        tight[0] = start;
        let mut count = 1;

        loop {
            let (d, u) = if count > 0 {
                count -= 1;
                let u = tight[count];
                (self.dist[u], u)
            } else if let Some(Reverse(pair)) = self.queue.pop() {
                pair
            } else {
                break;
            };

            if self.dist[u] != d {
                continue;
            }
            if goal(u) {
                return Some(Some(u));
            }
            let mut cursor = self.first[u];

            while cursor != NONE {
                let k = usize::from(cursor);
                let arc = self.bounds[k];

                if arc.capacity > 0 {
                    let v = usize::from(arc.to);
                    let reduced = arc.length + self.x[u] - self.x[v];

                    if reduced < 0 {
                        return None;
                    }
                    let next = d + reduced;

                    if next < self.dist[v] {
                        self.dist[v] = next;
                        self.parent[v] = k;

                        if reduced == 0 {
                            tight[count] = v;
                            count += 1;
                        } else {
                            self.queue.push(Reverse((next, v)));
                        }
                    }
                }

                cursor = arc.next;
            }
        }
        Some(None)
    }

    fn shift(&mut self, radius: i32) {
        // Preserve the root phase. Tree intervals then bound every
        // potential independently of the number of augmentations.
        let origin = self.dist[0].min(radius);

        for (x, &d) in self.x[..self.n].iter_mut().zip(&self.dist) {
            *x += d.min(radius) - origin;
        }
    }

    fn capacity(&self, from: usize, mut to: usize) -> i64 {
        let mut amount = i64::MAX;

        while to != from {
            let k = self.parent[to];
            amount = amount.min(self.bounds[k].capacity);
            to = usize::from(self.bounds[k ^ 1].to);
        }
        amount
    }

    fn send(&mut self, from: usize, mut to: usize, amount: i64) -> Option<()> {
        while to != from {
            let k = self.parent[to];
            self.transfer(k, amount)?;
            self.trail.push((k, amount));
            to = usize::from(self.bounds[k ^ 1].to);
        }
        Some(())
    }

    pub(super) fn initialize(&mut self, gradient: &[i64], offset: i64) -> Option<()> {
        let mut remaining = gradient.to_vec();

        for a in 0..self.n {
            while remaining[a] > 0 {
                let b = self.path(a, INF, |j| remaining[j] < 0)??;
                let amount = self.capacity(a, b).min(remaining[a]).min(-remaining[b]);
                self.shift(self.dist[b]);
                self.send(a, b, amount)?;
                self.trail.clear();
                remaining[a] -= amount;
                remaining[b] += amount;
            }
        }

        if remaining.iter().any(|&v| v != 0) {
            return None;
        }

        self.bound = offset
            + gradient
                .iter()
                .zip(&self.x)
                .map(|(&w, &x)| w * i64::from(x))
                .sum::<i64>();
        Some(())
    }

    // A violated bound creates one negative arc. Cancel all improving
    // cycles that use it, or prove that a cycle has unbounded capacity
    // (the difference constraints themselves are inconsistent).
    pub(super) fn enforce(&mut self, a: usize, b: usize, w: i32, cutoff: i64) -> Option<bool> {
        let arc = self.push(a, b, w, i64::MAX)?;
        let mut violation = self.x[b] - self.x[a] - w;

        while violation > 0 {
            if self.path(b, violation, |j| j == a)?.is_none() {
                self.shift(violation);
                break;
            }
            let amount = self.capacity(b, a);
            violation -= self.dist[a];

            if amount == i64::MAX {
                return Some(false);
            }
            let gain = amount.checked_mul(i64::from(violation))?;
            self.bound = self.bound.checked_add(gain)?;

            if self.bound >= cutoff {
                return Some(false);
            }
            self.transfer(arc, amount)?;
            self.send(b, a, amount)?;
            self.shift(self.dist[a]);
        }
        Some(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::random_index;

    #[test]
    fn asymmetric_penalties_and_repeated_restores_match_grid_search() {
        let mut draw = random_index(387011);

        for _ in 0..96 {
            let mut network = Network::new(4, [0; 4], 32, &|| false);

            for j in 1..4 {
                network.push(0, j, 4, i64::MAX).unwrap();
                network.push(j, 0, 0, i64::MAX).unwrap();
            }

            let mut costs = vec![];

            for a in 0..4 {
                for b in 0..4 {
                    if a != b {
                        let distance = draw(3) as i32;
                        let price = 1 + draw(5) as i64;
                        network.push(a, b, distance, price).unwrap();
                        costs.push((a, b, distance, price));
                    }
                }
            }

            let cost = |x: [i32; 4]| {
                costs
                    .iter()
                    .map(|&(i, j, b, c)| c * i64::from((x[j] - x[i] - b).max(0)))
                    .sum::<i64>()
            };

            let root = network.save();

            for _ in 0..8 {
                network.restore(root);
                let mut limits = vec![];

                for _ in 0..6 {
                    let i = draw(4);
                    let j = (i + 1 + draw(3)) % 4;
                    let b = draw(8) as i32 - 4;
                    limits.push((i, j, b));
                    let best = (0..125)
                        .map(|k| [0, k % 5, k / 5 % 5, k / 25])
                        .filter(|x| limits.iter().all(|&(i, j, w)| x[j] - x[i] <= w))
                        .map(cost)
                        .min();

                    let mark = network.save();

                    if let Some(value) = best
                        && value > network.bound
                    {
                        assert_eq!(network.enforce(i, j, b, value), Some(false));
                        network.restore(mark);
                    }
                    let ok = network.enforce(i, j, b, i64::MAX).unwrap();
                    assert_eq!(ok.then_some(network.bound), best);

                    if !ok {
                        break;
                    }

                    assert_eq!(Some(cost(network.x)), best);
                    assert!(
                        limits
                            .iter()
                            .all(|&(i, j, w)| network.x[j] - network.x[i] <= w)
                    );
                }
            }
        }
    }
}
