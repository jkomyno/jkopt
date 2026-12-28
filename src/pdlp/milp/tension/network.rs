//! Maintain a minimum cost tension as additional difference bounds
//! arrive. For x[v] - x[u] <= b the dual sends nonnegative flow u -> v.
//! Its reduced cost is b + x[u] - x[v]. The dual divergence equals
//! the objective gradient, so complementary slackness gives an exact
//! lower bound whenever every residual length is nonnegative.

use super::{Gate, Lift, N};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

const NONE: usize = usize::MAX;
const INF: i32 = 1 << 27;

#[derive(Clone, Copy)]
struct Arc {
    to: usize,
    length: i32,
    next: usize,
}

struct Search<'a> {
    n: usize,
    bounds: Vec<Arc>,
    first: [usize; N],
    x: [i32; N],
    flow: Vec<i64>,
    trail: Vec<(usize, i64)>,
    bound: i64,
    dist: [i32; N],
    parent: [usize; N],
    queue: BinaryHeap<Reverse<(i32, usize)>>,
    gates: &'a [Gate],
    best: [i32; N],
    cost: i64,
    paths: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    // Residual mates occupy consecutive slots. Forward capacities are
    // infinite. A reverse arc may cancel only previously sent flow.
    fn push(&mut self, a: usize, b: usize, w: i32) -> usize {
        let k = self.bounds.len();
        self.bounds.push(Arc {
            to: b,
            length: w,
            next: self.first[a],
        });
        self.bounds.push(Arc {
            to: a,
            length: -w,
            next: self.first[b],
        });
        self.first[a] = k;
        self.first[b] = k + 1;
        self.flow.push(0);
        k
    }

    fn pop(&mut self, mark: usize) {
        while self.trail.len() > mark {
            let (j, old) = self.trail.pop().unwrap();
            self.flow[j] = old;
        }
        let reverse = self.bounds.pop().unwrap();
        let forward = self.bounds.pop().unwrap();
        self.first[forward.to] = reverse.next;
        self.first[reverse.to] = forward.next;
        self.flow.pop();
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
        let mut tight = [0; N];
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
            let mut k = self.first[u];
            while k != NONE {
                let arc = self.bounds[k];
                if k & 1 == 0 || self.flow[k / 2] != 0 {
                    let reduced = arc.length + self.x[u] - self.x[arc.to];
                    if reduced < 0 {
                        return None;
                    }
                    let next = d + reduced;
                    if next < self.dist[arc.to] {
                        self.dist[arc.to] = next;
                        self.parent[arc.to] = k;
                        if reduced == 0 {
                            tight[count] = arc.to;
                            count += 1;
                        } else {
                            self.queue.push(Reverse((next, arc.to)));
                        }
                    }
                }
                k = arc.next;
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
            if k & 1 != 0 {
                amount = amount.min(self.flow[k / 2]);
            }
            to = self.bounds[k ^ 1].to;
        }
        amount
    }

    fn send(&mut self, from: usize, mut to: usize, amount: i64) -> Option<()> {
        while to != from {
            let k = self.parent[to];
            let j = k / 2;
            self.trail.push((j, self.flow[j]));
            self.flow[j] = self.flow[j].checked_add(if k & 1 == 0 { amount } else { -amount })?;
            to = self.bounds[k ^ 1].to;
        }
        Some(())
    }

    fn initialize(&mut self, gradient: &[i64], offset: i64) -> Option<()> {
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
    fn enforce(&mut self, a: usize, b: usize, w: i32) -> Option<bool> {
        let arc = self.push(a, b, w);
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
            if self.bound >= self.cost {
                return Some(false);
            }
            self.flow[arc / 2] = self.flow[arc / 2].checked_add(amount)?;
            self.send(b, a, amount)?;
            self.shift(self.dist[a]);
        }
        Some(true)
    }

    fn visit(&mut self, depth: usize) -> Option<()> {
        if self.bound >= self.cost {
            return Some(());
        }
        if depth >= N {
            return None;
        }
        // Prefer short intervals. The next forbidden run splits an
        // integer difference into disjoint lower and upper alternatives.
        for g in self.gates {
            let delta = self.x[g.b] - self.x[g.a];
            if let Some((lo, hi)) = g.gap(delta) {
                let mut children = [(g.a, g.b, lo), (g.b, g.a, -hi)];
                if delta - lo > hi - delta {
                    children.reverse();
                }
                let mark = self.trail.len();
                let x = self.x;
                let bound = self.bound;
                for (a, b, w) in children {
                    if self.enforce(a, b, w)? {
                        self.visit(depth + 1)?;
                    }
                    self.pop(mark);
                    self.x = x;
                    self.bound = bound;
                    if self.cost == bound {
                        break;
                    }
                }
                return Some(());
            }
        }
        self.cost = self.bound;
        self.best = self.x;
        Some(())
    }
}

pub(super) fn minimize(model: &Lift, stop: &dyn Fn() -> bool) -> Option<(i64, [i32; N])> {
    let n = model.gradient.len();
    let capacity = 2 * model.intervals.len() + N;
    let mut search = Search {
        n,
        bounds: Vec::with_capacity(capacity * 2),
        first: [NONE; N],
        x: model.initial,
        flow: Vec::with_capacity(capacity),
        trail: Vec::new(),
        bound: 0,
        dist: [0; N],
        parent: [0; N],
        queue: BinaryHeap::with_capacity(n),
        gates: &model.gates,
        best: [0; N],
        cost: i64::MAX,
        paths: 0,
        stop,
    };
    for &(a, b, l, h) in &model.intervals {
        search.push(a, b, h);
        search.push(b, a, -l);
    }
    search.initialize(&model.gradient, model.offset)?;
    search.visit(0)?;
    (search.cost != i64::MAX).then_some((search.cost, search.best))
}
