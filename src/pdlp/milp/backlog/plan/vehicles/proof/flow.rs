//! After fixing the paid visits, measure shipments in units of space.
//! Each stock supplies the total volume available over the horizon.
//! Each order can enter at its arrival date and move to a later stop.
//! Dropping interim inventory limits gives a relaxation. The optimal
//! flow has integral volumes since every arc capacity is integral.

use super::{Budget, CLIENTS, PERIODS, PRODUCTS};

const VERTICES: usize = 2 + PRODUCTS + 3 * PERIODS + CLIENTS * PRODUCTS * PERIODS;
pub(super) const NONE: u16 = u16::MAX;
const INF: i64 = i64::MAX / 4;

struct Arc {
    end: u16,
    next: u16,
    cost: i64,
    free: i64,
}

pub(super) struct Flow {
    n: usize,
    first: [u16; VERTICES],
    edges: Vec<Arc>,
    parent: [u16; VERTICES],
    dist: [i64; VERTICES],
    queue: [u16; VERTICES],
    waiting: [bool; VERTICES],
}

impl Default for Flow {
    fn default() -> Self {
        Self {
            n: 0,
            first: [NONE; VERTICES],
            edges: Vec::new(),
            parent: [NONE; VERTICES],
            dist: [0; VERTICES],
            queue: [0; VERTICES],
            waiting: [false; VERTICES],
        }
    }
}

impl Flow {
    // A saturated zero-cost resource arc can carry a positive
    // shadow price. Capping it affects only the strength of the
    // next bound, since all nonnegative rates are admissible.
    pub(super) fn price(&self, from: usize, to: usize) -> u32 {
        u32::try_from((self.dist[to] - self.dist[from]).max(0)).unwrap_or(u32::MAX)
    }

    pub(super) fn clear(&mut self) {
        self.n = 2 + PRODUCTS;
        self.first[..self.n].fill(NONE);
        self.edges.clear();
    }

    pub(super) fn node(&mut self) -> usize {
        let i = self.n;
        self.n += 1;
        self.first[i] = NONE;
        i
    }

    pub(super) fn arc(&mut self, x: usize, y: usize, cap: i64, cost: i64) -> u16 {
        let pos = self.edges.len() as u16;
        self.edges.push(Arc {
            end: y as u16,
            next: self.first[x],
            free: cap,
            cost,
        });
        self.edges.push(Arc {
            end: x as u16,
            next: self.first[y],
            free: 0,
            cost: -cost,
        });
        self.first[x] = pos;
        self.first[y] = pos + 1;
        pos
    }

    pub(super) fn amount(&self, edge: u16) -> i64 {
        self.edges[edge as usize ^ 1].free
    }

    // With all sources enabled, also relax the return edges to
    // obtain feasible potentials on the entire residual network.
    fn paths(&mut self, all: bool) -> Option<()> {
        let mut length = if all { self.n } else { 1 };
        let mut front = 0;

        self.dist[..self.n].fill(INF);
        self.dist[..length].fill(0);
        self.waiting[..self.n].fill(false);

        for i in 0..length {
            self.waiting[i] = true;
            self.queue[i] = i as u16;
        }

        let mut work = 0;

        while length > 0 {
            let u = self.queue[front] as usize;
            self.waiting[u] = false;
            front = (front + 1) % VERTICES;
            length -= 1;
            work += 1;

            if work > self.n * self.n {
                return None;
            }
            let mut next = self.first[u];

            while next != NONE {
                let j = next;
                let arc = &self.edges[j as usize];
                next = arc.next;
                let v = arc.end as usize;

                if arc.free <= 0 || (!all && v == 0) {
                    continue;
                }

                let d = self.dist[u] + arc.cost;

                if d < self.dist[v] {
                    self.dist[v] = d;
                    self.parent[v] = j;

                    if (all || v != 1) && !self.waiting[v] {
                        self.waiting[v] = true;
                        self.queue[(front + length) % VERTICES] = v as u16;
                        length += 1;
                    }
                }
            }
        }
        Some(())
    }

    // Force equal source and sink potentials. For any feasible
    // shipment, the sum of the potential terms then telescopes to
    // zero. Multiplying negative reduced costs by arc capacities
    // gives a lower bound independent of the augmenting paths.
    fn certify(&mut self, base: i64, value: i64) -> Option<i64> {
        let edge = self.arc(1, 0, 1, 0);
        self.edges[edge as usize + 1].free = 1;
        self.paths(true)?;

        if self.dist[0] != self.dist[1] {
            return None;
        }

        let mut lower = i128::from(base);

        for pair in self.edges[..edge as usize].as_chunks::<2>().0 {
            let rc =
                pair[0].cost + self.dist[pair[1].end as usize] - self.dist[pair[0].end as usize];

            if rc < 0 {
                lower += i128::from(rc) * i128::from(pair[0].free + pair[1].free);
            }
        }
        (lower == i128::from(value)).then_some(value)
    }

    // Initially all positive-capacity arcs form a DAG. Augmenting
    // along a shortest residual path preserves absence of negative
    // cycles. Stop at the first nonnegative marginal cost.
    pub(super) fn cost(&mut self, base: i64, budget: &mut Budget<'_>) -> Option<i64> {
        if !budget.node() {
            return None;
        }

        let mut value = base;

        for _ in 0..2048 {
            self.paths(false)?;

            if self.dist[1] >= 0 {
                return self.certify(base, value);
            }

            if !budget.step() {
                return None;
            }

            let mut amount = INF;
            let mut end = 1;
            let mut hops = 0;

            while end != 0 {
                let j = self.parent[end] as usize;
                amount = amount.min(self.edges[j].free);
                end = self.edges[j ^ 1].end as usize;
                hops += 1;

                if hops >= self.n {
                    return None;
                }
            }
            value = value.checked_add(amount.checked_mul(self.dist[1])?)?;
            end = 1;

            while end != 0 {
                let j = self.parent[end] as usize;
                self.edges[j].free -= amount;
                self.edges[j ^ 1].free += amount;
                end = self.edges[j ^ 1].end as usize;
            }
        }
        None
    }
}
