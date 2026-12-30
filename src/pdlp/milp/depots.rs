//! Price small distribution networks with a fixed fleet. Service rows
//! select one departure per customer across all vehicles. A balanced
//! integral flow is a union of cycles. Incoming cuts on all customer
//! subsets force each selected customer onto a cycle through a depot.
//! A vehicle can return to a depot from customers at most once, so it
//! has at most one such cycle. Discarding depot-only cycles and unnamed
//! auxiliary costs can only lower the cost. Accept this relaxation only
//! if its minimizer lifts at the same price under every original row.

use super::{Incumbent, Problem, binary, candidate, rounding};

mod read;

const NONE: usize = usize::MAX;
const STOPS: usize = 12;
const VISITS: usize = 16;
const VEHICLES: usize = 8;
const INF: u64 = u64::MAX / 2;

#[derive(Clone, Copy)]
struct Arc {
    from: usize,
    to: usize,
    direct: u64,
    pair: u64,
}

struct Node {
    row: usize,
    customer: usize,
    vehicle: usize,
}

struct Fleet {
    nodes: Vec<Node>,
    arcs: Vec<Arc>,
    flags: Vec<usize>,
    pairs: Vec<u64>,
    allowed: Vec<bool>,
    size: usize,
}

fn bits(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let j = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(j)
    })
}

struct Budget<'a> {
    remaining: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Budget<'_> {
    fn spend(&mut self, work: usize) -> Option<()> {
        let old = self.remaining;
        self.remaining = old.checked_sub(work)?;
        (old / 4096 == self.remaining / 4096 || !(self.stop)()).then_some(())
    }
}

#[derive(Default, Clone, Copy)]
struct Route {
    clients: usize,
    flags: u64,
    price: u64,
    columns: [u16; VISITS],
    len: u16,
    previous: u16,
}

struct Trips<'a> {
    model: &'a Fleet,
    p: &'a Problem,
    cost: &'a [u64],
    start: usize,
    heads: &'a mut [u16],
    options: Vec<Route>,
}

impl Trips<'_> {
    // At equal coverage, a cheaper route requiring a subset of the
    // charges wins for every possible choice of the other vehicles.
    // Link the alternatives in place. Index zero is the unused vehicle.
    fn keep(&mut self, mut route: Route, budget: &mut Budget<'_>) -> Option<()> {
        let head = &mut self.heads[route.clients];
        let mut i = *head;

        while i != 0 {
            budget.spend(1)?;
            let previous = &mut self.options[i as usize];

            if previous.price <= route.price && previous.flags & !route.flags == 0 {
                return Some(());
            }

            if route.price <= previous.price && route.flags & !previous.flags == 0 {
                route.previous = previous.previous;
                *previous = route;
                return Some(());
            }

            i = previous.previous;
        }

        if self.options.len() >= 16_384 {
            return None;
        }

        route.previous = *head;
        *head = self.options.len() as u16;
        self.options.push(route);
        Some(())
    }

    // Start at the depot immediately before the first customer.
    // Once back among depots, close the cycle without a second trip.
    fn extend(
        &mut self,
        from: usize,
        seen: u64,
        pairs: u64,
        route: Route,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        let g = self.model;
        let node = &g.nodes[from];
        let (cols, _) = self.p.constraints().row(node.row);
        budget.spend(cols.len())?;

        for &j in cols {
            let j = j as usize;
            let edge = g.arcs[j];

            if edge.from != from {
                continue;
            }

            let to = edge.to;
            let client = g.nodes[to].customer;

            if to != self.start && seen & (1 << to) != 0 {
                continue;
            }
            if node.customer == 0 && (from == self.start) == (client == 0) {
                continue;
            }
            let clients = route.clients | client;

            if route.clients & client != 0 || !g.allowed[node.vehicle * g.size + clients] {
                continue;
            }

            let mut next = route;
            next.clients = clients;
            next.columns[next.len as usize] = j as u16;
            next.len += 1;
            next.price += self.cost[j];
            next.flags |= edge.direct;

            for k in bits(pairs & edge.pair) {
                next.flags |= g.pairs[k];
            }
            if to == self.start {
                // Implications can share a fixed charge across trips.
                let mut pending = next.flags;

                while pending != 0 {
                    let k = pending.trailing_zeros() as usize;
                    let more = g.arcs[g.flags[k]].direct & !next.flags;
                    next.flags |= more;
                    pending = (pending & (pending - 1)) | more;
                }
                self.keep(next, budget)?;
            } else {
                self.extend(to, seen | 1 << to, pairs | edge.pair, next, budget)?;
            }
        }
        Some(())
    }
}

struct Partition<'a> {
    routes: Vec<Vec<Route>>,
    size: usize,
    charges: &'a [u64],
    lower: Vec<u64>,
    choice: [usize; VEHICLES],
    solution: [usize; VEHICLES],
    best: u64,
}

impl Partition<'_> {
    // Bound a suffix by the cheapest exact partition at travel cost
    // alone. Overlapping fixed charges are accounted for in the search.
    fn prepare(&mut self, budget: &mut Budget<'_>) -> Option<()> {
        let n = self.routes.len();
        self.lower[n * self.size] = 0;

        for i in (0..n).rev() {
            let (left, right) = self.lower[i * self.size..].split_at_mut(self.size);

            for route in &self.routes[i] {
                let other = (self.size - 1) ^ route.clients;
                budget.spend(1 << other.count_ones())?;
                let mut rest = other;

                loop {
                    let slot = &mut left[rest | route.clients];
                    *slot = (*slot).min(right[rest] + route.price);

                    if rest == 0 {
                        break;
                    }
                    rest = (rest - 1) & other;
                }
            }
        }
        Some(())
    }

    fn search(
        &mut self,
        i: usize,
        remaining: usize,
        paid: u64,
        cost: u64,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        if i == self.routes.len() {
            if remaining == 0 && cost < self.best {
                self.solution = self.choice;
                self.best = cost;
            }
            return Some(());
        }
        budget.spend(self.routes[i].len())?;

        for j in 0..self.routes[i].len() {
            let route = &self.routes[i][j];

            if route.clients & !remaining != 0 {
                continue;
            }
            let rest = remaining ^ route.clients;
            let lower = self.lower[(i + 1) * self.size + rest];
            let mut price = cost + route.price;

            if price + lower >= self.best {
                continue;
            }
            for k in bits(route.flags & !paid) {
                price += self.charges[k];
            }
            if price + lower < self.best {
                self.choice[i] = j;
                self.search(i + 1, rest, paid | route.flags, price, budget)?;
            }
        }
        Some(())
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();

    if n != ids.len()
        || n > 4096
        || p.num_rows() > 8192
        || p.constraints().nnz() > 1_000_000
        || !p
            .row_bounds()
            .lower()
            .iter()
            .zip(p.row_bounds().upper())
            .any(|(&l, &h)| l == 0. && h == 0.)
        || !binary(p, ids)
        || stop()
    {
        return None;
    }

    let sign = p.sense().sign();
    // Even the sum of all 4096 prices fits exactly in a binary64.
    let price = |x: f64| sign * x;

    if p.objective()
        .iter()
        .any(|&v| price(v) < 0. || price(v) > u32::MAX as f64 || v.fract() != 0.)
    {
        return None;
    }
    let g = Fleet::read(p, &stop)?;
    let cost: Vec<_> = p.objective().iter().map(|&v| price(v) as u64).collect();
    let mut budget = Budget {
        remaining: 4_000_000,
        stop: &stop,
    };

    let nvehicles = g.allowed.len() / g.size;
    let mut routes = Vec::with_capacity(nvehicles);

    let mut heads = vec![0; g.size];

    for (k, allowed) in g.allowed.chunks_exact(g.size).enumerate() {
        heads.fill(0);
        let mut options = Vec::with_capacity(allowed.iter().filter(|&&a| a).count());
        options.push(Route::default());
        let mut trips = Trips {
            model: &g,
            p,
            cost: &cost,
            start: 0,
            heads: &mut heads,
            options,
        };

        for (i, node) in g.nodes.iter().enumerate() {
            if node.vehicle == k && node.customer == 0 {
                trips.start = i;
                trips.extend(i, 1 << i, 0, Route::default(), &mut budget)?;
            }
        }
        routes.push(trips.options);
    }

    let mut charges = [0; 64];

    for (charge, &j) in charges.iter_mut().zip(&g.flags) {
        *charge = cost[j];
    }

    let mut plan = Partition {
        routes,
        size: g.size,
        charges: &charges,
        lower: vec![INF; (nvehicles + 1) * g.size],
        choice: [0; VEHICLES],
        solution: [0; VEHICLES],
        best: INF,
    };
    plan.prepare(&mut budget)?;
    plan.search(0, g.size - 1, 0, 0, &mut budget)?;

    if plan.best == INF || stop() {
        return None;
    }

    let mut x = vec![0.; n];

    for (k, options) in plan.routes.iter().enumerate() {
        let route = &options[plan.solution[k]];

        for &j in &route.columns[..route.len as usize] {
            x[j as usize] = 1.;
        }
        for i in bits(route.flags) {
            x[g.flags[i]] = 1.;
        }
    }

    let actual: u64 = x
        .iter()
        .zip(&cost)
        .filter(|(v, _)| **v == 1.)
        .map(|(_, c)| *c)
        .sum();

    if actual != plan.best {
        return None;
    }

    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests;
