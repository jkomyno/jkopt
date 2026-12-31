//! Branch on the missing switches of an infeasible path. Acyclic
//! graphs may split and rejoin. Each arc can have its own gain.

use super::super::{Incumbent, candidate, units};
use super::{Problem, sum};

#[cfg(test)]
mod tests;

const MAX_VARS: usize = 512;
const MAX_ARCS: usize = 1024;

#[derive(Clone, Copy, Default)]
struct Link {
    to: u16,
    next: u16,
    switch: u32,
    closed: f64,
    open: f64,
}

impl Link {
    fn limit(self, on: u32) -> f64 {
        if self.switch & on == 0 {
            self.closed
        } else {
            self.open
        }
    }
}

// One-based adjacency lists leave zero as the empty list.
fn outgoing(mut first: u16, edges: &[Link]) -> impl Iterator<Item = Link> + '_ {
    std::iter::from_fn(move || {
        let edge = edges[usize::from(first.checked_sub(1)?)];
        first = edge.next;
        Some(edge)
    })
}

struct Dag<'a> {
    head: &'a [u16],
    edges: &'a [Link],
    order: &'a [u16],
    p: &'a Problem,
    best: u32,
    work: usize,
}

#[derive(Default)]
struct Conflict {
    first: u32,
    forced: u32,
    blocked: bool,
    lower: u32,
    used: u32,
}

impl Conflict {
    fn add(&mut self, options: u32) {
        if options == 0 {
            self.blocked = true;
            return;
        }
        if options.is_power_of_two() {
            self.forced |= options;
        }
        if self.first == 0 || self.first.count_ones() > options.count_ones() {
            self.first = options;
        }
        if options & self.used == 0 {
            self.lower += 1;
            self.used |= options;
        }
    }
}

impl Dag<'_> {
    // For switches currently off, track which ones could loosen the
    // path that gave each upper bound. An empty set at a violation
    // closes the branch. Disjoint paths each need a different switch.
    fn inspect(&self, on: u32, free: u32) -> Option<Conflict> {
        let vars = self.p.var_bounds();
        let mut upper = [0.; MAX_VARS];
        upper[..self.order.len()].copy_from_slice(vars.upper());

        let mut explain = [0u32; MAX_VARS];
        let mut conflict = Conflict::default();

        for &u in self.order {
            let u = usize::from(u);

            for edge in outgoing(self.head[u], self.edges) {
                let v = usize::from(edge.to);
                let rhs = edge.limit(on);
                let bound = sum(upper[u], rhs).1;

                if !bound.is_finite() {
                    return None;
                }
                if bound >= upper[v] {
                    continue;
                }

                let choices = explain[u] | (edge.switch & free);

                if bound < vars.lower()[v] {
                    conflict.add(choices);

                    if conflict.blocked
                        || on.count_ones() + conflict.lower >= self.best.count_ones()
                    {
                        return Some(conflict);
                    }
                    // Start a new explanation beyond this cut.
                } else {
                    upper[v] = bound;
                    explain[v] = choices;
                }
            }
        }
        Some(conflict)
    }

    fn visit(&mut self, on: u32, mut free: u32, stop: &impl Fn() -> bool) -> Option<()> {
        if on.count_ones() >= self.best.count_ones() {
            return Some(());
        }

        if stop() {
            return None;
        }

        self.work = self.work.checked_sub(self.order.len() + self.edges.len())?;
        let miss = self.inspect(on, free)?;
        let lower = on.count_ones() + miss.lower.max(miss.forced.count_ones());

        if miss.blocked || lower >= self.best.count_ones() {
            return Some(());
        }
        if miss.first == 0 {
            self.best = on;
            return Some(());
        }
        if miss.forced != 0 {
            return self.visit(on | miss.forced, free & !miss.forced, stop);
        }

        // Split on the first enabled switch of one violated path.
        // Earlier alternatives stay off in all subsequent branches.
        let mut choices = miss.first;

        while choices != 0 && lower < self.best.count_ones() {
            let bit = choices.isolate_lowest_one();
            choices ^= bit;
            free ^= bit;
            self.visit(on | bit, free, stop)?;
        }
        Some(())
    }

    fn point(&self, ids: &[usize]) -> Option<Incumbent> {
        let mut x = self.p.var_bounds().lower().to_vec();

        for (i, &j) in ids.iter().enumerate() {
            let flip = self.p.sense().sign() * self.p.objective()[j] < 0.;
            x[j] = f64::from((self.best & (1 << i) != 0) != flip);
        }
        for &u in self.order.iter().rev() {
            let u = usize::from(u);

            for edge in outgoing(self.head[u], self.edges) {
                let rhs = edge.limit(self.best);
                let need = sum(x[usize::from(edge.to)], -rhs).1;

                if !need.is_finite() {
                    return None;
                }
                x[u] = x[u].max(need);
            }
        }
        candidate(self.p, x, ids, 0.)
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();

    if !(1..=32).contains(&ids.len())
        || n > MAX_VARS
        || ids.len() + 2 > n
        || !(1..=MAX_ARCS).contains(&p.num_rows())
        || stop()
    {
        return None;
    }
    let costs = p.objective();
    let unit = costs.get(ids[0])?.abs();

    if unit == 0. || costs.iter().filter(|&&c| c != 0.).count() != ids.len() {
        return None;
    }

    let mut bits = [0u32; MAX_VARS];
    let vars = p.var_bounds();
    let mut all = 0;

    for (i, &j) in ids.iter().enumerate() {
        if costs.get(j)?.abs() != unit
            || vars.lower()[j] != 0.
            || vars.upper()[j] != 1.
            || bits[j] != 0
        {
            return None;
        }
        bits[j] = 1 << i;
        all |= bits[j];
    }

    let mut edges = [Link::default(); MAX_ARCS];
    let edges = &mut edges[..p.num_rows()];
    let mut head = [0u16; MAX_VARS];
    let mut degree = [0u16; MAX_VARS];

    for (i, edge) in edges.iter_mut().enumerate() {
        let (cols, a) = p.constraints().row(i);

        if !(2..=3).contains(&cols.len()) {
            return None;
        }

        let (lo, hi) = (p.row_bounds().lower()[i], p.row_bounds().upper()[i]);
        let (sign, b) = if lo == f64::NEG_INFINITY {
            (1., hi)
        } else if hi == f64::INFINITY {
            (-1., -lo)
        } else {
            return None;
        };

        let mut from = None;
        let mut to = None;
        let mut scale = None;
        let mut switch = 0;
        let mut charge = 0.;

        for (&j, &a) in cols.iter().zip(a) {
            let j = j as usize;

            if bits[j] != 0 {
                if switch != 0 {
                    return None;
                }
                switch = bits[j];
                charge = sign * a;

                if (costs[j] * p.sense().sign() < 0.) != (charge > 0.) {
                    return None;
                }
            } else {
                if *scale.get_or_insert(a.abs()) != a.abs() {
                    return None;
                }
                if sign * a > 0. {
                    to = Some(j);
                } else {
                    from = Some(j);
                }
            }
        }
        let (u, v, scale) = (from?, to?, scale?);
        // A negative minimizing cost means the original switch starts
        // at one. With either sign, paying for the switch must loosen
        // its arcs. Round the offset up so the cut remains necessary.
        let rhs = units::quotient(b, scale)?;
        let change = units::quotient(charge, scale)?;
        let enabled = sum(rhs, -change).1;

        if !enabled.is_finite() {
            return None;
        }

        *edge = Link {
            to: v as u16,
            next: head[u],
            switch,
            closed: rhs.min(enabled),
            open: rhs.max(enabled),
        };

        head[u] = i as u16 + 1;
        degree[v] += 1;
    }

    // Process arcs only after all inputs of their source. A cycle
    // leaves the queue empty before all vertices have been consumed.
    let mut order = [0u16; MAX_VARS];
    let mut len = 0;

    for (j, &d) in degree[..n].iter().enumerate() {
        if !vars.lower()[j].is_finite() || !vars.upper()[j].is_finite() {
            return None;
        }
        if d == 0 {
            order[len] = j as u16;
            len += 1;
        }
    }

    for start in 0..n {
        if start == len {
            return None;
        }

        for edge in outgoing(head[usize::from(order[start])], edges) {
            let remaining = &mut degree[usize::from(edge.to)];
            *remaining -= 1;

            if *remaining == 0 {
                order[len] = edge.to;
                len += 1;
            }
        }
    }
    // A full mask is a ceiling on cardinality. If even that mask
    // cannot lift, the ordinary MILP search determines the status.
    let mut dag = Dag {
        head: &head[..n],
        edges,
        order: &order[..n],
        p,
        best: all,
        work: 1 << 21,
    };
    dag.visit(0, all, &stop)?;
    dag.point(ids)
}
