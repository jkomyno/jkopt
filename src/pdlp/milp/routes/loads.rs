//! Capacity cuts and fractional shipment bounds for fleets of simple paths.
//! The search works on a relaxation. The final assignment must pay its
//! exact lower bound and satisfy every row of the original model.

mod pool;
mod price;
mod read;

#[cfg(test)]
mod tests;

use super::super::{
    MilpSolution, Presolve, Problem, binary_mask, bits as indices, candidate, integral, units,
};

// A physical link fits in a bit of a u64. A selection of four simple
// paths has at most 28 legs, even when two vehicles use the same link.
const N: usize = 8;
const K: usize = 4;
const GOODS: usize = 32;
const NONE: u16 = u16::MAX;

struct Vehicle {
    paid: u16,
    clocks: [u16; N],
    terminal: u16,
    first: [u16; N],
    last: [u16; N],
    gates: [u16; N * N],
}

impl Vehicle {
    fn new() -> Self {
        Self {
            paid: NONE,
            clocks: [NONE; N],
            terminal: NONE,
            first: [NONE; N],
            last: [NONE; N],
            gates: [NONE; N * N],
        }
    }
}

struct Limit {
    users: u8,
    terms: [u32; N * N],
    bound: u32,
    soft: bool,
}

struct Order {
    source: usize,
    target: usize,
    size: u32,
    protected: u8,
    // Per-link index into the vector of split variables.
    flow: [u16; N * N],
}

struct Split {
    total: u16,
    parts: [u16; K],
}

struct Fleet {
    n: usize,
    vehicles: Vec<Vehicle>,
    limits: Vec<Limit>,
    orders: Vec<Order>,
    transfers: u64,
    capacity: u32,
    split: Vec<Split>,
}

#[derive(Clone, Copy, Debug, Default)]
struct Path {
    links: u64,
    start: u8,
    len: u8,
    direct: u32,
    available: u8,
    cheap: u8,
}

impl Path {
    // A simple path has at most one outgoing arc at each stop.
    // The link mask therefore records its entire order.
    fn stops(self) -> impl Iterator<Item = usize> {
        std::iter::successors(Some(usize::from(self.start)), move |&u| {
            let targets = (self.links >> (N * u)) as u8;
            (targets != 0).then(|| targets.trailing_zeros() as usize)
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct Plan {
    paths: [Path; K],
    count: usize,
}

// Numerator and denominator of the fractional number of legs.
// Use a common denominator for every split in one assignment.
#[derive(Clone, Copy, Debug)]
struct Cost {
    num: i64,
    den: i64,
}

impl Cost {
    fn whole(hops: usize) -> Self {
        Self {
            num: hops as i64,
            den: 1,
        }
    }

    fn less(self, other: Self) -> bool {
        i128::from(self.num) * i128::from(other.den) < i128::from(self.den) * i128::from(other.num)
    }
}

struct Budget<'a> {
    left: usize,
    nodes: u64,
    pivots: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Budget<'_> {
    fn spend(&mut self, work: usize) -> Option<()> {
        let before = self.left;
        self.left = self.left.saturating_sub(work + 1);

        if before >> 15 != self.left >> 15 && (self.stop)() {
            self.left = 0;
        }
        (self.left != 0).then_some(())
    }
}

impl Plan {
    // Catalog entries can be shared by multiple vehicles. A lower
    // bound may reuse them freely. The witness needs a bijection.
    fn assign(&self, which: &mut [usize; K], pos: usize, used: u8) -> bool {
        if pos == self.count {
            return true;
        }
        for i in indices(u64::from(
            self.paths[pos].cheap & !used & ((1 << self.count) - 1),
        )) {
            which[pos] = i;

            if self.assign(which, pos + 1, used | 1 << i) {
                return true;
            }
        }
        false
    }

    fn lift(&self, f: &Fleet, shipment: &price::Shipment, x: &mut [i64]) -> Option<()> {
        let mut which = [0; K];

        if !self.assign(&mut which, 0, 0) {
            return None;
        }

        let den = shipment.cost.den;

        for (i, p) in self.paths[..self.count].iter().enumerate() {
            let v = &f.vehicles[which[i]];
            let len = usize::from(p.len);
            x[usize::from(v.paid)] = den;
            x[usize::from(v.first[usize::from(p.start)])] = den;
            x[usize::from(v.terminal)] = (len as i64 + 1) * den;
            let mut last = 0;

            for (j, u) in p.stops().enumerate() {
                x[usize::from(v.clocks[u])] = (j as i64 + 1) * den;
                last = u;
            }
            x[usize::from(v.last[last])] = den;

            for e in indices(p.links) {
                x[usize::from(v.gates[e])] = den;
            }
        }
        for v in &f.vehicles[self.count..] {
            x[usize::from(v.first[0])] = den;
            x[usize::from(v.last[0])] = den;
            x[usize::from(v.clocks[0])] = den;
            x[usize::from(v.terminal)] = 2 * den;
        }
        for item in &shipment.parts[..shipment.count] {
            let o = &f.orders[item.order];
            let share = item.share(o.size, shipment.scale, den)?;

            for (j, (path, edge)) in self.legs().enumerate() {
                if item.path >> j & 1 == 0 {
                    continue;
                }

                let s = f.split.get(usize::from(o.flow[edge]))?;
                x[usize::from(s.total)] += share;
                x[usize::from(s.parts[which[path]])] += share;
            }
        }

        let total = f.split.iter().map(|s| x[usize::from(s.total)]).sum::<i64>();

        (total == shipment.cost.num).then_some(())
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    limits: (u64, u64),
    result: &mut MilpSolution,
    stop: impl Fn() -> bool,
) -> Option<Presolve> {
    if stop() {
        return None;
    }

    let input = read::extract(p, ids)?;

    if stop() {
        return None;
    }

    let (nodes, iterations) = limits;
    let mut budget = Budget {
        left: 1 << 29,
        nodes: nodes.checked_sub(result.nodes)?,
        pivots: iterations.checked_sub(result.iterations)?,
        stop: &stop,
    };
    let answer = input.prove(&mut budget);
    // Charge every capacity LP, including interrupted attempts and
    // models whose optimum cannot be lifted to the original rows.
    result.nodes = nodes - budget.nodes;
    result.iterations = iterations - budget.pivots;
    let answer = answer?;

    if stop() {
        return None;
    }

    let Some((plan, shipment)) = answer else {
        return Some(Presolve::Infeasible);
    };

    let mut x = vec![0; p.num_vars()];
    plan.lift(&input.fleet, &shipment, &mut x)?;
    let point = input.restore(p, x, shipment.cost.den)?;
    let incumbent = candidate(p, point, ids, tolerance)?;
    (!stop()).then_some(Presolve::Optimal(incumbent))
}
