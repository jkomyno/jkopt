//! Fixed-charge transport with integral margins and independent
//! opening decisions. Discard side constraints only in the bound.
//! Fixing the switches leaves a bipartite flow with integral supplies
//! and capacities, hence an integral optimal flow exists. A switch on
//! an unused lane can be turned off at no cost in this relaxation.
//!
//! Split each lane's cost across its endpoints, then enumerate the
//! local allocations compatible with a small total excess. Every
//! cheaper integer plan must use one of those allocations at every
//! endpoint. A full search that finds a match therefore prices the
//! whole relaxation. Accept only if the lift also passes every original
//! row, including any extra restrictions omitted from the bound.

use super::{Incumbent, Lane, Problem, candidate, read, small};

mod forest;
mod prices;
mod profiles;
mod search;
#[cfg(test)]
mod tests;
mod units;

const N: usize = 64;
const SCALE: i64 = 4096;
const INF: i64 = 1 << 57;

struct Budget<'a> {
    remaining: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Budget<'_> {
    fn take(&mut self, n: usize) -> Option<()> {
        let prior = self.remaining;
        self.remaining = prior.checked_sub(n)?;

        if prior / 8192 != self.remaining / 8192 && (self.stop)() {
            return None;
        }
        Some(())
    }
}

fn members(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let i = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(i)
    })
}

#[derive(Clone, Copy)]
struct Pattern {
    loss: i64,
    used: u64,
    ends: u64,
}

impl Pattern {
    // At most 63 units leave a margin. One bit per active neighbor
    // and one per cumulative quantity encode even a full split.
    fn new(loss: i64, used: u64, quantity: &[u8; N]) -> Self {
        let mut ends = 0;
        let mut sum = 0;

        for i in members(used) {
            sum += quantity[i];
            ends |= 1 << sum;
        }
        Self { loss, used, ends }
    }

    fn shipments(self) -> impl Iterator<Item = (usize, u8)> {
        let mut start = 0;
        members(self.used)
            .zip(members(self.ends))
            .map(move |(i, end)| {
                let q = (end - start) as u8;
                start = end;
                (i, q)
            })
    }

    fn quantity(self, i: usize) -> u8 {
        self.shipments()
            .find(|&(j, _)| j == i)
            .map_or(0, |(_, q)| q)
    }
}

// Lane costs are below 2^34 in scaled units. The two shares
// stay below 2^39 in magnitude, a margin sees at most 63 lanes,
// and the entire model has at most 64 margins. All finite cost
// sums, differences and thresholds fit comfortably in i64.
struct Edge {
    ends: [usize; 2],
    // There are at most 1,024 switches and as many flow columns.
    flow: u16,
    switch: u16,
    cap: usize,
    fixed: i64,
    rate: i64,
    shares: usize,
    tails: [usize; 2],
}

impl Edge {
    fn cost(&self, q: usize) -> i64 {
        if q == 0 {
            0
        } else {
            self.fixed + self.rate * q as i64
        }
    }

    fn prices(&self, side: usize) -> std::ops::Range<usize> {
        let start = self.shares + side * (self.cap + 1);
        start..start + self.cap + 1
    }
}

// One price per possible shipment and one suffix per possible
// remainder at each endpoint. Reuse the suffixes for conditional
// costs and the working rows for listing compatible allocations.
struct Tables {
    prices: Vec<i64>,
    tails: Vec<i64>,
    width: usize,
    rows: Vec<i64>,
}

impl Tables {
    fn new(edges: &mut [Edge], amounts: &[usize]) -> Self {
        let (mut prices, mut tails) = (0, 0);

        for edge in &mut *edges {
            edge.shares = prices;
            prices += 2 * (edge.cap + 1);

            for (s, i) in edge.ends.into_iter().enumerate() {
                edge.tails[s] = tails;
                tails += amounts[i] + 1;
            }
        }

        let width = amounts.iter().max().copied().unwrap_or(0) + 1;
        let mut table = Self {
            prices: vec![0; prices],
            tails: vec![0; tails],
            width,
            rows: vec![0; width * amounts.len()],
        };

        for edge in edges {
            for s in 0..2 {
                for (k, v) in table.prices[edge.prices(s)].iter_mut().enumerate() {
                    *v = edge.cost(k) / 2;
                }
            }
        }

        table
    }
}

// Without the coloring, a triangle of unit margins admits a half
// unit on each lane even though no integral assignment is possible.
fn colors(neighbors: &[u64]) -> Option<[u64; 2]> {
    let mut unvisited = u64::MAX >> (N - neighbors.len());
    let mut color = [0u64; 2];

    while unvisited != 0 {
        let mut layer = 1 << unvisited.trailing_zeros();
        let mut side = 0;

        while layer != 0 {
            color[side] |= layer;
            unvisited &= !layer;
            let adjacent = members(layer).fold(0, |mask, i| mask | neighbors[i]);

            if adjacent & color[side] != 0 {
                return None;
            }
            layer = adjacent & unvisited;
            side ^= 1;
        }
    }

    Some(color)
}

fn closed(p: &Problem) -> Vec<bool> {
    let mut empty = vec![false; p.num_vars()];

    for i in 0..p.num_rows() {
        let (cols, coefs) = p.constraints().row(i);

        if let [j] = cols {
            let rows = p.row_bounds();

            if (coefs[0] > 0. && rows.upper()[i] == 0.) || (coefs[0] < 0. && rows.lower()[i] == 0.)
            {
                empty[*j as usize] = true;
            }
        }
    }
    empty
}

// Release the original lane records and closure flags before
// allocating the price tables.
fn connect(
    p: &Problem,
    ids: &[usize],
    lanes: Vec<Lane>,
    amounts: &[usize],
    neighbors: &mut [u64],
) -> Option<Vec<Edge>> {
    let mut edges = Vec::with_capacity(lanes.len());
    let empty = closed(p);

    for lane in &lanes {
        let [i, j] = lane.ends;
        let cap = amounts[i].min(amounts[j]).min(small(lane.cap)? as usize);

        if cap == 0 || empty[lane.flow] || empty[lane.switch] {
            continue;
        }

        if i == j || neighbors[i] & (1 << j) != 0 {
            return None;
        }
        neighbors[i] |= 1 << j;
        neighbors[j] |= 1 << i;
        edges.push(Edge {
            ends: lane.ends,
            flow: lane.flow as u16,
            switch: lane.switch as u16,
            cap,
            fixed: i64::from(small(lane.setup)?) * SCALE,
            rate: i64::from(small(lane.rate.abs())?) * lane.rate.signum() as i64 * SCALE,
            shares: 0,
            tails: [0; 2],
        });
    }
    if lanes.len() != ids.len() {
        // With a zero capacity the opening coefficient vanishes.
        // An unlinked shipment must be forced to zero and every
        // omitted switch must be free to turn off in the relaxation.
        let mut covered = empty;

        for lane in &lanes {
            covered[lane.flow] = true;
        }
        for &j in ids {
            if p.objective()[j] < 0. {
                return None;
            }
            covered[j] = true;
        }
        if covered.contains(&false) {
            return None;
        }
    }

    Some(edges)
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if ids.len() > 1024 || 2 * ids.len() != p.num_vars() || stop() {
        return None;
    }
    let (mut lanes, mut margins) = read(p, ids)?;
    let n = margins.len();

    if !(4..=N).contains(&n) {
        return None;
    }

    let (volume, currency) = units::normalize(&mut lanes, &mut margins)?;

    if margins.iter().any(|&v| v >= N as f64) {
        return None;
    }

    let mut amounts = [0; N];

    for (q, v) in amounts.iter_mut().zip(margins) {
        *q = v as usize;
    }
    let amounts = &amounts[..n];
    let mut neighbors = [0u64; N];
    let mut edges = connect(p, ids, lanes, amounts, &mut neighbors)?;
    let neighbors = &neighbors[..n];
    let sides = colors(neighbors)?;

    if stop() {
        return None;
    }

    let lift = |edges: &[Edge], mut x: Vec<f64>, value: i64| {
        if volume != 1. {
            for edge in edges {
                x[usize::from(edge.flow)] *= volume;
            }
        }

        let cost = units::exact_product(value as f64, currency)?;
        let point = candidate(p, x, ids, tol.min(1e-8))?;
        (point.objective == p.offset() + cost && !stop()).then_some(point)
    };

    if let Some((x, total)) = forest::allocate(&edges, amounts, sides, p.num_vars(), &stop)
        && let Some(point) = lift(&edges, x, i64::from(total))
    {
        return Some(point);
    }

    edges.sort_unstable_by_key(|e| (std::cmp::Reverse(e.cost(e.cap) / e.cap as i64), e.flow));
    let mut table = Tables::new(&mut edges, amounts);
    let mut budget = Budget {
        remaining: 80_000_000,
        stop: &stop,
    };
    let (lower, minima) = prices::price(&mut edges, amounts, &mut table, &mut budget)?;
    let mut options = Vec::with_capacity(n);
    // A complete, unmatched list excludes every cost through the
    // current target. A full buffer excludes nothing. Bisect between
    // the two results on the integral cost grid, including for credits.
    let mut first = (lower + SCALE - 1).div_euclid(SCALE);
    let mut full = None;
    let mut width = (lower.abs() / 64).max(SCALE);

    for _ in 0..6 {
        let target = match full {
            Some(end) if first >= end => return None,
            Some(end) => first + (end - first - 1) / 2,
            None => (lower + width).div_euclid(SCALE),
        };

        let slack = target * SCALE - lower;
        let start = match profiles::build(
            amounts,
            &edges,
            &minima,
            &mut table,
            slack,
            &mut options,
            &mut budget,
        ) {
            Ok(start) => start,
            Err(profiles::Limit::Work) => return None,
            Err(profiles::Limit::Space) => {
                full = Some(target);
                continue;
            }
        };

        if let Some((loss, selection)) = search::join(&options, &start[..=n], slack, &mut budget)? {
            let mut x = vec![0.; p.num_vars()];
            let mut total = 0;

            for e in &edges {
                let [i, j] = e.ends;
                let q = options[usize::from(selection[i])].quantity(j);

                if q != options[usize::from(selection[j])].quantity(i) {
                    return None;
                }
                x[usize::from(e.flow)] = f64::from(q);
                x[usize::from(e.switch)] = f64::from(q > 0);
                total += e.cost(usize::from(q));
            }
            if total != lower + loss || stop() {
                return None;
            }

            return lift(&edges, x, total / SCALE);
        }

        first = target + 1;
        // When each group already has many choices, doubling
        // the search radius can be much more expensive than
        // adding one intermediate price level.
        width += if options.len() > n * n {
            (width / 4).max(SCALE)
        } else {
            width
        };
    }
    None
}
