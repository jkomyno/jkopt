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

mod prices;
mod profiles;
mod search;
#[cfg(test)]
mod tests;

const N: usize = 64;
const SCALE: i64 = 4096;
const INF: i64 = 1 << 57;
type Row = [i64; N];

struct Budget<'a> {
    remaining: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Budget<'_> {
    fn take(&mut self, n: usize) -> Option<()> {
        self.remaining = self.remaining.checked_sub(n)?;
        if self.remaining % 8192 < n && (self.stop)() {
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
    quantity: [u8; N],
}

// Lane costs are below 2^34 in scaled units. The two shares
// stay below 2^39 in magnitude, a margin sees at most 63 lanes,
// and the entire model has at most 64 margins. All finite cost
// sums, differences and thresholds fit comfortably in i64.
struct Edge {
    ends: [usize; 2],
    lane: usize,
    cap: usize,
    fixed: i64,
    rate: i64,
    price: [Row; 2],
    tail: [Row; 2],
}

impl Edge {
    fn cost(&self, q: usize) -> i64 {
        if q == 0 {
            0
        } else {
            self.fixed + self.rate * q as i64
        }
    }
    fn new(index: usize, lane: &Lane, cap: usize) -> Option<Self> {
        let mut edge = Self {
            ends: lane.ends,
            lane: index,
            cap,
            fixed: i64::from(small(lane.setup)?) * SCALE,
            rate: i64::from(small(lane.rate.abs())?) * lane.rate.signum() as i64 * SCALE,
            price: [[0; N]; 2],
            tail: [[0; N]; 2],
        };
        for k in 1..=cap {
            let half = edge.cost(k) / 2;
            edge.price[0][k] = half;
            edge.price[1][k] = half;
        }
        Some(edge)
    }
}

// Without the coloring, a triangle of unit margins admits a half
// unit on each lane even though no integral assignment is possible.
fn bipartite(neighbors: &[u64]) -> bool {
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
                return false;
            }
            layer = adjacent & unvisited;
            side ^= 1;
        }
    }
    true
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

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if ids.len() > 1024 || 2 * ids.len() != p.num_vars() || stop() {
        return None;
    }
    let (lanes, margins) = read(p, ids)?;
    let n = margins.len();
    if !(4..=N).contains(&n) || margins.iter().any(|&v| v >= N as f64) {
        return None;
    }
    let amounts = margins.into_iter().map(|q| q as usize).collect::<Vec<_>>();
    let mut neighbors = vec![0u64; n];
    let mut edges = Vec::with_capacity(lanes.len());
    let empty = closed(p);
    for (index, lane) in lanes.iter().enumerate() {
        let [i, j] = lane.ends;
        let cap = amounts[i].min(amounts[j]).min(lane.cap as usize);
        if cap == 0 || empty[lane.flow] || empty[lane.switch] {
            continue;
        }
        if i == j || neighbors[i] & (1 << j) != 0 {
            return None;
        }
        neighbors[i] |= 1 << j;
        neighbors[j] |= 1 << i;
        edges.push(Edge::new(index, lane, cap)?);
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
    if !bipartite(&neighbors) || stop() {
        return None;
    }
    edges.sort_by_cached_key(|e| std::cmp::Reverse(e.cost(e.cap) / e.cap as i64));
    let mut budget = Budget {
        remaining: 80_000_000,
        stop: &stop,
    };
    let (lower, minima) = prices::price(&mut edges, &amounts, &mut budget)?;
    let mut options = Vec::new();
    let mut slack = (lower.abs() / 64).max(SCALE);
    for _ in 0..6 {
        let start = profiles::build(&amounts, &edges, &minima, slack, &mut options, &mut budget)?;
        if let Some((loss, selection)) =
            search::join(&neighbors, &options, &start, slack, &mut budget)?
        {
            let mut x = vec![0.; p.num_vars()];
            let mut total = 0;
            for e in &edges {
                let [i, j] = e.ends;
                let q = options[usize::from(selection[i])].quantity[j];
                if q != options[usize::from(selection[j])].quantity[i] {
                    return None;
                }
                let lane = &lanes[e.lane];
                x[lane.flow] = f64::from(q);
                x[lane.switch] = f64::from(q > 0);
                total += e.cost(usize::from(q));
            }
            if total != lower + loss || stop() {
                return None;
            }
            let point = candidate(p, x, ids, tol.min(1e-8))?;
            return (point.objective == p.offset() + (total / SCALE) as f64 && !stop())
                .then_some(point);
        }
        slack *= 2;
    }
    None
}
