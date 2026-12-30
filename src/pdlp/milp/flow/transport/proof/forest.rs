//! Small transportation forests. Moving flow around an undirected
//! cycle in the cheaper direction until one shipment disappears
//! preserves every margin and never increases the opening costs.
//! With the separate lane caps relaxed, some optimum is a forest.
//! The lift still has to meet every original capacity.

use super::{Edge, SCALE};
use crate::pdlp::milp::{assignment::bits, network::splits};

const N: usize = 10;
const WIDTH: usize = 8;
const INF: u16 = u16::MAX;

type Row = [u16; WIDTH];

#[derive(Clone, Copy)]
struct Site {
    signed: i16,
    slot: usize,
    fixed: Row,
    rate: Row,
    id: Row,
}

impl Site {
    const EMPTY: Self = Self {
        signed: 0,
        slot: 0,
        fixed: [INF; WIDTH],
        rate: [0; WIDTH],
        id: [INF; WIDTH],
    };

    // The full fixed charge and the product fit in u16 separately.
    // All costs are nonnegative, so discarding totals at or above
    // INF cannot hide a cheaper plan when the root fits.
    fn cost(&self, parent: usize, size: u16) -> u16 {
        self.fixed[parent].saturating_add(size * self.rate[parent])
    }
}

// Both branches exchange flow with the same supplier or buyer.
// With their sum fixed, testing one imbalance suffices.
fn branches(set: usize, net: &[i16]) -> impl Iterator<Item = (usize, usize)> + '_ {
    let q = net[set];
    let span = q.min(0)..=q.max(0);
    splits(set).filter(move |&(a, _)| span.contains(&net[a]))
}

fn children(
    set: usize,
    q: i16,
    sides: [u64; 2],
    sites: &[Site],
) -> impl Iterator<Item = (usize, &Site)> {
    let mask = set & sides[usize::from(q < 0)] as usize;
    bits(mask).filter_map(move |i| {
        let site = &sites[i];
        (site.signed.unsigned_abs() >= q.unsigned_abs()).then_some((i, site))
    })
}

pub(super) fn allocate(
    edges: &[Edge],
    amounts: &[usize],
    sides: [u64; 2],
    variables: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Vec<f64>, u16)> {
    let n = amounts.len();

    if n > N || sides.iter().any(|side| side.count_ones() as usize > WIDTH) {
        return None;
    }

    let mut sites = [Site::EMPTY; N];
    let mut max = [0; 2];

    for (s, mask) in sides.into_iter().enumerate() {
        for (slot, i) in bits(mask as usize).enumerate() {
            let q = amounts[i] as i16;
            max[s] = max[s].max(q);
            sites[i].slot = slot;
            sites[i].signed = if s == 0 { q } else { -q };
        }
    }
    let largest = i64::from(max[0].max(max[1]));

    for (k, e) in edges.iter().enumerate() {
        let [a, b] = e.ends;

        if e.cap < amounts[a].min(amounts[b])
            || e.rate < 0
            || e.rate / SCALE * largest > i64::from(INF)
        {
            return None;
        }
        for (u, v) in [(a, b), (b, a)] {
            let j = sites[v].slot;
            let links = &mut sites[u];
            links.id[j] = k as u16;
            links.fixed[j] = (e.fixed / SCALE) as u16;
            links.rate[j] = (e.rate / SCALE) as u16;
        }
    }

    // A branch can only attach to a parent of opposite sign.
    // Index the possible parents on that side in one compact row.
    // Balanced subsets can be served without an external parent.
    let root = n - 1;
    let count = 1 << root;
    let mut net = [0i16; 1 << (N - 1)];

    let mut table = vec![[INF; WIDTH]; count];
    table[0].fill(0);

    for set in 1..count {
        if set.is_multiple_of(128) && stop() {
            return None;
        }
        let first = &sites[set.trailing_zeros() as usize];
        let rest = set & (set - 1);
        let q = net[rest] + first.signed;
        net[set] = q;

        if q == 0 {
            let cost = table[rest][first.slot];
            table[set].fill(cost);
            continue;
        }
        if q > max[1] || -q > max[0] {
            continue;
        }
        let size = q.unsigned_abs();
        let mut row = [INF; WIDTH];

        // Connect the parent to a single child with enough capacity.
        for (child, site) in children(set, q, sides, &sites) {
            let prior = table[set ^ (1 << child)][site.slot];

            if prior == INF {
                continue;
            }

            for (j, val) in row.iter_mut().enumerate() {
                let cost = site.cost(j, size);
                *val = (*val).min(prior.saturating_add(cost));
            }
        }
        // Or the same parent takes two branches with compatible signs.
        for (a, b) in branches(set, &net) {
            let left = table[a];
            let right = table[b];

            for j in 0..WIDTH {
                row[j] = row[j].min(left[j].saturating_add(right[j]));
            }
        }
        table[set] = row;
    }
    let total = table[count - 1][sites[root].slot];

    if total == INF || net[count - 1] != -sites[root].signed {
        return None;
    }

    let mut x = vec![0.; variables];
    let mut stack = [(0, 0); N];
    stack[0] = (count - 1, root);
    let mut top = 1;

    'trace: while top > 0 {
        top -= 1;
        let (set, v) = stack[top];

        if set == 0 {
            continue;
        }
        let q = net[set];

        if q == 0 {
            stack[top] = (set & (set - 1), set.trailing_zeros() as usize);
            top += 1;
            continue;
        }

        let j = sites[v].slot;
        let target = table[set][j];
        let size = q.unsigned_abs();

        for (child, site) in children(set, q, sides, &sites) {
            let rest = set ^ (1 << child);
            let cost = site.cost(j, size);

            if table[rest][site.slot].saturating_add(cost) == target {
                let edge = &edges[usize::from(site.id[j])];
                x[usize::from(edge.flow)] = f64::from(size);
                x[usize::from(edge.switch)] = 1.;
                stack[top] = (rest, child);
                top += 1;
                continue 'trace;
            }
        }

        let (a, b) = branches(set, &net)
            .find(|&(a, b)| table[a][j].saturating_add(table[b][j]) == target)?;
        stack[top] = (a, v);
        stack[top + 1] = (b, v);
        top += 2;
    }

    Some((x, total))
}
