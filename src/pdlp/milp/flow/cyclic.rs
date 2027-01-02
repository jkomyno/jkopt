//! Cyclic inventories with shared fixed charges. Relax the side constraints,
//! minimize over the remaining cycles and lift only a verified optimum.
//! No condition on the ordering of the rows or columns is needed.

mod read;

use super::super::{
    Incumbent, Problem, binary_mask, candidate, rounded_dot, row_distance, subsets,
};

// Input scaling is exact or recognition fails. Each quantity is at most
// 2^30, each rate at most 2^80. At most 1024 periods pay for both stock
// and purchases, and at most 1024 switches contribute a fee apiece.
const QUANTITY: f64 = 1024.;
const PRICE: f64 = (1_u64 << 60) as f64;
const INF: i128 = 1 << 125;
const MAX_PERIODS: usize = 128;
// One starting level, at most two forward and one backward per period.
const MAX_LEVELS: usize = 1 + 3 * MAX_PERIODS;

// The unreachable marker absorbs even a negative purchase or
// carrying cost. All finite partial costs are below 2^122 in magnitude.
fn add_cost(a: i128, b: i128) -> i128 {
    if a == INF || b == INF { INF } else { a + b }
}

#[derive(Default)]
struct Period {
    stock: usize,
    order: usize,
    demand: u32,
    capacity: u32,
    required: u16,
    excluded: u16,
    setup: i128,
}

// The reader admits at most 8192 rows and 3088 columns.
struct Bill {
    row: u16,
    output: u16,
    pivot: f64,
    divide_last: bool,
}

struct Inventory {
    cycles: Vec<Vec<Period>>,
    fees: Vec<i128>,
    rates: Vec<i128>,
    switches: Vec<(u16, u16)>,
    bills: Vec<Bill>,
    work: u64,
}

// With switches fixed, each edge constrains a stock difference. At a
// vertex each component of tight zero-order edges touches a stock bound.
// Looking forward, add the intervening demand to either zero or the
// later upper bound. A smaller future capacity can bind even when there
// is no order there. Looking backward, only a full tank can supply the
// intervening positive demands without an order.
fn levels(stages: &[Span], i: usize, values: &mut [u32; MAX_LEVELS]) -> usize {
    let n = stages.len();
    let previous = &stages[(i + n - 1) % n];
    let limit = previous.capacity - previous.demand;
    values[0] = 0;
    let mut len = 1;
    let mut add = |value| {
        values[len] = value;
        len += 1;
    };

    let mut demand = 0;

    for k in 0..n {
        let p = &stages[(i + k) % n];

        if demand + p.capacity <= limit {
            add(demand + p.capacity);
        }
        demand += p.demand;

        if demand > limit {
            break;
        }
        add(demand);
    }

    let mut demand = 0;

    for k in 1..=n {
        let p = &stages[(i + n - k) % n];
        demand += p.demand;

        if let Some(stock) = p.capacity.checked_sub(demand)
            && stock <= limit
        {
            add(stock);
        }
        if demand >= 1 << 30 {
            break;
        }
    }

    let v = &mut values[..len];
    v.sort_unstable();

    let mut unique = 1;

    for k in 1..v.len() {
        if v[k] != v[unique - 1] {
            v[unique] = v[k];
            unique += 1;
        }
    }
    unique
}

// Removing forced zero orders leaves a subset of the original stock
// levels at each surviving period. Count the uncontracted work once.
fn effort(cycle: &[Period]) -> u64 {
    let mut spans = [Span::default(); MAX_PERIODS];
    let edges = &mut spans[..cycle.len()];

    for (edge, p) in edges.iter_mut().zip(cycle) {
        edge.capacity = p.capacity;
        edge.demand = p.demand;
    }

    let mut buf = [0; MAX_LEVELS];
    let mut entries = 0;
    let mut first = usize::MAX;

    for i in 0..edges.len() {
        let width = levels(edges, i, &mut buf);
        entries += width;
        first = first.min(width);
    }
    (entries * first) as u64
}

// Between purchase opportunities every balance fixes the previous
// stock to the ending stock plus the remaining demand. Collapse that
// run to one edge. Capacity at *each* period still limits ending stock.
#[derive(Clone, Copy, Default)]
struct Span {
    start: usize,
    end: usize,
    demand: u32,
    capacity: u32,
    base: usize,
    width: usize,
    carry: i128,
    unit: i128,
    setup: i128,
}

fn combine(
    cycle: &[Period],
    rates: &[i128],
    mask: usize,
    spans: &mut [Span],
) -> Option<(usize, i128)> {
    let n = cycle.len();
    let open = |p: &Period| {
        let mask = mask as u16;
        mask & p.required == p.required && mask & p.excluded == 0
    };
    let first = cycle.iter().position(open)?;
    let mut i = first;
    let mut used = 0;
    let mut fixed = 0;

    loop {
        let end = i;
        let mut demand = 0;
        let mut carry = 0;
        let mut limit = u32::MAX;

        loop {
            // A stock rate applies to every unit carried to the end and
            // to the intervening demand already known on this backward walk.
            let rate = rates[cycle[i].stock];
            fixed += rate * i128::from(demand);
            carry += rate;
            i = if i == 0 { n - 1 } else { i - 1 };
            let p = &cycle[i];
            demand += p.demand;
            limit = limit.min(p.capacity.checked_sub(demand)?);

            if open(p) {
                break;
            }
        }

        spans[used] = Span {
            start: i,
            end,
            demand,
            capacity: limit + demand,
            carry,
            unit: rates[cycle[i].order],
            setup: cycle[i].setup,
            ..Span::default()
        };

        used += 1;

        if i == first {
            break;
        }
    }
    let edges = &mut spans[..used];
    edges.reverse();

    Some((used, fixed))
}

// Compute the stock levels after contracting all forced balances.
// The original levels include many boundaries inside those runs.
fn positions(edges: &mut [Span], flat: &mut Vec<u32>) -> (usize, usize) {
    let mut values = [0; MAX_LEVELS];
    let mut first = 0;
    let mut widest = 0;
    let mut shortest = usize::MAX;
    let n = edges.len();

    flat.clear();

    for k in 0..n {
        let width = levels(edges, k, &mut values);
        let prior = &mut edges[(k + n - 1) % n];
        prior.base = flat.len();
        prior.width = width;
        flat.extend_from_slice(&values[..width]);
        widest = widest.max(width);

        if width < shortest {
            first = k;
            shortest = width;
        }
    }
    edges.rotate_left(first);

    (shortest, widest)
}

impl Span {
    // At ending stock t, buying a positive quantity costs
    // price * (demand + t - s) + setup. Take one running minimum of
    // prior_cost(s) - price * s. Equality avoids the setup charge.
    fn transition(
        &self,
        source: &[u32],
        target_levels: &[u32],
        before: &[i128],
        after: &mut [i128],
        via: &mut [u16],
    ) {
        let price = self.unit;
        let mut k = 0;
        let mut best = (INF, 0);

        for (i, &t) in target_levels.iter().enumerate() {
            let target = self.demand + t;

            while k < source.len() && source[k] < target {
                if before[k] < INF {
                    let score = before[k] - price * i128::from(source[k]);
                    best = best.min((score, k));
                }
                k += 1;
            }
            let mut choice = (
                add_cost(best.0, price * i128::from(target) + self.setup),
                best.1,
            );

            if source.get(k) == Some(&target) && before[k] <= choice.0 {
                choice = (before[k], k);
            }
            after[i] = add_cost(choice.0, self.carry * i128::from(t));

            if !via.is_empty() {
                via[i] = choice.1 as u16;
            }
        }
    }
}

fn price_cycle(
    cycle: &[Period],
    rates: &[i128],
    mask: usize,
    stop: &impl Fn() -> bool,
    mut point: Option<&mut [f64]>,
    flat: &mut Vec<u32>,
) -> Option<i128> {
    if stop() {
        return None;
    }

    let mut spans = [Span::default(); MAX_PERIODS];
    let Some((len, fixed)) = combine(cycle, rates, mask, &mut spans) else {
        return Some(INF);
    };
    let edges = &mut spans[..len];
    let (first, width) = positions(edges, flat);
    let at = |e: &Span| &flat[e.base..e.base + e.width];
    let mut before = &mut [0; MAX_LEVELS];
    let mut after = &mut [0; MAX_LEVELS];

    // Only the final reconstruction reads predecessors. Pricing each
    // supplier combination needs two layers of costs and no traceback.
    let stride = if point.is_some() { width } else { 0 };
    let mut via = vec![0u16; stride * len];
    let mut best = INF;

    for start in 0..first {
        if stop() {
            return None;
        }

        before[..first].fill(INF);
        before[start] = 0;
        let mut source = at(&edges[len - 1]);

        for (i, edge) in edges.iter().enumerate() {
            let parents = &mut via[i * stride..(i + 1) * stride];
            let next = at(edge);
            edge.transition(source, next, before, after, parents);
            std::mem::swap(&mut before, &mut after);
            source = next;
        }
        if before[start] >= best {
            continue;
        }
        best = before[start];

        if let Some(x) = point.as_deref_mut() {
            let mut j = start;

            for (i, edge) in edges.iter().enumerate().rev() {
                let ending = at(edge)[j];
                j = usize::from(via[i * width + j]);
                let p = &cycle[edge.start];
                let prior = at(&edges[(i + len - 1) % len])[j];
                x[p.stock] = f64::from(prior) / QUANTITY;
                x[p.order] = f64::from(ending + edge.demand - prior) / QUANTITY;
                let mut stock = ending;
                let mut k = edge.end;

                loop {
                    k = if k == 0 { cycle.len() - 1 } else { k - 1 };

                    if k == edge.start {
                        break;
                    }
                    stock += cycle[k].demand;
                    x[cycle[k].stock] = f64::from(stock) / QUANTITY;
                    x[cycle[k].order] = 0.;
                }
            }
            debug_assert_eq!(j, start);
        }
    }

    Some(add_cost(best, fixed))
}

impl Inventory {
    // At fixed supplier choices, rotating a cycle only relabels stocks
    // and orders. Check every quantity, requirement and charge. Side
    // rows remain outside this bound and are checked on each lift.
    fn identical(&self, a: &[Period], b: &[Period]) -> bool {
        if a.len() != b.len() {
            return false;
        }

        let terms = |p: &Period| {
            (
                p.demand,
                p.capacity,
                p.required,
                p.excluded,
                p.setup,
                self.rates[p.order],
                self.rates[p.stock],
            )
        };
        let key = terms(&a[0]);

        b.iter().enumerate().any(|(i, p)| {
            terms(p) == key
                && b[i..]
                    .iter()
                    .chain(&b[..i])
                    .skip(1)
                    .zip(&a[1..])
                    .all(|(p, q)| terms(p) == terms(q))
        })
    }

    fn minimum(&self, stop: &impl Fn() -> bool, flat: &mut Vec<u32>) -> Option<(usize, i128)> {
        let mut costs = vec![0; 1 << self.fees.len()];

        for mask in 1..costs.len() {
            costs[mask] = costs[mask & (mask - 1)] + self.fees[mask.trailing_zeros() as usize];
        }

        // For each choice of suppliers used by a cycle, visit all extensions
        // by suppliers outside the cycle. This partitions the table in place.
        let all = costs.len() - 1;

        // Each cycle has at least two of the 1,024 balance rows.
        let mut skip = [false; 512];

        for (i, cycle) in self.cycles.iter().enumerate() {
            if skip[i] {
                continue;
            }

            let mut copies = 1;

            for (j, other) in self.cycles.iter().enumerate().skip(i + 1) {
                if !skip[j] && self.identical(cycle, other) {
                    copies += 1;
                    skip[j] = true;
                }
            }

            let used = cycle
                .iter()
                .fold(0, |mask, p| mask | usize::from(p.required | p.excluded));

            let free = all ^ used;

            for local in subsets(used) {
                if subsets(free).all(|extra| costs[local | extra] >= INF) {
                    continue;
                }

                let price = price_cycle(cycle, &self.rates, local, stop, None, flat)?;
                // INF itself does not have room for a multiplicity.
                let price = if price == INF { INF } else { copies * price };

                for extra in subsets(free) {
                    let total = &mut costs[local | extra];

                    *total = add_cost(*total, price);
                }
            }
        }

        costs.into_iter().enumerate().min_by_key(|&(_, cost)| cost)
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut model = Inventory::read(p, ids, &stop)?;
    let mut flat = Vec::new();
    let (cost, x) = loop {
        let (mask, cost) = model.minimum(&stop, &mut flat)?;

        if cost >= INF || stop() {
            return None;
        }

        let mut x = vec![0.; p.num_vars()];

        for cycle in &model.cycles {
            price_cycle(cycle, &model.rates, mask, &stop, Some(&mut x), &mut flat)?;
        }

        for &(order, gate) in &model.switches {
            if x[usize::from(order)] > 0. {
                x[usize::from(gate)] = 1.;
            }
        }

        for bill in &model.bills {
            let (cols, values) = p.constraints().row(usize::from(bill.row));
            let terms = cols.iter().zip(values);
            // The output is private and still zero. If any input
            // conversion would round, accumulate the numerator
            // before dividing. Only the lift can use a rounded value.
            x[usize::from(bill.output)] = if bill.divide_last {
                rounded_dot(terms.map(|(&k, &a)| [-a, x[k as usize]])) / bill.pivot
            } else {
                rounded_dot(terms.map(|(&k, &a)| [-a / bill.pivot, x[k as usize]]))
            };
        }

        // Only the rounded accounting outputs can need tolerance. Each occurs
        // in just its own equality. All shared limits must hold exactly.
        let rows = p.row_bounds();
        let violated = (0..p.num_rows()).find(|&i| {
            model
                .bills
                .binary_search_by_key(&i, |b| usize::from(b.row))
                .is_err()
                && row_distance(p, &x, i, rows.lower()[i], rows.upper()[i]) != 0.
        });
        let Some(i) = violated else {
            break (cost, x);
        };

        if !model.restrict(p, &x, i) {
            return None;
        }
    };

    let vars = p.var_bounds();

    if x.iter()
        .enumerate()
        .any(|(j, &v)| v < vars.lower()[j] || v > vars.upper()[j])
    {
        return None;
    }
    let point = candidate(p, x, ids, tolerance.min(1e-8))?;
    let offset = read::scaled(p.offset(), PRICE, 80)?;
    let exact = p.sense().sign() as i128 * cost + offset * QUANTITY as i128;
    (point.objective == exact as f64 / (PRICE * QUANTITY)).then_some(point)
}

#[cfg(test)]
mod tests;
