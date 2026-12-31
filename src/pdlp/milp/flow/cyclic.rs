//! Cyclic inventories with shared fixed charges. Relax the side constraints,
//! minimize over the remaining cycles and lift only a verified optimum.
//! No condition on the ordering of the rows or columns is needed.

mod read;

use super::super::{Incumbent, Problem, binary_mask, candidate, rounded_dot, row_distance};

// Input scaling is exact or recognition fails. Each quantity is at most
// 2^30, each rate at most 2^80. At most 1024 periods pay for both stock
// and purchases, and at most 1024 switches contribute a fee apiece.
const QUANTITY: f64 = 1024.;
const PRICE: f64 = (1_u64 << 60) as f64;
const INF: i128 = 1 << 125;

#[derive(Default)]
struct Period {
    stock: usize,
    order: usize,
    demand: u32,
    capacity: u32,
    required: usize,
    setup: i128,
    levels: Vec<u32>,
}

// Defining row, output column and coefficient of an accounting total.
type Bill = (usize, usize, f64);

struct Inventory {
    cycles: Vec<Vec<Period>>,
    fees: Vec<i128>,
    rates: Vec<i128>,
    switches: Vec<(u16, u16)>,
    bills: Vec<Bill>,
}

// With switches fixed, each edge constrains a stock difference. At a
// vertex each component of tight zero-order edges touches a stock bound.
// Looking forward, add the intervening demand to either zero or the
// later upper bound. A smaller future capacity can bind even when there
// is no order there. Looking backward, only a full tank can supply the
// intervening positive demands without an order.
fn levels(stages: &[Period], i: usize) -> Vec<u32> {
    let n = stages.len();
    let previous = &stages[(i + n - 1) % n];
    let limit = previous.capacity - previous.demand;
    let mut values = vec![0];
    let mut demand = 0;

    for k in 0..n {
        let p = &stages[(i + k) % n];

        if demand + p.capacity <= limit {
            values.push(demand + p.capacity);
        }
        demand += p.demand;

        if demand > limit {
            break;
        }
        values.push(demand);
    }

    let mut demand = 0;

    for k in 1..=n {
        let p = &stages[(i + n - k) % n];
        demand += p.demand;

        if let Some(stock) = p.capacity.checked_sub(demand)
            && stock <= limit
        {
            values.push(stock);
        }
        if demand >= 1 << 30 {
            break;
        }
    }
    values.sort_unstable();
    values.dedup();
    values
}

// For ending stock t and demand d, order d + t - s from prior stock s.
// The best positive order needs one running minimum over s < d + t.
// Equality pays no setup and remains available even at a closed supplier.
fn transition(
    p: &Period,
    next: &Period,
    rates: &[i128],
    mask: usize,
    before: &[i128],
    after: &mut [i128],
    via: &mut [usize],
) {
    let price = rates[p.order];
    let open = mask & p.required == p.required;
    let mut k = 0;
    let mut best = (INF, 0);

    for (i, &t) in next.levels.iter().enumerate() {
        let target = p.demand + t;

        while k < p.levels.len() && p.levels[k] < target {
            if open && before[k] < INF {
                let score = before[k] - price * i128::from(p.levels[k]);
                best = best.min((score, k));
            }
            k += 1;
        }

        let mut choice = (best.0 + price * i128::from(target) + p.setup, best.1);

        if p.levels.get(k) == Some(&target) && before[k] <= choice.0 {
            choice = (before[k], k);
        }
        after[i] = (choice.0 + rates[next.stock] * i128::from(t)).min(INF);
        via[i] = choice.1;
    }
}

fn price_cycle(
    cycle: &[Period],
    rates: &[i128],
    mask: usize,
    stop: &impl Fn() -> bool,
    mut point: Option<&mut [f64]>,
) -> Option<i128> {
    let width = cycle.iter().map(|p| p.levels.len()).max()?;
    let mut before = vec![INF; width];
    let mut after = before.clone();

    let mut via = vec![0; width * cycle.len()];
    let mut best = INF;

    for start in 0..cycle[0].levels.len() {
        if stop() {
            return None;
        }

        before.fill(INF);
        before[start] = 0;

        for (i, parents) in via.chunks_exact_mut(width).enumerate() {
            let next = &cycle[(i + 1) % cycle.len()];
            transition(&cycle[i], next, rates, mask, &before, &mut after, parents);
            std::mem::swap(&mut before, &mut after);
        }
        if before[start] >= best {
            continue;
        }
        best = before[start];

        if let Some(x) = point.as_deref_mut() {
            let mut j = start;

            for (i, p) in cycle.iter().enumerate().rev() {
                let ending = cycle[(i + 1) % cycle.len()].levels[j];
                j = via[i * width + j];
                let prior = p.levels[j];
                x[p.stock] = f64::from(prior) / QUANTITY;
                x[p.order] = f64::from(ending + p.demand - prior) / QUANTITY;
            }
            debug_assert_eq!(j, start);
        }
    }

    Some(best)
}

// Include the empty set even when no supplier is shared.
fn subsets(mask: usize) -> impl Iterator<Item = usize> {
    std::iter::successors(Some(mask), move |&m| m.checked_sub(1).map(|k| k & mask))
}

impl Inventory {
    fn minimum(&self, stop: &impl Fn() -> bool) -> Option<(usize, i128)> {
        let mut costs = vec![0; 1 << self.fees.len()];

        for mask in 1..costs.len() {
            costs[mask] = costs[mask & (mask - 1)] + self.fees[mask.trailing_zeros() as usize];
        }

        // For each choice of suppliers used by a cycle, visit all extensions
        // by suppliers outside the cycle. This partitions the table in place.
        let all = costs.len() - 1;

        for cycle in &self.cycles {
            let used = cycle.iter().fold(0, |mask, p| mask | p.required);
            let free = all ^ used;

            for local in subsets(used) {
                if subsets(free).all(|extra| costs[local | extra] >= INF) {
                    continue;
                }

                let price = price_cycle(cycle, &self.rates, local, stop, None)?;

                for extra in subsets(free) {
                    let total = &mut costs[local | extra];

                    if *total < INF {
                        *total += price;
                    }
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
    let model = Inventory::read(p, ids, &stop)?;
    let (mask, cost) = model.minimum(&stop)?;

    if cost >= INF || stop() {
        return None;
    }

    let mut x = vec![0.; p.num_vars()];

    for cycle in &model.cycles {
        price_cycle(cycle, &model.rates, mask, &stop, Some(&mut x))?;
    }

    for &(order, gate) in &model.switches {
        if x[usize::from(order)] > 0. {
            x[usize::from(gate)] = 1.;
        }
    }

    for &(i, j, sign) in &model.bills {
        let (cols, values) = p.constraints().row(i);
        x[j] = rounded_dot(
            cols.iter()
                .zip(values)
                .map(|(&k, &a)| [-sign * a, x[k as usize]]),
        );
    }

    // Only the rounded accounting outputs can need tolerance. Each occurs
    // in just its own equality. All shared limits must hold exactly.
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if model.bills.binary_search_by_key(&i, |b| b.0).is_err()
            && row_distance(p, &x, i, rows.lower()[i], rows.upper()[i]) != 0.
        {
            return None;
        }
    }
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
