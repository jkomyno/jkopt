//! Recover delivery prices after moving costs across supply and demand
//! balances. Only the choice of which stocks to price is heuristic.
//! Every transfer is an exact multiple of a checked equality.

use super::{Incumbent, Problem, candidate, gated_columns, read};
use crate::pdlp::milp::{
    integral::Signs,
    reduce::exact,
    rounding::{product, sum},
    units::price_tick,
};

const MAX: usize = 1024;
const NONE: u16 = u16::MAX;

#[derive(Clone, Copy)]
struct Column {
    // For a delivery, the first stock reached in a balance.
    // For a stock, its defining row and the preceding stock.
    index: u16,
    previous: u16,
    last: bool,
    direction: i8,
}

impl Column {
    const EMPTY: Self = Self {
        index: NONE,
        previous: NONE,
        last: true,
        direction: 0,
    };
}

// Incoming stock is the only term with a different sign.
// The other ungated term must be the outgoing stock.
fn balance(
    js: &[u32],
    a: &[f64],
    k: usize,
    rhs: f64,
    gated: &[bool],
    integer: &[bool],
) -> Option<(usize, u16, i8)> {
    let sign = a[k];

    if sign.abs() != 1. || read::small(sign * rhs).is_none() {
        return None;
    }

    let mut end = None;
    let mut previous = NONE;

    for (&j, &v) in js.iter().zip(a) {
        let j = j as usize;

        if integer[j] {
            return None;
        }
        if gated[j] {
            if v != sign {
                return None;
            }
        } else if v == sign && end.is_none() {
            end = Some(j);
        } else if v == -sign && previous == NONE {
            previous = j as u16;
        } else {
            return None;
        }
    }
    let j = end?;

    Some((j, previous, sign as i8))
}

fn paths(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<(Vec<Column>, Signs)> {
    let n = p.num_vars();
    let mut integer = [false; MAX];

    for &j in ids {
        integer[j] = true;
    }

    let mut gated = [false; MAX];
    let mut links = None;

    for i in 0..p.num_rows() {
        if let Some((gate, flows)) = gated_columns(p, &integer, i)
            && p.objective()[gate] != 0.
        {
            for j in flows {
                if !integer[j] {
                    gated[j] = true;
                }
            }
        }
    }

    let rows = p.row_bounds();
    let mut count = 0;

    for i in 0..p.num_rows() {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (js, a) = p.constraints().row(i);
        let Some(k) = js.iter().position(|&j| gated[j as usize]) else {
            continue;
        };
        let (j, previous, sign) = balance(js, a, k, rows.lower()[i], &gated, &integer)?;
        let (columns, roles) =
            links.get_or_insert_with(|| (vec![Column::EMPTY; n], Signs::new(n + 1)));

        if columns[j].index != NONE {
            return None;
        }
        columns[j].index = i as u16;
        columns[j].previous = previous;
        columns[j].direction = sign;

        if previous != NONE {
            let prev = previous as usize;

            if !std::mem::take(&mut columns[prev].last) || !roles.join(j, prev, false) {
                return None;
            }
        }

        // Each delivery touches a demand and at most one supply.
        for &v in js {
            let flow = &mut columns[v as usize];

            if gated[v as usize] {
                if flow.index == NONE {
                    flow.index = j as u16;
                } else if flow.previous == NONE && roles.join(flow.index as usize, j, true) {
                    flow.previous = j as u16;
                } else {
                    return None;
                }
            }
        }

        count += 1;

        if count > super::super::LIMIT || stop() {
            return None;
        }
    }

    if count < 2 {
        return None;
    }

    let (columns, mut roles) = links?;
    sides(&columns, &gated, &mut roles)?;
    Some((columns, roles))
}

// Each stock path stays on one side of the delivery network.
// A one-sided delivery identifies a demand. For other components
// try treating the side with more paths as the customer orders.
// The direct solver checks the recovered assignment independently.
fn sides(columns: &[Column], gated: &[bool], roles: &mut Signs) -> Option<()> {
    let n = columns.len();
    let mut balance = [0i16; MAX + 1];

    for (j, v) in columns.iter().enumerate() {
        if gated[j] && v.index != NONE && v.previous == NONE {
            if !roles.join(n, v.index as usize, false) {
                return None;
            }
        } else if !gated[j] && !v.last && v.index == NONE {
            return None;
        }
    }
    for (j, v) in columns.iter().enumerate() {
        if !gated[j] && v.last && v.index != NONE {
            let (r, flip) = roles.root(j);
            balance[r] += if flip { -1 } else { 1 };
        }
    }
    for (j, v) in columns.iter().enumerate() {
        if !gated[j] && v.last && v.index != NONE {
            let (r, _) = roles.root(j);

            if r != roles.root(n).0 {
                roles.join(n, r, balance[r] < 0);
            }
        }
    }
    Some(())
}

// Return prices in whole ticks. Keep the constant out of the
// dynamic program so no fixed charge can get lost in the offset.
fn normalize(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<(Problem, f64, f64)> {
    let n = p.num_vars();
    let rows = p.row_bounds();

    if n > MAX
        || ids.is_empty()
        || ids.len() == n
        || p.num_rows() > 8192
        || p.constraints().nnz() > 65536
        || !ids.iter().any(|&j| p.objective()[j] != 0.)
        || !(0..p.num_rows()).any(|i| read::initial(p, i).is_some())
        || p.var_bounds().lower().iter().any(|&v| v < 0.)
        || stop()
    {
        return None;
    }
    let sign = p.sense().sign();
    let tick = price_tick(p)?;
    let mut constant = sign * p.offset() / tick;

    if constant.abs() > (1u64 << 48) as f64
        || ids
            .iter()
            .any(|&j| read::small(sign * p.objective()[j] / tick).is_none())
        || p.objective()
            .iter()
            .any(|v| v.abs() / tick > (1u64 << 22) as f64)
    {
        return None;
    }
    let (columns, mut roles) = paths(p, ids, stop)?;
    let mut prices: Vec<_> = p.objective().iter().map(|&v| sign * v / tick).collect();
    let mut count = 0;
    let demand = roles.root(n).1;

    for backlog in [false, true] {
        for (j, c) in columns.iter().enumerate() {
            if !c.last
                || c.index == NONE
                || c.direction == 0
                || backlog && roles.root(j).1 != demand
            {
                continue;
            }

            if stop() {
                return None;
            }

            let mut k = j;

            loop {
                let v = columns[k];
                let i = v.index as usize;
                let (js, a) = p.constraints().row(i);
                // First move all stock prices to the deliveries.
                // Then leave at least one tick of delay penalty,
                // using the cheapest delivery as the other limit.
                let price = if backlog {
                    js.iter()
                        .filter(|&&id| columns[id as usize].direction == 0)
                        .fold(prices[k] - 1., |x, &id| x.min(prices[id as usize]))
                } else {
                    prices[k]
                };

                let charge = price * f64::from(v.direction);
                constant = exact(sum(constant, exact(product(charge, rows.lower()[i]))?))?;

                for (&id, &a) in js.iter().zip(a) {
                    let cost = &mut prices[id as usize];
                    *cost = exact(sum(*cost, -charge * a))?;
                }

                count += 1;

                if v.previous == NONE {
                    break;
                }
                k = v.previous as usize;
            }
        }
    }

    if count == 0 || constant.abs() > (1u64 << 48) as f64 {
        return None;
    }

    for cost in &mut prices {
        read::small(*cost)?;
        *cost *= sign;
    }

    let mut q = p.clone().with_offset(0.).ok()?;
    q.set_objective(prices).ok()?;
    Some((q, sign * constant, tick))
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let (q, constant, tick) = normalize(p, ids, stop)?;
    let point = super::direct(&q, ids, tolerance, stop)?;
    let expected = exact(sum(constant, point.objective))? * tick;
    let original = candidate(p, point.x, ids, tolerance.min(1e-8))?;
    (original.objective == expected).then_some(original)
}
