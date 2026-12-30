//! Price intervals of demand before allocating the stock table.
//! Move the stock needed to survive future capacity shortages into
//! the demand vector. Pay for unavoidable setups and quantities, then
//! drop the remaining capacity limits. If the cheapest remaining
//! orders fit the original limits, this lower bound is attained.
//!
//! The uncapacitated step uses the lower envelope of Wagelmans, Van
//! Hoesel and Kolen (1992), https://doi.org/10.1287/opre.40.1.S145.

use super::{Flow, Stage};

// A suffix with demand q and adjusted cost b offers the line b - q*p
// at unit price p. Demand only increases as we move backwards.
// Keep just the first integer price where each new line is cheapest.
#[derive(Clone, Copy, Default)]
struct Offer {
    cost: u64,
    demand: u32,
    from: u32,
}

fn insert(hull: &mut Vec<Offer>, demand: u32, cost: u64) {
    let mut from = 0;
    while let Some(last) = hull.last() {
        if cost > last.cost {
            if demand == last.demand {
                return;
            }
            let cross = (cost - last.cost).div_ceil(u64::from(demand - last.demand));
            if cross > u64::from(last.from) {
                let Ok(start) = u32::try_from(cross) else {
                    return;
                };
                from = start;
                break;
            }
        }
        hull.pop();
    }
    hull.push(Offer { cost, demand, from });
}

#[derive(Clone, Copy, Default)]
struct Order {
    extra: u32,
    fixed: u16,
    carry: u16,
}

fn price(
    stages: &[Stage],
    orders: &mut [Order],
    hull: &mut Vec<Offer>,
    stop: &impl Fn() -> bool,
) -> Option<u32> {
    hull.clear();
    hull.push(Offer::default());

    // Need is the least possible closing stock. For a required amount
    // d + need, production at capacity still needs opening stock L.
    // Even the largest opening stock forces production of at least m.
    // Substituting these minima leaves ordinary nonnegative demands.
    let mut need = 0;
    let mut remaining = 0;
    let mut holding = 0;
    let mut suffix = 0u64;
    let mut paid = 0u64;
    let mut adjustment = 0u64;

    for i in (0..stages.len()).rev() {
        if i.is_multiple_of(128) && stop() {
            return None;
        }
        let [d, cap, setup, unit, hold, _] = stages[i].data;
        let required = d + need;
        let lower = required.saturating_sub(cap);
        let upper = if i == 0 { 0 } else { stages[i - 1].data[5] };
        if lower > upper {
            return None;
        }
        let fixed = required.saturating_sub(upper);
        let demand = required - lower - fixed;
        paid += u64::from(fixed) * u64::from(unit) + u64::from(need) * u64::from(hold);
        if fixed != 0 {
            paid += u64::from(setup);
        }

        // With H the suffix sum of holding charges, making at i for t
        // costs unit[i]+H[i]-H[t]. Add H[t] to each unit of demand.
        // Given any opened periods, each demand uses the cheapest one
        // so far. A change of supplier starts a new contiguous interval.
        // At most 4096 periods of 16-bit data give <2^28 units and
        // prices <2^29. Even the full adjusted bill fits in u64.
        holding += hold;
        remaining += demand;
        adjustment += u64::from(holding) * u64::from(demand);
        let p = unit + holding;
        let best = hull[hull.partition_point(|v| v.from <= p) - 1];
        let q = remaining - best.demand;
        let fee = if fixed == 0 { setup } else { 0 };
        let cost = best.cost + u64::from(p) * u64::from(q) + u64::from(fee);
        let extra = if demand == 0 && (fixed == cap || suffix <= cost) {
            0
        } else {
            suffix = cost;
            q
        };
        orders[i] = Order {
            extra,
            fixed: fixed as u16,
            carry: need as u16,
        };
        insert(hull, remaining, suffix);
        need = lower;
    }
    u32::try_from(paid + suffix.checked_sub(adjustment)?).ok()
}

// The relaxation chooses an additional order only when the extra
// stock runs out. Restore the actual stock and reject every overload.
fn lift(stages: &[Stage], orders: &mut [Order]) -> Option<()> {
    let mut stock = 0;
    let mut minimum = 0;
    for (stage, order) in stages.iter().zip(orders) {
        let [d, cap, _, _, _, limit] = stage.data;
        let quantity = u32::from(order.fixed) + if stock == minimum { order.extra } else { 0 };
        stock = (stock + quantity).checked_sub(d)?;
        minimum = u32::from(order.carry);
        if quantity > cap || stock > limit || stock < minimum {
            return None;
        }
        order.fixed = quantity as u16;
        order.carry = stock as u16;
    }
    (stock == 0).then_some(())
}

pub(super) fn solve(
    flow: &Flow,
    columns: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Vec<f64>, u32)> {
    let n = flow.stages.len();
    let mut orders = vec![Order::default(); n];
    let mut hull = Vec::with_capacity(n + 1);
    let mut cost = 0u32;

    for pair in flow.starts.windows(2) {
        let stages = &flow.stages[pair[0]..pair[1]];
        let path = &mut orders[pair[0]..pair[1]];
        cost = cost.checked_add(price(stages, path, &mut hull, stop)?)?;
        lift(stages, path)?;
    }
    drop(hull);

    let mut x = vec![0.; columns];
    for (stage, order) in flow.stages.iter().zip(orders) {
        x[stage.produce] = f64::from(order.fixed);
        x[stage.switch] = f64::from(order.fixed != 0);
        if let Some(j) = stage.stock {
            x[j] = f64::from(order.carry);
        }
    }
    Some((x, cost))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::flow::INF;
    fn stage(data: [u32; 6]) -> Stage {
        Stage {
            produce: 0,
            switch: 1,
            stock: None,
            data,
        }
    }
    fn enumerate(stages: &[Stage]) -> u32 {
        let mut before = vec![0];
        for stage in stages {
            let [d, cap, fixed, unit, hold, limit] = stage.data;
            let mut after = vec![INF; limit as usize + 1];
            for (s, &prev) in before.iter().enumerate() {
                for q in 0..=cap {
                    if let Some(t) = (s as u32 + q).checked_sub(d)
                        && t <= limit
                    {
                        let charge = prev + q * unit + t * hold + if q > 0 { fixed } else { 0 };
                        after[t as usize] = after[t as usize].min(charge);
                    }
                }
            }
            before = after;
        }
        before[0]
    }

    #[test]
    fn interval_cost_is_a_bound_and_every_lift_attains_it() {
        let mut seed = 1187353u64;
        let mut pick = |end: u32| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as u32 % end
        };
        let mut hull = Vec::new();
        let mut counts = [0usize; 3];

        for t in 0..4096 {
            let stages = (0..(2 + t % 8))
                .map(|_| {
                    let (d, cap, limit) = if t % 3 == 0 {
                        (pick(4), 28, 28)
                    } else {
                        (pick(6), pick(8), pick(9))
                    };
                    stage([d, cap, pick(32), pick(7), pick(4), limit])
                })
                .collect::<Vec<_>>();
            let expected = enumerate(&stages);
            let mut orders = vec![Order::default(); stages.len()];
            let Some(bound) = price(&stages, &mut orders, &mut hull, &|| false) else {
                assert_eq!(expected, INF);
                counts[0] += 1;
                continue;
            };
            assert!(bound <= expected);
            if lift(&stages, &mut orders).is_none() {
                counts[1] += 1;
                continue;
            }
            let mut value = 0;
            let mut prior = 0;
            for (stage, o) in stages.iter().zip(orders) {
                let [d, cap, setup, unit, hold, limit] = stage.data;
                let q = u32::from(o.fixed);
                let stock = u32::from(o.carry);
                assert!(q <= cap && stock <= limit);
                assert_eq!(prior + q, d + stock);
                value += q * unit + stock * hold + if q == 0 { 0 } else { setup };
                prior = stock;
            }
            assert_eq!(prior, 0);
            assert_eq!(value, expected);
            assert_eq!(bound, value);
            counts[2] += 1;
        }
        assert!(counts.into_iter().all(|n| n > 100));
    }

    #[test]
    fn force_early_production_and_charge_each_setup_only_once() {
        let p = [stage([1, 8, 90, 4, 2, 7]), stage([7, 2, 50, 5, 0, 0])];
        let mut orders = [Order::default(); 2];
        let mut hull = Vec::new();
        assert_eq!(price(&p, &mut orders, &mut hull, &|| false), Some(136));
        lift(&p, &mut orders).unwrap();
        assert_eq!(orders[0].fixed, 8);
        assert!(price(&p, &mut orders, &mut hull, &|| true).is_none());
    }
}
