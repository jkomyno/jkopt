//! Price intervals of demand before allocating the stock table.
//! Move the stock needed to survive future capacity shortages into
//! the demand vector. Pay for unavoidable setups and quantities, then
//! drop the remaining capacity limits. If the cheapest remaining
//! orders fit the original limits, this lower bound is attained.
//!
//! The uncapacitated step uses the lower envelope of
//! [Wagelmans, Van Hoesel and Kolen (1992)](https://doi.org/10.1287/opre.40.1.S145).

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

// The envelope contains the empty suffix and at most one line per
// later period. Overlay its lifetime with reconstruction in one buffer.
// Fields at a given index need not refer to the same period.
#[derive(Clone, Copy, Default)]
struct Slot {
    offer: Offer,
    order: Order,
}

// The last offer needed for the new suffix and the first integer
// price at which it wins. Shared lines also charge setup time and
// may need wider prices than a single inventory path.
pub(super) fn crossing(
    mut n: usize,
    demand: u32,
    cost: u64,
    offer: impl Fn(usize) -> (u32, u64, u64),
) -> Option<(usize, u64)> {
    while n != 0 {
        let (q, b, from) = offer(n - 1);

        if cost > b {
            if demand == q {
                return None;
            }
            let cross = (cost - b).div_ceil(u64::from(demand - q));

            if cross > from {
                return Some((n, cross));
            }
        }

        n -= 1;
    }
    Some((0, 0))
}

fn insert(hull: &mut [Slot], n: usize, demand: u32, cost: u64) -> usize {
    let Some((pos, price)) = crossing(n, demand, cost, |k| {
        let entry = hull[k].offer;
        (entry.demand, entry.cost, u64::from(entry.from))
    }) else {
        return n;
    };
    let Ok(from) = u32::try_from(price) else {
        return n;
    };
    hull[pos].offer = Offer { cost, demand, from };
    pos + 1
}

#[derive(Clone, Copy, Default)]
struct Order {
    extra: u32,
    fixed: u16,
    carry: u16,
}

fn price(stages: &[Stage], slots: &mut [Slot], stop: &impl Fn() -> bool) -> Option<u32> {
    slots[0].offer = Offer::default();
    let mut len = 1;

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
        let best = slots[slots[..len].partition_point(|v| v.offer.from <= p) - 1].offer;
        let q = remaining - best.demand;
        let fee = if fixed == 0 { setup } else { 0 };
        let cost = best.cost + u64::from(p) * u64::from(q) + u64::from(fee);
        let extra = if demand == 0 && (fixed == cap || suffix <= cost) {
            0
        } else {
            suffix = cost;
            q
        };

        slots[i].order = Order {
            extra,
            fixed: fixed as u16,
            carry: need as u16,
        };

        if i > 0 {
            len = insert(slots, len, remaining, suffix);
        }

        need = lower;
    }

    u32::try_from(paid + suffix.checked_sub(adjustment)?).ok()
}

// The relaxation chooses an additional order only when the extra
// stock runs out. Restore the actual stock and reject every overload.
fn lift(stages: &[Stage], slots: &mut [Slot]) -> Option<()> {
    let mut stock = 0;
    let mut minimum = 0;

    for (stage, slot) in stages.iter().zip(slots) {
        let order = &mut slot.order;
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
    // Bound the local buffer at 1.5 KiB, independent of the stock limit.
    let mut heap;
    let slots = if n <= 64 {
        &mut [Slot::default(); 64][..n]
    } else {
        heap = vec![Slot::default(); n];
        heap.as_mut_slice()
    };

    let mut cost = 0u32;

    for pair in flow.starts.windows(2) {
        let stages = &flow.stages[pair[0]..pair[1]];
        let path = &mut slots[pair[0]..pair[1]];
        cost = cost.checked_add(price(stages, path, stop)?)?;
        lift(stages, path)?;
    }

    let mut x = vec![0.; columns];

    for (stage, slot) in flow.stages.iter().zip(slots) {
        let order = slot.order;
        stage.assign(&mut x, u32::from(order.fixed), u32::from(order.carry));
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
            let flow = Flow {
                prices: crate::pdlp::milp::flow::Currency::direct(0.),
                stages: stages.clone(),
                starts: vec![0, stages.len()],
                width: 29,
                totals: Vec::new(),
            };
            let exact = flow.cpu(|| false).unwrap();
            assert_eq!(exact.row(stages.len() - 1), [expected]);
            let mut orders = vec![Slot::default(); stages.len()];
            let Some(bound) = price(&stages, &mut orders, &|| false) else {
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

            for (stage, slot) in stages.iter().zip(orders) {
                let o = slot.order;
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
        let mut orders = [Slot::default(); 2];
        assert_eq!(price(&p, &mut orders, &|| false), Some(136));
        lift(&p, &mut orders).unwrap();
        assert_eq!(orders[0].order.fixed, 8);
        assert!(price(&p, &mut orders, &|| true).is_none());
    }
}
