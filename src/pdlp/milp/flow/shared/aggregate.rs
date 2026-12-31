//! Pool inventory between dates when all scheduled setups stay open.
//!
//! First work backwards to reserve the stock required by the production
//! limits. With just that stock, call the orders q and their line load W.
//! Write s for inventory **above** the reserve on entry to a date. Actual
//! production is q + s_next - s. Balance therefore prices each extra unit
//! at the previous unit price plus holding less the current unit price.
//!
//! Each date has two alternatives. If all positive orders remain open,
//! total incoming extra stock must cover outgoing stock plus W - capacity.
//! Other setups can only increase the load. Relax product identity and
//! fill the cheapest stock slots first. If any scheduled setup closes,
//! its product must bring in at least q extra units but saves its fee.
//! Drop the link to outgoing stock at such a date, retaining a lower
//! bound on both incoming stock and cost.
//!
//! This gives a shortest path between dates with closures. It takes
//! quadratic time in the horizon and linear space, independent of the
//! magnitudes of demands. Only equality with a checked original schedule
//! certifies the optimum.

use super::{Model, PERIODS, PRODUCTS};

const HIGH: i64 = 1 << 60;

#[derive(Clone, Copy)]
struct Slot {
    cost: u32,
    room: u16,
    item: u16,
}

#[derive(Clone, Copy)]
struct Date {
    excess: i32,
    slots: [Slot; PRODUCTS],
    count: usize,
    // Any nonempty subset of closable orders can be dropped.
    charge: i64,
    minimum: u32,
    closed: u32,
}

impl Date {
    const EMPTY: Self = Self {
        excess: 0,
        slots: [Slot {
            cost: 0,
            room: 0,
            item: 0,
        }; PRODUCTS],
        count: 0,
        charge: HIGH,
        minimum: u32::MAX,
        closed: 0,
    };

    fn offer(&mut self, j: usize, cost: u32, room: u32, q: u32, fee: u32) {
        if room == 0 {
            return;
        }
        self.slots[self.count] = Slot {
            cost,
            room: room as u16,
            item: j as u16,
        };
        self.count += 1;

        if q == 0 || q > room {
            return;
        }
        self.minimum = self.minimum.min(q);
        let change = i64::from(cost) * i64::from(q) - i64::from(fee);

        // Sum all strictly beneficial closures. Otherwise a single
        // cheapest closure gives the minimum over nonempty subsets.
        if change < 0 && self.charge < 0 {
            self.charge += change;
            self.closed |= 1 << j;
        } else if change < self.charge {
            self.charge = change;
            self.closed = 1 << j;
        }
    }

    fn price(&self, mut units: u32) -> Option<i64> {
        let mut total = 0;

        for slot in &self.slots[..self.count] {
            if units == 0 {
                break;
            }
            let amount = units.min(u32::from(slot.room));
            total += i64::from(amount) * i64::from(slot.cost);
            units -= amount;
        }
        (units == 0).then_some(total)
    }
}

fn reserve(model: &Model, days: &mut [Date], orders: &mut [u32]) -> Option<i64> {
    let n = days.len();
    let mut total = 0;

    for (j, product) in model.lots.chunks_exact(n).enumerate() {
        let mut end = 0;

        for t in (0..n).rev() {
            let lot = product[t];
            let [d, limit, fee, unit, holding, _] = lot.stage.data;
            let q = (d + end).min(limit);
            let start = d + end - q;
            orders[j * n + t] = q;
            let day = &mut days[t];

            if q > 0 {
                day.excess += (q + lot.time) as i32;
                total += i64::from(fee);
            }
            total += i64::from(q) * i64::from(unit) + i64::from(end) * i64::from(holding);

            if t != 0 {
                let [_, _, _, prior, hold, largest] = product[t - 1].stage.data;
                let room = largest.checked_sub(start)?;
                let rate = (prior + hold).checked_sub(unit)?;
                day.offer(j, rate, room, q, fee);
            }

            end = start;
        }
        if end > 0 {
            return None;
        }
    }

    for (day, &limit) in days.iter_mut().zip(&model.capacity) {
        day.excess -= limit as i32;
        day.slots[..day.count].sort_unstable_by_key(|s| s.cost);
    }

    Some(total)
}

// best[t] includes a closure at t, or the end of the horizon at n.
// Extend the preceding open interval back one step at a time. Its
// minimum incoming stocks are optimal because all rates are nonnegative.
fn intervals(days: &[Date], stop: &impl Fn() -> bool) -> Option<(i64, u64)> {
    let n = days.len();
    let mut best = [HIGH; PERIODS + 1];
    let mut masks = [0u64; PERIODS + 1];

    for end in 1..=n {
        if stop() {
            return None;
        }

        let (mut cost, mut need) = match days.get(end) {
            Some(d) if d.closed == 0 => continue,
            Some(d) => (d.charge, d.minimum),
            None => (0, 0),
        };

        for t in (0..end).rev() {
            if best[t] != HIGH && best[t] + cost < best[end] {
                best[end] = best[t] + cost;
                masks[end] = masks[t] | (1u64 << t);
            }
            let day = &days[t];
            need = need.saturating_add_signed(day.excess);
            let Some(price) = day.price(need) else {
                break;
            };
            cost += price;

            if t == 0 && cost < best[end] {
                best[end] = cost;
                masks[end] = 0;
            }
        }
    }
    (best[n] != HIGH).then_some((best[n], masks[n]))
}

// Try the cheapest transfers in original product coordinates. The
// relaxation can join incompatible choices on adjacent dates.
fn transfer(days: &[Date], orders: &mut [u32], mask: u64) -> Option<()> {
    let n = days.len();
    let mut moved = 0u32;

    for t in (1..n).rev() {
        let d = &days[t];
        let mut required = moved.saturating_add_signed(d.excess);
        let closing = (mask >> t) & 1 != 0;
        moved = 0;

        for s in &d.slots[..d.count] {
            let i = usize::from(s.item) * n + t;
            let q = if closing {
                if d.closed & (1 << s.item) == 0 {
                    continue;
                }

                orders[i]
            } else {
                if required == 0 {
                    break;
                }
                required.min(u32::from(s.room)).min(orders[i])
            };
            orders[i] -= q;
            orders[i - 1] += q;
            moved += q;
            required = required.saturating_sub(q);
        }
        if !closing && required != 0 {
            return None;
        }
    }
    Some(())
}

pub(super) fn solve(model: &Model, x: &mut [f64], stop: &impl Fn() -> bool) -> Option<i64> {
    let mut days = [Date::EMPTY; PERIODS];
    let days = &mut days[..model.capacity.len()];
    let mut orders = [0; PERIODS * PRODUCTS];
    let orders = &mut orders[..model.lots.len()];
    let base = reserve(model, days, orders)?;
    let (price, mask) = intervals(days, stop)?;
    let bound = base + price;

    transfer(days, orders, mask)?;

    model.accept(orders, bound..=bound, x)
}

#[cfg(test)]
mod tests;
