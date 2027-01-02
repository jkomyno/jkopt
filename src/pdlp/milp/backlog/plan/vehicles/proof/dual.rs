//! Transfer capacity prices between fixed delivery plans.
//!
//! Charge every shipped volume a stock price and its vehicle price.
//! Refund the price times the entire available capacity of each.
//! For any nonnegative prices this overestimates possible savings.
//! Each order can now independently take its best later stop or skip
//! delivery. A previous flow suggests useful prices, but a rejection
//! always uses the new stops, fees and remaining vehicle capacities.

use super::{
    Budget, CLIENTS, PERIODS, PRODUCTS,
    assign::{Trip, partitions},
    flow::Flow,
};

const KEEP: usize = 24;

#[derive(Default, Clone, Copy)]
struct Choice {
    gain: i64,
    volume: i64,
    customer: u16,
}

type Choices = [Choice; CLIENTS * PRODUCTS * PERIODS];

#[derive(Default, Clone, Copy, PartialEq, Eq)]
struct Rates {
    stock: [u32; PRODUCTS],
    truck: [[u32; PERIODS]; 2],
}

#[derive(Default)]
pub(super) struct History {
    rates: [Rates; KEEP],
    len: usize,
}

impl History {
    pub(super) fn stock(&mut self, stock: [u32; PRODUCTS]) {
        self.keep(Rates {
            stock,
            ..Default::default()
        });
    }

    pub(super) fn record(&mut self, flow: &Flow, slots: &[[usize; 3]]) {
        let mut rates = Rates::default();

        for (j, v) in rates.stock.iter_mut().enumerate() {
            *v = flow.price(0, 2 + j);
        }

        for (t, row) in slots.iter().enumerate() {
            rates.truck[0][t] = flow.price(row[0], 1);
            rates.truck[1][t] = flow.price(row[1], 1);
        }

        self.keep(rates);
    }

    // Useful tariffs often apply to several neighboring schedules.
    // Evict the least recently useful set when the buffer fills.
    fn keep(&mut self, rates: Rates) {
        let j = self.rates[..self.len]
            .iter()
            .position(|v| *v == rates)
            .unwrap_or_else(|| {
                self.len = KEEP.min(self.len + 1);
                self.len - 1
            });
        self.rates.copy_within(..j, 1);
        self.rates[0] = rates;
    }

    pub(super) fn splits(
        &self,
        trip: &Trip<'_>,
        limit: i64,
        day: usize,
        stops: u16,
        budget: &mut Budget<'_>,
    ) -> Option<[bool; 1 << CLIENTS]> {
        self.rates[0].splits(trip, limit, day, stops, budget)
    }

    pub(super) fn excludes(
        &mut self,
        trip: &Trip<'_>,
        limit: i64,
        budget: &mut Budget<'_>,
    ) -> Option<bool> {
        let margin = i128::from(trip.base()) - i128::from(limit);

        if margin < 0 {
            return Some(false);
        }

        let mut top = [(i128::MIN, 0); 2];

        // Before the first flow, slot zero is the default tariff.
        // Its first adjustment can price a congested truck without
        // solving a network. Later, try useful prices first.
        for j in 0..self.len.max(1) {
            if !budget.step() {
                return None;
            }

            let gap = self.rates[j].gap(trip, margin, top[1].0);

            if gap >= 0 {
                self.rates[..=j].rotate_right(1);
                return Some(true);
            }
            if gap > top[0].0 {
                top = [(gap, j), top[0]];
            } else if gap > top[1].0 {
                top[1] = (gap, j);
            }
        }

        // A vehicle can receive only orders already due at one of
        // its stops. A vehicle able to carry them all clears at
        // zero under either starting tariff.
        let mut loads = [[0; 2]; PERIODS];

        for (c, &plan) in trip.class.customers.iter().zip(&trip.plan.stops) {
            let mut due = 0;

            for (t, row) in loads.iter_mut().enumerate().take(trip.trucks.days) {
                for p in c.products() {
                    due += p.demand[t] * p.weight;
                }
                if plan.visits(t) {
                    row[usize::from(!plan.small(t))] += due;
                }
            }
        }
        // Try the closest two price vectors. Only a complete
        // repricing can eliminate the schedule.
        for &(gap, key) in &top {
            if gap == i128::MIN {
                break;
            }

            let mut probe = self.rates[key];
            probe.fit(trip, &loads, budget)?;

            if probe.gap(trip, margin, 0) >= 0 {
                self.keep(probe);
                return Some(true);
            }

            // A pooled price can leave room to improve even when
            // no assignment of whole stops fits cheaply enough.
            // Check both capacities before solving the pooled flow.
            let data = trip.trucks;

            for (day, row) in loads.iter().enumerate().take(data.days) {
                if data.regular[day] != 2
                    || trip.reserved & (1 << day) != 0
                    || row[1] <= data.large[day]
                {
                    continue;
                }

                let mut stops = 0;

                for (i, p) in trip.plan.stops.iter().enumerate() {
                    if p.full & (1 << day) != 0 {
                        stops |= 1 << i;
                    }
                }

                let allowed = probe.splits(trip, limit, day, stops, budget)?;

                if !allowed.contains(&true) {
                    return Some(true);
                }
            }
        }
        Some(false)
    }
}

impl Rates {
    // Remove the pooled regular tariff on this date while keeping
    // all other prices. For each truck, choosing its most
    // valuable volume first maximizes fractional savings. One sort
    // bounds all bipartitions of the stops.
    fn splits(
        &self,
        trip: &Trip<'_>,
        limit: i64,
        day: usize,
        stops: u16,
        budget: &mut Budget<'_>,
    ) -> Option<[bool; 1 << CLIENTS]> {
        let cap = trip.trucks.large[day];
        let mut pieces = [Choice::default(); CLIENTS * PRODUCTS * PERIODS];
        let (outside, choices) = self.choices::<true>(trip, day, 1, &mut pieces);
        let margin = i128::from(trip.base()) - i128::from(limit) - self.rebate(trip)
            + i128::from(2 * cap) * i128::from(self.truck[1][day])
            - outside;

        let mut allowed = [false; 1 << CLIENTS];

        for part in partitions(stops) {
            if !budget.step() {
                return None;
            }

            let mut room = [cap; 2];
            let mut gap = margin;

            for c in choices {
                let free = &mut room[usize::from(c.customer & part != 0)];
                let amount = c.volume.min(*free);
                gap -= i128::from(amount) * i128::from(c.gain);
                *free -= amount;
            }

            allowed[usize::from(part)] = gap < 0;
        }

        Some(allowed)
    }

    fn rebate(&self, trip: &Trip<'_>) -> i128 {
        let data = trip.trucks;
        let g = trip.class;
        let mut refund = 0;

        for (j, &rate) in self.stock.iter().enumerate() {
            refund += i128::from(g.supply[j] * g.weight[j]) * i128::from(rate);
        }
        for t in 0..data.days {
            let count = data.regular[t] - i64::from(trip.reserved & (1 << t) != 0);
            refund += i128::from(data.capacity[t][0]) * i128::from(self.truck[0][t]);
            refund += i128::from(data.large[t] * count) * i128::from(self.truck[1][t]);
        }
        refund
    }

    // Remove one vehicle price. For each order, compute the best
    // alternative independently, including leaving it undelivered.
    // Only the incremental saving can justify using scarce volume.
    fn choices<'a, const OUTSIDE: bool>(
        &self,
        trip: &Trip<'_>,
        day: usize,
        kind: usize,
        pieces: &'a mut Choices,
    ) -> (i128, &'a [Choice]) {
        let data = trip.trucks;
        let mut outside = 0;
        let mut n = 0;

        for (i, (c, &plan)) in trip
            .class
            .customers
            .iter()
            .zip(&trip.plan.stops)
            .enumerate()
        {
            let offered = plan.visits(day) && kind == usize::from(!plan.small(day));

            if !OUTSIDE && !offered {
                continue;
            }

            for item in c.products() {
                let unit = data.scale / item.weight;
                let stock = i64::from(self.stock[item.stock]);
                let value = item.saved[day] * unit - stock;
                let mut best = 0;

                for t in (0..data.days).rev() {
                    if plan.visits(t) && !(offered && t == day) {
                        let rate = i64::from(self.truck[usize::from(!plan.small(t))][t]);
                        best = best.max(item.saved[t] * unit - stock - rate);
                    }
                    let volume = item.demand[t] * item.weight;

                    if OUTSIDE {
                        outside += i128::from(best) * i128::from(volume);
                    } else if best >= value {
                        break;
                    }

                    if t <= day && offered && volume > 0 && value > best {
                        pieces[n] = Choice {
                            gain: value - best,
                            volume,
                            customer: 1 << i,
                        };

                        n += 1;
                    }
                }
            }
        }

        pieces[..n].sort_unstable_by_key(|e| -e.gain);

        (outside, &pieces[..n])
    }

    // At a fixed stock price, an order pays at most its advantage
    // over the best other date. The first unit beyond capacity gives
    // a clearing price. Clipping is safe because the bound permits
    // arbitrary nonnegative rates.
    fn fit(
        &mut self,
        trip: &Trip<'_>,
        loads: &[[i64; 2]; PERIODS],
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        let data = trip.trucks;
        let mut pieces = [Choice::default(); CLIENTS * PRODUCTS * PERIODS];

        for (day, row) in loads.iter().enumerate().take(data.days) {
            let count = data.regular[day] - i64::from(trip.reserved & (1 << day) != 0);
            let room = [data.capacity[day][0], data.large[day] * count];

            for (kind, mut free) in room.into_iter().enumerate() {
                self.truck[kind][day] = 0;

                if row[kind] <= free {
                    continue;
                }
                let (_, choices) = self.choices::<false>(trip, day, kind, &mut pieces);

                if !choices.is_empty() && !budget.step() {
                    return None;
                }

                for c in choices {
                    free -= c.volume;

                    if free < 0 {
                        self.truck[kind][day] = u32::try_from(c.gain).unwrap_or(u32::MAX);
                        break;
                    }
                }
            }
        }
        Some(())
    }

    // Subtracting each customer's best saving only decreases the
    // margin. Stop once this tariff cannot enter the shortlist.
    fn gap(&self, trip: &Trip<'_>, mut margin: i128, floor: i128) -> i128 {
        let data = trip.trucks;
        let g = trip.class;
        margin -= self.rebate(trip);

        for (c, &plan) in g.customers.iter().zip(&trip.plan.stops) {
            if margin < floor {
                return margin;
            }
            for p in c.products() {
                let mut best = 0;
                let unit = data.scale / p.weight;
                let stock = i64::from(self.stock[p.stock]);

                for t in (0..data.days).rev() {
                    if plan.visits(t) {
                        let rate = i64::from(self.truck[usize::from(!plan.small(t))][t]);
                        best = best.max(p.saved[t] * unit - stock - rate);
                    }
                    margin -= i128::from(best) * i128::from(p.demand[t] * p.weight);
                }
            }
        }
        margin
    }
}
