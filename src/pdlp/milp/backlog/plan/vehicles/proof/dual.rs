//! Transfer capacity prices between fixed delivery plans.
//!
//! Charge every shipped volume a stock price and its vehicle price.
//! Refund the price times the entire available capacity of each.
//! For any nonnegative prices this overestimates possible savings.
//! Each order can now independently take its best later stop or skip
//! delivery. A previous flow suggests useful prices, but a rejection
//! always uses the new stops, fees and remaining vehicle capacities.

use super::{Budget, PERIODS, PRODUCTS, assign::Trip, flow::Flow};

const KEEP: usize = 24;

#[derive(Default, Clone, Copy, PartialEq, Eq)]
struct Rates {
    stock: [u32; PRODUCTS],
    truck: [[u32; PERIODS]; 2],
}

#[derive(Default)]
pub(super) struct History {
    rates: [Rates; KEEP],
    len: usize,
    next: usize,
    recent: usize,
}

impl History {
    pub(super) fn record(&mut self, flow: &Flow, slots: &[[usize; 3]]) {
        let mut rates = Rates::default();

        for (j, v) in rates.stock.iter_mut().enumerate() {
            *v = flow.price(0, 2 + j);
        }

        for (t, row) in slots.iter().enumerate() {
            rates.truck[0][t] = flow.price(row[0], 1);
            rates.truck[1][t] = flow.price(row[1], 1);
        }

        if !self.rates[..self.len].contains(&rates) {
            self.rates[self.next] = rates;
            self.recent = self.next;
            self.next = (self.next + 1) % KEEP;
            self.len = KEEP.min(self.len + 1);
        }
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

        // Try the most recent useful prices first.
        for j in (self.recent..self.len).chain(0..self.recent) {
            if !budget.step() {
                return None;
            }

            if self.rates[j].excludes(trip, margin) {
                self.recent = j;
                return Some(true);
            }
        }
        Some(false)
    }
}

impl Rates {
    fn excludes(&self, trip: &Trip<'_>, mut margin: i128) -> bool {
        let data = trip.trucks;
        let g = trip.class;

        for (j, &price) in self.stock.iter().enumerate() {
            margin -= i128::from(g.supply[j] * g.weight[j]) * i128::from(price);
        }
        for t in 0..data.days {
            let count = data.regular[t] - i64::from(trip.reserved & (1 << t) != 0);
            margin -= i128::from(data.capacity[t][0]) * i128::from(self.truck[0][t]);
            margin -= i128::from(data.large[t] * count) * i128::from(self.truck[1][t]);
        }

        for (c, &plan) in g.customers.iter().zip(&trip.plan.stops) {
            if margin < 0 {
                return false;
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
        margin >= 0
    }
}
