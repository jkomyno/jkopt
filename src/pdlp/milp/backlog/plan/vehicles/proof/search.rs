//! Combine compatible visits for the two cargo classes.
//!
//! Any customer using multiple stops on a date uses a regular
//! truck. Merging its loads there saves at least the cheapest fee
//! on that date. If all the cargo of its class fits, this is also
//! feasible in the search relaxation. Otherwise the price bound
//! plus the saved fee still bounds the omitted schedules.
//!
//! First solve the smaller class with access to every regular vehicle.
//! Where it uses any regular vehicle, reserve one for it when solving
//! the other class. This may give the two classes too much capacity.
//! Validate any resulting schedule on the original rows.

use super::{
    Budget, Offers, PRODUCTS, Trucks, UNIT,
    assign::{Assignment, Trip, Unreserved},
    dual::History,
    flow::Flow,
    screen::{Candidate, Screen},
};

#[derive(Default)]
pub(super) struct Workspace {
    pub(super) flow: Flow,
    history: [History; 2],
    pub(super) screen: Screen,
    pub(super) cheap: Vec<Candidate>,
    pub(super) other: Vec<Candidate>,
    pub(super) rows: Vec<(u16, Assignment)>,
}

struct Progress {
    lower: i64,
    best: i64,
    answer: Option<[Assignment; 2]>,
    reserved: u64,
}

impl Trucks {
    // A regular truck is already paid for whenever a customer
    // splits. Even if the other class reserves another truck, one
    // regular carrier can still serve the entire class on a light
    // date. Only potentially crowded dates constrain the cutoff.
    fn limits(&self, lower: i64) -> (i64, i64) {
        let mut least = i64::MAX;
        let mut end = (self.classes[0].base + self.classes[1].base) * self.scale + 1;

        for side in &self.classes {
            let mut due = [0; PRODUCTS];

            for t in 0..self.days {
                let mut fee = i64::MAX;

                for c in &side.customers {
                    fee = fee.min(c.fee[0][t]).min(c.fee[1][t]);

                    for p in c.products() {
                        due[p.stock] += p.demand[t];
                    }
                }
                least = least.min(fee);
                let volume = due
                    .iter()
                    .zip(side.supply)
                    .zip(side.weight)
                    .map(|((&q, s), w)| q.min(s) * w)
                    .sum::<i64>();

                if volume > self.large[t] {
                    end = end.min(lower + fee * self.scale);
                }
            }
        }
        (4 * least * self.scale, end)
    }

    // Round cutoffs up and lower bounds down. A tick of the
    // relaxed bill need not be an integer number of flow units.
    fn up(&self, scaled: i64) -> i64 {
        let product = i128::from(scaled) * i128::from(UNIT);
        (-(-product).div_euclid(i128::from(self.scale))) as i64
    }

    fn down(&self, ticks: i64) -> i64 {
        (i128::from(ticks) * i128::from(self.scale)).div_euclid(i128::from(UNIT)) as i64
    }

    pub(super) fn search(
        &self,
        all: &Offers,
        w: &mut Workspace,
        budget: &mut Budget<'_>,
    ) -> (i64, Option<[Assignment; 2]>) {
        let lower = self.down(all.floor());
        let (mut room, end) = self.limits(lower);
        let mut progress = Progress {
            lower,
            best: (lower + room).min(end),
            answer: None,
            reserved: 0,
        };

        // Listing plans for the full no-delivery cost can exhaust
        // the search before the first pairing. Widen only after
        // proving the previous window empty. Keep that lower bound
        // on interruption, even when a wider pass starts over.
        for _ in 0..3 {
            if self.scan(all, w, budget, &mut progress).is_none() {
                break;
            }
            progress.lower = progress.best;

            if progress.answer.is_some() || progress.best >= end || room == 0 {
                break;
            }
            room *= 4;
            progress.best = (lower + room).min(end);
        }
        budget.nodes += progress.reserved;

        (progress.lower, progress.answer)
    }

    fn scan(
        &self,
        all: &Offers,
        w: &mut Workspace,
        budget: &mut Budget<'_>,
        progress: &mut Progress,
    ) -> Option<()> {
        let full = (1 << self.days) - 1;
        let mut right = Unreserved::new(self);

        for row in &all.rows {
            if row.total() >= self.up(progress.best) {
                break;
            }

            if (budget.stop)() {
                return None;
            }

            // Earlier masks cannot improve the cutoff. The first
            // open mask supplies a lower bound for the entire tail,
            // even if we only finish part of it.
            progress.lower = progress.lower.max(self.down(row.total()));
            let mask = row.mask;
            let [a, b] = all.pair(row);
            let left = &self.classes[0];
            w.screen.list(
                self,
                1,
                full ^ mask,
                b,
                self.up(progress.best) - a.bound,
                &mut w.cheap,
                budget,
            )?;
            // The other side sees only the set of occupied dates.
            // A cheaper plan using a subset dominates on every pairing.
            w.rows.clear();

            for c in &w.cheap {
                if c.price + a.bound >= self.up(progress.best) {
                    break;
                }

                if w.rows
                    .iter()
                    .any(|&(u, v)| u & c.used == u && self.up(v.bill) <= c.price)
                {
                    continue;
                }

                let limit = progress.best - self.down(a.bound);

                if let Some(b) =
                    right.fit(c.assignment, &mut w.flow, &mut w.history[1], limit, budget)?
                {
                    w.rows
                        .retain(|&(u, v)| u & c.used != c.used || v.bill < b.bill);

                    if !w
                        .rows
                        .iter()
                        .any(|&(u, v)| u & c.used == u && v.bill <= b.bill)
                    {
                        w.rows.push((c.used, b));
                    }
                }
            }

            w.rows.sort_unstable_by_key(|e| e.1.bill);
            let Some((_, first)) = w.rows.first() else {
                continue;
            };
            w.screen.list(
                self,
                0,
                mask,
                a,
                self.up(progress.best - first.bill),
                &mut w.other,
                budget,
            )?;

            for &(m, second) in &w.rows {
                for c in &w.other {
                    if c.price >= self.up(progress.best - second.bill) {
                        break;
                    }
                    let mut trip = Trip {
                        trucks: self,
                        class: left,
                        reserved: m,
                        plan: c.assignment,
                        fixed: 0,
                    };

                    if let Some(x) = trip.fit(
                        &mut w.flow,
                        &mut w.history[0],
                        progress.best - second.bill,
                        budget,
                    )? {
                        // Reconstructing the loads requires one flow
                        // per class. Save those LPs once there is a plan.
                        if progress.answer.is_none() {
                            progress.reserved = budget.nodes.min(2);
                            budget.nodes -= progress.reserved;
                        }

                        progress.best = x.bill + second.bill;
                        progress.answer = Some([x, second]);
                    }
                }
            }
        }

        Some(())
    }
}
