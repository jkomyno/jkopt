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
    Budget, Offers, Trucks, UNIT,
    assign::{Assignment, Loads, Trip, Unreserved},
    dual::History,
    flow::Flow,
    screen::{Candidate, Screen},
};

#[derive(Default)]
pub(super) struct Workspace {
    pub(super) flow: Flow,
    pub(super) loads: Loads,
    history: [History; 2],
    screen: Screen,
    candidates: Vec<Candidate>,
    rows: Vec<(u16, Assignment)>,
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
            for (t, volume) in side
                .volumes(self.days)
                .into_iter()
                .enumerate()
                .take(self.days)
            {
                let fee = side
                    .customers
                    .iter()
                    .map(|c| c.fee[0][t].min(c.fee[1][t]))
                    .min()
                    .unwrap();
                least = least.min(fee);

                if volume > self.large[t] {
                    end = end.min(lower + fee * self.scale);
                }
            }
        }
        // A free stop must not leave the first window empty.
        // On crowded dates the split cutoff in end still applies.
        (4 * least.max(1) * self.scale, end)
    }

    // If every truck can carry either class,
    // start with the visits preferred by the cheapest priced
    // calendar. Stock is divided anew before using its bill.
    fn start(&self, all: &Offers, budget: &mut Budget<'_>) -> Option<[Assignment; 2]> {
        let full = (1 << self.days) - 1;

        if !self.roomy() {
            return None;
        }

        let mut both = [Assignment::default(); 2];
        let row = &all.rows[0];

        for (i, p) in all.pair(row).into_iter().enumerate() {
            if !budget.step() || (budget.stop)() {
                return None;
            }

            let allow = if i == 0 { row.mask } else { full ^ row.mask };
            let class = &self.classes[i];
            let mut plan = Assignment::default();

            for (c, stop) in class.customers.iter().zip(&mut plan.stops) {
                let mut best = 0;
                c.profiles(self.days, allow, p, 1, |s, v| {
                    if v > best {
                        best = v;
                        *stop = s;
                    }
                });
            }
            let trip = Trip {
                trucks: self,
                class,
                reserved: 0,
                plan,
                fixed: 0,
            };
            both[i] = trip.independent(|_, _, _| {})?.0;
        }

        Some(both)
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

        let first = self.start(all, budget);

        // Listing plans for the full no-delivery cost can exhaust
        // the search before the first pairing. Widen only after
        // proving the previous window empty. Keep that lower bound
        // on interruption, even when a wider pass starts over.
        for _ in 0..3 {
            if let Some(pair) = first {
                let cost = pair[0].bill + pair[1].bill;

                if (lower..=progress.best).contains(&cost) {
                    progress.answer = Some(pair);
                    progress.best = cost;

                    if cost == lower {
                        return (lower, Some(pair));
                    }
                }
            }
            if self.scan(all, w, budget, &mut progress).is_none() {
                break;
            }
            progress.lower = progress.best;

            if progress.answer.is_some() || progress.best >= end {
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
        // Keep an interrupted search from replacing a previous
        // winner. Only successful fits publish the candidate loads.
        let mut trial = Loads::default();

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
                &mut w.candidates,
                budget,
            )?;
            // The other side sees only the set of occupied dates.
            // A cheaper plan using a subset dominates on every pairing.
            w.rows.clear();

            for c in &w.candidates {
                if c.price + a.bound >= self.up(progress.best) {
                    break;
                }

                let next = c.assignment();
                let used = next.regular();

                if w.rows
                    .iter()
                    .any(|&(u, v)| u & used == u && self.up(v.bill) <= c.price)
                {
                    continue;
                }

                let limit = progress.best - self.down(a.bound);

                if let Some(b) = right.fit(next, &mut w.flow, &mut w.history[1], limit, budget)? {
                    w.rows.retain(|&(u, v)| u & used != used || v.bill < b.bill);

                    if !w
                        .rows
                        .iter()
                        .any(|&(u, v)| u & used == u && v.bill <= b.bill)
                    {
                        w.rows.push((used, b));
                    }
                }
            }

            w.rows.sort_unstable_by_key(|e| e.1.bill);
            let Some((_, first)) = w.rows.first() else {
                continue;
            };
            // The compact list in rows is all we need from the
            // first class. Reuse its candidate buffer for the other.
            w.screen.list(
                self,
                0,
                mask,
                a,
                self.up(progress.best - first.bill),
                &mut w.candidates,
                budget,
            )?;

            for &(m, second) in &w.rows {
                for c in &w.candidates {
                    if c.price >= self.up(progress.best - second.bill) {
                        break;
                    }
                    let mut trip = Trip {
                        trucks: self,
                        class: left,
                        reserved: m,
                        plan: c.assignment(),
                        fixed: 0,
                    };

                    if let Some(x) = trip.fit_into(
                        &mut w.flow,
                        &mut w.history[0],
                        progress.best - second.bill,
                        budget,
                        Some(&mut trial),
                    )? {
                        // Keep the winning loads of the class fitted
                        // last. Only the other class may need an LP.
                        let needed = u64::from(!second.direct);
                        let available = budget.nodes + progress.reserved;

                        if available < needed && progress.answer.is_some() {
                            return None;
                        }

                        progress.reserved = needed.min(available);
                        budget.nodes = available - progress.reserved;

                        if !x.direct {
                            w.loads = trial;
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
