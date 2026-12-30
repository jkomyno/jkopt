//! Combine compatible visits for the two cargo classes.
//!
//! Removing the extra visits of a customer on one date saves at least
//! the cheapest visit fee in the priced relaxation. Below the price
//! bound plus that fee, one visit per group and date therefore suffices.
//! The initial cutoff is a lower bound on omitted schedules. It need
//! not be attainable.
//!
//! First solve the smaller class with access to every regular vehicle.
//! Where it uses any regular vehicle, reserve one for it when solving
//! the other class. This may give the two classes too much capacity.
//! Validate any resulting schedule on the original rows.

use super::{
    Budget, Offers, Trucks, UNIT,
    assign::{Assignment, Trip},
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

impl Trucks {
    fn fees(&self) -> i64 {
        self.classes
            .iter()
            .flat_map(|g| g.customers.iter())
            .flat_map(|c| c.fee.iter())
            .flat_map(|f| f[..self.days].iter())
            .copied()
            .min()
            .unwrap()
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
    ) -> Option<(i64, Option<[Assignment; 2]>)> {
        let full = (1 << self.days) - 1;
        let mut best = self.down(all.floor()) + self.fees() * self.scale;
        let mut answer = None;

        for row in &all.rows {
            if row.total() >= self.up(best) {
                break;
            }

            if (budget.stop)() {
                return None;
            }

            let mask = row.mask;
            let [a, b] = all.pair(row);
            let right = &self.classes[1];
            let left = &self.classes[0];
            w.screen.list(
                self,
                1,
                full ^ mask,
                b,
                self.up(best) - a.bound,
                &mut w.cheap,
                budget,
            )?;
            // The other side sees only the set of occupied dates.
            // A cheaper plan using a subset dominates on every pairing.
            w.rows.clear();

            for c in &w.cheap {
                if c.price + a.bound >= self.up(best) {
                    break;
                }

                if w.rows
                    .iter()
                    .any(|&(u, v)| u & c.used == u && self.up(v.bill) <= c.price)
                {
                    continue;
                }

                let mut trip = Trip {
                    trucks: self,
                    class: right,
                    reserved: 0,
                    plan: c.assignment,
                    fixed: 0,
                };

                let limit = best - self.down(a.bound);

                if let Some(b) = trip.fit(&mut w.flow, &mut w.history[1], limit, budget)? {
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
                self.up(best - first.bill),
                &mut w.other,
                budget,
            )?;

            for &(m, second) in &w.rows {
                for c in &w.other {
                    if c.price >= self.up(best - second.bill) {
                        break;
                    }
                    let mut trip = Trip {
                        trucks: self,
                        class: left,
                        reserved: m,
                        plan: c.assignment,
                        fixed: 0,
                    };

                    if let Some(x) =
                        trip.fit(&mut w.flow, &mut w.history[0], best - second.bill, budget)?
                    {
                        best = x.bill + second.bill;
                        answer = Some([x, second]);
                    }
                }
            }
        }

        Some((best, answer))
    }
}
