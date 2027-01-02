//! Bounds for two incompatible cargo classes sharing a fleet.
//!
//! Designate one carrier on each date. Enumerate which class may
//! use it, ignoring unused capacity. Give every other vehicle the
//! cheapest regular fee. Price the designated capacities and each
//! product's total stock separately for each side of the assignment.
//!
//! If a customer uses multiple vehicles on a date, keep one regular
//! stop and move all its loads there in the relaxation. This frees
//! any designated volume and cannot add fees. Distinct visits are
//! charged to distinct switches, even after grouping customers.
//!
//! Prices are suggested by small packing LPs. Only exhaustive pricing
//! with nonnegative integer tariffs contributes to the bound.

mod assign;
mod dual;
mod flow;
mod master;
mod prices;
mod read;
mod screen;
mod search;
pub(in crate::pdlp::milp::backlog::plan) mod space;

use super::Fleet;
use crate::pdlp::milp::{backlog::Budget, rounding};
use prices::{Plan, Prices, UNIT};

const PERIODS: usize = 8;
const PRODUCTS: usize = 4;
const CLIENTS: usize = 8;
const ROUNDS: usize = 24;

type Times = [i64; PERIODS];

#[derive(Default, Clone, Copy)]
struct Product {
    stock: usize,
    weight: i64,
    demand: Times,
    saved: Times,
}

#[derive(Default)]
struct Customer {
    count: usize,
    items: [Product; PRODUCTS],
    fee: [Times; 2],
    group: usize,
    stops: [[u16; 3]; PERIODS],
}

impl Customer {
    fn products(&self) -> &[Product] {
        &self.items[..self.count]
    }
}

#[derive(Default)]
struct Class {
    customers: Vec<Customer>,
    supply: [i64; PRODUCTS],
    demand: [i64; PRODUCTS],
    base: i64,
    weight: [i64; PRODUCTS],
}

pub(super) struct Trucks {
    classes: [Class; 2],
    days: usize,
    capacity: [[i64; 3]; PERIODS],
    large: Times,
    regular: Times,
    scale: i64,
}

// Every assignment uses two tariffs from the same small set.
// Store their indices alongside the bounds specific to this mask.
struct Offer {
    mask: u16,
    pass: [u8; 2],
    bound: [i64; 2],
}

impl Offer {
    fn total(&self) -> i64 {
        self.bound[0] + self.bound[1]
    }
}

struct Offers {
    rows: Vec<Offer>,
    prices: [[Prices; 2]; PERIODS + 1],
}

impl Offers {
    fn floor(&self) -> i64 {
        self.rows[0].total()
    }

    fn pair(&self, row: &Offer) -> [Prices; 2] {
        std::array::from_fn(|j| Prices {
            bound: row.bound[j],
            ..self.prices[row.pass[j] as usize][j]
        })
    }
}

const MASKS: usize = 1 << PERIODS;

impl Class {
    fn opening(&self, f: &Fleet) -> bool {
        self.supply
            .iter()
            .enumerate()
            .all(|(k, &q)| q == 0 || f.stocks[k].available >= q)
    }

    fn volume(&self) -> i64 {
        self.shippable(self.demand)
    }

    fn shippable(&self, demand: [i64; PRODUCTS]) -> i64 {
        demand
            .iter()
            .zip(self.supply)
            .zip(self.weight)
            .map(|((&q, s), w)| q.min(s) * w)
            .sum()
    }

    // A shipment can use only orders due by its date. Giving it
    // the whole stock pool is safe even if some stock arrives later.
    fn volumes(&self, days: usize) -> Times {
        let mut due = [0; PRODUCTS];
        let mut volumes = [0; PERIODS];

        for (t, v) in volumes.iter_mut().enumerate().take(days) {
            for c in &self.customers {
                for p in c.products() {
                    due[p.stock] += p.demand[t];
                }
            }

            *v = self.shippable(due);
        }
        volumes
    }

    // At fixed prices every profile that uses the designated vehicle
    // on dates D is available to every assignment containing D. Keep
    // the best profit by D, then take subset maxima. Each customer
    // chooses independently and only assigned capacity earns a rebate.
    fn reprice(
        &self,
        data: &Trucks,
        p: Prices,
        values: &mut [i64],
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        if !budget.step() {
            return None;
        }

        let full = (1 << data.days) - 1;

        for (mask, v) in values.iter_mut().enumerate() {
            *v = self.base * UNIT - p.rebate(self, data, mask as u16);
        }

        for c in &self.customers {
            if (budget.stop)() {
                return None;
            }

            let mut gain = [0; MASKS];
            c.profiles(data.days, full, p, 1, |plan, value| {
                let v = &mut gain[plan.cheap as usize];
                *v = (*v).max(value);
            });

            for t in 0..data.days {
                let bit = 1 << t;

                for pair in gain[..values.len()].chunks_exact_mut(2 * bit) {
                    let (without, with) = pair.split_at_mut(bit);

                    for (&a, b) in without.iter().zip(with) {
                        *b = (*b).max(a);
                    }
                }
            }

            for (bound, saving) in values.iter_mut().zip(gain.iter()) {
                *bound -= saving;
            }
        }
        Some(())
    }
}

impl Trucks {
    // First price each class with access to every vehicle. Next
    // tighten the cheapest joint assignment. The new tariffs also
    // improve other masks. Stop once a previous focus returns to
    // the front, or after at most one refinement per date.
    fn offers(&self, budget: &mut Budget<'_>) -> Option<Offers> {
        let n = 1 << self.days;
        let full = (n - 1) as u16;
        let mut work = master::Work::default();
        let mut rows: Vec<_> = (0..=full)
            .map(|mask| Offer {
                mask,
                pass: [0; 2],
                bound: [0; 2],
            })
            .collect();

        let mut seen = [false; MASKS];
        let mut prices = [[Prices::default(); 2]; PERIODS + 1];
        let mut focus = [full; 2];
        let mut values = [0; MASKS];

        'passes: for pass in 0..=self.days {
            for (j, side) in self.classes.iter().enumerate() {
                let allow = focus[j];

                // After a complete pass, any tariff only tightens
                // the bound. A partial update to one side is safe.
                if pass > 0 && budget.nodes == 0 {
                    break 'passes;
                }
                let Some(mut p) = side.price(self, allow, prices[0][j], &mut work, budget) else {
                    if pass == 0 || (budget.stop)() {
                        return None;
                    }

                    break 'passes;
                };

                if pass > 0 {
                    // Fill the omitted dates from the first prices.
                    // They have no effect on the focus assignment.
                    for (t, v) in p.truck.iter_mut().enumerate().take(self.days) {
                        if allow & (1 << t) == 0 {
                            *v = prices[0][j].truck[t];
                        }
                    }
                }

                prices[pass][j] = p;

                // A price vector already tested against every mask
                // cannot improve any of them. The focused bound
                // itself is recomputed below and need not match.
                if prices[..pass]
                    .iter()
                    .any(|pair| pair[j].stock == p.stock && pair[j].truck == p.truck)
                {
                    continue;
                }

                if side.reprice(self, p, &mut values[..n], budget).is_none() {
                    if pass == 0 || (budget.stop)() {
                        return None;
                    }

                    break 'passes;
                }

                for row in &mut rows {
                    let mask = if j == 0 { row.mask } else { row.mask ^ full };
                    let bound = values[mask as usize];

                    if pass == 0 || bound > row.bound[j] {
                        row.pass[j] = pass as u8;
                        row.bound[j] = bound;
                    }
                }
            }

            let mask = rows.iter().min_by_key(|r| r.total())?.mask;

            if std::mem::replace(&mut seen[mask as usize], true) {
                break;
            }
            focus = [mask, mask ^ full];
        }

        rows.sort_unstable_by_key(|r| (r.total(), r.mask));

        Some(Offers { rows, prices })
    }
}

impl Trucks {
    // One truck can carry all the shipments of either class.
    // The two regular trucks can therefore serve both at once.
    fn roomy(&self) -> bool {
        let volume = self.classes[0].volume().max(self.classes[1].volume());
        (0..self.days)
            .all(|t| self.regular[t] == 2 && self.capacity[t].iter().all(|&v| v >= volume))
    }

    // A single inventory tariff and nonbinding vehicle capacities
    // need no LP. Require opening inventory and one regular vehicle
    // per class so even reconstruction can use the priced claims.
    fn independent(&self, f: &Fleet) -> bool {
        self.scale > 0
            && self.roomy()
            && self.classes.iter().all(|c| {
                c.opening(f)
                    && c.demand
                        .iter()
                        .zip(c.supply)
                        .filter(|(q, s)| **q > *s)
                        .count()
                        <= 1
            })
    }

    pub(super) fn prepare(f: &Fleet, budget: &Budget<'_>) -> Option<Self> {
        if budget.nodes == 0 || budget.iterations < (4 * (f.days + 1)) as u64 {
            return None;
        }
        let data = Self::read(f)?;
        // Otherwise allow two initial LPs and two reconstructions.
        (budget.nodes >= 4 || data.independent(f)).then_some(data)
    }
}

fn lower(raw: i64, scale: i64) -> f64 {
    let v = raw as f64;
    let down = if v as i64 > raw { v.next_down() } else { v };
    rounding::quotient(down, scale as f64).0
}

pub(super) fn price(
    data: &Trucks,
    fleet: &Fleet,
    budget: &mut Budget<'_>,
    width: usize,
) -> Option<(f64, Option<Vec<f64>>)> {
    let offers = data.offers(budget)?;
    let floor = lower(offers.floor(), UNIT);

    if data.scale == 0 {
        return Some((floor, None));
    }

    let mut w = search::Workspace::default();
    let (cost, answer) = data.search(&offers, &mut w, budget);
    let point = answer.and_then(|a| data.lift(fleet, &a, &mut w.flow, budget, width));

    Some((floor.max(lower(cost, data.scale)), point))
}

#[cfg(test)]
mod tests;
