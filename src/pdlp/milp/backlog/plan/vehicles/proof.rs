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

struct Trucks {
    classes: [Class; 2],
    days: usize,
    capacity: [[i64; 3]; PERIODS],
    large: Times,
    regular: Times,
    scale: i64,
}

type Offer = (i64, u16, Prices, Prices);

const MASKS: usize = 1 << PERIODS;

impl Class {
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
            c.profiles(data.days, full, p, |plan, value| {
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
    fn offers(&self, budget: &mut Budget<'_>) -> Option<Vec<Offer>> {
        let n = 1 << self.days;
        let full = (n - 1) as u16;
        let mut work = master::Work::default();
        let mut all: Vec<_> = (0..=full)
            .map(|mask| (0, mask, Prices::default(), Prices::default()))
            .collect();
        let mut seen = [false; MASKS];
        let mut initial = [[0; PERIODS]; 2];
        let mut focus = [full; 2];
        let mut values = [0; MASKS];

        for pass in 0..=self.days {
            for (j, side) in self.classes.iter().enumerate() {
                let allow = focus[j];
                let mut p = side.price(self, allow, &mut work, budget)?;
                if pass == 0 {
                    initial[j] = p.truck;
                } else {
                    // Fill the omitted dates from the first prices.
                    // They have no effect on the focus assignment.
                    for (t, v) in p.truck.iter_mut().enumerate().take(self.days) {
                        if allow & (1 << t) == 0 {
                            *v = initial[j][t];
                        }
                    }
                }

                side.reprice(self, p, &mut values[..n], budget)?;
                for (sum, mask, a, b) in &mut all {
                    let (old, index) = if j == 0 {
                        (&mut *a, *mask)
                    } else {
                        (&mut *b, *mask ^ full)
                    };
                    let bound = values[index as usize];
                    if pass == 0 || bound > old.bound {
                        *old = Prices { bound, ..p };
                    }
                    *sum = a.bound + b.bound;
                }
            }

            let mask = all.iter().min_by_key(|r| r.0)?.1;
            if std::mem::replace(&mut seen[mask as usize], true) {
                break;
            }
            focus = [mask, mask ^ full];
        }
        all.sort_unstable_by_key(|r| r.0);

        Some(all)
    }
}

pub(super) fn ready(days: usize, budget: &Budget<'_>) -> bool {
    // Reserve room for all master solves, even if every pricing pass
    // adds a column. Each tariff also needs an exact repricing pass.
    days <= PERIODS
        && budget.nodes >= (2 * ROUNDS * (days + 1)) as u64
        && budget.iterations >= (4 * (days + 1)) as u64
}

fn lower(raw: i64, scale: i64) -> f64 {
    let v = raw as f64;
    let down = if v as i64 > raw { v.next_down() } else { v };
    rounding::quotient(down, scale as f64).0
}

pub(super) fn price(
    fleet: &Fleet,
    budget: &mut Budget<'_>,
    width: usize,
) -> Option<(f64, Option<Vec<f64>>)> {
    let data = Trucks::read(fleet)?;
    let offers = data.offers(budget)?;
    let floor = lower(offers[0].0, UNIT);

    if data.scale == 0 {
        return Some((floor, None));
    }

    let mut w = search::Workspace::default();
    let Some((cost, answer)) = data.search(&offers, &mut w, budget) else {
        return Some((floor, None));
    };
    let point = answer.and_then(|a| data.lift(fleet, &a, &mut w.flow, budget, width));

    Some((floor.max(lower(cost, data.scale)), point))
}

#[cfg(test)]
mod tests;
