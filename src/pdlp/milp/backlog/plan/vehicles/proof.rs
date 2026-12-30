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

mod master;
mod prices;
mod read;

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
}

struct Trucks {
    classes: [Class; 2],
    days: usize,
    small: Times,
}

impl Trucks {
    fn lower(&self, budget: &mut Budget<'_>) -> Option<i64> {
        let full = (1 << self.days) - 1;
        let mut work = master::Work::default();
        let mut best = i64::MAX;
        for mask in 0..=full {
            let a = self.classes[0].price(self, mask, &mut work, budget)?;
            let b = self.classes[1].price(self, mask ^ full, &mut work, budget)?;
            best = best.min(a.bound + b.bound);
        }
        Some(best)
    }
}

pub(super) fn ready(days: usize, budget: &Budget<'_>) -> bool {
    // Do not crowd out a short tree. Reserve room for every assignment
    // and both classes even if all pricing passes add new columns.
    days <= PERIODS
        && budget.nodes >= ((2 * ROUNDS as u64) << days)
        && budget.iterations >= (2 << days)
}

pub(super) fn price(fleet: &Fleet, budget: &mut Budget<'_>) -> Option<f64> {
    let bill = Trucks::read(fleet)?.lower(budget)?;
    let v = bill as f64;
    let down = if v as i64 > bill { v.next_down() } else { v };
    Some(rounding::quotient(down, UNIT as f64).0)
}

#[cfg(test)]
mod tests;
