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

impl Trucks {
    fn offers(&self, budget: &mut Budget<'_>) -> Option<Vec<Offer>> {
        let full = (1 << self.days) - 1;
        let mut work = master::Work::default();
        let mut all = Vec::with_capacity(1 << self.days);

        for mask in 0..=full {
            let a = self.classes[0].price(self, mask, &mut work, budget)?;
            let b = self.classes[1].price(self, mask ^ full, &mut work, budget)?;
            all.push((a.bound + b.bound, mask, a, b));
        }

        all.sort_unstable_by_key(|r| r.0);

        Some(all)
    }
}

pub(super) fn ready(days: usize, budget: &Budget<'_>) -> bool {
    // Do not crowd out a short tree. Reserve room for every assignment
    // and both classes even if all pricing passes add new columns.
    days <= PERIODS
        && budget.nodes >= ((2 * ROUNDS as u64) << days)
        && budget.iterations >= (2 << days)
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
