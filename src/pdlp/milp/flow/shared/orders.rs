//! Bound a shared production line by choosing setup dates.
//!
//! Fix the switches and supply every demand at the last open date
//! before or at its due date. Call these the provisional loads.
//! Producing one period earlier costs the earlier production price
//! plus holding minus the later price. Require these increments to
//! be nonnegative.
//!
//! In any actual schedule a unit can only move to an earlier open
//! date of the same product. If the provisional load exceeds line
//! capacity by D, at least D units of that date's own demand block
//! must move. Different dates refer to disjoint units. Charge each
//! such unit for at least one period, and two if the immediately
//! preceding date is closed. Retain the cheapest applicable charge
//! over all products at the overloaded date.
//!
//! A toll p induces independent shortest paths for the products.
//! For line load W and capacity K, subtracting p*K has included
//! p*(W-K) in their total. Add p*(K-W) for unused room, or charge
//! (minimum advancement cost - p)*(W-K) for excess. Cap the toll
//! by the least one-step cost so every addition is nonnegative.
//! The first date cannot be overloaded.

use super::{Model, PERIODS, price::SCALE};

mod path;
mod plan;
mod table;

#[cfg(test)]
mod tests;

use table::Prices;

const ITEMS: usize = 16;
// One product has at most 65535 units. Across 64 periods and 16
// products, fees, production, carrying and capacity charges all
// fit below 2^57 at scale 4096. Use a larger sentinel for an
// impossible skip or a missing incumbent.
const HIGH: i64 = 1 << 60;

pub(super) fn improve(
    model: &Model,
    tolls: &[i64],
    bound: &mut i64,
    ceiling: Option<i64>,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    let m = model.lots.len() / model.capacity.len();
    let mut upper = ceiling.unwrap_or(HIGH);

    if m > ITEMS || *bound >= upper || stop() {
        return false;
    }

    let Some(prices) = Prices::new(model, tolls) else {
        return false;
    };

    // Keep parent links only for the small search that proposes
    // switches. The larger proof needs two adjacent layers.
    let width = (1 << m).min(128);
    let Some(first) = path::run(model, &prices, width, upper, true, stop) else {
        return false;
    };
    *bound = (*bound).max(first.lower);
    let mut found = false;

    if let Some(masks) = first.plan
        && let Some(value) = plan::improve(model, &masks, upper, x, stop)
    {
        upper = value;
        found = true;
    }

    // If even one complete relaxed path costs less than the feasible
    // plan, retaining more paths cannot certify that plan. Save the
    // wider search for gaps it might close.
    if *bound < upper && upper != HIGH && upper <= first.relaxed_upper && !stop() {
        let width = (2 << m).clamp(256, 1 << 14);

        if let Some(next) = path::run(model, &prices, width, upper, false, stop) {
            *bound = (*bound).max(next.lower);
        }
    }

    found
}
