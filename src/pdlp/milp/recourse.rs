//! Fixed charges on parallel routes with single-choice recourse.
//!
//! A demand can be split over several paid routes. Each response
//! reroutes all flow on a subset of those routes onto one free branch.
//! Other demands share capacity and convex usage charges with the
//! responses. Price ordered changes in marginal cost jointly, then
//! search only route sets affordable at those prices.

use super::{Bounds, Incumbent, Problem, candidate, rounding};

mod boxes;
mod prices;
mod read;
mod search;
mod support;

const GROUPS: usize = 24;
const MAX_CHARGES: usize = 256;
const SPLITS: usize = 4;
const Q: f64 = (1_u64 << 41) as f64;

struct Demand {
    amount: i64,
    routes: Vec<usize>,
}

struct Response {
    // The branch carries the sum of the primary flows marked here.
    takes: Vec<i64>,
    branches: Vec<usize>,
    limits: Vec<Limit>,
    charges: Vec<usize>,
}

struct Limit {
    row: usize,
    offset: usize,
    capacity: i64,
}

struct Charge {
    // Only the first pair contributes its initial affine price.
    increment: bool,
    col: usize,
    // Row and sign for z >= intercept + slope . flow.
    faces: Vec<(usize, f64)>,
}

struct Model {
    demands: Vec<Demand>,
    feeding: usize,
    responses: Vec<Response>,
    loads: Vec<u32>,
    charges: Vec<Charge>,
    // Route tables store just the gated flows plus a zero-flow entry.
    column: Vec<usize>,
    slot: Vec<usize>,
    gate: Vec<usize>,
    conflicts: Vec<Vec<usize>>,
}

impl Model {
    fn load(&self, limit: &Limit) -> &[u32] {
        &self.loads[limit.offset..limit.offset + self.column.len() + 1]
    }
}

struct Kink {
    // Positive part of slope . flow - threshold, with a fraction
    // of that affine form already included in the unit prices.
    threshold: i64,
    fraction: i64,
    higher: Vec<(i64, i64)>,
}

struct Resource {
    ceiling: i64,
    partial: i64,
    load: Vec<i64>,
}

struct Prices {
    capacity: Vec<Option<Resource>>,
    lower: i64,
    fee: Vec<i64>,
    unit: Vec<i64>,
    excess: Vec<i64>,
    kinks: Vec<Kink>,
    slopes: Vec<i64>,
}

impl Prices {
    fn slope(&self, i: usize) -> &[i64] {
        let n = self.unit.len();
        &self.slopes[i * n..(i + 1) * n]
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
    found: impl FnMut(),
    mut solve: impl FnMut(&Problem) -> Option<super::super::Solution>,
) -> Option<(Incumbent, f64)> {
    let mut model = Model::read(p, ids)?;
    model.split_tariffs(p)?;
    let projection = model.projection(p)?;

    if stop() {
        return None;
    }

    let prices = model.prices(p, &solve(&projection)?.x)?;
    model.search(p, ids, tol, &prices, stop, found)
}

#[cfg(test)]
mod tests;
