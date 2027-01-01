//! Fixed charges on parallel routes with single-choice recourse.
//!
//! A demand can be split over several paid routes. Each response
//! reroutes all flow on a subset of those routes onto one free branch.
//! Other demands share capacity and convex usage charges with the
//! responses. Price ordered changes in marginal cost jointly, then
//! search only route sets affordable at those prices.

use super::{Bounds, Incumbent, Problem, candidate, rounding};

mod boxes;
mod free;
mod prices;
mod read;
mod search;
mod support;

const GROUPS: usize = 24;
const MAX_ROUTES: usize = 512;
const MAX_CHARGES: usize = 256;
const SPLITS: usize = 12;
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
    // At most 4096 rows, capacities in units of 1/256.
    row: u16,
    offset: usize,
    capacity: u32,
    // True if the feeding demands alone can exceed this limit.
    partial: bool,
}

struct Charge {
    // Only the first pair contributes its initial affine price.
    increment: bool,
    col: usize,
    // Row and divisor for z >= intercept + slope . flow.
    faces: Vec<(usize, f64)>,
}

// Every route has exactly one switch. Positive sign means the
// switch opens at one, negative at zero. The reader caps columns
// at 1536, so both a column number and a route slot fit in u16.
#[derive(Clone, Copy)]
struct Route {
    flow: u16,
    switch: u16,
    sign: i8,
}

impl Route {
    fn flow(self) -> usize {
        self.flow.into()
    }

    fn switch(self) -> usize {
        self.switch.into()
    }

    fn fee(self, cost: &[f64]) -> f64 {
        cost[self.switch()] * f64::from(self.sign)
    }
}

struct Model {
    demands: Vec<Demand>,
    feeding: usize,
    responses: Vec<Response>,
    loads: Vec<u32>,
    charges: Vec<Charge>,
    routes: Vec<Route>,
    // Raw column to route number. Only valid for flows and switches
    // after reading. Tariffs are numbered separately in charges.
    slot: Vec<u16>,
    conflicts: Vec<Vec<u16>>,
}

impl Model {
    fn load(&self, limit: &Limit) -> &[u32] {
        &self.loads[limit.offset..limit.offset + self.routes.len() + 1]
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
    volume: Vec<i64>,
    capacity: Vec<Option<Resource>>,
    lower: i64,
    fee: Vec<i64>,
    unit: Vec<i64>,
    excess: Vec<i64>,
    kinks: Vec<Kink>,
    slopes: Vec<i64>,
    // Each additional face is stored relative to the first one,
    // with an intercept followed by one slope per route and the
    // sentinel. The ranges stay empty on single-axis problems.
    planes: Vec<i64>,
    groups: Vec<std::ops::Range<usize>>,
}

impl Prices {
    fn slope(&self, i: usize) -> &[i64] {
        let n = self.unit.len();
        &self.slopes[i * n..(i + 1) * n]
    }
}

const PROJECTED_WORK: usize = 1_000_000;
const ESTIMATE_WORK: usize = 1024;
// Free switches do not consume the fee allowance. Limit time spent
// on additional splits when that allowance cannot prune the tree.
const MIXED_WORK: usize = 8192;

#[derive(Clone, Copy)]
struct Target<'a> {
    p: &'a Problem,
    ids: &'a [usize],
    tol: f64,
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
    let mut primaries = model.demands.iter().flat_map(|d| &d.routes);
    let free = |&j: &usize| model.routes[j].fee(p.objective()) == 0.;
    let has_free = primaries.clone().any(free);
    let all_free = has_free && primaries.all(free);

    let target = Target { p, ids, tol };
    let mut first = Some(found);
    let mut note = || {
        if let Some(mut found) = first.take() {
            found();
        }
    };

    // An estimate often suffices for small supports. It changes the
    // prices only. The same proof and original-row checks apply.
    let effort = model.demands.iter().fold(p.constraints().nnz(), |n, d| {
        n.saturating_mul(d.routes.len())
    });

    let initial = if !all_free && effort <= 2_000_000 && !stop() {
        model
            .prices(p, None)
            .and_then(|prices| model.search(target, &prices, &stop, &mut note, ESTIMATE_WORK))
    } else {
        None
    };

    if stop()
        || initial.as_ref().is_some_and(|(point, lower)| {
            let gap = point.objective - lower;
            gap >= 0. && gap <= tol * point.objective.abs().max(1.)
        })
    {
        return initial;
    }

    let mut project = || {
        model.split_tariffs(p)?;
        let projection = model.projection(p)?;

        if stop() {
            return None;
        }

        let answer = solve(&projection)?;
        let mut weights = answer.x;
        let flow = all_free.then_some(answer.y);

        if stop()
            || weights.len() != projection.num_vars()
            || weights.iter().any(|v| !v.is_finite())
        {
            return None;
        }
        // Release the LP before allocating the search tables.
        drop(projection);

        model.choose_faces(&mut weights)?;
        let prices = model.prices(p, Some(&weights))?;
        drop(weights);

        if let Some(y) = flow {
            return model.free_routes(target, &prices, &y, &stop, &mut note, &mut solve);
        }

        let budget = if has_free { MIXED_WORK } else { PROJECTED_WORK };
        model.search(target, &prices, &stop, &mut note, budget)
    };

    match (initial, project()) {
        (Some((a, lo)), Some((b, hi))) => {
            let point = if a.objective < b.objective { a } else { b };
            Some((point, lo.max(hi)))
        }
        (a, b) => a.or(b),
    }
}

#[cfg(test)]
mod tests;
