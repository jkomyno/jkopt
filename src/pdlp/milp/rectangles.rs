//! Optimize weighted center distances for a layout or the weighted
//! completion time of jobs that occupy fixed-size
//! rectangles during processing. Generate start times by releasing area
//! at completion events. Many schedules impose nearly the same spatial
//! disjunctions, so solve their placements in one search.

mod calendar;
mod geometry;
mod lanes;
mod layout;
mod orient;
mod read;

use super::{Incumbent, Problem, candidate};

const N: usize = 24;
const MAX_COLUMNS: usize = 4 * N + 3 * N * (N - 1);
const BATCH: usize = u32::BITS as usize;

#[derive(Clone, Copy, Debug)]
struct Job {
    size: [u8; 2],
    duration: u16,
    weight: i64,
}

impl Job {
    fn area(self) -> u32 {
        u32::from(self.size[0]) * u32::from(self.size[1])
    }
}

struct Floor {
    size: [u8; 2],
    jobs: Vec<Job>,
}

struct Plan {
    delay: i64,
    starts: [u16; N],
    conflicts: [u32; N],
}

struct Placement {
    plan: usize,
    positions: [[u8; N]; 2],
}

pub(super) fn trial(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let Some(model) = read::Model::parse(p, ids) else {
        return layout::trial(p, ids, &stop);
    };

    let lift = |plan: &Plan, positions| {
        let x = model.expand(p, plan, positions)?;
        let point = candidate(p, x, ids, 0.)?;
        (point.objective == (model.base + plan.delay) as f64).then_some(point)
    };

    if let Some((plan, placement)) = lanes::solve(&model.floor, &stop)
        && let Some(point) = lift(&plan, placement.positions)
    {
        return Some(point);
    }
    let plans = calendar::generate(&model.floor, &stop)?;
    let placement = orient::place(&model.floor, &plans, &stop)?;
    lift(&plans[placement.plan], placement.positions)
}

#[cfg(test)]
mod tests;
