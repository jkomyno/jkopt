//! Price the cumulative resource. Floating point is only a way to
//! propose prices. The bound is recomputed using integer arithmetic.

use super::{CAPACITY, Calendar, HORIZON, SCALE};

// A projected capacity can be as large as 131072, or 2^11 times
// the direct table size. Keep those bits until after multiplication.
const EXTRA: u32 = 11;
pub(super) const MAX_LOAD: f64 = (CAPACITY << EXTRA) as f64;

pub(super) fn charge(price: i32, load: usize, wide: bool) -> i32 {
    if wide {
        // A signed shift rounds down even for the capacity credit.
        ((i64::from(price) * load as i64) >> EXTRA) as i32
    } else {
        price * load as i32
    }
}

pub(super) struct Prices {
    pub lower: i32,
    pub sum: [i32; HORIZON + 1],
    // Reduced cost of this start and minimum over all later starts.
    pub cost: Vec<(i32, i32)>,
}

impl Prices {
    pub fn new(
        model: &Calendar,
        stop: &dyn Fn() -> bool,
        mut cost: Vec<(i32, i32)>,
    ) -> Option<Self> {
        let sum = propose(model, stop)?;
        // For each job charge its minimum adjusted cost. Subtract the
        // cost of available capacity. Adding the chosen reduced costs
        // and idle charges recovers the actual cost up to rounding.
        // Every signed term is rounded down, preserving a lower bound.
        // At most 64 jobs with cost <= 65536 + 256 each. Total
        // capacity times total price never exceeds 64 * 1024 * SCALE,
        // so all 64 reduced costs and all idle charges fit in i32.
        let wide = model.capacity > CAPACITY;
        let mut lower = charge(-sum[model.horizon], model.capacity, wide);
        let count = model.jobs.iter().map(|j| j.latest + 1 - j.release).sum();
        cost.resize(count, (0, 0));

        for job in &model.jobs {
            let entries = &mut cost[job.offset..=job.offset + job.latest - job.release];
            let mut least = i32::MAX;

            for (t, item) in (job.release..job.latest + 1).zip(entries.iter_mut()).rev() {
                let charge = charge(sum[t + job.duration] - sum[t], job.load, wide);
                let v = job.cost(t) * SCALE + charge;
                least = least.min(v);
                *item = (v, least);
            }

            lower += least;

            for (value, suffix) in entries {
                *value -= least;
                *suffix -= least;
            }
        }

        Some(Self { lower, sum, cost })
    }
}

// Smooth each job's minimum by distributing unit mass across alternatives
// with nearly equal cost. Find the threshold where the positive differences
// sum to 'mass', discarding inactive alternatives at each iteration.
fn threshold(costs: &[f64], mut cut: f64, mass: f64) -> f64 {
    for _ in 0..costs.len() {
        let mut total = mass;
        let mut count = 0;

        for &c in costs {
            if c < cut {
                total += c;
                count += 1;
            }
        }
        let next = total / f64::from(count.max(1));

        if next >= cut - 1e-8 {
            break;
        }
        cut = next;
    }
    cut
}

// Optimize cumulative prices rather than each slot independently.
// A change of start touches only two endpoints in these coordinates.
// Pool adjacent violators after each step to keep prices nondecreasing.
fn propose(model: &Calendar, stop: &dyn Fn() -> bool) -> Option<[i32; HORIZON + 1]> {
    let n = model.horizon;
    let mut best = [0; HORIZON + 1];
    let mut record = f64::NEG_INFINITY;
    let mut previous = [0.; HORIZON + 1];
    // When all feasible starts are free, zero prices give a trivial
    // bound. Fix the total price and distribute it across periods to
    // expose overloads. Only interior cumulative prices can move.
    let feasibility = model.jobs.iter().all(|j| j.cost(j.latest) == 0);

    // Tiny feasibility checks visit fewer events than pricing
    // iterations. Zero prices leave the event proof unchanged.
    if feasibility && model.jobs.len() <= 8 {
        return (!stop()).then_some(best);
    }
    let end = n - usize::from(feasibility);
    // Round down in the same fixed-point units used by the bound.
    // Wide resources need smaller prices to bound the integer product.
    let units = if feasibility { 512 } else { 1024 };
    let precision = if model.capacity > CAPACITY {
        SCALE << EXTRA
    } else {
        SCALE
    };

    let scaled =
        units * CAPACITY as i64 * i64::from(precision) / model.capacity.max(CAPACITY) as i64;

    let cap = scaled as f64 / f64::from(precision);
    // Discrete loads often leave small gaps in an otherwise full
    // calendar. Nudge the price proposal toward scarcer capacity by
    // a quarter of one load unit. Prices::new still pays for every
    // unit of actual capacity when computing the integer bound.
    let target = model.capacity as f64 - if feasibility { 0. } else { 0.25 };

    if feasibility {
        for (t, price) in previous[..=n].iter_mut().enumerate() {
            *price = cap * t as f64 / n as f64;
        }
    }

    let mut y = previous;
    let mut level = previous;
    let mut begin = [0usize; HORIZON + 1];
    let mut values = [0.; HORIZON];
    let mut degree = [0u64; HORIZON + 1];
    let mut width = 0;

    for job in &model.jobs {
        width = width.max(job.latest + 1 - job.release);

        let square = (job.load as u64).pow(2);

        for t in job.release..=job.latest {
            degree[t] += square;
            degree[t + job.duration] += square;
        }
    }

    let scale = 2. / *degree.iter().max()? as f64;
    let mut mass = (2 * width).next_power_of_two() as f64;

    for _ in 0..8 {
        y.copy_from_slice(&previous);

        for round in 1..=256 {
            if round % 16 == 0 && stop() {
                return None;
            }

            let mut gradient = [0.; HORIZON + 1];
            gradient[n] = -target;
            let mut value = y[n] * gradient[n];

            for job in &model.jobs {
                let load = job.load as f64;
                let mut least = f64::INFINITY;
                let slots = job.release..=job.latest;

                for t in slots.clone() {
                    let v = f64::from(job.cost(t)) + load * (y[t + job.duration] - y[t]);
                    values[t] = v;
                    least = least.min(v);
                }
                value += least;
                let cut = threshold(&values[slots.clone()], least + mass, mass);

                for t in slots {
                    if values[t] < cut {
                        let amount = (cut - values[t]) * load / mass;
                        gradient[t + job.duration] += amount;
                        gradient[t] -= amount;
                    }
                }
            }

            for t in 1..=end {
                let mut j = t;
                let mut v = y[t] + gradient[t] * (scale * mass);

                while j > 1 && level[j - 1] > v {
                    let left = begin[j - 1];
                    v = ((t + 1 - j) as f64 * v + (j - left) as f64 * level[j - 1])
                        / (t + 1 - left) as f64;

                    j = left;
                }
                begin[t] = j;
                level[t] = v;
            }

            let momentum = f64::from(round - 1) / f64::from(round + 2);
            let mut t = end;

            while t > 0 {
                let v = level[t].clamp(0., cap);
                let first = begin[t];

                while t >= first {
                    y[t] = v + momentum * (v - previous[t]);
                    previous[t] = v;
                    t -= 1;
                }
            }
            if value > record {
                record = value;

                for t in 1..=n {
                    best[t] =
                        ((previous[t] * f64::from(precision)).round() as i32).max(best[t - 1]);
                }
            }
        }

        mass *= 0.45;
    }
    Some(best)
}
