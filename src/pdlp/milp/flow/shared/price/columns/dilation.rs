//! Search simultaneously for nonnegative capacity prices.
//!
//! The change in dated loads supplies the direction used in
//! [Shor's R-algorithm](https://cs.nyu.edu/~overton/papers/pdffiles/shor.pdf).
//! The step length and projection are heuristics. The integer path
//! costs and checked plan alone decide whether to close the gap.

use super::super::{MAX_TOLL, rounded};
use super::ties::{self, Outcome};
use super::{Column, Model, PERIODS, PRODUCTS, SCALE, dot, priced};

// Store only the lower triangle. P starts at r² I. Keep P times
// the last slope so each new price vector needs one matrix product.
struct Metric {
    lower: [f64; PERIODS * (PERIODS + 1) / 2],
    last: [f64; PERIODS],
    direction: [f64; PERIODS],
}

fn start(t: usize) -> usize {
    t * (t + 1) / 2
}

impl Metric {
    fn new(n: usize, radius: f64) -> Self {
        let mut lower = [0.; PERIODS * (PERIODS + 1) / 2];

        for t in 0..n {
            lower[start(t) + t] = radius * radius;
        }
        Self {
            lower,
            last: [0.; PERIODS],
            direction: [0.; PERIODS],
        }
    }

    fn advance(&mut self, g: &[f64], initial: bool) -> f64 {
        let mut next = [0.; PERIODS];

        for (t, &weight) in g.iter().enumerate() {
            let row = &self.lower[start(t)..][..=t];
            let mut value = next[t];

            for j in 0..t {
                value += row[j] * g[j];
                next[j] += row[j] * weight;
            }
            next[t] = value + row[t] * weight;
        }

        let n = g.len();

        if !initial {
            // Let d be the change in slope and v = P d. With
            // P = B Bᵀ, halving the scale along Bᵀd subtracts
            // 3 v vᵀ / (4 dᵀv) from P. Apply the same update
            // directly to P g before moving the prices.
            let mut v = [0.; PERIODS];
            let mut width = 0.;

            for t in 0..n {
                v[t] = next[t] - self.direction[t];
                width += v[t] * (g[t] - self.last[t]);
            }
            if width > 1e-12 {
                let scale = 0.75 / width;
                let shift = dot(&v[..n], g);

                for t in 0..n {
                    let u = scale * v[t];
                    next[t] -= u * shift;
                    let row = &mut self.lower[start(t)..][..=t];

                    for j in 0..=t {
                        row[j] -= u * v[j];
                    }
                }
            }
        }
        self.last[..n].copy_from_slice(g);
        self.direction[..n].copy_from_slice(&next[..n]);

        dot(g, &next[..n])
    }
}

// For fixed orders, load less capacity is the slope of their
// adjusted cost. At the cheapest orders it is a supergradient of
// the lower bound. Orders on one date can displace several others.
fn evaluate(model: &Model, tolls: &[i64], amounts: &mut [u32], slope: &mut [f64]) -> i64 {
    let n = tolls.len();
    let mut value = 0;

    for (t, &capacity) in model.capacity.iter().enumerate() {
        value -= tolls[t] * i64::from(capacity);
        slope[t] = -f64::from(capacity);
    }
    for (index, path) in model.lots.chunks_exact(n).enumerate() {
        let (cost, mask) = priced(path, tolls, SCALE);
        value += cost;
        let order = &mut amounts[index * n..][..n];
        Column { index, mask }.quantities(model, order);

        for (t, &q) in order.iter().enumerate() {
            if q > 0 {
                slope[t] += f64::from(q + path[t].time);
            }
        }
    }
    value
}

pub(in super::super::super) fn support(
    model: &Model,
    seed: &[i64],
    best: &mut i64,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    let n = model.capacity.len();
    let mut tolls = [0; PERIODS];
    let mut center = [0.; PERIODS];
    let mut amounts = [0; PERIODS * PRODUCTS];
    let amounts = &mut amounts[..model.lots.len()];
    let mut slope = [0.; PERIODS];
    let slope = &mut slope[..n];

    // Match the price scale of the model, including the cost of
    // shifting one unit of production to the preceding period.
    let rates = model
        .lots
        .iter()
        .map(|lot| lot.stage.data[3] + lot.stage.data[4])
        .max()
        .unwrap_or(0)
        .max(1);

    let radius = seed
        .iter()
        .copied()
        .max()
        .unwrap_or_default()
        .max(i64::from(rates) * SCALE) as f64;
    let mut metric = Metric::new(n, radius);
    let mut step = 1.0_f64;
    let mut previous = None;
    let mut streak = 0;

    // A closed date pays no capacity charge, so increasing its
    // price can only strengthen the lower bound. Keep it at the
    // ceiling and size the step by the remaining dates. Limit
    // damping on long schedules where few dates move together.
    let mut active = 0usize;

    for t in 0..n {
        center[t] = if model.capacity[t] == 0 {
            MAX_TOLL as f64
        } else {
            active += 1;
            seed[t] as f64
        };
    }
    let damping = (1 + active.min(16)) as f64;

    let mut high = i64::MIN;
    let mut saved = [0; PERIODS];
    let rounds = if n <= 24 { 96 } else { 160 };

    for round in 0..rounds {
        if stop() {
            return false;
        }

        for t in 0..n {
            tolls[t] = (center[t].round() as i64).clamp(0, MAX_TOLL);
        }
        let value = evaluate(model, &tolls[..n], amounts, slope);
        // A plan at a nearby, slightly worse set of prices may
        // attain the strongest integer bound already known.
        *best = (*best).max(value);
        let target = rounded(*best);

        if slope.iter().all(|&d| d <= 0.) && model.accept(amounts, target..=target, x).is_some() {
            return true;
        }

        let improved = value > high;

        if improved {
            high = value;
            saved[..n].copy_from_slice(&tolls[..n]);
        }
        let gap = target * SCALE - high;

        // Exact ties can settle a full line immediately. Otherwise
        // try the best prices partway through and once at the end.
        if improved && gap == 0 || round == 47 && gap > 0 {
            match ties::balance(
                model,
                &saved[..n],
                amounts,
                (target, gap),
                x,
                stop,
                if gap == 0 { 1 << 16 } else { 1 << 12 },
            ) {
                Outcome::Found => return true,
                Outcome::Interrupted => return false,
                Outcome::Miss => {}
            }
        }

        if let Some(old) = previous {
            if value > old {
                streak += 1;

                if streak == 2 {
                    step = (step * 1.125).min(16.);
                    streak = 0;
                }
            } else {
                step *= 8. / 9.;
                streak = 0;
            }
        }

        for t in 0..n {
            if model.capacity[t] == 0 {
                slope[t] = 0.;
            } else if tolls[t] == 0 {
                slope[t] = slope[t].max(0.);
            }
        }
        let norm = metric.advance(slope, previous.is_none());

        if norm <= 1e-16 || !norm.is_finite() {
            break;
        }
        let stride = step / damping / norm.sqrt();

        for t in 0..n {
            center[t] = (center[t] + stride * metric.direction[t]).max(0.);
        }

        previous = Some(value);
    }

    let target = rounded(*best);
    let gap = target * SCALE - high;
    gap > 0
        && ties::balance(model, &saved[..n], amounts, (target, gap), x, stop, 1 << 16)
            == Outcome::Found
}
