//! Charge the line a nonnegative toll per unit of capacity, including
//! setup time. Drop the production and storage limits, and subtract the
//! toll on the entire capacity. Each relaxed path now prices independently.
//!
//! For fixed open orders every demand can use the cheapest earlier source,
//! including its cumulative holding charge. The ranking of two sources
//! stays the same on all subsequent dates. With consistent tie breaking,
//! positive orders therefore supply consecutive blocks of demand. Unused
//! orders can be closed. This gives a shortest path even with zero demands
//! and varying production prices.

pub(super) mod columns;

use super::{Lot, Model, PERIODS};

pub(super) const SCALE: i64 = 4096;
const MAX_TOLL: i64 = 65535 * SCALE;

// All arithmetic is integral. Even a plan paying the maximum setup and
// carrying every unit through all 64 periods costs less than 2^52 scaled
// units per product, including tolls. Products share at most 64 capacities.
// Use i128 just for the cross products of cost and quantity differences.
#[derive(Clone, Copy, Default)]
struct Line {
    cost: i64,
    load: i64,
}

impl Line {
    fn at(self, toll: i64) -> i64 {
        self.cost + self.load * toll
    }
}

// One order at t covers [t, u). An empty block can be skipped for free.
fn orders(path: &[Lot], t: usize, mut visit: impl FnMut(usize, Line)) {
    let source = &path[t];
    let [_, _, fee, unit, _, _] = source.stage.data;
    let mut delivered = i64::from(unit);
    let mut quantity = 0;
    let mut cost = 0;

    for (i, step) in path.iter().enumerate().skip(t) {
        let [d, _, _, _, hold, _] = step.stage.data;
        quantity += i64::from(d);
        cost += delivered * i64::from(d);
        delivered += i64::from(hold);
        let line = if quantity > 0 {
            Line {
                cost: (cost + i64::from(fee)) * SCALE,
                load: quantity + i64::from(source.time),
            }
        } else {
            Line::default()
        };
        visit(i + 1, line);
    }
}

// Loads arrive in increasing order. Discard lines that cannot minimize
// cost at any nonnegative toll.
fn insert(hull: &mut [Line], mut len: usize, line: Line) -> usize {
    if len > 0 && hull[len - 1].cost <= line.cost {
        return len;
    }
    if len > 0 && hull[len - 1].load == line.load {
        len -= 1;
    }
    while len >= 2 {
        let a = hull[len - 2];
        let b = hull[len - 1];

        if i128::from(a.cost - b.cost) * i128::from(line.load - b.load)
            > i128::from(b.cost - line.cost) * i128::from(b.load - a.load)
        {
            break;
        }

        len -= 1;
    }
    hull[len] = line;
    len + 1
}

// On the integer toll grid a crossing at v/w removes w units of slope.
// Split that drop between floor(v/w) and its successor so every finite
// difference of the envelope stays exact.
fn drops(hull: &[Line], changes: &mut Vec<(i64, i64)>) {
    for pair in hull.windows(2) {
        let v = pair[0].cost - pair[1].cost;
        let w = pair[1].load - pair[0].load;
        let whole = v / w;
        let rest = v % w;

        if whole > 0 {
            changes.push((whole, w - rest));
        }
        if rest > 0 {
            changes.push((whole + 1, rest));
        }
    }
}

fn choose(changes: &mut [(i64, i64)], mut room: i64) -> i64 {
    if room < 0 {
        return MAX_TOLL;
    }

    changes.sort_unstable_by_key(|&(toll, _)| -toll);

    for &(toll, weight) in changes.iter() {
        room -= weight;

        if room < 0 {
            return toll.min(MAX_TOLL);
        }
    }
    0
}

struct Sweep {
    rows: Vec<i64>,
    changes: Vec<(i64, i64)>,
}

impl Sweep {
    // At period t all starts before t already have their new tolls. A
    // path using t ends that order at u. A path skipping t crosses the
    // date on a previous order ending at some u > t. Both can therefore
    // reuse the old suffix distances from u onward.
    fn update(&mut self, model: &Model, tolls: &mut [i64]) -> i64 {
        let n = tolls.len();

        let half = self.rows.len() / 2;
        let (lefts, rights) = self.rows.split_at_mut(half);
        lefts.fill(i64::MAX);

        for (j, path) in model.lots.chunks_exact(n).enumerate() {
            let at = j * (n + 1);
            let right = &mut rights[at..=at + n];
            lefts[at] = 0;

            for t in (0..n).rev() {
                let mut best = i64::MAX;
                orders(path, t, |u, line| {
                    best = best.min(line.at(tolls[t]) + right[u]);
                });
                right[t] = best;
            }
        }

        let mut total = 0;

        for (t, toll) in tolls.iter_mut().enumerate() {
            self.changes.clear();

            let mut room = i64::from(model.capacity[t]);

            for (j, path) in model.lots.chunks_exact(n).enumerate() {
                let at = j * (n + 1);
                let left = &lefts[at..=at + n];
                let right = &rights[at..=at + n];
                let mut hull = [Line::default(); PERIODS + 1];
                let mut len = 0;

                if t > 0 {
                    hull[0].cost = (t + 1..=n).map(|u| left[u] + right[u]).min().unwrap();
                    len = 1;
                }

                orders(path, t, |u, mut line| {
                    line.cost += left[t] + right[u];
                    len = insert(&mut hull, len, line);
                });
                room -= hull[0].load;
                drops(&hull[..len], &mut self.changes);
            }

            *toll = choose(&mut self.changes, room);
            total -= *toll * i64::from(model.capacity[t]);

            for (j, path) in model.lots.chunks_exact(n).enumerate() {
                let at = j * (n + 1);
                let left = &mut lefts[at..=at + n];
                orders(path, t, |u, line| {
                    left[u] = left[u].min(left[t] + line.at(*toll));
                });
            }
        }

        // Only distances recomputed at the selected tolls enter the bound.
        total + lefts.chunks_exact(n + 1).map(|row| row[n]).sum::<i64>()
    }
}

pub(super) fn lower(model: &Model, tolls: &mut [i64], stop: &impl Fn() -> bool) -> i64 {
    let n = model.capacity.len();
    let m = model.lots.len() / n;
    let mut pass = Sweep {
        rows: vec![0; 2 * m * (n + 1)],
        changes: Vec::with_capacity(m * 8),
    };

    let mut best = 0;

    for _ in 0..4 {
        if stop() {
            break;
        }

        let value = pass.update(model, tolls);

        if value <= best {
            break;
        }
        best = value;
    }
    // Fixed switches leave a network with integral data and charges.
    (best + SCALE - 1) / SCALE
}
