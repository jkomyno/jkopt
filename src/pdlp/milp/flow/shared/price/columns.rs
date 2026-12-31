//! Price all products together when individual inventory searches leave
//! a gap. Relax each product to a convex combination of order schedules.
//! A schedule column has a one in its product row and a load in each
//! period row. Only the current basis is stored. The other columns are
//! implicit shortest paths, including when a price change alters the
//! cheapest source of a demand.
//!
//! Dual simplex proposes nonnegative tolls and a schedule. Its floating
//! point decisions need no accuracy assumption. Recompute the bound by
//! integer pricing from scratch, and accept a point only after checking
//! every production, inventory and line constraint.

use super::super::{LIMIT, PRODUCTS};
use super::{Line, Lot, Model, PERIODS, SCALE, orders};
use crate::pdlp::milp::flow::intervals::crossing;

mod dilation;
mod ties;

pub(in super::super) use dilation::support;

const ROWS: usize = PERIODS + PRODUCTS;

// The basic price sweep uses coarser tolls. For a supporting price
// close to an intersection, a coarser rounding error multiplied by
// the line capacity can exceed a whole cost unit. Per product there
// are at most 65535 units and 64 setups of at most 65535 time each.
// Shipping and holding together cost at most 64*65535^2. Tolls
// cost at most 65*65535^2. Including 64 fees of up to 2^23, their
// sum is below 2^40 before scaling, so a scaled path fits in i64.
// Sum products and subtract capacity charges in i128.
const FINE: i64 = 1 << 23;

fn cheapest<T>(path: &[Lot], price: impl Fn(usize, Line) -> T) -> (T, u64)
where
    T: Copy + Default + PartialOrd + std::ops::Add<Output = T>,
{
    let mut tail = [(T::default(), 0); PERIODS + 1];

    for t in (0..path.len()).rev() {
        orders(path, t, |e, a| {
            let v = price(t, a) + tail[e].0;

            if e == t + 1 || v < tail[t].0 {
                let setup = if a.load == 0 { 0 } else { 1u64 << t };
                tail[t] = (v, tail[e].1 | setup);
            }
        });
    }

    tail[0]
}

// The same adjusted suffix envelope as intervals::price, using
// wider price breakpoints and carrying each choice of setup bits.
#[derive(Clone, Copy, Default)]
struct Suffix {
    cost: u64,
    demand: u32,
    from: u64,
    mask: u64,
}

// With H[t] the holding charges from t onwards, add H[t] to
// each unit demanded at t. An order then pays just today's unit
// price plus H[t] and its toll on every unit, wherever it goes.
// An empty period can skip its setup. At a tie keep the earliest
// end of the demand block, matching the explicit path scan.
// The adjustment adds at most 64*65535² to the unscaled bound
// above. The total is still below 2^40 and fits at scale FINE.
pub(super) fn suffixes(
    path: &[Lot],
    p: &[i64],
    scale: i64,
    mut visit: impl FnMut(usize, i64),
) -> (i64, u64) {
    let mut hull = [Suffix::default(); PERIODS];
    let mut len = 1;
    let mut tail = Suffix::default();
    let mut holding = 0;
    let mut offset = 0;
    let scale = scale as u64;

    for t in (0..path.len()).rev() {
        let [d, _, fee, unit, hold, _] = path[t].stage.data;
        let toll = p[t] as u64;
        holding += u64::from(hold) * scale;
        offset += holding * u64::from(d);
        let price = holding + u64::from(unit) * scale + toll;
        let best = hull[hull[..len].partition_point(|o| o.from <= price) - 1];
        tail.demand += d;
        let qty = tail.demand - best.demand;
        let cost = best.cost
            + price * u64::from(qty)
            + u64::from(fee) * scale
            + toll * u64::from(path[t].time);

        if d > 0 || cost < tail.cost {
            tail.cost = cost;
            tail.mask = best.mask | (1u64 << t);
        }
        visit(t, (tail.cost - offset) as i64);

        if t == 0 {
            break;
        }

        if let Some((pos, from)) = crossing(len, tail.demand, tail.cost, |i| {
            let slot = hull[i];
            (slot.demand, slot.cost, slot.from)
        }) {
            tail.from = from;
            hull[pos] = tail;
            len = pos + 1;
        }
    }

    ((tail.cost - offset) as i64, tail.mask)
}

fn priced(path: &[Lot], tolls: &[i64], scale: i64) -> (i64, u64) {
    if path.len() <= 24 {
        // A direct scan saves divisions on short paths.
        cheapest(path, |t, line| {
            line.cost * (scale / SCALE) + tolls[t] * line.load
        })
    } else {
        suffixes(path, tolls, scale, |_, _| {})
    }
}

fn verify(model: &Model, tolls: &[f64]) -> i64 {
    let mut p = [0; PERIODS];
    let mut bound = 0i128;

    for (t, (&v, &k)) in tolls.iter().zip(&model.capacity).enumerate() {
        p[t] = (v.clamp(0., f64::from(LIMIT)) * FINE as f64).round() as i64;
        bound -= i128::from(p[t]) * i128::from(k);
    }

    for path in model.lots.chunks_exact(model.capacity.len()) {
        let (cost, _) = priced(path, &p, FINE);
        bound += i128::from(cost);
    }

    // With switches fixed an integral flow is optimal.
    ((bound + i128::from(FINE - 1)).max(0) / i128::from(FINE)) as i64
}

#[derive(Clone, Copy, Default)]
struct Column {
    // Product indices are followed by one slack per period.
    index: usize,
    mask: u64,
}

impl Column {
    fn price(path: &[Lot], index: usize, p: &[f64]) -> (f64, Self) {
        let (v, mask) = cheapest(path, |t, a| {
            a.cost as f64 / SCALE as f64 + p[t] * a.load as f64
        });
        (v, Self { index, mask })
    }

    fn quantities(self, model: &Model, q: &mut [u32]) {
        let mut demand = 0;

        for t in (0..q.len()).rev() {
            demand += model.at(self.index, t).stage.data[0];
            q[t] = if self.mask >> t & 1 != 0 {
                std::mem::take(&mut demand)
            } else {
                0
            };
        }
        debug_assert_eq!(demand, 0);
    }

    fn fill(self, model: &Model, a: &mut [f64]) {
        let n = model.capacity.len();
        let m = a.len() - n;
        a.fill(0.);
        a[self.index] = 1.;

        if self.index < m {
            let mut q = [0; PERIODS];
            self.quantities(model, &mut q[..n]);

            for t in 0..n {
                if q[t] > 0 {
                    a[m + t] = f64::from(q[t] + model.at(self.index, t).time);
                }
            }
        }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Basis {
    inverse: Vec<f64>,
    values: [f64; ROWS],
    ids: [Column; ROWS],
    // Product prices followed by nonnegative line tolls.
    dual: [f64; ROWS],
    products: usize,
    size: usize,
}

impl Basis {
    // At zero toll, take the cheapest schedule of each product and
    // all capacity slacks. The lower left block of the inverse is
    // simply minus the chosen loads. Slacks can start negative.
    fn new(model: &Model) -> Self {
        let n = model.capacity.len();
        let m = model.lots.len() / n;
        let size = m + n;
        let mut s = Self {
            inverse: vec![0.; size * size],
            ids: [Column::default(); ROWS],
            values: [0.; ROWS],
            dual: [0.; ROWS],
            products: m,
            size,
        };

        for i in 0..size {
            s.ids[i].index = i;
            s.inverse[i * size + i] = 1.;
            s.values[i] = if i < m {
                1.
            } else {
                f64::from(model.capacity[i - m])
            };
        }

        let mut a = [0.; ROWS];

        for (j, path) in model.lots.chunks_exact(n).enumerate() {
            let (v, col) = Column::price(path, j, s.tolls());
            s.dual[j] = v;
            col.fill(model, &mut a[..size]);

            for (i, &load) in a[..size].iter().enumerate().skip(m) {
                s.inverse[i * size + j] = -load;
                s.values[i] -= load;
            }

            s.ids[j] = col;
        }
        s
    }

    fn tolls(&self) -> &[f64] {
        &self.dual[self.products..self.size]
    }

    // Choose the steepest gain in the space of line prices.
    fn leaving(&self) -> Option<usize> {
        let mut best = 0.;
        let mut out = None;

        for (i, row) in self.inverse.chunks_exact(self.size).enumerate() {
            if self.values[i] >= -1e-7 {
                continue;
            }
            let d = &row[self.products..];
            let key = self.values[i] / dot(d, d).sqrt().max(1e-20);

            if key < best {
                best = key;
                out = Some(i);
            }
        }
        out
    }

    // Along inverse row d, each reduced cost has slope d*a. Start
    // at a slack breakpoint or the price ceiling. An order path
    // violating dual feasibility there exposes a tighter ratio.
    // Reprice at that intersection until no path cuts off the step.
    fn entering(
        &self,
        model: &Model,
        out: usize,
        spend: &mut impl FnMut() -> bool,
    ) -> Option<(Column, f64)> {
        let m = self.products;
        let r = self.size;
        let d = &self.inverse[out * r..][..r];
        let mut step = f64::INFINITY;
        let mut first = None;

        for (i, &change) in d.iter().enumerate().skip(m) {
            if change < -1e-10 {
                let ratio = -self.dual[i] / change;

                if ratio < step {
                    step = ratio.max(0.);
                    first = Some(Column { index: i, mask: 0 });
                }
            } else if change > 1e-10 {
                let cap = (f64::from(LIMIT) - self.dual[i]) / change;

                if cap < step {
                    step = cap;
                    first = None;
                }
            }
        }

        let increasing = d[m..].iter().all(|&x| x >= 0.);
        // All reduced costs are affine in the step. A product feasible
        // both at zero and at a trial step stays feasible when another
        // product shortens that step. Reprice only the violations.
        let mut cleared = [false; PRODUCTS];
        let mut a = [0.; ROWS];
        let mut trial = [0.; PERIODS];

        while step > 1e-13 && step.is_finite() {
            if !spend() {
                return None;
            }

            for t in m..r {
                trial[t - m] = self.dual[t] + step * d[t];
            }

            let current = step;

            for (j, path) in model.lots.chunks_exact(r - m).enumerate() {
                if cleared[j] || (increasing && d[j] >= 0.) {
                    continue;
                }
                let (value, col) = Column::price(path, j, &trial[..r - m]);
                let gap = self.dual[j] - current * d[j] - value;

                if gap <= 1e-7 {
                    cleared[j] = true;
                    continue;
                }

                col.fill(model, &mut a[..r]);
                let slope = dot(d, &a);

                if slope < -1e-10 {
                    let limit = (current + gap / slope).max(0.);

                    if limit < step {
                        step = limit;
                        first = Some(col);
                    }
                }
            }
            if step == current {
                break;
            }
        }

        first.map(|col| (col, step))
    }

    fn pivot(&mut self, model: &Model, out: usize, col: Column, step: f64) -> Option<()> {
        let r = self.size;
        let mut a = [0.; ROWS];
        col.fill(model, &mut a[..r]);
        let row = &self.inverse[out * r..][..r];
        let denom = dot(row, &a);

        if denom >= -1e-10 || !denom.is_finite() {
            return None;
        }
        self.values[out] /= denom;
        let mut direction = [0.; ROWS];

        for i in 0..r {
            self.dual[i] += if i < self.products { -step } else { step } * row[i];
            direction[i] = row[i] / denom;
        }
        for (i, other) in self.inverse.chunks_exact_mut(r).enumerate() {
            if i == out {
                other.copy_from_slice(&direction[..r]);
                continue;
            }
            let factor = dot(other, &a);

            if factor != 0. {
                self.values[i] -= factor * self.values[out];

                for j in 0..r {
                    other[j] -= factor * direction[j];
                }
            }
        }
        self.ids[out] = col;
        Some(())
    }

    fn propose(&self, model: &Model, upper: i64, x: &mut [f64]) -> Option<i64> {
        let n = self.size - self.products;
        let mut orders = [0u32; PERIODS * PRODUCTS];
        let mut weights = [0.; PRODUCTS];

        for i in 0..self.size {
            let col = self.ids[i];
            let j = col.index;

            if j < self.products && self.values[i] > weights[j] {
                col.quantities(model, &mut orders[j * n..][..n]);
                weights[j] = self.values[i];
            }
        }
        model.accept(&orders[..model.lots.len()], ..upper, x)
    }
}

pub(in super::super) fn improve(
    model: &Model,
    lower: &mut i64,
    ceiling: Option<i64>,
    x: &mut [f64],
    mut spend: impl FnMut() -> bool,
) -> Option<i64> {
    let mut basis = Basis::new(model);

    while let Some(row) = basis.leaving() {
        let Some((col, step)) = basis.entering(model, row, &mut spend) else {
            break;
        };

        if !spend() || basis.pivot(model, row, col, step).is_none() {
            break;
        }
    }

    *lower = (*lower).max(verify(model, basis.tolls()));
    basis.propose(model, ceiling.unwrap_or(i64::MAX), x)
}

#[cfg(test)]
mod tests;
