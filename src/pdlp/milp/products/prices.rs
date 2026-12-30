//! Price up to two binary constraints. All prices are nonnegative.
//! Only the final price vector enters the lower bound calculation.

use super::{Budget, MAX_SWITCHES};
use crate::pdlp::rounding::rounded_pairs;

fn lagrange(c: [f64; 2], mu: [f64; 2]) -> f64 {
    c[0] * mu[0] + c[1] * mu[1]
}

impl Budget {
    // The dual function is concave and piecewise linear. Its vertices
    // are intersections of the axes and switches with zero reduced cost.
    fn prices(&self, cost: &[[f64; 2]], stop: &impl Fn() -> bool) -> Option<[f64; 2]> {
        let mut terms = [(0., [0.; 2]); MAX_SWITCHES];
        let terms = terms.get_mut(..cost.len())?;

        for (term, (z, &b)) in terms.iter_mut().zip(cost.iter().zip(&self.columns)) {
            *term = (z[1] - z[0], b);
        }

        let mut best = f64::NEG_INFINITY;
        let mut prices = [0.; 2];
        // A mask minimizing the Lagrangian at one price gives an
        // affine upper estimate at every other price. Screen new
        // proposals against the four most recent masks. Rounding
        // here only affects the price we try. The bound is computed
        // separately below from that nonnegative price.
        let mut planes = [(f64::INFINITY, [0.; 2]); 4];
        let mut slot = 0;
        let mut try_price = |mu: [f64; 2]| {
            if !mu.iter().all(|v| (0. ..=1e80).contains(v))
                || planes
                    .iter()
                    .any(|&(base, slope)| base + lagrange(slope, mu) < best)
            {
                return;
            }

            let mut value = -lagrange(self.upper, mu);
            let mut slope = self.upper.map(|b| -b);
            let mut base = 0.;

            for &(delta, b) in terms.iter() {
                let v = delta + lagrange(b, mu);

                if v < 0. {
                    value += v;
                    base += delta;
                    slope[0] += b[0];
                    slope[1] += b[1];
                }
            }
            planes[slot] = (base, slope);
            slot = (slot + 1) % planes.len();

            if value > best {
                best = value;
                prices = mu;
            }
        };
        try_price([0.; 2]);

        for (i, &(ci, [a, b])) in terms.iter().enumerate() {
            if i.is_multiple_of(16) && stop() {
                return None;
            }

            if a != 0. {
                try_price([-ci / a, 0.]);
            }

            if b != 0. {
                try_price([0., -ci / b]);
            }
            for &(cj, [d, e]) in &terms[..i] {
                let det = a * e - b * d;

                if det != 0. {
                    try_price([(b * cj - e * ci) / det, (d * ci - a * cj) / det]);
                }
            }
        }

        Some(prices)
    }

    pub(super) fn minimize(
        &self,
        cost: &[[f64; 2]],
        stop: &impl Fn() -> bool,
    ) -> Option<(f64, Option<u128>)> {
        let mu = self.prices(cost, stop)?;
        let mut floor = rounded_pairs((0..2).map(|i| [-self.upper[i], mu[i]])).next_down();
        let mut base = State {
            mask: 0,
            cost: 0.,
            violation: self.upper.map(|b| -b),
        };

        let mut changes = [Change::default(); MAX_SWITCHES];
        let changes = &mut changes[..cost.len()];

        for (j, (&[off, on], &b)) in cost.iter().zip(&self.columns).enumerate() {
            let yes =
                rounded_pairs([[on, 1.], [b[0], mu[0]], [b[1], mu[1]]].into_iter()).next_down();

            let chosen = yes < off;
            let sign = if chosen { -1. } else { 1. };
            let delta = if chosen { off - on } else { on - off };
            let bit = 1u128 << j;
            floor = (floor + off.min(yes)).next_down();

            if chosen {
                base.add(bit, on, b);
            } else {
                base.cost = (base.cost + off).next_down();
            }

            changes[j] = Change {
                index: j as u8,
                cost: delta.next_down(),
                weight: b.map(|v| v * sign),
                penalty: (yes - off).abs().next_down().max(0.),
            };
        }

        changes.sort_unstable_by(|a, b| a.penalty.total_cmp(&b.penalty));

        // A subset is excluded as infeasible only when its downward-
        // rounded excess is positive. Retain the cheapest unexplored
        // subtree whenever the visit budget runs out.
        let mut best = (f64::INFINITY, None);
        let mut remaining = 4096;
        enumerate(
            &changes[..changes.len().min(7)],
            base,
            floor,
            &mut remaining,
            &mut best,
        );
        let omitted = enumerate(changes, base, floor, &mut remaining, &mut best);
        Some((best.0.min(omitted).max(floor), best.1))
    }
}

#[derive(Clone, Copy, Default)]
struct Change {
    index: u8,
    cost: f64,
    weight: [f64; 2],
    penalty: f64,
}

#[derive(Clone, Copy)]
struct State {
    mask: u128,
    cost: f64,
    violation: [f64; 2],
}

impl State {
    fn add(&mut self, bit: u128, delta: f64, weight: [f64; 2]) {
        self.mask ^= bit;
        self.cost = (self.cost + delta).next_down();

        for (v, w) in self.violation.iter_mut().zip(weight) {
            *v = (*v + w).next_down();
        }
    }
}

fn enumerate(
    changes: &[Change],
    state: State,
    floor: f64,
    remaining: &mut usize,
    best: &mut (f64, Option<u128>),
) -> f64 {
    *remaining -= 1;

    if state.cost < best.0 && state.violation.iter().all(|&v| v <= 0.) {
        *best = (state.cost, Some(state.mask));
    }

    let mut omitted = f64::INFINITY;

    for (i, c) in changes.iter().enumerate() {
        let lower = (floor + c.penalty).next_down();

        if lower >= best.0 {
            break;
        }
        if *remaining == 0 {
            return omitted.min(lower);
        }

        let mut next = state;
        next.add(1u128 << c.index, c.cost, c.weight);
        omitted = omitted.min(enumerate(&changes[i + 1..], next, lower, remaining, best));
    }
    omitted
}
