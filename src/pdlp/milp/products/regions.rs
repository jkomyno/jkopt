//! With two budgets, minimize over both the factor difference
//! and the loss threshold. For fixed switches each affine piece reaches
//! its minimum where two loss lines or box boundaries meet. The same
//! finite set of vertices works for every assignment.

use super::{Incumbent, Model, Problem};
use crate::pdlp::rounding::rounded_pairs;

#[derive(Clone, Copy, Default)]
struct Line {
    intercept: f64,
    slope: f64,
}

impl Line {
    // Let d be the nonnegative difference on this side of u = v.
    // Replacing the common part by its cheaper endpoint for each term
    // independently can only lower the objective.
    fn lower(axis: usize, h: f64, offset: f64, jump: f64, a: [f64; 2], b: [f64; 2]) -> Self {
        let rate = rounded_pairs(a.into_iter().chain(b).map(|v| [v, 1.]))
            .next_down()
            .min(0.);
        let intercept =
            rounded_pairs([[offset, 1.], [jump, 1.], [rate, h]].into_iter()).next_down();
        Self {
            intercept,
            slope: (a[axis] + b[axis]).next_down(),
        }
    }

    fn minimum(self, d: [f64; 2]) -> f64 {
        self.slope
            .mul_add(d[usize::from(self.slope < 0.)], self.intercept)
            .next_down()
    }

    // Enclose a crossing of the stored lines, including intersections
    // close to a box face. A zero denominator bound widens the interval.
    fn crossing(self, other: Self, cap: f64) -> Option<[f64; 2]> {
        let (a, b) = if self.slope > other.slope {
            (self, other)
        } else {
            (other, self)
        };

        if a.slope == b.slope || b.intercept <= a.intercept {
            return None;
        }
        let num = b.intercept - a.intercept;
        let den = a.slope - b.slope;
        let lo = (num.next_down() / den.next_up()).next_down().max(0.);
        let hi = (num.next_up() / den.next_down()).next_up().min(cap);
        (lo <= hi).then_some([lo, hi])
    }
}

struct Terms {
    price: Line,
    losses: usize,
}

struct Region {
    common: Line,
    threshold: f64,
    terms: Vec<Terms>,
    lines: Vec<Line>,
    weights: Vec<f64>,
}

impl Region {
    fn new(model: &Model, p: &Problem, axis: usize) -> Self {
        let c = p.objective();
        let h = model.cap[0].min(model.cap[1]);
        let linear = |cols: [Option<usize>; 2], cost: f64| {
            Line::lower(
                axis,
                h,
                cost,
                0.,
                cols.map(|j| j.map_or(0., |j| c[j])),
                [0.; 2],
            )
        };

        // Consecutive pairs of lines also price each switch. The
        // initial zero line is the threshold boundary.
        let n = model.losses.len();
        let mut lines = Vec::with_capacity(2 * n + 1);
        lines.push(Line::default());

        let mut weights = Vec::with_capacity(n);
        let mut terms = Vec::with_capacity(model.switches.len());

        for s in &model.switches {
            for r in model.losses(s) {
                let both = [
                    Line::lower(axis, h, r.offset, 0., r.shared, [0.; 2]),
                    Line::lower(axis, h, r.offset, r.jump, r.shared, r.active),
                ];
                lines.extend(both);
                weights.push(c[r.slack as usize]);
            }
            terms.push(Terms {
                price: linear(s.product, c[s.bit]),
                losses: s.losses.len(),
            });
        }
        Self {
            common: linear(model.shared, p.offset()),
            threshold: c[model.threshold],
            terms,
            lines,
            weights,
        }
    }

    fn price(
        &self,
        d: [f64; 2],
        line: Line,
        cutoff: f64,
        costs: &mut Vec<[f64; 2]>,
        minimize: &mut impl FnMut(&[[f64; 2]]) -> (f64, u128),
    ) -> Option<(f64, u128)> {
        let high = line
            .slope
            .mul_add(d[usize::from(line.slope >= 0.)], line.intercept)
            .next_up();

        if high < 0. {
            return None;
        }

        let low = line.minimum(d).max(0.);

        costs.clear();

        let mut free = 0.;

        let mut pairs = self.lines[1..].as_chunks::<2>().0.iter().zip(&self.weights);

        for t in &self.terms {
            let mut price = [0., t.price.minimum(d)];

            for (&pair, &weight) in pairs.by_ref().take(t.losses) {
                for (value, l) in price.iter_mut().zip(pair) {
                    let excess = (l.minimum(d) - high).next_down().max(0.);
                    *value = weight.mul_add(excess, *value).next_down();
                }
            }

            free = (free + price[0].min(price[1])).next_down();
            costs.push(price);
        }

        let fixed = self
            .threshold
            .mul_add(low, self.common.minimum(d))
            .next_down();

        // A switch can only become more expensive when the two
        // budgets are enforced. Skip the constrained assignment if
        // this vertex cannot lower the bound even with free choices.
        if (fixed + free).next_down() >= cutoff {
            return None;
        }

        let (cost, mask) = minimize(costs);
        Some(((fixed + cost).next_down(), mask))
    }
}

pub(super) fn trial(
    model: &Model,
    p: &Problem,
    ids: &[usize],
    mut minimize: impl FnMut(&[[f64; 2]]) -> (f64, u128),
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
) -> Option<(Incumbent, Option<f64>)> {
    let mut lower = f64::INFINITY;
    let mut best = None::<Incumbent>;
    let mut costs = Vec::with_capacity(ids.len());

    for axis in 0..2 {
        let cap = model.cap[axis];

        if cap == 0. {
            continue;
        }

        let region = Region::new(model, p, axis);

        for (i, &line) in region.lines.iter().enumerate() {
            if stop() {
                return Some((best?, None));
            }

            let crossings = region.lines[..i]
                .iter()
                .filter_map(|&l| line.crossing(l, cap));

            for d in [[0.; 2], [cap; 2]].into_iter().chain(crossings) {
                let Some((cost, mask)) = region.price(
                    d,
                    line,
                    if best.is_some() { lower } else { f64::INFINITY },
                    &mut costs,
                    &mut minimize,
                ) else {
                    continue;
                };

                if cost >= lower && best.is_some() {
                    continue;
                }
                if stop() {
                    return Some((best?, None));
                }

                lower = lower.min(cost);
                let mut point = [0.; 2];
                point[axis] = d[0].midpoint(d[1]);

                if let Some(pt) = model.point(p, ids, mask, point)
                    && best.as_ref().is_none_or(|old| pt.objective < old.objective)
                {
                    if best.is_none() {
                        found();
                    }
                    best = Some(pt);
                }
            }
        }
    }

    Some((best?, lower.is_finite().then_some(lower)))
}

#[cfg(test)]
mod tests {
    use super::Line;

    #[test]
    fn outward_crossings_enclose_ties_and_subnormal_slopes() {
        for (rise, intercept, actual) in [
            (3., 5., 5. / 3.),
            (f64::from_bits(1), f64::from_bits(1), 1.),
            (f64::MIN_POSITIVE, f64::MIN_POSITIVE, 1.),
        ] {
            let a = Line {
                intercept: 0.,
                slope: rise,
            };

            let b = Line {
                intercept,
                slope: 0.,
            };
            let interval = a.crossing(b, 2.).unwrap();
            assert!(interval[0] <= actual && interval[1] >= actual);
            assert_eq!(Some(interval), b.crossing(a, 2.));
            assert!(a.crossing(a, 2.).is_none());
        }
    }
}
