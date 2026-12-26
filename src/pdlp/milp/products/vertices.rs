//! For fixed switches each piece of the objective is affine in
//! (u, v, t). At some optimum three independent planes meet. They
//! are box sides, t = 0, or thresholds t equal to a loss. The
//! union of these planes covers every possible assignment.

use super::{Budget, Incumbent, Model, Problem};
use crate::scalar::products::{product_sum_sign, rounded_dot};
use std::cmp::Ordering;

#[derive(Clone, Copy, Default)]
struct Plane {
    slope: [f64; 2],
    intercept: f64,
}

type Rectangle = [[f64; 2]; 2];

impl Plane {
    fn at(self, bounds: Rectangle, high: bool) -> f64 {
        let mut value = self.intercept;

        for (pair, rate) in bounds.into_iter().zip(self.slope) {
            let y = rate.mul_add(pair[usize::from((rate >= 0.) == high)], value);
            value = if high { y.next_up() } else { y.next_down() };
        }
        value
    }

    fn row(self) -> [f64; 4] {
        [self.slope[0], self.slope[1], -1., -self.intercept]
    }
}

fn determinant(rows: [[f64; 4]; 3], [i, j, k]: [usize; 3]) -> [[f64; 3]; 6] {
    let [a, b, c] = rows;
    [
        [a[i], b[j], c[k]],
        [a[j], b[k], c[i]],
        [a[k], b[i], c[j]],
        [-a[k], b[j], c[i]],
        [-a[i], b[k], c[j]],
        [-a[j], b[i], c[k]],
    ]
}

// Avoid creating a spurious near-parallel plane when the two
// coefficients cancel. TwoSum recovers the rounding error exactly.
fn add(a: f64, b: f64) -> f64 {
    let s = a + b;
    let t = s - a;

    if (a - (s - t)) + (b - t) < 0. {
        s.next_down()
    } else {
        s
    }
}

fn value(terms: [[f64; 3]; 6], integral: bool) -> f64 {
    if integral {
        terms.into_iter().map(|[a, b, c]| a * b * c).sum()
    } else {
        rounded_dot(terms.into_iter())
    }
}

fn meet(rows: [[f64; 4]; 3], cap: [f64; 2], integral: bool) -> Option<Rectangle> {
    let terms = determinant(rows, [0, 1, 2]);
    let den = value(terms, integral);

    if den == 0. && (integral || product_sum_sign(terms.into_iter()) == Ordering::Equal) {
        return None;
    }

    let mut bounds = cap.map(|c| [0., c]);
    let div = den.abs();

    if div.next_down() <= 0. {
        return Some(bounds);
    }
    for (j, cols) in [[3, 1, 2], [0, 3, 2]].into_iter().enumerate() {
        let y = value(determinant(rows, cols), integral) * den.signum();

        if y < 0. {
            return None;
        }
        let lo = (y.next_down() / div.next_up()).next_down().max(0.);
        let hi = (y.next_up() / div.next_down()).next_up().min(cap[j]);

        if lo > hi {
            return None;
        }
        bounds[j] = [lo, hi];
    }
    Some(bounds)
}

impl Budget {
    fn feasible(&self, mask: usize) -> bool {
        (0..2).all(|j| {
            let terms = self
                .columns
                .iter()
                .enumerate()
                .filter(|(i, _)| mask & (1usize << i) != 0)
                .map(|(_, a)| [a[j], 1.])
                .chain([[-self.upper[j], 1.]]);
            product_sum_sign(terms) != Ordering::Greater
        })
    }
}

struct Term {
    cost: Plane,
    losses: Vec<([Plane; 2], f64)>,
}

fn price(
    slots: &[Term],
    bounds: Rectangle,
    high: f64,
    base: f64,
    masks: &[usize],
    sums: &mut [f64],
) -> (f64, usize) {
    sums[0] = base;

    for (i, s) in slots.iter().enumerate() {
        let mut costs = [0., s.cost.at(bounds, false)];

        for &(losses, w) in &s.losses {
            for (p, l) in costs.iter_mut().zip(losses) {
                let excess = (l.at(bounds, false) - high).next_down().max(0.);
                *p = w.mul_add(excess, *p).next_down();
            }
        }

        let bit = 1 << i;

        for m in 0..bit {
            sums[m + bit] = (sums[m] + costs[1]).next_down();
            sums[m] = (sums[m] + costs[0]).next_down();
        }
    }

    masks.iter().fold((f64::INFINITY, 0), |best, &m| {
        if sums[m] < best.0 { (sums[m], m) } else { best }
    })
}

pub(super) fn trial(
    model: &Model,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
    found: &mut impl FnMut(),
) -> Option<(Incumbent, Option<f64>)> {
    let c = p.objective();
    let linear = |cols: [Option<usize>; 2], intercept| Plane {
        slope: cols.map(|j| j.map_or(0., |idx| c[idx])),
        intercept,
    };
    let fixed = linear(model.shared, p.offset());

    let mut rows = vec![
        [1., 0., 0., 0.],
        [1., 0., 0., model.cap[0]],
        [0., 1., 0., 0.],
        [0., 1., 0., model.cap[1]],
    ];

    let mut lines = vec![Plane::default()];
    let mut slots = Vec::new();

    for s in &model.switches {
        let mut losses = Vec::new();

        for r in &s.losses {
            // The factors are nonnegative. Rounding each coefficient
            // downward gives a single lower plane valid on the box.
            let both = [
                Plane {
                    slope: r.shared,
                    intercept: r.offset,
                },
                Plane {
                    slope: std::array::from_fn(|j| add(r.shared[j], r.active[j])),
                    intercept: add(r.offset, r.jump),
                },
            ];
            lines.extend(both);
            losses.push((both, c[r.slack]));
        }

        slots.push(Term {
            cost: linear(s.product, c[s.bit]),
            losses,
        });
    }

    // A six-term determinant of these integers fits within 52 bits.
    let integral = rows
        .iter()
        .flatten()
        .copied()
        .chain(lines.iter().flat_map(|l| l.row()))
        .all(|x| x.fract() == 0. && x.abs() <= 65536.);

    let total = 1usize << ids.len();
    let masks: Vec<_> = (0..total).filter(|&m| model.budget.feasible(m)).collect();

    if masks.is_empty() {
        return None;
    }

    let mut sums = vec![0.; total];
    let mut lower = f64::INFINITY;
    let mut best = None::<Incumbent>;

    for line in lines {
        let k = line.row();

        for (j, &b) in rows.iter().enumerate() {
            if stop() {
                return Some((best?, None));
            }

            for &a in &rows[..j] {
                let Some(bounds) = meet([a, b, k], model.cap, integral) else {
                    continue;
                };
                let high = line.at(bounds, true);

                if high < 0. {
                    continue;
                }

                let low = line.at(bounds, false).max(0.);
                let base = c[model.threshold]
                    .mul_add(low, fixed.at(bounds, false))
                    .next_down();
                let (value, mask) = price(&slots, bounds, high, base, &masks, &mut sums);

                if value >= lower && best.is_some() {
                    continue;
                }
                if stop() {
                    return Some((best?, None));
                }

                lower = lower.min(value);

                if let Some(pt) =
                    model.point(p, ids, mask as u128, bounds.map(|[a, b]| a.midpoint(b)))
                    && best.as_ref().is_none_or(|old| pt.objective < old.objective)
                {
                    if best.is_none() {
                        found();
                    }
                    best = Some(pt);
                }
            }
        }
        rows.push(k);
    }

    Some((best?, lower.is_finite().then_some(lower)))
}

#[cfg(test)]
mod tests {
    use super::{add, meet};

    #[test]
    fn exact_coefficients_stay_exact_and_lost_negative_terms_round_down() {
        let tiny = f64::from_bits(1);
        assert_eq!(add(4., -4.), 0.);
        assert_eq!(add(1., -tiny), 1f64.next_down());
        assert_eq!(add(-tiny, 1.), 1f64.next_down());
        assert_eq!(add(1., tiny), 1.);
    }

    #[test]
    fn vertex_of_three_losses_is_enclosed_in_both_paths() {
        for integral in [false, true] {
            let vertex = meet(
                [[3., 0., -1., 0.], [0., 3., -1., 0.], [-1., -1., -1., -3.]],
                [2.; 2],
                integral,
            )
            .unwrap();

            for [lo, hi] in vertex {
                assert!(lo < 0.6 && 0.6 < hi && hi - lo < 1e-14);
            }
        }
    }

    #[test]
    fn do_not_drop_a_unique_vertex_when_its_determinant_underflows() {
        let a = [f64::MIN_POSITIVE, 0., 0., 0.];
        let b = [0., f64::MIN_POSITIVE, 0., 0.];
        let c = [0., 0., -1., 0.];
        assert_eq!(meet([a, a, c], [1., 2.], false), None);
        assert_eq!(meet([a, b, c], [1., 2.], false), Some([[0., 1.], [0., 2.]]));
    }
}
