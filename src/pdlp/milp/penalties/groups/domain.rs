//! Propagate the unpaid requirements and explain a contradiction
//! by the switches whose rows produced the conflicting bounds.
//! Bounds on the original variables hold for every choice of payments.

use super::super::{Pair, Signed, bounds, sum};
use super::{Gate, Problem, bits, rows};
use crate::pdlp::{
    milp::wide_bits,
    rounding::{product, quotient},
};

// Combining two unpaid rows eliminates every coordinate where
// their signs differ. Same-sign coordinates contribute twice.
fn requirements(gates: &[Gate], paid: u128) -> impl Iterator<Item = (u128, Pair, f64)> + '_ {
    let active = gates
        .iter()
        .enumerate()
        .filter(move |&(i, _)| paid & (1 << i) == 0);

    let singles = active.clone().map(|(i, g)| {
        (
            1u128 << i,
            Pair {
                single: g.terms,
                double: Signed::default(),
            },
            g.margin,
        )
    });

    let pairs = active
        .filter(|_| gates.len() <= 32)
        .flat_map(move |(i, g)| {
            gates[..i].iter().enumerate().filter_map(move |(j, h)| {
                if paid & (1 << j) != 0 {
                    return None;
                }

                let a = g.terms;
                let b = h.terms;

                if a.positive & b.negative == 0 && a.negative & b.positive == 0 {
                    return None;
                }

                Some((
                    (1u128 << i) | (1u128 << j),
                    a.pair(b),
                    sum(g.margin, h.margin).0,
                ))
            })
        });
    singles.chain(pairs)
}

#[derive(Clone, Copy)]
pub(super) struct Domain {
    low: [f64; 64],
    high: [f64; 64],
}

impl Domain {
    pub(super) fn read(p: &Problem, layout: &rows::Layout) -> Option<Self> {
        let v = p.var_bounds();
        let columns = &layout.columns[..layout.count];
        let (mut low, mut high) = bounds::<64>(p, columns)?;

        for (k, &j) in columns.iter().enumerate() {
            let (l, h) = (v.lower()[j], v.upper()[j]);
            (low[k], high[k]) = if h.abs() < l.abs() {
                (sum(h, -high[k]).0, sum(h, -low[k]).1)
            } else {
                (sum(low[k], -l).0, sum(high[k], -l).1)
            };

            // Leave room for the sum of up to 64 distances.
            if !(0. <= low[k] && low[k] <= high[k] && high[k] < f64::MAX / 128.) {
                return None;
            }
        }
        Some(Self { low, high })
    }

    fn slack(&self, terms: Pair, margin: f64) -> f64 {
        let mut slack = -margin;

        for mask in [terms.single, terms.double] {
            for k in bits(mask.positive) {
                slack = sum(slack, self.high[k]).1;
            }
            for k in bits(mask.negative) {
                slack = sum(slack, -self.low[k]).1;
            }
        }
        slack
    }

    // Collect all immediate contradictions in one pass so they
    // require only one price calculation, even with many forced rows.
    pub(super) fn conflicts(&self, gates: &[Gate], edges: &mut [u128], count: usize) -> usize {
        let mut next = count;
        let mut forced = 0;

        for (cause, terms, margin) in requirements(gates, 0) {
            if next == edges.len() {
                break;
            }
            if forced & cause == 0
                && self.slack(terms, margin) < 0.
                && !edges[..count].contains(&cause)
            {
                edges[next] = cause;
                next += 1;

                if cause.is_power_of_two() {
                    forced |= cause;
                }
            }
        }
        next
    }

    // Only the unpinned, original box can explain a new cover row.
    // Trial boxes reuse the same propagation without tracking causes.
    pub(super) fn tighten<const EXPLAIN: bool>(&mut self, gates: &[Gate], paid: u128) -> u128 {
        let mut lower = [0u128; 64];
        let mut upper = [0u128; 64];

        for _ in 0..16 {
            let mut changed = false;

            for (mut cause, terms, margin) in requirements(gates, paid) {
                // At the best ends of this row, any one distance
                // can move away by at most the remaining slack.
                let slack = self.slack(terms, margin);

                if EXPLAIN {
                    for k in bits(terms.single.positive) {
                        cause |= upper[k];
                    }
                    for k in bits(terms.single.negative) {
                        cause |= lower[k];
                    }
                }
                if slack < 0. {
                    return cause;
                }

                // Moving a doubled term consumes two units of slack.
                // Round the permitted displacement upwards.
                let doubled = terms.double.positive | terms.double.negative;
                let step = |k: usize| {
                    if doubled & (1u64 << k) == 0 {
                        slack
                    } else {
                        quotient(slack, 2.).1
                    }
                };

                for k in bits(terms.single.positive) {
                    let bound = sum(self.high[k], -step(k)).0;

                    if bound > self.low[k] {
                        self.low[k] = bound;
                        lower[k] = cause;
                        changed = true;
                    }
                }
                for k in bits(terms.single.negative) {
                    let bound = sum(self.low[k], step(k)).1;

                    if bound < self.high[k] {
                        self.high[k] = bound;
                        upper[k] = cause;
                        changed = true;
                    }
                }
            }

            if !changed {
                break;
            }
        }
        0
    }

    // A smaller conflict forbids more covers. Try removing cheap
    // switches first so a surviving conflict has a higher minimum
    // payment. Each removal requires a new proof in the original box.
    pub(super) fn shrink(
        &self,
        gates: &[Gate],
        mut conflict: u128,
        stop: &impl Fn() -> bool,
    ) -> u128 {
        let mut pending = conflict;

        for _ in 0..8 {
            if conflict.count_ones() <= 2 || pending == 0 || stop() {
                break;
            }

            let Some(k) =
                wide_bits(pending).min_by(|&a, &b| gates[a].price.total_cmp(&gates[b].price))
            else {
                break;
            };
            let bit = 1u128 << k;
            pending &= !bit;
            let mut trial = *self;
            let proof = trial.tighten::<true>(gates, !(conflict & !bit));

            if proof != 0 {
                conflict = proof;
                pending &= proof;
            }
        }

        conflict
    }

    // Search for a positive combination of unpaid requirements
    // whose margin exceeds every attainable value of its left side.
    // The corner and the choice of the next row are heuristics.
    // Only the outward-rounded sum can prove a conflict.
    pub(super) fn separate(
        &self,
        original: &Self,
        gates: &[Gate],
        paid: u128,
        stop: &impl Fn() -> bool,
    ) -> Option<u128> {
        let mut weights = [0i16; 64];
        let mut margin = 0.;
        let mut support = 0u128;
        let active = (u128::MAX >> (128 - gates.len())) & !paid;
        let mut corner = [0.; 64];

        for _ in 0..64 {
            if stop() {
                return None;
            }

            // Give the accumulated inequality its best point, then
            // add the row most violated there. Opposing terms cancel.
            for (k, x) in corner.iter_mut().enumerate() {
                *x = match weights[k].cmp(&0) {
                    std::cmp::Ordering::Less => self.low[k],
                    std::cmp::Ordering::Greater => self.high[k],
                    std::cmp::Ordering::Equal => 0.5 * (self.low[k] + self.high[k]),
                };
            }

            let mut add = None;
            let mut worst = 0.;

            for i in wide_bits(active) {
                let g = gates[i];
                let score = |mask| bits(mask).map(|k| corner[k]).sum::<f64>();
                let need = g.margin + score(g.terms.negative) - score(g.terms.positive);

                if need > worst {
                    worst = need;
                    add = Some(i);
                }
            }

            let i = add?;
            let g = gates[i];
            margin = sum(margin, g.margin).0;
            support |= 1u128 << i;

            for k in bits(g.terms.positive) {
                weights[k] += 1;
            }
            for k in bits(g.terms.negative) {
                weights[k] -= 1;
            }

            // Bounds in the original box need only the summed rows.
            // The tighter box can depend on any unpaid requirement.
            let maximum = |b: &Self| {
                let mut value = 0.;

                for (j, &w) in weights.iter().enumerate() {
                    if w != 0 {
                        let x = if w > 0 { b.high[j] } else { b.low[j] };
                        value = sum(value, product(f64::from(w), x).1).1;
                    }
                }
                value
            };

            if maximum(self) < margin {
                return Some(if maximum(original) < margin {
                    support
                } else {
                    active
                });
            }
        }
        None
    }

    // A pin is only a way to propose primal points. If it fails,
    // the same cover could still be feasible at another point.
    fn pin(mut self, gates: &[Gate], paid: u128, k: usize, value: f64) -> Option<Self> {
        self.low[k] = value;
        self.high[k] = value;
        (self.tighten::<false>(gates, paid) == 0).then_some(self)
    }

    pub(super) fn witness<T>(
        self,
        gates: &[Gate],
        paid: u128,
        layout: &rows::Layout,
        stop: &impl Fn() -> bool,
        mut check: impl FnMut(&[f64; 64]) -> Option<T>,
    ) -> Option<T> {
        let mut endpoints = |b: &Self| check(&b.low).or_else(|| check(&b.high));

        if let Some(point) = endpoints(&self) {
            return Some(point);
        }

        let pivot = layout.pivot;
        let lo = self.low[pivot];
        let hi = self.high[pivot];

        for value in [lo, hi, 0.5 * (lo + hi)] {
            if stop() {
                return None;
            }

            let Some(pinned) = self.pin(gates, paid, pivot, value) else {
                continue;
            };

            if let Some(point) = endpoints(&pinned) {
                return Some(point);
            }

            for prefer_low in [false, true] {
                let mut trial = pinned;

                for k in 0..layout.count {
                    if trial.low[k] == trial.high[k] {
                        continue;
                    }

                    if stop() {
                        return None;
                    }

                    // A failed endpoint may leave a feasible interval.
                    // Retry from the last consistent box, discarding
                    // every change made under the failed assumption.
                    let (lo, hi) = (trial.low[k], trial.high[k]);
                    let (a, b) = if prefer_low { (lo, hi) } else { (hi, lo) };
                    let Some(next) = [a, b, 0.5 * (lo + hi)]
                        .into_iter()
                        .find_map(|x| trial.pin(gates, paid, k, x))
                    else {
                        break;
                    };
                    trial = next;

                    if let Some(point) = endpoints(&trial) {
                        return Some(point);
                    }
                }
            }

            if lo == hi {
                break;
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gate(positive: u64, negative: u64, margin: f64) -> Gate {
        Gate {
            terms: Signed { positive, negative },
            margin,
            ..Gate::default()
        }
    }

    fn cube() -> Domain {
        Domain {
            low: [0.; 64],
            high: [2.; 64],
        }
    }

    #[test]
    fn subtract_shared_coordinates_before_charging_a_pair() {
        // x + y - z >= 1.5 and z - x >= 1 imply y >= 2.5.
        // On this cube both rows alone have sufficient capacity.
        let gates = [gate(3, 4, 1.5), gate(4, 1, 1.), gate(1, 0, 2.5)];
        let mut edges = [0; 8];
        assert_eq!(cube().conflicts(&gates, &mut edges, 0), 2);
        assert_eq!(&edges[..2], &[4, 3]);
        assert_eq!(cube().tighten::<true>(&gates, 4), 3);
        assert_eq!(cube().tighten::<true>(&gates, 5), 0);
        assert_eq!(cube().tighten::<true>(&gates, 6), 0);
        assert_eq!(cube().conflicts(&gates, &mut [3, 0], 1), 2);
    }

    #[test]
    fn failed_pins_leave_the_opposite_choice_and_original_box_intact() {
        let gates = [gate(1, 2, 1.)];
        let original = cube();
        assert!(original.pin(&gates, 0, 0, 0.).is_none());
        let next = original.pin(&gates, 0, 0, 2.).unwrap();
        assert_eq!(next.high[1], 1.);
        assert_eq!(original.high[1], 2.);
        assert_eq!(original.low[0], 0.);
    }

    #[test]
    fn a_shared_term_can_limit_a_second_one_to_a_half_unit() {
        // x + y >= 1 and x - y >= 0 give 2x >= 1.
        let gates = [gate(3, 0, 1.), gate(1, 2, 0.)];
        let mut b = cube();
        assert_eq!(b.tighten::<true>(&gates, 0), 0);
        assert_eq!(b.low[0], 0.5);

        // Reflect both rows and allow a negative margin.
        let mut b = cube();
        let reflected = [gate(2, 1, 0.), gate(0, 3, -1.)];
        assert_eq!(b.tighten::<true>(&reflected, 0), 0);
        assert_eq!(b.high[0], 0.5);
    }

    #[test]
    fn a_positive_sum_of_rows_can_cancel_every_coefficient() {
        let gates = [7, 25, 42, 52].map(|mask| gate(mask, 63 ^ mask, 1. / 256.));
        let mut b = cube();
        assert_eq!(b.tighten::<true>(&gates, 0), 0);
        assert_eq!(b.separate(&cube(), &gates, 0, &|| false), Some(15));
        assert!(b.separate(&cube(), &gates, 0, &|| true).is_none());

        for i in 0..4 {
            assert!(
                cube()
                    .separate(&cube(), &gates, 1 << i, &|| false)
                    .is_none()
            );
        }
    }

    #[test]
    fn shrinking_keeps_only_the_requirements_needed_for_a_proof() {
        let rows = [
            gate(1, 2, 1.),
            gate(2, 4, 1.),
            gate(4, 0, 1.),
            gate(8, 0, 1.),
        ];
        assert_eq!(cube().shrink(&rows, 15, &|| false), 7);
        assert_eq!(cube().shrink(&rows, 15, &|| true), 15);

        for j in 0..3 {
            assert_eq!(cube().tighten::<true>(&rows, 1 << j), 0);
        }
    }

    #[test]
    fn trace_all_three_links_of_a_conflict_across_words() {
        let mut rows = [gate(1, 0, 1.); 128];
        rows[0] = gate(1, 2, 1.);
        rows[64] = gate(2, 4, 1.);
        rows[127] = gate(4, 0, 1.);
        let chain = 1 | (1 << 64) | (1 << 127);
        assert_eq!(cube().tighten::<true>(&rows, !chain), chain);

        for j in [0, 64, 127] {
            assert_eq!(cube().tighten::<true>(&rows, !chain | (1 << j)), 0);
        }
    }

    #[test]
    fn learned_conflicts_and_bounds_hold_for_every_grid_point_and_payment() {
        let mut seed = 49u32;
        let mut sample = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            u64::from(seed >> 24)
        };

        let mut explained = 0;

        for _ in 0..32 {
            let gates: [Gate; 7] = std::array::from_fn(|_| {
                let pos = sample() & 7;
                let neg = sample() & !pos & 7;
                gate(pos, neg, 0.5 * (sample() % 9) as f64 - 1.)
            });

            // For a fixed point every feasible payment must include
            // every switch whose requirement is violated there.
            let points: [_; 125] = std::array::from_fn(|i| {
                let x = [i % 5, (i / 5) % 5, i / 25].map(|v| v as f64 * 0.5);
                let mut forced = 0u128;

                for (j, g) in gates.iter().enumerate() {
                    let total = |m| bits(m).map(|k| x[k]).sum::<f64>();

                    if total(g.terms.positive) - total(g.terms.negative) < g.margin {
                        forced |= 1 << j;
                    }
                }

                (x, forced)
            });

            for paid in 0..128 {
                let mut trial = cube();
                let conflict = trial.tighten::<true>(&gates, paid);
                assert_eq!(paid & conflict, 0);

                if let Some(mask) = cube().separate(&cube(), &gates, paid, &|| false) {
                    assert_eq!(paid & mask, 0);
                    assert!(points.iter().all(|&(_, forced)| forced & mask != 0));
                }

                if conflict != 0 {
                    explained += 1;
                    assert!(points.iter().all(|&(_, forced)| forced & conflict != 0));
                } else {
                    for (x, forced) in points {
                        if forced & !paid == 0 {
                            assert!((0..3).all(|k| trial.low[k] <= x[k] && x[k] <= trial.high[k]));
                        }
                    }
                }
            }
        }
        assert!(explained > 100);
    }
}
