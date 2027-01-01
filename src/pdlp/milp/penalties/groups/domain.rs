//! Propagate the unpaid requirements and explain a contradiction
//! by the switches whose rows produced the conflicting bounds.
//! Bounds on the original variables hold for every choice of payments.

use super::super::{bounds, sum};
use super::{Gate, Problem, bits, rows};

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

    // Only the unpinned, original box can explain a new cover row.
    // Trial boxes reuse the same propagation without tracking causes.
    pub(super) fn tighten<const EXPLAIN: bool>(&mut self, gates: &[Gate], paid: u128) -> u128 {
        let mut lower = [0u128; 64];
        let mut upper = [0u128; 64];

        for _ in 0..16 {
            let mut changed = false;

            for (i, g) in gates.iter().enumerate() {
                let mut cause = 1u128 << i;

                if paid & cause != 0 {
                    continue;
                }

                // At the best ends of this row, any one distance
                // can move away by at most the remaining slack.
                let mut slack = -g.margin;

                for k in bits(g.terms.positive) {
                    slack = sum(slack, self.high[k]).1;

                    if EXPLAIN {
                        cause |= upper[k];
                    }
                }
                for k in bits(g.terms.negative) {
                    slack = sum(slack, -self.low[k]).1;

                    if EXPLAIN {
                        cause |= lower[k];
                    }
                }
                if slack < 0. {
                    return cause;
                }

                for k in bits(g.terms.positive) {
                    let bound = sum(self.high[k], -slack).0;

                    if bound > self.low[k] {
                        self.low[k] = bound;
                        lower[k] = cause;
                        changed = true;
                    }
                }
                for k in bits(g.terms.negative) {
                    let bound = sum(self.low[k], slack).1;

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

    // A pin is only a way to propose primal points. If it fails,
    // the same cover could still be feasible at another point.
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

            let mut pinned = self;
            pinned.low[pivot] = value;
            pinned.high[pivot] = value;

            if pinned.tighten::<false>(gates, paid) != 0 {
                continue;
            }
            if let Some(point) = endpoints(&pinned) {
                return Some(point);
            }
            for first in [false, true] {
                let mut trial = pinned;

                for k in 0..layout.count {
                    if trial.low[k] == trial.high[k] {
                        continue;
                    }

                    if stop() {
                        return None;
                    }

                    if first {
                        trial.high[k] = trial.low[k];
                    } else {
                        trial.low[k] = trial.high[k];
                    }
                    if trial.tighten::<false>(gates, paid) != 0 {
                        break;
                    }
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
    use super::super::super::Signed;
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
                gate(pos, neg, 0.5 * (1 + sample() % 6) as f64)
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
