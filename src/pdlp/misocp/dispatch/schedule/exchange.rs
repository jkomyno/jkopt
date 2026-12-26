//! Two individually unattractive schedules can replace each other at
//! peak load. Screen pairs using prices near each period's marginal cost.
//! The scores rank proposals only. The caller rebalances and checks them.

use super::{Curve, Fleet, Plan, Unit};

type Samples = [f64; 9];

impl Unit {
    fn legal(&self, mask: u64) -> bool {
        let mut locked = self.hold;
        let mut prev = self.initial;

        for t in 0..self.cells.len() {
            let on = mask & (1 << t) != 0;

            if on != prev {
                if t < locked || (!on && self.from > (t as f64) * self.fall) {
                    return false;
                }
                locked = t + if on { self.up } else { self.down };
                prev = on;
            }
        }
        true
    }
}

struct Change {
    unit: usize,
    mask: u64,
    capacity: Vec<f64>,
    savings: Vec<Samples>,
    score: f64,
}

impl Plan {
    fn available(&self, g: &Unit, t: usize) -> f64 {
        if self.on(t) { g.low + self.cap[t] } else { 0. }
    }

    fn cost(&self, g: &Unit, t: usize, price: f64) -> f64 {
        if !self.on(t) {
            return 0.;
        }
        let prev = if t == 0 { g.initial } else { self.on(t - 1) };
        let output = ((price * g.range - g.linear) / g.square * g.range)
            .min(self.cap[t])
            .max(g.minimum(t));

        let w = output / g.range;
        g.fixed + if prev { 0. } else { g.fee } + (g.linear + 0.5 * g.square * w) * w
            - price * (g.low + output)
    }
}

impl Fleet {
    pub(super) fn exchange(
        &self,
        plans: &mut [Plan],
        choices: &[Vec<u64>],
        stop: &dyn Fn() -> bool,
    ) -> bool {
        let n = self.demand.len();
        let mut slack = vec![0.; n];

        let mut prices = vec![[0.; 9]; n];
        let mut base = prices.clone();

        for (t, &load) in self.demand.iter().enumerate() {
            let curve = Curve::build(&self.units, plans, None, t, 0.);
            let k = curve.segments.partition_point(|s| s.volume <= load);
            let Some(s) = curve.segments.get(k.saturating_sub(1)) else {
                continue;
            };
            let marginal = s.price + (load.min(curve.max) - s.volume) / s.slope;
            slack[t] = curve.max - load;

            for (i, p) in prices[t].iter_mut().enumerate() {
                let step = i as f64 - 4.;
                *p = marginal * (1. + step * step.abs() / 128.);
                base[t][i] = *p * load;
            }
        }

        let mut moves = Vec::new();

        for (j, ((unit, old), pool)) in self.units.iter().zip(plans.iter()).zip(choices).enumerate()
        {
            if stop() {
                return false;
            }

            let mut current = vec![[0.; 9]; n];

            for t in 0..n {
                for i in 0..9 {
                    current[t][i] = old.cost(unit, t, prices[t][i]);
                    base[t][i] += current[t][i];
                }
            }

            // Moving a single boundary can uncover a useful pair that
            // never appeared in the independent pricing sweeps.
            let shifts = (unit.hold..n)
                .map(|t| old.mask ^ (1 << t))
                .filter(|&m| unit.legal(m) && !pool.contains(&m));

            for mask in pool.iter().copied().chain(shifts) {
                if mask == old.mask {
                    continue;
                }
                let new = Plan::new(unit, mask);

                let mut capacity = vec![0.; n];
                let mut savings = current.clone();
                let mut score = 0.;

                for t in 0..n {
                    capacity[t] = new.available(unit, t) - old.available(unit, t);

                    for i in 0..9 {
                        savings[t][i] -= new.cost(unit, t, prices[t][i]);
                    }
                    score += savings[t][4];
                }
                moves.push(Change {
                    unit: j,
                    mask,
                    capacity,
                    savings,
                    score,
                });
            }
        }

        // A zero change also permits a single replacement.
        moves.push(Change {
            unit: plans.len(),
            mask: 0,
            capacity: vec![0.; n],
            savings: vec![[0.; 9]; n],
            score: 0.,
        });
        moves.sort_unstable_by(|a, b| b.score.total_cmp(&a.score));

        for row in &mut base {
            let at_center = row[4];

            for v in row {
                *v = at_center - *v;
            }
        }

        let mut gain = 0.;
        let mut best = None;

        for (k, a) in moves.iter().enumerate() {
            if a.score <= 0. || stop() {
                break;
            }

            for b in &moves[k + 1..] {
                if a.score + b.score <= gain {
                    break;
                }

                if a.unit == b.unit
                    || (0..n).any(|t| slack[t] + a.capacity[t] + b.capacity[t] < -1e-8)
                {
                    continue;
                }

                let saving = (0..n)
                    .map(|t| {
                        (0..9)
                            .map(|i| base[t][i] + a.savings[t][i] + b.savings[t][i])
                            .fold(f64::INFINITY, f64::min)
                    })
                    .sum::<f64>();

                if saving > gain {
                    gain = saving;
                    best = Some([a, b]);
                }
            }
        }

        let Some(changes) = best else {
            return false;
        };

        for change in changes {
            if let Some(plan) = plans.get_mut(change.unit) {
                *plan = Plan::new(&self.units[change.unit], change.mask);
            }
        }
        true
    }
}
