//! Several schedules can replace each other at peak load. Screen pairs
//! and triples using prices near each period's marginal cost.
//! The scores rank proposals only. The caller rebalances and checks them.

use std::cell::OnceCell;

use super::{Fleet, Plan, Supply, Unit};

type Samples = [f64; 9];

#[derive(PartialEq)]
pub(super) enum Exchange {
    Pair,
    Triple,
}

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
    deficit: u64,
    adds: u64,
    savings: OnceCell<Vec<Samples>>,
    score: f64,
}

impl Change {
    // Most candidates cannot cover the load together. Only sample
    // prices away from the center when a feasible pair needs them.
    fn savings(&self, units: &[Unit], plans: &[Plan], prices: &[Samples]) -> &[Samples] {
        self.savings.get_or_init(|| {
            let Some(unit) = units.get(self.unit) else {
                return vec![[0.; 9]; prices.len()];
            };

            let old = &plans[self.unit];
            let new = Plan::new(unit, self.mask);
            prices
                .iter()
                .enumerate()
                .map(|(t, row)| row.map(|p| old.cost(unit, t, p) - new.cost(unit, t, p)))
                .collect()
        })
    }
}

// If two changes still leave an uncovered period, a third must
// increase capacity there. Index those candidates in score order.
fn triple<'a>(
    moves: &'a [Change],
    slack: &[f64],
    stop: &dyn Fn() -> bool,
    saving: impl Fn([&Change; 3]) -> f64,
) -> Option<[&'a Change; 3]> {
    let n = slack.len();
    let mut adding = vec![Vec::new(); n + 1];

    for (j, m) in moves.iter().enumerate() {
        adding[n].push(j);

        let mut changed = m.adds;

        while changed != 0 {
            adding[changed.trailing_zeros() as usize].push(j);
            changed &= changed - 1;
        }
    }

    let mut gain = 0.;
    let mut best = None;

    for (i, a) in moves.iter().enumerate() {
        if 3. * a.score <= gain {
            break;
        }

        for (k, b) in moves.iter().enumerate().skip(i + 1) {
            if a.score + 2. * b.score <= gain {
                break;
            }

            if stop() {
                return None;
            }

            if a.unit == b.unit {
                continue;
            }

            let unmet = (a.deficit & !b.adds) | (b.deficit & !a.adds);
            let raised = a.adds | b.adds;
            // With no shortage, consider the complete list.
            let list = &adding[n.min(unmet.trailing_zeros() as usize)];
            let from = list.partition_point(|&j| j <= k);

            for (offset, &j) in list[from..].iter().enumerate() {
                if offset != 0 && offset.is_multiple_of(256) && stop() {
                    return None;
                }

                let c = &moves[j];

                if a.score + b.score + c.score <= gain {
                    break;
                }

                if unmet & !c.adds != 0
                    || c.deficit & !raised != 0
                    || a.unit == c.unit
                    || b.unit == c.unit
                    || (0..n)
                        .any(|t| slack[t] + a.capacity[t] + b.capacity[t] + c.capacity[t] < -1e-8)
                {
                    continue;
                }

                let estimate = saving([a, b, c]);

                if estimate > gain {
                    gain = estimate;
                    best = Some([a, b, c]);
                }
            }
        }
    }

    best
}

fn apply<const N: usize>(
    changes: Option<[&Change; N]>,
    units: &[Unit],
    plans: &mut [Plan],
) -> bool {
    let Some(changes) = changes else {
        return false;
    };

    for change in changes {
        if let Some(plan) = plans.get_mut(change.unit) {
            *plan = Plan::new(&units[change.unit], change.mask);
        }
    }
    true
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
    // A cheaper startup order can leave too much power on a slow ramp.
    // Keep the number of online generators but try a different pair.
    pub(super) fn swap_plans(&self, plans: &mut [Plan], order: &[usize]) -> bool {
        for pair in order.windows(2) {
            let (i, j) = (pair[0], pair[1]);
            let (a, b) = (plans[i].mask, plans[j].mask);

            if a != b && self.units[i].legal(b) && self.units[j].legal(a) {
                plans[i] = Plan::new(&self.units[i], b);
                plans[j] = Plan::new(&self.units[j], a);
                return true;
            }
        }
        false
    }

    pub(super) fn exchange(
        &self,
        plans: &mut [Plan],
        choices: &[Vec<u64>],
        stop: &dyn Fn() -> bool,
        size: Exchange,
    ) -> bool {
        let n = self.demand.len();
        let mut slack = vec![0.; n];

        let mut prices = vec![[0.; 9]; n];
        let mut base = prices.clone();

        for (t, &load) in self.demand.iter().enumerate() {
            let curve = Supply::new(&self.units, plans, t);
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

            let mut current = vec![0.; n];

            for t in 0..n {
                for i in 0..9 {
                    let cost = old.cost(unit, t, prices[t][i]);
                    base[t][i] += cost;

                    if i == 4 {
                        current[t] = cost;
                    }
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

                let altered = mask ^ old.mask;
                let affected = altered | (altered << 1);
                let mut score = 0.;
                let (mut deficit, mut adds) = (0, 0);

                for t in 0..n {
                    if affected & (1 << t) == 0 && new.cap[t] == old.cap[t] {
                        continue;
                    }
                    capacity[t] = new.available(unit, t) - old.available(unit, t);

                    if slack[t] + capacity[t] < -1e-8 {
                        deficit |= 1 << t;
                    }
                    if capacity[t] > 0. {
                        adds |= 1 << t;
                    }

                    score += current[t] - new.cost(unit, t, prices[t][4]);
                }
                moves.push(Change {
                    unit: j,
                    mask,
                    capacity,
                    deficit,
                    adds,
                    savings: OnceCell::new(),
                    score,
                });
            }
        }

        // A zero change also permits a single replacement.
        moves.push(Change {
            unit: plans.len(),
            mask: 0,
            capacity: vec![0.; n],
            deficit: 0,
            adds: 0,
            savings: OnceCell::new(),
            score: 0.,
        });
        moves.sort_unstable_by(|a, b| b.score.total_cmp(&a.score));

        for row in &mut base {
            let at_center = row[4];

            for v in row {
                *v = at_center - *v;
            }
        }

        if size == Exchange::Triple {
            let best = triple(&moves, &slack, stop, |changes| {
                let [a, b, c] = changes.map(|m| m.savings(&self.units, plans, &prices));

                (0..n)
                    .map(|t| {
                        (0..9)
                            .map(|j| base[t][j] + a[t][j] + b[t][j] + c[t][j])
                            .fold(f64::INFINITY, f64::min)
                    })
                    .sum()
            });

            return apply(best, &self.units, plans);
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

                // A move with a deficit needs a partner that raises
                // capacity in each such period. Check exact volumes too.
                if a.deficit & !b.adds != 0
                    || b.deficit & !a.adds != 0
                    || a.unit == b.unit
                    || (0..n).any(|t| slack[t] + a.capacity[t] + b.capacity[t] < -1e-8)
                {
                    continue;
                }

                let left = a.savings(&self.units, plans, &prices);
                let right = b.savings(&self.units, plans, &prices);
                let saving = (0..n)
                    .map(|t| {
                        (0..9)
                            .map(|i| base[t][i] + left[t][i] + right[t][i])
                            .fold(f64::INFINITY, f64::min)
                    })
                    .sum::<f64>();

                if saving > gain {
                    gain = saving;
                    best = Some([a, b]);
                }
            }
        }

        apply(best, &self.units, plans)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::generator;
    use super::{Change, Exchange, Fleet, Plan, triple};
    use std::cell::{Cell, OnceCell};

    #[test]
    fn cancellation_interrupts_a_long_list_of_third_choices() {
        let changes: Vec<_> = (0..300)
            .map(|unit| Change {
                unit,
                mask: 1,
                capacity: vec![1.],
                deficit: 0,
                adds: 1,
                savings: OnceCell::new(),
                score: 1.,
            })
            .collect();

        let examined = Cell::new(0);
        let stop = || examined.get() >= 256;
        let candidate = triple(&changes, &[0.], &stop, |_| {
            examined.set(examined.get() + 1);
            1.
        });

        assert!(candidate.is_none());
        assert_eq!(examined.get(), 256);
    }

    #[test]
    fn two_starts_can_cover_a_shutdown_that_one_cannot() {
        let mut expensive = generator(2, true, 0);
        expensive.low = 4.;
        expensive.fixed = 25.;
        expensive.from = 0.;
        expensive.to = 1.;
        let cheap = || {
            let mut g = generator(2, false, 0);
            g.low = 2.;
            g
        };

        let fleet = Fleet {
            units: vec![expensive, cheap(), cheap()],
            demand: vec![4., 4.],
        };
        let mut plans: Vec<_> = fleet
            .units
            .iter()
            .zip([3, 0, 0])
            .map(|(g, mask)| Plan::new(g, mask))
            .collect();

        let choices = [vec![0], vec![3], vec![3]];

        // Each startup supplies exactly two in the first period and
        // at most three in the second. Both are needed to replace four.
        assert!(!fleet.exchange(&mut plans, &choices, &|| false, Exchange::Pair));
        assert!(fleet.exchange(&mut plans, &choices, &|| false, Exchange::Triple));
        assert_eq!(
            plans.iter().map(|plan| plan.mask).collect::<Vec<_>>(),
            [0, 3, 3]
        );
        assert!(fleet.balance(&plans, 6).is_some());
    }
}
