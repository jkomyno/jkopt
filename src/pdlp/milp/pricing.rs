//! Price shared capacities separating binary switches with continuous loads.
//! Each switch either disables its entire block or requires a minimum load.
//! Only pricing uses the relaxed minimum. Primal recovery uses the original one.

mod exchange;
mod gates;
mod ranked;

use gates::GateCut;

use super::{Instant, MilpSolution, Problem, Progress, Settings, blocks, candidate};

const SCALE: i64 = 1 << 20;
const UNIT: i64 = 1 << 16;

struct Item {
    col: usize,
    resource: usize,
    weight: i64,
    profit: i64,
    gain: i64,
    take: i64,
}

// Pricing reorders the items within each block. Keep stable column
// indices for the independent refill order.
struct Refill {
    block: usize,
    col: usize,
    resource: usize,
    weight: f64,
    value: f64,
}

struct Block {
    gate: usize,
    // With a private slack the gate means off and the row reads
    // load + full * off + slack = full.
    slack: Option<usize>,
    full: i64,
    minimum: f64,
    ticks: i64,
    bonus: i64,
    items: Vec<Item>,
    score: i64,
}

pub(super) struct Model<'a> {
    problem: &'a Problem,
    ids: &'a [usize],
    blocks: Vec<Block>,
    capacities: Vec<i64>,
    best_prices: Vec<i64>,
    base: i64,
}

impl<'a> Model<'a> {
    pub fn read(p: &'a Problem, ids: &'a [usize], stop: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let vars = p.var_bounds();
        let rows = p.row_bounds();

        if !(2..=256).contains(&ids.len())
            || ids.len() >= n
            || n > 8192
            || p.num_rows() > 1024
            || p.constraints().nnz() > 32768
            || p.offset() != 0.
            || stop()
            || vars.lower().iter().any(|&v| v != 0.)
            || p.objective()
                .iter()
                .any(|v| v.abs() > 65535. || v.fract() != 0.)
        {
            return None;
        }
        let mut binary = vec![false; n];

        for &j in ids {
            if vars.upper()[j] != 1. || std::mem::replace(&mut binary[j], true) {
                return None;
            }
        }

        let profit = |j: usize| (-p.sense().sign() * p.objective()[j]) as i64;
        let mut shared = Vec::new();
        let mut capacities = Vec::new();

        let mut loads = vec![None; n];

        for i in 0..p.num_rows() {
            let (cols, values) = p.constraints().row(i);

            if cols.iter().any(|&j| binary[j as usize]) {
                continue;
            }

            let cap = rows.upper()[i];

            if cols.is_empty()
                || shared.len() == 128
                || rows.lower()[i] != f64::NEG_INFINITY
                || !(0. ..=16777216.).contains(&cap)
                || cap.fract() != 0.
            {
                return None;
            }
            for (&j, &w) in cols.iter().zip(values) {
                let j = j as usize;

                if !(1. ..=65535.).contains(&w)
                    || w.fract() != 0.
                    || vars.upper()[j] != 1.
                    || profit(j) < 0
                    || loads[j].replace((shared.len(), w as i64)).is_some()
                {
                    return None;
                }
            }
            shared.push(i);
            capacities.push(cap as i64);
        }

        if shared.is_empty() {
            return None;
        }
        let parts = blocks::split(p, &p.constraints().transpose(), &shared, ids.len(), &stop)?;
        let mut blocks = Vec::with_capacity(ids.len());
        let mut base = 0;

        for part in parts {
            let mut gate = None;
            let mut slack = None;
            let mut items = Vec::new();
            let mut full = 0;

            for &j in &part.cols {
                if binary[j] {
                    if gate.replace(j).is_some() {
                        return None;
                    }
                } else if let Some((resource, weight)) = loads[j] {
                    full += weight;
                    items.push(Item {
                        col: j,
                        weight,
                        resource,
                        profit: profit(j),
                        gain: 0,
                        take: 0,
                    });
                } else if profit(j) != 0 || slack.replace(j).is_some() {
                    return None;
                }
            }
            let gate = gate?;

            if !(1..=1 << 24).contains(&full) {
                return None;
            }

            // Each local row must see exactly the same load as the
            // resource rows. The sparse matrix has unique column indices.
            let coefficient = |i: usize| {
                let (cols, values) = p.constraints().row(i);

                if cols.len() != part.cols.len() {
                    return None;
                }

                let mut switch = None;

                for (&j, &v) in cols.iter().zip(values) {
                    let j = j as usize;

                    if j == gate {
                        switch = Some(v);
                    } else if v != loads[j].map_or(1., |(_, w)| w as f64) {
                        return None;
                    }
                }

                switch
            };

            let w = full as f64;
            let (minimum, ticks, bonus) = match (slack, part.rows.as_slice()) {
                (Some(j), &[i])
                    if rows.lower()[i] == w && rows.upper()[i] == w && coefficient(i)? == w =>
                {
                    let u = vars.upper()[j];

                    if !(0. ..w).contains(&u) {
                        return None;
                    }

                    base += profit(gate);
                    (
                        w - u,
                        full * UNIT - (u * UNIT as f64).ceil() as i64,
                        -profit(gate),
                    )
                }
                (None, &[a, b]) => {
                    let (lo, hi) = if rows.lower()[a] == 0. {
                        (a, b)
                    } else {
                        (b, a)
                    };

                    if rows.lower()[lo] != 0.
                        || rows.upper()[lo] != f64::INFINITY
                        || rows.lower()[hi] != f64::NEG_INFINITY
                        || rows.upper()[hi] != 0.
                        || coefficient(hi)? != -w
                    {
                        return None;
                    }
                    let m = -coefficient(lo)?;
                    (m, (m * UNIT as f64).floor() as i64, profit(gate))
                }
                _ => return None,
            };

            if minimum <= 0. || minimum > w || bonus < 0 {
                return None;
            }
            blocks.push(Block {
                gate,
                slack,
                full,
                minimum,
                ticks,
                bonus,
                items,
                score: 0,
            });
        }

        Some(Self {
            problem: p,
            ids,
            blocks,
            best_prices: vec![0; capacities.len()],
            capacities,
            base,
        })
    }
}

impl Block {
    fn active(&self, x: &[f64]) -> bool {
        (x[self.gate] == 1.) != self.slack.is_some()
    }

    // For an enabled block take every positive gain, then fill its
    // remaining minimum in order of least loss per unit. At most one
    // negative item is fractional. Round that loss toward zero.
    fn price(&mut self, prices: &[i64], excess: &mut [i64], forced: bool) -> i64 {
        for item in &mut self.items {
            item.gain = item.profit * SCALE - prices[item.resource] * item.weight;
        }

        self.items.sort_unstable_by(|a, b| {
            (b.gain as i128 * a.weight as i128)
                .cmp(&(a.gain as i128 * b.weight as i128))
                .then_with(|| a.col.cmp(&b.col))
        });
        let mut left = self.ticks;
        let mut score = self.bonus * SCALE;

        for item in &mut self.items {
            let size = item.weight * UNIT;
            item.take = if item.gain > 0 {
                size
            } else {
                left.clamp(0, size)
            };
            left -= item.take;
            score += if item.take == size {
                item.gain
            } else if item.take == 0 {
                0
            } else {
                (item.gain as i128 * item.take as i128 / size as i128) as i64
            };
        }
        self.score = score;

        if forced || score > 0 {
            for item in &self.items {
                excess[item.resource] += item.take;
            }
        }

        if forced { score } else { score.max(0) }
    }
}

impl Model<'_> {
    // A fixed switch retains its entire signed score, including any loss
    // from having to meet its minimum. The relaxed pass may switch it off.
    fn pass(
        &mut self,
        prices: &[i64],
        excess: &mut [i64],
        fixed: Option<u128>,
        stop: impl Fn() -> bool,
    ) -> Option<i128> {
        let mut upper = self.base as i128 * SCALE as i128;

        for (r, &cap) in self.capacities.iter().enumerate() {
            upper += prices[r] as i128 * cap as i128;
            excess[r] = -cap * UNIT;
        }

        for (k, block) in self.blocks.iter_mut().enumerate() {
            if fixed.is_some_and(|mask| (mask & (1 << k) != 0) == block.slack.is_some()) {
                continue;
            }

            if stop() {
                return None;
            }

            upper += block.price(prices, excess, fixed.is_some()) as i128;
        }

        Some(upper)
    }

    // Floating point guides the next trial only.
    fn update(prices: &mut [i64], excess: &[i64], step: f64) -> bool {
        let norm = excess
            .iter()
            .map(|&v| (v as f64).powi(2))
            .sum::<f64>()
            .sqrt();

        if norm == 0. {
            return false;
        }
        let rate = step * SCALE as f64 / norm;

        for (p, &g) in prices.iter_mut().zip(excess) {
            *p = (*p + (g as f64 * rate).round() as i64).clamp(0, 65536 * SCALE);
        }
        true
    }

    fn recover(&self, priority: &[Refill]) -> Vec<f64> {
        let mut remaining = self
            .capacities
            .iter()
            .map(|&c| c as f64)
            .collect::<Vec<_>>();

        let mut x = vec![0.; self.problem.num_vars()];
        let mut order = self.blocks.iter().collect::<Vec<_>>();
        order.sort_unstable_by(|a, b| {
            (b.score as f64 / b.minimum).total_cmp(&(a.score as f64 / a.minimum))
        });

        for block in order {
            let mut total = 0.;

            for item in &block.items {
                let cap = &mut remaining[item.resource];
                let mut amount = cap.min(item.weight as f64);

                if item.gain <= 0 {
                    amount = amount.min((block.minimum - total).max(0.));
                }

                *cap -= amount;
                x[item.col] = amount / item.weight as f64;
                total += amount;
            }

            let active = total >= block.minimum;

            if !active {
                for item in &block.items {
                    remaining[item.resource] += x[item.col] * item.weight as f64;
                    x[item.col] = 0.;
                }
            }
            x[block.gate] = f64::from(active != block.slack.is_some());

            if let Some(j) = block.slack
                && active
            {
                x[j] = (block.full as f64 - total).max(0.);
            }
        }

        // Once switches are decided, spare resources can only help.
        for &Refill {
            block: k,
            col: j,
            resource: r,
            weight: w,
            ..
        } in priority
        {
            let block = &self.blocks[k];

            if remaining[r] > 0. && x[j] < 1. && block.active(&x) {
                let extra = remaining[r].min((1. - x[j]) * w);
                x[j] += extra / w;
                remaining[r] -= extra;

                if let Some(col) = block.slack {
                    x[col] = (x[col] - extra).max(0.);
                }
            }
        }
        x
    }

    pub fn strengthen(
        &mut self,
        start: Instant,
        settings: &Settings,
        result: &mut MilpSolution,
        report: &impl Fn(Progress),
    ) -> Option<GateCut> {
        let mut cut = None;
        let sign = self.problem.sense().sign();

        let mut priority = self
            .blocks
            .iter()
            .enumerate()
            .flat_map(|(k, b)| {
                b.items.iter().map(move |item| Refill {
                    block: k,
                    col: item.col,
                    resource: item.resource,
                    weight: item.weight as f64,
                    value: item.profit as f64 / item.weight as f64,
                })
            })
            .collect::<Vec<_>>();
        priority.sort_unstable_by(|a, b| b.value.total_cmp(&a.value));
        let mut prices = vec![0; self.capacities.len()];
        let mut excess = prices.clone();
        let mut best = i128::MAX;

        for step in 0..160 {
            if result.iterations >= settings.iteration_limit
                || settings.expired(start)
                || settings
                    .time_limit
                    .is_some_and(|limit| start.elapsed() >= limit / 4)
            {
                break;
            }

            // All nonnegative prices certify an upper bound on profit.
            // Capped prices and at most 2^24 units per block keep each
            // local score below 2^61 in magnitude. Sum globally in i128.
            let Some(upper) = self.pass(&prices, &mut excess, None, || settings.expired(start))
            else {
                return cut;
            };

            result.iterations += 1;

            if upper < best {
                // Zero prices in the first pass bound best by the sum of
                // at most 8192 profits <= 65535, scaled exactly by 2^20.
                best = upper;
                cut = Some(GateCut::capture(upper, &self.blocks));
                self.best_prices.copy_from_slice(&prices);

                let bound = -(best as f64) / SCALE as f64;
                result.best_bound = Some(sign * bound);

                if let Some(pt) = candidate(
                    self.problem,
                    self.recover(&priority),
                    self.ids,
                    settings.tolerance.min(1e-8),
                ) && sign * pt.objective >= bound
                    && result
                        .incumbent
                        .as_ref()
                        .is_none_or(|old| sign * pt.objective < sign * old.objective)
                {
                    result
                        .first_incumbent_time
                        .get_or_insert_with(|| start.elapsed());
                    result.incumbent = Some(pt);
                }
            }

            if settings.control.is_some() {
                report(result.progress());
            }

            if result
                .incumbent
                .as_ref()
                .is_some_and(|pt| Some(pt.objective) == result.best_bound)
                || !Self::update(
                    &mut prices,
                    &excess,
                    0.25 / (1. + step as f64 / 12.).powf(1.3),
                )
            {
                break;
            }
        }

        if !settings.expired(start)
            && let Some(old) = &result.incumbent
        {
            let mut x = old.x.clone();
            self.exchange(&mut x, || settings.expired(start));

            if let Some(pt) = candidate(self.problem, x, self.ids, settings.tolerance.min(1e-8))
                && sign * pt.objective < sign * old.objective
                && sign * pt.objective >= -(best as f64) / SCALE as f64
            {
                result.incumbent = Some(pt);
            }
        }

        cut
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Control, Csr, MilpStatus, solve_milp};

    // Two blocks with opposite switch conventions. The second can use
    // 2.5 to 5 units when on. The first can use 1.2 to 3 units.
    pub(super) fn instance(profits: [f64; 4], cap: f64, maximize: bool, weight: f64) -> Problem {
        let a = Csr::from_triplets(
            4,
            5,
            [
                (0, 0, -3.),
                (0, 1, 3.),
                (1, 2, 5.),
                (1, 3, 5.),
                (1, 4, 1.),
                (2, 1, weight),
                (2, 3, 5.),
                (3, 0, -1.2),
                (3, 1, 3.),
            ],
        )
        .unwrap();

        let rows = Bounds::new(
            vec![f64::NEG_INFINITY, 5., f64::NEG_INFINITY, 0.],
            vec![0., 5., cap, f64::INFINITY],
        )
        .unwrap();

        let vars = Bounds::new(vec![0.; 5], vec![1., 1., 1., 1., 2.5]).unwrap();
        let [a1, b, c, d] = profits;
        let obj = vec![a1, b, -c, d, 0.];

        if maximize {
            Problem::maximize(obj, a, rows, vars).unwrap()
        } else {
            Problem::minimize(obj.into_iter().map(|v| -v).collect(), a, rows, vars).unwrap()
        }
    }

    // Enumerate the four gate settings and the endpoints of each
    // feasible load interval, independently of the price order.
    fn optimum([a, b, c, d]: [f64; 4], cap: f64) -> f64 {
        let mut best = -c;

        for (lo, hi, bonus) in [(0., 0., 0.), (1.2, 3., a)] {
            for (l, h, penalty) in [(0., 0., c), (2.5, 5., 0.)] {
                if cap >= lo + l {
                    for x in [lo, hi, cap - h, cap - l] {
                        let x = x.clamp(lo, hi);
                        let y = (cap - x).min(h);

                        if y >= l {
                            best = best.max(bonus - penalty + b * x / 3. + d * y / 5.);
                        }
                    }
                }
            }
        }
        best
    }

    #[test]
    fn prices_bracket_enumerated_optima_with_both_senses() {
        let mut seed = 7u32;

        for i in 0..90 {
            let cap = (i % 9) as f64;
            let profits = std::array::from_fn(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                ((seed >> 16) % 13) as f64
            });
            let p = instance(profits, cap, i % 2 == 0, 3.);
            let ids = [2, 0];
            let model = Model::read(&p, &ids, || false).unwrap();
            let sign = p.sense().sign();
            let target = optimum(profits, cap);

            // Force negative reduced gains, including nondivisible
            // fractional losses, independently of the update policy.
            for price in [0, SCALE / 3, SCALE * 3 + 1, SCALE * 65536] {
                let mut total = model.base * SCALE + price * cap as i64;
                let mut trial = Model::read(&p, &ids, || false).unwrap();

                for block in &mut trial.blocks {
                    total += block.price(&[price], &mut [0], false);
                }
                assert!(total as f64 / SCALE as f64 + 1e-10 >= target);
            }

            for iteration_limit in [1, 17, 10000] {
                let settings = Settings {
                    iteration_limit,
                    ..Default::default()
                };
                let r = solve_milp(&p, &ids, settings, 1000).unwrap();
                assert!(r.iterations <= iteration_limit);
                assert!(
                    -sign * r.best_bound.unwrap() + 1e-9 >= target,
                    "{r:?} {target}"
                );
                let pt = r.incumbent.as_ref().unwrap();
                assert!(pt.violation <= 1e-8 && -sign * pt.objective <= target + 1e-8);

                if iteration_limit == 10000 {
                    assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
                    assert!((-sign * pt.objective - target).abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn transferring_excess_respects_the_first_minimum_and_private_slack() {
        let p = instance([1., 3., 3., 10.], 6., true, 3.);
        let model = Model::read(&p, &[0, 2], || false).unwrap();
        let mut x = vec![1., 1., 0., 0.6, 2.];
        model.exchange(&mut x, || false);
        let pt = candidate(&p, x, &[0, 2], 1e-12).unwrap();
        assert!((pt.objective - 11.8).abs() < 1e-12);
        assert!((pt.x[4] - 0.2).abs() < 1e-12);
    }

    #[test]
    fn unsupported_weights_and_interrupted_trials() {
        let ids = [0, 2];
        let input = |w| instance([2., 5., 3., 4.], 4., true, w);

        for w in [2., 3.1] {
            assert!(Model::read(&input(w), &ids, || false).is_none());
        }

        assert!(Model::read(&input(3.), &ids, || true).is_none());
        assert!(Model::read(&input(3.), &[0, 0], || false).is_none());
        let control = Control::new();
        let settings = Settings {
            iteration_limit: 1,
            control: Some(control.clone()),
            ..Default::default()
        };
        let r = solve_milp(&input(3.), &ids, settings.clone(), 1000).unwrap();
        assert_eq!(r.status, MilpStatus::IterationLimit);
        assert_eq!((r.iterations, r.nodes), (1, 0));
        assert_eq!(r.best_bound, Some(11.));
        control.cancel();

        let r = solve_milp(&input(3.), &ids, settings, 1000).unwrap();
        assert_eq!(r.status, MilpStatus::Interrupted);
        assert!(r.best_bound.is_none());
    }
}
