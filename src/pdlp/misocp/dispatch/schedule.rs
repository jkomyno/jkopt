//! Improve a commitment one unit at a time. Price the residual demand
//! against the other online units, then rebalance with ramp limits.

use super::super::lift;
use super::prices::Demand;
use super::{Fleet, Problem, Unit, Work};

mod exchange;

use exchange::Exchange;

#[derive(Clone)]
struct Plan {
    mask: u64,
    cap: Vec<f64>,
}

impl Plan {
    fn new(unit: &Unit, mask: u64) -> Self {
        Self {
            mask,
            cap: unit.envelope(mask),
        }
    }

    fn on(&self, t: usize) -> bool {
        self.mask & (1 << t) != 0
    }
}

struct Segment {
    volume: f64,
    price: f64,
    slope: f64,
    cost: f64,
}

// Each generator's supply increases linearly between two prices. A
// replacement changes only some periods. Keep the aggregate curve until
// a unit changes its online status or ramp envelope in that period.
struct Supply {
    segments: Vec<Segment>,
    min: f64,
    max: f64,
    total: f64,
}

impl Supply {
    fn new(units: &[Unit], plan: &[Plan], t: usize) -> Self {
        let mut events = Vec::with_capacity(units.len() * 2);
        let mut min = 0.;

        for (g, p) in units.iter().zip(plan) {
            if !p.on(t) {
                continue;
            }

            let lo = g.minimum(t);
            min += g.low + lo;

            if p.cap[t] > lo {
                let slope = g.supply_slope();
                let base = g.linear / g.range;
                events.push((base + lo / slope, slope));
                events.push((base + p.cap[t] / slope, -slope));
            }
        }

        events.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut segments = Vec::with_capacity(events.len());
        let (mut volume, mut cost, mut slope) = (min, 0., 0.);
        let mut price = 0.;

        for (next, change) in events {
            if slope > 1e-10 && next > price {
                segments.push(Segment {
                    volume,
                    price,
                    slope,
                    cost,
                });
                let delta = slope * (next - price);
                cost += 0.5 * (price + next) * delta;
                volume += delta;
            }
            price = next;
            slope += change;
        }
        Self {
            segments,
            min,
            max: volume,
            total: cost,
        }
    }

    fn without(&self, unit: &Unit, plan: &Plan, t: usize, penalty: f64) -> Residual<'_> {
        let lo = unit.minimum(t);
        let slope = unit.supply_slope();
        let base = unit.linear / unit.range;

        Residual {
            supply: self,
            minimum: if plan.on(t) { unit.low + lo } else { 0. },
            capacity: (plan.cap[t] - lo).max(0.),
            first: base + lo / slope,
            last: base + plan.cap[t] / slope,
            slope,
            penalty,
        }
    }
}

// Removing one generator preserves the order of the price breakpoints.
// Subtract its output and integrated cost only at the queried segments.
struct Residual<'a> {
    supply: &'a Supply,
    minimum: f64,
    capacity: f64,
    first: f64,
    last: f64,
    slope: f64,
    penalty: f64,
}

impl Residual<'_> {
    fn output(&self, price: f64) -> f64 {
        ((price - self.first) * self.slope).clamp(0., self.capacity)
    }

    fn volume(&self, s: &Segment) -> f64 {
        s.volume - self.minimum - self.output(s.price)
    }

    fn slope(&self, s: &Segment) -> f64 {
        if self.first <= s.price && s.price < self.last {
            (s.slope - self.slope).max(0.)
        } else {
            s.slope
        }
    }

    fn variable(&self, output: f64) -> f64 {
        output * (self.first + 0.5 * output / self.slope)
    }

    fn cost(&self, demand: f64) -> f64 {
        let min = self.supply.min - self.minimum;
        let max = self.supply.max - self.minimum - self.capacity;

        if demand >= max {
            return self.supply.total - self.variable(self.capacity)
                + self.penalty * (demand - max);
        }
        if demand <= min {
            return self.penalty * (min - demand);
        }

        let k = self
            .supply
            .segments
            .partition_point(|s| self.volume(s) <= demand);

        let s = &self.supply.segments[k - 1];
        let cost = s.cost - self.variable(self.output(s.price));
        let slope = self.slope(s);

        // A segment supplied only by the removed generator has zero width.
        if slope <= 1e-10 {
            return cost;
        }

        let delta = demand - self.volume(s);
        cost + delta * (s.price + 0.5 * delta / slope)
    }

    // Insert the candidate at its marginal price before restricting
    // output by the start and end of the proposed on interval.
    fn share(&self, demand: f64, unit: &Unit) -> f64 {
        let slope = unit.supply_slope();
        let base = unit.linear / unit.range;
        let k = self
            .supply
            .segments
            .partition_point(|s| self.volume(s) + ((s.price - base) * slope).max(0.) <= demand);

        if k == 0 {
            return (demand - (self.supply.min - self.minimum)).max(0.);
        }

        let s = &self.supply.segments[k - 1];
        let end = self
            .supply
            .segments
            .get(k)
            .map_or(self.supply.max - self.minimum - self.capacity, |next| {
                self.volume(next)
            });

        let other = self.slope(s);
        let q = (demand - self.volume(s) + other * (s.price - base)) / (1. + other / slope);
        q.max(demand - end).max(0.)
    }
}

impl Fleet {
    fn replace(
        &self,
        plans: &mut [Plan],
        i: usize,
        penalty: f64,
        supply: &mut [Option<Supply>],
    ) -> bool {
        let unit = &self.units[i];
        let h = self.demand.len();
        let mut prefix = vec![unit.fee; (h + 1) * h];

        let mut down = vec![0.; h * h];

        let mut first = vec![0.; h + 1];

        // Beyond the shutdown tail, either the forward limit applies
        // or both ramps already cover every requested output. Include
        // the rounded reach of the last unsaturated startup distance.
        let limit = unit.range.max(unit.minimum(0));
        let reach = (0..h)
            .take_while(|&d| unit.rise * (d as f64) < limit)
            .last()
            .map_or(limit, |d| limit.max(unit.forward(0, d, false)));

        let tail = (0..h)
            .take_while(|&d| unit.fall * (d as f64) < reach)
            .count();

        let earliest = unit.earliest_start();
        let locked = if unit.initial { 0 } else { earliest };

        for (t, &load) in self.demand.iter().enumerate().skip(locked) {
            let curve = supply[t]
                .get_or_insert_with(|| Supply::new(&self.units, plans, t))
                .without(unit, &plans[i], t, penalty);
            let want = curve
                .share(load - unit.low, unit)
                .min(unit.range)
                .max(unit.minimum(t));

            let off = curve.cost(load);
            let dispatch_cost = |q: f64| {
                let x = q / unit.range;
                unit.fixed
                    + (unit.linear + unit.square * 0.5 * x) * x
                    + curve.cost(load - unit.low - q)
                    - off
            };
            let free = dispatch_cost(want);
            let cost = |cap: f64| if cap < want { dispatch_cost(cap) } else { free };
            // The first hour after startup and the last hour
            // before shutdown both have zero output above minimum.
            let zero = cost(0.);

            if unit.initial {
                first[t + 1] = first[t] + cost(unit.forward(0, t, true));
            }

            for a in earliest..t {
                prefix[(t + 1) * h + a] = prefix[t * h + a] + cost(unit.rise * (t - a) as f64);
            }
            if t >= earliest {
                prefix[(t + 1) * h + t] = unit.fee + zero;
            }

            if t + 1 < h {
                down[t * h + t + 1] = zero;
            }
            for b in t + 2..(t + 1 + tail).min(h) {
                down[t * h + b] = cost(unit.fall * (b - 1 - t) as f64);
            }
        }

        let (_, mask) = unit.plan(|a, b, initial| {
            // The forward ramp rises while the shutdown ramp falls.
            // Find the crossing, then append only the shutdown tail to
            // the stored running cost in the original summation order.
            let mut j = if b == h {
                b
            } else {
                a.max(b.saturating_sub(tail))
            };

            while j < b && unit.fall * (b - 1 - j) as f64 >= unit.forward(a, j, initial) {
                j += 1;
            }

            let mut value = if initial { first[j] } else { prefix[j * h + a] };

            for t in j..b {
                if unit.fall * ((b - 1 - t) as f64) < unit.minimum(t) {
                    return f64::INFINITY;
                }
                value += down[t * h + b];
            }
            value
        });

        if mask == plans[i].mask {
            return false;
        }
        let new = Plan::new(unit, mask);

        for (t, cached) in supply.iter_mut().enumerate() {
            if plans[i].on(t) != new.on(t) || plans[i].cap[t] != new.cap[t] {
                *cached = None;
            }
        }

        plans[i] = new;
        true
    }

    fn exchange_pairs(
        &self,
        plans: &mut [Plan],
        choices: &[Vec<u64>],
        attempts: usize,
        work: &mut Work<'_>,
    ) {
        for _ in 0..attempts {
            if !work.take() || !self.exchange(plans, choices, work.stop, Exchange::Pair) {
                break;
            }
        }
    }

    // A cover of the selected peaks can miss a load in another
    // period. Give each unit one chance to repair the residual, then
    // use the same pair exchanges as after a three-unit change. The
    // result still needs dispatch and a check in the original model.
    fn repair_proposal(
        &self,
        masks: &mut [u64],
        order: &[usize],
        penalty: f64,
        choices: &[Vec<u64>],
        work: &mut Work<'_>,
    ) {
        if !work.take() {
            return;
        }

        let mut plans: Vec<_> = self
            .units
            .iter()
            .zip(masks.iter())
            .map(|(g, &m)| Plan::new(g, m))
            .collect();

        let mut supply: Vec<_> = (0..self.demand.len()).map(|_| None).collect();

        for &i in order {
            if (work.stop)() {
                return;
            }

            self.replace(&mut plans, i, penalty, &mut supply);
        }

        self.exchange_pairs(&mut plans, choices, 4, work);

        for (mask, plan) in masks.iter_mut().zip(plans) {
            *mask = plan.mask;
        }
    }

    // Fix both neighboring outputs and clear a single period by bisection
    // on marginal cost. Every sweep preserves the ramp limits.
    fn balance(&self, plan: &[Plan], size: usize) -> Option<Vec<f64>> {
        let output = plan.iter().map(|p| p.cap.clone()).collect();
        self.balance_from(plan, size, output)
    }

    fn balance_from(
        &self,
        plan: &[Plan],
        size: usize,
        mut output: Vec<Vec<f64>>,
    ) -> Option<Vec<f64>> {
        let h = self.demand.len();
        let mut online = Vec::with_capacity(plan.len());

        for pass in 0..4 {
            for j in 0..h {
                let t = if pass % 2 == 0 { j } else { h - 1 - j };
                let mut target = self.demand[t];
                let mut high = 0_f64;

                online.clear();

                for (i, (g, z)) in self.units.iter().zip(plan).enumerate() {
                    if !z.on(t) {
                        continue;
                    }

                    target -= g.low;
                    let p = &output[i];
                    let mut lo = g.minimum(t);
                    let mut hi = z.cap[t];

                    if t > 0 {
                        lo = lo.max(p[t - 1] - g.fall);
                        hi = hi.min(p[t - 1] + g.rise);
                    }
                    if t + 1 < h {
                        lo = lo.max(p[t + 1] - g.rise);
                        hi = hi.min(p[t + 1] + g.fall);
                    }

                    high = high.max((g.linear + g.square) / g.range);
                    online.push((i, lo, hi, g.linear / g.range, g.supply_slope()));
                }

                let mut low = 0_f64;

                for _ in 0..56 {
                    let mid = low.midpoint(high);
                    let total = online
                        .iter()
                        .map(|&(_, l, h, b, s)| ((mid - b) * s).min(h).max(l))
                        .sum::<f64>();

                    if total > target {
                        high = mid;
                    } else {
                        low = mid;
                    }
                }

                let mut sum = 0.;

                for &(i, l, h, b, s) in &online {
                    let q = ((low - b) * s).min(h).max(l);
                    output[i][t] = q;
                    sum += q;
                }
                if pass == 3 && (sum - target).abs() > 1e-8 {
                    return None;
                }
            }
        }

        let mut x = vec![0.; size];

        for ((g, z), p) in self.units.iter().zip(plan).zip(output) {
            let mut prev = g.initial;

            for (t, c) in g.cells.iter().enumerate() {
                if z.on(t) {
                    let q = p[t] / g.range;
                    x[c.gate] = 1.;
                    x[c.capacity] = 1.;
                    x[c.start] = f64::from(!prev);
                    x[c.charge] = x[c.start] * g.fee;
                    x[c.flow] = q;
                    x[c.epi] = 0.5 * q * q;
                }
                prev = z.on(t);
            }
        }
        Some(x)
    }

    // The response at the best prices can be slightly short of demand.
    // Move toward the upper envelope by a common fraction to preserve all
    // ramps and supply at least the load before the balancing sweeps.
    fn cover_loads(&self, plans: &[Plan], output: &mut [Vec<f64>]) {
        let mut fraction = 0_f64;

        for (t, &load) in self.demand.iter().enumerate() {
            let mut shortfall = load;
            let mut spare = 0.;

            for ((g, z), q) in self.units.iter().zip(plans).zip(output.iter()) {
                if z.on(t) {
                    shortfall -= g.low + q[t];
                    spare += z.cap[t] - q[t];
                }
            }

            if spare > 0. {
                fraction = fraction.max(shortfall / spare);
            }
        }

        for (plan, power) in plans.iter().zip(output) {
            for (q, &cap) in power.iter_mut().zip(&plan.cap) {
                *q += fraction.min(1.) * (cap - *q);
            }
        }
    }

    fn clear_schedule(
        &self,
        masks: &[u64],
        step: f64,
        target: f64,
        size: usize,
        work: &mut Work<'_>,
    ) -> Option<(f64, Option<Vec<f64>>)> {
        if !work.take() {
            return None;
        }

        if !self.covers_loads(masks) {
            return Some((target, None));
        }

        let plans: Vec<_> = self
            .units
            .iter()
            .zip(masks)
            .map(|(g, &m)| Plan::new(g, m))
            .collect();

        let prices = self
            .demand
            .iter()
            .enumerate()
            .map(|(t, &load)| {
                let curve = Supply::new(&self.units, &plans, t);
                let k = curve.segments.partition_point(|s| s.volume <= load);

                curve
                    .segments
                    .get(k.saturating_sub(1))
                    .map_or(0., |s| s.price + (load.min(curve.max) - s.volume) / s.slope)
            })
            .collect();

        let (lower, mut output) = self.fixed_prices(masks, prices, step, target, work)?;

        if lower >= target || !work.take() {
            return Some((lower, None));
        }

        self.cover_loads(&plans, &mut output);
        Some((lower, self.balance_from(&plans, size, output)))
    }

    // Clearing individual periods can stall on a chain of tight ramps.
    // Keep the checked commitment and transfer blocks of power instead.
    fn redispatch(&self, x: &[f64], work: &mut Work<'_>) -> Option<Vec<f64>> {
        let mut output = Vec::with_capacity(self.units.len());
        let mut caps = Vec::with_capacity(self.units.len());

        for unit in &self.units {
            let mut mask = 0;
            let mut power = Vec::with_capacity(unit.cells.len());

            for (t, cell) in unit.cells.iter().enumerate() {
                if x[cell.gate] == 1. {
                    mask |= 1 << t;
                }
                power.push(x[cell.flow] * unit.range);
            }
            caps.push(unit.envelope(mask));
            output.push(power);
        }

        let mut changed = false;
        let mut starts: Vec<_> = self
            .units
            .iter()
            .enumerate()
            .map(|(i, g)| TransferStarts::new(g, &output[i], &caps[i]))
            .collect();

        for _ in 0..16 {
            if !work.take() {
                break;
            }

            let mut moved = false;

            for (i, a) in self.units.iter().enumerate() {
                if (work.stop)() {
                    return None;
                }

                let (left, right) = output.split_at_mut(i + 1);

                for (j, q) in right.iter_mut().enumerate() {
                    let k = i + 1 + j;
                    let candidates = starts[i].against(starts[k]);

                    if candidates != 0
                        && transfer(
                            a,
                            &mut left[i],
                            &caps[i],
                            &self.units[k],
                            q,
                            &caps[k],
                            candidates,
                        )
                    {
                        moved = true;
                        starts[i] = TransferStarts::new(a, &left[i], &caps[i]);
                        starts[k] = TransferStarts::new(&self.units[k], q, &caps[k]);
                    }
                }
            }
            if !moved {
                break;
            }

            changed = true;
        }

        if !changed || (work.stop)() {
            return None;
        }

        let mut candidate = x.to_vec();

        for (unit, power) in self.units.iter().zip(output) {
            for (cell, q) in unit.cells.iter().zip(power) {
                let w = q / unit.range;
                candidate[cell.flow] = w;
                candidate[cell.epi] = 0.5 * w * w;
            }
        }
        Some(candidate)
    }

    pub(super) fn search(
        &self,
        p: &Problem,
        ints: &[usize],
        tol: f64,
        work: &mut Work<'_>,
    ) -> (Option<Vec<f64>>, Option<f64>) {
        // Check a schedule with every available unit online before spending
        // the time budget on prices. Fixed startup delays still apply.
        let mut point = None;
        let mut value = f64::INFINITY;

        if work.limit > 1 && work.take() {
            let all = (1_u64 << self.demand.len()) - 1;
            let plans: Vec<_> = self
                .units
                .iter()
                .map(|g| {
                    let mask = if g.initial {
                        all
                    } else {
                        all & (u64::MAX << g.hold)
                    };
                    Plan::new(g, mask)
                })
                .collect();

            if let Some(x) = self.balance(&plans, p.num_vars())
                && let Some(pt) = lift(p, ints, x, tol)
            {
                value = pt.objective;
                point = Some(pt.x);
            }
        }
        let Some(mut prices) = self.prices(work) else {
            return (point, None);
        };
        let startup_price = prices.center[0];
        let mut bound = Some((prices.lower + p.offset()).next_down());
        let init: Vec<_> = self
            .units
            .iter()
            .zip(prices.masks)
            .map(|(g, m)| Plan::new(g, m))
            .collect();

        let scale = self
            .units
            .iter()
            .map(|g| (g.fixed + g.linear + g.square) / (g.range + g.low))
            .fold(0., f64::max);

        let mut choices = prices.choices;
        let mut best = init.clone();
        let mut order: Vec<_> = (0..best.len()).collect();
        let mut seed = 1_u64;
        let mut draw = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as usize
        };

        // Compare new commitments at the same stage of dispatch. Keep
        // their ranking separate from the checked, refined incumbent.
        let mut score = value;
        let polish = |x: &[f64], work: &mut Work<'_>| {
            if work.nodes >= work.limit || (work.stop)() {
                return None;
            }

            self.redispatch(x, work)
                .and_then(|candidate| lift(p, ints, candidate, tol))
        };

        // Protect the original 24 trials and the bound pass before
        // spending any remaining budget on alternative commitments.
        const FIRST_TRIALS: usize = 24;
        for trial in 0..64 {
            if trial == FIRST_TRIALS {
                let lower = self
                    .initial_bound(prices.center.clone(), work)
                    .map_or(prices.lower, |b| prices.lower.max(b));

                if let Some(x) = &point
                    && let Some(pt) = polish(x, work)
                    && pt.objective < value
                {
                    value = pt.objective;
                    point = Some(pt.x);
                }

                let lower = self
                    .reprice(&mut prices.center, prices.step, Demand::Relaxed, work)
                    .map_or(lower, |b| lower.max(b));
                bound = Some((lower + p.offset()).next_down());
            }

            if trial >= FIRST_TRIALS
                && value.is_finite()
                && bound.is_some_and(|b| b <= value && value - b <= tol * value.abs().max(1.))
            {
                break;
            }

            let mut plan = if trial % 3 == 0 {
                init.clone()
            } else {
                best.clone()
            };

            if trial % 3 == 2 {
                for &j in order.iter().take(plan.len().div_ceil(12)) {
                    plan[j] = init[j].clone();
                }
            }

            let mut supply: Vec<_> = (0..self.demand.len()).map(|_| None).collect();

            for pass in 0..6 {
                if !work.take() {
                    return (point, bound);
                }

                for j in (1..order.len()).rev() {
                    order.swap(j, draw() % (j + 1));
                }

                let penalty = if pass > 0 {
                    scale * 1e4
                } else if trial == 0 {
                    scale * 5.
                } else {
                    scale * (1.25 + (draw() % 500) as f64 * 0.01)
                };

                let mut changed = false;

                for &i in &order {
                    if (work.stop)() {
                        return (point, bound);
                    }

                    changed |= self.replace(&mut plan, i, penalty, &mut supply);
                }
                if !changed && pass > 0 {
                    break;
                }
            }
            for (pool, z) in choices.iter_mut().zip(&plan) {
                if pool.len() < 24 && !pool.contains(&z.mask) {
                    pool.push(z.mask);
                }
            }
            self.exchange_pairs(&mut plan, &choices, 12, work);

            if (work.stop)() {
                break;
            }

            let mut candidate = self.balance(&plan, p.num_vars());

            if candidate.is_none()
                && point.is_none()
                && self.swap_plans(&mut plan, &order)
                && work.take()
            {
                candidate = self.balance(&plan, p.num_vars());
            }

            if let Some(mut pt) = candidate.and_then(|x| lift(p, ints, x, tol))
                && pt.objective < score
            {
                score = pt.objective;

                if trial >= FIRST_TRIALS
                    && let Some(improved) = polish(&pt.x, work)
                    && improved.objective < pt.objective
                {
                    pt = improved;
                }
                if pt.objective < value {
                    value = pt.objective;
                    point = Some(pt.x);
                }

                best = plan;
            }
        }

        let mut proposal = Vec::new();

        if let Some(lower) = bound
            && value.is_finite()
            && value - lower > tol * value.abs().max(1.)
        {
            // Bounding half the open gap gives a useful pruning cutoff
            // even when a complete cover would exceed the work limit.
            let target = (value.midpoint(lower) - p.offset()).next_up();
            let peak = self.peak_bound(&prices.center, startup_price, target, work);
            let joint = self.reprice(&mut prices.center, prices.step, Demand::InitialCover, work);

            let refined =
                joint.and_then(|_| self.peak_bound(&prices.center, startup_price, target, work));

            for estimate in [peak, joint, refined].into_iter().flatten() {
                bound = bound.map(|b| b.max((estimate + p.offset()).next_down()));
            }

            // Ask the joint cover for half the remaining gap. Keep each
            // completed estimate if building its tables hits a limit.
            if let Some(b) = bound
                && value - b > tol * value.abs().max(1.)
            {
                let target = (b.midpoint(value) - p.offset()).next_up();

                if let Some(lower) =
                    self.capacity_bound(&prices.center, startup_price, target, work, &mut proposal)
                {
                    bound = Some(b.max((lower + p.offset()).next_down()));
                }
            }
        }

        if let Some(x) = &point
            && bound.is_some_and(|b| value - b > tol * value.abs().max(1.))
            && work.nodes < work.limit
            && !(work.stop)()
        {
            let mut masks: Vec<_> = self
                .units
                .iter()
                .map(|g| {
                    g.cells
                        .iter()
                        .enumerate()
                        .filter(|(_, c)| x[c.gate] == 1.)
                        .fold(0, |mask, (t, _)| mask | (1 << t))
                })
                .collect();

            let mut refine = |masks: &[u64], value: &mut f64, work: &mut Work<'_>| {
                let target = (*value - p.offset()).next_up();
                let (lower, candidate) =
                    self.clear_schedule(masks, prices.step, target, p.num_vars(), work)?;

                if let Some(mut pt) = candidate.and_then(|x| lift(p, ints, x, tol)) {
                    if let Some(improved) = polish(&pt.x, work)
                        && improved.objective < pt.objective
                    {
                        pt = improved;
                    }

                    if pt.objective < *value {
                        *value = pt.objective;
                        point = Some(pt.x);
                    }
                }

                Some(lower)
            };

            // The incumbent's own bound is conditional on its masks.
            // A global bound must also account for every other schedule.
            refine(&masks, &mut value, work);

            // The projected cover can already suggest the optimum.
            // Verify its commitment before trying more local exchanges.
            if !proposal.is_empty()
                && proposal != masks
                && bound.is_some_and(|b| value - b > tol * value.abs().max(1.))
            {
                if !self.covers_loads(&proposal) {
                    self.repair_proposal(&mut proposal, &order, scale * 1e4, &choices, work);
                }

                let previous = value;
                refine(&proposal, &mut value, work);

                if value < previous {
                    masks = proposal;
                }
            }

            // One shutdown can require two simultaneous starts. Check
            // this larger neighborhood only around the best commitment.
            let mut plan: Vec<_> = self
                .units
                .iter()
                .zip(&masks)
                .map(|(g, &mask)| Plan::new(g, mask))
                .collect();

            for _ in 0..5 {
                if bound.is_some_and(|b| value - b <= tol * value.abs().max(1.))
                    || !work.take()
                    || !self.exchange(&mut plan, &choices, work.stop, Exchange::Triple)
                {
                    break;
                }

                self.exchange_pairs(&mut plan, &choices, 4, work);

                let trial: Vec<_> = plan.iter().map(|z| z.mask).collect();
                let previous = value;
                refine(&trial, &mut value, work);

                if value >= previous {
                    break;
                }
            }

            if let Some(b) = bound
                && value - b > tol * value.abs().max(1.)
            {
                let gap = (b - p.offset()).next_down()..(value - p.offset()).next_up();

                if let Some(lower) = self.complete_bound(
                    &prices.center,
                    startup_price,
                    gap,
                    work,
                    &mut |masks, work| refine(masks, &mut value, work),
                ) {
                    bound = Some(b.max((lower + p.offset()).next_down()));
                }
            }
        }

        (point, bound)
    }
}

// A block can start only if its first output can move away from
// minimum or maximum without violating the previous ramp. Interior
// ramps need no test here. Both adjacent outputs move together.
#[derive(Clone, Copy)]
struct TransferStarts {
    up: u64,
    down: u64,
}

impl TransferStarts {
    fn new(g: &Unit, output: &[f64], cap: &[f64]) -> Self {
        let mut up = 0;
        let mut down = 0;

        for (t, &x) in output.iter().enumerate() {
            if x < cap[t] && (t == 0 || output[t - 1] - x + g.rise > 0.) {
                up |= 1 << t;
            }
            if x > g.minimum(t) && (t == 0 || output[t - 1] - x - g.fall < 0.) {
                down |= 1 << t;
            }
        }
        Self { up, down }
    }

    fn against(self, other: Self) -> u64 {
        (self.up & other.down) | (self.down & other.up)
    }
}

// Add delta to p and subtract it from q throughout [start,end). This
// preserves the load and all interior ramps. Clip the one-dimensional
// quadratic minimizer by each output range and the two boundary ramps.
fn transfer(
    a: &Unit,
    p: &mut [f64],
    cap_a: &[f64],
    b: &Unit,
    q: &mut [f64],
    cap_b: &[f64],
    mut starts: u64,
) -> bool {
    let (ca, cb) = (a.supply_slope().recip(), b.supply_slope().recip());
    let mut gain = 0.;
    let mut best = None;

    while starts != 0 {
        let start = starts.trailing_zeros() as usize;
        starts &= starts - 1;

        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);

        if start > 0 {
            let prev = p[start - 1] - p[start];
            let other = q[start] - q[start - 1];
            lo = (prev - a.fall).max(other - b.rise);
            hi = (prev + a.rise).min(other + b.fall);
        }

        let mut gradient = 0.;

        for t in start..p.len() {
            lo = lo.max(a.minimum(t) - p[t]).max(q[t] - cap_b[t]);
            hi = hi.min(cap_a[t] - p[t]).min(q[t] - b.minimum(t));

            if lo >= hi {
                break;
            }

            gradient += a.linear / a.range + ca * p[t] - b.linear / b.range - cb * q[t];
            let (mut l, mut u) = (lo, hi);

            if t + 1 < p.len() {
                let next = p[t + 1] - p[t];
                let other = q[t] - q[t + 1];
                l = l.max(next - a.rise).max(other - b.fall);
                u = u.min(next + a.fall).min(other + b.rise);
            }
            if l >= u {
                continue;
            }

            let curvature = (ca + cb) * (t + 1 - start) as f64;
            let delta = (-gradient / curvature).clamp(l, u);
            let saving = -delta * (gradient + 0.5 * curvature * delta);

            if saving > gain {
                gain = saving;
                best = Some((start..=t, delta));
            }
        }
    }

    let Some((range, delta)) = best else {
        return false;
    };

    for t in range {
        p[t] += delta;
        q[t] -= delta;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::super::generator;
    use super::{Fleet, Plan, Supply, TransferStarts, transfer};

    #[test]
    fn repair_supplies_loads_missing_from_a_seven_hour_cover() {
        let fleet = Fleet {
            units: vec![generator(9, false, 0)],
            demand: vec![1.; 9],
        };

        // Two legal runs supply all seven selected loads. Only one
        // continuous run can also serve the two unpriced middle hours.
        let mut masks = [0b1_1110_0111];
        assert!(!fleet.covers_loads(&masks));

        let mut work = super::Work {
            nodes: 0,
            limit: 0,
            stop: &|| false,
        };

        fleet.repair_proposal(&mut masks, &[0], 100., &[Vec::new()], &mut work);
        assert_eq!(masks, [0b1_1110_0111]);

        work.limit = 8;
        fleet.repair_proposal(&mut masks, &[0], 100., &[Vec::new()], &mut work);
        assert_eq!(masks, [0b1_1111_1111]);
        assert!(fleet.covers_loads(&masks));
    }

    #[test]
    fn paired_transfer_moves_tight_ramps_together() {
        let mut a = generator(3, true, 3);
        let mut b = generator(3, true, 3);

        for unit in [&mut a, &mut b] {
            unit.from = 1.;
            unit.to = 2.;
        }
        b.linear = 44.;
        let caps = a.envelope(0b111);
        let mut left = [1., 2., 3.];
        let mut right = left;

        // Both generators rise at the limit. Moving only one period
        // would violate one of those ramps.
        let active =
            TransferStarts::new(&a, &left, &caps).against(TransferStarts::new(&b, &right, &caps));

        assert_eq!(active, 1);
        assert!(transfer(
            &a, &mut left, &caps, &b, &mut right, &caps, active
        ));
        assert_eq!(left, [2., 3., 4.]);
        assert_eq!(right, [0., 1., 2.]);
        let active =
            TransferStarts::new(&a, &left, &caps).against(TransferStarts::new(&b, &right, &caps));

        assert!(!transfer(
            &a, &mut left, &caps, &b, &mut right, &caps, active
        ));
    }

    #[test]
    fn block_transfers_match_all_starting_hours() {
        let a = generator(3, true, 3);
        let mut b = generator(3, true, 3);
        b.linear = 8.;
        let cap = a.envelope(0b111);

        let runs: Vec<_> = (0..125)
            .map(|n| [(n % 5) as f64, (n / 5 % 5) as f64, (n / 25) as f64])
            .filter(|p| {
                p[0] >= a.minimum(0)
                    && p[0] <= cap[0]
                    && p.windows(2).all(|pair| (pair[0] - pair[1]).abs() <= 1.)
            })
            .collect();

        for &p in &runs {
            for &q in &runs {
                let active =
                    TransferStarts::new(&a, &p, &cap).against(TransferStarts::new(&b, &q, &cap));

                let shift = |starts| {
                    let mut left = p;
                    let mut right = q;
                    let moved = transfer(&a, &mut left, &cap, &b, &mut right, &cap, starts);
                    (moved, left, right)
                };

                assert_eq!(shift(active), shift(0b111));
            }
        }
    }

    #[test]
    fn replacement_prices_match_direct_runs_at_shutdown_crossings() {
        let demand = vec![1.7, 3.2, 4.7, 2.1, 0.1, 0., 1.4, 3.6];
        let h = demand.len();
        let penalty = 100.;

        for (initial, hold) in [
            (false, 0),
            (false, 3),
            (false, h),
            (true, 0),
            (true, 3),
            (true, h),
        ] {
            for fall in [0.5, 1., 1.25, 4., 8.] {
                let mut g = generator(h, initial, hold);
                g.fall = fall;

                // With no other supplier, any imbalance pays the penalty.
                // Price each interval directly from its two ramp limits.
                let (_, expected) = g.plan(|a, b, started| {
                    let mut cost = if started { 0. } else { g.fee };

                    for (t, &load) in demand.iter().enumerate().take(b).skip(a) {
                        let mut cap = g.range.min(g.forward(a, t, started));

                        if b < h {
                            cap = cap.min(fall * (b - 1 - t) as f64);
                        }
                        if cap < g.minimum(t) {
                            return f64::INFINITY;
                        }

                        let q = (load - g.low).clamp(g.minimum(t), cap);
                        let x = q / g.range;
                        cost += g.fixed
                            + (g.linear + g.square * x * 0.5) * x
                            + penalty * (load - g.low - q).abs()
                            - penalty * load;
                    }
                    cost
                });

                let mut plans = [Plan::new(&g, 0)];
                let fleet = Fleet {
                    units: vec![g],
                    demand: demand.clone(),
                };

                let mut cache: Vec<_> = (0..h).map(|_| None).collect();
                fleet.replace(&mut plans, 0, penalty, &mut cache);
                assert_eq!(
                    plans[0].mask, expected,
                    "initial {initial}, hold {hold}, fall {fall}"
                );
            }
        }
    }

    #[test]
    fn excluding_a_unit_removes_both_endpoints_and_its_minimum() {
        let mut units = [generator(2, true, 2), generator(2, true, 2)];
        units[0].from = 0.;
        units[0].to = 2.;
        units[1].from = 0.;
        units[1].to = 4.;
        units[1].low = 2.;
        units[1].linear = 8.;
        units[1].square = 8.;
        let plans = units.each_ref().map(|g| Plan::new(g, 3));
        let supply = Supply::new(&units, &plans, 0);

        // Unit 1 alone supplies 2 to 6 at marginal prices 2 to 4.
        let second = supply.without(&units[0], &plans[0], 0, 10.);
        assert_eq!(second.cost(1.), 10.);
        assert_eq!(second.cost(2.), 0.);
        assert_eq!(second.cost(4.), 5.);
        assert_eq!(second.cost(7.), 22.);

        // Reusing the endpoints must permit either exclusion.
        let first = supply.without(&units[1], &plans[1], 0, 10.);
        assert_eq!(first.cost(0.), 10.);
        assert_eq!(first.cost(1.), 0.);
        assert_eq!(first.cost(2.), 1.5);
        assert_eq!(first.cost(4.), 14.);
    }

    #[test]
    fn residual_costs_match_explicit_dispatch_at_shared_breakpoints() {
        let mut units = [
            generator(5, true, 0),
            generator(5, true, 0),
            generator(5, true, 0),
            generator(5, false, 0),
        ];

        units[1].square = 8.;
        units[2].linear = 12.;
        units[3].linear = 6.;
        let plans = [31, 31, 7, 28]
            .into_iter()
            .zip(&units)
            .map(|(mask, g)| Plan::new(g, mask))
            .collect::<Vec<_>>();

        for t in 0..5 {
            let supply = Supply::new(&units, &plans, t);

            for (i, unit) in units.iter().enumerate() {
                let residual = supply.without(unit, &plans[i], t, 10.);

                for step in 0..=32 {
                    let price = f64::from(step) / 4.;
                    let mut demand = 0.;
                    let mut expected = 0.;

                    for (j, g) in units.iter().enumerate() {
                        if i == j || !plans[j].on(t) {
                            continue;
                        }

                        let base = g.linear / g.range;
                        let lo = g.minimum(t);
                        let q = ((price - base) * g.supply_slope()).clamp(lo, plans[j].cap[t]);

                        demand += g.low + q;
                        expected += (q - lo) * (base + 0.5 * (q + lo) / g.supply_slope());
                    }

                    let cost = residual.cost(demand);
                    let extra = ((price - unit.linear / unit.range) * unit.supply_slope()).max(0.);
                    let share = residual.share(demand + extra, unit);

                    assert!(
                        (cost - expected).abs() < 1e-10,
                        "hour {t}, omit {i}, price {price}, cost {cost} vs {expected}"
                    );
                    assert!(
                        (share - extra).abs() < 1e-10,
                        "hour {t}, omit {i}, price {price}, share {share} vs {extra}"
                    );
                }
            }
        }
    }
}
