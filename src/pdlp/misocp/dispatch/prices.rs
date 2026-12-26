//! Relax the power balances with one price per period. Each unit chooses
//! its own on intervals. Start with reachable ranges, then tighten the
//! final lower bound by pricing the ramps within each interval.

use super::{Fleet, Pricing, Unit, Work};

mod capacity;
mod fixed;
mod peak;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Ramps(Demand),
    Bound,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Demand {
    Relaxed,
    InitialCover,
}

struct Plane {
    slope: Vec<f64>,
    intercept: f64,
    weight: f64,
}

// Maximize the lower envelope of past affine majorants minus a quadratic
// penalty for moving far from the best prices. The dual variables form a
// simplex. A pairwise transfer solves one line of that small QP exactly.
fn next(planes: &mut Vec<Plane>, center: &[f64], step: f64) -> Vec<f64> {
    let mut trial = center.to_vec();

    for plane in &*planes {
        for (x, g) in trial.iter_mut().zip(&plane.slope) {
            *x += step * plane.weight * g;
        }
    }

    for _ in 0..96 {
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut to, mut from) = (0, 0);

        for (i, p) in planes.iter().enumerate() {
            let v = p.intercept + dot(&trial, &p.slope);

            if v < low {
                low = v;
                to = i;
            }
            if v > high && p.weight > 0. {
                high = v;
                from = i;
            }
        }
        if high <= low || from == to {
            break;
        }

        let norm = planes[to]
            .slope
            .iter()
            .zip(&planes[from].slope)
            .map(|(x, y)| (x - y).powi(2))
            .sum::<f64>();
        let amount = planes[from].weight.min((high - low) / (step * norm));
        planes[from].weight -= amount;
        planes[to].weight += amount;

        for ((x, a), b) in trial
            .iter_mut()
            .zip(&planes[to].slope)
            .zip(&planes[from].slope)
        {
            *x += step * amount * (a - b);
        }
    }

    planes.retain(|p| p.weight > 0.);

    trial
}

// At a crossing, clip(b - s) = clip(a + s) + limit. Only the tighter
// of the two upper bounds can clip at that point. The same holds for
// the lower bounds. Round reach outward as in the startup envelope so
// a one-ulp excess cannot force a large shift between saturated outputs.
fn shift(a: f64, (lo, hi): (f64, f64), b: f64, (min, max): (f64, f64), limit: f64) -> f64 {
    let midpoint = (b - a - limit) * 0.5;
    let step = if max > (hi + limit.next_up()).next_up() {
        midpoint.max(b - hi - limit)
    } else {
        midpoint.min(max - a - limit)
    };

    let step = if min > (lo + limit.next_up()).next_up() {
        step.max(min - a - limit)
    } else {
        step.min(b - lo - limit)
    };
    step.max(0.)
}

impl Unit {
    // Price adjacent ramps within one proposed on interval. A positive
    // multiplier charges an increase, a negative one charges a decrease.
    // For a fixed edge all other multipliers give two clipped linear
    // supply curves. Move their prices until the difference hits the ramp.
    fn shifts(&self, prices: &[f64], bounds: &[(f64, f64)]) -> Vec<f64> {
        let slope = self.supply_slope();

        let mut shifts = vec![0.; prices.len() + 1];
        let supply =
            |i: usize, change: f64| (prices[i] + change - self.linear / self.range) * slope;

        for _ in 0..32 {
            let mut changed = false;

            for i in 1..prices.len() {
                let a = supply(i - 1, -shifts[i - 1]);
                let b = supply(i, shifts[i + 1]);
                let (l, h) = bounds[i - 1];
                let (low, high) = bounds[i];
                let diff = b.clamp(low, high) - a.clamp(l, h);
                let step = if diff > self.rise {
                    shift(a, bounds[i - 1], b, bounds[i], self.rise)
                } else if diff < -self.fall {
                    -shift(b, bounds[i], a, bounds[i - 1], self.fall)
                } else {
                    0.
                };

                let new = step / slope;
                changed |= shifts[i] != new;
                shifts[i] = new;
            }
            if !changed {
                break;
            }
        }

        shifts
    }

    fn ramp_bound(&self, prices: &[f64], bounds: &[(f64, f64)]) -> f64 {
        let shifts = self.shifts(prices, bounds);
        self.tangent_bound(prices, bounds, &shifts)
    }

    fn tangent_bound(&self, prices: &[f64], bounds: &[(f64, f64)], shifts: &[f64]) -> f64 {
        let mut total = 0.;

        for (i, &(lo, hi)) in bounds.iter().enumerate() {
            let change = shifts[i];
            let price = ((prices[i] + shifts[i + 1]).next_up() - change).next_up();
            let w = ((price * self.range - self.linear) / self.square)
                .clamp(lo / self.range, hi / self.range);

            let penalty = (change * self.rise.next_up())
                .max(-change * self.fall)
                .next_up();

            total = (total + self.lower(price, w, lo, hi)).next_down();
            total = (total - penalty).next_down();
        }
        total
    }

    // At a proposed fractional output w, use a tangent to the switched
    // cost. Its minimum on the outward-rounded interval is a lower bound
    // even if the price or the proposed output is far from optimal.
    fn lower(&self, price: f64, w: f64, lo: f64, hi: f64) -> f64 {
        let k = std::f64::consts::SQRT_2;
        let q = (self.square / (k * k).next_up()).next_down();
        let base = (-price).mul_add(self.low, self.fixed).next_down();
        let slope = (-price).mul_add(self.range, self.linear).next_down();
        let tangent = (2. * q).mul_add(w, slope).next_down();
        let intercept = (-q).mul_add((w * w).next_up(), base).next_down();
        let end = if tangent < 0. {
            (hi / self.range).next_up()
        } else {
            (lo / self.range).next_down()
        };
        tangent.mul_add(end, intercept).next_down()
    }

    fn estimate(&self, price: f64, w: f64) -> f64 {
        self.fixed + (self.linear + self.square * 0.5 * w) * w - price * (self.low + self.range * w)
    }

    // The prices change each pass, but the per-period output limits
    // stay fixed. Reuse both the ramp distances and the pricing buffers.
    fn envelope_prices(&self) -> impl FnMut(&[f64]) -> (f64, u64) {
        let h = self.cells.len();
        let minimum: Vec<_> = (0..h).map(|t| self.minimum(t)).collect();
        let initial: Vec<_> = (0..h)
            .map(|t| self.range.min(self.forward(0, t, true)))
            .collect();

        let rise: Vec<_> = (0..h)
            .map(|d| self.forward(0, d, false))
            .take_while(|&v| v < self.range)
            .collect();

        let fall: Vec<_> = (0..h)
            .map(|d| (d as f64 * self.fall).next_up())
            .take_while(|&v| v < self.range)
            .collect();

        // For each possible run length, count the final periods where
        // shutdown is tighter than startup. This depends on the ramps,
        // so all price proposals can share the same two tables.
        let tails = |caps: &[f64]| -> Vec<_> {
            (0..=h)
                .map(|len| {
                    (0..len.min(fall.len()))
                        .take_while(|&d| {
                            let cap = caps.get(len - 1 - d).copied().unwrap_or(self.range);
                            fall[d] < cap
                        })
                        .count()
                })
                .collect()
        };

        let startup_tail = tails(&rise);
        let initial_tail = tails(&initial);
        let mut table = Vec::with_capacity((1 + rise.len() + fall.len()) * h);

        let mut prefix = vec![0.; h + 1];

        let mut wanted = vec![0.; h];

        move |prices| {
            for (w, &v) in wanted.iter_mut().zip(prices) {
                *w = ((v * self.range - self.linear) / self.square).clamp(0., 1.);
            }

            let cost = |t: usize, hi: f64| {
                let lo = minimum[t];

                if lo > hi || hi < 0. {
                    return f64::INFINITY;
                }

                let w = wanted[t].min(hi / self.range).max(lo / self.range);
                self.estimate(prices[t], w)
            };

            table.clear();

            for &cap in std::iter::once(&self.range).chain(&rise).chain(&fall) {
                for t in 0..h {
                    table.push(cost(t, cap));
                }
            }

            let shutdown = &table[(1 + rise.len()) * h..];
            let mut current = None;

            self.plan(|start, end, was_on| {
                // All runs beginning together share the same prefix before
                // the shutdown ramp binds. Keep the original addition order.
                if current != Some(start) {
                    current = Some(start);
                    prefix[start] = 0.;

                    for t in start..h {
                        let period = if was_on {
                            cost(t, initial[t])
                        } else if t - start < rise.len() {
                            table[(1 + t - start) * h + t]
                        } else {
                            table[t]
                        };

                        prefix[t + 1] = prefix[t] + period;
                    }
                }

                let first = if end == h {
                    end
                } else if was_on {
                    end - initial_tail[end]
                } else {
                    end - startup_tail[end - start]
                };

                let mut value = prefix[first];

                for t in first..end {
                    value += shutdown[(end - 1 - t) * h + t];
                }

                if was_on {
                    value
                } else {
                    (value + self.fee).next_down()
                }
            })
        }
    }

    fn price(&self, prices: &[f64], mode: Mode) -> (f64, u64) {
        self.price_intervals(prices, mode, |_, _, _| {})
    }

    fn price_intervals(
        &self,
        prices: &[f64],
        mode: Mode,
        first: impl FnMut(usize, f64, u64),
    ) -> (f64, u64) {
        self.intervals(self.interval_cost(prices, mode), first)
    }

    fn interval_cost<'a>(
        &'a self,
        prices: &'a [f64],
        mode: Mode,
    ) -> impl FnMut(usize, usize, bool, f64) -> f64 + 'a {
        let h = prices.len();

        // A start or shutdown cap depends only on distance to the
        // boundary. Reuse its outward rounding across all intervals.
        struct Period {
            desired: f64,
            minimum: f64,
            initial: f64,
            rise: f64,
            fall: f64,
        }

        let periods: Vec<_> = prices
            .iter()
            .enumerate()
            .map(|(t, &v)| Period {
                desired: ((v * self.range - self.linear) / self.square).clamp(0., 1.),
                minimum: self.minimum(t),
                initial: self.forward(0, t, true),
                rise: self.forward(0, t, false),
                fall: (self.fall * t as f64).next_up(),
            })
            .collect();

        // A later shutdown never changes the costs or ramp tests
        // before the tail where its capacity can bind. Extend that
        // prefix as the end of the run advances.
        #[derive(Default)]
        struct Prefix {
            start: usize,
            initial: bool,
            end: usize,
            previous: f64,
            ramp: bool,
            value: f64,
        }

        let tail = periods.iter().take_while(|p| p.fall < self.range).count();
        let mut saved = Prefix::default();
        let mut bounds = Vec::with_capacity(h);

        move |start: usize, end: usize, initial: bool, cutoff: f64| {
            let tail_start = end.saturating_sub(tail).max(start);

            if saved.start != start || saved.initial != initial || saved.end > tail_start {
                saved = Prefix {
                    start,
                    initial,
                    end: start,
                    ..Prefix::default()
                };
            }

            bounds.truncate(saved.end - start);

            let mut ramp = saved.ramp;
            let mut prev = saved.previous;
            let mut value = saved.value;

            for t in saved.end..end {
                let lo = periods[t].minimum;
                let mut hi = self.range.min(if initial {
                    periods[t].initial
                } else {
                    periods[t - start].rise
                });

                if end < h {
                    hi = hi.min(periods[end - 1 - t].fall);
                }
                if lo > hi || hi < 0. {
                    return f64::INFINITY;
                }
                let w = periods[t].desired.min(hi / self.range).max(lo / self.range);

                bounds.push((lo, hi));

                let q = w * self.range;
                ramp |= t > start && (q - prev > self.rise || prev - q > self.fall);
                prev = q;

                if mode == Mode::Bound {
                    value = (value + self.lower(prices[t], w, lo, hi)).next_down();
                } else {
                    value += self.estimate(prices[t], w);
                }

                if t + 1 == tail_start {
                    saved.end = tail_start;
                    saved.previous = prev;
                    saved.ramp = ramp;
                    saved.value = value;
                }
            }

            // Every checked interval has its own rounded tangent bound.
            // A cutoff can skip tightening that bound, never the interval
            // itself. The first run can be needed to cover startup demand.
            let fee = if initial { 0. } else { self.fee };
            let first = start == 0 && mode != Mode::Ramps(Demand::Relaxed);

            if ramp && (first || value + fee < cutoff) {
                value = value.max(self.ramp_bound(&prices[start..end], &bounds));
            }
            if initial {
                value
            } else {
                (value + self.fee).next_down()
            }
        }
    }

    // Price proposals use the output at the shifted marginal prices.
    // The returned cost and load mismatch affect the next proposal only.
    fn response(&self, prices: &[f64], mismatch: &mut [f64]) -> f64 {
        let (cost, mask) = self.price(prices, Mode::Ramps(Demand::Relaxed));
        self.mismatch(prices, mask, mismatch);
        cost
    }

    fn mismatch(&self, prices: &[f64], mask: u64, mismatch: &mut [f64]) {
        let cap = self.envelope(mask);
        let mut bounds = Vec::new();
        let mut t = 0;

        while t < prices.len() {
            if mask & (1 << t) == 0 {
                t += 1;
                continue;
            }

            let start = t;

            bounds.clear();

            while mask & (1 << t) != 0 {
                let lo = self.minimum(t);
                bounds.push((lo, cap[t].max(lo)));
                t += 1;
            }

            let shifts = self.shifts(&prices[start..t], &bounds);

            for (i, &(lo, hi)) in bounds.iter().enumerate() {
                let price = prices[start + i] + shifts[i + 1] - shifts[i];
                let w = (price * self.range - self.linear) / self.square;
                mismatch[start + i] -= self.low + (w * self.range).clamp(lo, hi);
            }
        }
    }

    // Estimate a price for running at the initial maximum. With a
    // binding downward ramp, another unit of power may have to be
    // produced in later periods at a loss. This is only a trial price.
    fn initial_price(&self, prices: &[f64]) -> f64 {
        let marginal = |q| (self.linear + self.square * q / self.range) / self.range;
        let mut power = self.range.min(self.to);
        let mut price = marginal(power);

        for &p in &prices[1..] {
            power -= self.fall;

            if power <= 0. {
                break;
            }
            price += (marginal(power) - p).max(0.);
        }
        price
    }

    fn run_capacity(&self, start: usize, end: usize, initial: bool, hour: usize) -> f64 {
        if !(start..end).contains(&hour) {
            return 0.;
        }

        if hour == 0 {
            return self.initial_capacity(end);
        }

        (self.low + self.run_limit(start, end, initial, hour)).next_up()
    }

    fn run_limit(&self, start: usize, end: usize, initial: bool, hour: usize) -> f64 {
        let mut hi = self.range.min(self.forward(start, hour, initial));

        if end < self.cells.len() {
            hi = hi.min((self.fall * (end - 1 - hour) as f64).next_up());
        }

        hi
    }

    // A startup produces exactly the minimum. An initially online unit
    // may produce more, but must return to minimum before shutting down.
    fn initial_capacity(&self, end: usize) -> f64 {
        if end == 0 {
            return 0.;
        }

        if !self.initial {
            return self.low;
        }

        let mut hi = self.range.min(self.to.next_up());

        if end < self.cells.len() {
            hi = hi.min((self.fall * (end - 1) as f64).next_up());
        }
        (self.low + hi).next_up()
    }
}

impl Fleet {
    fn marginal(&self) -> f64 {
        self.units
            .iter()
            .map(|g| (g.linear + g.square) / g.range)
            .fold(0., f64::max)
    }

    pub(super) fn prices(&self, work: &mut Work<'_>) -> Option<Pricing> {
        let total = self.units.iter().map(|g| g.range + g.low).sum::<f64>();
        let average = self
            .units
            .iter()
            .map(|g| g.fixed + g.linear + g.square * 0.5)
            .sum::<f64>()
            / total;

        let step = 4. * average / total;

        let mut center = vec![average; self.demand.len()];
        let mut trial = center.clone();
        let mut best = f64::NEG_INFINITY;
        let mut schedule = Vec::new();

        let mut choices = vec![Vec::new(); self.units.len()];
        let mut planes = Vec::new();

        // Even a small budget should leave room for a repair sweep.
        // On longer searches check a bound halfway through the full
        // proposal budget so a deadline can interrupt later proposals.
        const PASSES: u64 = 192;
        let mut saved = None;

        let mut envelopes: Vec<_> = self.units.iter().map(Unit::envelope_prices).collect();

        'pricing: for pass in 0..PASSES.min(work.limit.div_ceil(2)) {
            if pass == PASSES / 2 && work.take() {
                saved = self.price_bound(&center, work);
            }

            if !work.take() {
                break;
            }

            let mut value = dot(&trial, &self.demand);
            let mut slope = self.demand.clone();
            let mut masks = Vec::with_capacity(self.units.len());

            for ((unit, pool), price) in self.units.iter().zip(&mut choices).zip(&mut envelopes) {
                if (work.stop)() {
                    break 'pricing;
                }

                let (v, mask) = price(&trial);

                if pool.len() < 16 && !pool.contains(&mask) {
                    pool.push(mask);
                }

                value += v;
                masks.push(mask);
                let cap = unit.envelope(mask);

                for (t, p) in slope.iter_mut().enumerate() {
                    if mask & (1 << t) != 0 {
                        let w = (trial[t] * unit.range - unit.linear) / unit.square;
                        *p -= unit.low + (w * unit.range).min(cap[t]).max(unit.minimum(t));
                    }
                }
            }

            if !value.is_finite() {
                return None;
            }
            if value > best {
                best = value;
                center.clone_from(&trial);
                schedule = masks;
            }
            planes.push(Plane {
                intercept: value - dot(&slope, &trial),
                slope,
                weight: f64::from(planes.is_empty()),
            });
            trial = next(&mut planes, &center, step);
        }

        if schedule.is_empty() {
            return None;
        }

        let lower = match self.price_bound(&center, work) {
            Some(value) => saved.map_or(value, |bound| bound.max(value)),
            None => saved?,
        };

        Some(Pricing {
            center,
            step,
            masks: schedule,
            lower,
            choices,
        })
    }

    fn price_bound(&self, prices: &[f64], work: &Work<'_>) -> Option<f64> {
        let mut lower = self
            .demand
            .iter()
            .zip(prices)
            .fold(0., |s, (d, p)| d.mul_add(*p, s).next_down());

        for g in &self.units {
            if (work.stop)() {
                return None;
            }

            lower = (lower + g.price(prices, Mode::Bound).0).next_down();
        }

        lower.is_finite().then_some(lower)
    }

    // Start a fresh bundle at the original prices, now using ramp
    // responses. Reserve one pass to verify the best price vector.
    pub(super) fn reprice(
        &self,
        center: &mut [f64],
        step: f64,
        demand: Demand,
        work: &mut Work<'_>,
    ) -> Option<f64> {
        let limit = match demand {
            Demand::Relaxed => 64,
            Demand::InitialCover => 32,
        };

        let passes = (work.limit - work.nodes).saturating_sub(1).min(limit);

        if passes == 0 {
            return None;
        }

        let mut trial = center.to_vec();
        let mut best = f64::NEG_INFINITY;
        let mut planes = Vec::new();

        for _ in 0..passes {
            if !work.take() {
                return None;
            }

            let mut slope = self.demand.clone();
            let value = match demand {
                Demand::Relaxed => {
                    let mut value = dot(&trial, &self.demand);

                    for unit in &self.units {
                        if (work.stop)() {
                            return None;
                        }

                        value += unit.response(&trial, &mut slope);
                    }

                    value
                }
                Demand::InitialCover => self.cover_cost(&trial, work, Some(&mut slope))?,
            };

            if !value.is_finite() {
                return None;
            }
            if value > best {
                best = value;
                center.copy_from_slice(&trial);
            }
            planes.push(Plane {
                intercept: value - dot(&slope, &trial),
                slope,
                weight: f64::from(planes.is_empty()),
            });
            trial = next(&mut planes, center, step);
        }

        if demand == Demand::Relaxed {
            self.adjust_startup(center);
        }

        if !work.take() {
            return None;
        }
        self.cover(center, work)
    }

    // Relaxing the first balance can ask for very high startup prices.
    // Instead require enough initial capacity across the fleet, keeping
    // the original price term for each actual output. This is valid for
    // any prices, including a lower first price based on marginal costs.
    pub(super) fn initial_bound(&self, mut prices: Vec<f64>, work: &mut Work<'_>) -> Option<f64> {
        if !work.take() {
            return None;
        }

        self.adjust_startup(&mut prices);
        self.cover(&prices, work)
    }

    fn adjust_startup(&self, prices: &mut [f64]) {
        // With only startups, each unit supplies its full initial capacity.
        // A negative price penalizes excess capacity in the relaxed cover.
        let startup_price = prices[0].min(0.);
        prices[0] = self
            .units
            .iter()
            .filter(|g| g.initial)
            .map(|g| g.initial_price(prices))
            .fold(startup_price, f64::max);
    }

    fn cover(&self, prices: &[f64], work: &Work<'_>) -> Option<f64> {
        self.cover_cost(prices, work, None)
    }

    // Only proposals trace the selected schedules to estimate a supply
    // mismatch. The checked bound reprices every interval independently.
    fn cover_cost(
        &self,
        prices: &[f64],
        work: &Work<'_>,
        mismatch: Option<&mut [f64]>,
    ) -> Option<f64> {
        struct State {
            capacity: f64,
            cost: f64,
            parent: usize,
            mask: u64,
        }

        let mode = if mismatch.is_some() {
            Mode::Ramps(Demand::InitialCover)
        } else {
            Mode::Bound
        };

        let h = prices.len();

        let mut remaining = vec![0.; self.units.len() + 1];

        for (i, unit) in self.units.iter().enumerate().rev() {
            let cap = if unit.initial || unit.hold == 0 {
                unit.initial_capacity(h)
            } else {
                0.
            };
            remaining[i] = (remaining[i + 1] + cap).next_up();
        }

        let base = self
            .demand
            .iter()
            .zip(prices)
            .fold(0., |s, (d, p)| d.mul_add(*p, s).next_down());

        let mut states = vec![State {
            capacity: 0.,
            cost: base,
            parent: 0,
            mask: 0,
        }];

        let mut links = Vec::new();
        let mut offers = Vec::new();
        let mut next = Vec::new();

        for (i, unit) in self.units.iter().enumerate() {
            if (work.stop)() {
                return None;
            }

            offers.clear();
            unit.price_intervals(prices, mode, |end, cost, mask| {
                let cap = unit.initial_capacity(end);

                if offers.iter().any(|&(c, v, _)| c >= cap && v <= cost) {
                    return;
                }

                offers.retain(|&(c, v, _)| c > cap || v < cost);
                offers.push((cap, cost, mask));
            });

            // A large frontier can grow exponentially. Abandon the
            // entire refinement instead of truncating a valid choice.
            if states.len() * offers.len() > 16384 {
                return None;
            }

            next.clear();

            for &(capacity, cost, mask) in &offers {
                for state in &states {
                    let total = (state.capacity + capacity).next_up();

                    if (total + remaining[i + 1]).next_up() < self.demand[0] {
                        break;
                    }
                    next.push(State {
                        capacity: total,
                        cost: (state.cost + cost).next_down(),
                        parent: state.parent,
                        mask,
                    });
                }
            }

            // Keep a cheaper state only when it sacrifices capacity.
            // Every feasible prefix still has a representative with
            // at least its capacity and at most its reduced cost.
            next.sort_unstable_by(|a, b| {
                b.capacity
                    .total_cmp(&a.capacity)
                    .then(a.cost.total_cmp(&b.cost))
            });
            let mut best = f64::INFINITY;

            next.retain(|state| {
                if state.cost < best {
                    best = state.cost;
                    true
                } else {
                    false
                }
            });

            if next.is_empty() {
                return None;
            }
            if mismatch.is_some() {
                for state in &mut next {
                    links.push((state.parent, state.mask));
                    state.parent = links.len() - 1;
                }
            }

            std::mem::swap(&mut states, &mut next);
        }

        let best = states.last()?;

        if let Some(slope) = mismatch {
            let mut link = best.parent;

            for unit in self.units.iter().rev() {
                let (parent, mask) = links[link];
                unit.mismatch(prices, mask, slope);

                link = parent;
            }
        }

        best.cost.is_finite().then_some(best.cost)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Fleet, Unit, Work, generator};
    use super::{Demand, Mode};

    #[test]
    fn run_prices_match_direct_startup_and_shutdown_costs() {
        for (initial, hold, rise, fall) in [
            (false, 0, 1., 1.),
            (false, 2, 2., 0.75),
            (true, 0, 0.75, 2.),
            (true, 4, 2.5, 0.5),
            (false, 0, 5., 5.),
            (false, 0, 0.1, 0.3),
            (true, 0, 0.4, 0.75),
        ] {
            let mut unit = generator(7, initial, hold);
            unit.rise = rise;
            unit.fall = fall;
            unit.to = if initial { unit.from + rise } else { 0. };

            // The same workspace sees different demand peaks.
            let mut quote = unit.envelope_prices();

            for prices in [
                [8.; 7],
                [0., 4., 11., -2., 1., 9., -4.],
                [-4., 9., 1., 0., 5., 4., 6.],
            ] {
                let (price, mask) = quote(&prices);
                let direct = unit.plan(|start, end, initial| {
                    let mut cost = 0.;

                    for t in start..end {
                        let lo = unit.minimum(t);
                        let mut hi = unit.range.min(unit.forward(start, t, initial));

                        if end < prices.len() {
                            hi = hi.min((unit.fall * (end - 1 - t) as f64).next_up());
                        }
                        if hi < lo {
                            return f64::INFINITY;
                        }

                        let output = (prices[t] - 1.).clamp(lo, hi);
                        cost += 3. + output + 0.5 * output * output - prices[t] * (1. + output);
                    }

                    if initial {
                        cost
                    } else {
                        (cost + 2.).next_down()
                    }
                });

                assert!(
                    (price - direct.0).abs() < 1e-10,
                    "{prices:?}: {price} vs {direct:?}, {mask}"
                );
            }
        }
    }

    #[test]
    fn shorter_and_longer_runs_keep_their_own_ramp_prices() {
        let prices = [4., 12., -1., 8., 1., 10., 4., 0.];
        let mut unit = generator(prices.len(), true, 0);
        unit.fall = 2.;

        for mode in [Mode::Ramps(Demand::Relaxed), Mode::Bound] {
            let mut reuse = unit.interval_cost(&prices, mode);

            for (start, ends, initial) in unit.runs() {
                for end in ends.clone().chain(ends.rev()) {
                    // The preceding interval may have failed its
                    // shutdown ramp, or skipped tightening at a cutoff.
                    for cutoff in [f64::NEG_INFINITY, f64::INFINITY] {
                        let mut direct = unit.interval_cost(&prices, mode);
                        assert_eq!(
                            reuse(start, end, initial, cutoff),
                            direct(start, end, initial, cutoff),
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn two_period_ramp_tightens_the_price_bound_in_both_directions() {
        let g = generator(2, true, 2);
        let mut quote = g.envelope_prices();

        for prices in [[1., 6.], [6., 1.]] {
            // Without the ramp the more expensive period runs at capacity.
            // With it, optimal excess outputs are 2 and 3, in price order.
            let (lower, mask) = g.price(&prices, Mode::Bound);
            assert_eq!(mask, 3);
            assert!(quote(&prices).0 < lower - 0.4);
            assert!((-9.5000000001..=-9.5).contains(&lower), "{lower}");
        }
    }

    // Enumerate zero (offline) and five possible online power levels.
    // Check transitions directly, independently of the interval recurrence.
    fn sampled_by_load(g: &Unit, prices: &[f64], peak: usize) -> [[f64; 6]; 6] {
        let mut best = [[f64::INFINITY; 6]; 6];

        'schedule: for mut code in 0..6_usize.pow(prices.len() as u32) {
            let first = code % 6;
            let load = code / 6_usize.pow(peak as u32) % 6;
            let mut last = if g.initial { 3_i32 } else { 0 };
            let mut locked = g.hold;
            let mut value = 0.;

            for (t, &price) in prices.iter().enumerate() {
                let power = (code % 6) as i32;
                code /= 6;

                // Starting or shutting down requires a minimum-power
                // period. The two ramp rates apply while online.
                if last == 0 || power == 0 {
                    if last.max(power) > 1 {
                        continue 'schedule;
                    }
                } else if f64::from(power - last) > g.rise || f64::from(last - power) > g.fall {
                    continue 'schedule;
                }
                if (last == 0) != (power == 0) {
                    if t < locked {
                        continue 'schedule;
                    }
                    locked = t + if power > 0 { g.up } else { g.down };

                    if power > 0 {
                        value += 2.;
                    }
                }
                if power > 0 {
                    let q = f64::from(power - 1);
                    value += 3. + q + 0.5 * q * q - price * f64::from(power);
                }
                last = power;
            }
            best[first][load] = best[first][load].min(value);
        }
        best
    }

    fn sampled_by_first(g: &Unit, prices: &[f64]) -> [f64; 6] {
        sampled_by_load(g, prices, 0).map(|row| row.into_iter().fold(f64::INFINITY, f64::min))
    }

    fn sampled(g: &Unit, prices: &[f64]) -> f64 {
        sampled_by_first(g, prices)
            .into_iter()
            .fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn interrupted_price_search_keeps_a_complete_bound() {
        let fleet = Fleet {
            units: vec![generator(2, false, 0)],
            demand: vec![1., 2.],
        };

        let remaining = std::cell::Cell::new(300_u32);
        let mut work = Work {
            limit: 1_000,
            nodes: 0,
            stop: &|| {
                remaining.set(remaining.get().saturating_sub(1));
                remaining.get() == 0
            },
        };

        // A start costs 2, two periods cost 6, and the second period
        // needs one extra unit of power for 1 + 1/2.
        let price = fleet.prices(&mut work).unwrap();

        assert_eq!(remaining.get(), 0);
        assert!(price.lower > 0. && price.lower <= 9.5, "{}", price.lower);
    }

    #[test]
    fn ramp_proposals_use_the_shifted_supply_and_reserve_a_bound_pass() {
        let g = generator(2, true, 2);
        let mut prices = vec![1., 6.];
        let mut load = vec![3., 4.];
        let value = g.response(&prices, &mut load);

        assert!((-9.5000000001..=-9.5).contains(&value), "{value}");
        assert!(load.iter().all(|q| q.abs() < 1e-10), "{load:?}");
        let fleet = Fleet {
            units: vec![g],
            demand: vec![3., 4.],
        };

        let mut work = Work {
            limit: 1,
            nodes: 0,
            stop: &|| false,
        };

        assert!(
            fleet
                .reprice(&mut prices, 1., Demand::Relaxed, &mut work)
                .is_none()
        );
        assert_eq!(work.nodes, 0);
        work.limit = 2;
        let lower = fleet
            .reprice(&mut prices, 1., Demand::Relaxed, &mut work)
            .unwrap();
        assert!(lower <= 17.5, "{lower}");
        assert_eq!(work.nodes, 2);
    }

    #[test]
    fn first_load_can_force_two_expensive_starts() {
        let fleet = Fleet {
            units: vec![generator(2, false, 0), generator(2, false, 0)],
            demand: vec![2., 2.],
        };

        let mut work = Work {
            limit: 1,
            nodes: 0,
            stop: &|| false,
        };

        // At zero prices each independent unit stays off. Each must
        // start at one and run twice to cover the load at time zero.
        assert_eq!(fleet.units[0].price(&[0.; 2], Mode::Bound).0, 0.);
        let lower = fleet.cover(&[0.; 2], &work).unwrap();

        assert!((15.9999999999..=16.).contains(&lower), "{lower}");
        assert!(fleet.initial_bound(vec![0.; 2], &mut work).is_some());
        assert!(fleet.initial_bound(vec![0.; 2], &mut work).is_none());
        assert_eq!(work.nodes, 1);
    }

    #[test]
    fn forced_start_prices_include_the_following_load() {
        let fleet = Fleet {
            units: vec![generator(2, false, 0), generator(2, false, 0)],
            demand: vec![2., 4.],
        };

        let mut work = Work {
            limit: 33,
            nodes: 0,
            stop: &|| false,
        };

        // Both must start at one. With two more units of demand in
        // the next period each rises by one, adding 2 * (1 + 1/2).
        let mut prices = [0.; 2];
        assert!(fleet.cover(&prices, &work).unwrap() <= 16.);
        let lower = fleet
            .reprice(&mut prices, 1., Demand::InitialCover, &mut work)
            .unwrap();
        assert!((18.9999999999..=19.).contains(&lower), "{lower}");
        assert_eq!(work.nodes, 33);
    }

    #[test]
    fn first_load_bound_covers_all_sampled_pairs() {
        let work = Work {
            limit: 1,
            nodes: 0,
            stop: &|| false,
        };

        for (initial, hold, rise, fall) in [
            (false, 0, 1., 1.),
            (false, 2, 1., 1.),
            (true, 0, 1., 1.),
            (true, 4, 1., 1.),
            (false, 0, 2., 0.75),
            (true, 0, 0.75, 2.),
            (true, 1, 2.5, 0.5),
        ] {
            let mut unit = generator(4, initial, hold);
            unit.rise = rise;
            unit.fall = fall;
            unit.to = if initial { unit.from + rise } else { 0. };
            let mut fleet = Fleet {
                units: vec![generator(4, true, 0), unit],
                demand: vec![1.; 4],
            };

            for prices in [[0.; 4], [11., 9., 7., -3.], [-1., 5., -4., 8.]] {
                let left = sampled_by_first(&fleet.units[0], &prices);
                let right = sampled_by_first(&fleet.units[1], &prices);

                for (i, a) in left.iter().enumerate() {
                    for (j, b) in right.iter().enumerate() {
                        if !(a + b).is_finite() {
                            continue;
                        }

                        fleet.demand[0] = (i + j) as f64;

                        let lower = fleet.cover(&prices, &work).unwrap();
                        let upper = a + b + super::dot(&prices, &fleet.demand);

                        assert!(lower <= upper, "{i} + {j}, {prices:?}: {lower} > {upper}");
                    }
                }
            }
        }
    }

    #[test]
    fn saturated_startup_keeps_the_following_ramp_price() {
        let g = generator(4, false, 0);
        let prices = [10., 10., 10., 1.];
        let (bound, mask) = g.price(&prices, Mode::Bound);

        assert_eq!(mask, 15);
        assert_eq!(sampled(&g, &prices), -41.);
        assert!((-41.0000000001..=-41.).contains(&bound), "{bound}");
    }

    #[test]
    fn price_bound_includes_every_sampled_schedule() {
        for initial in [false, true] {
            for hold in [0, 1, 3, 5] {
                let g = generator(5, initial, hold);

                for prices in [
                    [2., -4., 7., -3., 6.],
                    [9., 7., 2., 0., -3.],
                    [-1., -2., 3., 6., 9.],
                ] {
                    let (lower, _) = g.price(&prices, Mode::Bound);
                    let upper = sampled(&g, &prices);
                    assert!(lower <= upper + 1e-10, "{prices:?}: {lower} > {upper}");
                }
            }
        }
    }

    #[test]
    fn second_load_can_force_another_start() {
        let fleet = Fleet {
            units: vec![generator(2, false, 0), generator(2, false, 0)],
            demand: vec![1., 3.],
        };

        let mut work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        // Starting one unit costs 8 over both periods. It can supply
        // only 2 in the second period, forcing a second start at cost 5.
        let prices = [0.; 2];
        assert!(fleet.cover(&prices, &work).unwrap() <= 8.);
        let lower = fleet.cover_peak(&prices, 1, [7., 11.], 20., &work).unwrap();
        assert!((12.9999999999..=13.).contains(&lower), "{lower}");
        let cutoff = fleet.cover_peak(&prices, 1, [7., 11.], 10., &work).unwrap();
        assert_eq!(cutoff, 10.);
        let upper = 14.5;
        let bound = fleet.peak_bound(&[0., 9.], 7., 20., &mut work).unwrap();
        assert!(bound <= upper, "{bound}");
        assert_eq!(work.nodes, 1);
        assert!(fleet.peak_bound(&[0., 9.], 7., 20., &mut work).is_none());
    }

    #[test]
    fn peak_cover_bounds_every_sampled_pair() {
        let work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        for (initial, hold, rise, fall) in [
            (false, 0, 1., 1.),
            (false, 2, 2., 0.75),
            (true, 0, 0.75, 2.),
            (true, 4, 2.5, 0.5),
        ] {
            let mut unit = generator(4, initial, hold);
            unit.rise = rise;
            unit.fall = fall;
            unit.to = if initial { unit.from + rise } else { 0. };
            let mut fleet = Fleet {
                units: vec![generator(4, true, 0), unit],
                demand: vec![1.; 4],
            };

            for t in 1..4 {
                for prices in [[0.; 4], [11., 9., 7., -3.], [-1., 5., -4., 8.]] {
                    let left = sampled_by_load(&fleet.units[0], &prices, t);
                    let right = sampled_by_load(&fleet.units[1], &prices, t);
                    let mut samples = [[f64::INFINITY; 11]; 11];

                    for (i, &a) in left.iter().flatten().enumerate() {
                        for (j, &b) in right.iter().flatten().enumerate() {
                            let entry = &mut samples[i / 6 + j / 6][i % 6 + j % 6];
                            *entry = entry.min(a + b);
                        }
                    }

                    for (i, value) in samples.iter().flatten().enumerate() {
                        if !value.is_finite() {
                            continue;
                        }

                        fleet.demand[0] = (i / 11) as f64;
                        fleet.demand[t] = (i % 11) as f64;
                        let upper = value + super::dot(&prices, &fleet.demand);
                        let lower = fleet
                            .cover_peak(&prices, t, [9., 4.], upper + 1., &work)
                            .unwrap();
                        assert!(
                            lower <= upper,
                            "{t} {:?}, {prices:?}, {lower} > {upper}",
                            fleet.demand
                        );
                    }
                }
            }
        }
    }
}
