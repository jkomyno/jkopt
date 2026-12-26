//! Relax the power balances with one price per period. Each unit chooses
//! its own on intervals. Start with reachable ranges, then tighten the
//! final lower bound by pricing the ramps within each interval.

use super::{Fleet, Pricing, Unit, Work};

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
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
    fn ramp_bound(&self, prices: &[f64], bounds: &[(f64, f64)]) -> f64 {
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

    fn price<const VERIFY: bool>(&self, prices: &[f64]) -> (f64, u64) {
        self.price_intervals::<VERIFY>(prices, |_, _| {})
    }

    fn price_intervals<const VERIFY: bool>(
        &self,
        prices: &[f64],
        first: impl FnMut(usize, f64),
    ) -> (f64, u64) {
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

        let mut bounds = Vec::new();
        let cost = |start: usize, end: usize, initial| {
            bounds.clear();

            let mut value = 0.;

            for t in start..end {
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

                if VERIFY {
                    bounds.push((lo, hi));
                    value = (value + self.lower(prices[t], w, lo, hi)).next_down();
                } else {
                    value += self.fixed + (self.linear + self.square * 0.5 * w) * w
                        - prices[t] * (self.low + self.range * w);
                }
            }
            if VERIFY && bounds.len() > 1 {
                value = value.max(self.ramp_bound(&prices[start..end], &bounds));
            }
            if initial {
                value
            } else {
                (value + self.fee).next_down()
            }
        };
        self.intervals(cost, first)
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
        for _ in 0..192.min(work.limit.div_ceil(2)) {
            if !work.take() {
                break;
            }

            let mut value = dot(&trial, &self.demand);
            let mut slope = self.demand.clone();
            let mut masks = Vec::with_capacity(self.units.len());

            for (unit, pool) in self.units.iter().zip(&mut choices) {
                if (work.stop)() {
                    return None;
                }

                let (v, mask) = unit.price::<false>(&trial);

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

        let mut lower = self
            .demand
            .iter()
            .zip(&center)
            .fold(0., |s, (d, p)| d.mul_add(*p, s).next_down());

        for g in &self.units {
            if (work.stop)() {
                return None;
            }

            lower = (lower + g.price::<true>(&center).0).next_down();
        }
        lower.is_finite().then_some(Pricing {
            center,
            masks: schedule,
            lower,
            choices,
        })
    }

    // Relaxing the first balance can ask for very high startup prices.
    // Instead require enough initial capacity across the fleet, keeping
    // the original price term for each actual output. This is valid for
    // any prices, including a lower first price based on marginal costs.
    pub(super) fn initial_bound(&self, mut prices: Vec<f64>, work: &mut Work<'_>) -> Option<f64> {
        if !work.take() {
            return None;
        }
        prices[0] = self
            .units
            .iter()
            .filter(|g| g.initial)
            .map(|g| g.initial_price(&prices))
            .fold(0., f64::max);
        self.cover(&prices, work)
    }

    fn cover(&self, prices: &[f64], work: &Work<'_>) -> Option<f64> {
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
        let mut states = vec![(0_f64, base)];
        let mut offers = Vec::new();
        let mut next = Vec::new();

        for (i, unit) in self.units.iter().enumerate() {
            if (work.stop)() {
                return None;
            }

            offers.clear();
            unit.price_intervals::<true>(prices, |end, cost| {
                let cap = unit.initial_capacity(end);
                if offers.iter().any(|&(c, v)| c >= cap && v <= cost) {
                    return;
                }
                offers.retain(|&(c, v)| c > cap || v < cost);
                offers.push((cap, cost));
            });
            // A large frontier can grow exponentially. Abandon the
            // entire refinement instead of truncating a valid choice.
            if states.len() * offers.len() > 16384 {
                return None;
            }
            next.clear();

            for &(capacity, cost) in &offers {
                for &(s, v) in &states {
                    let total = (s + capacity).next_up();

                    if (total + remaining[i + 1]).next_up() < self.demand[0] {
                        break;
                    }
                    next.push((total, (v + cost).next_down()));
                }
            }

            // Keep a cheaper state only when it sacrifices capacity.
            // Every feasible prefix still has a representative with
            // at least its capacity and at most its reduced cost.
            next.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.total_cmp(&b.1)));
            let mut best = f64::INFINITY;

            next.retain(|&(_, v)| {
                if v < best {
                    best = v;
                    true
                } else {
                    false
                }
            });
            if next.is_empty() {
                return None;
            }
            std::mem::swap(&mut states, &mut next);
        }
        let lower = states.last()?.1;
        lower.is_finite().then_some(lower)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Cell, Fleet, Unit, Work};

    fn generator(periods: usize, initial: bool, hold: usize) -> Unit {
        let cells = (0..periods)
            .map(|_| Cell {
                gate: 0,
                flow: 1,
                epi: 2,
                start: 3,
                charge: 4,
                capacity: 5,
                fee: 2.,
                initial,
            })
            .collect();
        Unit {
            cells,
            low: 1.,
            range: 4.,
            fixed: 3.,
            linear: 4.,
            square: 16.,
            fee: 2.,
            initial,
            hold,
            up: 2,
            down: 2,
            rise: 1.,
            fall: 1.,
            from: if initial { 2. } else { 0. },
            to: if initial { 3. } else { 0. },
        }
    }

    #[test]
    fn two_period_ramp_tightens_the_price_bound_in_both_directions() {
        let g = generator(2, true, 2);

        for prices in [[1., 6.], [6., 1.]] {
            // Without the ramp the more expensive period runs at capacity.
            // With it, optimal excess outputs are 2 and 3, in price order.
            let (lower, mask) = g.price::<true>(&prices);
            assert_eq!(mask, 3);
            assert!(g.price::<false>(&prices).0 < lower - 0.4);
            assert!((-9.5000000001..=-9.5).contains(&lower), "{lower}");
        }
    }

    // Enumerate zero (offline) and five possible online power levels.
    // Check transitions directly, independently of the interval recurrence.
    fn sampled_by_first(g: &Unit, prices: &[f64]) -> [f64; 6] {
        let mut best = [f64::INFINITY; 6];

        'schedule: for mut code in 0..6_usize.pow(prices.len() as u32) {
            let first = code % 6;
            let mut last = if g.initial { 3_i32 } else { 0 };
            let mut locked = g.hold;
            let mut value = 0.;

            for (t, &price) in prices.iter().enumerate() {
                let power = (code % 6) as i32;
                code /= 6;

                if (power - last).abs() > 1 {
                    continue 'schedule;
                }
                if (last == 0) != (power == 0) {
                    if t < locked {
                        continue 'schedule;
                    }
                    locked = t + 2;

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
            best[first] = best[first].min(value);
        }
        best
    }

    fn sampled(g: &Unit, prices: &[f64]) -> f64 {
        sampled_by_first(g, prices)
            .into_iter()
            .fold(f64::INFINITY, f64::min)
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
        assert_eq!(fleet.units[0].price::<true>(&[0.; 2]).0, 0.);
        let lower = fleet.cover(&[0.; 2], &work).unwrap();

        assert!((15.9999999999..=16.).contains(&lower), "{lower}");
        assert!(fleet.initial_bound(vec![0.; 2], &mut work).is_some());
        assert!(fleet.initial_bound(vec![0.; 2], &mut work).is_none());
        assert_eq!(work.nodes, 1);
    }

    #[test]
    fn first_load_bound_covers_all_sampled_pairs() {
        let work = Work {
            limit: 1,
            nodes: 0,
            stop: &|| false,
        };

        for (initial, hold) in [(false, 0), (false, 2), (true, 0), (true, 4)] {
            let mut fleet = Fleet {
                units: vec![generator(4, true, 0), generator(4, initial, hold)],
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
        let (bound, mask) = g.price::<true>(&prices);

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
                    let (lower, _) = g.price::<true>(&prices);
                    let upper = sampled(&g, &prices);
                    assert!(lower <= upper + 1e-10, "{prices:?}: {lower} > {upper}");
                }
            }
        }
    }
}
