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
        let h = prices.len();
        let desired: Vec<_> = prices
            .iter()
            .map(|&v| ((v * self.range - self.linear) / self.square).clamp(0., 1.))
            .collect();

        let mut bounds = Vec::new();
        self.plan(|start, end, initial| {
            bounds.clear();

            let mut value = 0.;

            for t in start..end {
                let lo = self.minimum(t);
                let mut hi = self.range.min(self.forward(start, t, initial));

                if end < h {
                    hi = hi.min((self.fall * (end - 1 - t) as f64).next_up());
                }
                if lo > hi || hi < 0. {
                    return f64::INFINITY;
                }
                let w = desired[t].min(hi / self.range).max(lo / self.range);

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
        })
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
            masks: schedule,
            lower,
            choices,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Cell, Unit};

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
    fn sampled(g: &Unit, prices: &[f64]) -> f64 {
        let mut best = f64::INFINITY;

        'schedule: for mut code in 0..6_usize.pow(prices.len() as u32) {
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
            best = best.min(value);
        }
        best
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
