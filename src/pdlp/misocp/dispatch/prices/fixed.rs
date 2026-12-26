//! Economic dispatch at fixed on/off decisions. A price vector separates
//! the generators. For each on interval, project the desired outputs onto
//! the box and adjacent ramps, then price the remaining load imbalance.

use super::{Fleet, Unit, Work};

impl Unit {
    // At a fixed price each quadratic has the same curvature within a run.
    // Store the minimizing last output of every prefix. At output x, the
    // preceding minimizer z is usable for z - fall <= x <= z + rise.
    // Outside this interval the ramp binds and the previous quadratic
    // enters the objective with a translated argument.
    fn project_run(&self, prices: &[f64], bounds: &[(f64, f64)], output: &mut [f64]) {
        let slope = self.supply_slope();
        let base = self.linear / self.range;
        let desired = |t: usize| (prices[t] - base) * slope;

        for (t, &(mut lo, mut hi)) in bounds.iter().enumerate() {
            let mut sum = desired(t);
            let mut count = 1.;
            let mut offset = 0.;

            for j in (0..t).rev() {
                let x = (sum / count).clamp(lo, hi);
                let z = output[j] - offset;

                if x < z - self.fall {
                    hi = hi.min(z - self.fall);
                    offset += self.fall;
                } else if x > z + self.rise {
                    lo = lo.max(z + self.rise);
                    offset -= self.rise;
                } else {
                    break;
                }

                sum += desired(j) - offset;
                count += 1.;
            }

            output[t] = (sum / count).clamp(lo, hi);
        }

        // Restrict each prefix minimizer to reach its chosen successor.
        for t in (0..output.len() - 1).rev() {
            output[t] = output[t]
                .clamp(output[t + 1] - self.rise, output[t + 1] + self.fall)
                .clamp(bounds[t].0, bounds[t].1);
        }
    }

    // The change in marginal cost across a period equals the difference
    // between adjacent ramp multipliers. A saturated output allows an
    // interval of multipliers instead. Propagate those intervals forward
    // and select a multiplier on the way back. The outward tangent bound
    // remains valid even when the proposed multipliers are inexact.
    fn ramp_prices(&self, prices: &[f64], bounds: &[(f64, f64)], output: &[f64]) -> Vec<f64> {
        let n = output.len();
        let slope = self.supply_slope();
        let base = self.linear / self.range;
        let delta = |t: usize| base + output[t] / slope - prices[t];

        let mut ranges = vec![(0., 0.); n];

        // A chain can accumulate one rounding error per ramp. This
        // allowance only chooses multipliers for the tangent check.
        let tie = n as f64 * f64::EPSILON * self.range.max(self.rise).max(self.fall);

        for t in 0..n - 1 {
            let (mut lo, mut hi) = ranges[t];

            lo = if output[t] <= bounds[t].0 + tie {
                f64::NEG_INFINITY
            } else {
                lo + delta(t)
            };

            hi = if output[t] >= bounds[t].1 - tie {
                f64::INFINITY
            } else {
                hi + delta(t)
            };

            ranges[t + 1] = if output[t] <= output[t + 1] - self.rise + tie {
                (lo.max(0.), hi.max(0.))
            } else if output[t] >= output[t + 1] + self.fall - tie {
                (lo.min(0.), hi.min(0.))
            } else {
                (0., 0.)
            };
        }

        let mut shifts = vec![0.; n + 1];

        for t in (1..n).rev() {
            let (lo, hi) = ranges[t];
            shifts[t] = (shifts[t + 1] - delta(t)).clamp(lo, hi);
        }
        shifts
    }
}

struct Interval {
    unit: usize,
    start: usize,
    bounds: Vec<(f64, f64)>,
}

// Consecutive on periods form one run, including a possible initial
// run. The detector limits the horizon to fewer than 64 periods.
fn on_runs(mut mask: u64) -> impl Iterator<Item = std::ops::Range<usize>> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }

        let start = mask.trailing_zeros() as usize;
        let end = start + (mask >> start).trailing_ones() as usize;
        mask &= !((1 << end) - 1);

        Some(start..end)
    })
}

impl Fleet {
    // The projected cover can miss a shortage outside its selected
    // peaks. Reject a complete commitment only when an hourly load lies
    // strictly outside the sum of the outward-rounded output ranges.
    pub(in super::super) fn covers_loads(&self, masks: &[u64]) -> bool {
        let mut totals = vec![(0., 0.); self.demand.len()];

        for (g, &mask) in self.units.iter().zip(masks) {
            for run in on_runs(mask) {
                let initial = run.start == 0 && g.initial;

                for t in run.clone() {
                    let lo = (g.low + g.minimum(t)).next_down();
                    let hi = g.run_capacity(run.start, run.end, initial, t);

                    totals[t].0 = (totals[t].0 + lo).next_down();
                    totals[t].1 = (totals[t].1 + hi).next_up();
                }
            }
        }

        totals
            .iter()
            .zip(&self.demand)
            .all(|(&(lo, hi), &d)| lo <= d && d <= hi)
    }

    // On a binding ramp, adjacent outputs move together. If any
    // output of the resulting block is fixed, the whole block is
    // fixed. Otherwise each price moves every output in the block
    // by the unit's supply slope divided by the block length.
    //
    // This local derivative only proposes prices. Every accepted
    // lower bound still comes from the outward tangent calculation.
    fn price_change(
        &self,
        intervals: &[Interval],
        output: &[Vec<f64>],
        mut mismatch: Vec<f64>,
        penalty: f64,
    ) -> Option<Vec<f64>> {
        let h = mismatch.len();
        let mut matrix = vec![0.; h * h];

        for t in 0..h {
            matrix[t * h + t] = penalty;
        }

        for run in intervals {
            let g = &self.units[run.unit];
            let y = &output[run.unit][run.start..run.start + run.bounds.len()];
            let tie = h as f64 * f64::EPSILON * g.range.max(g.rise).max(g.fall);
            let mut first = 0;

            while first < y.len() {
                let mut end = first;
                let mut fixed = false;

                loop {
                    let q = y[end];
                    let (lo, hi) = run.bounds[end];
                    fixed |= q <= lo + tie || q >= hi - tie;
                    end += 1;

                    if end == y.len() || (y[end] - q < g.rise - tie && q - y[end] < g.fall - tie) {
                        break;
                    }
                }

                if !fixed {
                    let slope = g.supply_slope() / (end - first) as f64;
                    let block = run.start + first..run.start + end;

                    for t in block.clone() {
                        for j in block.clone() {
                            matrix[t * h + j] += slope;
                        }
                    }
                }

                first = end;
            }
        }

        // Each block contributes a positive semidefinite outer
        // product. The positive penalty makes the system definite.
        // If a pivot is lost to rounding, keep the last valid bound.
        for t in 0..h {
            let (done, rows) = matrix.split_at_mut((t + 1) * h);
            let pivot = &done[t * h..];

            if pivot[t] <= 0. || !pivot[t].is_finite() {
                return None;
            }

            for (j, row) in rows.chunks_exact_mut(h).enumerate() {
                let factor = row[t] / pivot[t];

                if factor == 0. {
                    continue;
                }

                for (x, y) in row[t + 1..].iter_mut().zip(&pivot[t + 1..]) {
                    *x -= factor * y;
                }

                mismatch[t + 1 + j] -= factor * mismatch[t];
            }
        }

        for t in (0..h).rev() {
            let row = &matrix[t * h..(t + 1) * h];
            let mut rhs = mismatch[t];

            for (x, y) in row[t + 1..].iter().zip(&mismatch[t + 1..]) {
                rhs -= x * y;
            }

            mismatch[t] = rhs / row[t];
        }

        Some(mismatch)
    }

    // The lower bound applies only to these particular on/off masks.
    // Keep the corresponding response for the caller's primal repair.
    pub(in super::super) fn fixed_prices(
        &self,
        masks: &[u64],
        mut prices: Vec<f64>,
        step: f64,
        target: f64,
        work: &mut Work<'_>,
    ) -> Option<(f64, Vec<Vec<f64>>)> {
        let h = prices.len();
        let mut intervals = Vec::new();
        let mut fees = 0.;

        for (unit, (g, &mask)) in self.units.iter().zip(masks).enumerate() {
            for run in on_runs(mask) {
                let start = run.start;
                let end = run.end;
                let initial = start == 0 && g.initial;

                if !initial {
                    fees = (fees + g.fee).next_down();
                }

                let bounds = run
                    .map(|hour| {
                        let lo = g.minimum(hour);
                        let hi = g.run_limit(start, end, initial, hour);
                        (lo <= hi).then_some((lo, hi))
                    })
                    .collect::<Option<_>>()?;

                intervals.push(Interval {
                    unit,
                    start,
                    bounds,
                });
            }
        }

        let mut center = prices.clone();
        let mut lower = f64::NEG_INFINITY;
        // Start at the original gradient step and let successful
        // updates reduce damping. Bound the largest step along a
        // flat direction by the square of the horizon times step.
        let mut penalty = step.recip();
        let minimum = (step * (h * h) as f64).recip();

        let mut response = vec![vec![0.; h]; self.units.len()];
        let mut best = Vec::new();

        for _ in 0..128 {
            if !work.take() {
                break;
            }

            let mut slope = self.demand.clone();
            let mut value = self
                .demand
                .iter()
                .zip(&prices)
                .fold(fees, |s, (d, p)| d.mul_add(*p, s).next_down());

            for run in &intervals {
                let g = &self.units[run.unit];
                let end = run.start + run.bounds.len();
                let p = &prices[run.start..end];
                let output = &mut response[run.unit][run.start..end];

                g.project_run(p, &run.bounds, output);
                let shifts = g.ramp_prices(p, &run.bounds, output);
                value = (value + g.tangent_bound(p, &run.bounds, &shifts)).next_down();

                for (d, &q) in slope[run.start..end].iter_mut().zip(output.iter()) {
                    *d -= g.low + q;
                }
            }

            if !value.is_finite() {
                break;
            }

            if value > lower {
                lower = value;
                center.clone_from(&prices);
                best.clone_from(&response);

                if lower >= target {
                    break;
                }

                let Some(change) = self.price_change(&intervals, &response, slope, penalty) else {
                    break;
                };

                for (p, d) in prices.iter_mut().zip(change) {
                    *p += d;
                }

                penalty = (penalty * 0.5).max(minimum);
            } else {
                for (p, &x) in prices.iter_mut().zip(&center) {
                    *p = p.midpoint(x);
                }

                penalty = (penalty * 2.).min(step.recip());
            }

            if prices == center || prices.iter().any(|p| !p.is_finite()) {
                break;
            }
        }

        lower.is_finite().then_some((lower, best))
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::generator;
    use super::{Fleet, Work};

    #[test]
    fn complete_commitment_checks_loads_between_peaks() {
        let mut fleet = Fleet {
            units: vec![generator(8, true, 0), generator(8, false, 0)],
            demand: vec![2., 3., 4., 4., 4., 5., 6., 6.],
        };

        // The second unit shuts down after hour 2 and restarts at 5.
        // The first unit must still supply at least two at hour 0.
        let masks = [0xff, 0b1110_0110];

        assert!(fleet.covers_loads(&masks));
        fleet.demand[0] = 1.5;
        assert!(!fleet.covers_loads(&masks));
        fleet.demand[0] = 2.;

        // The restart supplies exactly one, so the two units at
        // maximum give six. Retain equality at the boundary.
        fleet.demand[5] = 6.;
        assert!(fleet.covers_loads(&masks));
        fleet.demand[5] = 6.1;
        assert!(!fleet.covers_loads(&masks));
        assert!(fleet.covers_loads(&[0xff, 0xfe]));
    }

    #[test]
    fn shifted_peak_moves_both_adjacent_ramps() {
        let g = generator(5, true, 0);
        let prices = [1., 1., 6., 1., 1.];
        let bounds = [(0., 4.); 5];
        let mut output = [0.; 5];

        g.project_run(&prices, &bounds, &mut output);

        // Shifting a tight chain optimizes a single quadratic. The peak
        // is the mean of the five desired outputs translated to its hour.
        let expected = [0.2, 1.2, 2.2, 1.2, 0.2];

        for (actual, wanted) in output.into_iter().zip(expected) {
            assert!((actual - wanted).abs() < 1e-12);
        }

        let shifts = g.ramp_prices(&prices, &bounds, &output);
        let lower = g.tangent_bound(&prices, &bounds, &shifts);
        let cost: f64 = expected
            .iter()
            .zip(prices)
            .map(|(q, p)| g.estimate(p, q / g.range))
            .sum();

        assert!(lower <= cost && cost - lower < 1e-10);
    }

    #[test]
    fn fixed_prices_clear_a_ramp_block_against_a_flexible_unit() {
        let mut slow = generator(3, true, 3);
        slow.from = 1.;
        slow.to = 2.;
        let mut fast = generator(3, true, 3);
        fast.from = 0.;
        fast.to = 4.;
        fast.rise = 4.;
        fast.fall = 4.;
        fast.linear = 8.;

        let fleet = Fleet {
            units: vec![slow, fast],
            demand: vec![3., 5., 9.],
        };

        // Prices [-1, 3, 7] support outputs above minimum of
        // [1, 2, 3] and [0, 1, 4], costing 22 and 27.5. Both
        // ramps bind for the first unit. The second reaches its
        // lower and upper limits at opposite ends of the horizon.
        let mut work = Work {
            nodes: 0,
            limit: 128,
            stop: &|| false,
        };

        let (lower, response) = fleet
            .fixed_prices(&[7, 7], vec![0.; 3], 1., 100., &mut work)
            .unwrap();

        assert!(lower <= 49.5 && 49.5 - lower < 1e-10, "{lower}");

        for t in 0..3 {
            let total = 2. + response[0][t] + response[1][t];
            assert!((total - fleet.demand[t]).abs() < 1e-6);
        }
    }

    #[test]
    fn fixed_prices_charge_one_start_and_preserve_the_last_complete_bound() {
        let fleet = Fleet {
            units: vec![generator(4, false, 0)],
            demand: vec![1., 2., 3., 4.],
        };

        let mut work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        // One startup at 2, four on periods at 3 and variable costs
        // 0, 1.5, 4 and 7.5. Demand fixes the only possible outputs.
        let (lower, output) = fleet
            .fixed_prices(&[15], vec![4.; 4], 1., 100., &mut work)
            .unwrap();
        assert_eq!(work.nodes, 1);
        assert!(lower <= 27. && 27. - lower < 1e-10, "{lower}");

        for (&q, expected) in output[0].iter().zip([0., 1., 2., 3.]) {
            assert!((q - expected).abs() < 1e-12);
        }

        assert!(
            fleet
                .fixed_prices(&[15], vec![4.; 4], 1., 100., &mut work)
                .is_none()
        );
    }
}
