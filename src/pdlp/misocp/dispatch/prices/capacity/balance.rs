//! Refine the projected capacity bound with the cost of restoring
//! period-by-period power balances at the chosen commitments.

use super::{Choice, Choices, Fleet, MAX_STATES, State, Unit, Work};

const STEPS: usize = 6;

impl Unit {
    // At a fixed switch schedule, retain the original ramp multipliers
    // and their penalties. Only the local quadratic tangents change.
    fn balance_costs(&self, mask: u64, prices: &[f64], steps: &[f64; STEPS]) -> Option<Vec<f64>> {
        let mut costs = vec![0.; STEPS * prices.len()];
        let mut hour = 0;

        while hour < prices.len() {
            if mask & (1 << hour) == 0 {
                hour += 1;
                continue;
            }

            let start = hour;

            while hour < prices.len() && mask & (1 << hour) != 0 {
                hour += 1;
            }

            let initial = start == 0 && self.initial;
            let bounds: Vec<_> = (start..hour)
                .map(|t| (self.minimum(t), self.run_limit(start, hour, initial, t)))
                .collect();

            let local = &prices[start..hour];
            let tangent = |price: f64, (lo, hi): (f64, f64)| {
                let w = ((price * self.range - self.linear) / self.square)
                    .clamp(lo / self.range, hi / self.range);
                self.lower(price, w, lo, hi)
            };

            // The interval bound takes the better of the unshifted
            // tangents and the ramp-adjusted tangents, when needed.
            // Rebuilding both here can only strengthen that starting
            // bound, even if the original run skipped ramp pricing.
            let plain = local
                .iter()
                .zip(&bounds)
                .fold(0., |v, (&p, &b)| (v + tangent(p, b)).next_down());

            let shifts = self.shifts(local, &bounds);
            let ramp = self.tangent_bound(local, &bounds, &shifts) > plain;

            for (j, &b) in bounds.iter().enumerate() {
                let price = if ramp {
                    ((local[j] + shifts[j + 1]).next_up() - shifts[j]).next_up()
                } else {
                    local[j]
                };

                let base = tangent(price, b);
                let first = (start + j) * STEPS;

                for (i, &delta) in steps.iter().enumerate() {
                    let shifted = tangent((price + delta).next_up(), b);
                    let difference = (shifted - base).next_down();

                    if !difference.is_finite() {
                        return None;
                    }

                    costs[first + i] = difference;
                }
            }
        }

        Some(costs)
    }
}

pub(super) struct Balance {
    // Each price trial starts at the cheapest mask of every unit.
    // The suffix also reserves each unassigned unit's least change.
    suffix: Vec<Vec<f64>>,
    changes: Vec<Vec<Vec<f64>>>,
}

impl Balance {
    pub(super) fn new(
        fleet: &Fleet,
        units: &[Choices],
        prices: &[f64],
        work: &Work<'_>,
    ) -> Option<Self> {
        let width = prices.len() * STEPS;
        let offers = units.iter().map(|u| u.offers.len()).sum::<usize>();

        if width == 0 || (offers + units.len() + 1) * width > 16 * MAX_STATES {
            return None;
        }

        // A higher price helps bound the cost of a shortage and a lower
        // price helps with excess supply. Try both at three scales.
        let scale = 0.75 * fleet.marginal();
        let steps = [-0.1, -0.025, -0.005, 0.005, 0.025, 0.1].map(|d| d * scale);
        let mut base: Vec<_> = fleet
            .demand
            .iter()
            .flat_map(|&d| steps.map(|change| (change * d).next_down()))
            .collect();

        let mut suffix = vec![vec![0_f64; width]; units.len() + 1];
        let mut changes = Vec::with_capacity(units.len());

        for (u, unit) in units.iter().enumerate() {
            if (work.stop)() {
                return None;
            }

            let generator = &fleet.units[unit.index];
            let default = generator.balance_costs(unit.offers[0].mask, prices, &steps)?;

            for (v, &cost) in base.iter_mut().zip(&default) {
                *v = (*v + cost).next_down();
            }

            let mut alternatives = Vec::with_capacity(unit.offers.len() - 1);

            for offer in &unit.offers[1..] {
                if (work.stop)() {
                    return None;
                }

                let mut costs = generator.balance_costs(offer.mask, prices, &steps)?;

                for (i, value) in costs.iter_mut().enumerate() {
                    *value = (*value - default[i]).next_down();
                    suffix[u][i] = suffix[u][i].min(*value);
                }

                alternatives.push(costs);
            }

            changes.push(alternatives);
        }

        suffix[units.len()] = base;

        for u in (0..units.len()).rev() {
            let (now, tail) = suffix.split_at_mut(u + 1);

            for (v, &rest) in now[u].iter_mut().zip(&tail[0]) {
                *v = (*v + rest).next_down();
            }
        }

        Some(Self { suffix, changes })
    }

    // Each projection charges at most the discounted run costs plus
    // the capacity surplus of any completion. Changing balance prices
    // replaces only the run tangents. The surplus stays fixed and each
    // unassigned unit reserves its least correction over all masks.
    // Even an inherited bound therefore leaves the full extra cost
    // of a different mask in a uniform suffix available for the cutoff.
    pub(super) fn correction(
        &self,
        state: &State,
        prefixes: &[Choice],
        scratch: &mut Vec<f64>,
    ) -> f64 {
        scratch.clone_from(&self.suffix[state.unit]);

        if state.unit > 0 {
            let mut choice = state.choice;

            loop {
                if choice.offer > 0 {
                    let costs = &self.changes[choice.unit as usize][choice.offer as usize - 1];

                    for (v, &d) in scratch.iter_mut().zip(costs) {
                        *v = (*v + d).next_down();
                    }
                }

                if choice.parent == 0 {
                    break;
                }

                choice = prefixes[choice.parent as usize - 1];
            }
        }

        // The fixed ramp penalties allow independent prices by hour.
        // Keep zero as the option of leaving each price unchanged.
        let mut gain = 0.;

        for row in scratch.as_chunks::<STEPS>().0 {
            let best = row.iter().copied().fold(0., f64::max);

            if best > 0. {
                gain = (gain + best).next_down();
            }
        }

        gain
    }
}
